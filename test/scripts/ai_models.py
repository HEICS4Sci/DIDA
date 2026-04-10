import os
import torch
import sys
import argparse
sys.path.append("../../")
sys.path.append("../fuxi_bell")
sys.path.append("../exptest/fengwu-lite")
import f90nml
from types import SimpleNamespace
from collections import OrderedDict
import numpy as np
import mpi4py.MPI as MPI
from python_mct.PyMCTWorld import MCTWorldInit
from python_mct.PySegmentMap import MapInit
from python_mct.PyRouter import RouterInit
from python_mct.PyAttrVect import AttrVectInit
from python_mct.PyTransfer import PyMCTRecv, PyMCTSend
from python_mct import set_mct_realkinds
from init_members import initial_members
import gc
import time
from datetime import datetime, timedelta
from inference import get_fuxi_model, _load_config, make_times, Forcing, generate_input, degenerate_output
# 100km 使用 transformer_128x256（与 mytest.py 一致），25km 使用 transformer

# 静态控制：改为 True 可开启所有 tprint 打印
PYTHON_VERBOSE = True
_python_verbose = PYTHON_VERBOSE


def tprint(msg, *, flush=True):
    if not _python_verbose:
        return
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S.%f")
    print(f"[{ts}] {msg}", flush=flush)


def abort_on_error(exc: BaseException, context: str = ""):
    """打印错误与 traceback 后调用 MPI.Abort(1)，确保所有进程退出。"""
    import traceback
    msg = f"FATAL: {context}: {exc}" if context else f"FATAL: {exc}"
    print(msg, file=sys.stderr, flush=True)
    traceback.print_exc(file=sys.stderr)
    MPI.COMM_WORLD.Abort(1)
    sys.exit(1)


# ---------- 分辨率配置：按 (num_lat, num_lon) 匹配 9km / 25km / 100km ----------
RESOLUTION_CONFIG = {
    "25km": {
        "lat_num": 721,
        "lon_num": 1440,
        "checkpoint": "configs/checkpoint_withoutreplaybuff_1inp.pth",
        "mean_npy": "configs/fengwu_mean.npy",
        "std_npy": "configs/fengwu_std.npy",
        "img_size": [721, 1440],
        "patch_size": [3, 2],
        "stride": [2, 2],
        "enc_depths": [2, 2, 2],
        "enc_heads": [3, 6, 6],
        "window_size": [6, 12],
    },
    "100km": {
        "lat_num": 128,
        "lon_num": 256,
        "checkpoint": "configs/checkpoint_best.pth",
        "mean_npy": "configs/fengwu_mean_128x256.npy",
        "std_npy": "configs/fengwu_std_128x256.npy",
        "img_size": [128, 256],
        "patch_size": [2, 2],
        "stride": [2, 2],
        "enc_depths": [2, 2],
        "enc_heads": [3, 6],
        "window_size": 4,
    },
    "9km":{
        "lat_num": 1801,
        "lon_num": 3600,
        "device": "cpu",
        # "precision": "bf16",
        "precision": "fp32",
        "forecast_steps": np.array(list(range(1, 2))),
        "ckpt_path": "../fuxi_bell/model/bell_ft.pt",
        "patch_size": np.array((9, 9), dtype=np.int32),
        "window_size": np.array((25, 25), dtype=np.int32),
        "image_size": np.array((1801, 3600), dtype=np.int32),
        "const_chans": 6,
        "upper_chans": 65,
        "frame_interval": "6h",
        "in_frames": 1,
        "out_frames": 1,
        "hidden_dim": 1536,
        "num_heads": 24,
        "depths": [5, 5, 5, 5, 5, 5] 
    }
}

DIDA_var_idx = []

# (num_lat, num_lon) -> 分辨率名
GRID_TO_RESOLUTION = {
    (1801, 3600): "9km",
    (721, 1440): "25km",
    (128, 256): "100km",
}



def get_resolution_config_by_grid(num_lat: int, num_lon: int):
    """根据 namelist 的 num_lat、num_lon 匹配分辨率配置。"""
    key = (int(num_lat), int(num_lon))
    name = GRID_TO_RESOLUTION.get(key)
    if name is None:
        raise ValueError(
            f"不支持的网格 (num_lat={num_lat}, num_lon={num_lon})，"
            f"支持: (721, 1440)=25km, (128, 256)=100km, (1801, 3600)=9km"
        )
    return name, RESOLUTION_CONFIG[name]


def _parse_f90_date(v):
    """将 namelist 中的 da_start_time/end_time（列表或元组 year,month,day,hour,min）转为 datetime。"""
    if hasattr(v, "__iter__") and not isinstance(v, str):
        arr = list(v)[:5]
    else:
        arr = [v]
    # 不足的用 0 补齐
    while len(arr) < 5:
        arr.append(0)
    y, mo, d, h, mi = int(arr[0]), int(arr[1]), int(arr[2]), int(arr[3]), int(arr[4])
    return datetime(y, mo, d, h, mi)


def _parse_f90_bool(v, default=False):
    """解析 Fortran .true./.false. 或布尔。"""
    if v is None:
        return default
    if isinstance(v, bool):
        return v
    if isinstance(v, str):
        return v.lower().strip() in (".true.", "true", "1")
    return bool(v)


def _expand_perlin_member_counts(raw, num_members_files=153):
    """将 perlin_member_counts 转为长度为 num_members_files 的列表。f90nml 可能已展开。"""
    if raw is None:
        return [1] * num_members_files
    if hasattr(raw, "__iter__") and not isinstance(raw, str):
        arr = list(raw)[:num_members_files]
        while len(arr) < num_members_files:
            arr.append(0)
        return arr
    return [int(raw)] * num_members_files


def load_namelist_params(namelist_path: str):
    """用 f90nml 读取 namelist，提取 Python 侧所需参数（含 namelist_total 与 namelist_perlin）。"""
    nml = f90nml.read(namelist_path)
    nt = nml.get("namelist_total", {})
    ai_model_name = nt.get("ai_model_name", {})
    total_num = int(nt.get("atm_ensemble_total", 16))
    svr_ensemble = int(nt.get("svr_ensemble", total_num))
    da_stride = int(nt.get("da_stride", 16))
    bias_rank = da_stride  # AI 进程从 DA 进程数之后开始
    num_lat = int(nt.get("num_lat", 721))
    num_lon = int(nt.get("num_lon", 1440))
    num_lev = int(nt.get("num_lev", 70))
    #定义AI模型channel数
    ai_num_lev = int(nt.get("ai_num_lev", 70))
    online_perlin_enabled = _parse_f90_bool(nt.get("online_perlin_enabled"), False)
    init_from_nn = _parse_f90_bool(nt.get("init_from_nn"), False)
    init_root_path = nt.get("init_root_path", "") or ""
    forcing_path   = nt.get("forcing_path", "")
    if isinstance(init_root_path, str):
        init_root_path = init_root_path.strip().strip("'\"")

    # namelist_perlin
    np_ = nml.get("namelist_perlin", {})
    octaves = int(np_.get("octaves", 3))
    persistence = float(np_.get("persistence", 0.5))
    amplitude = float(np_.get("amplitude", 0.2))
    stretch = float(np_.get("stretch", 1.0))
    num_members_files = int(np_.get("num_members_files", 153))
    perlin_seed_perturb = bool(np_.get("perlin_seed_perturb", False))
    perlin_member_counts = _expand_perlin_member_counts(
        np_.get("perlin_member_counts"), num_members_files
    )
    _std = np_.get("perlin_std_profile")
    if _std is not None and hasattr(_std, "__iter__") and not isinstance(_std, str):
        perlin_std_profile = np.array(list(_std), dtype=np.float32)
    else:
        perlin_std_profile = np.zeros(ai_num_lev, dtype=np.float32)  # 默认 69 层

    # 同化周期数：每 6 小时一周期
    da_start = nt.get("da_start_time")
    end_time = nt.get("end_time")
    if da_start is not None and end_time is not None:
        t0 = _parse_f90_date(da_start)
        t1 = _parse_f90_date(end_time)
        diff_h = (t1 - t0).total_seconds() / 3600
        num_cycles = max(1, int(diff_h / 6))
    else:
        num_cycles = 2

    return {
        "ai_model_name": ai_model_name, 
        "total_num": total_num,
        "svr_ensemble": svr_ensemble,
        "bias_rank": bias_rank,
        "da_start_time": t0, 
        "num_cycles": num_cycles,
        "num_lat": num_lat,
        "num_lon": num_lon,
        "num_lev": num_lev,
        "ai_num_lev": ai_num_lev,
        "online_perlin_enabled": online_perlin_enabled,
        "init_from_nn": init_from_nn,
        "init_root_path": init_root_path,
        "forcing_path": forcing_path,
        "octaves": octaves,
        "persistence": persistence,
        "amplitude": amplitude,
        "stretch": stretch,
        "num_members_files": num_members_files,
        "perlin_seed_perturb": perlin_seed_perturb,
        "perlin_member_counts": perlin_member_counts,
        "perlin_std_profile": perlin_std_profile,
    }


def parse_args():
    parser = argparse.ArgumentParser(description="Fengwu test: 从 namelist 读配置")
    parser.add_argument(
        "namelist",
        type=str,
        help="namelist 文件路径（如 ./namelists.input）",
    )
    return parser.parse_args()


def init_env():
    """
    解析命令行与 namelist，按分辨率加载网络，初始化 MPI 通信与派生参数。
    返回 SimpleNamespace(env)，无全局变量，后续逻辑通过 env 访问。
    """
    args = parse_args()
    print("args.namelist", args.namelist)
    nlp = load_namelist_params(args.namelist)
    resolution_name, cfg = get_resolution_config_by_grid(nlp["num_lat"], nlp["num_lon"])
    print("name", resolution_name, nlp["num_lat"], nlp["num_lon"])
    tprint(
        f"namelist loaded: path={args.namelist}, resolution={resolution_name}, ai_model={nlp['ai_model_name']}"
        f"total_num={nlp['total_num']}, num_cycles={nlp['num_cycles']}, bias_rank={nlp['bias_rank']}, "
        f"grid={nlp['num_lat']}x{nlp['num_lon']}, init_from_nn={nlp['init_from_nn']}, "
        f"online_perlin_enabled={nlp['online_perlin_enabled']}",
        flush=True,
    )
    if resolution_name == "9km":
        from inference import get_fuxi_model, _load_config, make_times, Forcing, generate_input, degenerate_output
    elif resolution_name == "25km":
        from networks.transformer import LGUnet_all
    else:
        from networks.transformer_128x256 import LGUnet_all
    
    ai_model_name = nlp["ai_model_name"]
    total_num = nlp["total_num"]
    group_num = total_num
    num_cycles = nlp["num_cycles"]
    lev_num = nlp["ai_num_lev"]
    lat_num = nlp["num_lat"]
    lon_num = nlp["num_lon"]
    mct_rank = 2
    member_per_group = int(total_num / group_num)
    process_per_group = 1
    bias_rank = nlp["bias_rank"]
    comm = MPI.COMM_WORLD
    comm_rank = comm.Get_rank()
    comm_size = comm.Get_size()
    new_group = comm.group.Excl([x for x in range(bias_rank)])
    new_comm = comm.Create_group(new_group)
    new_comm_rank = new_comm.Get_rank()
    new_comm_size = new_comm.Get_size()
    group_rank = int(new_comm_rank / process_per_group)
    gather_cyc = 1
    inf_mem = 0
    if group_rank % gather_cyc == 0:
        inf_mem = gather_cyc
        if total_num - group_rank < gather_cyc:
            inf_mem = total_num - group_rank

    return SimpleNamespace(
        ai_model_name=ai_model_name,
        resolution_name=resolution_name,
        cfg=cfg,
        total_num=total_num,
        group_num=group_num,
        num_cycles=num_cycles,
        lev_num=lev_num,
        lat_num=lat_num,
        lon_num=lon_num,
        mct_rank=mct_rank,
        member_per_group=member_per_group,
        process_per_group=process_per_group,
        bias_rank=bias_rank,
        comm=comm,
        new_comm=new_comm,
        comm_rank=comm_rank,
        new_comm_rank=new_comm_rank,
        comm_size=comm_size,
        new_comm_size=new_comm_size,
        group_rank=group_rank,
        gather_cyc=gather_cyc,
        inf_mem=inf_mem,
        da_start_time=nlp["da_start_time"],
        init_from_nn=nlp["init_from_nn"],
        online_perlin_enabled=nlp["online_perlin_enabled"],
        init_root_path=nlp["init_root_path"],
        svr_ensemble=nlp["svr_ensemble"],
        num_lev=nlp["num_lev"],
        octaves=nlp["octaves"],
        persistence=nlp["persistence"],
        amplitude=nlp["amplitude"],
        stretch=nlp["stretch"],
        num_members_files=nlp["num_members_files"],
        perlin_seed_perturb=nlp["perlin_seed_perturb"],
        perlin_member_counts=nlp["perlin_member_counts"],
        perlin_std_profile=nlp["perlin_std_profile"],
        forcing_path=nlp["forcing_path"]
    )



def mct_init(env):
    # 默认单精度，与 Fortran 侧 recvdata 等应用数组一致；可改为 'double' 与 MCT 双精度一致
    set_mct_realkinds("single")
    tprint(
        f"[{env.ai_model_name}] BEGIN: mct init, global_rank={env.comm_rank}, local_rank={env.new_comm_rank}"
    )
    MCTWorldInit(env.mct_rank, env.comm, env.new_comm, env.mct_rank)

    recv_st = [env.group_rank * env.member_per_group * env.lev_num * env.lat_num * env.lon_num + 1]
    recv_ln = [env.inf_mem * env.lev_num * env.lat_num * env.lon_num]

    py_map_recv = MapInit(
        recv_st, recv_ln, env.new_comm,
        env.total_num * env.lev_num * env.lat_num * env.lon_num, env.mct_rank
    )
    router_recv = RouterInit(env.mct_rank - 1, py_map_recv, env.new_comm)
    vector_size_recv = py_map_recv.Getlsize(env.new_comm_rank)
    vec_recv = AttrVectInit(avsize=vector_size_recv, rList="val")

    bias_pos = env.group_rank * env.member_per_group * env.lev_num * env.lat_num * env.lon_num
    send_st = [bias_pos + 1]
    send_ln = [env.member_per_group * env.lev_num * env.lat_num * env.lon_num]

    tprint(
        f"[{env.ai_model_name}] END: mct init, global_rank={env.comm_rank}, local_rank={env.new_comm_rank}",
        flush=True,
    )

    return router_recv, vec_recv, router_recv, vec_recv


def Fuxi_run(env, model, Forcing_data, recv_router, recv_vec, send_router, send_vec, iternum):
    env.new_comm.barrier()
    tprint(
        f"[{env.ai_model_name}] BEGIN: Fuxi<-LETKF, local_rank={env.new_comm_rank}, iter={iternum}",
        flush=True,
    )
    PyMCTRecv(recv_router, recv_vec)
    tprint(
        f"[{env.ai_model_name}] END: Fuxi<-LETKF, local_rank={env.new_comm_rank}, iter={iternum}",
        flush=True,
    )

    rsv = recv_vec.exportRAttr("val")
    time_str = (env.da_start_time + timedelta(hours=iternum*6)).strftime("%Y%m%d%H")
    times=make_times(time_str)
    rsv = rsv.reshape(env.inf_mem, env.lat_num, env.lon_num, env.lev_num)
    if env.group_rank % env.gather_cyc == 0:   
        rsv = np.transpose(rsv, (0, 3, 1, 2))
        result = np.empty([env.inf_mem, env.lev_num, env.lat_num, env.lon_num])
        for mem_i in range(env.inf_mem):
            tmp_rsv = rsv[mem_i : mem_i + 1]

            tmp_rsv = tmp_rsv.astype("float32")
            device = "cpu"          
            ipt = generate_input(tmp_rsv, Forcing_data)
            ipt = torch.tensor(ipt).unsqueeze(0).to(device)
            # TODO: remove when perf
            if torch.isnan(ipt).any():
                raise RuntimeError(
                    f"[{env.ai_model_name}] nan in input before inference, local_rank={env.new_comm_rank}, iter={iternum}"
                )
            tprint(
                f"[{env.ai_model_name}] BEGIN: inference, local_rank={env.new_comm_rank}, iter={iternum}",
                flush=True,
            )
            start_time = time.perf_counter()
            with torch.no_grad():
                opt = model(ipt, times, save_dir=None, n_predict_step = 1)
            # opt = [torch.randn(1, 85, env.lat_num, env.lon_num)]
            end_time = time.perf_counter()
            tprint(
                f"[{env.ai_model_name}] END: inference, local_rank={env.new_comm_rank}, iter={iternum}, elapsed {end_time - start_time:.6f} s",
                flush=True,
            )
            tmp_result, Forcing_data = degenerate_output(opt[0], Forcing_data)
            # TODO: remove when perf
            if np.isnan(tmp_result).any():
                raise RuntimeError(
                    f"[{env.ai_model_name}] nan in model output after inference, local_rank={env.new_comm_rank}, iter={iternum}"
                )

            result[mem_i : mem_i + 1] = tmp_result
            del tmp_rsv, tmp_result
            gc.collect()

        result = result.reshape(env.inf_mem, env.lev_num, env.lat_num, env.lon_num)
        result = np.transpose(result, (0, 2, 3, 1))
        result = result.reshape(env.inf_mem * env.lev_num * env.lat_num * env.lon_num).astype(send_vec.rVal.dtype)
        send_vec.importRAttr("val", result)

    tprint(
        f"[{env.ai_model_name}] BEGIN: Fuxi->LETKF, local_rank={env.new_comm_rank}, iter={iternum}",
        flush=True,
    )
    start_time = time.perf_counter()
    PyMCTSend(send_router, send_vec)
    end_time = time.perf_counter()
    tprint(
        f"[{env.ai_model_name}] END: Fuxi->LETKF, local_rank={env.new_comm_rank}, iter={iternum}, elapsed {end_time - start_time:.6f} s",
        flush=True,
    )
    return Forcing_data


def Fengwu_run(env, model, mean, std, recv_router, recv_vec, send_router, send_vec, iternum):
    def normalization(field, mean, std):
        return (field - mean) / std


    def denormalization(field, mean, std):
        return field * std + mean

    env.new_comm.barrier()
    tprint(
        f"[Fengwu] BEGIN: Fengwu<-LETKF, local_rank={env.new_comm_rank}, iter={iternum}",
        flush=True,
    )
    PyMCTRecv(recv_router, recv_vec)
    tprint(
        f"[Fengwu] END: Fengwu<-LETKF, local_rank={env.new_comm_rank}, iter={iternum}",
        flush=True,
    )

    rsv = recv_vec.exportRAttr("val")
    if env.group_rank % env.gather_cyc == 0:
        rsv = rsv.reshape(env.inf_mem, env.lat_num, env.lon_num, env.lev_num)
        rsv = np.transpose(rsv, (0, 3, 1, 2))

        result = np.empty([env.inf_mem, env.lev_num, env.lat_num, env.lon_num])

        for mem_i in range(env.inf_mem):
            tmp_rsv = rsv[mem_i : mem_i + 1]
            tmp_rsv = normalization(mean=mean, std=std, field=tmp_rsv)
            tmp_rsv = tmp_rsv.astype("float32")
            device = "cpu"
            ipt = torch.tensor(tmp_rsv).to(device)
            # TODO: remove when perf
            if torch.isnan(ipt).any():
                raise RuntimeError(
                    f"[Fengwu] nan in input before inference, local_rank={env.new_comm_rank}, iter={iternum}"
                )
            tprint(
                f"[Fengwu] BEGIN: inference, local_rank={env.new_comm_rank}, iter={iternum}",
                flush=True,
            )
            start_time = time.perf_counter()
            with torch.no_grad():
                opt = model(ipt)
            # opt = torch.randn(ipt.shape[0], 69, env.lat_num, env.lon_num)
            end_time = time.perf_counter()
            tprint(
                f"[Fengwu] END: inference, local_rank={env.new_comm_rank}, iter={iternum}, elapsed {end_time - start_time:.6f} s",
                flush=True,
            )
            tmp_result = opt[:, :69].detach().numpy()
            tmp_result = denormalization(mean=mean, std=std, field=tmp_result)
            # TODO: remove when perf
            if np.isnan(tmp_result).any():
                raise RuntimeError(
                    f"[Fengwu] nan in model output after inference, local_rank={env.new_comm_rank}, iter={iternum}"
                )

            result[mem_i : mem_i + 1] = tmp_result
            del tmp_rsv, tmp_result
            gc.collect()

        result = result.reshape(env.inf_mem, env.lev_num, env.lat_num, env.lon_num)
        result = np.transpose(result, (0, 2, 3, 1))
        result = result.reshape(env.inf_mem * env.lev_num * env.lat_num * env.lon_num).astype(send_vec.rVal.dtype)
        send_vec.importRAttr("val", result)

    tprint(
        f"[Fengwu] BEGIN: Fengwu->LETKF, local_rank={env.new_comm_rank}, iter={iternum}",
        flush=True,
    )
    start_time = time.perf_counter()
    PyMCTSend(send_router, send_vec)
    end_time = time.perf_counter()
    tprint(
        f"[Fengwu] END: Fengwu->LETKF, local_rank={env.new_comm_rank}, iter={iternum}, elapsed {end_time - start_time:.6f} s",
        flush=True,
    )

def Fuxi_model_init(env):
    tprint(
        f"[{env.ai_model_name}] BEGIN: model_init, resolution={env.resolution_name}, local_rank={env.new_comm_rank}",
        flush=True,
    )
    cfg_params = _load_config(RESOLUTION_CONFIG[env.resolution_name])
    if env.group_rank % env.gather_cyc == 0:
        model, channels = get_fuxi_model(RESOLUTION_CONFIG[env.resolution_name])
        device = "cpu"
        model.to(device)
        model.eval()
        Forcing_data = Forcing(env.forcing_path, forcing_time=env.da_start_time.strftime("%Y%m%d%H"))
    tprint(
        f"[{env.ai_model_name}] END: model_init, local_rank={env.new_comm_rank}",
        flush=True,
    )
    return model, Forcing_data

def Fengwu_model_init(env):  
    tprint(
    f"[{env.ai_model_name}] BEGIN: model_init, resolution={env.resolution_name}, local_rank={env.new_comm_rank}",
    flush=True,
    )
    base_dir = "../exptest/fengwu-lite"
    model_checkpoint = os.path.join(base_dir, env.cfg["checkpoint"])
    mean_npy_path = os.path.join(base_dir, env.cfg["mean_npy"])
    std_npy_path = os.path.join(base_dir, env.cfg["std_npy"])
    # 与 mytest.py 一致：100km 用 transformer_128x256（接受 window_size 为 int），25km 用 transformer
    if env.resolution_name == "100km":
        from networks.transformer_128x256 import LGUnet_all
    else:
        from networks.transformer import LGUnet_all
    model = LGUnet_all(
        img_size=env.cfg["img_size"],
        patch_size=env.cfg["patch_size"],
        stride=env.cfg["stride"],
        in_chans=69,
        out_chans=138,
        enc_depths=env.cfg["enc_depths"],
        enc_heads=env.cfg["enc_heads"],
        lg_depths=[4, 4, 4],
        lg_heads=[6, 6, 6],
        inchans_list=[4, 13, 13, 13, 13, 13],
        outchans_list=[8, 26, 26, 26, 26, 26],
        enc_dim=96,
        embed_dim=1152,
        window_size=env.cfg["window_size"],
        Weather_T=1,
        drop_path=0.0,
        use_checkpoint=True,
        inp_length=1,
        use_mlp=False,
    )
    mean = np.load(mean_npy_path)
    std = np.load(std_npy_path)

    if env.group_rank % env.gather_cyc == 0:
        # tprint(model_checkpoint, flush=True)
        if os.path.exists(model_checkpoint):
            checkpoint_dict = torch.load(
                model_checkpoint, map_location=torch.device("cpu"), weights_only=False
            )
        else:
            tprint("checkpoint is not exist")
            checkpoint_dict = None
        # 25km 的 checkpoint 直接是 state_dict；100km 为 {'model': state_dict, ...}
        if checkpoint_dict is not None and "model" in checkpoint_dict:
            checkpoint_model = checkpoint_dict["model"]
            checkpoint_model.pop("max_logvar", None)
            checkpoint_model.pop("min_logvar", None)
        else:
            checkpoint_model = checkpoint_dict
        new_state_dict = OrderedDict()
        for k, v in checkpoint_model.items():
            if "module" == k[:6]:
                name = k[7:]
            else:
                name = k
            new_state_dict[name] = v
        # tprint(new_state_dict)
        model.load_state_dict(new_state_dict)
        device = "cpu"
        model.to(device)
        model.eval()
    tprint(
        f"[{env.ai_model_name}] END: model_init, local_rank={env.new_comm_rank}",
        flush=True,
    )
    return model, mean, std


def main():
    try:
        env = init_env()
        tprint(
            f"[{env.ai_model_name}] resolution={env.resolution_name}, grid={env.lat_num}x{env.lon_num}, torch threads: {torch.get_num_threads()}"
        )
        recv_router, recv_vec, send_router, send_vec = mct_init(env)
        if env.ai_model_name == "Fuxi":
            model, Forcing_data = Fuxi_model_init(env)
        elif env.ai_model_name == "Fengwu":
            model, mean, std = Fengwu_model_init(env)
        else:
            raise RuntimeError(f"{env.ai_model_name} is not supported")

        # 初值阶段：init_from_nn 时由本侧提供初值（在线 Perlin 或离线读），发送 9002
        # 从 test/ 或 test/xx/ 向上查找 build/DA/perlin/libperlin.so 或 build/libperlin.so，传入供 init_members 加载
        _script_dir = os.path.dirname(os.path.abspath(__file__))
        perlin_lib_path = None
        for _up in ["", "..", "../..", "../../.."]:
            _root = os.path.normpath(os.path.join(_script_dir, _up))
            _lib = os.path.join(_root, "build", "DA", "perlin", "libperlin.so")
            if os.path.isfile(_lib):
                perlin_lib_path = os.path.abspath(_lib)
                break
        if perlin_lib_path is None:
            for _up in ["", "..", "../..", "../../.."]:
                _root = os.path.normpath(os.path.join(_script_dir, _up))
                _lib = os.path.join(_root, "build", "libperlin.so")
                if os.path.isfile(_lib):
                    perlin_lib_path = os.path.abspath(_lib)
                    break
        initial_members(env, send_router, send_vec, lib_path=perlin_lib_path, python_verbose=PYTHON_VERBOSE)
        if env.ai_model_name == "Fuxi":
            for x in range(env.num_cycles):
                Forcing_data = Fuxi_run(
                    env,
                    model=model,
                    Forcing_data=Forcing_data,
                    recv_router=recv_router,
                    recv_vec=recv_vec,
                    send_router=send_router,
                    send_vec=send_vec,
                    iternum=x,
                )
        elif env.ai_model_name == "Fengwu":
            for x in range(env.num_cycles):
                Fengwu_run(
                    env,
                    model=model,
                    mean=mean,
                    std=std,
                    recv_router=recv_router,
                    recv_vec=recv_vec,
                    send_router=send_router,
                    send_vec=send_vec,
                    iternum=x,
                )
    except Exception as e:
        abort_on_error(e, "ai_models.main")


if __name__ == "__main__":
    main()
