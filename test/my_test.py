import os
import torch
import sys
import argparse

sys.path.append("../exptest/fengwu-lite")
sys.path.append("../../")

from collections import OrderedDict
import numpy as np
import mpi4py.MPI as MPI
from python_mct.PyMCTWorld import MCTWorldInit
from python_mct.PySegmentMap import MapInit
from python_mct.PyRouter import RouterInit
from python_mct.PyAttrVect import AttrVectInit
from python_mct.PyTransfer import PyMCTRecv, PyMCTSend
import gc
import time
from datetime import datetime

# ---------- 分辨率配置：按 (num_lat, num_lon) 匹配 25km / 100km ----------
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
}

# (num_lat, num_lon) -> 分辨率名
GRID_TO_RESOLUTION = {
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
            f"支持: (721, 1440)=25km, (128, 256)=100km"
        )
    return name, RESOLUTION_CONFIG[name]


def parse_args():
    parser = argparse.ArgumentParser(description="Fengwu test: 25km 或 100km 分辨率")
    parser.add_argument(
        "--total_num",
        type=int,
        default=16,
        help="总 member 数",
    )
    parser.add_argument(
        "--bias_rank",
        type=int,
        default=0,
        help="MPI bias rank（参与计算的进程从该 rank 开始）",
    )
    parser.add_argument(
        "--num_cycles",
        type=int,
        default=2,
        help="同化周期数（由 run.sh 根据 da_start_time/end_time 每 6 小时一周期计算）",
    )
    parser.add_argument(
        "--num_lon",
        type=int,
        default=1440,
        help="经度格点数（与 namelist num_lon 一致，用于匹配分辨率）",
    )
    parser.add_argument(
        "--num_lat",
        type=int,
        default=721,
        help="纬度格点数（与 namelist num_lat 一致，用于匹配分辨率）",
    )
    return parser.parse_known_args()


# 由命令行解析 total_num、bias_rank、num_cycles、num_lat、num_lon；分辨率由 num_lat/num_lon 匹配
_total_num_default = 16
_bias_rank_default = 0
_num_cycles_default = 2
_num_lon_default = 1440
_num_lat_default = 721
try:
    _args, _ = parse_args()
    _total_num_default = _args.total_num
    _bias_rank_default = _args.bias_rank
    _num_cycles_default = _args.num_cycles
    _num_lon_default = _args.num_lon
    _num_lat_default = _args.num_lat
except (IndexError, SystemExit, ValueError):
    pass
RESOLUTION_NAME, CFG = get_resolution_config_by_grid(_num_lat_default, _num_lon_default)

# 按分辨率选择网络（避免未使用的 128x256 依赖）
if RESOLUTION_NAME == "25km":
    from networks.transformer import LGUnet_all
else:
    from networks.transformer_128x256 import LGUnet_all

# ---------- 与分辨率无关的全局参数 ----------
total_num = _total_num_default  # 总 member 数（由 --total_num 配置，默认 16）
group_num = total_num  # 组数
num_cycles = _num_cycles_default  # 同化周期数（由 --num_cycles 配置，run.sh 按 6h 周期计算）

lev_num = 69
lat_num = CFG["lat_num"]
lon_num = CFG["lon_num"]

mct_rank = 2  # 别动
member_per_group = int(total_num / group_num)  # 每组member数
process_per_group = 1  # 每组进程数
data_sz = []
bias_rank = _bias_rank_default  # 由 --bias_rank 配置，默认 0
gourp_root_rank = bias_rank
comm = MPI.COMM_WORLD
comm_rank = comm.Get_rank()
comm_size = comm.Get_size()

newGroup = comm.group.Excl([x for x in range(bias_rank)])
new_comm = comm.Create_group(newGroup)

# hostname = MPI.Get_processor_name()
# t p ri n t(f"[rank {comm_rank}] hostname = {hostname}", flush=True)

new_comm_rank = new_comm.Get_rank()
new_comm_size = new_comm.Get_size()
group_rank = int(new_comm_rank / process_per_group)

gather_cyc = 1
inf_mem = 0
if group_rank % gather_cyc == 0:
    inf_mem = gather_cyc
    if total_num - group_rank < gather_cyc:
        inf_mem = total_num - group_rank


def tprint(msg, *, flush=True):
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S.%f")
    print(f"[{ts}] {msg}", flush=flush)


def mct_init():
    tprint(
        f"[Fengwu] BEGIN: mct init, global_rank={comm_rank}, local_rank={new_comm_rank}"
    )
    py_root = bias_rank
    # py_comm = new_comm
    # (mem, lev, lat, lon)  -> (mem, lat, lon, lev)
    MCTWorldInit(mct_rank, comm, new_comm, mct_rank)
    # tprint("done world init", comm_rank, flush=True)

    member_id = group_rank * member_per_group

    recv_st = [group_rank * member_per_group * lev_num * lat_num * lon_num + 1]
    recv_ln = [inf_mem * lev_num * lat_num * lon_num]

    py_map_recv = MapInit(
        recv_st, recv_ln, new_comm, total_num * lev_num * lat_num * lon_num, mct_rank
    )
    # tprint("done recv map init", comm_rank, flush=True)
    router_recv = RouterInit(mct_rank - 1, py_map_recv, new_comm)
    # tprint("done recv router init", comm_rank, flush=True)
    vector_size_recv = py_map_recv.Getlsize(new_comm_rank)
    # tprint("done recv vector init", comm_rank, flush=True)
    vec_recv = AttrVectInit(avsize=vector_size_recv, rList="val")

    bias_pos = group_rank * member_per_group * lev_num * lat_num * lon_num
    send_st = [bias_pos + 1]
    send_ln = [member_per_group * lev_num * lat_num * lon_num]
    # tprint(new_comm_rank, send_st, send_ln, flush=True)
    # py_map_send = MapInit(send_st, send_ln, new_comm, total_num*lev_num*lat_num*lon_num, mct_rank)
    # tprint("done send map init", comm_rank, flush=True)
    # router_send = RouterInit(mct_rank-1, py_map_send, new_comm)
    # tprint("done send router init", comm_rank, flush=True)
    # vector_size_send = py_map_send.Getlsize(new_comm_rank)
    # tprint("done send vector init", comm_rank, flush=True)
    # vec_send = AttrVectInit(avsize=vector_size_send, rList='val')
    tprint(
        f"[Fengwu] END: mct init, global_rank={comm_rank}, local_rank={new_comm_rank}",
        flush=True,
    )

    return router_recv, vec_recv, router_recv, vec_recv


def normalization(field, mean, std):
    return (field - mean) / std


def denormalization(field, mean, std):
    return field * std + mean


def run(model, mean, std, recv_router, recv_vec, send_router, send_vec, iternum):
    new_comm.barrier()
    tprint(
        f"[Fengwu] BEGIN: Fengwu<-LETKF, local_rank={new_comm_rank}, iter={iternum}",
        flush=True,
    )
    PyMCTRecv(recv_router, recv_vec)
    tprint(
        f"[Fengwu] END: Fengwu<-LETKF, local_rank={new_comm_rank}, iter={iternum}",
        flush=True,
    )

    rsv = recv_vec.exportRAttr("val")
    if group_rank % gather_cyc == 0:
        # (mem, lat, lon, lev) (0,1,2,3) -> (mem, lev, lat, lon) (0,3,1,2)
        rsv = rsv.reshape(inf_mem, lat_num, lon_num, lev_num)
        rsv = np.transpose(rsv, (0, 3, 1, 2))

        # # check recv data
        # rsv = rsv.astype("float32")
        # filename = f"python_nn_cycle_{iternum+1}_rank_{new_comm_rank}.bin"
        # rsv.tofile(filename)
        # result = rsv

        result = np.empty([inf_mem, lev_num, lat_num, lon_num])

        for mem_i in range(inf_mem):

            tmp_rsv = rsv[mem_i : mem_i + 1]
            tmp_rsv = normalization(mean=mean, std=std, field=tmp_rsv)

            # tprint(rsv.shape, rsv.dtype)

            tmp_rsv = tmp_rsv.astype("float32")
            device = "cpu"
            ipt = torch.tensor(tmp_rsv).to(device)

            # Record the start time
            tprint(
                f"[Fengwu] BEGIN: inference, local_rank={new_comm_rank}, iter={iternum}",
                flush=True,
            )
            start_time = time.perf_counter()
            with torch.no_grad():
                opt = model(ipt)
            # opt = torch.randn(1, 138, 721, 1440, dtype=torch.float32, device="cpu")
            end_time = time.perf_counter()
            tprint(
                f"[Fengwu] END: inference, local_rank={new_comm_rank}, iter={iternum}, elapsed {end_time - start_time:.6f} s",
                flush=True,
            )
            tmp_result = opt[:, :69].detach().numpy()
            tmp_result = denormalization(mean=mean, std=std, field=tmp_result)

            has_nan = np.isnan(tmp_result).any()
            if has_nan:
                tprint(
                    f"[Fengwu] Error: nan!!! local_rank={new_comm_rank}, iter={iternum}",
                    flush=True,
                )

            result[mem_i : mem_i + 1] = tmp_result
            del tmp_rsv, tmp_result
            gc.collect()

        # (mem, lev, lat, lon) (0,1,2,3) -> (mem, lat, lon, lev)  (0,2,3,1)
        result = result.reshape(inf_mem, lev_num, lat_num, lon_num)
        result = np.transpose(result, (0, 2, 3, 1))

        result = result.reshape(inf_mem * lev_num * lat_num * lon_num).astype("float64")
        # tprint(result.dtype, flush=True)
        send_vec.importRAttr("val", result)

    tprint(
        f"[Fengwu] BEGIN: Fengwu->LETKF, local_rank={new_comm_rank}, iter={iternum}",
        flush=True,
    )
    start_time = time.perf_counter()
    PyMCTSend(send_router, send_vec)
    end_time = time.perf_counter()
    tprint(
        f"[Fengwu] END: Fengwu->LETKF, local_rank={new_comm_rank}, iter={iternum}, elapsed {end_time - start_time:.6f} s",
        flush=True,
    )

    # for test
    # ipt_npy = np.load("/ddnstor/xuewei/jiaqilong/era5/13level/2018-01-01-00:00:00.npy").astype(np.float32)
    # ipt_npy = normalization(field=ipt_npy, mean=mean, std=std)
    # ipt_npy = np.expand_dims(ipt_npy, 0).astype(np.float32)
    # tprint(ipt_npy.shape)
    # ipt = torch.tensor(ipt_npy).to(device)

    # for test
    # opt = model(ipt)
    # opt = opt[:, :69].detach().numpy()
    # opt = denormalization(field=opt, mean=mean, std=std)
    # tprint(opt.shape)
    # np.save('output.npy', opt)


def model_init():
    tprint(
        f"[Fengwu] BEGIN: model_init, resolution={RESOLUTION_NAME}, local_rank={new_comm_rank}",
        flush=True,
    )
    base_dir = "../exptest/fengwu-lite"
    model_checkpoint = os.path.join(base_dir, CFG["checkpoint"])
    mean_npy_path = os.path.join(base_dir, CFG["mean_npy"])
    std_npy_path = os.path.join(base_dir, CFG["std_npy"])
    model = LGUnet_all(
        img_size=CFG["img_size"],
        patch_size=CFG["patch_size"],
        stride=CFG["stride"],
        in_chans=69,
        out_chans=138,
        enc_depths=CFG["enc_depths"],
        enc_heads=CFG["enc_heads"],
        lg_depths=[4, 4, 4],
        lg_heads=[6, 6, 6],
        inchans_list=[4, 13, 13, 13, 13, 13],
        outchans_list=[8, 26, 26, 26, 26, 26],
        enc_dim=96,
        embed_dim=1152,
        window_size=CFG["window_size"],
        Weather_T=1,
        drop_path=0.0,
        use_checkpoint=True,
        inp_length=1,
        use_mlp=False,
    )
    mean = np.load(mean_npy_path)
    std = np.load(std_npy_path)

    if group_rank % gather_cyc == 0:
        # tprint(model_checkpoint, flush=True)
        if os.path.exists(model_checkpoint):
            checkpoint_dict = torch.load(
                model_checkpoint, map_location=torch.device("cpu")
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
        f"[Fengwu] END: model_init, local_rank={new_comm_rank}",
        flush=True,
    )
    return model, mean, std


def main():
    tprint(f"[Fengwu] resolution={RESOLUTION_NAME}, grid={lat_num}x{lon_num}, torch threads: {torch.get_num_threads()}")
    recv_router, recv_vec, send_router, send_vec = mct_init()
    model, mean, std = model_init()
    for x in range(num_cycles):
        run(
            model=model,
            mean=mean,
            std=std,
            recv_router=recv_router,
            recv_vec=recv_vec,
            send_router=send_router,
            send_vec=send_vec,
            iternum=x,
        )


if __name__ == "__main__":
    main()
