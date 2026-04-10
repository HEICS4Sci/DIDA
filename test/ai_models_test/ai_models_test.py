"""
AI 模型本地推理测试：Fuxi / Fengwu 可配置，仅多进程推理，无 LETKF/MCT 交互。
与 fengwu_test 风格一致：可选 MPI、多次前向、打印耗时。
若检测到 MPI 库则加载，推理前后 barrier，由根进程汇总并打印各进程推理时间及均值/方差；
若无 MPI 则各进程自行打印。同时打印 torch 版本、线程数、模型与分辨率等信息。
"""
import os
import sys
import argparse
import time
from collections import OrderedDict
from datetime import datetime

import numpy as np
import torch

# 静态控制：改为 True 可开启所有 tprint 打印（与 ai_models.py 一致）
PYTHON_VERBOSE = True
_python_verbose = PYTHON_VERBOSE


def tprint(msg, *, flush=True):
    if not _python_verbose:
        return
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S.%f")
    print(f"[{ts}] {msg}", flush=flush)

# 尝试加载 MPI，无则 use_mpi 仅能关闭
try:
    import mpi4py.MPI as MPI
    _MPI_AVAILABLE = True
except ImportError:
    MPI = None
    _MPI_AVAILABLE = False

# 与 test/ai_models.py 同源路径
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_TEST_DIR = os.path.dirname(_SCRIPT_DIR)
sys.path.insert(0, _TEST_DIR)
sys.path.append(os.path.join(_TEST_DIR, "fuxi_bell"))
sys.path.append(os.path.join(_TEST_DIR, "exptest", "fengwu-lite"))

# ---------- 分辨率配置：与 ai_models.py 一致 ----------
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
    "9km": {
        "lat_num": 1801,
        "lon_num": 3600,
        "device": "cpu",
        "precision": "bf16",
        "forecast_steps": np.array(list(range(1, 2))),
        "ckpt_path": os.path.join(_TEST_DIR, "fuxi_bell", "model", "bell_ft.pt"),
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
        "depths": [5, 5, 5, 5, 5, 5],
    },
}

def parse_args():
    p = argparse.ArgumentParser(description="AI 模型本地推理测试（Fuxi / Fengwu）")
    p.add_argument("--model", choices=("fuxi", "fengwu"), default="fengwu", help="模型：fuxi 或 fengwu")
    p.add_argument("--resolution", choices=("9km", "25km", "100km"), default=None,
                   help="分辨率；默认 fuxi->9km, fengwu->100km")
    p.add_argument("--no_mpi", action="store_true", help="单进程运行，不启用 MPI")
    p.add_argument("--runs", type=int, default=3, help="推理次数")
    return p.parse_args()


def get_resolution_and_config(args):
    if args.resolution is not None:
        res = args.resolution
    else:
        res = "9km" if args.model == "fuxi" else "100km"
    if res not in RESOLUTION_CONFIG:
        raise ValueError(f"不支持的分辨率: {res}")
    if args.model == "fuxi" and res != "9km":
        raise ValueError("Fuxi 仅支持 9km")
    if args.model == "fengwu" and res not in ("25km", "100km"):
        raise ValueError("Fengwu 支持 25km 或 100km")
    return res, RESOLUTION_CONFIG[res]


def print_env_info(use_mpi, rank, model_name, res_name, lat_num, lon_num):
    """仅根进程（或非 MPI 时的单进程）打印：torch 版本、线程数、模型、分辨率。"""
    if use_mpi and rank != 0:
        return
    tprint(f"torch_version={torch.__version__}")
    tprint(f"torch_threads={torch.get_num_threads()}")
    tprint(f"model={model_name}, resolution={res_name}, grid={lat_num}x{lon_num}")
    tprint(f"use_mpi={use_mpi}")


def load_fengwu(cfg, base_dir):
    """加载 Fengwu 模型与 mean/std。"""
    from networks.transformer import LGUnet_all
    from networks.transformer_128x256 import LGUnet_all as LGUnet_128x256

    model_checkpoint = os.path.join(base_dir, cfg["checkpoint"])
    mean_npy = os.path.join(base_dir, cfg["mean_npy"])
    std_npy = os.path.join(base_dir, cfg["std_npy"])
    lat_num, lon_num = cfg["lat_num"], cfg["lon_num"]

    if lat_num == 128 and lon_num == 256:
        model = LGUnet_128x256(
            img_size=cfg["img_size"],
            patch_size=cfg["patch_size"],
            stride=cfg["stride"],
            in_chans=69,
            out_chans=138,
            enc_depths=cfg["enc_depths"],
            enc_heads=cfg["enc_heads"],
            lg_depths=[4, 4, 4],
            lg_heads=[6, 6, 6],
            inchans_list=[4, 13, 13, 13, 13, 13],
            outchans_list=[8, 26, 26, 26, 26, 26],
            enc_dim=96,
            embed_dim=1152,
            window_size=cfg["window_size"],
            Weather_T=1,
            drop_path=0.0,
            use_checkpoint=True,
            inp_length=1,
            use_mlp=False,
        )
    else:
        model = LGUnet_all(
            img_size=cfg["img_size"],
            patch_size=cfg["patch_size"],
            stride=cfg["stride"],
            in_chans=69,
            out_chans=138,
            enc_depths=cfg["enc_depths"],
            enc_heads=cfg["enc_heads"],
            lg_depths=[4, 4, 4],
            lg_heads=[6, 6, 6],
            inchans_list=[4, 13, 13, 13, 13, 13],
            outchans_list=[8, 26, 26, 26, 26, 26],
            enc_dim=96,
            embed_dim=1152,
            window_size=cfg["window_size"],
            Weather_T=1,
            drop_path=0.0,
            use_checkpoint=True,
            inp_length=1,
            use_mlp=False,
        )
    mean = np.load(mean_npy)
    std = np.load(std_npy)
    if os.path.exists(model_checkpoint):
        ckpt = torch.load(model_checkpoint, map_location="cpu", weights_only=False)
        state = ckpt.get("model", ckpt)
        if state is not None:
            state = {k[7:] if k.startswith("module.") else k: v for k, v in state.items()}
            state.pop("max_logvar", None)
            state.pop("min_logvar", None)
            model.load_state_dict(state, strict=False)
    else:
        tprint("warning: checkpoint not found, using random weights")
    model.to("cpu")
    model.eval()
    return model, mean, std


def load_fuxi(cfg):
    """加载 Fuxi 模型（9km）。"""
    from inference import get_fuxi_model

    model, _ = get_fuxi_model(cfg)
    model.to("cpu")
    model.eval()
    return model


def _grid_from_cfg(cfg):
    """从配置解析网格纬度/经度维度。"""
    if "lat_num" in cfg:
        return cfg["lat_num"], cfg["lon_num"]
    img = cfg["image_size"]
    return int(img[0]), int(img[1])


def main():
    args = parse_args()
    use_mpi = _MPI_AVAILABLE and (not args.no_mpi)
    res_name, cfg = get_resolution_and_config(args)
    lat_num, lon_num = _grid_from_cfg(cfg)

    if use_mpi:
        comm = MPI.COMM_WORLD
        rank = comm.Get_rank()
        size = comm.Get_size()
    else:
        rank = 0
        size = 1

    print_env_info(use_mpi, rank, args.model, res_name, lat_num, lon_num)

    # ---------- 准备输入（rank0 生成 / MPI 广播）----------
    if args.model == "fengwu":
        lev_num = 69
        if use_mpi:
            if rank == 0:
                ipt_npy = np.random.rand(lev_num, lat_num, lon_num).astype(np.float32)
                shape = ipt_npy.shape
            else:
                ipt_npy = None
                shape = None
            shape = comm.bcast(shape, root=0)
            if rank != 0:
                ipt_npy = np.empty(shape, dtype=np.float32)
            comm.Bcast(ipt_npy, root=0)
        else:
            ipt_npy = np.random.rand(lev_num, lat_num, lon_num).astype(np.float32)

        tprint("loading Fengwu model...")
        base_dir = os.path.join(_TEST_DIR, "exptest", "fengwu-lite")
        model, mean, std = load_fengwu(cfg, base_dir)
        tprint("model loaded.")

        ipt_npy = (ipt_npy - mean) / std
        ipt_npy = np.expand_dims(ipt_npy, 0).astype(np.float32)
        ipt = torch.tensor(ipt_npy)

        run_times = []
        for i in range(args.runs):
            if use_mpi:
                comm.Barrier()
            start = time.perf_counter()
            with torch.no_grad():
                out = model(ipt)
            elapsed = time.perf_counter() - start
            if use_mpi:
                comm.Barrier()
            run_times.append(elapsed)
            if not use_mpi:
                tprint(f"[fengwu] run {i+1}/{args.runs}, elapsed {elapsed:.6f} s")
        if use_mpi:
            all_times = comm.gather(run_times, root=0)
            if rank == 0:
                for r in range(args.runs):
                    t = [all_times[k][r] for k in range(size)]
                    mean_t, std_t = float(np.mean(t)), float(np.std(t))
                    tprint(f"[fengwu] run {r+1}/{args.runs}: times(s)={t}, mean={mean_t:.6f}, std={std_t:.6f}")

    else:
        # Fuxi: (1, lev_num, lat_num, lon_num) + times
        from inference import make_times
        lev_num = 85

        if use_mpi:
            if rank == 0:
                ipt_npy = np.random.randn(1, lev_num, lat_num, lon_num).astype(np.float32)
                shape = ipt_npy.shape
            else:
                ipt_npy = None
                shape = None
            shape = comm.bcast(shape, root=0)
            if rank != 0:
                ipt_npy = np.empty(shape, dtype=np.float32)
            comm.Bcast(ipt_npy, root=0)
        else:
            ipt_npy = np.random.randn(1, lev_num, lat_num, lon_num).astype(np.float32)

        tprint("loading Fuxi model...")
        model = load_fuxi(cfg)
        tprint("model loaded.")

        ipt = torch.tensor(ipt_npy)
        times = make_times("2024091200")  # 占位时间

        run_times = []
        for i in range(args.runs):
            if use_mpi:
                comm.Barrier()
            start = time.perf_counter()
            with torch.no_grad():
                out = model(ipt, times, save_dir=None, n_predict_step=1)
            elapsed = time.perf_counter() - start
            if use_mpi:
                comm.Barrier()
            run_times.append(elapsed)
            if not use_mpi:
                tprint(f"[fuxi] run {i+1}/{args.runs}, elapsed {elapsed:.6f} s")
        if use_mpi:
            all_times = comm.gather(run_times, root=0)
            if rank == 0:
                for r in range(args.runs):
                    t = [all_times[k][r] for k in range(size)]
                    mean_t, std_t = float(np.mean(t)), float(np.std(t))
                    tprint(f"[fuxi] run {r+1}/{args.runs}: times(s)={t}, mean={mean_t:.6f}, std={std_t:.6f}")


if __name__ == "__main__":
    main()
