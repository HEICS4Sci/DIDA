"""
Fengwu 本地推理测试：与 my_test.py 共用分辨率与模型配置，用于验证模型加载与推理。
不改 MCT，仅单进程或 MPI 多进程跑若干次前向，打印耗时。
"""
import os
import sys
import argparse
import time
from collections import OrderedDict

import numpy as np
import torch

sys.path.append("../exptest/fengwu-lite")
sys.path.append("../../")

# ---------- 分辨率：与 my_test.py 一致，改这里切换 25km / 100km ----------
RESOLUTION = "100km"  # 或 "100km"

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


def get_resolution_config(resolution: str):
    resolution = resolution.strip().lower()
    if resolution in ("25km", "25"):
        return "25km", RESOLUTION_CONFIG["25km"]
    if resolution in ("100km", "100", "128x256", "128*256"):
        return "100km", RESOLUTION_CONFIG["100km"]
    raise ValueError(f"不支持的分辨率: {resolution}，请使用 25km 或 100km")


RESOLUTION_NAME, CFG = get_resolution_config(RESOLUTION)
lev_num = 69
lat_num = CFG["lat_num"]
lon_num = CFG["lon_num"]

if RESOLUTION_NAME == "25km":
    from networks.transformer import LGUnet_all
else:
    from networks.transformer_128x256 import LGUnet_all


def normalization(field, mean, std):
    return (field - mean) / std


def denormalization(field, mean, std):
    return field * std + mean


def load_model_and_stats():
    """与 my_test.model_init 一致的加载逻辑（无 MCT/rank 分支）。"""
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

    if os.path.exists(model_checkpoint):
        checkpoint_dict = torch.load(model_checkpoint, map_location=torch.device("cpu"))
        if checkpoint_dict is not None and "model" in checkpoint_dict:
            checkpoint_model = checkpoint_dict["model"].copy()
            checkpoint_model.pop("max_logvar", None)
            checkpoint_model.pop("min_logvar", None)
        else:
            checkpoint_model = checkpoint_dict
        new_state_dict = OrderedDict()
        for k, v in checkpoint_model.items():
            name = k[7:] if k[:6] == "module" else k
            new_state_dict[name] = v
        model.load_state_dict(new_state_dict)
    else:
        print("warning: checkpoint not found, using random weights", flush=True)

    model.to("cpu")
    model.eval()
    return model, mean, std


def parse_args():
    p = argparse.ArgumentParser(description="Fengwu 本地推理测试（与 my_test 同配置）")
    p.add_argument("--no_mpi", action="store_true", help="单进程运行，不启用 MPI")
    p.add_argument("--runs", type=int, default=3, help="推理次数")
    return p.parse_args()


def main():
    args = parse_args()
    use_mpi = not args.no_mpi

    print(f"resolution={RESOLUTION_NAME}, grid={lat_num}x{lon_num}, torch threads={torch.get_num_threads()}", flush=True)
    print(f"use_mpi={use_mpi}", flush=True)

    if use_mpi:
        import mpi4py.MPI as MPI
        comm = MPI.COMM_WORLD
        rank = comm.Get_rank()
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
        print(f"Rank {rank} received shape: {ipt_npy.shape}", flush=True)
    else:
        ipt_npy = np.random.rand(lev_num, lat_num, lon_num).astype(np.float32)

    print("loading model...", flush=True)
    model, mean, std = load_model_and_stats()
    print("model loaded.", flush=True)

    ipt_npy = normalization(field=ipt_npy, mean=mean, std=std)
    ipt_npy = np.expand_dims(ipt_npy, 0).astype(np.float32)
    ipt = torch.tensor(ipt_npy)

    for i in range(args.runs):
        print("start inference...", flush=True)
        start = time.perf_counter()
        with torch.no_grad():
            opt = model(ipt)
        elapsed = time.perf_counter() - start
        print(f"[fengwu] run {i+1}/{args.runs}, elapsed {elapsed:.6f} s", flush=True)

    # 可选：取前 69 维并反归一化，与 my_test 输出一致
    # out = opt[:, :69].numpy()
    # out = denormalization(field=out, mean=mean, std=std)


if __name__ == "__main__":
    main()
