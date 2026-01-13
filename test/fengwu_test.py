import argparse
import os
import torch
import sys

sys.path.append("./exptest/fengwu-lite")
sys.path.append("./../")
from utils.builder import ConfigBuilder
import utils.misc as utils
from collections import OrderedDict
import yaml
from utils.logger import get_logger
import copy
from networks.transformer import LGUnet_all
from utils.metrics import MetricsRecorder
import gc
import time

import numpy as np


def normalization(field, mean, std):
    return (field - mean) / std


def denormalization(field, mean, std):
    return field * std + mean


# from python_mct.PyMCTWorld import MCTWorldInit
# from python_mct.PySegmentMap import MapInit
# from python_mct.PyRouter import RouterInit
# from python_mct.PyAttrVect import AttrVectInit
# from python_mct.PyTransfer import PyMCTRecv, PyMCTSend
# use_mpi = True

print("torch threads:", torch.get_num_threads())

use_mpi = True
print(f"use_mpi={use_mpi}")
if use_mpi:
    import mpi4py.MPI as MPI

    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()

    if rank == 0:
        ipt_npy = np.random.rand(69, 721, 1440).astype(np.float32)
        shape = ipt_npy.shape
    else:
        ipt_npy = None
        shape = None

    # 先广播形状信息
    print("MPI: start bcast")
    shape = comm.bcast(shape, root=0)
    print("MPI: end bcast")

    # 所有进程准备接收缓冲区（初始化空数组）
    if rank != 0:
        ipt_npy = np.empty(shape, dtype=np.float32)

    # 广播数据（ipt_npy的内存布局是连续的，np.ndarray可直接广播）
    comm.Bcast(ipt_npy, root=0)
    print(f"Rank {rank} received array shape: {ipt_npy.shape}")
else:
    ipt_npy = np.random.rand(69, 721, 1440).astype(np.float32)
    # ipt_npy = np.load(
    #     "/ddnstor/xuewei/jiaqilong/era5/13level/2018-01-01-00:00:00.npy"
    # ).astype(np.float32)
mean_npy_path = "./exptest/fengwu-lite/configs/fengwu_mean.npy"
std_npy_path = "./exptest/fengwu-lite/configs/fengwu_std.npy"
mean = np.load(mean_npy_path)
std = np.load(std_npy_path)
ipt_npy = normalization(field=ipt_npy, mean=mean, std=std)
ipt_npy = np.expand_dims(ipt_npy, 0).astype(np.float32)
ipt = torch.tensor(ipt_npy)

print("start loading model...", flush=True)
model_checkpoint = os.path.join(
    "./exptest/fengwu-lite", "configs", "checkpoint_withoutreplaybuff_1inp.pth"
)
model = LGUnet_all(
    img_size=[721, 1440],
    patch_size=[3, 2],
    stride=[2, 2],
    in_chans=69,
    out_chans=138,
    enc_depths=[2, 2, 2],
    enc_heads=[3, 6, 6],
    lg_depths=[4, 4, 4],
    lg_heads=[6, 6, 6],
    inchans_list=[4, 13, 13, 13, 13, 13],
    outchans_list=[8, 26, 26, 26, 26, 26],
    enc_dim=96,
    embed_dim=1152,
    window_size=[6, 12],
    Weather_T=1,
    drop_path=0.0,
    use_checkpoint=True,
    inp_length=1,
    use_mlp=False,
)
print("model loaded!", flush=True)
# model = torch.compile(model) # Just add this line

for _ in range(3):
    print("start inference...", flush=True)
    start_time = time.perf_counter()
    with torch.no_grad():
        opt = model(ipt)
    end_time = time.perf_counter()
    print(
        f"[fengwu] elapsed {end_time - start_time:.6f} s",
        flush=True,
    )
