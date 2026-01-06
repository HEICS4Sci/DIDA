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
import numpy as np
from utils.logger import get_logger
import copy
from networks.transformer import LGUnet_all
from utils.metrics import MetricsRecorder
import gc
import time
import mpi4py.MPI as MPI

comm = MPI.COMM_WORLD
comm_rank = comm.Get_rank()
comm_size = comm.Get_size()

print("torch threads:", torch.get_num_threads())

model_checkpoint = os.path.join(
    "./exptest/fengwu-lite", "configs", "checkpoint_withoutreplaybuff_1inp.pth"
)
mean_npy_path = "./exptest/fengwu-lite/configs/fengwu_mean.npy"
std_npy_path = "./exptest/fengwu-lite/configs/fengwu_std.npy"
# model = None
print("start loading model...", flush=True)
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
mean = np.load(mean_npy_path)
std = np.load(std_npy_path)
print("model loaded!", flush=True)


def normalization(field, mean, std):
    return (field - mean) / std


def denormalization(field, mean, std):
    return field * std + mean


# ipt_npy = np.load(
#     "/ddnstor/xuewei/jiaqilong/era5/13level/2018-01-01-00:00:00.npy"
# ).astype(np.float32)
ipt_npy = np.random.rand(69, 721, 1440).astype(np.float32)
ipt_npy = normalization(field=ipt_npy, mean=mean, std=std)
ipt_npy = np.expand_dims(ipt_npy, 0).astype(np.float32)
print(ipt_npy.shape)
ipt = torch.tensor(ipt_npy)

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
