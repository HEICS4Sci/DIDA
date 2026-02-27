# -*- coding: utf-8 -*-
"""
Python 封装：调用 data/DIDA/DA/perlin 对应的 C 库（libperlin）生成 Perlin 球面噪声集合。

C 接口（perlin_sphere.c）:
  void generate_members_(
    float* input_field,     // [num_lev * num_lat * num_lon]，C 连续，按 (lev, lat, lon)
    float* std_field,       // 同上
    float* output_bundles,  // [num_members * num_lev * num_lat * num_lon]
    int num_members, int num_lev, int num_lon, int num_lat,
    int octaves, float persistence, float amplitude, float stretch, int task_id
  )

使用方式：
  - 方案 A：将 LIB/perlin 编译为 libperlin.so，本模块用 ctypes 加载并调用。
  - 方案 B：通过 subprocess 调用独立可执行文件（未实现）。
"""

from __future__ import annotations

import os
import sys
from typing import Optional, Tuple

import numpy as np


def _load_libperlin(so_path: Optional[str] = None):
    """加载 libperlin.so；若未找到则返回 None。"""
    if so_path and os.path.isfile(so_path):
        try:
            import ctypes
            return ctypes.CDLL(so_path)
        except OSError:
            pass
    # 常见安装路径
    for name in ["libperlin.so", "perlin.so"]:
        try:
            import ctypes
            return ctypes.CDLL(name)
        except OSError:
            continue
    return None


def generate_members_py(
    input_field: np.ndarray,
    std_field: np.ndarray,
    num_members: int,
    num_lev: int,
    num_lon: int,
    num_lat: int,
    octaves: int = 3,
    persistence: float = 0.5,
    amplitude: float = 0.2,
    stretch: float = 1.0,
    task_id: int = 0,
    lib_path: Optional[str] = None,
) -> np.ndarray:
    """
    调用 C 库 generate_members_ 生成集合成员。

    数组布局（C 连续）：
      input_field, std_field: (num_lev, num_lat, num_lon)，展平为 (num_lev*num_lat*num_lon,)
      output_bundles: (num_members, num_lev, num_lat, num_lon)，展平为 (num_members*num_lev*num_lat*num_lon,)

    Returns
    -------
    output_bundles : np.ndarray, shape (num_members, num_lev, num_lat, num_lon), dtype float32
    """
    grid_per_lev = num_lat * num_lon
    size_in = num_lev * grid_per_lev
    size_out = num_members * num_lev * grid_per_lev

    input_field = np.ascontiguousarray(input_field.astype(np.float32).ravel())
    std_field = np.ascontiguousarray(std_field.astype(np.float32).ravel())
    if input_field.size != size_in or std_field.size != size_in:
        raise ValueError(
            f"input_field/std_field size {input_field.size} != {size_in} (num_lev*num_lat*num_lon)"
        )

    lib = _load_libperlin(lib_path)
    if lib is None:
        raise NotImplementedError(
            "libperlin.so 未找到。请将 LIB/perlin 编译为共享库并设置 LD_LIBRARY_PATH 或传入 lib_path。"
        )

    import ctypes
    # C 签名
    lib.generate_members_.argtypes = [
        np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_float,
        ctypes.c_float,
        ctypes.c_float,
        ctypes.c_int,
    ]
    lib.generate_members_.restype = None

    output_bundles = np.empty(size_out, dtype=np.float32, order="C")
    lib.generate_members_(
        input_field,
        std_field,
        output_bundles,
        num_members,
        num_lev,
        num_lon,
        num_lat,
        octaves,
        persistence,
        amplitude,
        stretch,
        task_id,
    )
    return output_bundles.reshape(num_members, num_lev, num_lat, num_lon)


def expand_std_profile_1d_to_3d(
    perlin_std_profile: np.ndarray,
    num_lon: int,
    num_lat: int,
) -> np.ndarray:
    """将 1D 标准差剖面 (num_lev,) 扩展为 3D (num_lev, num_lat, num_lon)，同一层所有格点同值。"""
    num_lev = perlin_std_profile.size
    std_3d = np.empty((num_lev, num_lat, num_lon), dtype=np.float32, order="C")
    for k in range(num_lev):
        std_3d[k, :, :] = perlin_std_profile[k]
    return std_3d
