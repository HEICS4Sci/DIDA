# -*- coding: utf-8 -*-
"""
初值成员生成：在线 Perlin（Fortran libperlin.so）/ 离线读 .bin，供 fengwu.py 等调用。

- 在线 Perlin：通过 libperlin.so（C+Fortran+flogger/string）调用 Fortran generate_members_main。
- 初值入口：initial_members(env, send_router, send_vec, ...) 根据 init_from_nn / online_perlin_enabled
  执行在线 Perlin 或离线读 .bin，并发送（对应 Fortran nn_send_to_letkf(9002)）。
"""

from __future__ import annotations

import os
import re
import sys
from datetime import datetime
from typing import Optional

import numpy as np

# 由 initial_members(..., python_verbose=...) 传入，与 fengwu.PYTHON_VERBOSE 一致；False 时 _tprint 不输出
_python_verbose = True


def _tprint(msg: str, *, flush: bool = True) -> None:
    if not _python_verbose:
        return
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S.%f")
    print(f"[{ts}] [nn_init_members] {msg}", flush=flush)


def _load_libperlin_fortran(so_path: Optional[str] = None):
    """加载 libperlin.so（C+Fortran+flogger/string，含 generate_members_main_c），供 Python 直接调 Fortran。"""
    import ctypes
    candidates = []
    load_errors = []
    if so_path:
        if os.path.isfile(so_path):
            candidates.append(so_path)
        base = os.path.dirname(so_path)
        candidates.append(os.path.join(base, "libperlin.so"))
        candidates.append(os.path.join(base, "perlin.so"))
    for name in ["libperlin.so", "perlin.so"]:
        candidates.append(name)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    for _up in ["", "..", "../..", "../../.."]:
        _root = os.path.normpath(os.path.join(script_dir, _up))
        candidates.append(os.path.join(_root, "build", "libperlin.so"))
        candidates.append(os.path.join(_root, "build", "DA", "utils", "libperlin.so"))
        candidates.append(os.path.join(_root, "build", "DA", "perlin", "libperlin.so"))
    for path in candidates:
        if os.path.isfile(path):
            try:
                return ctypes.CDLL(path), load_errors, candidates
            except OSError as e:
                load_errors.append((path, str(e)))
                continue
    return None, load_errors, candidates


def _initial_members_online_perlin(env, lib_path: Optional[str] = None) -> np.ndarray:
    """在线 Perlin：加载 libperlin.so，直接调用 Fortran generate_members_main_c，返回 (1,lev,lat,lon) float64。"""
    import ctypes
    lib, load_errors, candidates = _load_libperlin_fortran(lib_path)
    if lib is None:
        detail = ""
        if load_errors:
            first_path, first_err = load_errors[0]
            detail = (
                f" 首个加载失败路径: {first_path}; "
                f"dlopen错误: {first_err}。"
            )
        else:
            # 没有文件命中时给出有限候选，便于快速排查路径
            preview = ", ".join(candidates[:5])
            detail = f" 已尝试候选(前5): {preview}。"
        raise RuntimeError(
            "未找到 libperlin.so。请在 DIDA 根目录 cmake && make，"
            "将 build 或 build/DA/perlin 加入 LD_LIBRARY_PATH 或传入 lib_path。"
            + detail
        )
    try:
        fn = lib.generate_members_main_c
    except AttributeError:
        raise RuntimeError("libperlin.so 中未找到 generate_members_main_c 符号。")
    input_base = env.init_root_path
    if input_base.endswith(".bin"):
        input_base = os.path.dirname(input_base)
    path_bytes = input_base.encode("utf-8")[:1024]
    path_buf = ctypes.create_string_buffer(1024)
    path_buf.value = path_bytes
    path_len = len(path_bytes)
    num_grids = env.lev_num * env.lat_num * env.lon_num
    counts = np.array(env.perlin_member_counts[: env.num_members_files], dtype=np.int32, order="C")
    profile = np.ascontiguousarray(
        env.perlin_std_profile.astype(np.float32).ravel()[: env.lev_num]
    )
    output = np.empty(num_grids, dtype=np.float32, order="C")
    fn.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_char),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_float,
        ctypes.c_float,
        ctypes.c_float,
        np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,  # seed_perturb: 0=不扰动, 1=启用 seed 扰动
        np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags="C_CONTIGUOUS"),
        ctypes.c_int,  # log_verbose: 0=不打印(Python用), 1=打印
    ]
    fn.restype = None
    fn(
        env.svr_ensemble,
        env.num_members_files,
        path_buf,
        path_len,
        env.octaves,
        ctypes.c_float(env.persistence),
        ctypes.c_float(env.amplitude),
        ctypes.c_float(env.stretch),
        counts,
        env.num_members_files,
        profile,
        env.lev_num,
        env.lon_num,
        env.lat_num,
        env.lev_num,
        num_grids,
        env.new_comm.py2f(),
        1 if getattr(env, "perlin_seed_perturb", False) else 0,  # seed_perturb
        output,
        0,  # log_verbose=0 不打印
    )
    return output.astype(np.float64).reshape(1, env.lev_num, env.lat_num, env.lon_num)


def _initial_members_offline(env) -> np.ndarray:
    """离线初值：从 init_root_path 读本 rank 对应的一个 .bin 文件。
    路径为文件时，按文件名模式生成：如 exp1_0.bin -> exp1_{rank}.bin，exp25_0.bin -> exp25_{rank}.bin。
    层数用 env.lev_num，与 MCT send_vec 大小一致；初值文件须为 lev_num*lat_num*lon_num 浮点数。
    """
    rank = env.new_comm_rank
    base = env.init_root_path.strip().strip("'\"")
    if base.endswith(".bin"):
        base_dir = os.path.dirname(base)
        basename = os.path.basename(base)
        # 匹配 xxx_数字.bin，替换数字为 rank，如 exp1_0.bin -> exp1_5.bin
        m = re.match(r"^(.+)_\d+\.bin$", basename)
        if not m:
            raise ValueError(
                f"init_root_path 文件名须为 前缀_数字.bin 形式，例如 exp1_0.bin、exp25_0.bin，当前: {basename}"
            )
        path = os.path.join(base_dir, f"{m.group(1)}_{rank}.bin")
    else:
        path = os.path.join(base, f"20171217_336_{rank}.bin")
    if not os.path.isfile(path):
        raise FileNotFoundError(f"初值文件不存在: {path}")
    n = env.lev_num * env.lat_num * env.lon_num
    data = np.fromfile(path, dtype=np.float32, count=n)
    if data.size != n:
        raise ValueError(f"初值文件大小不符: {path} 期望 {n} (lev_num*lat_num*lon_num={env.lev_num}*{env.lat_num}*{env.lon_num})")
    data = data.reshape(1, env.lev_num, env.lat_num, env.lon_num)
    return data.astype(np.float64)


def initial_members(
    env, send_router, send_vec, lib_path: Optional[str] = None, python_verbose: bool = True
) -> None:
    """
    初值阶段：init_from_nn 为 True 时由本进程提供初值（在线 Perlin 或离线读），
    填充 send_vec 并发送（对应 Fortran 的 nn_send_to_letkf(9002)）。
    仅在有成员的 rank 上执行（group_rank % gather_cyc == 0 且 inf_mem > 0）。
    python_verbose：是否打印，由调用方传入（如 fengwu.PYTHON_VERBOSE），不读 namelist。
    报错时调用 MPI_Abort 终止所有进程。
    """
    import mpi4py.MPI as MPI
    from python_mct.PyTransfer import PyMCTSend

    global _python_verbose
    _python_verbose = python_verbose
    if not env.init_from_nn:
        return
    if env.group_rank % env.gather_cyc != 0 or env.inf_mem <= 0:
        return
    try:
        _tprint(
            f"online_perlin={env.online_perlin_enabled}, local_rank={env.new_comm_rank}",
        )
        if env.online_perlin_enabled:
            result = _initial_members_online_perlin(env, lib_path=lib_path)
        else:
            result = _initial_members_offline(env)
        result = np.transpose(result, (0, 2, 3, 1))
        send_vec.importRAttr("val", result.ravel().astype(np.float64))
        _tprint("MCT send to letkf")
        PyMCTSend(send_router, send_vec)
    except Exception as e:
        _tprint(f"initial_members 报错: {e}", flush=True)
        sys.stderr.write(f"[init_members] {e}\n")
        sys.stderr.flush()
        MPI.COMM_WORLD.Abort(1)
