#!/usr/bin/env python3
"""
Merge per-process binary files (.bin) produced by the DIDA_KP Fortran branch
into standard NetCDF (.nc) files that are equivalent to the original PnetCDF output.

Path convention:
  letkf_output_nc_to_bin/ 下的一级目录名即为 group，其下所有 rank_*.bin 属于该组。
  例: letkf_output_nc_to_bin/ambfield_xxx/d_XXX/.../rank_NNNNNNNN.bin

Binary file layout (per process, stream / no record markers):
  Header:
    5 x int32  : num_lon_out, num_lat_out, num_lev_out, da_2d_num, da_3d_num
    N x 20-byte: variable name list  (N = da_2d_num + da_3d_num, fixed-width ASCII)
    4 x int32  : lonids_out, lonide_out, latids_out, latide_out  (1-based Fortran indices)
  Data (all float32, Fortran column-major order):
    AMB files  — for each 2d var: increment(lon_loc, lat_loc)
                 for each 3d var: increment(lon_loc, lat_loc, lev)
    AXB files  — for each 2d var: axb, spread_b, spread_a  (each lon_loc x lat_loc)
                 for each 3d var: axb, spread_b, spread_a  (each lon_loc x lat_loc x lev)

Usage:
    Single-process (login node):
        python bin_to_nc.py <bin_dir> [--out-dir DIR]
    Multi-process (MPI, via mpirun):
        mpirun -n N python bin_to_nc.py <bin_dir> [--out-dir DIR]
"""

import os
import sys
import struct
import argparse
import time
from collections import defaultdict
from contextlib import contextmanager

# --count-only 必须在导入 mpi4py 之前处理，否则登录节点会触发 MPI/UCX 初始化错误
if "--count-only" in sys.argv:
    _p = argparse.ArgumentParser()
    _p.add_argument("bin_dir", help="Path to leftkf_output_nc_to_bin/ directory")
    _p.add_argument("--count-only", action="store_true")
    _a = _p.parse_args()
    _count = 0
    # 一级目录即 group
    if os.path.isdir(_a.bin_dir):
        for _e in os.listdir(_a.bin_dir):
            _sd = os.path.join(_a.bin_dir, _e)
            if os.path.isdir(_sd) and (_e.startswith("ambfield_") or _e.startswith("axbfield_")):
                _count += 1
    print(_count)
    sys.exit(0)

import numpy as np
from netCDF4 import Dataset

# 诊断：若看到此行但无 bin_to_nc_begin，则卡在 MPI_Init
print("[TRACE] before mpi4py import", flush=True)

# MPI 支持：参考 vv_nc.py，每个进程处理部分 group
try:
    from mpi4py import MPI
    _comm = MPI.COMM_WORLD
    _mpi_rank = _comm.Get_rank()
    _mpi_size = _comm.Get_size()
    _use_mpi = _mpi_size > 1
    print(f"[TRACE] MPI init done rank={_mpi_rank}/{_mpi_size}", flush=True)
except (ImportError, RuntimeError):
    # ImportError: mpi4py 未安装；RuntimeError: MPI 库不可用（如登录节点）
    _comm = None
    _mpi_rank = 0
    _mpi_size = 1
    _use_mpi = False

# --- 计时插桩 ---
_TIMINGS = []
_TIMING_ENABLED = os.environ.get("BIN_TO_NC_TIMING", "0").lower() not in ("0", "false", "no", "off", "")


@contextmanager
def _timed(label):
    """上下文管理器：记录 label 的耗时（秒）"""
    if not _TIMING_ENABLED:
        yield
        return
    t0 = time.perf_counter()
    try:
        yield
    finally:
        elapsed = time.perf_counter() - t0
        _TIMINGS.append((label, elapsed))


def _print_timings():
    """打印所有计时结果"""
    if not _TIMINGS or not _TIMING_ENABLED:
        return
    agg = defaultdict(lambda: [0.0, 0])  # label -> [sum_seconds, count]
    for label, elapsed in _TIMINGS:
        agg[label][0] += elapsed
        agg[label][1] += 1

    rows = []
    total = sum(v[0] for v in agg.values())
    for label, (s, n) in agg.items():
        rows.append((s, n, label))
    rows.sort(reverse=True)

    print("\n" + "=" * 72)
    print("[计时统计]（设置环境变量 BIN_TO_NC_TIMING=1 开启）")
    print(f"  总计: {total:.3f}s, 计时条目: {len(_TIMINGS)}, 聚合标签: {len(rows)}")
    print("-" * 72)
    for s, n, label in rows:
        pct = 100.0 * s / total if total > 0 else 0.0
        avg = s / n if n else 0.0
        print(f"  {label:<34} {s:>9.3f}s  ({pct:>5.1f}%)  n={n:<6} avg={avg:.4f}s")
    print("=" * 72)


DOUBLE_VARS = {"q"}


def _should_use_double(vname):
    """Match Fortran must_use_double: q and its spread variants use float64."""
    base = vname.replace("spread_b_", "").replace("spread_a_", "")
    return base in DOUBLE_VARS


def parse_header(fpath):
    with _timed("parse_header: 读取并解析头"):
        with open(fpath, "rb") as f:
            dims = struct.unpack("<5i", f.read(20))
            num_lon_out, num_lat_out, num_lev_out, da_2d_num, da_3d_num = dims

            n_vars = da_2d_num + da_3d_num
            raw_names = f.read(n_vars * 20)
            var_names = []
            for i in range(n_vars):
                chunk = raw_names[i * 20 : (i + 1) * 20]
                var_names.append(chunk.replace(b"\x00", b" ").decode("ascii").strip())

            local = struct.unpack("<4i", f.read(16))
            lonids_out, lonide_out, latids_out, latide_out = local

            header_size = f.tell()

    return {
        "num_lon_out": num_lon_out,
        "num_lat_out": num_lat_out,
        "num_lev_out": num_lev_out,
        "da_2d_num": da_2d_num,
        "da_3d_num": da_3d_num,
        "var_names": var_names,
        "lonids_out": lonids_out,
        "lonide_out": lonide_out,
        "latids_out": latids_out,
        "latide_out": latide_out,
        "header_size": header_size,
    }


def _local_shape(header):
    nx = header["lonide_out"] - header["lonids_out"] + 1
    ny = header["latide_out"] - header["latids_out"] + 1
    return nx, ny


def read_amb_data(fpath, header):
    nx, ny = _local_shape(header)
    nlev = header["num_lev_out"]
    da_2d = header["da_2d_num"]
    da_3d = header["da_3d_num"]

    data_2d, data_3d = {}, {}
    with _timed("read_amb_data: 读bin并reshape"):
        with open(fpath, "rb") as f:
            f.seek(header["header_size"])
            for i in range(da_2d):
                raw = np.frombuffer(f.read(nx * ny * 4), dtype="<f4")
                data_2d[header["var_names"][i]] = raw.reshape((nx, ny), order="F")
            for i in range(da_3d):
                raw = np.frombuffer(f.read(nx * ny * nlev * 4), dtype="<f4")
                data_3d[header["var_names"][da_2d + i]] = raw.reshape(
                    (nx, ny, nlev), order="F"
                )
    return data_2d, data_3d


def read_axb_data(fpath, header):
    nx, ny = _local_shape(header)
    nlev = header["num_lev_out"]
    da_2d = header["da_2d_num"]
    da_3d = header["da_3d_num"]

    data_2d, data_3d = {}, {}
    with _timed("read_axb_data: 读bin并reshape"):
        with open(fpath, "rb") as f:
            f.seek(header["header_size"])
            for i in range(da_2d):
                vname = header["var_names"][i]
                for prefix in ("", "spread_b_", "spread_a_"):
                    raw = np.frombuffer(f.read(nx * ny * 4), dtype="<f4")
                    data_2d[prefix + vname] = raw.reshape((nx, ny), order="F")
            for i in range(da_3d):
                vname = header["var_names"][da_2d + i]
                for prefix in ("", "spread_b_", "spread_a_"):
                    raw = np.frombuffer(f.read(nx * ny * nlev * 4), dtype="<f4")
                    data_3d[prefix + vname] = raw.reshape((nx, ny, nlev), order="F")
    return data_2d, data_3d


def _rank_from_path(fpath):
    """Extract rank from filename for sorting. Legacy: _pid000001.bin, New: rank_00000001.bin"""
    basename = os.path.basename(fpath)
    if "_pid" in basename:
        s = basename.split("_pid")[1].replace(".bin", "")
        return int(s)
    if basename.startswith("rank_") and basename.endswith(".bin"):
        return int(basename[5:-4])
    return 0


def list_groups(bin_dir):
    """
    一级目录名即 group。返回排序后的 group 名称列表。
    各进程独立调用，无通信。
    """
    if not os.path.isdir(bin_dir):
        return []
    names = [
        e for e in sorted(os.listdir(bin_dir))
        if os.path.isdir(os.path.join(bin_dir, e))
        and (e.startswith("ambfield_") or e.startswith("axbfield_"))
    ]
    return names


def discover_files_for_group(bin_dir, group_name):
    """
    获取单个 group 目录下所有 rank_*.bin 文件（递归，排序后）。
    """
    files = []
    subdir = os.path.join(bin_dir, group_name)
    if os.path.isdir(subdir):
        for root, _, fs in os.walk(subdir):
            for f in fs:
                if f.startswith("rank_") and f.endswith(".bin"):
                    files.append(os.path.join(root, f))
    files.sort(key=_rank_from_path)
    return files


def merge_and_write_nc(files, read_func, out_path):
    _pf = lambda msg: print(f"[TRACE] {msg}", flush=True)
    _pf(f"merge: parse_header")
    with _timed("merge_and_write_nc: 全流程(单组)"):
        header0 = parse_header(files[0])
    _pf(f"merge: read first file")
    nlon = header0["num_lon_out"]
    nlat = header0["num_lat_out"]
    nlev = header0["num_lev_out"]
    da_2d = header0["da_2d_num"]
    da_3d = header0["da_3d_num"]

    data_2d_0, data_3d_0 = read_func(files[0], header0)

    with _timed("alloc: 全局数组初始化"):
        global_2d = {k: np.full((nlon, nlat), np.nan, dtype=np.float32) for k in data_2d_0}
        global_3d = {
            k: np.full((nlon, nlat, nlev), np.nan, dtype=np.float32) for k in data_3d_0
        }

    def _fill(hdr, d2, d3):
        ls = hdr["lonids_out"] - 1
        le = hdr["lonide_out"]
        ts = hdr["latids_out"] - 1
        te = hdr["latide_out"]
        with _timed("fill: 写入全局数组切片"):
            for k, v in d2.items():
                global_2d[k][ls:le, ts:te] = v
            for k, v in d3.items():
                global_3d[k][ls:le, ts:te, :] = v

    _fill(header0, data_2d_0, data_3d_0)

    _pf(f"merge: merging {len(files)-1} remaining files")
    with _timed("merge: 遍历其余rank并合并"):
        for fpath in files[1:]:
            hdr = parse_header(fpath)
            d2, d3 = read_func(fpath, hdr)
            _fill(hdr, d2, d3)

    _pf(f"merge: writing nc to {out_path}")
    with _timed("write_nc: 创建文件+写变量"):
        ds = Dataset(out_path, "w", format="NETCDF4")
        
        # 【核心优化 1】全局关闭预填充，避免无用的磁盘 I/O
        ds.set_fill_off()
        
        try:
            ds.setncattr("da_2d_num", int(da_2d))
            ds.setncattr("da_3d_num", int(da_3d))
            ds.setncattr("output_num_lev", int(nlev))

            ds.createDimension("lon", nlon)
            ds.createDimension("lat", nlat)
            ds.createDimension("lev", nlev)

            # 引用字典，用于保存创建好的变量引用
            vars_2d_ref = {}
            vars_3d_ref = {}

            # --- 阶段 A：集中定义所有变量（停留在 Define Mode） ---
            with _timed("write_nc: 集中定义所有变量"):
                for k in global_2d.keys():
                    nc_dtype = "f8" if _should_use_double(k) else "f4"
                    # 【核心优化 2】强制 fill_value=False
                    vars_2d_ref[k] = ds.createVariable(k, nc_dtype, ("lat", "lon"), fill_value=False)

                for k in global_3d.keys():
                    nc_dtype = "f8" if _should_use_double(k) else "f4"
                    # 【核心优化 2】强制 fill_value=False
                    vars_3d_ref[k] = ds.createVariable(k, nc_dtype, ("lev", "lat", "lon"), fill_value=False)

            # --- 阶段 B：集中写入所有数据（一次性切入 Data Mode） ---
            with _timed("write_nc: 集中写入 2D 数据"):
                for k, v in global_2d.items():
                    arr = v.T
                    if _should_use_double(k):
                        arr = arr.astype(np.float64)
                    vars_2d_ref[k][:] = arr
            
            with _timed("write_nc: 集中写入 3D 数据"):
                for k, v in global_3d.items():
                    with _timed("3d: transpose_and_astype"):
                        arr = v.transpose((2, 1, 0))
                        if _should_use_double(k):
                            arr = arr.astype(np.float64)
                    with _timed("3d: assign"):
                        vars_3d_ref[k][:] = arr

        finally:
            ds.close()
    print(f"Written: {out_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Merge per-process .bin files into NetCDF"
    )
    parser.add_argument("bin_dir", help="Path to letkf_output_nc_to_bin/ directory")
    parser.add_argument(
        "--out-dir", default=None,
        help="Output directory for NC files (default: parent of bin_dir)"
    )
    parser.add_argument(
        "--count-only", action="store_true",
        help="Only discover groups and print count (for run.py to set MPI process count)"
    )
    args = parser.parse_args()

    out_dir = args.out_dir
    if out_dir is None:
        out_dir = os.path.dirname(os.path.normpath(args.bin_dir))
        if not out_dir:
            out_dir = "."

    try:
        _pf = lambda msg: print(f"[TRACE rank{_mpi_rank}] {msg}", flush=True)
        _pf("main: start")
        # 各进程独立：一级目录即 group，排序后按 rank 选取
        with _timed("main: list_groups"):
            group_names = list_groups(args.bin_dir)
        _pf(f"list_groups done: {len(group_names)} groups")
        my_names = [group_names[i] for i in range(len(group_names)) if i % _mpi_size == _mpi_rank]
        _pf(f"my_names: {len(my_names)} groups to process")
        my_items = []
        for name in my_names:
            _pf(f"discover_files_for_group: {name} ...")
            files = discover_files_for_group(args.bin_dir, name)
            _pf(f"discover_files_for_group: {name} -> {len(files)} files")
            if files:
                my_items.append((name, files))
        _pf(f"discover_files done: {len(my_items)} groups with files")

        if len(group_names) == 0:
            if not _use_mpi or _mpi_rank == 0:
                print(f"[WARNING] No group directories (ambfield_*/axbfield_*) found in {args.bin_dir}", file=sys.stderr)
            sys.exit(1)

        for idx, (base_name, files) in enumerate(my_items):
            _pf(f"group {idx+1}/{len(my_items)}: {base_name} ({len(files)} files) start")
            if base_name.startswith("ambfield"):
                read_func = read_amb_data
            elif base_name.startswith("axbfield"):
                read_func = read_axb_data
            else:
                if _mpi_rank == 0:
                    print(f"[WARNING] Unknown prefix for group '{base_name}', skipping", file=sys.stderr)
                continue

            nc_name = base_name + ".nc"
            out_path = os.path.join(out_dir, nc_name)
            if os.path.exists(out_path):
                if _use_mpi:
                    print(f"[rank {_mpi_rank}] Skip (nc exists): {base_name}", flush=True)
                else:
                    print(f"Skip (nc exists): {base_name}")
                continue
            if _use_mpi:
                print(f"[rank {_mpi_rank}] Merging {len(files)} files for group: {base_name}", flush=True)
            else:
                print(f"Merging {len(files)} files for group: {base_name}")
            _pf(f"merge_and_write_nc start: {base_name}")
            merge_and_write_nc(files, read_func, out_path)
            _pf(f"merge_and_write_nc done: {base_name}")

        if _use_mpi:
            _pf("entering barrier")
            _comm.barrier()
            _pf("barrier done")
            if _mpi_rank == 0:
                print(f"[INFO] bin_to_nc MPI finished: {_mpi_size} processes", flush=True)

    finally:
        if not _use_mpi or _mpi_rank == 0:
            _print_timings()


if __name__ == "__main__":
    print("[TRACE] bin_to_nc_begin", flush=True)
    main()