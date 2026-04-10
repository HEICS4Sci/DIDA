#!/usr/bin/env python3
"""
Merge per-process binary files (.bin) produced by the DIDA_KP Fortran branch
into standard NetCDF (.nc) files that are equivalent to the original PnetCDF output.

Directory structure (new flat layout):
  letkf_output_nc_to_bin/
    ambfield_{case}_{scene}_{lon}x{lat}/    <-- group dir, NO timestamp
      d_XXX/.../rank_NNNNNNNN_TIMESTAMP.bin  <-- timestamp in filename

Legacy layout (auto-detected, still supported):
  letkf_output_nc_to_bin/
    ambfield_{case}_{scene}_{lon}x{lat}_{TIMESTAMP}/  <-- timestamp in dir name
      d_XXX/.../rank_NNNNNNNN.bin                      <-- no timestamp in filename

Binary file layout (per process, stream / no record markers):
  Header:
    5 x int32  : num_lon_out, num_lat_out, num_lev_out, da_2d_num, da_3d_num
    N x 20-byte: variable name list  (N = da_2d_num + da_3d_num, fixed-width ASCII)
    4 x int32  : lonids_out, lonide_out, latids_out, latide_out  (1-based Fortran indices)
  Data (all float32, Fortran column-major order):
    AMB files  -- for each 2d var: increment(lon_loc, lat_loc)
                  for each 3d var: increment(lon_loc, lat_loc, lev)
    AXB files  -- for each 2d var: axb, spread_b, spread_a  (each lon_loc x lat_loc)
                  for each 3d var: axb, spread_b, spread_a  (each lon_loc x lat_loc x lev)

Usage:
    Single-process (login node):
        python bin_to_nc.py <bin_dir> [--out-dir DIR]
    Multi-process (MPI, via mpirun):
        mpirun -n N python bin_to_nc.py <bin_dir> [--out-dir DIR]
"""

import os
import sys
import re
import struct
import argparse
import time
from collections import defaultdict
from contextlib import contextmanager

# --------------------------------------------------------------------------- #
# Filename parsing helpers
# --------------------------------------------------------------------------- #
_RE_NEW_FMT = re.compile(r'^rank_(\d{8})_(\d{12})\.bin$')
_RE_OLD_FMT = re.compile(r'^rank_(\d{8})\.bin$')
_RE_LEGACY_FMT = re.compile(r'^.*_pid(\d+)\.bin$')


def _parse_bin_filename(basename):
    """
    Extract (rank, timestamp_or_None) from a bin filename.

    New format:   rank_00000001_201801010600.bin  -> (1, '201801010600')
    Old format:   rank_00000001.bin               -> (1, None)
    Legacy:       _pid000001.bin                  -> (1, None)
    """
    m = _RE_NEW_FMT.match(basename)
    if m:
        return int(m.group(1)), m.group(2)
    m = _RE_OLD_FMT.match(basename)
    if m:
        return int(m.group(1)), None
    m = _RE_LEGACY_FMT.match(basename)
    if m:
        return int(m.group(1)), None
    return None, None


def _rank_from_path(fpath):
    """Extract rank integer for sorting."""
    rank, _ = _parse_bin_filename(os.path.basename(fpath))
    return rank if rank is not None else 0


_RE_DIR_TIMESTAMP = re.compile(r'^(?:ambfield|axbfield)_.+_(\d{12})$')


def _extract_dir_timestamp(group_name):
    """
    For legacy layout, extract the 12-digit timestamp suffix from group dir name.
    Returns timestamp string or None.
    """
    m = _RE_DIR_TIMESTAMP.match(group_name)
    return m.group(1) if m else None


def _strip_dir_timestamp(group_name):
    """
    Strip trailing _TIMESTAMP from legacy group name to get the base group key.
    If no timestamp suffix, return as-is.
    """
    m = _RE_DIR_TIMESTAMP.match(group_name)
    if m:
        ts = m.group(1)
        return group_name[:-(len(ts) + 1)]  # remove '_TIMESTAMP'
    return group_name


# --------------------------------------------------------------------------- #
# --count-only: lightweight work-unit count (no MPI, no numpy)
# --------------------------------------------------------------------------- #
if "--count-only" in sys.argv:
    _p = argparse.ArgumentParser()
    _p.add_argument("bin_dir", help="Path to letkf_output_nc_to_bin/ directory")
    _p.add_argument("--count-only", action="store_true")
    _a = _p.parse_args()
    _count = 0
    if os.path.isdir(_a.bin_dir):
        for _e in sorted(os.listdir(_a.bin_dir)):
            _sd = os.path.join(_a.bin_dir, _e)
            if not os.path.isdir(_sd):
                continue
            if not (_e.startswith("ambfield_") or _e.startswith("axbfield_")):
                continue
            timestamps = set()
            for _root, _, _files in os.walk(_sd):
                for _f in _files:
                    _, ts = _parse_bin_filename(_f)
                    if ts is not None:
                        timestamps.add(ts)
            if timestamps:
                _count += len(timestamps)
            else:
                _count += 1
    print(_count)
    sys.exit(0)

import numpy as np
from netCDF4 import Dataset

print("[TRACE] before mpi4py import", flush=True)

try:
    from mpi4py import MPI
    _comm = MPI.COMM_WORLD
    _mpi_rank = _comm.Get_rank()
    _mpi_size = _comm.Get_size()
    _use_mpi = _mpi_size > 1
    print(f"[TRACE] MPI init done rank={_mpi_rank}/{_mpi_size}", flush=True)
except (ImportError, RuntimeError):
    _comm = None
    _mpi_rank = 0
    _mpi_size = 1
    _use_mpi = False

# --- timing instrumentation ---
_TIMINGS = []
_TIMING_ENABLED = os.environ.get("BIN_TO_NC_TIMING", "0").lower() not in ("0", "false", "no", "off", "")


@contextmanager
def _timed(label):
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
    if not _TIMINGS or not _TIMING_ENABLED:
        return
    agg = defaultdict(lambda: [0.0, 0])
    for label, elapsed in _TIMINGS:
        agg[label][0] += elapsed
        agg[label][1] += 1

    rows = []
    total = sum(v[0] for v in agg.values())
    for label, (s, n) in agg.items():
        rows.append((s, n, label))
    rows.sort(reverse=True)

    print("\n" + "=" * 72)
    print("[timing summary] (set BIN_TO_NC_TIMING=1 to enable)")
    print(f"  total: {total:.3f}s, entries: {len(_TIMINGS)}, labels: {len(rows)}")
    print("-" * 72)
    for s, n, label in rows:
        pct = 100.0 * s / total if total > 0 else 0.0
        avg = s / n if n else 0.0
        print(f"  {label:<34} {s:>9.3f}s  ({pct:>5.1f}%)  n={n:<6} avg={avg:.4f}s")
    print("=" * 72)


DOUBLE_VARS = {"q"}


def _should_use_double(vname):
    base = vname.replace("spread_b_", "").replace("spread_a_", "")
    return base in DOUBLE_VARS


# --------------------------------------------------------------------------- #
# Binary I/O
# --------------------------------------------------------------------------- #
def parse_header(fpath):
    with _timed("parse_header"):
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
    with _timed("read_amb_data"):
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
    with _timed("read_axb_data"):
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


# --------------------------------------------------------------------------- #
# Work-unit discovery (single scan, cached)
# --------------------------------------------------------------------------- #
def discover_work_units(bin_dir):
    """
    Single-pass directory scan. Returns a sorted list of work units:
      [(nc_basename, group_dir, [file_paths_sorted_by_rank]), ...]

    Adaptive: auto-detects new flat layout (timestamp in filename) vs.
    legacy layout (timestamp in directory name).
    """
    if not os.path.isdir(bin_dir):
        return []

    group_dirs = sorted(
        e for e in os.listdir(bin_dir)
        if os.path.isdir(os.path.join(bin_dir, e))
        and (e.startswith("ambfield_") or e.startswith("axbfield_"))
    )

    work_units = []

    for gdir in group_dirs:
        gpath = os.path.join(bin_dir, gdir)

        files_by_ts = defaultdict(list)
        for root, _, fnames in os.walk(gpath):
            for fn in fnames:
                rank, ts = _parse_bin_filename(fn)
                if rank is None:
                    continue
                fpath = os.path.join(root, fn)
                if ts is not None:
                    files_by_ts[ts].append(fpath)
                else:
                    files_by_ts[""].append(fpath)

        if not files_by_ts:
            continue

        for ts in sorted(files_by_ts.keys()):
            flist = sorted(files_by_ts[ts], key=_rank_from_path)
            if ts:
                nc_basename = f"{gdir}_{ts}.nc"
            else:
                dir_ts = _extract_dir_timestamp(gdir)
                if dir_ts:
                    nc_basename = f"{gdir}.nc"
                else:
                    nc_basename = f"{gdir}.nc"
            work_units.append((nc_basename, gdir, flist))

    return work_units


# --------------------------------------------------------------------------- #
# Merge & write NetCDF
# --------------------------------------------------------------------------- #
def merge_and_write_nc(files, read_func, out_path):
    _pf = lambda msg: print(f"[TRACE] {msg}", flush=True)
    _pf("merge: parse_header")
    with _timed("merge_and_write_nc: full pipeline"):
        header0 = parse_header(files[0])
    _pf("merge: read first file")
    nlon = header0["num_lon_out"]
    nlat = header0["num_lat_out"]
    nlev = header0["num_lev_out"]
    da_2d = header0["da_2d_num"]
    da_3d = header0["da_3d_num"]

    data_2d_0, data_3d_0 = read_func(files[0], header0)

    with _timed("alloc: global arrays"):
        global_2d = {k: np.full((nlon, nlat), np.nan, dtype=np.float32) for k in data_2d_0}
        global_3d = {
            k: np.full((nlon, nlat, nlev), np.nan, dtype=np.float32) for k in data_3d_0
        }

    def _fill(hdr, d2, d3):
        ls = hdr["lonids_out"] - 1
        le = hdr["lonide_out"]
        ts = hdr["latids_out"] - 1
        te = hdr["latide_out"]
        with _timed("fill: global array slice"):
            for k, v in d2.items():
                global_2d[k][ls:le, ts:te] = v
            for k, v in d3.items():
                global_3d[k][ls:le, ts:te, :] = v

    _fill(header0, data_2d_0, data_3d_0)

    _pf(f"merge: merging {len(files)-1} remaining files")
    with _timed("merge: iterate remaining ranks"):
        for fpath in files[1:]:
            hdr = parse_header(fpath)
            d2, d3 = read_func(fpath, hdr)
            _fill(hdr, d2, d3)

    _pf(f"merge: writing nc to {out_path}")
    with _timed("write_nc: create + write"):
        ds = Dataset(out_path, "w", format="NETCDF4")
        ds.set_fill_off()
        try:
            ds.setncattr("da_2d_num", int(da_2d))
            ds.setncattr("da_3d_num", int(da_3d))
            ds.setncattr("output_num_lev", int(nlev))

            ds.createDimension("lon", nlon)
            ds.createDimension("lat", nlat)
            ds.createDimension("lev", nlev)

            vars_2d_ref = {}
            vars_3d_ref = {}

            with _timed("write_nc: define variables"):
                for k in global_2d.keys():
                    nc_dtype = "f8" if _should_use_double(k) else "f4"
                    vars_2d_ref[k] = ds.createVariable(k, nc_dtype, ("lat", "lon"), fill_value=False)
                for k in global_3d.keys():
                    nc_dtype = "f8" if _should_use_double(k) else "f4"
                    vars_3d_ref[k] = ds.createVariable(k, nc_dtype, ("lev", "lat", "lon"), fill_value=False)

            with _timed("write_nc: write 2D data"):
                for k, v in global_2d.items():
                    arr = v.T
                    if _should_use_double(k):
                        arr = arr.astype(np.float64)
                    vars_2d_ref[k][:] = arr

            with _timed("write_nc: write 3D data"):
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


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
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
        help="Only print number of work units (handled above, before MPI init)"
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

        with _timed("main: discover_work_units"):
            all_units = discover_work_units(args.bin_dir)
        _pf(f"discover done: {len(all_units)} work units (group x timestamp)")

        if len(all_units) == 0:
            if not _use_mpi or _mpi_rank == 0:
                print(f"[WARNING] No work units found in {args.bin_dir}", file=sys.stderr)
            sys.exit(1)

        my_units = [all_units[i] for i in range(len(all_units)) if i % _mpi_size == _mpi_rank]
        _pf(f"my_units: {len(my_units)} work units to process")

        for idx, (nc_basename, gdir, files) in enumerate(my_units):
            _pf(f"unit {idx+1}/{len(my_units)}: {nc_basename} ({len(files)} files) start")

            if gdir.startswith("ambfield"):
                read_func = read_amb_data
            elif gdir.startswith("axbfield"):
                read_func = read_axb_data
            else:
                if _mpi_rank == 0:
                    print(f"[WARNING] Unknown prefix for group '{gdir}', skipping", file=sys.stderr)
                continue

            out_path = os.path.join(out_dir, nc_basename)
            if os.path.exists(out_path):
                if _use_mpi:
                    print(f"[rank {_mpi_rank}] Skip (nc exists): {nc_basename}", flush=True)
                else:
                    print(f"Skip (nc exists): {nc_basename}")
                continue

            if _use_mpi:
                print(f"[rank {_mpi_rank}] Merging {len(files)} files -> {nc_basename}", flush=True)
            else:
                print(f"Merging {len(files)} files -> {nc_basename}")

            _pf(f"merge_and_write_nc start: {nc_basename}")
            merge_and_write_nc(files, read_func, out_path)
            _pf(f"merge_and_write_nc done: {nc_basename}")

        if _use_mpi:
            _pf("entering barrier")
            _comm.barrier()
            _pf("barrier done")
            if _mpi_rank == 0:
                print(f"[INFO] bin_to_nc MPI finished: {_mpi_size} processes, {len(all_units)} work units", flush=True)

    finally:
        if not _use_mpi or _mpi_rank == 0:
            _print_timings()


if __name__ == "__main__":
    print("[TRACE] bin_to_nc_begin", flush=True)
    main()
