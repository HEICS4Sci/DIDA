#!/usr/bin/env python3
"""
Merge per-process binary files (.bin) produced by the DIDA_KP Fortran branch
into standard NetCDF (.nc) files that are equivalent to the original PnetCDF output.

Path conventions (both supported):
  Legacy (flat):
    leftkf_output_nc_to_bin/ambfield_{case}_{sceneid}_{NLONxNLAT}_{date}_pid{NNNNNN}.bin
  New (hierarchical, by time step + ckpt-style tree):
    leftkf_output_nc_to_bin/ambfield_{case}_{sceneid}_{NLONxNLAT}_{date}/d_XXX/d_YYY/.../rank_NNNNNNNN.bin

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
    python bin_to_nc.py <bin_dir> [--out-dir DIR]
"""

import os
import sys
import glob
import struct
import argparse
from collections import defaultdict

import numpy as np
from netCDF4 import Dataset

DOUBLE_VARS = {"q"}


def _should_use_double(vname):
    """Match Fortran must_use_double: q and its spread variants use float64."""
    base = vname.replace("spread_b_", "").replace("spread_a_", "")
    return base in DOUBLE_VARS


def parse_header(fpath):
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


def discover_groups(bin_dir):
    """
    Scan bin_dir and group files. Supports:
    - Legacy: *_pid*.bin in flat directory
    - New: prefix_date/d_XXX/.../rank_NNNNNNNN.bin (hierarchical tree from da_bin_get_hier_path)
    Returns dict: base_name -> sorted list of file paths.
    """
    groups = defaultdict(list)

    # Legacy: flat *_pid*.bin
    for fpath in glob.glob(os.path.join(bin_dir, "*_pid*.bin")):
        basename = os.path.basename(fpath)
        idx = basename.rfind("_pid")
        if idx < 0:
            continue
        group_key = basename[:idx]
        groups[group_key].append(fpath)

    # New: hierarchical prefix_date/d_*/.../rank_*.bin (tree from da_output.F90)
    if os.path.isdir(bin_dir):
        for entry in sorted(os.listdir(bin_dir)):
            subdir = os.path.join(bin_dir, entry)
            if not os.path.isdir(subdir):
                continue
            if not (entry.startswith("ambfield_") or entry.startswith("axbfield_")):
                continue
            for root, _, files in os.walk(subdir):
                for f in files:
                    if f.startswith("rank_") and f.endswith(".bin"):
                        groups[entry].append(os.path.join(root, f))

    for key in groups:
        groups[key].sort(key=_rank_from_path)
    return dict(groups)


def merge_and_write_nc(files, read_func, out_path):
    header0 = parse_header(files[0])
    nlon = header0["num_lon_out"]
    nlat = header0["num_lat_out"]
    nlev = header0["num_lev_out"]
    da_2d = header0["da_2d_num"]
    da_3d = header0["da_3d_num"]

    data_2d_0, data_3d_0 = read_func(files[0], header0)

    global_2d = {k: np.full((nlon, nlat), np.nan, dtype=np.float32) for k in data_2d_0}
    global_3d = {
        k: np.full((nlon, nlat, nlev), np.nan, dtype=np.float32) for k in data_3d_0
    }

    def _fill(hdr, d2, d3):
        ls = hdr["lonids_out"] - 1
        le = hdr["lonide_out"]
        ts = hdr["latids_out"] - 1
        te = hdr["latide_out"]
        for k, v in d2.items():
            global_2d[k][ls:le, ts:te] = v
        for k, v in d3.items():
            global_3d[k][ls:le, ts:te, :] = v

    _fill(header0, data_2d_0, data_3d_0)

    for fpath in files[1:]:
        hdr = parse_header(fpath)
        d2, d3 = read_func(fpath, hdr)
        _fill(hdr, d2, d3)

    ds = Dataset(out_path, "w", format="NETCDF3_64BIT_OFFSET")
    ds.setncattr("da_2d_num", int(da_2d))
    ds.setncattr("da_3d_num", int(da_3d))
    ds.setncattr("output_num_lev", int(nlev))

    ds.createDimension("lon", nlon)
    ds.createDimension("lat", nlat)
    ds.createDimension("lev", nlev)

    for k, v in global_2d.items():
        nc_dtype = "f8" if _should_use_double(k) else "f4"
        arr = v.T  # (nlon, nlat) -> (nlat, nlon)
        if nc_dtype == "f8":
            arr = arr.astype(np.float64)
        nc_var = ds.createVariable(k, nc_dtype, ("lat", "lon"))
        nc_var[:] = arr

    for k, v in global_3d.items():
        nc_dtype = "f8" if _should_use_double(k) else "f4"
        arr = v.transpose((2, 1, 0))  # (nlon, nlat, nlev) -> (nlev, nlat, nlon)
        if nc_dtype == "f8":
            arr = arr.astype(np.float64)
        nc_var = ds.createVariable(k, nc_dtype, ("lev", "lat", "lon"))
        nc_var[:] = arr

    ds.close()
    print(f"Written: {out_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Merge per-process .bin files into NetCDF"
    )
    parser.add_argument("bin_dir", help="Path to leftkf_output_nc_to_bin/ directory")
    parser.add_argument(
        "--out-dir", default=None,
        help="Output directory for NC files (default: parent of bin_dir)"
    )
    args = parser.parse_args()

    out_dir = args.out_dir
    if out_dir is None:
        out_dir = os.path.dirname(os.path.normpath(args.bin_dir))
        if not out_dir:
            out_dir = "."

    groups = discover_groups(args.bin_dir)
    if not groups:
        print(f"[WARNING] No bin files (*_pid*.bin or rank_*.bin) found in {args.bin_dir}", file=sys.stderr)
        sys.exit(1)

    for base_name, files in sorted(groups.items()):
        if base_name.startswith("ambfield"):
            read_func = read_amb_data
        elif base_name.startswith("axbfield"):
            read_func = read_axb_data
        else:
            print(f"[WARNING] Unknown prefix for group '{base_name}', skipping", file=sys.stderr)
            continue

        nc_name = base_name + ".nc"
        out_path = os.path.join(out_dir, nc_name)
        print(f"Merging {len(files)} files for group: {base_name}")
        merge_and_write_nc(files, read_func, out_path)


if __name__ == "__main__":
    main()
