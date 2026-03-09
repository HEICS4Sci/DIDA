#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DIDA/DA 内存占用计算脚本

按 memory_static_analysis.md §4 分类（简式）：
  M_初始化   = 5×num_grids×B
  M_局部格点 ≈ 6(ens+1)×local_grids×B
  M_观测     ≈ ens×O×B×da_nmax + ((ens+5)B+12)M
  M_LETKF计算 ≈ 6×ens²×B + 2×ens×M×B
  M_输出     = local_grids×B ( + num_grids×B [bin输出] )
  M_通信_GT  = 2×ens×local_grids×B + num_grids×B [GT IO]  （简式）
  或文档 2.4.2 详式：3×local×dnn_max×ens×B + num_grids_coupler×nc_mem×B

实际运行常比公式估计高约 1.5–2×（栈、库、双精度、未列项等），可用 --scale 修正。
"""

import argparse
import re
from typing import Optional

GB = 1024 ** 3


def _parse_namelist_int(path, key):
    """从 Fortran namelist 中解析单个整数（取第一个匹配）。"""
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()
    # 支持 key = val 或 key= val，val 为整数或第一个整数
    pat = re.compile(r"\b" + re.escape(key) + r"\s*=\s*([^,\s/]+)", re.IGNORECASE)
    m = pat.search(text)
    if not m:
        return None
    val = m.group(1).strip()
    # 支持 1, 1, 1 取第一个
    if "," in val:
        val = val.split(",")[0].strip()
    try:
        return int(val)
    except ValueError:
        return None


def _parse_namelist_int_list(path, key):
    """解析 namelist 中的整数列表（跨行、逗号分隔）。"""
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()
    pat = re.compile(r"\b" + re.escape(key) + r"\s*=\s*([\d\s,.*]+?)(?=\s*\w+\s*=|\s*/\s*|\Z)", re.DOTALL | re.IGNORECASE)
    m = pat.search(text)
    if not m:
        return None
    raw = m.group(1)
    # 展开 16*1, 137*0 这种重复
    out = []
    for part in re.split(r"[, \n]+", raw):
        part = part.strip()
        if not part or part == "/":
            continue
        if "*" in part:
            n, v = part.split("*", 1)
            out.extend([int(v.strip())] * int(n.strip()))
        else:
            try:
                out.append(int(part))
            except ValueError:
                pass
    return out if out else None


def parse_namelist_for_mem(path):
    """从 namelists.input 解析计算内存所需参数，返回可传给 calc_mem_parts 的 dict。"""
    num_lon = _parse_namelist_int(path, "num_lon")
    num_lat = _parse_namelist_int(path, "num_lat")
    num_lev = _parse_namelist_int(path, "num_lev")
    if num_lon is None or num_lat is None or num_lev is None:
        raise SystemExit(f"在 {path} 中未找到 num_lon/num_lat/num_lev")
    num_grids = num_lon * num_lat * num_lev

    svr = _parse_namelist_int(path, "svr_ensemble")
    da_grp = _parse_namelist_int(path, "da_group")
    dnn_lev = _parse_namelist_int_list(path, "dnn_var_lev")
    is_da = _parse_namelist_int_list(path, "is_da_var")

    ens = svr if svr is not None else 16
    n_procs = da_grp if da_grp is not None else 16
    if dnn_lev and is_da and len(is_da) >= len(dnn_lev):
        da_nmax = sum(l for i, l in zip(is_da, dnn_lev) if i == 1)
        dnn_max = sum(dnn_lev)
    else:
        da_nmax = 65
        dnn_max = 69

    m = re.search(r"da_nc_enabled\s*=\s*\.(\w+)", open(path, encoding="utf-8", errors="ignore").read(), re.IGNORECASE)
    nc_enabled = m is None or m.group(1).lower() != "false"
    da_grp_num = _parse_namelist_int(path, "da_group_num")
    nc_mem = (da_grp_num or 1) if nc_enabled else 0

    return {
        "num_grids": num_grids,
        "n_procs": n_procs,
        "ens": ens,
        "da_nmax": da_nmax,
        "dnn_max": dnn_max,
        "num_lev": num_lev,
        "nc_mem": nc_mem,
        "num_lon": num_lon,
        "num_lat": num_lat,
    }


def calc_mem_parts(
    num_grids: int,
    n_procs: int,
    ens: int,
    M: int,
    O: int,
    da_nmax: int,
    B: int = 4,
    include_gt_io: bool = True,
    include_bin_out: bool = True,
    dnn_max: Optional[int] = None,
    num_lev: Optional[int] = None,
    nc_mem: int = 0,
):
    """
    按文档六类计算各部分内存（字节），返回 (parts_dict, M_overall_bytes)。
    若提供 dnn_max 与 num_lev，M_通信_GT 用文档 2.4.2 详式（含 dnn_max、num_grids_coupler）。
    """
    local_grids = num_grids / n_procs

    # M_初始化 = 5×num_grids×B
    M_初始化 = 5 * num_grids * B

    # M_局部格点 ≈ 6(ens+1)×local_grids×B
    M_局部格点 = 6 * (ens + 1) * local_grids * B

    # M_观测 ≈ ens×O×B×da_nmax + ((ens+5)B+12)M
    M_观测 = ens * O * B * da_nmax + ((ens + 5) * B + 12) * M

    # M_LETKF计算 ≈ 6×ens²×B + 2×ens×M×B
    M_LETKF计算 = 6 * (ens ** 2) * B + 2 * ens * M * B

    # M_输出 = local_grids×B ( + num_grids×B [bin输出] )
    M_输出 = local_grids * B + (num_grids * B if include_bin_out else 0)

    # M_通信_GT：简式 2×ens×local_grids×B + num_grids×B；详式含 dnn_max
    if dnn_max is not None and num_lev is not None and num_lev > 0:
        num_grids_coupler = (num_grids // num_lev) * dnn_max
        # 文档 2.4.2: 2×local×dnn_max×ens×B + [nc_mem>0: + num_grids_coupler×nc_mem×B + local×dnn_max×ens×B]
        M_通信_GT = 2 * ens * local_grids * dnn_max * B
        if include_gt_io and nc_mem > 0:
            M_通信_GT += num_grids_coupler * nc_mem * B + ens * local_grids * dnn_max * B
        elif include_gt_io:
            M_通信_GT += num_grids * B  # 简式 fallback
    else:
        M_通信_GT = 2 * ens * local_grids * B + (num_grids * B if include_gt_io else 0)

    parts = {
        "M_初始化": M_初始化,
        "M_局部格点": M_局部格点,
        "M_观测": M_观测,
        "M_LETKF计算": M_LETKF计算,
        "M_输出": M_输出,
        "M_通信_GT": M_通信_GT,
    }
    M_overall_bytes = sum(parts.values())
    return parts, M_overall_bytes


def main():
    parser = argparse.ArgumentParser(
        description="DIDA/DA 总内存占用计算 (GB)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--num_grids", "-g", type=int, help="全局格点数 (num_lon×num_lat×num_lev)")
    parser.add_argument("--n_procs", "-p", type=int, help="进程数 (DA 进程数，如 da_group)")
    parser.add_argument("--ens", "-e", type=int, help="集合成员数 (svr_ensemble)")
    parser.add_argument("--M", "-m", type=int, default=102400, help="观测数组上界 (MAX_OBS)")
    parser.add_argument("--O", type=int, default=80000, help="进程局地化半径内观测数")
    parser.add_argument("--da_nmax", "-n", type=int, help="同化变量层数之和 (is_da_var=1 的 dnn_var_lev 之和)")
    parser.add_argument("--B", "-b", type=int, default=4, help="单元素字节数 (real(4)=4)")
    parser.add_argument("--no-gt-io", action="store_true", help="不包含 GT IO 项 (num_grids*B)")
    parser.add_argument("--no-bin-out", action="store_true", help="不包含 bin输出 项 (num_grids*B)")
    parser.add_argument("--bytes", action="store_true", help="输出字节数而非 GB")
    parser.add_argument("--scale", type=float, default=1.0, help="经验缩放系数（实测常为 1.5–2×，如 --scale 2 将 4GB 估为 8GB）")
    parser.add_argument("--from-namelist", metavar="FILE", help="从 namelists.input 解析 num_grids/n_procs/ens/da_nmax/dnn_max 等")
    parser.add_argument("--dnn-max", type=int, help="DNN 变量层数之和，用于 M_通信_GT 详式（与 --num-lev 同时给出时生效）")
    parser.add_argument("--num-lev", type=int, help="垂直层数 num_lev，与 --dnn-max 一起用于 GT 详式")
    parser.add_argument("--nc-mem", type=int, default=0, help="本进程 NC 成员数 (nc_mem)，GT 详式用")

    args = parser.parse_args()

    if args.from_namelist:
        try:
            nm = parse_namelist_for_mem(args.from_namelist)
            args.num_grids = args.num_grids or nm["num_grids"]
            args.n_procs = args.n_procs or nm["n_procs"]
            args.ens = args.ens or nm["ens"]
            args.da_nmax = args.da_nmax or nm["da_nmax"]
            if getattr(args, "dnn_max", None) is None:
                args.dnn_max = nm["dnn_max"]
            if getattr(args, "num_lev", None) is None:
                args.num_lev = nm["num_lev"]
            args.nc_mem = getattr(args, "nc_mem", None) or nm["nc_mem"]
        except Exception as e:
            parser.error(f"解析 namelist 失败: {e}")

    if args.num_grids is None or args.n_procs is None or args.ens is None or args.da_nmax is None:
        parser.error("请提供 --num_grids, --n_procs, --ens, --da_nmax，或使用 --from-namelist FILE")

    if args.n_procs <= 0:
        parser.error("--n_procs 必须 > 0")
    if args.ens <= 0:
        parser.error("--ens 必须 > 0")

    dnn_max = getattr(args, "dnn_max", None)
    num_lev = getattr(args, "num_lev", None)
    nc_mem = getattr(args, "nc_mem", 0)

    parts, M_overall_bytes = calc_mem_parts(
        num_grids=args.num_grids,
        n_procs=args.n_procs,
        ens=args.ens,
        M=args.M,
        O=args.O,
        da_nmax=args.da_nmax,
        B=args.B,
        include_gt_io=not args.no_gt_io,
        include_bin_out=not args.no_bin_out,
        dnn_max=dnn_max,
        num_lev=num_lev,
        nc_mem=nc_mem,
    )

    local_grids = args.num_grids / args.n_procs
    print(f"local_grids = {local_grids:.0f}")
    if args.scale != 1.0:
        print(f"scale       = {args.scale} (经验系数)")
    print()
    if args.bytes:
        for name, val in parts.items():
            print(f"  {name:14} = {int(val):>12} bytes")
        total_raw = int(M_overall_bytes)
        total_scaled = int(M_overall_bytes * args.scale)
        print(f"  {'M_overall':14} = {total_raw:>12} bytes")
        if args.scale != 1.0:
            print(f"  {'M_overall(×scale)':14} = {total_scaled:>12} bytes")
    else:
        for name, val in parts.items():
            print(f"  {name:14} = {val / GB:>10.4f} GB")
        print(f"  {'M_overall':14} = {M_overall_bytes / GB:>10.4f} GB")
        if args.scale != 1.0:
            print(f"  {'M_overall(×scale)':14} = {M_overall_bytes * args.scale / GB:>10.4f} GB")


if __name__ == "__main__":
    main()
