#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
DIDA/DA 内存占用计算脚本

按 memory_static_analysis.md §4 分类；从 namelist 可读 comm_middleware、online_perlin_enabled、
da_nc_enabled，并选择 MCT/GT、Perlin 在线/离线、输出 NC/Bin 对应分支计算。
  M_初始化：按 online_perlin_enabled 与 nc_mem 分支（2.1）
  M_输出：   da_nc_enabled=.true. 为 NC（local_grids×B），.false. 为 Bin（+ num_grids_coupler×B）
  M_通信：   comm_middleware='mct' 用 M_通信_MCT 公式，'gt' 用 M_通信_GT（2.4）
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


def _parse_namelist_str(path, key):
    """从 Fortran namelist 中解析 quoted 字符串，如 comm_middleware = 'gtc'。"""
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()
    # 匹配 key = 'val' 或 key = "val"
    pat = re.compile(r"\b" + re.escape(key) + r"\s*=\s*['\"]([^'\"]*)['\"]", re.IGNORECASE)
    m = pat.search(text)
    if not m:
        return None
    return m.group(1).strip().lower()


def _parse_namelist_bool(path, key):
    """从 Fortran namelist 中解析 .true. / .false.，缺省为 None；忽略注释行（以 ! 开头）。"""
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()
    pat = re.compile(r"\b" + re.escape(key) + r"\s*=\s*\.(\w+)\.?", re.IGNORECASE)
    for m in pat.finditer(text):
        # 该匹配所在行若以 ! 开头则视为注释，跳过
        line_start = text.rfind("\n", 0, m.start()) + 1
        line = text[line_start : text.find("\n", m.start()) or len(text)].strip()
        if line.startswith("!"):
            continue
        return m.group(1).strip().lower() == "true"
    return None


def parse_namelist_for_mem(path):
    """从 namelists.input 解析计算内存所需参数，返回可传给 calc_mem_parts 的 dict。
    num_grids 按水平格点×垂直维度计，垂直维度用 ai_num_lev（或近似 num_lev×n_var），不用 namelist 的 num_lev。
    """
    num_lon = _parse_namelist_int(path, "num_lon")
    num_lat = _parse_namelist_int(path, "num_lat")
    num_lev = _parse_namelist_int(path, "num_lev")
    if num_lon is None or num_lat is None or num_lev is None:
        raise SystemExit(f"在 {path} 中未找到 num_lon/num_lat/num_lev")

    svr = _parse_namelist_int(path, "svr_ensemble")
    da_grp = _parse_namelist_int(path, "da_group")
    dnn_lev = _parse_namelist_int_list(path, "dnn_var_lev")
    is_da = _parse_namelist_int_list(path, "is_da_var")

    # 垂直维度：优先 ai_num_lev，否则近似为 num_lev * n_var（n_var = dnn 变量数）
    ai_num_lev = _parse_namelist_int(path, "ai_num_lev")
    n_var = len(dnn_lev) if dnn_lev else None
    if ai_num_lev is not None:
        num_grids_lev = ai_num_lev
    elif n_var is not None:
        num_grids_lev = num_lev * n_var
    else:
        num_grids_lev = num_lev
    num_grids = num_lon * num_lat * num_grids_lev

    ens = svr if svr is not None else 16
    n_procs = da_grp if da_grp is not None else 16
    if dnn_lev and is_da and len(is_da) >= len(dnn_lev):
        da_nmax = sum(l for i, l in zip(is_da, dnn_lev) if i == 1)
        dnn_max = sum(dnn_lev)
    else:
        da_nmax = 65
        dnn_max = 69

    # da_nc_enabled：.true. 为 NC 输出，.false. 为 Bin 输出；同时决定是否参与初值
    da_nc_enabled = _parse_namelist_bool(path, "da_nc_enabled")
    if da_nc_enabled is None:
        da_nc_enabled = True  # 缺省 NC
    nc_enabled = da_nc_enabled
    # nc_mem = 每进程持有的 NC 成员数：nc_sec = svr_ensemble // da_group，为 0 时所有进程 nc_mem=0
    nc_sec = (ens // n_procs) if (ens and n_procs) else 0
    nc_mem = nc_sec if nc_enabled else 0

    online_perlin_enabled = _parse_namelist_bool(path, "online_perlin_enabled")
    if online_perlin_enabled is None:
        online_perlin_enabled = False

    comm = _parse_namelist_str(path, "comm_middleware")
    # n_var = dnn_var_name 中变量个数，用于 M_MCT_buffer（AttrVect 实数属性数）
    n_var = len(dnn_lev) if dnn_lev else 10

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
        "ai_num_lev": ai_num_lev,
        "comm_middleware": comm,
        "online_perlin_enabled": online_perlin_enabled,
        "da_nc_enabled": da_nc_enabled,
        "n_var": n_var,
    }


def calc_mem_parts(
    num_grids: int,
    n_procs: int,
    ens: int,
    M: int,
    O: int,
    da_nmax: int,
    B: int = 4,
    *,
    B_MCT: Optional[int] = None,
    dnn_max: Optional[int] = None,
    num_lev: Optional[int] = None,
    nc_mem: int = 0,
    num_lon: Optional[int] = None,
    num_lat: Optional[int] = None,
    ai_num_lev: Optional[int] = None,
    n_var: int = 10,
    comm_middleware: Optional[str] = None,
    online_perlin_enabled: Optional[bool] = None,
    da_nc_enabled: Optional[bool] = None,
    include_gt_io: bool = True,
    include_bin_out: bool = True,
):
    """
    按 memory_static_analysis.md 分类计算各部分内存（字节），返回 (parts_dict, M_overall_bytes)。
    从 namelist 传入 comm_middleware、online_perlin_enabled、da_nc_enabled、num_lon、num_lat 时，
    按 MCT/GT、Perlin 在线/离线、输出 NC/Bin 选择对应分支；否则用兼容旧行为的默认。
    B：应用侧数组（recvdata、nn_data 等）单元素字节数，默认 4（单精度）。
    B_MCT：MCT 内部 buffer / AttrVect（DA_AV、DA_AV_N 等）单元素字节数，默认 8（双精度）；为 None 时与 B 相同（兼容旧行为）。
    """
    if B_MCT is None:
        B_MCT = B
    local_grids = num_grids / n_procs
    # local_2d = 单进程 2D 格点数（用于 da_data/data_to_svr/da_parallel 等按 2D 分解的数组）
    local_2d = (num_lon * num_lat / n_procs) if (num_lon and num_lat and n_procs) else None
    local_nlat_nlon = local_2d
    # num_grids_3d = num_lon×num_lat×ai_num_lev；缺 ai_num_lev 时用 num_lev
    num_grids_3d = (
        num_lon * num_lat * ai_num_lev
        if (num_lon and num_lat and ai_num_lev is not None)
        else (num_lon * num_lat * num_lev if (num_lon and num_lat and num_lev) else None)
    )
    num_grids_coupler = num_lon * num_lat * dnn_max if (num_lon and num_lat and dnn_max) else None
    local_grids_coupler = (local_nlat_nlon * dnn_max) if (local_nlat_nlon is not None and dnn_max) else None

    # ----- M_初始化：按 online_perlin_enabled 与 nc_mem 分支（文档 2.1） -----
    if online_perlin_enabled is not None and num_grids_coupler is not None and num_grids_3d is not None:
        if online_perlin_enabled:
            # Perlin 在线：num_grids_coupler×B + 2×num_grids×B；nc_mem>0 另加 nc_data+temp_data
            M_初始化 = num_grids_coupler * B + 2 * num_grids_3d * B
            if nc_mem > 0:
                M_初始化 += num_grids_coupler * nc_mem * B + num_grids_coupler * B
        elif nc_mem > 0:
            # 离线且 nc_mem>0：从 NC/Bin 读初值
            M_初始化 = num_grids_coupler * nc_mem * B + num_grids_coupler * B
        else:
            M_初始化 = 0
    else:
        # 兼容：无 namelist 分支时用简式
        M_初始化 = 5 * num_grids * B

    # M_局部格点：按插桩数组逐项（忽略 halo）；local_2d = local_nlat×local_nlon
    # da_data+result_data, da_data_mean+result_data_mean, spread_b+spread_a, data_to_svr+data_from_svr, xb+axb+xa+axa
    if local_2d is not None and dnn_max is not None:
        # 2×ens×da_nmax×local_2d + 2×da_nmax×local_2d + 2×da_nmax×local_2d + 2×ens×dnn_max×local_2d + 2×ens×da_nmax×local_2d + 2×da_nmax×local_2d
        M_局部格点 = (
            2 * ens * da_nmax * local_2d
            + 4 * da_nmax * local_2d
            + 2 * ens * dnn_max * local_2d
            + 2 * ens * da_nmax * local_2d
            + 2 * da_nmax * local_2d
        ) * B
    else:
        M_局部格点 = 6 * (ens + 1) * local_grids * B

    # M_观测 ≈ ens×O×B×da_nmax + ((ens+5)B+12)M
    M_观测 = ens * O * B * da_nmax + ((ens + 5) * B + 12) * M

    # M_LETKF计算 ≈ 6×ens²×B + 2×ens×M×B
    M_LETKF计算 = 6 * (ens ** 2) * B + 2 * ens * M * B

    # ----- M_输出：da_nc_enabled=.true. 为 NC（仅 local_grids×B），.false. 为 Bin（+ num_grids_coupler×B） -----
    if da_nc_enabled is not None:
        if da_nc_enabled:
            M_输出 = local_grids * B  # NC 输出
        else:
            M_输出 = local_grids * B + (
                (num_grids_coupler * B) if num_grids_coupler is not None else (num_grids * B)
            )  # Bin：rank0 有 bin_gather_buf
    else:
        M_输出 = local_grids * B + (num_grids * B if include_bin_out else 0)

    # ----- M_通信：comm_middleware='mct' 用 M_MCT_buffer（文档 2.4.1.2 合并），'gt' 用 M_通信_GT -----
    # 应用侧数组（recvdata/recv_nooverlap/nn_data/recv_ncdata）用 B（单精度）；MCT 内部/AttrVect 用 B_MCT（双精度）
    if comm_middleware == "mct":
        if (
            num_lev is not None
            and local_nlat_nlon is not None
            and num_lon is not None
            and num_lat is not None
            and dnn_max is not None
        ):
            # M_MCT_buffer = 应用(单精度 B) + MCT AttrVect(双精度 B_MCT)
            # recvdata+recv_nooverlap: 2×num_lev×local×ens×B;  DA_AV+DA_AV_N: 2×num_lev×local×ens×n_var×B_MCT
            # nn_data: ens×local×dnn_max×B;  DA_AV_NN: ens×local×dnn_max×B_MCT
            # recv_ncdata: nc_size×B;  NC_AV: nc_size×B_MCT (nc_mem>0)
            M_通信 = (
                2 * num_lev * local_nlat_nlon * ens * B
                + 2 * num_lev * local_nlat_nlon * ens * n_var * B_MCT
                + ens * local_nlat_nlon * dnn_max * B
                + ens * local_nlat_nlon * dnn_max * B_MCT
            )
            if nc_mem > 0 and num_grids_coupler is not None:
                M_通信 += nc_mem * num_lon * num_lat * dnn_max * B  # recv_ncdata
                M_通信 += nc_mem * num_lon * num_lat * dnn_max * B_MCT  # NC_AV
            comm_key = "M_MCT_buffer"
        else:
            M_通信 = 0
            comm_key = "M_MCT_buffer"
    elif comm_middleware == "gt":
        local_2d = local_nlat_nlon if local_nlat_nlon is not None else local_grids
        if dnn_max is not None and num_lev is not None and num_lev > 0 and num_grids_coupler is not None:
            # 文档 2.4.2：2×local_nlat×local_nlon×dnn_max×ens×B + [nc_mem>0: num_grids_coupler×nc_mem×B + local×dnn_max×ens×B]
            M_通信 = 2 * ens * local_2d * dnn_max * B
            if include_gt_io and nc_mem > 0:
                M_通信 += num_grids_coupler * nc_mem * B + ens * local_2d * dnn_max * B
            elif include_gt_io:
                M_通信 += (num_grids_3d or num_grids) * B
        else:
            M_通信 = 2 * ens * local_grids * B + ((num_grids_3d or num_grids) * B if include_gt_io else 0)
        comm_key = "M_通信_GT"
    else:
        # 未指定 comm_middleware：按 GT 公式
        if dnn_max is not None and num_lev is not None and num_lev > 0 and num_grids_coupler is not None:
            M_通信 = 2 * ens * local_grids * dnn_max * B
            if include_gt_io and nc_mem > 0:
                M_通信 += num_grids_coupler * nc_mem * B + ens * local_grids * dnn_max * B
            elif include_gt_io:
                M_通信 += num_grids * B
        else:
            M_通信 = 2 * ens * local_grids * B + (num_grids * B if include_gt_io else 0)
        comm_key = "M_通信_GT"

    parts = {
        "M_初始化": M_初始化,
        "M_局部格点": M_局部格点,
        "M_观测": M_观测,
        "M_LETKF计算": M_LETKF计算,
        "M_输出": M_输出,
        comm_key: M_通信,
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
    parser.add_argument("--B", "-b", type=int, default=4, help="应用侧数组单元素字节数 (recvdata 等 real(4)=4)")
    parser.add_argument("--B-mct", type=int, default=None, metavar="N", help="MCT 内部/AttrVect 单元素字节数 (双精度=8)；未指定时与 -b 相同")
    parser.add_argument("--no-gt-io", action="store_true", help="不包含 GT IO 项 (num_grids*B)")
    parser.add_argument("--no-bin-out", action="store_true", help="不包含 bin输出 项 (num_grids*B)")
    parser.add_argument("--bytes", action="store_true", help="输出字节数而非 GB")
    parser.add_argument("--from-namelist", metavar="FILE", help="从 namelists.input 解析 num_grids/n_procs/ens/da_nmax/dnn_max 等")
    parser.add_argument("--dnn-max", type=int, help="DNN 变量层数之和，用于 M_通信_GT 详式（与 --num-lev 同时给出时生效）")
    parser.add_argument("--num-lev", type=int, help="垂直层数 num_lev，与 --dnn-max 一起用于 GT 详式")
    parser.add_argument("--nc-mem", type=int, default=0, help="本进程 NC 成员数 (nc_mem)，GT 详式用")

    args = parser.parse_args()

    nm = None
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
            args.nc_mem = nm["nc_mem"]  # 固定为 parse 结果（nc_mem=1 when da_nc_enabled else 0）
            args._comm_middleware = nm.get("comm_middleware")
            args._online_perlin_enabled = nm.get("online_perlin_enabled")
            args._da_nc_enabled = nm.get("da_nc_enabled")
            args._num_lon = nm.get("num_lon")
            args._num_lat = nm.get("num_lat")
            args._ai_num_lev = nm.get("ai_num_lev")
            args._n_var = nm.get("n_var", 10)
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
    nc_mem = getattr(args, "nc_mem", 1)
    comm_middleware = getattr(args, "_comm_middleware", None)
    online_perlin = getattr(args, "_online_perlin_enabled", None)
    da_nc_enabled = getattr(args, "_da_nc_enabled", None)
    num_lon = getattr(args, "_num_lon", None)
    num_lat = getattr(args, "_num_lat", None)
    ai_num_lev = getattr(args, "_ai_num_lev", None)
    n_var = getattr(args, "_n_var", 10)

    # ---------- 打印参数来源与最终用于计算的参数 ----------
    print("# ========== 参数来源 ==========")
    if nm is not None:
        print("# 从 namelist 读取:")
        for k, v in sorted(nm.items()):
            print(f"#   {k} = {v}")
    else:
        print("# 从 namelist 读取: (未使用 --from-namelist)")

    B_mct = getattr(args, "B_mct", None)
    if B_mct is None and comm_middleware == "mct":
        B_mct = 8  # MCT 内部/AttrVect 默认双精度
    elif B_mct is None:
        B_mct = args.B
    cli_defaults = {"M": 102400, "O": 80000, "B": 4, "B_MCT": 8, "nc_mem": 0}
    print("# 命令行参数 (解析后):")
    print(f"#   num_grids={args.num_grids}, n_procs={args.n_procs}, ens={args.ens}, da_nmax={args.da_nmax}")
    print(f"#   M={args.M}, O={args.O}, B={args.B}, B_MCT={B_mct}, nc_mem={getattr(args, 'nc_mem', None)}")
    print(f"#   dnn_max={getattr(args, 'dnn_max', None)}, num_lev={getattr(args, 'num_lev', None)}")
    print(f"#   no_gt_io={args.no_gt_io}, no_bin_out={args.no_bin_out}, bytes={args.bytes}")
    print(f"#   from_namelist={args.from_namelist}")

    print("# 默认值 (未从 namelist/命令行提供时):")
    print(f"#   M={cli_defaults['M']}, O={cli_defaults['O']}, B={cli_defaults['B']}, B_MCT=8(仅 comm=mct 时)")
    print("#   include_gt_io=True, include_bin_out=True")
    print("#   (无 namelist 时) nc_mem=0; comm_middleware/online_perlin/da_nc/num_lon/num_lat/ai_num_lev 为 None")

    final_params = {
        "num_grids": args.num_grids,
        "n_procs": args.n_procs,
        "ens": args.ens,
        "M": args.M,
        "O": args.O,
        "da_nmax": args.da_nmax,
        "B": args.B,
        "B_MCT": B_mct,
        "dnn_max": dnn_max,
        "num_lev": num_lev,
        "nc_mem": nc_mem,
        "num_lon": num_lon,
        "num_lat": num_lat,
        "ai_num_lev": ai_num_lev,
        "n_var": n_var,
        "comm_middleware": comm_middleware,
        "online_perlin_enabled": online_perlin,
        "da_nc_enabled": da_nc_enabled,
        "include_gt_io": not args.no_gt_io,
        "include_bin_out": not args.no_bin_out,
    }
    print("# 最终用于计算的参数:")
    for k, v in sorted(final_params.items()):
        print(f"#   {k} = {v}")
    print("# ==============================")
    print()

    parts, M_overall_bytes = calc_mem_parts(
        num_grids=args.num_grids,
        n_procs=args.n_procs,
        ens=args.ens,
        M=args.M,
        O=args.O,
        da_nmax=args.da_nmax,
        B=args.B,
        B_MCT=B_mct,
        dnn_max=dnn_max,
        num_lev=num_lev,
        nc_mem=nc_mem,
        num_lon=num_lon,
        num_lat=num_lat,
        ai_num_lev=ai_num_lev,
        n_var=n_var,
        comm_middleware=comm_middleware,
        online_perlin_enabled=online_perlin,
        da_nc_enabled=da_nc_enabled,
        include_gt_io=not args.no_gt_io,
        include_bin_out=not args.no_bin_out,
    )

    local_grids = args.num_grids / args.n_procs
    print(f"local_grids = {local_grids:.0f}")
    if comm_middleware == "mct" and parts.get("M_MCT_buffer", 0) == 0:
        print("# comm_middleware=mct 且 M_MCT_buffer=0：请确保 namelist 含 num_lon/num_lat/num_lev/dnn_max 以用公式计算 M_MCT_buffer")
    print()
    if args.bytes:
        for name, val in parts.items():
            print(f"  {name:14} = {int(val):>12} bytes")
        print(f"  {'M_overall':14} = {int(M_overall_bytes):>12} bytes")
    else:
        for name, val in parts.items():
            print(f"  {name:14} = {val / GB:>10.4f} GB")
        print(f"  {'M_overall':14} = {M_overall_bytes / GB:>10.4f} GB")


if __name__ == "__main__":
    main()
