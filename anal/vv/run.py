#!/usr/bin/env python3
"""
Unified launcher for DIDA verification and visualization.
Replaces launch.sh and integrates all platform-specific logic.
"""

import os
import sys
import re
import subprocess
import f90nml
import configparser
import shutil
from datetime import datetime, timedelta


def update_ini(ini_path, section, updates):
    """
    修改 ini 文件中指定 section 的字段值

    参数:
        ini_path (str) : ini 文件路径
        section (str)  : section 名称，例如 "obstat_ini"
        updates (dict) : 要修改的键值对，例如 {"case_name": "'new_case'"}
    """
    config = configparser.ConfigParser()
    config.read(ini_path)

    if section not in config:
        raise ValueError(f"Section '{section}' 不存在于 {ini_path} 中")

    for key, value in updates.items():
        config[section][key] = value

    with open(ini_path, "w") as f:
        config.write(f)


def get_platform():
    """
    检测当前平台
    Returns: 'kp', 'x86', 'sw', or raises error
    """
    platform = os.environ.get("DIDA_PLATFORM", "")
    if not platform:
        print("ERROR: DIDA_PLATFORM is not set.")
        print("Please run 'source sourceme' to set up the environment.")
        sys.exit(1)
    
    if platform not in ["kp", "x86", "sw"]:
        print(f"ERROR: Unknown platform: {platform}")
        sys.exit(1)
    
    return platform


def parse_config_value(config_path, pattern_str):
    """从 ini/namelist 文件中解析配置值"""
    with open(config_path, 'r') as f:
        content = f.read()
    
    pattern = re.compile(pattern_str, re.IGNORECASE)
    result = pattern.findall(content)
    if not result:
        return None
    
    value = result[0].strip().strip("'\"")
    return value


def calculate_process_count(namelist_path):
    """
    计算需要的 MPI 进程数
    与 consumer-level-nc-update-corun.py 中的逻辑保持一致
    
    Returns: (num_processes, calculation_details)
    """
    # 读取配置
    mpas_num_lev_end = int(parse_config_value(namelist_path, r'mpas_num_lev_end\s*=\s*(.*)'))
    mpas_num_lev_start = int(parse_config_value(namelist_path, r'mpas_num_lev_start\s*=\s*(.*)'))
    stat_interval_vertical = int(parse_config_value(namelist_path, r'stat_interval_vertical\s*=\s*(.*)'))
    numblock = int(parse_config_value(namelist_path, r'numblock\s*=\s*(.*)'))
    
    # 读取变量列表
    obsstat_var_name = parse_config_value(namelist_path, r'obsstat_var_name\s*=\s*(.*)')
    variables = [v.strip() for v in obsstat_var_name.split(',')]
    
    # 计算层数
    length_norm_lev = (mpas_num_lev_end - mpas_num_lev_start) // stat_interval_vertical + 1
    
    # 计算变量数（ps 是 surface 变量）
    vari_surf = ["ps"]
    length_surf_vari = sum(1 for v in variables if v in vari_surf)
    length_norm_vari = len(variables) - length_surf_vari
    
    # 计算进程数
    n = length_norm_lev * length_norm_vari + length_surf_vari
    num_processes = n * numblock
    
    # 生成详细信息
    details = {
        "mpas_num_lev_end": mpas_num_lev_end,
        "mpas_num_lev_start": mpas_num_lev_start,
        "stat_interval_vertical": stat_interval_vertical,
        "numblock": numblock,
        "variables": variables,
        "length_norm_lev": length_norm_lev,
        "length_norm_vari": length_norm_vari,
        "length_surf_vari": length_surf_vari,
        "n": n,
        "num_processes": num_processes,
    }
    
    return num_processes, details


def launch_verification(output_path, use_nc, namelist_path, platform, num_processes):
    """
    根据平台和配置启动验证任务

    Args:
        output_path: 输出路径（相对于 vv/）
        use_nc: 是否使用 NetCDF 文件 (True/False)
        namelist_path: namelist 文件路径（相对于 vv/）
        platform: 平台类型 ('kp', 'x86', 'sw')
        num_processes: 需要的进程数
    """
    ntasks_per_node = 16

    if use_nc:
        script = "vv_nc.py"

        if platform == "kp":
            bin_dir = os.path.join(pwdcase, "letkf_output_nc_to_bin")
            if os.path.exists(bin_dir):
                print(f"\n{'='*70}")
                print(f"[PRE-PROCESSING] Submitting multi-process bin_to_nc.py for {case}")
                print(f"{'='*70}")
                current_dir = os.path.dirname(os.path.abspath(__file__))
                bin_to_nc_script = os.path.join(current_dir, "bin_to_nc.py")
                bin_to_nc_kp_sh = os.path.join(current_dir, "submit", "bin_to_nc_kp.sh")
                if not os.path.exists(bin_to_nc_script):
                    print(f"ERROR: Could not find {bin_to_nc_script}")
                    sys.exit(1)
                if not os.path.exists(bin_to_nc_kp_sh):
                    print(f"ERROR: Could not find {bin_to_nc_kp_sh}")
                    sys.exit(1)

                # kp 平台：根据要生成的 nc 文件数（group 数）确定进程数，每个进程处理一个 group
                bin_dir = os.path.join(pwdcase, "letkf_output_nc_to_bin")
                count_result = subprocess.run(
                    [sys.executable, bin_to_nc_script, bin_dir, "--count-only"],
                    capture_output=True, text=True, cwd=current_dir
                )
                if count_result.returncode != 0:
                    print(f"ERROR: Failed to count bin groups: {count_result.stderr}")
                    sys.exit(1)
                bin_to_nc_num_proc = int(count_result.stdout.strip())
                # 每节点 16 个 slot，需申请足够节点
                slots_per_node = 16
                bin_to_nc_num_nodes = max(1, (bin_to_nc_num_proc + slots_per_node - 1) // slots_per_node)
                print(f"[INFO] bin_to_nc: {bin_to_nc_num_proc} groups, {bin_to_nc_num_proc} processes, {bin_to_nc_num_nodes} node(s)")
                if bin_to_nc_num_proc > 0:
                    os.environ["bin_to_nc_work_dir"] = pwdcase
                    os.environ["bin_to_nc_script"] = bin_to_nc_script
                    os.environ["bin_to_nc_num_proc"] = str(bin_to_nc_num_proc)
                    cmd_bin_to_nc = [
                        # "dsub", "-q", "q_ky_debug",
                        "dsub", "-q", "q_dida",
                        "-nn", str(bin_to_nc_num_nodes), "--replica", str(bin_to_nc_num_nodes),
                        "-n", "dida_bin_to_nc", "-x", "job",
                        "-oo", os.path.join(pwdcase, "bin_to_nc_log.out"),
                        "-eo", os.path.join(pwdcase, "bin_to_nc_log.err"),
                        "-w",  # 阻塞等待作业完成后再返回
                        "bash", "./submit/bin_to_nc_kp.sh"
                    ]
                    try:
                        subprocess.run(cmd_bin_to_nc, check=True, cwd=current_dir)
                        print(f"[INFO] bin_to_nc.py finished successfully for {case}.\n")
                    except subprocess.CalledProcessError as e:
                        print(f"ERROR: bin_to_nc.py failed with exit code {e.returncode}")
                        sys.exit(e.returncode)
                else:
                    print(f"[INFO] No bin groups found in {bin_dir}, skipping conversion step.\n")
            else:
                print(f"\n[INFO] No bin directory found at {bin_dir}, skipping conversion step.")

            num_nodes = (num_processes + ntasks_per_node - 1) // ntasks_per_node
            os.environ["vv_num_proc"] = str(num_processes)
            os.environ["vv_script"] = script
            os.environ["vv_output_path"] = output_path
            os.environ["vv_namelist_path"] = namelist_path
            cmd = [
                "dsub", "-q", "q_ky_debug",
                "-nn", str(num_nodes), "--replica", str(num_nodes),
                "-n", "dida_vv", "-x", "job",
                "-oo", os.path.join(output_path, "log.out"), "-eo", os.path.join(output_path, "log.err"),
                "./submit/vv_kp.sh"
            ]
        elif platform == "x86":
            ntasks_per_node_x86 = 16
            cpus_per_task_x86 = 4
            num_nodes_x86 = (num_processes + ntasks_per_node_x86 - 1) // ntasks_per_node_x86
            vv_dir = os.path.dirname(os.path.abspath(__file__))
            os.environ["vv_num_proc"] = str(num_processes)
            os.environ["vv_script"] = os.path.join(vv_dir, script)
            os.environ["vv_output_path"] = os.path.join(vv_dir, output_path)
            os.environ["vv_namelist_path"] = os.path.join(vv_dir, namelist_path)
            cmd = [
                "sbatch",
                "--export=ALL",
                "--exclusive",
                f"--nodes={num_nodes_x86}",
                f"--ntasks={num_processes}",
                f"--ntasks-per-node={ntasks_per_node_x86}",
                f"--cpus-per-task={cpus_per_task_x86}",
                "submit/vv_x86.sh"
            ]
        elif platform == "sw":
            print("ERROR: SW platform does not support USE_NC=1")
            sys.exit(1)
        else:
            print(f"ERROR: Unknown platform: {platform}")
            sys.exit(1)
    else:
        script = "vv_bin.py"

        if platform in ["kp", "x86", "sw"]:
            cmd = [
                "python", script,
                output_path, namelist_path, "1234"
            ]
        else:
            print(f"ERROR: Unknown platform: {platform}")
            sys.exit(1)

    print(f"\n{'='*70}")
    print(f"Launching verification on {platform.upper()} platform")
    print(f"{'='*70}")
    print(f"Command: {' '.join(cmd)}")
    print(f"{'='*70}\n")

    try:
        result = subprocess.run(cmd, check=True)
        return result.returncode
    except subprocess.CalledProcessError as e:
        print(f"ERROR: Command failed with exit code {e.returncode}")
        sys.exit(e.returncode)


if __name__ == "__main__":
    # ===== 基础路径（DIDA test路径）=====
    base_root = "/home/share/zhouyongxiao/weihao/DIDA26-output/test"
    base_root = "/home/share/zhouyongxiao/huanghaopeng/DIDA26-260325/test/"
    base_root = "/home/thdida_group/zhouyx/data/DIDA/test/"
    base_root = "/home/share/zhouyongxiao/DIDA-zyx/test/"
    # cases = ["ht-3600.1", "ht-5280.1"]
    # cases = ["ht-3600.1"]
    # cases = ["ht-s256-192.1", "ht-s256-288.1", "ht-s256-480.1", "ht-s256-1392.1", "ht-s364-192", "ht-s364-480"]
    # cases = ["ht-s256-1392.1"]
    # cases = ["L1-25km-cfengwu-gt-x86", "L1-25km-python-mct-x86", "L1-25km-cfengwu-gtc-x86"]
    # cases = ["L1-25km-gtc"]
    cases = ["lw-5280.9"]
    cases = ["strong-s264-3650-l10560"]

    # 检测平台
    platform = get_platform()
    print(f"\n{'='*70}")
    print(f"Platform: {platform.upper()}")
    print(f"{'='*70}\n")

    for case in cases:
        # 若指定则优先使用，不读 namelist 的 end_time；否则从 namelist 读
        end_time_override = None
        # end_time_override = "2018,01,01,06,00" # fengwu
        # end_time_override = "2024,09,12,06,00" # fuxi

        # ===== 文件路径 =====
        pwdcase = os.path.join(base_root, case)
        pwdcase = os.path.abspath(pwdcase) + os.sep   # 保证以 / 结尾
        namelist_file = os.path.join(pwdcase, "namelists.input")
        ini = os.path.join("namelist", "initial_for_obstat.input")

        # ===== 读取 namelist =====
        nl = f90nml.read(namelist_file)
        nt = nl.get("namelist_total", {})
        use_nc = bool(nt.get("da_nc_enabled", False))
        std_path = nt.get("obs_root_path", "")
        # case_name：与 namelist 一致，用于 consumer 拼 axbfield/ambfield 文件名
        case_name_nl = nt.get("case_name", "")
        if isinstance(case_name_nl, (list, tuple)):
            case_name_nl = case_name_nl[0] if case_name_nl else ""
        case_name_str = str(case_name_nl).strip().strip("'\"")
        if not case_name_str:
            case_name_str = case  # 回退为当前 case 目录名，如 fuxi_16mem
        # bin 真实场层数：Fuxi 70 层，Fengwu 69 层，用于 consumer/cal_rmse 读 bin 时 reshape
        ai_num_lev = nt.get("ai_num_lev")
        if ai_num_lev is not None:
            bin_num_lev = int(ai_num_lev) if isinstance(ai_num_lev, (int, float)) else int(ai_num_lev[0])
        else:
            ai_model_name = nt.get("ai_model_name", "")
            if isinstance(ai_model_name, (list, tuple)):
                ai_model_name = ai_model_name[0] if ai_model_name else ""
            bin_num_lev = 70 if "fuxi" in str(ai_model_name).lower() else 69
        # bin 中 DA 变量起始槽位：Fuxi 为 5（前 5 个 2D：10u,10v,T2m,msl,d2m），Fengwu 为 4（前 4 个 2D）
        bin_da_start = 5 if bin_num_lev == 70 else 4

        def fmt_time(t):
            if isinstance(t, (list, tuple)):
                return ", ".join(str(int(x)) for x in t)
            return str(t)

        def to_datetime(t):
            """namelist 时间 (y,m,d,h,min) 转为 datetime，支持跨天计算。"""
            if isinstance(t, (list, tuple)) and len(t) >= 5:
                return datetime(int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4]))
            raise ValueError(f"无法解析时间为 datetime: {t}")

        # start_time：必须来自 namelist，无则报错
        da_start = nt.get("da_start_time")
        if da_start is None:
            raise ValueError(f"namelist 中缺少 da_start_time: {namelist_file}")
        obsstat_start_time = fmt_time(da_start)

        # end_time：若指定了 end_time_override 则用该值；否则从 namelist 读并减 6 小时（跨天由 datetime 处理）
        if end_time_override is not None:
            obsstat_end_time = end_time_override.strip()
        else:
            end_time = nt.get("end_time")
            if end_time is None:
                raise ValueError(f"namelist 中缺少 end_time 且未指定 end_time_override: {namelist_file}")
            end_dt = to_datetime(end_time)
            end_dt_minus6 = end_dt - timedelta(hours=6)
            obsstat_end_time = f"{end_dt_minus6.year}, {end_dt_minus6.month}, {end_dt_minus6.day}, {end_dt_minus6.hour}, {end_dt_minus6.minute}"

        # ===== 更新 ini =====
        update_ini(
            ini,
            "obstat_ini",
            {
                "path_nc": f"'{pwdcase}'",
                "namelist_file": f"'{namelist_file}'",
                "case_name": f"'{case_name_str}'",  # 与 namelist 一致，拼 axbfield/ambfield 文件名
                "obsstat_start_time": f"'{obsstat_start_time}'",
                "obsstat_end_time": f"'{obsstat_end_time}'",
                "std_path": f"'{std_path}'",
                "bin_num_lev": str(bin_num_lev),  # Fuxi 70 / Fengwu 69，读 bin 时 reshape 用
                "bin_da_start": str(bin_da_start),  # 真值 bin 中 DA 变量起始槽位（Fuxi 5 / Fengwu 4）
            },
        )
        
        # ===== 计算进程数 =====
        num_processes, details = calculate_process_count(ini)
        
        print(f"\n{'='*70}")
        print(f"Case: {case}")
        print(f"{'='*70}")
        print(f"Configuration:")
        print(f"  use_nc:                  {use_nc}")
        print(f"  mpas_num_lev_end:        {details['mpas_num_lev_end']}")
        print(f"  mpas_num_lev_start:      {details['mpas_num_lev_start']}")
        print(f"  stat_interval_vertical:  {details['stat_interval_vertical']}")
        print(f"  numblock:                {details['numblock']}")
        print(f"  variables:               {', '.join(details['variables'])}")
        print(f"\nCalculation:")
        print(f"  length_norm_lev:         {details['length_norm_lev']}")
        print(f"  length_norm_vari:        {details['length_norm_vari']}")
        print(f"  length_surf_vari:        {details['length_surf_vari']}")
        print(f"  n (vars to process):     {details['n']}")
        print(f"  MPI processes needed:    {num_processes}")
        print(f"  verification mode:       {'NetCDF (nc)' if use_nc else 'Binary (bin)'}")
        print(f"{'='*70}\n")
        
        # ===== 输出目录 =====
        out_dir = os.path.join("output", case)
        os.system(f"rm -rf {out_dir}")
        os.makedirs(out_dir, exist_ok=True)

        # ===== 保存配置文件 =====
        shutil.copy(namelist_file, os.path.join(out_dir, "namelists.input"))
        shutil.copy(ini, os.path.join(out_dir, "initial_for_obstat.input"))

        print(f"[INFO] namelist & ini saved to {out_dir}", flush=True)

        # 必须使用本 case 目录下的 ini 快照：x86 sbatch 异步返回后，共享的 namelist/initial_for_obstat.input
        # 会被后续 case 覆盖，若仍传共享路径则多个作业会读到最后一个 case 的配置，结果重复。
        ini_per_case = os.path.join(out_dir, "initial_for_obstat.input")

        # ===== 启动任务 =====
        launch_verification(
            output_path=out_dir,
            use_nc=use_nc,
            namelist_path=ini_per_case,
            platform=platform,
            num_processes=num_processes
        )
