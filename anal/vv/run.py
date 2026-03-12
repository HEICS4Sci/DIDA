import os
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


if __name__ == "__main__":
    # ===== 基础路径（DIDA test路径）=====
    base_root = "/home/share/zhouyongxiao/DIDA/test/"
    base_root = "/home/thdida_group/zhouyx/data/DIDA/test/"
    cases = ["20260227"]
    cases = ["fuxi_153mem"]
    cases = ["validate"]
    cases = ["L1-100km-cfengwu-new"]
    cases = ["L1-cfengwu-new-gt"]

    for case in cases:
        # 若指定则优先使用，不读 namelist 的 end_time；否则从 namelist 读
        end_time_override = None
        # end_time_override = "2018,01,01,06,00" # fengwu
        # end_time_override = "2024,09,12,06,00" # fuxi
        use_nc = 0  # binary files
        use_nc = 1  # nc files

        # ===== 文件路径 =====
        pwdcase = os.path.join(base_root, case)
        pwdcase = os.path.abspath(pwdcase) + os.sep   # 保证以 / 结尾
        namelist_file = os.path.join(pwdcase, "namelists.input")
        ini = os.path.join("namelist", "initial_for_obstat.input")

        # ===== 读取 namelist =====
        nl = f90nml.read(namelist_file)
        nt = nl.get("namelist_total", {})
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
        # ===== 输出目录 =====
        out_dir = os.path.join("output", case)
        os.system(f"rm -rf {out_dir}")
        os.makedirs(out_dir, exist_ok=True)

        # ===== 保存配置文件 =====
        shutil.copy(namelist_file, os.path.join(out_dir, "namelists.input"))
        shutil.copy(ini, os.path.join(out_dir, "initial_for_obstat.input"))

        print(f"[INFO] namelist & ini saved to {out_dir}", flush=True)

        # ===== 启动任务（只保留一次）=====
        cmd = f"sh launch.sh {out_dir} {use_nc}"
        os.system(cmd)
