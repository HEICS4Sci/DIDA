import os
import f90nml
import configparser
import shutil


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
    cases = ["collect_vert_16"]
    cases = ["zzz-repeat"]
    cases = ["kp-single"]
    cases = ["io"]
    cases = ["kp"]
    cases = ["validate","validate-64","validate-256"]
    cases = ["validate-128","validate-64"]
    for case in cases:
        obsstat_end_time = "2018,01,01,06,00"
        use_nc = 0  # binary files
        use_nc = 1  # nc files

        # ===== 文件路径 =====
        pwdcase = os.path.join(base_root, case)
        pwdcase = os.path.abspath(pwdcase) + os.sep   # 保证以 / 结尾
        namelist_file = os.path.join(pwdcase, "namelists.input")
        ini = os.path.join("namelist", "initial_for_obstat.input")

        # ===== 读取 namelist =====
        nl = f90nml.read(namelist_file)
        std_path = nl["namelist_total"]["obs_root_path"]

        # ===== 更新 ini =====
        update_ini(
            ini,
            "obstat_ini",
            {
                "path_nc": f"'{pwdcase}'",
                "namelist_file": f"'{namelist_file}'",
                "obsstat_end_time": f"'{obsstat_end_time}'",
                "std_path": f"'{std_path}'",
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
