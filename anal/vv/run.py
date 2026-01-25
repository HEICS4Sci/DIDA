import os
import f90nml
import configparser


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
    # please modify cases and pwdcase
    cases = ["zyx_16mem-4"]
    cases = ["zyx_16mem"]
    cases = ["collect_vert"]
    cases = ["collect_vert_16"]
    cases = ["collect_vert_153"]
    cases = ["collect_novert_16"]
    cases = ["collect_vert_153"]
    cases = ["collect_novert_16-3"]
    cases = ["collect_novert_153-3"]
    cases = ["zyx_16mem_1"]
    cases = ["nc-test-baseline-double"]
    cases = ["nc-test-baseline"]
    cases = ["nc-test-double"]
    cases = ["nc-test-single"]
    cases = ["validate"]
    cases = ["dida-double", "dida-single"]
    for case in cases:
        pwdcase = f"/home/export/online1/mdt00/shisuan/swthhpca/jxt/dida_2024_merge/test/{case}/"
        pwdcase = f"/home/export/online1/mdt00/shisuan/swthhpca/zyx/dida/test/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/zzz/DIDA_TEST/25/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/jxt/dida-code/test/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/zzz/DIDA_TEST/25/{case}/"
        pwdcase = f"/online1/thdida_group/thdida/zyx/dida/test/{case}/"
        pwdcase = f"/home/thdida_group/zhouyx/data/DIDA/test/{case}/"
        #pwdcase = f"/home/thdida_group/thdida/data/zzz/DIDA_TEST/25/{case}/"
        # obsstat_end_time = "2018,01,01,00,00"
        obsstat_end_time = "2018,01,01,06,00"
        # obsstat_end_time = "2018,01,07,18,00"
        # obsstat_end_time = "2018,01,02,18,00"
        # obsstat_end_time = "2018,01,01,06,00"
        # obsstat_end_time = "2018,01,02,18,00"
        # obsstat_end_time = "2018,01,02,18,00"
        use_nc = 0  # binary files
        use_nc = 1  # nc filess

        ini = "./namelist/initial_for_obstat.input"
        nl = f90nml.read(f"{pwdcase}namelists.input")
        std_path = nl["namelist_total"]["obs_root_path"]
        # std_path = "/home/thdida_group/thdida/data/zyx/obs-sw/"
        update_ini(
            ini,
            "obstat_ini",
            {
                "path_nc": f"'{pwdcase}'",
                "namelist_file": f"'{pwdcase}namelists.input'",
                "obsstat_end_time": f"'{obsstat_end_time}'",
                "std_path": f"'{std_path}'",
            },
        )
        pwd = f"sh launch.sh output/{case} {use_nc}"
        os.system(pwd)
