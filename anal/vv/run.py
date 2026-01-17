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
    cases = ["PERLINREP", "CNOPREP"]
    cases = ["DIDA_cnop_5"]
    cases = ["CNOPREP"]
    cases = ["PERLINREP"]
    cases = ["PERLIN_case_5"]
    cases = ["output_153"]
    cases = ["25km_long"]
    cases = ["member_jxt_64p"]
    cases = ["DIDA_25km_10"]
    # cases = ["zyx_16mem_3"]
    cases = ["zyx_16mem-no-vert"]
    cases = ["zyx_16mem-no-vert-1"]
    cases = ["zyx_16mem-5"]
    # cases = ["zyx_16mem-7"]
    cases = ["zyx_16mem-c-share"]
    cases = ["zyx_16mem-c-no-share"]
    # cases = ["zyx_16mem-vert"]
    cases = ["perlin"]
    cases = ["perlin-sw-no-fengwu-no-order"]
    cases = ["init-cmp"]
    cases = ["zzz-sw"]
    cases = ["perlin-sw-with-fengwu"]
    # cases = ["perlin-sw-no-fengwu"]
    #cases = ["DIDA_25km_4"]
    cases = ["ztest5"]
    #cases = ["DIDA_25km_2"]
    # please modify cases and pwdcase
    for case in cases:
        pwdcase = f"/home/export/online1/mdt00/shisuan/swthhpca/jxt/dida_2024_merge/test/{case}/"
        pwdcase = f"/home/export/online1/mdt00/shisuan/swthhpca/zyx/dida/test/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/zzz/DIDA_TEST/25/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/jxt/dida-code/test/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/zzz/DIDA_TEST/25/{case}/"
        pwdcase = f"/home/thdida_group/thdida/data/zyx/dida/test/{case}/"
        #pwdcase = f"/home/thdida_group/thdida/data/zzz/DIDA_TEST/25/{case}/"
        obsstat_end_time = "2018,01,01,00,00"
        # obsstat_end_time = "2018,01,07,18,00"
        # obsstat_end_time = "2018,01,02,18,00"
        # obsstat_end_time = "2018,01,01,06,00"
        # obsstat_end_time = "2018,01,02,18,00"
        # obsstat_end_time = "2018,01,02,18,00"
        # use_nc = 1  # nc filess
        use_nc = 0  # binary files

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
