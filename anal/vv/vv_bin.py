import numpy as np
from datetime import datetime, timedelta
import os
import time
import configparser
import sys
import re


def parse_namelist_value(text, key):
    pattern = re.compile(rf'{key}\s*=\s*(.*)')
    result = pattern.findall(text)
    if not result:
        raise ValueError(f"Key '{key}' not found in namelist")
    return result[0].strip()


def parse_time_string(time_str):
    parts = time_str.split(',', 4)
    return datetime(int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]))


# ========================== 初始化 ==========================

t_start = time.time()

pic_path = sys.argv[1]
input_path = sys.argv[2]

cf = configparser.ConfigParser()
cf.read(input_path)

namelistfile = eval(cf.get("obstat_ini", "namelist_file"))
with open(namelistfile) as f:
    namelist_text = f.read()

path_nc = eval(cf.get("obstat_ini", "path_nc"))
mpas_or_gmcore = eval(cf.get("obstat_ini", "mpas_or_gmcore"))
casename = eval(cf.get("obstat_ini", "case_name"))
std_path = eval(cf.get("obstat_ini", "std_path"))

# ========================== 时间参数 ==========================

da_start_time = parse_time_string(parse_namelist_value(namelist_text, 'da_start_time'))
delta_seconds = int(parse_namelist_value(namelist_text, 'da_in_seconds'))

start_time = parse_time_string(eval(cf.get("obstat_ini", "obsstat_start_time")))
end_time = parse_time_string(eval(cf.get("obstat_ini", "obsstat_end_time")))

Numtime_to_start = int((start_time - da_start_time).total_seconds() // delta_seconds)

if (start_time - da_start_time).total_seconds() % delta_seconds == 0:
    run_start_time = start_time
else:
    run_start_time = da_start_time
    for _ in range(Numtime_to_start + 1):
        run_start_time += timedelta(seconds=delta_seconds)

Numtime = int((end_time - run_start_time).total_seconds() // delta_seconds + 1)

# ========================== 空间参数 ==========================

NumYGrid = int(parse_namelist_value(namelist_text, 'num_lat'))
NumXGrid = int(parse_namelist_value(namelist_text, 'num_lon'))
obs_stat_interval_lat = int(parse_namelist_value(namelist_text, 'obs_stat_interval_lat'))
obs_stat_interval_lon = int(parse_namelist_value(namelist_text, 'obs_stat_interval_lon'))

if obs_stat_interval_lat == 1:
    NumYGrid_sparse = NumYGrid
    NumXGrid_sparse = NumXGrid
else:
    NumYGrid_sparse = NumYGrid // obs_stat_interval_lat + 2
    NumXGrid_sparse = NumXGrid // obs_stat_interval_lon + 2

NumZGrid = int(parse_namelist_value(namelist_text, 'mpas_num_lev'))
mpas_num_lev_start = int(parse_namelist_value(namelist_text, 'mpas_num_lev_start'))
delta_lev_id = int(parse_namelist_value(namelist_text, 'obs_stat_interval_vertical'))

try:
    bin_num_lev = int(cf.get("obstat_ini", "bin_num_lev", fallback="69"))
except (TypeError, ValueError):
    bin_num_lev = 69
try:
    bin_da_start = int(cf.get("obstat_ini", "bin_da_start", fallback="4"))
except (TypeError, ValueError):
    bin_da_start = 5 if bin_num_lev == 70 else 4

# ========================== 变量参数 ==========================

vari_all = eval(cf.get("obstat_ini", "obsstat_var_name")).split(',')
prob_vari_surf = ['ps']
vari_surf = [x for x in vari_all if x in prob_vari_surf]
vari_norm = [x for x in vari_all if x not in prob_vari_surf]
vari = vari_norm + vari_surf

vari_norm_lev_id = list(np.arange(NumZGrid, mpas_num_lev_start - 1, -delta_lev_id))
vari_surf_lev_id = [0]
vari_lev_id = [vari_norm_lev_id for _ in vari_norm] + [vari_surf_lev_id for _ in vari_surf]

Numblock = eval(cf.get("obstat_ini", "numblock"))

# ========================== 计算参数 ==========================

Numlevel = len(vari_norm_lev_id)
Numproc = (Numlevel * len(vari_norm) + len(vari_surf)) * Numblock

avg_lat = 180 / (NumYGrid - 1)
lat_get = np.arange(90, -90 - avg_lat + 1e-6, -180 / (NumYGrid - 1))

lat_theta_all = [[np.cos(x * np.pi / 180)] for x in lat_get]
lat_theta_sparse = lat_theta_all[0:-1:obs_stat_interval_lat]
lat_theta_sparse.append(lat_theta_all[-1])
lat_theta = np.array(lat_theta_sparse)

# ========================== 构建 RMSE 字典 ==========================

rmse_dict = {}
for proc_in in range(Numproc):
    proc_for_norm = Numlevel * len(vari_norm) * Numblock

    if proc_in < proc_for_norm:
        level_in = proc_in // Numblock % Numlevel
        vari_in = proc_in // Numblock // Numlevel
    else:
        level_in = 0
        vari_in = len(vari_norm) - 1 + ((proc_in // Numblock + 1) - int(proc_for_norm // Numblock))

    level_in_key = vari_lev_id[vari_in][level_in]
    variable_in_key = vari[vari_in]
    rmse_key = f'{variable_in_key}_{level_in_key}'
    rmse_dict[rmse_key] = []

# ========================== 主循环 ==========================

timelist = []
curr_time_from_start = run_start_time

for time_in in range(Numtime):
    curr_time = curr_time_from_start.strftime("%Y%m%d%H%M")
    timelist.append(curr_time)
    time_check_nc = curr_time_from_start

    curr_tr_bin = std_path + '/' + time_check_nc.strftime('%Y-%m-%d-%H_%M') + '_00.bin'
    tr_from_bin = np.fromfile(curr_tr_bin, dtype='float32').reshape(bin_num_lev, NumYGrid, NumXGrid)

    res_path = path_nc + 'axa_' + time_check_nc.strftime('%Y%m%d%H%M') + '.bin'
    res = np.fromfile(res_path, dtype='float32').reshape(bin_num_lev, NumYGrid, NumXGrid)

    for proc_in in range(Numproc):
        proc_for_norm = Numlevel * len(vari_norm) * Numblock

        if proc_in < proc_for_norm:
            level_in = proc_in // Numblock % Numlevel
            vari_in = proc_in // Numblock // Numlevel
        else:
            level_in = 0
            vari_in = len(vari_norm) - 1 + ((proc_in // Numblock + 1) - int(proc_for_norm // Numblock))

        level_in_key = vari_lev_id[vari_in][level_in]
        variable_in_key = vari[vari_in]

        ans_z = res[bin_da_start + 13 * vari_in + level_in_key - 1] * lat_theta
        std_z = tr_from_bin[bin_da_start + 13 * vari_in + level_in_key - 1] * lat_theta

        rmse = np.sqrt(np.mean(np.square(ans_z - std_z)))
        rmse_key = f'{variable_in_key}_{level_in_key}'
        rmse_dict[rmse_key].append(rmse)

    curr_time_from_start += timedelta(seconds=delta_seconds)

# ========================== 输出结果 ==========================

t_end = time.time()
print(f"Total time: {t_end - t_start:.2f}s")

os.makedirs(pic_path, exist_ok=True)

for lev in range(Numlevel):
    title_list = vari + ['currtime']
    dat_path = f'{pic_path}/rmse_{lev + 1}.dat'
    with open(dat_path, 'w') as f:
        f.write(str(title_list) + '\n')
        for idx in range(Numtime):
            val_list = [rmse_dict[f'{item}_{lev + 1}'][idx] for item in vari]
            val_list.append(timelist[idx])
            f.write(str(val_list) + '\n')
