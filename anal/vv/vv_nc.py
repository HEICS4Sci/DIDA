import os
import sys
import time
import re
import configparser
from datetime import datetime, timedelta

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.axisartist.parasite_axes import HostAxes, ParasiteAxes
from mpl_toolkits.basemap import Basemap
import numpy as np
import netCDF4 as nc
from mpi4py import MPI


# ========================== 工具函数 ==========================

def parse_namelist_value(text, key):
    pattern = re.compile(rf'{key}\s*=\s*(.*)')
    result = pattern.findall(text)
    if not result:
        raise ValueError(f"Key '{key}' not found in namelist")
    return result[0].strip()


def parse_time_string(time_str):
    parts = time_str.split(',', 4)
    return datetime(int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]))


def compute_latitude_band_indices(lat_get):
    """按 30 度间隔划分纬度带: 90S-60S, 60S-30S, 30S-0, 0-30N, 30N-60N, 60N-90N"""
    boundaries = [-90, -60, -30, 0, 30, 60, 90]
    id_lat = [0]
    for i in range(len(boundaries) - 1):
        count = len([x for x in lat_get if boundaries[i] <= x <= boundaries[i + 1]])
        id_lat.append(id_lat[-1] + count)
    return id_lat


def cal_rmse(val0, val1):
    return np.sqrt(np.mean(np.square(val0 - val1)))


def plotlev(bg, an, tr, va_theta, pic_param):
    """绘制分层验证图：背景场/分析场/真实场 + 增量场 + RMSE/Spread 时间序列"""
    runtime = np.array(pic_param[0])
    curr_time = pic_param[1]
    level_in_key = pic_param[2]
    variable = pic_param[4]
    picpath = pic_param[5]
    casename = pic_param[7]
    va_theta = np.array(va_theta)

    cc_b_min = bg.min() - min(abs(bg.min()), 1)
    cc_b_max = bg.max() + min(abs(bg.max()), 1)
    xmb = an - bg
    tg = max(abs(xmb.min()), abs(xmb.max()))
    cc_amb_min = -tg
    cc_amb_max = tg

    fig = plt.figure(figsize=(20, 15))

    # Xb (背景场)
    ax1 = plt.axes([0.025, 0.55, 0.3, 0.3])
    basemap = Basemap(projection='cyl', llcrnrlat=-90, urcrnrlat=90, llcrnrlon=0, urcrnrlon=360, resolution='c')
    pcl = basemap.imshow(bg, cmap='rainbow', vmin=cc_b_min, vmax=cc_b_max, extent=[0, 360, -90, 90], interpolation='nearest', origin='lower', aspect='auto')
    basemap.drawcoastlines()
    basemap.drawparallels(np.arange(-90, 91, 30), labels=[1, 0, 0, 0])
    basemap.drawmeridians(np.arange(-180, 181, 60), labels=[0, 0, 0, 1])
    cbar = plt.colorbar(pcl, orientation='horizontal', pad=0.1, aspect=20)
    cbar.ax.tick_params(labelsize=20)
    plt.title(variable + r'-$\mathregular{X_b}$', fontsize=20)

    # Xa (分析场)
    ax2 = plt.axes([0.35, 0.55, 0.3, 0.3])
    pcl = basemap.imshow(an, cmap='rainbow', vmin=cc_b_min, vmax=cc_b_max, extent=[0, 360, -90, 90], interpolation='nearest', origin='lower', aspect='auto')
    basemap.drawcoastlines()
    basemap.drawparallels(np.arange(-90, 91, 30), labels=[1, 0, 0, 0])
    basemap.drawmeridians(np.arange(-180, 181, 60), labels=[0, 0, 0, 1])
    cbar = plt.colorbar(pcl, orientation='horizontal', pad=0.1, aspect=20)
    cbar.ax.tick_params(labelsize=20)
    plt.title(variable + r'-$\mathregular{X_a}$', fontsize=20)

    # Xt (真实场)
    ax3 = plt.axes([0.675, 0.55, 0.3, 0.3])
    pcl = basemap.imshow(tr, cmap='rainbow', vmin=cc_b_min, vmax=cc_b_max, extent=[0, 360, -90, 90], interpolation='nearest', origin='lower', aspect='auto')
    basemap.drawcoastlines()
    basemap.drawparallels(np.arange(-90, 91, 30), labels=[1, 0, 0, 0])
    basemap.drawmeridians(np.arange(-180, 181, 60), labels=[0, 0, 0, 1])
    cbar = plt.colorbar(pcl, orientation='horizontal', pad=0.1, aspect=20)
    cbar.ax.tick_params(labelsize=20)
    plt.title(variable + r'-$\mathregular{X_t}$', fontsize=20)

    # Xa - Xb (增量)
    ax4 = plt.axes([0.025, 0.15, 0.3, 0.3])
    pcl = basemap.imshow(an - bg, cmap='RdBu_r', vmin=cc_amb_min, vmax=cc_amb_max, extent=[0, 360, -90, 90], interpolation='nearest', origin='lower', aspect='auto')
    basemap.drawcoastlines()
    basemap.drawparallels(np.arange(-90, 91, 30), labels=[1, 0, 0, 0])
    basemap.drawmeridians(np.arange(-180, 181, 60), labels=[0, 0, 0, 1])
    cbar = plt.colorbar(pcl, orientation='horizontal', pad=0.1, aspect=20)
    cbar.ax.tick_params(labelsize=20)
    plt.title(variable + r'-$\mathregular{X_a}$-$\mathregular{X_b}$', fontsize=20)

    # RMSE + Spread 时间序列
    ax6 = HostAxes(fig, [0.36, 0.16, 0.55, 0.3])
    ax_spread_b = ParasiteAxes(ax6, sharex=ax6)
    ax_spread_a = ParasiteAxes(ax6, sharex=ax6)
    ax6.parasites.append(ax_spread_b)
    ax6.parasites.append(ax_spread_a)

    ax6.axis['right'].set_visible(False)
    ax6.axis['top'].set_visible(False)
    ax_spread_b.axis['right'].set_visible(True)
    ax_spread_b.axis['right'].major_ticklabels.set_visible(True)
    ax_spread_b.axis['right'].label.set_visible(True)

    spread_a_axisline = ax_spread_a.get_grid_helper().new_fixed_axis
    ax_spread_a.axis['right2'] = spread_a_axisline(loc='right', axes=ax_spread_a, offset=(50, 0))
    fig.add_axes(ax6)

    ax6.plot(runtime, va_theta[:, 6], color='black', label="RMSE-level", lw=3, ls='--', marker="v", markersize=5)
    ax6.plot(runtime, va_theta[:, 7], color='black', label="RMSE-global", lw=3, ls='-', marker="o", markersize=5)
    ax_spread_b.plot(runtime, va_theta[:, 8], color='red', label="SPREAD-BKG-level", lw=3, ls='--', marker="v", markersize=5)
    ax_spread_a.plot(runtime, va_theta[:, 9], color='blue', label="SPREAD-ANA-level", lw=3, ls='--', marker="v", markersize=5)
    ax_spread_b.plot(runtime, va_theta[:, 10], color='red', label="SPREAD-BKG-global", lw=3, ls='-', marker="o", markersize=5)
    ax_spread_a.plot(runtime, va_theta[:, 11], color='blue', label="SPREAD-ANA-global", lw=3, ls='-', marker="o", markersize=5)

    if len(runtime) != 1:
        ax6.set_xlim([runtime[0], runtime[-1]])
    ax6.set_ylabel(variable + '-RMSE', fontsize=20)
    ax_spread_b.set_ylabel(variable + '-bkg-spread', fontsize=20)
    ax_spread_a.set_ylabel(variable + '-ana-spread', fontsize=20)
    ax6.legend(loc='center', bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=15)

    ax_spread_b.axis['right'].label.set_color('red')
    ax_spread_a.axis['right2'].label.set_color('blue')
    ax_spread_b.axis['right'].major_ticks.set_color('red')
    ax_spread_a.axis['right2'].major_ticks.set_color('blue')
    ax_spread_b.axis['right'].major_ticklabels.set_color('red')
    ax_spread_a.axis['right2'].major_ticklabels.set_color('blue')
    ax_spread_b.axis['right'].line.set_color('red')
    ax_spread_a.axis['right2'].line.set_color('blue')

    path = f'{picpath}/pics_level/{variable}/{level_in_key}/'
    os.makedirs(path, exist_ok=True)
    plt.savefig(f'{path}{casename}_{variable}_{curr_time}.png')
    plt.close()


# ========================== MPI 初始化 ==========================

t_start = time.time()

comm = MPI.COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()

pic_path = sys.argv[1]
input_path = sys.argv[2]

# ========================== 读取配置 ==========================

cf = configparser.ConfigParser()
cf.read(input_path)

namelistfile = eval(cf.get("obstat_ini", "namelist_file"))
with open(namelistfile) as f:
    namelist_text = f.read()

path_nc = eval(cf.get("obstat_ini", "path_nc"))
mpas_or_gmcore = eval(cf.get("obstat_ini", "mpas_or_gmcore"))
casename = eval(cf.get("obstat_ini", "case_name"))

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

mpas_num_lev_end = int(parse_namelist_value(namelist_text, 'mpas_num_lev'))
mpas_num_lev_start = int(parse_namelist_value(namelist_text, 'mpas_num_lev_start'))
delta_lev_id = int(parse_namelist_value(namelist_text, 'obs_stat_interval_vertical'))

std_path = parse_namelist_value(namelist_text, 'obs_root_path').strip("'\"")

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

vari_norm_lev_id = list(np.arange(mpas_num_lev_end, mpas_num_lev_start - 1, -delta_lev_id))
vari_surf_lev_id = [0]

vari_lev_id = [vari_norm_lev_id for _ in vari_norm] + [vari_surf_lev_id for _ in vari_surf]

Numblock = eval(cf.get("obstat_ini", "numblock"))
NumYblock = NumYGrid_sparse // Numblock
NumXblock = NumXGrid_sparse // Numblock

# ========================== NC 文件名 ==========================

res_in_key = f'{NumXGrid}x{NumYGrid}'

deg = eval(parse_namelist_value(namelist_text, 'atm_mpas_sceneid'))
cc_case = deg.split('-', 2)[2] if mpas_or_gmcore == 1 else deg

bg_name_nc = f'axbfield_{casename}_{deg}_{res_in_key}'
amb_name_nc = f'ambfield_{casename}_{deg}_{res_in_key}'

# ========================== 进程数验证 ==========================

Numlevel = len(vari_norm_lev_id)
Numproc = (Numlevel * len(vari_norm) + len(vari_surf)) * Numblock

if rank == 0 and Numproc != size:
    print(f"ERROR: Expected {Numproc} processes but got {size}.")
    sys.exit(1)

nl_start = rank
nl_end = rank + 1

# ========================== 经纬度与纬度带 ==========================

avg_lat = 180 / (NumYGrid - 1)
lat_get = np.arange(90, -90 - avg_lat + 1e-6, -180 / (NumYGrid - 1))
lon_get = np.arange(0, 360, 360 / NumXGrid)

lat_theta_all = [[np.cos(x * np.pi / 180)] for x in lat_get]
lat_theta_sparse = lat_theta_all[0:-1:obs_stat_interval_lat]
lat_theta_sparse.append(lat_theta_all[-1])
lat_theta = np.array(lat_theta_sparse)

id_lat = compute_latitude_band_indices(lat_get)

# ========================== 主循环 ==========================

va_theta = []
runtime = []
curr_time_from_start = run_start_time

for time_in in range(Numtime):
    curr_time = curr_time_from_start.strftime("%Y%m%d%H%M")
    time_check_nc = curr_time_from_start

    curr_tr_bin = std_path + '/' + time_check_nc.strftime('%Y-%m-%d-%H_%M') + '_00.bin'
    tr_from_bin = np.fromfile(curr_tr_bin, dtype='float32').reshape(bin_num_lev, NumYGrid, NumXGrid)

    runtime.append(time_in)

    for proc_in in range(nl_start, nl_end):
        proc_for_norm = Numlevel * len(vari_norm) * Numblock

        if nl_start < proc_for_norm:
            level_in = nl_start // Numblock % Numlevel
            vari_in = nl_start // Numblock // Numlevel
        else:
            level_in = 0
            vari_in = len(vari_norm) - 1 + ((nl_start // Numblock + 1) - int(proc_for_norm // Numblock))

        level_in_key = vari_lev_id[vari_in][level_in]
        variable_in_key = vari[vari_in]

        lon_block_start = nl_start % Numblock * NumXblock + 1
        lon_block_end = (nl_start % Numblock + 1) * NumXblock + 1

        # ---------- 读取 NC 数据 ----------
        bg_nc_path = path_nc + bg_name_nc + '_' + curr_time + ".nc"
        amb_nc_path = path_nc + amb_name_nc + '_' + curr_time + ".nc"
        lon_slice = slice(lon_block_start - 1, lon_block_end - 1)

        if nl_start < proc_for_norm:
            lev_idx = (level_in_key - mpas_num_lev_start) // delta_lev_id
            bg_get = nc.Dataset(bg_nc_path).variables[variable_in_key][lev_idx, 0:NumYGrid_sparse, lon_slice]
            amb_get = nc.Dataset(amb_nc_path).variables[variable_in_key][lev_idx, 0:NumYGrid_sparse, lon_slice]
            spread_b_get = nc.Dataset(bg_nc_path).variables['spread_b_' + variable_in_key][lev_idx, 0:NumYGrid_sparse, lon_slice]
            spread_a_get = nc.Dataset(bg_nc_path).variables['spread_a_' + variable_in_key][lev_idx, 0:NumYGrid_sparse, lon_slice]
        else:
            bg_get = nc.Dataset(bg_nc_path).variables[variable_in_key][0:NumYGrid_sparse, lon_slice]
            amb_get = nc.Dataset(amb_nc_path).variables[variable_in_key][0:NumYGrid_sparse, lon_slice]
            spread_b_get = nc.Dataset(bg_nc_path).variables['spread_b_' + variable_in_key][0:NumYGrid_sparse, lon_slice]
            spread_a_get = nc.Dataset(bg_nc_path).variables['spread_a_' + variable_in_key][0:NumYGrid_sparse, lon_slice]

        bg_array = np.array(bg_get.T)
        amb_array = np.array(amb_get.T)
        spread_b_array = np.array(spread_b_get.T)
        spread_a_array = np.array(spread_a_get.T)

        # ---------- Block gather ----------
        color_block = rank / Numblock
        block_comm = comm.Split(color_block, rank)
        block_comm_rank = block_comm.Get_rank()

        bg_block_gather = block_comm.gather(bg_array, root=0)
        amb_block_gather = block_comm.gather(amb_array, root=0)
        spread_b_block_gather = block_comm.gather(spread_b_array, root=0)
        spread_a_block_gather = block_comm.gather(spread_a_array, root=0)

        if block_comm_rank == 0:
            bg = np.array(bg_block_gather).flatten().reshape(NumXGrid_sparse, NumYGrid_sparse).T
            amb = np.array(amb_block_gather).flatten().reshape(NumXGrid_sparse, NumYGrid_sparse).T

            tr = tr_from_bin[bin_da_start + 13 * vari_in + int(level_in_key) - 1]

            tr = np.flip(tr, axis=0)
            bg = np.flip(bg, axis=0)
            amb = np.flip(amb, axis=0)
            an = bg + amb

            tr_theta = tr * lat_theta
            bg_theta = bg * lat_theta
            an_theta = (bg + amb) * lat_theta

            spread_b = np.array(spread_b_block_gather).flatten().reshape(NumXGrid_sparse, NumYGrid_sparse).T
            spread_a = np.array(spread_a_block_gather).flatten().reshape(NumXGrid_sparse, NumYGrid_sparse).T

            rmse_theta_6090S = cal_rmse(an_theta[id_lat[0]:id_lat[1], :], tr_theta[id_lat[0]:id_lat[1], :])
            rmse_theta_3060S = cal_rmse(an_theta[id_lat[1]:id_lat[2], :], tr_theta[id_lat[1]:id_lat[2], :])
            rmse_theta_0030S = cal_rmse(an_theta[id_lat[2]:id_lat[3], :], tr_theta[id_lat[2]:id_lat[3], :])
            rmse_theta_0030N = cal_rmse(an_theta[id_lat[3]:id_lat[4], :], tr_theta[id_lat[3]:id_lat[4], :])
            rmse_theta_3060N = cal_rmse(an_theta[id_lat[4]:id_lat[5], :], tr_theta[id_lat[4]:id_lat[5], :])
            rmse_theta_6090N = cal_rmse(an_theta[id_lat[5]:id_lat[6], :], tr_theta[id_lat[5]:id_lat[6], :])
            rmse_theta_level = cal_rmse(an_theta, tr_theta)

            spread_b_level = np.mean(spread_b)
            spread_a_level = np.mean(spread_a)

        # ---------- Group communicator ----------
        group_draw_tag = np.arange(0, Numproc, Numblock)
        group_draw = comm.Get_group()
        group_draw = group_draw.Incl(group_draw_tag)
        group_draw_comm = comm.Create(group_draw)

        if group_draw_comm != MPI.COMM_NULL:
            group_draw_comm_rank = group_draw_comm.Get_rank()
            color_draw = group_draw_comm_rank / Numlevel
            draw_comm = group_draw_comm.Split(color_draw, group_draw_comm_rank)

            tr_theta_allgather = draw_comm.allgather(tr_theta)
            an_theta_allgather = draw_comm.allgather(an_theta)
            spread_b_allgather = draw_comm.allgather(spread_b)
            spread_a_allgather = draw_comm.allgather(spread_a)

            rmse_global_theta = cal_rmse(np.array(an_theta_allgather), np.array(tr_theta_allgather))
            spread_b_global = np.mean(np.array(spread_b_allgather))
            spread_a_global = np.mean(np.array(spread_a_allgather))

            va_theta.append([
                rmse_theta_6090N, rmse_theta_3060N, rmse_theta_0030N,
                rmse_theta_0030S, rmse_theta_3060S, rmse_theta_6090S,
                rmse_theta_level, rmse_global_theta,
                spread_b_level, spread_a_level, spread_b_global, spread_a_global,
            ])

            pp = [runtime, curr_time, level_in_key, level_in, variable_in_key, pic_path, cc_case, casename, input_path]
            plotlev(bg, an, tr, va_theta, pp)

            # ---------- 汇总并输出结果 ----------
            va_print_gather = np.array(group_draw_comm.gather(rmse_global_theta, root=0))
            va_print_gather_spread = np.array(group_draw_comm.gather(spread_b_global, root=0))
            va_print_lev_gather = np.array(group_draw_comm.gather(rmse_theta_level, root=0))

            if group_draw_comm_rank == 0:
                va_print_id = [int(x * Numlevel) for x in range(len(vari_norm) + len(vari_surf))]
                va_print = [va_print_gather[x] for x in va_print_id]
                va_print_spread = [round(va_print_gather_spread[x], 6) for x in va_print_id]
                va_print.extend(va_print_spread)
                va_print.append(curr_time)

                vari_with_time = vari + ['current_time']

                dat_path = f'{pic_path}/vv{casename}.dat'
                mode = 'w' if time_in == 0 else 'a'
                with open(dat_path, mode) as f:
                    if time_in == 0:
                        f.write(str(vari_with_time) + '\n')
                    f.write(str(va_print) + '\n')

                for levprint in range(Numlevel):
                    va_lev_print_id = [x * Numlevel + levprint for x in range(len(vari_norm))]
                    va_lev_print = [va_print_lev_gather[x] for x in va_lev_print_id] + [curr_time]
                    lev_print = vari_norm_lev_id[levprint]
                    titlep = vari_norm + ['current_time']

                    lev_dat_path = f'{pic_path}/vv_{lev_print}_{casename}.dat'
                    if time_in == 0:
                        with open(lev_dat_path, 'w') as f:
                            f.write(str(titlep) + '\n')
                    with open(lev_dat_path, 'a') as f:
                        f.write(str(va_lev_print) + '\n')

            draw_comm.Free()
            group_draw_comm.Free()
            block_comm.Free()

    curr_time_from_start += timedelta(seconds=delta_seconds)

t_end = time.time()
if rank == 0:
    print(f"Total time: {t_end - t_start:.2f}s")
