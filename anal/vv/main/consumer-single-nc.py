from rediscluster import RedisCluster
import numpy as np
from datetime import datetime,timedelta
import testplotmulti
import os
import time
import configparser
from mpi4py import MPI 
import sys
import netCDF4 as nc

comm = MPI.COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()

# read parameter
pic_path=sys.argv[1]

cf = configparser.ConfigParser()
cf.read("../namelist/initial_for_obstat.input")
casename = eval(cf.get("obstat_ini", "case_name"))
path_nc = eval(cf.get("obstat_ini", "path_nc"))
host = eval(cf.get("obstat_ini", "redis_node"))
port = eval(cf.get("obstat_ini", "redis_port"))
start_time_get = eval(cf.get("obstat_ini", "obsstat_start_time"))
end_time_get = eval(cf.get("obstat_ini", "obsstat_end_time"))
vari_all = eval(cf.get("obstat_ini", "obsstat_var_name")).split(',')

# connect redis
startup_nodes = [{"host":host, "port":port}]
conn = RedisCluster(startup_nodes=startup_nodes, decode_responses=True)

# read namelist
redis_da_start_time = conn.hget(casename,'da_start_time')
delta_seconds = int(conn.hget(casename,'da_in_seconds')) #5*60
cc_case = eval(conn.hget(casename,'atm_mpas_sceneid'))#int(conn.hget(casename,'atm_mpas_sceneid'))
test_case = eval(conn.hget(casename,'test_case'))
NumYGrid = int(conn.hget(casename,'num_lat')) #180
NumXGrid = int(conn.hget(casename,'num_lon')) #360
NumZGrid = int(conn.hget(casename,'mpas_num_lev')) #26
mpas_num_lev_start = int(conn.hget(casename,'mpas_num_lev_start'))
delta_lev_id = int(conn.hget(casename,'obs_stat_interval_vertical')) #4
onepoint_y = int(conn.hget(casename,'onepoint_y')) 
onepoint_x = int(conn.hget(casename,'onepoint_x'))
onepoint_z = int(conn.hget(casename,'onepoint_z'))

# cal timestep
da_start_time = datetime.strptime(redis_da_start_time, '%Y,%m,%d,%H,%M').timestamp()
run_start_time = datetime.strptime(start_time_get, '%Y,%m,%d,%H,%M').timestamp()
run_end_time = datetime.strptime(end_time_get, '%Y,%m,%d,%H,%M').timestamp()

# read lon lat
res_in_key = str(NumXGrid)+'x'+str(NumYGrid)
hashkey_lat = 'lat:'+res_in_key #'lat:1deg-201902'
hashkey_lon = 'lon:'+res_in_key

lat_key_get = []
for lat_in in range(1,NumYGrid+1):
        lat_key_str = str(lat_in)+':'+'lat'
        lat_key_get.append(lat_key_str)

lon_key_get = []
for lon_in in range(1,NumXGrid+1):
        lon_key_str = str(lon_in)+':'+'lon'
        lon_key_get.append(lon_key_str)

lat_get = conn.hmget(hashkey_lat, lat_key_get)
lon_get = conn.hmget(hashkey_lon, lon_key_get)

lat_get = [float(x) for x in lat_get]
lon_get = [float(x) for x in lon_get]

lat = np.array(lat_get)
lon = np.array(lon_get)

# set rank
Numproc = len(vari_all)
nl_sec = Numproc // size
nl_res = Numproc % size
if(rank < nl_res) :
    nl_start = rank * (nl_sec + 1)
    nl_end = nl_start + nl_sec + 1
else:
    nl_start = rank * nl_sec + nl_res
    nl_end = nl_start + nl_sec

print("myrank:", rank, nl_start, nl_end)

# read data
for t in range(int(run_start_time), int(run_end_time+delta_seconds), int(delta_seconds)):
    timearray = time.localtime(t)
    curr_time = time.strftime("%Y%m%d%H%M", timearray)
    print(curr_time)

    amb_nc=nc.Dataset(path_nc+'/ambfield:'+casename+':'+cc_case+':'+res_in_key+':'+curr_time+".nc")
    if vari_all[nl_start] == 'ps':
        lev_lat = amb_nc.variables[vari_all[nl_start]][:, onepoint_x-1].reshape(1, NumYGrid)
        lev_lon = amb_nc.variables[vari_all[nl_start]][onepoint_y-1, :].reshape(1, NumXGrid)
        lat_lon = amb_nc.variables[vari_all[nl_start]][:]
    else:
        lev_lat = amb_nc.variables[vari_all[nl_start]][:, :, onepoint_x-1]
        lev_lon = amb_nc.variables[vari_all[nl_start]][:, onepoint_y-1, :]
        lat_lon = amb_nc.variables[vari_all[nl_start]][(onepoint_z-mpas_num_lev_start)//delta_lev_id, :, :]

    if vari_all[nl_start] == 'ps':
        onepoint_z_key = 0
    else:
        onepoint_z_key = onepoint_z
    print(lev_lat.shape,lev_lon.shape,lat_lon.shape)
    extent_top = NumZGrid+delta_lev_id/2
    pic_param = [curr_time, vari_all[nl_start], onepoint_z_key, extent_top, pic_path, cc_case]

    testplotmulti.ploti(lev_lat, lev_lon, lon, lat, lat_lon, pic_param)
