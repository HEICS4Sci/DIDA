#import redis
#import json
import numpy as np
from datetime import datetime,timedelta
import cal_indicator as indicator
import os
import time
import configparser
import sys
import re


t_start=time.time()

pic_path=sys.argv[1]
input_path=sys.argv[2]
job_num=sys.argv[3]

#input_path=sys.argv[2]
#-----------------------------------

cf = configparser.ConfigParser()
#cf.read("../namelist/initial_for_obstat.input")
#cf.read(input_path)
cf.read(input_path)

namelistfile=eval(cf.get("obstat_ini", "namelist_file"))

f=open(namelistfile)
t=f.read()

#-------------------------------set redis-------------------------------------

path_nc=eval(cf.get("obstat_ini", "path_nc"))
mpas_or_gmcore=eval(cf.get("obstat_ini","mpas_or_gmcore"))
nc_or_redis=eval(cf.get("obstat_ini","nc_or_redis"))


redisaddress = eval(cf.get("obstat_ini", "redis_address")).split(',')
redisaddress = [x.split(':') for x in redisaddress]
redisaddress = np.array(redisaddress)

startup_nodes = []
address_id = 0
for x in redisaddress:
   host = redisaddress[address_id,0]
   port = redisaddress[address_id,1]
   redis_dictionary = {"host":host, "port":int(port)}
   startup_nodes.append(redis_dictionary)
   address_id = address_id+1

print(startup_nodes)

#startup_nodes = [      
    #{"host":"192.168.1.1", "port":6379},
    #{"host":"192.168.1.2", "port":6379},
    #{"host":"192.168.1.3", "port":6379}
#]


#conn = RedisCluster(startup_nodes=startup_nodes, decode_response


##################start_change #########start_change #############start_change ###########start_change#########
casename = eval(cf.get("obstat_ini", "case_name")) #'case_yz'
#print(casename)

#------------------------------set time-------------------------------------

#redis_da_start_time = conn.hget(casename,'da_start_time')
pattern=re.compile('da_start_time *= (.*)')
result=pattern.findall(t)
redis_da_start_time=result[0]
da_start0,da_start1,da_start2,da_start3,da_start4 = redis_da_start_time.split(',',4)
da_start_time = datetime(int(da_start0),int(da_start1),int(da_start2),int(da_start3),int(da_start4))

#delta_seconds = int(conn.hget(casename,'da_in_seconds')) #5*60
pattern=re.compile('da_in_seconds *= (.*)')
result=pattern.findall(t)
delta_seconds=int(result[0])



start_time_get = eval(cf.get("obstat_ini", "obsstat_start_time"))
start0,start1,start2,start3,start4 = start_time_get.split(',',4)
start_time = datetime(int(start0),int(start1),int(start2),int(start3),int(start4))

end_time_get = eval(cf.get("obstat_ini", "obsstat_end_time"))
end0,end1,end2,end3,end4 = end_time_get.split(',',4)
end_time = datetime(int(end0),int(end1),int(end2),int(end3),int(end4))
run_end_time = end_time.strftime("%Y%m%d%H%M")

Numtime_to_start = int((start_time-da_start_time).total_seconds() // delta_seconds )

#print(Numtime_to_start)

if (start_time-da_start_time).total_seconds() % delta_seconds == 0:
    run_start_time = start_time
else:
    run_start_time = da_start_time
    for i in range(0,Numtime_to_start+1):
        run_start_time = run_start_time + timedelta(seconds = delta_seconds)

Numtime = int(((end_time-run_start_time).total_seconds()) // delta_seconds + 1) 


#print('start time:',run_start_time)
#print('numtime:',Numtime)

#------------------------------set space------------------------------------

#NumYGrid = int(conn.hget(casename,'num_lat')) #180
#NumXGrid = int(conn.hget(casename,'num_lon')) #360

#NumYGrid = int(conn.hget(casename,'num_lat')) #180
pattern=re.compile('num_lat *= (.*)')
result=pattern.findall(t)
NumYGrid=int(result[0])

#NumXGrid = int(conn.hget(casename,'num_lon')) #360
pattern=re.compile('num_lon *= (.*)')
result=pattern.findall(t)
NumXGrid=int(result[0])


#obs_stat_interval_lat = int(conn.hget(casename,'obs_stat_interval_lat'))
pattern=re.compile('obs_stat_interval_lat *= (.*)')
result=pattern.findall(t)
obs_stat_interval_lat=int(result[0])

#obs_stat_interval_lon = int(conn.hget(casename,'obs_stat_interval_lon'))
pattern=re.compile('obs_stat_interval_lon *= (.*)')
result=pattern.findall(t)
obs_stat_interval_lon=int(result[0])


if obs_stat_interval_lat == 1:
	NumYGrid_sparse = NumYGrid
	NumXGrid_sparse = NumXGrid
else:
	NumYGrid_sparse = NumYGrid // obs_stat_interval_lat +2
	NumXGrid_sparse = NumXGrid // obs_stat_interval_lon +2


#NumZGrid = int(conn.hget(casename,'mpas_num_lev')) #26
pattern=re.compile('mpas_num_lev *= (.*)')
result=pattern.findall(t)
NumZGrid=int(result[0])


#delta_lev_id = int(conn.hget(casename,'obs_stat_interval_vertical')) #4
pattern=re.compile('obs_stat_interval_vertical *= (.*)')
result=pattern.findall(t)
delta_lev_id=int(result[0])

#mpas_num_lev_start = int(conn.hget(casename,'mpas_num_lev_start'))
pattern=re.compile('mpas_num_lev_start *= (.*)')
result=pattern.findall(t)
mpas_num_lev_start=int(result[0])

pattern = re.compile('obs_root_path *= (.*)')
result=pattern.findall(t)
std_path = eval(cf.get("obstat_ini", "std_path"))

# bin 真实场层数：Fuxi 70 / Fengwu 69，由 run.py 从 namelist 写入 ini
try:
    bin_num_lev = int(cf.get("obstat_ini", "bin_num_lev", fallback="69"))
except (TypeError, ValueError):
    bin_num_lev = 69
# bin 中 DA 变量起始槽位：Fuxi 5 / Fengwu 4
try:
    bin_da_start = int(cf.get("obstat_ini", "bin_da_start", fallback="4"))
except (TypeError, ValueError):
    bin_da_start = 5 if bin_num_lev == 70 else 4

vari_all = eval(cf.get("obstat_ini", "obsstat_var_name")).split(',')

prob_vari_surf = ['ps']

vari_surf = [x for x in vari_all if x in prob_vari_surf]
vari_norm = [x for x in vari_all if x not in prob_vari_surf]

#print(vari_norm)

#print(NumZGrid)
#print(-delta_lev_id)

vari_norm_lev_id_ave = [x for x in np.arange(NumZGrid,mpas_num_lev_start-1,-delta_lev_id)]
#print(vari_norm_lev_id_ave)
#vari_norm_lev_id_add = [1]

vari_norm_lev_id = vari_norm_lev_id_ave#+vari_norm_lev_id_add
vari_surf_lev_id = [0]
#vari_norm_lev_id = [1,32,40,59]
#vari_surf_lev_id = [60]

Numblock=eval(cf.get("obstat_ini", "numblock"))
NumYblock=NumYGrid_sparse//Numblock
NumXblock=NumXGrid_sparse//Numblock

#-------------------------------set hash-key name---------------------------

res_in_key = str(NumXGrid)+'x'+str(NumYGrid)
#res_in_key = str(360)+'x'+str(180)
#deg = eval(conn.hget(casename,'atm_mpas_sceneid')) 
pattern=re.compile('atm_mpas_sceneid *= (.*)')
result=pattern.findall(t)
deg=eval(result[0])

#test_case = eval(conn.hget(casename,'test_case'))
pattern=re.compile('test_case *= (.*)')
result=pattern.findall(t)
test_case=eval(result[0])

#print(deg)

if mpas_or_gmcore == 1:
        cc_case = deg.split('-',2)[2]
else:
        cc_case = deg


#print('cc_case',cc_case)

#print(deg)

hashkey_lat = 'lat:'+res_in_key #'lat:1deg-201902'
hashkey_lon = 'lon:'+res_in_key

#print(hashkey_lat)

hashkey_tr = 'realfield:'+deg+':'+res_in_key #'realfield:1deg-201902'
#hashkey_bg = 'axbfield:'+casename+':'+deg+':'+res_in_key
#hashkey_amb = 'ambfield:'+casename+':'+deg+':'+res_in_key

#hashkey_tr = 'yuz:2580x1260' #'realfield:1deg-201902'
#hashkey_bg = 'yuz:'+res_in_key
#hashkey_amb = 'yuz:'+res_in_key
bg_name_nc = 'axbfield_'+casename+'_'+deg+'_'+res_in_key
amb_name_nc = 'ambfield_'+casename+'_'+deg+'_'+res_in_key
hashkey_bg = bg_name_nc
hashkey_amb = amb_name_nc
#print(hashkey_tr)
#print(hashkey_bg)


##################end_change #########end_change #############end_change ###########end_change################
#------------------------------prepare---------------------------------------


Numlevel = len(vari_norm_lev_id)
#Numproc = Numlevel*(len(vari_norm))+len(vari_surf)
Numproc = (Numlevel*(len(vari_norm))+len(vari_surf))*Numblock
rank_gather = 0

#print(Numproc)

vari = vari_norm + vari_surf

vari_lev_group_id = []
for x in vari_norm:
   vari_lev_group_id.append(vari_norm_lev_id)
for x in vari_surf:
   vari_lev_group_id.append(vari_surf_lev_id)
#vari_lev_id = np.array(vari_lev_group_id)
vari_lev_id = vari_lev_group_id
print("vari_lev_id:",vari_lev_id)

#######################################################################
lat_key_get = []
for lat_in in range(1,NumYGrid+1):
        lat_key_str = str(lat_in)+':'+'lat'
        lat_key_get.append(lat_key_str)

lon_key_get = []
for lon_in in range(1,NumXGrid+1):
        lon_key_str = str(lon_in)+':'+'lon'
        lon_key_get.append(lon_key_str)

#lat_get = conn.hmget(hashkey_lat, lat_key_get)
#lon_get = conn.hmget(hashkey_lon, lon_key_get)

#lat_get = np.arange(-90,90,180/1260)
#lon_get = np.arange(0,360,360/2560)

#lat_get = [float(x) for x in lat_get]
#lon_get = [float(x) for x in lon_get]

avg_lat = 180 / (NumYGrid-1)

lat_get = np.arange(90,-90-avg_lat+1e-6,-180/(NumYGrid-1))

lon_get = np.arange(0,360,360/(NumXGrid))

lat_theta_get = [[np.cos(x*np.pi/180)] for x in lat_get]
#lat_theta = lat_theta_get[0:-1:obs_stat_interval_lat]+lat_theta_get[-1]


lat = np.array(lat_get)
lon = np.array(lon_get)


#lat_get_0 = lat_get[0:-1:obs_stat_interval_lat]#+lat_theta_get[-1]
#lat_get_0.append(lat_get[-1])
#lat_get = np.array(lat_get_0)



#lat_theta = np.array(lat_theta_get)
#print(lat_theta)
#lat_theta_get_range=np.arange(0,NumYGrid_sparse-1,obs_stat_interval_lat)
#lat_theta=[float(lat_theta_get[x]) for x in lat_theta_get_range]
#print("lat_theta_get_0",lat_theta_get[14])
#print("lat_theta_get_-1",lat_theta_get[-15])
lat_theta_get_0 = lat_theta_get[0:-1:obs_stat_interval_lat]#+lat_theta_get[-1]
lat_theta_get_0.append(lat_theta_get[-1])
lat_theta = np.array(lat_theta_get_0)
#print(lat_theta)
#print('len_lat_theta', len(lat_theta))


#id_interval = len(lat)//6
#id_lat = np.arange(0,len(lat)+1,id_interval)


#id_interval = NumYGrid_sparse//6
#id_lat = np.arange(0,NumYGrid_sparse+1,id_interval)

#print("lat_get",lat_get)

id_lat = [0,1,2,3,4,5,6]
len6090S=len([x for x in lat_get if x >= -90 and x <= -60])
id_lat[1] = id_lat[0]+len6090S
len3060S=len([x for x in lat_get if x >= -60 and x <= -30])
id_lat[2] = id_lat[1]+len3060S
len0030S=len([x for x in lat_get if x >= -30 and x <= 0])
id_lat[3] = id_lat[2]+len0030S
len0030N=len([x for x in lat_get if x >= 0 and x <= 30])
id_lat[4] = id_lat[3]+len0030N
len3060N=len([x for x in lat_get if x >= 30 and x <= 60])
id_lat[5] = id_lat[4]+len3060N
len6090N=len([x for x in lat_get if x >= 60 and x <= 90])
id_lat[6] = id_lat[5]+len6090N

print(len6090S,len3060S,len0030S)



#后面细改

#########################################取背景场，真实场，分析场，诊断绘图##########################################

va = []
va_theta = []
runtime = []
curr_time_from_start = run_start_time
curr_time = curr_time_from_start.strftime("%Y%m%d%H%M")

rmse_dict = {}

for proc_in in range(0, Numproc):
    proc_for_norm = Numlevel*(len(vari_norm))*Numblock
    
    if proc_in < proc_for_norm:
        level_in = proc_in // Numblock % Numlevel
        vari_in = proc_in // Numblock // Numlevel
    else:
        level_in = 0
        #vari_in = len(vari_norm)-1 + (nl_end - proc_for_norm)
        vari_in = len(vari_norm)-1 + ((nl_start//Numblock+1) - int(proc_for_norm//Numblock))


    level_in_key_list = vari_lev_id[vari_in]
    level_in_key = level_in_key_list[level_in]

    variable_in_key = vari[vari_in]

    rmse_key = variable_in_key+'_'+str(level_in_key)

    rmse_dict[rmse_key] = []
    
    #print(proc_in, rmse_key)

timelist = []

for time_in in range(0,Numtime):


    time_in_key = curr_time
    timelist.append(curr_time)

    time_check_nc = curr_time_from_start
    #time_check_nc = time_check_nc.strftime("%Y%m%d%H%M")

    curr_tr_bin = std_path + '/' + time_check_nc.strftime('%Y-%m-%d-%H_%M') + '_00.bin'
    tr_from_bin = np.fromfile(curr_tr_bin, dtype='float32')
    tr_from_bin = tr_from_bin.reshape(bin_num_lev,NumYGrid,NumXGrid)


    res_path = path_nc + 'axa_' + time_check_nc.strftime('%Y%m%d%H%M') + '.bin'
    res = np.fromfile(res_path, dtype='float32')
    res = res.reshape(bin_num_lev,NumYGrid,NumXGrid)
    
    for proc_in in range(0, Numproc):
        proc_for_norm = Numlevel*(len(vari_norm))*Numblock
        
        if proc_in < proc_for_norm:
            level_in = proc_in // Numblock % Numlevel
            vari_in = proc_in // Numblock // Numlevel
        else:
            level_in = 0
            #vari_in = len(vari_norm)-1 + (nl_end - proc_for_norm)
            vari_in = len(vari_norm)-1 + ((nl_start//Numblock+1) - int(proc_for_norm//Numblock))


        level_in_key_list = vari_lev_id[vari_in]
        level_in_key = level_in_key_list[level_in]

        variable_in_key = vari[vari_in]
       
        #print(proc_in, level_in_key, variable_in_key)
        ans_z = res[bin_da_start+13*vari_in+level_in_key-1]
        std_z = tr_from_bin[bin_da_start+13*vari_in+level_in_key-1]
        std_z = std_z * lat_theta

        ans_z = ans_z * lat_theta

        rmse = np.sqrt( np.mean( np.square( ans_z - std_z ) ) )
        rmse_key = variable_in_key+'_'+str(level_in_key)
        rmse_dict[rmse_key].append(rmse)

    curr_time_from_start = curr_time_from_start + timedelta(seconds = delta_seconds)
    curr_time = curr_time_from_start.strftime("%Y%m%d%H%M")




t_end=time.time()
print("end-start:",t_end - t_start)

if not os.path.exists(pic_path):
    os.makedirs(pic_path)

for lev in range(0,Numlevel):
    f = open(pic_path+'/rmse_'+str(lev+1)+'.dat', 'w')
    title_list = []
    for item in vari:
        title_list.append(item)
    title_list.append('currtime')
    f.write(str(title_list)+'\n')
    for idx in range(0,Numtime):
        val_list = []
        for item in vari:
            rkey = item + '_' + str(lev+1)
            val_list.append(rmse_dict[rkey][idx])
        val_list.append(timelist[idx])
        f.write(str(val_list)+'\n')
    f.close()

