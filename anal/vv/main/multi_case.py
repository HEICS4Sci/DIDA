import matplotlib
matplotlib.use('Agg')
import configparser
from mpi4py import MPI
import sys
import numpy as np
import matplotlib.pyplot as plt
import os
from datetime import datetime,timedelta
from mpl_toolkits.axisartist.parasite_axes import HostAxes, ParasiteAxes

comm = MPI.COMM_WORLD
rank = comm.Get_rank()


pic_path=sys.argv[1]
input_path = "../namelist/initial_for_obstat.input"
cf = configparser.ConfigParser()
cf.read(input_path)

casebag = eval(cf.get("case_ini", "casename_bag")).split(',')
casename = eval(cf.get("case_ini", "casename_plot")).split(',')
casepath = eval(cf.get("case_ini", "casepath"))
mpas_num_lev = int(cf.get("case_ini", "mpas_num_lev"))
mpas_num_lev_start = int(cf.get("case_ini", "mpas_num_lev_start"))
delta_lev_id = int(cf.get("case_ini", "stat_interval_vertical"))
var_name = eval(cf.get("case_ini", "var_name")).split(',')
case_start_time = eval(cf.get("case_ini", "case_start_time"))
case_end_time = eval(cf.get("case_ini", "case_end_time"))
start0,start1,start2,start3,start4 = case_start_time.split(',',4)
end0,end1,end2,end3,end4 = case_end_time.split(',',4)
start_time = datetime(int(start0),int(start1),int(start2),int(start3),int(start4)).strftime("%Y%m%d%H%M")
end_time = datetime(int(end0),int(end1),int(end2),int(end3),int(end4)).strftime("%Y%m%d%H%M")


norm_lev = [x for x in np.arange(mpas_num_lev,mpas_num_lev_start-1,-delta_lev_id)]
Numlevel = len(norm_lev)

#print("Numlevel:", Numlevel)

color_lev = rank/(len(casename))
lev_comm = comm.Split(color_lev, rank)
lev_comm_rank = lev_comm.Get_rank()
print("rank,comm_rank:",rank,lev_comm_rank)


lev_in_key=mpas_num_lev-rank//len(casename)*delta_lev_id
casename_in_key=casename[rank%len(casename)]
casebag_in_key=casebag[rank%len(casebag)]

if rank < Numlevel*len(casename):
	f = open(casepath+casebag_in_key+'/vv_'+str(lev_in_key)+'_'+casebag_in_key+'.dat', 'r')
else:
	f = open(casepath+casebag_in_key+'/vv'+casebag_in_key+'.dat', 'r')


lineid=0
numsplit=len(var_name)+1
value=[]
#print(f.readlines())
for line in f.readlines():
	line = line.strip('[')
	line = line.strip(']\n')
	if lineid == 0:
		title = line.split(',',numsplit)
		title = [eval(x) for x in title]
	else:
		v = line.split(',',numsplit)
		v = [eval(x) for x in v]
		value.append(v)
	lineid=lineid+1

#print(title)
#print(value[0])

value=np.array(value)
id_start=value[:,-1].tolist().index(start_time)
id_end=value[:,-1].tolist().index(end_time)
id_var=[title.index(x) for x in var_name]
#vari_surf=['ps']
print("title",title)
print(id_var)
#print(id_start)
#print(id_end)
#runtime=range(1,id_end-id_start+2)
runtime=value[id_start:id_end+1,-1]

value_send = value[id_start:id_end+1,:].tolist()

value_gather = lev_comm.gather(value_send, root=0)

#print(len(value_gather))
linecolor=["red","orange","green","blue","black","pink","pink","brown","grey"]
linestyle=["-","-","-","-","-","-","-","-","-"]
#linecolor=["red","red","blue","blue","black","black"]
#linestyle=["-","--","-","--","-","--"]


if lev_comm_rank == 0:
    print(len(value_gather))
    print(len(value_gather[0]))
    value_array=np.array(value_gather)
    print("len_value:",len(value_array[0,0,:]))
    fig = plt.figure(figsize=(20, 10))

    createVar = locals()

    if rank < Numlevel*len(casename):
        for i in range(0,len(id_var)):
            #plt.subplot(len(var_name),1,i+1)
            #createVar["axes"+str(i)] = HostAxes(fig, [0.025+0.3*i, 0.55, 0.3, 0.3])
            createVar["axes"+str(i)] = plt.axes([0.025+0.33*i, 0.35, 0.27, 0.3])
            #createVar["axes"+str(i)] = plt.axes([0.025, 0.75-0.2*i, 0.35, 0.15])
            #createVar["axes"+str(i)].set_ylabel(var_name[id_var[i]],fontsize=10)
            plt.title(var_name[id_var[i]],fontsize=15)
            for j in range(0,len(casename)):
                #plt.plot(value_array[j,:,id_var[i]],color='red',label=casename[j],lw=3,ls='-',marker="o",markersize=5)
                array_plot= [float(x) for x in value_array[j,:,id_var[i]]]
                createVar["axes"+str(i)].plot(runtime,array_plot,color=linecolor[j],label=casename[j],linestyle=linestyle[j])
            #createVar["axes"+str(i)].set_xlim(runtime[0],runtime[-1])
            plt.xticks(runtime[0::len(runtime)//3])
            plt.tick_params(labelsize=15)
            #createVar["axes"+str(i)].tick_params(axis='x', labelrotation=45, labelsize=10)
            maxyplot= [[float(x) for x in value_array[y,:,id_var[i]]] for y in range(0,len(casename)) ]
            #createVar["axes"+str(i)].set_ylim(0,np.array(maxyplot).max()+0.2)
            if (i==1): 
                plt.legend(loc='center', bbox_to_anchor=(0.5, -0.25), ncol=len(casename), fontsize=15)
        #fig.legend(loc='center', ncol=len(casename), fontsize=10)
        plt.savefig(pic_path+"/"+str(lev_in_key)+".png")

    else:
        for i in range(0,len(id_var)):
            #plt.subplot(len(id_var)+1,1,i+1)
            createVar["axes"+str(i)] = plt.axes([0.025+0.33*i, 0.35, 0.27, 0.3])
            plt.title(var_name[id_var[i]],fontsize=15)
            for j in range(0,len(casename)):
                ##plt.plot(value_array[j,:,id_var[i]],color='red',label=casename[j],lw=3,ls='-',marker="o",markersize=5)
                if i < len(id_var):
                    array_plot= [float(x) for x in value_array[j,:,id_var[i]]]
                    ##print(array_plot)
                else:
                    array_plot= [float(x) for x in value_array[j,:,-2]]
                    #print(array_plot)
                createVar["axes"+str(i)].plot(runtime,array_plot,color=linecolor[j],label=casename[j],linestyle=linestyle[j])
                print(casename[j])
                plt.xticks(runtime[0::len(runtime)//3])
                plt.tick_params(labelsize=15)
                #maxyplot= [[float(x) for x in value_array[y,:,id_var[i]]] for y in range(0,len(casename)) ]
                #plt.setp(plt.subplot(len(var_name)+1,1,i+1).get_xticklabels(), fontsize=6)
                #plt.setp(plt.subplot(len(var_name)+1,1,i+1).get_yticklabels(), fontsize=6)
                #plt.xlim(runtime[0],runtime[-1])
#                plt.legend(loc='center',bbox_to_anchor=(0.5, -0.135), ncol=len(casename), fontsize=9)
            if (i==1):
                plt.legend(loc='center',bbox_to_anchor=(0.5, -0.25), ncol=len(casename), fontsize=15)
        plt.savefig(pic_path+"/"+"global"+".png")



