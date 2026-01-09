import matplotlib
matplotlib.use('Agg')
import configparser
from mpi4py import MPI
import sys
import numpy as np
import matplotlib.pyplot as plt
from datetime import datetime
from matplotlib.ticker import MultipleLocator

comm = MPI.COMM_WORLD
rank = comm.Get_rank()


pic_path=sys.argv[1]
input_path = "../namelist/initial_for_obstat.input"
cf = configparser.ConfigParser()
cf.read(input_path)

casebag = eval(cf.get("case_ini", "casename_bag")).split(',')
casename = eval(cf.get("case_ini", "casename_plot")).split(',')
casepath = eval(cf.get("case_ini", "casepath"))
# mpas_num_lev = int(cf.get("case_ini", "mpas_num_lev"))
# mpas_num_lev_start = int(cf.get("case_ini", "mpas_num_lev_start"))
# delta_lev_id = int(cf.get("case_ini", "stat_interval_vertical"))
var_name = eval(cf.get("case_ini", "var_name")).split(',')
case_start_time = eval(cf.get("case_ini", "case_start_time"))
case_end_time = eval(cf.get("case_ini", "case_end_time"))
start0,start1,start2,start3,start4 = case_start_time.split(',',4)
end0,end1,end2,end3,end4 = case_end_time.split(',',4)
start_time = datetime(int(start0),int(start1),int(start2),int(start3),int(start4)).strftime("%Y%m%d%H%M")
end_time = datetime(int(end0),int(end1),int(end2),int(end3),int(end4)).strftime("%Y%m%d%H%M")

casename_in_key=casename[rank%len(casename)]
casebag_in_key=casebag[rank%len(casebag)]

f = open(casepath+casebag_in_key+'/vv'+'fengwu_test'+'.dat', 'r')

lineid=0
numsplit=len(var_name)+1
value=[]
for line in f.readlines():
    line = line.strip('[')
    line = line.strip(']\n')
    if lineid == 0:
        title = line.split(',',numsplit)
        title = [eval(x) for x in title]
    else:
        v = line.split(',')
        v = [eval(x) for x in v]
        value.append(v)
    lineid=lineid+1

value=np.array(value)
print(value[:,-1].tolist())
id_start=value[:,-1].tolist().index(start_time)
id_end=value[:,-1].tolist().index(end_time)
id_var=[title.index(x) for x in var_name]
print("title",title)
print(id_var)

value_send = value[id_start:id_end+1,:].tolist()
value_gather = comm.gather(value_send, root=0)

linecolor=["red",[0,0.5,0],"blue","black","red",[0,0.5,0],"blue","black"]
linestyle=["-","-","-","-","--","--","--","--"]
# linecolor=["black","black"]
# linestyle=["-","--"]
# linestyle=["-","-","-","-","-","-","-","-","-"]
#linecolor=["red","red","blue","blue","black","black"]
#linecolor=["black",[120/255,0,136/255],[90/255,0,184/255],[70/255,0,245/255],[0,170/255,225/255],[0,200/255,200/255],[0,200/255,125/255],[195/255,255/255,0]]
#linestyle=["-","--","--","--","--","--","--","--"]


if rank == 0:
    print(len(value_gather))
    print(len(value_gather[0]))
    value_array=np.array(value_gather)
    print("len_value:",len(value_array[0,0,:]))
    fig = plt.figure(figsize=(20, 10))

    createVar = locals()
    for i in range(0,len(id_var)):
        createVar["axes"+str(i)] = plt.axes([0.05+0.25*i, 0.52, 0.18, 0.2])
        max_rmse = np.zeros([len(casename)])
        for j in range(0, len(casename)):
            if i < len(id_var):
                array_plot= [float(x) for x in value_array[j,:,id_var[i]]]
                array_plot=np.array(array_plot)
                array_plot = np.where(array_plot < -99, np.nan, array_plot)
            else:
                array_plot= [float(x) for x in value_array[j,:,-2]]
                array_plot=np.array(array_plot)
                array_plot = np.where(array_plot < -99, np.nan, array_plot)
            print(array_plot)
            createVar["axes"+str(i)].plot(np.arange(1, len(array_plot)+1),array_plot,color=linecolor[j],label=casename[j],linestyle=linestyle[j], linewidth=2)
            print("qsm",casename[j], var_name[id_var[i]], np.mean(array_plot))
            max_rmse[j] = np.nanmax(array_plot)
        # if (i == 0):
        #     plt.text(1.2, 3.2, '(a)', size=20)
        #     createVar["axes"+str(i)].set_ylim(0.5, 3)
        # elif (i == 1):
        #     plt.text(1.2, 3.2, '(b)', size=20)
        #     createVar["axes"+str(i)].set_ylim(0.5, 3)
        # elif (i == 2):
        #     plt.text(1.2, 3.2, '(c)', size=20)
        #     createVar["axes"+str(i)].set_ylim(0.5, 4)
        # elif (i == 3):
        #     plt.text(1.2, 3.2, '(d)', size=20)
        #     createVar["axes"+str(i)].set_ylim(0.5, 4)
        # elif (i == 4):
        #     plt.text(1.2, 3.2, '(e)', size=20)
        #     createVar["axes4"].set_ylim(0.5, 4)
        plt.tick_params(labelsize=20)
        plt.xlim([1, len(array_plot)])
        # plt.ylim([0.5, 4])
        plt.xticks(fontsize=20)
        plt.yticks(fontsize=20)
        plt.xlabel('timestep', fontsize=20)
        plt.grid(b=True, which='major', axis='both', linestyle='--')
        createVar["axes"+str(i)].xaxis.set_minor_locator(MultipleLocator(1))
        createVar["axes"+str(i)].tick_params(top=True, right=True, which='both', direction='in')
        if (var_name[id_var[i]] == 'u'):
            plt.ylabel('RMSE of u (m/s)', fontsize=20)
        elif (var_name[id_var[i]] == 'v'):
            plt.ylabel('RMSE of v (m/s)', fontsize=20)
        elif (var_name[id_var[i]] == 'pt'):
            plt.ylabel('RMSE of pt (K)', fontsize=20)
        elif (var_name[id_var[i]] == 'phi'):
            plt.ylabel('RMSE of z (m^2/s^2)', fontsize=20)
        elif (var_name[id_var[i]] == 'q'):
            plt.ylabel('RMSE of q', fontsize=20)
        if (i==1):
            plt.legend(loc='center',bbox_to_anchor=(1.5, -0.45), fontsize=20, frameon=False, ncol=4)
            leg = plt.gca().get_legend()
            ltext = leg.get_texts()
    # print(plt.ylim([1, len(array_plot)]))
    # plt.savefig(pic_path+"/"+"global_rmse-"+casename[0]+"-"+casename[1]+".png", dpi=600, bbox_inches = 'tight')
    plt.savefig(pic_path+"/"+"global_rmse-"+casename[0]+"-"+casename[1]+".png", bbox_inches = 'tight')

#    fig = plt.figure(figsize=(20, 10))
#
#    createVar = locals()
#    for i in range(0,len(id_var)):
#        createVar["axes"+str(i)] = plt.axes([0.05+0.3*i, 0.05, 0.25, 0.2])
#        max_rmse = np.zeros([len(casename)])
#        for j in range(0, len(casename)):
#            if i < len(id_var):
#                array_plot= [float(x) for x in value_array[j,:,id_var[i]+len(id_var)]]
#                array_plot=np.array(array_plot)
#                array_plot = np.where(array_plot < -99, np.nan, array_plot)
#            else:
#                array_plot= [float(x) for x in value_array[j,:,-2]]
#                array_plot=np.array(array_plot)
#                array_plot = np.where(array_plot < -99, np.nan, array_plot)
#            createVar["axes"+str(i)].plot(np.arange(1, len(array_plot)+1),array_plot,color=linecolor[j],label=casename[j],linestyle=linestyle[j], linewidth=2)
#            max_rmse[j] = np.nanmax(array_plot)
#        if (i == 0):
#            plt.text(2, 5.8, '(a)', size=15)
#        elif (i == 1):
#            plt.text(2, 5.8, '(b)', size=15)
#        elif (i == 2):
#            plt.text(2, 5.8, '(c)', size=15)
#        plt.tick_params(labelsize=15)
#        plt.xlim([1, len(array_plot)])
#        plt.ylim([0, 6.5])
#        plt.xticks(fontsize=15)
#        plt.yticks(fontsize=15)
#        plt.xlabel('timestep', fontsize=15)
#        plt.grid(b=True, which='major', axis='both', linestyle='--')
#        createVar["axes"+str(i)].xaxis.set_minor_locator(MultipleLocator(1))
#        createVar["axes"+str(i)].tick_params(top=True, right=True, which='both', direction='in')
#        if (var_name[id_var[i]] == 'u'):
#            plt.ylabel('Prior STD of u (m/s)', fontsize=15)
#        elif (var_name[id_var[i]] == 'v'):
#            plt.ylabel('Prior STD of v (m/s)', fontsize=15)
#        elif (var_name[id_var[i]] == 'pt'):
#            plt.ylabel('Prior STD of pt (K)', fontsize=15)
#        if (i==1):
#            plt.legend(loc='center',bbox_to_anchor=(0.5, -0.35), ncol=2, fontsize=15, frameon=False)
#            leg = plt.gca().get_legend()
#            ltext = leg.get_texts()
#    plt.savefig(pic_path+"/"+"global_spread_b-"+casename[0]+"-"+casename[1]+".png", dpi=600, bbox_inches = 'tight')
