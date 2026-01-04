#!/bin/bash

# 检查DIDA_PLATFORM是否定义且非空
source ../../check.sh

#######################分层图 ############################################
namepath='./namelist/initial_for_obstat.input'


hashkey_get=`grep -i case_name $namepath | awk '{print $3}' | sed $'s/\'//g'`

redis_node_get=`grep -i redis_node $namepath | awk '{print $3}' | sed $'s/\'//g'`

draw_level=`grep -i draw_level $namepath | awk '{print $3}' | sed $'s/\'//g'`
draw_single=`grep -i draw_single $namepath | awk '{print $3}' | sed $'s/\'//g'`
draw_global=`grep -i draw_global $namepath | awk '{print $3}' | sed $'s/\'//g'`

numblock=`grep -i numblock $namepath | awk '{print $3}' | sed $'s/\'//g'`
redis_port=`grep -i redis_port $namepath | awk '{print $3}' | sed $'s/\'//g'`

echo "draw_level:$draw_level"
echo "draw_single:$draw_single"
echo "draw_global:$draw_global"

echo $hashkey_get
#num_z_int=(`echo $num_z | awk '{print int($0)}'`)

hashkey=$hashkey_get
redis_node=$redis_node_get

echo $hashkey
echo $redis_node_get

mpas_num_lev='mpas_num_lev'
obs_stat_interval_vertical='obs_stat_interval_vertical'
mpas_num_lev_start='mpas_num_lev_start'


num_z=`grep -i mpas_num_lev_end $namepath | awk '{print $3}' | sed $'s/\'//g'`
num_z_int=(`echo $num_z | awk '{print int($0)}'`)

echo $num_z


delta_z=`grep -i stat_interval_vertical $namepath | awk '{print $3}' | sed $'s/\'//g'`
delta_z_int=(`echo $delta_z | awk '{print int($0)}'`)


echo $num_z_int
echo $delta_z_int

mpas_start=`grep -i mpas_num_lev_start $namepath | awk '{print $3}' | sed $'s/\'//g'`
mpas_start_int=(`echo $mpas_start | awk '{print int($0)}'`)

echo $mpas_start

minus=`expr $num_z_int - $mpas_start_int`
length_norm_lev=`expr $minus / $delta_z_int + 1`
echo "length_norm_lev="$length_norm_lev

m_g=`grep -i mpas_or_gmcore $namepath | awk '{print $3}' | sed $'s/\'//g'`

################################################################################

vari_surf=("ps")

vari_get=$(sed -n "s/^[[:space:]]*obsstat_var_name[[:space:]]*=[[:space:]]*//p" "$namepath")
vari_get=${vari_get#*\'}
vari_get=${vari_get%\'*}
vari_norm_surf=(`echo $vari_get | tr ',' ' '`)
length_vari=${#vari_norm_surf[@]}
echo "length_vari="$length_vari

echo ${vari_norm_surf[@]}

length_surf_vari=0
for x in ${vari_norm_surf[@]}
do
    [[ ${vari_surf[@]/$x/} != ${vari_surf[@]} ]] && length_surf_vari=`expr $length_surf_vari + 1` || echo $x
done
echo "length_surf_vari="$length_surf_vari


length_norm_vari=`expr $length_vari - $length_surf_vari`

if [[ ! -d $1  ]]
then
    mkdir -p $1
fi

#pic_path=$(cd $1 && pwd)

pic_path=$1
#echo "$pic_path"

cd ./main/
#cd ./run/

pwd

if [ $draw_level == 1 ]
then
   n=`expr $length_norm_lev \* $length_norm_vari + $length_surf_vari`

   echo "$n"

   p=`expr $n \* $numblock`
   echo "number of processes="$p
   #if [ $m_g == 0 ]
   #then
      ##srun -n $p python consumer-level-nc-mpas.py $pic_path
      #srun -p cnall --mpi=pmi2 -n $p python consumer-level-nc-mpas.py $pic_path
   #else
   
   #mpirun -n $p python consumer-level-nc-update-corun.py ../$pic_path ../namelist/initial_for_obstat.input 1234
   
   # sw
   if [[ "$DIDA_PLATFORM" == "x86" ]]; then
      salloc -J dida-vv -n $p -p intel mpirun -n $p python consumer-level-nc-update-corun.py ../$pic_path ../namelist/initial_for_obstat.input 1234
   elif [[ "$DIDA_PLATFORM" == "sw" ]]; then
      python cal_rmse.py ../$pic_path ../namelist/initial_for_obstat.input 1234
   else
      echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
      exit 1
   fi

   echo "output to path: "$pic_path
   #salloc --exclusive -n $p -p intel mpirun -n $p python consumer-level-nc-update-corun.py ../$pic_path ../namelist/initial_for_obstat.input 1234
   #srun -p intel --mpi=pmi2 -n $p python consumer-level-nc-update-corun.py ../$pic_path ../namelist/initial_for_obstat.input 1234
   #mpirun -n $p /home/xuewei/ddn/3rdParty/anaconda3/bin/python3.7 consumer-level-nc-update-corun.py ../$pic_path ../namelist/initial_for_obstat.input 1234
   #mpiexec -n $p python consumer-level-nc-update.py $pic_path
   #sbatch dida.sbatch $p $pic_path
fi


if [ $draw_single == 1 ]
then
   n=$length_vari
   echo "$n"
   srun -p cnCPU --mpi=pmi2 -n $n consumer-single-nc.py $pic_path
   #srun -N 1 -n $n -w cn003 python consumer-single.py $pic_path
fi


if [ $draw_global == 1 ]
then
   #n=$length_vari
   n=`expr $length_norm_lev \* $length_norm_vari + $length_surf_vari`
   echo "$n"
   #srun -N 1 -n $n python consumer-global-gather.py $pic_path
fi
