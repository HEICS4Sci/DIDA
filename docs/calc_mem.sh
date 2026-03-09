# 必填: 全局格点数、进程数、集合数、观测上界 M、局地观测数 O、同化层数和 da_nmax
# 9km Fuxi
#python3 calc_mem.py --num_grids 453852000 --n_procs 16 --ens 16 --O 80000 --da_nmax 65 --no-gt-io --no-bin-out
#python3 calc_mem.py --num_grids 453852000 --n_procs 128 --ens 153 --O 80000 --da_nmax 65 --no-gt-io --no-bin-out

# 25km Fengwu（公式约 4GB；若实测约 8GB 可加 --scale 2）
python3 calc_mem.py --num_grids 71638560 --n_procs 16 --ens 16 --O 80000 --da_nmax 65 --no-gt-io --no-bin-out
# python3 calc_mem.py --num_grids 71638560 --n_procs 16 --ens 16 --O 80000 --da_nmax 65 --no-gt-io --no-bin-out --scale 2
# python3 calc_mem.py --num_grids 71638560 --n_procs 256 --ens 153 --O 80000 --da_nmax 65 --no-gt-io --no-bin-out

# 从 validate 的 namelists.input 自动解析参数（含 dnn_max/GT 详式）
# python3 calc_mem.py --from-namelist ../test/validate/namelists.input --O 80000

# 100km Fengwu
#python3 calc_mem.py --num_grids 2260992 --n_procs 16 --ens 16 --O 80000 --da_nmax 65 --no-gt-io --no-bin-out


# python3 calc_mem.py --num_grids 1000000 --n_procs 64 --ens 20 --O 5000 --da_nmax 100

# # 短选项
# python3 calc_mem.py -g 1000000 -p 64 -e 20 -m 102400 -O 5000 -n 100

# # 不需要 GT IO / bin 输出 时
# python3 calc_mem.py -g 1000000 -p 64 -e 20 -O 5000 -n 100 --no-gt-io --no-bin-out

# # 输出字节数
# python3 calc_mem.py -g 1000000 -p 64 -e 20 -O 5000 -n 100 --bytes