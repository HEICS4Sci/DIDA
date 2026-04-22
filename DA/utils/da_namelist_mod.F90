module da_namelist_mod
  use iso_c_binding
  implicit none

  !! share
  !character(256) :: atm_mpas_sceneid = 'N/A'
  !character(256) :: case_name = 'N/A'
  !character(256) :: redis_address = 'N/A'

  ! character(2) :: atm_mpas_sceneid = '3'
  ! integer :: num_lon=360
  ! integer :: num_lat=180
  ! integer :: da_in_seconds=10800
  ! integer :: da_start_time_array(5) = (/2019,6,7,0,0/)

  !integer atm_num_lev
  !integer atm_ensemble

  !integer :: da_mode = 0
  !integer :: da_asynchronous = 0
  !integer :: da_ensemble = 0
  !integer :: da_in_seconds = 10800

  !integer :: da_x_proc_num = 0
  !integer :: da_y_proc_num = 0

  ! da
  real(8) :: da_loc_distance = 0.0
  real(8) :: da_vert_distance = 0.0
  real(8) :: da_inflation_factor = 1.0
  real(8) :: da_polar_letkf_lat = 90.0
  logical :: da_gc_enable = .false.
  logical :: da_gc_enable_vertical = .false.
  logical :: da_obs_order = .false.
  integer :: da_obs_sparse = 1
  integer :: da_obs_dense = 0
  integer :: da_block_interval = 4
  integer :: da_lon_block = 1
  integer :: da_lat_block = 1
  integer :: da_vertical_interval = 32
  integer :: da_block_overlap = 2
  integer :: da_halo = 3
  integer :: da_batch_num = 1
  logical :: da_batch_large_matrix = .false.
  logical :: da_collect_matrix = .false.
  real(8) :: gamma1 = 0
  real(8) :: gamma2 = 1
  real(8) :: alpha = 0
  real(8) :: obs_err = 1.0
  integer :: da_kernel = 5
  integer :: da_conv_stride = 3
  integer :: da_pc_f = 9
  integer :: da_pc_p1 = 9
  integer :: da_pc_p2 = 9
  real(8) :: da_proc_f = 0.001
  real(8) :: da_proc_p = 0.999
  integer :: ps_pos = 1
  integer :: computing_precision = 53

  ! da_obs
  logical       :: if_regular
  integer       :: obs_hrz_interval_lon
  integer       :: obs_hrz_interval_lat
  integer       :: obs_pole_lon_num = 30   ! 极地（j=1 与 j=num_lat）经度稀疏常数：只取该数量的经度，从 1 起间隔 num_lon/obs_pole_lon_num
  real(8)       :: lat_a = 90.0
  real(8)       :: lat_b = 90.0
  integer       :: obs_vtc_interval
  character(3)  :: obs_var_name(5) = ['', '', '', '', '']
  integer       :: mpas_num_lev_start = 13
  integer       :: mpas_num_lev = 60
  integer       :: onepoint_x = 1
  integer       :: onepoint_y = 1
  integer       :: onepoint_z = 1
  character(30) :: obs_sceneid
  logical       :: if_sparse   ! 是否稀疏化观测
  logical       :: if_aircar
  logical       :: if_aircft
  logical       :: if_satwnd
  logical       :: if_adpupa
  logical       :: if_gpsro
  logical       :: if_sfcshp
  logical       :: if_adpsfc
  logical       :: polar_discard ! 是否丢弃极区观测
  integer       :: adpupa_num_lev = 32
  integer       :: gpsro_num_lev = 32
  integer       :: obs_stat_interval_lon = 10
  integer       :: obs_stat_interval_lat = 10
  integer       :: obs_stat_interval_vertical = 4
  character(256):: randn_filepath = 'N/A'

  ! perlin
  integer :: octaves
  real(c_float) :: persistence, amplitude, stretch
  integer :: num_members_files
  logical :: perlin_seed_perturb = .false.
  ! 初值文件数上限 153；层数上限需 >= Fengwu(69) 与 Fuxi(70)，取 80 兼容后续
  integer, dimension(153) :: perlin_member_counts = 1
  real(c_float), dimension(80) :: perlin_std_profile

  namelist /namelist_da/ &
    da_loc_distance, da_vert_distance, da_inflation_factor, da_gc_enable, da_gc_enable_vertical, da_obs_order, &
    da_obs_dense, da_obs_sparse, da_polar_letkf_lat, da_block_interval, da_lon_block, da_lat_block, da_vertical_interval, &
    da_block_overlap, da_halo, da_batch_num, da_batch_large_matrix, da_collect_matrix, gamma1, gamma2, alpha, da_kernel, &
    da_conv_stride, da_pc_f, da_pc_p1, da_pc_p2, da_proc_f, da_proc_p, computing_precision

  namelist /namelist_obs/ &
    ps_pos, if_regular, obs_hrz_interval_lon, obs_hrz_interval_lat, obs_pole_lon_num, lat_a, lat_b, obs_vtc_interval, &
    obs_var_name, obs_err, mpas_num_lev_start, mpas_num_lev, onepoint_x, onepoint_y, onepoint_z, obs_sceneid, &
    if_sparse, if_aircar, if_aircft, if_satwnd, if_adpupa, if_gpsro, if_sfcshp, if_adpsfc, &
    polar_discard, adpupa_num_lev, gpsro_num_lev, obs_stat_interval_lon, obs_stat_interval_lat, obs_stat_interval_vertical, randn_filepath

  namelist /namelist_perlin/ octaves, persistence, amplitude, stretch, num_members_files, perlin_seed_perturb, perlin_member_counts, perlin_std_profile
contains

  subroutine parse_namelist(file_path)

    character(*), intent(in) :: file_path

    open (10, file=file_path, status='old')
    rewind (10)
    read (10, nml=namelist_da)
    rewind (10)
    read (10, nml=namelist_obs)
    rewind (10)
    read (10, nml=namelist_perlin)
    close (10)
  end subroutine parse_namelist

end module da_namelist_mod
