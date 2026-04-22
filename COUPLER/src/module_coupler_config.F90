module coupler_config
  use mpi
  implicit none

  type coupler_info
    integer :: ATM_DA_GROUP            = MPI_COMM_NULL
    integer :: globalrank            = MPI_PROC_NULL !MPI rank in MPI_COMM_WORLD
    integer :: globalsize                              !MPI_COMM_WORLD size
    integer :: total_np                                !total  process num
    integer :: atm_np                                  !total  process num
    integer :: da_np                                   !total  process num
    integer :: ncomps                                  !MCT component model  num
    integer :: atm_comps                                  !MCT component model  num
    integer :: da_comps                                  !MCT component model  num
  end type coupler_info

  type super_node
    integer :: snode_comm    = MPI_COMM_NULL      !super node comm
    integer :: snode_id                !super node id
    integer :: snode_rank            = MPI_PROC_NULL     !super node id
    integer :: snode_size              !super node id
    integer s_num_lon
    integer s_num_lat
    integer s_lon_ibeg
    integer s_lon_iend
    integer s_lat_ibeg
    integer s_lat_iend
    integer :: snodeinfo(4)
  end type super_node

  type atm_group_member
      integer :: atm_subgid          !atm group member num
      integer :: atm_subcomm         !atm group member comm
      integer :: atm_snodesubcomm    !atm group member comm in on super node
      integer :: snode_id            !super node tag
      integer :: atm_subrank            = MPI_PROC_NULL     !mpi_rank in atm group member comm 
      integer :: atm_subsize                                !mpi_size in atm group member comm
      integer :: atm_snodesubrank            = MPI_PROC_NULL     !mpi_rank in super node
      integer :: atm_snodesubsize            = MPI_PROC_NULL     !mpi_size in one super node
  end type atm_group_member

  !coupler constant
  integer :: DEFAULT_Id = 0
  integer :: DA_Id = 1 ! now we use DA_Id=1
  integer :: NN_Id = 2 ! now we use NN_Id=2
  integer :: ATM_Id = 1
  integer :: DEFAULT_Color = 9998
  integer :: ATM_Color = 9999
  integer :: DA_Color = 10000
  integer :: NN_Color = 10001

  integer, dimension(:), allocatable  :: atm_subid
  type(super_node) :: snode
  type(coupler_info) :: cinfo
  type(atm_group_member)   :: atm_groupmember !atm member number
  integer :: ncomps                                  !MCT component model  num
  integer :: myglobalrank, globalsize
  integer :: global_group, local_group, dida_comm

  !namelist total
  character(30)  :: case_name
  character(256) :: redis_address
  character(30) :: atm_mpas_sceneid
  character(256) :: init_root_path
  logical :: online_perlin_enabled = .false.
  ! 初值由 NN 侧提供：.true. 时 DA 不做 Perlin/离线读，只收 9002；NN 侧在线生成或离线读后发 9002
  ! 若为 .false.，则 LETKF 进程数须大于等于 NN 进程数
  logical :: init_from_nn = .false.
  character(256) :: forcing_path
  character(256) :: obs_root_path
  integer :: num_lon
  integer :: num_lat
  integer :: num_lev

  character(30)   :: vert_coord_scheme    = 'hybrid'
  character(30)   :: vert_coord_template  = 'N/A'

  ! checkpoint 参数（由 namelist_checkpoint 读取）
  logical :: checkpoint_enabled = .false.
  integer :: checkpoint_freq = 0
  character(256) :: checkpoint_path = ''
  integer :: double_checkpoint = 0
  integer :: restart_ts = 0

  namelist /namelist_checkpoint/ &
    checkpoint_enabled , &
    checkpoint_freq    , &
    checkpoint_path    , &
    double_checkpoint  , &
    restart_ts
    
  character(30)  :: atm_mpas2atm_time
  integer :: atm_phase_diff
  integer :: da_endnn_in_seconds
  integer :: da_start_time(5)
  integer :: end_time(5)
  integer :: da_in_seconds
  integer :: atm_ensemble_total
  integer :: atm_ensemble_group
  integer :: da_ensemble
  integer :: svr_ensemble
  integer :: svr_proc_num
  character(20) :: da_var_name
  character(200) :: dnn_var_name
  integer :: dnn_var_lev(10)
  integer :: is_da_var(10)
  real(8) :: lev_phs(20)
  integer :: da_asynchronous
  integer :: da_mode
  logical :: ai_use_python
  logical :: ai_share_process
  integer :: ai_num_lev
  character(256) :: ai_model_name
  ! C inference: enable/disable all C model API calls (Fengwu/Fuxi)
  logical :: cinference_enabled = .false.
  ! FengWu: 数据根目录；内部固定读取 model.yaml/weights.bin/mean.npy/std.npy
  character(500) :: cfengwu_data_path = ''
  ! FengWu/Fuxi: >1 时将 NN 进程均分为若干段，每段使用带下标目录（见 nn_coupler）
  integer :: cfengwu_data_duplication = 1
  ! Fuxi: 数据根目录（兼容传入 .../data，nn_coupler 会自动去掉末尾 /data）
  character(500) :: cfuxi_data_path = ''
  integer :: cfuxi_data_duplication = 1
  ! FengWu: config/checkpoint/mean/std (EXPTEST_ROOT=/online1/thdida_group/share/exptest; 25km=1440x721, 100km=128x256)
  character(500) :: fengwu_config_file
  character(500) :: fengwu_checkpoint_path
  character(500) :: fengwu_mean_file
  character(500) :: fengwu_std_file
  integer :: atm_group
  integer :: atm_group_num
  integer :: atm_stride
  integer :: atm_root
  integer :: da_group
  integer :: da_group_num
  integer :: da_stride
  integer :: da_px = 0
  integer :: da_py = 0
  ! DA 进程号在 (lon,lat) 进程网格上的线性化方式：
  ! lat_contiguous: 同一经度列上沿纬度连续（默认，兼容现有）
  ! lon_contiguous: 同一纬度行上沿经度连续
  character(32) :: da_proc_partition = 'lon_contiguous'
  integer :: da_root
  logical :: da_nc_enabled
  logical :: da_nc_force_fp32
  logical :: da_output_enabled = .true.
  logical :: da_run_enabled = .true.
  logical :: init_enabled = .true.
  logical :: GPTLpr_enabled = .true.
  logical :: GPTLpr_summary_enabled = .true.
  logical :: DIDA_verbose = .false.
  logical :: DIDA_gbar_enabled = .true.
  logical :: da_lbar_enabled = .true.
  logical :: decouple_enabled = .false.
  ! DA<->NN 通信中间件: 'mct' 或 'gt'，默认 mct
  character(16) :: comm_middleware = 'gtc'
  ! if_regular 且为 .true. 时，跳过 LETKF 内 obs_num 的 MPI 交换，改用与 read_obs 一致的本地计数（见 read_obs_mod::regular_obs_num_for_bounds）
  logical :: da_skip_obs_num_comm = .false.
  ! LETKF 观测 MPI：边 (本 rank, 邻居) 分组键 mod(letkf_rk+neighbour_id, da_obs_comm_ngroup)；1 表示不分组
  integer :: da_obs_comm_ngroup = 1
  ! .true.：跳过 obs_num/obs_data 的 MPI 交换，改为磁盘树状 dump+读回（需 if_regular 时跳过 obs_num MPI；见 letkf_obs）
  logical :: da_write_obs = .false.
  ! da_write_obs 时每个 rank 目录下重复子目录个数；读取用 mod(letkf_rk, da_write_obs_duplication) 选副本
  integer :: da_write_obs_duplication = 4

  !statements that specify the namelists
  namelist /namelist_total/ &
    case_name             , &
    redis_address         , &
    atm_mpas_sceneid      , &
    init_root_path        , &
    online_perlin_enabled , &
    init_from_nn          , &
    forcing_path         , &
    obs_root_path        , &
    num_lon               , &
    num_lat               , &
    num_lev               , &

    vert_coord_scheme     , &
    vert_coord_template   , &

    atm_mpas2atm_time     , &
    atm_phase_diff        , &
    da_endnn_in_seconds   , &
    da_start_time         , &
    end_time              , &
    da_in_seconds         , &
    atm_ensemble_total    , &
    atm_ensemble_group    , &
    da_ensemble           , &
    svr_ensemble          , &
    svr_proc_num          , &
    da_var_name           , &
    dnn_var_name          , &
    dnn_var_lev           , &
    is_da_var             , &
    lev_phs               , &
    da_asynchronous       , &
    da_mode               , &
    ai_use_python         , &
    ai_share_process      , &
    ai_model_name         , &
    ai_num_lev            , &
    cinference_enabled       , &
    cfengwu_data_path      , &
    cfengwu_data_duplication    , &
    cfuxi_data_path       , &
    cfuxi_data_duplication      , &
    fengwu_config_file    , &
    fengwu_checkpoint_path, &
    fengwu_mean_file      , &
    fengwu_std_file       , &
    atm_group             , &
    atm_group_num         , &
    atm_stride            , &
    atm_root              , &
    da_group              , &
    da_group_num          , &
    da_stride             , &
    da_px                 , &
    da_py                 , &
    da_proc_partition     , &
    da_root               , &
    da_nc_enabled         , &
    da_nc_force_fp32       , &
    da_output_enabled      , &
    da_run_enabled         , &
    init_enabled           , &
    GPTLpr_enabled         , &
    GPTLpr_summary_enabled , &
    DIDA_verbose       , &
    DIDA_gbar_enabled  , &
    da_lbar_enabled , &
    decouple_enabled, &
    comm_middleware, &
    da_skip_obs_num_comm, &
    da_obs_comm_ngroup, &
    da_write_obs, &
    da_write_obs_duplication

contains

  pure logical function da_partition_is_lon_contiguous()
    da_partition_is_lon_contiguous = (trim(adjustl(da_proc_partition)) == 'lon_contiguous')
  end function da_partition_is_lon_contiguous

  ! rank -> coords, coords(1)=lon block index (0-based), coords(2)=lat block index (0-based)
  pure subroutine da_rank_to_coords(rank, px, py, cx, cy)
    integer, intent(in) :: rank, px, py
    integer, intent(out) :: cx, cy

    if (da_partition_is_lon_contiguous()) then
      cx = mod(rank, px)
      cy = rank / px
    else
      cx = rank / py
      cy = mod(rank, py)
    end if
  end subroutine da_rank_to_coords

  ! coords -> rank, coords(1)=lon block index (0-based), coords(2)=lat block index (0-based)
  pure subroutine da_coords_to_rank(cx, cy, px, py, rank)
    integer, intent(in) :: cx, cy, px, py
    integer, intent(out) :: rank

    if (da_partition_is_lon_contiguous()) then
      rank = cy * px + cx
    else
      rank = cx * py + cy
    end if
  end subroutine da_coords_to_rank

end module coupler_config 
