#include "../../../prec_config.inc"

#define INDEX(i, j, k, N, L) ((i-1)*(N)*(L)+(j-1)*(L)+(k-1))

module da_coupler

  use m_MCTWorld, only: MCTWorld_init => init
  use m_MCTWorld, only: MCTWorld_clean => clean
  use m_GlobalSegMap, only: GlobalSegMap
  use m_GlobalSegMap, only: GlobalSegMap_init => init
  use m_GlobalSegMap, only: GlobalSegMap_lsize => lsize
  use m_GlobalSegMap, only: GlobalSegMap_clean => clean
  use m_GlobalSegMap, only: GlobalSegMap_Ordpnts => OrderedPoints
  use m_Rearranger, only: Rearranger
  use m_Rearranger, only: Rearranger_init => init
  use m_Rearranger, only: Rearranger_clean => clean
  use m_Rearranger, only: Rearranger_rearrange => rearrange
  use m_AttrVect, only: AttrVect
  use m_AttrVect, only: AttrVect_init => init
  use m_AttrVect, only: AttrVect_zero => zero
  use m_AttrVect, only: AttrVect_clean => clean
  use m_AttrVect, only: AttrVect_indxR => indexRA
  use m_AttrVect, only: AttrVect_importRAttr => importRAttr
  use m_AttrVect, only: AttrVect_exportRAttr => exportRAttr
  use m_Router, only: Router
  use m_Router, only: Router_init => init
  use m_Router, only: Router_init_py => init_py
  use m_Router, only: Router_clean => clean
  use m_Transfer, only: MCT_Send => send
  use m_Transfer, only: MCT_Recv => recv

  use mpi
  use da_parallel
  use coupler_config
  use pro_info
  !use redis_mod
  use da_output_mod
  use da_namelist_mod, only: obs_stat_interval_lon, obs_stat_interval_lat, &
                             obs_stat_interval_vertical, da_halo, onepoint_x, onepoint_y, onepoint_z
  use string
  use splitchar
  use var_info_mod
  use flogger
  use grid_transfer  ! grid_transfer 模块提供 gt_* 类型和子程序
  ! use fiona_mod
  !use process_mod

  implicit none

  ! LETKF data layout (Rearranger)
  type(GlobalSegMap)   :: DA_GSMap    ! DA segmap (with halo)
  type(AttrVect) :: DA_AV             ! DA attr vector (without halo)
  type(GlobalSegMap)   :: DA_N_GSMap  ! DA segmap (without halo)
  type(AttrVect) :: DA_AV_N           ! DA attr vector (without halo)
  type(Rearranger) :: DA_Re_back      ! DA segmap (without halo) -> DA segmap (with halo)

  ! LETKF NC IO layout <-> LETKF data layout (Rearranger)
  type(GlobalSegMap) :: NC_MAP, DA_IMAP, Bin_Map, Binout_Map
  type(Rearranger) :: R_NC2DA, R_DA2NC, R_Binout
  type(AttrVect) :: NC_AV, Av_Bin, Av_Binout

  ! Data layout for NN <-> LETKF data layout (Rearranger)
  type(GlobalSegMap)   :: DA_NN_MAP   ! DA segmap (without halo)
  type(AttrVect) :: DA_AV_NN          ! DA segmap (without halo)

  ! NN <-> LETKF (Router)
  type(Router) :: R_DA2NN

  ! Unused
  type(Router), allocatable, dimension(:) :: R_DA2ATM

  integer :: nc_memst, nc_memed, nc_sec, nc_res, nc_mem
  integer :: nc_size, da_isize

  !type(Router)          :: R_DA2ATM                      ! MCT defined type

  integer, allocatable, dimension(:) :: length, length_t, length_n, bin_length, bin_sum_ln, bin_start, bin_sum_st
  integer*8, allocatable, dimension(:) :: nn_start, start, start_t, start_n
  axb_type, dimension(:), pointer :: avdata
  integer :: avsize, av_nsize, size_nooverlap, nn_size
  !type(c_ptr) :: da_rc
  integer :: myid

  ! grid_transfer 相关模块级变量（DA_Color/NN_Color 来自 coupler_config）
  type(gt_grid_t), target, save :: gt_grid         ! 网格信息（DA 和 NN 之间的 overlap）
  type(gt_transfer_t), save :: gt_da2nn_naive      ! DA->NN naive 传输器
  type(gt_transfer_t), save :: gt_da2nn_2stage     ! DA->NN 2stage 传输器
  type(gt_transfer_t), save :: gt_nn2da_naive      ! NN->DA naive 传输器
  type(gt_transfer_t), save :: gt_nn2da_2stage     ! NN->DA 2stage 传输器
  ! IO 分发用 (perlin_data: DA[0:15] → NN[0:15] → DA[0:127])
  type(gt_grid_t), target, save :: gt_grid_io      ! IO 分发网格 (DA[0:15] 全场 ↔ NN[0:15] 全场)
  type(gt_transfer_t), save :: gt_io_da2nn         ! IO 分发传输器 (naive, DA→NN)

contains

  subroutine init_da_coupler(MPI_DA_GROUP)
    implicit none
    integer, intent(in) :: MPI_DA_GROUP
    integer :: i, j, k, mem_num, mem_num_local, ij
    integer :: ierr
    integer :: halo2
    integer*8 :: nn_gnum, gnum
    integer :: ylength_max
    integer :: groupid
    integer, allocatable, dimension(:) :: var_lev
    character(len=20), dimension(10) :: var_name
    character(len=20), allocatable, dimension(:) :: var_name_ordered
    integer :: n_var, n_max, obs_num_2d, obs_num_3d, da_nmax

    call MPI_Comm_rank(MPI_DA_GROUP, myid, ierr)

    halo2 = da_halo*2

    call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_DA_GROUP, DA_Id)

    ylength_max = yed - yst + 1 + halo2
    allocate (start_t(num_lev*ylength_max*3))
    allocate (length_t(num_lev*ylength_max*3))

    mem_num = svr_ensemble
    mem_num_local = svr_ensemble

#if defined ATM_COUPLING
    mem_num = atm_ensemble_total
    mem_num_local = atm_ensemble_total/atm_ensemble_group
#endif

    ! Computing DA segmap (with halo)
    gnum = num_lev*num_lat*num_lon*mem_num_local

    ij = 0
    if (xst - da_halo >= 1 .and. xed + da_halo <= num_lon) then
      do j = 1, num_lev
        do i = yst - da_halo, yed + da_halo
          if (i >= 1 .and. i <= num_lat) then
            ij = ij + 1
            length_t(ij) = (xed - xst + 1 + halo2)*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, xst - da_halo, num_lat, num_lon)*mem_num_local + 1
          end if
        end do
      end do
    end if
    if (xst - da_halo < 1 .and. xed + da_halo <= num_lon) then
      do j = 1, num_lev
        do i = yst - da_halo, yed + da_halo
          if (i >= 1 .and. i <= num_lat) then
            ij = ij + 1
            length_t(ij) = da_halo*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, num_lon - da_halo + 1, num_lat, num_lon)*mem_num_local + 1
            ij = ij + 1
            length_t(ij) = (xed - xst + 1 + da_halo)*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
          end if
        end do
      end do
    end if
    if (xed + da_halo > num_lon .and. xst - da_halo >= 1) then
      do j = 1, num_lev
        do i = yst - da_halo, yed + da_halo
          if (i >= 1 .and. i <= num_lat) then
            ij = ij + 1
            length_t(ij) = (xed - xst + 1 + da_halo)*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, xst - da_halo, num_lat, num_lon)*mem_num_local + 1
            ij = ij + 1
            length_t(ij) = da_halo*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, 1, num_lat, num_lon)*mem_num_local + 1
          end if
        end do
      end do
    end if
    if (xst - da_halo < 1 .and. xed + da_halo > num_lon) then
      do j = 1, num_lev
        do i = yst - da_halo, yed + da_halo
          if (i >= 1 .and. i <= num_lat) then
            ij = ij + 1
            length_t(ij) = da_halo*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, num_lon - da_halo + 1, num_lat, num_lon)*mem_num_local + 1
            ij = ij + 1
            length_t(ij) = (xed - xst + 1)*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
            ij = ij + 1
            length_t(ij) = da_halo*mem_num_local
            start_t(ij) = 1
            start_t(ij) = start_t(ij)*INDEX(j, i, 1, num_lat, num_lon)*mem_num_local + 1
          end if
        end do
      end do
    end if

    allocate (start(ij))
    allocate (length(ij))
    start(1:ij) = start_t(1:ij)
    length(1:ij) = length_t(1:ij)
    call GlobalSegMap_init(DA_GSMap, start, length, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)
    deallocate (start)
    deallocate (length)

    ! Computing DA segmap (without halo)
    ij = 0
    do j = 1, num_lev
      do i = yst, yed
        ij = ij + 1
        length_t(ij) = (xed - xst + 1)*mem_num_local
        start_t(ij) = 1
        start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
      end do
    end do

    allocate (start_n(ij))
    allocate (length_n(ij))
    start_n(1:ij) = start_t(1:ij)
    length_n(1:ij) = length_t(1:ij)
    call GlobalSegMap_init(DA_N_GSMap, start_n, length_n, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)

    ! Rearranger: DA segmap (without halo) -> DA segmap (with halo)
    call Rearranger_init(DA_N_GSMAP, DA_GSMap, MPI_DA_GROUP, DA_Re_back)

    deallocate (start_t)
    deallocate (length_t)
    deallocate (start_n)
    deallocate (length_n)

    avsize = GlobalSegMap_lsize(DA_GSMap, MPI_DA_GROUP)
    av_nsize = GlobalSegMap_lsize(DA_N_GSMAP, MPI_DA_GROUP)

    call AttrVect_init(DA_AV, rList=dnn_var_name, lsize=avsize)
    call AttrVect_init(DA_AV_N, rList=dnn_var_name, lsize=av_nsize)

#if defined ATM_COUPLING
    allocate (R_DA2ATM(1:atm_ensemble_group))
    do groupid = 1, atm_ensemble_group
      call Router_init(atm_subid(groupid), DA_GSMap, MPI_DA_GROUP, R_DA2ATM(groupid))
    end do
#endif

    call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
    allocate (var_lev(n_var))
    n_max = 0
    da_nmax = 0
    do i = 1, n_var
      var_lev(i) = dnn_var_lev(i)
      n_max = n_max + var_lev(i)
      if (is_da_var(i) == 1) then
        da_nmax = da_nmax + var_lev(i)
      end if
    end do

    !nc2da
    !lev,lon,lat,mem
    ! call log_notice("start ncinit")
    nc_sec = svr_ensemble/da_group
    nc_res = mod(svr_ensemble, da_group)
    if (myid < nc_res) then
      nc_memst = nc_sec*myid + myid + 1
      nc_memed = nc_memst + nc_sec
    else
      nc_memst = nc_sec*myid + nc_res + 1
      nc_memed = nc_memst + nc_sec - 1
    end if
    nc_mem = nc_memed - nc_memst + 1

    nn_gnum = 1
    nn_gnum = nn_gnum*num_lon*num_lat*n_max*mem_num

    allocate (start_t(1))
    allocate (length_t(1))
    start_t(1) = 1
    start_t(1) = start_t(1)*(nc_memst - 1)*num_lat*num_lon*n_max + 1
    length_t(1) = nc_mem*num_lon*num_lat*n_max
    call GlobalSegMap_init(NC_MAP, start_t, length_t, 0, MPI_DA_GROUP, DA_Id, gsize=nn_gnum)

    ! call log_notice("start_init_f2py "//to_str(nc_mem)//" "//to_str(n_max))

    !lev,lon,lat,mem
    allocate (nn_start(mem_num*(yed - yst + 1)))
    allocate (length_n(mem_num*(yed - yst + 1)))
    ij = 0
    do i = 1, mem_num
      do j = yst, yed
        ij = ij + 1
        length_n(ij) = (xed - xst + 1)*n_max
        nn_start(ij) = 1
        nn_start(ij) = (nn_start(ij)*(i - 1)*num_lon*num_lat + (j - 1)*num_lon + xst - 1)*n_max + 1
      end do
    end do
    call GlobalSegMap_init(DA_NN_MAP, nn_start, length_n, 0, MPI_DA_GROUP, DA_Id, gsize=nn_gnum)
    nn_size = GlobalSegMap_lsize(DA_NN_MAP, MPI_DA_GROUP)
    call AttrVect_init(DA_AV_NN, rList="val", lsize=nn_size)

    ! call log_notice("DA2NN map init "//to_str(nn_gnum)//" "//to_str(nn_start(ij)))

    nc_size = GlobalSegMap_lsize(NC_MAP, MPI_DA_GROUP)
    call AttrVect_init(NC_AV, rList="val", lsize=nc_size)

    ! call log_notice("nc_size="//to_str(nc_size))

    call Rearranger_init(NC_MAP, DA_NN_MAP, MPI_DA_GROUP, R_NC2DA)
    if (da_nc_enabled) then
      call Rearranger_init(DA_NN_MAP, NC_MAP, MPI_DA_GROUP, R_DA2NC)
    end if

    deallocate (start_t)
    deallocate (length_t)
    deallocate (nn_start)
    deallocate (length_n)

    ! Router init (DA -> NN)
    call Router_init_py(NN_Id, DA_NN_MAP, MPI_DA_GROUP, R_DA2NN)

    ! ---- grid_transfer 初始化 (MPI_COMM_WORLD 集体操作，DA 和 NN 必须按相同顺序调用) ----
    call gt_grid%init(MPI_COMM_WORLD, DA_Color, NN_Color, &
                      xst, xed, yst, yed, 1, svr_ensemble, n_max)
    call gt_da2nn_naive%init(gt_grid, GT_MODE_NAIVE, DA_Color, NN_Color)
    call gt_da2nn_2stage%init(gt_grid, GT_MODE_2STAGE, DA_Color, NN_Color, MPI_COMM_WORLD)
    call gt_nn2da_naive%init(gt_grid, GT_MODE_NAIVE, NN_Color, DA_Color)
    call gt_nn2da_2stage%init(gt_grid, GT_MODE_2STAGE, NN_Color, DA_Color, MPI_COMM_WORLD)
    call log_notice("grid_transfer: DA grid initialized, num_peers="//to_str(gt_grid%num_peers))
    ! 6. IO 分发 grid (DA[0:15] 全场 → NN[0:15] 全场, 按 member 1-to-1)
    !    DA[16:127] 的 nc_memst > nc_memed, overlap 检查自动失败, 0 peers
    call gt_grid_io%init(MPI_COMM_WORLD, DA_Color, NN_Color, &
                         1, num_lon, 1, num_lat, nc_memst, nc_memed, n_max)
    ! 7. IO DA→NN naive (无 MPI)
    call gt_io_da2nn%init(gt_grid_io, GT_MODE_NAIVE, DA_Color, NN_Color)
    call log_notice("grid_transfer: DA IO grid initialized, num_peers="//to_str(gt_grid_io%num_peers))

    ! Rearranger (LETKF -> binary output)
    allocate (bin_start(yed - yst + 1))
    allocate (bin_length(yed - yst + 1))
    ij = 0
    do i = yst, yed
      ij = ij + 1
      bin_start(ij) = (i - 1)*num_lon*n_max + (xst - 1)*n_max + 1
      bin_length(ij) = (xed - xst + 1)*n_max
    end do
    call GlobalSegMap_init(Bin_Map, bin_start, bin_length, 0, MPI_DA_GROUP, DA_Id, gsize=num_lat*num_lon*n_max)

    allocate (bin_sum_st(1))
    allocate (bin_sum_ln(1))
    bin_sum_st(1) = 1
    if (myid == 0) then
      bin_sum_ln(1) = num_lon*num_lat*n_max
    else
      bin_sum_ln(1) = 0
    end if
    call GlobalSegMap_init(Binout_Map, bin_sum_st, bin_sum_ln, 0, MPI_DA_GROUP, DA_Id, gsize=num_lat*num_lon*n_max)
    call Rearranger_init(Bin_Map, Binout_Map, MPI_DA_GROUP, R_Binout)
    call AttrVect_init(Av_Bin, rList="val", lsize=n_max*(yed - yst + 1)*(xed - xst + 1))
    call AttrVect_init(Av_Binout, rList="val", lsize=bin_sum_ln(1))

    deallocate (bin_start)
    deallocate (bin_length)
    ! call log_notice("Da Output Rearrange init ")

  end subroutine

  subroutine extract_da_vars_and_fill_halo(mem_num, da_halo, da_nmax,da_nvar,dnn_max, ny, nx,lat_st,lat_ed, lon_st, lon_ed, da_var_lev, da_var_lev_start,d_var_name, data_from_svr, recvdata, recv_nooverlap,da_data)
    integer, intent(in) :: mem_num, da_halo, da_nmax, da_nvar, dnn_max, ny, nx, lat_st, lat_ed, lon_st, lon_ed
    integer, intent(in) :: da_var_lev(da_nvar)
    integer, intent(in) :: da_var_lev_start(da_nvar)
    character(len=20), intent(in) :: d_var_name(da_nvar)
    xb_type, intent(in) :: data_from_svr(mem_num, dnn_max, 1:ny, 1:nx)

    axb_type, dimension(:), pointer, intent(inout) :: recvdata, recv_nooverlap
    axb_type, intent(inout) :: da_data(mem_num, da_nmax, &
                                       1 - da_halo:ny + da_halo, 1 - da_halo:nx + da_halo)

    integer:: n_start, i, ix, iy, iz, debug_int
    character(len=20) :: tname

    ! remove non-da variables
    n_start = 0
    do i = 1, da_nvar
      do iz = 1, da_var_lev(i)
        do iy = 1, ny
          do ix = 1, nx
            da_data(1:svr_ensemble, n_start + iz, iy, ix) = data_from_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix)
          end do
        end do
      end do
      n_start = n_start + da_var_lev(i)
    end do

    ! rearrange halo for letkf at the first step
    call AttrVect_zero(DA_AV_N, .true., .true.)
    n_start = 0
    do i = 1, da_nvar
      debug_int = 0
      do iz = 1, da_var_lev(i)
        do iy = 1, ny
          do ix = 1, nx
            recv_nooverlap(debug_int + 1:debug_int + mem_num) = da_data(1:mem_num, n_start + iz, iy, ix)
            debug_int = debug_int + mem_num
          end do
        end do
      end do
      n_start = n_start + da_var_lev(i)

      tname = trim(d_var_name(i))
      call AttrVect_importRAttr(DA_AV_N, &
                                static_string(tname, len_trim(tname)), &
                                recv_nooverlap)
    end do

    ! LETKF data layout (without halo) -> data layout (with halo)
    call Rearranger_rearrange(DA_AV_N, DA_AV, DA_Re_back)
    n_start = 0
    do i = 1, da_nvar
      tname = trim(d_var_name(i))
      call AttrVect_exportRAttr(DA_AV, &
                                static_string(tname, len_trim(tname)), &
                                recvdata, avsize)
      debug_int = 0
      do iz = 1, da_var_lev(i)
        do iy = lat_st, lat_ed
          do ix = lon_st, lon_ed
            da_data(1:mem_num, n_start + iz, iy, ix) = recvdata(debug_int + 1:debug_int + mem_num)
            debug_int = debug_int + mem_num
          end do
        end do
      end do
      n_start = n_start + da_var_lev(i)
    end do
  end subroutine

  subroutine dafatm_coupling(MPI_DA_GROUP)

    use datetime
    use coupler_config, only: da_start_time_array => da_start_time, end_time_array => end_time, &
                              da_in_seconds
    use perlin_ensemble

    implicit none
    integer, intent(in) :: MPI_DA_GROUP
    integer :: myrank, myglobalrank
    integer :: ierr
    integer :: i, ls, j, ij, ts, da_time, isvr, k
    integer :: halo2
    integer :: mem_num, mem_num_local
    integer :: t_mem_num
    ! x : longitude, y : latitude
    integer :: nx, ny
    integer :: lon_st, lon_ed, lat_st, lat_ed
    integer :: ix, iy, iz, debug_int, niz
    integer :: mem_i, mem_st, mem_ed, mem_n

    axb_type, dimension(:), pointer :: recvdata, recv_nooverlap, nn_data, recv_ncdata, bin_data, binout_data
    axb_type, pointer :: nn_data_4dview(:, :, :, :)

    ! N = num of vars
    integer :: n_var, da_nvar
    ! n = num of n dimension (2d + 3d * lev)
    ! TODO: int8 for calculating num_grids
    integer:: num_grids
    integer :: dnn_max, da_nmax
    integer :: mid
    integer :: n_start, obs_num_2d, obs_num_3d

    integer, allocatable, dimension(:) :: var_lev
    integer, allocatable, dimension(:) :: da_var_lev
    integer, allocatable, dimension(:) :: da_var_lev_start
    character(len=20), dimension(10) :: var_name
    character(len=20), allocatable, dimension(:) :: var_name_ordered
    character(len=20), allocatable, dimension(:) :: d_var_name

    character(len=20) :: tname
    integer :: groupid
    character(12) :: curr_time_str

    real(4), allocatable, dimension(:, :, :) :: temp_data !has to be real(4), directed read from bin file
    axb_type, allocatable, dimension(:, :, :, :) :: nc_data
    axb_type, allocatable, dimension(:, :, :, :) :: da_data
    axb_type, allocatable, dimension(:, :, :, :) :: result_data
    axb_type, allocatable, dimension(:, :, :) :: da_data_mean
    axb_type, allocatable, dimension(:, :, :) :: result_data_mean

    axb_type, allocatable, dimension(:, :, :) :: spread_b
    axb_type, allocatable, dimension(:, :, :) :: spread_a

    xb_type, allocatable, dimension(:, :, :, :) :: data_to_svr
    xb_type, allocatable, dimension(:, :, :, :) :: data_from_svr
    real(4), allocatable, dimension(:) :: perlin_data

    integer :: data_info(10)
    integer :: send_data_sz, recv_data_sz, da_size
    integer :: istat(mpi_status_size)
    integer :: t_send_data_sz, t_recv_data_sz
    type(datetime_type) da_start_time
    type(datetime_type) end_time
    type(datetime_type) curr_time
    type(timedelta_type) delta_time

    character(200) :: bin_path
    character(200) :: init_data_paths(513)
    character(200) :: chk_data_paths(513)
    character(10) :: s_id
    integer :: ens_step, ens_id, lth
    integer :: is, ie, js, je, ks, ke
    integer :: nc_start(3), nc_count(3)
    integer :: tag, da_mem
    integer :: lens, ssz
    real*8 :: obs_debug, bg_sqr
    integer :: checkpoint_fid
    character(len=2048) :: msg_buffer

    ! grid_transfer 相关变量 - 数据缓冲区和验证变量（类型和传输器已提升到模块作用域）
    real(8), allocatable :: gt_send_data(:,:,:,:)    ! (lon, lat, lev, mem) 格式 - 正向发送
    real(8), allocatable :: gt_recv_data_reverse(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - naive 反向接收
    real(8), allocatable :: gt_recv_data_reverse_2stage(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - 2stage 反向接收
    integer :: gt_tag
    ! 反向通信验证变量
    integer :: gt_reverse_err_count, gt_reverse_total_err
    real(8) :: gt_reverse_diff, gt_reverse_max_diff, gt_reverse_tol
    character(len=256) :: gt_reverse_log_msg
    integer :: gt_ix, gt_iy, gt_iz, gt_im
    integer :: gt_reverse_2stage_err_count, gt_reverse_2stage_total_err
    real(8) :: gt_reverse_2stage_diff, gt_reverse_2stage_max_diff
    ! 数据有效性检查变量
    real(8) :: gt_mct_min, gt_mct_max, gt_naive_min, gt_naive_max
    integer :: gt_mct_nonzero, gt_naive_nonzero
    ! Roundtrip 验证变量 (DA->NN->DA 完整往返)
    integer :: gt_roundtrip_mct_err_count, gt_roundtrip_mct_total_err
    integer :: gt_roundtrip_gt_err_count, gt_roundtrip_gt_total_err
    real(8) :: gt_roundtrip_mct_diff, gt_roundtrip_mct_max_diff
    real(8) :: gt_roundtrip_gt_diff, gt_roundtrip_gt_max_diff
    real(8) :: gt_orig_min, gt_orig_max
    integer :: gt_orig_nonzero
    ! IO 分发验证变量
    real(8), allocatable :: gt_io_send(:,:,:,:)    ! Step 1 发送缓冲区 (全场)
    real(8), allocatable :: gt_io_recv(:,:,:,:)    ! Step 2 接收缓冲区 (空间块)
    integer :: gt_io_err_count, gt_io_total_err
    real(8) :: gt_io_diff, gt_io_max_diff

    call GPTLstart("initial_members")
    call log_notice("BEGIN: initial_members")
    checkpoint_fid = 0
    nx = xed - xst + 1
    ny = yed - yst + 1
    mid = nx/2
    lon_st = 1 - da_halo; lon_ed = nx + da_halo
    lat_st = 1 - da_halo; lat_ed = ny + da_halo
    ! TODO:??
    if (yst == 1) lat_st = 1
    if (yed == num_lat) lat_ed = ny

    mem_num = svr_ensemble
    mem_num_local = svr_ensemble

#if defined ATM_COUPLING
    mem_num = atm_ensemble_total
    mem_num_local = atm_ensemble_total/atm_ensemble_group
#endif

    ! vars parsing

    obs_num_2d = 0
    obs_num_3d = 0

    call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
    allocate (var_lev(n_var))
    allocate (var_name_ordered(n_var))
    dnn_max = 0
    da_nmax = 0
    da_nvar = 0
    do i = 1, n_var
      var_name_ordered(i) = var_name(i)
      var_lev(i) = dnn_var_lev(i)
      dnn_max = dnn_max + var_lev(i)
      if (is_da_var(i) == 1) then
        da_nvar = da_nvar + 1
        da_nmax = da_nmax + var_lev(i)
        if (var_lev(i) == 1) then
          obs_num_2d = obs_num_2d + 1
        else
          obs_num_3d = obs_num_3d + 1
        end if
      end if
    end do

    n_start = 1
    tag = 0
    allocate (d_var_name(da_nvar))
    allocate (da_var_lev(da_nvar))
    allocate (da_var_lev_start(da_nvar))

    do i = 1, n_var
      if (is_da_var(i) == 1) then
        tag = tag + 1
        d_var_name(tag) = var_name(i)
        da_var_lev(tag) = var_lev(i)
        da_var_lev_start(tag) = n_start
      end if
      n_start = n_start + var_lev(i)
    end do

    num_grids = dnn_max*num_lon*num_lat

    ! ----------------------------------------------------------------
    ! 整合标量信息到缓冲区
    ! ----------------------------------------------------------------
    msg_buffer = new_line('A')// &
                 '------------------------------------------------'//new_line('A')// &
                 ' 变量统计信息汇总:'//new_line('A')// &
                 ' 总变量数 (n_var):         '//trim(to_str(n_var))//new_line('A')// &
                 ' 总层数和 (dnn_max):       '//trim(to_str(dnn_max))//new_line('A')// &
                 ' 同化变量数 (da_nvar):     '//trim(to_str(da_nvar))//new_line('A')// &
                 ' 同化总层数 (da_nmax):     '//trim(to_str(da_nmax))//new_line('A')// &
                 ' 2D 观测要素数 (obs_num_2d): '//trim(to_str(obs_num_2d))//new_line('A')// &
                 ' 3D 观测要素数 (obs_num_3d): '//trim(to_str(obs_num_3d))//new_line('A')// &
                 ' 总格点数 (num_grids): '//trim(to_str(num_grids))//new_line('A')// &
                 '------------------------------------------------'
    ! 只在主进程打印一次
    call log_print_root(trim(msg_buffer))

    allocate (da_data(svr_ensemble, da_nmax, &
                      1 - da_halo:ny + da_halo, 1 - da_halo:nx + da_halo))
    allocate (result_data(svr_ensemble, da_nmax, &
                          1 - da_halo:ny + da_halo, 1 - da_halo:nx + da_halo))
    allocate (da_data_mean(da_nmax, 1:ny, 1:nx))
    allocate (result_data_mean(da_nmax, 1:ny, 1:nx))
    allocate (spread_b(da_nmax, 1:ny, 1:nx))
    allocate (spread_a(da_nmax, 1:ny, 1:nx))

    allocate (data_to_svr(mem_num, dnn_max, 1:ny, 1:nx))
    allocate (data_from_svr(svr_ensemble, dnn_max, 1:ny, 1:nx))
    allocate (perlin_data(num_lon*num_lat*dnn_max))
    if (nc_mem > 0) then
      allocate (nc_data(num_lon, num_lat, dnn_max, nc_mem))
      allocate (temp_data(num_lon, num_lat, dnn_max))
    end if

    allocate (recvdata(1:avsize))
    allocate (recv_nooverlap(1:av_nsize))
    allocate (nn_data(1:nn_size))
    nn_data_4dview(1:dnn_max, 1:nx, 1:ny, 1:mem_num) => nn_data

    allocate (recv_ncdata(1:nc_size))
    allocate (bin_data(1:dnn_max*ny*nx))
    allocate (binout_data(1:num_grids))

    halo2 = 2*da_halo

    da_start_time = create_datetime(year=da_start_time_array(1), &
                                    month=da_start_time_array(2), &
                                    day=da_start_time_array(3), &
                                    hour=da_start_time_array(4), &
                                    minute=da_start_time_array(5))

    end_time = create_datetime(year=end_time_array(1), &
                               month=end_time_array(2), &
                               day=end_time_array(3), &
                               hour=end_time_array(4), &
                               minute=end_time_array(5))

    delta_time = end_time - da_start_time
    da_time = ceiling((delta_time%days*86400 + delta_time%hours*3600 + delta_time%minutes*60 + delta_time%seconds)/da_in_seconds)

    call MPI_COMM_RANK(MPI_DA_GROUP, myrank, ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, myglobalrank, ierr)

    ens_step = 1
    lth = len_trim(init_root_path)

    ! IO
    ! era5-dataset-init-member: 69*721*1440
    ! nc_data(:, :, :, :) = 1
#if 1
    ! 1. perlin version
    if (myrank == 0) then
      print *, "perlin_member_counts=", perlin_member_counts
      print *, "perlin_std_profile=", perlin_std_profile
    end if
    call log_print_master("BEGIN: generate_members_main")
    call GPTLstart("generate_members_main")
    call generate_members_main(mem_num, num_members_files, init_root_path, &
                               octaves, persistence, amplitude, stretch, &
                               perlin_member_counts, perlin_std_profile, &
                               num_lon, num_lat, dnn_max, num_grids, &
                               MPI_DA_GROUP, perlin_data)
    call GPTLstop("generate_members_main")
    call log_print_master("END: generate_members_main")

    ! TODO: fixed nc_mem=1
    if (nc_mem > 0) then
      debug_int = 0
      do iz = 1, dnn_max
        do iy = 1, num_lat
          do ix = 1, num_lon
            nc_data(ix, iy, iz, 1) = perlin_data(debug_int + 1)
            debug_int = debug_int + 1
          end do
        end do
      end do

      debug_int = 0
      do mem_i = 1, nc_mem
        do iy = 1, num_lat
          do ix = 1, num_lon
            do iz = 1, dnn_max
              recv_ncdata(debug_int + 1) = nc_data(ix, iy, iz, mem_i)
              debug_int = debug_int + 1
            end do
          end do
        end do
      end do
      call AttrVect_importRAttr(NC_AV, "val", recv_ncdata)
    end if
#else
    ! 2. offline version
    if (nc_mem > 0) then
      ens_id = 0 + (nc_memst - 1)*ens_step
      do i = 1, nc_mem
        init_data_paths(i) = init_root_path
        write (s_id, "(i0)") ens_id
        lens = len_trim(s_id)

        init_data_paths(i) (lth - 4:lth - 4 + lens - 1) = s_id
        init_data_paths(i) (lth - 4 + lens:lth - 4 + lens + 3) = '.bin'
        ens_id = ens_id + ens_step
      end do

      do i = 1, nc_mem
        da_size = 4*num_grids
        open (10, file=init_data_paths(i), access='direct', form='unformatted', status='old', recl=da_size)
        read (10, rec=1) temp_data
        nc_data(:, :, :, i) = temp_data(:, :, :)
        close (10)
      end do

      debug_int = 0
      do mem_i = 1, nc_mem
        do iy = 1, num_lat
          do ix = 1, num_lon
            do iz = 1, dnn_max
              recv_ncdata(debug_int + 1) = nc_data(ix, iy, iz, mem_i)
              debug_int = debug_int + 1
            end do
          end do
        end do
      end do

      call AttrVect_importRAttr(NC_AV, "val", recv_ncdata)
    end if
#endif

    ! NC -> LETKF data layout
    call Rearranger_rearrange(NC_AV, DA_AV_NN, R_NC2DA)
    ! Export attr vector -> nn_data
    call AttrVect_exportRAttr(DA_AV_NN, "val", nn_data, da_isize)
    ! unpack nn_data (permute)
    data_from_svr = reshape(nn_data_4dview(1:dnn_max, 1:nx, 1:ny, 1:mem_num), &
                            shape=[mem_num, dnn_max, ny, nx], &
                            order=[2, 4, 3, 1])
    ! call extract_da_vars_and_fill_halo(mem_num,da_halo, da_nmax, da_nvar,dnn_max, ny, nx,lat_st,lat_ed,lon_st, lon_ed, da_var_lev, da_var_lev_start,d_var_name, data_from_svr, recvdata, recv_nooverlap,da_data)

    ! ============================================================
    ! grid_transfer IO 分发验证
    ! Step 1: DA[0:15] → NN[0:15] (perlin_data 全场 → NN 全场, 1-to-1)
    ! Step 2: NN[0:15] → DA[0:127] (复用 gt_nn2da_naive, 空间分块)
    ! 验证: 与 MCT Rearranger 结果 data_from_svr 逐元素对比
    ! ============================================================
    call GPTLstart("grid_transfer_io_dist")
    call log_notice("BEGIN: grid_transfer IO distribution")

    ! Step 1: 打包 perlin_data 并发送给 NN
    if (nc_mem > 0) then
      ! DA[0:15]: 有数据, 打包为 (lon, lat, lev, mem=nc_mem) 格式
      allocate(gt_io_send(num_lon, num_lat, dnn_max, nc_mem))
      debug_int = 0
      do iz = 1, dnn_max
        do iy = 1, num_lat
          do ix = 1, num_lon
            gt_io_send(ix, iy, iz, 1) = dble(perlin_data(debug_int + 1))
            debug_int = debug_int + 1
          end do
        end do
      end do
    else
      ! DA[16:127]: 没有数据, 分配 dummy 缓冲区 (0 peers, 不会被访问)
      allocate(gt_io_send(1, 1, 1, 1))
    end if
    call gt_io_da2nn%execute(MPI_COMM_WORLD, gt_io_send, 9001)
    deallocate(gt_io_send)
    call log_notice("grid_transfer IO: Step 1 (DA→NN) done")

    ! Step 2: 接收 NN 分发的数据 (复用已有的 gt_nn2da_2stage)
    allocate(gt_io_recv(nx, ny, dnn_max, svr_ensemble))
    gt_io_recv = 0.0d0
    call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_io_recv, 9002)
    call log_notice("grid_transfer IO: Step 2 (NN→DA) done")

    ! 验证: 与 MCT Rearranger 结果 data_from_svr 对比
    ! data_from_svr 格式: (mem, lev, lat, lon)
    ! gt_io_recv 格式: (lon, lat, lev, mem)
    gt_io_err_count = 0
    gt_io_max_diff = 0.0d0
    gt_mct_min = huge(1.0d0)
    gt_mct_max = -huge(1.0d0)
    gt_naive_min = huge(1.0d0)
    gt_naive_max = -huge(1.0d0)
    gt_mct_nonzero = 0
    gt_naive_nonzero = 0
    do gt_im = 1, svr_ensemble
      do gt_iz = 1, dnn_max
        do gt_iy = 1, ny
          do gt_ix = 1, nx
            ! 数据有效性检查
            gt_mct_min = min(gt_mct_min, dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)))
            gt_mct_max = max(gt_mct_max, dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)))
            gt_naive_min = min(gt_naive_min, gt_io_recv(gt_ix, gt_iy, gt_iz, gt_im))
            gt_naive_max = max(gt_naive_max, gt_io_recv(gt_ix, gt_iy, gt_iz, gt_im))
            if (abs(dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix))) > 1.0d-30) gt_mct_nonzero = gt_mct_nonzero + 1
            if (abs(gt_io_recv(gt_ix, gt_iy, gt_iz, gt_im)) > 1.0d-30) gt_naive_nonzero = gt_naive_nonzero + 1
            ! 差异检查
            gt_io_diff = abs(dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)) - &
                             gt_io_recv(gt_ix, gt_iy, gt_iz, gt_im))
            gt_io_max_diff = max(gt_io_max_diff, gt_io_diff)
            if (gt_io_diff > 1.0d-17) then
              gt_io_err_count = gt_io_err_count + 1
              if (gt_io_err_count <= 5) then
                write(gt_reverse_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                  'IO DIST MISMATCH at (', gt_ix, ',', gt_iy, ',', gt_iz, ',', gt_im, &
                  ') mct=', data_from_svr(gt_im, gt_iz, gt_iy, gt_ix), &
                  ' gt=', gt_io_recv(gt_ix, gt_iy, gt_iz, gt_im)
                call log_error(trim(gt_reverse_log_msg))
              end if
            end if
          end do
        end do
      end do
    end do

    call MPI_Allreduce(gt_io_err_count, gt_io_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_DA_GROUP, ierr)
    if (myrank == 0) then
      ! 打印数据有效性信息
      write(gt_reverse_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
        'IO DIST DATA CHECK: MCT min=', gt_mct_min, ' max=', gt_mct_max, ' nonzero=', gt_mct_nonzero
      call log_notice(trim(gt_reverse_log_msg))
      write(gt_reverse_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
        'IO DIST DATA CHECK: GT min=', gt_naive_min, ' max=', gt_naive_max, ' nonzero=', gt_naive_nonzero
      call log_notice(trim(gt_reverse_log_msg))
      if (gt_mct_nonzero == 0 .and. gt_naive_nonzero == 0) then
        call log_warning('WARNING: Both MCT and GT IO dist data are all zeros! Validation may be meaningless.')
      end if
      if (gt_io_total_err == 0) then
        write(gt_reverse_log_msg, '(A,E15.8)') &
          'IO DIST VALIDATION PASSED! max_diff=', gt_io_max_diff
        call log_notice(trim(gt_reverse_log_msg))
      else
        write(gt_reverse_log_msg, '(A,I0)') &
          'IO DIST VALIDATION FAILED! total_errors=', gt_io_total_err
        call log_error(trim(gt_reverse_log_msg))
      end if
    end if
    deallocate(gt_io_recv)

    call GPTLstop("grid_transfer_io_dist")
    call log_notice("END: grid_transfer IO distribution")

    call log_notice("END: initial_members")
    call GPTLstop("initial_members")

    do ts = 1, da_time
      call GPTLstart("letkf_cycles")
      call log_notice("BEGIN: LETKF Cycle "//to_str(ts))

      call GPTLstart("extract_da_vars_and_fill_halo")
      call extract_da_vars_and_fill_halo(mem_num,da_halo, da_nmax, da_nvar,dnn_max, ny, nx,lat_st,lat_ed,lon_st, lon_ed, da_var_lev, da_var_lev_start,d_var_name, data_from_svr, recvdata, recv_nooverlap,da_data)
      call GPTLstop("extract_da_vars_and_fill_halo")

      call GPTLstart("run_da_parallel")
      ! call run_da_parallel(da_nmax, ny, nx, ts - 1, da_data, result_data, spread_b, spread_a)
      call GPTLstop("run_da_parallel")

      call GPTLstart("letkf_mct_send_pack")
      call log_notice("BEGIN: LETKF->NN, Cycle "//to_str(ts))
      ! copy non-da variables
      data_to_svr(:, 1:da_var_lev_start(1) - 1, :, :) = data_from_svr(:, 1:da_var_lev_start(1) - 1, :, :)
      ! copy da variables
      n_start = 0
      do i = 1, da_nvar
        do iz = 1, da_var_lev(i)
          do iy = 1, ny
            do ix = 1, nx
              data_to_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix) = result_data(1:svr_ensemble, n_start + iz, iy, ix)
            end do
          end do
        end do
        n_start = n_start + da_var_lev(i)
      end do

      ! ============================================================
      ! 填充测试数据 (用于验证 grid_transfer)
      ! 使用全局坐标生成唯一值: value = lon + lat*1000 + lev*1000000 + mem*1000000000
      ! ============================================================
      !$omp parallel do private(gt_iz, gt_iy, gt_ix)
      do gt_im = 1, svr_ensemble
        do gt_iz = 1, dnn_max
          do gt_iy = 1, ny
            do gt_ix = 1, nx
              data_to_svr(gt_im, gt_iz, gt_iy, gt_ix) = &
                dble(xst + gt_ix - 1) + &                    ! lon (全局)
                dble(yst + gt_iy - 1) * 1.0d3 + &            ! lat (全局) * 1000
                dble(gt_iz) * 1.0d6 + &                      ! lev * 1000000
                dble(gt_im) * 1.0d9                          ! mem * 1000000000
            end do
          end do
        end do
      end do
      !$omp end parallel do

      nn_data_4dview = reshape(data_to_svr(1:svr_ensemble, 1:dnn_max, 1:ny, 1:nx), &
                               shape=[dnn_max, nx, ny, mem_num], &
                               order=[4, 1, 3, 2])
      call AttrVect_importRAttr(DA_AV_NN, "val", nn_data, nn_size)
      call GPTLstop("letkf_mct_send_pack")

      call GPTLstart("letkf_barrier_before_mct_send")
      call MPI_Barrier(MPI_DA_GROUP, ierr)
      call GPTLstop("letkf_barrier_before_mct_send")

      call GPTLstart("letkf_mct_send")
      call MCT_Send(DA_AV_NN, R_DA2NN)
      call GPTLstop("letkf_mct_send")
      call log_notice("END: LETKF->NN, Cycle "//to_str(ts))

      ! ============================================================
      ! grid_transfer_naive 发送 (用于对比验证 MCT)
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_send")
      ! 分配并 reshape 数据为 (lon, lat, lev, mem) 格式
      if (.not. allocated(gt_send_data)) then
        allocate(gt_send_data(nx, ny, dnn_max, svr_ensemble))
      end if
      ! data_to_svr 格式: (mem, lev, lat, lon) -> gt_send_data 格式: (lon, lat, lev, mem)
      gt_send_data = reshape(data_to_svr(1:svr_ensemble, 1:dnn_max, 1:ny, 1:nx), &
                             shape=[nx, ny, dnn_max, svr_ensemble], &
                             order=[4, 3, 2, 1])

      gt_tag = 5001 + ts
      call gt_da2nn_naive%execute(MPI_COMM_WORLD, gt_send_data, gt_tag)
      call GPTLstop("letkf_grid_transfer_send")
      call log_notice("END: grid_transfer naive DA->NN, Cycle "//to_str(ts))

      ! ============================================================
      ! grid_transfer_2stage 发送 (用于对比验证 naive)
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_2stage_send")
      gt_tag = 6001 + ts
      call gt_da2nn_2stage%execute(MPI_COMM_WORLD, gt_send_data, gt_tag)
      call GPTLstop("letkf_grid_transfer_2stage_send")
      call log_notice("END: grid_transfer 2stage DA->NN, Cycle "//to_str(ts))

      call log_notice("BEGIN: LETKF<-NN, Cycle "//to_str(ts))
      call GPTLstart("letkf_mct_recv")
      call MCT_Recv(DA_AV_NN, R_DA2NN)
      call GPTLstop("letkf_mct_recv")

      call GPTLstart("letkf_mct_recv_unpack")
      call AttrVect_exportRAttr(DA_AV_NN, "val", nn_data, ls)
      !(lev,lon,lat,mem)
      data_from_svr = reshape(nn_data_4dview(1:dnn_max, 1:nx, 1:ny, 1:mem_num), &
                              shape=[mem_num, dnn_max, ny, nx], &
                              order=[2, 4, 3, 1])
      call GPTLstop("letkf_mct_recv_unpack")
      call log_notice("END: MCT LETKF<-NN, Cycle "//to_str(ts))

      ! ============================================================
      ! grid_transfer_naive 反向接收 (NN->DA) 并验证
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_reverse_recv")
      ! 分配接收缓冲区 (lon, lat, lev, mem)
      if (.not. allocated(gt_recv_data_reverse)) then
        allocate(gt_recv_data_reverse(nx, ny, dnn_max, svr_ensemble))
      end if
      gt_recv_data_reverse = 0.0d0

      gt_tag = 7001 + ts
      call gt_nn2da_naive%execute(MPI_COMM_WORLD, gt_recv_data_reverse, gt_tag)
      call GPTLstop("letkf_grid_transfer_reverse_recv")
      call log_notice("END: grid_transfer naive DA<-NN, Cycle "//to_str(ts))

      ! ============================================================
      ! 验证: 对比 MCT 接收的 data_from_svr 和 grid_transfer 接收的 gt_recv_data_reverse
      ! data_from_svr 格式: (mem, lev, lat, lon)
      ! gt_recv_data_reverse 格式: (lon, lat, lev, mem)
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_reverse_validate")
      gt_reverse_tol = 1.0d-17
      gt_reverse_err_count = 0
      gt_reverse_max_diff = 0.0d0
      ! 数据有效性检查：统计最小值、最大值和非零元素数
      gt_mct_min = huge(1.0d0)
      gt_mct_max = -huge(1.0d0)
      gt_naive_min = huge(1.0d0)
      gt_naive_max = -huge(1.0d0)
      gt_mct_nonzero = 0
      gt_naive_nonzero = 0

      do gt_im = 1, svr_ensemble
        do gt_iz = 1, dnn_max
          do gt_iy = 1, ny
            do gt_ix = 1, nx
              ! 数据有效性检查
              gt_mct_min = min(gt_mct_min, dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)))
              gt_mct_max = max(gt_mct_max, dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)))
              gt_naive_min = min(gt_naive_min, gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im))
              gt_naive_max = max(gt_naive_max, gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im))
              if (abs(dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix))) > 1.0d-30) gt_mct_nonzero = gt_mct_nonzero + 1
              if (abs(gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im)) > 1.0d-30) gt_naive_nonzero = gt_naive_nonzero + 1
              ! data_from_svr(mem, lev, lat, lon) vs gt_recv_data_reverse(lon, lat, lev, mem)
              gt_reverse_diff = abs(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix) - &
                                    gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im))
              gt_reverse_max_diff = max(gt_reverse_max_diff, gt_reverse_diff)
              if (gt_reverse_diff > gt_reverse_tol) then
                gt_reverse_err_count = gt_reverse_err_count + 1
                if (gt_reverse_err_count <= 5) then
                  write(gt_reverse_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                    'REVERSE MCT vs NAIVE MISMATCH at (', gt_ix, ',', gt_iy, ',', gt_iz, ',', gt_im, &
                    ') mct=', data_from_svr(gt_im, gt_iz, gt_iy, gt_ix), &
                    ' naive=', gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im)
                  call log_error(trim(gt_reverse_log_msg))
                end if
              end if
            end do
          end do
        end do
      end do

      ! 汇总所有 DA 进程的错误数
      call MPI_Allreduce(gt_reverse_err_count, gt_reverse_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_DA_GROUP, ierr)

      if (myrank == 0) then
        ! 打印数据有效性信息
        write(gt_reverse_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
          'REVERSE DATA CHECK: MCT min=', gt_mct_min, ' max=', gt_mct_max, ' nonzero=', gt_mct_nonzero
        call log_notice(trim(gt_reverse_log_msg))
        write(gt_reverse_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
          'REVERSE DATA CHECK: NAIVE min=', gt_naive_min, ' max=', gt_naive_max, ' nonzero=', gt_naive_nonzero
        call log_notice(trim(gt_reverse_log_msg))
        ! 警告：如果数据全为0
        if (gt_mct_nonzero == 0 .and. gt_naive_nonzero == 0) then
          call log_warning('WARNING: Both MCT and NAIVE reverse data are all zeros! Validation may be meaningless.')
        end if
        if (gt_reverse_total_err == 0) then
          write(gt_reverse_log_msg, '(A,I0,A,E15.8)') &
            'grid_transfer REVERSE VALIDATION PASSED! Cycle ', ts, ' max_diff=', gt_reverse_max_diff
          call log_notice(trim(gt_reverse_log_msg))
        else
          write(gt_reverse_log_msg, '(A,I0,A,I0)') &
            'grid_transfer REVERSE VALIDATION FAILED! Cycle ', ts, ' total_errors=', gt_reverse_total_err
          call log_error(trim(gt_reverse_log_msg))
        end if
      end if
      call GPTLstop("letkf_grid_transfer_reverse_validate")

      ! ============================================================
      ! grid_transfer_2stage 反向接收 (NN->DA)
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_reverse_2stage_recv")
      ! 分配接收缓冲区 (lon, lat, lev, mem)
      if (.not. allocated(gt_recv_data_reverse_2stage)) then
        allocate(gt_recv_data_reverse_2stage(nx, ny, dnn_max, svr_ensemble))
      end if
      gt_recv_data_reverse_2stage = 0.0d0

      gt_tag = 8001 + ts
      call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_recv_data_reverse_2stage, gt_tag)
      call GPTLstop("letkf_grid_transfer_reverse_2stage_recv")
      call log_notice("END: grid_transfer 2stage DA<-NN, Cycle "//to_str(ts))

      ! ============================================================
      ! 验证: 对比 naive 接收的 gt_recv_data_reverse 和 2stage 接收的 gt_recv_data_reverse_2stage
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_reverse_2stage_validate")
      gt_reverse_2stage_err_count = 0
      gt_reverse_2stage_max_diff = 0.0d0

      do gt_im = 1, svr_ensemble
        do gt_iz = 1, dnn_max
          do gt_iy = 1, ny
            do gt_ix = 1, nx
              gt_reverse_2stage_diff = abs(gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im) - &
                                           gt_recv_data_reverse_2stage(gt_ix, gt_iy, gt_iz, gt_im))
              gt_reverse_2stage_max_diff = max(gt_reverse_2stage_max_diff, gt_reverse_2stage_diff)
              if (gt_reverse_2stage_diff > gt_reverse_tol) then
                gt_reverse_2stage_err_count = gt_reverse_2stage_err_count + 1
                if (gt_reverse_2stage_err_count <= 5) then
                  write(gt_reverse_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                    'REVERSE NAIVE vs 2STAGE MISMATCH at (', gt_ix, ',', gt_iy, ',', gt_iz, ',', gt_im, &
                    ') naive=', gt_recv_data_reverse(gt_ix, gt_iy, gt_iz, gt_im), &
                    ' 2stage=', gt_recv_data_reverse_2stage(gt_ix, gt_iy, gt_iz, gt_im)
                  call log_error(trim(gt_reverse_log_msg))
                end if
              end if
            end do
          end do
        end do
      end do

      ! 汇总所有 DA 进程的错误数
      call MPI_Allreduce(gt_reverse_2stage_err_count, gt_reverse_2stage_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_DA_GROUP, ierr)

      if (myrank == 0) then
        if (gt_reverse_2stage_total_err == 0) then
          write(gt_reverse_log_msg, '(A,I0,A,E15.8)') &
            'grid_transfer REVERSE 2STAGE VALIDATION PASSED! Cycle ', ts, ' max_diff=', gt_reverse_2stage_max_diff
          call log_notice(trim(gt_reverse_log_msg))
        else
          write(gt_reverse_log_msg, '(A,I0,A,I0)') &
            'grid_transfer REVERSE 2STAGE VALIDATION FAILED! Cycle ', ts, ' total_errors=', gt_reverse_2stage_total_err
          call log_error(trim(gt_reverse_log_msg))
        end if
      end if
      call GPTLstop("letkf_grid_transfer_reverse_2stage_validate")

      ! ============================================================
      ! Roundtrip 验证: 验证数据经过 DA->NN->DA 往返后是否一致
      ! 原始数据 data_to_svr 经过发送和接收后应该与 data_from_svr 完全一致
      ! ============================================================
      call GPTLstart("letkf_grid_transfer_roundtrip_validate")
      gt_roundtrip_mct_err_count = 0
      gt_roundtrip_mct_max_diff = 0.0d0
      gt_roundtrip_gt_err_count = 0
      gt_roundtrip_gt_max_diff = 0.0d0
      ! 统计原始数据的有效性
      gt_orig_min = huge(1.0d0)
      gt_orig_max = -huge(1.0d0)
      gt_orig_nonzero = 0

      do gt_im = 1, svr_ensemble
        do gt_iz = 1, dnn_max
          do gt_iy = 1, ny
            do gt_ix = 1, nx
              ! 原始数据有效性检查 (data_to_svr 格式: mem, lev, lat, lon)
              gt_orig_min = min(gt_orig_min, dble(data_to_svr(gt_im, gt_iz, gt_iy, gt_ix)))
              gt_orig_max = max(gt_orig_max, dble(data_to_svr(gt_im, gt_iz, gt_iy, gt_ix)))
              if (abs(dble(data_to_svr(gt_im, gt_iz, gt_iy, gt_ix))) > 1.0d-30) gt_orig_nonzero = gt_orig_nonzero + 1

              ! MCT roundtrip 验证: data_to_svr vs data_from_svr
              gt_roundtrip_mct_diff = abs(dble(data_to_svr(gt_im, gt_iz, gt_iy, gt_ix)) - &
                                          dble(data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)))
              gt_roundtrip_mct_max_diff = max(gt_roundtrip_mct_max_diff, gt_roundtrip_mct_diff)
              if (gt_roundtrip_mct_diff > gt_reverse_tol) then
                gt_roundtrip_mct_err_count = gt_roundtrip_mct_err_count + 1
                if (gt_roundtrip_mct_err_count <= 5) then
                  write(gt_reverse_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                    'MCT ROUNDTRIP MISMATCH at (', gt_ix, ',', gt_iy, ',', gt_iz, ',', gt_im, &
                    ') orig=', data_to_svr(gt_im, gt_iz, gt_iy, gt_ix), &
                    ' recv=', data_from_svr(gt_im, gt_iz, gt_iy, gt_ix)
                  call log_error(trim(gt_reverse_log_msg))
                end if
              end if

              ! grid_transfer 2stage roundtrip 验证: gt_send_data vs gt_recv_data_reverse_2stage
              ! gt_send_data 格式: (lon, lat, lev, mem), gt_recv_data_reverse_2stage 格式: (lon, lat, lev, mem)
              gt_roundtrip_gt_diff = abs(gt_send_data(gt_ix, gt_iy, gt_iz, gt_im) - &
                                         gt_recv_data_reverse_2stage(gt_ix, gt_iy, gt_iz, gt_im))
              gt_roundtrip_gt_max_diff = max(gt_roundtrip_gt_max_diff, gt_roundtrip_gt_diff)
              if (gt_roundtrip_gt_diff > gt_reverse_tol) then
                gt_roundtrip_gt_err_count = gt_roundtrip_gt_err_count + 1
                if (gt_roundtrip_gt_err_count <= 5) then
                  write(gt_reverse_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                    'GT 2STAGE ROUNDTRIP MISMATCH at (', gt_ix, ',', gt_iy, ',', gt_iz, ',', gt_im, &
                    ') orig=', gt_send_data(gt_ix, gt_iy, gt_iz, gt_im), &
                    ' recv=', gt_recv_data_reverse_2stage(gt_ix, gt_iy, gt_iz, gt_im)
                  call log_error(trim(gt_reverse_log_msg))
                end if
              end if
            end do
          end do
        end do
      end do

      ! 汇总所有 DA 进程的错误数
      call MPI_Allreduce(gt_roundtrip_mct_err_count, gt_roundtrip_mct_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_DA_GROUP, ierr)
      call MPI_Allreduce(gt_roundtrip_gt_err_count, gt_roundtrip_gt_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_DA_GROUP, ierr)

      if (myrank == 0) then
        ! 打印原始数据有效性信息
        write(gt_reverse_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
          'ROUNDTRIP ORIGINAL DATA: min=', gt_orig_min, ' max=', gt_orig_max, ' nonzero=', gt_orig_nonzero
        call log_notice(trim(gt_reverse_log_msg))

        ! MCT roundtrip 结果
        if (gt_roundtrip_mct_total_err == 0) then
          write(gt_reverse_log_msg, '(A,I0,A,E15.8)') &
            'MCT ROUNDTRIP VALIDATION PASSED! Cycle ', ts, ' max_diff=', gt_roundtrip_mct_max_diff
          call log_notice(trim(gt_reverse_log_msg))
        else
          write(gt_reverse_log_msg, '(A,I0,A,I0)') &
            'MCT ROUNDTRIP VALIDATION FAILED! Cycle ', ts, ' total_errors=', gt_roundtrip_mct_total_err
          call log_error(trim(gt_reverse_log_msg))
        end if

        ! grid_transfer 2stage roundtrip 结果
        if (gt_roundtrip_gt_total_err == 0) then
          write(gt_reverse_log_msg, '(A,I0,A,E15.8)') &
            'GT 2STAGE ROUNDTRIP VALIDATION PASSED! Cycle ', ts, ' max_diff=', gt_roundtrip_gt_max_diff
          call log_notice(trim(gt_reverse_log_msg))
        else
          write(gt_reverse_log_msg, '(A,I0,A,I0)') &
            'GT 2STAGE ROUNDTRIP VALIDATION FAILED! Cycle ', ts, ' total_errors=', gt_roundtrip_gt_total_err
          call log_error(trim(gt_reverse_log_msg))
        end if
      end if
      call GPTLstop("letkf_grid_transfer_roundtrip_validate")

      ! ! check recv data
      ! open (10, &
      !       file='letkf_cycle_'//to_str(ts)//'_rank_'//to_str(myrank)//'.bin', &
      !       access='direct', &
      !       form='unformatted', &
      !       status='replace', &
      !       recl=mem_num*dnn_max*ny*nx*yb_size)
      ! write (10, rec=1) data_from_svr
      ! close (10)

      call GPTLstart("letkf_output")
      ! call log_notice("BEGIN: LETKF output, Cycle "//to_str(ts))
      ! ! (ens_num, n_2d + lev_num * n_3d, lat_num, lon_num)
      ! da_data_mean = sum(da_data(1:mem_num, 1:da_nmax, 1:ny, 1:nx), dim=1)/mem_num
      ! result_data_mean = sum(result_data(1:mem_num, 1:da_nmax, 1:ny, 1:nx), dim=1)/mem_num

      ! ! LETKF checkpoint
      ! ! if (wr_checkpoint == 1 .and. mod(ts, checkpoint_freq) == 0) then
      ! !   curr_time = da_start_time + create_timedelta(seconds=ts*da_in_seconds)
      ! !   curr_time_str = curr_time%format('%Y%m%d%H%M')
      ! !   call log_notice("write checkpoint "//curr_time_str)

      ! !   do mem_i = 1, mem_num
      ! !     do iy = 1, ny
      ! !       do ix = 1, nx
      ! !         do iz = 1, dnn_max
      ! !           nn_data(debug_int + 1) = data_from_svr(mem_i, iz, iy, ix)
      ! !           debug_int = debug_int + 1
      ! !         end do
      ! !       end do
      ! !     end do
      ! !   end do
      ! !   call AttrVect_importRAttr(DA_AV_NN, "val", nn_data)
      ! !   call Rearranger_rearrange(DA_AV_NN, NC_AV, R_DA2NC)

      ! !   call AttrVect_exportRAttr(NC_AV, "val", recv_ncdata, nc_size)

      ! !   do mem_i = 1, nc_mem
      ! !     do iy = 1, num_lat
      ! !       do ix = 1, num_lon
      ! !         do iz = 1, dnn_max
      ! !           nc_data(ix, iy, iz, mem_i) = recv_ncdata(debug_int + 1)
      ! !           debug_int = debug_int + 1
      ! !         end do
      ! !       end do
      ! !     end do
      ! !   end do

      ! !   if (nc_mem > 0) then
      ! !     ens_id = 0 + (nc_memst - 1)*ens_step
      ! !     lth = len_trim(checkpoint_path)
      ! !     do i = 1, nc_mem
      ! !       chk_data_paths(i) = checkpoint_path
      ! !       chk_data_paths(i) (lth + 1:lth + 1) = to_str(checkpoint_fid)

      ! !       write (s_id, "(i0)") ens_id
      ! !       lens = len_trim(s_id)

      ! !       chk_data_paths(i) (lth + 2:lth + 2) = '_'
      ! !       chk_data_paths(i) (lth + 3:lth + 3 + lens - 1) = s_id
      ! !       chk_data_paths(i) (lth + 3 + lens:lth + 3 + lens + 3) = '.bin'
      ! !       ens_id = ens_id + ens_step
      ! !       call log_notice("chk_path "//chk_data_paths(i))
      ! !     end do

      ! !     do i = 1, nc_mem

      ! !       if (double_checkpoint == 0) then
      ! !         da_size = 4*num_grids
      ! !         open (10, file=chk_data_paths(i), access='direct', form='unformatted', status='replace', recl=da_size)
      ! !         temp_data(:, :, :) = nc_data(:, :, :, i)
      ! !         write (10, rec=1) temp_data
      ! !         close (10)
      ! !       else
      ! !         da_size = 8*num_grids
      ! !         open (10, file=chk_data_paths(i), access='direct', form='unformatted', status='replace', recl=da_size)
      ! !         write (10, rec=1) nc_data(:, :, :, i)
      ! !         close (10)
      ! !       end if

      ! !       !call fiona_start_input('i0', file_idx=i)

      ! !       !is = 1; ie = num_lon
      ! !       !js = 1; je = num_lat
      ! !       !ks = 1; ke = num_lev
      ! !       !nc_start = [is,js,ks]
      ! !       !nc_count = [ie,je,ke]

      ! !       !call fiona_input('i0', 'phs', nc_data(is:ie,js:je,1,i), start=nc_start, count=nc_count)
      ! !       !call fiona_input('i0', 'pt' , nc_data(is:ie,js:je,65+ks:65+ke,i), start=nc_start, count=nc_count)
      ! !       !call fiona_input('i0', 'u_Agrid', nc_data(is:ie,js:je,1+ks:1+ke,i), start=nc_start, count=nc_count)
      ! !       !call fiona_input('i0', 'v_Agrid', nc_data(is:ie,js:je,33+ks:33+ke,i), start=nc_start, count=nc_count)
      ! !       !call fiona_end_input('i0')

      ! !     end do

      ! !     print *, "nc_write_data", myrank, nc_data(1, 10, 1, 1), nc_data(1, 11, 1, 1), nc_data(1, 12, 1, 1), nc_data(1, 13, 1, 1)

      ! !     call log_notice("success write checkpoint "//to_str(checkpoint_fid)//" "//curr_time_str)
      ! !   end if
      ! !   checkpoint_fid = 1 - checkpoint_fid

      ! ! end if

      ! curr_time = da_start_time + create_timedelta(seconds=(ts - 1)*da_in_seconds)
      ! curr_time_str = curr_time%format('%Y%m%d%H%M')
      ! if (da_nc_enabled) then
      !   call mpi_barrier(MPI_DA_GROUP, ierr)
      !   call log_print_root("BEGIN: da_output_nc")
      !   call da_output_nc(myrank, MPI_DA_GROUP, yst, yed, xst, xed, obs_num_2d, obs_num_3d, d_var_name, &
      !                     curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)
      !   call mpi_barrier(MPI_DA_GROUP, ierr)
      !   call log_print_root("END: da_output_nc")
      ! else
      !   call log_print_root("BEGIN: da_output_binary")
      !   !output to binary file
      !   debug_int = 0
      !   do j = 1, ny
      !     do i = 1, nx
      !       do k = 1, dnn_max
      !         debug_int = debug_int + 1
      !         if (k > (dnn_max - da_nmax)) then
      !           bin_data(debug_int) = da_data_mean(k - (dnn_max - da_nmax), j, i)
      !         end if
      !       end do
      !     end do
      !   end do
      !   call AttrVect_importRAttr(Av_Bin, "val", bin_data)
      !   call Rearranger_rearrange(Av_Bin, Av_Binout, R_Binout)
      !   if (myrank == 0) then
      !     call AttrVect_exportRAttr(Av_Binout, "val", binout_data, ssz)
      !     debug_int = 0
      !     do j = 1, num_lat
      !       do i = 1, num_lon
      !         do k = 1, dnn_max
      !           debug_int = debug_int + 1
      !           temp_data(i, j, k) = binout_data(debug_int)
      !         end do
      !       end do
      !     end do
      !     bin_path = "axb_"//curr_time_str//".bin"
      !     da_size = 4*num_grids
      !     open (10, file=bin_path, access='direct', form='unformatted', status='replace', recl=da_size)
      !     write (10, rec=1) temp_data
      !     close (10)
      !   end if

      !   debug_int = 0
      !   do j = 1, ny
      !     do i = 1, nx
      !       do k = 1, dnn_max
      !         debug_int = debug_int + 1
      !         if (k > (dnn_max - da_nmax)) then
      !           bin_data(debug_int) = result_data_mean(k - (dnn_max - da_nmax), j, i)
      !         end if
      !       end do
      !     end do
      !   end do
      !   call AttrVect_importRAttr(Av_Bin, "val", bin_data)
      !   call Rearranger_rearrange(Av_Bin, Av_Binout, R_Binout)
      !   if (myrank == 0) then
      !     call AttrVect_exportRAttr(Av_Binout, "val", binout_data, ssz)
      !     debug_int = 0
      !     do j = 1, num_lat
      !       do i = 1, num_lon
      !         do k = 1, dnn_max
      !           debug_int = debug_int + 1
      !           temp_data(i, j, k) = binout_data(debug_int)
      !         end do
      !       end do
      !     end do
      !     bin_path = "axa_"//curr_time_str//".bin"
      !     da_size = 4*num_grids
      !     open (10, file=bin_path, access='direct', form='unformatted', status='replace', recl=da_size)
      !     write (10, rec=1) temp_data
      !     close (10)
      !   end if

      !   !call da_output_redis(myrank, MPI_DA_GROUP, yst, yed, xst, xed, obs_num_2d, obs_num_3d, var_name_ordered, &
      !   ! curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)
      !   call log_print_root("END: da_output_binary")
      ! end if

      call GPTLstop("letkf_output")
      call log_notice("END: LETKF output, Cycle "//to_str(ts))

      call log_notice("END: LETKF Cycle "//to_str(ts))
      call GPTLstop("letkf_cycles")

      call GPTLpr(myglobalrank)
      ! call GPTLpr_summary(MPI_DA_GROUP)
    end do

    deallocate (da_data)
    deallocate (result_data)
    deallocate (da_data_mean)
    deallocate (result_data_mean)
    deallocate (var_name_ordered)
    deallocate (var_lev)
    deallocate (spread_b)
    deallocate (spread_a)
    deallocate (data_to_svr)
    deallocate (data_from_svr)
    deallocate (perlin_data)
    ! 释放 grid_transfer 相关内存
    if (allocated(gt_send_data)) deallocate(gt_send_data)
    if (allocated(gt_recv_data_reverse)) deallocate(gt_recv_data_reverse)
    if (allocated(gt_recv_data_reverse_2stage)) deallocate(gt_recv_data_reverse_2stage)
  end subroutine

  subroutine clean_da_coupler()

    implicit none
    integer :: groupid

#if defined ATM_COUPLING
    do groupid = 1, atm_ensemble_group
      call Router_clean(R_DA2ATM(groupid))
    end do
#endif
    deallocate (R_DA2ATM)
    !call Router_clean(R_DA2ATM)
    call Rearranger_clean(DA_Re_back)
    call AttrVect_clean(DA_AV)
    call AttrVect_clean(DA_AV_N)
    call GlobalSegMap_clean(DA_GSMap)
    call GlobalSegMap_clean(DA_N_GSMap)
    call MCTWorld_clean()
    ! 清理 grid_transfer
    call gt_io_da2nn%cleanup()
    call gt_grid_io%cleanup()
    call gt_da2nn_naive%cleanup()
    call gt_da2nn_2stage%cleanup()
    call gt_nn2da_naive%cleanup()
    call gt_nn2da_2stage%cleanup()
    call gt_grid%cleanup()

  end subroutine

#include "data_trans.F90"

! Fortran string
  function static_string(f_str, f_len)
    character(20), intent(in) :: f_str
    integer, intent(in) :: f_len
    character(len=f_len) static_string
    integer :: i
    character :: ts

    static_string = ""
    do i = 1, f_len
      ts = f_str(i:i)
      static_string(i:i) = ts
    end do
  end function static_string

end module da_coupler
