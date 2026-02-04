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
  ! use fiona_mod
  !use process_mod

  implicit none

  ! grid_transfer 相关的公开类型和子程序
  public  :: gt_peer_overlap_t
  public  :: gt_peer_comm_desc_t
  public  :: gt_calc_grid_overlap
  public  :: gt_transfer_naive_r8

  ! grid_transfer 相关的派生类型定义
  ! 派生类型：存储peer的网格重叠信息
  type :: gt_peer_overlap_t
    integer :: peer_rank            ! peer进程的world rank
    integer :: peer_color           ! peer进程的color (sender_color或recv_color)
    integer :: overlap_xst          ! 重叠区域经度起点
    integer :: overlap_xed          ! 重叠区域经度终点
    integer :: overlap_yst          ! 重叠区域纬度起点
    integer :: overlap_yed          ! 重叠区域纬度终点
    integer :: overlap_memst        ! 重叠区域集合成员起点
    integer :: overlap_memed        ! 重叠区域集合成员终点
  end type gt_peer_overlap_t

  ! 派生类型：存储peer的MPI通信描述信息
  type :: gt_peer_comm_desc_t
    integer :: payload_count        ! overlap区域的元素数量
    integer :: src_rank             ! 源进程的world rank (发送方)
    integer :: dst_rank             ! 目标进程的world rank (接收方)
    integer :: forwarder_rank       ! 转发进程的world rank (-1表示直接通信)
  end type gt_peer_comm_desc_t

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

    ! grid_transfer 相关变量
    integer, parameter :: DA_Color = 1, NN_Color = 2
    integer :: gt_num_peers
    type(gt_peer_overlap_t), allocatable :: gt_my_peers(:)
    type(gt_peer_comm_desc_t), allocatable :: gt_my_comm_descs(:)
    real(8), allocatable :: gt_send_data(:,:,:,:)  ! (lon, lat, lev, mem) 格式
    integer :: gt_tag
    logical :: gt_initialized = .false.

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
    ! if (myrank == 0) then
    !   print *, "perlin_member_counts=", perlin_member_counts
    !   print *, "perlin_std_profile=", perlin_std_profile
    ! end if
    call GPTLstart("generate_members_main")
    ! call generate_members_main(mem_num, num_members_files, init_root_path, &
    !                            octaves, persistence, amplitude, stretch, &
    !                            perlin_member_counts, perlin_std_profile, &
    !                            num_lon, num_lat, dnn_max, num_grids, &
    !                            MPI_DA_GROUP, perlin_data)
    call GPTLstop("generate_members_main")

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
      ! 首次调用时计算 overlap
      if (.not. gt_initialized) then
        call gt_calc_grid_overlap(MPI_COMM_WORLD, DA_Color, DA_Color, NN_Color, &
                               xst, xed, yst, yed, 1, svr_ensemble, &
                               dnn_max, gt_num_peers, gt_my_peers, gt_my_comm_descs)
        gt_initialized = .true.
        call log_notice("grid_transfer: DA overlap calculated, num_peers="//to_str(gt_num_peers))
      end if

      ! 分配并 reshape 数据为 (lon, lat, lev, mem) 格式
      if (.not. allocated(gt_send_data)) then
        allocate(gt_send_data(nx, ny, dnn_max, svr_ensemble))
      end if
      ! data_to_svr 格式: (mem, lev, lat, lon) -> gt_send_data 格式: (lon, lat, lev, mem)
      gt_send_data = reshape(data_to_svr(1:svr_ensemble, 1:dnn_max, 1:ny, 1:nx), &
                             shape=[nx, ny, dnn_max, svr_ensemble], &
                             order=[4, 3, 2, 1])

      gt_tag = 5001 + ts
      call gt_transfer_naive_r8(MPI_COMM_WORLD, DA_Color, DA_Color, NN_Color, &
                                  xst, yst, 1, &
                                  gt_num_peers, gt_my_peers, gt_my_comm_descs, gt_send_data, gt_tag)
      call GPTLstop("letkf_grid_transfer_send")
      call log_notice("END: grid_transfer DA->NN, Cycle "//to_str(ts))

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
      call log_notice("END: LETKF<-NN, Cycle "//to_str(ts))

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
    if (allocated(gt_my_peers)) deallocate(gt_my_peers)
    if (allocated(gt_my_comm_descs)) deallocate(gt_my_comm_descs)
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

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! ============================================================
! 以下是 grid_transfer 相关的子程序
! 用于测试对比 grid_transfer_naive 和 MCT_Send/Recv
! ============================================================
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    辅助子程序：将overlap区域数据打包到连续缓冲区 (real(8) 版本)
!    打包顺序 (Fortran order): lon变化最快, 然后lat, lev, mem
!BOP -------------------------------------------------------------------
subroutine pack_overlap_segment_r8(data_array, my_xst, my_yst, my_memst, &
                                   ov_xst, ov_xed, ov_yst, ov_yed, ov_mst, ov_med, &
                                   buf)
  implicit none
  real(8), intent(in) :: data_array(:,:,:,:)     ! (lon, lat, lev, mem)
  integer, intent(in) :: my_xst, my_yst, my_memst   ! 本进程的全局坐标起点
  integer, intent(in) :: ov_xst, ov_xed             ! overlap区域的经度范围 (全局坐标)
  integer, intent(in) :: ov_yst, ov_yed             ! overlap区域的纬度范围 (全局坐标)
  integer, intent(in) :: ov_mst, ov_med             ! overlap区域的成员范围 (全局坐标)
  real(8), intent(out) :: buf(:)                    ! 输出缓冲区

  integer :: nx, ix1, ix2
  integer :: im, iz, iy
  integer :: lm, ly
  integer :: pos

  nx  = ov_xed - ov_xst + 1
  ix1 = ov_xst - my_xst + 1     ! 本地经度起始索引
  ix2 = ix1 + nx - 1            ! 本地经度结束索引
  pos = 1

  do im = ov_mst, ov_med
    lm = im - my_memst + 1      ! 本地成员索引
    do iz = 1, size(data_array, 3)
      do iy = ov_yst, ov_yed
        ly = iy - my_yst + 1    ! 本地纬度索引
        buf(pos:pos+nx-1) = data_array(ix1:ix2, ly, iz, lm)
        pos = pos + nx
      end do
    end do
  end do
end subroutine pack_overlap_segment_r8

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    辅助子程序：将连续缓冲区数据解包到overlap区域 (real(8) 版本)
!    解包顺序与打包顺序一致 (Fortran order): lon变化最快
!BOP -------------------------------------------------------------------
subroutine unpack_overlap_segment_r8(buf, data_array, my_xst, my_yst, my_memst, &
                                     ov_xst, ov_xed, ov_yst, ov_yed, ov_mst, ov_med)
  implicit none
  real(8), intent(in) :: buf(:)                     ! 输入缓冲区
  real(8), intent(inout) :: data_array(:,:,:,:)    ! (lon, lat, lev, mem)
  integer, intent(in) :: my_xst, my_yst, my_memst  ! 本进程的全局坐标起点
  integer, intent(in) :: ov_xst, ov_xed            ! overlap区域的经度范围 (全局坐标)
  integer, intent(in) :: ov_yst, ov_yed            ! overlap区域的纬度范围 (全局坐标)
  integer, intent(in) :: ov_mst, ov_med            ! overlap区域的成员范围 (全局坐标)

  integer :: nx, ix1, ix2
  integer :: im, iz, iy
  integer :: lm, ly
  integer :: pos

  nx  = ov_xed - ov_xst + 1
  ix1 = ov_xst - my_xst + 1     ! 本地经度起始索引
  ix2 = ix1 + nx - 1            ! 本地经度结束索引
  pos = 1

  do im = ov_mst, ov_med
    lm = im - my_memst + 1      ! 本地成员索引
    do iz = 1, size(data_array, 3)
      do iy = ov_yst, ov_yed
        ly = iy - my_yst + 1    ! 本地纬度索引
        data_array(ix1:ix2, ly, iz, lm) = buf(pos:pos+nx-1)
        pos = pos + nx
      end do
    end do
  end do
end subroutine unpack_overlap_segment_r8

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    计算网格重叠子程序
!    通过MPI_Allgather收集所有进程的区域信息，然后计算与不同color进程的重叠
!    重叠条件：lon、lat、member三个维度都必须有交集
!BOP -------------------------------------------------------------------
subroutine gt_calc_grid_overlap(mpi_comm, my_color, sender_color, recv_color, &
                             my_xst, my_xed, my_yst, my_yed, my_memst, my_memed, &
                             num_lev, num_peers, my_peers, my_comm_descs)
  implicit none
  integer, intent(in) :: mpi_comm            ! MPI通信域 (通常是MPI_COMM_WORLD)
  integer, intent(in) :: my_color            ! 本进程的color
  integer, intent(in) :: sender_color        ! 发送方的color
  integer, intent(in) :: recv_color          ! 接收方的color
  integer, intent(in) :: my_xst, my_xed      ! 本进程负责的经度范围
  integer, intent(in) :: my_yst, my_yed      ! 本进程负责的纬度范围
  integer, intent(in) :: my_memst, my_memed  ! 本进程负责的集合成员范围
  integer, intent(in) :: num_lev             ! 层数
  integer, intent(out) :: num_peers          ! 输出：peer数量
  type(gt_peer_overlap_t), allocatable, intent(out) :: my_peers(:)       ! 输出：网格重叠信息数组
  type(gt_peer_comm_desc_t), allocatable, intent(out) :: my_comm_descs(:) ! 输出：通信描述信息数组

  integer, parameter :: GATHER_SIZE = 7
  integer :: my_data(GATHER_SIZE)
  integer, allocatable :: all_data(:)
  integer :: world_rank, world_size, ierr
  integer :: i, cnt
  integer :: peer_rank, peer_color
  integer :: peer_xst, peer_xed, peer_yst, peer_yed
  integer :: peer_mem_st, peer_mem_ed
  integer :: overlap_nx, overlap_ny, overlap_nmem

  call MPI_Comm_rank(mpi_comm, world_rank, ierr)
  call MPI_Comm_size(mpi_comm, world_size, ierr)

  my_data(1) = my_color
  my_data(2) = my_xst
  my_data(3) = my_xed
  my_data(4) = my_yst
  my_data(5) = my_yed
  my_data(6) = my_memst
  my_data(7) = my_memed
  allocate(all_data(world_size * GATHER_SIZE))
  call MPI_Allgather(my_data, GATHER_SIZE, MPI_INTEGER, &
                     all_data, GATHER_SIZE, MPI_INTEGER, &
                     mpi_comm, ierr)

  ! 第一遍：统计有多少个peer与自己有重叠 (color不同且三维都有交集)
  cnt = 0
  do i = 0, world_size - 1
    peer_color = all_data(i * GATHER_SIZE + 1)
    if (peer_color /= my_color) then
      peer_xst = all_data(i * GATHER_SIZE + 2)
      peer_xed = all_data(i * GATHER_SIZE + 3)
      peer_yst = all_data(i * GATHER_SIZE + 4)
      peer_yed = all_data(i * GATHER_SIZE + 5)
      peer_mem_st = all_data(i * GATHER_SIZE + 6)
      peer_mem_ed = all_data(i * GATHER_SIZE + 7)
      if (my_xst <= peer_xed .and. my_xed >= peer_xst .and. &
          my_yst <= peer_yed .and. my_yed >= peer_yst .and. &
          my_memst <= peer_mem_ed .and. my_memed >= peer_mem_st) then
        cnt = cnt + 1
      end if
    end if
  end do
  num_peers = cnt

  ! 第二遍：填充peer信息和通信描述
  allocate(my_peers(num_peers))
  allocate(my_comm_descs(num_peers))

  cnt = 0
  do i = 0, world_size - 1
    peer_rank = i
    peer_color = all_data(i * GATHER_SIZE + 1)
    if (peer_color /= my_color) then
      peer_xst = all_data(i * GATHER_SIZE + 2)
      peer_xed = all_data(i * GATHER_SIZE + 3)
      peer_yst = all_data(i * GATHER_SIZE + 4)
      peer_yed = all_data(i * GATHER_SIZE + 5)
      peer_mem_st = all_data(i * GATHER_SIZE + 6)
      peer_mem_ed = all_data(i * GATHER_SIZE + 7)
      if (my_xst <= peer_xed .and. my_xed >= peer_xst .and. &
          my_yst <= peer_yed .and. my_yed >= peer_yst .and. &
          my_memst <= peer_mem_ed .and. my_memed >= peer_mem_st) then
        cnt = cnt + 1
        my_peers(cnt)%peer_rank = peer_rank
        my_peers(cnt)%peer_color = peer_color
        my_peers(cnt)%overlap_xst = max(my_xst, peer_xst)
        my_peers(cnt)%overlap_xed = min(my_xed, peer_xed)
        my_peers(cnt)%overlap_yst = max(my_yst, peer_yst)
        my_peers(cnt)%overlap_yed = min(my_yed, peer_yed)
        my_peers(cnt)%overlap_memst = max(my_memst, peer_mem_st)
        my_peers(cnt)%overlap_memed = min(my_memed, peer_mem_ed)

        ! 计算 overlap 区域大小
        overlap_nx = my_peers(cnt)%overlap_xed - my_peers(cnt)%overlap_xst + 1
        overlap_ny = my_peers(cnt)%overlap_yed - my_peers(cnt)%overlap_yst + 1
        overlap_nmem = my_peers(cnt)%overlap_memed - my_peers(cnt)%overlap_memst + 1

        ! payload_count = overlap区域元素总数 (lon * lat * lev * mem)
        my_comm_descs(cnt)%payload_count = overlap_nx * overlap_ny * num_lev * overlap_nmem

        ! src_rank 和 dst_rank 取决于本进程的角色
        if (my_color == sender_color) then
          my_comm_descs(cnt)%src_rank = world_rank   ! 本进程是发送方
          my_comm_descs(cnt)%dst_rank = peer_rank    ! peer是接收方
        else
          my_comm_descs(cnt)%src_rank = peer_rank    ! peer是发送方
          my_comm_descs(cnt)%dst_rank = world_rank   ! 本进程是接收方
        end if
        my_comm_descs(cnt)%forwarder_rank = -1       ! 暂时不使用转发
      end if
    end if
  end do

  deallocate(all_data)

end subroutine gt_calc_grid_overlap

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    子程序：执行网格数据传输 (naive版本，直接通信，无forwarder)
!    根据本进程的color和peer的color决定发送或接收
!    sender_color -> recv_color 方向传输
!    使用手动打包/解包方式传输overlap区域数据
!    数据类型为 real(8)
!BOP -------------------------------------------------------------------
subroutine gt_transfer_naive_r8(mpi_comm, my_color, sender_color, recv_color, &
                                  my_xst, my_yst, my_memst, &
                                  num_peers, my_peers, my_comm_descs, data_array, tag)
  implicit none
  integer, intent(in) :: mpi_comm             ! MPI通信域
  integer, intent(in) :: my_color             ! 本进程的color
  integer, intent(in) :: sender_color         ! 发送方的color
  integer, intent(in) :: recv_color           ! 接收方的color
  integer, intent(in) :: my_xst, my_yst       ! 本进程的全局坐标起点
  integer, intent(in) :: my_memst             ! 本进程的成员起点
  integer, intent(in) :: num_peers            ! peer数量
  type(gt_peer_overlap_t), intent(in) :: my_peers(:)         ! 网格重叠信息数组
  type(gt_peer_comm_desc_t), intent(in) :: my_comm_descs(:)  ! 通信描述数组
  real(8), intent(inout) :: data_array(:,:,:,:)           ! 数据数组 (lon, lat, lev, mem)
  integer, intent(in) :: tag                  ! MPI消息tag

  integer, allocatable :: send_reqs(:), recv_reqs(:)
  real(8), allocatable :: send_bufs(:), recv_bufs(:)
  integer, allocatable :: send_offsets(:), recv_offsets(:)
  integer :: i, ierr, send_count, recv_count
  integer :: world_rank
  integer :: total_send_size, total_recv_size
  integer :: payload_count

  if (num_peers <= 0) return

  call MPI_Comm_rank(mpi_comm, world_rank, ierr)

  ! 统计发送和接收数量，计算缓冲区大小
  send_count = 0
  recv_count = 0
  total_send_size = 0
  total_recv_size = 0

  do i = 1, num_peers
    if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
      send_count = send_count + 1
      total_send_size = total_send_size + my_comm_descs(i)%payload_count
    else if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
      recv_count = recv_count + 1
      total_recv_size = total_recv_size + my_comm_descs(i)%payload_count
    end if
  end do

  ! 分配发送缓冲区并打包
  if (send_count > 0) then
    allocate(send_bufs(total_send_size))
    allocate(send_offsets(num_peers))
    allocate(send_reqs(send_count))

    total_send_size = 0
    do i = 1, num_peers
      send_offsets(i) = total_send_size
      if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
        payload_count = my_comm_descs(i)%payload_count
        call pack_overlap_segment_r8(data_array, my_xst, my_yst, my_memst, &
                                     my_peers(i)%overlap_xst, my_peers(i)%overlap_xed, &
                                     my_peers(i)%overlap_yst, my_peers(i)%overlap_yed, &
                                     my_peers(i)%overlap_memst, my_peers(i)%overlap_memed, &
                                     send_bufs(send_offsets(i)+1 : send_offsets(i)+payload_count))
        total_send_size = total_send_size + payload_count
      end if
    end do
  end if

  ! 分配接收缓冲区
  if (recv_count > 0) then
    allocate(recv_bufs(total_recv_size))
    allocate(recv_offsets(num_peers))
    allocate(recv_reqs(recv_count))

    total_recv_size = 0
    do i = 1, num_peers
      recv_offsets(i) = total_recv_size
      if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
        total_recv_size = total_recv_size + my_comm_descs(i)%payload_count
      end if
    end do
  end if

  ! 发送数据
  send_count = 0
  do i = 1, num_peers
    if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
      send_count = send_count + 1
      payload_count = my_comm_descs(i)%payload_count
      call MPI_Isend(send_bufs(send_offsets(i) + 1), payload_count, MPI_REAL8, &
                     my_comm_descs(i)%dst_rank, tag, mpi_comm, send_reqs(send_count), ierr)
    end if
  end do

  ! 接收数据
  recv_count = 0
  do i = 1, num_peers
    if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
      recv_count = recv_count + 1
      payload_count = my_comm_descs(i)%payload_count
      call MPI_Irecv(recv_bufs(recv_offsets(i) + 1), payload_count, MPI_REAL8, &
                     my_comm_descs(i)%src_rank, tag, mpi_comm, recv_reqs(recv_count), ierr)
    end if
  end do

  ! 等待接收完成并解包
  if (recv_count > 0) then
    call MPI_Waitall(recv_count, recv_reqs, MPI_STATUSES_IGNORE, ierr)
    do i = 1, num_peers
      if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
        payload_count = my_comm_descs(i)%payload_count
        call unpack_overlap_segment_r8( &
          recv_bufs(recv_offsets(i)+1 : recv_offsets(i)+payload_count), &
          data_array, my_xst, my_yst, my_memst, &
          my_peers(i)%overlap_xst, my_peers(i)%overlap_xed, &
          my_peers(i)%overlap_yst, my_peers(i)%overlap_yed, &
          my_peers(i)%overlap_memst, my_peers(i)%overlap_memed)
      end if
    end do
    deallocate(recv_bufs)
    deallocate(recv_offsets)
    deallocate(recv_reqs)
  end if

  ! 等待发送完成并清理
  if (send_count > 0) then
    call MPI_Waitall(send_count, send_reqs, MPI_STATUSES_IGNORE, ierr)
    deallocate(send_bufs)
    deallocate(send_offsets)
    deallocate(send_reqs)
  end if

end subroutine gt_transfer_naive_r8

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    测试子程序：对比 grid_transfer_naive 和 MCT_Send/Recv 的结果
!    参数说明:
!      mpi_comm: 全局MPI通信域 (必须包含所有sender和receiver进程)
!      my_color: 本进程的color
!      sender_color: 发送方的color
!      recv_color: 接收方的color
!      my_xst, my_xed: 本进程经度范围
!      my_yst, my_yed: 本进程纬度范围
!      my_memst, my_memed: 本进程成员范围
!      num_lev: 层数
!      aV_send: 发送方的AttrVect (sender进程传入，receiver传空)
!      aV_recv: 接收方的AttrVect (receiver进程传入，sender传空)
!      Rout: Router对象
!      mct_tag: MCT通信使用的tag
!      grid_tag: grid_transfer使用的tag
!BOP -------------------------------------------------------------------
subroutine test_grid_overlap_vs_mct(mpi_comm, my_color, sender_color, recv_color, &
                                    my_xst, my_xed, my_yst, my_yed, &
                                    my_memst, my_memed, num_lev, &
                                    aV_send, aV_recv, Rout, mct_tag, grid_tag)
  implicit none
  integer, intent(in) :: mpi_comm
  integer, intent(in) :: my_color, sender_color, recv_color
  integer, intent(in) :: my_xst, my_xed, my_yst, my_yed
  integer, intent(in) :: my_memst, my_memed, num_lev
  type(AttrVect), intent(inout) :: aV_send, aV_recv
  type(Router), intent(inout) :: Rout
  integer, intent(in) :: mct_tag, grid_tag

  character(len=256) :: log_msg

  ! grid_transfer 相关变量
  integer :: num_peers
  type(gt_peer_overlap_t), allocatable :: my_peers(:)
  type(gt_peer_comm_desc_t), allocatable :: my_comm_descs(:)

  ! 数据数组 (lon, lat, lev, mem) 格式
  real(8), allocatable :: send_data(:,:,:,:)
  real(8), allocatable :: recv_data_mct(:,:,:,:)
  real(8), allocatable :: recv_data_naive(:,:,:,:)

  ! 本地维度
  integer :: my_nx, my_ny, my_nmem

  ! 循环和验证变量
  integer :: ix, iy, iz, im, idx
  integer :: global_x, global_y, global_mem
  real(8) :: fill_val, expect_val, diff, max_diff, tol
  integer :: err_count, total_err_count
  integer :: world_rank, ierr
  logical :: is_sender, is_receiver

  ! 计时变量
  real(8) :: t_mct_start, t_mct_end, t_naive_start, t_naive_end
  real(8) :: t_mct_elapsed, t_naive_elapsed

  call MPI_Comm_rank(mpi_comm, world_rank, ierr)

  is_sender = (my_color == sender_color)
  is_receiver = (my_color == recv_color)

  if (.not. is_sender .and. .not. is_receiver) then
    return  ! 本进程不参与通信
  end if

  ! 计算本地数据维度
  my_nx = my_xed - my_xst + 1
  my_ny = my_yed - my_yst + 1
  my_nmem = my_memed - my_memst + 1

  ! 计算网格重叠
  call gt_calc_grid_overlap(mpi_comm, my_color, sender_color, recv_color, &
                         my_xst, my_xed, my_yst, my_yed, my_memst, my_memed, &
                         num_lev, num_peers, my_peers, my_comm_descs)

  write(log_msg, '(A,I0,A,I0,A,I0)') &
    'test_grid_overlap_vs_mct: rank=', world_rank, &
    ' color=', my_color, ' num_peers=', num_peers
  call log_notice(trim(log_msg))

  ! ============================================================
  ! 1. 准备测试数据
  ! ============================================================
  if (is_sender) then
    allocate(send_data(my_nx, my_ny, num_lev, my_nmem))
    ! 填充测试数据: 使用全局坐标编码
    ! fill_val = mem * 100000000 + x * 100000 + y * 100 + lev
    do im = 1, my_nmem
      global_mem = my_memst + im - 1
      do iz = 1, num_lev
        do iy = 1, my_ny
          global_y = my_yst + iy - 1
          do ix = 1, my_nx
            global_x = my_xst + ix - 1
            fill_val = dble(global_mem) * 100000000.0d0 + &
                       dble(global_x) * 100000.0d0 + &
                       dble(global_y) * 100.0d0 + dble(iz)
            send_data(ix, iy, iz, im) = fill_val
          end do
        end do
      end do
    end do

    ! 将数据导入 AttrVect (假设 AttrVect 按 (lev, lon, lat, mem) 顺序存储)
    ! MCT AttrVect 的 rAttr 格式: rAttr(nRAttr, lsize)
    ! 需要将 (lon, lat, lev, mem) 数据重排为 AttrVect 格式
    idx = 0
    do im = 1, my_nmem
      do iy = 1, my_ny
        do ix = 1, my_nx
          idx = idx + 1
          do iz = 1, num_lev
            aV_send%rAttr(iz, idx) = send_data(ix, iy, iz, im)
          end do
        end do
      end do
    end do

    write(log_msg, '(A,I0,A,I0,A,I0,A,I0,A,I0)') &
      'test_grid_overlap_vs_mct: sender rank=', world_rank, &
      ' data shape=(', my_nx, ',', my_ny, ',', num_lev, ',', my_nmem, ')'
    call log_notice(trim(log_msg))
  end if

  if (is_receiver) then
    allocate(recv_data_mct(my_nx, my_ny, num_lev, my_nmem))
    allocate(recv_data_naive(my_nx, my_ny, num_lev, my_nmem))
    recv_data_mct = 0.0d0
    recv_data_naive = 0.0d0

    write(log_msg, '(A,I0,A,I0,A,I0,A,I0,A,I0)') &
      'test_grid_overlap_vs_mct: receiver rank=', world_rank, &
      ' data shape=(', my_nx, ',', my_ny, ',', num_lev, ',', my_nmem, ')'
    call log_notice(trim(log_msg))
  end if

  call MPI_Barrier(mpi_comm, ierr)

  ! ============================================================
  ! 2. MCT 通信测试
  ! ============================================================
  t_mct_start = MPI_Wtime()

  if (is_sender) then
    call MCT_Send(aV_send, Rout, mct_tag)
  else if (is_receiver) then
    call MCT_Recv(aV_recv, Rout, mct_tag)
  end if

  t_mct_end = MPI_Wtime()
  t_mct_elapsed = t_mct_end - t_mct_start

  ! 从 AttrVect 导出数据到 recv_data_mct
  if (is_receiver) then
    idx = 0
    do im = 1, my_nmem
      do iy = 1, my_ny
        do ix = 1, my_nx
          idx = idx + 1
          do iz = 1, num_lev
            recv_data_mct(ix, iy, iz, im) = aV_recv%rAttr(iz, idx)
          end do
        end do
      end do
    end do
  end if

  call MPI_Barrier(mpi_comm, ierr)

  ! ============================================================
  ! 3. grid_transfer_naive 通信测试
  ! ============================================================
  t_naive_start = MPI_Wtime()

  if (is_sender) then
    call gt_transfer_naive_r8(mpi_comm, my_color, sender_color, recv_color, &
                                my_xst, my_yst, my_memst, &
                                num_peers, my_peers, my_comm_descs, send_data, grid_tag)
  else if (is_receiver) then
    call gt_transfer_naive_r8(mpi_comm, my_color, sender_color, recv_color, &
                                my_xst, my_yst, my_memst, &
                                num_peers, my_peers, my_comm_descs, recv_data_naive, grid_tag)
  end if

  t_naive_end = MPI_Wtime()
  t_naive_elapsed = t_naive_end - t_naive_start

  call MPI_Barrier(mpi_comm, ierr)

  ! ============================================================
  ! 4. 验证结果
  ! ============================================================
  tol = 1.0d-10
  err_count = 0
  max_diff = 0.0d0

  if (is_receiver) then
    do im = 1, my_nmem
      global_mem = my_memst + im - 1
      do iz = 1, num_lev
        do iy = 1, my_ny
          global_y = my_yst + iy - 1
          do ix = 1, my_nx
            global_x = my_xst + ix - 1

            ! 期望值
            expect_val = dble(global_mem) * 100000000.0d0 + &
                         dble(global_x) * 100000.0d0 + &
                         dble(global_y) * 100.0d0 + dble(iz)

            ! 比较 MCT 结果和期望值
            diff = abs(recv_data_mct(ix, iy, iz, im) - expect_val)
            if (diff > tol) then
              err_count = err_count + 1
              if (err_count <= 5) then
                write(log_msg, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                  'MCT MISMATCH at (', ix, ',', iy, ',', iz, ',', im, &
                  ') global_mem=', global_mem, ' got=', recv_data_mct(ix,iy,iz,im), &
                  ' expect=', expect_val
                call log_error(trim(log_msg))
              end if
            end if

            ! 比较 naive 结果和期望值
            diff = abs(recv_data_naive(ix, iy, iz, im) - expect_val)
            if (diff > tol) then
              err_count = err_count + 1
              if (err_count <= 5) then
                write(log_msg, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                  'NAIVE MISMATCH at (', ix, ',', iy, ',', iz, ',', im, &
                  ') global_mem=', global_mem, ' got=', recv_data_naive(ix,iy,iz,im), &
                  ' expect=', expect_val
                call log_error(trim(log_msg))
              end if
            end if

            ! 比较 MCT 和 naive 结果
            diff = abs(recv_data_mct(ix, iy, iz, im) - recv_data_naive(ix, iy, iz, im))
            max_diff = max(max_diff, diff)
            if (diff > tol) then
              err_count = err_count + 1
              if (err_count <= 5) then
                write(log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                  'MCT vs NAIVE MISMATCH at (', ix, ',', iy, ',', iz, ',', im, &
                  ') mct=', recv_data_mct(ix,iy,iz,im), &
                  ' naive=', recv_data_naive(ix,iy,iz,im)
                call log_error(trim(log_msg))
              end if
            end if
          end do
        end do
      end do
    end do
  end if

  ! 汇总所有进程的错误数
  call MPI_Allreduce(err_count, total_err_count, 1, MPI_INTEGER, MPI_SUM, mpi_comm, ierr)

  if (world_rank == 0) then
    if (total_err_count == 0) then
      write(log_msg, '(A,E15.8)') &
        'test_grid_overlap_vs_mct: VALIDATION PASSED! max_diff=', max_diff
      call log_notice(trim(log_msg))
    else
      write(log_msg, '(A,I0)') &
        'test_grid_overlap_vs_mct: VALIDATION FAILED! total_errors=', total_err_count
      call log_error(trim(log_msg))
    end if

    write(log_msg, '(A,F10.6,A,F10.6,A)') &
      'test_grid_overlap_vs_mct: MCT time=', t_mct_elapsed, &
      's, naive time=', t_naive_elapsed, 's'
    call log_notice(trim(log_msg))
  end if

  ! ============================================================
  ! 5. 清理
  ! ============================================================
  if (allocated(send_data)) deallocate(send_data)
  if (allocated(recv_data_mct)) deallocate(recv_data_mct)
  if (allocated(recv_data_naive)) deallocate(recv_data_naive)
  if (allocated(my_peers)) deallocate(my_peers)
  if (allocated(my_comm_descs)) deallocate(my_comm_descs)

end subroutine test_grid_overlap_vs_mct


end module da_coupler
