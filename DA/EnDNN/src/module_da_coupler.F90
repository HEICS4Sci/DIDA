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
      obs_stat_interval_vertical, da_halo, onepoint_x, onepoint_y, onepoint_z, &
      perlin_seed_perturb
   use string
   use splitchar
   use var_info_mod
   use flogger
   use grid_transfer  ! grid_transfer 模块提供 gt_* 类型和子程序
   use gtc             ! GTC (C++ grid transfer)
   use dragon_coupler, only: dragon_enabled, dragon_tile
   use fe_coupler      ! FusionEngine tensor-store transport (comm_middleware='fe')
   use iso_c_binding
   use check_nan_mod
   use dida_timing_mod
   use, intrinsic :: ieee_arithmetic

   implicit none

   ! ==================== 共用 (MCT / GT / GTC 均用) ====================
   integer :: myid, nc_memst, nc_memed, nc_sec, nc_res, nc_mem

   ! ==================== MCT 专用 (comm_middleware == 'mct') ====================
   type(GlobalSegMap)   :: DA_GSMap, DA_N_GSMap, DA_NN_MAP
   type(GlobalSegMap)   :: NC_MAP, DA_IMAP
   type(Rearranger)     :: DA_Re_back, R_NC2DA, R_DA2NC
   type(AttrVect)       :: DA_AV, DA_AV_N, DA_AV_NN, NC_AV
   type(Router)         :: R_DA2NN
   type(Router), allocatable, dimension(:) :: R_DA2ATM  ! ATM_COUPLING only
   integer              :: nc_size, da_isize, avsize, av_nsize, nn_size, size_nooverlap
   integer, allocatable, dimension(:) :: length, length_t, length_n
   integer*8, allocatable, dimension(:) :: nn_start, start, start_t, start_n
   axb_type, dimension(:), pointer :: avdata

   ! ==================== GT 专用 (comm_middleware == 'gt') ====================
   type(gt_grid_t), target, save    :: gt_grid, gt_grid_io
   type(gt_transfer_t), save        :: gt_da2nn_naive, gt_da2nn_2stage
   type(gt_transfer_t), save        :: gt_nn2da_naive, gt_nn2da_2stage, gt_io_da2nn
   yb_type, allocatable             :: gt_send_data(:,:,:,:), gt_recv_data_reverse_2stage(:,:,:,:)
   yb_type, allocatable             :: gt_io_send(:,:,:,:), gt_io_recv(:,:,:,:)

   ! ==================== GTC 专用 (comm_middleware == 'gtc') ====================
   type(c_ptr), save :: c_grid_ptr     = c_null_ptr
   type(c_ptr), save :: c_grid_io_ptr  = c_null_ptr
   type(c_ptr), save :: c_da2nn_ptr    = c_null_ptr
   type(c_ptr), save :: c_nn2da_ptr    = c_null_ptr
   type(c_ptr), save :: c_da2nn_io_ptr = c_null_ptr
   yb_type, allocatable :: c_io_send(:,:,:,:)

   ! ==================== GTC over FusionEngine (comm_middleware == 'fe',
   ! DIDA_FE_EXCHANGE=gtc3) ===================================================
   ! One handle per DA rank: its own data client, the grid table both tasks
   ! published, and this rank's actions of both exchange plans.
   type(c_ptr), save :: c_gtc3_ptr     = c_null_ptr

   ! ==================== GTC-DBG 专用 (comm_middleware == 'gtc-dbg') ====================
   xb_type, allocatable :: gtc_dbg_recv_buf(:,:,:,:)

contains

   subroutine init_da_coupler(MPI_DA_GROUP)
      implicit none
      integer, intent(in) :: MPI_DA_GROUP
      integer :: i, j, mem_num, mem_num_local, ij
      integer :: ierr
      integer :: halo2
      integer*8 :: nn_gnum, gnum
      integer :: ylength_max
      integer :: groupid
      integer, allocatable, dimension(:) :: var_lev
      character(len=20), dimension(10) :: var_name
      integer :: n_var, n_max, da_nmax

      ! ---------- 共用：rank、halo、成员数、namelist 解析、NC 成员划分 ----------
      call MPI_Comm_rank(MPI_DA_GROUP, myid, ierr)
      halo2 = da_halo*2
      mem_num = svr_ensemble
      mem_num_local = svr_ensemble
#if defined ATM_COUPLING
      mem_num = atm_ensemble_total
      mem_num_local = atm_ensemble_total/atm_ensemble_group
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

      ! ---------- MCT 专用：MCTWorld、DA/NC/NN/Bin 的 GlobalSegMap/Rearranger/AttrVect/Router ----------
      if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg')) then
         call log_print_root("comm_middleware: DA coupler using MCT")
         call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_DA_GROUP, DA_Id)

         ylength_max = yed - yst + 1 + halo2
         allocate (start_t(num_lev*ylength_max*3))
         allocate (length_t(num_lev*ylength_max*3))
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

         nn_gnum = 1
         nn_gnum = nn_gnum*num_lon*num_lat*n_max*mem_num
         allocate (start_t(1))
         allocate (length_t(1))
         start_t(1) = 1
         start_t(1) = start_t(1)*(nc_memst - 1)*num_lat*num_lon*n_max + 1
         length_t(1) = nc_mem*num_lon*num_lat*n_max
         call GlobalSegMap_init(NC_MAP, start_t, length_t, 0, MPI_DA_GROUP, DA_Id, gsize=nn_gnum)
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
         nc_size = GlobalSegMap_lsize(NC_MAP, MPI_DA_GROUP)
         call AttrVect_init(NC_AV, rList="val", lsize=nc_size)
         call Rearranger_init(NC_MAP, DA_NN_MAP, MPI_DA_GROUP, R_NC2DA)
         if (da_nc_enabled) then
            call Rearranger_init(DA_NN_MAP, NC_MAP, MPI_DA_GROUP, R_DA2NC)
         end if
         deallocate (start_t)
         deallocate (length_t)
         deallocate (nn_start)
         deallocate (length_n)
         if (.not. ai_share_process) then
            call Router_init_py(NN_Id, DA_NN_MAP, MPI_DA_GROUP, R_DA2NN)
         end if
      end if

      ! ---------- GT 专用：grid_transfer 网格与传输器 ----------
      if ((.not. decouple_enabled) .and. trim(comm_middleware) == 'gt') then
         call log_notice_root("comm_middleware: DA coupler using grid_transfer (GT)")
         call gt_grid%init(MPI_COMM_WORLD, DA_Color, NN_Color, &
            xst, xed, yst, yed, 1, svr_ensemble, n_max)
         call gt_da2nn_naive%init(gt_grid, GT_MODE_NAIVE, DA_Color, NN_Color)
         call gt_da2nn_2stage%init(gt_grid, GT_MODE_2STAGE, DA_Color, NN_Color, MPI_COMM_WORLD)
         call gt_nn2da_naive%init(gt_grid, GT_MODE_NAIVE, NN_Color, DA_Color)
         call gt_nn2da_2stage%init(gt_grid, GT_MODE_2STAGE, NN_Color, DA_Color, MPI_COMM_WORLD)
         call log_notice_root("grid_transfer: DA grid initialized, num_peers="//to_str(gt_grid%num_peers))
         call gt_grid_io%init(MPI_COMM_WORLD, DA_Color, NN_Color, &
            1, num_lon, 1, num_lat, nc_memst, nc_memed, n_max)
         call gt_io_da2nn%init(gt_grid_io, GT_MODE_NAIVE, DA_Color, NN_Color)
         call log_notice_root("grid_transfer: DA IO grid initialized, num_peers="//to_str(gt_grid_io%num_peers))
      end if

      if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg')) then
        call log_notice_root("comm_middleware: DA coupler using GTC (C++)")
        block
          double precision :: t0, t1
          t0 = MPI_Wtime()
          c_grid_io_ptr = gtc_grid_create(MPI_COMM_WORLD, DA_Color, 1, num_lon, 1, num_lat, 1, n_max, nc_memst, nc_memed)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_grid_create(c_grid_io_ptr)      "//to_str(t1-t0, 2)//"s")
          t0 = t1
          c_grid_ptr = gtc_grid_create(MPI_COMM_WORLD, DA_Color, xst, xed, yst, yed, 1, n_max, 1, svr_ensemble)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_grid_create(c_grid_ptr)      "//to_str(t1-t0, 2)//"s")
          t0 = t1
          c_da2nn_io_ptr = gtc_trans_create(c_grid_io_ptr, "mstage", DA_Color, NN_Color)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_trans_create(c_da2nn_io_ptr)     "//to_str(t1-t0, 2)//"s")
          t0 = t1
          c_da2nn_ptr = gtc_trans_create(c_grid_ptr, "mstage", DA_Color, NN_Color)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_trans_create(c_da2nn_ptr)  "//to_str(t1-t0, 2)//"s")
          t0 = t1
          c_nn2da_ptr = gtc_trans_create(c_grid_ptr, "mstage", NN_Color, DA_Color)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_trans_create(c_nn2da_ptr)  "//to_str(t1-t0, 2)//"s")
          t0 = t1
          call gtc_trans_mstage_set_style(c_da2nn_io_ptr, 97)
          call gtc_trans_mstage_set_style(c_da2nn_ptr, 98)
          call gtc_trans_mstage_set_style(c_nn2da_ptr, 99)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: set_style(97,98,99)      "//to_str(t1-t0, 2)//"s")
         
          t0 = t1
          call gtc_trans_setup(c_nn2da_ptr)
         !  call gtc_trans_setup_revert(c_nn2da_ptr, c_da2nn_ptr)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_trans_setup(nn2da)   "//to_str(t1-t0, 2)//"s")

          t0 = t1
         !  call gtc_trans_setup(c_da2nn_ptr)
          call gtc_trans_setup_revert(c_da2nn_ptr, c_nn2da_ptr)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_trans_setup(da2nn)   "//to_str(t1-t0, 2)//"s")


          t0 = t1
          call gtc_trans_setup(c_da2nn_io_ptr)
          t1 = MPI_Wtime()
          call log_notice_root("GTC: gtc_trans_setup(io)      "//to_str(t1-t0, 2)//"s")
        end block
        call log_notice_root("GTC: DA grid and transfers initialized")
      end if

      if (fe_enabled() .and. fe_gtc3() .and. .not. decouple_enabled) then
        call da_gtc3_init(MPI_DA_GROUP)
      end if

   end subroutine

   ! ---- GTC over FusionEngine (DIDA_FE_EXCHANGE=gtc3) -----------------------
   ! The handshake blocks until every rank of both tasks registered its box and
   ! DA rank 0 paired all edges. The grid is the regular exchange grid: this
   ! DA rank's tile with all levels and all members (the box gtc_grid_create
   ! gets in the native path).
   subroutine da_gtc3_init(comm)
      integer, intent(in) :: comm
      character(len=20), dimension(10) :: var_name
      integer :: rank, nprocs, da_procs, nn_procs, n_init, n_cycles, status, ierr
      integer :: n_var, n_max, i
      call fe_gtc_sizes(comm, da_procs, nn_procs)
      call fe_gtc_sequence(n_init, n_cycles)
      if (n_init /= 1) then
         call fe_abort(comm, "comm_middleware='fe' with DIDA_FE_EXCHANGE=gtc3 requires "// &
            "init_from_nn=.true. and init_enabled=.true. (the initial I/O exchange is not ported)")
      end if
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      ! Levels of the exchanged fields, counted as in init_da_coupler and nn_init.
      call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
      n_max = 0
      do i = 1, n_var
         n_max = n_max + dnn_var_lev(i)
      end do
      call log_notice("[gtc3] DA handshake: tile x=["//trim(to_str(xst))//","//trim(to_str(xed))//"] "// &
         "y=["//trim(to_str(yst))//","//trim(to_str(yed))//"] z=1,"//trim(to_str(n_max))// &
         " w=1,"//trim(to_str(svr_ensemble))//" D="//trim(to_str(da_procs))//" N="//trim(to_str(nn_procs)))
      c_gtc3_ptr = gtc_fe_create(GTC_FE_ROLE_DA, rank, nprocs, da_procs, nn_procs, DA_Color, NN_Color, &
         xst, xed, yst, yed, 1, n_max, 1, svr_ensemble, xb_size, n_init, n_cycles, status)
      if (status /= 0) call fe_abort(comm, "gtc3 DA handshake failed (status "//trim(to_str(status))// &
         "): "//gtc_fe_error(c_gtc3_ptr))
   end subroutine da_gtc3_init

   ! A nonzero transport status ends this task: the engine stops the whole
   ! coupled group, so no peer waits for a message that will never come.
   subroutine da_gtc3_check(comm, status, where)
      integer, intent(in) :: comm, status
      character(len=*), intent(in) :: where
      if (status == 0) return
      call fe_abort(comm, "gtc3 "//where//" failed (status "//trim(to_str(status))//"): "// &
         gtc_fe_error(c_gtc3_ptr))
   end subroutine da_gtc3_check

   ! DA rank 0 collects final/<gid> from every NN rank, then each DA rank
   ! releases its own client. Must run before fe_finish.
   subroutine da_gtc3_close(comm)
      integer, intent(in) :: comm
      integer :: status
      if (.not. c_associated(c_gtc3_ptr)) return
      status = gtc_fe_final(c_gtc3_ptr)
      call da_gtc3_check(comm, status, "final confirmation")
      status = gtc_fe_destroy(c_gtc3_ptr)
      c_gtc3_ptr = c_null_ptr                    ! the handle is gone: no gtc_fe_error after this
      if (status /= 0) call fe_abort(comm, "gtc3 shutdown reported status "//trim(to_str(status)))
   end subroutine da_gtc3_close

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
      integer :: local_nlon, local_nlat  ! 本地经度/纬度格点数 (xed-xst+1, yed-yst+1)
      integer :: lon_st, lon_ed, lat_st, lat_ed
      integer :: ix, iy, iz, debug_int, niz
      integer :: mem_i, mem_st, mem_ed, mem_n

      axb_type, dimension(:), pointer :: recvdata, recv_nooverlap, nn_data, recv_ncdata
      axb_type, pointer :: nn_data_4dview(:, :, :, :)

      ! N = num of vars
      integer :: n_var, da_nvar
      ! n = num of n dimension (2d + 3d * lev)
      ! TODO: int8 for calculating num_grids
      integer:: num_grids
      integer :: dnn_max, da_nmax
      integer :: n_start, obs_num_2d, obs_num_3d

      integer, allocatable, dimension(:) :: var_lev
      integer, allocatable, dimension(:) :: da_var_lev
      integer, allocatable, dimension(:) :: da_var_lev_start
      character(len=20), dimension(10) :: var_name
      character(len=20), allocatable, dimension(:) :: var_name_ordered
      character(len=20), allocatable, dimension(:) :: d_var_name

      character(len=20) :: tname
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
      integer :: lsize_da
      integer :: t_send_data_sz, t_recv_data_sz
      type(datetime_type) da_start_time
      type(datetime_type) end_time
      type(datetime_type) curr_time
      type(timedelta_type) delta_time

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

      integer :: gt_tag, gt_ix, gt_iy, gt_iz, gt_im

      call GPTLstart("dafatm_coupling_init")
      call begin_log_and_timing(TID_DAFATM_COUPLING_INIT)
      checkpoint_fid = 0
      local_nlon = xed - xst + 1
      local_nlat = yed - yst + 1
      lon_st = 1 - da_halo
      lon_ed = local_nlon + da_halo
      lat_st = 1 - da_halo
      lat_ed = local_nlat + da_halo
      if (yst == 1) lat_st = 1
      if (yed == num_lat) lat_ed = local_nlat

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

      if (trim(comm_middleware) == 'gt') then
         if (.not. init_from_nn) then
            if (nc_mem > 0) then
               allocate(gt_io_send(num_lon, num_lat, dnn_max, nc_mem))
            else
               allocate(gt_io_send(1, 1, 1, 1))
            end if
            allocate(gt_io_recv(local_nlon, local_nlat, dnn_max, svr_ensemble))
         end if
         allocate(gt_send_data(local_nlon, local_nlat, dnn_max, svr_ensemble))
         allocate(gt_recv_data_reverse_2stage(local_nlon, local_nlat, dnn_max, svr_ensemble))
      end if
      if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
         if (.not. init_from_nn) then
            if (nc_mem > 0) then
               allocate(c_io_send(num_lon, num_lat, dnn_max, nc_mem))
            else
               allocate(c_io_send(1, 1, 1, 1))
            end if
         end if
      end if

      allocate (da_data(svr_ensemble, da_nmax, &
         1 - da_halo:local_nlat + da_halo, 1 - da_halo:local_nlon + da_halo))
      allocate (result_data(svr_ensemble, da_nmax, &
         1 - da_halo:local_nlat + da_halo, 1 - da_halo:local_nlon + da_halo))
      allocate (da_data_mean(da_nmax, 1:local_nlat, 1:local_nlon))
      allocate (result_data_mean(da_nmax, 1:local_nlat, 1:local_nlon))
      allocate (spread_b(da_nmax, 1:local_nlat, 1:local_nlon))
      allocate (spread_a(da_nmax, 1:local_nlat, 1:local_nlon))

      allocate (data_to_svr(mem_num, dnn_max, 1:local_nlat, 1:local_nlon))
      allocate (data_from_svr(svr_ensemble, dnn_max, 1:local_nlat, 1:local_nlon))
      if (online_perlin_enabled) then
         allocate (perlin_data(num_lon*num_lat*dnn_max))
      end if
      if (nc_mem > 0) then
         allocate (nc_data(num_lon, num_lat, dnn_max, nc_mem))
         allocate (temp_data(num_lon, num_lat, dnn_max))
      end if

      call MPI_Comm_rank(MPI_DA_GROUP, myrank, ierr)
      call MPI_Comm_rank(MPI_COMM_WORLD, myglobalrank, ierr)
      call MPI_Comm_size(MPI_DA_GROUP, lsize_da, ierr)

      if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg')) then
         allocate (recvdata(1:avsize))
         allocate (recv_nooverlap(1:av_nsize))
         allocate (nn_data(1:nn_size))
         nn_data_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:mem_num) => nn_data
         allocate (recv_ncdata(1:nc_size))
      end if
      if (trim(comm_middleware) == 'gtc-dbg') then
         allocate(gtc_dbg_recv_buf(svr_ensemble, dnn_max, local_nlat, local_nlon))
      end if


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

      ens_step = 1
      lth = len_trim(init_root_path)

      call end_log_and_timing(TID_DAFATM_COUPLING_INIT)
      call GPTLstop("dafatm_coupling_init")

      if ((.not. decouple_enabled) .and. (.not. ai_use_python) .and. (.not. fe_enabled()) .and. &
             (.not. dragon_enabled()) .and. DIDA_gbar_enabled) then
         call GPTLstart("letkf_gbar_before_init_members")
         call begin_log_and_timing(TID_GBAR_BEFORE_INIT)
         call MPI_Barrier(MPI_COMM_WORLD, ierr)
         call end_log_and_timing(TID_GBAR_BEFORE_INIT)
         call GPTLstop("letkf_gbar_before_init_members")
      end if

      ! 初值逻辑：init_from_nn 为 true 时由 NN 提供，为 false 时由 LETKF 侧 Perlin/离线读后经组件交互发 NN 再收 9002
      if (init_enabled .and. (.not. decouple_enabled)) then
        call GPTLstart("letkf_init_members")
        call begin_log_and_timing(TID_LETKF_INIT_MEMBERS)
        call letkf_init_members()
        call end_log_and_timing(TID_LETKF_INIT_MEMBERS)
        call GPTLstop("letkf_init_members")
      end if

      if (restart_ts > 0) then
         call log_print_root("checkpoint restart: will resume from ts="//to_str(restart_ts) &
            //", skipping ts 1.."//to_str(restart_ts - 1))
      end if

      do ts = 1, da_time
         ! (1) ts < restart_ts: fully completed steps, skip entirely (DA + NN both cycle)
         !     但第一步 (ts==1) 必须完整执行一次，避免首次时间步分配/初始化被跳过导致异常
         if (ts < restart_ts .and. ts /= 1) cycle

         call GPTLstart("letkf_cycles")
         call log_print_root("GOGOGO letkf_cycles: ts = "//to_str(ts))
         call begin_log_and_timing(TID_LETKF_CYCLE, to_str(ts))

         ! (2) ts > restart_ts (or restart_ts==0): normal DA computation
         if (ts /= restart_ts .and. da_run_enabled) then
            call GPTLstart("extract_da_vars_and_fill_halo")
            call begin_log_and_timing(TID_EXTRACT_AND_FILL_HALO, to_str(ts))
            call extract_da_vars_and_fill_halo()
            call end_log_and_timing(TID_EXTRACT_AND_FILL_HALO, to_str(ts))
            call GPTLstop("extract_da_vars_and_fill_halo")

            call GPTLstart("run_da_parallel")
            call begin_log_and_timing(TID_RUN_DA_PARALLEL, to_str(ts))
            call run_da_parallel(da_nmax, local_nlat, local_nlon, ts - 1, da_data, result_data, spread_b, spread_a)
            call end_log_and_timing(TID_RUN_DA_PARALLEL, to_str(ts))
            call GPTLstop("run_da_parallel")

            call GPTLstart("letkf_fill_to_svr")
            call begin_log_and_timing(TID_LETKF_FILL_TO_SVR, to_str(ts))
            call letkf_fill_data_to_svr()
            call end_log_and_timing(TID_LETKF_FILL_TO_SVR, to_str(ts))
            call GPTLstop("letkf_fill_to_svr")
         end if
         ! (3) ts == restart_ts: skip DA computation, load checkpoint below


         if (GPTLpr_enabled .and. myid < 1024) call GPTLpr(myglobalrank)
         ! if (GPTLpr_summary_enabled) call GPTLpr_summary_file(MPI_DA_GROUP, "letkf_cycle"//to_str(ts)//".summary")
         
         ! if (GPTLpr_enabled .and. myid < 1024) call GPTLpr(myglobalrank)
         ! if (GPTLpr_summary_enabled) call GPTLpr_summary_file(MPI_DA_GROUP, "letkf_cycle"//to_str(ts)//".summary")
         ! call MPI_Barrier(MPI_DA_GROUP, ierr)
         ! call MPI_Abort(MPI_DA_GROUP, 1, ierr)

         if (da_lbar_enabled) then
            call GPTLstart("da_lbar_after_da")
            call begin_log_and_timing(TID_LBAR_AFTER_DA, to_str(ts))
            call MPI_Barrier(MPI_DA_GROUP, ierr)
            call end_log_and_timing(TID_LBAR_AFTER_DA, to_str(ts))
            call GPTLstop("da_lbar_after_da")
         end if
         
         if ((.not. decouple_enabled) .and. (.not. ai_use_python) .and. (.not. fe_enabled()) .and. &
             (.not. dragon_enabled()) .and. DIDA_gbar_enabled) then
            call GPTLstart("letkf_gbar_before_send_to_nn")
            call begin_log_and_timing(TID_GBAR_BEFORE_SEND, to_str(ts))
            call MPI_Barrier(MPI_COMM_WORLD, ierr)
            call end_log_and_timing(TID_GBAR_BEFORE_SEND, to_str(ts))
            call GPTLstop("letkf_gbar_before_send_to_nn")
         end if

         ! Load checkpoint: restore data_to_svr for the restart step
         if (ts == restart_ts) then
            call GPTLstart("letkf_load_checkpoint")
            call begin_log_and_timing(TID_LOAD_CHECKPOINT, to_str(ts))
            call letkf_load_checkpoint()
            call end_log_and_timing(TID_LOAD_CHECKPOINT, to_str(ts))
            call GPTLstop("letkf_load_checkpoint")
         end if

         if (GPTLpr_enabled .and. myid < 1024) call GPTLpr(myglobalrank)
         ! if (GPTLpr_summary_enabled) call GPTLpr_summary_file(MPI_DA_GROUP, "letkf_cycle"//to_str(ts)//".summary")
         
         if (.not. decouple_enabled) then
            call GPTLstart("letkf_send_to_nn")
            call begin_log_and_timing(TID_LETKF_SEND_TO_NN, to_str(ts))
            call letkf_send_to_nn(6001 + ts)
            call MPI_Barrier(MPI_DA_GROUP, ierr)
            call end_log_and_timing(TID_LETKF_SEND_TO_NN, to_str(ts))
            call GPTLstop("letkf_send_to_nn")
         end if

         ! Save checkpoint (overlap with NN predict)
         if (checkpoint_enabled .and. mod(ts, checkpoint_freq) == 0 .and. ts > restart_ts) then
            call GPTLstart("letkf_save_checkpoint")
            call begin_log_and_timing(TID_SAVE_CHECKPOINT, to_str(ts))
            call letkf_save_checkpoint()
            call end_log_and_timing(TID_SAVE_CHECKPOINT, to_str(ts))
            call GPTLstop("letkf_save_checkpoint")
         end if

         ! Output: skip on restart step (da_data/result_data not computed)
         if (da_output_enabled .and. ts /= restart_ts) then
            call GPTLstart("letkf_output")
            call begin_log_and_timing(TID_LETKF_OUTPUT, to_str(ts))
            call letkf_output_nc_or_bin()
            call end_log_and_timing(TID_LETKF_OUTPUT, to_str(ts))
            call GPTLstop("letkf_output")
         end if
         
         if ((.not. decouple_enabled) .and. (.not. ai_use_python) .and. (.not. fe_enabled()) .and. &
             (.not. dragon_enabled()) .and. DIDA_gbar_enabled) then
            call GPTLstart("letkf_gbar_before_recv_from_nn")
            call begin_log_and_timing(TID_GBAR_BEFORE_RECV, to_str(ts))
            call MPI_Barrier(MPI_COMM_WORLD, ierr)
            call end_log_and_timing(TID_GBAR_BEFORE_RECV, to_str(ts))
            call GPTLstop("letkf_gbar_before_recv_from_nn")
         end if
         

         if (ts /= da_time .and. .not. decouple_enabled) then
            call GPTLstart("letkf_recv_from_nn")
            call begin_log_and_timing(TID_LETKF_RECV_FROM_NN, to_str(ts))
            call letkf_recv_from_nn(8001 + ts)
            call MPI_Barrier(MPI_DA_GROUP, ierr)
            call end_log_and_timing(TID_LETKF_RECV_FROM_NN, to_str(ts))
            call GPTLstop("letkf_recv_from_nn")
         end if

         call end_log_and_timing(TID_LETKF_CYCLE, to_str(ts))
         call GPTLstop("letkf_cycles")
         
         call dida_timing_print_summary()
         if (GPTLpr_enabled .and. myid < 1024) call GPTLpr(myglobalrank)
         ! if (GPTLpr_summary_enabled) call GPTLpr_summary_file(MPI_DA_GROUP, "letkf_cycle"//to_str(ts)//".summary")
      end do

      deallocate (da_data)
      deallocate (result_data)
      deallocate (da_data_mean)
      deallocate (result_data_mean)
      deallocate (var_name_ordered)
      deallocate (var_lev)
      deallocate (d_var_name)
      deallocate (da_var_lev)
      deallocate (da_var_lev_start)
      deallocate (spread_b)
      deallocate (spread_a)
      deallocate (data_to_svr)
      deallocate (data_from_svr)
      if (allocated(perlin_data)) deallocate (perlin_data)
      if (allocated(nc_data)) deallocate (nc_data)
      if (allocated(temp_data)) deallocate (temp_data)
      if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg')) then
         if (associated(recvdata)) deallocate (recvdata)
         if (associated(recv_nooverlap)) deallocate (recv_nooverlap)
         if (associated(nn_data)) deallocate (nn_data)
         if (associated(recv_ncdata)) deallocate (recv_ncdata)
      end if
      if (allocated(gtc_dbg_recv_buf)) deallocate (gtc_dbg_recv_buf)

      if (fe_enabled()) then
         ! gtc3: DA rank 0 waits until every NN rank published its final
         ! confirmation, then each rank releases its own data client. The
         ! exchange being consumed does not mean the NN work is done.
         if (fe_gtc3()) call da_gtc3_close(MPI_DA_GROUP)
         ! Rank 0 of the DA task closes the FE client and logs the
         ! transport statistics (puts/gets, pack/put/get/scatter seconds).
         call fe_finish(MPI_DA_GROUP)
      end if
   contains
      subroutine letkf_init_members()
         if (init_from_nn) then
            call GPTLstart("letkf_init_members_recv")
            call begin_log_and_timing(TID_LETKF_INIT_RECV)
            call letkf_recv_from_nn(9002)
            call end_log_and_timing(TID_LETKF_INIT_RECV)
            call GPTLstop("letkf_init_members_recv")
         else
            if (fe_enabled()) then
               call log_error_root("comm_middleware='fe' requires init_from_nn=.true. "// &
                  "(the perlin/offline init exchange is not ported to the FE transport)")
               call MPI_Abort(MPI_DA_GROUP, 96, ierr)
            end if
            if (online_perlin_enabled) then
               call log_print_root("letkf_init_members: using online Perlin")
               block
                  character(len=1024) :: perlin_init_path
                  perlin_init_path = trim(init_root_path)
                  call GPTLstart("generate_members_main")
                  call begin_log_and_timing(TID_GENERATE_MEMBERS)
                  call generate_members_main(mem_num, num_members_files, perlin_init_path, &
                     octaves, persistence, amplitude, stretch, &
                     perlin_member_counts, perlin_std_profile, &
                     num_lon, num_lat, dnn_max, num_grids, &
                     MPI_DA_GROUP, perlin_seed_perturb, perlin_data, .true.)
                  call end_log_and_timing(TID_GENERATE_MEMBERS)
                  call GPTLstop("generate_members_main")
               end block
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
               end if
            else
               call log_print_root("letkf_init_members: using offline bin files")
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
               end if
            end if
            ! --- GTC IO path (gtc or gtc-dbg): send to NN, recv back ---
            if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
               if (nc_mem > 0) then
                  if (online_perlin_enabled) then
                     debug_int = 0
                     do iz = 1, dnn_max
                        do iy = 1, num_lat
                           do ix = 1, num_lon
                              c_io_send(ix, iy, iz, 1) = real(perlin_data(debug_int + 1), kind=kind(c_io_send))
                              debug_int = debug_int + 1
                           end do
                        end do
                     end do
                  else
                     do mem_i = 1, nc_mem
                        do iz = 1, dnn_max
                           do iy = 1, num_lat
                              do ix = 1, num_lon
                                 c_io_send(ix, iy, iz, mem_i) = real(nc_data(ix, iy, iz, mem_i), kind=kind(c_io_send))
                              end do
                           end do
                        end do
                     end do
                  end if
               end if
               call gtc_trans_run(c_da2nn_io_ptr, c_io_send, "x:y:z:w")
               data_from_svr = 0.0
               call gtc_trans_run(c_nn2da_ptr, data_from_svr, "w:z:y:x")
               if (trim(comm_middleware) == 'gtc-dbg') gtc_dbg_recv_buf = data_from_svr
            end if
            ! --- MCT local path (mct or gtc-dbg): Rearranger within DA ---
            if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
               if (nc_mem > 0) then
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
               call Rearranger_rearrange(NC_AV, DA_AV_NN, R_NC2DA)
               call AttrVect_exportRAttr(DA_AV_NN, "val", nn_data, da_isize)
               data_from_svr = reshape(nn_data_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:mem_num), &
                  shape=[mem_num, dnn_max, local_nlat, local_nlon], &
                  order=[2, 4, 3, 1])
            end if
            ! --- GT path (gt only) ---
            if (trim(comm_middleware) == 'gt') then
               if (nc_mem > 0) then
                  if (online_perlin_enabled) then
                     debug_int = 0
                     do iz = 1, dnn_max
                        do iy = 1, num_lat
                           do ix = 1, num_lon
                              gt_io_send(ix, iy, iz, 1) = real(perlin_data(debug_int + 1), kind=kind(gt_io_send))
                              debug_int = debug_int + 1
                           end do
                        end do
                     end do
                  else
                     do mem_i = 1, nc_mem
                        do iz = 1, dnn_max
                           do iy = 1, num_lat
                              do ix = 1, num_lon
                                 gt_io_send(ix, iy, iz, mem_i) = real(nc_data(ix, iy, iz, mem_i), kind=kind(gt_io_send))
                              end do
                           end do
                        end do
                     end do
                  end if
               end if
               call gt_io_da2nn%execute(MPI_COMM_WORLD, gt_io_send, 9001)
               gt_io_recv = 0.0
               call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_io_recv, 9002)
               do gt_im = 1, svr_ensemble
                  do gt_iz = 1, dnn_max
                     do gt_iy = 1, local_nlat
                        do gt_ix = 1, local_nlon
                           data_from_svr(gt_im, gt_iz, gt_iy, gt_ix) = real(gt_io_recv(gt_ix, gt_iy, gt_iz, gt_im), kind=kind(data_from_svr))
                        end do
                     end do
                  end do
               end do
            end if
            ! --- GTC-DBG comparison ---
            if (trim(comm_middleware) == 'gtc-dbg') then
               call compare_gtc_vs_mct_4d(gtc_dbg_recv_buf, data_from_svr, &
                  svr_ensemble, dnn_max, local_nlat, local_nlon, "letkf_init(not_from_nn)")
            end if
         end if
         if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
            if (allocated(c_io_send)) deallocate(c_io_send)
            call gtc_trans_destroy(c_da2nn_io_ptr)
            c_da2nn_io_ptr = c_null_ptr
            call gtc_grid_destroy(c_grid_io_ptr)
            c_grid_io_ptr = c_null_ptr
            call log_notice_root("GTC: released c_da2nn_io_ptr and c_grid_io_ptr after init")
         end if
      end subroutine letkf_init_members

      subroutine letkf_fill_data_to_svr()
         data_to_svr(:, 1:da_var_lev_start(1) - 1, :, :) = data_from_svr(:, 1:da_var_lev_start(1) - 1, :, :)
         n_start = 0
         do i = 1, da_nvar
            do iz = 1, da_var_lev(i)
               do iy = 1, local_nlat
                  do ix = 1, local_nlon
                     data_to_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix) = result_data(1:svr_ensemble, n_start + iz, iy, ix)
                  end do
               end do
            end do
            n_start = n_start + da_var_lev(i)
         end do
      end subroutine letkf_fill_data_to_svr

      subroutine letkf_recv_from_nn(gt_tag)
         integer, intent(in) :: gt_tag
         integer :: status
         if (dragon_enabled()) then
            data_from_svr = 0.0
            call dragon_tile(MPI_DA_GROUP, data_from_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                             yst, yed, xst, xed, dnn_max, gt_tag, sending=.false.)
         else if (fe_enabled()) then
            data_from_svr = 0.0
            if (fe_gtc3()) then
               ! NN -> DA over the 3stage chains: every DA rank takes its own
               ! last hop and forwards the hops routed through it.
               if (gt_tag == 9002) then
                  call gtc_fe_run_tile(c_gtc3_ptr, GTC_FE_PLAN_N2D, GTC_FE_EVENT_INIT, 0, data_from_svr, status)
               else
                  call gtc_fe_run_tile(c_gtc3_ptr, GTC_FE_PLAN_N2D, GTC_FE_EVENT_CYCLE, gt_tag - 8001, data_from_svr, status)
               end if
               call da_gtc3_check(MPI_DA_GROUP, status, "NN->DA exchange (tag "//trim(to_str(gt_tag))//")")
            else if (fe_a2a()) then
               if (gt_tag == 9002) then
                  call fe_da_get_pairs(MPI_DA_GROUP, data_from_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                     yst, yed, xst, xed, svr_ensemble, dnn_max, "dida/nn2da/init")
               else
                  call fe_da_get_pairs(MPI_DA_GROUP, data_from_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                     yst, yed, xst, xed, svr_ensemble, dnn_max, "dida/nn2da/ts"//to_str(gt_tag - 8001))
               end if
            else if (gt_tag == 9002) then
               call fe_da_get(MPI_DA_GROUP, data_from_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                  yst, yed, xst, xed, svr_ensemble, dnn_max, "dida/nn2da/init")
            else
               call fe_da_get(MPI_DA_GROUP, data_from_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                  yst, yed, xst, xed, svr_ensemble, dnn_max, "dida/nn2da/ts"//to_str(gt_tag - 8001))
            end if
         end if
         ! --- GTC recv (gtc or gtc-dbg) ---
         if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
            data_from_svr = 0.0
            call gtc_trans_run(c_nn2da_ptr, data_from_svr, "w:z:y:x")
            if (trim(comm_middleware) == 'gtc-dbg') gtc_dbg_recv_buf = data_from_svr
         end if
         ! --- MCT recv (mct or gtc-dbg) ---
         if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
            call MCT_Recv(DA_AV_NN, R_DA2NN)
            call AttrVect_exportRAttr(DA_AV_NN, "val", nn_data, da_isize)
            data_from_svr = reshape(nn_data_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:mem_num), &
               shape=[mem_num, dnn_max, local_nlat, local_nlon], &
               order=[2, 4, 3, 1])
         end if
         ! --- GT recv (gt only) ---
         if (trim(comm_middleware) == 'gt') then
            gt_recv_data_reverse_2stage = 0.0
            call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_recv_data_reverse_2stage, gt_tag)
            do gt_im = 1, svr_ensemble
               do gt_iz = 1, dnn_max
                  do gt_iy = 1, local_nlat
                     do gt_ix = 1, local_nlon
                        data_from_svr(gt_im, gt_iz, gt_iy, gt_ix) = real(gt_recv_data_reverse_2stage(gt_ix, gt_iy, gt_iz, gt_im), kind=kind(data_from_svr))
                     end do
                  end do
               end do
            end do
         end if
         call log_print_root("GOGOGO letkf_recv_from_nn done.")
         ! --- GTC-DBG comparison ---
         if (trim(comm_middleware) == 'gtc-dbg') then
            call log_print_root("GOGOGO compare_gtc_vs_mct_4d.")
            call compare_gtc_vs_mct_4d(gtc_dbg_recv_buf, data_from_svr, &
               svr_ensemble, dnn_max, local_nlat, local_nlon, &
               "letkf_recv tag="//to_str(gt_tag))
         end if
      ! [debug-chk] transport-agnostic checksum of the field this rank received
      block
         real(kind=8) :: chk_sum
         chk_sum = sum(real(data_from_svr, kind=8))
         print '("CHK da_recv rk=",i3," tag=",i4," tile=[",i3,",",i3,"]x[",i3,",",i3,"]", &
            &" sum=",es22.14," max=",es12.4," first3=",3es12.4)', &
            myid, gt_tag, yst, yed, xst, xed, chk_sum, real(maxval(data_from_svr), 8), &
            real(data_from_svr(1, 1, 1, 1), 8), real(data_from_svr(2, 1, 1, 1), 8), &
            real(data_from_svr(3, 1, 1, 1), 8)
      end block
      end subroutine letkf_recv_from_nn

      subroutine letkf_send_to_nn(gt_tag)
         integer, intent(in) :: gt_tag
         integer :: status
         if (dragon_enabled()) then
            call dragon_tile(MPI_DA_GROUP, data_to_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                             yst, yed, xst, xed, dnn_max, gt_tag, sending=.true.)
         else if (fe_enabled()) then
            if (fe_gtc3()) then
               ! DA -> NN over the reversed 3stage chains: every DA rank packs
               ! its tile and forwards the hops routed through it.
               call gtc_fe_run_tile(c_gtc3_ptr, GTC_FE_PLAN_D2N, GTC_FE_EVENT_CYCLE, gt_tag - 6001, data_to_svr, status)
               call da_gtc3_check(MPI_DA_GROUP, status, "DA->NN exchange (tag "//trim(to_str(gt_tag))//")")
            else if (fe_a2a()) then
               call fe_da_put_pairs(MPI_DA_GROUP, data_to_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                  yst, yed, xst, xed, svr_ensemble, dnn_max, "dida/da2nn/ts"//to_str(gt_tag - 6001))
            else
               call fe_da_put(MPI_DA_GROUP, data_to_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
                  yst, yed, xst, xed, svr_ensemble, dnn_max, "dida/da2nn/ts"//to_str(gt_tag - 6001))
            end if
         end if
         ! --- GTC send (gtc or gtc-dbg) ---
         if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
            call gtc_trans_run(c_da2nn_ptr, data_to_svr, "w:z:y:x")
         end if
         ! --- MCT send (mct or gtc-dbg) ---
         if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
            nn_data_4dview = reshape(data_to_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), &
               shape=[dnn_max, local_nlon, local_nlat, mem_num], &
               order=[4, 1, 3, 2])
            call AttrVect_importRAttr(DA_AV_NN, "val", nn_data, nn_size)
            call MCT_Send(DA_AV_NN, R_DA2NN)
         end if
         ! --- GT send (gt only) ---
         if (trim(comm_middleware) == 'gt') then
            gt_send_data = reshape(real(data_to_svr(1:svr_ensemble, 1:dnn_max, 1:local_nlat, 1:local_nlon), kind=kind(gt_send_data)), &
               shape=[local_nlon, local_nlat, dnn_max, svr_ensemble], &
               order=[4, 3, 2, 1])
            call gt_da2nn_2stage%execute(MPI_COMM_WORLD, gt_send_data, gt_tag)
         end if
      end subroutine letkf_send_to_nn

      subroutine letkf_output_nc_or_bin()
         curr_time = da_start_time + create_timedelta(seconds=(ts - 1)*da_in_seconds)
         ! (ens_num, n_2d + lev_num * n_3d, lat_num, lon_num)
         curr_time_str = curr_time%format('%Y%m%d%H%M')
         da_data_mean = sum(da_data(1:mem_num, 1:da_nmax, 1:local_nlat, 1:local_nlon), dim=1)/mem_num
         result_data_mean = sum(result_data(1:mem_num, 1:da_nmax, 1:local_nlat, 1:local_nlon), dim=1)/mem_num
         if (da_nc_enabled) then
            call mpi_barrier(MPI_DA_GROUP, ierr)
            call log_print_root("BEGIN: da_output_nc")
            call da_output_nc(myrank, MPI_DA_GROUP, yst, yed, xst, xed, obs_num_2d, obs_num_3d, d_var_name, &
               curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)
            call mpi_barrier(MPI_DA_GROUP, ierr)
            call log_print_root("END: da_output_nc")
         else
            call log_print_root("BEGIN: da_output_binary")
            call da_output_bin(MPI_DA_GROUP, myrank, lsize_da, xst, xed, yst, yed, &
               local_nlat, local_nlon, num_lon, num_lat, dnn_max, da_nmax, &
               num_grids, curr_time_str, da_data_mean, result_data_mean, temp_data)
            call log_print_root("END: da_output_binary")
         end if
      end subroutine letkf_output_nc_or_bin

      subroutine ckpt_get_hier_path(fpath, rank, np)
         character(len=*), intent(out) :: fpath
         integer, intent(in) :: rank, np
         integer, parameter :: MAX_CHILDREN = 300
         integer :: depth, level, idx_v, d
         integer(kind=8) :: cap
         character(len=16) :: idx_str

         depth = 1
         cap = int(MAX_CHILDREN, kind=8)
         do while (cap < int(np, kind=8))
            depth = depth + 1
            cap = cap * int(MAX_CHILDREN, kind=8)
         end do
         fpath = ''
         d = 1
         do level = 1, depth - 1
            d = d * MAX_CHILDREN
         end do
         do level = 1, depth
            idx_v = mod(rank/d, MAX_CHILDREN)
            write (idx_str, '(i3.3)') idx_v
            if (len_trim(fpath) > 0) then
               fpath = trim(fpath)//'/d_'//trim(idx_str)
            else
               fpath = 'd_'//trim(idx_str)
            end if
            if (d > 1) d = d/MAX_CHILDREN
         end do
      end subroutine ckpt_get_hier_path

      subroutine ckpt_mkdir_p(dir_path)
         character(len=*), intent(in) :: dir_path
         character(len=1024) :: cmd
         integer :: istat
         cmd = 'mkdir -p "'//trim(dir_path)//'"'
         call execute_command_line(trim(cmd), exitstat=istat)
      end subroutine ckpt_mkdir_p

      subroutine letkf_save_checkpoint()
         character(len=512) :: hier_path, ckpt_dir, ckpt_file
         integer :: funit, ckpt_recl

         curr_time = da_start_time + create_timedelta(seconds=ts*da_in_seconds)
         curr_time_str = curr_time%format('%Y%m%d%H%M')

         call ckpt_get_hier_path(hier_path, myid, lsize_da)

         ckpt_dir = trim(checkpoint_path)//'/'//trim(to_str(checkpoint_fid))//'/'//trim(hier_path)
         call ckpt_mkdir_p(ckpt_dir)

         write(ckpt_file, '(A,A,I0,A)') trim(ckpt_dir), '/ts_', ts, '.bin'

         ckpt_recl = 4 * mem_num * dnn_max * local_nlat * local_nlon
         open(newunit=funit, file=trim(ckpt_file), access='direct', &
              form='unformatted', status='replace', recl=ckpt_recl)
         write(funit, rec=1) data_to_svr(:, :, 1:local_nlat, 1:local_nlon)
         close(funit)

         if (myid == 0) then
            open(newunit=funit, file=trim(checkpoint_path)//'/latest_checkpoint.txt', &
                 status='replace', action='write')
            write(funit, '(A,I0)') 'Latest_FID: ', checkpoint_fid
            write(funit, '(A,I0)') 'Restart_TS: ', ts
            write(funit, '(A)')    'Time_Str:   '//curr_time_str
            close(funit)
         end if

         call log_notice("ckpt saved: "//trim(ckpt_file))
         checkpoint_fid = 1 - checkpoint_fid
      end subroutine letkf_save_checkpoint

      subroutine letkf_load_checkpoint()
         character(len=512) :: hier_path, ckpt_dir, ckpt_file
         integer :: funit, ckpt_recl, load_fid, io_stat

         load_fid = 0
         if (myid == 0) then
            open(newunit=funit, file=trim(checkpoint_path)//'/latest_checkpoint.txt', &
                 status='old', action='read', iostat=io_stat)
            if (io_stat == 0) then
               read(funit, '(12X,I10)') load_fid
               close(funit)
            end if
         end if
         call MPI_Bcast(load_fid, 1, MPI_INTEGER, 0, MPI_DA_GROUP, ierr)

         call ckpt_get_hier_path(hier_path, myid, lsize_da)
         ckpt_dir = trim(checkpoint_path)//'/'//trim(to_str(load_fid))//'/'//trim(hier_path)
         write(ckpt_file, '(A,A,I0,A)') trim(ckpt_dir), '/ts_', restart_ts, '.bin'

         ckpt_recl = 4 * mem_num * dnn_max * local_nlat * local_nlon
         open(newunit=funit, file=trim(ckpt_file), access='direct', &
              form='unformatted', status='old', recl=ckpt_recl, iostat=io_stat)
         if (io_stat /= 0) then
            call log_error("ckpt load FAILED: "//trim(ckpt_file))
            call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
         end if
         read(funit, rec=1) data_to_svr(:, :, 1:local_nlat, 1:local_nlon)
         close(funit)

         call log_notice("ckpt loaded: "//trim(ckpt_file))
      end subroutine letkf_load_checkpoint

      subroutine extract_da_vars_and_fill_halo()
         integer :: n_start, i, ix, iy, iz, debug_int
         character(len=20) :: tname

         if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
            n_start = 0
            do i = 1, da_nvar
               do iz = 1, da_var_lev(i)
                  do iy = 1, local_nlat
                     do ix = 1, local_nlon
                        da_data(1:svr_ensemble, n_start + iz, iy, ix) = data_from_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix)
                     end do
                  end do
               end do
               n_start = n_start + da_var_lev(i)
            end do

            call AttrVect_zero(DA_AV_N, .true., .true.)
            n_start = 0
            do i = 1, da_nvar
               debug_int = 0
               do iz = 1, da_var_lev(i)
                  do iy = 1, local_nlat
                     do ix = 1, local_nlon
                        recv_nooverlap(debug_int + 1:debug_int + mem_num) = da_data(1:mem_num, n_start + iz, iy, ix)
                        debug_int = debug_int + mem_num
                     end do
                  end do
               end do
               n_start = n_start + da_var_lev(i)
               tname = trim(d_var_name(i))
               call AttrVect_importRAttr(DA_AV_N, static_string(tname, len_trim(tname)), recv_nooverlap)
            end do

            call Rearranger_rearrange(DA_AV_N, DA_AV, DA_Re_back)
            n_start = 0
            do i = 1, da_nvar
               tname = trim(d_var_name(i))
               call AttrVect_exportRAttr(DA_AV, static_string(tname, len_trim(tname)), recvdata, avsize)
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
         else if (trim(comm_middleware) == 'gt' .or. trim(comm_middleware) == 'gtc' &
                 .or. fe_enabled() .or. dragon_enabled()) then
            ! Both pair transports unpack the same DA layout as GTC before halo fill.
            n_start = 0
            do i = 1, da_nvar
               do iz = 1, da_var_lev(i)
                  do iy = 1, local_nlat
                     do ix = 1, local_nlon
                        da_data(1:svr_ensemble, n_start + iz, iy, ix) = data_from_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix)
                     end do
                  end do
               end do
               n_start = n_start + da_var_lev(i)
            end do
            do n_start = 1, da_nmax
               do ix = 1, local_nlon
                  do iy = 1 - da_halo, 0
                     da_data(1:svr_ensemble, n_start, iy, ix) = da_data(1:svr_ensemble, n_start, 1, ix)
                  end do
                  do iy = local_nlat + 1, local_nlat + da_halo
                     da_data(1:svr_ensemble, n_start, iy, ix) = da_data(1:svr_ensemble, n_start, local_nlat, ix)
                  end do
               end do
               do iy = 1 - da_halo, local_nlat + da_halo
                  do ix = 1 - da_halo, 0
                     da_data(1:svr_ensemble, n_start, iy, ix) = da_data(1:svr_ensemble, n_start, iy, 1)
                  end do
                  do ix = local_nlon + 1, local_nlon + da_halo
                     da_data(1:svr_ensemble, n_start, iy, ix) = da_data(1:svr_ensemble, n_start, iy, local_nlon)
                  end do
               end do
            end do
         end if
      end subroutine extract_da_vars_and_fill_halo
   end subroutine

   subroutine clean_da_coupler()

      implicit none
      integer :: groupid

      if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg')) then
#if defined ATM_COUPLING
         do groupid = 1, atm_ensemble_group
            call Router_clean(R_DA2ATM(groupid))
         end do
         deallocate (R_DA2ATM)
#endif
         call Rearranger_clean(DA_Re_back)
         call AttrVect_clean(DA_AV)
         call AttrVect_clean(DA_AV_N)
         call GlobalSegMap_clean(DA_GSMap)
         call GlobalSegMap_clean(DA_N_GSMap)
         if (.not. ai_share_process) then
            call Router_clean(R_DA2NN)
         end if
         call Rearranger_clean(R_NC2DA)
         if (da_nc_enabled) call Rearranger_clean(R_DA2NC)
         call AttrVect_clean(DA_AV_NN)
         call AttrVect_clean(NC_AV)
         call GlobalSegMap_clean(DA_NN_MAP)
         call GlobalSegMap_clean(NC_MAP)
         call MCTWorld_clean()
      end if

      if ((.not. decouple_enabled) .and. trim(comm_middleware) == 'gt') then
         if (allocated(gt_send_data)) deallocate(gt_send_data)
         if (allocated(gt_recv_data_reverse_2stage)) deallocate(gt_recv_data_reverse_2stage)
         if (allocated(gt_io_send)) deallocate(gt_io_send)
         if (allocated(gt_io_recv)) deallocate(gt_io_recv)
         call gt_io_da2nn%cleanup()
         call gt_grid_io%cleanup()
         call gt_da2nn_naive%cleanup()
         call gt_da2nn_2stage%cleanup()
         call gt_nn2da_naive%cleanup()
         call gt_nn2da_2stage%cleanup()
         call gt_grid%cleanup()
      end if

      if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg')) then
         if (allocated(c_io_send)) deallocate(c_io_send)
         if (c_associated(c_da2nn_io_ptr)) call gtc_trans_destroy(c_da2nn_io_ptr)
         call gtc_trans_destroy(c_da2nn_ptr)
         call gtc_trans_destroy(c_nn2da_ptr)
         if (c_associated(c_grid_io_ptr)) call gtc_grid_destroy(c_grid_io_ptr)
         call gtc_grid_destroy(c_grid_ptr)
      end if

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

   subroutine compare_gtc_vs_mct_4d(gtc_arr, mct_arr, n1, n2, n3, n4, tag)
      use, intrinsic :: ieee_arithmetic
      implicit none
      integer, intent(in) :: n1, n2, n3, n4
      real(4), intent(in) :: gtc_arr(n1, n2, n3, n4)
      real(4), intent(in) :: mct_arr(n1, n2, n3, n4)
      character(len=*), intent(in) :: tag
      integer :: i, j, k, l, gtc_nan_cnt, mct_nan_cnt, diff_cnt
      real(4) :: max_diff, cur_diff
      integer :: first_nan_i(4), first_diff_i(4)
      real(4) :: first_nan_gtc, first_nan_mct, first_diff_gtc, first_diff_mct
      logical :: found_nan, found_diff
      real(4), parameter :: eps = 1.0e-6
      character(len=32) :: s_max_diff, s_nan_mct, s_diff_gtc, s_diff_mct
      integer :: cmp_ierr

      gtc_nan_cnt = 0; mct_nan_cnt = 0; diff_cnt = 0
      max_diff = 0.0; found_nan = .false.; found_diff = .false.
      first_nan_i = 0; first_diff_i = 0

      do l = 1, n4
        do k = 1, n3
          do j = 1, n2
            do i = 1, n1
              if (ieee_is_nan(gtc_arr(i,j,k,l))) then
                gtc_nan_cnt = gtc_nan_cnt + 1
                if (.not. found_nan) then
                  found_nan = .true.
                  first_nan_i = [i, j, k, l]
                  first_nan_gtc = gtc_arr(i,j,k,l)
                  first_nan_mct = mct_arr(i,j,k,l)
                end if
              end if
              if (ieee_is_nan(mct_arr(i,j,k,l))) then
                mct_nan_cnt = mct_nan_cnt + 1
              end if
              if (.not. ieee_is_nan(gtc_arr(i,j,k,l)) .and. .not. ieee_is_nan(mct_arr(i,j,k,l))) then
                cur_diff = abs(gtc_arr(i,j,k,l) - mct_arr(i,j,k,l))
                if (cur_diff > max_diff) max_diff = cur_diff
                if (cur_diff > eps) then
                  diff_cnt = diff_cnt + 1
                  if (.not. found_diff) then
                    found_diff = .true.
                    first_diff_i = [i, j, k, l]
                    first_diff_gtc = gtc_arr(i,j,k,l)
                    first_diff_mct = mct_arr(i,j,k,l)
                  end if
                end if
              end if
            end do
          end do
        end do
      end do

      call log_print_root("GOGOGO compare_gtc_vs_mct_4d 1.0.")
      write(s_max_diff, '(ES12.5)') max_diff
      if (gtc_nan_cnt == 0 .and. mct_nan_cnt == 0 .and. diff_cnt == 0) then
        call log_print_root("GOGOGO [GTC-DBG] FUCK if 1.0")
        call log_notice("[GTC-DBG] "//trim(tag)//": PASS  max_diff="//trim(adjustl(s_max_diff)))
        call log_print_root("[GTC-DBG] "//trim(tag)//": PASS  max_diff="//trim(adjustl(s_max_diff)))
      else
        call log_print_root("GOGOGO [GTC-DBG] FUCK else 1.0")
        call log_notice("[GTC-DBG] "//trim(tag)//": FAIL  GTC_NaN="// &
          to_str(gtc_nan_cnt)//" MCT_NaN="//to_str(mct_nan_cnt)// &
          " diff_cnt="//to_str(diff_cnt)//" max_diff="//trim(adjustl(s_max_diff)))
        if (found_nan) then
          write(s_nan_mct, '(ES12.5)') first_nan_mct
          call log_notice("[GTC-DBG]   first_nan at ("// &
            to_str(first_nan_i(1))//","//to_str(first_nan_i(2))//","// &
            to_str(first_nan_i(3))//","//to_str(first_nan_i(4))//")  MCT_val="// &
            trim(adjustl(s_nan_mct)))
        end if
        if (found_diff) then
          write(s_diff_gtc, '(ES12.5)') first_diff_gtc
          write(s_diff_mct, '(ES12.5)') first_diff_mct
          call log_notice("[GTC-DBG]   first_diff at ("// &
            to_str(first_diff_i(1))//","//to_str(first_diff_i(2))//","// &
            to_str(first_diff_i(3))//","//to_str(first_diff_i(4))//")  GTC="// &
            trim(adjustl(s_diff_gtc))//" MCT="//trim(adjustl(s_diff_mct)))
        end if
        call MPI_Abort(MPI_COMM_WORLD, 1, cmp_ierr)
      end if
      call log_print_root("GOGOGO [GTC-DBG] FUCK END")
   end subroutine compare_gtc_vs_mct_4d

end module da_coupler
