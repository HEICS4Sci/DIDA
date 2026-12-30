#include "../../prec_config.inc"

! FE (FusionEngine) data-plane transport for the DA<->NN exchange.
!
! Used when namelist comm_middleware='fe' and DIDA_FE_ROLE={da,nn} splits the
! legacy single-mpirun world into two engine-launched MPI tasks. The two
! tasks share no MPI communicator, so every exchange goes through the
! FusionEngine tensor store (backend chosen by the engine):
!
!   dida/da2nn/ts<n>   DA  -> NN  per assimilation cycle
!   dida/nn2da/ts<n>   NN  -> DA  per cycle (not on the last cycle)
!   dida/nn2da/init    NN  -> DA  initial members (legacy 9002 exchange)
!
! DIDA_FE_EXCHANGE selects how the two tasks exchange (fe_exchange()):
!   root (default)  rank 0 of each side gathers its field and swaps whole
!                   global tensors through the data plane (path above)
!   a2a             one key per (source, destination) rank pair, every rank is
!                   its own client (legacy DIDA_FE_A2A=1)
!   alltoallv       reuse a2a layouts and packers, then make one collective
!                   per rank through the native FusionEngine data client
!   gtc3            GTC's default 3stage grouping over the same put/get: the
!                   GTC library (LIB/GTC/src/trans_fe*.cpp) rebuilds the native
!                   chains from a published grid table and every rank forwards
!                   its own hops; this module only parses the switch
! Unset, DIDA_FE_EXCHANGE keeps the legacy choice (DIDA_FE_A2A=1 -> a2a).
!
! Layout: each tensor is the full global field (svr_ensemble, dnn,
! num_lat, num_lon) in Fortran order. Rank 0 of each side owns the client
! (the runner injects FUSIONENGINE_DATA_* into the launcher environment,
! which reaches the local first rank) and gathers/scatters its side's
! decomposition:
!   DA ranks: (m, z, lat_tile, lon_tile) tiles covering the global grid
!   NN ranks: (lon, lat, z, member) shards, each rank owning full-grid
!             members [mem_st, mem_ed]
! All packing is explicit position mapping, mirroring the identity map the
! MCT/GTC routers implement, so the delivered field is bit-identical.
!
! The NN side must never exit before the DA main completes (a coupled
! follower returning on its own is a lifecycle protocol failure), so
! fe_park() blocks forever after the work is done; the engine terminates
! the task when the main finishes.
!
! Timing: cumulative per-op counters logged by rank 0 at fe_finish, e.g.
!   [fe] finish role=nn puts=2 gets=2 t_pack=0.412 t_put=0.933 t_get=1.105 t_scatter=0.387

module fe_coupler

   use mpi
   use coupler_config, only: comm_middleware, num_lat, num_lon, svr_ensemble, &
      init_enabled, init_from_nn, decouple_enabled, da_start_time, end_time, da_in_seconds
   use coupler_log, only: log_print_root, log_error_root, log_notice_root, log_notice, log_flush
#ifdef WITH_FE_SDK
   use fusionengine_data, only: data_client, FS_DATA_OK, alltoallv_info, FS_A2AV_RECV, FS_A2AV_SEND, &
      FS_A2AV_GTC3, FS_A2AV_DIRECT, FS_A2AV_AUTO
#endif
   implicit none

   private

   public :: fe_enabled, fe_role, fe_sdk_built, fe_a2a
   public :: fe_exchange, fe_exchange_name, fe_exchange_check, fe_gtc3
   public :: fe_gtc_sequence, fe_gtc_sizes, fe_abort
   public :: FE_EXCH_ROOT, FE_EXCH_A2A, FE_EXCH_GTC3
   public :: fe_da_put, fe_da_get, fe_nn_put, fe_nn_get
   public :: fe_da_put_pairs, fe_da_get_pairs, fe_nn_put_pairs, fe_nn_get_pairs
   public :: fe_finish, fe_park

   ! fe_exchange() values (see the module header). FE_EXCH_INVALID comes with a
   ! message in fe_exchange_text and is turned into an abort by fe_exchange_check.
   integer, parameter :: FE_EXCH_ROOT = 0, FE_EXCH_A2A = 1, FE_EXCH_GTC3 = 2, FE_EXCH_ALLTOALLV = 3, FE_EXCH_INVALID = -1
   integer, save :: fe_exchange_mode = FE_EXCH_INVALID
   character(len=256), save :: fe_exchange_text = ''

#ifdef WITH_FE_SDK
   type(data_client), save :: fe_client
   logical, save :: fe_client_open = .false.
   ! per-pair all-to-all state (DIDA_FE_A2A=1): peer decomposition table
   integer, parameter :: FE_MAX_RANKS = 32
   integer, save :: fe_peer_table(4, FE_MAX_RANKS) = 0
   integer, save :: fe_peer_nproc = 0
   integer, save :: fe_round = 0
   double precision, save :: fe_pair_time = 0.0_8
#endif

   ! MPI type matching the exchange precision (xb_type/yb_type are the same
   ! kind in the current prec_config; a split config fails the type check).
   integer, save :: fe_mpi_type = -1

   ! Cumulative statistics (rank 0 only), seconds via MPI_Wtime.
   integer, save :: fe_nput = 0, fe_nget = 0
   double precision, save :: fe_t_pack = 0, fe_t_put = 0, fe_t_get = 0, fe_t_scatter = 0

   integer, parameter :: FE_TAG_TILES = 7101
   integer, parameter :: FE_TAG_SLABS = 7102

contains

   logical function fe_enabled()
      fe_enabled = (trim(comm_middleware) == 'fe')
   end function fe_enabled

   ! Both paths use the same application-side layout exchange and packing.
   logical function fe_a2a()
      fe_a2a = any(fe_exchange() == [FE_EXCH_A2A, FE_EXCH_ALLTOALLV])
   end function fe_a2a

   ! Exchange mode under comm_middleware='fe', parsed once. FE_EXCH_INVALID
   ! means DIDA_FE_EXCHANGE is not one of root/a2a/alltoallv/gtc3 or contradicts
   ! DIDA_FE_A2A=1; the reason is in fe_exchange_text and every rank aborts on
   ! it in fe_exchange_check before the first data message.
   integer function fe_exchange() result(mode)
      if (fe_exchange_mode /= FE_EXCH_INVALID) then
         mode = fe_exchange_mode
         return
      end if
      call fe_exchange_parse(mode, fe_exchange_text)
      if (len_trim(fe_exchange_text) > 0) mode = FE_EXCH_INVALID
      fe_exchange_mode = mode
   end function fe_exchange

   logical function fe_gtc3()
      fe_gtc3 = (fe_exchange() == FE_EXCH_GTC3)
   end function fe_gtc3

   pure function fe_exchange_name(mode) result(name)
      integer, intent(in) :: mode
      character(len=9) :: name
      select case (mode)
      case (FE_EXCH_ROOT)
         name = 'root'
      case (FE_EXCH_A2A)
         name = 'a2a'
      case (FE_EXCH_ALLTOALLV)
         name = 'alltoallv'
      case (FE_EXCH_GTC3)
         name = 'gtc3'
      case default
         name = 'invalid'
      end select
   end function fe_exchange_name

   ! With DIDA_FE_EXCHANGE unset or blank the legacy selection stands:
   ! DIDA_FE_A2A=1 means a2a, otherwise root. An explicit value must be one of
   ! root, a2a, alltoallv, gtc3 and must not contradict DIDA_FE_A2A=1.
   subroutine fe_exchange_parse(mode, message)
      integer, intent(out) :: mode
      character(len=*), intent(out) :: message
      character(len=256) :: requested, legacy
      integer :: status_requested, status_legacy
      logical :: legacy_a2a
      message = ''
      mode = FE_EXCH_ROOT
      call get_environment_variable('DIDA_FE_A2A', legacy, status=status_legacy)
      legacy_a2a = (status_legacy == 0 .and. trim(adjustl(legacy)) == '1')
      if (legacy_a2a) mode = FE_EXCH_A2A
      call get_environment_variable('DIDA_FE_EXCHANGE', requested, status=status_requested)
      if (status_requested == 1) return                   ! not set
      if (status_requested /= 0) then
         write (message, '(a,i0)') 'DIDA_FE_EXCHANGE cannot be read (status ', status_requested, ')'
         return
      end if
      if (len_trim(adjustl(requested)) == 0) return       ! blank: legacy selection
      select case (trim(adjustl(requested)))
      case ('root')
         mode = FE_EXCH_ROOT
      case ('a2a')
         mode = FE_EXCH_A2A
      case ('alltoallv')
         mode = FE_EXCH_ALLTOALLV
      case ('gtc3')
         mode = FE_EXCH_GTC3
      case default
         message = "DIDA_FE_EXCHANGE='"//trim(adjustl(requested))//"' is not one of root, a2a, alltoallv, gtc3"
         return
      end select
      if (legacy_a2a .and. mode /= FE_EXCH_A2A) then
         if (mode == FE_EXCH_GTC3) then
            message = 'DIDA_FE_EXCHANGE=gtc3 conflicts with DIDA_FE_A2A=1: unset DIDA_FE_A2A'
         else
            message = 'DIDA_FE_EXCHANGE='//trim(fe_exchange_name(mode))//' conflicts with DIDA_FE_A2A=1'
         end if
      end if
   end subroutine fe_exchange_parse

   ! Runs on every rank at configuration time: aborts on an unusable switch
   ! and logs the mode this rank will actually run.
   subroutine fe_exchange_check(comm)
      integer, intent(in) :: comm
      integer :: mode
      mode = fe_exchange()
      if (mode == FE_EXCH_INVALID) call fe_abort(comm, fe_exchange_text)
      call log_notice("[fe] exchange="//trim(fe_exchange_name(mode))//" role="//trim(fe_role())// &
                      " (DIDA_FE_EXCHANGE selects root, a2a, alltoallv or gtc3)")
   end subroutine fe_exchange_check

   ! Number of events the gtc3 transport has to run on every rank of both
   ! tasks: one NN -> DA exchange for the initial members when NN provides
   ! them, then DA -> NN in every cycle and NN -> DA in all but the last one.
   ! The cycle count uses the same calendar arithmetic as dafatm_coupling and
   ! nn_run (the datetime module), so both tasks declare the same sequence.
   subroutine fe_gtc_sequence(n_init, n_cycles)
      use datetime
      integer, intent(out) :: n_init, n_cycles
      type(datetime_type) :: first_time, last_time
      type(timedelta_type) :: span
      integer :: seconds
      n_init = 0
      n_cycles = 0
      if (decouple_enabled) return
      if (init_enabled .and. init_from_nn) n_init = 1
      first_time = create_datetime(year=da_start_time(1), month=da_start_time(2), day=da_start_time(3), hour=da_start_time(4), minute=da_start_time(5))
      last_time = create_datetime(year=end_time(1), month=end_time(2), day=end_time(3), hour=end_time(4), minute=end_time(5))
      span = last_time - first_time
      seconds = span%days*86400 + span%hours*3600 + span%minutes*60 + span%seconds
      if (seconds > 0 .and. da_in_seconds > 0) n_cycles = ceiling(real(seconds, 8)/real(da_in_seconds, 8))
   end subroutine fe_gtc_sequence

   ! The two task sizes the launcher announces (submit_lingsheng.sh writes
   ! them from the namelist). gtc3 numbers its ranks DA i -> i, NN j -> D + j,
   ! so both have to be present; the transport then checks each task's size.
   subroutine fe_gtc_sizes(comm, da_procs, nn_procs)
      integer, intent(in) :: comm
      integer, intent(out) :: da_procs, nn_procs
      character(len=32) :: da_text, nn_text
      integer :: da_status, nn_status, ios
      call get_environment_variable('DIDA_DA_STRIDE', da_text, status=da_status)
      call get_environment_variable('DIDA_AI_TOTAL', nn_text, status=nn_status)
      read (da_text, *, iostat=ios) da_procs
      if (da_status /= 0 .or. ios /= 0 .or. da_procs < 1) then
         call fe_abort(comm, "DIDA_FE_EXCHANGE=gtc3 needs a positive DIDA_DA_STRIDE (DA task ranks) in the environment")
      end if
      read (nn_text, *, iostat=ios) nn_procs
      if (nn_status /= 0 .or. ios /= 0 .or. nn_procs < 1) then
         call fe_abort(comm, "DIDA_FE_EXCHANGE=gtc3 needs a positive DIDA_AI_TOTAL (NN task ranks) in the environment")
      end if
   end subroutine fe_gtc_sizes

   logical function fe_sdk_built()
#ifdef WITH_FE_SDK
      fe_sdk_built = .true.
#else
      fe_sdk_built = .false.
#endif
   end function fe_sdk_built

   ! '' when running the legacy single-world launch; 'da' or 'nn' in the
   ! engine's two-task mode (set by dida_rank_wrapper.sh from the group name).
   function fe_role() result(role)
      character(len=8) :: role
      integer :: status
      role = ''
      call get_environment_variable('DIDA_FE_ROLE', role, status=status)
      if (status /= 0) role = ''
      role = trim(role)
   end function fe_role

   subroutine fe_abort(comm, message)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: message
      integer :: ierr
      call log_error_root("fe_coupler: "//message)
      call MPI_Abort(comm, 97, ierr)
   end subroutine fe_abort

   ! Must run on every rank before the first point-to-point exchange.
   subroutine fe_init_types(comm)
      integer, intent(in) :: comm
      if (fe_mpi_type >= 0) return
      if (xb_size == 4 .and. yb_size == 4) then
         fe_mpi_type = MPI_REAL
      else if (xb_size == 8 .and. yb_size == 8) then
         fe_mpi_type = MPI_REAL8
      else
         call fe_abort(comm, "mixed xb/yb precisions are not supported")
      end if
   end subroutine fe_init_types

   integer function fe_wait_seconds() result(seconds)
      character(len=16) :: buffer
      integer :: status
      seconds = 600
      call get_environment_variable('DIDA_FE_WAIT', buffer, status=status)
      if (status == 0) read (buffer, *, iostat=status) seconds
      if (status /= 0 .or. seconds <= 0) seconds = 600
   end function fe_wait_seconds

#ifdef WITH_FE_SDK

   ! Only rank 0 of a task talks to the store; other ranks exchange with it
   ! over the task communicator.
   subroutine fe_open(comm)
      integer, intent(in) :: comm
      integer :: rank, status, ierr
      if (fe_client_open) return
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      call fe_client%open(status)
      if (status /= FS_DATA_OK) then
         call fe_abort(comm, "data client open failed: "//fe_client%error_message()// &
            " (FUSIONENGINE_DATA_* missing? the engine injects them into the launcher env)")
      end if
      fe_client_open = .true.
   end subroutine fe_open

   subroutine fe_put_root(comm, buffer, dims, key)
      integer, intent(in) :: comm
      xb_type, intent(in) :: buffer(:)
      integer(kind=8), intent(in) :: dims(4)
      character(len=*), intent(in) :: key
      integer :: rank, ierr, status
      double precision :: t0
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      call fe_open(comm)
      t0 = MPI_Wtime()
      call fe_client%put_tensor(trim(key), buffer, dims, status)
      fe_t_put = fe_t_put + (MPI_Wtime() - t0)
      if (status /= FS_DATA_OK) then
         call fe_abort(comm, "put_tensor('"//trim(key)//"') failed: "//fe_client%error_message())
      end if
      fe_nput = fe_nput + 1
   end subroutine fe_put_root

   subroutine fe_get_root(comm, buffer, dims, key)
      integer, intent(in) :: comm
      xb_type, intent(out) :: buffer(:)
      integer(kind=8), intent(in) :: dims(4)
      character(len=*), intent(in) :: key
      integer :: rank, ierr, status
      double precision :: t0
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      call fe_open(comm)
      t0 = MPI_Wtime()
      call fe_client%get_tensor(trim(key), buffer, dims, status, wait=.true., consume=.true., &
                                timeout=real(fe_wait_seconds(), 8))
      fe_t_get = fe_t_get + (MPI_Wtime() - t0)
      if (status /= FS_DATA_OK) then
         call fe_abort(comm, "get_tensor('"//trim(key)//"') failed: "//fe_client%error_message())
      end if
      fe_nget = fe_nget + 1
   end subroutine fe_get_root

   ! ---- DA side: tiles -> global -> put ------------------------------------

   subroutine fe_da_put(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key

      integer :: rank, nprocs, ierr, p
      integer, allocatable :: bounds(:, :)
      integer :: tile_count
      integer(kind=8) :: dims(4), total
      double precision :: t0
      xb_type, allocatable :: global_buffer(:), tile_buffer(:)

      call fe_init_types(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (bounds(4, nprocs))
      bounds = 0
      bounds(1, rank + 1) = yst
      bounds(2, rank + 1) = yed
      bounds(3, rank + 1) = xst
      bounds(4, rank + 1) = xed
      call MPI_Allreduce(MPI_IN_PLACE, bounds, 4*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)

      total = int(nmem, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      dims = [int(nmem, 8), int(dnn, 8), int(num_lat, 8), int(num_lon, 8)]
      if (rank == 0) allocate (global_buffer(total))

      t0 = MPI_Wtime()
      if (rank /= 0) then
         call MPI_Send(tile, size(tile), fe_mpi_type, 0, FE_TAG_TILES, comm, ierr)
      else
         do p = 0, nprocs - 1
            if (p == 0) then
               call fe_pack_tile(tile, bounds(:, 1), nmem, dnn, global_buffer)
               cycle
            end if
            tile_count = nmem*dnn*(bounds(2, p + 1) - bounds(1, p + 1) + 1)* &
                                (bounds(4, p + 1) - bounds(3, p + 1) + 1)
            allocate (tile_buffer(tile_count))
            call MPI_Recv(tile_buffer, tile_count, fe_mpi_type, p, FE_TAG_TILES, comm, &
                          MPI_STATUS_IGNORE, ierr)
            call fe_pack_tile(tile_buffer, bounds(:, p + 1), nmem, dnn, global_buffer)
            deallocate (tile_buffer)
         end do
      end if
      fe_t_pack = fe_t_pack + (MPI_Wtime() - t0)

      call fe_put_root(comm, global_buffer, dims, key)
      if (rank == 0) deallocate (global_buffer)
      deallocate (bounds)
   end subroutine fe_da_put

   ! Tile elements arrive in (m, z, iy, ix) order; place at global lat/lon.
   ! Linear offset follows Fortran order for shape (nmem, dnn, num_lat, num_lon).
   subroutine fe_pack_tile(tile, tile_bounds, nmem, dnn, global_buffer)
      xb_type, intent(in) :: tile(*)
      integer, intent(in) :: tile_bounds(4), nmem, dnn
      xb_type, intent(out) :: global_buffer(*)
      integer :: m, iz, iy, ix, gy, gx, tile_pos
      integer(kind=8) :: mspan, zspan, global_pos
      ! True F-order strides of the global (nmem, dnn, num_lat, num_lon) tensor:
      ! member slowest, longitude fastest. The previous formula inverted the
      ! strides (member fastest), which transposed the field on every exchange.
      mspan = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      zspan = int(num_lat, 8)*int(num_lon, 8)
      tile_pos = 0
      do ix = 1, tile_bounds(4) - tile_bounds(3) + 1
         gx = tile_bounds(3) + ix - 1
         do iy = 1, tile_bounds(2) - tile_bounds(1) + 1
            gy = tile_bounds(1) + iy - 1
            do iz = 1, dnn
               do m = 1, nmem
                  tile_pos = tile_pos + 1
                  global_pos = int(m - 1, 8)*mspan + int(iz - 1, 8)*zspan &
                              + int(gy - 1, 8)*int(num_lon, 8) + int(gx - 1, 8) + 1
                  global_buffer(global_pos) = tile(tile_pos)
               end do
            end do
         end do
      end do
   end subroutine fe_pack_tile

   ! ---- DA side: get -> scatter tiles --------------------------------------

   subroutine fe_da_get(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key

      integer :: rank, nprocs, ierr, p
      integer, allocatable :: bounds(:, :)
      integer :: tile_count
      integer(kind=8) :: dims(4), total
      double precision :: t1
      xb_type, allocatable :: global_buffer(:), tile_buffer(:)

      call fe_init_types(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (bounds(4, nprocs))
      bounds = 0
      bounds(1, rank + 1) = yst
      bounds(2, rank + 1) = yed
      bounds(3, rank + 1) = xst
      bounds(4, rank + 1) = xed
      call MPI_Allreduce(MPI_IN_PLACE, bounds, 4*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)

      total = int(nmem, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      dims = [int(nmem, 8), int(dnn, 8), int(num_lat, 8), int(num_lon, 8)]
      if (rank == 0) allocate (global_buffer(total))

      call fe_get_root(comm, global_buffer, dims, key)
      if (rank == 0) then
         ! [debug-chk] reveal the retrieved buffer layout: member-block boundary
         block
            integer(kind=8) :: nb
            nb = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
            print '(a,3es12.4,a,es22.14)', 'CHK fe_get_blk m2e1-3=', &
               real(global_buffer(nb + 1), 8), real(global_buffer(nb + 2), 8), &
               real(global_buffer(nb + 3), 8), ' sum=', sum(real(global_buffer, 8))
         end block
      end if

      t1 = MPI_Wtime()
      if (rank /= 0) then
         call MPI_Recv(tile, size(tile), fe_mpi_type, 0, FE_TAG_TILES, comm, MPI_STATUS_IGNORE, ierr)
      else
         do p = 1, nprocs - 1
            tile_count = nmem*dnn*(bounds(2, p + 1) - bounds(1, p + 1) + 1)* &
                                (bounds(4, p + 1) - bounds(3, p + 1) + 1)
            allocate (tile_buffer(tile_count))
            call fe_unpack_tile(tile_buffer, bounds(:, p + 1), nmem, dnn, global_buffer)
            call MPI_Send(tile_buffer, tile_count, fe_mpi_type, p, FE_TAG_TILES, comm, ierr)
            deallocate (tile_buffer)
         end do
         call fe_unpack_tile(tile, bounds(:, 1), nmem, dnn, global_buffer)
      end if
      fe_t_scatter = fe_t_scatter + (MPI_Wtime() - t1)
      if (rank == 0) deallocate (global_buffer)
      deallocate (bounds)
   end subroutine fe_da_get

   subroutine fe_unpack_tile(tile, tile_bounds, nmem, dnn, global_buffer)
      xb_type, intent(out) :: tile(*)
      integer, intent(in) :: tile_bounds(4), nmem, dnn
      xb_type, intent(in) :: global_buffer(*)
      integer :: m, iz, iy, ix, gy, gx, tile_pos
      integer(kind=8) :: mspan, zspan, global_pos
      ! True F-order strides of the global (nmem, dnn, num_lat, num_lon) tensor:
      ! member slowest, longitude fastest (fixes the transposed mapping).
      mspan = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      zspan = int(num_lat, 8)*int(num_lon, 8)
      tile_pos = 0
      do ix = 1, tile_bounds(4) - tile_bounds(3) + 1
         gx = tile_bounds(3) + ix - 1
         do iy = 1, tile_bounds(2) - tile_bounds(1) + 1
            gy = tile_bounds(1) + iy - 1
            do iz = 1, dnn
               do m = 1, nmem
                  tile_pos = tile_pos + 1
                  global_pos = int(m - 1, 8)*mspan + int(iz - 1, 8)*zspan &
                              + int(gy - 1, 8)*int(num_lon, 8) + int(gx - 1, 8) + 1
                  tile(tile_pos) = global_buffer(global_pos)
               end do
            end do
         end do
      end do
   end subroutine fe_unpack_tile

   ! ---- NN side: member shards <-> global ----------------------------------
   ! shard(ix, iy, iz, im) == global(mem_st+im-1, iz, iy, ix)

   subroutine fe_nn_put(comm, shard, mem_st, nmem, dnn, key)
      integer, intent(in) :: comm, mem_st, nmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, nmem)
      character(len=*), intent(in) :: key

      integer :: rank, nprocs, ierr, p
      integer, allocatable :: shards(:, :)
      integer :: slab_count
      integer(kind=8) :: dims(4), total
      double precision :: t0
      yb_type, allocatable :: global_buffer(:), slab_buffer(:)

      call fe_init_types(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (shards(2, nprocs))
      shards = 0
      shards(1, rank + 1) = mem_st
      shards(2, rank + 1) = mem_st + nmem - 1
      call MPI_Allreduce(MPI_IN_PLACE, shards, 2*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)

      slab_count = nmem*dnn*num_lat*num_lon
      total = int(svr_ensemble, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      dims = [int(svr_ensemble, 8), int(dnn, 8), int(num_lat, 8), int(num_lon, 8)]
      if (rank == 0) allocate (global_buffer(total))

      t0 = MPI_Wtime()
      if (rank /= 0) then
         allocate (slab_buffer(slab_count))
         call fe_pack_slab(shard, nmem, dnn, slab_buffer)
         call MPI_Send(slab_buffer, slab_count, fe_mpi_type, 0, FE_TAG_SLABS, comm, ierr)
         deallocate (slab_buffer)
      else
         do p = 0, nprocs - 1
            if (p == 0) then
               call fe_pack_slab(shard, nmem, dnn, global_buffer, mem_offset=mem_st)
               cycle
            end if
            allocate (slab_buffer((shards(2, p + 1) - shards(1, p + 1) + 1)*dnn*num_lat*num_lon))
            call MPI_Recv(slab_buffer, size(slab_buffer), fe_mpi_type, p, FE_TAG_SLABS, comm, &
                          MPI_STATUS_IGNORE, ierr)
            call fe_place_slab(slab_buffer, shards(1, p + 1), dnn, global_buffer)
            deallocate (slab_buffer)
         end do
      end if
      fe_t_pack = fe_t_pack + (MPI_Wtime() - t0)

      if (rank == 0) then
         ! [debug-chk] reveal the assembled buffer layout: member-block boundary
         block
            integer(kind=8) :: nb
            nb = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
            print '(a,3es12.4,a,es22.14)', 'CHK fe_put_blk m2e1-3=', &
               real(global_buffer(nb + 1), 8), real(global_buffer(nb + 2), 8), &
               real(global_buffer(nb + 3), 8), ' sum=', sum(real(global_buffer, 8))
         end block
      end if
      call fe_put_root(comm, global_buffer, dims, key)
      if (rank == 0) deallocate (global_buffer)
      deallocate (shards)
   end subroutine fe_nn_put

   ! Pack one rank's shard as (m, z, y, x). With mem_offset the slab lands
   ! directly inside the global buffer (rank 0's shard); otherwise it goes
   ! into a standalone slab to ship to rank 0.
   subroutine fe_pack_slab(shard, nmem, dnn, slab_buffer, mem_offset)
      integer, intent(in) :: nmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, nmem)
      integer, intent(in), optional :: mem_offset
      yb_type, intent(out) :: slab_buffer(*)
      integer :: im, iz, iy, ix, slab_pos
      integer(kind=8) :: base, plane, global_pos
      plane = int(nmem, 8)*int(dnn, 8)
      base = 0
      if (present(mem_offset)) base = int(mem_offset - 1, 8)*plane
      slab_pos = 0
      do im = 1, nmem
         do iz = 1, dnn
            do iy = 1, num_lat
               do ix = 1, num_lon
                  slab_pos = slab_pos + 1
                  if (present(mem_offset)) then
                     global_pos = base + slab_pos
                     slab_buffer(global_pos) = shard(ix, iy, iz, im)
                  else
                     slab_buffer(slab_pos) = shard(ix, iy, iz, im)
                  end if
               end do
            end do
         end do
      end do
   end subroutine fe_pack_slab

   ! A member slab packed as (m, z, y, x) is contiguous in the global
   ! (svr_ensemble, dnn, num_lat, num_lon) order starting at member mem_st.
   subroutine fe_place_slab(slab_buffer, mem_st, dnn, global_buffer)
      integer, intent(in) :: mem_st, dnn
      yb_type, intent(in) :: slab_buffer(*)
      yb_type, intent(out) :: global_buffer(*)
      integer(kind=8) :: base, count, i
      base = int(mem_st - 1, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8) + 1
      count = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      do i = 1, count
         global_buffer(base + i - 1) = slab_buffer(i)
      end do
   end subroutine fe_place_slab

   subroutine fe_nn_get(comm, shard, mem_st, nmem, dnn, key)
      integer, intent(in) :: comm, mem_st, nmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, nmem)
      character(len=*), intent(in) :: key

      integer :: rank, nprocs, ierr, p
      integer, allocatable :: shards(:, :)
      integer :: slab_count
      integer(kind=8) :: dims(4), total
      double precision :: t1
      yb_type, allocatable :: global_buffer(:), slab_buffer(:)

      call fe_init_types(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (shards(2, nprocs))
      shards = 0
      shards(1, rank + 1) = mem_st
      shards(2, rank + 1) = mem_st + nmem - 1
      call MPI_Allreduce(MPI_IN_PLACE, shards, 2*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)

      slab_count = nmem*dnn*num_lat*num_lon
      total = int(svr_ensemble, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      dims = [int(svr_ensemble, 8), int(dnn, 8), int(num_lat, 8), int(num_lon, 8)]
      if (rank == 0) allocate (global_buffer(total))

      call fe_get_root(comm, global_buffer, dims, key)

      t1 = MPI_Wtime()
      if (rank /= 0) then
         allocate (slab_buffer(slab_count))
         call MPI_Recv(slab_buffer, slab_count, fe_mpi_type, 0, FE_TAG_SLABS, comm, &
                       MPI_STATUS_IGNORE, ierr)
         call fe_unpack_slab(slab_buffer, nmem, dnn, shard)
         deallocate (slab_buffer)
      else
         do p = 1, nprocs - 1
            allocate (slab_buffer((shards(2, p + 1) - shards(1, p + 1) + 1)*dnn*num_lat*num_lon))
            call fe_extract_slab(global_buffer, shards(1, p + 1), dnn, slab_buffer)
            call MPI_Send(slab_buffer, size(slab_buffer), fe_mpi_type, p, FE_TAG_SLABS, comm, ierr)
            deallocate (slab_buffer)
         end do
         allocate (slab_buffer(slab_count))
         call fe_extract_slab(global_buffer, shards(1, 1), dnn, slab_buffer)
         call fe_unpack_slab(slab_buffer, shards(2, 1) - shards(1, 1) + 1, dnn, shard)
         deallocate (slab_buffer)
      end if
      fe_t_scatter = fe_t_scatter + (MPI_Wtime() - t1)
      if (rank == 0) deallocate (global_buffer)
      deallocate (shards)
   end subroutine fe_nn_get

   subroutine fe_extract_slab(global_buffer, mem_st, dnn, slab_buffer)
      integer, intent(in) :: mem_st, dnn
      yb_type, intent(in) :: global_buffer(*)
      yb_type, intent(out) :: slab_buffer(*)
      integer(kind=8) :: base, count, i
      base = int(mem_st - 1, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8) + 1
      count = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      do i = 1, count
         slab_buffer(i) = global_buffer(base + i - 1)
      end do
   end subroutine fe_extract_slab

   subroutine fe_unpack_slab(slab_buffer, nmem, dnn, shard)
      integer, intent(in) :: nmem, dnn
      yb_type, intent(in) :: slab_buffer(*)
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, nmem)
      integer :: im, iz, iy, ix, slab_pos
      slab_pos = 0
      do im = 1, nmem
         do iz = 1, dnn
            do iy = 1, num_lat
               do ix = 1, num_lon
                  slab_pos = slab_pos + 1
                  shard(ix, iy, iz, im) = slab_buffer(slab_pos)
               end do
            end do
         end do
      end do
   end subroutine fe_unpack_slab

   ! ---- per-pair parallel all-to-all (DIDA_FE_A2A=1) -------------------------
   ! Every source rank exchanges only the intersection slice with every peer
   ! rank under its own key:  <key_prefix>/s<src>/d<dst>
   !   dims (peer_members, dnn, tile_lat, tile_lon), F order (member fastest)
   ! Single producer + single consumer per key, so get(wait, consume) is an
   ! atomic handover and frees pool capacity per op; cross-node bytes equal
   ! the field size (each pair slice crosses the wire exactly once, no
   ! fan-out amplification). Decomposition tables are exchanged once through
   ! two tiny layout keys (many readers, consume=.false.).

   subroutine fe_open_all(comm)
      ! Every rank opens its own data client (FUSIONENGINE_DATA_* reach every
      ! rank through the runner-injected environment).
      integer, intent(in) :: comm
      integer :: rank, status, failures, ierr
      call MPI_Comm_rank(comm, rank, ierr)
      fe_round = fe_round + 1
      fe_pair_time = 0.0_8
      if (fe_client_open) return
      status = -1
      call fe_client%open(status)
      failures = 0
      if (status /= FS_DATA_OK) failures = 1
      call MPI_Allreduce(MPI_IN_PLACE, failures, 1, MPI_INTEGER, MPI_SUM, comm, ierr)
      if (failures /= 0) then
         call fe_abort(comm, "per-rank data client open failed (DIDA_FE_A2A=1)")
      end if
      fe_client_open = .true.
   end subroutine fe_open_all

   subroutine fe_publish_layout(comm, key, layout)
      ! rank 0 publishes [nproc, entries...] padded to a fixed f64 tensor
      integer, intent(in) :: comm
      character(len=*), intent(in) :: key
      integer, intent(in) :: layout(:)
      integer :: rank, status, ierr
      real(kind=8) :: table(4*FE_MAX_RANKS + 1)
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      if (size(layout) > 4*FE_MAX_RANKS + 1) then
         call fe_abort(comm, "layout table exceeds FE_MAX_RANKS")
      end if
      call fe_open(comm)
      table = 0.0_8
      table(1:size(layout)) = real(layout, 8)
      call fe_client%put_tensor(trim(key), table, [int(size(table), 8)], status)
      if (status /= FS_DATA_OK) then
         call fe_abort(comm, "layout put ('"//trim(key)//"') failed: "//fe_client%error_message())
      end if
   end subroutine fe_publish_layout

   subroutine fe_load_layout(comm, key, stride)
      ! every rank reads the peer decomposition table (idempotent per process)
      integer, intent(in) :: comm, stride
      character(len=*), intent(in) :: key
      real(kind=8) :: table(4*FE_MAX_RANKS + 1)
      integer :: status, r, ierr
      if (fe_peer_nproc > 0) return
      call fe_client%get_tensor(trim(key), table, [int(size(table), 8)], status, &
                                wait=.true., consume=.false., timeout=real(fe_wait_seconds(), 8))
      if (status /= FS_DATA_OK) then
         call fe_abort(comm, "layout get ('"//trim(key)//"') failed: "//fe_client%error_message())
      end if
      fe_peer_nproc = int(table(1))
      if (fe_peer_nproc < 1 .or. fe_peer_nproc > FE_MAX_RANKS) then
         call fe_abort(comm, "peer layout reports an invalid rank count")
      end if
      do r = 1, fe_peer_nproc
         fe_peer_table(1:stride, r) = int(table(2 + (r - 1)*stride:1 + r*stride))
      end do
   end subroutine fe_load_layout

   subroutine fe_pack_pair_tile(tile, nmem, dnn, yst, yed, xst, xed, mem_st, mem_ed, buf)
      ! tile(m, z, iy, ix) member range -> buf, F order (pm, dnn, yl, xl)
      integer, intent(in) :: nmem, dnn, yst, yed, xst, xed, mem_st, mem_ed
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      xb_type, intent(out) :: buf(*)
      integer :: im, iz, iy, ix, pos
      pos = 0
      do ix = 1, xed - xst + 1
         do iy = 1, yed - yst + 1
            do iz = 1, dnn
               do im = mem_st, mem_ed
                  pos = pos + 1
                  buf(pos) = tile(im, iz, iy, ix)
               end do
            end do
         end do
      end do
   end subroutine fe_pack_pair_tile

   subroutine fe_unpack_pair_tile(buf, tile, nmem, dnn, yl, xl, mem_st, mem_ed)
      integer, intent(in) :: nmem, dnn, yl, xl, mem_st, mem_ed
      xb_type, intent(in) :: buf(*)
      xb_type, intent(inout) :: tile(nmem, dnn, yl, xl)
      integer :: im, iz, iy, ix, pos
      pos = 0
      do ix = 1, xl
         do iy = 1, yl
            do iz = 1, dnn
               do im = mem_st, mem_ed
                  pos = pos + 1
                  tile(im, iz, iy, ix) = buf(pos)
               end do
            end do
         end do
      end do
   end subroutine fe_unpack_pair_tile

   subroutine fe_pack_pair_shard(shard, dnn, lmem, xst, xed, yst, yed, buf)
      ! shard(x, y, z, m) full-grid sub-tile -> buf, F order (lmem, dnn, yl, xl)
      integer, intent(in) :: dnn, lmem, xst, xed, yst, yed
      xb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      xb_type, intent(out) :: buf(*)
      integer :: im, iz, iy, ix, pos
      pos = 0
      do ix = xst, xed
         do iy = yst, yed
            do iz = 1, dnn
               do im = 1, lmem
                  pos = pos + 1
                  buf(pos) = shard(ix, iy, iz, im)
               end do
            end do
         end do
      end do
   end subroutine fe_pack_pair_shard

   subroutine fe_unpack_pair_shard(buf, shard, dnn, lmem, xst, xed, yst, yed)
      integer, intent(in) :: dnn, lmem, xst, xed, yst, yed
      xb_type, intent(in) :: buf(*)
      xb_type, intent(inout) :: shard(num_lon, num_lat, dnn, lmem)
      integer :: im, iz, iy, ix, pos
      pos = 0
      do ix = xst, xed
         do iy = yst, yed
            do iz = 1, dnn
               do im = 1, lmem
                  pos = pos + 1
                  shard(ix, iy, iz, im) = buf(pos)
               end do
            end do
         end do
      end do
   end subroutine fe_unpack_pair_shard

   ! Optional, identical per-peer audit for native collectives and pair keys.
   subroutine fe_trace_slice(comm, sending, peer, values)
      use iso_c_binding, only: c_int, c_size_t, c_ptr, c_loc
      integer, intent(in) :: comm, peer
      logical, intent(in) :: sending
      xb_type, intent(in), contiguous, target :: values(:)
#ifdef DIDA_FE_AUDIT
      integer :: rank, ierr
      interface
         subroutine trace(seq, rank, tx, peer, data, bytes) bind(C, name='dida_trace_slice')
            import c_int, c_ptr, c_size_t
            integer(c_int), value :: seq, rank, tx, peer
            type(c_ptr), value :: data
            integer(c_size_t), value :: bytes
         end subroutine
      end interface
      call MPI_Comm_rank(comm, rank, ierr)
      call trace(fe_round, rank, merge(1, 0, sending), peer, c_loc(values), size(values, kind=c_size_t)*xb_size)
#endif
   end subroutine fe_trace_slice

   subroutine fe_trace_pairs(sending)
      logical, intent(in) :: sending
      print '(a,3(1x,i0),1x,f15.8)', '[fe-pairs]', fe_round, merge(1,0,sending), fe_peer_nproc, fe_pair_time
   end subroutine fe_trace_pairs

   ! One persistent client per rank. Counts and prefix displacements are
   ! expressed in elements. The SDK derives the group from the FE runner.
   subroutine fe_batch(comm, sending, counts, buf)
      integer, intent(in) :: comm
      logical, intent(in) :: sending
      integer(kind=8), intent(in), contiguous :: counts(:)
      xb_type, contiguous, intent(inout) :: buf(:)
      type(alltoallv_info) :: info
      integer :: status, algorithm, p
      integer(kind=8) :: pos
      character(len=24) :: strategy
      double precision :: t0, elapsed
      call get_environment_variable('DIDA_FE_ALGORITHM', strategy)
      select case (trim(strategy))
      case ('gtc3')
         algorithm = FS_A2AV_GTC3
      case ('direct')
         algorithm = FS_A2AV_DIRECT
      case ('auto', '')
         algorithm = FS_A2AV_AUTO
      case default
         call fe_abort(comm, "DIDA_FE_ALGORITHM must be auto, direct or gtc3")
         return
      end select
      t0 = MPI_Wtime()
      call fe_client%alltoallv(merge(FS_A2AV_SEND, FS_A2AV_RECV, sending), buf, counts, status, &
                               algorithm=algorithm, timeout=real(fe_wait_seconds(),8), info=info)
      elapsed = MPI_Wtime() - t0
      if (status /= FS_DATA_OK) call fe_abort(comm, "native alltoallv: "//fe_client%error_message())
      print '(a,7(1x,i0),1x,f15.8)', '[fe-native]', info%sequence, merge(1,0,sending), info%generation, &
         info%stages, info%reused, info%sent_frames, info%received_frames, elapsed
      pos = 1
      do p = 1, size(counts)
         if (counts(p)>0) call fe_trace_slice(comm, sending, p-1, buf(pos:pos+counts(p)-1))
         pos = pos + counts(p)
      end do
      if (sending) then
         fe_t_put = fe_t_put + elapsed
         fe_nput = fe_nput + 1
      else
         fe_t_get = fe_t_get + elapsed
         fe_nget = fe_nget + 1
      end if
   end subroutine fe_batch

   subroutine fe_batch_tile(comm, yst, yed, xst, xed, nmem, dnn, src, dst)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, optional, intent(in) :: src(nmem, dnn, yed-yst+1, xed-xst+1)
      xb_type, optional, intent(out) :: dst(nmem, dnn, yed-yst+1, xed-xst+1)
      xb_type, allocatable :: buf(:)
      integer(kind=8) :: counts(fe_peer_nproc), pos
      integer :: p, lo, hi
      do p = 1, fe_peer_nproc
         lo = fe_peer_table(1, p)
         hi = fe_peer_table(2, p)
         counts(p) = int(max(0, hi-lo+1), 8) * dnn * (yed-yst+1) * (xed-xst+1)
      end do
      allocate (buf(sum(counts)))
      if (present(dst)) call fe_batch(comm, .false., counts, buf)
      pos = 1
      do p = 1, fe_peer_nproc
         if (counts(p) == 0) cycle
         lo = fe_peer_table(1, p)
         hi = fe_peer_table(2, p)
         if (present(src)) call fe_pack_pair_tile(src, nmem, dnn, yst, yed, xst, xed, lo, hi, buf(pos:))
         if (present(dst)) call fe_unpack_pair_tile(buf(pos:), dst, nmem, dnn, yed-yst+1, xed-xst+1, lo, hi)
         pos = pos + counts(p)
      end do
      if (present(src)) call fe_batch(comm, .true., counts, buf)
   end subroutine fe_batch_tile

   subroutine fe_batch_shard(comm, lmem, dnn, src, dst)
      integer, intent(in) :: comm, lmem, dnn
      yb_type, optional, intent(in) :: src(num_lon, num_lat, dnn, lmem)
      yb_type, optional, intent(out) :: dst(num_lon, num_lat, dnn, lmem)
      yb_type, allocatable :: buf(:)
      integer(kind=8) :: counts(fe_peer_nproc), pos
      integer :: p, y1, y2, x1, x2
      do p = 1, fe_peer_nproc
         y1 = fe_peer_table(1, p)
         y2 = fe_peer_table(2, p)
         x1 = fe_peer_table(3, p)
         x2 = fe_peer_table(4, p)
         counts(p) = int(lmem, 8) * dnn * max(0, y2-y1+1) * max(0, x2-x1+1)
      end do
      allocate (buf(sum(counts)))
      if (present(dst)) call fe_batch(comm, .false., counts, buf)
      pos = 1
      do p = 1, fe_peer_nproc
         if (counts(p) == 0) cycle
         y1 = fe_peer_table(1, p)
         y2 = fe_peer_table(2, p)
         x1 = fe_peer_table(3, p)
         x2 = fe_peer_table(4, p)
         if (present(src)) call fe_pack_pair_shard(src, dnn, lmem, x1, x2, y1, y2, buf(pos:))
         if (present(dst)) call fe_unpack_pair_shard(buf(pos:), dst, dnn, lmem, x1, x2, y1, y2)
         pos = pos + counts(p)
      end do
      if (present(src)) call fe_batch(comm, .true., counts, buf)
   end subroutine fe_batch_shard

   subroutine fe_da_put_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, pm, status, i, ierr
      integer, allocatable :: bounds(:, :)
      integer :: layout(1 + 4*FE_MAX_RANKS)
      integer(kind=8) :: dims(4)
      double precision :: t0
      xb_type, allocatable :: buf(:)

      call fe_init_types(comm)
      call fe_open_all(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (bounds(4, nprocs))
      bounds = 0
      bounds(1, rank + 1) = yst
      bounds(2, rank + 1) = yed
      bounds(3, rank + 1) = xst
      bounds(4, rank + 1) = xed
      call MPI_Allreduce(MPI_IN_PLACE, bounds, 4*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)
      if (rank == 0) then
         layout = 0
         layout(1) = nprocs
         do i = 1, nprocs
            layout(1 + 4*(i - 1) + 1:1 + 4*(i - 1) + 4) = bounds(:, i)
         end do
      end if
      call fe_publish_layout(comm, 'dida/layout/da', layout)
      call fe_load_layout(comm, 'dida/layout/nn', 2)
      if (fe_exchange() == FE_EXCH_ALLTOALLV) then
         call fe_batch_tile(comm, yst, yed, xst, xed, nmem, dnn, src=tile)
         return
      end if

      do p = 1, fe_peer_nproc
         pm = fe_peer_table(2, p) - fe_peer_table(1, p) + 1
         if (pm <= 0) cycle
         allocate (buf(pm*dnn*(yed - yst + 1)*(xed - xst + 1)))
         call fe_pack_pair_tile(tile, nmem, dnn, yst, yed, xst, xed, &
                                fe_peer_table(1, p), fe_peer_table(2, p), buf)
         dims = [int(pm, 8), int(dnn, 8), int(yed - yst + 1, 8), int(xed - xst + 1, 8)]
         t0 = MPI_Wtime()
         call fe_client%put_tensor(trim(key_prefix)//'/s'//fe_i2s(rank)//'/d'//fe_i2s(p - 1), &
                                   buf, dims, status)
         t0 = MPI_Wtime() - t0
         fe_t_put = fe_t_put + t0
         fe_pair_time = fe_pair_time + t0
         fe_nput = fe_nput + 1
         if (status /= FS_DATA_OK) then
            call fe_abort(comm, "pair put ('"//trim(key_prefix)//"') failed: "//fe_client%error_message())
         end if
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[fe] chk pair-put s0/d0 pm=', pm, ' sum=', sum(real(buf, 8))
         end if
         call fe_trace_slice(comm, .true., p-1, buf)
         deallocate (buf)
      end do
      call fe_trace_pairs(.true.)
      deallocate (bounds)
   end subroutine fe_da_put_pairs

   subroutine fe_da_get_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, pm, status, i, ierr
      integer, allocatable :: bounds(:, :)
      integer :: layout(1 + 4*FE_MAX_RANKS)
      integer(kind=8) :: dims(4)
      double precision :: t_start, t_budget, remaining, t0
      xb_type, allocatable :: buf(:)

      call fe_init_types(comm)
      call fe_open_all(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (bounds(4, nprocs))
      bounds = 0
      bounds(1, rank + 1) = yst
      bounds(2, rank + 1) = yed
      bounds(3, rank + 1) = xst
      bounds(4, rank + 1) = xed
      call MPI_Allreduce(MPI_IN_PLACE, bounds, 4*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)
      if (rank == 0) then
         layout = 0
         layout(1) = nprocs
         do i = 1, nprocs
            layout(1 + 4*(i - 1) + 1:1 + 4*(i - 1) + 4) = bounds(:, i)
         end do
      end if
      call fe_publish_layout(comm, 'dida/layout/da', layout)
      call fe_load_layout(comm, 'dida/layout/nn', 2)
      if (fe_exchange() == FE_EXCH_ALLTOALLV) then
         call fe_batch_tile(comm, yst, yed, xst, xed, nmem, dnn, dst=tile)
         return
      end if

      t_budget = real(fe_wait_seconds(), 8)
      t_start = MPI_Wtime()
      do p = 1, fe_peer_nproc
         pm = fe_peer_table(2, p) - fe_peer_table(1, p) + 1
         if (pm <= 0) cycle
         allocate (buf(pm*dnn*(yed - yst + 1)*(xed - xst + 1)))
         dims = [int(pm, 8), int(dnn, 8), int(yed - yst + 1, 8), int(xed - xst + 1, 8)]
         remaining = max(0.0_8, t_budget - (MPI_Wtime() - t_start))
         t0 = MPI_Wtime()
         call fe_client%get_tensor(trim(key_prefix)//'/s'//fe_i2s(p - 1)//'/d'//fe_i2s(rank), &
                                   buf, dims, status, wait=.true., consume=.true., timeout=remaining)
         t0 = MPI_Wtime() - t0
         fe_t_get = fe_t_get + t0
         fe_pair_time = fe_pair_time + t0
         fe_nget = fe_nget + 1
         if (status /= FS_DATA_OK) then
            call fe_abort(comm, "pair get ('"//trim(key_prefix)//"') failed: "//fe_client%error_message())
         end if
         call fe_unpack_pair_tile(buf, tile, nmem, dnn, yed - yst + 1, xed - xst + 1, &
                                  fe_peer_table(1, p), fe_peer_table(2, p))
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[fe] chk pair-get s0/d0 pm=', pm, ' sum=', sum(real(buf, 8))
         end if
         call fe_trace_slice(comm, .false., p-1, buf)
         deallocate (buf)
      end do
      call fe_trace_pairs(.false.)
      deallocate (bounds)
   end subroutine fe_da_get_pairs

   subroutine fe_nn_put_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, yl, xl, status, i, ierr
      integer, allocatable :: shards(:, :)
      integer :: layout(1 + 2*FE_MAX_RANKS)
      integer(kind=8) :: dims(4)
      double precision :: t0
      yb_type, allocatable :: buf(:)

      call fe_init_types(comm)
      call fe_open_all(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (shards(2, nprocs))
      shards = 0
      shards(1, rank + 1) = mem_st
      shards(2, rank + 1) = mem_st + lmem - 1
      call MPI_Allreduce(MPI_IN_PLACE, shards, 2*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)
      if (rank == 0) then
         layout = 0
         layout(1) = nprocs
         do i = 1, nprocs
            layout(1 + 2*(i - 1) + 1) = shards(1, i)
            layout(1 + 2*(i - 1) + 2) = shards(2, i)
         end do
      end if
      call fe_publish_layout(comm, 'dida/layout/nn', layout)
      call fe_load_layout(comm, 'dida/layout/da', 4)
      if (fe_exchange() == FE_EXCH_ALLTOALLV) then
         call fe_batch_shard(comm, lmem, dnn, src=shard)
         return
      end if

      do p = 1, fe_peer_nproc
         yl = fe_peer_table(2, p) - fe_peer_table(1, p) + 1
         xl = fe_peer_table(4, p) - fe_peer_table(3, p) + 1
         if (yl <= 0 .or. xl <= 0) cycle
         allocate (buf(lmem*dnn*yl*xl))
         call fe_pack_pair_shard(shard, dnn, lmem, fe_peer_table(3, p), fe_peer_table(4, p), &
                                 fe_peer_table(1, p), fe_peer_table(2, p), buf)
         dims = [int(lmem, 8), int(dnn, 8), int(yl, 8), int(xl, 8)]
         t0 = MPI_Wtime()
         call fe_client%put_tensor(trim(key_prefix)//'/s'//fe_i2s(rank)//'/d'//fe_i2s(p - 1), &
                                   buf, dims, status)
         t0 = MPI_Wtime() - t0
         fe_t_put = fe_t_put + t0
         fe_pair_time = fe_pair_time + t0
         fe_nput = fe_nput + 1
         if (status /= FS_DATA_OK) then
            call fe_abort(comm, "pair put ('"//trim(key_prefix)//"') failed: "//fe_client%error_message())
         end if
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[fe] chk pair-put s0/d0 lmem=', lmem, ' sum=', sum(real(buf, 8))
         end if
         call fe_trace_slice(comm, .true., p-1, buf)
         deallocate (buf)
      end do
      call fe_trace_pairs(.true.)
      deallocate (shards)
   end subroutine fe_nn_put_pairs

   subroutine fe_nn_get_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, yl, xl, status, i, ierr
      integer, allocatable :: shards(:, :)
      integer :: layout(1 + 2*FE_MAX_RANKS)
      integer(kind=8) :: dims(4)
      double precision :: t_start, t_budget, remaining, t0
      yb_type, allocatable :: buf(:)

      call fe_init_types(comm)
      call fe_open_all(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (shards(2, nprocs))
      shards = 0
      shards(1, rank + 1) = mem_st
      shards(2, rank + 1) = mem_st + lmem - 1
      call MPI_Allreduce(MPI_IN_PLACE, shards, 2*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)
      if (rank == 0) then
         layout = 0
         layout(1) = nprocs
         do i = 1, nprocs
            layout(1 + 2*(i - 1) + 1) = shards(1, i)
            layout(1 + 2*(i - 1) + 2) = shards(2, i)
         end do
      end if
      call fe_publish_layout(comm, 'dida/layout/nn', layout)
      call fe_load_layout(comm, 'dida/layout/da', 4)
      if (fe_exchange() == FE_EXCH_ALLTOALLV) then
         call fe_batch_shard(comm, lmem, dnn, dst=shard)
         return
      end if

      t_budget = real(fe_wait_seconds(), 8)
      t_start = MPI_Wtime()
      do p = 1, fe_peer_nproc
         yl = fe_peer_table(2, p) - fe_peer_table(1, p) + 1
         xl = fe_peer_table(4, p) - fe_peer_table(3, p) + 1
         if (yl <= 0 .or. xl <= 0) cycle
         allocate (buf(lmem*dnn*yl*xl))
         dims = [int(lmem, 8), int(dnn, 8), int(yl, 8), int(xl, 8)]
         remaining = max(0.0_8, t_budget - (MPI_Wtime() - t_start))
         t0 = MPI_Wtime()
         call fe_client%get_tensor(trim(key_prefix)//'/s'//fe_i2s(p - 1)//'/d'//fe_i2s(rank), &
                                   buf, dims, status, wait=.true., consume=.true., timeout=remaining)
         t0 = MPI_Wtime() - t0
         fe_t_get = fe_t_get + t0
         fe_pair_time = fe_pair_time + t0
         fe_nget = fe_nget + 1
         if (status /= FS_DATA_OK) then
            call fe_abort(comm, "pair get ('"//trim(key_prefix)//"') failed: "//fe_client%error_message())
         end if
         call fe_unpack_pair_shard(buf, shard, dnn, lmem, fe_peer_table(3, p), fe_peer_table(4, p), &
                                   fe_peer_table(1, p), fe_peer_table(2, p))
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[fe] chk pair-get s0/d0 lmem=', lmem, ' sum=', sum(real(buf, 8))
         end if
         call fe_trace_slice(comm, .false., p-1, buf)
         deallocate (buf)
      end do
      call fe_trace_pairs(.false.)
      deallocate (shards)
   end subroutine fe_nn_get_pairs

#else
   ! Stub bodies: the build had no FE SDK (WITH_FE_SDK undefined). The legacy
   ! middleware paths are unaffected; a namelist asking for 'fe' fails fast
   ! with an actionable message instead of a link error at first call.

   subroutine fe_stub_abort(comm, name)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: name
      integer :: ierr
      call log_error_root("fe_coupler: "//name//" requested but dida was built without "// &
         "the FusionEngine SDK (rebuild with -DWITH_FE_SDK=ON and FE_SDK_ROOT)")
      call MPI_Abort(comm, 98, ierr)
   end subroutine fe_stub_abort

   subroutine fe_da_put(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key
      call fe_stub_abort(comm, "fe_da_put('"//trim(key)//"')")
   end subroutine fe_da_put

   subroutine fe_da_put_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      call fe_stub_abort(comm, "fe_da_put_pairs('"//trim(key_prefix)//"')")
   end subroutine fe_da_put_pairs

   subroutine fe_da_get_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      call fe_stub_abort(comm, "fe_da_get_pairs('"//trim(key_prefix)//"')")
   end subroutine fe_da_get_pairs

   subroutine fe_nn_put_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      call fe_stub_abort(comm, "fe_nn_put_pairs('"//trim(key_prefix)//"')")
   end subroutine fe_nn_put_pairs

   subroutine fe_nn_get_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      call fe_stub_abort(comm, "fe_nn_get_pairs('"//trim(key_prefix)//"')")
   end subroutine fe_nn_get_pairs

   subroutine fe_da_get(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key
      call fe_stub_abort(comm, "fe_da_get('"//trim(key)//"')")
   end subroutine fe_da_get

   subroutine fe_nn_put(comm, shard, mem_st, nmem, dnn, key)
      integer, intent(in) :: comm, mem_st, nmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, nmem)
      character(len=*), intent(in) :: key
      call fe_stub_abort(comm, "fe_nn_put('"//trim(key)//"')")
   end subroutine fe_nn_put

   subroutine fe_nn_get(comm, shard, mem_st, nmem, dnn, key)
      integer, intent(in) :: comm, mem_st, nmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, nmem)
      character(len=*), intent(in) :: key
      call fe_stub_abort(comm, "fe_nn_get('"//trim(key)//"')")
   end subroutine fe_nn_get

#endif

   ! ---- lifecycle ----------------------------------------------------------

   subroutine fe_finish(comm)
      integer, intent(in) :: comm
      integer :: rank, ierr
      call MPI_Comm_rank(comm, rank, ierr)
#ifdef WITH_FE_SDK
      if (fe_client_open) then
         ! Slot-mode calls return on local completion. Both tasks drain once,
         ! on every participating rank, before the follower can be stopped.
         if (fe_exchange() == FE_EXCH_ALLTOALLV) then
            call fe_client%alltoallv_drain(ierr, timeout=real(fe_wait_seconds(),8))
            if (ierr /= FS_DATA_OK) call fe_abort(comm, "native drain: "//fe_client%error_message())
         end if
         call fe_client%close()
         fe_client_open = .false.
      end if
#endif
      if (rank /= 0) return
      call log_print_root("[fe] finish role="//trim(fe_role())//" puts="//trim(fe_i2s(fe_nput))// &
         " gets="//trim(fe_i2s(fe_nget))//" t_pack="//trim(fe_r2s(fe_t_pack))// &
         " t_put="//trim(fe_r2s(fe_t_put))//" t_get="//trim(fe_r2s(fe_t_get))// &
         " t_scatter="//trim(fe_r2s(fe_t_scatter)))
   end subroutine fe_finish

   ! Park: the engine terminates this follower when the DA main completes.
   ! Reaching fe_park means every product was already written; we only flush
   ! state the process still holds in userspace.
   subroutine fe_park(comm)
      integer, intent(in) :: comm
      integer :: ierr
      call fe_finish(comm)
      call MPI_Barrier(comm, ierr)
      call log_notice_root("[fe] park: work complete, waiting for engine termination")
      call log_flush()
      do
         call sleep(3600)
      end do
   end subroutine fe_park

   pure function fe_i2s(value) result(text)
      integer, intent(in) :: value
      character(len=12) :: text
      write (text, '(i0)') value
   end function fe_i2s

   pure function fe_r2s(value) result(text)
      double precision, intent(in) :: value
      character(len=16) :: text
      write (text, '(f0.3)') value
   end function fe_r2s

end module fe_coupler
