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
   use coupler_config, only: comm_middleware, num_lat, num_lon, svr_ensemble
   use coupler_log, only: log_print_root, log_error_root, log_notice_root, log_flush
#ifdef WITH_FE_SDK
   use fusionengine_data, only: data_client, FS_DATA_OK
#endif
   implicit none

   private

   public :: fe_enabled, fe_role, fe_sdk_built
   public :: fe_da_put, fe_da_get, fe_nn_put, fe_nn_get
   public :: fe_finish, fe_park

#ifdef WITH_FE_SDK
   type(data_client), save :: fe_client
   logical, save :: fe_client_open = .false.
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
      if (rank /= 0) return
#ifdef WITH_FE_SDK
      if (fe_client_open) then
         call fe_client%close()
         fe_client_open = .false.
      end if
#endif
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
