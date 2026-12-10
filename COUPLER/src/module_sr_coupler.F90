#include "../../prec_config.inc"

!> SmartSim/SmartRedis direct exchange coupler: per-pair key all-to-all
!! over the official SmartRedis Fortran client (CrayLabs/SmartRedis v0.6.1).
!!
!! Mirrors the fe_coupler per-pair (DIDA_FE_A2A=1) semantics so the two
!! transports stay comparable:
!!   - every rank owns a SmartRedis client (SSDB points at the SmartSim
!!     Orchestrator database injected by the SmartSim driver);
!!   - layout handshake through dida/layout/{da,nn} f64 tensors;
!!   - one small tensor per (source, destination) rank pair, keys
!!     <prefix>/s{source}/d{dest};
!!   - receive = poll_key (bounded wait) + unpack_tensor + delete_tensor.
!! The rank0-centralized root path is intentionally not implemented: the
!! SmartSim arm exists to compare against the FE a2a scheme, so a2a is the
!! only exchange mode here.
module sr_coupler

   use mpi
   use, intrinsic :: iso_c_binding, only: c_int, c_long, c_double
   use coupler_config, only: comm_middleware, num_lat, num_lon, svr_ensemble
   use coupler_log, only: log_print_root, log_error_root, log_notice_root, log_flush
#ifdef WITH_SMARTREDIS
   use smartredis_client, only: client_type, enum_kind
#endif
   implicit none

#ifdef WITH_SMARTREDIS
#include "enum_fortran.inc"
#endif

   ! CLOCK_REALTIME probe for the ts1 handoff (DIDA_XFER_PROBE=1). Absolute
   ! timestamps are comparable across nodes only if the platform clock is synced
   ! (chrony/NTP); the post-processing checks the offset.
   type, bind(C) :: sr_timespec
      integer(c_long) :: tv_sec
      integer(c_long) :: tv_nsec
   end type sr_timespec

   interface
      integer(c_int) function clock_gettime(clk_id, tp) bind(C, name="clock_gettime")
         import :: c_int, sr_timespec
         integer(c_int), value :: clk_id
         type(sr_timespec) :: tp
      end function clock_gettime
   end interface
   integer, parameter :: SR_CLOCK_REALTIME = 0
   logical, save :: sr_probe = .false.

   private

   public :: sr_enabled, sr_role, sr_client_built, sr_a2a
   public :: sr_da_put, sr_da_get, sr_nn_put, sr_nn_get
   public :: sr_da_put_pairs, sr_da_get_pairs
   public :: sr_nn_put_pairs, sr_nn_get_pairs
   public :: sr_finish, sr_park

   ! Cumulative statistics (rank 0 only), seconds via MPI_Wtime. Kept in the
   ! same spirit as fe_coupler so the A/B collector greps one format.
   integer, save :: sr_nput = 0, sr_nget = 0
   double precision, save :: sr_t_pack = 0, sr_t_put = 0, sr_t_get = 0, sr_t_scatter = 0
   integer, save :: sr_mpi_type = -1

#ifdef WITH_SMARTREDIS
   type(client_type), save :: sr_client
   logical, save :: sr_client_open = .false.
   integer, parameter :: SR_MAX_RANKS = 32
   integer, save :: sr_peer_table(4, SR_MAX_RANKS) = 0
   integer, save :: sr_peer_nproc = 0
   integer, parameter :: SR_POLL_MS = 10
#endif

contains

   logical function sr_enabled()
      sr_enabled = (trim(comm_middleware) == 'smartsim')
   end function sr_enabled

   ! DIDA_SR_A2A=1 selects the per-pair parallel all-to-all exchange that
   ! mirrors fe_coupler's a2a path. Default off = the rank0-centralized
   ! whole-global tensor path (also the FE default), so the two transports
   ! can be compared with the same aggregation scheme.
   logical function sr_a2a()
      character(len=8) :: buffer
      integer :: status
      sr_a2a = .false.
      call get_environment_variable('DIDA_SR_A2A', buffer, status=status)
      if (status == 0 .and. trim(adjustl(buffer)) == '1') sr_a2a = .true.
   end function sr_a2a

   logical function sr_client_built()
#ifdef WITH_SMARTREDIS
      sr_client_built = .true.
#else
      sr_client_built = .false.
#endif
   end function sr_client_built

   ! Same role variable as the FE transport: dida_rank_wrapper.sh exports
   ! DIDA_FE_ROLE=da|nn for both engine-launched and SmartSim-launched tasks.
   function sr_role() result(role)
      character(len=8) :: role
      integer :: status
      role = ''
      call get_environment_variable('DIDA_FE_ROLE', role, status=status)
      if (status /= 0) role = ''
      role = trim(role)
   end function sr_role

#ifndef WITH_SMARTREDIS
   subroutine sr_stub_abort(comm, name)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: name
      integer :: ierr
      call log_error_root("sr_coupler: "//name//" requested but dida was built without "// &
         "SmartRedis (rebuild with -DWITH_SMARTREDIS=ON and SMARTREDIS_ROOT)")
      call MPI_Abort(comm, 95, ierr)
   end subroutine sr_stub_abort

   subroutine sr_da_put_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      call sr_stub_abort(comm, "sr_da_put_pairs('"//trim(key_prefix)//"')")
   end subroutine sr_da_put_pairs

   subroutine sr_da_get_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      call sr_stub_abort(comm, "sr_da_get_pairs('"//trim(key_prefix)//"')")
   end subroutine sr_da_get_pairs

   subroutine sr_nn_put_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      call sr_stub_abort(comm, "sr_nn_put_pairs('"//trim(key_prefix)//"')")
   end subroutine sr_nn_put_pairs

   subroutine sr_nn_get_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      call sr_stub_abort(comm, "sr_nn_get_pairs('"//trim(key_prefix)//"')")
   end subroutine sr_nn_get_pairs

   subroutine sr_da_put(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key
      call sr_stub_abort(comm, "sr_da_put('"//trim(key)//"')")
   end subroutine sr_da_put

   subroutine sr_da_get(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key
      call sr_stub_abort(comm, "sr_da_get('"//trim(key)//"')")
   end subroutine sr_da_get

   subroutine sr_nn_put(comm, shard, mem_st, lmem, dnn, key)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key
      call sr_stub_abort(comm, "sr_nn_put('"//trim(key)//"')")
   end subroutine sr_nn_put

   subroutine sr_nn_get(comm, shard, mem_st, lmem, dnn, key)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key
      call sr_stub_abort(comm, "sr_nn_get('"//trim(key)//"')")
   end subroutine sr_nn_get

   subroutine sr_finish(comm)
      integer, intent(in) :: comm
      if (sr_role() /= '') then
         call log_print_root("[sr] finish (stub build) role="//trim(sr_role()))
      end if
   end subroutine sr_finish

   subroutine sr_park(comm)
      integer, intent(in) :: comm
      call sr_stub_abort(comm, "sr_park")
   end subroutine sr_park
#else

   subroutine sr_init_probe()
      character(len=8) :: buffer
      integer :: status
      call get_environment_variable('DIDA_XFER_PROBE', buffer, status=status)
      sr_probe = (status == 0 .and. trim(adjustl(buffer)) == '1')
   end subroutine sr_init_probe

   function sr_wall_now() result(t)
      type(sr_timespec) :: ts
      real(c_double) :: t
      integer(c_int) :: rc
      rc = clock_gettime(SR_CLOCK_REALTIME, ts)
      if (rc /= 0) then
         t = 0.0_c_double
      else
         t = real(ts%tv_sec, c_double) + real(ts%tv_nsec, c_double)*1.0e-9_c_double
      end if
   end function sr_wall_now

   subroutine sr_abort(comm, message)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: message
      integer :: ierr
      call log_error_root("sr_coupler: "//message)
      call MPI_Abort(comm, 96, ierr)
   end subroutine sr_abort

   integer function sr_wait_seconds() result(seconds)
      character(len=16) :: buffer
      integer :: status
      seconds = 600
      call get_environment_variable('DIDA_SR_WAIT', buffer, status=status)
      if (status == 0) read (buffer, *, iostat=status) seconds
      if (status /= 0 .or. seconds <= 0) seconds = 600
   end function sr_wait_seconds

   subroutine sr_init_types(comm)
      integer, intent(in) :: comm
      call sr_init_probe()
      if (sr_mpi_type >= 0) return
      if (xb_size == 4 .and. yb_size == 4) then
         sr_mpi_type = MPI_REAL
      else if (xb_size == 8 .and. yb_size == 8) then
         sr_mpi_type = MPI_REAL8
      else
         call sr_abort(comm, "mixed xb/yb precisions are not supported")
      end if
   end subroutine sr_init_types

   ! Centralized path: only rank 0 owns the SmartRedis client. Non-root ranks
   ! exchange with it over the task communicator (MPI gather/scatter).
   subroutine sr_open_root(comm)
      integer, intent(in) :: comm
      integer :: rank, ierr
      integer(kind=enum_kind) :: status
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      if (sr_client_open) return
      status = sr_client%initialize(.false., 'dida-sr')
      if (status /= SRNoError) then
         call sr_abort(comm, "root SmartRedis client init failed (SSDB injected by the SmartSim driver?)")
      end if
      sr_client_open = .true.
   end subroutine sr_open_root

   subroutine sr_put_root(comm, buffer, dims, key)
      integer, intent(in) :: comm
      xb_type, intent(in) :: buffer(:)
      integer, intent(in) :: dims(:)
      character(len=*), intent(in) :: key
      integer :: rank, ierr
      integer(kind=enum_kind) :: status
      double precision :: t0
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      call sr_open_root(comm)
      t0 = MPI_Wtime()
      status = sr_client%put_tensor(trim(key), buffer, dims)
      sr_t_put = sr_t_put + (MPI_Wtime() - t0)
      if (status /= SRNoError) call sr_abort(comm, "put_tensor('"//trim(key)//"') failed")
      sr_nput = sr_nput + 1
   end subroutine sr_put_root

   subroutine sr_get_root(comm, buffer, dims, key)
      integer, intent(in) :: comm
      xb_type, intent(out) :: buffer(:)
      integer, intent(in) :: dims(:)
      character(len=*), intent(in) :: key
      integer :: rank, tries, ierr
      integer(kind=enum_kind) :: status
      logical :: exists
      double precision :: t0, t_start, remaining
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      call sr_open_root(comm)
      t0 = MPI_Wtime()
      t_start = t0
      do
         remaining = real(sr_wait_seconds(), 8) - (MPI_Wtime() - t_start)
         if (remaining <= 0) call sr_abort(comm, "root get ('"//trim(key)//"') deadline expired")
         tries = max(1, int(remaining*1000.0_8/real(SR_POLL_MS)))
         status = sr_client%poll_key(trim(key), SR_POLL_MS, tries, exists)
         if (status /= SRNoError) call sr_abort(comm, "poll ('"//trim(key)//"') failed")
         if (exists) exit
      end do
      status = sr_client%unpack_tensor(trim(key), buffer, dims)
      if (status /= SRNoError) call sr_abort(comm, "unpack ('"//trim(key)//"') failed")
      status = sr_client%delete_tensor(trim(key))
      if (status /= SRNoError) call sr_abort(comm, "consume-delete ('"//trim(key)//"') failed")
      sr_t_get = sr_t_get + (MPI_Wtime() - t0)
      sr_nget = sr_nget + 1
   end subroutine sr_get_root

   subroutine sr_open_all(comm)
      ! Every rank initializes its own SmartRedis client. The endpoint comes
      ! from SSDB, injected by the SmartSim driver through the run settings.
      integer, intent(in) :: comm
      integer :: rank, failures, ierr
      integer(kind=enum_kind) :: status
      call sr_init_probe()
      call MPI_Comm_rank(comm, rank, ierr)
      if (sr_client_open) return
      status = sr_client%initialize(.false., 'dida-sr')
      failures = 0
      if (status /= SRNoError) failures = 1
      call MPI_Allreduce(MPI_IN_PLACE, failures, 1, MPI_INTEGER, MPI_SUM, comm, ierr)
      if (failures /= 0) then
         call sr_abort(comm, "per-rank SmartRedis client init failed (SSDB injected by the SmartSim driver?)")
      end if
      sr_client_open = .true.
   end subroutine sr_open_all

   subroutine sr_publish_layout(comm, key, layout)
      ! rank 0 publishes [nproc, entries...] as a flat f64 tensor
      integer, intent(in) :: comm
      character(len=*), intent(in) :: key
      integer, intent(in) :: layout(:)
      integer :: rank, ierr
      integer(kind=enum_kind) :: status
      real(kind=8) :: table(4*SR_MAX_RANKS + 1)
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      if (size(layout) > 4*SR_MAX_RANKS + 1) then
         call sr_abort(comm, "layout table exceeds SR_MAX_RANKS")
      end if
      table = 0.0_8
      table(1:size(layout)) = real(layout, 8)
      status = sr_client%put_tensor(trim(key), table, [size(table)])
      if (status /= SRNoError) then
         call sr_abort(comm, "layout put ('"//trim(key)//"') failed")
      end if
   end subroutine sr_publish_layout

   subroutine sr_load_layout(comm, key, stride)
      ! every rank reads the peer decomposition table (idempotent per process)
      integer, intent(in) :: comm, stride
      character(len=*), intent(in) :: key
      real(kind=8) :: table(4*SR_MAX_RANKS + 1)
      integer :: rank, r, tries, ierr
      integer(kind=enum_kind) :: status
      logical :: exists
      double precision :: t_start, remaining
      if (sr_peer_nproc > 0) return
      call MPI_Comm_rank(comm, rank, ierr)
      t_start = MPI_Wtime()
      do
         remaining = real(sr_wait_seconds(), 8) - (MPI_Wtime() - t_start)
         if (remaining <= 0) then
            call sr_abort(comm, "layout poll ('"//trim(key)//"') deadline expired")
         end if
         tries = max(1, int(remaining*1000.0_8/real(SR_POLL_MS)))
         status = sr_client%poll_key(trim(key), SR_POLL_MS, tries, exists)
         if (status /= SRNoError) then
            call sr_abort(comm, "layout poll ('"//trim(key)//"') failed")
         end if
         if (exists) exit
      end do
      status = sr_client%unpack_tensor(trim(key), table, [size(table)])
      if (status /= SRNoError) then
         call sr_abort(comm, "layout get ('"//trim(key)//"') failed")
      end if
      sr_peer_nproc = int(table(1))
      if (sr_peer_nproc < 1 .or. sr_peer_nproc > SR_MAX_RANKS) then
         call sr_abort(comm, "peer layout reports an invalid rank count")
      end if
      do r = 1, sr_peer_nproc
         sr_peer_table(1:stride, r) = int(table(2 + (r - 1)*stride:1 + r*stride))
      end do
   end subroutine sr_load_layout

   ! tile(m, z, iy, ix) member range -> buf, F order (pm, dnn, yl, xl)
   subroutine sr_pack_pair_tile(tile, nmem, dnn, yl, xl, mem_st, mem_ed, buf)
      integer, intent(in) :: nmem, dnn, yl, xl, mem_st, mem_ed
      xb_type, intent(in) :: tile(nmem, dnn, yl, xl)
      xb_type, intent(out) :: buf(*)
      integer :: im, iz, iy, ix, pos
      pos = 0
      do ix = 1, xl
         do iy = 1, yl
            do iz = 1, dnn
               do im = mem_st, mem_ed
                  pos = pos + 1
                  buf(pos) = tile(im, iz, iy, ix)
               end do
            end do
         end do
      end do
   end subroutine sr_pack_pair_tile

   subroutine sr_unpack_pair_tile(buf, tile, nmem, dnn, yl, xl, mem_st, mem_ed)
      integer, intent(in) :: nmem, dnn, yl, xl, mem_st, mem_ed
      xb_type, intent(in) :: buf(*)
      xb_type, intent(out) :: tile(nmem, dnn, yl, xl)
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
   end subroutine sr_unpack_pair_tile

   ! shard(x, y, z, m) full-grid sub-tile -> buf, F order (lmem, dnn, yl, xl)
   subroutine sr_pack_pair_shard(shard, dnn, lmem, xst, xed, yst, yed, buf)
      integer, intent(in) :: dnn, lmem, xst, xed, yst, yed
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      yb_type, intent(out) :: buf(*)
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
   end subroutine sr_pack_pair_shard

   subroutine sr_unpack_pair_shard(buf, shard, dnn, lmem, xst, xed, yst, yed)
      integer, intent(in) :: dnn, lmem, xst, xed, yst, yed
      yb_type, intent(in) :: buf(*)
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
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
   end subroutine sr_unpack_pair_shard

   ! Bounded wait for one pair tensor, then unpack and consume it.
   subroutine sr_get_pair(comm, key, buf, dims, t_start, budget)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: key
      xb_type, intent(out) :: buf(:)
      integer, intent(in) :: dims(:)
      double precision, intent(in) :: t_start, budget
      integer :: tries
      integer(kind=enum_kind) :: status
      logical :: exists
      double precision :: remaining
      do
         remaining = budget - (MPI_Wtime() - t_start)
         if (remaining <= 0) then
            call sr_abort(comm, "pair get ('"//trim(key)//"') deadline expired")
         end if
         tries = max(1, int(remaining*1000.0_8/real(SR_POLL_MS)))
         status = sr_client%poll_key(trim(key), SR_POLL_MS, tries, exists)
         if (status /= SRNoError .or. .not. exists) then
            call sr_abort(comm, "pair poll ('"//trim(key)//"') failed or timed out")
         end if
         exit
      end do
      status = sr_client%unpack_tensor(trim(key), buf, dims)
      if (status /= SRNoError) then
         call sr_abort(comm, "pair unpack ('"//trim(key)//"') failed")
      end if
      status = sr_client%delete_tensor(trim(key))
      if (status /= SRNoError) then
         call sr_abort(comm, "pair consume-delete ('"//trim(key)//"') failed")
      end if
   end subroutine sr_get_pair

   subroutine sr_da_put_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, pm, i, ierr
      integer, allocatable :: bounds(:, :)
      integer :: layout(1 + 4*SR_MAX_RANKS)
      integer :: dims(4)
      double precision :: t0, probe_ps, probe_pe
      character(len=256) :: probe_key
      xb_type, allocatable :: buf(:)

      call sr_open_all(comm)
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
      call sr_publish_layout(comm, 'dida/layout/da', layout)
      call sr_load_layout(comm, 'dida/layout/nn', 2)

      do p = 1, sr_peer_nproc
         pm = sr_peer_table(2, p) - sr_peer_table(1, p) + 1
         if (pm <= 0) cycle
         allocate (buf(pm*dnn*(yed - yst + 1)*(xed - xst + 1)))
         t0 = MPI_Wtime()
         call sr_pack_pair_tile(tile, nmem, dnn, yed - yst + 1, xed - xst + 1, sr_peer_table(1, p), sr_peer_table(2, p), buf)
         sr_t_pack = sr_t_pack + (MPI_Wtime() - t0)
         dims = [pm, dnn, yed - yst + 1, xed - xst + 1]
         probe_key = trim(key_prefix)//'/s'//i2s(rank)//'/d'//i2s(p - 1)
         t0 = MPI_Wtime()
         if (sr_probe) probe_ps = sr_wall_now()
         if (sr_client%put_tensor(trim(probe_key), buf, dims) /= SRNoError) then
            call sr_abort(comm, "pair put ('"//trim(key_prefix)//"') failed")
         end if
         if (sr_probe) then
            probe_pe = sr_wall_now()
            if (index(key_prefix, 'ts') > 0) then
               print '(a,a,a,es24.15,a,es24.15)', '[probe] role=da op=put key=', trim(probe_key), &
                  ' start=', probe_ps, ' end=', probe_pe
            end if
         end if
         sr_t_put = sr_t_put + (MPI_Wtime() - t0)
         sr_nput = sr_nput + 1
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[sr] chk pair-put s0/d0 pm=', pm, ' sum=', sum(real(buf, 8))
         end if
         deallocate (buf)
      end do
      deallocate (bounds)
   end subroutine sr_da_put_pairs

   subroutine sr_da_get_pairs(comm, tile, yst, yed, xst, xed, nmem, dnn, key_prefix)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, pm, i, ierr
      integer, allocatable :: bounds(:, :)
      integer :: layout(1 + 4*SR_MAX_RANKS)
      integer :: dims(4)
      double precision :: t_start, t_budget, t0, probe_gs, probe_ge
      character(len=256) :: probe_key
      xb_type, allocatable :: buf(:)

      call sr_open_all(comm)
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
      call sr_publish_layout(comm, 'dida/layout/da', layout)
      call sr_load_layout(comm, 'dida/layout/nn', 2)

      t_budget = real(sr_wait_seconds(), 8)
      t_start = MPI_Wtime()
      do p = 1, sr_peer_nproc
         pm = sr_peer_table(2, p) - sr_peer_table(1, p) + 1
         if (pm <= 0) cycle
         allocate (buf(pm*dnn*(yed - yst + 1)*(xed - xst + 1)))
         dims = [pm, dnn, yed - yst + 1, xed - xst + 1]
         probe_key = trim(key_prefix)//'/s'//i2s(p - 1)//'/d'//i2s(rank)
         t0 = MPI_Wtime()
         if (sr_probe) probe_gs = sr_wall_now()
         call sr_get_pair(comm, trim(probe_key), buf, dims, t_start, t_budget)
         if (sr_probe) then
            probe_ge = sr_wall_now()
            if (index(key_prefix, 'ts') > 0) then
               print '(a,a,a,es24.15,a,es24.15)', '[probe] role=da op=get key=', trim(probe_key), &
                  ' start=', probe_gs, ' end=', probe_ge
            end if
         end if
         sr_t_get = sr_t_get + (MPI_Wtime() - t0)
         sr_nget = sr_nget + 1
         call sr_unpack_pair_tile(buf, tile, nmem, dnn, yed - yst + 1, xed - xst + 1, sr_peer_table(1, p), sr_peer_table(2, p))
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[sr] chk pair-get s0/d0 pm=', pm, ' sum=', sum(real(buf, 8))
         end if
         deallocate (buf)
      end do
      deallocate (bounds)
   end subroutine sr_da_get_pairs

   subroutine sr_nn_put_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, yl, xl, i, ierr
      integer, allocatable :: shards(:, :)
      integer :: layout(1 + 2*SR_MAX_RANKS)
      integer :: dims(4)
      double precision :: t0, probe_ps, probe_pe
      character(len=256) :: probe_key
      yb_type, allocatable :: buf(:)

      call sr_open_all(comm)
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
      call sr_publish_layout(comm, 'dida/layout/nn', layout)
      call sr_load_layout(comm, 'dida/layout/da', 4)

      do p = 1, sr_peer_nproc
         yl = sr_peer_table(2, p) - sr_peer_table(1, p) + 1
         xl = sr_peer_table(4, p) - sr_peer_table(3, p) + 1
         if (yl <= 0 .or. xl <= 0) cycle
         allocate (buf(lmem*dnn*yl*xl))
         call sr_pack_pair_shard(shard, dnn, lmem, sr_peer_table(3, p), sr_peer_table(4, p), &
                                 sr_peer_table(1, p), sr_peer_table(2, p), buf)
         dims = [lmem, dnn, yl, xl]
         probe_key = trim(key_prefix)//'/s'//i2s(rank)//'/d'//i2s(p - 1)
         t0 = MPI_Wtime()
         if (sr_probe) probe_ps = sr_wall_now()
         if (sr_client%put_tensor(trim(probe_key), buf, dims) /= SRNoError) then
            call sr_abort(comm, "pair put ('"//trim(key_prefix)//"') failed")
         end if
         if (sr_probe) then
            probe_pe = sr_wall_now()
            if (index(key_prefix, 'ts') > 0) then
               print '(a,a,a,es24.15,a,es24.15)', '[probe] role=nn op=put key=', trim(probe_key), &
                  ' start=', probe_ps, ' end=', probe_pe
            end if
         end if
         sr_t_put = sr_t_put + (MPI_Wtime() - t0)
         sr_nput = sr_nput + 1
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[sr] chk pair-put s0/d0 lmem=', lmem, ' sum=', sum(real(buf, 8))
         end if
         deallocate (buf)
      end do
      deallocate (shards)
   end subroutine sr_nn_put_pairs

   subroutine sr_nn_get_pairs(comm, shard, mem_st, lmem, dnn, key_prefix)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key_prefix
      integer :: rank, nprocs, p, yl, xl, i, ierr
      integer, allocatable :: shards(:, :)
      integer :: layout(1 + 2*SR_MAX_RANKS)
      integer :: dims(4)
      double precision :: t_start, t_budget, t0, probe_gs, probe_ge
      character(len=256) :: probe_key
      yb_type, allocatable :: buf(:)

      call sr_open_all(comm)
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
      call sr_publish_layout(comm, 'dida/layout/nn', layout)
      call sr_load_layout(comm, 'dida/layout/da', 4)

      t_budget = real(sr_wait_seconds(), 8)
      t_start = MPI_Wtime()
      do p = 1, sr_peer_nproc
         yl = sr_peer_table(2, p) - sr_peer_table(1, p) + 1
         xl = sr_peer_table(4, p) - sr_peer_table(3, p) + 1
         if (yl <= 0 .or. xl <= 0) cycle
         allocate (buf(lmem*dnn*yl*xl))
         dims = [lmem, dnn, yl, xl]
         probe_key = trim(key_prefix)//'/s'//i2s(p - 1)//'/d'//i2s(rank)
         t0 = MPI_Wtime()
         if (sr_probe) probe_gs = sr_wall_now()
         call sr_get_pair(comm, trim(probe_key), buf, dims, t_start, t_budget)
         if (sr_probe) then
            probe_ge = sr_wall_now()
            if (index(key_prefix, 'ts') > 0) then
               print '(a,a,a,es24.15,a,es24.15)', '[probe] role=nn op=get key=', trim(probe_key), &
                  ' start=', probe_gs, ' end=', probe_ge
            end if
         end if
         sr_t_get = sr_t_get + (MPI_Wtime() - t0)
         sr_nget = sr_nget + 1
         call sr_unpack_pair_shard(buf, shard, dnn, lmem, sr_peer_table(3, p), sr_peer_table(4, p), &
                                   sr_peer_table(1, p), sr_peer_table(2, p))
         if (rank == 0 .and. p == 1) then
            print '(a,i4,a,es22.14)', '[sr] chk pair-get s0/d0 lmem=', lmem, ' sum=', sum(real(buf, 8))
         end if
         deallocate (buf)
      end do
      deallocate (shards)
   end subroutine sr_nn_get_pairs

   ! ---- rank0-centralized path (default; mirrors fe_coupler) ----------------
   ! Rank 0 gathers its side's decomposition into one global tensor, puts it
   ! under a single key, and the receiving rank 0 gets it and scatters.
   !
   ! The global field is published as a 1-D tensor: the official SmartRedis
   ! Fortran client always passes SRMemLayoutFortranContiguous and transposes
   ! multi-dimensional tensors client-side (a full copy when the leading dim
   ! is >1). The payload bytes and flat layout are identical to the FE 4-D
   ! tensor; 1-D keeps the transport comparison free of that layout cost.

   subroutine sr_pack_tile(tile, tile_bounds, nmem, dnn, global_buffer)
      xb_type, intent(in) :: tile(*)
      integer, intent(in) :: tile_bounds(4), nmem, dnn
      xb_type, intent(out) :: global_buffer(*)
      integer :: m, iz, iy, ix, gy, gx, tile_pos
      integer(kind=8) :: mspan, zspan, global_pos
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
   end subroutine sr_pack_tile

   subroutine sr_unpack_tile(tile, tile_bounds, nmem, dnn, global_buffer)
      xb_type, intent(out) :: tile(*)
      integer, intent(in) :: tile_bounds(4), nmem, dnn
      xb_type, intent(in) :: global_buffer(*)
      integer :: m, iz, iy, ix, gy, gx, tile_pos
      integer(kind=8) :: mspan, zspan, global_pos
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
   end subroutine sr_unpack_tile

   subroutine sr_pack_slab(shard, nmem, dnn, slab_buffer, mem_offset)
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
   end subroutine sr_pack_slab

   subroutine sr_place_slab(slab_buffer, mem_st, dnn, global_buffer)
      integer, intent(in) :: mem_st, dnn
      yb_type, intent(in) :: slab_buffer(*)
      yb_type, intent(out) :: global_buffer(*)
      integer(kind=8) :: base, count, i
      base = int(mem_st - 1, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8) + 1
      count = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      do i = 1, count
         global_buffer(base + i - 1) = slab_buffer(i)
      end do
   end subroutine sr_place_slab

   subroutine sr_extract_slab(global_buffer, mem_st, dnn, slab_buffer)
      integer, intent(in) :: mem_st, dnn
      yb_type, intent(in) :: global_buffer(*)
      yb_type, intent(out) :: slab_buffer(*)
      integer(kind=8) :: base, count, i
      base = int(mem_st - 1, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8) + 1
      count = int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      do i = 1, count
         slab_buffer(i) = global_buffer(base + i - 1)
      end do
   end subroutine sr_extract_slab

   subroutine sr_unpack_slab(slab_buffer, nmem, dnn, shard)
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
   end subroutine sr_unpack_slab

   subroutine sr_da_put(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(in) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key
      integer :: rank, nprocs, p, ierr
      integer, allocatable :: bounds(:, :)
      integer :: tile_count, dims(1)
      integer(kind=8) :: total
      double precision :: t0
      xb_type, allocatable :: global_buffer(:), tile_buffer(:)

      call sr_init_types(comm)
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
      dims = [int(total, 4)]
      if (rank == 0) allocate (global_buffer(total))

      t0 = MPI_Wtime()
      if (rank /= 0) then
         call MPI_Send(tile, size(tile), sr_mpi_type, 0, 7101, comm, ierr)
      else
         do p = 0, nprocs - 1
            if (p == 0) then
               call sr_pack_tile(tile, bounds(:, 1), nmem, dnn, global_buffer)
               cycle
            end if
            tile_count = nmem*dnn*(bounds(2, p + 1) - bounds(1, p + 1) + 1)* &
                                (bounds(4, p + 1) - bounds(3, p + 1) + 1)
            allocate (tile_buffer(tile_count))
            call MPI_Recv(tile_buffer, tile_count, sr_mpi_type, p, 7101, comm, &
                          MPI_STATUS_IGNORE, ierr)
            call sr_pack_tile(tile_buffer, bounds(:, p + 1), nmem, dnn, global_buffer)
            deallocate (tile_buffer)
         end do
      end if
      sr_t_pack = sr_t_pack + (MPI_Wtime() - t0)

      call sr_put_root(comm, global_buffer, dims, key)
      if (rank == 0) deallocate (global_buffer)
      deallocate (bounds)
   end subroutine sr_da_put

   subroutine sr_da_get(comm, tile, yst, yed, xst, xed, nmem, dnn, key)
      integer, intent(in) :: comm, yst, yed, xst, xed, nmem, dnn
      xb_type, intent(out) :: tile(nmem, dnn, yed - yst + 1, xed - xst + 1)
      character(len=*), intent(in) :: key
      integer :: rank, nprocs, p, ierr
      integer, allocatable :: bounds(:, :)
      integer :: tile_count, dims(1)
      integer(kind=8) :: total
      double precision :: t1
      xb_type, allocatable :: global_buffer(:), tile_buffer(:)

      call sr_init_types(comm)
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
      dims = [int(total, 4)]
      if (rank == 0) allocate (global_buffer(total))

      call sr_get_root(comm, global_buffer, dims, key)

      t1 = MPI_Wtime()
      if (rank /= 0) then
         call MPI_Recv(tile, size(tile), sr_mpi_type, 0, 7101, comm, MPI_STATUS_IGNORE, ierr)
      else
         do p = 1, nprocs - 1
            tile_count = nmem*dnn*(bounds(2, p + 1) - bounds(1, p + 1) + 1)* &
                                (bounds(4, p + 1) - bounds(3, p + 1) + 1)
            allocate (tile_buffer(tile_count))
            call sr_unpack_tile(tile_buffer, bounds(:, p + 1), nmem, dnn, global_buffer)
            call MPI_Send(tile_buffer, tile_count, sr_mpi_type, p, 7101, comm, ierr)
            deallocate (tile_buffer)
         end do
         call sr_unpack_tile(tile, bounds(:, 1), nmem, dnn, global_buffer)
      end if
      sr_t_scatter = sr_t_scatter + (MPI_Wtime() - t1)
      if (rank == 0) deallocate (global_buffer)
      deallocate (bounds)
   end subroutine sr_da_get

   subroutine sr_nn_put(comm, shard, mem_st, lmem, dnn, key)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(in) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key
      integer :: rank, nprocs, p, ierr
      integer, allocatable :: shards(:, :)
      integer :: slab_count, dims(1)
      integer(kind=8) :: total
      double precision :: t0
      yb_type, allocatable :: global_buffer(:), slab_buffer(:)

      call sr_init_types(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (shards(2, nprocs))
      shards = 0
      shards(1, rank + 1) = mem_st
      shards(2, rank + 1) = mem_st + lmem - 1
      call MPI_Allreduce(MPI_IN_PLACE, shards, 2*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)

      slab_count = lmem*dnn*num_lat*num_lon
      total = int(svr_ensemble, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      dims = [int(total, 4)]
      if (rank == 0) allocate (global_buffer(total))

      t0 = MPI_Wtime()
      if (rank /= 0) then
         allocate (slab_buffer(slab_count))
         call sr_pack_slab(shard, lmem, dnn, slab_buffer)
         call MPI_Send(slab_buffer, slab_count, sr_mpi_type, 0, 7102, comm, ierr)
         deallocate (slab_buffer)
      else
         do p = 0, nprocs - 1
            if (p == 0) then
               call sr_pack_slab(shard, lmem, dnn, global_buffer, mem_offset=mem_st)
               cycle
            end if
            allocate (slab_buffer((shards(2, p + 1) - shards(1, p + 1) + 1)*dnn*num_lat*num_lon))
            call MPI_Recv(slab_buffer, size(slab_buffer), sr_mpi_type, p, 7102, comm, &
                          MPI_STATUS_IGNORE, ierr)
            call sr_place_slab(slab_buffer, shards(1, p + 1), dnn, global_buffer)
            deallocate (slab_buffer)
         end do
      end if
      sr_t_pack = sr_t_pack + (MPI_Wtime() - t0)

      call sr_put_root(comm, global_buffer, dims, key)
      if (rank == 0) deallocate (global_buffer)
      deallocate (shards)
   end subroutine sr_nn_put

   subroutine sr_nn_get(comm, shard, mem_st, lmem, dnn, key)
      integer, intent(in) :: comm, mem_st, lmem, dnn
      yb_type, intent(out) :: shard(num_lon, num_lat, dnn, lmem)
      character(len=*), intent(in) :: key
      integer :: rank, nprocs, p, ierr
      integer, allocatable :: shards(:, :)
      integer :: slab_count, dims(1)
      integer(kind=8) :: total
      double precision :: t1
      yb_type, allocatable :: global_buffer(:), slab_buffer(:)

      call sr_init_types(comm)
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nprocs, ierr)
      allocate (shards(2, nprocs))
      shards = 0
      shards(1, rank + 1) = mem_st
      shards(2, rank + 1) = mem_st + lmem - 1
      call MPI_Allreduce(MPI_IN_PLACE, shards, 2*nprocs, MPI_INTEGER, MPI_SUM, comm, ierr)

      slab_count = lmem*dnn*num_lat*num_lon
      total = int(svr_ensemble, 8)*int(dnn, 8)*int(num_lat, 8)*int(num_lon, 8)
      dims = [int(total, 4)]
      if (rank == 0) allocate (global_buffer(total))

      call sr_get_root(comm, global_buffer, dims, key)

      t1 = MPI_Wtime()
      if (rank /= 0) then
         allocate (slab_buffer(slab_count))
         call MPI_Recv(slab_buffer, slab_count, sr_mpi_type, 0, 7102, comm, MPI_STATUS_IGNORE, ierr)
         call sr_unpack_slab(slab_buffer, lmem, dnn, shard)
         deallocate (slab_buffer)
      else
         do p = 1, nprocs - 1
            allocate (slab_buffer((shards(2, p + 1) - shards(1, p + 1) + 1)*dnn*num_lat*num_lon))
            call sr_extract_slab(global_buffer, shards(1, p + 1), dnn, slab_buffer)
            call MPI_Send(slab_buffer, size(slab_buffer), sr_mpi_type, p, 7102, comm, ierr)
            deallocate (slab_buffer)
         end do
         allocate (slab_buffer(slab_count))
         call sr_extract_slab(global_buffer, shards(1, 1), dnn, slab_buffer)
         call sr_unpack_slab(slab_buffer, shards(2, 1) - shards(1, 1) + 1, dnn, shard)
         deallocate (slab_buffer)
      end if
      sr_t_scatter = sr_t_scatter + (MPI_Wtime() - t1)
      if (rank == 0) deallocate (global_buffer)
      deallocate (shards)
   end subroutine sr_nn_get

   subroutine sr_finish(comm)
      integer, intent(in) :: comm
      integer :: rank, ierr
      call MPI_Comm_rank(comm, rank, ierr)
      if (rank /= 0) return
      if (sr_client_open) then
         if (sr_client%destructor() /= SRNoError) then
            call log_error_root("sr_coupler: client destructor failed")
         end if
         sr_client_open = .false.
      end if
      call log_print_root("[sr] finish role="//trim(sr_role())//" puts="//trim(i2s(sr_nput))// &
         " gets="//trim(i2s(sr_nget))//" t_pack="//trim(r2s(sr_t_pack))// &
         " t_put="//trim(r2s(sr_t_put))//" t_get="//trim(r2s(sr_t_get))// &
         " t_scatter="//trim(r2s(sr_t_scatter)))
   end subroutine sr_finish

   ! Park: wait until the SmartSim driver publishes the stop key, then exit
   ! cleanly so the NN task reaches the normal summary tail. Reaching here
   ! means every product was already written.
   subroutine sr_park(comm)
      integer, intent(in) :: comm
      integer :: rank, tries, ierr
      integer(kind=enum_kind) :: status
      logical :: exists
      double precision :: waited
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Barrier(comm, ierr)
      call log_notice_root("[sr] park: work complete, waiting for stop key 'dida/sr/stop'")
      call log_flush()
      if (rank == 0) then
         waited = 0.0_8
         do
            status = sr_client%poll_key('dida/sr/stop', 1000, 1, exists)
            if (status == SRNoError .and. exists) then
               status = sr_client%delete_tensor('dida/sr/stop')
               exit
            end if
            call sleep(1)
            waited = waited + 1.0_8
            if (mod(waited, 60.0_8) < 0.5_8) then
               call log_notice_root("[sr] park: still waiting (waited "//trim(r2s(waited))//"s)")
            end if
         end do
      end if
      call MPI_Barrier(comm, ierr)
      call sr_finish(comm)
      call log_notice_root("[sr] park: stop key received, exiting cleanly")
      call log_flush()
   end subroutine sr_park

   pure function i2s(value) result(text)
      integer, intent(in) :: value
      character(len=12) :: text
      write (text, '(i0)') value
   end function i2s

   pure function r2s(value) result(text)
      double precision, intent(in) :: value
      character(len=16) :: text
      write (text, '(f0.3)') value
   end function r2s
#endif

end module sr_coupler
