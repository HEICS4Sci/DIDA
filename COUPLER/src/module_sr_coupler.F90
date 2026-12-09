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
   use coupler_config, only: comm_middleware, num_lat, num_lon, svr_ensemble
   use coupler_log, only: log_print_root, log_error_root, log_notice_root, log_flush
#ifdef WITH_SMARTREDIS
   use smartredis_client, only: client_type, enum_kind
#endif
   implicit none

#ifdef WITH_SMARTREDIS
#include "enum_fortran.inc"
#endif

   private

   public :: sr_enabled, sr_role, sr_client_built
   public :: sr_da_put_pairs, sr_da_get_pairs
   public :: sr_nn_put_pairs, sr_nn_get_pairs
   public :: sr_finish, sr_park

   ! Cumulative statistics (rank 0 only), seconds via MPI_Wtime. Kept in the
   ! same spirit as fe_coupler so the A/B collector greps one format.
   integer, save :: sr_nput = 0, sr_nget = 0
   double precision, save :: sr_t_pack = 0, sr_t_put = 0, sr_t_get = 0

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

   subroutine sr_open_all(comm)
      ! Every rank initializes its own SmartRedis client. The endpoint comes
      ! from SSDB, injected by the SmartSim driver through the run settings.
      integer, intent(in) :: comm
      integer :: rank, failures, ierr
      integer(kind=enum_kind) :: status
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
      double precision :: t0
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
         t0 = MPI_Wtime()
         if (sr_client%put_tensor(trim(key_prefix)//'/s'//i2s(rank)//'/d'//i2s(p - 1), buf, dims) /= SRNoError) then
            call sr_abort(comm, "pair put ('"//trim(key_prefix)//"') failed")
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
      double precision :: t_start, t_budget, t0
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
         t0 = MPI_Wtime()
         call sr_get_pair(comm, trim(key_prefix)//'/s'//i2s(p - 1)//'/d'//i2s(rank), &
                          buf, dims, t_start, t_budget)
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
      double precision :: t0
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
         t0 = MPI_Wtime()
         if (sr_client%put_tensor(trim(key_prefix)//'/s'//i2s(rank)//'/d'//i2s(p - 1), buf, dims) /= SRNoError) then
            call sr_abort(comm, "pair put ('"//trim(key_prefix)//"') failed")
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
      double precision :: t_start, t_budget, t0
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
         t0 = MPI_Wtime()
         call sr_get_pair(comm, trim(key_prefix)//'/s'//i2s(p - 1)//'/d'//i2s(rank), &
                          buf, dims, t_start, t_budget)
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
         " t_put="//trim(r2s(sr_t_put))//" t_get="//trim(r2s(sr_t_get)))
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
      waited = 0.0_8
      do
         status = sr_client%poll_key('dida/sr/stop', 1000, 1, exists)
         if (status == SRNoError .and. exists) then
            if (rank == 0) then
               status = sr_client%delete_tensor('dida/sr/stop')
            end if
            exit
         end if
         call sleep(1)
         waited = waited + 1.0_8
         if (mod(waited, 60.0_8) < 0.5_8 .and. rank == 0) then
            call log_notice_root("[sr] park: still waiting (waited "//trim(r2s(waited))//"s)")
         end if
      end do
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
