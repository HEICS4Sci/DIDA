#include "../../prec_config.inc"

! Two independent MPI worlds. Only peer layout and payload records cross
! the world boundary. Each key has one producer and one consumer.
module dragon_coupler
   use iso_c_binding, only: c_char, c_int, c_size_t, c_ptr, c_loc, c_sizeof, c_null_char
   use mpi
   use coupler_config, only: comm_middleware, num_lat, num_lon, svr_ensemble, da_group, da_group_num, &
      ai_use_python, ai_share_process, init_enabled, init_from_nn, decouple_enabled
   use pair_layout, only: pair_time_start, pair_time_stop, pair_time_flush, pair_probe
   use pair_layout, only: pack_pair_tile, unpack_pair_tile, pack_pair_shard, unpack_pair_shard
   implicit none
   private
   public :: dragon_enabled, dragon_configure, dragon_role, dragon_tile, dragon_shard, dragon_finish

   character(len=8), save :: role = ""
   integer, save :: rank = -1, nranks = 0, npeers = 0, events = 0
   integer(c_int), allocatable, target, save :: peers(:, :)
   logical, save :: opened = .false.

#ifdef WITH_DRAGONHPC
   interface
      function client_open(side, me, n, other) bind(C, name="dida_dragon_open") result(rc)
         import c_int
         integer(c_int), value :: side, me, n, other
         integer(c_int) :: rc
      end function
      function client_put(key, ptr, nbytes) bind(C, name="dida_dragon_put") result(rc)
         import c_int, c_char, c_ptr, c_size_t
         character(kind=c_char), intent(in) :: key(*)
         type(c_ptr), value :: ptr
         integer(c_size_t), value :: nbytes
         integer(c_int) :: rc
      end function
      function client_get(key, ptr, nbytes) bind(C, name="dida_dragon_get") result(rc)
         import c_int, c_char, c_ptr, c_size_t
         character(kind=c_char), intent(in) :: key(*)
         type(c_ptr), value :: ptr
         integer(c_size_t), value :: nbytes
         integer(c_int) :: rc
      end function
      function client_close() bind(C, name="dida_dragon_close") result(rc)
         import c_int
         integer(c_int) :: rc
      end function
   end interface
#endif

contains
   logical function dragon_enabled()
      dragon_enabled = trim(comm_middleware) == "dragonhpc"
   end function

   function dragon_role() result(name)
      character(len=8) :: name
      name = role
   end function

   subroutine fail(comm, why)
      use iso_fortran_env, only: error_unit
      integer, intent(in) :: comm
      character(len=*), intent(in) :: why
      integer :: ierr
      write(error_unit, "(a,a,a,i0,2a)") "[dragon] role=", trim(role), " rank=", rank, " ", trim(why)
      flush(error_unit)
      call MPI_Abort(comm, 95, ierr)
   end subroutine

   integer function env_size(comm, name) result(n)
      integer, intent(in) :: comm
      character(len=*), intent(in) :: name
      character(len=32) :: text
      integer :: status
      n = 0
      call get_environment_variable(name, text, status=status)
      if (status == 0) read(text, *, iostat=status) n
      if (status /= 0 .or. n < 1) call fail(comm, "Expected positive "//name)
   end function

   subroutine dragon_configure(comm)
      integer, intent(in) :: comm
      integer :: da_size, nn_size, ierr, status
      character(len=16) :: exchange
      call MPI_Comm_rank(comm, rank, ierr)
      call MPI_Comm_size(comm, nranks, ierr)
#ifndef WITH_DRAGONHPC
      call fail(comm, "Rebuild with -DWITH_DRAGONHPC=ON -DDRAGON_ROOT=<dragon package directory>")
#endif
      call get_environment_variable("DIDA_DRAGON_ROLE", role, status=status)
      if (status /= 0 .or. (role /= "da" .and. role /= "nn")) call fail(comm, "Expected DIDA_DRAGON_ROLE=da|nn")
      call get_environment_variable("DRAGON_EXCHANGE", exchange, status=status)
      if (status /= 0 .or. (exchange /= "ddict" .and. exchange /= "queue")) call fail(comm, "Expected DRAGON_EXCHANGE=ddict|queue")
      if (ai_use_python .or. ai_share_process .or. decouple_enabled) call fail(comm, "Expected coupled native NN tasks")
      if (init_enabled .and. .not. init_from_nn) call fail(comm, "Dragon requires init_from_nn for initial members")
      if (xb_size /= yb_size) call fail(comm, "Mixed DA and NN precisions are unsupported")
      da_size = env_size(comm, "DIDA_DRAGON_DA_SIZE")
      nn_size = env_size(comm, "DIDA_DRAGON_NN_SIZE")
      if (da_size /= da_group*da_group_num .or. nn_size > svr_ensemble) call fail(comm, "Task sizes disagree with namelist")
      if (nranks /= merge(da_size, nn_size, role == "da")) call fail(comm, "Unexpected MPI world size")
      npeers = merge(nn_size, da_size, role == "da")
      if (rank == 0) print "(4a,2(a,i0))", "[dragon] role=", trim(role), " exchange=", trim(exchange), &
         " ranks=", nranks, " peers=", npeers
   end subroutine

   subroutine record(comm, prefix, peer, sending, ptr, nbytes)
      integer, intent(in) :: comm, peer
      character(len=*), intent(in) :: prefix
      logical, intent(in) :: sending
      type(c_ptr), intent(in) :: ptr
      integer(c_size_t), intent(in) :: nbytes
#ifdef WITH_DRAGONHPC
      character(len=128) :: key
      integer(c_int) :: rc
      write(key, "(2a,i0,a,i0)") trim(prefix), "/s", merge(rank,peer,sending), "/d", merge(peer,rank,sending)
      ! Layout records are exchanged before opened becomes true.
      if (opened) call pair_time_start()
      if (sending) then
         rc = client_put(trim(key)//c_null_char, ptr, nbytes)
      else
         rc = client_get(trim(key)//c_null_char, ptr, nbytes)
      end if
      if (opened) call pair_time_stop(prefix, sending, rank, peer, nbytes)
      if (rc /= 0) call fail(comm, merge("put ", "get ", sending)//trim(key))
#else
      call fail(comm, "Dragon client unavailable")
#endif
   end subroutine

   subroutine setup_layout(comm, bounds)
      ! DA publishes (yst,yed,xst,xed), NN publishes (mem_st,mem_ed,0,0).
      ! One layout message in each direction also works for consuming Queues.
      integer, intent(in) :: comm, bounds(4)
      integer(c_int), allocatable, target :: own(:, :)
      integer :: ierr, p, q, y1, y2, x1, x2, total
      character(len=*), parameter :: da_key = "dida/da2nn/layout", nn_key = "dida/nn2da/layout"
      if (opened) return
#ifdef WITH_DRAGONHPC
      if (client_open(merge(0,1,role=="da"), rank, nranks, npeers) /= 0) call fail(comm, "Client open failed")
#endif
      allocate(own(4,nranks), peers(4,npeers))
      call MPI_Gather(bounds, 4, MPI_INTEGER, own, 4, MPI_INTEGER, 0, comm, ierr)
      if (rank == 0) then
         call record(comm, merge(da_key,nn_key,role=="da"), 0, .true., c_loc(own), size(own,kind=c_size_t)*c_sizeof(own(1,1)))
         call record(comm, merge(nn_key,da_key,role=="da"), 0, .false., c_loc(peers), size(peers,kind=c_size_t)*c_sizeof(peers(1,1)))
      end if
      call MPI_Bcast(peers, 4*npeers, MPI_INTEGER, 0, comm, ierr)
      ! Check all bounds before using peer-supplied indices in the packers.
      total = 0
      do p = 1, npeers
         y1 = peers(1,p)
         y2 = peers(2,p)
         x1 = peers(3,p)
         x2 = peers(4,p)
         if (role == "da") then
            if (y1 /= total+1 .or. y2 < y1 .or. y2 > svr_ensemble) call fail(comm, "Invalid member partition")
            total = y2
         else
            if (y1 < 1 .or. y2 < y1 .or. y2 > num_lat .or. x1 < 1 .or. x2 < x1 .or. x2 > num_lon) &
               call fail(comm, "Invalid DA tile")
            do q = 1, p-1
               if (y1 <= peers(2,q) .and. y2 >= peers(1,q) .and. x1 <= peers(4,q) .and. x2 >= peers(3,q)) &
                  call fail(comm, "Overlapping DA tiles")
            end do
            total = total + (y2-y1+1)*(x2-x1+1)
         end if
      end do
      if (total /= merge(svr_ensemble,num_lat*num_lon,role=="da")) call fail(comm, "Incomplete peer layout")
      opened = .true.
   end subroutine

   function event_key(da_to_nn, tag) result(key)
      logical, intent(in) :: da_to_nn
      integer, intent(in) :: tag
      character(len=48) :: key
      if (da_to_nn) then
         write(key, "(a,i0)") "dida/da2nn/ts", tag-6001
      else if (tag == 9002) then
         key = "dida/nn2da/init"
      else
         write(key, "(a,i0)") "dida/nn2da/ts", tag-8001
      end if
   end function

   subroutine dragon_tile(comm, tile, yst, yed, xst, xed, dnn, tag, sending)
      integer, intent(in) :: comm, yst, yed, xst, xed, dnn, tag
      logical, intent(in) :: sending
      xb_type, intent(inout) :: tile(svr_ensemble,dnn,yed-yst+1,xed-xst+1)
      xb_type, allocatable, target :: buf(:)
      integer :: p, lo, hi
      character(len=48) :: key
      call setup_layout(comm, [yst,yed,xst,xed])
      key = event_key(sending, tag)
      do p = 1, npeers
         lo = peers(1,p)
         hi = peers(2,p)
         allocate(buf((hi-lo+1)*dnn*(yed-yst+1)*(xed-xst+1)))
         if (sending) call pack_pair_tile(tile, svr_ensemble, dnn, yst, yed, xst, xed, lo, hi, buf)
         call record(comm, key, p-1, sending, c_loc(buf), size(buf,kind=c_size_t)*c_sizeof(buf(1)))
         if (.not. sending) call unpack_pair_tile(buf, tile, svr_ensemble, dnn, yed-yst+1, xed-xst+1, lo, hi)
         deallocate(buf)
      end do
      call pair_time_flush(key, sending)
      events = events + 1
   end subroutine

   subroutine dragon_shard(comm, shard, mem_st, lmem, dnn, tag, sending)
      integer, intent(in) :: comm, mem_st, lmem, dnn, tag
      logical, intent(in) :: sending
      yb_type, intent(inout) :: shard(num_lon,num_lat,dnn,lmem)
      yb_type, allocatable, target :: buf(:)
      integer :: p, y1, y2, x1, x2
      character(len=48) :: key
      call setup_layout(comm, [mem_st,mem_st+lmem-1,0,0])
      key = event_key(.not. sending, tag)
      do p = 1, npeers
         y1 = peers(1,p)
         y2 = peers(2,p)
         x1 = peers(3,p)
         x2 = peers(4,p)
         allocate(buf(lmem*dnn*(y2-y1+1)*(x2-x1+1)))
         if (sending) call pack_pair_shard(shard, dnn, lmem, x1, x2, y1, y2, buf)
         call record(comm, key, p-1, sending, c_loc(buf), size(buf,kind=c_size_t)*c_sizeof(buf(1)))
         if (.not. sending) call unpack_pair_shard(buf, shard, dnn, lmem, x1, x2, y1, y2)
         deallocate(buf)
      end do
      call pair_time_flush(key, sending)
      events = events + 1
   end subroutine

#ifdef WITH_DRAGONHPC
   subroutine dragon_probe_block(comm, sending, key, buffer)
      use iso_c_binding, only: c_float
      integer, intent(in) :: comm
      logical, intent(in) :: sending
      character(*), intent(in) :: key
      real(c_float), target, intent(inout) :: buffer(:)
      integer(c_size_t) :: nbytes
      integer(c_int) :: rc
      nbytes = size(buffer,kind=c_size_t)*c_sizeof(buffer(1))
      if (sending) then
         rc = client_put(key//c_null_char, c_loc(buffer(1)), nbytes)
      else
         rc = client_get(key//c_null_char, c_loc(buffer(1)), nbytes)
      end if
      if (rc /= 0) call fail(comm,"probe "//key)
   end subroutine
#endif

   subroutine dragon_finish(comm)
      integer, intent(in) :: comm
      if (.not. opened) call fail(comm, "No DA/NN exchanges completed")
#ifdef WITH_DRAGONHPC
      call pair_probe(comm,role=="da",dragon_probe_block)
      if (client_close() /= 0) call fail(comm, "Client close failed")
#endif
      deallocate(peers)
      opened = .false.
      print "(a,a,3(a,i0))", "[dragon] finish role=", trim(role), " rank=", rank, " events=", events, " pairs=", events*npeers
   end subroutine
end module dragon_coupler
