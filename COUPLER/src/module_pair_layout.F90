#include "../../prec_config.inc"

! Intersection of one DA tile and one NN member shard. Both the FE and
! Dragon transports use the same Fortran (member, level, lat, lon) order.
module pair_layout
   use iso_fortran_env, only: int64, real64, output_unit
   use coupler_config, only: num_lon, num_lat
   implicit none
   private
   public :: pack_pair_tile, unpack_pair_tile, pack_pair_shard, unpack_pair_shard
   public :: pair_time_start, pair_time_stop, pair_time_flush, pair_probe

   ! One sequential stream per rank. Save the timestamps in memory so rank
   ! log I/O stays outside the 16 peer calls. The clock is local to a host.
   type pair_sample
      integer(int64) :: begin_tick, end_tick, nbytes
      integer :: src, dst
   end type
   type(pair_sample), save :: samples(16)
   integer, save :: used = 0
   integer(int64), save :: rate = -1_int64, begin_tick

contains

   ! The probe runs after the last application exchange, never in a timed
   ! DIDA coupling window. Each side has a separate 16-rank communicator.
   subroutine pair_probe(comm, is_da, exchange_block)
      use mpi
      use iso_c_binding, only: c_float
      integer, intent(in) :: comm
      logical, intent(in) :: is_da
      interface
         subroutine exchange_block(comm, sending, key, buffer)
            use iso_c_binding, only: c_float
            integer, intent(in) :: comm
            logical, intent(in) :: sending
            character(*), intent(in) :: key
            real(c_float), target, intent(inout) :: buffer(:)
         end subroutine
      end interface
      integer, parameter :: levels(5) = [1, 2, 4, 8, 16], count = 64*32*69
      integer :: me, world, ierr, stage, trial, k, i, j, v, code, step, status
      integer(int64) :: hz, tx0, tx1, rx0, rx1
      real(c_float), allocatable :: tx(:,:), rx(:,:)
      real(c_float) :: token(1)
      character(8) :: order
      character(96) :: putkey(16), getkey(16), key
      character(5) :: outgoing, incoming
      call get_environment_variable("DIDA_P2P_SWEEP", order, status=status)
      if (status == 1 .or. order == "off") return
      call MPI_Comm_size(comm, world, ierr)
      call MPI_Comm_rank(comm, me, ierr)
      call system_clock(count_rate=hz)
      if (status /= 0 .or. (order /= "up" .and. order /= "down") .or. world /= 16 .or. hz <= 0) then
         call MPI_Abort(comm, 87, ierr)
      end if
      outgoing = merge("da2nn","nn2da",is_da)
      incoming = merge("nn2da","da2nn",is_da)
      allocate(tx(count,16),rx(count,16))
      do stage = 1, size(levels)
         k = levels(merge(stage,6-stage,order=="up"))
         do trial = 0, 2
            step = 3*(stage-1)+trial
            if (me < k) then
               do j = 1, k
                  write(putkey(j),'(3a,i0,a,i0,a,i0,a,i0)') "dida/", outgoing, "/bench", k, "/t", trial, &
                     "/s", me, "/d", j-1
                  write(getkey(j),'(3a,i0,a,i0,a,i0,a,i0)') "dida/", incoming, "/bench", k, "/t", trial, &
                     "/s", j-1, "/d", me
                  ! Each message has a unique base and a nonconstant exact FP32 payload.
                  code = ((step*2+merge(0,1,is_da))*16+me)*16 + j-1
                  do i = 1, count
                     tx(i,j) = real(code*2048 + mod(i,2048), c_float)
                  end do
               end do
               rx(:,1:k) = -1.0_c_float
            end if
            ! NN announces readiness only after the preceding exchange has drained.
            call ready(step)
            if (me < k) then
               if (is_da) then
                  call send_all()
               else
                  call receive_all()
               end if
            end if
            call MPI_Barrier(comm, ierr)
            if (me < k) then
               if (is_da) then
                  call receive_all()
               else
                  call send_all()
               end if
               do j = 1, k
                  code = ((step*2+merge(1,0,is_da))*16+j-1)*16 + me
                  do i = 1, count
                     v = code*2048 + mod(i,2048)
                     if (transfer(rx(i,j),0) /= transfer(real(v,c_float),0)) then
                        write(output_unit,*) "[p2p-error] bad payload ",trim(getkey(j)),i
                        flush(output_unit)
                        call MPI_Abort(comm, 89, ierr)
                     end if
                  end do
               end do
               write(output_unit,'(a,4(1x,i0),4(1x,f0.9),a)') "[p2p-probe]", k, trial, me, count*4, &
                  real(tx0,real64)/hz,real(tx1,real64)/hz,real(rx0,real64)/hz,real(rx1,real64)/hz," ok"
               flush(output_unit)
            end if
         end do
      end do
      call ready(15)
      write(output_unit,'(a,1x,a,1x,i0)') "[p2p-done]",trim(order),me
      flush(output_unit)
      deallocate(tx,rx)
   contains
      subroutine ready(seq)
         integer, intent(in) :: seq
         call MPI_Barrier(comm, ierr)
         if (me == 0) then
            write(key,'(a,i0,a)') "dida/nn2da/ready",seq,"/s0/d0"
            token(1) = real(merge(-1,seq,is_da), c_float)
            call exchange_block(comm,.not.is_da,trim(key),token)
            if (token(1) /= real(seq,c_float)) call MPI_Abort(comm,88,ierr)
         end if
         call MPI_Barrier(comm, ierr)
      end subroutine
      subroutine send_all()
         integer :: p
         call system_clock(count=tx0)
         do p = 1,k
            call exchange_block(comm,.true.,trim(putkey(p)),tx(:,p))
         end do
         call system_clock(count=tx1)
      end subroutine
      subroutine receive_all()
         integer :: p
         call system_clock(count=rx0)
         do p = 1,k
            call exchange_block(comm,.false.,trim(getkey(p)),rx(:,p))
         end do
         call system_clock(count=rx1)
      end subroutine
   end subroutine pair_probe

   subroutine pair_time_start()
      character(8) :: setting
      integer :: status
      if (rate < 0) then
         call get_environment_variable("DIDA_PAIR_TIMING", setting, status=status)
         rate = 0
         if (status == 0 .and. setting == "1") then
            call system_clock(count_rate=rate)
            if (rate <= 0) error stop "DIDA_PAIR_TIMING needs a monotonic clock"
         end if
      end if
      if (rate > 0) call system_clock(count=begin_tick)
   end subroutine pair_time_start

   subroutine pair_time_stop(prefix, sending, me, peer, nbytes)
      character(*), intent(in) :: prefix
      logical, intent(in) :: sending
      integer, intent(in) :: me, peer
      integer(int64), intent(in) :: nbytes
      integer(int64) :: end_tick
      if (rate <= 0) return
      call system_clock(count=end_tick)
      used = used + 1
      samples(used) = pair_sample(begin_tick, end_tick, nbytes, merge(me, peer, sending), merge(peer, me, sending))
      if (used == size(samples)) call pair_time_flush(prefix, sending)
   end subroutine pair_time_stop

   subroutine pair_time_flush(prefix, sending)
      character(*), intent(in) :: prefix
      logical, intent(in) :: sending
      integer :: i, k
      character(len(prefix)) :: key
      if (used == 0) return
      ! Older FE prefixes can contain blanks from formatted timestep integers.
      k = 0
      do i = 1, len_trim(prefix)
         if (prefix(i:i) == " ") cycle
         k = k + 1
         key(k:k) = prefix(i:i)
      end do
      do i = 1, used
         associate (s => samples(i))
            write(output_unit, '(a,1x,a,1x,2a,i0,a,i0,1x,i0,2(1x,f0.9))') &
               "[pair-time]", merge("P","G",sending), key(:k), "/s", s%src, "/d", s%dst, s%nbytes, &
               real(s%begin_tick,real64)/rate, real(s%end_tick,real64)/rate
         end associate
      end do
      flush(output_unit)
      used = 0
   end subroutine pair_time_flush

   subroutine pack_pair_tile(tile, nmem, dnn, yst, yed, xst, xed, mem_st, mem_ed, buf)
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
   end subroutine pack_pair_tile

   subroutine unpack_pair_tile(buf, tile, nmem, dnn, yl, xl, mem_st, mem_ed)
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
   end subroutine unpack_pair_tile

   subroutine pack_pair_shard(shard, dnn, lmem, xst, xed, yst, yed, buf)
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
   end subroutine pack_pair_shard

   subroutine unpack_pair_shard(buf, shard, dnn, lmem, xst, xed, yst, yed)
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
   end subroutine unpack_pair_shard

end module pair_layout
