#include "../../prec_config.inc"

! Intersection of one DA tile and one NN member shard. Both the FE and
! Dragon transports use the same Fortran (member, level, lat, lon) order.
module pair_layout
   use iso_fortran_env, only: int64, real64, output_unit
   use coupler_config, only: num_lon, num_lat
   implicit none
   private
   public :: pack_pair_tile, unpack_pair_tile, pack_pair_shard, unpack_pair_shard
   public :: pair_time_start, pair_time_stop, pair_time_flush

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
