#include "../../prec_config.inc"

! Intersection of one DA tile and one NN member shard. Both the FE and
! Dragon transports use the same Fortran (member, level, lat, lon) order.
module pair_layout
   use coupler_config, only: num_lon, num_lat
   implicit none
   private
   public :: pack_pair_tile, unpack_pair_tile, pack_pair_shard, unpack_pair_shard
contains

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
