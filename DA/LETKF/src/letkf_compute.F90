! Calculate the data assimilation in current process

! ens        : ensemble number
! nlat, nlon : block size in a process, nlat(lat), nlon(lon) horizontal
! halo       : size of halo region
! n          : number of prognostic variables
! cube_n     : letkf cube size
! overlap    : overlap of letkf cubes
! total_obs  : total observation number of a single process
! obs_list   : a structure for observation data

#ifndef DIDA_X86
#warning "letkf_compute.F90: letkf_obs_stat_mpi_gather_log omitted (add -DDIDA_X86 for MPI obs_stat on rank0)"
#endif

#ifdef DIDA_X86
#warning "letkf_compute.F90: letkf_obs_stat_mpi_gather_log compiled (-DDIDA_X86)"
! 各 rank 上 cube 观测数统计 -> MPI_Gather -> rank0 汇总方差并 log_notice（NoVertical / Vertical 共用）
subroutine letkf_obs_stat_mpi_gather_log(stat_label, obs_count, cube_count, local_max_obs, local_min_obs)
   implicit none
   character(len=*), intent(in) :: stat_label
   integer, intent(in) :: obs_count, cube_count
   integer, intent(in) :: local_max_obs, local_min_obs

   integer :: gather_max, gather_min
   real(8) :: local_avg_obs
   integer :: nproc, ierr_mpi
   integer, allocatable :: recv_max(:), recv_min(:)
   real(8), allocatable :: recv_avg(:)
   integer :: ip
   integer :: gmax_of_max, gmin_of_max
   real(8) :: gmean_of_max, gvar_of_max, gsum_max, gsumsq_max
   integer :: gmax_of_min, gmin_of_min
   real(8) :: gmean_of_min, gvar_of_min, gsum_min, gsumsq_min
   real(8) :: gmax_of_avg, gmin_of_avg
   real(8) :: gmean_of_avg, gvar_of_avg, gsum_avg, gsumsq_avg

   gather_max = local_max_obs
   gather_min = local_min_obs
   if (cube_count > 0) then
      local_avg_obs = dble(obs_count) / dble(cube_count)
   else
      local_avg_obs = 0d0
      gather_min = 0
   end if

   call MPI_Comm_size(comm_letkf, nproc, ierr_mpi)

   if (letkf_rk == 0) then
      allocate (recv_max(nproc))
      allocate (recv_min(nproc))
      allocate (recv_avg(nproc))
   end if

   call MPI_Gather(gather_max, 1, MPI_INTEGER, recv_max, 1, MPI_INTEGER, 0, comm_letkf, ierr_mpi)
   call MPI_Gather(gather_min, 1, MPI_INTEGER, recv_min, 1, MPI_INTEGER, 0, comm_letkf, ierr_mpi)
   call MPI_Gather(local_avg_obs, 1, MPI_DOUBLE_PRECISION, recv_avg, 1, MPI_DOUBLE_PRECISION, 0, comm_letkf, ierr_mpi)

   if (letkf_rk == 0) then
      gmax_of_max = recv_max(1)
      gmin_of_max = recv_max(1)
      gsum_max = 0d0
      gsumsq_max = 0d0
      do ip = 1, nproc
         if (recv_max(ip) > gmax_of_max) gmax_of_max = recv_max(ip)
         if (recv_max(ip) < gmin_of_max) gmin_of_max = recv_max(ip)
         gsum_max = gsum_max + dble(recv_max(ip))
         gsumsq_max = gsumsq_max + dble(recv_max(ip))**2
      end do
      gmean_of_max = gsum_max / dble(nproc)
      gvar_of_max = gsumsq_max / dble(nproc) - gmean_of_max**2

      gmax_of_min = recv_min(1)
      gmin_of_min = recv_min(1)
      gsum_min = 0d0
      gsumsq_min = 0d0
      do ip = 1, nproc
         if (recv_min(ip) > gmax_of_min) gmax_of_min = recv_min(ip)
         if (recv_min(ip) < gmin_of_min) gmin_of_min = recv_min(ip)
         gsum_min = gsum_min + dble(recv_min(ip))
         gsumsq_min = gsumsq_min + dble(recv_min(ip))**2
      end do
      gmean_of_min = gsum_min / dble(nproc)
      gvar_of_min = gsumsq_min / dble(nproc) - gmean_of_min**2

      gmax_of_avg = recv_avg(1)
      gmin_of_avg = recv_avg(1)
      gsum_avg = 0d0
      gsumsq_avg = 0d0
      do ip = 1, nproc
         if (recv_avg(ip) > gmax_of_avg) gmax_of_avg = recv_avg(ip)
         if (recv_avg(ip) < gmin_of_avg) gmin_of_avg = recv_avg(ip)
         gsum_avg = gsum_avg + recv_avg(ip)
         gsumsq_avg = gsumsq_avg + recv_avg(ip)**2
      end do
      gmean_of_avg = gsum_avg / dble(nproc)
      gvar_of_avg = gsumsq_avg / dble(nproc) - gmean_of_avg**2

      call log_notice_root("["//trim(stat_label)//"] obs_stat" // &
         " max_obs(max=" // to_str(gmax_of_max) // " min=" // to_str(gmin_of_max) // " var=" // to_str(gvar_of_max, 8) // ")" // &
         " min_obs(max=" // to_str(gmax_of_min) // " min=" // to_str(gmin_of_min) // " var=" // to_str(gvar_of_min, 8) // ")" // &
         " avg_obs(max=" // to_str(gmax_of_avg, 8) // " min=" // to_str(gmin_of_avg, 8) // " var=" // to_str(gvar_of_avg, 8) // ")")

      deallocate (recv_max)
      deallocate (recv_min)
      deallocate (recv_avg)
   end if
end subroutine letkf_obs_stat_mpi_gather_log
#endif

subroutine letkf_log_progress(progress_label, processed_count, total_count, next_progress_mark)
   use string
   use flogger
   implicit none
   character(len=*), intent(in) :: progress_label
   integer, intent(in) :: processed_count, total_count
   integer, intent(inout) :: next_progress_mark
   integer :: progress_pct

   if (letkf_rk /= 0) return
   if (total_count <= 0) return

   do while (next_progress_mark <= 100 .and. processed_count*100 >= total_count*next_progress_mark)
      progress_pct = min(100, next_progress_mark)
      call log_notice_root("[letkf_compute] ["//trim(progress_label)//"] progress " // &
         to_str(progress_pct) // "% (" // to_str(processed_count) // "/" // to_str(total_count) // ")")
      next_progress_mark = next_progress_mark + 10
   end do
end subroutine letkf_log_progress

! Without vertical localization
subroutine letkf_compute_nooverlap(xb, axb, xa, axa, ntimes, &
   yb, dis, rdiaginv, rloc, tmp_gc, tmp_flag)
   use string
   use flogger
   use check_nan_mod
   use, intrinsic :: ieee_arithmetic

   ! background
   xb_type, intent(in) :: xb(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   axb_type, intent(in) :: axb(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   axb_type, intent(out) :: axa(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)

   integer, intent(in) :: ntimes

   ! yb相关数组：从letkf_run传入，在cube间复用
   yb_type, intent(inout), target :: yb(ens, MAX_OBS)
   ayb_type, intent(inout), target :: dis(MAX_OBS)
   yb_type, intent(inout), target :: rdiaginv(MAX_OBS)
   yb_type, intent(inout), target :: rloc(MAX_OBS)

   ! Phase 1 临时数组：从letkf_run传入，大小 >= obs_ordered%obs_num
   real(8), intent(inout) :: tmp_gc(:)
   integer, intent(inout) :: tmp_flag(:)
   ! yb       : objected observation variation
   ! ayb      : average objected observation
   ! dis      : y_o - ayb
   ! rloc     : localization function
   ! rdiaginv : observation error

   integer :: oi, oj, ok, ol, ovars, bi
   yb_type :: r8tmp

   ! Phase 1 输出数组：栈上分配，cube间复用
   integer :: valid_indices(MAX_OBS)
   real(8) :: valid_gc(MAX_OBS)
   integer :: valid_count

   ! result of letkf_core
   yb_type :: trans(ens, ens)
   yb_type  :: overline_w(ens)

   ! Pointer views to avoid temporary arrays
   yb_type, pointer :: yb_view(:,:)
   ayb_type, pointer :: dis_view(:)
   yb_type, pointer :: rdiaginv_view(:)
   yb_type, pointer :: rloc_view(:)

   ! number of observations of current cube
   integer :: nobsl

   ! number of observations of current horizonal position
   integer :: nobsl_h

   ! for error calc
   logical :: calc_again

   integer :: i, j
   ! cube start index and end index
   integer :: si, sj, ei, ej

   integer :: rk
#if (DEBUG == 1)
   integer :: debugi, debugj
   integer :: pflag
#endif
   logical :: debug_print

   integer, parameter :: max_collect_latlon = 3
   integer :: collect_lat_num, collect_lon_num
   logical :: at_north, at_south, at_equator
   logical :: at_west, at_prime
   logical :: collect_need_output
   yb_type :: evd_mat(ens, ens)
   ! yb_type, allocatable, dimension(:, :) :: evd_mat
   yb_type, allocatable, dimension(:, :, :, :) :: evd_mats
   integer :: desc_unit = 101
   integer :: ierr
   character(len=256) :: desc_file
   integer(8) :: collect_recl

   ! 观测数统计
   integer :: obs_count, cube_count
   integer :: local_max_obs, local_min_obs
   integer :: global_max_obs, global_min_obs
   real(8) :: global_avg_obs
   integer :: total_cube_count, next_progress_mark
   ! 观测数为0的格点坐标（用于结束打印）
   integer :: max_cubes, num_zero, idx
   integer, allocatable :: zero_i(:), zero_j(:)
   character(len=65536) :: msg_n0
   integer :: i_block_start, j_block_start
   integer :: block_ei_h, block_ej_h
   integer :: next_i_block, next_j_block
   logical :: block_cached

   if (da_collect_matrix) then
      collect_lat_num = min(max_collect_latlon, nlat)
      collect_lon_num = min(max_collect_latlon, nlon)
      ! allocate (evd_mat(ens, ens))
      allocate (evd_mats(ens, ens, collect_lat_num, collect_lon_num))

      at_north = (global_bx == 1)
      at_equator = (global_bx == (global_nx/2))
      at_south = (global_bx == global_nx)
      at_west = (global_by == 1)
      at_prime = (global_by == (global_ny/2))
      collect_need_output = .false.
   end if

   pflag = 0
   debug_print = .true.
   ! call MPI_COMM_RANK(comm_letkf, rk, ierr)

   ! 初始化观测数统计
   obs_count = 0
   cube_count = 0
   local_max_obs = 0
   local_min_obs = huge(local_min_obs)
   max_cubes = nlon*nlat
   total_cube_count = max_cubes
   next_progress_mark = 10
   allocate (zero_i(max_cubes), zero_j(max_cubes))
   num_zero = 0

   i_block_start = 1
   do while (i_block_start <= nlon)
      block_ei_h = min(i_block_start + lon_block - 1, nlon)
      j_block_start = 1
      do while (j_block_start <= nlat)
         block_ej_h = min(j_block_start + lat_block - 1, nlat)
         block_cached = .false.

         i = i_block_start
         do while (i <= block_ei_h .and. i <= nlon)
            si = i
            ei = i + block_ei_h - 1
            if (si < 1) si = 1
            if (ei > nlon) ei = nlon

            j = j_block_start
            do while (j <= block_ej_h .and. j <= nlat)
               sj = j
               ej = j + block_ej_h - 1
               if (sj < 1) sj = 1
               if (ej > nlat) ej = nlat

               ! if (letkf_rk == 3) then
               !   print *, "rank 3 processing cube i,j:", i, j
               ! end if
               ! Phase 1: OpenMP并行筛选，获取局地化半径内的观测index和gc
               call GPTLstart("get_obs_in_local")
               call get_obs_in_local(sj, si, ej, ei, valid_count, valid_indices, valid_gc, tmp_gc, tmp_flag)
               call GPTLstop("get_obs_in_local")

               ! Phase 2: OpenMP并行数据访存
               call GPTLstart("gen_yb_dis")
               call gen_yb_dis(valid_count, valid_indices, valid_gc, nobsl, yb, dis, rdiaginv, rloc)
               call GPTLstop("gen_yb_dis")

               ! 统计观测数
               cube_count = cube_count + 1
               obs_count = obs_count + nobsl
               if (nobsl > local_max_obs) local_max_obs = nobsl
               if (nobsl < local_min_obs) local_min_obs = nobsl
               call letkf_log_progress("NoVertical", cube_count, total_cube_count, next_progress_mark)

               if (nobsl > 0) then
                  ! 有观测：block 内首个有观测 cube 计算，后续复用
                  if (.not. block_cached) then
                     call GPTLstart("letkf_core")
                     if (precision .ge. 52) then
                        yb_view => yb(1:ens, 1:nobsl)
                        rdiaginv_view => rdiaginv(1:nobsl)
                        dis_view => dis(1:nobsl)
                        rloc_view => rloc(1:nobsl)
                        call letkf_core(ens, nobsl, yb_view, rdiaginv_view, &
                           dis_view, rloc_view, trans, overline_w, inflation_factor, pflag, evd_mat, da_collect_matrix)
                        nullify(yb_view, rdiaginv_view, dis_view, rloc_view)
                     else
                        print *, "calling letkf_core_mpal is unsupported"
                     end if
                     call GPTLstop("letkf_core")
                     block_cached = .true.
                  end if

                  call GPTLstart("da_collect_matrix")
                  if (da_collect_matrix) then
                     if (at_north .and. (at_west .or. at_prime) .and. j <= collect_lat_num .and. i <= collect_lon_num) then
                        evd_mats(:, :, j, i) = evd_mat(:, :)
                        collect_need_output = .true.
                     end if
                     if (at_equator .and. (at_west .or. at_prime) .and. j <= collect_lat_num .and. i <= collect_lon_num) then
                        evd_mats(:, :, j, i) = evd_mat(:, :)
                        collect_need_output = .true.
                     end if
                     if (at_south .and. (at_west .or. at_prime) .and. j >= (nlat - collect_lat_num + 1) .and. i <= collect_lon_num) then
                        evd_mats(:, :, j - (nlat - collect_lat_num), i) = evd_mat(:, :)
                        collect_need_output = .true.
                     end if
                  end if
                  call GPTLstop("da_collect_matrix")

                  call GPTLstart("xb_2_xa")
                  call xb_2_xa(ej - sj + 1, ei - si + 1, &
                     xb(:, :, sj:ej, si:ei), &
                     axb(:, sj:ej, si:ei), &
                     xa(:, :, sj:ej, si:ei), &
                     axa(:, sj:ej, si:ei), &
                     trans, overline_w)
                  call GPTLstop("xb_2_xa")
               else
                  ! nobsl=0：若 block 内已有可复用结果则复用，否则分析=背景
                  if (block_cached) then
                     call GPTLstart("xb_2_xa")
                     call xb_2_xa(ej - sj + 1, ei - si + 1, &
                        xb(:, :, sj:ej, si:ei), &
                        axb(:, sj:ej, si:ei), &
                        xa(:, :, sj:ej, si:ei), &
                        axa(:, sj:ej, si:ei), &
                        trans, overline_w)
                     call GPTLstop("xb_2_xa")
                  else
                     num_zero = num_zero + 1
                     zero_i(num_zero) = i
                     zero_j(num_zero) = j
                     xa(:, :, sj:ej, si:ei) = xb(:, :, sj:ej, si:ei)
                     axa(:, sj:ej, si:ei) = axb(:, sj:ej, si:ei)
                  end if
               end if
               j = j + 1
            end do
            i = i + 1
         end do
         next_j_block = j_block_start + lat_block
         j_block_start = next_j_block
      end do
      next_i_block = i_block_start + lon_block
      i_block_start = next_i_block
   end do

   ! 各进程结束后打印观测数为0的格点坐标（拼成一行）
   msg_n0 = ""
   do idx = 1, num_zero
      if (idx > 1) msg_n0 = trim(msg_n0) // ","
      msg_n0 = trim(msg_n0) // "(" // to_str(zero_i(idx)) // "," // to_str(zero_j(idx)) // ")"
   end do
   call log_notice("[letkf_compute] [NoVertical] rank " // to_str(letkf_rk) // " nobsl=0 cubes " // to_str(num_zero) // ": " // trim(msg_n0))
   deallocate (zero_i, zero_j)

   call GPTLstart("da_collect_matrix_output")
   if (da_collect_matrix) then
      if (collect_need_output) then
         collect_recl = int(collect_lat_num, 8) * int(collect_lon_num, 8) * &
            int(ens, 8) * int(ens, 8) * int(yb_size, 8)
         open (10, &
            file='step_'//to_str(ntimes)//'_rank_'//to_str(letkf_rk)//'.bin', &
            access='direct', &
            form='unformatted', &
            status='replace', &
            recl=collect_recl)
         write (10, rec=1) evd_mats
         close (10)

         desc_file = 'step_'//to_str(ntimes)//'_rank_'//to_str(letkf_rk)//'_desc.txt'
         open (desc_unit, file=desc_file, status='replace', action='write', iostat=ierr)
         if (ierr /= 0) then
            print *, 'Error opening description file: ', desc_file
         else
            write (desc_unit, '(A,I0)') 'rank: ', letkf_rk
            write (desc_unit, '(A,I0)') 'yb_size: ', yb_size
            write (desc_unit, '(A,I0)') 'ens: ', ens
            write (desc_unit, '(A,I0)') 'lat_points: ', nlat
            write (desc_unit, '(A,I0)') 'lon_points: ', nlon
            write (desc_unit, '(A,I0)') 'collect latitude num: ', collect_lat_num
            write (desc_unit, '(A,I0)') 'collect longitude num: ', collect_lon_num
            write (desc_unit, '(A,1X,L1)') 'at north:', at_north
            write (desc_unit, '(A,1X,L1)') 'at south:', at_south
            write (desc_unit, '(A,1X,L1)') 'at equator:', at_equator
            write (desc_unit, '(A,1X,L1)') 'at west:', at_west
            write (desc_unit, '(A,1X,L1)') 'at prime:', at_prime
            close (desc_unit)
         end if
      end if
      ! deallocate (evd_mat)
      deallocate (evd_mats)
   end if

#ifdef DIDA_X86
   call letkf_obs_stat_mpi_gather_log("NoVertical", obs_count, cube_count, local_max_obs, local_min_obs)
#endif

   call GPTLstop("da_collect_matrix_output")
end subroutine

! use trans and overline_w to get analysis from background
subroutine xb_2_xa(dy, dx, xb, axb, xa, axa, trans, overline_w)

   !cube size
   integer, intent(in) :: dy, dx

   ! background
   xb_type, intent(in) :: xb(ens, n, 1:dy, 1:dx)
   axb_type, intent(in) :: axb(n, 1:dy, 1:dx)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1:dy, 1:dx)
   axb_type, intent(out) :: axa(n, 1:dy, 1:dx)

   yb_type, intent(in) :: trans(ens, ens)
   yb_type, intent(in) :: overline_w(ens)

   integer :: i, j, k, m, var, ens_num, debugi

   pointer(xb_ptr, xb_matrix)
   pointer(xa_ptr, xa_matrix)

   xb_type :: xb_matrix(ens, n*dy*dx)
   xb_type :: xa_matrix(ens, n*dy*dx)

   if (kind(xb) == kind(trans)) then

      xb_ptr = loc(xb(1, 1, 1, 1))
      xa_ptr = loc(xa(1, 1, 1, 1))

      m = dx*dy*n

      if (yb_size == 8) then
         call dgemm('t', 'n', ens, m, ens, 1.d0, trans, ens, &
            xb_matrix, ens, 0.d0, xa_matrix, ens)
      else
         call sgemm('t', 'n', ens, m, ens, 1.e0, trans, ens, &
            xb_matrix, ens, 0.e0, xa_matrix, ens)
      end if
      do i = 1, dx
         do j = 1, dy
            do var = 1, n
               xa(:, var, j, i) = xa(:, var, j, i) + axb(var, j, i)
            end do
         end do
      end do
   else
      do i = 1, dx
         do j = 1, dy
            do var = 1, n
               do ens_num = 1, ens
                  xa(ens_num, var, j, i) = axb(var, j, i) + dot_product(xb(1:ens, var, j, i), trans(1:ens, ens_num))
               end do
            end do
         end do
      end do
   end if
   do i = 1, dx
      do j = 1, dy
         do var = 1, n
            axa(var, j, i) = 0
            do ens_num = 1, ens
               axa(var, j, i) = axa(var, j, i) + xa(ens_num, var, j, i)
            end do
            axa(var, j, i) = axa(var, j, i)/ens
            do ens_num = 1, ens
               xa(ens_num, var, j, i) = xa(ens_num, var, j, i) - axa(var, j, i)
            end do
         end do
      end do
   end do

end subroutine

! With vertical localization
subroutine letkf_compute_nooverlap_vertical(xb, axb, xa, axa, ntimes, &
   yb, dis, rdiaginv, rloc, rloc_no_vertical, obs_lnp, tmp_gc, tmp_flag)
   use string
   use flogger

   ! background
   xb_type, intent(in) :: xb(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   axb_type, intent(in) :: axb(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   axb_type, intent(out) :: axa(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)

   integer, intent(in) :: ntimes

   ! yb相关数组：从letkf_run传入，在cube间复用
   yb_type, intent(inout), target :: yb(ens, MAX_OBS)
   ayb_type, intent(inout), target :: dis(MAX_OBS)
   yb_type, intent(inout), target :: rdiaginv(MAX_OBS)
   yb_type, intent(inout), target :: rloc(MAX_OBS)
   yb_type, intent(inout), target :: rloc_no_vertical(MAX_OBS)
   ayb_type, intent(inout), target :: obs_lnp(MAX_OBS)

   ! Phase 1 临时数组：从letkf_run传入，大小 >= obs_ordered%obs_num
   real(8), intent(inout) :: tmp_gc(:)
   integer, intent(inout) :: tmp_flag(:)

   ! yb       : objected observation variation
   ! ayb      : average objected observation
   ! dis      : y_o - ayb
   ! rloc     : localization function
   ! rdiaginv : observation error
   integer :: oi, oj, ok, ol, ovars
   yb_type :: r8tmp

   ! Phase 1 输出数组：栈上分配，cube间复用
   integer :: valid_indices(MAX_OBS)
   real(8) :: valid_gc(MAX_OBS)
   integer :: valid_count

   ayb_type :: alnp(nz)

   ! result of letkf_core
   yb_type :: trans(ens, ens)
   yb_type  :: overline_w(ens)

   !yb_type, allocatable, dimension(:, :) :: yb_tmp

   ! Pointer views to avoid temporary arrays
   yb_type, pointer :: yb_view(:,:)
   ayb_type, pointer :: dis_view(:)
   yb_type, pointer :: rdiaginv_view(:)
   yb_type, pointer :: rloc_view(:)

   ! number of observations of current cube
   integer :: nobsl

   ! number of observations of current horizonal position
   integer :: nobsl_h

   integer :: i, j, k
   ! cube start index and end index
   integer :: si, sj, ei, ej, sk, ek

   integer :: var_iter, k_iter, ens_iter

   integer :: center_i, center_j, center_k

   integer :: dx, dy
   integer :: ni, nj, nk, ens_num, var_pos

   integer :: pflag
   integer :: debug_size

   integer, parameter :: max_collect_latlon = 3
   integer :: collect_lat_num, collect_lon_num
   logical :: at_north, at_south, at_equator
   logical :: at_west, at_prime
   logical :: collect_need_output
   yb_type :: evd_mat(ens, ens)
   ! yb_type, allocatable, dimension(:, :) :: evd_mat
   yb_type, allocatable, dimension(:, :, :, :) :: evd_mats
   integer :: desc_unit = 101
   integer :: ierr
   character(len=256) :: desc_file
   integer(8) :: collect_recl

   ! 观测数统计
   integer :: obs_count, cube_count
   integer :: local_max_obs, local_min_obs
   integer :: global_max_obs, global_min_obs
   real(8) :: global_avg_obs
   integer :: total_cube_count_v, total_vert_count, processed_vert_count, next_progress_mark_v
   ! 观测数为0的格点坐标（用于结束打印）
   integer :: max_cubes_v, num_zero_v, idx_v
   integer, allocatable :: zero_i_v(:), zero_j_v(:)
   character(len=65536) :: msg_n0_v
   integer :: i_block_start_v, j_block_start_v
   integer :: block_ei_v, block_ej_v
   integer :: next_i_block_v, next_j_block_v
   integer :: n_vert_blocks, k_block_idx
   logical, allocatable :: block_cached_k(:)
   integer :: ii, jj

   if (da_collect_matrix) then
      collect_lat_num = min(max_collect_latlon, nlat)
      collect_lon_num = min(max_collect_latlon, nlon)
      ! allocate (evd_mat(ens, ens))
      allocate (evd_mats(ens, ens, collect_lat_num, collect_lon_num))

      at_north = (global_bx == 1)
      at_equator = (global_bx == (global_nx/2))
      at_south = (global_bx == global_nx)
      at_west = (global_by == 1)
      at_prime = (global_by == (global_ny/2))
      collect_need_output = .false.
   end if

   ! 初始化观测数统计
   obs_count = 0
   cube_count = 0
   local_max_obs = 0
   local_min_obs = huge(local_min_obs)
   max_cubes_v = nlon*nlat
   total_cube_count_v = max_cubes_v
   total_vert_count = total_cube_count_v*((nz - 1)/cube_nz + 1)
   processed_vert_count = 0
   next_progress_mark_v = 10
   n_vert_blocks = ((nz - 1)/cube_nz + 1)
   allocate (zero_i_v(max_cubes_v), zero_j_v(max_cubes_v))
   allocate (block_cached_k(n_vert_blocks))
   num_zero_v = 0

   i_block_start_v = 1
   do while (i_block_start_v <= nlon)
      block_ei_v = min(i_block_start_v + lon_block - 1, nlon)
      j_block_start_v = 1
      do while (j_block_start_v <= nlat)
         block_ej_v = min(j_block_start_v + lat_block - 1, nlat)
         block_cached_k(:) = .false.

         i = i_block_start_v
         do while (i <= block_ei_v .and. i <= nlon)

            si = i
            ei = i + lon_block - 1
            if (si < 1) si = 1
            if (ei > nlon) ei = nlon

            center_i = (si + ei)/2

            j = j_block_start_v
            do while (j <= block_ej_v .and. j <= nlat)

               sj = j
               ej = j + lat_block - 1
               if (sj < 1) sj = 1
               if (ej > nlat) ej = nlat

               center_j = (sj + ej)/2

               ! Phase 1: OpenMP并行筛选，替代原 get_yb_nobsl
               call GPTLstart("get_obs_in_local")
               call get_obs_in_local(sj, si, ej, ei, valid_count, valid_indices, valid_gc, tmp_gc, tmp_flag)
               nobsl = valid_count * obs_ordered%obs_nz * obs_ordered%obs_nvar
               call GPTLstop("get_obs_in_local")

               ! Phase 2: OpenMP并行数据访存
               call GPTLstart("gen_yb_dis_vertical+ps2alnp")
               call gen_yb_dis_vertical(valid_count, valid_indices, valid_gc, nobsl, yb, dis, rdiaginv, rloc_no_vertical, obs_lnp)
               !----------- zzz   2026.01.13 in c2 ----------
               !TODO:
               !ps_indx 由ps_pos传参而来，但是ps_pos仍然是TODO状态，且被赋值成0，为了防止混淆，将ps_indx的传参位置改为1，之后再行修正
               !这个是风险配置，请一定要修改
               !call ps2alnp(axb(1, center_j, center_i), alnp(1:nz))
               !TODO：
               !修改了obs_make中的函数，不需要第一个传参了
               call ps2alnp(alnp(1:nz))
               !call ps2alnp(axb(ps_indx, center_j, center_i), alnp(1:nz))
               !---------------  end  ------------------------
               call GPTLstop("gen_yb_dis_vertical+ps2alnp")

               ! 统计观测数（在垂直循环外统计，每个水平cube统计一次）
               cube_count = cube_count + 1
               obs_count = obs_count + nobsl
               if (nobsl > local_max_obs) local_max_obs = nobsl
               if (nobsl < local_min_obs) local_min_obs = nobsl

               if (nobsl > 0) then
                  do k = 1, nz, cube_nz

                     sk = k
                     ek = k + cube_nz - 1
                     if (sk < 1) sk = 1
                     if (ek > nz) ek = nz

                     center_k = (sk + ek)/2
                     k_block_idx = ((k - 1)/cube_nz + 1)

                     if (.not. block_cached_k(k_block_idx)) then
                        call GPTLstart("vertical_localization")
                        call vertical_localization(rloc_no_vertical(1:nobsl), rloc(1:nobsl), nobsl, alnp(center_k), obs_lnp(1:nobsl), center_k)
                        call GPTLstop("vertical_localization")

                        call GPTLstart("letkf_core")
                        if (precision .ge. 52) then
                           yb_view => yb(1:ens, 1:nobsl)
                           rdiaginv_view => rdiaginv(1:nobsl)
                           dis_view => dis(1:nobsl)
                           rloc_view => rloc(1:nobsl)
                           call letkf_core(ens, nobsl, yb_view, rdiaginv_view, &
                              dis_view, rloc_view, trans, overline_w, inflation_factor, pflag, evd_mat, da_collect_matrix)
                           nullify(yb_view, rdiaginv_view, dis_view, rloc_view)
                        else
                           print *, "calling letkf_core_mpal is unsupported"
                        end if
                        call GPTLstop("letkf_core")
                        block_cached_k(k_block_idx) = .true.
                        do ii = i_block_start_v, block_ei_v
                           si = ii
                           ei = ii + lon_block - 1
                           if (si < 1) si = 1
                           if (ei > nlon) ei = nlon
                           do jj = j_block_start_v, block_ej_v
                              sj = jj
                              ej = jj + lat_block - 1
                              if (sj < 1) sj = 1
                              if (ej > nlat) ej = nlat

                              call GPTLstart("da_collect_matrix")
                              if (da_collect_matrix .and. k == 1) then
                                 if (at_north .and. (at_west .or. at_prime) .and. jj <= collect_lat_num .and. ii <= collect_lon_num) then
                                    evd_mats(:, :, jj, ii) = evd_mat(:, :)
                                    collect_need_output = .true.
                                 end if
                                 if (at_equator .and. (at_west .or. at_prime) .and. jj <= collect_lat_num .and. ii <= collect_lon_num) then
                                    evd_mats(:, :, jj, ii) = evd_mat(:, :)
                                    collect_need_output = .true.
                                 end if
                                 if (at_south .and. (at_west .or. at_prime) .and. jj >= (nlat - collect_lat_num + 1) .and. ii <= collect_lon_num) then
                                    evd_mats(:, :, jj - (nlat - collect_lat_num), ii) = evd_mat(:, :)
                                    collect_need_output = .true.
                                 end if
                              end if
                              call GPTLstop("da_collect_matrix")

                              call GPTLstart("xb2xa")
                              do var_iter = 1, n_var
                                 if (da_var_lev(var_iter) == 1) then
                                    if (ek .eq. nz) then
                                       var_pos = da_var_start(var_iter)
                                       do ni = si, ei
                                          do nj = sj, ej
                                             do ens_num = 1, ens
                                                xa(ens_num, var_pos, nj, ni) = axb(var_pos, nj, ni) + dot_product(xb(1:ens, var_pos, nj, ni), trans(1:ens, ens_num))
                                             end do
                                          end do
                                       end do
                                    end if
                                 else
                                    do ni = si, ei
                                       do nj = sj, ej
                                          do nk = da_var_start(var_iter) + sk - 1, &
                                             da_var_start(var_iter) + ek - 1
                                             do ens_num = 1, ens
                                                xa(ens_num, nk, nj, ni) = axb(nk, nj, ni) + dot_product(xb(1:ens, nk, nj, ni), trans(1:ens, ens_num))
                                             end do
                                          end do
                                       end do
                                    end do
                                 end if
                              end do
                              call GPTLstop("xb2xa")

                              processed_vert_count = processed_vert_count + 1
                              call letkf_log_progress("Vertical", processed_vert_count, total_vert_count, next_progress_mark_v)
                           end do
                        end do
                     end if
                  end do
               end if

               j = j + 1
            end do

            i = i + 1
         end do

         do k = 1, nz, cube_nz
            sk = k
            ek = k + cube_nz - 1
            if (sk < 1) sk = 1
            if (ek > nz) ek = nz
            k_block_idx = ((k - 1)/cube_nz + 1)
            if (.not. block_cached_k(k_block_idx)) then
               do ii = i_block_start_v, block_ei_v
                  si = ii
                  ei = ii + lon_block - 1
                  if (si < 1) si = 1
                  if (ei > nlon) ei = nlon
                  do jj = j_block_start_v, block_ej_v
                     sj = jj
                     ej = jj + lat_block - 1
                     if (sj < 1) sj = 1
                     if (ej > nlat) ej = nlat

                     call GPTLstart("xb2xa")
                     do var_iter = 1, n_var
                        if (da_var_lev(var_iter) == 1) then
                           if (ek .eq. nz) then
                              var_pos = da_var_start(var_iter)
                              xa(1:ens, var_pos, sj:ej, si:ei) = xb(1:ens, var_pos, sj:ej, si:ei)
                           end if
                        else
                           xa(1:ens, da_var_start(var_iter) + sk - 1:da_var_start(var_iter) + ek - 1, sj:ej, si:ei) = &
                              xb(1:ens, da_var_start(var_iter) + sk - 1:da_var_start(var_iter) + ek - 1, sj:ej, si:ei)
                        end if
                     end do
                     call GPTLstop("xb2xa")

                     processed_vert_count = processed_vert_count + 1
                     call letkf_log_progress("Vertical", processed_vert_count, total_vert_count, next_progress_mark_v)
                  end do
               end do
            end if
         end do

         if (.not. any(block_cached_k)) then
            do ii = i_block_start_v, block_ei_v
               do jj = j_block_start_v, block_ej_v
                  num_zero_v = num_zero_v + 1
                  zero_i_v(num_zero_v) = ii
                  zero_j_v(num_zero_v) = jj
               end do
            end do
         end if

         next_j_block_v = j_block_start_v + lat_block
         j_block_start_v = next_j_block_v
      end do

      next_i_block_v = i_block_start_v + lon_block
      i_block_start_v = next_i_block_v
   end do

   ! 各进程结束后打印观测数为0的格点坐标（拼成一行）
   msg_n0_v = ""
   do idx_v = 1, num_zero_v
      if (idx_v > 1) msg_n0_v = trim(msg_n0_v) // ","
      msg_n0_v = trim(msg_n0_v) // "(" // to_str(zero_i_v(idx_v)) // "," // to_str(zero_j_v(idx_v)) // ")"
   end do
   call log_notice("[letkf_compute] [Vertical] rank " // to_str(letkf_rk) // " nobsl=0 cubes " // to_str(num_zero_v) // ": " // trim(msg_n0_v))
   deallocate (zero_i_v, zero_j_v)
   deallocate (block_cached_k)

   call GPTLstart("xa_axa")
   do i = 1, nlon
      do j = 1, nlat
         do var_iter = 1, n
            axa(var_iter, j, i) = 0
            do ens_num = 1, ens
               axa(var_iter, j, i) = axa(var_iter, j, i) + xa(ens_num, var_iter, j, i)
            end do
            axa(var_iter, j, i) = axa(var_iter, j, i)/ens
            do ens_num = 1, ens
               xa(ens_num, var_iter, j, i) = xa(ens_num, var_iter, j, i) - axa(var_iter, j, i)
            end do
         end do
      end do
   end do
   call GPTLstop("xa_axa")

   call GPTLstart("da_collect_matrix_output")
   if (da_collect_matrix) then
      if (collect_need_output) then
         collect_recl = int(collect_lat_num, 8) * int(collect_lon_num, 8) * &
            int(ens, 8) * int(ens, 8) * int(yb_size, 8)
         open (10, &
            file='step_'//to_str(ntimes)//'_rank_'//to_str(letkf_rk)//'.bin', &
            access='direct', &
            form='unformatted', &
            status='replace', &
            recl=collect_recl)
         write (10, rec=1) evd_mats
         close (10)

         desc_file = 'step_'//to_str(ntimes)//'_rank_'//to_str(letkf_rk)//'_desc.txt'
         open (desc_unit, file=desc_file, status='replace', action='write', iostat=ierr)
         if (ierr /= 0) then
            print *, 'Error opening description file: ', desc_file
         else
            write (desc_unit, '(A,I0)') 'rank: ', letkf_rk
            write (desc_unit, '(A,I0)') 'yb_size: ', yb_size
            write (desc_unit, '(A,I0)') 'ens: ', ens
            write (desc_unit, '(A,I0)') 'lat_points: ', nlat
            write (desc_unit, '(A,I0)') 'lon_points: ', nlon
            write (desc_unit, '(A,I0)') 'collect latitude num: ', collect_lat_num
            write (desc_unit, '(A,I0)') 'collect longitude num: ', collect_lon_num
            write (desc_unit, '(A,1X,L1)') 'at north:', at_north
            write (desc_unit, '(A,1X,L1)') 'at south:', at_south
            write (desc_unit, '(A,1X,L1)') 'at equator:', at_equator
            write (desc_unit, '(A,1X,L1)') 'at west:', at_west
            write (desc_unit, '(A,1X,L1)') 'at prime:', at_prime
            close (desc_unit)
         end if
      end if
      ! deallocate (evd_mat)
      deallocate (evd_mats)
   end if

#ifdef DIDA_X86
   call letkf_obs_stat_mpi_gather_log("Vertical", obs_count, cube_count, local_max_obs, local_min_obs)
#endif

   call GPTLstop("da_collect_matrix_output")
end subroutine

! subroutine letkf_compute(xb, axb, xa, axa)

!     ! background
!     xb_type, intent(in) :: xb(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
!     axb_type, intent(in) :: axb(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
!     ! analysis
!     xb_type, intent(out) :: xa(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
!     axb_type, intent(out) :: axa(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)

!     ! halo region for overlapped cubes
!     integer :: halo_s

!     ! yb       : objected observation variation
!     ! ayb      : average objected observation
!     ! dis      : y_o - ayb
!     ! rloc     : localization function
!     ! rdiaginv : observation error
!     yb_type  :: yb(ens, MAX_OBS)
!     ayb_type :: ayb(MAX_OBS)
!     ayb_type :: dis(MAX_OBS)
!     yb_type  :: rloc(MAX_OBS)
!     yb_type  :: rdiaginv(MAX_OBS)

!     ! result of letkf_core
!     yb_type :: trans(ens, ens)
!     yb_type :: overline_w(ens)
!     yb_type :: evd_mat(ens, ens)

!     ! number of observations of current cube
!     integer :: nobsl

!     ! number of observations of current horizonal position
!     integer :: nobsl_h

!     integer :: i, j, k

!     ! loop for a single cube
!     integer :: ii, jj
!     ! cube start index and end index
!     integer :: si, sj, ei, ej

!     ! handle overlap of cubes
!     yb_type :: cube_count(1 - overlap/2:nlat + overlap/2, 1 - overlap/2:nlon + overlap/2)

!     halo_s = overlap/2

!     xa(:, :, :, :) = 0
!     axa(:, :, :) = 0
!     cube_count(:, :) = 0

!     do i = 1, nlon, cube_n - overlap

!         si = i
!         ei = i + cube_n - 1
!         if (si < 1) si = 1
!         if (ei > nlon) ei = nlon

!         do j = 1, nlat, cube_n - overlap

!             sj = j
!             ej = j + cube_n - 1
!             if (sj < 1) sj = 1
!             if (ej > nlat) ej = nlat

!             ! sk = 1
!             ! ek = nz

!             call gen_yb_dis(sj, si, ej, ei, nobsl, yb, dis, rdiaginv, rloc)

!             call letkf_core(ens, nobsl, yb(1:ens, 1:nobsl), rdiaginv(1:nobsl), &
!                             dis(1:nobsl), rloc(1:nobsl), trans, overline_w, inflation_factor, evd_mat)

!             ! call xb_2_xa(ej-sj+1, ei-si+1, &
!             ! xb(:, :, sj:ej, si:ei), &
!             ! axb(:, sj:ej, si:ei), &
!             ! xa(:, :, sj:ej, si:ei), &
!             ! axa(:, sj:ej, si:ei), &
!             ! trans, overline_w)

!             call xb_add2_xa(ej - sj + 1, ei - si + 1, ej, ei, &
!                             xb(:, :, sj:ej, si:ei), &
!                             axb(:, sj:ej, si:ei), &
!                             xa(:, :, sj:ej, si:ei), &
!                             axa(:, sj:ej, si:ei), &
!                             trans, overline_w)

!             do ii = si, ei
!                 do jj = sj, ej
!                     cube_count(jj, ii) = cube_count(jj, ii) + 1
!                 end do
!             end do
!         end do
!     end do

!     do i = 1, nlon
!         do j = 1, nlat
!             xa(:, :, j, i) = xa(:, :, j, i)/cube_count(j, i)
!             axa(:, j, i) = axa(:, j, i)/cube_count(j, i)
!             !if (pid == 0 .and. mod(j, 10) == 0 .and. mod(i, 10) == 0) print *, pid, axa(1, j, i), j, i
!         end do
!     end do
! end subroutine

subroutine xb_2_xa_batch(batch, si_array, ei_array, sj_array, ej_array, xb, axb, xa, axa, trans, overline_w)

   ! number of batches
   integer :: batch
   ! cube size
   integer, dimension(batch), intent(in) :: si_array, ei_array, sj_array, ej_array

   ! background
   xb_type, intent(in) :: xb(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   axb_type, intent(in) :: axb(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
   axb_type, intent(out) :: axa(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)

   yb_type, intent(in) :: trans(ens, ens, batch)
   yb_type, intent(in) :: overline_w(ens, batch)

   integer :: i, j, k, var, ens_num, batch_i

   ! character(1), allocatable, dimension(:) :: transa_array
   ! character(1), allocatable, dimension(:) :: transb_array
   ! integer, allocatable, dimension(:) :: m_array, n_array, k_array
   ! integer, allocatable, dimension(:) :: lda_array, ldb_array, ldc_array
   ! allocatable, dimension(:) :: alpha_array, beta_array
   ! integer(8), allocatable, dimension(:) :: a_array, b_array, c_array
   ! integer, allocatable, dimension(:) :: group_size

   ! allocate(transa_array(batch), transb_array(batch))
   ! allocate(m_array(batch), n_array(batch), k_array(batch))
   ! allocate(lda_array(batch), ldb_array(batch), ldc_array(batch))
   ! allocate(alpha_array(batch), beta_array(batch))
   ! allocate(a_array(batch), b_array(batch), c_array(batch))
   ! allocate(group_size(batch))

   if (kind(xb) == kind(trans)) then
      ! transa_array = [('t', batch_i = 1, batch)]
      ! transb_array = [('n', batch_i = 1, batch)]
      ! m_array = [(ens, batch_i = 1, batch)]
      ! n_array = [((ej_array(batch_i)-sj_array(batch_i)+1)*(ei_array(batch_i)-si_array(batch_i)+1)*n, batch_i = 1, batch)]
      ! k_array = [(ens, batch_i = 1, batch)]
      ! a_array = [(LOC(trans(:,:,batch_i)), batch_i = 1, batch)]
      ! lda_array = [(ens, batch_i = 1, batch)]
      ! b_array = [(LOC(xb(:,:,sj_array(batch_i), si_array(batch_i))), batch_i = 1, batch)]
      ! ldb_array = [(ens, batch_i = 1, batch)]
      ! c_array = [(LOC(xa(:,:,sj_array(batch_i), si_array(batch_i))), batch_i = 1, batch)]
      ! ldc_array = [(ens, batch_i = 1, batch)]
      ! group_size = [(1, batch_i = 1, batch)]
      ! if (yb_size == 8) then
      !     alpha_array = [(1.d0, batch_i = 1, batch)]
      !     beta_array = [(0.d0, batch_i = 1, batch)]
      !     call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
      ! else
      !     alpha_array = [(1.e0, batch_i = 1, batch)]
      !     beta_array = [(0.e0, batch_i = 1, batch)]
      !     call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
      ! end if
      do batch_i = 1, batch
         if (yb_size == 8) then
            call dgemm('t', 'n', ens, (ej_array(batch_i)-sj_array(batch_i)+1)*(ei_array(batch_i)-si_array(batch_i)+1)*n, ens, 1.d0, trans(:,:,batch_i), ens, &
               xb(:, :, sj_array(batch_i), si_array(batch_i)), ens, 0.d0, xa(:, :, sj_array(batch_i), si_array(batch_i)), ens)
         else
            call sgemm('t', 'n', ens, (ej_array(batch_i)-sj_array(batch_i)+1)*(ei_array(batch_i)-si_array(batch_i)+1)*n, ens, 1.e0, trans(:,:,batch_i), ens, &
               xb(:, :, sj_array(batch_i), si_array(batch_i)), ens, 0.e0, xa(:, :, sj_array(batch_i), si_array(batch_i)), ens)
         end if
      end do
      do batch_i = 1, batch
         do i = si_array(batch_i), ei_array(batch_i)
            do j = sj_array(batch_i), ej_array(batch_i)
               do var = 1, n
                  xa(:, var, j, i) = xa(:, var, j, i) + axb(var, j, i)
               end do
            end do
         end do
      end do
   else
      do batch_i = 1, batch
         do i = si_array(batch_i), ei_array(batch_i)
            do j = sj_array(batch_i), ej_array(batch_i)
               do var = 1, n
                  do ens_num = 1, ens
                     xa(ens_num, var, j, i) = axb(var, j, i) + dot_product(xb(1:ens, var, j, i), trans(1:ens, ens_num, batch_i))
                  end do
               end do
            end do
         end do
      end do
   end if
   do batch_i = 1, batch
      do i = si_array(batch_i), ei_array(batch_i)
         do j = sj_array(batch_i), ej_array(batch_i)
            do var = 1, n
               axa(var, j, i) = 0
               do ens_num = 1, ens
                  axa(var, j, i) = axa(var, j, i) + xa(ens_num, var, j, i)
               end do
               axa(var, j, i) = axa(var, j, i)/ens
               do ens_num = 1, ens
                  xa(ens_num, var, j, i) = xa(ens_num, var, j, i) - axa(var, j, i)
               end do
            end do
         end do
      end do
   end do

   ! deallocate(transa_array, transb_array)
   ! deallocate(m_array, n_array, k_array)
   ! deallocate(lda_array, ldb_array, ldc_array)
   ! deallocate(alpha_array, beta_array)
   ! deallocate(a_array, b_array, c_array)
   ! deallocate(group_size)

end subroutine

! use trans and overline_w to get analysis from background
subroutine xb_add2_xa(dy, dx, sj, si, xb, axb, xa, axa, trans, overline_w)

   !cube size
   integer, intent(in) :: dy, dx

   !cube position
   integer, intent(in) :: si, sj

   ! background
   xb_type, intent(in) :: xb(ens, n, 1:dy, 1:dx)
   axb_type, intent(in) :: axb(n, 1:dy, 1:dx)
   ! analysis
   xb_type, intent(inout) :: xa(ens, n, 1:dy, 1:dx)
   axb_type, intent(inout) :: axa(n, 1:dy, 1:dx)

   xb_type  :: dist(ens)
   axb_type :: mean
   ! integer :: halo_s
   ! yb_type :: halo_factor

   yb_type, intent(in) :: trans(ens, ens)
   yb_type, intent(in) :: overline_w(ens)

   integer :: i, j, var, ens_num

   !halo_s = overlap / 2

   do i = 1, dx
      do j = 1, dy
         ! halo_factor = 1
         ! if ((i <= overlap .and. si .ne. 1 - halo_s) .or. (dx - i + 1 <= overlap .and. si + dx - 1 .ne. nlat + halo_s)) &
         ! halo_factor = halo_factor * 2
         ! if ((j <= overlap .and. sj .ne. 1 - halo_s) .or. (dy - j + 1 <= overlap .and. sj + dy - 1 .ne. nlon + halo_s)) &
         ! halo_factor = halo_factor * 2
         do var = 1, n
            mean = 0
            do ens_num = 1, ens
               dist(ens_num) = axb(var, j, i) + dot_product(xb(1:ens, var, j, i), trans(1:ens, ens_num))
               ! dist(ens_num) = dist(ens_num) / halo_factor
               mean = mean + dist(ens_num)
            end do
            mean = mean/ens
            axa(var, j, i) = axa(var, j, i) + mean
            do ens_num = 1, ens
               xa(ens_num, var, j, i) = xa(ens_num, var, j, i) + dist(ens_num) - mean
            end do
         end do
      end do
   end do

end subroutine
