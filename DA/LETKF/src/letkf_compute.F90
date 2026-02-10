! Calculate the data assimilation in current process

! ens        : ensemble number
! nx, ny     : block size in a process, nx, ny horizonal
! halo       : size of halo region
! n          : number of prognostic variables
! cube_n     : letkf cube size
! overlap    : overlap of letkf cubes
! total_obs  : total observation number of a single process
! obs_list   : a structure for observation data

! Without vertical localization
subroutine letkf_compute_nooverlap(xb, axb, xa, axa, ntimes, &
   yb, dis, rdiaginv, rloc, tmp_gc, tmp_flag)
   use string
   use check_nan_mod
   use, intrinsic :: ieee_arithmetic

   ! background
   xb_type, intent(in) :: xb(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   axb_type, intent(in) :: axb(n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   axb_type, intent(out) :: axa(n, 1 - halo:nx + halo, 1 - halo:ny + halo)

   integer, intent(in) :: ntimes

   ! yb相关数组：从letkf_run传入，在cube间复用
   yb_type, intent(inout), target :: yb(ens, MAX_OBS)
   ayb_type, intent(inout), target :: dis(MAX_OBS)
   yb_type, intent(inout), target :: rdiaginv(MAX_OBS)
   yb_type, intent(inout), target :: rloc(MAX_OBS)

   ! Phase 1 临时数组：从letkf_run传入
   real(8), intent(inout) :: tmp_gc(MAX_OBS)
   integer, intent(inout) :: tmp_flag(MAX_OBS)
   ! yb       : objected observation variation
   ! ayb      : average objected observation
   ! dis      : y_o - ayb
   ! rloc     : localization function
   ! rdiaginv : observation error

   yb_type :: obslon(MAX_OBS)
   yb_type :: obslat(MAX_OBS)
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

   ! 观测数统计
   integer :: obs_count, cube_count
   integer :: local_max_obs, local_min_obs
   real(8) :: local_avg_obs
   ! 跨进程汇总（全局 max/min/avg 的均值和方差）
   integer :: nprocs, ierr_mpi, r
   real(8) :: buf_send(3)
   real(8), allocatable :: buf_recv(:, :)
   real(8) :: g_mean_max, g_mean_min, g_mean_avg
   real(8) :: g_var_max, g_var_min, g_var_avg
   real(8) :: g_max_max, g_min_max, g_max_min, g_min_min, g_max_avg, g_min_avg

   if (da_collect_matrix) then
      collect_lat_num = min(max_collect_latlon, nx)
      collect_lon_num = min(max_collect_latlon, ny)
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

   do i = 1, ny, cube_n

      si = i
      ei = i + cube_n - 1
      if (si < 1) si = 1
      if (ei > ny) ei = ny

      do j = 1, nx, cube_n

         sj = j
         ej = j + cube_n - 1
         if (sj < 1) sj = 1
         if (ej > nx) ej = nx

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

         ! call MPI_Barrier(comm_letkf, ierr)
         ! call MPI_Abort(comm_letkf, 1, ierr)
         call GPTLstart("letkf_core")
         if (precision .ge. 52) then
            !!! only once, yb will change after this call
            ! Use pointer views to avoid temporary array creation
            yb_view => yb(1:ens, 1:nobsl)
            rdiaginv_view => rdiaginv(1:nobsl)
            dis_view => dis(1:nobsl)
            rloc_view => rloc(1:nobsl)
            call letkf_core(ens, nobsl, yb_view, rdiaginv_view, &
               dis_view, rloc_view, trans, overline_w, inflation_factor, pflag, evd_mat, da_collect_matrix)
            nullify(yb_view, rdiaginv_view, dis_view, rloc_view)
         else
            print *, "calling letkf_core_mpal is unsupported"
            ! do batch_i = 1, batch_cnt
            !    nobsl_tmp = nobsl(batch_i)
            !    call letkf_core_mpal(ens, nobsl_tmp, yb(1: ens, 1: nobsl_tmp, batch_i), rdiaginv(1: nobsl_tmp, batch_i), &
            !       dis(1: nobsl_tmp, batch_i), rloc(1: nobsl_tmp, batch_i), trans(:,:,batch_i), overline_w(:,batch_i), inflation_factor, pflag)
            ! end do
            ! call letkf_core_half_batch(batch_cnt, batch_large_matrix, MAX_OBS, ens, nobsl(1:batch_cnt), yb, rdiaginv(:,1:batch_cnt), dis(:,1:batch_cnt), rloc(:,1:batch_cnt), trans(:,:,1:batch_cnt), overline_w(:,1:batch_cnt), inflation_factor, pflag)
         end if
         call GPTLstop("letkf_core")

         call GPTLstart("da_collect_matrix")
         if (da_collect_matrix) then
            ! north + west/prime: collect upper left mats
            if (at_north .and. (at_west .or. at_prime) .and. j <= collect_lat_num .and. i <= collect_lon_num) then
               evd_mats(:, :, j, i) = evd_mat(:, :)
               collect_need_output = .true.
            end if
            ! equator + west/prime: collect upper left mats
            if (at_equator .and. (at_west .or. at_prime) .and. j <= collect_lat_num .and. i <= collect_lon_num) then
               evd_mats(:, :, j, i) = evd_mat(:, :)
               collect_need_output = .true.
            end if
            ! south: collect bottom left mats
            if (at_south .and. (at_west .or. at_prime) .and. j >= (nx - collect_lat_num + 1) .and. i <= collect_lon_num) then
               evd_mats(:, :, j - (nx - collect_lat_num), i) = evd_mat(:, :)
               collect_need_output = .true.
            end if
         end if
         call GPTLstop("da_collect_matrix")

! #if (DEBUG == 1)
!          call check_nan(trans, ens, ens, "trans")
!          call check_nan(overline_w, ens, "overline_w")
! #endif

         call GPTLstart("xb_2_xa")
         call xb_2_xa(ej - sj + 1, ei - si + 1, &
            xb(:, :, sj:ej, si:ei), &
            axb(:, sj:ej, si:ei), &
            xa(:, :, sj:ej, si:ei), &
            axa(:, sj:ej, si:ei), &
            trans, overline_w)
         call GPTLstop("xb_2_xa")
      end do
   end do

   call GPTLstart("da_collect_matrix_output")
   if (da_collect_matrix) then
      if (collect_need_output) then
         open (10, &
            file='step_'//to_str(ntimes)//'_rank_'//to_str(letkf_rk)//'.bin', &
            access='direct', &
            form='unformatted', &
            status='replace', &
            recl=collect_lat_num*collect_lon_num*ens*ens*yb_size)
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
            write (desc_unit, '(A,I0)') 'lat_points: ', nx
            write (desc_unit, '(A,I0)') 'lon_points: ', ny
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

   ! 计算本进程平均观测数
   if (cube_count > 0) then
      local_avg_obs = dble(obs_count) / dble(cube_count)
   else
      local_avg_obs = 0d0
      local_min_obs = 0
   end if

#define current obs_ordered

   ! 每个进程输出自己的统计信息（一行）
   call log_notice("Obs Stats (nooverlap): "// &
      "obs_num="//to_str(current%obs_num)//", cubes="//to_str(cube_count)//", "// &
      "max="//to_str(local_max_obs)//", min="//to_str(local_min_obs)//", "// &
      "avg="//to_str(local_avg_obs, 2))

   ! 跨进程汇总：由 0 号进程计算并输出全局 max/min/avg 的均值与方差
   call MPI_Comm_size(comm_letkf, nprocs, ierr_mpi)
   buf_send(1) = dble(local_max_obs)
   buf_send(2) = dble(local_min_obs)
   buf_send(3) = local_avg_obs
   if (letkf_rk == 0) then
      allocate (buf_recv(3, nprocs))
      call MPI_Gather(buf_send, 3, MPI_REAL8, buf_recv, 3, MPI_REAL8, 0, comm_letkf, ierr_mpi)
      g_mean_max = sum(buf_recv(1, :))/dble(nprocs)
      g_mean_min = sum(buf_recv(2, :))/dble(nprocs)
      g_mean_avg = sum(buf_recv(3, :))/dble(nprocs)
      g_max_max = maxval(buf_recv(1, :))
      g_min_max = minval(buf_recv(1, :))
      g_max_min = maxval(buf_recv(2, :))
      g_min_min = minval(buf_recv(2, :))
      g_max_avg = maxval(buf_recv(3, :))
      g_min_avg = minval(buf_recv(3, :))
      g_var_max = 0d0
      g_var_min = 0d0
      g_var_avg = 0d0
      do r = 1, nprocs
         g_var_max = g_var_max + (buf_recv(1, r) - g_mean_max)**2
         g_var_min = g_var_min + (buf_recv(2, r) - g_mean_min)**2
         g_var_avg = g_var_avg + (buf_recv(3, r) - g_mean_avg)**2
      end do
      g_var_max = g_var_max/dble(nprocs)
      g_var_min = g_var_min/dble(nprocs)
      g_var_avg = g_var_avg/dble(nprocs)
      call log_notice("Obs Stats Global (nooverlap): "// &
         "max_obs max="//to_str(g_max_max, 2)//" min="//to_str(g_min_max, 2)//" mean="//to_str(g_mean_max, 2)//" var="//to_str(g_var_max, 2)//", "// &
         "min_obs max="//to_str(g_max_min, 2)//" min="//to_str(g_min_min, 2)//" mean="//to_str(g_mean_min, 2)//" var="//to_str(g_var_min, 2)//", "// &
         "avg_obs max="//to_str(g_max_avg, 2)//" min="//to_str(g_min_avg, 2)//" mean="//to_str(g_mean_avg, 2)//" var="//to_str(g_var_avg, 2))
      deallocate (buf_recv)
   else
      call MPI_Gather(buf_send, 3, MPI_REAL8, buf_send, 3, MPI_REAL8, 0, comm_letkf, ierr_mpi)
   end if

#undef current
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

   ! background
   xb_type, intent(in) :: xb(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   axb_type, intent(in) :: axb(n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   axb_type, intent(out) :: axa(n, 1 - halo:nx + halo, 1 - halo:ny + halo)

   integer, intent(in) :: ntimes

   ! yb相关数组：从letkf_run传入，在cube间复用
   yb_type, intent(inout), target :: yb(ens, MAX_OBS)
   ayb_type, intent(inout), target :: dis(MAX_OBS)
   yb_type, intent(inout), target :: rdiaginv(MAX_OBS)
   yb_type, intent(inout), target :: rloc(MAX_OBS)
   yb_type, intent(inout), target :: rloc_no_vertical(MAX_OBS)
   ayb_type, intent(inout), target :: obs_lnp(MAX_OBS)

   ! Phase 1 临时数组：从letkf_run传入
   real(8), intent(inout) :: tmp_gc(MAX_OBS)
   integer, intent(inout) :: tmp_flag(MAX_OBS)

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

   ! 观测数统计
   integer :: obs_count, cube_count
   integer :: local_max_obs, local_min_obs
   real(8) :: local_avg_obs
   ! 跨进程汇总（全局 max/min/avg 的均值和方差）
   integer :: nprocs, ierr_mpi, r
   real(8) :: buf_send(3)
   real(8), allocatable :: buf_recv(:, :)
   real(8) :: g_mean_max, g_mean_min, g_mean_avg
   real(8) :: g_var_max, g_var_min, g_var_avg
   real(8) :: g_max_max, g_min_max, g_max_min, g_min_min, g_max_avg, g_min_avg

   if (da_collect_matrix) then
      collect_lat_num = min(max_collect_latlon, nx)
      collect_lon_num = min(max_collect_latlon, ny)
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

   do i = 1, ny, cube_n

      si = i
      ei = i + cube_n - 1
      if (si < 1) si = 1
      if (ei > ny) ei = ny

      center_i = (si + ei)/2

      do j = 1, nx, cube_n

         sj = j
         ej = j + cube_n - 1
         if (sj < 1) sj = 1
         if (ej > nx) ej = nx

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

         do k = 1, nz, cube_nz

            sk = k
            ek = k + cube_nz - 1
            if (sk < 1) sk = 1
            if (ek > nz) ek = nz

            center_k = (sk + ek)/2

            call GPTLstart("vertical_localization")
            call vertical_localization(rloc_no_vertical(1:nobsl), rloc(1:nobsl), nobsl, alnp(center_k), obs_lnp(1:nobsl), center_k)
            call GPTLstop("vertical_localization")

            ! call MPI_Barrier(comm_letkf, ierr)
            ! call MPI_Abort(comm_letkf, 1, ierr)

            call GPTLstart("letkf_core")
            if (precision .ge. 52) then
               ! Use pointer views to avoid temporary array creation
               yb_view => yb(1:ens, 1:nobsl)
               rdiaginv_view => rdiaginv(1:nobsl)
               dis_view => dis(1:nobsl)
               rloc_view => rloc(1:nobsl)
               call letkf_core(ens, nobsl, yb_view, rdiaginv_view, &
                  dis_view, rloc_view, trans, overline_w, inflation_factor, pflag, evd_mat, da_collect_matrix)
               nullify(yb_view, rdiaginv_view, dis_view, rloc_view)
            else
               print *, "calling letkf_core_mpal is unsupported"
               !call letkf_core_mpal(ens, nobsl, yb(1: ens, 1: nobsl), rdiaginv(1: nobsl), &
               !dis(1: nobsl), rloc(1: nobsl), trans, overline_w, inflation_factor, pflag)
            end if
            call GPTLstop("letkf_core")

            if (da_collect_matrix .and. k == 1) then
               ! north + west/prime: collect upper left mats
               if (at_north .and. (at_west .or. at_prime) .and. j <= collect_lat_num .and. i <= collect_lon_num) then
                  evd_mats(:, :, j, i) = evd_mat(:, :)
                  collect_need_output = .true.
               end if
               ! equator + west/prime: collect upper left mats
               if (at_equator .and. (at_west .or. at_prime) .and. j <= collect_lat_num .and. i <= collect_lon_num) then
                  evd_mats(:, :, j, i) = evd_mat(:, :)
                  collect_need_output = .true.
               end if
               ! south: collect bottom left mats
               if (at_south .and. (at_west .or. at_prime) .and. j >= (nx - collect_lat_num + 1) .and. i <= collect_lon_num) then
                  evd_mats(:, :, j - (nx - collect_lat_num), i) = evd_mat(:, :)
                  collect_need_output = .true.
               end if
            end if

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

         end do

      end do
   end do

   call GPTLstart("xa_axa")
   do i = 1, ny
      do j = 1, nx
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

   if (da_collect_matrix) then
      if (collect_need_output) then
         open (10, &
            file='step_'//to_str(ntimes)//'_rank_'//to_str(letkf_rk)//'.bin', &
            access='direct', &
            form='unformatted', &
            status='replace', &
            recl=collect_lat_num*collect_lon_num*ens*ens*yb_size)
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
            write (desc_unit, '(A,I0)') 'lat_points: ', nx
            write (desc_unit, '(A,I0)') 'lon_points: ', ny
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

   ! 计算本进程平均观测数
   if (cube_count > 0) then
      local_avg_obs = dble(obs_count) / dble(cube_count)
   else
      local_avg_obs = 0d0
      local_min_obs = 0
   end if

#define current obs_ordered

   ! 每个进程输出自己的统计信息（一行）
   call log_notice("Obs Stats (nooverlap_vertical): "// &
      "obs_num="//to_str(current%obs_num)//", cubes="//to_str(cube_count)//", "// &
      "max="//to_str(local_max_obs)//", min="//to_str(local_min_obs)//", "// &
      "avg="//to_str(local_avg_obs, 2))

   ! 跨进程汇总：由 0 号进程计算并输出全局 max/min/avg 的均值与方差
   call MPI_Comm_size(comm_letkf, nprocs, ierr_mpi)
   buf_send(1) = dble(local_max_obs)
   buf_send(2) = dble(local_min_obs)
   buf_send(3) = local_avg_obs
   if (letkf_rk == 0) then
      allocate (buf_recv(3, nprocs))
      call MPI_Gather(buf_send, 3, MPI_REAL8, buf_recv, 3, MPI_REAL8, 0, comm_letkf, ierr_mpi)
      g_mean_max = sum(buf_recv(1, :))/dble(nprocs)
      g_mean_min = sum(buf_recv(2, :))/dble(nprocs)
      g_mean_avg = sum(buf_recv(3, :))/dble(nprocs)
      g_max_max = maxval(buf_recv(1, :))
      g_min_max = minval(buf_recv(1, :))
      g_max_min = maxval(buf_recv(2, :))
      g_min_min = minval(buf_recv(2, :))
      g_max_avg = maxval(buf_recv(3, :))
      g_min_avg = minval(buf_recv(3, :))
      g_var_max = 0d0
      g_var_min = 0d0
      g_var_avg = 0d0
      do r = 1, nprocs
         g_var_max = g_var_max + (buf_recv(1, r) - g_mean_max)**2
         g_var_min = g_var_min + (buf_recv(2, r) - g_mean_min)**2
         g_var_avg = g_var_avg + (buf_recv(3, r) - g_mean_avg)**2
      end do
      g_var_max = g_var_max/dble(nprocs)
      g_var_min = g_var_min/dble(nprocs)
      g_var_avg = g_var_avg/dble(nprocs)
      call log_notice("Obs Stats Global (nooverlap_vertical): "// &
         "max_obs max="//to_str(g_max_max, 2)//" min="//to_str(g_min_max, 2)//" mean="//to_str(g_mean_max, 2)//" var="//to_str(g_var_max, 2)//", "// &
         "min_obs max="//to_str(g_max_min, 2)//" min="//to_str(g_min_min, 2)//" mean="//to_str(g_mean_min, 2)//" var="//to_str(g_var_min, 2)//", "// &
         "avg_obs max="//to_str(g_max_avg, 2)//" min="//to_str(g_min_avg, 2)//" mean="//to_str(g_mean_avg, 2)//" var="//to_str(g_var_avg, 2))
      deallocate (buf_recv)
   else
      call MPI_Gather(buf_send, 3, MPI_REAL8, buf_send, 3, MPI_REAL8, 0, comm_letkf, ierr_mpi)
   end if

#undef current

end subroutine

! subroutine letkf_compute(xb, axb, xa, axa)

!     ! background
!     xb_type, intent(in) :: xb(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
!     axb_type, intent(in) :: axb(n, 1 - halo:nx + halo, 1 - halo:ny + halo)
!     ! analysis
!     xb_type, intent(out) :: xa(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
!     axb_type, intent(out) :: axa(n, 1 - halo:nx + halo, 1 - halo:ny + halo)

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
!     yb_type :: cube_count(1 - overlap/2:nx + overlap/2, 1 - overlap/2:ny + overlap/2)

!     halo_s = overlap/2

!     xa(:, :, :, :) = 0
!     axa(:, :, :) = 0
!     cube_count(:, :) = 0

!     do i = 1, ny, cube_n - overlap

!         si = i
!         ei = i + cube_n - 1
!         if (si < 1) si = 1
!         if (ei > ny) ei = ny

!         do j = 1, nx, cube_n - overlap

!             sj = j
!             ej = j + cube_n - 1
!             if (sj < 1) sj = 1
!             if (ej > nx) ej = nx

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

!     do i = 1, ny
!         do j = 1, nx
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
   xb_type, intent(in) :: xb(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   axb_type, intent(in) :: axb(n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   ! analysis
   xb_type, intent(out) :: xa(ens, n, 1 - halo:nx + halo, 1 - halo:ny + halo)
   axb_type, intent(out) :: axa(n, 1 - halo:nx + halo, 1 - halo:ny + halo)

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
         ! if ((i <= overlap .and. si .ne. 1 - halo_s) .or. (dx - i + 1 <= overlap .and. si + dx - 1 .ne. nx + halo_s)) &
         ! halo_factor = halo_factor * 2
         ! if ((j <= overlap .and. sj .ne. 1 - halo_s) .or. (dy - j + 1 <= overlap .and. sj + dy - 1 .ne. ny + halo_s)) &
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
