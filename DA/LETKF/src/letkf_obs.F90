#if (yb_size == 8)
#define YB_MPI_TYPE MPI_REAL8
#endif
#if (yb_size == 4)
#define YB_MPI_TYPE MPI_REAL4
#endif

#if (ayb_size == 8)
#define AYB_MPI_TYPE MPI_REAL8
#endif
#if (ayb_size == 4)
#define AYB_MPI_TYPE MPI_REAL4
#endif

! generate observation structure
subroutine gen_obs_struct(ntimes, xb, axb)

   integer,  intent(in) :: ntimes
   xb_type,  intent(in) :: xb(ens, n, 1-halo:nlat+halo, 1-halo:nlon+halo)
   axb_type, intent(in) :: axb(n, 1-halo:nlat+halo, 1-halo:nlon+halo)
   
   !!!----- zzz新建临时数组，避免传参切片内存 -----
   
   xb_type  :: xb22(ens, n, 2, 2)
   axb_type :: axb22(n, 2, 2)

   !!!------- end 2026.01.13  c2--------------

   integer :: i, j, k
   integer :: nv, nl, ens_num

   real(8) :: t_lat, t_lon

   integer :: tx, ty
   real(8) :: ax, ay

   ! ayb_type :: xb_ph(ens, nz+1)
   ayb_type :: sum_y

   integer :: obs_vid(n_var)

   integer :: lats, late, lons, lone

   integer :: debug_size

   integer :: ierr

#define self obs_lc(0)%obs_data(i, 0)

   call GPTLstart("gen_obs_struct_alloc_read")
   do i = 1, obs_type_num
      if (if_regular) then
         call pro_info_get_indx(global_bx, global_by, lats, late, lons, lone)
         if (ntimes == 0) then
            call allocate_obslist_regular(lats, late, lons, lone, &
               ntimes, obs_type_list(i), self)
         end if
      else
         if (ntimes == 0) then
            call allocate_obslist(grid_lat(1), grid_lat(nlat+1), &
               grid_lon(1), grid_lon(nlon+1), ntimes, obs_type_list(i), self)
         end if
      endif

      ! print *, "LETKFhaha", pid, self%obs_num
      ! print *, "LETKFhaha", pid, grid_lat(1), grid_lat(nlat+1), &
      ! grid_lon(1), grid_lon(nlon+1)
#if (DEBUG_PRINT == 1)
      call mpi_barrier(comm_letkf, ierr)
      ! call log_notice("allocate obs struct done")
#endif
   
      if (if_regular) then
         call read_obs_regular(ntimes, lats, late, lons, lone, comm_letkf, &
            self)
!print *, "qsm", lats, late, lons, lone, self%obs_type, self%obs_num, self%obs_nz, self%obs_nvar,&
!         self%obs_varname, self%lat(1), self%lon(1), self%ph(:,1), "yo", self%dis_yo(:,:,1), "rinv", self%obs_rinv(:,:,1)
      else
         call read_obs(ntimes, grid_lat(1), grid_lat(nlat+1), &
            grid_lon(1), grid_lon(nlon+1), self)
      endif

#if (DEBUG_PRINT == 1)
      call mpi_barrier(comm_letkf, ierr)
      ! call log_notice("obs read from redis done!")
#endif
   

! #if (DEBUG == 1)
!       if (pid == 0) call check_nan(self%dis_yo, self%obs_nvar, self%obs_nz, self%obs_num, "dis_yo after redis")
! #endif

      !if (pid == 0) print *, "LETKFhaha", self%ph(1,1), self%dis_yo(:,1,1),  self%obs_rinv(1,1,1)
   end do
   call GPTLstop("gen_obs_struct_alloc_read")


   call GPTLstart("gen_obs_struct_interp")
   do i = 1, obs_type_num

      ! find obs_vid
      obs_vid = 0
      do k = 1, n_var
         do j = 1, self%obs_nvar
            if (trim(da_var_list(k)) .eq. trim(self%obs_varname(j))) then
               obs_vid(j) = k
            end if
            !if (pid == 0) print *, "LETKF haha", pid, da_var_list(k), self%obs_varname(j)
         end do
      end do
#if (DEBUG == 1)
      do j = 1, self%obs_nvar
         if (obs_vid(j) == 0) then
            call log_error("observation variable name mismatching!")
         end if
      end do
#endif

! #ifndef DIDA_SW
!       !$omp parallel do private(j, t_lat, t_lon, tx, ty, ax, ay, xb22, axb22)
! #endif
      do j = 1, self%obs_num

         ! interpolation
         t_lat = self%lat(j)
         t_lon = self%lon(j)

         !if (pid == 0) print *, t_lat, t_lon

         call find_obs_grid(t_lat, t_lon, tx, ty, ax, ay)

         !print *, 'interpolate debug ', tx, ty, ax, ay

         ! TODO: modified
         ! call ps2ph_3d_interp(xb(1:ens, ps_indx, tx-1:tx, ty-1:ty), axb(ps_indx, tx-1:tx, ty-1:ty), xb_ph, ax, ay)

         ! if (pid == 0) then
         !     print *, "txty", tx, ty
         !     print *, xb(1, 1, tx-1:tx, ty-1:ty)
         ! end if

         !!!----- zzz新建临时数组，避免传参切片内存 -----

         xb22  = xb(1:ens, 1:n, tx-1:tx, ty-1:ty) 
         axb22 = axb(1:n,   tx-1:tx,     ty-1:ty)

         !!!------- end 2026.01.13  c2--------------
         
         !zzz ---------修正函数--------- 2026.01.13  c2

         call obs_interpolation_3d_2(xb22, &
         axb22, da_lev_phs(1:nz+1), self, obs_vid, j, ax, ay)

         ! call obs_interpolation_3d_2(xb(1:ens, 1:n, tx-1:tx, ty-1:ty), &
         !    axb(1:n, tx-1:tx, ty-1:ty), da_lev_phs(1:nz+1), self, obs_vid, j, ax, ay)
         !!!-------- end 2026.01.13  c2 --------------



! #if (DEBUG == 1)
!          if (pid == 0) call check_nan(self%pro_yb(:, :, :, j), ens, self%obs_nvar, self%obs_nz, "pro_yb after interpolation")
! #endif

      end do
! #ifndef DIDA_SW
!       !$omp end parallel do
! #endif

   end do
   call GPTLstop("gen_obs_struct_interp")

   call GPTLstart("gen_obs_struct_demean")
   do i = 1, obs_type_num
! #ifndef DIDA_SW
!       !$omp parallel do collapse(3) private(j, nl, nv, ens_num, sum_y)
! #endif
      do j = 1, self%obs_num
         do nl = 1, self%obs_nz
            do nv = 1, self%obs_nvar
               !print *, "obs_vid(nv)=", obs_vid(nv),",obs pt lat=",self%lat(j),",lon=",self%lon(j),",ph=", self%ph(nl,j),",obs value=", self%dis_yo(nv,nl,j),",obs_rinv=",self%obs_rinv(nv,nl,j),",projection=",self%pro_yb(:,nv,nl,j)
               sum_y = sum(self%pro_yb(1:ens, nv, nl, j)) / ens
               self%dis_yo(nv, nl, j) = self%dis_yo(nv, nl, j) - sum_y
               self%pro_yb(1:ens, nv, nl, j) = self%pro_yb(1:ens, nv, nl, j) - sum_y
            end do
         end do
      end do
! #ifndef DIDA_SW
!       !$omp end parallel do
! #endif
   end do
   call GPTLstop("gen_obs_struct_demean")

! #if (DEBUG == 1)
!    call check_nan(self%dis_yo, self%obs_nvar, self%obs_nz, self%obs_num, "dis_yo after obs processing")
!    call check_nan(self%pro_yb, ens, self%obs_nvar, self%obs_nz, self%obs_num, "pro_yb after obs processing")
! #endif

   call MPI_Comm_rank(comm_letkf, letkf_rk, ierr)

   do i = 1, obs_type_num
      obs_ordered%obs_nz = self%obs_nz
      obs_ordered%obs_nvar = self%obs_nvar
      obs_ordered%obs_num = 0
   end do

   ! do i = 1, obs_type_num
   !    print *, "letkf_obs_debug ", letkf_rk, self%dis_yo(1,1,1), self%pro_yb(1,1,1,1), self%obs_num

   !    open(10, file='debug_'//to_str(letkf_rk)//'.txt', form='formatted', status='replace')
   !    write(10,*) self%obs_nvar, self%obs_nz, self%obs_num
   !    do j = 1, self%obs_num
   !       write(10,*) self%lat(j), self%lon(j)
   !    end do
   !    close(10)

   !    debug_size = 8 * self%obs_nvar * self%obs_nz * self%obs_num
   !    open(10, file='disyo_'//to_str(letkf_rk)//'.bin', access='direct', form='unformatted', status='replace', recl=debug_size)
   !    write(10,rec=1) self%dis_yo
   !    close(10)

   !    debug_size = 8 * self%obs_nvar * self%obs_nz * self%obs_num
   !    open(10, file='obsr_'//to_str(letkf_rk)//'.bin', access='direct', form='unformatted', status='replace', recl=debug_size)
   !    write(10,rec=1) self%obs_rinv
   !    close(10)


   !    debug_size = 8 * self%obs_nvar * self%obs_nz * self%obs_num * ens
   !    open(10, file='proyb_'//to_str(letkf_rk)//'.bin', access='direct', form='unformatted', status='replace', recl=debug_size)
   !    write(10,rec=1) self%pro_yb
   !    close(10)
   ! end do



#undef self

end subroutine

! find four grid points corresponding to obs node
! tx/ty: grid index
! ax/ay: interpolation
subroutine find_obs_grid(lat, lon, tx, ty, ax, ay)

   use pro_info, only : grid_lat, grid_lon

   real(8), intent(in) :: lat, lon
   integer, intent(out) :: tx, ty
   real(8), intent(out) :: ax, ay

   real(8) :: dlat, dlon

   integer :: i, j

   tx = 0
   do i = 1, nlat + 1
      if (grid_lat(i) <= lat) then
         tx = i
         exit
      end if
   end do
#if (DEBUG == 1)
   if (tx == 0 .or. grid_lat(tx) < lat) then
      print *, pid, "lat", tx, grid_lat(tx), lat
      print *, pid, "grid_lat", grid_lat(1: nlat+1)
      call log_error("Outside interpolation!")
   endif
#endif

   ty = 0
   do j = 1, nlon + 1
      if (grid_lon(j) >= lon) then
         ty = j
         exit
      end if
   end do
#if (DEBUG == 1)
   if (ty == 0 .or. grid_lon(ty) < lon) then
      print *, pid, "lon", ty, grid_lon(ty), lon
      print *, pid, "grid_lon", grid_lon(1: nlon+1)
      call log_error("Outside interpolation!")
   endif
#endif

   if (tx > 1) then
      dlat = grid_lat(tx-1) - grid_lat(tx)
      ax = (lat - grid_lat(tx)) / dlat
   else
      ax = 0d0
   end if

   if (ty > 1) then
      dlon = grid_lon(ty) - grid_lon(ty-1)
      ay = (dlon - lon + grid_lon(ty-1)) / dlon
   else
      ay = 0d0
   end if

   !print *,"lat=",lat,",lon=",lon,",tx=",tx,",ty=",ty,",ax=",ax,",ay=",ay, &
   !   ",grid_lat(tx-1)=",grid_lat(tx-1),",dlat=",dlat,",dlon=",dlon,"grid_lon(ty-1)=",grid_lon(ty-1)

end subroutine

! observation communication
subroutine comm_obs_data(ntimes)

   integer,  intent(in) :: ntimes

   integer :: ti, tj, tk
   integer :: tx, ty
   integer :: i, j, k, oi

   integer :: total_requests
   integer :: neighbour_id

   integer :: send_size
   integer :: recv_size

   integer :: ierr
   integer :: requests, id
   integer :: igroup, ns, ifield, nfield
   integer, allocatable, dimension(:) :: request
   integer, allocatable, dimension(:, :) :: status
   integer :: lats_n, late_n, lons_n, lone_n
   integer :: n_neigh_dbg, n_comm_neigh_dbg
   integer, allocatable :: neigh_sort(:), comm_neigh_sort(:), comm_neigh_obs_cnt(:)
   integer :: ns2, itmp, show_n, obs_cnt_sum
   logical :: has_obs_neigh
   character(len=12000) :: line_buf
   character(len=32) :: id_buf
   logical :: skip_obs_num_run
   integer :: dup_sel, idup, uio
   integer :: ios
   character(len=1024) :: obs_dump_base, fbin, dump_root, obs_dir, obs_hier_dir
   integer :: id_mk
   integer :: site_id_w, site_id_ne, letkf_np
   integer :: kchk, nchk, nzchk, nvchk
   integer :: magic_r, k_read, vert_i4, ens_r, ntyp_r
   logical :: has_local_obs, has_need
   real(8), allocatable :: t_lat(:), t_lon(:)
   real(8), allocatable :: t_rinv(:,:,:)
   real(8), allocatable :: t_ph(:,:)
   ayb_type, allocatable :: t_dis(:,:,:)
   yb_type, allocatable :: t_pro(:,:,:,:)

   if (vert_dist .gt. 0) then
      ! 2(send/recv) * 6(lat + lon + pro_yb + dis_yo + obs_rinv + ph) * obs_type_num
      total_requests = 0
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            total_requests = total_requests + 2 * 6 * obs_type_num
         end do
      end do
   else
      ! 2(send/recv) * 5(lat + lon + pro_yb + dis_yo + obs_rinv) * obs_type_num
      total_requests = 0
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            total_requests = total_requests + 2 * 5 * obs_type_num
         end do
      end do
   end if

   allocate(request(total_requests))
   allocate(status(mpi_status_size, total_requests))

   call GPTLstart("barrier_in_comm_obs_data")
   call begin_log_and_timing(TID_LBAR_IN_COMM_OBS)
   call MPI_Barrier(comm_letkf, ierr)
   call end_log_and_timing(TID_LBAR_IN_COMM_OBS)
   call GPTLstop("barrier_in_comm_obs_data")

   call GPTLstart("obs num comm")
   call begin_log_and_timing(TID_COMM_OBS_NUM_MPI)

   ! 全局一次：邻居 (i,j) 链接表；skip 时再在此填本地邻居 obs_num
   if (.not. neighbor_info_recorded) then
      n_obs_comm_links = 0
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            if (i == 0 .and. j == 0) cycle
            n_obs_comm_links = n_obs_comm_links + 1
         end do
      end do
      allocate (obs_comm_li(n_obs_comm_links))
      allocate (obs_comm_lj(n_obs_comm_links))
      ns = 0
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            if (i == 0 .and. j == 0) cycle
            ns = ns + 1
            obs_comm_li(ns) = i
            obs_comm_lj(ns) = j
         end do
      end do
      neighbor_info_recorded = .true.
   end if

   if (if_regular .and. (da_skip_obs_num_comm .or. da_write_obs)) then
      call log_notice_root("[letkf_obs] SKIP obs_num_comm: da_obs_comm_ngroup="//to_str(da_obs_comm_ngroup)// &
      " n_neighbor_links="//to_str(n_obs_comm_links)//" (group key mod(letkf_rk+neighbour_id,N))")
      requests = 0
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            if (i == 0 .and. j == 0) cycle
            call pro_info_get_indx(global_bx + i, mod(global_by + j - 1 + global_ny, global_ny) + 1, &
                  lats_n, late_n, lons_n, lone_n)
            do k = 1, obs_type_num
               call regular_obs_num_for_bounds(lats_n, late_n, lons_n, lone_n, obs_lc(i)%obs_data(k, j)%obs_num)
            end do
         end do
      end do
   else
      call log_notice_root("[letkf_obs] PERFORM obs_num_comm: da_obs_comm_ngroup="//to_str(da_obs_comm_ngroup)// &
      " n_neighbor_links="//to_str(n_obs_comm_links)//" (group key mod(letkf_rk+neighbour_id,N))")

      do igroup = 0, da_obs_comm_ngroup - 1
         requests = 0
         do ns = 1, n_obs_comm_links
            i = obs_comm_li(ns)
            j = obs_comm_lj(ns)
            neighbour_id = obs_lc(i)%nid(j)
            if (mod(letkf_rk + neighbour_id, da_obs_comm_ngroup) /= igroup) cycle
            do k = 1, obs_type_num
               requests = requests + 1
               call mpi_irecv(obs_lc(i)%obs_data(k, j)%obs_num, 1, &
                  MPI_INTEGER, neighbour_id, k, comm_letkf, &
                  request(requests), ierr)
            end do
         end do

         do ns = 1, n_obs_comm_links
            i = obs_comm_li(ns)
            j = obs_comm_lj(ns)
            neighbour_id = obs_lc(i)%nid(j)
            if (mod(letkf_rk + neighbour_id, da_obs_comm_ngroup) /= igroup) cycle
            do k = 1, obs_type_num
               call mpi_send(obs_lc(0)%obs_data(k, 0)%obs_num, 1, &
                  MPI_INTEGER, neighbour_id, k, comm_letkf, ierr)
            end do
         end do

         if (requests > 0) then
            call mpi_waitall(requests, request(1:requests), status(:, 1:requests), ierr)
         end if
         call MPI_Barrier(comm_letkf, ierr)
      end do
   end if
   
   call end_log_and_timing(TID_COMM_OBS_NUM_MPI)
   call GPTLstop("obs num comm")

   ! if (ntimes == 0) then
   !    n_neigh_dbg = 0
   !    do i = -north_n, south_n
   !       do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
   !          if (i == 0 .and. j == 0) cycle
   !          n_neigh_dbg = n_neigh_dbg + 1
   !       end do
   !    end do

   !    allocate (neigh_sort(n_neigh_dbg))
   !    allocate (comm_neigh_sort(n_neigh_dbg))
   !    allocate (comm_neigh_obs_cnt(n_neigh_dbg))
   !    ns = 0
   !    n_comm_neigh_dbg = 0
   !    do i = -north_n, south_n
   !       do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
   !          if (i == 0 .and. j == 0) cycle
   !          ns = ns + 1
   !          neigh_sort(ns) = obs_lc(i)%nid(j)
   !          has_obs_neigh = .false.
   !          obs_cnt_sum = 0
   !          do k = 1, obs_type_num
   !             obs_cnt_sum = obs_cnt_sum + obs_lc(i)%obs_data(k, j)%obs_num
   !             if (obs_lc(i)%obs_data(k, j)%obs_num > 0) then
   !                has_obs_neigh = .true.
   !                exit
   !             end if
   !          end do
   !          if (has_obs_neigh) then
   !             n_comm_neigh_dbg = n_comm_neigh_dbg + 1
   !             comm_neigh_sort(n_comm_neigh_dbg) = obs_lc(i)%nid(j)
   !             comm_neigh_obs_cnt(n_comm_neigh_dbg) = obs_cnt_sum
   !          end if
   !       end do
   !    end do

   !    do ns = 1, n_neigh_dbg - 1
   !       do ns2 = ns + 1, n_neigh_dbg
   !          if (neigh_sort(ns2) < neigh_sort(ns)) then
   !             itmp = neigh_sort(ns)
   !             neigh_sort(ns) = neigh_sort(ns2)
   !             neigh_sort(ns2) = itmp
   !          end if
   !       end do
   !    end do
   !    do ns = 1, n_comm_neigh_dbg - 1
   !       do ns2 = ns + 1, n_comm_neigh_dbg
   !          if (comm_neigh_sort(ns2) < comm_neigh_sort(ns)) then
   !             itmp = comm_neigh_sort(ns)
   !             comm_neigh_sort(ns) = comm_neigh_sort(ns2)
   !             comm_neigh_sort(ns2) = itmp
   !             itmp = comm_neigh_obs_cnt(ns)
   !             comm_neigh_obs_cnt(ns) = comm_neigh_obs_cnt(ns2)
   !             comm_neigh_obs_cnt(ns2) = itmp
   !          end if
   !       end do
   !    end do

   !    write (line_buf, '(a,i0,a,i0,a)') '[LETKF rank', letkf_rk, '] 局地化半径内邻居数=', n_neigh_dbg, ' 邻居号'
   !    show_n = min(n_neigh_dbg, 100)
   !    do ns = 1, show_n
   !       write (id_buf, '(1x,i0)') neigh_sort(ns)
   !       line_buf = trim(line_buf) // trim(id_buf)
   !    end do
   !    if (n_neigh_dbg > 100) line_buf = trim(line_buf) // ' ...'
   !    write (*, '(a)') trim(line_buf)

   !    write (line_buf, '(a,i0,a,i0,a)') '[LETKF rank', letkf_rk, '] 实际通信邻居数(有私有观测)=', n_comm_neigh_dbg, ' 邻居号'
   !    show_n = min(n_comm_neigh_dbg, 100)
   !    do ns = 1, show_n
   !       write (id_buf, '(1x,i0,a,i0)') comm_neigh_sort(ns), ':', comm_neigh_obs_cnt(ns)
   !       line_buf = trim(line_buf) // trim(id_buf)
   !    end do
   !    if (n_comm_neigh_dbg > 100) line_buf = trim(line_buf) // ' ...'
   !    write (*, '(a)') trim(line_buf)

   !    deallocate (comm_neigh_obs_cnt)
   !    deallocate (comm_neigh_sort)
   !    deallocate (neigh_sort)
   ! end if

   call GPTLstart("obs num allocate")
   call begin_log_and_timing(TID_COMM_OBS_ALLOCATE)

   ! allocate
   if (ntimes == 0) then
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            do k = 1, obs_type_num
               if (i .ne. 0 .or. j .ne. 0) then
                  if (if_regular) then
                     call allocate_obslist_by_num_regular(obs_lc(i)%obs_data(k, j)%obs_num, obs_lc(i)%obs_data(k, j))
                  else
                     call allocate_obslist_by_num(obs_type_list(k), obs_lc(i)%obs_data(k, j)%obs_num, obs_lc(i)%obs_data(k, j))
                     !print *, "LETKF id:", pid, i, j, k, trim(obs_type_list(k)), obs_lc(i)%obs_data(k, j)%obs_num
                  end if
               end if
            end do
         end do
      end do
   end if

   call end_log_and_timing(TID_COMM_OBS_ALLOCATE)
   call GPTLstop("obs num allocate")

#define dest obs_lc(i)%obs_data(k, j)
#define self obs_lc(0)%obs_data(k, 0)

   call GPTLstart("barrier_in_comm_obs_data")
   call begin_log_and_timing(TID_LBAR_IN_COMM_OBS)
   call MPI_Barrier(comm_letkf, ierr)
   call end_log_and_timing(TID_LBAR_IN_COMM_OBS)
   call GPTLstop("barrier_in_comm_obs_data")

   call GPTLstart("obs data comm")
   call begin_log_and_timing(TID_COMM_OBS_DATA_MPI)

   if (vert_dist .gt. 0) then
      nfield = 6
   else
      nfield = 5
   end if

   ! observation data comm
   if (if_regular .and. da_write_obs) then
      call log_notice_root("[letkf_obs] da_write_obs: obs_bundle.bin under ./letkf_obs_dump/<hier_path>/dup_*; dup="// &
         to_str(da_write_obs_duplication))
      dup_sel = mod(letkf_rk, da_write_obs_duplication)
      call log_notice("[letkf_obs] da_write_obs dup_group: rank="//to_str(letkf_rk)//" replica="//to_str(dup_sel)// &
         " of "//to_str(da_write_obs_duplication)//" (mod letkf_rk, dup)")
      obs_dump_base = './letkf_obs_dump/'
      dump_root = './letkf_obs_dump'

      has_local_obs = .false.
      do k = 1, obs_type_num
         if (obs_lc(0)%obs_data(k, 0)%obs_num > 0) has_local_obs = .true.
      end do

      call MPI_Comm_size(comm_letkf, letkf_np, ierr)

      if (.not. letkf_obs_dump_dirs_created) then
         block
            integer, parameter :: MKDIR_GROUP_SIZE = 16
            integer :: grp_start, grp_end, r, d
            character(len=1024) :: grp_hier_dir

            call log_notice_root("[letkf_obs] da_write_obs: directory CREATED (mkdir -p): "//trim(dump_root))

            grp_start = (letkf_rk / MKDIR_GROUP_SIZE) * MKDIR_GROUP_SIZE
            grp_end = min(grp_start + MKDIR_GROUP_SIZE - 1, letkf_np - 1)

            if (letkf_rk == grp_start) then
               do r = grp_start, grp_end
                  call letkf_obs_dump_get_hier_path(grp_hier_dir, r, letkf_np)
                  do d = 0, da_write_obs_duplication - 1
                     call mkdir_p(trim(obs_dump_base)//trim(grp_hier_dir)//'/dup_'//trim(to_str(d)))
                  end do
               end do
            end if
            call MPI_Barrier(comm_letkf, ierr)
         end block
         letkf_obs_dump_dirs_created = .true.
      end if

      call GPTLstart("writeobs dump write")
      if (has_local_obs) then
         site_id_w = letkf_rk
         call log_notice("[letkf_obs] da_write_obs writer site_id(rank)="//to_str(site_id_w))
         call letkf_obs_dump_get_hier_path(obs_hier_dir, site_id_w, letkf_np)

         do idup = 0, da_write_obs_duplication - 1
            obs_dir = trim(obs_dump_base)//trim(obs_hier_dir)//'/dup_'//trim(to_str(idup))
            fbin = trim(obs_dir)//'/obs_bundle.bin'
            open (newunit=uio, file=trim(fbin), form='unformatted', access='stream', status='replace', iostat=ios)
            if (ios /= 0) call log_error_root("da_write_obs: cannot open "//trim(fbin))
            write (uio) 91337461
            write (uio) obs_type_num
            if (vert_dist .gt. 0) then
               vert_i4 = 1
            else
               vert_i4 = 0
            end if
            write (uio) vert_i4
            write (uio) ens
            do k = 1, obs_type_num
               write (uio) k, obs_lc(0)%obs_data(k, 0)%obs_num, obs_lc(0)%obs_data(k, 0)%obs_nz, &
                  obs_lc(0)%obs_data(k, 0)%obs_nvar
               if (obs_lc(0)%obs_data(k, 0)%obs_num > 0) then
                  write (uio) obs_lc(0)%obs_data(k, 0)%lat(1:obs_lc(0)%obs_data(k, 0)%obs_num)
                  write (uio) obs_lc(0)%obs_data(k, 0)%lon(1:obs_lc(0)%obs_data(k, 0)%obs_num)
                  write (uio) obs_lc(0)%obs_data(k, 0)%dis_yo(1:obs_lc(0)%obs_data(k, 0)%obs_nvar, &
                     1:obs_lc(0)%obs_data(k, 0)%obs_nz, 1:obs_lc(0)%obs_data(k, 0)%obs_num)
                  write (uio) obs_lc(0)%obs_data(k, 0)%pro_yb(1:ens, 1:obs_lc(0)%obs_data(k, 0)%obs_nvar, &
                     1:obs_lc(0)%obs_data(k, 0)%obs_nz, 1:obs_lc(0)%obs_data(k, 0)%obs_num)
                  write (uio) obs_lc(0)%obs_data(k, 0)%obs_rinv(1:obs_lc(0)%obs_data(k, 0)%obs_nvar, &
                     1:obs_lc(0)%obs_data(k, 0)%obs_nz, 1:obs_lc(0)%obs_data(k, 0)%obs_num)
                  if (vert_dist .gt. 0) then
                     write (uio) obs_lc(0)%obs_data(k, 0)%ph(1:obs_lc(0)%obs_data(k, 0)%obs_nz, &
                        1:obs_lc(0)%obs_data(k, 0)%obs_num)
                  end if
               end if
            end do
            close (uio)
         end do
      end if
      call GPTLstop("writeobs dump write")

      call GPTLstart("writeobs barrier")
      call MPI_Barrier(comm_letkf, ierr)
      call GPTLstop("writeobs barrier")

      call GPTLstart("writeobs dump read")
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            if (i == 0 .and. j == 0) cycle
            has_need = .false.
            do k = 1, obs_type_num
               if (obs_lc(i)%obs_data(k, j)%obs_num > 0) has_need = .true.
            end do
            if (.not. has_need) cycle

            site_id_ne = obs_lc(i)%nid(j)
            call letkf_obs_dump_get_hier_path(obs_dir, site_id_ne, letkf_np)
            obs_dir = trim(obs_dump_base)//trim(obs_dir)//'/dup_'//trim(to_str(dup_sel))
            fbin = trim(obs_dir)//'/obs_bundle.bin'
            open (newunit=uio, file=trim(fbin), form='unformatted', access='stream', status='old', action='read', iostat=ios)
            if (ios /= 0) call log_error_root("da_write_obs: cannot read "//trim(fbin))
            read (uio, iostat=ios) magic_r
            if (ios /= 0 .or. magic_r /= 91337461) call log_error_root("da_write_obs: bad magic in "//trim(fbin))
            read (uio) ntyp_r
            if (ntyp_r /= obs_type_num) call log_error_root("da_write_obs: obs_type_num mismatch in "//trim(fbin))
            read (uio) vert_i4
            read (uio) ens_r
            if (ens_r /= ens) call log_error_root("da_write_obs: ens mismatch in "//trim(fbin))
            if ((vert_i4 /= 0 .and. vert_dist .le. 0) .or. (vert_i4 == 0 .and. vert_dist .gt. 0)) then
               call log_error_root("da_write_obs: vertical flag mismatch in "//trim(fbin))
            end if

            do k_read = 1, obs_type_num
               read (uio) kchk, nchk, nzchk, nvchk
               if (kchk /= k_read) call log_error_root("da_write_obs: k order mismatch in "//trim(fbin))
               if (nchk == 0) then
                  if (obs_lc(i)%obs_data(k_read, j)%obs_num > 0) then
                     call log_error_root("da_write_obs: missing obs payload in "//trim(fbin))
                  end if
                  cycle
               end if

               if (obs_lc(i)%obs_data(k_read, j)%obs_num > 0) then
                  if (nchk /= obs_lc(i)%obs_data(k_read, j)%obs_num .or. nzchk /= obs_lc(i)%obs_data(k_read, j)%obs_nz .or. &
                     nvchk /= obs_lc(i)%obs_data(k_read, j)%obs_nvar) then
                     call log_error_root("da_write_obs: shape mismatch reading "//trim(fbin))
                  end if
                  read (uio) obs_lc(i)%obs_data(k_read, j)%lat(1:nchk)
                  read (uio) obs_lc(i)%obs_data(k_read, j)%lon(1:nchk)
                  read (uio) obs_lc(i)%obs_data(k_read, j)%dis_yo(1:nvchk, 1:nzchk, 1:nchk)
                  read (uio) obs_lc(i)%obs_data(k_read, j)%pro_yb(1:ens, 1:nvchk, 1:nzchk, 1:nchk)
                  read (uio) obs_lc(i)%obs_data(k_read, j)%obs_rinv(1:nvchk, 1:nzchk, 1:nchk)
                  if (vert_dist .gt. 0) then
                     read (uio) obs_lc(i)%obs_data(k_read, j)%ph(1:nzchk, 1:nchk)
                  end if
               else
                  allocate (t_lat(nchk), t_lon(nchk))
                  allocate (t_dis(nvchk, nzchk, nchk), t_pro(ens, nvchk, nzchk, nchk), t_rinv(nvchk, nzchk, nchk))
                  read (uio) t_lat, t_lon, t_dis, t_pro, t_rinv
                  if (vert_dist .gt. 0) then
                     allocate (t_ph(nzchk, nchk))
                     read (uio) t_ph
                     deallocate (t_ph)
                  end if
                  deallocate (t_lat, t_lon, t_dis, t_pro, t_rinv)
               end if
            end do
            close (uio)
         end do
      end do
      call GPTLstop("writeobs dump read")

   else

      if (ntimes .gt. 0) then
         call log_notice_root("[letkf_obs] obs_data_comm: mode=bulk ntimes="//to_str(ntimes)//" nfield="//to_str(nfield)// &
            " da_obs_comm_ngroup="//to_str(da_obs_comm_ngroup))
      else
         call log_notice_root("[letkf_obs] obs_data_comm: mode=staged(field x group) ntimes="//to_str(ntimes)//" nfield="// &
            to_str(nfield)//" da_obs_comm_ngroup="//to_str(da_obs_comm_ngroup)//" n_neighbor_links="//to_str(n_obs_comm_links))
      end if

      ! ntimes==0：分变量+分组；ntimes>0：大块通信（skip 与 PERFORM 均已具备 obs_comm）
      if (ntimes .gt. 0) then

         requests = 0
         do k = 1, obs_type_num

            do i = -north_n, south_n
               do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
                  if (i .ne. 0 .or. j .ne. 0) then

                     neighbour_id = obs_lc(i)%nid(j)

                     if (dest%obs_num > 0) then

                        requests = requests + 1
                        recv_size = dest%obs_num
                        call mpi_irecv(dest%lat(1), recv_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 1, comm_letkf, request(requests), ierr)

                        requests = requests + 1
                        recv_size = dest%obs_num
                        call mpi_irecv(dest%lon(1), recv_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 2, comm_letkf, request(requests), ierr)

                        requests = requests + 1
                        recv_size = dest%obs_num * dest%obs_nz * dest%obs_nvar
                        call mpi_irecv(dest%dis_yo(1, 1, 1), recv_size, &
                           AYB_MPI_TYPE, neighbour_id, k * 6 + 3, comm_letkf, request(requests), ierr)

                        requests = requests + 1
                        recv_size = dest%obs_num * dest%obs_nz * dest%obs_nvar * ens
                        call mpi_irecv(dest%pro_yb(1, 1, 1, 1), recv_size, &
                           YB_MPI_TYPE, neighbour_id, k * 6 + 4, comm_letkf, request(requests), ierr)

                        requests = requests + 1
                        recv_size = dest%obs_num * dest%obs_nz * dest%obs_nvar
                        call mpi_irecv(dest%obs_rinv(1, 1, 1), recv_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 5, comm_letkf, request(requests), ierr)

                        if (vert_dist .gt. 0) then
                           requests = requests + 1
                           recv_size = dest%obs_num * dest%obs_nz
                           call mpi_irecv(dest%ph(1,1), recv_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 6, comm_letkf, request(requests), ierr)
                        end if

                     end if

                  end if
               end do
            end do
         end do

         do k = 1, obs_type_num

            do i = south_n, -north_n, -1
               do j = obs_lc(i)%east_n, -obs_lc(i)%west_n, -1

                  if (i .ne. 0 .or. j .ne. 0) then

                     neighbour_id = obs_lc(i)%nid(j)

                     if (self%obs_num > 0) then

                        send_size = self%obs_num
                        call mpi_send(self%lat(1), send_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 1, comm_letkf, ierr)

                        send_size = self%obs_num
                        call mpi_send(self%lon(1), send_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 2, comm_letkf, ierr)

                        send_size = self%obs_num * self%obs_nz * self%obs_nvar
                        call mpi_send(self%dis_yo(1, 1, 1), send_size, &
                           AYB_MPI_TYPE, neighbour_id, k * 6 + 3, comm_letkf, ierr)

                        send_size = self%obs_num * self%obs_nz * self%obs_nvar * ens
                        call mpi_send(self%pro_yb(1, 1, 1, 1), send_size, &
                           YB_MPI_TYPE, neighbour_id, k * 6 + 4, comm_letkf, ierr)

                        send_size = self%obs_num * self%obs_nz * self%obs_nvar
                        call mpi_send(self%obs_rinv(1, 1, 1), send_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 5, comm_letkf, ierr)

                        if (vert_dist .gt. 0) then
                           send_size = self%obs_num * self%obs_nz
                           call mpi_send(self%ph(1,1), send_size, &
                           MPI_REAL8, neighbour_id, k * 6 + 6, comm_letkf, ierr)
                        end if

                     end if

                  end if

               end do
            end do

         end do

         call mpi_waitall(requests, request(1:requests), status(:, 1:requests), ierr)

      else

         do ifield = 1, nfield
            do igroup = 0, da_obs_comm_ngroup - 1
               ! 每组在 comm_letkf 上的代表 rank：letkf_rk==igroup（与 mod(rk,N)==igroup 中最小 rank 一致）
               call log_notice_root("[letkf_obs] staged obs_data: ifield="//to_str(ifield)//" igroup="//to_str(igroup)// &
                  " (1=lat,2=lon,3=dis_yo,4=pro_yb,5=rinv,6=ph)")
               requests = 0
               do k = 1, obs_type_num
                  do ns = 1, n_obs_comm_links
                     i = obs_comm_li(ns)
                     j = obs_comm_lj(ns)
                     neighbour_id = obs_lc(i)%nid(j)
                     if (mod(letkf_rk + neighbour_id, da_obs_comm_ngroup) /= igroup) cycle
                     if (dest%obs_num > 0) then
                        select case (ifield)
                        case (1)
                           requests = requests + 1
                           recv_size = dest%obs_num
                           call mpi_irecv(dest%lat(1), recv_size, &
                              MPI_REAL8, neighbour_id, k * 6 + 1, comm_letkf, request(requests), ierr)
                        case (2)
                           requests = requests + 1
                           recv_size = dest%obs_num
                           call mpi_irecv(dest%lon(1), recv_size, &
                              MPI_REAL8, neighbour_id, k * 6 + 2, comm_letkf, request(requests), ierr)
                        case (3)
                           requests = requests + 1
                           recv_size = dest%obs_num * dest%obs_nz * dest%obs_nvar
                           call mpi_irecv(dest%dis_yo(1, 1, 1), recv_size, &
                              AYB_MPI_TYPE, neighbour_id, k * 6 + 3, comm_letkf, request(requests), ierr)
                        case (4)
                           requests = requests + 1
                           recv_size = dest%obs_num * dest%obs_nz * dest%obs_nvar * ens
                           call mpi_irecv(dest%pro_yb(1, 1, 1, 1), recv_size, &
                              YB_MPI_TYPE, neighbour_id, k * 6 + 4, comm_letkf, request(requests), ierr)
                        case (5)
                           requests = requests + 1
                           recv_size = dest%obs_num * dest%obs_nz * dest%obs_nvar
                           call mpi_irecv(dest%obs_rinv(1, 1, 1), recv_size, &
                              MPI_REAL8, neighbour_id, k * 6 + 5, comm_letkf, request(requests), ierr)
                        case (6)
                           if (vert_dist .gt. 0) then
                              requests = requests + 1
                              recv_size = dest%obs_num * dest%obs_nz
                              call mpi_irecv(dest%ph(1,1), recv_size, &
                              MPI_REAL8, neighbour_id, k * 6 + 6, comm_letkf, request(requests), ierr)
                           end if
                        end select
                     end if
                  end do
               end do

               do k = 1, obs_type_num
                  do i = south_n, -north_n, -1
                     do j = obs_lc(i)%east_n, -obs_lc(i)%west_n, -1
                        if (i == 0 .and. j == 0) cycle
                        neighbour_id = obs_lc(i)%nid(j)
                        if (mod(letkf_rk + neighbour_id, da_obs_comm_ngroup) /= igroup) cycle
                        if (self%obs_num > 0) then
                           select case (ifield)
                           case (1)
                              send_size = self%obs_num
                              call mpi_send(self%lat(1), send_size, &
                                 MPI_REAL8, neighbour_id, k * 6 + 1, comm_letkf, ierr)
                           case (2)
                              send_size = self%obs_num
                              call mpi_send(self%lon(1), send_size, &
                                 MPI_REAL8, neighbour_id, k * 6 + 2, comm_letkf, ierr)
                           case (3)
                              send_size = self%obs_num * self%obs_nz * self%obs_nvar
                              call mpi_send(self%dis_yo(1, 1, 1), send_size, &
                                 AYB_MPI_TYPE, neighbour_id, k * 6 + 3, comm_letkf, ierr)
                           case (4)
                              send_size = self%obs_num * self%obs_nz * self%obs_nvar * ens
                              call mpi_send(self%pro_yb(1, 1, 1, 1), send_size, &
                                 YB_MPI_TYPE, neighbour_id, k * 6 + 4, comm_letkf, ierr)
                           case (5)
                              send_size = self%obs_num * self%obs_nz * self%obs_nvar
                              call mpi_send(self%obs_rinv(1, 1, 1), send_size, &
                                 MPI_REAL8, neighbour_id, k * 6 + 5, comm_letkf, ierr)
                           case (6)
                              if (vert_dist .gt. 0) then
                                 send_size = self%obs_num * self%obs_nz
                                 call mpi_send(self%ph(1,1), send_size, &
                                 MPI_REAL8, neighbour_id, k * 6 + 6, comm_letkf, ierr)
                              end if
                           end select
                        end if
                     end do
                  end do
               end do

               if (requests > 0) then
                  call mpi_waitall(requests, request(1:requests), status(:, 1:requests), ierr)
               end if
               call MPI_Barrier(comm_letkf, ierr)
            end do
         end do

      end if
      
   end if

   obs_ordered%obs_num = 0
   ! call log_notice("[letkf_obs] obs_ordered%obs_num init=0 ntimes=" // to_str(ntimes) // " rank=" // to_str(letkf_rk))
   do k = 1, obs_type_num
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            obs_ordered%obs_num = obs_ordered%obs_num + dest%obs_num
         end do
      end do
   end do
   if (letkf_rk == 0) then
      call log_notice_root("[letkf_obs] obs_ordered%obs_num final=" // to_str(obs_ordered%obs_num) // " ntimes=" // to_str(ntimes))
   else
      call log_notice("[letkf_obs] obs_ordered%obs_num final=" // to_str(obs_ordered%obs_num) // " ntimes=" // to_str(ntimes))
   end if
   if (ntimes == 0) then
      allocate(obs_ordered%lat(obs_ordered%obs_num))
      allocate(obs_ordered%lon(obs_ordered%obs_num))
      allocate(obs_ordered%index_obs(obs_ordered%obs_num))
      allocate(obs_ordered%index_lat(obs_ordered%obs_num))
      allocate(obs_ordered%index_lon(obs_ordered%obs_num))
      allocate(obs_ordered%index_type(obs_ordered%obs_num))
   end if
   id = 0
   do k = 1, obs_type_num
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            do oi = 1, dest%obs_num
               !obs_lc(lat)%obs_data(type, lon)%data(:::obs)
               id = id + 1
               obs_ordered%lat(id) = dest%lat(oi)
               obs_ordered%lon(id) = dest%lon(oi)
               obs_ordered%index_obs(id) = oi
               obs_ordered%index_type(id) = k
               obs_ordered%index_lat(id) = i
               obs_ordered%index_lon(id) = j
            end do
         end do
      end do
   end do

#undef self
#undef dest

   call end_log_and_timing(TID_COMM_OBS_DATA_MPI)
   call GPTLstop("obs data comm")

   if (obs_order .eqv. .true.) then
      call GPTLstart("obs quicksort")
      call begin_log_and_timing(TID_COMM_OBS_QSORT)
      call QsortC(1, obs_ordered%obs_num, obs_ordered)
      call end_log_and_timing(TID_COMM_OBS_QSORT)
      call GPTLstop("obs quicksort")
   end if

   deallocate(request)
   deallocate(status)

   call GPTLstart("barrier_in_comm_obs_data")
   call begin_log_and_timing(TID_LBAR_IN_COMM_OBS)
   call MPI_Barrier(comm_letkf, ierr)
   call end_log_and_timing(TID_LBAR_IN_COMM_OBS)
   call GPTLstop("barrier_in_comm_obs_data")
   
   !call mpi_barrier(comm_letkf, ierr)

end subroutine

! 按 rank 生成树状目录路径（参考 da_output_mod:da_bin_get_hier_path）
subroutine letkf_obs_dump_get_hier_path(fpath, rank, np)
   character(len=*), intent(out) :: fpath
   integer, intent(in) :: rank, np
   integer, parameter :: max_children = 300
   integer :: depth, level, idx, d
   integer(kind=8) :: cap
   character(len=16) :: idx_str

   depth = 1
   cap = int(max_children, kind=8)
   do while (cap < int(np, kind=8))
      depth = depth + 1
      cap = cap * int(max_children, kind=8)
   end do

   fpath = ''
   d = 1
   do level = 1, depth - 1
      d = d * max_children
   end do

   do level = 1, depth
      idx = mod(rank/d, max_children)
      write (idx_str, '(i3.3)') idx
      if (len_trim(fpath) > 0) then
         fpath = trim(fpath)//'/d_'//trim(idx_str)
      else
         fpath = 'd_'//trim(idx_str)
      end if
      if (d > 1) d = d/max_children
   end do
end subroutine letkf_obs_dump_get_hier_path
