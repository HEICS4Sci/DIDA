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

#if (DEBUG == 1)
   call GPTLstart("Read from redis")
#endif

#define self obs_lc(0)%obs_data(i, 0)

   do i = 1, obs_type_num
      if (if_regular) then
         call pro_info_get_indx(global_bx, global_by, lats, late, lons, lone)
         if (ntimes == 0) then
            call allocate_obslist_regular(lats, late, lons, lone, &
               ntimes, obs_type_list(i), self)
         end if
      else
#if (DEBUG == 1)
         call GPTLstart("Obslist get count")
#endif
         if (ntimes == 0) then
            call allocate_obslist(grid_lat(1), grid_lat(nlat+1), &
               grid_lon(1), grid_lon(nlon+1), ntimes, obs_type_list(i), self)
         end if
#if (DEBUG == 1)
         call GPTLstop("Obslist get count")
#endif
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
#if (DEBUG == 1)
         call GPTLstart("Obslist get data")
#endif
         call read_obs(ntimes, grid_lat(1), grid_lat(nlat+1), &
            grid_lon(1), grid_lon(nlon+1), self)
#if (DEBUG == 1)
         call GPTLstop("Obslist get data")
#endif
      endif

#if (DEBUG_PRINT == 1)
      call mpi_barrier(comm_letkf, ierr)
      ! call log_notice("obs read from redis done!")
#endif
   

#if (DEBUG == 1)
      if (pid == 0 .and. isnan(self%dis_yo(1, 1, 1))) then
         print *, i, j, nv
         call log_error("nan redis")
      end if
#endif

      !if (pid == 0) print *, "LETKFhaha", self%ph(1,1), self%dis_yo(:,1,1),  self%obs_rinv(1,1,1)
   end do


#if (DEBUG == 1)
   call GPTLstop("Read from redis")
#endif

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



#if (DEBUG == 1)
         if (pid == 0 .and. isnan(self%pro_yb(1, 1, 1, j))) then
            print *, t_lat, t_lon
            print *, tx, ty, ps_indx, ax, ay
            print *, "ph", self%ph(:, j)
            print *, "ph", da_lev_phs(1:nz+1)
            print *, "vid", obs_vid(1: self%obs_nvar)
            print *, i, j
            call log_error("interpolation nan")
         end if
#endif

      end do

   end do

   do i = 1, obs_type_num
      do j = 1, self%obs_num
         do nl = 1, self%obs_nz
            do nv = 1, self%obs_nvar
               !print *, "obs_vid(nv)=", obs_vid(nv),",obs pt lat=",self%lat(j),",lon=",self%lon(j),",ph=", self%ph(nl,j),",obs value=", self%dis_yo(nv,nl,j),",obs_rinv=",self%obs_rinv(nv,nl,j),",projection=",self%pro_yb(:,nv,nl,j)
               sum_y = 0d0
               do ens_num = 1, ens
                  sum_y = sum_y + self%pro_yb(ens_num, nv, nl, j)

                  if (isnan(sum_y)) then
                     print *, "nan sum_y", ens_num, nv, nl, j
                     print *, "pro_yb(", ens_num, ")=", self%pro_yb(ens_num, nv, nl, j)
                  end if
               end do
               if (isnan(sum_y)) then
                  print *, "nan sum_y", i, j, nv
               end if
               sum_y = sum_y / ens
               self%dis_yo(nv, nl, j) = self%dis_yo(nv, nl, j) - sum_y
               do ens_num = 1, ens
                  self%pro_yb(ens_num, nv, nl, j) = self%pro_yb(ens_num, nv, nl, j) - sum_y
               end do
               !print *, "yo-yb=", self%dis_yo(nv,nl,j),",Yb matrix=",self%pro_yb(:,nv,nl,j)
#if (DEBUG == 1)
               if (pid == 0 .and. isnan(self%dis_yo(nv, nl, j))) then
                  print *, i, j, nv
                  call log_error("nan obs")
               end if
#endif
            end do
         end do
      end do
   end do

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
   integer, allocatable, dimension(:) :: request
   integer, allocatable, dimension(:, :) :: status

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

   call GPTLstart("obs num comm")

   requests = 0
   do i = -north_n, south_n
      do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
         if (i .ne. 0 .or. j .ne. 0) then

            ! tx = global_bx + i
            ! ty = mod(global_by + j - 1, global_ny) + 1
            !call pos2id(tx - 1, ty - 1, neighbour_id)

            neighbour_id = obs_lc(i)%nid(j)

            do k = 1, obs_type_num

               requests = requests + 1

               call mpi_irecv(obs_lc(i)%obs_data(k, j)%obs_num, 1, &
                  MPI_INTEGER, neighbour_id, k, comm_letkf, &
                  request(requests), ierr)

               requests = requests + 1

               call mpi_isend(obs_lc(0)%obs_data(k, 0)%obs_num, 1, &
                  MPI_INTEGER, neighbour_id, k, comm_letkf, &
                  request(requests), ierr)

               !print *, "LETKF id:", pid, trim(obs_type_list(k)), obs_lc(0)%obs_data(k, 0)%obs_num

            end do
         end if
      end do
   end do

   call mpi_waitall(requests, request(1:requests), status(:, 1:requests), ierr)

   call GPTLstop("obs num comm")

   !call log_notice("obs num comm done!")

   call GPTLstart("obs num allocate")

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

   call GPTLstop("obs num allocate")

#define dest obs_lc(i)%obs_data(k, j)
#define self obs_lc(0)%obs_data(k, 0)

!     do i = -north_n, south_n
!         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
!             do k = 1, obs_type_num
!                 print 668, "LETKF id: ", pid, " lc", i, "ea", j, &
!                 "num", dest%obs_num, "neighbour", obs_lc(i)%nid(j)
! 668             format(A10, I5, A3, I5, A3, I5, A4, I5, A10, I5)
!                 print *
!             end do
!         end do
!     end do

   call GPTLstart("obs data comm")

   do k = 1, obs_type_num

      requests = 0
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            if (i .ne. 0 .or. j .ne. 0) then

               ! tx = global_bx + i
               ! ty = mod(global_by + j - 1, global_ny) + 1
               ! call pos2id(tx - 1, ty - 1, neighbour_id)

               neighbour_id = obs_lc(i)%nid(j)

               !print *, "LETKF id", pid, "lc", i, "ea", j, neighbour_id

               !do k = 1, obs_type_num
               !print *, "letkf_obs_debug", i, j, dest%obs_num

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

               !end do

            end if
         end do
      end do

      do i = south_n, -north_n, -1
         do j = obs_lc(i)%east_n, -obs_lc(i)%west_n, -1

            if (i .ne. 0 .or. j .ne. 0) then

               neighbour_id = obs_lc(i)%nid(j)

               !do k = 1, obs_type_num

               if (self%obs_num > 0) then

                  requests = requests + 1
                  send_size = self%obs_num
                  call mpi_isend(self%lat(1), send_size, &
                     MPI_REAL8, neighbour_id, k * 6 + 1, comm_letkf, request(requests), ierr)

                  requests = requests + 1
                  send_size = self%obs_num
                  call mpi_isend(self%lon(1), send_size, &
                     MPI_REAL8, neighbour_id, k * 6 + 2, comm_letkf, request(requests), ierr)

                  requests = requests + 1
                  send_size = self%obs_num * self%obs_nz * self%obs_nvar
                  call mpi_isend(self%dis_yo(1, 1, 1), send_size, &
                     AYB_MPI_TYPE, neighbour_id, k * 6 + 3, comm_letkf, request(requests), ierr)

                  requests = requests + 1
                  send_size = self%obs_num * self%obs_nz * self%obs_nvar * ens
                  call mpi_isend(self%pro_yb(1, 1, 1, 1), send_size, &
                     YB_MPI_TYPE, neighbour_id, k * 6 + 4, comm_letkf, request(requests), ierr)

                  requests = requests + 1
                  send_size = self%obs_num * self%obs_nz * self%obs_nvar
                  call mpi_isend(self%obs_rinv(1, 1, 1), send_size, &
                     MPI_REAL8, neighbour_id, k * 6 + 5, comm_letkf, request(requests), ierr)
                  
                  if (vert_dist .gt. 0) then
                     requests = requests + 1
                     send_size = self%obs_num * self%obs_nz
                     call mpi_isend(self%ph(1,1), send_size, &
                     MPI_REAL8, neighbour_id, k * 6 + 6, comm_letkf, request(requests), ierr)
                  end if

               end if

               !end do

            end if

         end do
      end do


      call mpi_waitall(requests, request(1:requests), status(:, 1:requests), ierr)

   end do

   obs_ordered%obs_num = 0
   ! call log_notice("[letkf_obs] obs_ordered%obs_num init=0 ntimes=" // to_str(ntimes) // " rank=" // to_str(letkf_rk))
   do k = 1, obs_type_num
      do i = -north_n, south_n
         do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            obs_ordered%obs_num = obs_ordered%obs_num + dest%obs_num
         end do
      end do
   end do
   ! call log_notice("[letkf_obs] obs_ordered%obs_num final=" // to_str(obs_ordered%obs_num) // " ntimes=" // to_str(ntimes) // " rank=" // to_str(letkf_rk))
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

   if (obs_order == .true.) then
      call QsortC(1, obs_ordered%obs_num, obs_ordered)
   end if

   call GPTLstop("obs data comm")

   deallocate(request)
   deallocate(status)

   !call mpi_barrier(comm_letkf, ierr)

end subroutine
