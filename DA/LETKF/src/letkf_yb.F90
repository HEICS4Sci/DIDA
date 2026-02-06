! Phase 1: 获取局地化半径内的观测index序列和gc值 (OpenMP两阶段并行)
subroutine get_obs_in_local(sj, si, ej, ei, valid_count, valid_indices, valid_gc, tmp_gc, tmp_flag)
   integer, intent(in) :: sj, si, ej, ei
   integer, intent(out) :: valid_count
   integer, intent(out) :: valid_indices(MAX_OBS)
   real(8), intent(out) :: valid_gc(MAX_OBS)
   
   ! 临时数组：从letkf_run传入，避免栈上可变长数组
   real(8), intent(inout) :: tmp_gc(MAX_OBS)
   integer, intent(inout) :: tmp_flag(MAX_OBS)

   real(8) :: center_lat, center_lon
   real(8) :: obs_dist, gc
   integer :: l

   center_lat = grid_lat((sj + ej) / 2)
   center_lon = grid_lon((si + ei) / 2)

#define current obs_ordered

   ! Phase 1a: OpenMP 并行计算距离和GC（计算密集部分）
   !$OMP PARALLEL DO PRIVATE(l, obs_dist, gc) SCHEDULE(STATIC)
   do l = 1, current%obs_num
      if (abs(current%lat(l)) <= obs_polar) then
         obs_dist = latlon_dist(current%lat(l), current%lon(l), &
            center_lat, center_lon)
         if (gc_filter .eqv. .true.) then
            gc = schr2(obs_dist * 1d0 / local_dist)
         else
            gc = schr(obs_dist * 1d0 / local_dist)
         end if
         tmp_gc(l) = gc
         if (gc > 0d0) then
            tmp_flag(l) = 1
         else
            tmp_flag(l) = 0
         end if
      else
         tmp_gc(l) = 0d0
         tmp_flag(l) = 0
      end if
   end do
   !$OMP END PARALLEL DO

   ! Phase 1b: 串行压缩（很快，不值得并行化）
   valid_count = 0
   do l = 1, current%obs_num
      if (tmp_flag(l) == 1) then
         valid_count = valid_count + 1
         valid_indices(valid_count) = l
         valid_gc(valid_count) = tmp_gc(l)
      end if
   end do

#undef current

   return

end subroutine

! Phase 2: OpenMP并行yb矩阵填充 (非垂直局地化)
subroutine gen_yb_dis(valid_count, valid_indices, valid_gc, nobsl, yb, dis, rdiaginv, rloc)
   integer, intent(in) :: valid_count
   integer, intent(in) :: valid_indices(valid_count)
   real(8), intent(in) :: valid_gc(valid_count)
   integer, intent(out) :: nobsl

   yb_type, intent(out) :: yb(ens, MAX_OBS)
   ayb_type, intent(out) :: dis(MAX_OBS)
   yb_type, intent(out) :: rdiaginv(MAX_OBS)
   yb_type, intent(out) :: rloc(MAX_OBS)

   integer :: vi, l, m, n, base_idx, obs_per_valid, vc
   integer :: ol, ok, oj, oi
   real(8) :: gc

#define current obs_ordered

   obs_per_valid = current%obs_nz * current%obs_nvar
   vc = valid_count
   nobsl = vc * obs_per_valid
   if (nobsl > MAX_OBS) then
      call log_error("number of observations out of limit!")
      vc = MAX_OBS / obs_per_valid
      nobsl = vc * obs_per_valid
   end if

   !$OMP PARALLEL DO PRIVATE(vi, l, gc, ol, ok, oi, oj, m, n, base_idx) SCHEDULE(STATIC)
   do vi = 1, vc
      l = valid_indices(vi)
      gc = valid_gc(vi)
      ol = current%index_obs(l)
      ok = current%index_type(l)
      oi = current%index_lat(l)
      oj = current%index_lon(l)

      base_idx = (vi - 1) * obs_per_valid
      do m = 1, current%obs_nz
         do n = 1, current%obs_nvar
            base_idx = base_idx + 1
            yb(:, base_idx) = obs_lc(oi)%obs_data(ok, oj)%pro_yb(:, n, m, ol)
            dis(base_idx) = obs_lc(oi)%obs_data(ok, oj)%dis_yo(n, m, ol)
            rdiaginv(base_idx) = obs_lc(oi)%obs_data(ok, oj)%obs_rinv(n, m, ol)
            rloc(base_idx) = gc
         end do
      end do
   end do
   !$OMP END PARALLEL DO

#undef current

   return

end subroutine

! Phase 2: OpenMP并行yb矩阵填充 (带垂直局地化版本，此处只填充水平GC)
subroutine gen_yb_dis_vertical(valid_count, valid_indices, valid_gc, nobsl, yb, dis, rdiaginv, rloc_no_vertical, lnp)
   integer, intent(in) :: valid_count
   integer, intent(in) :: valid_indices(valid_count)
   real(8), intent(in) :: valid_gc(valid_count)
   integer, intent(in) :: nobsl

   yb_type, intent(out) :: yb(ens, MAX_OBS)
   ayb_type, intent(out) :: dis(MAX_OBS)
   yb_type, intent(out) :: rdiaginv(MAX_OBS)
   yb_type, intent(out) :: rloc_no_vertical(MAX_OBS)  ! 注意：这里存的是水平GC，后续需要vertical_localization
   ayb_type, intent(out) :: lnp(MAX_OBS)

   integer :: vi, l, m, n, base_idx, obs_per_valid
   integer :: ol, ok, oj, oi
   real(8) :: gc

#define current obs_ordered

   obs_per_valid = current%obs_nz * current%obs_nvar

   !$OMP PARALLEL DO PRIVATE(vi, l, gc, ol, ok, oi, oj, m, n, base_idx) SCHEDULE(STATIC)
   do vi = 1, valid_count
      l = valid_indices(vi)
      gc = valid_gc(vi)  ! 水平GC
      ol = current%index_obs(l)
      ok = current%index_type(l)
      oi = current%index_lat(l)
      oj = current%index_lon(l)

      base_idx = (vi - 1) * obs_per_valid
      do m = 1, current%obs_nz
         do n = 1, current%obs_nvar
            base_idx = base_idx + 1
            yb(:, base_idx) = obs_lc(oi)%obs_data(ok, oj)%pro_yb(:, n, m, ol)
            dis(base_idx) = obs_lc(oi)%obs_data(ok, oj)%dis_yo(n, m, ol)
            rdiaginv(base_idx) = obs_lc(oi)%obs_data(ok, oj)%obs_rinv(n, m, ol)
            lnp(base_idx) = log(obs_lc(oi)%obs_data(ok, oj)%ph(m, ol))
            rloc_no_vertical(base_idx) = gc  ! 存储水平GC，后续vertical_localization会用它计算最终rloc
         end do
      end do
   end do
   !$OMP END PARALLEL DO

#undef current

   return

end subroutine

subroutine vertical_localization(r_loc_in, r_loc, nobsl, lnp, obs_lnp, center_k)

   yb_type, intent(in) :: r_loc_in(nobsl)
   yb_type, intent(out) :: r_loc(nobsl)
   integer, intent(in) :: nobsl

   ayb_type, intent(in) :: lnp
   ayb_type, intent(in) :: obs_lnp(1:nobsl)
   integer, intent(in) :: center_k

   integer :: i

   !$OMP PARALLEL DO PRIVATE(i) SCHEDULE(STATIC)
   do i = 1, nobsl
      if (gc_filter_vertical .eqv. .true.) then
         r_loc(i) = r_loc_in(i)*schr2(abs(lnp - obs_lnp(i))/vert_dist)
      else
         r_loc(i) = r_loc_in(i)*schr(abs(lnp - obs_lnp(i))/vert_dist)
      end if
      ! r_loc(i) = r_loc_in(i)
      ! if (letkf_rk == 0 .or. letkf_rk == 3 .or. letkf_rk == 7) then
      !   write (*, '(a,i6,1(a,es14.6),2(a,f8.2))') &
      !     'rank:'//to_str(letkf_rk)//", center_k=", center_k, &
      !     ' rloc=', r_loc(i), &
      !     ' lnp=', lnp, &
      !     ' obs_lnp=', obs_lnp(i)
      ! end if
   end do
   !$OMP END PARALLEL DO

end subroutine

real(8) function schr2(ri)

   implicit none

   real(8) :: rci, ri, rj, rk

   if (ri .gt. 2.0) then
      rci = 0.0
   else if (ri .gt. 1.0) then
      rj = ri/12.0 - 0.5
      rj = rj*ri + 0.625
      rj = rj*ri + 1.666667
      rci = (rj*ri - 5.0)*ri + 4.0 - 0.6666667/ri
   else if (ri .gt. 0.0) then
      rk = ri*ri
      rj = (-0.25*ri + 0.5)*ri + 0.625
      rci = (rj*ri - 1.666667)*rk + 1.0
   else
      rci = 1.0
   end if

   schr2 = rci

   return
end
real(8) function schr(ri)

   implicit none

   real(8) :: rci, ri, rj, rk

   if (ri .gt. 2.0) then
      rci = 0.0
   else
      rci = 1.0
   end if

   schr = rci

   return
end

subroutine gen_yb_dis_batch(batch, sj_array, si_array, ej_array, ei_array, nobsl, yb, dis, rdiaginv, rloc, olon, olat, nnobs)
   use string

   integer, intent(in)  :: batch
   integer, dimension(batch), intent(in) :: sj_array, si_array, ej_array, ei_array

   integer, intent(out) :: nobsl(batch)
   yb_type, intent(out) :: yb(ens, MAX_OBS, batch)
   ayb_type, intent(out) :: dis(MAX_OBS, batch)
   yb_type, intent(out) :: rdiaginv(MAX_OBS, batch)
   yb_type, intent(out) :: rloc(MAX_OBS, batch)
   yb_type, intent(out) :: olon(MAX_OBS, batch)
   yb_type, intent(out) :: olat(MAX_OBS, batch)
   integer, intent(out) :: nnobs(batch)

   real(8) :: center_lat, center_lon
   real(8) :: obs_dist
   real(8) :: gc

   integer :: i, j, k, l, m, n, batch_i
   integer :: oi, oj, ok, ol

   do batch_i = 1, batch
      nobsl(batch_i) = 0
      nnobs(batch_i) = 0
   end do

#define current obs_ordered

   do l = 1, current%obs_num

      if (abs(current%lat(l)) <= obs_polar) then

         do batch_i = 1, batch

            center_lat = grid_lat((sj_array(batch_i) + ej_array(batch_i))/2)
            center_lon = grid_lon((si_array(batch_i) + ei_array(batch_i))/2)

            obs_dist = latlon_dist(current%lat(l), current%lon(l), &
               center_lat, center_lon)

            if (gc_filter .eqv. .true.) then
               gc = schr2(obs_dist*1d0/local_dist)
            else
               gc = schr(obs_dist*1d0/local_dist)
            end if

            if (gc > 0) then
               ! if (global_xst+si_array(1)-1 == 1 .and. global_yst+sj_array(1)-1 == 710) then
               !    print *, "yb710debug ", current%lat(l), current%lon(l), obs_dist
               ! end if

               nnobs(batch_i) = nnobs(batch_i) + 1
               olon(nnobs(batch_i), batch_i) = current%lon(l)
               olat(nnobs(batch_i), batch_i) = current%lat(l)
               ol = current%index_obs(l)
               ok = current%index_type(l)
               oi = current%index_lat(l)
               oj = current%index_lon(l)

               ! if (pid == 0 .and. nobsl < 100) then
               !     print *, obs_dist, i, j, k, l, obs_dist, gc
               ! end if
               do m = 1, current%obs_nz
                  do n = 1, current%obs_nvar

                     if (nobsl(batch_i) < MAX_OBS) then

                        nobsl(batch_i) = nobsl(batch_i) + 1
                        yb(:, nobsl(batch_i), batch_i) = obs_lc(oi)%obs_data(ok, oj)%pro_yb(:, n, m, ol)
                        dis(nobsl(batch_i), batch_i) = obs_lc(oi)%obs_data(ok, oj)%dis_yo(n, m, l)
                        rdiaginv(nobsl(batch_i), batch_i) = obs_lc(oi)%obs_data(ok, oj)%obs_rinv(n, m, ol)
                        rloc(nobsl(batch_i), batch_i) = gc

                        !print *, "index=", i, j, k, l
                        !print *, "ph=", current%ph(m,l), ",var name=", current%obs_varname(l)
                        !print *, "center_lat = ", center_lat
                        !print *, "center_lon = ", center_lon
                        ! print *, "yb(:, nobsl(batch_i), batch_i) = ", current%pro_yb(:, n, m, l)
                        !print *, "dis(nobsl(batch_i), batch_i) = ", current%dis_yo(n, m, l)
                        ! print *, "rdiaginv(nobsl(batch_i), batch_i) = ", current%obs_rinv(n, m, l)
                        !print *, "rloc(nobsl(batch_i), batch_i) = ", gc
                     else
                        ! call log_notice("number of observations out of limit!")
                        call log_error("number of observations out of limit!")
                        goto 10
                     end if

                  end do
               end do
            end if
10       end do
      end if
   end do

#undef current

! 10 end do

   !  do batch_i = 1, batch
   !      nobsl_sum = nobsl_sum + nobsl(batch_i)
   !      nobsl_sum_cnt = nobsl_sum_cnt + 1
   !      if (nobsl(batch_i) == 0) then
   !          !call log_notice('nobsl == 0')
   !      end if
   !  end do

   return!generate yb end

end subroutine
