! generate nobsl
subroutine get_yb_nobsl(sj, si, ej, ei, nobsl)
  integer, intent(in) :: sj, si, ej, ei
  integer, intent(out) :: nobsl

  real(8) :: center_lat, center_lon
  real(8) :: obs_dist
  real(8) :: gc

  integer :: i, j, k, l, m, n

  center_lat = grid_lat((sj + ej)/2)
  center_lon = grid_lon((si + ei)/2)

  nobsl = 0

#define current obs_ordered

  do l = 1, current%obs_num

    if (abs(current%lat(l)) <= obs_polar) then

      obs_dist = latlon_dist(current%lat(l), current%lon(l), &
                             center_lat, center_lon)

      if (gc_filter .eqv. .true.) then
        gc = schr2(obs_dist*1d0/local_dist)
      else
        gc = schr(obs_dist*1d0/local_dist)
      end if

      if (gc > 0) then
        nobsl = nobsl + current%obs_nz*current%obs_nvar
      end if

    end if
  end do

  ! write (*, '(a,i6)') "rank:"//to_str(letkf_rk)//", nobsl=", nobsl

#undef current

10 return!generate yb end

end subroutine

! generate yb & ayb matrix
subroutine gen_yb_dis(sj, si, ej, ei, nobsl, yb, dis, rdiaginv, rloc, debug_print)
  integer, intent(in) :: sj, si, ej, ei
  integer, intent(out) :: nobsl

  yb_type, intent(out) :: yb(ens, MAX_OBS)
  ayb_type, intent(out) :: dis(MAX_OBS)
  yb_type, intent(out) :: rdiaginv(MAX_OBS)
  yb_type, intent(out) :: rloc(MAX_OBS)
  logical, intent(inout) :: debug_print

  real(8) :: center_lat, center_lon
  real(8) :: obs_dist
  real(8) :: gc

  integer :: i, j, k, l, m, n
  integer :: padding_nobsl
  integer :: ol, ok, oj, oi

  center_lat = grid_lat((sj + ej)/2)
  center_lon = grid_lon((si + ei)/2)

  nobsl = 0

#define current obs_ordered

  do l = 1, current%obs_num

    if (abs(current%lat(l)) <= obs_polar) then

      obs_dist = latlon_dist(current%lat(l), current%lon(l), &
                             center_lat, center_lon)

      if (gc_filter .eqv. .true.) then
        gc = schr2(obs_dist*1d0/local_dist)
      else
        gc = schr(obs_dist*1d0/local_dist)
      end if

      ! call log_notice("gc = "//to_str(gc, 8)//", obs_dist = "//to_str(obs_dist, 8)//", local_dist = "//to_str(local_dist, 8))

      ! if (letkf_rk == 0 .or. letkf_rk == 7) then
      !   write (*, '(a,i6, a,i8, a,i8, a,es14.6, 6(a,f10.4))') &
      !     'rk=', letkf_rk, &
      !     ' nobsl=', nobsl, &
      !     ' obs_num=', current%obs_num, &
      !     ' dist=', obs_dist, &
      !     ' lat=', current%lat(l), &
      !     ' lon=', current%lon(l), &
      !     ' clat=', center_lat, &
      !     ' clon=', center_lon, &
      !     ' gc=', gc
      ! end if

      if (gc > 0) then
        ! if (pid == 0 .and. nobsl < 100) then
        !     print *, obs_dist, i, j, k, l, obs_dist, gc
        ! end if

        !obs_lc(lat)%obs_data(type, lon)%data(:::obs)
        ol = current%index_obs(l) ! 观测在其源进程中的编号
        ok = current%index_type(l) ! 观测类型(规则/非规则)
        oi = current%index_lat(l) ! 本进程对观测源进程的经度编号
        oj = current%index_lon(l) ! 本进程对观测源进程的纬度编号

        do m = 1, current%obs_nz
          do n = 1, current%obs_nvar

            if (nobsl < MAX_OBS) then
              nobsl = nobsl + 1
              yb(:, nobsl) = obs_lc(oi)%obs_data(ok, oj)%pro_yb(:, n, m, ol)
              dis(nobsl) = obs_lc(oi)%obs_data(ok, oj)%dis_yo(n, m, ol)
              rdiaginv(nobsl) = obs_lc(oi)%obs_data(ok, oj)%obs_rinv(n, m, ol)
              rloc(nobsl) = gc
              ! if (letkf_rk == 0 .or. letkf_rk == 3 .or. letkf_rk == 7) then
              !   write (*, '(a,i6, 5(a,f8.2), 7(a,i6), 4(a,es14.6))') &
              !     "rank:"//to_str(letkf_rk)//', varname='//obs_lc(oi)%obs_data(ok, oj)%obs_varname(n)//',nobsl=', nobsl, &
              !     ' lat=', current%lat(l), &
              !     ' lon=', current%lon(l), &
              !     ' center_lat=', center_lat, &
              !     ' center_lon=', center_lon, &
              !     ' obs_dist=', obs_dist, &
              !     ' l=', l, &
              !     ' ol=', ol, &
              !     ' ok=', ok, &
              !     ' oi=', oi, &
              !     ' oj=', oj, &
              !     ' n=', n, &
              !     ' m=', m, &
              !     ' | yb=', yb(1, nobsl), &
              !     ' dis=', dis(nobsl), &
              !     ' rinv=', rdiaginv(nobsl), &
              !     ' rloc=', rloc(nobsl)
              ! end if
            else
              ! if (debug_print) then
              !   call log_notice("number of observations out of limit!")
              !   debug_print = .false.
              ! end if
              call log_error("number of observations out of limit!")
              goto 10
            end if
          end do
        end do
      end if

    end if
  end do

#undef current

  ! write (*, '(a,i6)') "rank:"//to_str(letkf_rk)//", nobsl=", nobsl

! 10  padding_nobsl = 1
!     do while (nobsl > padding_nobsl)
!         padding_nobsl = padding_nobsl*2
!     end do
!     do while (nobsl < padding_nobsl)
!         nobsl = nobsl + 1

!         print *, "nobsl=", nobsl, " max obs = ", MAX_OBS, "padding=", padding_nobsl
!         yb(:, nobsl) = 0
!         dis(nobsl) = 0
!         rdiaginv(nobsl) = 0
!         rloc(nobsl) = 0
!     end do
  !if (mod(nobsl, 2) == 1) then
  !    nobsl = nobsl + 1

  !    yb(:, nobsl) = 0
  !    dis(nobsl) = 0
  !    rdiaginv(nobsl) = 0
  !    rloc(nobsl) = 0
  !end if

10 return!generate yb end

end subroutine

! generate yb & ayb matrix
subroutine gen_yb_dis_vertical(sj, si, ej, ei, nobsl, yb, dis, rdiaginv, rloc, lnp)

  integer, intent(in) :: sj, si, ej, ei
  integer, intent(in) :: nobsl

  yb_type, intent(out) :: yb(ens, nobsl)
  ayb_type, intent(out) :: dis(nobsl)
  yb_type, intent(out) :: rdiaginv(nobsl)
  yb_type, intent(out) :: rloc(nobsl)
  yb_type, intent(out) :: lnp(nobsl)

  real(8) :: center_lat, center_lon
  real(8) :: obs_dist
  real(8) :: gc

  integer :: i, j, k, l, m, n
  integer :: ol, ok, oj, oi

  integer :: obs_index

  center_lat = grid_lat((sj + ej)/2)
  center_lon = grid_lon((si + ei)/2)

  obs_index = 0

#define current obs_ordered

  do l = 1, current%obs_num

    if (abs(current%lat(l)) <= obs_polar) then

      obs_dist = latlon_dist(current%lat(l), current%lon(l), &
                             center_lat, center_lon)

      if (gc_filter .eqv. .true.) then
        gc = schr2(obs_dist*1d0/local_dist)
      else
        gc = schr(obs_dist*1d0/local_dist)
      end if

      if (gc > 0) then
        !if (global_xst+si-1==256 .and. global_yst+sj-1==128) then
        !   call log_notice("300debug "//to_str(current%lat(l),5)//" "//to_str(current%lon(l),5))
        !end if
        ! if (pid == 0 .and. nobsl < 100) then
        !     print *, obs_dist, i, j, k, l, obs_dist, gc
        ! end if
        ! if (global_xst+si-1 == 1 .and. global_yst+sj-1 == 1) then
        !    print *, "yb1debug ", current%lat(l), current%lon(l)
        ! end if

        ol = current%index_obs(l)
        ok = current%index_type(l)
        oi = current%index_lat(l)
        oj = current%index_lon(l)

        do m = 1, current%obs_nz
          do n = 1, current%obs_nvar
            if (obs_index < nobsl) then
              obs_index = obs_index + 1
              yb(:, obs_index) = obs_lc(oi)%obs_data(ok, oj)%pro_yb(:, n, m, ol)
              dis(obs_index) = obs_lc(oi)%obs_data(ok, oj)%dis_yo(n, m, ol)
              rdiaginv(obs_index) = obs_lc(oi)%obs_data(ok, oj)%obs_rinv(n, m, ol)
              lnp(obs_index) = log(obs_lc(oi)%obs_data(ok, oj)%ph(m, ol))
              rloc(obs_index) = gc

              ! if (letkf_rk == 0 .or. letkf_rk == 3 .or. letkf_rk == 7) then
              !   write (*, '(a,i6, 5(a,f8.2), 7(a,i6), 4(a,es14.6))') &
              !     "rank:"//to_str(letkf_rk)//', varname='//obs_lc(oi)%obs_data(ok, oj)%obs_varname(n)//',nobsl=', obs_index, &
              !     ' lat=', current%lat(l), &
              !     ' lon=', current%lon(l), &
              !     ' center_lat=', center_lat, &
              !     ' center_lon=', center_lon, &
              !     ' obs_dist=', obs_dist, &
              !     ' l=', l, &
              !     ' ol=', ol, &
              !     ' ok=', ok, &
              !     ' oi=', oi, &
              !     ' oj=', oj, &
              !     ' n=', n, &
              !     ' m=', m, &
              !     ' | yb=', yb(1, obs_index), &
              !     ' dis=', dis(obs_index), &
              !     ' rinv=', rdiaginv(obs_index), &
              !     ' rloc=', rloc(obs_index), &
              !     ' lnp=', lnp(obs_index)
              ! end if
            else
              call log_error("number of observations out of limit!")
              goto 10
            end if
          end do
        end do
      end if

    end if
  end do

#undef current

10 return!generate yb end

end subroutine

subroutine vertical_localization(r_loc_in, r_loc, nobsl, lnp, obs_lnp, center_k)

  yb_type, intent(in) :: r_loc_in(nobsl)
  yb_type, intent(out) :: r_loc(nobsl)
  integer, intent(in) :: nobsl

  ayb_type, intent(in) :: lnp
  ayb_type, intent(in) :: obs_lnp(1:nobsl)
  integer, intent(in) :: center_k

  integer :: i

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
10    end do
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
