#include "../prec_config.inc"
module da_output_mod

  use coupler_config, only: case_name, atm_mpas_sceneid, num_lon, num_lat, num_lev, lev_phs, da_nc_force_fp32
  use da_namelist_mod, only: lonstep => obs_stat_interval_lon, latstep => obs_stat_interval_lat, &
                             zstep => obs_stat_interval_vertical, mpas_num_lev_start, mpas_num_lev, ps_pos
  !use redis_mod
  use flogger
  use string
  use mpi
#if (defined(DIDA_X86) || defined(DIDA_USE_PNETCDF)) && !defined(DIDA_KP)
  use pnetcdf
#elif defined(DIDA_KP) && defined(DIDA_USE_PNETCDF)
#else
  use fiona
#endif
  use da_vert_coord_mod
  use mkdir_p_mod, only: mkdir_p

  implicit none

contains

  logical function must_use_double(varname)
    character(len=*), intent(in) :: varname
    select case (trim(adjustl(varname)))
    case ('q')
      must_use_double = .true.
    case default
      must_use_double = .false.
    end select
  end function

#if defined(DIDA_KP) && defined(DIDA_USE_PNETCDF)
  ! 参考 ckpt.f90：按 rank 生成树状目录路径，避免单目录文件过多
  subroutine da_bin_get_hier_path(fpath, rank, np)
    character(len=*), intent(out) :: fpath
    integer, intent(in) :: rank, np

    integer, parameter :: MAX_CHILDREN = 300
    integer :: depth, level, idx, d
    integer(kind=8) :: cap
    character(len=16) :: idx_str

    depth = 1
    cap = int(MAX_CHILDREN, kind=8)
    do while (cap < int(np, kind=8))
      depth = depth + 1
      cap = cap * int(MAX_CHILDREN, kind=8)
    end do

    fpath = ''
    d = 1
    do level = 1, depth - 1
      d = d * MAX_CHILDREN
    end do

    do level = 1, depth
      idx = mod(rank/d, MAX_CHILDREN)
      write (idx_str, '(i3.3)') idx
      if (len_trim(fpath) > 0) then
        fpath = trim(fpath)//'/d_'//trim(idx_str)
      else
        fpath = 'd_'//trim(idx_str)
      end if
      if (d > 1) d = d/MAX_CHILDREN
    end do
  end subroutine da_bin_get_hier_path
#endif

#if (defined(DIDA_X86) || defined(DIDA_USE_PNETCDF)) && !defined(DIDA_KP)
#warning "using pnetcdf"
  subroutine da_output_nc(pid, MPI_DA_GROUP, latids, latide, lonids, lonide, &
                          da_2d_num, da_3d_num, da_var_name_list, date_char, axb, axa, spread_b, spread_a)
    integer, intent(in) :: pid
    integer, intent(in) :: latids, latide, lonids, lonide !进程起止经纬度id号
    integer, intent(in) :: da_2d_num, da_3d_num
    character(len=20), dimension(da_2d_num + da_3d_num), intent(in) :: da_var_name_list ! var sort of axb and axa
    character(12), intent(in) :: date_char ! time %y%m%d%hh%mm
    axb_type, intent(in) :: axb(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1) ! mean bg field
    axb_type, intent(in) :: axa(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1) ! mean an field
    axb_type, intent(in) :: spread_b(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)
    axb_type, intent(in) :: spread_a(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)

    integer :: i, j, k, ii, jj, kk, m, n, var, tl, tk, ik

    character(5) :: num_lon_str, num_lat_str
    character(256) :: hash_key, hash_key_amb, hash_key_axb, var_key

    ! netcdf var
    integer, intent(in) :: MPI_DA_GROUP
    integer(kind=MPI_OFFSET_KIND) start1(3), count1(3)
    integer(kind=MPI_OFFSET_KIND) start2(2), count2(2)
    integer(kind=MPI_OFFSET_KIND) start3(1), count3(1)
    integer(kind=MPI_OFFSET_KIND) :: num_lon_out, num_lat_out, num_lev_out
    integer(kind=MPI_OFFSET_KIND) :: latids_out, latide_out, lonids_out, lonide_out
    integer(kind=MPI_OFFSET_KIND) :: latids_out_loc, latide_out_loc, lonids_out_loc, lonide_out_loc

    integer :: ncid_amb, ncid_axb
    integer :: cmode
    integer :: ierr
    integer :: ival(1)
    integer :: varid_amb(da_2d_num + da_3d_num)
    integer :: varid_axb(da_2d_num + da_3d_num)
    integer :: varid_sb(da_2d_num + da_3d_num)
    integer :: varid_sa(da_2d_num + da_3d_num)
    integer :: nc_dtype
    integer :: dim_lon, dim_lat, dim_lev
    integer :: dimids2(2), dimids3(3)

    axb_type, allocatable, dimension(:, :, :) :: tmp_3d
    axb_type, allocatable, dimension(:, :) :: tmp_2d
    real(4), allocatable, dimension(:, :, :) :: tmp_3d_fp32 ! do not modify its date type
    real(4), allocatable, dimension(:, :) :: tmp_2d_fp32 ! do not modify its date type
    logical :: fp64_cast_to_fp32
    integer, allocatable, dimension(:) :: levdeg

    call GPTLstart("da_output_nc_prepare")
    ! do i = 1, da_2d_num + da_3d_num*num_lev
    !   do j = 1, latide - latids + 1
    !     do k = 1, lonide - lonids + 1
    !       if (isnan(axb(i, j, k))) print *, "pid=", pid, 'bg nan'
    !       if (isnan(axa(i, j, k))) print *, "pid=", pid, 'an nan'
    !     end do
    !   end do
    ! end do
    lonids_out = int(ceiling((float(lonids) - 1.0)/float(lonstep))) + 1
    lonids_out_loc = (lonids_out - 1)*lonstep + 1 - lonids + 1
    if (lonide == num_lon .and. (mod((float(num_lon) - 1.0), float(lonstep)) .ne. 0)) then
      lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 2
      lonide_out_loc = num_lon - lonids + 1
    else
      lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 1
      lonide_out_loc = (lonide_out - 1)*lonstep + 1 - lonids + 1
    end if

    latids_out = int(ceiling((float(latids) - 1.0)/float(latstep))) + 1
    latids_out_loc = (latids_out - 1)*latstep + 1 - latids + 1
    if (latide == num_lat .and. (mod((float(num_lat) - 1.0), float(latstep)) .ne. 0)) then
      latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 2
      latide_out_loc = num_lat - latids + 1
    else
      latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 1
      latide_out_loc = (latide_out - 1)*latstep + 1 - latids + 1
    end if

    if (mod(float(num_lon) - 1.0, float(lonstep)) == 0) then
      num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 1
    else
      num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 2
    end if

    if (mod(float(num_lat) - 1.0, float(latstep)) == 0) then
      num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 1
    else
      num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 2
    end if

    num_lev_out = (mpas_num_lev - mpas_num_lev_start)/zstep + 1

    write (num_lon_str, "(i5)") num_lon
    write (num_lat_str, "(i5)") num_lat

    hash_key_amb = "ambfield_"//trim(adjustl(case_name))//"_"// &
                   trim(adjustl(atm_mpas_sceneid))//'_'// &
                   trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str))// &
                   "_"//trim(adjustl(date_char))//".nc"
    hash_key_axb = "axbfield_"//trim(adjustl(case_name))//"_"// &
                   trim(adjustl(atm_mpas_sceneid))//'_'// &
                   trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str))// &
                   "_"//trim(adjustl(date_char))//".nc"

    call log_print_root("da_output pnetcdf: da_2d_num="//to_str(da_2d_num)//", da_3d_num="//to_str(da_3d_num)// &
      ", date_char="//trim(date_char)//", lonstep="//to_str(lonstep)//", latstep="//to_str(latstep)// &
      ", zstep="//to_str(zstep)//", output_num_lev="//to_str(num_lev_out))

    ! pnetcdf prepare
    cmode = IOR(NF90_CLOBBER, NF90_64BIT_OFFSET)
    ierr = nf90mpi_create(MPI_DA_GROUP, trim(adjustl(hash_key_amb)), cmode, MPI_INFO_NULL, ncid_amb)
    ierr = nf90mpi_create(MPI_DA_GROUP, trim(adjustl(hash_key_axb)), cmode, MPI_INFO_NULL, ncid_axb)
    ! amb attrs
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "num_lon", num_lon)
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "num_lat", num_lat)
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "num_lev", num_lev)
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "num_lev_stride", zstep)
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "output_num_lev", num_lev_out)
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "da_2d_num", da_2d_num)
    ierr = nf90mpi_put_att(ncid_amb, NF90_GLOBAL, "da_3d_num", da_3d_num)
    ! axb attrs
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "num_lon", num_lon)
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "num_lat", num_lat)
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "num_lev", num_lev)
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "num_lev_stride", zstep)
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "output_num_lev", num_lev_out)
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "da_2d_num", da_2d_num)
    ierr = nf90mpi_put_att(ncid_axb, NF90_GLOBAL, "da_3d_num", da_3d_num)

    ! amb dims
    ierr = nf90mpi_def_dim(ncid_amb, "lon", num_lon_out, dim_lon)
    ierr = nf90mpi_def_dim(ncid_amb, "lat", num_lat_out, dim_lat)
    ierr = nf90mpi_def_dim(ncid_amb, "lev", num_lev_out, dim_lev)
    ! axb dims
    ierr = nf90mpi_def_dim(ncid_axb, "lon", num_lon_out, dim_lon)
    ierr = nf90mpi_def_dim(ncid_axb, "lat", num_lat_out, dim_lat)
    ierr = nf90mpi_def_dim(ncid_axb, "lev", num_lev_out, dim_lev)

    ! 2d var
    dimids2 = (/dim_lon, dim_lat/)
    do i = 1, da_2d_num
      if ((ayb_size == 4 .or. da_nc_force_fp32) .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        nc_dtype = NF90_FLOAT
      else
        nc_dtype = NF90_DOUBLE
      end if
      ierr = nf90mpi_def_var(ncid_amb, trim(adjustl(da_var_name_list(i))), nc_dtype, dimids2, varid_amb(i))
      ierr = nf90mpi_def_var(ncid_axb, trim(adjustl(da_var_name_list(i))), nc_dtype, dimids2, varid_axb(i))
      ierr = nf90mpi_def_var(ncid_axb, 'spread_b_'//trim(adjustl(da_var_name_list(i))), nc_dtype, dimids2, varid_sb(i))
      ierr = nf90mpi_def_var(ncid_axb, 'spread_a_'//trim(adjustl(da_var_name_list(i))), nc_dtype, dimids2, varid_sa(i))
    end do

    ! 3d var
    dimids3 = (/dim_lon, dim_lat, dim_lev/)
    do i = 1, da_3d_num
      if ((ayb_size == 4 .or. da_nc_force_fp32) .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        nc_dtype = NF90_FLOAT
      else
        nc_dtype = NF90_DOUBLE
      end if
      ierr = nf90mpi_def_var(ncid_amb, trim(adjustl(da_var_name_list(da_2d_num + i))), nc_dtype, dimids3, varid_amb(da_2d_num + i))
      if (ierr /= 0) then
        call log_error(to_str(ierr))
      end if
      ierr = nf90mpi_def_var(ncid_axb, trim(adjustl(da_var_name_list(da_2d_num + i))), nc_dtype, dimids3, varid_axb(da_2d_num + i))
      ierr = nf90mpi_def_var(ncid_axb, 'spread_b_'//trim(adjustl(da_var_name_list(da_2d_num + i))), nc_dtype, dimids3, varid_sb(da_2d_num + i))
      ierr = nf90mpi_def_var(ncid_axb, 'spread_a_'//trim(adjustl(da_var_name_list(da_2d_num + i))), nc_dtype, dimids3, varid_sa(da_2d_num + i))
    end do
    ! end def
    ierr = nf90mpi_enddef(ncid_amb)
    ierr = nf90mpi_enddef(ncid_axb)

    ! mem alloc
    fp64_cast_to_fp32 = yb_size == 8 .and. da_nc_force_fp32
    ! print *, "fp64_cast_to_fp32=", fp64_cast_to_fp32
    allocate (tmp_3d(lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out))
    allocate (tmp_2d(lonide_out - lonids_out + 1, latide_out - latids_out + 1))
    if (fp64_cast_to_fp32) then
      allocate (tmp_3d_fp32(lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out))
      allocate (tmp_2d_fp32(lonide_out - lonids_out + 1, latide_out - latids_out + 1))
    end if
    allocate (levdeg(1:num_lev_out))
    call GPTLstop("da_output_nc_prepare")

    call GPTLstart("da_output_nc_2d")
    ! output lev
    ! k = 1
    ! do i = mpas_num_lev_start, mpas_num_lev, zstep
    !   levdeg(k) = i
    !   k = k + 1
    ! end do
    ! start_arr(1) = 0
    ! count_arr(1) = num_lev_out
    ! ierr =  nf90mpi_put_var_all(ncid_amb, varid_lev, start_arr, count_arr, levdeg, ierr)

    ! call fiona_output(fid0, 'lev', levdeg(1:num_lev_out))
    ! call fiona_output(fid1, 'lev', levdeg(1:num_lev_out))

    ! write into nc
    do i = 1, da_2d_num
      start2 = [lonids_out, latids_out]
      count2 = [lonide_out - lonids_out + int(1, kind=8), latide_out - latids_out + int(1, kind=8)]
      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = axa(i, jj, ii) - axb(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_amb, varid_amb(i), tmp_2d_fp32, start2, count2)
      else
        ierr = nf90mpi_put_var_all(ncid_amb, varid_amb(i), tmp_2d, start2, count2)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = axb(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_axb, varid_axb(i), tmp_2d_fp32, start2, count2)
      else
        ierr = nf90mpi_put_var_all(ncid_axb, varid_axb(i), tmp_2d, start2, count2)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = spread_b(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sb(i), tmp_2d_fp32, start2, count2)
      else
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sb(i), tmp_2d, start2, count2)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = spread_a(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sa(i), tmp_2d_fp32, start2, count2)
      else
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sa(i), tmp_2d, start2, count2)
      end if
    end do
    call GPTLstop("da_output_nc_2d")

    call GPTLstart("da_output_nc_3d")
    do i = 1, da_3d_num
      start1 = [lonids_out, latids_out, int(1, kind=8)]
      count1 = [lonide_out - lonids_out + int(1, kind=8), latide_out - latids_out + int(1, kind=8), num_lev_out]
      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = axa(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii) &
                                - axb(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_amb, varid_amb(da_2d_num + i), tmp_3d_fp32, start1, count1)
      else
        ierr = nf90mpi_put_var_all(ncid_amb, varid_amb(da_2d_num + i), tmp_3d, start1, count1)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = axb(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_axb, varid_axb(da_2d_num + i), tmp_3d_fp32, start1, count1)
      else
        ierr = nf90mpi_put_var_all(ncid_axb, varid_axb(da_2d_num + i), tmp_3d, start1, count1)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = spread_b(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sb(da_2d_num + i), tmp_3d_fp32, start1, count1)
      else
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sb(da_2d_num + i), tmp_3d, start1, count1)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = spread_a(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sa(da_2d_num + i), tmp_3d_fp32, start1, count1)
      else
        ierr = nf90mpi_put_var_all(ncid_axb, varid_sa(da_2d_num + i), tmp_3d, start1, count1)
      end if
    end do
    call GPTLstop("da_output_nc_3d")

    ierr = nf90mpi_close(ncid_amb)
    ierr = nf90mpi_close(ncid_axb)
    deallocate (levdeg)
    deallocate (tmp_3d)
    deallocate (tmp_2d)
    if (fp64_cast_to_fp32) then
      deallocate (tmp_3d_fp32)
      deallocate (tmp_2d_fp32)
    end if

  end subroutine da_output_nc
#elif defined(DIDA_KP) && defined(DIDA_USE_PNETCDF)
#warning "DIDA_KP should use pnetcdf(but use N-N_write_bin)"
  subroutine da_output_nc(pid, MPI_DA_GROUP, latids, latide, lonids, lonide, &
                          da_2d_num, da_3d_num, da_var_name_list, date_char, axb, axa, spread_b, spread_a)
    integer, intent(in) :: pid
    integer, intent(in) :: MPI_DA_GROUP
    integer, intent(in) :: latids, latide, lonids, lonide
    integer, intent(in) :: da_2d_num, da_3d_num
    character(len=20), dimension(da_2d_num + da_3d_num), intent(in) :: da_var_name_list
    character(12), intent(in) :: date_char
    axb_type, intent(in) :: axb(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)
    axb_type, intent(in) :: axa(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)
    axb_type, intent(in) :: spread_b(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)
    axb_type, intent(in) :: spread_a(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)

    integer :: i, ii, jj, k, kk
    integer :: num_lon_out, num_lat_out, num_lev_out
    integer :: lonids_out, lonide_out, latids_out, latide_out
    integer :: nx_loc, ny_loc
    integer :: fu_amb, fu_axb
    integer :: nproc, ierr
    character(512) :: fname_amb, fname_axb
    character(5) :: num_lon_str, num_lat_str
    character(8) :: pid_str
    character(256) :: base_dir, prefix_amb, prefix_axb, hier_path
    real(4), allocatable, dimension(:, :, :) :: tmp_3d_fp32
    real(4), allocatable, dimension(:, :) :: tmp_2d_fp32
    logical, save :: dirs_created = .false.

    call GPTLstart("da_output_nc_prepare")

    call mpi_comm_size(MPI_DA_GROUP, nproc, ierr)

    lonids_out = int(ceiling((float(lonids) - 1.0)/float(lonstep))) + 1
    if (lonide == num_lon .and. (mod((float(num_lon) - 1.0), float(lonstep)) .ne. 0)) then
      lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 2
    else
      lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 1
    end if

    latids_out = int(ceiling((float(latids) - 1.0)/float(latstep))) + 1
    if (latide == num_lat .and. (mod((float(num_lat) - 1.0), float(latstep)) .ne. 0)) then
      latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 2
    else
      latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 1
    end if

    if (mod(float(num_lon) - 1.0, float(lonstep)) == 0) then
      num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 1
    else
      num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 2
    end if

    if (mod(float(num_lat) - 1.0, float(latstep)) == 0) then
      num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 1
    else
      num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 2
    end if

    num_lev_out = (mpas_num_lev - mpas_num_lev_start)/zstep + 1
    nx_loc = lonide_out - lonids_out + 1
    ny_loc = latide_out - latids_out + 1

    allocate (tmp_2d_fp32(nx_loc, ny_loc))
    allocate (tmp_3d_fp32(nx_loc, ny_loc, num_lev_out))

    write (num_lon_str, "(i5)") num_lon
    write (num_lat_str, "(i5)") num_lat
    write (pid_str, '(i8.8)') pid

    base_dir = 'letkf_output_nc_to_bin'
    prefix_amb = 'ambfield_'//trim(adjustl(case_name))//'_'// &
                 trim(adjustl(atm_mpas_sceneid))//'_'// &
                 trim(adjustl(num_lon_str))//'x'//trim(adjustl(num_lat_str))
    prefix_axb = 'axbfield_'//trim(adjustl(case_name))//'_'// &
                 trim(adjustl(atm_mpas_sceneid))//'_'// &
                 trim(adjustl(num_lon_str))//'x'//trim(adjustl(num_lat_str))

    call da_bin_get_hier_path(hier_path, pid, nproc)

    fname_amb = trim(base_dir)//'/'//trim(prefix_amb)//'/'//trim(hier_path)// &
                '/rank_'//trim(pid_str)//'_'//trim(adjustl(date_char))//'.bin'
    fname_axb = trim(base_dir)//'/'//trim(prefix_axb)//'/'//trim(hier_path)// &
                '/rank_'//trim(pid_str)//'_'//trim(adjustl(date_char))//'.bin'

    if (.not. dirs_created) then
      block
        integer, parameter :: MKDIR_GROUP_SIZE = 16
        integer :: grp_start, grp_end, r
        character(256) :: grp_hier_path

        grp_start = (pid / MKDIR_GROUP_SIZE) * MKDIR_GROUP_SIZE
        grp_end = min(grp_start + MKDIR_GROUP_SIZE - 1, nproc - 1)

        if (pid == grp_start) then
          do r = grp_start, grp_end
            call da_bin_get_hier_path(grp_hier_path, r, nproc)
            call mkdir_p(trim(base_dir)//'/'//trim(prefix_amb)//'/'//trim(grp_hier_path))
            call mkdir_p(trim(base_dir)//'/'//trim(prefix_axb)//'/'//trim(grp_hier_path))
          end do
        end if
        call MPI_Barrier(MPI_DA_GROUP, ierr)
      end block
      dirs_created = .true.
    end if

    call log_print_root("da_output bin: da_2d_num="//to_str(da_2d_num)//", da_3d_num="//to_str(da_3d_num)// &
      ", date_char="//trim(date_char)//", lonstep="//to_str(lonstep)//", latstep="//to_str(latstep)// &
      ", zstep="//to_str(zstep)//", output_num_lev="//to_str(num_lev_out))

    open (newunit=fu_amb, file=trim(fname_amb), access='stream', form='unformatted', status='replace')
    open (newunit=fu_axb, file=trim(fname_axb), access='stream', form='unformatted', status='replace')

    write (fu_amb) int(num_lon_out, 4), int(num_lat_out, 4), int(num_lev_out, 4), &
                   int(da_2d_num, 4), int(da_3d_num, 4)
    write (fu_amb) da_var_name_list
    write (fu_amb) int(lonids_out, 4), int(lonide_out, 4), int(latids_out, 4), int(latide_out, 4)

    write (fu_axb) int(num_lon_out, 4), int(num_lat_out, 4), int(num_lev_out, 4), &
                   int(da_2d_num, 4), int(da_3d_num, 4)
    write (fu_axb) da_var_name_list
    write (fu_axb) int(lonids_out, 4), int(lonide_out, 4), int(latids_out, 4), int(latide_out, 4)

    call GPTLstop("da_output_nc_prepare")

    call GPTLstart("da_output_nc_2d")
    do i = 1, da_2d_num
      do ii = 1, nx_loc
        do jj = 1, ny_loc
          tmp_2d_fp32(ii, jj) = real(axa(i, jj, ii) - axb(i, jj, ii), kind=4)
        end do
      end do
      write (fu_amb) tmp_2d_fp32

      do ii = 1, nx_loc
        do jj = 1, ny_loc
          tmp_2d_fp32(ii, jj) = real(axb(i, jj, ii), kind=4)
        end do
      end do
      write (fu_axb) tmp_2d_fp32

      do ii = 1, nx_loc
        do jj = 1, ny_loc
          tmp_2d_fp32(ii, jj) = real(spread_b(i, jj, ii), kind=4)
        end do
      end do
      write (fu_axb) tmp_2d_fp32

      do ii = 1, nx_loc
        do jj = 1, ny_loc
          tmp_2d_fp32(ii, jj) = real(spread_a(i, jj, ii), kind=4)
        end do
      end do
      write (fu_axb) tmp_2d_fp32
    end do
    call GPTLstop("da_output_nc_2d")

    call GPTLstart("da_output_nc_3d")
    do i = 1, da_3d_num
      do ii = 1, nx_loc
        do jj = 1, ny_loc
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d_fp32(ii, jj, k) = real(axa(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii) &
                                        - axb(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii), kind=4)
            k = k + 1
          end do
        end do
      end do
      write (fu_amb) tmp_3d_fp32

      do ii = 1, nx_loc
        do jj = 1, ny_loc
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d_fp32(ii, jj, k) = real(axb(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii), kind=4)
            k = k + 1
          end do
        end do
      end do
      write (fu_axb) tmp_3d_fp32

      do ii = 1, nx_loc
        do jj = 1, ny_loc
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d_fp32(ii, jj, k) = real(spread_b(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii), kind=4)
            k = k + 1
          end do
        end do
      end do
      write (fu_axb) tmp_3d_fp32

      do ii = 1, nx_loc
        do jj = 1, ny_loc
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d_fp32(ii, jj, k) = real(spread_a(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii), kind=4)
            k = k + 1
          end do
        end do
      end do
      write (fu_axb) tmp_3d_fp32
    end do
    call GPTLstop("da_output_nc_3d")

    close (fu_amb)
    close (fu_axb)
    deallocate (tmp_2d_fp32)
    deallocate (tmp_3d_fp32)

  end subroutine da_output_nc
#else
#warning "using fiona (no pnetcdf)"
  subroutine da_output_nc(pid, MPI_DA_GROUP, latids, latide, lonids, lonide, &
                          da_2d_num, da_3d_num, da_var_name_list, date_char, axb, axa, spread_b, spread_a)
    ! type(c_ptr), intent(in) :: rc !redis connect
    integer, intent(in) :: pid
    integer, intent(in) :: latids, latide, lonids, lonide !进程起止经纬度id号
    integer, intent(in) :: da_2d_num, da_3d_num
    character(len=20), dimension(da_2d_num + da_3d_num), intent(in) :: da_var_name_list ! var sort of axb and axa
    character(12), intent(in) :: date_char ! time %y%m%d%hh%mm
    axb_type, intent(in) :: axb(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1) ! mean bg field
    axb_type, intent(in) :: axa(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1) ! mean an field
    axb_type, intent(in) :: spread_b(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)
    axb_type, intent(in) :: spread_a(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)

    integer :: i, j, k, ii, jj, kk, m, n, var, tl, tk, ik

    character(5) :: num_lon_str, num_lat_str
    character(256) :: hash_key, hash_key_amb, hash_key_axb, var_key

    ! netcdf var
    integer, intent(in) :: MPI_DA_GROUP
    character*20 fid0, fid1
    integer start1(3), count1(3)
    integer start2(2), count2(2)
    integer start3(1), count3(1)
    integer :: num_lon_out, num_lat_out, num_lev_out
    integer :: latids_out, latide_out, lonids_out, lonide_out
    integer :: latids_out_loc, latide_out_loc, lonids_out_loc, lonide_out_loc
    character(len=2) :: fiona_fp64 = 'r8'
    character(len=2) :: fiona_fp32 = 'r4'
    character(len=2) :: fiona_dtype

    axb_type, allocatable, dimension(:, :, :) :: tmp_3d
    axb_type, allocatable, dimension(:, :) :: tmp_2d
    real(4), allocatable, dimension(:, :, :) :: tmp_3d_fp32 ! do not modify its date type
    real(4), allocatable, dimension(:, :) :: tmp_2d_fp32 ! do not modify its date type
    logical :: fp64_cast_to_fp32
    integer, allocatable, dimension(:) :: levdeg

    call fiona_init()
    call GPTLstart("da_output_nc_prepare")
    ! do k = 1, lonide - lonids + 1
    !   do j = 1, latide - latids + 1
    !     do i = 1, da_2d_num + da_3d_num*num_lev
    !       if (isnan(axb(i, j, k))) print *, "pid=", pid, 'bg nan'
    !       if (isnan(axa(i, j, k))) print *, "pid=", pid, 'an nan'
    !     end do
    !   end do
    ! end do
    lonids_out = int(ceiling((float(lonids) - 1.0)/float(lonstep))) + 1
    lonids_out_loc = (lonids_out - 1)*lonstep + 1 - lonids + 1
    if (lonide == num_lon .and. (mod((float(num_lon) - 1.0), float(lonstep)) .ne. 0)) then
      lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 2
      lonide_out_loc = num_lon - lonids + 1
    else
      lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 1
      lonide_out_loc = (lonide_out - 1)*lonstep + 1 - lonids + 1
    end if

    latids_out = int(ceiling((float(latids) - 1.0)/float(latstep))) + 1
    latids_out_loc = (latids_out - 1)*latstep + 1 - latids + 1
    if (latide == num_lat .and. (mod((float(num_lat) - 1.0), float(latstep)) .ne. 0)) then
      latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 2
      latide_out_loc = num_lat - latids + 1
    else
      latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 1
      latide_out_loc = (latide_out - 1)*latstep + 1 - latids + 1
    end if

    if (mod(float(num_lon) - 1.0, float(lonstep)) == 0) then
      num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 1
    else
      num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 2
    end if

    if (mod(float(num_lat) - 1.0, float(latstep)) == 0) then
      num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 1
    else
      num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 2
    end if

    num_lev_out = (mpas_num_lev - mpas_num_lev_start)/zstep + 1

    write (num_lon_str, "(i5)") num_lon
    write (num_lat_str, "(i5)") num_lat
    fid0 = 'amb'
    fid1 = 'axb'

    hash_key_amb = "ambfield_"//trim(adjustl(case_name))//"_"// &
                   trim(adjustl(atm_mpas_sceneid))//'_'// &
                   trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str))// &
                   "_"//trim(adjustl(date_char))//".nc"
    hash_key_axb = "axbfield_"//trim(adjustl(case_name))//"_"// &
                   trim(adjustl(atm_mpas_sceneid))//'_'// &
                   trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str))// &
                   "_"//trim(adjustl(date_char))//".nc"

    call log_print_root("da_output fiona: da_2d_num="//to_str(da_2d_num)//", da_3d_num="//to_str(da_3d_num)// &
      ", date_char="//trim(date_char)//", lonstep="//to_str(lonstep)//", latstep="//to_str(latstep)// &
      ", zstep="//to_str(zstep)//", output_num_lev="//to_str(num_lev_out))

    ! invoke before in dafatm_coupling
    ! call fiona_init()
    call fiona_create_dataset(fid0, file_path=trim(adjustl(hash_key_amb)), mpi_comm=MPI_DA_GROUP)
    call fiona_add_att(fid0, 'num_lon', num_lon)
    call fiona_add_att(fid0, 'num_lat', num_lat)
    call fiona_add_att(fid0, 'num_lev', num_lev)
    call fiona_add_att(fid0, 'num_lev_stride', zstep)
    call fiona_add_att(fid0, 'output_num_lev', num_lev_out)
    call fiona_add_att(fid0, 'da_2d_num', da_2d_num)
    call fiona_add_att(fid0, 'da_3d_num', da_3d_num)
    call fiona_add_dim(fid0, 'lon', size=num_lon_out, add_var=.true., decomp=.true.)
    call fiona_add_dim(fid0, 'lat', size=num_lat_out, add_var=.true., decomp=.true.)
    call fiona_add_dim(fid0, 'lev', size=num_lev_out, add_var=.true., decomp=.false.)

    call fiona_create_dataset(fid1, file_path=trim(adjustl(hash_key_axb)), mpi_comm=MPI_DA_GROUP)
    call fiona_add_att(fid1, 'num_lon', num_lon)
    call fiona_add_att(fid1, 'num_lat', num_lat)
    call fiona_add_att(fid1, 'num_lev', num_lev)
    call fiona_add_att(fid1, 'num_lev_stride', zstep)
    call fiona_add_att(fid1, 'output_num_lev', num_lev_out)
    call fiona_add_att(fid1, 'da_2d_num', da_2d_num)
    call fiona_add_att(fid1, 'da_3d_num', da_3d_num)
    call fiona_add_dim(fid1, 'lon', size=num_lon_out, add_var=.false., decomp=.true.)
    call fiona_add_dim(fid1, 'lat', size=num_lat_out, add_var=.false., decomp=.true.)
    call fiona_add_dim(fid1, 'lev', size=num_lev_out, add_var=.true., decomp=.false.)

    do i = 1, da_2d_num
      if ((ayb_size == 4 .or. da_nc_force_fp32) .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        ! print *, "da_output_nc: use fp32 for 2d variable "//trim(adjustl(da_var_name_list(i)))
        fiona_dtype = fiona_fp32
      else
        ! print *, "da_output_nc: use fp64 for 2d variable "//trim(adjustl(da_var_name_list(i)))
        fiona_dtype = fiona_fp64
      end if
      call fiona_add_var(fid0, trim(adjustl(da_var_name_list(i))), &
                         long_name=trim(adjustl(da_var_name_list(i))), &
                         units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
      call fiona_add_var(fid1, trim(adjustl(da_var_name_list(i))), &
                         long_name=trim(adjustl(da_var_name_list(i))), &
                         units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
      call fiona_add_var(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(i))), &
                         long_name='spread of '//trim(adjustl(da_var_name_list(i)))//' in background field', &
                         units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
      call fiona_add_var(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(i))), &
                         long_name='spread of '//trim(adjustl(da_var_name_list(i)))//' in analysis field', &
                         units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
    end do

    do i = 1, da_3d_num
      if ((ayb_size == 4 .or. da_nc_force_fp32) .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        ! print *, "da_output_nc: use fp32 for 3d variable "//trim(adjustl(da_var_name_list(i)))
        fiona_dtype = fiona_fp32
      else
        ! print *, "da_output_nc: use fp64 for 3d variable "//trim(adjustl(da_var_name_list(i)))
        fiona_dtype = fiona_fp64
      end if
      call fiona_add_var(fid0, trim(adjustl(da_var_name_list(da_2d_num + i))), &
                         long_name=trim(adjustl(da_var_name_list(da_2d_num + i))), &
                         units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
      call fiona_add_var(fid1, trim(adjustl(da_var_name_list(da_2d_num + i))), &
                         long_name=trim(adjustl(da_var_name_list(da_2d_num + i))), &
                         units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
      call fiona_add_var(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(da_2d_num + i))), &
                         long_name='spread of '//trim(adjustl(da_var_name_list(da_2d_num + i)))//' in background field', &
                         units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
      call fiona_add_var(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(da_2d_num + i))), &
                         long_name='spread of '//trim(adjustl(da_var_name_list(da_2d_num + i)))//' in analysis field', &
                         units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
    end do

    call fiona_start_output(fid0)
    call fiona_start_output(fid1)

    fp64_cast_to_fp32 = yb_size == 8 .and. da_nc_force_fp32
    ! print *, "fp64_cast_to_fp32=", fp64_cast_to_fp32
    allocate (tmp_3d(lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out))
    allocate (tmp_2d(lonide_out - lonids_out + 1, latide_out - latids_out + 1))
    if (fp64_cast_to_fp32) then
      allocate (tmp_3d_fp32(lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out))
      allocate (tmp_2d_fp32(lonide_out - lonids_out + 1, latide_out - latids_out + 1))
    end if
    allocate (levdeg(1:num_lev_out))

    k = 1
    do i = mpas_num_lev_start, mpas_num_lev, zstep
      levdeg(k) = i
      k = k + 1
    end do

    call GPTLstop("da_output_nc_prepare")

    call GPTLstart("da_output_nc_2d")

    call fiona_output(fid0, 'lev', levdeg(1:num_lev_out))
    call fiona_output(fid1, 'lev', levdeg(1:num_lev_out))

    ! write into nc
    do i = 1, da_2d_num
      start2 = [lonids_out, latids_out]
      count2 = [lonide_out - lonids_out + 1, latide_out - latids_out + 1]
      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = axa(i, jj, ii) - axb(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        call fiona_output(fid0, trim(adjustl(da_var_name_list(i))), tmp_2d_fp32, start=start2, count=count2)
      else
        call fiona_output(fid0, trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = axb(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        call fiona_output(fid1, trim(adjustl(da_var_name_list(i))), tmp_2d_fp32, start=start2, count=count2)
      else
        call fiona_output(fid1, trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = spread_b(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        call fiona_output(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(i))), tmp_2d_fp32, start=start2, count=count2)
      else
        call fiona_output(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          tmp_2d(ii, jj) = spread_a(i, jj, ii)
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
        tmp_2d_fp32 = real(tmp_2d, kind=4)
        call fiona_output(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(i))), tmp_2d_fp32, start=start2, count=count2)
      else
        call fiona_output(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)
      end if
    end do
    call GPTLstop("da_output_nc_2d")

    call GPTLstart("da_output_nc_3d")
    do i = 1, da_3d_num
      start1 = [lonids_out, latids_out, 1]
      count1 = [lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out]
      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = axa(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii) &
                                - axb(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        call fiona_output(fid0, trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d_fp32, start=start1, count=count1)
      else
        call fiona_output(fid0, trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, start=start1, count=count1)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = axb(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        call fiona_output(fid1, trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d_fp32, start=start1, count=count1)
      else
        call fiona_output(fid1, trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, start=start1, count=count1)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = spread_b(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        call fiona_output(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d_fp32, &
                          start=start1, count=count1)
      else
        call fiona_output(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, &
                          start=start1, count=count1)
      end if

      do ii = 1, lonide_out - lonids_out + 1
        do jj = 1, latide_out - latids_out + 1
          k = 1
          do kk = mpas_num_lev_start, mpas_num_lev, zstep
            tmp_3d(ii, jj, k) = spread_a(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
            k = k + 1
          end do
        end do
      end do
      if (fp64_cast_to_fp32 .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
        tmp_3d_fp32 = real(tmp_3d, kind=4)
        call fiona_output(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d_fp32, &
                          start=start1, count=count1)
      else
        call fiona_output(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, &
                          start=start1, count=count1)
      end if
    end do

    call GPTLstop("da_output_nc_3d")

    call fiona_end_output(fid0)
    call fiona_end_output(fid1)
    deallocate (levdeg)
    deallocate (tmp_3d)
    deallocate (tmp_2d)
    if (fp64_cast_to_fp32) then
      deallocate (tmp_3d_fp32)
      deallocate (tmp_2d_fp32)
    end if

  end subroutine da_output_nc
#endif

  ! 使用 MPI_Gatherv：各 rank 打包本地块，gather 到 rank0 后写 bin。temp_data 由调用方传入，未分配时在 rank0 分配，不在此处 deallocate。
  subroutine da_output_bin(MPI_DA_GROUP, myrank, lsize_da, xst, xed, yst, yed, &
                           local_nlat, local_nlon, num_lon, num_lat, dnn_max, da_nmax, &
                           num_grids, curr_time_str, da_data_mean, result_data_mean, temp_data)
    integer, intent(in) :: MPI_DA_GROUP, myrank, lsize_da
    integer, intent(in) :: xst, xed, yst, yed, local_nlat, local_nlon, num_lon, num_lat
    integer, intent(in) :: dnn_max, da_nmax, num_grids
    character(len=*), intent(in) :: curr_time_str
    axb_type, intent(in) :: da_data_mean(da_nmax, 1:local_nlat, 1:local_nlon)
    axb_type, intent(in) :: result_data_mean(da_nmax, 1:local_nlat, 1:local_nlon)
    real(4), allocatable, intent(inout), dimension(:, :, :) :: temp_data

    integer :: ierr, r, jj, ii, kk, debug_int
    integer(4) :: xst_r, xed_r, yst_r, yed_r, lnlat_r, lnlon_r, off
    integer(4) :: sendcount
#if yb_size == 4
    integer, parameter :: BIN_MPI_REAL = MPI_REAL
#else
    integer, parameter :: BIN_MPI_REAL = MPI_DOUBLE_PRECISION
#endif
    integer(4) :: send_bounds(4)
    integer :: da_size
    character(200) :: bin_path

    axb_type, allocatable, dimension(:) :: bin_data, bin_gather_buf
    integer(4), allocatable :: bin_recvcounts(:), bin_displs(:), bin_all_bounds(:)

    allocate (bin_data(1:dnn_max*local_nlat*local_nlon))
    allocate (bin_recvcounts(lsize_da), bin_displs(lsize_da), bin_all_bounds(4*lsize_da))
    if (myrank == 0) then
      allocate (bin_gather_buf(1:num_grids))
      if (.not. allocated(temp_data)) allocate (temp_data(num_lon, num_lat, dnn_max))
    else
      allocate (bin_gather_buf(1))
    end if

    ! setup_bin_gather_bounds
    send_bounds(1) = xst
    send_bounds(2) = xed
    send_bounds(3) = yst
    send_bounds(4) = yed
    call MPI_Gather(send_bounds, 4, MPI_INTEGER, bin_all_bounds, 4, MPI_INTEGER, 0, MPI_DA_GROUP, ierr)
    if (myrank == 0) then
      do r = 0, lsize_da - 1
        xst_r = bin_all_bounds(4*r + 1)
        xed_r = bin_all_bounds(4*r + 2)
        yst_r = bin_all_bounds(4*r + 3)
        yed_r = bin_all_bounds(4*r + 4)
        lnlat_r = yed_r - yst_r + 1
        lnlon_r = xed_r - xst_r + 1
        bin_recvcounts(r + 1) = lnlat_r*lnlon_r*dnn_max
        if (r == 0) then
          bin_displs(r + 1) = 0
        else
          bin_displs(r + 1) = bin_displs(r) + bin_recvcounts(r)
        end if
      end do
    end if
    call MPI_Bcast(bin_recvcounts, lsize_da, MPI_INTEGER, 0, MPI_DA_GROUP, ierr)
    call MPI_Bcast(bin_displs, lsize_da, MPI_INTEGER, 0, MPI_DA_GROUP, ierr)

    ! write_bin_gather for axb
    debug_int = 0
    do jj = 1, local_nlat
      do ii = 1, local_nlon
        do kk = 1, dnn_max
          debug_int = debug_int + 1
          if (kk > (dnn_max - da_nmax)) then
            bin_data(debug_int) = da_data_mean(kk - (dnn_max - da_nmax), jj, ii)
          else
            bin_data(debug_int) = 0.0
          end if
        end do
      end do
    end do
    sendcount = dnn_max*local_nlat*local_nlon
    call MPI_Gatherv(bin_data, sendcount, BIN_MPI_REAL, &
                     bin_gather_buf, bin_recvcounts, bin_displs, BIN_MPI_REAL, 0, MPI_DA_GROUP, ierr)
    if (myrank == 0) then
      do r = 0, lsize_da - 1
        xst_r = bin_all_bounds(4*r + 1)
        xed_r = bin_all_bounds(4*r + 2)
        yst_r = bin_all_bounds(4*r + 3)
        yed_r = bin_all_bounds(4*r + 4)
        lnlat_r = yed_r - yst_r + 1
        lnlon_r = xed_r - xst_r + 1
        off = bin_displs(r + 1)
        do jj = 1, lnlat_r
          do ii = 1, lnlon_r
            do kk = 1, dnn_max
              temp_data(xst_r + ii - 1, yst_r + jj - 1, kk) = bin_gather_buf(off + (jj - 1)*lnlon_r*dnn_max + (ii - 1)*dnn_max + kk)
            end do
          end do
        end do
      end do
      bin_path = trim("axb")//"_"//curr_time_str//".bin"
      da_size = 4*num_grids
      open (10, file=bin_path, access='direct', form='unformatted', status='replace', recl=da_size)
      write (10, rec=1) temp_data
      close (10)
    end if

    ! write_bin_gather for axa
    debug_int = 0
    do jj = 1, local_nlat
      do ii = 1, local_nlon
        do kk = 1, dnn_max
          debug_int = debug_int + 1
          if (kk > (dnn_max - da_nmax)) then
            bin_data(debug_int) = result_data_mean(kk - (dnn_max - da_nmax), jj, ii)
          else
            bin_data(debug_int) = 0.0
          end if
        end do
      end do
    end do
    call MPI_Gatherv(bin_data, sendcount, BIN_MPI_REAL, &
                     bin_gather_buf, bin_recvcounts, bin_displs, BIN_MPI_REAL, 0, MPI_DA_GROUP, ierr)
    if (myrank == 0) then
      do r = 0, lsize_da - 1
        xst_r = bin_all_bounds(4*r + 1)
        xed_r = bin_all_bounds(4*r + 2)
        yst_r = bin_all_bounds(4*r + 3)
        yed_r = bin_all_bounds(4*r + 4)
        lnlat_r = yed_r - yst_r + 1
        lnlon_r = xed_r - xst_r + 1
        off = bin_displs(r + 1)
        do jj = 1, lnlat_r
          do ii = 1, lnlon_r
            do kk = 1, dnn_max
              temp_data(xst_r + ii - 1, yst_r + jj - 1, kk) = bin_gather_buf(off + (jj - 1)*lnlon_r*dnn_max + (ii - 1)*dnn_max + kk)
            end do
          end do
        end do
      end do
      bin_path = trim("axa")//"_"//curr_time_str//".bin"
      open (10, file=bin_path, access='direct', form='unformatted', status='replace', recl=da_size)
      write (10, rec=1) temp_data
      close (10)
    end if

    deallocate (bin_data, bin_recvcounts, bin_displs, bin_all_bounds, bin_gather_buf)
  end subroutine da_output_bin

!     subroutine da_output_redis(pid, MPI_DA_GROUP,rc, latids, latide, lonids, lonide, &
!                da_2d_num, da_3d_num, da_var_name_list, date_char, axb, axa, spread_b, spread_a)
!         integer, intent(in) :: pid
!         integer, intent(in) :: MPI_DA_GROUP
!         type(c_ptr), intent(in) :: rc !redis connect
!         integer, intent(in) :: latids, latide, lonids, lonide
! !进程起止经纬度id号
!         integer, intent(in) :: da_2d_num, da_3d_num
!         character(len = 20), dimension(da_2d_num+da_3d_num), intent(in) :: da_var_name_list ! var sort of axb and axa
!         character(12), intent(in) :: date_char ! time %y%m%d%hh%mm
!         axb_type, intent(in) :: axb(da_2d_num+da_3d_num*num_lev, latide-latids+1, lonide-lonids+1) ! mean bg field
!         axb_type, intent(in) :: axa(da_2d_num+da_3d_num*num_lev, latide-latids+1, lonide-lonids+1) ! mean an field
!         real(8), intent(in) :: spread_b(da_2d_num+da_3d_num*num_lev, latide-latids+1, lonide-lonids+1)
!         real(8), intent(in) :: spread_a(da_2d_num+da_3d_num*num_lev, latide-latids+1, lonide-lonids+1)

!         axb_type :: axb_tmp(da_2d_num+da_3d_num*num_lev)
!         axb_type :: axa_tmp(da_2d_num+da_3d_num*num_lev)

!         integer :: i,j,k,m,n,var,tl,tk,ik
!         real(8) :: t3
!         character(5) :: num_lon_str, num_lat_str
!         axb_type, allocatable, dimension(:,:,:) :: axa_4d, axb_4d
!         real(4), allocatable, dimension(:,:,:) :: ph_ref
!         axb_type :: ph_lev_axb(num_lev+1), ph_lev_axa(num_lev+1), ph_axb(num_lev), ph_axa(num_lev)
!         integer :: ph_pos_axb((mpas_num_lev - mpas_num_lev_start)/zstep+1), &
!                    ph_pos_axa((mpas_num_lev - mpas_num_lev_start)/zstep+1)
!         character(256) :: hash_key, hash_key_amb, hash_key_axb, hash_key_spread_b, hash_key_spread_a, var_key
!         integer :: latids_out, latide_out, lonids_out, lonide_out
!         integer :: latids_out_loc, latide_out_loc, lonids_out_loc, lonide_out_loc

! !!!!!!!debug
! ! if ( pid==339 ) print *, "latids, latide, lonids, lonide", latids, latide, lonids, lonide
! !!!!!!!!!!!!
!         do i = 1, da_2d_num+da_3d_num*num_lev
!             do j = 1, latide-latids+1
!                 do k = 1, lonide-lonids+1
!                      if (isnan(axb(i,j,k))) print *,"pid=", pid, 'bg nan'
!                      if (isnan(axa(i,j,k))) print *,"pid=", pid, 'an nan'
!                 enddo
!             enddo
!         enddo
!         lonids_out = int(ceiling((float(lonids)-1.0)/float(lonstep))) + 1
!         lonids_out_loc = (lonids_out-1)*lonstep+1-lonids+1
!         if (lonide == num_lon .and. (mod((float(num_lon)-1.0),float(lonstep)) .ne. 0)) then
!             lonide_out = int(floor((float(lonide)-1.0)/float(lonstep))) + 2
!             lonide_out_loc = num_lon-lonids+1
!         else
!             lonide_out = int(floor((float(lonide)-1.0)/float(lonstep))) + 1
!             lonide_out_loc = (lonide_out-1)*lonstep+1-lonids+1
!         endif

!         latids_out = int(ceiling((float(latids)-1.0)/float(latstep))) + 1
!         latids_out_loc = (latids_out-1)*latstep+1-latids+1
!         if (latide ==num_lat .and. (mod((float(num_lat)-1.0),float(latstep)) .ne. 0)) then
!             latide_out = int(floor((float(latide)-1.0)/float(latstep))) + 2
!             latide_out_loc = num_lat-latids+1
!         else
!             latide_out = int(floor((float(latide)-1.0)/float(latstep))) + 1
!             latide_out_loc = (latide_out-1)*latstep+1-latids+1
!         endif

!         write(num_lon_str, "(i5)") num_lon
!         write(num_lat_str, "(i5)") num_lat

!         hash_key_amb = "ambfield:" //trim(adjustl(case_name)) //":" // &
!                        trim(adjustl(atm_mpas_sceneid)) // ':' //&
!                        trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str)) // &
!                        ":" //trim(adjustl(date_char))
!         hash_key_axb = "axbfield:" //trim(adjustl(case_name)) //":" // &
!                        trim(adjustl(atm_mpas_sceneid)) // ':' //&
!                        trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str)) // &
!                        ":" //trim(adjustl(date_char))
!         hash_key_spread_b = "spreadb:" //trim(adjustl(case_name)) //":" // &
!                        trim(adjustl(atm_mpas_sceneid)) // ':' //&
!                        trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str)) // &
!                        ":" //trim(adjustl(date_char))
!         hash_key_spread_a = "spreada:" //trim(adjustl(case_name)) //":" // &
!                        trim(adjustl(atm_mpas_sceneid)) // ':' //&
!                        trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str)) // &
!                        ":" //trim(adjustl(date_char))

!         var_key = trim(adjustl(da_var_name_list(1)))
!         do i=2, da_2d_num+da_3d_num
!             var_key = trim(adjustl(var_key)) // ':' // trim(adjustl(da_var_name_list(i)))
!         end do

!         call log_print_root("varlist: " // var_key)
!         call log_print_root("da_2d_num: " // to_str(da_2d_num))
!         call log_print_root("da_3d_num: " // to_str(da_3d_num))
!         call log_print_root("date_char: " // date_char)
!         call log_print_root("lonstep: " // to_str(lonstep))
!         call log_print_root("latstep: " // to_str(latstep))
!         call log_print_root("ztep: " //    to_str(zstep))

!         allocate(axa_4d(da_2d_num+da_3d_num*mpas_num_lev, latide_out-latids_out+1, lonide_out-lonids_out+1))
!         allocate(axb_4d(da_2d_num+da_3d_num*mpas_num_lev, latide_out-latids_out+1, lonide_out-lonids_out+1))
!         allocate(ph_ref((mpas_num_lev - mpas_num_lev_start)/zstep+1, latide_out-latids_out+1, lonide_out-lonids_out+1))

!         axa_4d = 0
!         axb_4d = 0
!         if (ps_pos == 0) then
!             axa_4d = axa
!             axb_4d = axb
!         else
!             if (mod(num_lon-1, lonstep)==0 .and. mod(num_lat-1, latstep)==0) then
!                 axa_4d(1:da_2d_num, :, :) = axa(1:da_2d_num, &
!                 latids_out_loc:latide_out_loc:latstep, &
!                 lonids_out_loc:lonide_out_loc:lonstep)
!                 axb_4d(1:da_2d_num, :, :) = axb(1:da_2d_num, &
!                 latids_out_loc:latide_out_loc:latstep, &
!                 lonids_out_loc:lonide_out_loc:lonstep)
!             else
!                 if ((latide /= num_lat) .and. (lonide /= num_lon)) then
!                     axa_4d(1:da_2d_num, :, :) = axa(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, :, :) = axb(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                 elseif ((latide /= num_lat) .and. (lonide == num_lon)) then
!                     axa_4d(1:da_2d_num, :, 1:lonide_out-lonids_out) = axa(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, :, lonide_out-lonids_out+1) = axa(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, lonide_out_loc)

!                     axb_4d(1:da_2d_num, :, 1:lonide_out-lonids_out) = axb(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, :, lonide_out-lonids_out+1) = axb(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                 elseif ((latide == num_lat) .and. (lonide /= num_lon)) then
!                     axa_4d(1:da_2d_num, 1:latide_out-latids_out, :) = axa(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, latide_out-latids_out+1, :) = axa(1:da_2d_num, &
!                     latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)

!                     axb_4d(1:da_2d_num, 1:latide_out-latids_out, :) = axb(1:da_2d_num, &
!                     latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, latide_out-latids_out+1, :) = axb(1:da_2d_num, &
!                     latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                 elseif ((latide == num_lat) .and. (lonide == num_lon)) then
!                     axa_4d(1:da_2d_num, 1:latide_out-latids_out, 1:lonide_out-lonids_out)&
!                     = axa(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, latide_out-latids_out+1, 1:lonide_out-lonids_out)&
!                     = axa(1:da_2d_num, latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, 1:latide_out-latids_out, lonide_out-lonids_out+1)&
!                     = axa(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                     axa_4d(1:da_2d_num, latide_out-latids_out+1, lonide_out-lonids_out+1)&
!                     = axa(1:da_2d_num, latide_out_loc, lonide_out_loc)

!                     axb_4d(1:da_2d_num, 1:latide_out-latids_out, 1:lonide_out-lonids_out)&
!                     = axb(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, &
!                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, latide_out-latids_out+1, 1:lonide_out-lonids_out)&
!                     = axb(1:da_2d_num, latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, 1:latide_out-latids_out, lonide_out-lonids_out+1)&
!                     = axb(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                     axb_4d(1:da_2d_num, latide_out-latids_out+1, lonide_out-lonids_out+1)&
!                     = axb(1:da_2d_num, latide_out_loc, lonide_out_loc)
!                 endif
!             endif

! !            print*, "ps_pos",ps_pos, "pid",pid
!             hash_key = "realfield:" // trim(adjustl(atm_mpas_sceneid)) //":" //&
!                trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str)) &
!                // ":" //trim(adjustl(date_char))
!             if ((lonstep .ne. 1) .and. (latstep .ne. 1)) then
!                 call RedisHmgetf3d(rc, hash_key, 'p', lonids_out, lonide_out,&
!                     1, latids_out, latide_out, 1, &
!                     mpas_num_lev_start, mpas_num_lev, zstep, 1, ph_ref)
!             elseif((lonstep == 1) .and. (latstep == 1)) then
!                 call RedisHmgetf3d(rc, hash_key, 'p', lonids, lonide, &
!                      lonstep, latids, latide, latstep, &
!                      mpas_num_lev_start, mpas_num_lev, zstep, 1, ph_ref)
!             else
!                 call log_error("obs_stat_interval_lon and obs_stat_interval_lat are wrong" ,__FILE__, __LINE__)
!             endif

!             do i = 1, latide_out-latids_out+1
!                 do j = 1, lonide_out-lonids_out+1
!                     ! calculate gmcore ph
!                     if ((latids_out_loc+(i-1)*latstep+latids-1)<num_lat .and. &
!                         (lonids_out_loc+(j-1)*lonstep+lonids-1)<num_lon) then
!                         axb_tmp = axb(:, latids_out_loc+(i-1)*latstep, lonids_out_loc+(j-1)*lonstep)
!                         axa_tmp = axa(:, latids_out_loc+(i-1)*latstep, lonids_out_loc+(j-1)*lonstep)
!                     elseif ((latids_out_loc+(i-1)*latstep+latids-1)>=num_lat .and. &
!                         (lonids_out_loc+(j-1)*lonstep+lonids-1)<num_lon) then
!                         axb_tmp = axb(:, latide_out_loc, lonids_out_loc+(j-1)*lonstep)
!                         axa_tmp = axa(:, latide_out_loc, lonids_out_loc+(j-1)*lonstep)
!                     elseif ((latids_out_loc+(i-1)*latstep+latids-1)<num_lat .and. &
!                         (lonids_out_loc+(j-1)*lonstep+lonids-1)>=num_lon) then
!                         axb_tmp = axb(:, latids_out_loc+(i-1)*latstep, lonide_out_loc)
!                         axa_tmp = axa(:, latids_out_loc+(i-1)*latstep, lonide_out_loc)
!                     elseif ((latids_out_loc+(i-1)*latstep+latids-1)>=num_lat .and. &
!                         (lonids_out_loc+(j-1)*lonstep+lonids-1)>=num_lon) then
!                         axb_tmp = axb(:, latide_out_loc, lonide_out_loc)
!                         axa_tmp = axa(:, latide_out_loc, lonide_out_loc)
!                     endif

!                     do k = 1, num_lev+1
!                         ph_lev_axb(k) = da_vert_coord_calc_ph_lev(k, axb_tmp(ps_pos))
!                         ph_lev_axa(k) = da_vert_coord_calc_ph_lev(k, axa_tmp(ps_pos))
!                     enddo

!                     do k = 1, num_lev
!                         ph_axb(k) = 0.5d0 * (ph_lev_axb(k) + ph_lev_axb(k+1))
!                         ph_axa(k) = 0.5d0 * (ph_lev_axa(k) + ph_lev_axa(k+1))
!                     enddo
! !!!!!!!!debug
! !    if (pid == 339 .and. i == 4 .and. j == 96) then
! !        print *, "ph_axb", ph_axb, "ph_axa", ph_axa
! !        print *, "ph_ref", ph_ref(:, i, j)
! !    endif
! !!!!!!!!!!!!
!                     ! interp
! !                    m = 1
! !                    n = 1
!                     do k = 1, (mpas_num_lev - mpas_num_lev_start)/zstep+1
!                         do ik = 1, num_lev
!                             if (ph_ref(k, i, j) - ph_axb(ik) > 0.00001d0) m = ik+1
!                         end do
! !                        do while (m <= num_lev .and. ph_ref(k, i, j) - ph_axb(m) > 0.00001d0)
! !                            m = m + 1
! !                            if (m > num_lev) exit
! !                        end do
!                         ph_pos_axb(k) = m - 1
!                         do ik = 1, num_lev
!                             if (ph_ref(k, i, j) - ph_axa(ik) > 0.00001d0) n = ik+1
!                         end do
! !                        do while (n <= num_lev .and. ph_ref(k, i, j) - ph_axa(n) > 0.00001d0)
! !                            n = n + 1
! !                            if (n > num_lev) exit
! !                        end do
!                         ph_pos_axa(k) = n - 1
!                     enddo
! !!!!!!!!debug
! !    if (pid == 339 .and. i == 4 .and. j == 96) then
! !        print *, "ph_pos_axb", ph_pos_axb, "ph_pos_axa", ph_pos_axa
! !    endif
! !!!!!!!!!!!!
!                     do k = 1, (mpas_num_lev - mpas_num_lev_start)/zstep+1
!                         if (ph_pos_axb(k) >= 1 .and. ph_pos_axb(k) < num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var-1)+ph_pos_axb(k)
!                                 tk = da_2d_num + mpas_num_lev*(var-1)+mpas_num_lev_start+(k-1)*zstep
!                                 t3 = (log(ph_axb(ph_pos_axb(k)+1)) - log(ph_ref(k, i, j))) / &
!                                      (log(ph_axb(ph_pos_axb(k)+1)) - log(ph_axb(ph_pos_axb(k))))
!                                 axb_4d(tk, i, j) = axb_tmp(tl) * t3 + axb_tmp(tl+1) * (1 - t3)
!                             enddo
!                         elseif (ph_pos_axb(k) == 0) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var-1)+1
!                                 tk = da_2d_num + mpas_num_lev*(var-1)+mpas_num_lev_start+(k-1)*zstep
!                                 axb_4d(tk, i, j) = axb_tmp(tl)
!                             enddo
!                         elseif (ph_pos_axb(k) >= num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*var
!                                 tk = da_2d_num + mpas_num_lev*(var-1)+mpas_num_lev_start+(k-1)*zstep
!                                 axb_4d(tk, i, j) = axb_tmp(tl)
!                             enddo
!                         endif

!                         if (ph_pos_axa(k) >= 1 .and. ph_pos_axa(k) < num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var-1)+ph_pos_axa(k)
!                                 tk = da_2d_num + mpas_num_lev*(var-1)+mpas_num_lev_start+(k-1)*zstep
!                                 t3 = (log(ph_axa(ph_pos_axa(k)+1)) - log(ph_ref(k, i, j))) / &
!                                      (log(ph_axa(ph_pos_axa(k)+1)) - log(ph_axa(ph_pos_axa(k))))
!                                 axa_4d(tk, i, j) = axa_tmp(tl) * t3 + axa_tmp(tl+1) * (1 - t3)
!                             enddo
!                         elseif (ph_pos_axa(k) == 0) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var-1)+1
!                                 tk = da_2d_num + mpas_num_lev*(var-1)+mpas_num_lev_start+(k-1)*zstep
!                                 axa_4d(tk, i, j) = axa_tmp(tl)
!                             enddo
!                         elseif (ph_pos_axa(k) >= num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*var
!                                 tk = da_2d_num + mpas_num_lev*(var-1)+mpas_num_lev_start+(k-1)*zstep
!                                 axa_4d(tk, i, j) = axa_tmp(tl)
!                             enddo
!                         endif
!                     enddo
! !!!!!!!!!!debug
! !    if (pid == 339 .and. i == 4 .and. j == 96) then
! !        print *, "tl,tk,t3",tl,tk,t3
! !        print *, "axb_4d", axb_4d(:,i,j), "axa_4d", axa_4d(:,i,j)
! !        print *, "axb", axb(:,i,j), "axa", axa(:,i,j)
! !    endif
! !!!!!!!!!!!!!
!                 enddo
!             enddo
!         endif

!         if ((lonstep .ne. 1) .and. (latstep .ne. 1)) then
!             call redis_da_outputd(rc, hash_key_amb, var_key, lonids_out, lonide_out, &
!                 1, latids_out, latide_out, 1, mpas_num_lev_start, mpas_num_lev, zstep, &
!                 da_2d_num, da_3d_num, axa_4d-axb_4d)
!             call redis_da_outputd(rc, hash_key_axb, var_key, lonids_out, lonide_out, &
!                 1, latids_out, latide_out, 1, mpas_num_lev_start, mpas_num_lev, zstep, &
!                 da_2d_num, da_3d_num, axb_4d)
!             call redis_da_outputd(rc, hash_key_spread_b, var_key, lonids_out, lonide_out, &
!                 1, latids_out, latide_out, 1, mpas_num_lev_start, mpas_num_lev, zstep, &
!                 da_2d_num, da_3d_num, spread_b)
!             call redis_da_outputd(rc, hash_key_spread_a, var_key, lonids_out, lonide_out, &
!                 1, latids_out, latide_out, 1, mpas_num_lev_start, mpas_num_lev, zstep, &
!                 da_2d_num, da_3d_num, spread_a)

!         elseif ((lonstep == 1) .and. (latstep == 1)) then
!             call redis_da_outputd(rc, hash_key_amb, var_key, lonids, lonide, &
!                 lonstep, latids, latide, latstep, mpas_num_lev_start, &
!                 mpas_num_lev, zstep, da_2d_num, da_3d_num, axa_4d-axb_4d)
!             call redis_da_outputd(rc, hash_key_axb, var_key, lonids, lonide, &
!                 lonstep, latids, latide, latstep, mpas_num_lev_start, &
!                 mpas_num_lev, zstep, da_2d_num, da_3d_num, axb_4d)
!             call redis_da_outputd(rc, hash_key_spread_b, var_key, lonids, lonide, &
!                 lonstep, latids, latide, latstep, mpas_num_lev_start, &
!                 mpas_num_lev, zstep, da_2d_num, da_3d_num, spread_b)
!             call redis_da_outputd(rc, hash_key_spread_a, var_key, lonids, lonide, &
!                 lonstep, latids, latide, latstep, mpas_num_lev_start, &
!                 mpas_num_lev, zstep, da_2d_num, da_3d_num, spread_a)
!         else
!             call log_error("obs_stat_interval_lon and obs_stat_interval_lat are wrong" ,__FILE__, __LINE__)
!         endif

!         deallocate(axa_4d)
!         deallocate(axb_4d)
!         deallocate(ph_ref)
!   end subroutine da_output_redis

!     subroutine da_output_nc(pid, MPI_DA_GROUP, latids, latide, lonids, lonide, &
!                             da_2d_num, da_3d_num, da_var_name_list, date_char, axb, axa, spread_b, spread_a)

!         ! type(c_ptr), intent(in) :: rc !redis connect
!         integer, intent(in) :: pid
!         integer, intent(in) :: latids, latide, lonids, lonide !进程起止经纬度id号
!         integer, intent(in) :: da_2d_num, da_3d_num
!         character(len=20), dimension(da_2d_num + da_3d_num), intent(in) :: da_var_name_list ! var sort of axb and axa
!         character(12), intent(in) :: date_char ! time %y%m%d%hh%mm
!         axb_type, intent(in) :: axb(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1) ! mean bg field
!         axb_type, intent(in) :: axa(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1) ! mean an field
!         real(8), intent(in) :: spread_b(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)
!         real(8), intent(in) :: spread_a(da_2d_num + da_3d_num*num_lev, latide - latids + 1, lonide - lonids + 1)

!         axb_type :: axb_tmp(da_2d_num + da_3d_num*num_lev)
!         axb_type :: axa_tmp(da_2d_num + da_3d_num*num_lev)
!         real(8)  :: spread_b_tmp(da_2d_num + da_3d_num*num_lev)
!         real(8)  :: spread_a_tmp(da_2d_num + da_3d_num*num_lev)
!         axb_type, allocatable, dimension(:, :, :) :: tmp_3d
!         axb_type, allocatable, dimension(:, :) :: tmp_2d

!         integer :: i, j, k, ii, jj, kk, m, n, var, tl, tk, ik
!         real(8) :: t3
!         axb_type, allocatable, dimension(:, :, :) :: axa_4d, axb_4d
!         real(8), allocatable, dimension(:, :, :) :: spread_b_4d, spread_a_4d
!         real(4), allocatable, dimension(:, :, :) :: ph_ref
! !        axb_type :: axa_4d(da_2d_num+da_3d_num*mpas_num_lev, latide-latids+1, lonide-lonids+1)
! !        axb_type :: axb_4d(da_2d_num+da_3d_num*mpas_num_lev, latide-latids+1, lonide-lonids+1)
! !        real(4) :: ph_ref((mpas_num_lev - mpas_num_lev_start)/zstep+1, latide-latids+1, lonide-lonids+1)
!         axb_type :: ph_lev_axb(num_lev + 1), ph_lev_axa(num_lev + 1), ph_axb(num_lev), ph_axa(num_lev)
!         integer :: ph_pos_axb((mpas_num_lev - mpas_num_lev_start)/zstep + 1), &
!                    ph_pos_axa((mpas_num_lev - mpas_num_lev_start)/zstep + 1)
!         character(5) :: num_lon_str, num_lat_str
!         character(256) :: hash_key, hash_key_amb, hash_key_axb, var_key

!         ! netcdf var
!         integer, intent(in) :: MPI_DA_GROUP
!         character*20 fid0, fid1
!         integer start1(3), count1(3)
!         integer start2(2), count2(2)
!         integer start3(1), count3(1)
!         integer, allocatable, dimension(:) :: levdeg!, londeg, latdeg,
!         integer :: num_lon_out, num_lat_out, num_lev_out
!         integer :: latids_out, latide_out, lonids_out, lonide_out
!         integer :: latids_out_loc, latide_out_loc, lonids_out_loc, lonide_out_loc
!         character(len=2) :: fiona_fp64 = 'r8'
!         character(len=2) :: fiona_fp32 = 'r4'
!         character(len=2) :: fiona_dtype

!         do i = 1, da_2d_num + da_3d_num*num_lev
!             do j = 1, latide - latids + 1
!                 do k = 1, lonide - lonids + 1
!                     if (isnan(axb(i, j, k))) print *, "pid=", pid, 'bg nan'
!                     if (isnan(axa(i, j, k))) print *, "pid=", pid, 'an nan'
!                 end do
!             end do
!         end do
!         lonids_out = int(ceiling((float(lonids) - 1.0)/float(lonstep))) + 1
!         lonids_out_loc = (lonids_out - 1)*lonstep + 1 - lonids + 1
!         if (lonide == num_lon .and. (mod((float(num_lon) - 1.0), float(lonstep)) .ne. 0)) then
!             lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 2
!             lonide_out_loc = num_lon - lonids + 1
!         else
!             lonide_out = int(floor((float(lonide) - 1.0)/float(lonstep))) + 1
!             lonide_out_loc = (lonide_out - 1)*lonstep + 1 - lonids + 1
!         end if

!         latids_out = int(ceiling((float(latids) - 1.0)/float(latstep))) + 1
!         latids_out_loc = (latids_out - 1)*latstep + 1 - latids + 1
!         if (latide == num_lat .and. (mod((float(num_lat) - 1.0), float(latstep)) .ne. 0)) then
!             latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 2
!             latide_out_loc = num_lat - latids + 1
!         else
!             latide_out = int(floor((float(latide) - 1.0)/float(latstep))) + 1
!             latide_out_loc = (latide_out - 1)*latstep + 1 - latids + 1
!         end if

!         if (mod(float(num_lon) - 1.0, float(lonstep)) == 0) then
!             num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 1
!         else
!             num_lon_out = floor((float(num_lon) - 1.0)/float(lonstep)) + 2
!         end if

!         if (mod(float(num_lat) - 1.0, float(latstep)) == 0) then
!             num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 1
!         else
!             num_lat_out = floor((float(num_lat) - 1.0)/float(latstep)) + 2
!         end if
! !!!!debug
! !if (pid==101) print *, pid,"lonids, lonide, latids, latide", lonids, lonide, latids, latide,"lonids_out, lonide_out, latids_out, latide_out, lonids_out_loc, lonide_out_loc, latids_out_loc, latide_out_loc, ", &
! !lonids_out, lonide_out, latids_out, latide_out, lonids_out_loc, lonide_out_loc, latids_out_loc, latide_out_loc
! !!!!!!!!

!         num_lev_out = (mpas_num_lev - mpas_num_lev_start)/zstep + 1

!         write (num_lon_str, "(i5)") num_lon
!         write (num_lat_str, "(i5)") num_lat
!         fid0 = 'amb'
!         fid1 = 'axb'

!         hash_key_amb = "ambfield_"//trim(adjustl(case_name))//"_"// &
!                        trim(adjustl(atm_mpas_sceneid))//'_'// &
!                        trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str))// &
!                        "_"//trim(adjustl(date_char))//".nc"
!         hash_key_axb = "axbfield_"//trim(adjustl(case_name))//"_"// &
!                        trim(adjustl(atm_mpas_sceneid))//'_'// &
!                        trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str))// &
!                        "_"//trim(adjustl(date_char))//".nc"

!         call log_print_root("da_2d_num: "//to_str(da_2d_num))
!         call log_print_root("da_3d_num: "//to_str(da_3d_num))
!         call log_print_root("date_char: "//date_char)
!         call log_print_root("lonstep: "//to_str(lonstep))
!         call log_print_root("latstep: "//to_str(latstep))
!         call log_print_root("ztep: "//to_str(zstep))

!         call fiona_init()
!         call fiona_create_dataset(fid0, file_path=trim(adjustl(hash_key_amb), mpi_comm=MPI_DA_GROUP)
!         call fiona_add_att(fid0, 'num_lon', num_lon)
!         call fiona_add_att(fid0, 'num_lat', num_lat)
!         call fiona_add_att(fid0, 'num_lev', num_lev)
!         call fiona_add_att(fid0, 'num_lev_stride', zstep)
!         call fiona_add_att(fid0, 'output_num_lev', num_lev_out)
!         call fiona_add_att(fid0, 'da_2d_num', da_2d_num)
!         call fiona_add_att(fid0, 'da_3d_num', da_3d_num)
!         call fiona_add_dim(fid0, 'lon', size=num_lon_out, add_var=.true., decomp=.true.)
!         call fiona_add_dim(fid0, 'lat', size=num_lat_out, add_var=.true., decomp=.true.)
!         call fiona_add_dim(fid0, 'lev', size=num_lev_out, add_var=.true., decomp=.false.)

!         call fiona_create_dataset(fid1, file_path=trim(adjustl(hash_key_axb), mpi_comm=MPI_DA_GROUP)
!         call fiona_add_att(fid1, 'num_lon', num_lon)
!         call fiona_add_att(fid1, 'num_lat', num_lat)
!         call fiona_add_att(fid1, 'num_lev', num_lev)
!         call fiona_add_att(fid1, 'num_lev_stride', zstep)
!         call fiona_add_att(fid1, 'output_num_lev', num_lev_out)
!         call fiona_add_att(fid1, 'da_2d_num', da_2d_num)
!         call fiona_add_att(fid1, 'da_3d_num', da_3d_num)
!         call fiona_add_dim(fid1, 'lon', size=num_lon_out, add_var=.false., decomp=.true.)
!         call fiona_add_dim(fid1, 'lat', size=num_lat_out, add_var=.false., decomp=.true.)
!         call fiona_add_dim(fid1, 'lev', size=num_lev_out, add_var=.true., decomp=.false.)

!         do i = 1, da_2d_num
!             if ((ayb_size == 4 .or. da_nc_force_fp32) .and. .not. must_use_double(trim(adjustl(da_var_name_list(i))))) then
!                 print *, "da_output_nc: use fp32 for variable "//trim(adjustl(da_var_name_list(i)))
!                 fiona_dtype = fiona_fp32
!             else
!                 print *, "da_output_nc: use fp64 for variable "//trim(adjustl(da_var_name_list(i)))
!                 fiona_dtype = fiona_fp64
!             end if
!             call fiona_add_var(fid0, trim(adjustl(da_var_name_list(i))), &
!                                long_name=trim(adjustl(da_var_name_list(i))), &
!                                units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
!             call fiona_add_var(fid1, trim(adjustl(da_var_name_list(i))), &
!                                long_name=trim(adjustl(da_var_name_list(i))), &
!                                units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
!             call fiona_add_var(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(i))), &
!                                long_name='spread of '//trim(adjustl(da_var_name_list(i)))//' in background field', &
!                                units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
!             call fiona_add_var(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(i))), &
!                                long_name='spread of '//trim(adjustl(da_var_name_list(i)))//' in analysis field', &
!                                units='', dim_names=['lon', 'lat'], data_type=fiona_dtype)
!         end do

!         do i = 1, da_3d_num
!             if ((ayb_size == 4 .or. da_nc_force_fp32) .and. .not. must_use_double(trim(adjustl(da_var_name_list(da_2d_num + i))))) then
!                 print *, "da_output_nc: use fp32 for variable "//trim(adjustl(da_var_name_list(i)))
!                 fiona_dtype = fiona_fp32
!             else
!                 print *, "da_output_nc: use fp64 for variable "//trim(adjustl(da_var_name_list(i)))
!                 fiona_dtype = fiona_fp64
!             end if
!             call fiona_add_var(fid0, trim(adjustl(da_var_name_list(da_2d_num + i))), &
!                                long_name=trim(adjustl(da_var_name_list(da_2d_num + i))), &
!                                units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
!             call fiona_add_var(fid1, trim(adjustl(da_var_name_list(da_2d_num + i))), &
!                                long_name=trim(adjustl(da_var_name_list(da_2d_num + i))), &
!                                units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
!             call fiona_add_var(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(da_2d_num + i))), &
!                                long_name='spread of '//trim(adjustl(da_var_name_list(da_2d_num + i)))//' in background field', &
!                                units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
!             call fiona_add_var(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(da_2d_num + i))), &
!                                long_name='spread of '//trim(adjustl(da_var_name_list(da_2d_num + i)))//' in analysis field', &
!                                units='', dim_names=['lon', 'lat', 'lev'], data_type=fiona_dtype)
!         end do

!         call log_print_root("da_output nc init")
!         call fiona_start_output(fid0)
!         call fiona_start_output(fid1)

!         allocate (tmp_3d(lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out))
!         allocate (tmp_2d(lonide_out - lonids_out + 1, latide_out - latids_out + 1))
!         allocate (axa_4d(da_2d_num + da_3d_num*mpas_num_lev, latide_out - latids_out + 1, lonide_out - lonids_out + 1))
!         allocate (axb_4d(da_2d_num + da_3d_num*mpas_num_lev, latide_out - latids_out + 1, lonide_out - lonids_out + 1))
!         allocate (spread_a_4d(da_2d_num + da_3d_num*mpas_num_lev, latide_out - latids_out + 1, lonide_out - lonids_out + 1))
!         allocate (spread_b_4d(da_2d_num + da_3d_num*mpas_num_lev, latide_out - latids_out + 1, lonide_out - lonids_out + 1))
!         allocate (levdeg(1:num_lev_out))
!         if (ps_pos .ne. 0) then
!             ! for interp
!           allocate (ph_ref((mpas_num_lev - mpas_num_lev_start)/zstep + 1, latide_out - latids_out + 1, lonide_out - lonids_out + 1))
!         end if
! !        allocate(londeg(lonids:lonide))
! !        allocate(latdeg(latids:latide))
! !        do i = lonids, lonide
! !            londeg(i) = i
! !        end do
! !
! !        do i = latids, latide
! !            latdeg(i) = i
! !        end do

!         k = 1
!         do i = mpas_num_lev_start, mpas_num_lev, zstep
!             levdeg(k) = i
!             k = k + 1
!         end do

!         call log_print_root("output_num_lev:"//to_str(num_lev_out))
! !        start=[lonids, latids,1]
! !        count=[lonide-lonids+1, latide-latids+1,num_lev_out]
! !        call fiona_output(fid0, 'lonid', londeg(lonids:lonide), start=start, count=count)
! !        call fiona_output(fid1, 'lonid', londeg(lonids:lonide), start=start, count=count)
! !
! !        start3=[latids]
! !        count3=[latide-latids+1]
! !        call fiona_output(fid0, 'lat', latdeg(latids:latide), start=start3, count=count3)
! !        call fiona_output(fid1, 'lat', latdeg(latids:latide), start=start3, count=count3)

!         call fiona_output(fid0, 'lev', levdeg(1:num_lev_out))
!         call fiona_output(fid1, 'lev', levdeg(1:num_lev_out))

!         ! interp
!         axa_4d = 0
!         axb_4d = 0
!         spread_a_4d = 0
!         spread_b_4d = 0
!         if (ps_pos == 0) then
!             axa_4d = axa
!             axb_4d = axb
!             spread_a_4d = spread_a
!             spread_b_4d = spread_b
!         else
!             if (mod(num_lon - 1, lonstep) == 0 .and. mod(num_lat - 1, latstep) == 0) then
!                 axa_4d(1:da_2d_num, :, :) = axa(1:da_2d_num, &
!                                                 latids_out_loc:latide_out_loc:latstep, &
!                                                 lonids_out_loc:lonide_out_loc:lonstep)
!                 axb_4d(1:da_2d_num, :, :) = axb(1:da_2d_num, &
!                                                 latids_out_loc:latide_out_loc:latstep, &
!                                                 lonids_out_loc:lonide_out_loc:lonstep)
!                 spread_a_4d(1:da_2d_num, :, :) = spread_a(1:da_2d_num, &
!                                                           latids_out_loc:latide_out_loc:latstep, &
!                                                           lonids_out_loc:lonide_out_loc:lonstep)
!                 spread_b_4d(1:da_2d_num, :, :) = spread_b(1:da_2d_num, &
!                                                           latids_out_loc:latide_out_loc:latstep, &
!                                                           lonids_out_loc:lonide_out_loc:lonstep)
!             else
!                 if ((latide /= num_lat) .and. (lonide /= num_lon)) then
!                     axa_4d(1:da_2d_num, :, :) = axa(1:da_2d_num, &
!                                                     latids_out_loc:latide_out_loc:latstep, &
!                                                     lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, :, :) = axb(1:da_2d_num, &
!                                                     latids_out_loc:latide_out_loc:latstep, &
!                                                     lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_a_4d(1:da_2d_num, :, :) = spread_a(1:da_2d_num, &
!                                                               latids_out_loc:latide_out_loc:latstep, &
!                                                               lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_b_4d(1:da_2d_num, :, :) = spread_b(1:da_2d_num, &
!                                                               latids_out_loc:latide_out_loc:latstep, &
!                                                               lonids_out_loc:lonide_out_loc:lonstep)
!                 elseif ((latide /= num_lat) .and. (lonide == num_lon)) then
!                     axa_4d(1:da_2d_num, :, 1:lonide_out - lonids_out) = axa(1:da_2d_num, &
!                                                                             latids_out_loc:latide_out_loc:latstep, &
!                                                                             lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, :, lonide_out - lonids_out + 1) = axa(1:da_2d_num, &
!                                                                               latids_out_loc:latide_out_loc:latstep, lonide_out_loc)

!                     axb_4d(1:da_2d_num, :, 1:lonide_out - lonids_out) = axb(1:da_2d_num, &
!                                                                             latids_out_loc:latide_out_loc:latstep, &
!                                                                             lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, :, lonide_out - lonids_out + 1) = axb(1:da_2d_num, &
!                                                                               latids_out_loc:latide_out_loc:latstep, lonide_out_loc)

!                     spread_a_4d(1:da_2d_num, :, 1:lonide_out - lonids_out) = spread_a(1:da_2d_num, &
!                                                                                       latids_out_loc:latide_out_loc:latstep, &
!                                                                                       lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_a_4d(1:da_2d_num, :, lonide_out - lonids_out + 1) = spread_a(1:da_2d_num, &
!                                                                               latids_out_loc:latide_out_loc:latstep, lonide_out_loc)

!                     spread_b_4d(1:da_2d_num, :, 1:lonide_out - lonids_out) = spread_b(1:da_2d_num, &
!                                                                                       latids_out_loc:latide_out_loc:latstep, &
!                                                                                       lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_b_4d(1:da_2d_num, :, lonide_out - lonids_out + 1) = spread_b(1:da_2d_num, &
!                                                                               latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                 elseif ((latide == num_lat) .and. (lonide /= num_lon)) then
!                     axa_4d(1:da_2d_num, 1:latide_out - latids_out, :) = axa(1:da_2d_num, &
!                                                                             latids_out_loc:latide_out_loc:latstep, &
!                                                                             lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, latide_out - latids_out + 1, :) = axa(1:da_2d_num, &
!                                                                               latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)

!                     axb_4d(1:da_2d_num, 1:latide_out - latids_out, :) = axb(1:da_2d_num, &
!                                                                             latids_out_loc:latide_out_loc:latstep, &
!                                                                             lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, latide_out - latids_out + 1, :) = axb(1:da_2d_num, &
!                                                                               latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)

!                     spread_a_4d(1:da_2d_num, 1:latide_out - latids_out, :) = spread_a(1:da_2d_num, &
!                                                                                       latids_out_loc:latide_out_loc:latstep, &
!                                                                                       lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_a_4d(1:da_2d_num, latide_out - latids_out + 1, :) = spread_a(1:da_2d_num, &
!                                                                               latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)

!                     spread_b_4d(1:da_2d_num, 1:latide_out - latids_out, :) = spread_b(1:da_2d_num, &
!                                                                                       latids_out_loc:latide_out_loc:latstep, &
!                                                                                       lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_b_4d(1:da_2d_num, latide_out - latids_out + 1, :) = spread_b(1:da_2d_num, &
!                                                                               latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                 elseif ((latide == num_lat) .and. (lonide == num_lon)) then
!                     axa_4d(1:da_2d_num, 1:latide_out - latids_out, 1:lonide_out - lonids_out) &
!                         = axa(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, &
!                               lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, latide_out - latids_out + 1, 1:lonide_out - lonids_out) &
!                         = axa(1:da_2d_num, latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                     axa_4d(1:da_2d_num, 1:latide_out - latids_out, lonide_out - lonids_out + 1) &
!                         = axa(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                     axa_4d(1:da_2d_num, latide_out - latids_out + 1, lonide_out - lonids_out + 1) &
!                         = axa(1:da_2d_num, latide_out_loc, lonide_out_loc)

!                     axb_4d(1:da_2d_num, 1:latide_out - latids_out, 1:lonide_out - lonids_out) &
!                         = axb(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, &
!                               lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, latide_out - latids_out + 1, 1:lonide_out - lonids_out) &
!                         = axb(1:da_2d_num, latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                     axb_4d(1:da_2d_num, 1:latide_out - latids_out, lonide_out - lonids_out + 1) &
!                         = axb(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                     axb_4d(1:da_2d_num, latide_out - latids_out + 1, lonide_out - lonids_out + 1) &
!                         = axb(1:da_2d_num, latide_out_loc, lonide_out_loc)

!                     spread_a_4d(1:da_2d_num, 1:latide_out - latids_out, 1:lonide_out - lonids_out) &
!                         = spread_a(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, &
!                                    lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_a_4d(1:da_2d_num, latide_out - latids_out + 1, 1:lonide_out - lonids_out) &
!                         = spread_a(1:da_2d_num, latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_a_4d(1:da_2d_num, 1:latide_out - latids_out, lonide_out - lonids_out + 1) &
!                         = spread_a(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                     spread_a_4d(1:da_2d_num, latide_out - latids_out + 1, lonide_out - lonids_out + 1) &
!                         = spread_a(1:da_2d_num, latide_out_loc, lonide_out_loc)

!                     spread_b_4d(1:da_2d_num, 1:latide_out - latids_out, 1:lonide_out - lonids_out) &
!                         = spread_b(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, &
!                                    lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_b_4d(1:da_2d_num, latide_out - latids_out + 1, 1:lonide_out - lonids_out) &
!                         = spread_b(1:da_2d_num, latide_out_loc, lonids_out_loc:lonide_out_loc:lonstep)
!                     spread_b_4d(1:da_2d_num, 1:latide_out - latids_out, lonide_out - lonids_out + 1) &
!                         = spread_b(1:da_2d_num, latids_out_loc:latide_out_loc:latstep, lonide_out_loc)
!                     spread_b_4d(1:da_2d_num, latide_out - latids_out + 1, lonide_out - lonids_out + 1) &
!                         = spread_b(1:da_2d_num, latide_out_loc, lonide_out_loc)
!                 end if
!             end if

!             ! hash_key = "realfield:"//trim(adjustl(atm_mpas_sceneid))//":"// &
!             !            trim(adjustl(num_lon_str))//"x"//trim(adjustl(num_lat_str)) &
!             !            //":"//trim(adjustl(date_char))
!             ! if ((lonstep .ne. 1) .and. (latstep .ne. 1)) then
!             !     call RedisHmgetf3d(rc, hash_key, 'p', lonids_out, lonide_out, 1, latids_out, latide_out, 1, &
!             !          mpas_num_lev_start, mpas_num_lev, zstep, 1, ph_ref)
!             ! elseif((lonstep == 1) .and. (latstep == 1)) then
!             !     call RedisHmgetf3d(rc, hash_key, 'p', lonids, lonide, lonstep, latids, latide, latstep, &
!             !          mpas_num_lev_start, mpas_num_lev, zstep, 1, ph_ref)
!             ! else
!             !     call log_error("obs_stat_interval_lon and obs_stat_interval_lat are wrong" ,__FILE__, __LINE__)
!             ! endif

!             !for era5
!             !do k = 1, (mpas_num_lev - mpas_num_lev_start)/zstep+1
!             !    do i = 1, latide_out-latids_out+1
!             !        do j = 1, lonide_out-lonids_out+1
!             !            ph_ref(k,i,j) = lev_phs(k)
!             !        end do
!             !    end do
!             !end do

!             do i = 1, latide_out - latids_out + 1
!                 do j = 1, lonide_out - lonids_out + 1
!                     ! calculate gmcore ph
!                     if ((latids_out_loc + (i - 1)*latstep + latids - 1) < num_lat .and. &
!                         (lonids_out_loc + (j - 1)*lonstep + lonids - 1) < num_lon) then
!                         axb_tmp = axb(:, latids_out_loc + (i - 1)*latstep, lonids_out_loc + (j - 1)*lonstep)
!                         axa_tmp = axa(:, latids_out_loc + (i - 1)*latstep, lonids_out_loc + (j - 1)*lonstep)
!                         spread_b_tmp = spread_b(:, latids_out_loc + (i - 1)*latstep, lonids_out_loc + (j - 1)*lonstep)
!                         spread_a_tmp = spread_a(:, latids_out_loc + (i - 1)*latstep, lonids_out_loc + (j - 1)*lonstep)
!                     elseif ((latids_out_loc + (i - 1)*latstep + latids - 1) >= num_lat .and. &
!                             (lonids_out_loc + (j - 1)*lonstep + lonids - 1) < num_lon) then
!                         axb_tmp = axb(:, latide_out_loc, lonids_out_loc + (j - 1)*lonstep)
!                         axa_tmp = axa(:, latide_out_loc, lonids_out_loc + (j - 1)*lonstep)
!                         spread_b_tmp = spread_b(:, latide_out_loc, lonids_out_loc + (j - 1)*lonstep)
!                         spread_a_tmp = spread_a(:, latide_out_loc, lonids_out_loc + (j - 1)*lonstep)
!                     elseif ((latids_out_loc + (i - 1)*latstep + latids - 1) < num_lat .and. &
!                             (lonids_out_loc + (j - 1)*lonstep + lonids - 1) >= num_lon) then
!                         axb_tmp = axb(:, latids_out_loc + (i - 1)*latstep, lonide_out_loc)
!                         axa_tmp = axa(:, latids_out_loc + (i - 1)*latstep, lonide_out_loc)
!                         spread_b_tmp = spread_b(:, latids_out_loc + (i - 1)*latstep, lonide_out_loc)
!                         spread_a_tmp = spread_a(:, latids_out_loc + (i - 1)*latstep, lonide_out_loc)
!                     elseif ((latids_out_loc + (i - 1)*latstep + latids - 1) >= num_lat .and. &
!                             (lonids_out_loc + (j - 1)*lonstep + lonids - 1) >= num_lon) then
!                         axb_tmp = axb(:, latide_out_loc, lonide_out_loc)
!                         axa_tmp = axa(:, latide_out_loc, lonide_out_loc)
!                         spread_b_tmp = spread_b(:, latide_out_loc, lonide_out_loc)
!                         spread_a_tmp = spread_a(:, latide_out_loc, lonide_out_loc)
!                     end if

!                     do k = 1, num_lev + 1
!                         ph_lev_axb(k) = da_vert_coord_calc_ph_lev(k, axb_tmp(ps_pos))
!                         ph_lev_axa(k) = da_vert_coord_calc_ph_lev(k, axa_tmp(ps_pos))
!                     end do

!                     do k = 1, num_lev
!                         ph_axb(k) = 0.5d0*(ph_lev_axb(k) + ph_lev_axb(k + 1))
!                         ph_axa(k) = 0.5d0*(ph_lev_axa(k) + ph_lev_axa(k + 1))
!                     end do
! !!!!!!!!debug
! !    if (pid == 101 .and. i == 20 .and. j == 95) then
! !        print *, "ph_axb", ph_axb, "ph_axa", ph_axa
! !        print *, "ph_ref", ph_ref(:, i, j)
! !    endif
! !!!!!!!!!!!!
!                     ! interp
! !                    m = 1
! !                    n = 1
!                     do k = 1, (mpas_num_lev - mpas_num_lev_start)/zstep + 1
!                         do ik = 1, num_lev
!                             if (ph_ref(k, i, j) - ph_axb(ik) > 0.00001d0) m = ik + 1
!                         end do
! !                        do while (m <= num_lev .and. ph_ref(k, i, j) - ph_axb(m) > 0.00001d0)
! !                            m = m + 1
! !                        end do
!                         ph_pos_axb(k) = m - 1
!                         do ik = 1, num_lev
!                             if (ph_ref(k, i, j) - ph_axa(ik) > 0.00001d0) n = ik + 1
!                         end do
! !                        do while (n <= num_lev .and. ph_ref(k, i, j) - ph_axa(n) > 0.00001d0)
! !                            n = n + 1
! !                        end do
!                         ph_pos_axa(k) = n - 1
!                     end do
! !!!!!!!!debug
! !     if (pid == 101 .and. i == 20 .and. j == 95) then
! !        print *, "ph_pos_axb", ph_pos_axb, "ph_pos_axa", ph_pos_axa
! !    endif
! !!!!!!!!!!!!
!                     do k = 1, (mpas_num_lev - mpas_num_lev_start)/zstep + 1
!                         if (ph_pos_axb(k) >= 1 .and. ph_pos_axb(k) < num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var - 1) + ph_pos_axb(k)
!                                 tk = da_2d_num + mpas_num_lev*(var - 1) + mpas_num_lev_start + (k - 1)*zstep
!                                 t3 = (log(ph_axb(ph_pos_axb(k) + 1)) - log(ph_ref(k, i, j)))/ &
!                                      (log(ph_axb(ph_pos_axb(k) + 1)) - log(ph_axb(ph_pos_axb(k))))
!                                 axb_4d(tk, i, j) = axb_tmp(tl)*t3 + axb_tmp(tl + 1)*(1 - t3)
!                                 spread_b_4d(tk, i, j) = spread_b_tmp(tl)*t3 + spread_b_tmp(tl + 1)*(1 - t3)
!                             end do
!                         elseif (ph_pos_axb(k) == 0) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var - 1) + 1
!                                 tk = da_2d_num + mpas_num_lev*(var - 1) + mpas_num_lev_start + (k - 1)*zstep
!                                 axb_4d(tk, i, j) = axb_tmp(tl)
!                                 spread_b_4d(tk, i, j) = spread_b_tmp(tl)
!                             end do
!                         elseif (ph_pos_axb(k) >= num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*var
!                                 tk = da_2d_num + mpas_num_lev*(var - 1) + mpas_num_lev_start + (k - 1)*zstep
!                                 axb_4d(tk, i, j) = axb_tmp(tl)
!                                 spread_b_4d(tk, i, j) = spread_b_tmp(tl)
!                             end do
!                         end if

!                         if (ph_pos_axa(k) >= 1 .and. ph_pos_axa(k) < num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var - 1) + ph_pos_axa(k)
!                                 tk = da_2d_num + mpas_num_lev*(var - 1) + mpas_num_lev_start + (k - 1)*zstep
!                                 t3 = (log(ph_axa(ph_pos_axa(k) + 1)) - log(ph_ref(k, i, j)))/ &
!                                      (log(ph_axa(ph_pos_axa(k) + 1)) - log(ph_axa(ph_pos_axa(k))))
!                                 axa_4d(tk, i, j) = axa_tmp(tl)*t3 + axa_tmp(tl + 1)*(1 - t3)
!                                 spread_a_4d(tk, i, j) = spread_a_tmp(tl)*t3 + spread_a_tmp(tl + 1)*(1 - t3)
!                             end do
!                         elseif (ph_pos_axa(k) == 0) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*(var - 1) + 1
!                                 tk = da_2d_num + mpas_num_lev*(var - 1) + mpas_num_lev_start + (k - 1)*zstep
!                                 axa_4d(tk, i, j) = axa_tmp(tl)
!                                 spread_a_4d(tk, i, j) = spread_a_tmp(tl)
!                             end do
!                         elseif (ph_pos_axa(k) >= num_lev) then
!                             do var = 1, da_3d_num
!                                 tl = da_2d_num + num_lev*var
!                                 tk = da_2d_num + mpas_num_lev*(var - 1) + mpas_num_lev_start + (k - 1)*zstep
!                                 axa_4d(tk, i, j) = axa_tmp(tl)
!                                 spread_a_4d(tk, i, j) = spread_a_tmp(tl)
!                             end do
!                         end if
!                     end do
! !!!!!!!!!!debug
! !    if (pid == 101 .and. i == 20 .and. j == 95) then
! !        print *, "axb_4d", axb_4d(:,i,j), "axa_4d", axa_4d(:,i,j)
! !        print *, "axb",i,j, axb(:,i,j), "axa", axa(:,i,j)
! !    endif
! !!!!!!!!!!!!!
!                 end do
!             end do
!         end if

!         ! write into nc
!         do i = 1, da_2d_num
!             start2 = [lonids_out, latids_out]
!             count2 = [lonide_out - lonids_out + 1, latide_out - latids_out + 1]
!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     tmp_2d(ii, jj) = axa_4d(i, jj, ii) - axb_4d(i, jj, ii)
!                 end do
!             end do
!             call fiona_output(fid0, trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)

!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     tmp_2d(ii, jj) = axb_4d(i, jj, ii)
!                 end do
!             end do
!             call fiona_output(fid1, trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)

!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     tmp_2d(ii, jj) = spread_b_4d(i, jj, ii)
!                 end do
!             end do
!             call fiona_output(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)

!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     tmp_2d(ii, jj) = spread_a_4d(i, jj, ii)
!                 end do
!             end do
!             call fiona_output(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(i))), tmp_2d, start=start2, count=count2)
!         end do

!         ! if ((pid == 0)) then
!         !     do i = 1, 128
!         !         print*, "output pid[", pid ,"] grid[", i, ",", 64, ",1]: amb=", axa_4d(1, 64, i) - axb_4d(1, 64, i)
!         !     end do
!         ! end if
!         ! if ((pid == 1)) then
!         !     do i = 1, 128
!         !         print*, "output pid[", pid ,"] grid[", i, ",", 1, ",1]: amb=", axa_4d(1, 1, i) - axb_4d(1, 1, i)
!         !     end do
!         ! end if

!         do i = 1, da_3d_num
!             start1 = [lonids_out, latids_out, 1]
!             count1 = [lonide_out - lonids_out + 1, latide_out - latids_out + 1, num_lev_out]
!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     k = 1
!                     do kk = mpas_num_lev_start, mpas_num_lev, zstep
!                         tmp_3d(ii, jj, k) = axa_4d(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii) &
!                                             - axb_4d(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
!                         k = k + 1
!                     end do
!                 end do
!             end do
!             call fiona_output(fid0, trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, start=start1, count=count1)

!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     k = 1
!                     do kk = mpas_num_lev_start, mpas_num_lev, zstep
!                         tmp_3d(ii, jj, k) = axb_4d(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
!                         k = k + 1

!                     end do
!                 end do
!             end do
!             call fiona_output(fid1, trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, start=start1, count=count1)

!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     k = 1
!                     do kk = mpas_num_lev_start, mpas_num_lev, zstep
!                         tmp_3d(ii, jj, k) = spread_b_4d(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
!                         k = k + 1

!                     end do
!                 end do
!             end do
!             call fiona_output(fid1, 'spread_b_'//trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, &
!                               start=start1, count=count1)

!             do ii = 1, lonide_out - lonids_out + 1
!                 do jj = 1, latide_out - latids_out + 1
!                     k = 1
!                     do kk = mpas_num_lev_start, mpas_num_lev, zstep
!                         tmp_3d(ii, jj, k) = spread_a_4d(da_2d_num + (i - 1)*mpas_num_lev + kk, jj, ii)
!                         k = k + 1

!                     end do
!                 end do
!             end do
!             call fiona_output(fid1, 'spread_a_'//trim(adjustl(da_var_name_list(da_2d_num + i))), tmp_3d, &
!                               start=start1, count=count1)
!         end do

!         call fiona_end_output(fid0)
!         call fiona_end_output(fid1)
!         deallocate (levdeg)
!         deallocate (tmp_3d)
!         deallocate (tmp_2d)
!         deallocate (axa_4d)
!         deallocate (axb_4d)
!         deallocate (spread_a_4d)
!         deallocate (spread_b_4d)
!         if (ps_pos .ne. 0) then
!             deallocate (ph_ref)
!         end if
!         call log_print_root("da netcdf output done!")

!     end subroutine da_output_nc

end module da_output_mod
