#include "../../../prec_config.inc"
#define SINGLE_POINT 0

module read_obs_mod

  use coupler_config, da_start_time_array => da_start_time
  use da_namelist_mod
  !use redis_mod
  use datetime
  use randn_mod
  use flogger
  use splitchar
  use string
  use mpi

  implicit none

  type :: obs_list
    character*10         :: obs_type        ! obs type
    integer              :: obs_num         ! number of observation
    integer              :: obs_nz          ! number of obs level
    integer              :: obs_nvar        ! number of obs variable
    character(3),allocatable :: obs_varname(:)  ! variable name of obs; obs_varname(obs_nvar)
    integer, allocatable     :: obs_npos(:)     ! obs start position in background n; obs_npos(obs_nvar)
    integer, allocatable     :: index_obs(:), index_type(:), index_lat(:), index_lon(:) !! index for obs_ordered to save memory
    ! TODO: fixed lat lon in double
    real(8), allocatable     :: lat(:), lon(:)  ! latitude and longitude of obs; lat/lon(obs_num)
    real(8), allocatable     :: ph(:,:)         ! pressure of obs; ph(obs_nz, obs_num)
    ayb_type, allocatable    :: dis_yo(:,:,:)   ! obs variable value(obs_nvar, obs_nz, obs_num)
    yb_type, allocatable     :: pro_yb(:,:,:,:) ! obs objection value(ens, obs_nvar, obs_nz, obs_num)
    real(8), allocatable     :: obs_rinv(:,:,:) ! inverse of the observation error; R^-1(obs_nvar, obs_nz, obs_num)
  end type

  integer :: obs_type_num               ! number of obs type
  integer :: ens

  integer :: obs_type_num_max = 7
  character(len = 10), dimension(:), allocatable :: obs_type_list
  integer :: obs_vertex_id(4)
  ! 纬度相关密度时存放选中的纬圈索引，供 read_obs_regular 使用
  integer, allocatable :: obs_lat_indices(:)
  ! 极地经度稀疏：VARIABLE 时在 allocate_obslist_regular 中设置，供 read_obs_regular 使用
  integer :: pole_lon_num = 0
  integer :: pole_lon_step = 1

  private ens, obs_type_num_max, obs_vertex_id
  integer :: ov_max, num_ov
  character(len = 20), dimension(10) :: ov_name
  integer, allocatable, dimension(:) :: ov_start
  real(4), allocatable          :: yo_tmp_3d(:,:,:,:)
  real(4), allocatable, dimension(:, :, :) :: src_data

  private :: obs_fail, open_obs_file, check_obs_layout
contains

  subroutine obs_fail(msg)
    use, intrinsic :: iso_fortran_env, only: error_unit
    character(*), intent(in) :: msg
    integer :: status_code
    write(error_unit,'(a)') 'DIDA regular observations: '//trim(msg)
    flush(error_unit)
    call MPI_Abort(MPI_COMM_WORLD, 81, status_code)
    error stop 81
  end subroutine

  subroutine open_obs_file(path, expected, unit)
    character(*), intent(in) :: path
    integer(8), intent(in) :: expected
    integer, intent(out) :: unit
    integer(8) :: actual
    integer :: ios
    character(100) :: sizes
    open(newunit=unit, file=path, access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) call obs_fail('cannot open '//trim(path))
    inquire(unit=unit, size=actual, iostat=ios)
    if (ios /= 0) call obs_fail('cannot determine size of '//trim(path))
    if (actual /= expected) then
      write(sizes,'(a,i0,a,i0)') ' expected bytes=', expected, ' actual=', actual
      call obs_fail(trim(path)//trim(sizes))
    end if
  end subroutine

  subroutine check_obs_layout()
    ! Older datasets have no layout file. Always check exact byte counts as well.
    character(512) :: path, names
    integer :: fd, ios, nx, ny, nc, levels(10)
    logical :: present_file
    path = trim(obs_root_path)//'obs_layout.txt'
    inquire(file=path,exist=present_file)
    if (.not.present_file) return
    open(newunit=fd,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) call obs_fail('cannot open '//trim(path))
    read(fd,*,iostat=ios) nx, ny, nc
    if (ios == 0) read(fd,'(a)',iostat=ios) names
    if (ios == 0) read(fd,*,iostat=ios) levels(1:num_ov)
    close(fd)
    if (ios /= 0) call obs_fail('invalid '//trim(path))
    if (nx /= num_lon .or. ny /= num_lat .or. nc /= ov_max .or. &
        trim(names) /= trim(dnn_var_name) .or. any(levels(1:num_ov) /= dnn_var_lev(1:num_ov))) &
        call obs_fail('grid or channel order mismatch in '//trim(path))
  end subroutine

  ! 观测排序:观测纬度从小到大排，纬度相同则经度从小到大排
  recursive subroutine QsortC(L,R,A)
    implicit none
    integer, intent(in) :: L, R
    type(obs_list), intent(inout) :: A
    integer :: iq

    if(L < R) then
      call Partition(L, R, A, iq)
      call QsortC(L, iq-1, A)
      call QsortC(iq, R, A)
    endif
  end subroutine QsortC

  subroutine swap(x,y)
    real(8), intent(inout) :: x,y
    real(8) :: tmp
    
    tmp = x
    x = y
    y = tmp

  end subroutine

  subroutine swapint(x,y)
    integer, intent(inout) :: x,y
    integer :: tmp

    tmp = x
    x = y
    y = tmp
  end subroutine

  subroutine Partition(L, R, A, marker)
    integer, intent(in) :: L, R
    type(obs_list), intent(inout) :: A
    integer, intent(out) :: marker
    integer :: i, j, k, vi, ei
    real(8) :: temp
    real(8) :: lonx, latx      ! pivot point

    lonx = A%lon(L)
    latx = A%lat(L)
    i= L-1
    j= R+1
    do
      j = j-1
      do
        if (A%lat(j) < latx .or. (A%lat(j)==latx .and. A%lon(j)<=lonx)) exit
        j = j-1
      end do
      i = i+1
      do
        if (A%lat(i) > latx .or. (A%lat(i)==latx .and. A%lon(i)>=lonx)) exit
        i = i+1
      end do
      if (i < j) then
        ! exchange A(i) and A(j)
        call swap(A%lon(i), A%lon(j))
        call swap(A%lat(i), A%lat(j))
        call swapint(A%index_obs(i), A%index_obs(j))
        call swapint(A%index_type(i), A%index_type(j))
        call swapint(A%index_lat(i), A%index_lat(j))
        call swapint(A%index_lon(i), A%index_lon(j))
      elseif (i == j) then
        marker = i+1
        return
      else
        marker = i
        return
      endif
    end do
  end subroutine Partition


  subroutine obs_init(ens_in)
    implicit none
    integer :: n, i, indx
    integer, intent(in) :: ens_in

    ens = ens_in

    allocate(obs_type_list(obs_type_num_max))

    call stringsplit(dnn_var_name,':', 20, ov_name, num_ov)
    allocate(ov_start(num_ov))
    indx = 1
    do i = 1, num_ov
      ov_start(i) = indx
      indx = indx + dnn_var_lev(i)
    end do
    ov_max = indx - 1
    ! print *, "parallel init obs", dnn_var_name, num_ov, ov_start


    if (if_regular) then
      obs_type_num = 1
      obs_type_list(1) = 'REGULAR' ! regular distribution
      return
    endif

    n = 0
    if (if_aircar) n = n + 1
    if (if_aircar) obs_type_list(n) = 'AIRCAR'
    if (if_aircft) n = n + 1
    if (if_aircft) obs_type_list(n) = 'AIRCFT'
    if (if_satwnd) n = n + 1
    if (if_satwnd) obs_type_list(n) = 'SATWND'
    if (if_adpupa) n = n + 1
    if (if_adpupa) obs_type_list(n) = 'ADPUPA'
    if (if_gpsro ) n = n + 1
    if (if_gpsro ) obs_type_list(n) = 'GPSRO'
    if (if_sfcshp) n = n + 1
    if (if_sfcshp) obs_type_list(n) = 'SFCSHP'
    if (if_adpsfc) n = n + 1
    if (if_adpsfc) obs_type_list(n) = 'ADPSFC'

    obs_type_num = n


  end subroutine obs_init

  subroutine allocate_obslist(lats_grid, late_grid, lons_grid, lone_grid, ntimes, obstypename, obsinfo)
    ! type(c_ptr), intent(in)        :: rc
    real(4)    , intent(in)        :: lats_grid, late_grid, lons_grid, lone_grid
    integer, intent(in)            :: ntimes
    character(*), intent(in)       :: obstypename
    type(obs_list), intent(inout)  :: obsinfo
    character(:), allocatable      :: hkey, vkey
    character(12)                  :: date_char
    integer                        :: obs_num
    type(datetime_type)              da_start_time
    type(datetime_type)              curr_time

    ! obsinfo%obs_type = obstypename

    ! ! calculate date
    ! da_start_time = create_datetime(year=da_start_time_array(1),  &
    !                                month=da_start_time_array(2), &
    !                                day=da_start_time_array(3),   &
    !                                hour=da_start_time_array(4),  &
    !                                minute=da_start_time_array(5))
    ! curr_time = da_start_time+create_timedelta(seconds=da_in_seconds*ntimes)

    ! date_char   = curr_time%format('%Y%m%d%H%M')

    ! if (trim(adjustl(obstypename)) == 'AIRCAR') then
    !   obsinfo%obs_nz   = 1
    !   obsinfo%obs_nvar = 3
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'u'
    !   obsinfo%obs_varname(2) = 'v'
    !   obsinfo%obs_varname(3) = 'pt'
    ! elseif (trim(adjustl(obstypename)) == 'AIRCFT') then
    !   obsinfo%obs_nz   = 1
    !   obsinfo%obs_nvar = 3
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'u'
    !   obsinfo%obs_varname(2) = 'v'
    !   obsinfo%obs_varname(3) = 'pt'
    ! elseif (trim(adjustl(obstypename)) == 'SATWND') then
    !   obsinfo%obs_nz   = 1
    !   obsinfo%obs_nvar = 2
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'u'
    !   obsinfo%obs_varname(2) = 'v'
    ! elseif (trim(adjustl(obstypename)) == 'ADPUPA') then
    !   obsinfo%obs_nz   = adpupa_num_lev
    !   obsinfo%obs_nvar = 3
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'u'
    !   obsinfo%obs_varname(2) = 'v'
    !   obsinfo%obs_varname(3) = 'pt'
    ! elseif (trim(adjustl(obstypename)) == 'GPSRO') then
    !   obsinfo%obs_nz   = gpsro_num_lev
    !   obsinfo%obs_nvar = 1
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'pt'
    ! elseif (trim(adjustl(obstypename)) == 'SFCSHP') then
    !   obsinfo%obs_nz   = 1
    !   obsinfo%obs_nvar = 3
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'u'
    !   obsinfo%obs_varname(2) = 'v'
    !   obsinfo%obs_varname(3) = 'pt'
    ! elseif (trim(adjustl(obstypename)) == 'ADPSFC') then
    !   obsinfo%obs_nz   = 1
    !   obsinfo%obs_nvar = 3
    !   allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    !   obsinfo%obs_varname(1) = 'u'
    !   obsinfo%obs_varname(2) = 'v'
    !   obsinfo%obs_varname(3) = 'pt'
    ! endif


    ! ! get number of obs in the block
    ! hkey = "obs:" // trim(adjustl(obs_sceneid)) // ":" // trim(adjustl(obstypename)) //":" // trim(adjustl(date_char))
    ! call RedisObscount(rc, trim(hkey), lons_grid, lone_grid, lats_grid, late_grid, obs_num)
    ! if (trim(adjustl(obstypename)) == 'ADPUPA') then
    !   obsinfo%obs_num = obs_num/adpupa_num_lev
    ! elseif (trim(adjustl(obstypename)) == 'GPSRO') then
    !   obsinfo%obs_num = obs_num/gpsro_num_lev
    ! else
    !   obsinfo%obs_num = obs_num
    ! endif

    ! allocate(obsinfo%obs_npos(obsinfo%obs_nvar))
    ! allocate(obsinfo%lat(obsinfo%obs_num))
    ! allocate(obsinfo%lon(obsinfo%obs_num))
    ! allocate(obsinfo%ph(obsinfo%obs_nz, obsinfo%obs_num))
    ! allocate(obsinfo%dis_yo(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    ! allocate(obsinfo%pro_yb(ens, obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    ! allocate(obsinfo%obs_rinv(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))

  end subroutine allocate_obslist

  subroutine allocate_obslist_regular(lats, late, lons, lone, ntimes, obstypename, obsinfo)
    ! type(c_ptr), intent(in)        :: rc
    integer    , intent(in)        :: lats, late, lons, lone
    integer, intent(in)            :: ntimes
    character(*), intent(in)       :: obstypename
    type(obs_list), intent(inout)  :: obsinfo
    integer                        :: obs_lon_num, obs_lat_num
    integer                        :: n, k
    real(8), parameter             :: pi = 4.0d0*atan(1.0d0)
    real(8)                        :: avg_lat, lat_deg, lat_abs, factor
    integer                        :: j, last_taken, cnt, step_lat_i, nglobal, iloc, myrank, ierr_mpi
    integer                        :: j_mid, j_sym, i, m, itmp
    integer                        :: line_start, line_end
    integer                        :: obs_num_count
    integer, allocatable           :: tmp_lat_list(:)
    character(4096)                :: msg
    character(8)                   :: logic_type

    obsinfo%obs_type = obstypename
#if (SINGLE_POINT == 0)
    obsinfo%obs_nz   = (mpas_num_lev - mpas_num_lev_start) / obs_vtc_interval + 1
#elif (SINGLE_POINT == 1)
    obsinfo%obs_nz   = 1
#endif

    obsinfo%obs_nvar = 0
    do n = 1, 5
      if (obs_var_name(n) /= '') then
        obsinfo%obs_nvar = obsinfo%obs_nvar+1
      endif
    enddo
    allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    do n = 1, obsinfo%obs_nvar
      obsinfo%obs_varname(n) = obs_var_name(n)
    enddo

    ! print *, "read_obs_init ", obsinfo%obs_nvar, obsinfo%obs_varname

#if (SINGLE_POINT == 0)
    obs_vertex_id(1) = obs_hrz_interval_lon-mod(lons-1,obs_hrz_interval_lon)+lons
    obs_vertex_id(2) = -mod(lone-1,obs_hrz_interval_lon)+lone
    if (mod(lons-1,obs_hrz_interval_lon)<1) then
        obs_vertex_id(1) = obs_vertex_id(1) - obs_hrz_interval_lon
    endif

    !if (mod(lone-1,obs_hrz_interval_lon)<1) then
    !    obs_vertex_id(2) = obs_vertex_id(2) - obs_hrz_interval_lon
    !endif
    obs_lon_num = (obs_vertex_id(2) - obs_vertex_id(1))/obs_hrz_interval_lon+1
    call MPI_Comm_rank(MPI_COMM_WORLD, myrank, ierr_mpi)

    if (lat_a >= 90.0d0 .or. lat_b >= 90.0d0) then
       ! 均匀纬度间隔（原逻辑），同样用 obs_lat_indices 存储
       logic_type = "ORIGINAL"
       pole_lon_num = 0
       obs_vertex_id(3) = obs_hrz_interval_lat-mod(lats-mod(num_lat/2, obs_hrz_interval_lat),obs_hrz_interval_lat)+lats
       obs_vertex_id(4) = -mod(late-mod(num_lat/2, obs_hrz_interval_lat),obs_hrz_interval_lat)+late
       if (mod(lats-mod(num_lat/2, obs_hrz_interval_lat),obs_hrz_interval_lat)<1) obs_vertex_id(3) = obs_vertex_id(3) - obs_hrz_interval_lat
       obs_lat_num = (obs_vertex_id(4) - obs_vertex_id(3))/obs_hrz_interval_lat+1
       if (allocated(obs_lat_indices)) deallocate(obs_lat_indices)
       allocate(obs_lat_indices(obs_lat_num))
       do k = 1, obs_lat_num
          obs_lat_indices(k) = obs_vertex_id(3) + (k-1)*obs_hrz_interval_lat
       end do
    else
       ! 纬度相关密度（极地稀疏）：北纬+赤道 (j=1..j_mid) 用步长逻辑生成，南纬用 num_lat 对称 j_sym = num_lat+1-j；赤道 j_mid 必须参与循环以免漏掉。
       logic_type = "VARIABLE"
       avg_lat = 180.0d0 / dble(num_lat - 1)
       j_mid = (num_lat + 1) / 2
       allocate(tmp_lat_list(num_lat))
       nglobal = 0
       last_taken = 1
       do j = 1, j_mid
          lat_deg = 90.0d0 - dble(j-1)*avg_lat
          lat_abs = abs(lat_deg)
          if (lat_abs <= lat_a) then
            factor = 1.0d0
          else if (lat_abs <= lat_b) then
            factor = cos(lat_abs*pi/180.0d0) / cos(lat_a*pi/180.0d0)
          else
            factor = cos(lat_b*pi/180.0d0) / cos(lat_a*pi/180.0d0)
          end if
          step_lat_i = max(1, floor(dble(obs_hrz_interval_lat) / factor))
          if ((j==1) .or. (j - last_taken) >= step_lat_i) then
            nglobal = nglobal + 1
            tmp_lat_list(nglobal) = j
            last_taken = j
          end if
       end do
       do k = 1, nglobal
          j_sym = num_lat + 1 - tmp_lat_list(k)
          if (j_sym > j_mid) then
             nglobal = nglobal + 1
             tmp_lat_list(nglobal) = j_sym
          end if
       end do
       do i = 1, nglobal - 1
          m = i
          do k = i + 1, nglobal
             if (tmp_lat_list(k) < tmp_lat_list(m)) m = k
          end do
          if (m /= i) then
             itmp = tmp_lat_list(i)
             tmp_lat_list(i) = tmp_lat_list(m)
             tmp_lat_list(m) = itmp
          end if
       end do
       ! 本进程只保留 global indices 中属于 [lats, late] 的
       obs_lat_num = 0
       do k = 1, nglobal
          if (tmp_lat_list(k) >= lats .and. tmp_lat_list(k) <= late) obs_lat_num = obs_lat_num + 1
       end do
       if (allocated(obs_lat_indices)) deallocate(obs_lat_indices)
       allocate(obs_lat_indices(obs_lat_num))
       iloc = 0
       do k = 1, nglobal
          if (tmp_lat_list(k) >= lats .and. tmp_lat_list(k) <= late) then
             iloc = iloc + 1
             obs_lat_indices(iloc) = tmp_lat_list(k)
          end if
       end do
       if (obs_lat_num > 0) then
          obs_vertex_id(3) = obs_lat_indices(1)
          obs_vertex_id(4) = obs_lat_indices(obs_lat_num)
       end if
       ! 极地经度稀疏：lambda=obs_pole_lon_num，只取该数量经度，从 1 起间隔 num_lon/lambda（非整除时 step=max(1,num_lon/pole_lon_num)）
       pole_lon_num = min(obs_pole_lon_num, num_lon)
       pole_lon_step = max(1, num_lon / pole_lon_num)
       if (myrank == 0 .and. pole_lon_num > 0) then
          msg = "[read_obs_mod] VARIABLE pole lon obs idx (lambda=" // to_str(pole_lon_num) // " step=" // to_str(pole_lon_step) // "): "
          do i = 1, pole_lon_num
             if (i > 1) msg = trim(msg) // ","
             msg = trim(msg) // to_str(1 + (i - 1) * pole_lon_step)
          end do
          call log_notice_root(trim(msg))
       end if
       ! 极地行只统计落在本进程经度范围 [lons, lone] 内的经度，避免 Outside interpolation
       obs_num_count = 0
       do k = 1, obs_lat_num
          if (obs_lat_indices(k) == 1 .or. obs_lat_indices(k) == num_lat) then
             do i = 1, pole_lon_num
                if (1 + (i - 1)*pole_lon_step >= lons .and. 1 + (i - 1)*pole_lon_step <= lone) &
                   obs_num_count = obs_num_count + 1
             end do
          else
             obs_num_count = obs_num_count + obs_lon_num
          end if
       end do
       ! 0 号进程打印 VARIABLE 下全局所有纬度格点 indices（分多行，每行最多 80 个）
       if (myrank == 0 .and. nglobal > 0) then
          call log_notice_root("[read_obs_mod] VARIABLE global all " // to_str(nglobal) // " lat indices:")
          do line_start = 1, nglobal, 80
             line_end = min(line_start + 79, nglobal)
             msg = ""
             do k = line_start, line_end
                if (k > line_start) msg = trim(msg) // ","
                msg = trim(msg) // to_str(tmp_lat_list(k))
             end do
             call log_notice_root("[read_obs_mod]   " // trim(msg))
          end do
          ! 观测点纬度间隔：tmp_lat_list(k) - tmp_lat_list(k-1)，k=2..nglobal，共 nglobal-1 个
          if (nglobal >= 2) then
             call log_notice_root("[read_obs_mod] VARIABLE global all " // to_str(nglobal - 1) // " lat intervals:")
             do line_start = 2, nglobal, 80
                line_end = min(line_start + 79, nglobal)
                msg = ""
                do k = line_start, line_end
                   if (k > line_start) msg = trim(msg) // ","
                   msg = trim(msg) // to_str(tmp_lat_list(k) - tmp_lat_list(k - 1))
                end do
                call log_notice_root("[read_obs_mod]   " // trim(msg))
             end do
          end if
       end if
       deallocate(tmp_lat_list)
    end if

    if (logic_type == "VARIABLE") then
       obsinfo%obs_num = obs_num_count
    else
       obsinfo%obs_num = obs_lon_num*obs_lat_num
    end if

    ! 各进程打印 obsinfo%obs_num 与 obs_lat_indices（便于验证观测间隔等变化时 obs 数量）
    if (obs_lat_num > 0) then
       call log_notice("[read_obs_mod] Obs lat indices (" // trim(logic_type) // "): lats=" // to_str(lats) // " late=" // to_str(late) // &
          " obs_lat_num=" // to_str(obs_lat_num) // " obs_num=" // to_str(obsinfo%obs_num) // &
          " vertex_id(3)=" // to_str(obs_vertex_id(3)) // " vertex_id(4)=" // to_str(obs_vertex_id(4)))
       msg = ""
       do k = 1, obs_lat_num
          if (k > 1) msg = trim(msg) // ","
          msg = trim(msg) // to_str(obs_lat_indices(k))
       end do
       call log_notice("[read_obs_mod]   all " // to_str(obs_lat_num) // " indices: " // trim(msg))
    else
       call log_notice("[read_obs_mod] obs_num=" // to_str(obsinfo%obs_num))
    end if
#elif (SINGLE_POINT == 1)
    obs_vertex_id(1) = onepoint_x
    obs_vertex_id(2) = onepoint_x
    obs_vertex_id(3) = onepoint_y
    obs_vertex_id(4) = onepoint_y
    obsinfo%obs_num = 1
#endif

    allocate(obsinfo%obs_npos(obsinfo%obs_nvar))
    allocate(obsinfo%lat(obsinfo%obs_num))
    allocate(obsinfo%lon(obsinfo%obs_num))
    allocate(obsinfo%ph(obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%dis_yo(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%pro_yb(ens, obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%obs_rinv(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))

  end subroutine allocate_obslist_regular

  ! 与 allocate_obslist_regular 中 obs_num 计数一致，供 da_skip_obs_num_comm 时本地填充邻居 obs_num（不分配观测数组）
  subroutine regular_obs_num_for_bounds(lats, late, lons, lone, nout)
    integer, intent(in)  :: lats, late, lons, lone
    integer, intent(out) :: nout

    integer :: obs_lon_num, obs_lat_num
    integer :: obs_vertex_id(4)
    real(8), parameter :: pi = 4.0d0*atan(1.0d0)
    real(8) :: avg_lat, lat_deg, lat_abs, factor
    integer :: j, last_taken, step_lat_i, nglobal, iloc
    integer :: j_mid, j_sym, i, m, itmp, k, ii
    integer :: obs_num_count
    integer, allocatable :: tmp_lat_list(:)
    integer, allocatable :: lat_idx_loc(:)
    integer :: pln, plstep

#if (SINGLE_POINT == 1)
    nout = 1
#else
    obs_vertex_id(1) = obs_hrz_interval_lon - mod(lons - 1, obs_hrz_interval_lon) + lons
    obs_vertex_id(2) = -mod(lone - 1, obs_hrz_interval_lon) + lone
    if (mod(lons - 1, obs_hrz_interval_lon) < 1) then
      obs_vertex_id(1) = obs_vertex_id(1) - obs_hrz_interval_lon
    end if
    obs_lon_num = (obs_vertex_id(2) - obs_vertex_id(1)) / obs_hrz_interval_lon + 1

    if (lat_a >= 90.0d0 .or. lat_b >= 90.0d0) then
      obs_vertex_id(3) = obs_hrz_interval_lat - mod(lats - mod(num_lat/2, obs_hrz_interval_lat), obs_hrz_interval_lat) + lats
      obs_vertex_id(4) = -mod(late - mod(num_lat/2, obs_hrz_interval_lat), obs_hrz_interval_lat) + late
      if (mod(lats - mod(num_lat/2, obs_hrz_interval_lat), obs_hrz_interval_lat) < 1) &
        obs_vertex_id(3) = obs_vertex_id(3) - obs_hrz_interval_lat
      obs_lat_num = (obs_vertex_id(4) - obs_vertex_id(3)) / obs_hrz_interval_lat + 1
      nout = obs_lon_num * obs_lat_num
    else
      avg_lat = 180.0d0 / dble(num_lat - 1)
      j_mid = (num_lat + 1) / 2
      allocate(tmp_lat_list(num_lat))
      nglobal = 0
      last_taken = 1
      do j = 1, j_mid
        lat_deg = 90.0d0 - dble(j - 1)*avg_lat
        lat_abs = abs(lat_deg)
        if (lat_abs <= lat_a) then
          factor = 1.0d0
        else if (lat_abs <= lat_b) then
          factor = cos(lat_abs*pi/180.0d0) / cos(lat_a*pi/180.0d0)
        else
          factor = cos(lat_b*pi/180.0d0) / cos(lat_a*pi/180.0d0)
        end if
        step_lat_i = max(1, floor(dble(obs_hrz_interval_lat) / factor))
        if ((j == 1) .or. (j - last_taken) >= step_lat_i) then
          nglobal = nglobal + 1
          tmp_lat_list(nglobal) = j
          last_taken = j
        end if
      end do
      do k = 1, nglobal
        j_sym = num_lat + 1 - tmp_lat_list(k)
        if (j_sym > j_mid) then
          nglobal = nglobal + 1
          tmp_lat_list(nglobal) = j_sym
        end if
      end do
      do i = 1, nglobal - 1
        m = i
        do k = i + 1, nglobal
          if (tmp_lat_list(k) < tmp_lat_list(m)) m = k
        end do
        if (m /= i) then
          itmp = tmp_lat_list(i)
          tmp_lat_list(i) = tmp_lat_list(m)
          tmp_lat_list(m) = itmp
        end if
      end do
      obs_lat_num = 0
      do k = 1, nglobal
        if (tmp_lat_list(k) >= lats .and. tmp_lat_list(k) <= late) obs_lat_num = obs_lat_num + 1
      end do
      allocate(lat_idx_loc(obs_lat_num))
      iloc = 0
      do k = 1, nglobal
        if (tmp_lat_list(k) >= lats .and. tmp_lat_list(k) <= late) then
          iloc = iloc + 1
          lat_idx_loc(iloc) = tmp_lat_list(k)
        end if
      end do
      pln = min(obs_pole_lon_num, num_lon)
      plstep = max(1, num_lon / pln)
      obs_num_count = 0
      do k = 1, obs_lat_num
        if (lat_idx_loc(k) == 1 .or. lat_idx_loc(k) == num_lat) then
          do ii = 1, pln
            if (1 + (ii - 1)*plstep >= lons .and. 1 + (ii - 1)*plstep <= lone) obs_num_count = obs_num_count + 1
          end do
        else
          obs_num_count = obs_num_count + obs_lon_num
        end if
      end do
      nout = obs_num_count
      deallocate(lat_idx_loc)
      deallocate(tmp_lat_list)
    end if
#endif
  end subroutine regular_obs_num_for_bounds

  ! 全球模式网格下标 id（与 obs_hrz_interval、ORIGINAL/VARIABLE 无关）：1..num_lat × 1..num_lon。
  ! site_id = i_lat + i_lon * num_lat（纬向快变、经向步长 num_lat）；例 721×1440：i_lat=39, i_lon=4 → 39+4*721。
  ! 分块目录锚点取西南角 (lats,lons)；merge 仅引用 late/lone 避免未使用 dummy 告警。
  subroutine regular_obs_dump_site_id(lats, late, lons, lone, site_id)
    integer, intent(in) :: lats, late, lons, lone
    integer, intent(out) :: site_id

#if (SINGLE_POINT == 1)
    site_id = 0
#else
    site_id = lats + lons * num_lat + merge(0, 0, late >= lats .and. lone >= lons)
#endif
  end subroutine regular_obs_dump_site_id

  subroutine allocate_obslist_by_num(obstypename, obs_num_in, obsinfo)

    integer, intent(in) :: obs_num_in
    character(*), intent(in) :: obstypename
    type(obs_list), intent(inout)  :: obsinfo

    obsinfo%obs_num = obs_num_in
    obsinfo%obs_type = obstypename

    if (trim(adjustl(obstypename)) == 'AIRCAR') then
      obsinfo%obs_nz   = 1
      obsinfo%obs_nvar = 3
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'u'
      obsinfo%obs_varname(2) = 'v'
      obsinfo%obs_varname(3) = 'pt'
    elseif (trim(adjustl(obstypename)) == 'AIRCFT') then
      obsinfo%obs_nz   = 1
      obsinfo%obs_nvar = 3
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'u'
      obsinfo%obs_varname(2) = 'v'
      obsinfo%obs_varname(3) = 'pt'
    elseif (trim(adjustl(obstypename)) == 'SATWND') then
      obsinfo%obs_nz   = 1
      obsinfo%obs_nvar = 2
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'u'
      obsinfo%obs_varname(2) = 'v'
    elseif (trim(adjustl(obstypename)) == 'ADPUPA') then
      obsinfo%obs_nz   = adpupa_num_lev
      obsinfo%obs_nvar = 3
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'u'
      obsinfo%obs_varname(2) = 'v'
      obsinfo%obs_varname(3) = 'pt'
    elseif (trim(adjustl(obstypename)) == 'GPSRO') then
      obsinfo%obs_nz   = gpsro_num_lev
      obsinfo%obs_nvar = 1
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'pt'
    elseif (trim(adjustl(obstypename)) == 'SFCSHP') then
      obsinfo%obs_nz   = 1
      obsinfo%obs_nvar = 3
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'u'
      obsinfo%obs_varname(2) = 'v'
      obsinfo%obs_varname(3) = 'pt'
    elseif (trim(adjustl(obstypename)) == 'ADPSFC') then
      obsinfo%obs_nz   = 1
      obsinfo%obs_nvar = 3
      allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
      obsinfo%obs_varname(1) = 'u'
      obsinfo%obs_varname(2) = 'v'
      obsinfo%obs_varname(3) = 'pt'
    endif

    allocate(obsinfo%lat(obsinfo%obs_num))
    allocate(obsinfo%lon(obsinfo%obs_num))
    allocate(obsinfo%ph(obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%dis_yo(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%pro_yb(ens, obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%obs_rinv(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))

  end subroutine

  subroutine allocate_obslist_by_num_regular(obs_num_in, obsinfo)

    integer, intent(in) :: obs_num_in
    type(obs_list), intent(inout)  :: obsinfo
    integer :: n

    obsinfo%obs_num = obs_num_in
#if (SINGLE_POINT == 0)
    obsinfo%obs_nz   = (mpas_num_lev - mpas_num_lev_start) / obs_vtc_interval + 1
#elif (SINGLE_POINT == 1)
    obsinfo%obs_nz   = 1
#endif

    obsinfo%obs_nvar = 0
    do n = 1, 5
      if (obs_var_name(n) /= '') then
        obsinfo%obs_nvar = obsinfo%obs_nvar+1
      endif
    enddo
    allocate(obsinfo%obs_varname(obsinfo%obs_nvar))
    do n = 1, obsinfo%obs_nvar
      obsinfo%obs_varname(n) = obs_var_name(n)
    enddo

    allocate(obsinfo%lat(obsinfo%obs_num))
    allocate(obsinfo%lon(obsinfo%obs_num))
    allocate(obsinfo%ph(obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%dis_yo(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%pro_yb(ens, obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    allocate(obsinfo%obs_rinv(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))

  end subroutine

  subroutine read_obs(ntimes, lats_grid, late_grid, lons_grid, lone_grid, obsinfo)
    implicit none
    ! type(c_ptr), intent(in)       :: rc                      ! redis connection
    integer, intent(in)           :: ntimes                  ! time of data assimilation cycle
    real(4), intent(in)           :: lats_grid, late_grid    ! latitude of first model grid and last grid in the block
    real(4), intent(in)           :: lons_grid, lone_grid    ! longitude of first model grid and last grid in the block
    type(obs_list), intent(inout) :: obsinfo                 ! obs information
    character(:),allocatable      :: hkey, vkey
    type(datetime_type)              da_start_time
    type(datetime_type)              curr_time
    integer                       :: n, i, j, indx
    character(10)                 :: obstypename
    real(4), allocatable          :: lon_buf(:), lat_buf(:), lev_buf(:), randn_1d(:)
    real(4), allocatable          :: val(:,:), val_buf(:,:)
    character(12)                 :: date_char
    integer                       :: obs_num

    ! if (obsinfo%obs_num == 0) return

    ! obstypename = obsinfo%obs_type

    ! ! calculate date
    ! da_start_time = create_datetime(year=da_start_time_array(1),  &
    !                                month=da_start_time_array(2), &
    !                                day=da_start_time_array(3),   &
    !                                hour=da_start_time_array(4),  &
    !                                minute=da_start_time_array(5))
    ! curr_time = da_start_time+create_timedelta(seconds=da_in_seconds*ntimes)
    ! date_char   = curr_time%format('%Y%m%d%H%M')

    ! ! read variable value from redis
    ! hkey = "obs:" // trim(adjustl(obs_sceneid)) // ":" // trim(adjustl(obstypename)) //":" // trim(adjustl(date_char))

    ! do n = 1, obsinfo%obs_nvar
    !   if (n == 1) then
    !     vkey = trim(obsinfo%obs_varname(n))
    !   else
    !     vkey = trim(vkey) // ":" // trim(obsinfo%obs_varname(n))
    !   endif
    !     vkey = trim(vkey) // ":" // trim(obsinfo%obs_varname(n)) // "oe"
    ! enddo

    ! if (trim(adjustl(obstypename)) == 'ADPUPA') then
    !   obs_num = obsinfo%obs_num*adpupa_num_lev
    ! elseif (trim(adjustl(obstypename)) == 'GPSRO') then
    !   obs_num = obsinfo%obs_num*gpsro_num_lev
    ! else
    !   obs_num = obsinfo%obs_num
    ! endif

    ! allocate(lon_buf(obs_num), lat_buf(obs_num), lev_buf(obs_num), &
    !          val_buf(obsinfo%obs_nvar*2+1, obs_num), randn_1d(obs_num))
    
    
    ! !call log_notice("read from redis " // trim(hkey) // " " // trim(vkey))

    ! call RedisGetobserveF(rc, trim(hkey), trim(vkey)//':p', lons_grid, lone_grid, lats_grid, late_grid, &
    !                       lon_buf, lat_buf, lev_buf, val_buf, obsinfo%obs_nvar*2+1)

    ! ! add perturbation: dis_yo_real + std*N(0,1)
    ! allocate(val(obsinfo%obs_nvar, obs_num))
    ! do i = 1, obsinfo%obs_nvar
    !   randn_1d = randn(obs_num)
    !   do j = 1, obs_num
    !     val(i, j) = val_buf(i*2-1, j) + randn_1d(j) * val_buf(i*2, j)
    !   enddo
    ! enddo

    ! ! assign and reshape data
    ! indx = 0
    ! if (trim(adjustl(obstypename)) == 'GPSRO' ) then
    !   do i = 1, obs_num
    !     if (lev_buf(i) == 1) then
    !       indx = indx + 1
    !       obsinfo%lat(indx) = lat_buf(i)
    !       obsinfo%lon(indx) = lon_buf(i)
    !     endif
    !     obsinfo%ph(lev_buf(i), indx) = val_buf(obsinfo%obs_nvar*2+1, i)
    !     do n = 1, obsinfo%obs_nvar
    !       obsinfo%dis_yo(n,lev_buf(i), indx) = val(n, i)
    !       obsinfo%obs_rinv(n,lev_buf(i), indx) = 1.0 / (val_buf(n*2, i)**2)
    !     enddo
    !   enddo
    ! elseif (trim(adjustl(obstypename)) == 'ADPUPA') then
    !   do i = 1, obs_num
    !     if (lev_buf(i) == 1) then
    !       indx = indx + 1
    !       obsinfo%lat(indx) = lat_buf(i)
    !       obsinfo%lon(indx) = lon_buf(i)
    !     endif
    !     obsinfo%ph(lev_buf(i), indx) = val_buf(obsinfo%obs_nvar*2+1, i)
    !     do n = 1, obsinfo%obs_nvar
    !       obsinfo%dis_yo(n,lev_buf(i), indx) = val(n, i)
    !       obsinfo%obs_rinv(n,lev_buf(i), indx) = 1.0 / (val_buf(n*2, i)**2)
    !     enddo
    !   enddo
    ! else
    !   do i = 1, obs_num     
    !     obsinfo%lat(i) = lat_buf(i)
    !     obsinfo%lon(i) = lon_buf(i)
    !     obsinfo%ph(1,i)  = val_buf(obsinfo%obs_nvar*2+1, i)
    !     do n = 1, obsinfo%obs_nvar
    !       obsinfo%dis_yo(n,1,i) = val(n, i)
    !       obsinfo%obs_rinv(n,1,i) = 1.0 / (val_buf(n*2, i)**2)
    !     enddo
    !   enddo
    ! endif

    ! deallocate(lon_buf)
    ! deallocate(lat_buf)
    ! deallocate(lev_buf)
    ! deallocate(val_buf)
    ! deallocate(randn_1d)
    ! deallocate(val)
  end subroutine read_obs

  subroutine read_obs_regular(ntimes, lats, late, lons, lone, obscomm, obsinfo)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in)           :: ntimes                  ! time of data assimilation cycle
    integer, intent(in)           :: lats, late              ! latitude of first model grid and last grid in the block
    integer, intent(in)           :: lons, lone              ! longitude of first model grid and last grid in the block
    integer, intent(in)           :: obscomm
    type(obs_list), intent(inout) :: obsinfo                 ! obs information
    character(:), allocatable     :: hkey, vkey, hash_key_lat, hash_key_lon
    character(5)                  :: num_lon_str, num_lat_str
    integer                       :: latids_start, latids_end, latidn_start, latidn_end
    integer                       :: lonidw_start, lonidw_end, lonide_start, lonide_end
    real(4), allocatable          :: obs_latn_tmp(:), obs_lats_tmp(:)
    real(4), allocatable          :: obs_lone_tmp(:), obs_lonw_tmp(:)
    real(4), allocatable          :: obs_r_tmp(:,:)
    type(datetime_type)              da_start_time
    type(datetime_type)              curr_time
    integer                       :: n, i, j, k, indx, var, col
    character(10)                 :: obstypename
    character(30)                 :: date_char
    character(3)                  :: time_str
    real(4), allocatable          :: randn_1d(:), randn_3d(:,:,:)
    integer                       :: obs_lat_num, obs_lon_num
    integer                       :: obs_z_start, obs_z_step, z_indx
    real(4)                       :: avg_lon, avg_lat
    character(512)                :: obs_data_path, obs_err_path
    integer                       :: obs_unit, ios
    integer                       :: myrk, mysz, ierr, obs_size
    integer                       :: xid, yid, zid
    real(4), allocatable, dimension(:) :: temp_err
    integer(8)                    :: stream_id
    integer                       :: global_lat_idx, global_lon_idx

    call GPTLstart("read_obs_regular_total")

    ! read lon and lat
    write(num_lon_str, "(i5)") num_lon
    write(num_lat_str, "(i5)") num_lat

    call MPI_Comm_rank(obscomm, myrk, ierr)

    hash_key_lat = "lat:" // trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str))
    hash_key_lon = "lon:" // trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str))

    latids_start = obs_vertex_id(3)
    latids_end   = obs_vertex_id(4)
    latidn_start = obs_vertex_id(3)+1
    latidn_end   = obs_vertex_id(4)+1

    lonidw_start = obs_vertex_id(1)
    lonidw_end   = obs_vertex_id(2)
    lonide_start = obs_vertex_id(1)+1
    lonide_end   = obs_vertex_id(2)+1

#if (SINGLE_POINT == 0)
    call GPTLstart("read_obs_regular_grid")
    if (allocated(obs_lat_indices)) then
       obs_lat_num = size(obs_lat_indices)
    else
       obs_lat_num  = (latidn_end-latidn_start)/obs_hrz_interval_lat+1
    end if
    obs_lon_num  = (lonide_end-lonide_start)/obs_hrz_interval_lon+1
    obs_z_start  = mpas_num_lev_start
    obs_z_step   = obs_vtc_interval
#elif (SINGLE_POINT == 1)
    obs_lat_num  = 1
    obs_lon_num  = 1
    obs_z_start  = onepoint_z
    obs_z_step   = 1
#endif
    
    allocate(obs_latn_tmp(obs_lat_num), obs_lats_tmp(obs_lat_num))
    allocate(obs_lonw_tmp(obs_lon_num), obs_lone_tmp(obs_lon_num))
    !call RedisHmgetf1d(rc, hash_key_lat, "lat", latidn_start, latidn_end, obs_hrz_interval_lat, 1, obs_latn_tmp)

    avg_lat = 180.0 / (num_lat - 1) ! pole
    avg_lon = 360.0 / num_lon

    !call RedisHmgetf1d(rc, hash_key_lat, "lat", latids_start, latids_end, obs_hrz_interval_lat, 1, obs_lats_tmp)
    do indx = 1, obs_lat_num
       obs_lats_tmp(indx) = 90.0 - (obs_lat_indices(indx)-1) * avg_lat
    end do

    !call RedisHmgetf1d(rc, hash_key_lon, "lon", lonidw_start, lonidw_end, obs_hrz_interval_lon, 1, obs_lonw_tmp)
    indx = 0
    do i = lonidw_start, lonidw_end, obs_hrz_interval_lon
      indx = indx + 1
      obs_lonw_tmp(indx) = 0.0 + (i-1) * avg_lon
    end do

    ! 按行填 lat/lon：极地行只填本进程经度范围 [lonidw_start,lonidw_end] 内的经度
    indx = 0
    do j = 1, obs_lat_num
      if (pole_lon_num > 0 .and. (obs_lat_indices(j) == 1 .or. obs_lat_indices(j) == num_lat)) then
        do i = 1, pole_lon_num
          if (1 + (i - 1)*pole_lon_step >= lonidw_start .and. 1 + (i - 1)*pole_lon_step <= lonidw_end) then
            indx = indx + 1
            obsinfo%lat(indx) = obs_lats_tmp(j)
            obsinfo%lon(indx) = 0.0 + (1 + (i - 1)*pole_lon_step - 1) * avg_lon
          end if
        end do
      else
        do i = 1, obs_lon_num
          indx = indx + 1
          obsinfo%lat(indx) = obs_lats_tmp(j)
          obsinfo%lon(indx) = obs_lonw_tmp(i)
        end do
      end if
    end do

    deallocate(obs_latn_tmp, obs_lats_tmp, obs_lonw_tmp, obs_lone_tmp)
#if (SINGLE_POINT == 0)
    call GPTLstop("read_obs_regular_grid")
#endif

    ! read obs_r
    hkey = "obserror:" // trim(adjustl(atm_mpas_sceneid)) // ":" //&
            trim(adjustl(num_lon_str)) // "x"//trim(adjustl(num_lat_str))
    do n = 1, obsinfo%obs_nvar
      if (n == 1) then
        vkey = trim(obsinfo%obs_varname(n))
      else
        vkey = trim(vkey) // ":" // trim(obsinfo%obs_varname(n))
      endif
    enddo

    allocate(obs_r_tmp(obsinfo%obs_nvar, obsinfo%obs_nz))

    obs_err_path = trim(obs_root_path) // 'era5_obserr.bin'
    allocate(temp_err(ov_max))
    call GPTLstart("read_obs_regular_obserr_io_bcast")
    if (myrk == 0) then
      ! TODO: 单精度观测场
      call check_obs_layout()
      call open_obs_file(obs_err_path, 4_8 * ov_max, obs_unit)
      read(obs_unit,iostat=ios) temp_err
      close(obs_unit)
      if (ios /= 0) call obs_fail('short read '//trim(obs_err_path))
      if (.not.ieee_is_finite(obs_err) .or. obs_err <= 0) call obs_fail('invalid obs_err')
      if (.not.all(ieee_is_finite(temp_err))) call obs_fail('nonfinite '//trim(obs_err_path))
    end if
    call MPI_Bcast(temp_err, ov_max, MPI_REAL4, 0, obscomm, ierr)
    call GPTLstop("read_obs_regular_obserr_io_bcast")


#if (SINGLE_POINT == 0)
    !call RedisHmgetf1d(rc, hkey, vkey, mpas_num_lev_start, &
    !                   mpas_num_lev, obs_vtc_interval, obsinfo%obs_nvar, obs_r_tmp)

    call GPTLstart("read_obs_regular_obserr_build")
    do n = 1, obsinfo%obs_nvar
      indx = 0
      do i = 1, num_ov
        if (trim(obsinfo%obs_varname(n)) == trim(ov_name(i))) then
          indx = i
        end if
      end do
      if (indx == 0) call obs_fail('unknown variable '//trim(obsinfo%obs_varname(n)))
      if (mpas_num_lev_start < 1 .or. obs_vtc_interval < 1 .or. &
          mpas_num_lev_start + (obsinfo%obs_nz-1)*obs_vtc_interval > dnn_var_lev(indx)) &
          call obs_fail('level outside '//trim(obsinfo%obs_varname(n)))
      do k = 1, obsinfo%obs_nz
        zid = ov_start(indx) +  mpas_num_lev_start + (k-1) * obs_vtc_interval - 1
        obs_r_tmp(n,k) = temp_err(zid) * obs_err
        if (.not.ieee_is_finite(obs_r_tmp(n,k)) .or. obs_r_tmp(n,k) < sqrt(tiny(1.0)) .or. &
            obs_r_tmp(n,k) > sqrt(huge(1.0))) call obs_fail('invalid sigma for '//trim(obsinfo%obs_varname(n)))
      end do
    end do
    call GPTLstop("read_obs_regular_obserr_build")
                       
#elif (SINGLE_POINT == 1)
    call RedisHmgetf1d(rc, hkey, vkey, onepoint_z, onepoint_z, 1, obsinfo%obs_nvar, obs_r_tmp)
    !onepoint debug
    obs_r_tmp(1,1) = 0.5
    call log_notice("[read_obs_mod] onepoint debug obserror obs_nvar=" // to_str(obsinfo%obs_nvar) // " r_tmp(1,1)=" // to_str(obs_r_tmp(1,1)))
#endif

    ! print *, "obserror debug ", obs_r_tmp, obsinfo%obs_nvar, obsinfo%obs_nz, obs_err

    call GPTLstart("read_obs_regular_obsrinv")
    do n = 1, obsinfo%obs_nvar
      do i = 1, obsinfo%obs_nz
        do j = 1, obsinfo%obs_num
          obsinfo%obs_rinv(n, i, j) = 1.0 / (obs_r_tmp(n, i)**2)
        enddo
      enddo
    enddo
    call GPTLstop("read_obs_regular_obsrinv")
    deallocate(obs_r_tmp)
    deallocate(temp_err)

    ! read yo
    da_start_time = create_datetime(year=da_start_time_array(1),  &
                                   month=da_start_time_array(2), &
                                   day=da_start_time_array(3),   &
                                   hour=da_start_time_array(4),  &
                                   minute=da_start_time_array(5))
    curr_time = da_start_time+create_timedelta(seconds=da_in_seconds*ntimes)
    date_char = curr_time%format('%Y-%m-%d-%H_%M_00.bin')

    obs_data_path = trim(obs_root_path) // date_char

    ! call log_notice('obs_data:'//obs_data_path)
    
    if (ntimes == 0) then
      call GPTLstart("read_obs_regular_alloc")
      allocate(src_data(num_lon,num_lat,ov_max))
      allocate(yo_tmp_3d(obsinfo%obs_nvar, obsinfo%obs_nz, obs_lat_num, obs_lon_num))
      call GPTLstop("read_obs_regular_alloc")
    end if

    hkey = "realfield:" // trim(adjustl(atm_mpas_sceneid)) //":" //&
           trim(adjustl(num_lon_str)) // "x"// trim(adjustl(num_lat_str)) &
           // ":" //trim(adjustl(date_char))
    !vkey = 'p'
    !era5 no p
    do n = 1, obsinfo%obs_nvar
      if (n == 1) then
        vkey = trim(obsinfo%obs_varname(n))
      else
        vkey = trim(vkey) // ":" // trim(obsinfo%obs_varname(n))
      endif
      !vkey = trim(vkey) // ":" // trim(obsinfo%obs_varname(n))
    enddo

    
    call GPTLstart("read_obs_regular_alloc")
    allocate(randn_1d(obsinfo%obs_num), randn_3d(obsinfo%obs_nvar, obsinfo%obs_nz, obsinfo%obs_num))
    call GPTLstop("read_obs_regular_alloc")

    call GPTLstart("read_obs_regular_obsdata_io_bcast")
    if (myrk == 0) then
      ! TODO: 单精度观测场
      call open_obs_file(obs_data_path, 4_8 * ov_max * num_lat * num_lon, obs_unit)
      read(obs_unit,iostat=ios) src_data
      close(obs_unit)
      if (ios /= 0) call obs_fail('short read '//trim(obs_data_path))
      if (.not.all(ieee_is_finite(src_data))) call obs_fail('nonfinite '//trim(obs_data_path))
    end if
    obs_size = ov_max * num_lat * num_lon
    call MPI_Bcast(src_data, obs_size, MPI_REAL4, 0, obscomm, ierr)
    call GPTLstop("read_obs_regular_obsdata_io_bcast")

#if (SINGLE_POINT == 0)
    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1), obs_vertex_id(2), &
    !      obs_hrz_interval_lon, obs_vertex_id(3)+1, obs_vertex_id(4)+1, obs_hrz_interval_lat, &
    !      mpas_num_lev_start, mpas_num_lev, obs_vtc_interval, obsinfo%obs_nvar, yo_nw_tmp_3d)

    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1)+1, obs_vertex_id(2)+1, &
    !      obs_hrz_interval_lon, obs_vertex_id(3)+1,obs_vertex_id(4)+1, obs_hrz_interval_lat, &
    !      mpas_num_lev_start, mpas_num_lev, obs_vtc_interval, obsinfo%obs_nvar, yo_ne_tmp_3d)

    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1), obs_vertex_id(2), &
    !      obs_hrz_interval_lon, obs_vertex_id(3), obs_vertex_id(4), obs_hrz_interval_lat, &
    !      mpas_num_lev_start, mpas_num_lev, obs_vtc_interval, obsinfo%obs_nvar, yo_sw_tmp_3d)

    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1)+1, obs_vertex_id(2)+1,&
    !      obs_hrz_interval_lat, obs_vertex_id(3), obs_vertex_id(4),obs_hrz_interval_lon, &
    !      mpas_num_lev_start, mpas_num_lev, obs_vtc_interval, obsinfo%obs_nvar, yo_se_tmp_3d)


    !call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1), obs_vertex_id(2),&
    !     obs_hrz_interval_lon, obs_vertex_id(3), obs_vertex_id(4),obs_hrz_interval_lat, &
    !     mpas_num_lev_start, mpas_num_lev, obs_vtc_interval, obsinfo%obs_nvar, yo_tmp_3d)
    ! print *, "read_obs_debug num ", obs_lat_num, obs_lon_num
    ! print *, "read_obs_debug pos ", obs_vertex_id(1), obs_vertex_id(2), obs_vertex_id(3), obs_vertex_id(4)
    call GPTLstart("read_obs_regular_yo_fill")
    do n = 1, obsinfo%obs_nvar
      indx = 0
      do i = 1, num_ov
        if (trim(obsinfo%obs_varname(n)) == trim(ov_name(i))) then
          indx = i
        end if
      end do
      !print *, "read_obs_debug ", obsinfo%obs_varname(n), indx, ov_start(indx)
      do k = 1, obsinfo%obs_nz
        do j = 1, obs_lat_num
          if (pole_lon_num > 0 .and. (obs_lat_indices(j) == 1 .or. obs_lat_indices(j) == num_lat)) then
            ! 极地行：只读本进程经度范围内的点，按列 1,2,... 打包到 yo_tmp_3d
            col = 0
            do i = 1, pole_lon_num
              if (1 + (i-1)*pole_lon_step >= lonidw_start .and. 1 + (i-1)*pole_lon_step <= lonidw_end) then
                col = col + 1
                xid = 1 + (i-1) * pole_lon_step
                yid = obs_lat_indices(j)
                zid = ov_start(indx) + mpas_num_lev_start + (k-1) * obs_vtc_interval - 1
                yo_tmp_3d(n,k,j,col) = src_data(xid,yid,zid)
                ! if (isnan(yo_tmp_3d(n,k,j,col))) then
                !   call log_notice("[read_obs_mod] nan in read_obs n=" // to_str(n) // " k=" // to_str(k) // " j=" // to_str(j) // " col=" // to_str(col) // " zid=" // to_str(zid) // " yid=" // to_str(yid) // " xid=" // to_str(xid))
                ! end if
              end if
            end do
          else
            do i = 1, obs_lon_num
              xid = obs_vertex_id(1) + (i-1) * obs_hrz_interval_lon
              yid = obs_lat_indices(j)
              zid = ov_start(indx) + mpas_num_lev_start + (k-1) * obs_vtc_interval - 1
              yo_tmp_3d(n,k,j,i) = src_data(xid,yid,zid)
              ! if (isnan(yo_tmp_3d(n,k,j,i))) then
              !   call log_notice("[read_obs_mod] nan in read_obs n=" // to_str(n) // " k=" // to_str(k) // " j=" // to_str(j) // " i=" // to_str(i) // " zid=" // to_str(zid) // " yid=" // to_str(yid) // " xid=" // to_str(xid))
              ! end if
            end do
          end if
        end do
      end do
    end do
    call GPTLstop("read_obs_regular_yo_fill")

#elif (SINGLE_POINT == 1)
    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1), obs_vertex_id(2), &
    !      obs_hrz_interval_lon, obs_vertex_id(3)+1, obs_vertex_id(4)+1, obs_hrz_interval_lat, &
    !      onepoint_z, onepoint_z, 1, obsinfo%obs_nvar, yo_nw_tmp_3d)

    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1)+1, obs_vertex_id(2)+1, &
    !      obs_hrz_interval_lon, obs_vertex_id(3)+1,obs_vertex_id(4)+1, obs_hrz_interval_lat, &
    !      onepoint_z, onepoint_z, 1, obsinfo%obs_nvar, yo_ne_tmp_3d)

    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1), obs_vertex_id(2), &
    !      obs_hrz_interval_lon, obs_vertex_id(3), obs_vertex_id(4), obs_hrz_interval_lat, &
    !      onepoint_z, onepoint_z, 1, obsinfo%obs_nvar, yo_sw_tmp_3d)

    ! call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1)+1, obs_vertex_id(2)+1,&
    !      obs_hrz_interval_lat, obs_vertex_id(3), obs_vertex_id(4),obs_hrz_interval_lon, &
    !      onepoint_z, onepoint_z, 1, obsinfo%obs_nvar, yo_se_tmp_3d)

    call RedisHmgetf3d(rc, hkey, vkey, obs_vertex_id(1), obs_vertex_id(2),&
         obs_hrz_interval_lat, obs_vertex_id(3), obs_vertex_id(4),obs_hrz_interval_lon, &
         onepoint_z, onepoint_z, 1, obsinfo%obs_nvar, yo_tmp_3d)
    !onepoint debug
    !yo_tmp_3d(1,1,1,1) = 300.6053

#endif
    !yo_tmp_3d =(yo_nw_tmp_3d + yo_sw_tmp_3d + yo_ne_tmp_3d + yo_se_tmp_3d)/4.0
    !print *, "onepoint debug obsvalue ", obsinfo%obs_nvar, onepoint_x, onepoint_y, onepoint_z, yo_tmp_3d(1,1,1,1)

    !ph（与 lat/lon 同序：极地行只含本进程经度范围内的点）
    call GPTLstart("read_obs_regular_ph_fill")
    indx = 0
    do j = 1, obs_lat_num
      if (pole_lon_num > 0 .and. (obs_lat_indices(j) == 1 .or. obs_lat_indices(j) == num_lat)) then
        do i = 1, pole_lon_num
          if (1 + (i - 1)*pole_lon_step >= lonidw_start .and. 1 + (i - 1)*pole_lon_step <= lonidw_end) then
            indx = indx + 1
            z_indx = obs_z_start
            do k = 1, obsinfo%obs_nz
              obsinfo%ph(k, indx) = lev_phs(z_indx)
              z_indx = z_indx + obs_z_step
            end do
          end if
        end do
      else
        do i = 1, obs_lon_num
          indx = indx + 1
          z_indx = obs_z_start
          do k = 1, obsinfo%obs_nz
            obsinfo%ph(k, indx) = lev_phs(z_indx)
            z_indx = z_indx + obs_z_step
          end do
        end do
      end if
    end do
    call GPTLstop("read_obs_regular_ph_fill")

    write(time_str,"(i3.3)")ntimes+1 !read gassian perturb
    if (randn_filepath == 'random') then
      ! 用确定性随机数：极地行只含本进程经度范围内的点，yo_tmp_3d 按 col=1,2,... 打包
      call GPTLstart("read_obs_regular_disyo_random")
      do n = 1, obsinfo%obs_nvar
        do k = 1, obsinfo%obs_nz
          indx = 0
          do j = 1, obs_lat_num
            if (pole_lon_num > 0 .and. (obs_lat_indices(j) == 1 .or. obs_lat_indices(j) == num_lat)) then
              col = 0
              do i = 1, pole_lon_num
                if (1 + (i - 1)*pole_lon_step >= lonidw_start .and. 1 + (i - 1)*pole_lon_step <= lonidw_end) then
                  col = col + 1
                  indx = indx + 1
                  if (allocated(obs_lat_indices)) then
                    global_lat_idx = obs_lat_indices(j)
                  else
                    global_lat_idx = obs_vertex_id(3) + (j - 1) * obs_hrz_interval_lat
                  end if
                  global_lon_idx = 1 + (i - 1) * pole_lon_step
                  stream_id = int(n - 1, 8) * obsinfo%obs_nz * num_lat * num_lon + int(k - 1, 8) * num_lat * num_lon &
                    + int(global_lat_idx - 1, 8) * num_lon + int(global_lon_idx, 8)
                  obsinfo%dis_yo(n, k, indx) = yo_tmp_3d(n,k,j,col) + real(randn_deterministic(seed_value, stream_id), 4) / sqrt(obsinfo%obs_rinv(n,k,indx))
                end if
              end do
            else
              do i = 1, obs_lon_num
                indx = indx + 1
                if (allocated(obs_lat_indices)) then
                  global_lat_idx = obs_lat_indices(j)
                else
                  global_lat_idx = obs_vertex_id(3) + (j - 1) * obs_hrz_interval_lat
                end if
                global_lon_idx = obs_vertex_id(1) + (i - 1) * obs_hrz_interval_lon
                stream_id = int(n - 1, 8) * obsinfo%obs_nz * num_lat * num_lon + int(k - 1, 8) * num_lat * num_lon &
                  + int(global_lat_idx - 1, 8) * num_lon + int(global_lon_idx, 8)
                obsinfo%dis_yo(n, k, indx) = yo_tmp_3d(n,k,j,i) + real(randn_deterministic(seed_value, stream_id), 4) / sqrt(obsinfo%obs_rinv(n,k,indx))
              end do
            end if
          end do
        end do
      end do
      call GPTLstop("read_obs_regular_disyo_random")
    else
      call GPTLstart("read_obs_regular_disyo_file")
      open(1, file=trim(randn_filepath) // '/3d_'//trim(time_str) //'.txt')
      read(1, 130)(((randn_3d(var,k,i),var=1,obsinfo%obs_nvar),k=1,obsinfo%obs_nz),i=1,obsinfo%obs_num)
      close(1)
      do n = 1, obsinfo%obs_nvar
        do k = 1, obsinfo%obs_nz
          indx = 0
          do j = 1, obs_lat_num
            if (pole_lon_num > 0 .and. (obs_lat_indices(j) == 1 .or. obs_lat_indices(j) == num_lat)) then
              col = 0
              do i = 1, pole_lon_num
                if (1 + (i - 1)*pole_lon_step >= lonidw_start .and. 1 + (i - 1)*pole_lon_step <= lonidw_end) then
                  col = col + 1
                  indx = indx + 1
                  obsinfo%dis_yo(n, k, indx) = yo_tmp_3d(n,k,j,col) + randn_3d(n,k,indx)/sqrt(obsinfo%obs_rinv(n,k,indx))
                end if
              end do
            else
              do i = 1, obs_lon_num
                indx = indx + 1
                obsinfo%dis_yo(n, k, indx) = yo_tmp_3d(n,k,j,i) + randn_3d(n,k,indx)/sqrt(obsinfo%obs_rinv(n,k,indx))
              end do
            end if
          end do
        end do
      end do
      call GPTLstop("read_obs_regular_disyo_file")
    endif

130     format(20f16.8)
    deallocate(randn_1d, randn_3d)
    call GPTLstop("read_obs_regular_total")
!print *, "lat, lon, rinv, ph, yo ", obsinfo%lat, obsinfo%lon, obsinfo%obs_rinv, obsinfo%ph, obsinfo%dis_yo
  end subroutine read_obs_regular

  subroutine obs_final(obsinfo)
    type(obs_list), intent(inout)   :: obsinfo

    if (allocated(obsinfo%obs_varname)) deallocate(obsinfo%obs_varname)
    if (allocated(obsinfo%obs_npos)) deallocate(obsinfo%obs_npos)
    if (allocated(obsinfo%lat)) deallocate(obsinfo%lat)
    if (allocated(obsinfo%lon)) deallocate(obsinfo%lon)
    if (allocated(obsinfo%ph)) deallocate(obsinfo%ph)
    if (allocated(obsinfo%dis_yo)) deallocate(obsinfo%dis_yo)
    if (allocated(obsinfo%pro_yb)) deallocate(obsinfo%pro_yb)
    if (allocated(obsinfo%obs_rinv)) deallocate(obsinfo%obs_rinv)

  end subroutine obs_final

  ! 释放 obs_init 中分配的模块级数组，避免内存泄漏；应在 letkf_final 中调用
  subroutine obs_deinit()
    if (allocated(obs_type_list)) deallocate(obs_type_list)
    if (allocated(ov_start)) deallocate(ov_start)
    if (allocated(obs_lat_indices)) deallocate(obs_lat_indices)
  end subroutine obs_deinit
end module read_obs_mod

