! LETKF 3.0

#include "../../../prec_config.inc"

#define DEBUG 1
#define DEBUG_PRINT 1
#define DEBUG_BARRIER 0
#define SINGLE_POINT 0

module letkf_mod

  use letkf_workspace_mod, only: LETKF_EVD_BACKEND_SYEVD, LETKF_EVD_BACKEND_PBJ, LETKF_EVD_BACKEND_CHEVD, &
                                 letkf_evd_backend_name
  use read_obs_mod
  use pro_info
  use coupler_config, only: da_skip_obs_num_comm, da_obs_comm_ngroup, da_write_obs, da_write_obs_duplication, obs_root_path
  use da_namelist_mod, only: if_regular
  use flogger
  use check_nan_mod
  use dida_timing_mod
  ! use mpal
  use string
  use mkdir_p_mod, only: mkdir_p

  use mpi
  implicit none

  private

! ens        : ensemble number
! nlat, nlon : block size in a process, nlat(lat), nlon(lon) horizontal
! halo       : size of halo region
! n          : number of prognostic variables with level
  integer :: letkf_rk
  integer :: ens
  integer :: nlat, nlon, nz, halo
  integer :: n

! inflation_factor : inflation coefficient in computation
  real(8) :: inflation_factor

! local_dist : localization distances
  real(8) :: local_dist

! vert_dist : vertical localization distances
  real(8) :: vert_dist

! pid      : process id
! global_b : start index of global grid block, x(latitude) and y(longitude)
! global_n : number of global grid blocks, x(latitude) and y(longitude)
! global_g : number of global grids, x(latitude) and y(longitude)
  integer :: pid
  integer :: global_bx, global_by
  integer :: global_nx, global_ny
  integer :: global_gx, global_gy
  integer :: global_xst, global_yst

! south_n    : south direction processes
! north_n    : north direction processes
  integer :: south_n, north_n

! obs_type_num : number of types of observations
! now in read_obs_mod.F90
! integer :: obs_type_num

  type :: obs_latcircle

    integer :: east_n, west_n

    ! obs_data : array of obs_struct (obs_type_num, -east_n: west_n)
    type(obs_list), allocatable, dimension(:, :) :: obs_data

    ! neighbour_id : communication id (-east_n: west_n)
    integer, allocatable, dimension(:) :: nid

  end type

! obs_lc : observation data in different lat circle (-north_n, south_n)
  type(obs_latcircle), allocatable, dimension(:) :: obs_lc
  type(obs_list) :: obs_ordered

! gc_filter : whether we will use gc filter
  logical :: gc_filter

  logical :: gc_filter_vertical

  logical :: obs_order

! ps_indx : variable position in n
  integer :: ps_indx

! obs_polar : discard obs in polar
  real(8) :: obs_polar

! n_var :: number of da variables
  integer :: n_var
! da_var_list (n_var): da variable name
  character(len=40), dimension(20) :: da_var_list
! da_var_start(n_var): da variable start point in n dimension
! da_var_level(n_var): da variable level
  integer :: da_var_start(20)
  integer :: da_var_lev(20)
  ayb_type :: da_lev_phs(40)

! cube_n : letkf horizonal cube size
  integer :: cube_n
! lon_block/lat_block : horizontal blocking size in grid points
  integer :: lon_block
  integer :: lat_block
! cube_nz : letkf vertical cube size
  integer :: cube_nz
! overlap : overlap of letkf cubes
  integer :: overlap

! number of batches
  integer :: batch_num
  logical :: batch_large_matrix
! for analysis
  real(8) :: nobsl_sum = 0.0
  real(8) :: avg_nobsl = 0.0
  integer(8) :: nobsl_sum_cnt = 0
! precision : computing precision in letkf core
  integer :: precision

! ! obs_info (obs_type_num)
! type(obs_information), allocatable, dimension(:) :: obs_info

! ! observation information
! type :: obs_information

!     ! zonal level of observation nodes
!     integer :: obs_l
!     ! number of observation variables
!     integer :: obs_v
!     ! obs_nz = obs_l * obs_v
!     ! actual size of n dimension in observation
!     integer :: obs_nz

!     ! observation error rinv(obs_v)
!     real(8), allocatable, dimension(:) :: rinv

!     ! obs_vid(obs_v)
!     ! observation variable id in background variables
!     integer, allocatable, dimension(:) :: obs_vid

! end type

! ! obs_struct : structure for observation data
! ! one obs_struct corresponds to one observation data type
! type :: obs_struct

!     ! use obs_id to get obs_info
!     integer :: obs_id

!     ! number of observation nodes
!     integer :: obs_num

!     ! horizonal position lat/lon(obs_num)
!     real(8), allocatable, dimension(:) :: lat, lon

!     ! ph value of a observation point (obs_nz, obs_num)
!     real(8), allocatable, dimension(:, :) :: ph

!     ! projected observation Yb (ens, obs_nz, obs_num)
!     yb_type, allocatable, dimension(:, :, :) :: pro_yb

!     ! yo - ayb (obs_nz, obs_num)
!     ayb_type, allocatable, dimension(:, :) :: dis_yo

! end type

! comm_letkf : communication group
  integer :: comm_letkf

  logical, save :: neighbor_info_recorded = .false.

  ! da_write_obs：仅首次确保 letkf_obs_dump 根目录存在（无 nt_* 子层，各周期共用同一路径树）
  logical, save :: letkf_obs_dump_dirs_created = .false.

  ! 非 skip 路径：comm_obs_data 一次枚举邻居 (i,j)（除 0,0），与 mpi 双层循环顺序一致
  integer, dimension(:), allocatable, save :: obs_comm_li
  integer, dimension(:), allocatable, save :: obs_comm_lj
  integer, save :: n_obs_comm_links = 0

  integer, save :: selected_evd_backend = LETKF_EVD_BACKEND_SYEVD
  logical, save :: letkf_evd_backend_inited = .false.

! redis rc
  ! type(c_ptr) :: letkf_rc

  public letkf_init, letkf_run

contains

#include "letkf_max_obs.inc"

  subroutine letkf_run(ntimes, xb, axb, xa, axa)
    ! ntimes : number of da time
    integer, intent(in) :: ntimes

    ! xb  : background variation
    ! axb : average background

    xb_type, intent(in) :: xb(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
    axb_type, intent(in) :: axb(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)

    ! xb  : analyses variation
    ! axb : average analyses

    xb_type, intent(out) :: xa(ens, n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)
    axb_type, intent(out) :: axa(n, 1 - halo:nlat + halo, 1 - halo:nlon + halo)

    integer :: i, j, k, indx

    integer :: ierr

    ! 栈上声明yb相关数组，在compute函数间复用
    yb_type  :: yb(ens, MAX_OBS)
    ayb_type :: dis(MAX_OBS)
    yb_type  :: rdiaginv(MAX_OBS)
    yb_type  :: rloc(MAX_OBS)
    yb_type  :: rloc_no_vertical(MAX_OBS)
    ayb_type :: obs_lnp(MAX_OBS)
    
    ! Phase 1 临时数组：用于get_obs_in_local的OpenMP并行计算，按 obs_num 按需分配
    real(8), allocatable :: tmp_gc(:)
    integer, allocatable :: tmp_flag(:)
    integer :: n_obs

    call log_notice("BEGIN: letkf_run")
    call GPTLstart("letkf_run")

    call log_notice("BEGIN: gen_obs_struct+comm_obs_data")
    call GPTLstart("gen_obs_struct")
    call gen_obs_struct(ntimes, xb, axb)
    call GPTLstop("gen_obs_struct")

    call GPTLstart("barrier_before_comm_obs_data")
    call MPI_Barrier(comm_letkf, ierr)
    call GPTLstop("barrier_before_comm_obs_data")

    call GPTLstart("comm_obs_data")
    call comm_obs_data(ntimes)
    call GPTLstop("comm_obs_data")
    call log_notice("END: gen_obs_struct+comm_obs_data")

    ! 按 current%obs_num 分配 tmp_gc/tmp_flag，仅在容量不足时重新分配
    n_obs = obs_ordered%obs_num
    if (.not. allocated(tmp_gc) .or. size(tmp_gc) < n_obs) then
       if (allocated(tmp_gc)) deallocate(tmp_gc, tmp_flag)
       allocate(tmp_gc(n_obs), tmp_flag(n_obs))
    end if

    if (restart_ts > 0 .and. ntimes == 0) then
      ! skip first run
    else
      if (overlap == 0) then
        if (vert_dist <= 0d0) then
          call log_notice("BEGIN: letkf_compute_nooverlap")
          call GPTLstart("letkf_compute_nooverlap")
          call letkf_compute_nooverlap(xb, axb, xa, axa, ntimes, &
            yb, dis, rdiaginv, rloc, tmp_gc, tmp_flag)
          call log_notice("END: letkf_compute_nooverlap")
          call GPTLstop("letkf_compute_nooverlap")
        else
          call log_notice("BEGIN: letkf_compute_nooverlap_vertical")
          call GPTLstart("letkf_compute_nooverlap_vertical")
          call letkf_compute_nooverlap_vertical(xb, axb, xa, axa, ntimes, &
            yb, dis, rdiaginv, rloc, rloc_no_vertical, obs_lnp, tmp_gc, tmp_flag)
          call log_notice("END: letkf_compute_nooverlap_vertical")
          call GPTLstop("letkf_compute_nooverlap_vertical")
        end if
      else
        call log_error("currently letkf_compute is not supported")
        ! call letkf_compute(xb, axb, xa, axa)
      end if
    end if

    call log_notice("END: letkf_run")
    call GPTLstop("letkf_run")

  end subroutine

  subroutine letkf_init_evd_backend_once()
    character(len=32) :: env_val
    integer :: env_len, env_stat
    character(len=32) :: v

    if (letkf_evd_backend_inited) return

    selected_evd_backend = LETKF_EVD_BACKEND_SYEVD
#ifdef DIDA_KP
    env_val = ''
    call get_environment_variable('DIDA_EVD_BACKEND', env_val, length=env_len, status=env_stat)
    if (env_stat == 0 .and. env_len > 0) then
      v = adjustl(env_val(1:env_len))
      select case (trim(v))
      case ('syevd', 'SYEVD')
        selected_evd_backend = LETKF_EVD_BACKEND_SYEVD
      case ('pbj', 'PBJ')
        selected_evd_backend = LETKF_EVD_BACKEND_PBJ
      case ('chevd', 'CHEVD')
        selected_evd_backend = LETKF_EVD_BACKEND_CHEVD
      case default
        selected_evd_backend = LETKF_EVD_BACKEND_SYEVD
        call log_notice_root('[letkf] Invalid DIDA_EVD_BACKEND, fallback to syevd')
      end select
    end if
#endif

    call log_notice_root('[letkf] EVD backend: '//trim(letkf_evd_backend_name(selected_evd_backend)))

    letkf_evd_backend_inited = .true.
  end subroutine letkf_init_evd_backend_once
#include "letkf_init.F90"

#include "letkf_obs.F90"

#include "obs_make.F90"

#include "letkf_yb.F90"

#include "letkf_compute.F90"

#include "letkf_final.F90"

#undef MAX_OBS

end module
