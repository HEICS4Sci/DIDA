! LETKF core 工作区：在 letkf_init 中一次性分配，letkf_core 内不再 allocate
! 观测维与 letkf_run 共用 letkf_max_obs.inc 中的 MAX_OBS
module letkf_workspace_mod
#include "../../../prec_config.inc"
#include "letkf_max_obs.inc"
  use mpi
  use flogger, only: log_notice_root
  use iso_c_binding, only: c_int
#ifdef DIDA_KP
  use my_mempool_mod, only: my_mempool_info_c_t, my_mempool_create_from_env, my_mempool_query_c, &
    my_mempool_destroy_c, my_mempool_is_active, my_mempool_alloc_real64_1d, my_mempool_alloc_real32_1d, &
    my_mempool_alloc_real64_2d, my_mempool_alloc_real32_2d, my_mempool_alloc_int32_1d, &
    MY_MEMPOOL_DDR, MY_MEMPOOL_HBM, MY_MEMPOOL_PAGE_4K, MY_MEMPOOL_PAGE_2M
  use iso_c_binding, only: c_int64_t, c_size_t, c_double, c_float, c_char, c_ptr, c_loc, c_null_ptr, c_associated
#endif
  implicit none
  private

  public :: letkf_core_workspace_init
  public :: letkf_workspace_syevd_bench_tmp
  public :: LETKF_EVD_BACKEND_SYEVD, LETKF_EVD_BACKEND_PBJ, LETKF_EVD_BACKEND_CHEVD
  public :: letkf_evd_backend, letkf_evd_backend_name
  public :: letkf_ws_hxens, letkf_ws_work1, letkf_ws_work2, letkf_ws_eivec, letkf_ws_pa
  public :: letkf_ws_rrloc, letkf_ws_eival
  public :: letkf_ws_work, letkf_ws_iwork
  integer, parameter :: LETKF_EVD_BACKEND_SYEVD = 0
  integer, parameter :: LETKF_EVD_BACKEND_PBJ = 1
  integer, parameter :: LETKF_EVD_BACKEND_CHEVD = 2
  logical, save :: letkf_workspace_inited = .false.
  integer, save :: letkf_evd_backend = LETKF_EVD_BACKEND_SYEVD
  integer, save :: letkf_bench_comm = MPI_COMM_WORLD

  ! ── 公共工作区（所有平台） ──
  yb_type, allocatable, dimension(:, :) :: letkf_ws_hxens
  yb_type, allocatable, dimension(:, :) :: letkf_ws_work2
  yb_type, allocatable, dimension(:, :) :: letkf_ws_eivec
  yb_type, allocatable, dimension(:, :) :: letkf_ws_pa
  yb_type, allocatable, dimension(:) :: letkf_ws_rrloc

  ! ── EVD 工作区（KP 用 pointer 支持 HBM 池，其余用 allocatable） ──
#ifdef DIDA_KP
  logical, save :: letkf_kp_evd_from_pool = .false.
  yb_type, pointer :: letkf_ws_work1(:, :)
  yb_type, pointer :: letkf_ws_eival(:)
  yb_type, pointer :: letkf_ws_work(:)
  integer(4), pointer :: letkf_ws_iwork(:)
  type(c_ptr), save :: letkf_pool_hbm_4k = c_null_ptr
  type(c_ptr), save :: letkf_pool_hbm_2m = c_null_ptr
  type(c_ptr), save :: letkf_pool_ddr_4k = c_null_ptr
  type(c_ptr), save :: letkf_pool_ddr_2m = c_null_ptr
#else
  yb_type, allocatable, dimension(:, :) :: letkf_ws_work1
  yb_type, allocatable, dimension(:) :: letkf_ws_eival
  yb_type, allocatable, dimension(:) :: letkf_ws_work
  integer, allocatable, dimension(:) :: letkf_ws_iwork
#endif

contains

  subroutine letkf_core_workspace_init(nanals, comm_in, evd_backend_in)
    integer, intent(in) :: nanals
    integer, intent(in) :: comm_in
    integer, intent(in) :: evd_backend_in
    integer :: lwork, liwork, raw_lwork, raw_liwork
    integer :: ierr
    character(len=512) :: msg

    ! ── 平台专用局部变量 ──
#if defined(DIDA_SW)
    external :: get_dsytrd_2stage_lwork
#elif defined(DIDA_KP)
    external :: dsyevd, ssyevd
    interface
      function pbj_query_compute_lwork(n, bs) bind(C, name='pbj_query_compute_lwork')
        import c_int
        integer(c_int), value :: n, bs
        integer(c_int) :: pbj_query_compute_lwork
      end function pbj_query_compute_lwork
      function pbj_query_compute_liwork(n, bs) bind(C, name='pbj_query_compute_liwork')
        import c_int
        integer(c_int), value :: n, bs
        integer(c_int) :: pbj_query_compute_liwork
      end function pbj_query_compute_liwork
#if (yb_size == 8)
      subroutine chevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info) bind(C, name='chevd')
        import c_char, c_int, c_double
        character(kind=c_char), intent(in) :: jobz
        character(kind=c_char), intent(in) :: uplo
        integer(c_int), intent(in) :: n
        real(c_double), intent(inout) :: a(*)
        integer(c_int), intent(in) :: lda
        real(c_double), intent(inout) :: w(*)
        real(c_double), intent(inout) :: work(*)
        integer(c_int), intent(in) :: lwork
        integer(c_int), intent(inout) :: iwork(*)
        integer(c_int), intent(in) :: liwork
        integer(c_int), intent(out) :: info
      end subroutine chevd
#else
      subroutine chevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info) bind(C, name='chevd')
        import c_char, c_int, c_float
        character(kind=c_char), intent(in) :: jobz
        character(kind=c_char), intent(in) :: uplo
        integer(c_int), intent(in) :: n
        real(c_float), intent(inout) :: a(*)
        integer(c_int), intent(in) :: lda
        real(c_float), intent(inout) :: w(*)
        real(c_float), intent(inout) :: work(*)
        integer(c_int), intent(in) :: lwork
        integer(c_int), intent(inout) :: iwork(*)
        integer(c_int), intent(in) :: liwork
        integer(c_int), intent(out) :: info
      end subroutine chevd
#endif
    end interface
    integer :: ierrq
    integer(c_int) :: pbj_bs_c, chevd_info_c, chevd_n_c, chevd_lda_c, chevd_lwork_c, chevd_liwork_c
    character(kind=c_char, len=1) :: chevd_jobz_c, chevd_uplo_c
#if (yb_size == 8)
    real(8), allocatable :: tmpA_q(:, :)
    real(8), allocatable :: dume_q(:)
    real(8) :: qwk(1)
#else
    real(4), allocatable :: tmpA_q(:, :)
    real(4), allocatable :: dume_q(:)
    real(4) :: qwk(1)
#endif
    integer(4) :: iwkopt(1)
    integer :: ier_alloc, ierr_pool
    logical :: enabled_pool
    character(len=32) :: use_hbm
    integer :: env_len, env_stat
    type(c_ptr) :: hbm_target, ddr_primary, ddr_secondary
#else /* DIDA_X86 */
    external :: dsyevd, ssyevd
    integer :: ierrq
#if (yb_size == 8)
    real(8), allocatable :: tmpA_q(:, :)
    real(8), allocatable :: dume_q(:)
    real(8) :: qwk(1)
#else
    real(4), allocatable :: tmpA_q(:, :)
    real(4), allocatable :: dume_q(:)
    real(4) :: qwk(1)
#endif
    integer(4) :: iwkopt(1)
#endif

    if (nanals <= 0) then
      call log_notice_root('[letkf_workspace] FATAL: nanals <= 0')
      call MPI_ABORT(MPI_COMM_WORLD, 1, lwork)
    end if
    if (letkf_workspace_inited) then
      call log_notice_root('[letkf_workspace] FATAL: letkf_core_workspace_init called more than once')
      call MPI_ABORT(MPI_COMM_WORLD, 1, lwork)
    end if

    letkf_bench_comm = comm_in
    letkf_evd_backend = evd_backend_in

    ! ================================================================
    ! 1. 查询 syevd workspace 大小
    ! ================================================================
#ifdef DIDA_SW
    if ((nanals .EQ. 32) .OR. (nanals .EQ. 48) .OR. (nanals .EQ. 64) .OR. (nanals .EQ. 96) .OR. &
        (nanals .EQ. 128) .OR. (nanals .EQ. 192) .OR. (nanals .EQ. 256) .OR. (nanals .EQ. 384) .OR. &
        (nanals .EQ. 512)) then
      raw_liwork = 5*nanals + 3
      raw_lwork = 2*nanals*nanals + 6*nanals + 1
    else
      raw_liwork = 80*nanals
      call get_dsytrd_2stage_lwork('V', nanals, raw_lwork)
    end if
#elif defined(DIDA_KP)
    if (evd_backend_in == LETKF_EVD_BACKEND_PBJ) then
      pbj_bs_c = get_env_int_c('PBJ_BS', 256_c_int)
      raw_lwork = int(pbj_query_compute_lwork(int(nanals, c_int), pbj_bs_c))
      raw_liwork = int(pbj_query_compute_liwork(int(nanals, c_int), pbj_bs_c))
      write (msg, '(A,I0)') '[letkf_workspace] PBJ workspace query uses PBJ_BS=', int(pbj_bs_c)
      call log_notice_root(trim(msg))
    else if (evd_backend_in == LETKF_EVD_BACKEND_CHEVD) then
#if (yb_size == 8)
      allocate(tmpA_q(nanals, nanals), dume_q(nanals))
      tmpA_q = 0.d0
      chevd_n_c = int(nanals, c_int)
      chevd_lda_c = int(nanals, c_int)
      chevd_lwork_c = -1_c_int
      chevd_liwork_c = -1_c_int
      chevd_jobz_c = 'N'
      chevd_uplo_c = 'L'
      call chevd(chevd_jobz_c, chevd_uplo_c, chevd_n_c, tmpA_q, chevd_lda_c, dume_q, qwk(1), chevd_lwork_c, iwkopt(1), chevd_liwork_c, chevd_info_c)
      raw_lwork = int(qwk(1)); raw_liwork = iwkopt(1)
      deallocate(tmpA_q, dume_q)
#else
      allocate(tmpA_q(nanals, nanals), dume_q(nanals))
      tmpA_q = 0.e0
      chevd_n_c = int(nanals, c_int)
      chevd_lda_c = int(nanals, c_int)
      chevd_lwork_c = -1_c_int
      chevd_liwork_c = -1_c_int
      chevd_jobz_c = 'N'
      chevd_uplo_c = 'L'
      call chevd(chevd_jobz_c, chevd_uplo_c, chevd_n_c, tmpA_q, chevd_lda_c, dume_q, qwk(1), chevd_lwork_c, iwkopt(1), chevd_liwork_c, chevd_info_c)
      raw_lwork = int(qwk(1)); raw_liwork = iwkopt(1)
      deallocate(tmpA_q, dume_q)
#endif
    else
#if (yb_size == 8)
      allocate(tmpA_q(nanals, nanals), dume_q(nanals))
      tmpA_q = 0.d0
      raw_lwork = -1; raw_liwork = -1
      ! LWORK=-1 查询：第 7、9 参传 WORK(1)、IWORK(1)，避免与 MKL 对 dummy 整段数组的解释不一致
      call dsyevd('V', 'L', nanals, tmpA_q, nanals, dume_q, qwk(1), raw_lwork, iwkopt(1), raw_liwork, ierrq)
      raw_lwork = int(qwk(1)); raw_liwork = iwkopt(1)
      deallocate(tmpA_q, dume_q)
#else
      allocate(tmpA_q(nanals, nanals), dume_q(nanals))
      tmpA_q = 0.e0
      raw_lwork = -1; raw_liwork = -1
      call ssyevd('V', 'L', nanals, tmpA_q, nanals, dume_q, qwk(1), raw_lwork, iwkopt(1), raw_liwork, ierrq)
      raw_lwork = int(qwk(1)); raw_liwork = iwkopt(1)
      deallocate(tmpA_q, dume_q)
#endif
    end if
#else /* DIDA_X86 */
#if (yb_size == 8)
    allocate(tmpA_q(nanals, nanals), dume_q(nanals))
    tmpA_q = 0.d0
    raw_lwork = -1; raw_liwork = -1
    call dsyevd('V', 'L', nanals, tmpA_q, nanals, dume_q, qwk(1), raw_lwork, iwkopt(1), raw_liwork, ierrq)
    raw_lwork = int(qwk(1)); raw_liwork = iwkopt(1)
    deallocate(tmpA_q, dume_q)
#else
    allocate(tmpA_q(nanals, nanals), dume_q(nanals))
    tmpA_q = 0.e0
    raw_lwork = -1; raw_liwork = -1
    call ssyevd('V', 'L', nanals, tmpA_q, nanals, dume_q, qwk(1), raw_lwork, iwkopt(1), raw_liwork, ierrq)
    raw_lwork = int(qwk(1)); raw_liwork = iwkopt(1)
    deallocate(tmpA_q, dume_q)
#endif
#endif
    lwork = raw_lwork + 4096
    liwork = raw_liwork + 4096
    write (msg, '(A,A,A,I0,A,I0,A,I0,A,I0)') '[letkf_workspace] backend=', trim(letkf_evd_backend_name(letkf_evd_backend)), &
      ' raw_lwork=', raw_lwork, ' raw_liwork=', raw_liwork, ' lwork=', lwork, ' liwork=', liwork
    call log_notice_root(trim(msg))

    ! ================================================================
    ! 2. 分配公共工作区（所有平台）
    ! ================================================================
    allocate(letkf_ws_hxens(nanals, MAX_OBS))
    allocate(letkf_ws_work2(nanals, MAX_OBS))
    allocate(letkf_ws_eivec(nanals, nanals), letkf_ws_pa(nanals, nanals))
    allocate(letkf_ws_rrloc(MAX_OBS))

    ! ================================================================
    ! 3. 分配 EVD 缓冲区（KP 含 HBM 池初始化）
    ! ================================================================
#ifdef DIDA_KP
    call my_mempool_create_from_env('DIDA_HBMPOOL_4K', MY_MEMPOOL_HBM, MY_MEMPOOL_PAGE_4K, &
                                    letkf_pool_hbm_4k, enabled_pool, ierr_pool)
    if (enabled_pool .and. ierr_pool /= 0) call log_notice_root('[my_mempool] create DIDA_HBMPOOL_4K failed')
    call my_mempool_create_from_env('DIDA_HBMPOOL_2M', MY_MEMPOOL_HBM, MY_MEMPOOL_PAGE_2M, &
                                    letkf_pool_hbm_2m, enabled_pool, ierr_pool)
    if (enabled_pool .and. ierr_pool /= 0) call log_notice_root('[my_mempool] create DIDA_HBMPOOL_2M failed')
    call my_mempool_create_from_env('DIDA_DDRPOOL_4K', MY_MEMPOOL_DDR, MY_MEMPOOL_PAGE_4K, &
                                    letkf_pool_ddr_4k, enabled_pool, ierr_pool)
    if (enabled_pool .and. ierr_pool /= 0) call log_notice_root('[my_mempool] create DIDA_DDRPOOL_4K failed')
    call my_mempool_create_from_env('DIDA_DDRPOOL_2M', MY_MEMPOOL_DDR, MY_MEMPOOL_PAGE_2M, &
                                    letkf_pool_ddr_2m, enabled_pool, ierr_pool)
    if (enabled_pool .and. ierr_pool /= 0) call log_notice_root('[my_mempool] create DIDA_DDRPOOL_2M failed')

    call log_pool_status('HBM_4K(init)', letkf_pool_hbm_4k)
    call log_pool_status('HBM_2M(init)', letkf_pool_hbm_2m)
    call log_pool_status('DDR_4K(init)', letkf_pool_ddr_4k)
    call log_pool_status('DDR_2M(init)', letkf_pool_ddr_2m)

    use_hbm = '4k'
    call get_environment_variable('DIDA_EVD_USE_HBM', use_hbm, length=env_len, status=env_stat)
    if (env_stat == 0 .and. env_len > 0) then
      use_hbm = adjustl(use_hbm(1:env_len))
    else
      use_hbm = '4k'
    end if
    if (use_hbm(1:2) == '2m' .or. use_hbm(1:2) == '2M') then
      hbm_target = letkf_pool_hbm_2m
      ddr_primary = letkf_pool_ddr_2m
      ddr_secondary = letkf_pool_ddr_4k
      call log_notice_root('[letkf_workspace] DIDA_EVD_USE_HBM=2m')
    else
      hbm_target = letkf_pool_hbm_4k
      ddr_primary = letkf_pool_ddr_4k
      ddr_secondary = letkf_pool_ddr_2m
      call log_notice_root('[letkf_workspace] DIDA_EVD_USE_HBM=4k(default)')
    end if

    nullify(letkf_ws_work1, letkf_ws_eival, letkf_ws_work, letkf_ws_iwork)
    ier_alloc = 0
    if (c_associated(hbm_target) .and. my_mempool_is_active(hbm_target) /= 0_c_int) then
#if (yb_size == 8)
      call my_mempool_alloc_real64_2d(hbm_target, nanals, nanals, letkf_ws_work1, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_real64_1d(hbm_target, int(nanals, c_size_t), letkf_ws_eival, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_real64_1d(hbm_target, int(lwork, c_size_t), letkf_ws_work, ier_alloc)
#else
      call my_mempool_alloc_real32_2d(hbm_target, nanals, nanals, letkf_ws_work1, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_real32_1d(hbm_target, int(nanals, c_size_t), letkf_ws_eival, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_real32_1d(hbm_target, int(lwork, c_size_t), letkf_ws_work, ier_alloc)
#endif
      if (ier_alloc == 0) call my_mempool_alloc_int32_1d(hbm_target, liwork, letkf_ws_iwork, ier_alloc)
      if (ier_alloc == 0) call log_notice_root('[letkf_workspace] EVD buffers allocated from selected HBM pool')
    end if

    if (ier_alloc /= 0) then
      nullify(letkf_ws_work1, letkf_ws_eival, letkf_ws_work, letkf_ws_iwork)
      ier_alloc = 0
      if (c_associated(ddr_primary) .and. my_mempool_is_active(ddr_primary) /= 0_c_int) then
#if (yb_size == 8)
        call my_mempool_alloc_real64_2d(ddr_primary, nanals, nanals, letkf_ws_work1, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real64_1d(ddr_primary, int(nanals, c_size_t), letkf_ws_eival, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real64_1d(ddr_primary, int(lwork, c_size_t), letkf_ws_work, ier_alloc)
#else
        call my_mempool_alloc_real32_2d(ddr_primary, nanals, nanals, letkf_ws_work1, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_primary, int(nanals, c_size_t), letkf_ws_eival, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_primary, int(lwork, c_size_t), letkf_ws_work, ier_alloc)
#endif
        if (ier_alloc == 0) call my_mempool_alloc_int32_1d(ddr_primary, liwork, letkf_ws_iwork, ier_alloc)
        if (ier_alloc == 0) call log_notice_root('[letkf_workspace] HBM unavailable, fallback to primary DDR pool')
      end if
    end if

    if (ier_alloc /= 0) then
      nullify(letkf_ws_work1, letkf_ws_eival, letkf_ws_work, letkf_ws_iwork)
      ier_alloc = 0
      if (c_associated(ddr_secondary) .and. my_mempool_is_active(ddr_secondary) /= 0_c_int) then
#if (yb_size == 8)
        call my_mempool_alloc_real64_2d(ddr_secondary, nanals, nanals, letkf_ws_work1, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real64_1d(ddr_secondary, int(nanals, c_size_t), letkf_ws_eival, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real64_1d(ddr_secondary, int(lwork, c_size_t), letkf_ws_work, ier_alloc)
#else
        call my_mempool_alloc_real32_2d(ddr_secondary, nanals, nanals, letkf_ws_work1, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_secondary, int(nanals, c_size_t), letkf_ws_eival, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_secondary, int(lwork, c_size_t), letkf_ws_work, ier_alloc)
#endif
        if (ier_alloc == 0) call my_mempool_alloc_int32_1d(ddr_secondary, liwork, letkf_ws_iwork, ier_alloc)
        if (ier_alloc == 0) call log_notice_root('[letkf_workspace] Primary DDR unavailable, fallback to secondary DDR pool')
      end if
    end if

    if (ier_alloc == 0) then
      letkf_kp_evd_from_pool = .true.
    else
      nullify(letkf_ws_work1, letkf_ws_eival, letkf_ws_work, letkf_ws_iwork)
      allocate(letkf_ws_work1(nanals, nanals), letkf_ws_eival(nanals))
      allocate(letkf_ws_work(lwork))
      allocate(letkf_ws_iwork(liwork))
      letkf_kp_evd_from_pool = .false.
      call log_notice_root('[letkf_workspace] all mempool paths failed, fallback to allocate(DDR)')
    end if

    call log_pool_status('HBM_4K(post_alloc)', letkf_pool_hbm_4k)
    call log_pool_status('HBM_2M(post_alloc)', letkf_pool_hbm_2m)
    call log_pool_status('DDR_4K(post_alloc)', letkf_pool_ddr_4k)
    call log_pool_status('DDR_2M(post_alloc)', letkf_pool_ddr_2m)
#else /* DIDA_SW / DIDA_X86 */
    allocate(letkf_ws_work1(nanals, nanals), letkf_ws_eival(nanals))
    allocate(letkf_ws_work(lwork))
    allocate(letkf_ws_iwork(liwork))
#endif

    letkf_workspace_inited = .true.

    ! call letkf_workspace_syevd_bench_tmp(letkf_bench_comm)
    ! call MPI_Barrier(letkf_bench_comm, ierr)
    ! call MPI_Abort(letkf_bench_comm, -1, ierr)
  end subroutine letkf_core_workspace_init

  function letkf_evd_backend_name(backend) result(name)
    integer, intent(in) :: backend
    character(len=16) :: name

    select case (backend)
    case (LETKF_EVD_BACKEND_PBJ)
      name = 'pbj'
    case (LETKF_EVD_BACKEND_CHEVD)
      name = 'chevd'
    case default
      name = 'syevd'
    end select
  end function letkf_evd_backend_name

  function get_env_int_c(name, default_value) result(value)
    character(*), intent(in) :: name
    integer(c_int), intent(in) :: default_value
    integer(c_int) :: value
    character(len=64) :: env_buf
    integer :: env_len, env_stat, ios, tmp

    value = default_value
    env_buf = ''
    call get_environment_variable(name, env_buf, length=env_len, status=env_stat)
    if (env_stat /= 0 .or. env_len <= 0) return

    read (env_buf(1:env_len), *, iostat=ios) tmp
    if (ios == 0) value = int(tmp, c_int)
  end function get_env_int_c

#ifdef DIDA_KP
  subroutine log_pool_status(tag, pool_handle)
    character(*), intent(in) :: tag
    type(c_ptr), value, intent(in) :: pool_handle
    type(my_mempool_info_c_t) :: st
    integer(c_int) :: qrc, active
    character(len=512) :: msg
    active = 0_c_int
    if (c_associated(pool_handle)) active = my_mempool_is_active(pool_handle)
    if (.not. c_associated(pool_handle) .or. active == 0_c_int) then
      write (msg, '(A,A,A)') '[my_mempool][', trim(tag), '] active=0 (not initialized)'
      call log_notice_root(trim(msg))
      return
    end if
    qrc = my_mempool_query_c(pool_handle, st)
    if (qrc /= 0_c_int) then
      write (msg, '(A,A,A,I0)') '[my_mempool][', trim(tag), '] query_failed rc=', int(qrc)
      call log_notice_root(trim(msg))
      return
    end if
    write (msg, '(A,A,A,I0,A,I0,A,F0.3,A,F0.3,A,F0.3,A,I0,A,I0)') &
      '[my_mempool][', trim(tag), '] active=1 type=', int(st%mem_type), ' page=', int(st%page_type), &
      ' cap_GiB=', real(st%total_bytes, 8)/(1024.d0**3), ' used_GiB=', real(st%used_bytes, 8)/(1024.d0**3), &
      ' peak_GiB=', real(st%peak_used_bytes, 8)/(1024.d0**3), ' active_alloc=', int(st%active_alloc_count), &
      ' total_alloc=', int(st%total_alloc_count)
    call log_notice_root(trim(msg))
  end subroutine log_pool_status
#endif

  ! 临时基准：mempool 分配 + C 矩阵生成 + Fortran syevd + C 正确性检查
  subroutine letkf_workspace_syevd_bench_tmp(comm_bench)
    integer, intent(in) :: comm_bench
    integer, parameter :: n_bench = 10240
    integer, parameter :: n_warmup = 3
    integer, parameter :: n_round = 3
    character(len=1024) :: msg
#ifdef DIDA_KP
    interface
      subroutine letkf_evd_bench_rs_matrix_s(n, lda, a) bind(C, name='letkf_evd_bench_rs_matrix_s')
        import c_int, c_ptr
        integer(c_int), value :: n, lda
        type(c_ptr), value :: a
      end subroutine letkf_evd_bench_rs_matrix_s

      function letkf_evd_bench_check_eigenvectors_s(n, q, ldq, ortho_metric) &
          bind(C, name='letkf_evd_bench_check_eigenvectors_s')
        import c_int, c_ptr, c_float
        integer(c_int), value :: n, ldq
        type(c_ptr), value :: q
        real(c_float), intent(out) :: ortho_metric
        integer(c_int) :: letkf_evd_bench_check_eigenvectors_s
      end function letkf_evd_bench_check_eigenvectors_s

      function letkf_evd_bench_check_eigendecomp_s(n, a_ref, lda, q, ldq, eval, decomp_metric) &
          bind(C, name='letkf_evd_bench_check_eigendecomp_s')
        import c_int, c_ptr, c_float
        integer(c_int), value :: n, lda, ldq
        type(c_ptr), value :: a_ref, q, eval
        real(c_float), intent(out) :: decomp_metric
        integer(c_int) :: letkf_evd_bench_check_eigendecomp_s
      end function letkf_evd_bench_check_eigendecomp_s
    end interface

    external :: ssyevd, slacpy
    integer :: lwork, liwork, ierrq, ier_alloc, env_len, env_stat, info, i
    integer(4) :: iwkopt(1)
    real(4), allocatable :: tmpA_q(:, :), dume_q(:)
    real(4) :: qwk(1)
    real(8) :: t0, t1, local_avg, syevd_elapsed_sum
    integer(c_int) :: rc_local, info_local, check_local, rc_ortho, rc_decomp
    real(c_float) :: ortho_metric, decomp_metric
    character(len=32) :: use_hbm
    type(c_ptr) :: hbm_target, ddr_primary, ddr_secondary
    logical :: from_pool, a_cpy_from_pool
    real(4), pointer :: a(:, :), a_cpy(:, :), eval(:), work(:)
    integer(4), pointer :: iwork(:)

#if (yb_size != 4)
    call log_notice_root('[letkf_workspace][tmp] syevd bench supports yb_size=4 only')
    return
#endif

    write (msg, '(A,I0,A,I0,A,I0)') '[letkf_workspace][tmp] bench start: n=', n_bench, &
      ' warmup=', n_warmup, ' rounds=', n_round
    call log_notice_root(trim(msg))

    allocate(tmpA_q(n_bench, n_bench), dume_q(n_bench))
    tmpA_q = 0.e0
    lwork = -1
    liwork = -1
    call ssyevd('V', 'L', n_bench, tmpA_q, n_bench, dume_q, qwk(1), lwork, iwkopt(1), liwork, ierrq)
    lwork = int(qwk(1))
    liwork = iwkopt(1)
    deallocate(tmpA_q, dume_q)
    write (msg, '(A,I0,A,I0)') '[letkf_workspace][tmp] workspace query: lwork=', lwork, ' liwork=', liwork
    call log_notice_root(trim(msg))

    nullify(a, a_cpy, eval, work, iwork)
    from_pool = .false.
    a_cpy_from_pool = .false.
    use_hbm = '4k'
    call get_environment_variable('DIDA_EVD_USE_HBM', use_hbm, length=env_len, status=env_stat)
    if (env_stat == 0 .and. env_len > 0) then
      use_hbm = adjustl(use_hbm(1:env_len))
    else
      use_hbm = '4k'
    end if
    if (use_hbm(1:2) == '2m' .or. use_hbm(1:2) == '2M') then
      hbm_target = letkf_pool_hbm_2m
      ddr_primary = letkf_pool_ddr_2m
      ddr_secondary = letkf_pool_ddr_4k
    else
      hbm_target = letkf_pool_hbm_4k
      ddr_primary = letkf_pool_ddr_4k
      ddr_secondary = letkf_pool_ddr_2m
    end if

    ier_alloc = 1
    if (c_associated(hbm_target) .and. my_mempool_is_active(hbm_target) /= 0_c_int) then
      ier_alloc = 0
      call my_mempool_alloc_real32_2d(hbm_target, n_bench, n_bench, a, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_real32_1d(hbm_target, int(n_bench, c_size_t), eval, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_real32_1d(hbm_target, int(lwork, c_size_t), work, ier_alloc)
      if (ier_alloc == 0) call my_mempool_alloc_int32_1d(hbm_target, liwork, iwork, ier_alloc)
      if (ier_alloc == 0) from_pool = .true.
    end if

    if (.not. from_pool) then
      nullify(a, a_cpy, eval, work, iwork)
      if (c_associated(ddr_primary) .and. my_mempool_is_active(ddr_primary) /= 0_c_int) then
        ier_alloc = 0
        call my_mempool_alloc_real32_2d(ddr_primary, n_bench, n_bench, a, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_primary, int(n_bench, c_size_t), eval, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_primary, int(lwork, c_size_t), work, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_int32_1d(ddr_primary, liwork, iwork, ier_alloc)
        if (ier_alloc == 0) from_pool = .true.
      end if
    end if

    if (.not. from_pool) then
      nullify(a, a_cpy, eval, work, iwork)
      if (c_associated(ddr_secondary) .and. my_mempool_is_active(ddr_secondary) /= 0_c_int) then
        ier_alloc = 0
        call my_mempool_alloc_real32_2d(ddr_secondary, n_bench, n_bench, a, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_secondary, int(n_bench, c_size_t), eval, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_real32_1d(ddr_secondary, int(lwork, c_size_t), work, ier_alloc)
        if (ier_alloc == 0) call my_mempool_alloc_int32_1d(ddr_secondary, liwork, iwork, ier_alloc)
        if (ier_alloc == 0) from_pool = .true.
      end if
    end if

    if (.not. from_pool) then
      if (.not. associated(a)) allocate(a(n_bench, n_bench))
      if (.not. associated(eval)) allocate(eval(n_bench))
      if (.not. associated(work)) allocate(work(lwork))
      if (.not. associated(iwork)) allocate(iwork(liwork))
      call log_notice_root('[letkf_workspace][tmp] mempool unavailable for a/eval/work/iwork, fallback to allocate')
    else
      call log_notice_root('[letkf_workspace][tmp] use my_mempool for a/eval/work/iwork')
    end if

    ier_alloc = 1
    if (c_associated(ddr_primary) .and. my_mempool_is_active(ddr_primary) /= 0_c_int) then
      ier_alloc = 0
      call my_mempool_alloc_real32_2d(ddr_primary, n_bench, n_bench, a_cpy, ier_alloc)
      if (ier_alloc == 0) a_cpy_from_pool = .true.
    end if
    if (.not. a_cpy_from_pool) then
      if (c_associated(ddr_secondary) .and. my_mempool_is_active(ddr_secondary) /= 0_c_int) then
        ier_alloc = 0
        call my_mempool_alloc_real32_2d(ddr_secondary, n_bench, n_bench, a_cpy, ier_alloc)
        if (ier_alloc == 0) a_cpy_from_pool = .true.
      end if
    end if
    if (.not. a_cpy_from_pool) then
      if (.not. associated(a_cpy)) allocate(a_cpy(n_bench, n_bench))
      call log_notice_root('[letkf_workspace][tmp] a_cpy fallback to allocate(DDR)')
    else
      call log_notice_root('[letkf_workspace][tmp] a_cpy allocated from DDR mempool')
    end if

    call log_notice_root('[letkf_workspace][tmp] step: pool status before matrix generation')
    call log_pool_status('HBM_4K(bench_pre_matrix)', letkf_pool_hbm_4k)
    call log_pool_status('HBM_2M(bench_pre_matrix)', letkf_pool_hbm_2m)
    call log_pool_status('DDR_4K(bench_pre_matrix)', letkf_pool_ddr_4k)
    call log_pool_status('DDR_2M(bench_pre_matrix)', letkf_pool_ddr_2m)

    call log_notice_root('[letkf_workspace][tmp] step: generate random symmetric matrix begin')
    call letkf_evd_bench_rs_matrix_s(int(n_bench, c_int), int(n_bench, c_int), c_loc(a(1, 1)))
    call log_notice_root('[letkf_workspace][tmp] step: generate random symmetric matrix done')
    call log_notice_root('[letkf_workspace][tmp] step: copy A -> A_cpy begin')
    call slacpy('A', n_bench, n_bench, a, n_bench, a_cpy, n_bench)
    call log_notice_root('[letkf_workspace][tmp] step: copy A -> A_cpy done')

    write (msg, '(A,I0)') '[letkf_workspace][tmp] step: warmup begin, rounds=', n_warmup
    call log_notice_root(trim(msg))
    do i = 1, n_warmup
      write (msg, '(A,I0,A,I0)') '[letkf_workspace][tmp] warmup iter begin ', i, '/', n_warmup
      call log_notice_root(trim(msg))
      call slacpy('A', n_bench, n_bench, a_cpy, n_bench, a, n_bench)
      call ssyevd('V', 'L', n_bench, a, n_bench, eval, work, lwork, iwork, liwork, info)
      write (msg, '(A,I0,A,I0,A,I0)') '[letkf_workspace][tmp] warmup iter done ', i, '/', n_warmup, ' info=', info
      call log_notice_root(trim(msg))
    end do
    call log_notice_root('[letkf_workspace][tmp] step: warmup done')

    call log_notice_root('[letkf_workspace][tmp] step: MPI_Barrier before timed rounds')
    call MPI_Barrier(comm_bench, ierrq)
    write (msg, '(A,I0)') '[letkf_workspace][tmp] step: timed rounds begin, rounds=', n_round
    call log_notice_root(trim(msg))
    syevd_elapsed_sum = 0.d0
    do i = 1, n_round
      write (msg, '(A,I0,A,I0)') '[letkf_workspace][tmp] timed iter begin ', i, '/', n_round
      call log_notice_root(trim(msg))
      call slacpy('A', n_bench, n_bench, a_cpy, n_bench, a, n_bench)
      t0 = MPI_Wtime()
      call ssyevd('V', 'L', n_bench, a, n_bench, eval, work, lwork, iwork, liwork, info)
      t1 = MPI_Wtime()
      syevd_elapsed_sum = syevd_elapsed_sum + (t1 - t0)
      write (msg, '(A,I0,A,I0,A,I0)') '[letkf_workspace][tmp] timed iter done ', i, '/', n_round, ' info=', info
      call log_notice_root(trim(msg))
    end do
    local_avg = syevd_elapsed_sum/real(n_round, 8)
    write (msg, '(A,F0.6)') '[letkf_workspace][tmp] step: timed rounds done, local_avg(s)=', local_avg
    call log_notice_root(trim(msg))

    call log_notice_root('[letkf_workspace][tmp] step: c-check begin')
    rc_ortho = letkf_evd_bench_check_eigenvectors_s(int(n_bench, c_int), c_loc(a(1, 1)), int(n_bench, c_int), &
                                                    ortho_metric)
    rc_decomp = letkf_evd_bench_check_eigendecomp_s(int(n_bench, c_int), c_loc(a_cpy(1, 1)), int(n_bench, c_int), &
                                                    c_loc(a(1, 1)), int(n_bench, c_int), c_loc(eval(1)), decomp_metric)
    call log_notice_root('[letkf_workspace][tmp] step: c-check done')

    rc_local = 0_c_int
    info_local = int(info, c_int)
    check_local = 0_c_int
    if (rc_ortho /= 0_c_int .or. rc_decomp /= 0_c_int) check_local = 1_c_int

    write (msg, '(A,ES12.4,A,I0,A,ES12.4,A,I0)') '[letkf_workspace][tmp] check: ortho=', real(ortho_metric, 8), &
      ' rc_ortho=', int(rc_ortho), ' decomp=', real(decomp_metric, 8), ' rc_decomp=', int(rc_decomp)
    call log_notice_root(trim(msg))
    call log_notice_root('[letkf_workspace][tmp] step: aggregate bench stats begin')
    call bench_log_stats('fortran_syevd_plus_c_check', comm_bench, n_bench, local_avg, rc_local, info_local, check_local, &
                         real(ortho_metric, 8), real(decomp_metric, 8))
    call log_notice_root('[letkf_workspace][tmp] step: aggregate bench stats done')

    if (.not. from_pool) then
      call log_notice_root('[letkf_workspace][tmp] step: deallocate local main buffers begin')
      if (associated(a)) deallocate(a)
      if (associated(eval)) deallocate(eval)
      if (associated(work)) deallocate(work)
      if (associated(iwork)) deallocate(iwork)
      call log_notice_root('[letkf_workspace][tmp] step: deallocate local main buffers done')
    else
      call log_notice_root('[letkf_workspace][tmp] step: main buffers from pool, skip local deallocate')
    end if

    if (.not. a_cpy_from_pool) then
      call log_notice_root('[letkf_workspace][tmp] step: deallocate local a_cpy begin')
      if (associated(a_cpy)) deallocate(a_cpy)
      call log_notice_root('[letkf_workspace][tmp] step: deallocate local a_cpy done')
    else
      call log_notice_root('[letkf_workspace][tmp] step: a_cpy from DDR pool, skip local deallocate')
    end if
    call log_notice_root('[letkf_workspace][tmp] bench done')
#else
    call log_notice_root('[letkf_workspace][tmp] syevd bench only supports DIDA_KP')
#endif
  contains
    subroutine bench_log_stats(tag, comm_bench, n, local_avg, rc_local, info_local, check_local, ortho_local, decomp_local)
      character(*), intent(in) :: tag
      integer, intent(in) :: comm_bench
      integer, intent(in) :: n
      real(8), intent(in) :: local_avg, ortho_local, decomp_local
      integer(c_int), intent(in) :: rc_local, info_local, check_local
      integer :: ierr_mpi, nproc, local_fail, fail_cnt, rc_abs_max, info_abs_max, rc_in, info_abs_in
      real(8) :: sum_avg, sum_sq, mean_g, var_g, std_g, min_t, max_t, local_sq
      real(8) :: ortho_max, decomp_max, ortho_in, decomp_in, avg_in

      call MPI_Comm_size(comm_bench, nproc, ierr_mpi)
      avg_in = local_avg
      if (rc_local /= 0_c_int) avg_in = 0.d0
      local_sq = avg_in*avg_in
      local_fail = 0
      if (rc_local /= 0_c_int .or. info_local /= 0_c_int .or. check_local /= 0_c_int) local_fail = 1
      ortho_in = ortho_local
      decomp_in = decomp_local
      if (ortho_in < 0.d0) ortho_in = 0.d0
      if (decomp_in < 0.d0) decomp_in = 0.d0

      call MPI_Allreduce(avg_in, sum_avg, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm_bench, ierr_mpi)
      call MPI_Allreduce(local_sq, sum_sq, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm_bench, ierr_mpi)
      call MPI_Allreduce(avg_in, min_t, 1, MPI_DOUBLE_PRECISION, MPI_MIN, comm_bench, ierr_mpi)
      call MPI_Allreduce(avg_in, max_t, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm_bench, ierr_mpi)
      rc_in = abs(int(rc_local))
      info_abs_in = abs(int(info_local))
      call MPI_Allreduce(local_fail, fail_cnt, 1, MPI_INTEGER, MPI_SUM, comm_bench, ierr_mpi)
      call MPI_Allreduce(rc_in, rc_abs_max, 1, MPI_INTEGER, MPI_MAX, comm_bench, ierr_mpi)
      call MPI_Allreduce(info_abs_in, info_abs_max, 1, MPI_INTEGER, MPI_MAX, comm_bench, ierr_mpi)
      call MPI_Allreduce(ortho_in, ortho_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm_bench, ierr_mpi)
      call MPI_Allreduce(decomp_in, decomp_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm_bench, ierr_mpi)

      mean_g = sum_avg/real(nproc, kind=8)
      var_g = sum_sq/real(nproc, kind=8) - mean_g*mean_g
      if (var_g < 0.d0) var_g = 0.d0
      std_g = sqrt(var_g)
      write (msg, '(A,A,A,I0,A,I0,A,F0.6,A,F0.6,A,F0.6,A,F0.6,A,F0.6,A,F0.6,A,I0,A,I0,A,I0,A,F0.3,A,F0.3)') &
        '[syevd_bench][', trim(tag), '] n=', n, ' nproc=', nproc, ' mean=', mean_g, ' std=', std_g, ' min=', &
        min_t, ' max=', max_t, ' spread=', max_t - min_t, ' var=', var_g, ' fail_ranks=', fail_cnt, ' rc_abs_max=', &
        rc_abs_max, &
        ' info_abs_max=', info_abs_max, ' ortho_max=', ortho_max, ' decomp_max=', decomp_max
      call log_notice_root(trim(msg))
    end subroutine bench_log_stats
  end subroutine letkf_workspace_syevd_bench_tmp

end module letkf_workspace_mod
