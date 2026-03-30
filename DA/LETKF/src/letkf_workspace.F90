! LETKF core 工作区：在 letkf_init 中一次性分配，letkf_core 内不再 allocate
! 观测维与 letkf_run 共用 letkf_max_obs.inc 中的 MAX_OBS
module letkf_workspace_mod
#include "../../../prec_config.inc"
#include "letkf_max_obs.inc"
  use mpi
  use flogger, only: log_notice_root
#ifdef DIDA_KP
  use dida_hbm_pool_mod, only: dida_hbm_pool_init_from_env, dida_hbm_pool_get_stats, &
    dida_hbm_pool_alloc_real64_1d, dida_hbm_pool_alloc_real32_1d, &
    dida_hbm_pool_alloc_real64_2d, dida_hbm_pool_alloc_real32_2d, dida_hbm_pool_alloc_int32_1d, &
    DIDA_HBM_INIT_OK, DIDA_HBM_INIT_SKIP, DIDA_HBM_INIT_ERR, dida_hbm_pool_active, dida_hbm_pool_destroy, &
    dida_hbm_pool_reset
  use iso_c_binding, only: c_int, c_size_t
#endif
  implicit none
  private

  public :: letkf_core_workspace_init
  public :: letkf_workspace_syevd_bench_tmp
  public :: letkf_ws_hxens, letkf_ws_work1, letkf_ws_work2, letkf_ws_eivec, letkf_ws_pa
  public :: letkf_ws_rrloc, letkf_ws_eival
  public :: letkf_ws_work, letkf_ws_iwork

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
#else
  yb_type, allocatable, dimension(:, :) :: letkf_ws_work1
  yb_type, allocatable, dimension(:) :: letkf_ws_eival
  yb_type, allocatable, dimension(:) :: letkf_ws_work
  integer, allocatable, dimension(:) :: letkf_ws_iwork
#endif

contains

  subroutine letkf_core_workspace_init(nanals)
    integer, intent(in) :: nanals
    integer :: lwork, liwork
    character(len=512) :: msg

    ! ── 平台专用局部变量 ──
#if defined(DIDA_SW)
    external :: get_dsytrd_2stage_lwork
#elif defined(DIDA_KP)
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
    integer :: iwkopt(1)
    integer(c_int) :: ihbm_dida
    integer(c_size_t) :: hbm_used, hbm_cap, hbm_peak, hbm_nall
    integer(c_size_t) :: pool_n, pool_lw
    real(8) :: gbc, gbu, gbp
    integer(8) :: na
    integer :: ier_alloc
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
    integer :: iwkopt(1)
#endif

    if (nanals <= 0) then
      call log_notice_root('[letkf_workspace] FATAL: nanals <= 0')
      call MPI_ABORT(MPI_COMM_WORLD, 1, lwork)
    end if

    ! ================================================================
    ! 1. 查询 syevd workspace 大小
    ! ================================================================
#ifdef DIDA_SW
    if ((nanals .EQ. 32) .OR. (nanals .EQ. 48) .OR. (nanals .EQ. 64) .OR. (nanals .EQ. 96) .OR. &
        (nanals .EQ. 128) .OR. (nanals .EQ. 192) .OR. (nanals .EQ. 256) .OR. (nanals .EQ. 384) .OR. &
        (nanals .EQ. 512)) then
      liwork = 5*nanals + 3
      lwork = 2*nanals*nanals + 6*nanals + 1
    else
      liwork = 80*nanals
      call get_dsytrd_2stage_lwork('V', nanals, lwork)
    end if
#else /* DIDA_KP / DIDA_X86 */
#if (yb_size == 8)
    allocate(tmpA_q(nanals, nanals), dume_q(nanals))
    tmpA_q = 0.d0
    lwork = -1; liwork = -1
    call dsyevd('V', 'L', nanals, tmpA_q, nanals, dume_q, qwk, lwork, iwkopt, liwork, ierrq)
    lwork = int(qwk(1)); liwork = iwkopt(1)
    deallocate(tmpA_q, dume_q)
#else
    allocate(tmpA_q(nanals, nanals), dume_q(nanals))
    tmpA_q = 0.e0
    lwork = -1; liwork = -1
    call ssyevd('V', 'L', nanals, tmpA_q, nanals, dume_q, qwk, lwork, iwkopt, liwork, ierrq)
    lwork = int(qwk(1)); liwork = iwkopt(1)
    deallocate(tmpA_q, dume_q)
#endif
#endif
    write (msg, '(A,I0,A,I0)') '[letkf_workspace] syevd workspace query: lwork=', lwork, ' liwork=', liwork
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
    ihbm_dida = dida_hbm_pool_init_from_env()
    if (ihbm_dida == DIDA_HBM_INIT_OK) then
      call dida_hbm_pool_get_stats(hbm_used, hbm_cap, hbm_peak, hbm_nall)
      gbc = real(hbm_cap, kind=8)/(1024.d0**3)
      gbu = real(hbm_used, kind=8)/(1024.d0**3)
      gbp = real(hbm_peak, kind=8)/(1024.d0**3)
      na = int(hbm_nall, kind=8)
      write (msg, '(A,F0.4,A,F0.4,A,F0.4,A,I0)') &
        '[dida_hbm_pool] KP: pool init capacity_GiB=', gbc, ' used_GiB=', gbu, ' peak_GiB=', gbp, ' n_allocs=', na
      call log_notice_root(trim(msg))
    else if (ihbm_dida == DIDA_HBM_INIT_SKIP) then
      call log_notice_root('[dida_hbm_pool] KP: DIDA_HBM_SIZE_GB unset or invalid, pool skipped')
    else if (ihbm_dida == DIDA_HBM_INIT_ERR) then
      call log_notice_root('[dida_hbm_pool] KP: mmap/init failed (see stderr)')
    end if

    if (ihbm_dida == DIDA_HBM_INIT_OK .and. dida_hbm_pool_active() /= 0) then
      pool_n = nanals
      pool_lw = lwork
#if (yb_size == 8)
      call dida_hbm_pool_alloc_real64_2d(nanals, nanals, letkf_ws_work1, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real64_1d(pool_n, letkf_ws_eival, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real64_1d(pool_lw, letkf_ws_work, ier_alloc)
#else
      call dida_hbm_pool_alloc_real32_2d(nanals, nanals, letkf_ws_work1, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real32_1d(pool_n, letkf_ws_eival, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real32_1d(pool_lw, letkf_ws_work, ier_alloc)
#endif
      if (ier_alloc == 0) call dida_hbm_pool_alloc_int32_1d(liwork, letkf_ws_iwork, ier_alloc)
      if (ier_alloc == 0) then
        letkf_kp_evd_from_pool = .true.
        call dida_hbm_pool_get_stats(hbm_used, hbm_cap, hbm_peak, hbm_nall)
        gbc = real(hbm_cap, kind=8)/(1024.d0**3)
        gbu = real(hbm_used, kind=8)/(1024.d0**3)
        write (msg, '(A,F0.4,A,F0.4,A,F0.4)') &
          '[dida_hbm_pool] KP: after syevd buffers in pool — used_GiB=', gbu, ' capacity_GiB=', gbc, ' peak_GiB=', &
          real(hbm_peak, kind=8)/(1024.d0**3)
        call log_notice_root(trim(msg))
      else
        call log_notice_root('[dida_hbm_pool] KP: pool alloc for syevd failed, falling back to DDR')
        nullify(letkf_ws_work1, letkf_ws_eival, letkf_ws_work, letkf_ws_iwork)
        allocate(letkf_ws_work1(nanals, nanals), letkf_ws_eival(nanals))
        allocate(letkf_ws_work(lwork))
        allocate(letkf_ws_iwork(liwork))
        letkf_kp_evd_from_pool = .false.
      end if
    else
      allocate(letkf_ws_work1(nanals, nanals), letkf_ws_eival(nanals))
      allocate(letkf_ws_work(lwork))
      allocate(letkf_ws_iwork(liwork))
      letkf_kp_evd_from_pool = .false.
    end if
#else /* DIDA_SW / DIDA_X86 */
    allocate(letkf_ws_work1(nanals, nanals), letkf_ws_eival(nanals))
    allocate(letkf_ws_work(lwork))
    allocate(letkf_ws_iwork(liwork))
#endif

    call letkf_workspace_syevd_bench_tmp()
  end subroutine letkf_core_workspace_init

  ! 临时基准：与 DA/LETKF/src/evd.c 对齐 — rs_matrix 一次生成、lacpy 恢复 A、warmup、MPI_Barrier、MPI_Wtime 计时
  subroutine letkf_workspace_syevd_bench_tmp()
    integer, parameter :: n_bench = 10250
    integer, parameter :: n_warmup = 3
    integer, parameter :: n_round = 3
    integer :: lwork, liwork, ierr, ierrq, ir, ierr_mpi, nproc
    real(8) :: t0, t1, tsec, tsum, tavg
    real(8) :: sum_avg, sum_sq, mean_g, var_g, std_g, min_t, max_t, local_sq
    character(len=1024) :: msg
#ifdef DIDA_KP
    integer(c_int) :: ihbm_bench
    integer :: ier_alloc
    logical :: bench_from_pool
#endif
#if (yb_size == 8)
    external :: dsyevd, dlacpy
    real(8), pointer :: a(:, :), a_copy(:, :), w(:), work(:)
    real(8), allocatable :: qwk(:)
#else
    external :: ssyevd, slacpy
    real(4), pointer :: a(:, :), a_copy(:, :), w(:), work(:)
    real(4), allocatable :: qwk(:)
#endif
    integer(4), pointer :: iwork(:)
    integer, allocatable :: iwkopt(:)

    print *, '[letkf_workspace][tmp] syevd bench start (evd.c-aligned): n=10250'

#if (yb_size == 8)
    nullify(a, a_copy, w, work)
    nullify(iwork)
    allocate(a(n_bench, n_bench), w(n_bench), qwk(1), iwkopt(1))
    lwork = -1
    liwork = -1
    call dsyevd('V', 'L', n_bench, a, n_bench, w, qwk, lwork, iwkopt, liwork, ierrq)
    lwork = int(qwk(1))
    liwork = iwkopt(1)
#else
    nullify(a, a_copy, w, work)
    nullify(iwork)
    allocate(a(n_bench, n_bench), w(n_bench), qwk(1), iwkopt(1))
    lwork = -1
    liwork = -1
    call ssyevd('V', 'L', n_bench, a, n_bench, w, qwk, lwork, iwkopt, liwork, ierrq)
    lwork = int(qwk(1))
    liwork = iwkopt(1)
#endif
    if (ierrq /= 0) then
      write (msg, '(A,I0)') '[letkf_workspace][tmp] syevd bench workspace query failed, ierr=', ierrq
      print *, trim(msg)
      if (associated(a)) deallocate(a)
      if (associated(w)) deallocate(w)
      if (allocated(qwk)) deallocate(qwk)
      if (allocated(iwkopt)) deallocate(iwkopt)
      return
    end if
    if (associated(a)) deallocate(a)
    if (associated(w)) deallocate(w)

#ifdef DIDA_KP
    bench_from_pool = .false.
    ihbm_bench = dida_hbm_pool_init_from_env()
    if (ihbm_bench == DIDA_HBM_INIT_OK .and. dida_hbm_pool_active() /= 0) then
      ier_alloc = 0
#if (yb_size == 8)
      call dida_hbm_pool_alloc_real64_2d(n_bench, n_bench, a, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real64_2d(n_bench, n_bench, a_copy, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real64_1d(int(n_bench, c_size_t), w, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real64_1d(int(lwork, c_size_t), work, ier_alloc)
#else
      call dida_hbm_pool_alloc_real32_2d(n_bench, n_bench, a, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real32_2d(n_bench, n_bench, a_copy, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real32_1d(int(n_bench, c_size_t), w, ier_alloc)
      if (ier_alloc == 0) call dida_hbm_pool_alloc_real32_1d(int(lwork, c_size_t), work, ier_alloc)
#endif
      if (ier_alloc == 0) call dida_hbm_pool_alloc_int32_1d(liwork, iwork, ier_alloc)
      if (ier_alloc == 0) then
        bench_from_pool = .true.
        print *, '[letkf_workspace][tmp] syevd bench buffers from HBM pool (incl. a_copy, evd.c-style)'
      else
        print *, '[letkf_workspace][tmp] HBM alloc failed for bench, fallback to DDR'
      end if
    end if
    if (.not. bench_from_pool) then
      if (.not. associated(a)) allocate(a(n_bench, n_bench))
      if (.not. associated(a_copy)) allocate(a_copy(n_bench, n_bench))
      if (.not. associated(w)) allocate(w(n_bench))
      if (.not. associated(work)) allocate(work(lwork))
      if (.not. associated(iwork)) allocate(iwork(liwork))
    end if
#else
    allocate(a(n_bench, n_bench), w(n_bench), work(lwork), iwork(liwork))
    allocate(a_copy(n_bench, n_bench))
#endif
    write (msg, '(A,I0,A,I0,A,I0,A,I0)') &
      '[letkf_workspace][tmp] syevd bench config: n=', n_bench, ' warmup=', n_warmup, ' rounds=', n_round, &
      ' lwork=', lwork
    print *, trim(msg)
    write (msg, '(A,I0)') '[letkf_workspace][tmp] syevd bench config: liwork=', liwork
    print *, trim(msg)

    ! 与 evd.c：rs_matrix 一次 + lacpy(A<-a_copy) 每轮（不再每轮重填矩阵）
#if (yb_size == 8)
    call rs_matrix_r8(a, n_bench)
    call dlacpy('A', n_bench, n_bench, a, n_bench, a_copy, n_bench)
#else
    call rs_matrix_r4(a, n_bench)
    call slacpy('A', n_bench, n_bench, a, n_bench, a_copy, n_bench)
#endif

    do ir = 1, n_warmup
#if (yb_size == 8)
      call dlacpy('A', n_bench, n_bench, a_copy, n_bench, a, n_bench)
      call dsyevd('V', 'L', n_bench, a, n_bench, w, work, lwork, iwork, liwork, ierr)
#else
      call slacpy('A', n_bench, n_bench, a_copy, n_bench, a, n_bench)
      call ssyevd('V', 'L', n_bench, a, n_bench, w, work, lwork, iwork, liwork, ierr)
#endif
      write (msg, '(A,I0,A,I0)') '[letkf_workspace][tmp] warmup round=', ir, ' ierr=', ierr
      print *, trim(msg)
      if (ierr /= 0) goto 999
    end do

    call MPI_Barrier(MPI_COMM_WORLD, ierr_mpi)

    tsum = 0.d0
    do ir = 1, n_round
#if (yb_size == 8)
      call dlacpy('A', n_bench, n_bench, a_copy, n_bench, a, n_bench)
#else
      call slacpy('A', n_bench, n_bench, a_copy, n_bench, a, n_bench)
#endif
      t0 = MPI_Wtime()
#if (yb_size == 8)
      call dsyevd('V', 'L', n_bench, a, n_bench, w, work, lwork, iwork, liwork, ierr)
#else
      call ssyevd('V', 'L', n_bench, a, n_bench, w, work, lwork, iwork, liwork, ierr)
#endif
      t1 = MPI_Wtime()
      tsec = t1 - t0
      tsum = tsum + tsec
      write (msg, '(A,I0,A,F0.6,A,I0)') '[letkf_workspace][tmp] timed round=', ir, ' evd_sec=', tsec, ' ierr=', ierr
      print *, trim(msg)
      if (ierr /= 0) goto 999
    end do

    tavg = tsum/real(n_round, kind=8)

    ! 各 rank 本地平均耗时 → MPI_Allreduce 汇总（与 evd.c Gather 后统计等价思路）
    call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr_mpi)
    local_sq = tavg*tavg
    call MPI_Allreduce(tavg, sum_avg, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Allreduce(local_sq, sum_sq, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Allreduce(tavg, min_t, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Allreduce(tavg, max_t, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr_mpi)
    mean_g = sum_avg/real(nproc, kind=8)
    var_g = sum_sq/real(nproc, kind=8) - mean_g*mean_g
    if (var_g < 0.d0) var_g = 0.d0
    std_g = sqrt(var_g)
    write (msg, '(A,I0,A,I0,A,F0.6,A,F0.6,A,F0.6,A,F0.6,A,F0.6,A,F0.6)') &
      '[syevd_bench] n=', n_bench, ' nproc=', nproc, ' mean_avg_sec=', mean_g, ' var=', var_g, ' std=', std_g, &
      ' min=', min_t, ' max=', max_t, ' spread=', max_t - min_t
    call log_notice_root(trim(msg))

999 continue
#ifdef DIDA_KP
    if (bench_from_pool) then
      call dida_hbm_pool_destroy()
    else
      if (associated(a)) deallocate(a)
      if (associated(a_copy)) deallocate(a_copy)
      if (associated(w)) deallocate(w)
      if (associated(work)) deallocate(work)
      if (associated(iwork)) deallocate(iwork)
    end if
#else
    if (associated(a)) deallocate(a)
    if (associated(a_copy)) deallocate(a_copy)
    if (associated(w)) deallocate(w)
    if (associated(work)) deallocate(work)
    if (associated(iwork)) deallocate(iwork)
#endif
    if (allocated(qwk)) deallocate(qwk)
    if (allocated(iwkopt)) deallocate(iwkopt)
  end subroutine letkf_workspace_syevd_bench_tmp

#if (yb_size == 8)
  ! 与 evd.c rs_matrix：随机对称阵（下三角随机，再抄上三角）
  subroutine rs_matrix_r8(a, n)
    integer, intent(in) :: n
    real(8), intent(out) :: a(n, n)
    integer :: i, j, ns
    integer, allocatable :: put(:)
    real(8) :: u
    call random_seed(size=ns)
    allocate(put(ns))
    put = 88
    call random_seed(put=put)
    deallocate(put)
    do j = 1, n
      do i = 1, j
        call random_number(u)
        a(i, j) = u
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a(i, j) = a(j, i)
      end do
    end do
  end subroutine rs_matrix_r8
#else
  subroutine rs_matrix_r4(a, n)
    integer, intent(in) :: n
    real(4), intent(out) :: a(n, n)
    integer :: i, j, ns
    integer, allocatable :: put(:)
    real(4) :: u
    call random_seed(size=ns)
    allocate(put(ns))
    put = 88
    call random_seed(put=put)
    deallocate(put)
    do j = 1, n
      do i = 1, j
        call random_number(u)
        a(i, j) = u
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a(i, j) = a(j, i)
      end do
    end do
  end subroutine rs_matrix_r4
#endif

end module letkf_workspace_mod
