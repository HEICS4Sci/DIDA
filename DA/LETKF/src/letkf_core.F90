! Letkf computation core

! nanals     : number of ensember members
! nobsl      : number of observations
! letkf_ws_hxens      : transpose of Yb matrix
! rdiaginv   : observation error
! dep        : y_o - ayb
! rloc       : localization function
! trans      : W^a
! overline_w : overline w^a

#include "../../../prec_config.inc"
#define DEBUG 1

subroutine letkf_core(nanals, nobsl, hxens_in, rdiaginv, dep, rloc, trans, overline_w, inflation_factor, pflag, evd_mat, da_collect_matrix)
  !use omp_lib
  use flogger
  use check_nan_mod
  use letkf_workspace_mod
#ifdef DIDA_KP
  use iso_c_binding
#endif

  implicit none

#ifdef DIDA_KP
  interface
    subroutine blas_set_num_threads(n) bind(C, name="BlasSetNumThreads")
      import c_int
      integer(c_int), value :: n
    end subroutine blas_set_num_threads
    function blas_get_num_threads() bind(C, name="BlasGetNumThreads")
      import c_int
      integer(c_int) :: blas_get_num_threads
    end function blas_get_num_threads
#if (yb_size == 8)
    subroutine pbj_syevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info) bind(C, name='pbj_syevd')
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
    end subroutine pbj_syevd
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
    subroutine pbj_syevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info) bind(C, name='pbj_syevd')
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
    end subroutine pbj_syevd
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
  integer(c_int) :: saved_blas_threads
  integer(c_int) :: backend_ierr, n_c, lda_c, lwork_c, liwork_c
  character(kind=c_char, len=1) :: jobz_c, uplo_c
#endif
  integer, intent(in) :: nanals
  integer, intent(in) :: nobsl
  yb_type, dimension(nanals, nobsl), intent(in) :: hxens_in
  yb_type, dimension(nobsl), intent(in) :: rdiaginv
  ayb_type, dimension(nobsl), intent(in) :: dep
  yb_type, dimension(nobsl), intent(in) :: rloc
  yb_type, dimension(nanals, nanals), intent(out) :: trans
  yb_type, dimension(nanals), intent(out) :: overline_w
  real(8), intent(in) :: inflation_factor ! should be real(8)!!!
  logical, intent(in) :: pflag
  yb_type, dimension(nanals, nanals), intent(out) :: evd_mat
  logical, intent(in) :: da_collect_matrix

  yb_type :: rho
  yb_type :: inv_eval
  yb_type :: min_eigval
  yb_type :: debug_tmp
  integer :: i, j, nob, nanal, ierr, eignums
  integer :: ierrflag
  yb_type :: sum_sig2, sum_inv_sig2

#ifdef DIDA_SW
  external :: sw_evd
  ! for acc tiling
  integer :: acc_tile
  integer :: get_tile
  logical :: use_swevd

  if((nanals.EQ.32).OR.(nanals.EQ.48).OR.(nanals.EQ.64).OR.(nanals.EQ.96).OR.(nanals.EQ.128).OR.(nanals.EQ.192).OR.(nanals.EQ.256).OR.(nanals.EQ.384).OR.(nanals.EQ.512)) then
    use_swevd = .TRUE.
  else
    use_swevd = .FALSE.
  end if
#endif

  !if (pflag) open(1, file="data.out", form="unformatted")

  !yb_size = kind(letkf_ws_hxens)

  ! letkf_ws_hxens sqrt(Rinv)
  ! rrloc(1:nobsl) = rdiaginv(1:nobsl) * rloc(1:nobsl)
  ! rho = tiny(rrloc)
  ! where (rrloc < rho) rrloc = rho
  ! rrloc = sqrt(rrloc)

  call GPTLstart("Yb'*sqrt(R^-1)")
  ! letkf_ws_work1 = hdxb^T Rinv hdxb + (m-1) I
#ifdef DIDA_SW
  acc_tile = get_tile(nobsl, nanals*yb_size)
  !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(hxens_in(*,nob)) COPYOUT(letkf_ws_hxens(*,nob)) COPYIN(rdiaginv,rloc,nobsl,nanals,acc_tile) COPYOUT(letkf_ws_rrloc)
#else
  !$OMP PARALLEL DO
#endif
  do nob = 1, nobsl
    letkf_ws_rrloc(nob) = rdiaginv(nob)*rloc(nob)
    letkf_ws_rrloc(nob) = sqrt(letkf_ws_rrloc(nob))! / 15
    letkf_ws_hxens(:, nob) = hxens_in(:, nob)*letkf_ws_rrloc(nob)
  end do
#ifdef DIDA_SW
  !$acc END PARALLEL LOOP
  !$acc SCHEDYIELD
#else
  !$OMP END PARALLEL DO
#endif
  call GPTLstop("Yb'*sqrt(R^-1)")

  !call check_nan(letkf_ws_hxens, nanals, nobsl, "letkf_ws_hxens updated")

  call GPTLstart("Yb'*Yb")
  if (yb_size == kind(1.d0)) then
    call dgemm('n', 't', nanals, nanals, nobsl, 1.d0, letkf_ws_hxens, nanals, &
               letkf_ws_hxens, nanals, 0.d0, letkf_ws_work1, nanals)
  else
    call sgemm('n', 't', nanals, nanals, nobsl, 1.e0, letkf_ws_hxens, nanals, &
               letkf_ws_hxens, nanals, 0.e0, letkf_ws_work1, nanals)
  end if
  call GPTLstop("Yb'*Yb")

  !call check_nan(letkf_ws_work1, nanals, nanals, "work11111")

  ! eig decomposition
  call GPTLstart("da_collect_matrix")
  if (da_collect_matrix) then
    ! just collect
    evd_mat(:, :) = letkf_ws_work1(:, :)
  end if
  call GPTLstop("da_collect_matrix")

  call GPTLstart("syevd")
! #ifdef DIDA_KP
!   saved_blas_threads = blas_get_num_threads()
!   call blas_set_num_threads(1_c_int)
! #endif
  if (yb_size == kind(1.d0)) then
#ifdef DIDA_SW
    if (use_swevd) then
      ierrflag = 1
      call sw_evd('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierrflag, 1e-5, 400)
    else
      call dsyevd_2stage('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierr)
    end if
#elif defined(DIDA_KP)
    select case (letkf_evd_backend)
    case (LETKF_EVD_BACKEND_PBJ, LETKF_EVD_BACKEND_CHEVD)
      jobz_c = 'V'
      uplo_c = 'L'
      n_c = int(nanals, c_int)
      lda_c = int(nanals, c_int)
      lwork_c = int(size(letkf_ws_work), c_int)
      liwork_c = int(size(letkf_ws_iwork), c_int)
      if (letkf_evd_backend == LETKF_EVD_BACKEND_PBJ) then
        call pbj_syevd(jobz_c, uplo_c, n_c, letkf_ws_work1, lda_c, letkf_ws_eival, &
                       letkf_ws_work, lwork_c, letkf_ws_iwork, liwork_c, backend_ierr)
      else
        call chevd(jobz_c, uplo_c, n_c, letkf_ws_work1, lda_c, letkf_ws_eival, &
                   letkf_ws_work, lwork_c, letkf_ws_iwork, liwork_c, backend_ierr)
      end if
      ierr = int(backend_ierr)
    case default
      call dsyevd('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierr)
    end select
#else
    call dsyevd('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierr)
#endif
  else
#ifdef DIDA_SW
    call ssyevd_2stage('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierr)
#elif defined(DIDA_KP)
    select case (letkf_evd_backend)
    case (LETKF_EVD_BACKEND_PBJ, LETKF_EVD_BACKEND_CHEVD)
      jobz_c = 'V'
      uplo_c = 'L'
      n_c = int(nanals, c_int)
      lda_c = int(nanals, c_int)
      lwork_c = int(size(letkf_ws_work), c_int)
      liwork_c = int(size(letkf_ws_iwork), c_int)
      if (letkf_evd_backend == LETKF_EVD_BACKEND_PBJ) then
        call pbj_syevd(jobz_c, uplo_c, n_c, letkf_ws_work1, lda_c, letkf_ws_eival, &
                       letkf_ws_work, lwork_c, letkf_ws_iwork, liwork_c, backend_ierr)
      else
        call chevd(jobz_c, uplo_c, n_c, letkf_ws_work1, lda_c, letkf_ws_eival, &
                   letkf_ws_work, lwork_c, letkf_ws_iwork, liwork_c, backend_ierr)
      end if
      ierr = int(backend_ierr)
    case default
      call ssyevd('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierr)
    end select
#else
    call ssyevd('V', 'L', nanals, letkf_ws_work1, nanals, letkf_ws_eival, letkf_ws_work, size(letkf_ws_work), letkf_ws_iwork, size(letkf_ws_iwork), ierr)
#endif
  end if
! #ifdef DIDA_KP
!   call blas_set_num_threads(saved_blas_threads)
! #endif
  if (ierr .ne. 0) then
    ! call log_error("dsyev* failed, ierr=", to_str(ierr))
    print *, "syevd failed, ierr=", ierr
  end if
  call GPTLstop("syevd")

  ! print *, "before update", letkf_ws_eival(:)
  call GPTLstart("eigenvals+(k-1)")
  do nanal = 1, nanals
    !letkf_ws_work1(nanal,nanal) = letkf_ws_work1(nanal,nanal) + real(nanals-1, 8) / inflation_factor
    letkf_ws_eival(nanal) = letkf_ws_eival(nanal) + real(nanals - 1, 8)/inflation_factor
  end do
  call GPTLstop("eigenvals+(k-1)")
  ! print *, "after update", letkf_ws_eival(:)

  !call check_nan(letkf_ws_eival, nanals, "letkf_ws_eival")

  ! TODO:
  ! if(pflag .ne. 0) then
  !    sum_sig2 = 0.0
  !    sum_inv_sig2 = 0.0
  !    do j=1,nanals
  !       sum_sig2 = sum_sig2 + letkf_ws_eival(j)*letkf_ws_eival(j)
  !       sum_inv_sig2 = sum_inv_sig2 + 1/(letkf_ws_eival(j)*letkf_ws_eival(j))
  !    end do
  !    print *, "cond_2(Pa)=", letkf_ws_eival(nanals) / letkf_ws_eival(1)
  !    print *, "cond_F(Pa)=", sqrt(sum_sig2*sum_inv_sig2)
  ! end if

  ! !fix hf find min_eigval
  ! if (letkf_ws_eival(1) < nanals-1) then
  !    min_eigval = letkf_ws_eival(1) - nanals + 1
  !    do i = 1, nanals
  !       letkf_ws_eival(i) = letkf_ws_eival(i) - min_eigval
  !    end do
  ! end if
  ! if (pflag) print *, "nobsl", nobsl
  ! if (pflag) print *, "letkf_ws_eival", letkf_ws_eival
  ! if (pflag) print *, "letkf_ws_work1", letkf_ws_work1

  call GPTLstart("Q/E")
  ! letkf_ws_pa = [ hdxb^T Rinv hdxb + (m-1) I ]inv
#ifdef DIDA_SW
  acc_tile = get_tile(nanals, 2*nanals*yb_size)
  !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(letkf_ws_eival(j),nanals,acc_tile) COPY(letkf_ws_work1(*,j)) COPYOUT(letkf_ws_eivec(*,j))
#else
  !!!$omp parallel do schedule(static) private(i, inv_eval)
#endif
!   do j = 1, nanals
!     inv_eval = 1.0d0 / letkf_ws_eival(j)
! #ifndef DIDA_SW
! !$omp simd
! #endif
!     do i = 1, nanals
!       letkf_ws_eivec(i, j) = letkf_ws_work1(i, j)
!       letkf_ws_work1(i, j) = letkf_ws_work1(i, j) * inv_eval
!     end do
!   end do
  do j = 1, nanals
    do i = 1, nanals
      ! letkf_ws_work1(i,j) = letkf_ws_eivec(i,j) / letkf_ws_eival(j)
      letkf_ws_eivec(i, j) = letkf_ws_work1(i, j)
      letkf_ws_work1(i, j) = letkf_ws_work1(i, j)/letkf_ws_eival(j)
    end do
  end do
#ifdef DIDA_SW
  !$acc END PARALLEL LOOP
  !$acc SCHEDYIELD
#else
  !!!$omp end parallel do
#endif
  call GPTLstop("Q/E")

  call GPTLstart("pa")
  if (yb_size == kind(1.d0)) then
    call dgemm('n', 't', nanals, nanals, nanals, 1.d0, letkf_ws_work1, nanals, letkf_ws_eivec, &
               nanals, 0.d0, letkf_ws_pa, nanals)
  else
    call sgemm('n', 't', nanals, nanals, nanals, 1.e0, letkf_ws_work1, nanals, letkf_ws_eivec, &
               nanals, 0.e0, letkf_ws_pa, nanals)
  end if
  call GPTLstop("pa")

  !call check_nan(letkf_ws_pa, nanals, nanals, "pa after GEMM")

  call GPTLstart("Yb'*R^-1")
  ! convert letkf_ws_hxens * Rinv^T from letkf_ws_hxens * sqrt(Rinv)^T
#ifdef DIDA_SW
  acc_tile = get_tile(nobsl, nanals*yb_size)
  !$acc PARALLEL LOOP TILE(acc_tile) COPY(letkf_ws_hxens(*, nob)) COPYIN(letkf_ws_rrloc(nob),nobsl,nanals,acc_tile)
#else
  !!!$OMP PARALLEL DO
#endif
  do nob = 1, nobsl
    letkf_ws_hxens(:, nob) = letkf_ws_hxens(:, nob)*letkf_ws_rrloc(nob)
  end do
#ifdef DIDA_SW
  !$acc END PARALLEL LOOP
  !$acc SCHEDYIELD
#else
  !!!$OMP END PARALLEL DO
#endif
  call GPTLstop("Yb'*R^-1")

  ! Pa hdxb_rinv^T
  call GPTLstart("pa*(Yb'*R^-1)")
  if (yb_size == kind(1.d0)) then
    call dgemm('n', 'n', nanals, nobsl, nanals, 1.d0, letkf_ws_pa, nanals, letkf_ws_hxens, &
               nanals, 0.d0, letkf_ws_work2, nanals)
  else
    call sgemm('n', 'n', nanals, nobsl, nanals, 1.e0, letkf_ws_pa, nanals, letkf_ws_hxens, &
               nanals, 0.e0, letkf_ws_work2, nanals)
  end if
  call GPTLstop("pa*(Yb'*R^-1)")

  !call check_nan(letkf_ws_work2, nanals, nobsl, "letkf_ws_work2 after GEMM")

  ! over-write letkf_ws_hxens with Pa hdxb_rinv
  ! (pre-multiply with ensemble perts to compute Kalman gain -
  !  eqns 20-23 in Hunt et al 2007 paper)
  ! letkf_ws_hxens = letkf_ws_work2
  ! overline_w = Pa hdxb_rinv^T dep
  ! do nanal=1,nanals
  !    overline_w(nanal) = letkf_ws_work2(nanal,1) * dep(1)
  !    do nob=2,nobsl
  !       overline_w(nanal) = overline_w(nanal) + letkf_ws_work2(nanal,nob) * dep(nob)
  !    end do
  ! end do
  !overline_w(:) = 0d0

  !call check_nan(letkf_ws_work2, nanals, nobsl, "letkf_ws_work2 before gemv")
  !call check_nan(dep, nobsl, "dep before gemv")

  call GPTLstart("wa")
! #ifdef DIDA_KP
!   !$OMP PARALLEL DO PRIVATE(nob)
!   do nanal = 1, nanals
!     overline_w(nanal) = 0
!     do nob = 1, nobsl
!       overline_w(nanal) = overline_w(nanal) + letkf_ws_work2(nanal, nob) * dep(nob)
!     end do
!   end do
!   !$OMP END PARALLEL DO
! #else
  if (yb_size == kind(1.d0)) then
    call dgemv('N', nanals, nobsl, 1.d0, letkf_ws_work2, nanals, dep, 1, 0.d0, overline_w, 1)
  else
    call sgemv('N', nanals, nobsl, 1.e0, letkf_ws_work2, nanals, dep, 1, 0.e0, overline_w, 1)
  end if
! #endif

  call GPTLstop("wa")

  !call check_nan(overline_w, nanals, "overline_w after gemv")

  !call check_nan(letkf_ws_eivec, nanals, nanals, "letkf_ws_eivec before letkf_ws_work1")
  !call check_nan(letkf_ws_eival, nanals, "letkf_ws_eival before letkf_ws_work1")

  ! trans = sqrt[(m-1)Pa]
  call GPTLstart("Q*(sqrt(k-1)/val)")
#ifdef DIDA_SW
  acc_tile = get_tile(nanals, 2*nanals*yb_size)
  !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(letkf_ws_eival(j),letkf_ws_eivec(*,j),nanals,acc_tile) COPYOUT(letkf_ws_work1(*,j)) LOCAL(rho)
#else
  !!! $omp parallel do schedule(static) private(i, rho)
#endif
!   do j = 1, nanals
!     rho = sqrt(real(nanals - 1, 8)/letkf_ws_eival(j))
! #ifndef DIDA_SW
! !$omp simd
! #endif
!     do i = 1, nanals
!       letkf_ws_work1(i, j) = letkf_ws_eivec(i, j) * rho
!     end do
!   end do
  do j = 1, nanals
    rho = sqrt(real(nanals - 1, 8)/letkf_ws_eival(j))
    do i = 1, nanals
      letkf_ws_work1(i, j) = letkf_ws_eivec(i, j)*rho
    end do
  end do
#ifdef DIDA_SW
  !$acc END PARALLEL LOOP
  !$acc SCHEDYIELD
#else
  !!!$omp end parallel do
#endif
  call GPTLstop("Q*(sqrt(k-1)/val)")

  !call check_nan(letkf_ws_work1, nanals, nanals, "letkf_ws_work1")

  call GPTLstart("Wa")
  if (yb_size == kind(1.d0)) then
    call dgemm('n', 't', nanals, nanals, nanals, 1.d0, letkf_ws_work1, nanals, letkf_ws_eivec,&
    & nanals, 0.d0, trans, nanals)
  else
    call sgemm('n', 't', nanals, nanals, nanals, 1.e0, letkf_ws_work1, nanals, letkf_ws_eivec,&
    & nanals, 0.e0, trans, nanals)
  end if
  call GPTLstop("Wa")

  !call check_nan(trans, nanals, nanals, "trans after GEMM")
  !do j=1,nanals
  !   do i=1,nanals
  !      trans(i,j) = letkf_ws_work1(i,1) * letkf_ws_eivec(j,1)
  !      do k=2,nanals
  !         trans(i,j) = trans(i,j) + letkf_ws_work1(i,k) * letkf_ws_eivec(j,k)
  !      end do
  !   end do
  !end do

  ! T + Pa hdxb_rinv^T dep
  call GPTLstart("trans")
#ifdef DIDA_SW
  acc_tile = get_tile(nanals, 2*nanals*yb_size)
  !$acc PARALLEL LOOP TILE(acc_tile) COPY(trans(*,j)) COPYIN(overline_w,nanals,acc_tile) ANNOTATE(ENTIRE(overline_w))
#endif
  do j = 1, nanals
    do i = 1, nanals
      trans(i, j) = trans(i, j) + overline_w(i)
      !if (i == j) trans(i,j) = trans(i,j) + (1 - trans_rate)
    end do
  end do
#ifdef DIDA_SW
  !$acc END PARALLEL LOOP
  !$acc SCHEDYIELD
#endif
  call GPTLstop("trans")

  return
end subroutine letkf_core

#ifdef DIDA_SW
function get_tile(tasks, cpy_length)

  implicit none

  integer, intent(in) :: tasks, cpy_length

  integer :: get_tile

  integer :: cpes = 64

  get_tile = min((tasks + cpes - 1)/cpes, 131072/cpy_length)

  return

end function get_tile
#endif
