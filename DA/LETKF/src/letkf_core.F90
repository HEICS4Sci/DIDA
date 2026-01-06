! Letkf computation core

! nanals     : number of ensember members
! nobsl      : number of observations
! hxens      : transpose of Yb matrix
! rdiaginv   : observation error
! dep        : y_o - ayb
! rloc       : localization function
! trans      : W^a
! overline_w : overline w^a

#include "../../../prec_config.inc"
#define DEBUG 1

subroutine letkf_core(nanals, nobsl, hxens_in, rdiaginv, dep, rloc, trans, overline_w, inflation_factor, pflag, works_out)
    use mpi
    USE omp_lib

    implicit none
    integer, intent(in) :: nanals
    integer, intent(in) :: nobsl
    yb_type, dimension(nanals, nobsl), intent(in) :: hxens_in
    yb_type, dimension(nobsl), intent(in) :: rdiaginv
    ayb_type, dimension(nobsl), intent(in) :: dep
    yb_type, dimension(nobsl), intent(in) :: rloc
    yb_type, dimension(nanals, nanals), intent(out) :: trans
    yb_type, dimension(nanals), intent(out) :: overline_w
    real(8), intent(in) :: inflation_factor
    logical, intent(in) :: pflag
    yb_type, dimension(nanals, nanals), intent(out) :: works_out
    !real(8), intent(in) :: trans_rate
    yb_type, allocatable, dimension(:, :) :: hxens, work1, eivec, pa, work2
    yb_type, allocatable, dimension(:) :: rrloc, eival
    yb_type :: rho
    yb_type :: min_eigval
    yb_type :: debug_tmp
    integer :: i, j, nob, nanal, ierr, eignums
    integer :: ierrflag
    real*8  :: t1, t2
    real(8) :: sum_sig2, sum_inv_sig2

    !for dsyevd
    integer, allocatable, dimension(:) :: iwork
    yb_type, allocatable, dimension(:) :: work
    integer :: lwork, liwork

#ifdef DIDA_SW
    external :: sw_evd
    ! for acc tiling
    integer :: acc_tile
    integer :: get_tile
    logical :: use_swevd

    if((nanals.EQ.32).OR.(nanals.EQ.48).OR.(nanals.EQ.64).OR.(nanals.EQ.96).OR.(nanals.EQ.128).OR.(nanals.EQ.192).OR.(nanals.EQ.256).OR.(nanals.EQ.384).OR.(nanals.EQ.512)) then
        liwork = 5*nanals + 3
        lwork = 2*nanals*nanals + 6*nanals + 1
        use_swevd = .TRUE.
    else
        liwork = 80*nanals
        call get_dsytrd_2stage_lwork('V', nanals, lwork)
        use_swevd = .FALSE.
    end if
#else
    liwork = 5*nanals + 3
    lwork = 2*nanals*nanals + 6*nanals + 1
#endif

#if (DEBUG == 1)
    call GPTLstart("allocate")
#endif
    allocate (iwork(liwork), work(lwork))
    allocate (hxens(nanals, nobsl), work2(nanals, nobsl))
    allocate (eivec(nanals, nanals), pa(nanals, nanals))
    allocate (work1(nanals, nanals), eival(nanals), rrloc(nobsl))
#if (DEBUG == 1)
    call GPTLstop("allocate")
#endif

    !if (pflag) open(1, file="data.out", form="unformatted")

    !yb_size = kind(hxens)

    ! hxens sqrt(Rinv)
    ! rrloc(1:nobsl) = rdiaginv(1:nobsl) * rloc(1:nobsl)
    ! rho = tiny(rrloc)
    ! where (rrloc < rho) rrloc = rho
    ! rrloc = sqrt(rrloc)

#if (DEBUG == 1)
    call GPTLstart("work1")
#endif
    ! work1 = hdxb^T Rinv hdxb + (m-1) I
#ifdef DIDA_SW
    acc_tile = get_tile(nobsl, nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(hxens_in(*,nob)) COPYOUT(hxens(*,nob)) COPYIN(rdiaginv,rloc,nobsl,nanals,acc_tile) COPYOUT(rrloc)
#else
    !$omp PARALLEL DO
#endif
    do nob = 1, nobsl
        ! rho = 0
        ! do nanal = 1, nanals
        !   rho = rho + hxens(nanal, nob) * hxens(nanal, nob)
        ! end do
        ! if (rho > 0) then
        !   rrloc(nob) = 1 / rho * rloc(nob)
        ! else
        !   rrloc(nob) = 0
        ! end if
        rrloc(nob) = rdiaginv(nob)*rloc(nob)
        rrloc(nob) = sqrt(rrloc(nob))! / 15
        !if (pflag) print *, "rrloc hxens", rrloc(nob), hxens(1:nanals,nob)
        hxens(1:nanals, nob) = hxens_in(1:nanals, nob)*rrloc(nob)
    end do
#ifdef DIDA_SW
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
#else
    !$omp END PARALLEL DO
#endif
#if (DEBUG == 1)
    call GPTLstop("work1")
#endif

#if (DEBUG == 1)
    call GPTLstart("large gemm")
#endif
    if (yb_size == kind(1.d0)) then
        call dgemm('n', 't', nanals, nanals, nobsl, 1.d0, hxens, nanals, &
                   hxens, nanals, 0.d0, work1, nanals)
    else
        call sgemm('n', 't', nanals, nanals, nobsl, 1.e0, hxens, nanals, &
                   hxens, nanals, 0.e0, work1, nanals)
    end if
#if (DEBUG == 1)
    call GPTLstop("large gemm")
#endif

    ! if (pflag) then
    !      write(*, *) "work1", work1
    !  end if

    !if (pflag) then
    ! write(*, *) "writing"
    ! do nob = 1, nanals
    !  do nanal = 1, nanals
    !     write(1) work1(nanal, nob)
    !  end do
    ! end do
    !end if

    ! eig decomposition
#if (DEBUG == 1)
    call GPTLstart("eig decomposition")
#endif
    !do j=1,nanals
    !   do i=1,nanals
    !      works_out(j,i) = work1(j,i)
    !   end do
    !end do

    if (yb_size == kind(1.d0)) then
#ifdef DIDA_SW
        if (use_swevd) then
            ierrflag = 1
            call sw_evd('V', 'L', nanals, work1, nanals, eival, work, size(work), iwork, size(iwork), ierrflag, 1e-5, 400)
        else
            call dsyevd_2stage('V', 'L', nanals, work1, nanals, eival, work, lwork, iwork, iwork, ierr)
        end if
#else
        call dsyevd('V', 'L', nanals, work1, nanals, eival, work, size(work), iwork, size(iwork), ierr)
#endif
    else
#ifdef DIDA_SW
        call ssyevd_2stage('V', 'L', nanals, work1, nanals, eival, work, lwork, iwork, iwork, ierr)
#else
        call ssyevd('V', 'L', nanals, work1, nanals, eival, work, size(work), iwork, size(iwork), ierr)
#endif
    end if
#if (DEBUG == 1)
    call GPTLstop("eig decomposition")
#endif

    if (ierr .ne. 0) then
        ! call log_error("dsyev* failed, ierr=", to_str(ierr))
        print *, "syev* failed, ierr=", ierr
    end if

#if (DEBUG == 1)
    call GPTLstart("update eival")
#endif
    do nanal = 1, nanals
        !work1(nanal,nanal) = work1(nanal,nanal) + real(nanals-1, 8) / inflation_factor
        eival(nanal) = eival(nanal) + real(nanals - 1, 8)/inflation_factor
    end do
#if (DEBUG == 1)
    call GPTLstop("update eival")
#endif

    ! TODO:
    ! if(pflag .ne. 0) then
    !    sum_sig2 = 0.0
    !    sum_inv_sig2 = 0.0
    !    do j=1,nanals
    !       sum_sig2 = sum_sig2 + eival(j)*eival(j)
    !       sum_inv_sig2 = sum_inv_sig2 + 1/(eival(j)*eival(j))
    !    end do
    !    print *, "cond_2(Pa)=", eival(nanals) / eival(1)
    !    print *, "cond_F(Pa)=", sqrt(sum_sig2*sum_inv_sig2)
    ! end if

    ! !fix hf find min_eigval
    ! if (eival(1) < nanals-1) then
    !    min_eigval = eival(1) - nanals + 1
    !    do i = 1, nanals
    !       eival(i) = eival(i) - min_eigval
    !    end do
    ! end if

    ! if (pflag) print *, "nobsl", nobsl
    ! if (pflag) print *, "eival", eival
    ! if (pflag) print *, "work1", work1

#if (DEBUG == 1)
    call GPTLstart("pa")
#endif
    ! pa = [ hdxb^T Rinv hdxb + (m-1) I ]inv

#ifdef DIDA_SW
    acc_tile = get_tile(nanals, 2*nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(eival(j),nanals,acc_tile) COPY(work1(*,j)) COPYOUT(eivec(*,j))
#endif
    do j = 1, nanals
        do i = 1, nanals
            ! work1(i,j) = eivec(i,j) / eival(j)
            eivec(i, j) = work1(i, j)
            work1(i, j) = work1(i, j)/eival(j)
        end do
    end do
#ifdef DIDA_SW
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
#endif
#if (DEBUG == 1)
    call GPTLstop("pa")
#endif

#if (DEBUG == 1)
    call GPTLstart("small gemm")
#endif
    if (yb_size == kind(1.d0)) then
        call dgemm('n', 't', nanals, nanals, nanals, 1.d0, work1, nanals, eivec, &
                   nanals, 0.d0, pa, nanals)
    else
        call sgemm('n', 't', nanals, nanals, nanals, 1.e0, work1, nanals, eivec, &
                   nanals, 0.e0, pa, nanals)
    end if
#if (DEBUG == 1)
    call GPTLstop("small gemm")
#endif

#if (DEBUG == 1)
    call GPTLstart("convert")
#endif
    ! convert hxens * Rinv^T from hxens * sqrt(Rinv)^T

#ifdef DIDA_SW
    acc_tile = get_tile(nobsl, nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPY(hxens(*, nob)) COPYIN(rrloc(nob),nobsl,nanals,acc_tile)
#else
    !$omp parallel do
#endif
    do nob = 1, nobsl
        hxens(1:nanals, nob) = hxens(1:nanals, nob)*rrloc(nob)
    end do
#ifdef DIDA_SW
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
#else
    !$omp end parallel do
#endif

    ! do nanal=1,nanals
    !    hxens(nanal,1:nobsl) = hxens(nanal,1:nobsl) * rrloc(1:nobsl)
    ! end do
#if (DEBUG == 1)
    call GPTLstop("convert")
#endif

    ! Pa hdxb_rinv^T
#if (DEBUG == 1)
    call GPTLstart("medium gemm")
#endif
    if (yb_size == kind(1.d0)) then
        call dgemm('n', 'n', nanals, nobsl, nanals, 1.d0, pa, nanals, hxens, &
                   nanals, 0.d0, work2, nanals)
    else
        call sgemm('n', 'n', nanals, nobsl, nanals, 1.e0, pa, nanals, hxens, &
                   nanals, 0.e0, work2, nanals)
    end if
#if (DEBUG == 1)
    call GPTLstop("medium gemm")
#endif

    ! over-write hxens with Pa hdxb_rinv
    ! (pre-multiply with ensemble perts to compute Kalman gain -
    !  eqns 20-23 in Hunt et al 2007 paper)
    ! hxens = work2
    ! overline_w = Pa hdxb_rinv^T dep
    ! do nanal=1,nanals
    !    overline_w(nanal) = work2(nanal,1) * dep(1)
    !    do nob=2,nobsl
    !       overline_w(nanal) = overline_w(nanal) + work2(nanal,nob) * dep(nob)
    !    end do
    ! end do
    !overline_w(:) = 0d0
#if (DEBUG == 1)
    call GPTLstart("sqrt pa")
#endif

    if (yb_size == kind(1.d0)) then
        call dgemv('N', nanals, nobsl, 1.d0, work2, nanals, dep, 1, 0.d0, overline_w, 1)
    else
        call sgemv('N', nanals, nobsl, 1.e0, work2, nanals, dep, 1, 0.e0, overline_w, 1)
    end if

    ! trans = sqrt[(m-1)Pa]
#ifdef DIDA_SW
    acc_tile = get_tile(nanals, 2*nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(eival(j),eivec(*,j),nanals,acc_tile) COPYOUT(work1(*,j)) LOCAL(rho)
#endif
    do j = 1, nanals
        rho = sqrt(real(nanals - 1, 8)/eival(j))
        do i = 1, nanals
            work1(i, j) = eivec(i, j)*rho
        end do
    end do
#ifdef DIDA_SW
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
#endif
#if (DEBUG == 1)
    call GPTLstop("sqrt pa")
#endif

#if (DEBUG == 1)
    call GPTLstart("small gemm")
#endif
    if (yb_size == kind(1.d0)) then
        call dgemm('n', 't', nanals, nanals, nanals, 1.d0, work1, nanals, eivec,&
        & nanals, 0.d0, trans, nanals)
    else
        call sgemm('n', 't', nanals, nanals, nanals, 1.e0, work1, nanals, eivec,&
        & nanals, 0.e0, trans, nanals)
    end if
#if (DEBUG == 1)
    call GPTLstop("small gemm")
#endif

    !do j=1,nanals
    !   do i=1,nanals
    !      trans(i,j) = work1(i,1) * eivec(j,1)
    !      do k=2,nanals
    !         trans(i,j) = trans(i,j) + work1(i,k) * eivec(j,k)
    !      end do
    !   end do
    !end do
    ! T + Pa hdxb_rinv^T dep
#if (DEBUG == 1)
    call GPTLstart("trans")
#endif

#ifdef DIDA_SW
    acc_tile = get_tile(nanals, 2*nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPY(trans(*,j)) COPYIN(overline_w,nanals,acc_tile) ANNOTATE(ENTIRE(overline_w))
#endif
    do j = 1, nanals
        do i = 1, nanals
            !debug_tmp = trans(i,j)
            trans(i, j) = trans(i, j) + overline_w(i)
            !if (isnan(trans(i,j))) print *, "[i,j] = " , i, j, " old trans = " , debug_tmp , " overline = " , overline_w(i) , "new trans = " , trans(i,j)
            !if (i == j) trans(i,j) = trans(i,j) + (1 - trans_rate)
        end do
    end do
#ifdef DIDA_SW
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
#endif
#if (DEBUG == 1)
    call GPTLstop("trans")
#endif

#if (DEBUG == 1)
    call GPTLstart("deallocate")
#endif
    deallocate (hxens, work2, eivec, pa, work1, rrloc, eival)
    deallocate (iwork, work)
#if (DEBUG == 1)
    call GPTLstop("deallocate")
#endif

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
