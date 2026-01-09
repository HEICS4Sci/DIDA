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
! x86 batch version might cause nan!!!!!!

! batch version of letkf_compute_nooverlap
! subroutine letkf_compute_nooverlap(xb, axb, xa, axa)
!    use string

!    ! background
!    xb_type,  intent(in) :: xb(ens, n, 1-halo:nx+halo, 1-halo:ny+halo)
!    axb_type, intent(in) :: axb(n, 1-halo:nx+halo, 1-halo:ny+halo)
!    ! analysis
!    xb_type,  intent(out) :: xa(ens, n, 1-halo:nx+halo, 1-halo:ny+halo)
!    axb_type, intent(out) :: axa(n, 1-halo:nx+halo, 1-halo:ny+halo)

!    ! yb       : objected observation variation
!    ! ayb      : average objected observation
!    ! dis      : y_o - ayb
!    ! rloc     : localization function
!    ! rdiaginv : observation error

!    integer :: nnobs(batch_num)
!    yb_type :: obslon(MAX_OBS, batch_num)
!    yb_type :: obslat(MAX_OBS, batch_num)
!    integer :: oi,oj,ok,ol,ovars,bi
!    yb_type :: r8tmp


!    yb_type  :: yb(ens, MAX_OBS, batch_num)
!    ! ayb_type :: ayb(MAX_OBS)
!    ayb_type :: dis(MAX_OBS, batch_num)
!    yb_type  :: rloc(MAX_OBS, batch_num)
!    yb_type  :: rdiaginv(MAX_OBS, batch_num)

!    ! result of letkf_core
!    yb_type :: trans(ens, ens, batch_num)
!    yb_type  :: overline_w(ens, batch_num)

!    ! number of observations of current cube
!    integer :: nobsl(batch_num)
!    integer :: nobsl_tmp

!    ! number of observations of current horizonal position
!    integer :: nobsl_h

!    ! for error calc
!    logical :: calc_again

!    integer :: i, j
!    ! cube start index and end index
!    integer :: si, sj, ei, ej
!    integer :: si_array(batch_num), sj_array(batch_num), ei_array(batch_num), ej_array(batch_num)

!    ! number of batches
!    integer :: batch_cnt, batch_i

!    integer :: rk, ierr
! #if (DEBUG == 1)
!    integer :: debugi, debugj
!    real(8) :: debug_sum
!    integer :: pflag
! #endif

!    if(batch_num .le. 0) then
!       call log_error('Invalid batch number '// to_str(batch_num), __FILE__, __LINE__)
!       return
!    end if

!    pflag = 0
!    ! call MPI_COMM_RANK(comm_letkf, rk, ierr)
!    batch_cnt = 0

!    do i = 1, ny, cube_n

!       si = i
!       ei = i + cube_n - 1
!       if (si < 1)  si = 1
!       if (ei > ny) ei = ny

!       do j = 1, nx, cube_n

!          sj = j
!          ej = j + cube_n - 1
!          if (sj < 1)  sj = 1
!          if (ej > nx) ej = nx

!          batch_cnt = batch_cnt + 1
!          si_array(batch_cnt) = si
!          sj_array(batch_cnt) = sj
!          ei_array(batch_cnt) = ei
!          ej_array(batch_cnt) = ej


!          if((batch_cnt .eq. batch_num) .or. ((i + cube_n .gt. ny) .and. (j + cube_n .gt. nx))) then
! #if (DEBUG == 1)
!             call GPTLstart("Generate Yb matrix")
! #endif
!             call gen_yb_dis_batch(batch_cnt, sj_array, si_array, ej_array, ei_array, nobsl, yb, dis, rdiaginv, rloc, obslon, obslat, nnobs)

!             ! if (obs_order == .true.) then
!             !    ovars = obs_lc(0)%obs_data(1,0)%obs_nvar * obs_lc(0)%obs_data(1,0)%obs_nz

!             !    do bi = 1, batch_cnt

!             !       do oi = 1, nnobs(bi)-1
!             !          do oj = oi+1, nnobs(bi)
!             !             if ((obslat(oi,bi) > obslat(oj,bi)) .or. ((obslat(oi,bi) == obslat(oj,bi)) .and. obslon(oi,bi) > obslon(oj,bi))) then
      
!             !                r8tmp = obslat(oi,bi)
!             !                obslat(oi,bi) = obslat(oj,bi)
!             !                obslat(oj,bi) = r8tmp
!             !                r8tmp = obslon(oi,bi)
!             !                obslon(oi,bi) = obslon(oj,bi)
!             !                obslon(oj,bi) = r8tmp
      
!             !                do ok = 1, ovars
!             !                   r8tmp = dis((oi-1)*ovars+ok,bi)
!             !                   dis((oi-1)*ovars+ok,bi) = dis((oj-1)*ovars+ok,bi)
!             !                   dis((oj-1)*ovars+ok,bi) = r8tmp
!             !                   r8tmp = rdiaginv((oi-1)*ovars+ok,bi)
!             !                   rdiaginv((oi-1)*ovars+ok,bi) = rdiaginv((oj-1)*ovars+ok,bi)
!             !                   rdiaginv((oj-1)*ovars+ok,bi) = r8tmp
!             !                   r8tmp = rloc((oi-1)*ovars+ok,bi)
!             !                   rloc((oi-1)*ovars+ok,bi) = rloc((oj-1)*ovars+ok,bi)
!             !                   rloc((oj-1)*ovars+ok,bi) = r8tmp
!             !                   do ol = 1, ens
!             !                      r8tmp = yb(ol,(oi-1)*ovars+ok,bi)
!             !                      yb(ol,(oi-1)*ovars+ok,bi) = yb(ol,(oj-1)*ovars+ok,bi)
!             !                      yb(ol,(oj-1)*ovars+ok,bi) = r8tmp   
!             !                   end do
!             !                end do
!             !             end if
!             !          end do
!             !       end do
!             !    end do
   
!             ! end if

!             if (global_xst+si-1 == 1 .and. global_yst+sj-1 == 1) then
!                ! do bi = 1, batch_num
!                !    do oi = 1, nnobs(bi)
!                !       print *, "yb1debug_pos " , obslat(oi,bi), obslon(oi,bi)
!                !    end do
!                ! end do
!             end if


! #if (DEBUG == 1)
!             call GPTLstop("Generate Yb matrix")
! #endif

! #if (DEBUG == 1)
!             call GPTLstart("Letkf computation core")
! #endif
!             ! pflag = 0
!             !if ((pid == 0 .or. pid == 2) .and. i == 1 .and. j == 1) then
!             ! if (pid == 0 .and. i == 1 .and. j == 8) pflag = 1
! !             if (pid == 69 .and. i == 6 .and. j == 3) then
! !                 !pflag = 1
! !                 !print *, "id", pid, "ij", i, j, "nobsl:", nobsl

! !                 open(1, file="data.out", form="FORMATTED")
! !                 write(1, *) nobsl
! !                 write(1, *) ens
! !                 write(1, *) yb
! !                 write(1, *) dis
! !                 write(1, *) rdiaginv
! !                 write(1, *) rloc
! !                 !write(*, *) "yb"
! !                 !do debugi = 1, nobsl
! !                 !    do debugj = 1, ens
! !                 !        write(*, 668) yb(debugj, debugi)
! !                 !    end do
! !                 !    write(*, *) " "
! !                 !end do
! !                 !write (*, *) "dis"
! !                 !do debugi = 1, nobsl
! !                 !    write(*, 668) dis(debugi)
! !                 !end do
! !                 !write(*, *) "rdiaginv"
! !                 !do debugi = 1, nobsl
! !                 !    write(*, 668) rdiaginv(debugi)
! !                 !end do
! !                 !write(*, *) "rloc"
! !                 !do debugi = 1, nobsl
! !                 !    write(*, 668) rloc(debugi)
! !                 !end do
! !                 !write(*, *) " "
! ! 668 FORMAT(F8.4,$)
! !                 !print *, "yb", yb
! !                 !print *, "rdiaginv", rdiaginv
! !                 !print *, "rloc", rloc
! !                 !pflag = 1
! !             end if

! !             !if (pid == 46 .and. i == 1 .and. j == 1) then
! !             !    print *, "yb", yb
! !             !    print *, "rdiaginv", rdiaginv
! !             !    print *, "dis", dis
! !             !    print *, "rloc", rloc
! !             !end if
            

!             if (precision .ge. 52) then
!                ! if(rk==0) then
!                !     pflag = 1
!                ! else
!                !     pflag = 0
!                ! end if
!                !!! only once, yb will change after this call
!                call letkf_core_batch(batch_cnt, batch_large_matrix, MAX_OBS, ens, nobsl(1:batch_cnt), yb, rdiaginv(:,1:batch_cnt), dis(:,1:batch_cnt), rloc(:,1:batch_cnt), trans(:,:,1:batch_cnt), overline_w(:,1:batch_cnt), inflation_factor, pflag)
!             else
!                print "calling letkf_core_mpal is unsupported"
!                ! do batch_i = 1, batch_cnt
!                !    nobsl_tmp = nobsl(batch_i)
!                !    call letkf_core_mpal(ens, nobsl_tmp, yb(1: ens, 1: nobsl_tmp, batch_i), rdiaginv(1: nobsl_tmp, batch_i), &
!                !       dis(1: nobsl_tmp, batch_i), rloc(1: nobsl_tmp, batch_i), trans(:,:,batch_i), overline_w(:,batch_i), inflation_factor, pflag)
!                ! end do
!                ! call letkf_core_half_batch(batch_cnt, batch_large_matrix, MAX_OBS, ens, nobsl(1:batch_cnt), yb, rdiaginv(:,1:batch_cnt), dis(:,1:batch_cnt), rloc(:,1:batch_cnt), trans(:,:,1:batch_cnt), overline_w(:,1:batch_cnt), inflation_factor, pflag)
!             end if

! #if (DEBUG == 1)
!             do batch_i = 1, batch_cnt
!                do debugi = 1, ens
!                   do debugj = 1, ens
!                      if (isnan(trans(debugj, debugi, batch_i))) then
!                         print *, "pid", pid, i, j, "nan!!"
!                         !calc_again = .true.
!                         !goto 20
!                         call log_error("trans nan")
!                      end if
!                   end do
!                   if (isnan(overline_w(debugi, batch_i))) then
!                      print *, "pid", pid, i, j, "nan!!"
!                      !calc_again = .true.
!                      call log_error("overline_w nan ")
!                   end if
!                   !print *, "trans", trans
!                end do
!             end do
! #endif

! #if (DEBUG == 1)
!             call GPTLstop("Letkf computation core")
! #endif

! #if (DEBUG == 1)
!             call GPTLstart("Convert xb to xa")
! #endif
!             if (nobsl(1) .GT. 0) then
!                ! print *, "LETKF id=", pid,",si=", si_array(1), ",sj=", sj_array(1), ", trans:", trans(:, :, 1),", overline_w:", overline_w(:, 1)
!                ! print *, "xb pt=", xb(:,52:64,sj_array(1), si_array(1))
!                ! print *, "axb pt=", axb(52:64,sj_array(1), si_array(1))
!             endif
!             call xb_2_xa_batch(batch_cnt, si_array, ei_array, sj_array, ej_array, xb, axb, xa, axa, trans, overline_w)
! #if (DEBUG == 1)
!             call GPTLstop("Convert xb to xa")
! #endif
!             batch_cnt = 0
!          end if
!          !end do

!       end do
!    end do

!    avg_nobsl = nobsl_sum / nobsl_sum_cnt
!    call log_notice("avg_nobsl = "// to_str(avg_nobsl, 14, 20) // ", nobsl_sum_cnt = " // to_str(nobsl_sum_cnt) )

! end subroutine

#ifdef DIDA_SW
subroutine letkf_core_batch(batch, batch_large_matrix, MAX_OBS, nanals, nobsl, hxens, rdiaginv, dep, rloc, trans, &
                            overline_w, inflation_factor, pflag)

    implicit none
    external :: sw_evd
    integer, intent(in) :: batch
    logical, intent(in) :: batch_large_matrix
    integer, intent(in) :: MAX_OBS
    integer, intent(in) :: nanals
    integer, dimension(batch), intent(in) :: nobsl
    yb_type, dimension(nanals, MAX_OBS, batch), intent(inout) :: hxens
    yb_type, dimension(MAX_OBS, batch), intent(in) :: rdiaginv
    ayb_type, dimension(MAX_OBS, batch), intent(in) :: dep
    yb_type, dimension(MAX_OBS, batch), intent(in) :: rloc
    yb_type, dimension(nanals, nanals, batch), intent(out) :: trans
    yb_type, dimension(nanals, batch), intent(out) :: overline_w
    real(8), intent(in) :: inflation_factor
    integer, intent(in) :: pflag
    yb_type, allocatable, dimension(:, :, :) :: work1, eivec, pa, work2
    yb_type, allocatable, dimension(:, :) :: rrloc, eival
    yb_type :: rho
    integer :: i, j, batch_i, nob, nanal, ierr, eignums
    integer :: debugi, debugj

    integer :: ierrflag

    real(8) :: t1, t2

    logical::symmetric
    ! for acc tiling
    ! integer :: acc_tile
    ! integer :: get_tile

    !for dsyevr
    ! integer iwork(10*nanals),isuppz(2*nanals)
    ! yb_type vl,vu,work(70*nanals)
    integer, allocatable, dimension(:) :: iwork
    yb_type, allocatable, dimension(:) :: work
    integer :: lwork, liwork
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

#if (DEBUG == 1)
    call GPTLstart("allocate")
#endif
    allocate (iwork(liwork), work(lwork))
    allocate (work2(nanals, MAX_OBS, batch))
    allocate (eivec(nanals, nanals, batch), pa(nanals, nanals, batch))
    allocate (work1(nanals, nanals, batch), eival(nanals, batch), rrloc(MAX_OBS, batch))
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
    !acc_tile = get_tile(nobsl, nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(hxens(*,nob)) COPYOUT(hxens(*,nob)) COPYIN(rdiaginv,rloc,nobsl,nanals,acc_tile) COPYOUT(rrloc)
    do batch_i = 1, batch
        do nob = 1, nobsl(batch_i)
            rrloc(nob, batch_i) = rdiaginv(nob, batch_i)*rloc(nob, batch_i)! / nobsl
            rrloc(nob, batch_i) = sqrt(rrloc(nob, batch_i))
            hxens(1:nanals, nob, batch_i) = hxens(1:nanals, nob, batch_i)*rrloc(nob, batch_i)
        end do
    end do
#if (DEBUG == 1)
    call GPTLstop("work1")
#endif

    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
    ! do nanal=1,nanals
    !    hxens(nanal,1:nobsl) = hxens(nanal,1:nobsl) * rrloc(1:nobsl)
    ! end do

#if (DEBUG == 1)
    call GPTLstart("large gemm")
#endif
    do batch_i = 1, batch
        if (yb_size == kind(1.d0)) then
            call dgemm('n', 't', nanals, nanals, nobsl(batch_i), 1.d0, hxens(:, :, batch_i), nanals, &
                       hxens(:, :, batch_i), nanals, 0.d0, work1(:, :, batch_i), nanals)
        else
            call sgemm('n', 't', nanals, nanals, nobsl(batch_i), 1.e0, hxens(:, :, batch_i), nanals, &
                       hxens(:, :, batch_i), nanals, 0.e0, work1(:, :, batch_i), nanals)
        end if
    end do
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
    ! do batch_i = 1,batch
    !    symmetric = .true.
    !    write (*,*) "-----------------batch",batch_i,"-----------------"
    !    do i = 1, nanals
    !       do j = 1, nanals
    !          if(abs(work1(i,j,batch_i) - work1(j,i,batch_i)) > 1.0D-5) then
    !             symmetric = .false.
    !             go to 10
    !          end if
    !       end do
    !    end do
    !    10 write (*,*) "symmetric=",symmetric
    !    do i = 1, nanals
    !       do j = 1, nanals
    !          write (*,'(A, F15.8)',advance="no") " ", work1(i,j,batch_i)
    !       end do
    !       write (*,*) ""
    !    end do
    ! end do

    if (yb_size == kind(1.d0)) then
        ! do batch_i = 1, batch
        !    call dsyevd('V','L',nanals,work1(:,:,batch_i),nanals,eival(:,batch_i),work,size(work),iwork,size(iwork),ierr)
        !    if (ierr .ne. 0) then
        !       print *, "syev* failed, ierr=", ierr
        !    end if
        ! end do
        if (use_swevd) then
            ierrflag = batch
            call sw_evd('V', 'L', nanals, work1, nanals, eival, work, size(work), iwork, size(iwork), ierrflag, 1e-5, 400)
        else
            do batch_i = 1, batch
              call dsyevd_2stage('V', 'L', nanals, work1(:, :, batch_i), nanals, eival(:, batch_i), work, lwork, iwork, iwork, ierr)
                if (ierr .ne. 0) then
                    print *, "syev* failed, ierr=", ierr
                end if
            end do
        end if
        ! ierrflag = batch
        ! call sw_evd('V','L',nanals,work1,nanals,eival,work,size(work),iwork,size(iwork),ierrflag, 1e-5, 400)
        ! ! t1 = mpi_wtime()
        ! call dsyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
        !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
        ! t2 = mpi_wtime()
        ! if(pflag) then
        !    write(*,*)  "nanals=",nanals, " batch=",batch, " evd_time = " , (t2 - t1)*1e3, " ms"
        ! end if
    else
        do batch_i = 1, batch
            call ssyevd_2stage('V', 'L', nanals, work1(:, :, batch_i), nanals, eival(:, batch_i), work, lwork, iwork, iwork, ierr)
            if (ierr .ne. 0) then
                print *, "syev* failed, ierr=", ierr
            end if
        end do
        ! do batch_i = 1, batch
        !    call ssyevd('V','L',nanals,work1(:,:,batch_i),nanals,eival(:,batch_i),work,size(work),iwork,size(iwork),ierr)
        !    ! call ssyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
        !    !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
        !    if (ierr .ne. 0) then
        !       print *, "syev* failed, ierr=", ierr
        !    end if
        ! end do
    end if
#if (DEBUG == 1)
    call GPTLstop("eig decomposition")
#endif

#if (DEBUG == 1)
    call GPTLstart("update eival")
#endif
    do batch_i = 1, batch
        rho = 1
        !if (eival(nanals) > nanals-1) rho = (nanals - 1) / eival(nanals)
        do nanal = 1, nanals
            eival(nanal, batch_i) = eival(nanal, batch_i)*rho + real(nanals - 1, 8)/inflation_factor
            !if (eival(nanal) > 2*real(nanals-1, 8)/inflation_factor) eival(nanal) = 2*real(nanals-1, 8)/inflation_factor
        end do
    end do
#if (DEBUG == 1)
    call GPTLstop("update eival")
#endif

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
    !acc_tile = get_tile(nanals, 2*nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(eival(j),nanals,acc_tile) COPY(work1(*,j)) COPYOUT(eivec(*,j))
    do batch_i = 1, batch
        do j = 1, nanals
            do i = 1, nanals
                eivec(i, j, batch_i) = work1(i, j, batch_i)
                work1(i, j, batch_i) = work1(i, j, batch_i)/eival(j, batch_i)
            end do
        end do
    end do
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
#if (DEBUG == 1)
    call GPTLstop("pa")
#endif

#if (DEBUG == 1)
    call GPTLstart("small gemm")
#endif
    do batch_i = 1, batch
        if (yb_size == kind(1.d0)) then
            call dgemm('n', 't', nanals, nanals, nanals, 1.d0, work1(:, :, batch_i), nanals, eivec(:, :, batch_i), &
                       nanals, 0.d0, pa(:, :, batch_i), nanals)
        else
            call sgemm('n', 't', nanals, nanals, nanals, 1.e0, work1(:, :, batch_i), nanals, eivec(:, :, batch_i), &
                       nanals, 0.e0, pa(:, :, batch_i), nanals)
        end if
    end do
#if (DEBUG == 1)
    call GPTLstop("small gemm")
#endif

#if (DEBUG == 1)
    call GPTLstart("convert")
#endif
    ! convert hxens * Rinv^T from hxens * sqrt(Rinv)^T
    !acc_tile = get_tile(nobsl, nanals*yb_size)
    !$acc PARALLEL LOOP TILE(acc_tile) COPY(hxens(*, nob)) COPYIN(rrloc(nob),nobsl,nanals,acc_tile)
    do batch_i = 1, batch
        do nob = 1, nobsl(batch_i)
            hxens(1:nanals, nob, batch_i) = hxens(1:nanals, nob, batch_i)*rrloc(nob, batch_i)
        end do
    end do
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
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
    do batch_i = 1, batch
        if (yb_size == kind(1.d0)) then
            call dgemm('n', 'n', nanals, nobsl(batch_i), nanals, 1.d0, pa(:, :, batch_i), nanals, &
                       hxens(:, :, batch_i), nanals, 0.d0, work2(:, :, batch_i), nanals)
        else
            call sgemm('n', 'n', nanals, nobsl(batch_i), nanals, 1.e0, pa(:, :, batch_i), nanals, &
                       hxens(:, :, batch_i), nanals, 0.e0, work2(:, :, batch_i), nanals)
        end if
    end do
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
    do batch_i = 1, batch

        !acc_tile = get_tile(nanals,(2*nobsl+nanals)*yb_size)
        !$acc PARALLEL LOOP COPYIN(dep,nanals,nobsl) COPYOUT(overline_w(nanal)) SWAPIN(work2(dimension order:2,1)) ANNOTATE(ENTIRE(dep))
        ! do nanal=1,nanals
        !    overline_w(nanal,batch_i) = 0
        !    do nob=1,nobsl(batch_i)
        !       overline_w(nanal,batch_i) = overline_w(nanal,batch_i) + work2(nanal,nob,batch_i) * dep(nob,batch_i)
        !    end do
        ! end do
        !$acc END PARALLEL LOOP
        if (yb_size == kind(1.d0)) then
            call dgemv('N', nanals, nobsl, 1.d0, work2(:, :, batch_i), nanals, dep(:, batch_i), 1, 0.d0, overline_w(:, batch_i), 1)
        else
            call sgemv('N', nanals, nobsl, 1.e0, work2(:, :, batch_i), nanals, dep(:, batch_i), 1, 0.e0, overline_w(:, batch_i), 1)
        end if

        ! trans = sqrt[(m-1)Pa]
        !acc_tile = get_tile(nanals,2*nanals*yb_size)
        !$acc PARALLEL LOOP TILE(acc_tile) COPYIN(eival(j),eivec(*,j),nanals,acc_tile) COPYOUT(work1(*,j)) LOCAL(rho)
        do j = 1, nanals
            rho = sqrt(real(nanals - 1, 8)/eival(j, batch_i))
            do i = 1, nanals
                work1(i, j, batch_i) = eivec(i, j, batch_i)*rho
            end do
        end do
        !$acc END PARALLEL LOOP
        !$acc SCHEDYIELD
    end do
#if (DEBUG == 1)
    call GPTLstop("sqrt pa")
#endif

#if (DEBUG == 1)
    call GPTLstart("small gemm")
#endif
    do batch_i = 1, batch
        if (yb_size == kind(1.d0)) then
            call dgemm('n', 't', nanals, nanals, nanals, 1.d0, work1(:, :, batch_i), nanals, eivec(:, :, batch_i), &
                       nanals, 0.d0, trans(:, :, batch_i), nanals)
        else
            call sgemm('n', 't', nanals, nanals, nanals, 1.e0, work1(:, :, batch_i), nanals, eivec(:, :, batch_i), &
                       nanals, 0.e0, trans(:, :, batch_i), nanals)
        end if
    end do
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
    do batch_i = 1, batch
        do j = 1, nanals
            do i = 1, nanals
                trans(i, j, batch_i) = trans(i, j, batch_i) + overline_w(i, batch_i)
            end do
        end do
    end do
#if (DEBUG == 1)
    call GPTLstop("trans")
#endif

#if (DEBUG == 1)
    call GPTLstart("deallocate")
#endif
    !$acc END PARALLEL LOOP
    !$acc SCHEDYIELD
    deallocate (work2, eivec, pa, work1, rrloc, eival)
    deallocate (iwork, work)
#if (DEBUG == 1)
    call GPTLstop("deallocate")
#endif
    return
end subroutine letkf_core_batch

function get_tile(tasks, cpy_length)

    implicit none

    integer, intent(in) :: tasks, cpy_length

    integer :: get_tile

    integer :: cpes = 64

    get_tile = min((tasks + cpes - 1)/cpes, 131072/cpy_length)

    return

end function get_tile
#else
#ifdef DIDA_X86
subroutine letkf_core_batch(batch, batch_large_matrix, MAX_OBS, nanals, nobsl, hxens_in, rdiaginv, dep, rloc, trans, &
                            overline_w, inflation_factor, pflag)

    use flogger
    use string

    implicit none

#include "mkl_service.fi"

    integer, intent(in) :: batch
    logical, intent(in) :: batch_large_matrix
    integer, intent(in) :: MAX_OBS
    integer, intent(in) :: nanals
    integer, dimension(batch), intent(in) :: nobsl
    yb_type, dimension(nanals, MAX_OBS, batch), intent(in) :: hxens_in
    real(8), dimension(MAX_OBS, batch), intent(in) :: rdiaginv
    ayb_type, dimension(MAX_OBS, batch), intent(in) :: dep
    yb_type, dimension(MAX_OBS, batch), intent(in) :: rloc
    yb_type, dimension(nanals, nanals, batch), intent(out) :: trans
    yb_type, dimension(nanals, batch), intent(out) :: overline_w
    real(8), intent(in) :: inflation_factor
    integer, intent(in) :: pflag
    yb_type, allocatable, dimension(:, :, :) :: work1, eivec, pa, work2
    yb_type, allocatable, dimension(:, :) :: rrloc, eival
    yb_type :: rho
    integer :: i, j, batch_i, nob, nanal, ierr, lwork, eignums
    integer :: debugi, debugj
    real(8) :: sum_sig2, sum_inv_sig2

    yb_type, dimension(nanals, MAX_OBS, batch) :: hxens

    !for dsyevr
    ! integer iwork(10*nanals),isuppz(2*nanals)
    ! yb_type vl,vu,work(70*nanals)
    !for dsyevd
    integer iwork(5*nanals + 3)
    yb_type work(2*nanals*nanals + 6*nanals + 1)

    character(1), allocatable, dimension(:) :: transa_array
    character(1), allocatable, dimension(:) :: transb_array
    integer, allocatable, dimension(:) :: m_array, n_array, k_array
    integer, allocatable, dimension(:) :: lda_array, ldb_array, ldc_array
    real(8), allocatable, dimension(:) :: alpha_array, beta_array
    integer(8), allocatable, dimension(:) :: a_array, b_array, c_array
    integer, allocatable, dimension(:) :: group_size

    integer :: save_nt

    save_nt = mkl_set_num_threads_local(1)
    save_nt = mkl_set_num_threads_local(save_nt)

#if (DEBUG == 1)
    call GPTLstart("allocate")
#endif
    allocate (transa_array(batch), transb_array(batch))
    allocate (m_array(batch), n_array(batch), k_array(batch))
    allocate (lda_array(batch), ldb_array(batch), ldc_array(batch))
    allocate (alpha_array(batch), beta_array(batch))
    allocate (a_array(batch), b_array(batch), c_array(batch))
    allocate (group_size(batch))

    allocate (work2(nanals, MAX_OBS, batch))
    allocate (eivec(nanals, nanals, batch), pa(nanals, nanals, batch))
    allocate (work1(nanals, nanals, batch), eival(nanals, batch), rrloc(MAX_OBS, batch))
#if (DEBUG == 1)
    call GPTLstop("allocate")
#endif

    !yb_size = kind(hxens)

    ! hxens sqrt(Rinv)
    ! rrloc(1:nobsl) = rdiaginv(1:nobsl) * rloc(1:nobsl)
    ! rho = tiny(rrloc)
    ! where (rrloc < rho) rrloc = rho
    ! rrloc = sqrt(rrloc)

    ! TODO:
    ! print *, "Yb=", hxens_in(1:nanals, 1:nobsl(1),1)

    ! work1 = hdxb^T Rinv hdxb + (m-1) I
#if (DEBUG == 1)
    call GPTLstart("work1")
#endif
    do batch_i = 1, batch
        do nob = 1, nobsl(batch_i)
            ! rho = 0
            ! do nanal=1,nanals
            !    rho = rho + hxens(nanal, nob) * hxens(nanal, nob)
            ! end do
            ! if (rho == 0) rho = 1
            rrloc(nob, batch_i) = rdiaginv(nob, batch_i)*rloc(nob, batch_i)! / nobsl
            !rrloc(nob) = rdiaginv(nob) * rloc(nob) / rho
            rrloc(nob, batch_i) = sqrt(rrloc(nob, batch_i))
            hxens(1:nanals, nob, batch_i) = hxens_in(1:nanals, nob, batch_i)*rrloc(nob, batch_i)
            !if (pflag) write(*, *) hxens(:, nob), rdiaginv(nob), rloc(nob)
        end do
    end do

    ! TODO:
    ! print *, "nob=",nobsl(1)
    ! do nanal = 1, nanals
    !    print *, "y (nanal=",nanal,"):", hxens(nanal,1:64, 1)
    ! end do

    ! do nanal=1,nanals
    !    hxens(nanal,1:nobsl) = hxens(nanal,1:nobsl) * rrloc(1:nobsl)
    ! end do
#if (DEBUG == 1)
    call GPTLstop("work1")
#endif

    if (yb_size == kind(1.d0)) then
        alpha_array = [(1.d0, batch_i=1, batch)]
        beta_array = [(0.d0, batch_i=1, batch)]
    else
        alpha_array = [(1.e0, batch_i=1, batch)]
        beta_array = [(0.e0, batch_i=1, batch)]
    end if

#if (DEBUG == 1)
    call GPTLstart("large gemm")
#endif
    if (batch_large_matrix) then
        save_nt = mkl_set_num_threads_local(save_nt)

        transa_array = [('n', batch_i=1, batch)]
        transb_array = [('t', batch_i=1, batch)]
        m_array = [(nanals, batch_i=1, batch)]
        n_array = [(nanals, batch_i=1, batch)]
        k_array = nobsl(1:batch)
        a_array = [(LOC(hxens(:, :, batch_i)), batch_i=1, batch)]
        lda_array = [(nanals, batch_i=1, batch)]
        b_array = [(LOC(hxens(:, :, batch_i)), batch_i=1, batch)]
        ldb_array = [(nanals, batch_i=1, batch)]
        c_array = [(LOC(work1(:, :, batch_i)), batch_i=1, batch)]
        ldc_array = [(nanals, batch_i=1, batch)]
        group_size = [(1, batch_i=1, batch)]
        if (yb_size == kind(1.d0)) then
         call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
        else
         call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
        end if

        save_nt = mkl_set_num_threads_local(save_nt)
    else
        do batch_i = 1, batch
            if (yb_size == kind(1.d0)) then
                call dgemm('n', 't', nanals, nanals, nobsl(batch_i), 1.d0, hxens(:, :, batch_i), nanals, &
                           hxens(:, :, batch_i), nanals, 0.d0, work1(:, :, batch_i), nanals)
            else
                call sgemm('n', 't', nanals, nanals, nobsl(batch_i), 1.e0, hxens(:, :, batch_i), nanals, &
                           hxens(:, :, batch_i), nanals, 0.e0, work1(:, :, batch_i), nanals)
            end if
        end do
    end if
#if (DEBUG == 1)
    call GPTLstop("large gemm")
#endif

    !TODO:
    ! print *, "(R^-0.5*Yb)^T", hxens(1:nanals, 1:nobsl(1),1)
    ! print *, "evd mat=", work1(:,:,1)

    ! eig decomposition
#if (DEBUG == 1)
    call GPTLstart("eig decomposition")
#endif
    if (yb_size == kind(1.d0)) then
        do batch_i = 1, batch
          call dsyevd('V', 'L', nanals, work1(:, :, batch_i), nanals, eival(:, batch_i), work, size(work), iwork, size(iwork), ierr)
            ! call dsyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
            !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
            if (ierr .ne. 0) then
                ! call log_error("dsyev* failed, ierr=", to_str(ierr))
                print *, "dsyev* failed, ierr=", ierr
            end if
        end do
    else
        do batch_i = 1, batch
          call ssyevd('V', 'L', nanals, work1(:, :, batch_i), nanals, eival(:, batch_i), work, size(work), iwork, size(iwork), ierr)
            ! call ssyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
            !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
            if (ierr .ne. 0) then
                ! call log_error("ssyev* failed, ierr=", to_str(ierr))
                print *, "ssyev* failed, ierr=", ierr
            end if
        end do
    end if
#if (DEBUG == 1)
    call GPTLstop("eig decomposition")
#endif

    ! TODO:
    if (pflag .ne. 0) then
        print *, "eig=", eival(:, 1)
    end if

#if (DEBUG == 1)
    call GPTLstart("update eival")
#endif
    do batch_i = 1, batch
        rho = 1
        ! if (eival(nanals, batch_i) > nanals-1) rho = (nanals - 1) / eival(nanals,batch_i)
        do nanal = 1, nanals
            eival(nanal, batch_i) = eival(nanal, batch_i)*rho + real(nanals - 1, 8)/inflation_factor
            ! if (eival(nanal) > 2*real(nanals-1, 8)/inflation_factor) eival(nanal) = 2*real(nanals-1, 8)/inflation_factor
        end do
        !if (eival(nanals) > 50d0) call log_error("eival!!!")
    end do
#if (DEBUG == 1)
    call GPTLstop("update eival")
#endif

    ! TODO:
    ! if(pflag .ne. 0) then
    !    sum_sig2 = 0.0
    !    sum_inv_sig2 = 0.0
    !    do j=1,nanals
    !       sum_sig2 = sum_sig2 + eival(j, 1)*eival(j, 1)
    !       sum_inv_sig2 = sum_inv_sig2 + 1/(eival(j, 1)*eival(j, 1))
    !    end do
    !    print *, "cond_2(Pa)=", eival(nanals, 1) / eival(1, 1)
    !    print *, "cond_F(Pa)=", sqrt(sum_sig2*sum_inv_sig2)
    ! end if

    !TODO: eig
    ! print *, "eig + (k-1)=", eival(:, 1)

    ! pa = [ hdxb^T Rinv hdxb + (m-1) I ]inv
#if (DEBUG == 1)
    call GPTLstart("pa")
#endif
    do batch_i = 1, batch
        do j = 1, nanals
            do i = 1, nanals
                ! work1(i,j) = eivec(i,j) / eival(j)
                eivec(i, j, batch_i) = work1(i, j, batch_i)
                work1(i, j, batch_i) = work1(i, j, batch_i)/eival(j, batch_i)
            end do
        end do
    end do
#if (DEBUG == 1)
    call GPTLstop("pa")
#endif

#if (DEBUG == 1)
    call GPTLstart("small gemm")
#endif
    ! save_nt = mkl_set_num_threads_local( save_nt )
    transa_array(1) = 'n'
    transb_array(1) = 't'
    m_array(1) = nanals
    n_array(1) = nanals
    k_array(1) = nanals
    a_array = [(LOC(work1(:, :, batch_i)), batch_i=1, batch)]
    lda_array(1) = nanals
    b_array = [(LOC(eivec(:, :, batch_i)), batch_i=1, batch)]
    ldb_array(1) = nanals
    c_array = [(LOC(pa(:, :, batch_i)), batch_i=1, batch)]
    ldc_array(1) = nanals
    group_size(1) = batch
    if (yb_size == kind(1.d0)) then
      call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, 1, group_size)
    else
      call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, 1, group_size)
    end if
    ! save_nt = mkl_set_num_threads_local( save_nt )
#if (DEBUG == 1)
    call GPTLstop("small gemm")
#endif

    ! convert hxens * Rinv^T from hxens * sqrt(Rinv)^T
#if (DEBUG == 1)
    call GPTLstart("convert")
#endif
    do batch_i = 1, batch
        do nob = 1, nobsl(batch_i)
            hxens(1:nanals, nob, batch_i) = hxens(1:nanals, nob, batch_i)*rrloc(nob, batch_i)
        end do
    end do
#if (DEBUG == 1)
    call GPTLstop("convert")
#endif

    ! do nanal=1,nanals
    !    hxens(nanal,1:nobsl) = hxens(nanal,1:nobsl) * rrloc(1:nobsl)
    ! end do

    ! if (pflag == 1) then
    !    write (*,*) 'print hxens: '
    !    do nob = 1, nob
    !       do nanal = 1, nanals
    !           write(*, 668) hxens(nanal, nob)
    !       end do
    !   end do
    ! end if

    ! Pa hdxb_rinv^T
#if (DEBUG == 1)
    call GPTLstart("medium gemm")
#endif
    if (batch_large_matrix) then
        save_nt = mkl_set_num_threads_local(save_nt)
        transa_array = [('n', batch_i=1, batch)]
        transb_array = [('n', batch_i=1, batch)]
        m_array = [(nanals, batch_i=1, batch)]
        n_array = nobsl(1:batch)
        k_array = [(nanals, batch_i=1, batch)]
        a_array = [(LOC(pa(:, :, batch_i)), batch_i=1, batch)]
        lda_array = [(nanals, batch_i=1, batch)]
        b_array = [(LOC(hxens(:, :, batch_i)), batch_i=1, batch)]
        ldb_array = [(nanals, batch_i=1, batch)]
        c_array = [(LOC(work2(:, :, batch_i)), batch_i=1, batch)]
        ldc_array = [(nanals, batch_i=1, batch)]
        group_size = [(1, batch_i=1, batch)]
        if (yb_size == kind(1.d0)) then
         call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
        else
         call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
        end if
        save_nt = mkl_set_num_threads_local(save_nt)
    else
        do batch_i = 1, batch
            if (yb_size == kind(1.d0)) then
                call dgemm('n', 'n', nanals, nobsl(batch_i), nanals, 1.d0, pa(:, :, batch_i), nanals, &
                           hxens(:, :, batch_i), nanals, 0.d0, work2(:, :, batch_i), nanals)
            else
                call sgemm('n', 'n', nanals, nobsl(batch_i), nanals, 1.e0, pa(:, :, batch_i), nanals, &
                           hxens(:, :, batch_i), nanals, 0.e0, work2(:, :, batch_i), nanals)
            end if
        end do
    end if
#if (DEBUG == 1)
    call GPTLstop("medium gemm")
#endif
    ! if (pflag == 1) then
    !    write (*,*) 'print work2: '
    !    do nob = 1, nobsl
    !       do nanal = 1, nanals
    !          write(*, 668) work2(nanal, nob)
    !       end do
    !    end do
    ! end if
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

#if (DEBUG == 1)
    call GPTLstart("sqrt pa")
#endif
    do batch_i = 1, batch

        overline_w(:, batch_i) = 0d0
        do nob = 1, nobsl(batch_i)
            do nanal = 1, nanals
                overline_w(nanal, batch_i) = overline_w(nanal, batch_i) + work2(nanal, nob, batch_i)*dep(nob, batch_i)
            end do
        end do

        ! trans = sqrt[(m-1)Pa]

        ! TODO:
        ! sum_sig2 = 0.0
        ! sum_inv_sig2 = 0.0
        do j = 1, nanals
            rho = sqrt(real(nanals - 1, 8)/eival(j, batch_i))
            ! sum_sig2 = sum_sig2 + rho*rho
            ! sum_inv_sig2 = sum_inv_sig2 + 1/(rho*rho)
            ! !TODO:
            ! print *, "rho(",j ,")=", rho
            do i = 1, nanals
                work1(i, j, batch_i) = eivec(i, j, batch_i)*rho
            end do
        end do
        ! if(pflag .ne. 0) then
        !    print *, "cond_2(W)=", sqrt( real(nanals-1, 8) / eival(1,batch_i) ) / sqrt( real(nanals-1, 8) / eival(nanals,batch_i) )
        !    print *, "cond_F(W)=", sqrt(sum_sig2*sum_inv_sig2)
        ! end if

        ! !TODO:
        ! print *, "work1=", work1(:,:,1)
        ! print *, "vec=", eivec(:,:,1)
    end do
#if (DEBUG == 1)
    call GPTLstop("sqrt pa")
#endif

#if (DEBUG == 1)
    call GPTLstart("small gemm")
#endif
    ! save_nt = mkl_set_num_threads_local( save_nt )
    transa_array(1) = 'n'
    transb_array(1) = 't'
    m_array(1) = nanals
    n_array(1) = nanals
    k_array(1) = nanals
    a_array = [(LOC(work1(:, :, batch_i)), batch_i=1, batch)]
    lda_array(1) = nanals
    b_array = [(LOC(eivec(:, :, batch_i)), batch_i=1, batch)]
    ldb_array(1) = nanals
    c_array = [(LOC(trans(:, :, batch_i)), batch_i=1, batch)]
    ldc_array(1) = nanals
    group_size(1) = batch
    if (yb_size == kind(1.d0)) then
      call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, 1, group_size)
    else
      call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, 1, group_size)
    end if
    ! save_nt = mkl_set_num_threads_local( save_nt )
#if (DEBUG == 1)
    call GPTLstop("small gemm")
#endif

    !TODO:
    ! print *, "pre trans=", trans
    ! print *, "vec=", eivec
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
    do batch_i = 1, batch
        do j = 1, nanals
            do i = 1, nanals
                trans(i, j, batch_i) = trans(i, j, batch_i) + overline_w(i, batch_i)
            end do
        end do
    end do
#if (DEBUG == 1)
    call GPTLstop("trans")
#endif

#if (DEBUG == 1)
    call GPTLstart("deallocate")
#endif
    deallocate (work2, eivec, pa, work1, rrloc, eival)
    deallocate (transa_array, transb_array)
    deallocate (m_array, n_array, k_array)
    deallocate (lda_array, ldb_array, ldc_array)
    deallocate (alpha_array, beta_array)
    deallocate (a_array, b_array, c_array)
    deallocate (group_size)
#if (DEBUG == 1)
    call GPTLstop("deallocate")
#endif

668 FORMAT(F10.3\)

    return
end subroutine letkf_core_batch
#endif
#endif
