! Letkf computation core

! nanals     : number of ensember members
! nobsl      : number of observations
! hxens      : transpose of Yb matrix
! rdiaginv   : observation error
! dep        : y_o - ayb
! rloc       : localization function
! trans      : W^a
! overline_w : overline w^a

#include "../../utils/da_config.inc"

#define DEBUG 1

subroutine letkf_core_batch(batch,batch_large_matrix,MAX_OBS,nanals,nobsl,hxens_in,rdiaginv,dep,rloc,trans,&
   overline_w,inflation_factor,pflag)

   use flogger
   use string

   implicit none

#include "mkl_service.fi"

   integer, intent(in ) :: batch
   logical, intent(in ) :: batch_large_matrix
   integer, intent(in ) :: MAX_OBS
   integer, intent(in ) :: nanals
   integer, dimension(batch               ),intent(in ) :: nobsl
   yb_type, dimension(nanals,MAX_OBS,batch),intent(in ) :: hxens_in
   real(8), dimension(MAX_OBS,batch       ),intent(in ) :: rdiaginv
   ayb_type,dimension(MAX_OBS,batch       ),intent(in ) :: dep
   yb_type, dimension(MAX_OBS,batch       ),intent(in ) :: rloc
   yb_type,dimension(nanals,nanals,batch  ),intent(out) :: trans
   yb_type, dimension(nanals,batch)        ,intent(out) :: overline_w
   real(8), intent(in) :: inflation_factor
   integer, intent(in) :: pflag
   yb_type, allocatable, dimension(:,:,:) :: work1, eivec, pa, work2
   yb_type, allocatable, dimension(:,:) :: rrloc,eival
   yb_type :: rho
   integer :: i,j,batch_i,nob,nanal,ierr,lwork,eignums
   integer :: debugi, debugj
   real(8) :: sum_sig2, sum_inv_sig2

   yb_type, dimension(nanals,MAX_OBS,batch) :: hxens

   !for dsyevr
   ! integer iwork(10*nanals),isuppz(2*nanals)
   ! yb_type vl,vu,work(70*nanals)
   !for dsyevd
   integer iwork(5*nanals+3)
   yb_type work(2*nanals*nanals+6*nanals+1)

   character(1), allocatable, dimension(:) :: transa_array
   character(1), allocatable, dimension(:) :: transb_array
   integer, allocatable, dimension(:) :: m_array, n_array, k_array
   integer, allocatable, dimension(:) :: lda_array, ldb_array, ldc_array
   real(8), allocatable, dimension(:) :: alpha_array, beta_array
   integer(8), allocatable, dimension(:) :: a_array, b_array, c_array
   integer, allocatable, dimension(:) :: group_size

   integer :: save_nt

   save_nt = mkl_set_num_threads_local( 1 )
   save_nt = mkl_set_num_threads_local( save_nt )

#if (DEBUG == 1)
   call GPTLstart("allocate")
#endif
   allocate(transa_array(batch), transb_array(batch))
   allocate(m_array(batch), n_array(batch), k_array(batch))
   allocate(lda_array(batch), ldb_array(batch), ldc_array(batch))
   allocate(alpha_array(batch), beta_array(batch))
   allocate(a_array(batch), b_array(batch), c_array(batch))
   allocate(group_size(batch))

   allocate(work2(nanals,MAX_OBS,batch))
   allocate(eivec(nanals,nanals,batch),pa(nanals,nanals,batch))
   allocate(work1(nanals,nanals,batch),eival(nanals,batch),rrloc(MAX_OBS,batch))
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
      do nob=1, nobsl(batch_i)
         ! rho = 0
         ! do nanal=1,nanals
         !    rho = rho + hxens(nanal, nob) * hxens(nanal, nob)
         ! end do
         ! if (rho == 0) rho = 1
         rrloc(nob, batch_i) = rdiaginv(nob, batch_i) * rloc(nob, batch_i)! / nobsl
         !rrloc(nob) = rdiaginv(nob) * rloc(nob) / rho
         rrloc(nob, batch_i) = sqrt(rrloc(nob, batch_i))
         hxens(1:nanals,nob, batch_i) = hxens_in(1:nanals,nob, batch_i) * rrloc(nob, batch_i)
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

   if(yb_size == kind(1.d0)) then
      alpha_array = [(1.d0, batch_i = 1, batch)]
      beta_array = [(0.d0, batch_i = 1, batch)]
   else
      alpha_array = [(1.e0, batch_i = 1, batch)]
      beta_array = [(0.e0, batch_i = 1, batch)]
   end if


#if (DEBUG == 1)
   call GPTLstart("large gemm")
#endif
   if(batch_large_matrix) then
      save_nt = mkl_set_num_threads_local( save_nt )

      transa_array = [('n', batch_i = 1, batch)]
      transb_array = [('t', batch_i = 1, batch)]
      m_array = [(nanals, batch_i = 1, batch)]
      n_array = [(nanals, batch_i = 1, batch)]
      k_array = nobsl(1:batch)
      a_array = [(LOC(hxens(:,:,batch_i)), batch_i = 1, batch)]
      lda_array = [(nanals, batch_i = 1, batch)]
      b_array = [(LOC(hxens(:,:,batch_i)), batch_i = 1, batch)]
      ldb_array = [(nanals, batch_i = 1, batch)]
      c_array = [(LOC(work1(:,:,batch_i)), batch_i = 1, batch)]
      ldc_array = [(nanals, batch_i = 1, batch)]
      group_size = [(1, batch_i = 1, batch)]
      if(yb_size == kind(1.d0)) then
         call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
      else
         call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
      end if

      save_nt = mkl_set_num_threads_local( save_nt )
   else
      do batch_i = 1, batch
         if(yb_size == kind(1.d0)) then
            call dgemm('n','t',nanals,nanals,nobsl(batch_i),1.d0,hxens(:,:,batch_i),nanals, &
               hxens(:,:,batch_i),nanals,0.d0,work1(:,:,batch_i),nanals)
         else
            call sgemm('n','t',nanals,nanals,nobsl(batch_i),1.e0,hxens(:,:,batch_i),nanals, &
               hxens(:,:,batch_i),nanals,0.e0,work1(:,:,batch_i),nanals)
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
   if(yb_size == kind(1.d0)) then
      do batch_i = 1, batch
         call dsyevd('V','L',nanals,work1(:,:,batch_i),nanals,eival(:,batch_i),work,size(work),iwork,size(iwork),ierr)
         ! call dsyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
         !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
         if (ierr .ne. 0) then
            ! call log_error("dsyev* failed, ierr=", to_str(ierr))
            print *, "dsyev* failed, ierr=", ierr
         end if
      end do
   else
      do batch_i = 1, batch
         call ssyevd('V','L',nanals,work1(:,:,batch_i),nanals,eival(:,batch_i),work,size(work),iwork,size(iwork),ierr)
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
   if(pflag .ne. 0) then
      print *, "eig=", eival(:, 1)
   end if

#if (DEBUG == 1)
   call GPTLstart("update eival")
#endif
   do batch_i = 1, batch
      rho = 1
      ! if (eival(nanals, batch_i) > nanals-1) rho = (nanals - 1) / eival(nanals,batch_i)
      do nanal = 1, nanals
         eival(nanal,batch_i) = eival(nanal,batch_i) * rho + real(nanals-1, 8) / inflation_factor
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
      do j=1,nanals
         do i=1,nanals
            ! work1(i,j) = eivec(i,j) / eival(j)
            eivec(i, j, batch_i) = work1(i, j,batch_i)
            work1(i,j, batch_i) = work1(i,j,batch_i) / eival(j,batch_i)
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
   a_array = [(LOC(work1(:,:,batch_i)), batch_i = 1, batch)]
   lda_array(1) = nanals
   b_array = [(LOC(eivec(:,:,batch_i)), batch_i = 1, batch)]
   ldb_array(1) = nanals
   c_array = [(LOC(pa(:,:,batch_i)), batch_i = 1, batch)]
   ldc_array(1) = nanals
   group_size(1) = batch
   if(yb_size == kind(1.d0)) then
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
      do nob=1,nobsl(batch_i)
         hxens(1:nanals,nob,batch_i) = hxens(1:nanals,nob,batch_i) * rrloc(nob,batch_i)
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
   if(batch_large_matrix) then
      save_nt = mkl_set_num_threads_local( save_nt )
      transa_array = [('n', batch_i = 1, batch)]
      transb_array = [('n', batch_i = 1, batch)]
      m_array = [(nanals, batch_i = 1, batch)]
      n_array = nobsl(1:batch)
      k_array = [(nanals, batch_i = 1, batch)]
      a_array = [(LOC(pa(:,:,batch_i)), batch_i = 1, batch)]
      lda_array = [(nanals, batch_i = 1, batch)]
      b_array = [(LOC(hxens(:,:,batch_i)), batch_i = 1, batch)]
      ldb_array = [(nanals, batch_i = 1, batch)]
      c_array = [(LOC(work2(:,:,batch_i)), batch_i = 1, batch)]
      ldc_array = [(nanals, batch_i = 1, batch)]
      group_size = [(1, batch_i = 1, batch)]
      if(yb_size == kind(1.d0)) then
         call dgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
      else
         call sgemm_batch(transa_array, transb_array, m_array, n_array, k_array, alpha_array, a_array, lda_array, b_array, ldb_array, beta_array, c_array, ldc_array, batch, group_size)
      end if
      save_nt = mkl_set_num_threads_local( save_nt )
   else
      do batch_i = 1, batch
         if(yb_size == kind(1.d0)) then
            call dgemm('n','n',nanals,nobsl(batch_i),nanals,1.d0,pa(:,:,batch_i),nanals, &
               hxens(:,:,batch_i),nanals,0.d0,work2(:,:,batch_i),nanals)
         else
            call sgemm('n','n',nanals,nobsl(batch_i),nanals,1.e0,pa(:,:,batch_i),nanals, &
               hxens(:,:,batch_i),nanals,0.e0,work2(:,:,batch_i),nanals)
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

      overline_w(:,batch_i) = 0d0
      do nob=1,nobsl(batch_i)
         do nanal=1,nanals
            overline_w(nanal,batch_i) = overline_w(nanal,batch_i) + work2(nanal,nob,batch_i) * dep(nob,batch_i)
         end do
      end do

      ! trans = sqrt[(m-1)Pa]

      ! TODO:
      ! sum_sig2 = 0.0
      ! sum_inv_sig2 = 0.0
      do j=1,nanals
         rho = sqrt( real(nanals-1, 8) / eival(j,batch_i) )
         ! sum_sig2 = sum_sig2 + rho*rho
         ! sum_inv_sig2 = sum_inv_sig2 + 1/(rho*rho)
         ! !TODO:
         ! print *, "rho(",j ,")=", rho
         do i=1,nanals
            work1(i,j,batch_i) = eivec(i,j,batch_i) * rho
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
   a_array = [(LOC(work1(:,:,batch_i)), batch_i = 1, batch)]
   lda_array(1) = nanals
   b_array = [(LOC(eivec(:,:,batch_i)), batch_i = 1, batch)]
   ldb_array(1) = nanals
   c_array = [(LOC(trans(:,:,batch_i)), batch_i = 1, batch)]
   ldc_array(1) = nanals
   group_size(1) = batch
   if(yb_size == kind(1.d0)) then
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
      do j=1,nanals
         do i=1,nanals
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
   deallocate(work2,eivec,pa,work1,rrloc,eival)
   deallocate(transa_array, transb_array)
   deallocate(m_array, n_array, k_array)
   deallocate(lda_array, ldb_array, ldc_array)
   deallocate(alpha_array, beta_array)
   deallocate(a_array, b_array, c_array)
   deallocate(group_size)
#if (DEBUG == 1)
   call GPTLstop("deallocate")
#endif

668 FORMAT(F10.3\)

   return
end subroutine letkf_core_batch

subroutine letkf_core(nanals,nobsl,hxens_in,rdiaginv,dep,rloc,trans,overline_w,inflation_factor,pflag,works_out)
   use mpi
   USE omp_lib

   implicit none
   ! external :: sw_evd
   integer, intent(in ) :: nanals
   integer, intent(in ) :: nobsl
   yb_type, dimension(nanals,nobsl ),intent(in) :: hxens_in
   real(8), dimension(nobsl        ),intent(in ) :: rdiaginv
   ayb_type,dimension(nobsl        ),intent(in ) :: dep
   yb_type, dimension(nobsl        ),intent(in ) :: rloc
   yb_type,dimension(nanals,nanals),intent(out) :: trans
   yb_type, dimension(nanals)       ,intent(out) :: overline_w
   real(8), intent(in) :: inflation_factor
   logical, intent(in) :: pflag
   yb_type,dimension(nanals,nanals),intent(out) :: works_out
   !real(8), intent(in) :: trans_rate
   yb_type, allocatable, dimension(:,:) :: hxens, work1, eivec, pa, work2
   yb_type, allocatable, dimension(:) :: rrloc,eival
   yb_type :: rho
   yb_type :: min_eigval
   yb_type :: debug_tmp
   integer :: i,j,nob,nanal,ierr,lwork,eignums
   integer :: ierrflag
   real*8  :: t1,t2
   real(8) :: sum_sig2, sum_inv_sig2

   ! ! for acc tiling
   ! integer :: acc_tile
   ! integer :: get_tile

   !for dsyevr
   ! integer iwork(10*nanals),isuppz(2*nanals)
   ! yb_type vl,vu,work(70*nanals)

   !for dsyevd
   integer iwork(5*nanals+3)
   yb_type work(2*nanals*nanals+6*nanals+1)

#if (DEBUG == 1)
   call GPTLstart("allocate")
#endif
   allocate(hxens(nanals,nobsl),work2(nanals,nobsl))
   allocate(eivec(nanals,nanals),pa(nanals,nanals))
   allocate(work1(nanals,nanals),eival(nanals),rrloc(nobsl))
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
   ! acc_tile = get_tile(nobsl, nanals*yb_size)
   !$ACC PARALLEL LOOP TILE(acc_tile) COPYIN(hxens_in(*,nob)) COPYOUT(hxens(*,nob)) COPYIN(rdiaginv,rloc,nobsl,nanals,acc_tile) COPYOUT(rrloc)
   ! TODO:

   !$OMP PARALLEL DO
   do nob=1,nobsl
      ! rho = 0
      ! do nanal = 1, nanals
      !   rho = rho + hxens(nanal, nob) * hxens(nanal, nob)
      ! end do
      ! if (rho > 0) then
      !   rrloc(nob) = 1 / rho * rloc(nob)
      ! else
      !   rrloc(nob) = 0
      ! end if
      rrloc(nob) = rdiaginv(nob) * rloc(nob)
      rrloc(nob) = sqrt(rrloc(nob))! / 15
      !if (pflag) print *, "rrloc hxens", rrloc(nob), hxens(1:nanals,nob)
      hxens(1:nanals,nob) = hxens_in(1:nanals,nob) * rrloc(nob)
   end do
   !$OMP END PARALLEL DO
#if (DEBUG == 1)
   call GPTLstop("work1")
#endif

   !$ACC END PARALLEL LOOP
   !$ACC SCHEDYIELD
   ! do nanal=1,nanals
   !    hxens(nanal,1:nobsl) = hxens(nanal,1:nobsl) * rrloc(1:nobsl)
   ! end do

#if (DEBUG == 1)
   call GPTLstart("large gemm")
#endif
   if(yb_size == kind(1.d0)) then
      call dgemm('n','t',nanals,nanals,nobsl,1.d0,hxens,nanals, &
         hxens,nanals,0.d0,work1,nanals)
   else
      call sgemm('n','t',nanals,nanals,nobsl,1.e0,hxens,nanals, &
         hxens,nanals,0.e0,work1,nanals)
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

   if(yb_size == kind(1.d0)) then
      !   t1 = mpi_wtime()
      ! ierrflag = 1
      ! call sw_evd('V','L',nanals,work1,nanals,eival,work,size(work),iwork,size(iwork),ierrflag)
      call dsyevd('V','L',nanals,work1,nanals,eival,work,size(work),iwork,size(iwork),ierr)
      ! call dsyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
      !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
      !   t2 = mpi_wtime()

      !   write(*,*)  "evd_time = " , t2 - t1
   else
      call ssyevd('V','L',nanals,work1,nanals,eival,work,size(work),iwork,size(iwork),ierr)
      ! call ssyevr('V','A','L',nanals,work1,nanals,vl,vu,1,nanals,-1.d0,eignums,eival,eivec, &
      !             nanals,isuppz,work,size(work),iwork,size(iwork),ierr)
   end if
#if (DEBUG == 1)
   call GPTLstop("eig decomposition")
#endif

   ! TODO:
   if(pflag .ne. 0) then
      print *, "eig=", eival(:)
   end if

   if (ierr .ne. 0) then
      ! call log_error("dsyev* failed, ierr=", to_str(ierr))
      print *, "dsyev* failed, ierr=", ierr
   end if


#if (DEBUG == 1)
   call GPTLstart("update eival")
#endif
   do nanal=1,nanals
      !work1(nanal,nanal) = work1(nanal,nanal) + real(nanals-1, 8) / inflation_factor
      eival(nanal) = eival(nanal) + real(nanals-1, 8) / inflation_factor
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
   ! acc_tile = get_tile(nanals, 2*nanals*yb_size)
   !$ACC PARALLEL LOOP TILE(acc_tile) COPYIN(eival(j),nanals,acc_tile) COPY(work1(*,j)) COPYOUT(eivec(*,j))
   do j=1,nanals
      do i=1,nanals
         ! work1(i,j) = eivec(i,j) / eival(j)
         eivec(i, j) = work1(i, j)
         work1(i,j) = work1(i,j) / eival(j)
      end do
   end do
   !$ACC END PARALLEL LOOP
   !$ACC SCHEDYIELD
#if (DEBUG == 1)
   call GPTLstop("pa")
#endif

#if (DEBUG == 1)
   call GPTLstart("small gemm")
#endif
   if(yb_size == kind(1.d0)) then
      call dgemm('n','t',nanals,nanals,nanals,1.d0,work1,nanals,eivec,&
         nanals,0.d0,pa,nanals)
   else
      call sgemm('n','t',nanals,nanals,nanals,1.e0,work1,nanals,eivec,&
         nanals,0.e0,pa,nanals)
   end if
#if (DEBUG == 1)
   call GPTLstop("small gemm")
#endif

#if (DEBUG == 1)
   call GPTLstart("convert")
#endif
   ! convert hxens * Rinv^T from hxens * sqrt(Rinv)^T
   ! acc_tile = get_tile(nobsl, nanals*yb_size)
   !$ACC PARALLEL LOOP TILE(acc_tile) COPY(hxens(*, nob)) COPYIN(rrloc(nob),nobsl,nanals,acc_tile)
   
   !$omp parallel do
   do nob=1,nobsl
      hxens(1:nanals,nob) = hxens(1:nanals,nob) * rrloc(nob)
   end do
   !$omp end parallel do

   !$ACC END PARALLEL LOOP
   !$ACC SCHEDYIELD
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
   if(yb_size == kind(1.d0)) then
      call dgemm('n','n',nanals,nobsl,nanals,1.d0,pa,nanals,hxens,&
         nanals,0.d0,work2,nanals)
   else
      call sgemm('n','n',nanals,nobsl,nanals,1.e0,pa,nanals,hxens,&
         nanals,0.e0,work2,nanals)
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

   if(yb_size == kind(1.d0)) then
      call dgemv('N', nanals, nobsl, 1.d0, work2, nanals, dep, 1, 0.d0, overline_w, 1)
   else
      call sgemv('N', nanals, nobsl, 1.e0, work2, nanals, dep, 1, 0.e0, overline_w, 1)
   end if

   do j=1,nanals
      rho = sqrt( real(nanals-1, 8) / eival(j) )
      do i=1,nanals
         work1(i,j) = eivec(i,j) * rho
      end do
   end do

   ! TODO:
   ! do nanal=1,nanals
   !    overline_w(nanal) = 0
   !    do nob=1,nobsl
   !       overline_w(nanal) = overline_w(nanal) + work2(nanal,nob) * dep(nob)
   !    end do
   ! end do
   ! do j=1,nanals
   !    rho = sqrt( real(nanals-1, 8) / eival(j) )
   !    do i=1,nanals
   !       work1(i,j) = eivec(i,j) * rho
   !    end do
   ! end do

   ! ! trans = sqrt[(m-1)Pa]
   ! ! acc_tile = get_tile(nanals,2*nanals*yb_size)
   ! !$ACC PARALLEL LOOP TILE(acc_tile) COPYIN(eival(j),eivec(*,j),nanals,acc_tile) COPYOUT(work1(*,j)) LOCAL(rho)
   ! do j=1,nanals
   !    rho = sqrt( real(nanals-1, 8) / eival(j) )
   !    do i=1,nanals
   !       work1(i,j) = eivec(i,j) * rho
   !    end do
   ! end do
   ! !$ACC END PARALLEL LOOP
   ! !$ACC SCHEDYIELD

   ! sum_sig2 = 0.0
   ! sum_inv_sig2 = 0.0
   ! do j=1,nanals
   !    rho = sqrt( real(nanals-1, 8) / eival(j) )
   !    sum_sig2 = sum_sig2 + rho*rho
   !    sum_inv_sig2 = sum_inv_sig2 + 1/(rho*rho)
   !    do i=1,nanals
   !       work1(i,j) = eivec(i,j) * rho
   !    end do
   ! end do
   ! if(pflag .ne. 0) then
   !    print *, "cond_2(W)=", sqrt( real(nanals-1, 8) / eival(1) ) / sqrt( real(nanals-1, 8) / eival(nanals) ) 
   !    print *, "cond_F(W)=", sqrt(sum_sig2*sum_inv_sig2)
   ! end if

#if (DEBUG == 1)
   call GPTLstop("sqrt pa")
#endif

#if (DEBUG == 1)
   call GPTLstart("small gemm")
#endif
   if(yb_size == kind(1.d0)) then
      call dgemm('n','t',nanals,nanals,nanals,1.d0,work1,nanals,eivec,&
      & nanals,0.d0,trans,nanals)
   else
      call sgemm('n','t',nanals,nanals,nanals,1.e0,work1,nanals,eivec,&
      & nanals,0.e0,trans,nanals)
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
   ! acc_tile = get_tile(nanals,2*nanals*yb_size)
   !$ACC PARALLEL LOOP TILE(acc_tile) COPY(trans(*,j)) COPYIN(overline_w,nanals,acc_tile) ANNOTATE(ENTIRE(overline_w))
   do j=1,nanals
      do i=1,nanals
         !debug_tmp = trans(i,j)
         trans(i,j) = trans(i,j) + overline_w(i)
         !if (isnan(trans(i,j))) print *, "[i,j] = " , i, j, " old trans = " , debug_tmp , " overline = " , overline_w(i) , "new trans = " , trans(i,j)
         !if (i == j) trans(i,j) = trans(i,j) + (1 - trans_rate)
      end do
   end do
#if (DEBUG == 1)
   call GPTLstop("trans")
#endif

#if (DEBUG == 1)
   call GPTLstart("deallocate")
#endif
   !$ACC END PARALLEL LOOP
   !$ACC SCHEDYIELD
   deallocate(hxens,work2,eivec,pa,work1,rrloc,eival)
#if (DEBUG == 1)
   call GPTLstop("deallocate")
#endif

   return
end subroutine letkf_core

! function get_tile(tasks, cpy_length)

!   implicit none

!   integer, intent(in) :: tasks, cpy_length

!   integer :: get_tile

!   integer :: cpes = 64

!   get_tile = min((tasks + cpes - 1) / cpes, 131072/cpy_length)

!   return

! end function get_tile
