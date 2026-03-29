! LETKF core 工作区：在 letkf_init 中一次性分配，letkf_core 内不再 allocate
! 观测维与 letkf_run 共用 letkf_max_obs.inc 中的 MAX_OBS
module letkf_workspace_mod
#include "../../../prec_config.inc"
#include "letkf_max_obs.inc"
#ifdef DIDA_KP
  use dida_hbm_pool_mod, only: dida_hbm_pool_init_from_env, dida_hbm_pool_get_stats, &
    DIDA_HBM_INIT_OK, DIDA_HBM_INIT_SKIP, DIDA_HBM_INIT_ERR
  use flogger, only: log_notice_root
  use iso_c_binding, only: c_int, c_size_t
#endif
  implicit none
  private

  public :: letkf_core_workspace_init
  public :: letkf_ws_hxens, letkf_ws_work1, letkf_ws_work2, letkf_ws_eivec, letkf_ws_pa
  public :: letkf_ws_rrloc, letkf_ws_eival
  public :: letkf_ws_work, letkf_ws_iwork

  yb_type, allocatable, dimension(:, :) :: letkf_ws_hxens
  yb_type, allocatable, dimension(:, :) :: letkf_ws_work1
  yb_type, allocatable, dimension(:, :) :: letkf_ws_work2
  yb_type, allocatable, dimension(:, :) :: letkf_ws_eivec
  yb_type, allocatable, dimension(:, :) :: letkf_ws_pa
  yb_type, allocatable, dimension(:) :: letkf_ws_rrloc
  yb_type, allocatable, dimension(:) :: letkf_ws_eival
  yb_type, allocatable, dimension(:) :: letkf_ws_work
  integer, allocatable, dimension(:) :: letkf_ws_iwork

contains

  subroutine letkf_core_workspace_init(nanals)
    integer, intent(in) :: nanals
    integer :: liwork, lwork
#ifdef DIDA_SW
    external :: get_dsytrd_2stage_lwork
#endif

    if (nanals <= 0) return

    if (allocated(letkf_ws_hxens)) then
      deallocate (letkf_ws_hxens, letkf_ws_work2, letkf_ws_work1, letkf_ws_eivec, letkf_ws_pa)
      deallocate (letkf_ws_rrloc, letkf_ws_eival)
      deallocate (letkf_ws_work, letkf_ws_iwork)
    end if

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
#else
    liwork = 5*nanals + 3
    lwork = 2*nanals*nanals + 6*nanals + 1
#endif

    allocate (letkf_ws_hxens(nanals, MAX_OBS))
    allocate (letkf_ws_work2(nanals, MAX_OBS))
    allocate (letkf_ws_work1(nanals, nanals), letkf_ws_eivec(nanals, nanals), letkf_ws_pa(nanals, nanals))
    allocate (letkf_ws_rrloc(MAX_OBS))
    allocate (letkf_ws_eival(nanals))
    allocate (letkf_ws_work(lwork))
    allocate (letkf_ws_iwork(liwork))

#ifdef DIDA_KP
    block
      integer(c_int) :: ihbm_dida
      integer(c_size_t) :: hbm_used, hbm_cap, hbm_peak, hbm_nall
      real(8) :: gbc, gbu, gbp
      integer(8) :: na
      character(len=512) :: msg

      ihbm_dida = dida_hbm_pool_init_from_env()
      if (ihbm_dida == DIDA_HBM_INIT_OK) then
        call dida_hbm_pool_get_stats(hbm_used, hbm_cap, hbm_peak, hbm_nall)
        gbc = real(hbm_cap, kind=8)/(1024.d0**3)
        gbu = real(hbm_used, kind=8)/(1024.d0**3)
        gbp = real(hbm_peak, kind=8)/(1024.d0**3)
        na = int(hbm_nall, kind=8)
        write (msg, '(A,F0.4,A,F0.4,A,F0.4,A,I0)') &
          '[dida_hbm_pool] KP: pool active capacity_GiB=', gbc, ' used_GiB=', gbu, ' peak_GiB=', gbp, ' n_allocs=', na
        call log_notice_root(trim(msg))
      else if (ihbm_dida == DIDA_HBM_INIT_SKIP) then
        call log_notice_root('[dida_hbm_pool] KP: DIDA_HBM_SIZE_GB unset or invalid, pool skipped')
      else if (ihbm_dida == DIDA_HBM_INIT_ERR) then
        call log_notice_root('[dida_hbm_pool] KP: mmap/init failed (see stderr)')
      end if
    end block
#endif
  end subroutine letkf_core_workspace_init

end module letkf_workspace_mod
