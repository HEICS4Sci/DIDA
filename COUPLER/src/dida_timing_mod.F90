module dida_timing_mod
  use mpi
  use coupler_log
  use string
  use coupler_config, only: DIDA_verbose
  implicit none
  private

  public :: dida_timing_init, begin_log_and_timing, end_log_and_timing, dida_timing_print_summary

  ! ============ DA-side Timing IDs (module_da_coupler.F90) ============
  integer, parameter, public :: TID_DAFATM_COUPLING_INIT  = 1
  integer, parameter, public :: TID_GBAR_BEFORE_INIT      = 2
  integer, parameter, public :: TID_LETKF_INIT_MEMBERS    = 3
  integer, parameter, public :: TID_LETKF_CYCLE           = 4
  integer, parameter, public :: TID_EXTRACT_AND_FILL_HALO = 5
  integer, parameter, public :: TID_RUN_DA_PARALLEL       = 6
  integer, parameter, public :: TID_LETKF_FILL_TO_SVR     = 7
  integer, parameter, public :: TID_LETKF_SEND_TO_NN      = 8
  integer, parameter, public :: TID_LETKF_RECV_FROM_NN    = 9
  integer, parameter, public :: TID_LETKF_OUTPUT          = 10
  integer, parameter, public :: TID_SAVE_CHECKPOINT        = 11
  integer, parameter, public :: TID_GENERATE_MEMBERS       = 12

  ! ============ DRIVE-level Timing IDs (dida_drive.F90) ============
  integer, parameter, public :: TID_INIT_DA_PARALLEL      = 13
  integer, parameter, public :: TID_INIT_DA_COUPLER       = 14
  integer, parameter, public :: TID_DAFATM_COUPLING       = 15
  integer, parameter, public :: TID_NN_INIT_DRV           = 16
  integer, parameter, public :: TID_NN_RUN_DRV            = 17
  integer, parameter, public :: TID_NN_FINAL_DRV          = 18

  ! ============ NN-side Timing IDs (module_nn_coupler.F90) ============
  integer, parameter, public :: TID_NN_GLOBAL_SYNC        = 19
  integer, parameter, public :: TID_NN_INIT_MEMBERS       = 20
  integer, parameter, public :: TID_NN_RECV_FROM_LETKF    = 21
  integer, parameter, public :: TID_NN_PREDICT            = 22
  integer, parameter, public :: TID_NN_SEND_TO_LETKF      = 23
  integer, parameter, public :: TID_LBAR_AFTER_DA          = 24
  integer, parameter, public :: TID_GBAR_BEFORE_SEND       = 25
  integer, parameter, public :: TID_GBAR_BEFORE_RECV       = 26
  integer, parameter, public :: TID_LETKF_INIT_RECV       = 27
  integer, parameter, public :: TID_NN_INIT_SEND          = 28

  integer, parameter, public :: TID_MAX                    = 28

  integer, parameter :: MAX_CYCLES = 512

  character(len=32) :: tid_names(TID_MAX) = (/ &
    'dafatm_coupling_init            ', &
    'gbar_before_init                ', &
    'letkf_init_members              ', &
    'LETKF Cycle                     ', &
    'extract_da_vars_and_fill_halo   ', &
    'run_da_parallel                 ', &
    'letkf_fill_to_svr               ', &
    'LETKF->NN                       ', &
    'LETKF<-NN                       ', &
    'LETKF output                    ', &
    'save_checkpoint                 ', &
    'generate_members_main           ', &
    'init_da_parallel                ', &
    'init_da_coupler                 ', &
    'dafatm_coupling                 ', &
    'nn_init (drive)                 ', &
    'nn_run (drive)                  ', &
    'nn_final (drive)                ', &
    'NN global_sync                  ', &
    'nn_init_members                 ', &
    'NN<-LETKF                       ', &
    'nn_predict                      ', &
    'NN->LETKF                       ', &
    'lbar_after_da                   ', &
    'gbar_before_send                ', &
    'gbar_before_recv                ', &
    'letkf_init_members_recv         ', &
    'nn_init_members_send            ' /)

  double precision :: timing_buffer(TID_MAX, MAX_CYCLES)
  double precision :: timing_start(TID_MAX)
  integer          :: timing_count(TID_MAX)
  integer          :: my_rank
  logical          :: is_root
  character(len=8) :: component_name

contains

  subroutine dida_timing_init(rank, component)
    integer, intent(in) :: rank
    character(len=*), intent(in) :: component
    my_rank = rank
    is_root = (rank == 0)
    component_name = component
    timing_buffer = 0.0d0
    timing_start  = 0.0d0
    timing_count  = 0
  end subroutine dida_timing_init

  subroutine begin_log_and_timing(tid, cycle_str)
    integer, intent(in) :: tid
    character(len=*), intent(in), optional :: cycle_str
    character(len=256) :: msg

    timing_start(tid) = MPI_Wtime()

    if (.not. is_root .and. .not. DIDA_verbose) return

    if (present(cycle_str)) then
      msg = "BEGIN: "//trim(tid_names(tid))//", Cycle "//trim(cycle_str)
    else
      msg = "BEGIN: "//trim(tid_names(tid))
    end if

    if (is_root) then
      call log_notice_root(trim(msg))
    else
      call log_notice(trim(msg))
    end if
  end subroutine begin_log_and_timing

  subroutine end_log_and_timing(tid, cycle_str)
    integer, intent(in) :: tid
    character(len=*), intent(in), optional :: cycle_str
    double precision :: elapsed
    character(len=256) :: msg
    integer :: cnt

    elapsed = MPI_Wtime() - timing_start(tid)

    timing_count(tid) = timing_count(tid) + 1
    cnt = timing_count(tid)
    if (cnt <= MAX_CYCLES) then
      timing_buffer(tid, cnt) = elapsed
    end if

    if (.not. is_root .and. .not. DIDA_verbose) return

    if (present(cycle_str)) then
      msg = "END: "//trim(tid_names(tid))//", Cycle "//trim(cycle_str)// &
            " ("//to_str(elapsed, 4)//"s)"
    else
      msg = "END: "//trim(tid_names(tid))// &
            " ("//to_str(elapsed, 4)//"s)"
    end if

    if (is_root) then
      call log_notice_root(trim(msg))
    else
      call log_notice(trim(msg))
    end if
  end subroutine end_log_and_timing

  subroutine dida_timing_print_summary()
    integer :: i, j, n, cnt
    double precision :: total, avg
    character(len=4096) :: buf
    character(len=256) :: line

    cnt = 0
    buf = "======== DIDA Timing Summary ["//trim(component_name)//"] (rank "//to_str(my_rank)//") ========"
    do i = 1, TID_MAX
      n = timing_count(i)
      if (n == 0) cycle
      cnt = cnt + 1
      total = 0.0d0
      do j = 1, min(n, MAX_CYCLES)
        total = total + timing_buffer(i, j)
      end do
      avg = total / min(n, MAX_CYCLES)
      line = char(10)//"  "//trim(tid_names(i))//": calls="//to_str(n)// &
             ", total="//to_str(total, 4)//"s"// &
             ", avg="//to_str(avg, 4)//"s"
      buf = trim(buf)//trim(line)
    end do
    buf = trim(buf)//char(10)//"===================================================="

    if (cnt == 0) return

    if (is_root) then
      call log_notice_root(trim(buf))
    else if (DIDA_verbose) then
      call log_notice(trim(buf))
    end if
  end subroutine dida_timing_print_summary

end module dida_timing_mod
