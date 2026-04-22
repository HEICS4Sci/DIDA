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
  integer, parameter, public :: TID_NN_COMM_INIT         = 29
  integer, parameter, public :: TID_NN_MODEL_INIT       = 30
  integer, parameter, public :: TID_LOAD_CHECKPOINT    = 31
  integer, parameter, public :: TID_LBAR_IN_COMM_OBS    = 32
  ! LETKF comm_obs_data (letkf_obs.F90) — GPTL-aligned sections
  integer, parameter, public :: TID_COMM_OBS_NUM_MPI    = 33
  integer, parameter, public :: TID_COMM_OBS_ALLOCATE   = 34
  integer, parameter, public :: TID_COMM_OBS_DATA_MPI   = 35
  integer, parameter, public :: TID_COMM_OBS_QSORT     = 36

  integer, parameter, public :: TID_MAX                    = 36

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
    'nn_init_members_send            ', &
    'nn_comm_init                    ', &
    'nn_model_init                   ', &
    'load_checkpoint                 ', &
    'barrier_in_comm_obs_data        ', &
    'comm_obs_num_mpi                ', &
    'comm_obs_allocate               ', &
    'comm_obs_data_mpi               ', &
    'comm_obs_quicksort              ' /)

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
    call log_flush()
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
            " ["//to_str(elapsed, 2)//"s]"
    else
      msg = "END: "//trim(tid_names(tid))// &
            " ["//to_str(elapsed, 2)//"s]"
    end if

    if (is_root) then
      call log_notice_root(trim(msg))
    else
      call log_notice(trim(msg))
    end if
    call log_flush()
  end subroutine end_log_and_timing

  subroutine dida_timing_print_summary()
    ! 单行：固定宽 [名] + total/calls/avg/max/min + per:[各次耗时,...]；缓冲可容纳 MAX_CYCLES 与全部 TID
    integer, parameter :: NAME_COL_W = 36
    integer, parameter :: TIMING_LINE_LEN = max(8192, MAX_CYCLES * 24 + 512)
    integer, parameter :: TIMING_BUF_LEN = TID_MAX * TIMING_LINE_LEN + 2048

    integer :: i, j, n, cnt, m, pos, ln_raw, padn, nch, ls
    double precision :: total, avg, tmax, tmin, x
    character(len=TIMING_BUF_LEN) :: buf
    character(len=TIMING_LINE_LEN) :: line
    character(len=256) :: raw_name
    character(len=NAME_COL_W) :: name_col
    character(:), allocatable :: snum
    character(len=32) :: slab

    cnt = 0
    buf = char(10)//"======== DIDA Timing Summary ["//trim(component_name)//"] (rank "//to_str(my_rank)//") ========"
    do i = 1, TID_MAX
      n = timing_count(i)
      if (n == 0) cycle
      cnt = cnt + 1
      m = min(n, MAX_CYCLES)
      total = 0.0d0
      tmin = timing_buffer(i, 1)
      tmax = timing_buffer(i, 1)
      do j = 1, m
        x = timing_buffer(i, j)
        total = total + x
        tmin = min(tmin, x)
        tmax = max(tmax, x)
      end do
      avg = total / dble(m)

      ! 对齐的 [名称] 列（固定宽度 NAME_COL_W）
      raw_name = '['//trim(adjustl(tid_names(i)))//']'
      ln_raw = len_trim(raw_name)
      if (ln_raw > NAME_COL_W) then
        name_col = raw_name(1:NAME_COL_W)
      else
        name_col = raw_name(1:ln_raw)//repeat(' ', NAME_COL_W - ln_raw)
      end if

      line = repeat(' ', TIMING_LINE_LEN)
      pos = 1
      line(pos:pos + NAME_COL_W - 1) = name_col(1:NAME_COL_W)
      pos = pos + NAME_COL_W

      slab = ' total='
      ls = len_trim(slab)
      line(pos:pos + ls - 1) = slab(1:ls)
      pos = pos + ls
      snum = to_str(total, 2)
      nch = len_trim(snum)
      line(pos:pos + nch - 1) = snum(1:nch)
      pos = pos + nch
      line(pos:pos) = 's'
      pos = pos + 1

      slab = ' calls='
      ls = len_trim(slab)
      line(pos:pos + ls - 1) = slab(1:ls)
      pos = pos + ls
      snum = to_str(n)
      nch = len_trim(snum)
      line(pos:pos + nch - 1) = snum(1:nch)
      pos = pos + nch

      slab = ' avg='
      ls = len_trim(slab)
      line(pos:pos + ls - 1) = slab(1:ls)
      pos = pos + ls
      snum = to_str(avg, 2)
      nch = len_trim(snum)
      line(pos:pos + nch - 1) = snum(1:nch)
      pos = pos + nch
      line(pos:pos) = 's'
      pos = pos + 1

      slab = ' max='
      ls = len_trim(slab)
      line(pos:pos + ls - 1) = slab(1:ls)
      pos = pos + ls
      snum = to_str(tmax, 2)
      nch = len_trim(snum)
      line(pos:pos + nch - 1) = snum(1:nch)
      pos = pos + nch
      line(pos:pos) = 's'
      pos = pos + 1

      slab = ' min='
      ls = len_trim(slab)
      line(pos:pos + ls - 1) = slab(1:ls)
      pos = pos + ls
      snum = to_str(tmin, 2)
      nch = len_trim(snum)
      line(pos:pos + nch - 1) = snum(1:nch)
      pos = pos + nch
      line(pos:pos) = 's'
      pos = pos + 1

      slab = ' per:['
      ls = len_trim(slab)
      line(pos:pos + ls - 1) = slab(1:ls)
      pos = pos + ls

      do j = 1, m
        if (j > 1) then
          if (pos > TIMING_LINE_LEN) exit
          line(pos:pos) = ','
          pos = pos + 1
        end if
        snum = to_str(timing_buffer(i, j), 2)
        nch = len_trim(snum)
        if (pos + nch - 1 > TIMING_LINE_LEN) exit
        line(pos:pos + nch - 1) = snum(1:nch)
        pos = pos + nch
      end do
      if (pos <= TIMING_LINE_LEN) then
        line(pos:pos) = ']'
        pos = pos + 1
      end if

      padn = len_trim(buf)
      if (padn + 1 + pos - 1 >= TIMING_BUF_LEN) exit
      buf = trim(buf)//char(10)//line(1:pos - 1)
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
