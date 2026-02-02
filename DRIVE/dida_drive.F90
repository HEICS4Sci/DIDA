program dida

  use mpi
  use coupler_config
  use coupler_mod
  use flogger
  ! use gmcore_mod
  use da_mod
  use da_parallel
  use da_coupler
  use nn_coupler
  use string

  implicit none

  integer :: i, ierr
  integer :: env_status
  character(len=16) :: test_env
  character(256) namelist_path_dida, namelist_path_ATM
  real(8) :: t0, t1
  real(8) :: elapsed

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, globalsize, ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, myglobalrank, ierr)
  call GPTLinitialize()

  t0 = MPI_Wtime()
  call GPTLstart("dida_init")

#ifdef RSL_LOG
  call rsl_error_dup1(myglobalrank)
#endif

  call log_print_master("BEGIN: DIDA Program")
  call get_command_argument(1, namelist_path_dida)
  call log_print_master("read namelist:"//trim(namelist_path_dida))

  call log_print_master("BEGIN: init_coupler_config")
  call init_coupler_config(namelist_path_dida)
  call log_print_master("END: init_coupler_config")

  call log_print_master("BEGIN: init_coupler")
  call init_coupler()
  call log_print_master("END: init_coupler")

  call get_environment_variable("DIDA_TEST_MXN", test_env, status=env_status)
  if (env_status .eq. 0) then
    if (trim(test_env) .eq. "1") then
      call log_print_master("BEGIN: test_MxN_comm test_env="//trim(test_env))
      call test_MxN_comm()
      call log_print_master("END: test_MxN_comm")
    end if
    if (trim(test_env) .eq. "2") then
      call log_print_master("BEGIN: test_MxN_comm test_env="//trim(test_env))
      call test_MxN_comm()
      call log_print_master("END: test_MxN_comm. Directly exit program.")
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
      call MPI_Finalize(ierr)
      stop
    end if
  end if

  call GPTLstop("dida_init")

#if defined ATM_COUPLING
  call GPTLstart("atm total time")
  do i = 0, atm_ensemble_group - 1
    if (atm_gcolor(myglobalrank) .eq. i) then
      call log_print_root("ATM MODEL BEGIN!")
      print *, 'ATM disabled!!!'
      ! call atm_init(namelist_path_dida, atm_groupmember%atm_subcomm, group_id=i)
      ! call atm_run(atm_groupmember%atm_subcomm, group_id=i)
      ! call atm_final()
      call log_print_root("ATM MODEL END!")
    end if
  end do
  call GPTLstop("atm total time")
#endif

#if defined DA_COUPLING
  if (atm_gcolor(cinfo%globalrank) .eq. DA_Color) then
    call GPTLstart("da")
    call GPTLstart("init_da_parallel")
    call log_notice("BEGIN: init_da_parallel")
    call init_da_parallel(namelist_path_dida, atm_groupmember%atm_subcomm)
    call log_notice("END: init_da_parallel")
    call GPTLstop("init_da_parallel")

    call GPTLstart("init_da_coupler")
    call log_notice("BEGIN: init_da_coupler")
    call init_da_coupler(atm_groupmember%atm_subcomm)
    call log_notice("END: init_da_coupler")
    call GPTLstop("init_da_coupler")

    call log_notice("BEGIN: dafatm_coupling")
    call dafatm_coupling(atm_groupmember%atm_subcomm)
    call log_notice("END: dafatm_coupling")
    call GPTLstop("da")
  end if
#endif

  if (.not. ai_use_python) then
    if (atm_gcolor(cinfo%globalrank) .eq. NN_Color .and. .not. ai_share_process) then
      call GPTLstart("nn_init")
      call log_notice("BEGIN: nn_init")
      call nn_init(atm_groupmember%atm_subcomm)
      call log_notice("END: nn_init")
      call GPTLstop("nn_init")

      call GPTLstart("nn_run")
      call log_notice("BEGIN: nn_run")
      call nn_run(atm_groupmember%atm_subcomm)
      call log_notice("END: nn_run")
      call GPTLstop("nn_run")

      call GPTLstart("nn_final")
      call log_notice("BEGIN: nn_final")
      call nn_final()
      call log_notice("END: nn_final")
      call GPTLstop("nn_final")
    end if
  else
    if (atm_gcolor(cinfo%globalrank) .eq. DEFAULT_Color) then
      call log_print_root("SOME NODES ARE FREE IN DEFAULE COMM!")
      call Default_driver(atm_groupmember%atm_subcomm)
      call clean_default_coupler()
    end if
  end if

  t1 = MPI_Wtime()
  elapsed = t1 - t0

  call GPTLpr(myglobalrank)
  !call GPTLpr_summary(atm_groupmember%atm_subcomm)
  call GPTLfinalize()
  call log_print_master("END: DIDA Program")
  call log_print_master('DIDA elapsed time (s): '//to_str(elapsed, 8))
  call MPI_Finalize(ierr)

contains
  subroutine test_MxN_comm()
    implicit none

    type recv_buf_t
      integer(8), allocatable :: buf(:)
    end type recv_buf_t

    type send_buf_t
      integer(8), allocatable :: buf(:)
    end type send_buf_t

    logical :: do_validate, do_progress_wait, do_2stage_comm
    integer :: MPI_DA_GROUP, MPI_NN_GROUP
    integer :: world_rank, world_size, ierr
    integer :: i, da_size, nn_size, da_idx, nn_idx
    integer, allocatable :: da_ranks(:), nn_ranks(:)
    integer :: dims(2), coords(2)
    integer :: x_sec, x_res, y_sec, y_res
    integer :: xst_l, xed_l, yst_l, yed_l
    integer :: nx, ny
    integer :: msg_count, nvars, tag
    integer :: da_msg_count
    integer, allocatable :: nn_msg_counts(:)
    integer :: nn_total_msg_count
    integer, allocatable :: send_reqs(:)
    integer, allocatable :: send_forwarders(:)
    integer, allocatable :: num_message_stage1(:)
    integer, allocatable :: recv_reqs(:)
    integer, allocatable :: send_indices(:), recv_indices(:)
    integer, allocatable :: send_statuses(:,:), recv_statuses(:,:)
    logical :: is_da, is_nn
    type(send_buf_t), allocatable :: send_bufs(:)
    type(recv_buf_t), allocatable :: recv_bufs(:)
    integer :: iter, iterations
    real(8), allocatable :: send_times(:), recv_times(:)
    real(8), allocatable :: fwd_stage1_times(:), fwd_stage2_times(:), fwd_pack_times(:)
    real(8), allocatable :: nn_unpack_times(:), nn_lookup_times(:), nn_copy_times(:)
    real(8) :: t0, t1, t_fwd0, t_fwd1, t_fwd2, t_pack0, t_pack1, t_unpack0, t_unpack1
    real(8) :: t_lookup0, t_lookup1, t_copy0, t_copy1, t_lookup_acc, t_copy_acc
    real(8) :: last_report, now, report_interval
    character(len=4096) :: times_str
    integer :: k, check1, check2, check3, err_count
    character(len=32) :: time_str
    integer(8) :: base_val, expect_val
    integer :: done, incount
    integer :: dst, base, fwd, group_idx
    real(8), allocatable :: local_times(:), min_times(:), max_times(:)

    ! Two-stage communication variables
    integer :: my_da_local_idx, my_nn_local_idx
    integer :: group_size, slot, fwd_da_local_idx
    integer, allocatable :: n_stage1_recv(:)      ! (da_size) counts per forwarder
    integer :: my_n_stage1_recv                   ! how many stage1 descs I receive as forwarder
    integer, allocatable :: stage1_send_desc(:,:) ! (4, nn_size) descriptions to send
    integer, allocatable :: stage1_recv_desc(:,:) ! (4, my_n_stage1_recv) received descriptions
    integer, allocatable :: stage2_send_reqs(:)   ! requests for stage2 sends
    integer :: n_stage2_recv                      ! how many stage2 descs NN receives
    integer, allocatable :: stage2_recv_desc(:,:) ! (4, n_stage2_recv) received at NN
    ! Description fields: [payload_count, src_da_world_rank, forwarder_world_rank, dst_nn_world_rank]
    ! Sorting and offset variables
    integer :: j, min_idx, temp_desc(4)
    integer :: fwd_buf_total_size                 ! total size of forward buffer
    integer, allocatable :: fwd_buf_offsets(:)    ! (my_n_stage1_recv) offset for each message in fwd buffer
    integer :: nn_recv_total_size                 ! total size NN receives from forwarders
    integer, allocatable :: nn_recv_offsets(:)    ! (n_stage2_recv) offset for each message NN receives

    ! 2-stage payload communication variables
    integer, parameter :: tag_stage1 = 2003
    integer, parameter :: tag_stage2 = 2004
    integer(8), allocatable :: fwd_buf(:)         ! forward buffer for forwarder
    integer, allocatable :: fwd_recv_reqs(:)      ! recv requests for forwarder
    integer, allocatable :: fwd_send_reqs(:)      ! send requests for forwarder
    ! Aggregation: forwarder groups by dst_nn
    integer :: n_unique_dst_nn                    ! number of unique dst_nn for this forwarder
    integer, allocatable :: agg_dst_nn(:)         ! (n_unique_dst_nn) unique dst_nn ranks
    integer, allocatable :: agg_count(:)          ! (n_unique_dst_nn) aggregated count per dst_nn
    integer, allocatable :: agg_offset(:)         ! (n_unique_dst_nn) offset in agg_buf per dst_nn
    integer, allocatable :: seg_to_agg(:)         ! (my_n_stage1_recv) which agg group each segment belongs to
    integer(8), allocatable :: agg_buf(:)         ! packed aggregation buffer for sending
    integer, allocatable :: bucket_pos(:)         ! (n_unique_dst_nn) current write position in each bucket
    ! NN side: receive from forwarders
    integer :: n_fwd_for_nn                       ! number of forwarders sending to this NN
    integer, allocatable :: nn_fwd_ranks(:)       ! (n_fwd_for_nn) forwarder ranks
    integer, allocatable :: nn_fwd_counts(:)      ! (n_fwd_for_nn) count from each forwarder
    integer, allocatable :: nn_fwd_offsets(:)     ! (n_fwd_for_nn) offset for each forwarder
    integer(8), allocatable :: nn_agg_buf(:)      ! aggregated receive buffer for NN
    integer, allocatable :: nn_agg_recv_reqs(:)   ! recv requests for NN (aggregated)
    logical :: found                              ! temp variable for search

    do_validate = .true.
    do_progress_wait = .false.
    do_2stage_comm = .true.

    call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)

    if (.not. allocated(atm_gcolor)) then
      if (world_rank .eq. 0) then
        call log_error("test_MxN_comm: atm_gcolor not initialized")
      end if
      return
    end if

    is_da = (atm_gcolor(world_rank) .eq. DA_Color)
    is_nn = (atm_gcolor(world_rank) .eq. NN_Color)
    if (.not. is_da .and. .not. is_nn) then
      call log_error("test_MxN_comm: atm_gcolor not DA or NN")
      return
    end if
    call log_notice("test_MxN_comm: world_rank="//to_str(world_rank)//" is_da="//to_str(is_da)//" is_nn="//to_str(is_nn))

    da_size = 0
    nn_size = 0
    do i = 0, world_size - 1
      if (atm_gcolor(i) .eq. DA_Color) da_size = da_size + 1
      if (atm_gcolor(i) .eq. NN_Color) nn_size = nn_size + 1
    end do
    if (world_rank .eq. 0) then
      call log_notice("test_MxN_comm: DA size="//to_str(da_size)//", NN size="//to_str(nn_size))
    end if

    if (da_size .eq. 0 .or. nn_size .eq. 0) then
      if (world_rank .eq. 0) then
        call log_error("test_MxN_comm: DA or NN size is zero")
      end if
      return
    end if

    if (is_da) then
      MPI_DA_GROUP = atm_groupmember%atm_subcomm
      call MPI_Comm_size(MPI_DA_GROUP, i, ierr)
      if (da_size .ne. i) then
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if
    end if
    if (is_nn) then
      MPI_NN_GROUP = atm_groupmember%atm_subcomm
      call MPI_Comm_size(MPI_NN_GROUP, i, ierr)
      if (nn_size .ne. i) then
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if
    end if

    allocate(da_ranks(da_size))
    allocate(nn_ranks(nn_size))
    da_idx = 0
    nn_idx = 0
    do i = 0, world_size - 1
      if (atm_gcolor(i) .eq. DA_Color) then
        da_idx = da_idx + 1
        da_ranks(da_idx) = i
      end if
      if (atm_gcolor(i) .eq. NN_Color) then
        nn_idx = nn_idx + 1
        nn_ranks(nn_idx) = i
      end if
    end do

    nvars = 69
    tag = 601
    dims(1) = 0
    dims(2) = 0
    call MPI_Dims_create(da_size, 2, dims, ierr)

    if (is_da) then
      do da_idx = 1, da_size
        if (da_ranks(da_idx) .eq. world_rank) exit
      end do

      coords(1) = (da_idx - 1)/dims(2)
      coords(2) = mod(da_idx - 1, dims(2))

      x_sec = num_lon/dims(1)
      x_res = mod(num_lon, dims(1))
      y_sec = num_lat/dims(2)
      y_res = mod(num_lat, dims(2))

      if (coords(1) < x_res) then
        xst_l = coords(1)*(x_sec + 1) + 1
        xed_l = xst_l + x_sec
      else
        xst_l = coords(1)*x_sec + x_res + 1
        xed_l = xst_l + x_sec - 1
      end if

      if (coords(2) < y_res) then
        yst_l = coords(2)*(y_sec + 1) + 1
        yed_l = yst_l + y_sec
      else
        yst_l = coords(2)*y_sec + y_res + 1
        yed_l = yst_l + y_sec - 1
      end if

      nx = xed_l - xst_l + 1
      ny = yed_l - yst_l + 1
      da_msg_count = nx*ny*nvars
    end if

    if (is_nn) then
      nn_total_msg_count = 0
      allocate(nn_msg_counts(da_size))
      do da_idx = 1, da_size
        coords(1) = (da_idx - 1)/dims(2)
        coords(2) = mod(da_idx - 1, dims(2))

        x_sec = num_lon/dims(1)
        x_res = mod(num_lon, dims(1))
        y_sec = num_lat/dims(2)
        y_res = mod(num_lat, dims(2))

        if (coords(1) < x_res) then
          xst_l = coords(1)*(x_sec + 1) + 1
          xed_l = xst_l + x_sec
        else
          xst_l = coords(1)*x_sec + x_res + 1
          xed_l = xst_l + x_sec - 1
        end if

        if (coords(2) < y_res) then
          yst_l = coords(2)*(y_sec + 1) + 1
          yed_l = yst_l + y_sec
        else
          yst_l = coords(2)*y_sec + y_res + 1
          yed_l = yst_l + y_sec - 1
        end if

        nx = xed_l - xst_l + 1
        ny = yed_l - yst_l + 1
        nn_msg_counts(da_idx) = nx*ny*nvars
        nn_total_msg_count = nn_total_msg_count + nn_msg_counts(da_idx)
      end do
    end if

    iterations = 7
    allocate(send_times(iterations))
    allocate(recv_times(iterations))
    allocate(fwd_stage1_times(iterations))
    allocate(fwd_stage2_times(iterations))
    allocate(fwd_pack_times(iterations))
    allocate(nn_unpack_times(iterations))
    allocate(nn_lookup_times(iterations))
    allocate(nn_copy_times(iterations))
    send_times = -1.0_8
    recv_times = -1.0_8
    fwd_stage1_times = -1.0_8
    fwd_stage2_times = -1.0_8
    fwd_pack_times = -1.0_8
    nn_unpack_times = -1.0_8
    nn_lookup_times = -1.0_8
    nn_copy_times = -1.0_8

    if (is_da) then
      call log_notice("test_MxN_comm: DA setup msg_count="//to_str(da_msg_count)//" to NN ranks="//to_str(nn_size))
      allocate(send_reqs(nn_size))
      if (do_2stage_comm) then
        allocate(send_forwarders(nn_size))
      end if
      allocate(send_indices(nn_size))
      allocate(send_statuses(MPI_STATUS_SIZE, nn_size))
      allocate(send_bufs(nn_size))
      do nn_idx = 1, nn_size
        allocate(send_bufs(nn_idx)%buf(da_msg_count))
        send_bufs(nn_idx)%buf = 0_8
      end do
    end if

    if (do_2stage_comm) then
      ! ============================================================
      ! Two-Stage Communication Setup
      ! Stage 1: DA -> DA forwarder (intra-group gathering)
      ! Stage 2: DA forwarder -> NN (inter-group delivery)
      !
      ! Key design:
      !   - world_rank: used for MPI send/recv destinations
      !   - local_idx: used for array indexing (1-based)
      !   - stage1_desc = [src_da_world_rank, dst_nn_world_rank, payload_count]
      ! ============================================================

      if (is_da) then
        ! --- Find my local index in da_ranks ---
        my_da_local_idx = 0
        do i = 1, da_size
          if (da_ranks(i) == world_rank) then
            my_da_local_idx = i
            exit
          end if
        end do

        ! --- Phase 2: Compute forwarder mapping ---
        ! Forwarder for each NN target is determined by group alignment
        ! group_size = nn_size, DA ranks are divided into groups
        group_size = nn_size
        group_idx = (my_da_local_idx - 1) / group_size  ! 0-based group index

        do nn_idx = 1, nn_size
          slot = nn_idx  ! slot within group (1-based, matches nn_idx)
          fwd_da_local_idx = group_idx * group_size + slot
          ! fwd_da_local_idx = group_idx * group_size
          ! Handle last incomplete group: wrap around
          if (fwd_da_local_idx > da_size) then
            fwd_da_local_idx = mod(fwd_da_local_idx - 1, da_size) + 1
          end if
          send_forwarders(nn_idx) = da_ranks(fwd_da_local_idx)
        end do

        ! DEBUG: prints its forwarder mapping
        if (world_rank == 17) then
          call log_notice("[DEBUG] my_da_local_idx="//to_str(my_da_local_idx)// &
                          ", group_idx="//to_str(group_idx)//", group_size="//to_str(group_size))
          ! do nn_idx = 1, nn_size
          !   call log_notice("[DEBUG] msg to NN "//to_str(nn_ranks(nn_idx))// &
          !                   " -> forwarder DA "//to_str(send_forwarders(nn_idx)))
          ! end do
        end if

        ! --- Phase 3: Stage 1 description distribution (DA -> forwarder) ---
        ! Count how many stage1 descriptions each forwarder will receive
        allocate(n_stage1_recv(da_size))
        n_stage1_recv = 0
        do nn_idx = 1, nn_size
          ! Find local index of forwarder
          do i = 1, da_size
            if (da_ranks(i) == send_forwarders(nn_idx)) then
              n_stage1_recv(i) = n_stage1_recv(i) + 1
              exit
            end if
          end do
        end do

        ! Allreduce to get total counts across all DA ranks
        call MPI_Allreduce(MPI_IN_PLACE, n_stage1_recv, da_size, &
                           MPI_INTEGER, MPI_SUM, MPI_DA_GROUP, ierr)
        my_n_stage1_recv = n_stage1_recv(my_da_local_idx)

        ! Prepare and send stage1 descriptions
        ! stage1_desc = [payload_count, src_da_world_rank, forwarder_world_rank, dst_nn_world_rank]
        allocate(stage1_send_desc(4, nn_size))
        do nn_idx = 1, nn_size
          stage1_send_desc(1, nn_idx) = da_msg_count             ! payload size
          stage1_send_desc(2, nn_idx) = world_rank               ! src DA world_rank
          stage1_send_desc(3, nn_idx) = send_forwarders(nn_idx)  ! forwarder world_rank
          stage1_send_desc(4, nn_idx) = nn_ranks(nn_idx)         ! dst NN world_rank
          call MPI_Isend(stage1_send_desc(1, nn_idx), 4, MPI_INTEGER, &
                         send_forwarders(nn_idx), 2001, MPI_COMM_WORLD, &
                         send_reqs(nn_idx), ierr)
        end do

        ! Receive stage1 descriptions as forwarder
        if (my_n_stage1_recv > 0) then
          allocate(stage1_recv_desc(4, my_n_stage1_recv))
          do i = 1, my_n_stage1_recv
            call MPI_Recv(stage1_recv_desc(1, i), 4, MPI_INTEGER, MPI_ANY_SOURCE, &
                          2001, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
          end do

          ! Sort stage1_recv_desc by dst_nn (field 4), then by src_da (field 2)
          ! This ensures segments for the same dst_nn are contiguous
          ! Using selection sort for simplicity
          do i = 1, my_n_stage1_recv - 1
            min_idx = i
            do j = i + 1, my_n_stage1_recv
              ! Compare: first by dst_nn, then by src_da
              if (stage1_recv_desc(4, j) < stage1_recv_desc(4, min_idx) .or. &
                  (stage1_recv_desc(4, j) == stage1_recv_desc(4, min_idx) .and. &
                   stage1_recv_desc(2, j) < stage1_recv_desc(2, min_idx))) then
                min_idx = j
              end if
            end do
            if (min_idx /= i) then
              temp_desc = stage1_recv_desc(:, i)
              stage1_recv_desc(:, i) = stage1_recv_desc(:, min_idx)
              stage1_recv_desc(:, min_idx) = temp_desc
            end if
          end do

          ! Calculate forward buffer total size and offsets
          allocate(fwd_buf_offsets(my_n_stage1_recv))
          fwd_buf_total_size = 0
          do i = 1, my_n_stage1_recv
            fwd_buf_offsets(i) = fwd_buf_total_size
            fwd_buf_total_size = fwd_buf_total_size + stage1_recv_desc(1, i)
          end do
        end if
        call MPI_Waitall(nn_size, send_reqs, MPI_STATUSES_IGNORE, ierr)

        ! DEBUG: Rank 0 prints what it will forward as a forwarder
        if (world_rank == 0) then
          call log_notice("[DEBUG] DA rank 0 as forwarder: will forward "// &
                          to_str(my_n_stage1_recv)//" messages, total_size="// &
                          to_str(fwd_buf_total_size))
          ! do i = 1, my_n_stage1_recv
          !   call log_notice("[DEBUG] DA rank 0 forwards: payload_count="// &
          !                   to_str(stage1_recv_desc(1, i))// &
          !                   ", src_da="//to_str(stage1_recv_desc(2, i))// &
          !                   ", fwd="//to_str(stage1_recv_desc(3, i))// &
          !                   " -> dst_nn="//to_str(stage1_recv_desc(4, i))// &
          !                   ", offset="//to_str(fwd_buf_offsets(i)))
          ! end do
        end if

        ! --- Phase 4: Stage 2 description construction (forwarder -> NN) ---
        ! Forwarder forwards stage1 descriptions to the final NN destination
        if (my_n_stage1_recv > 0) then
          allocate(stage2_send_reqs(my_n_stage1_recv))
          do i = 1, my_n_stage1_recv
            dst = stage1_recv_desc(4, i)  ! dst_nn_world_rank
            call MPI_Isend(stage1_recv_desc(1, i), 4, MPI_INTEGER, &
                           dst, 2002, MPI_COMM_WORLD, &
                           stage2_send_reqs(i), ierr)
          end do
          call MPI_Waitall(my_n_stage1_recv, stage2_send_reqs, MPI_STATUSES_IGNORE, ierr)
          deallocate(stage2_send_reqs)
        end if

        deallocate(n_stage1_recv)
        deallocate(stage1_send_desc)
      end if

      if (is_nn) then
        ! --- Find my local index in nn_ranks ---
        my_nn_local_idx = 0
        do i = 1, nn_size
          if (nn_ranks(i) == world_rank) then
            my_nn_local_idx = i
            exit
          end if
        end do

        ! Each DA sends one description per NN, so NN receives da_size descriptions
        n_stage2_recv = da_size

        ! --- Phase 5: Receive forwarding info for payload setup ---
        allocate(stage2_recv_desc(4, n_stage2_recv))
        do i = 1, n_stage2_recv
          call MPI_Recv(stage2_recv_desc(1, i), 4, MPI_INTEGER, MPI_ANY_SOURCE, &
                        2002, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
        end do
        ! stage2_recv_desc now contains info about all incoming payloads:
        ! [payload_count, src_da_world_rank, forwarder_world_rank, dst_nn_world_rank]

        ! Sort stage2_recv_desc by forwarder (field 3), then by src_da (field 2)
        ! This matches the forwarder's pack order: within each dst_nn bucket, segments
        ! are ordered by src_da. NN groups by forwarder, so within each forwarder's
        ! pack, segments are in src_da order.
        ! Using selection sort for simplicity
        do i = 1, n_stage2_recv - 1
          min_idx = i
          do j = i + 1, n_stage2_recv
            ! Compare: first by forwarder, then by src_da
            if (stage2_recv_desc(3, j) < stage2_recv_desc(3, min_idx) .or. &
                (stage2_recv_desc(3, j) == stage2_recv_desc(3, min_idx) .and. &
                 stage2_recv_desc(2, j) < stage2_recv_desc(2, min_idx))) then
              min_idx = j
            end if
          end do
          if (min_idx /= i) then
            temp_desc = stage2_recv_desc(:, i)
            stage2_recv_desc(:, i) = stage2_recv_desc(:, min_idx)
            stage2_recv_desc(:, min_idx) = temp_desc
          end if
        end do

        ! Calculate receive buffer total size and offsets
        allocate(nn_recv_offsets(n_stage2_recv))
        nn_recv_total_size = 0
        do i = 1, n_stage2_recv
          nn_recv_offsets(i) = nn_recv_total_size
          nn_recv_total_size = nn_recv_total_size + stage2_recv_desc(1, i)
        end do

        ! DEBUG: First NN rank prints its incoming forwarders
        if (my_nn_local_idx == 1) then
          call log_notice("[DEBUG] NN rank "//to_str(world_rank)// &
                          " (first NN): received "//to_str(n_stage2_recv)// &
                          " descriptions, total_size="//to_str(nn_recv_total_size))
          ! do i = 1, n_stage2_recv
          !   call log_notice("[DEBUG] NN rank "//to_str(world_rank)// &
          !                   " receives: payload_count="//to_str(stage2_recv_desc(1, i))// &
          !                   ", src_da="//to_str(stage2_recv_desc(2, i))// &
          !                   ", fwd="//to_str(stage2_recv_desc(3, i))// &
          !                   " -> dst_nn="//to_str(stage2_recv_desc(4, i))// &
          !                   ", offset="//to_str(nn_recv_offsets(i)))
          ! end do
        end if
      end if

    end if

    if (is_nn) then
      call log_notice("test_MxN_comm: NN setup total_msg_count="//to_str(nn_total_msg_count))
      allocate(recv_reqs(da_size))
      allocate(recv_indices(da_size))
      allocate(recv_statuses(MPI_STATUS_SIZE, da_size))
      allocate(recv_bufs(da_size))
      do da_idx = 1, da_size
        allocate(recv_bufs(da_idx)%buf(nn_msg_counts(da_idx)))
      end do
    end if

    ! ============================================================
    ! 2-Stage Preprocessing: Aggregation by dst_nn
    ! ============================================================
    if (do_2stage_comm) then
      ! --- Forwarder: Group by dst_nn for aggregated sends ---
      if (is_da .and. my_n_stage1_recv > 0) then
        ! Allocate forward buffer
        allocate(fwd_buf(fwd_buf_total_size))
        allocate(fwd_recv_reqs(my_n_stage1_recv))

        ! Count unique dst_nn values (stage1_recv_desc is sorted by dst_nn, then src_da)
        ! Since segments for same dst_nn are now contiguous, adjacent comparison works
        n_unique_dst_nn = 0
        allocate(seg_to_agg(my_n_stage1_recv))
        do i = 1, my_n_stage1_recv
          if (i == 1) then
            n_unique_dst_nn = 1
            seg_to_agg(i) = 1
          else
            if (stage1_recv_desc(4, i) /= stage1_recv_desc(4, i-1)) then
              n_unique_dst_nn = n_unique_dst_nn + 1
            end if
            seg_to_agg(i) = n_unique_dst_nn
          end if
        end do

        ! Build aggregation plan
        allocate(agg_dst_nn(n_unique_dst_nn))
        allocate(agg_count(n_unique_dst_nn))
        allocate(agg_offset(n_unique_dst_nn))
        allocate(fwd_send_reqs(n_unique_dst_nn))
        agg_count = 0

        ! Populate agg_dst_nn and agg_count
        do i = 1, my_n_stage1_recv
          j = seg_to_agg(i)
          if (agg_count(j) == 0) then
            agg_dst_nn(j) = stage1_recv_desc(4, i)
          end if
          agg_count(j) = agg_count(j) + stage1_recv_desc(1, i)
        end do

        ! Calculate agg_offset (offset in agg_buf for each aggregated group)
        agg_offset(1) = 0
        do i = 2, n_unique_dst_nn
          agg_offset(i) = agg_offset(i-1) + agg_count(i-1)
        end do

        ! Allocate agg_buf for packed data and bucket_pos for tracking write positions
        allocate(agg_buf(fwd_buf_total_size))
        allocate(bucket_pos(n_unique_dst_nn))

        ! DEBUG: Print aggregation plan
        if (world_rank == 0) then
          call log_notice("[DEBUG] Forwarder rank 0: n_unique_dst_nn="//to_str(n_unique_dst_nn))
          ! do i = 1, n_unique_dst_nn
          !   call log_notice("[DEBUG] Forwarder rank 0: agg["//to_str(i)//"]: dst_nn="// &
          !                   to_str(agg_dst_nn(i))//", count="//to_str(agg_count(i))// &
          !                   ", offset="//to_str(agg_offset(i)))
          ! end do
        end if
      end if

      ! --- NN: Compute which forwarders will send to it ---
      if (is_nn) then
        ! From stage2_recv_desc, group by forwarder (field 3)
        ! The desc is sorted by src_da then dst_nn, we need to re-sort by forwarder
        ! For simplicity, count unique forwarders
        n_fwd_for_nn = 0
        do i = 1, n_stage2_recv
          ! Check if this forwarder is already counted
          dst = stage2_recv_desc(3, i)  ! forwarder rank
          found = .false.
          do j = 1, n_fwd_for_nn
            if (nn_fwd_ranks(j) == dst) then
              found = .true.
              nn_fwd_counts(j) = nn_fwd_counts(j) + stage2_recv_desc(1, i)
              exit
            end if
          end do
          if (.not. found) then
            n_fwd_for_nn = n_fwd_for_nn + 1
            if (.not. allocated(nn_fwd_ranks)) then
              allocate(nn_fwd_ranks(n_stage2_recv))
              allocate(nn_fwd_counts(n_stage2_recv))
              nn_fwd_counts = 0
            end if
            nn_fwd_ranks(n_fwd_for_nn) = dst
            nn_fwd_counts(n_fwd_for_nn) = stage2_recv_desc(1, i)
          end if
        end do

        ! Calculate offsets for each forwarder
        allocate(nn_fwd_offsets(n_fwd_for_nn))
        nn_fwd_offsets(1) = 0
        do i = 2, n_fwd_for_nn
          nn_fwd_offsets(i) = nn_fwd_offsets(i-1) + nn_fwd_counts(i-1)
        end do

        ! Allocate aggregated receive buffer
        allocate(nn_agg_buf(nn_recv_total_size))
        allocate(nn_agg_recv_reqs(n_fwd_for_nn))

        ! DEBUG: Print NN receive plan
        if (my_nn_local_idx == 1) then
          call log_notice("[DEBUG] NN rank "//to_str(world_rank)//": n_fwd_for_nn="//to_str(n_fwd_for_nn))
          ! do i = 1, n_fwd_for_nn
          !   call log_notice("[DEBUG] NN rank "//to_str(world_rank)//": fwd["//to_str(i)//"]: src_fwd="// &
          !                   to_str(nn_fwd_ranks(i))//", count="//to_str(nn_fwd_counts(i))// &
          !                   ", offset="//to_str(nn_fwd_offsets(i)))
          ! end do
        end if
      end if
    end if
    
    do iter = 1, iterations
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
      ! call MPI_Barrier(MPI_COMM_WORLD, ierr)
      ! call MPI_Barrier(MPI_COMM_WORLD, ierr)
      ! call log_notice("HAHA 3.0 "//to_str(iter))

      if (is_da) then
        if (do_validate) then
          base_val = int(world_rank, 8) * 1000_8 + int(iter, 8)
          do nn_idx = 1, nn_size
            do k = 1, da_msg_count
              send_bufs(nn_idx)%buf(k) = base_val + int(k, 8)
            end do
          end do
        end if
  
        ! Core code
        t0 = MPI_Wtime()
        if (.not. do_2stage_comm) then
          do nn_idx = 1, nn_size
            if (world_rank == 78 .and. iter .eq. 1) then
              call log_notice("test_MxN_comm: DA send count="//to_str(da_msg_count)// &
                              " lon_range=["//to_str(xst_l)//","//to_str(xed_l)//"]"// &
                              " lat_range=["//to_str(yst_l)//","//to_str(yed_l)//"]"// &
                              " to NN rank="//to_str(nn_ranks(nn_idx)))
            end if
            call MPI_Isend(send_bufs(nn_idx)%buf, da_msg_count, MPI_INTEGER8, &
                          nn_ranks(nn_idx), tag, MPI_COMM_WORLD, send_reqs(nn_idx), ierr)
          end do
          call MPI_Waitall(nn_size, send_reqs, MPI_STATUSES_IGNORE, ierr)
        else
          ! ============================================================
          ! 2-Stage Communication: DA side
          ! ============================================================

          ! Stage 1: DA sends payload to forwarders
          do nn_idx = 1, nn_size
            call MPI_Isend(send_bufs(nn_idx)%buf, da_msg_count, MPI_INTEGER8, &
                           send_forwarders(nn_idx), tag_stage1, MPI_COMM_WORLD, send_reqs(nn_idx), ierr)
          end do

          ! If I'm a forwarder, receive from DAs and forward to NNs
          if (my_n_stage1_recv > 0) then
            t_fwd0 = MPI_Wtime()

            ! Post receives for all incoming payloads into fwd_buf
            do i = 1, my_n_stage1_recv
              call MPI_Irecv(fwd_buf(fwd_buf_offsets(i)+1), stage1_recv_desc(1, i), MPI_INTEGER8, &
                             stage1_recv_desc(2, i), tag_stage1, MPI_COMM_WORLD, fwd_recv_reqs(i), ierr)
            end do

            ! Wait for all receives to complete
            call MPI_Waitall(my_n_stage1_recv, fwd_recv_reqs, MPI_STATUSES_IGNORE, ierr)

            t_fwd1 = MPI_Wtime()
            fwd_stage1_times(iter) = t_fwd1 - t_fwd0

            ! Pack from fwd_buf to agg_buf: group by dst_nn
            ! Reset bucket write positions
            t_pack0 = MPI_Wtime()
            bucket_pos = 0
            do i = 1, my_n_stage1_recv
              j = seg_to_agg(i)  ! which bucket this segment belongs to
              ! Copy segment from fwd_buf to agg_buf at correct position
              agg_buf(agg_offset(j) + bucket_pos(j) + 1 : &
                      agg_offset(j) + bucket_pos(j) + stage1_recv_desc(1, i)) = &
                fwd_buf(fwd_buf_offsets(i) + 1 : &
                        fwd_buf_offsets(i) + stage1_recv_desc(1, i))
              bucket_pos(j) = bucket_pos(j) + stage1_recv_desc(1, i)
            end do
            t_pack1 = MPI_Wtime()
            fwd_pack_times(iter) = t_pack1 - t_pack0

            ! Stage 2: Forward aggregated payloads to NNs from agg_buf
            ! Each aggregated group is sent as one message
            do i = 1, n_unique_dst_nn
              call MPI_Isend(agg_buf(agg_offset(i)+1), agg_count(i), MPI_INTEGER8, &
                             agg_dst_nn(i), tag_stage2, MPI_COMM_WORLD, fwd_send_reqs(i), ierr)
            end do

            ! Wait for all sends to complete
            call MPI_Waitall(n_unique_dst_nn, fwd_send_reqs, MPI_STATUSES_IGNORE, ierr)

            t_fwd2 = MPI_Wtime()
            fwd_stage2_times(iter) = t_fwd2 - t_fwd1
          end if

          ! Wait for my stage1 sends to complete
          call MPI_Waitall(nn_size, send_reqs, MPI_STATUSES_IGNORE, ierr)
        end if
        t1 = MPI_Wtime()
        send_times(iter) = t1 - t0
      end if

      if (is_nn) then
        ! Core code
        t0 = MPI_Wtime()
        if (.not. do_2stage_comm) then
          do da_idx = 1, da_size
            call MPI_Irecv(recv_bufs(da_idx)%buf, nn_msg_counts(da_idx), MPI_INTEGER8, &
                          da_ranks(da_idx), tag, MPI_COMM_WORLD, recv_reqs(da_idx), ierr)
          end do
          call MPI_Waitall(da_size, recv_reqs, MPI_STATUSES_IGNORE, ierr)
        else
          ! ============================================================
          ! 2-Stage Communication: NN side
          ! ============================================================

          ! Stage 2: Receive aggregated payloads from forwarders
          do i = 1, n_fwd_for_nn
            call MPI_Irecv(nn_agg_buf(nn_fwd_offsets(i)+1), nn_fwd_counts(i), MPI_INTEGER8, &
                           nn_fwd_ranks(i), tag_stage2, MPI_COMM_WORLD, nn_agg_recv_reqs(i), ierr)
          end do

          ! Wait for all receives to complete
          call MPI_Waitall(n_fwd_for_nn, nn_agg_recv_reqs, MPI_STATUSES_IGNORE, ierr)

          ! Unpack nn_agg_buf to recv_bufs (per-DA layout)
          ! stage2_recv_desc is sorted by (fwd, src_da), so we need to find offset in nn_agg_buf
          ! and copy to recv_bufs(da_idx)%buf
          t_unpack0 = MPI_Wtime()
          t_lookup_acc = 0.0_8
          t_copy_acc = 0.0_8
          !$omp parallel do private(i, da_idx, t_lookup0, t_lookup1, t_copy0, t_copy1) &
          !$omp reduction(+:t_lookup_acc, t_copy_acc)
          do i = 1, n_stage2_recv
            ! Find which da_idx this desc corresponds to
            t_lookup0 = MPI_Wtime()
            do da_idx = 1, da_size
              if (da_ranks(da_idx) == stage2_recv_desc(2, i)) exit
            end do
            t_lookup1 = MPI_Wtime()
            t_lookup_acc = t_lookup_acc + (t_lookup1 - t_lookup0)

            ! Copy from nn_agg_buf to recv_bufs
            t_copy0 = MPI_Wtime()
            recv_bufs(da_idx)%buf(1:stage2_recv_desc(1, i)) = &
              nn_agg_buf(nn_recv_offsets(i)+1 : nn_recv_offsets(i)+stage2_recv_desc(1, i))
            t_copy1 = MPI_Wtime()
            t_copy_acc = t_copy_acc + (t_copy1 - t_copy0)
          end do
          !$omp end parallel do
          t_unpack1 = MPI_Wtime()
          nn_unpack_times(iter) = t_unpack1 - t_unpack0
          nn_lookup_times(iter) = t_lookup_acc
          nn_copy_times(iter) = t_copy_acc
        end if
        t1 = MPI_Wtime()
        recv_times(iter) = t1 - t0

        if (do_validate) then
          err_count = 0
          do da_idx = 1, da_size
            msg_count = nn_msg_counts(da_idx)
            if (msg_count .le. 0) cycle
            check1 = 1
            check2 = max(1, msg_count/2)
            check3 = msg_count
            base_val = int(da_ranks(da_idx), 8) * 1000_8 + int(iter, 8)

            expect_val = base_val + int(check1, 8)
            if (recv_bufs(da_idx)%buf(check1) .ne. expect_val) err_count = err_count + 1

            expect_val = base_val + int(check2, 8)
            if (recv_bufs(da_idx)%buf(check2) .ne. expect_val) err_count = err_count + 1

            expect_val = base_val + int(check3, 8)
            if (recv_bufs(da_idx)%buf(check3) .ne. expect_val) err_count = err_count + 1
          end do
          if (err_count .ne. 0) then
            call log_error("test_MxN_comm do_VALIDATE ERROR: NN rank="//to_str(world_rank)// &
                            " iter="//to_str(iter)//" errors="//to_str(err_count))
          end if
        end if
      end if

      ! Validate: sum errors across all ranks and check
      if (do_validate) then
        if (.not. is_nn) err_count = 0  ! DA ranks have no validation errors
        call MPI_Allreduce(MPI_IN_PLACE, err_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (err_count .ne. 0) then
          if (world_rank == 0) then
            call log_error("test_MxN_comm VALIDATE FAILED: iter="//to_str(iter)// &
                           " total_errors="//to_str(err_count))
          end if
          call MPI_Abort(MPI_COMM_WORLD, err_count, ierr)
        else
          if (world_rank == 0) then
            call log_notice("test_MxN_comm VALIDATE SUCCESS: iter="//to_str(iter))
          end if
        end if
      end if

      ! call log_notice("Finish iteration="//to_str(iter)//" world_rank="//to_str(world_rank))
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
      call log_print_master("All ranks finished iteration="//to_str(iter))
    end do

    if (is_da) then
      times_str = ""
      do iter = 1, iterations
        if (iter .gt. 1) times_str = trim(times_str)//","
        write(time_str, '(F12.6)') send_times(iter)
        times_str = trim(times_str)//trim(time_str)
      end do
      call log_notice("test_MxN_comm RESULT: DA rank="//to_str(world_rank)// &
                      " isend_waitall_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      ! ! Report forwarder times if this DA is a forwarder
      ! if (do_2stage_comm .and. my_n_stage1_recv > 0) then
      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     write(time_str, '(F12.6)') fwd_stage1_times(iter)
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: FWD rank="//to_str(world_rank)// &
      !                   " stage1_recv_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     write(time_str, '(F12.6)') fwd_stage2_times(iter)
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: FWD rank="//to_str(world_rank)// &
      !                   " stage2_send_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     write(time_str, '(F12.6)') fwd_pack_times(iter)
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: FWD rank="//to_str(world_rank)// &
      !                   " pack_s("//to_str(iterations)//")=["//trim(times_str)//"]")
      ! end if

      deallocate(send_reqs)
      if (do_2stage_comm) then
        deallocate(send_forwarders)
        if (allocated(stage1_recv_desc)) deallocate(stage1_recv_desc)
        if (allocated(fwd_buf_offsets)) deallocate(fwd_buf_offsets)
        if (allocated(fwd_buf)) deallocate(fwd_buf)
        if (allocated(fwd_recv_reqs)) deallocate(fwd_recv_reqs)
        if (allocated(fwd_send_reqs)) deallocate(fwd_send_reqs)
        if (allocated(seg_to_agg)) deallocate(seg_to_agg)
        if (allocated(agg_dst_nn)) deallocate(agg_dst_nn)
        if (allocated(agg_count)) deallocate(agg_count)
        if (allocated(agg_offset)) deallocate(agg_offset)
        if (allocated(agg_buf)) deallocate(agg_buf)
        if (allocated(bucket_pos)) deallocate(bucket_pos)
      end if
      deallocate(send_indices)
      deallocate(send_statuses)
      do nn_idx = 1, nn_size
        deallocate(send_bufs(nn_idx)%buf)
      end do
      deallocate(send_bufs)
    end if
    if (is_nn) then
      times_str = ""
      do iter = 1, iterations
        if (iter .gt. 1) times_str = trim(times_str)//","
        write(time_str, '(F12.6)') recv_times(iter)
        times_str = trim(times_str)//trim(time_str)
      end do
      call log_notice("test_MxN_comm RESULT: NN rank="//to_str(world_rank)// &
                      " irecv_waitall_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      ! if (do_2stage_comm) then
      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     write(time_str, '(F12.6)') nn_unpack_times(iter)
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: NN rank="//to_str(world_rank)// &
      !                   " unpack_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     write(time_str, '(F12.6)') nn_lookup_times(iter)
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: NN rank="//to_str(world_rank)// &
      !                   " unpack_lookup_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     write(time_str, '(F12.6)') nn_copy_times(iter)
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: NN rank="//to_str(world_rank)// &
      !                   " unpack_copy_s("//to_str(iterations)//")=["//trim(times_str)//"]")

      !   ! Report copy data size and bandwidth
      !   call log_notice("test_MxN_comm RESULT: NN rank="//to_str(world_rank)// &
      !                   " unpack_copy_bytes="//to_str(nn_recv_total_size * 8)// &
      !                   " ("//to_str(nn_recv_total_size * 8 / 1024 / 1024)//" MB)")

      !   times_str = ""
      !   do iter = 1, iterations
      !     if (iter .gt. 1) times_str = trim(times_str)//","
      !     if (nn_copy_times(iter) > 0.0_8) then
      !       write(time_str, '(F12.3)') dble(nn_recv_total_size * 8) / nn_copy_times(iter) / 1024.0_8 / 1024.0_8 / 1024.0_8
      !     else
      !       write(time_str, '(A12)') "N/A"
      !     end if
      !     times_str = trim(times_str)//trim(time_str)
      !   end do
      !   call log_notice("test_MxN_comm RESULT: NN rank="//to_str(world_rank)// &
      !                   " unpack_copy_GBps("//to_str(iterations)//")=["//trim(times_str)//"]")
      ! end if

      do da_idx = 1, da_size
        deallocate(recv_bufs(da_idx)%buf)
      end do
      deallocate(recv_reqs)
      deallocate(recv_indices)
      deallocate(recv_statuses)
      deallocate(recv_bufs)
      if (do_2stage_comm) then
        if (allocated(stage2_recv_desc)) deallocate(stage2_recv_desc)
        if (allocated(nn_recv_offsets)) deallocate(nn_recv_offsets)
        if (allocated(nn_fwd_ranks)) deallocate(nn_fwd_ranks)
        if (allocated(nn_fwd_counts)) deallocate(nn_fwd_counts)
        if (allocated(nn_fwd_offsets)) deallocate(nn_fwd_offsets)
        if (allocated(nn_agg_buf)) deallocate(nn_agg_buf)
        if (allocated(nn_agg_recv_reqs)) deallocate(nn_agg_recv_reqs)
      end if
    end if

    allocate(local_times(iterations))
    allocate(min_times(iterations))
    allocate(max_times(iterations))
    if (is_da) then
      local_times = send_times
    else if (is_nn) then
      local_times = recv_times
    else
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if

    call MPI_Allreduce(local_times, min_times, iterations, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr)
    call MPI_Allreduce(local_times, max_times, iterations, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)

    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    if (world_rank .eq. 0) then
      times_str = ""
      do iter = 1, iterations
        if (iter .gt. 1) times_str = trim(times_str)//","
        write(time_str, '(F12.6)') min_times(iter)
        times_str = trim(times_str)//trim(time_str)
      end do
      call log_notice("test_MxN_comm RESULT: WORLD "//to_str(iterations)//"-iters min_times=["//trim(times_str)//"]")

      times_str = ""
      do iter = 1, iterations
        if (iter .gt. 1) times_str = trim(times_str)//","
        write(time_str, '(F12.6)') max_times(iter)
        times_str = trim(times_str)//trim(time_str)
      end do
      call log_notice("test_MxN_comm RESULT: WORLD "//to_str(iterations)//"-iters max_times=["//trim(times_str)//"]")
    end if

    deallocate(local_times)
    deallocate(min_times)
    deallocate(max_times)

    deallocate(send_times)
    deallocate(recv_times)
    deallocate(fwd_stage1_times)
    deallocate(fwd_stage2_times)
    deallocate(fwd_pack_times)
    deallocate(nn_unpack_times)
    deallocate(nn_lookup_times)
    deallocate(nn_copy_times)
    if (is_nn) then
      deallocate(nn_msg_counts)
    end if

    deallocate(da_ranks)
    deallocate(nn_ranks)

    call MPI_Barrier(MPI_COMM_WORLD, ierr)
  end subroutine test_MxN_comm

END program
