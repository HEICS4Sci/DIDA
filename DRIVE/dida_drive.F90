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

    logical :: do_validate, do_progress_wait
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
    integer, allocatable :: recv_reqs(:)
    integer, allocatable :: send_indices(:), recv_indices(:)
    integer, allocatable :: send_statuses(:,:), recv_statuses(:,:)
    logical :: is_da, is_nn
    integer(8), allocatable :: send_buf(:)
    type(recv_buf_t), allocatable :: recv_bufs(:)
    integer :: iter, iterations
    real(8), allocatable :: send_times(:), recv_times(:)
    real(8) :: t0, t1
    real(8) :: last_report, now, report_interval
    character(len=4096) :: times_str
    integer :: k, check1, check2, check3, err_count
    character(len=32) :: time_str
    integer(8) :: base_val, expect_val
    integer :: done, incount
    real(8), allocatable :: local_times(:), min_times(:), max_times(:)

    do_validate = .false.
    do_progress_wait = .false.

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
    send_times = -1.0_8
    recv_times = -1.0_8

    call log_notice("HAHA 0.0.0")
    if (is_da) then
      call log_notice("test_MxN_comm: DA setup msg_count="//to_str(da_msg_count)//" to NN ranks="//to_str(nn_size))
      allocate(send_reqs(nn_size))
      allocate(send_indices(nn_size))
      allocate(send_statuses(MPI_STATUS_SIZE, nn_size))
      allocate(send_buf(da_msg_count))
      send_buf = 0_8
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
    
    call log_notice("HAHA 0.0.1")
    do iter = 1, iterations
      if (world_rank == 0) then
        call log_notice("HAHA 1.0 "//to_str(iter))
      end if
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
      ! call log_notice("HAHA 2.0 "//to_str(iter))
      ! call MPI_Barrier(MPI_COMM_WORLD, ierr)
      ! call MPI_Barrier(MPI_COMM_WORLD, ierr)
      call log_notice("HAHA 3.0 "//to_str(iter))

      if (is_da) then
        if (do_validate) then
          base_val = int(world_rank, 8) * 1000_8 + int(iter, 8)
          do k = 1, da_msg_count
            send_buf(k) = base_val + int(k, 8)
          end do
        end if
  
        t0 = MPI_Wtime()
        ! Core code
        do nn_idx = 1, nn_size
          if (world_rank == 78 .and. iter .eq. 1) then
            call log_notice("test_MxN_comm: DA send count="//to_str(da_msg_count)// &
                            " lon_range=["//to_str(xst_l)//","//to_str(xed_l)//"]"// &
                            " lat_range=["//to_str(yst_l)//","//to_str(yed_l)//"]"// &
                            " to NN rank="//to_str(nn_ranks(nn_idx)))
          end if
          call MPI_Isend(send_buf, da_msg_count, MPI_INTEGER8, &
                         nn_ranks(nn_idx), tag, MPI_COMM_WORLD, send_reqs(nn_idx), ierr)
        end do

        if (.not. do_progress_wait) then
          call MPI_Waitall(nn_size, send_reqs, MPI_STATUSES_IGNORE, ierr)
        else
          done = 0
          report_interval = 30.0_8
          last_report = MPI_Wtime()
          do while (done < nn_size)
            call MPI_Waitsome(nn_size, send_reqs, incount, send_indices, send_statuses, ierr)
            if (incount == MPI_UNDEFINED) exit
            if (incount > 0) done = done + incount
            now = MPI_Wtime()
            if ((now - last_report) >= report_interval) then
              call log_notice("test_MxN_comm: DA waitsome progress rank="//to_str(world_rank)// &
                              " done="//to_str(done)//"/"//to_str(nn_size))
              last_report = now
            end if
          end do
        end if
        t1 = MPI_Wtime()
        send_times(iter) = t1 - t0
      end if

      if (is_nn) then
        t0 = MPI_Wtime()
        ! Core code
        do da_idx = 1, da_size
          call MPI_Irecv(recv_bufs(da_idx)%buf, nn_msg_counts(da_idx), MPI_INTEGER8, &
                         da_ranks(da_idx), tag, MPI_COMM_WORLD, recv_reqs(da_idx), ierr)
        end do

        if (.not. do_progress_wait) then
          call MPI_Waitall(da_size, recv_reqs, MPI_STATUSES_IGNORE, ierr)
        else
          done = 0
          report_interval = 30.0_8
          last_report = MPI_Wtime()
          do while (done < da_size)
            call MPI_Waitsome(da_size, recv_reqs, incount, recv_indices, recv_statuses, ierr)
            if (incount == MPI_UNDEFINED) exit
            if (incount > 0) done = done + incount
            now = MPI_Wtime()
            if ((now - last_report) >= report_interval) then
              call log_notice("test_MxN_comm: NN waitsome progress rank="//to_str(world_rank)// &
                              " done="//to_str(done)//"/"//to_str(da_size))
              last_report = now
            end if
          end do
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
            call MPI_Abort(MPI_COMM_WORLD, err_count, ierr)
          end if
        end if
      end if

      call log_notice("Finish iteration="//to_str(iter)//" world_rank="//to_str(world_rank))
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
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
      deallocate(send_reqs)
      deallocate(send_indices)
      deallocate(send_statuses)
      deallocate(send_buf)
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
      do da_idx = 1, da_size
        deallocate(recv_bufs(da_idx)%buf)
      end do
      deallocate(recv_reqs)
      deallocate(recv_indices)
      deallocate(recv_statuses)
      deallocate(recv_bufs)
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
    if (is_nn) then
      deallocate(nn_msg_counts)
    end if

    deallocate(da_ranks)
    deallocate(nn_ranks)

    call MPI_Barrier(MPI_COMM_WORLD, ierr)
  end subroutine test_MxN_comm

END program
