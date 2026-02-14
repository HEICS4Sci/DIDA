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
  if (.not. ai_use_python) then
    call GPTLpr_summary_file(MPI_COMM_WORLD, "dida.summary")
  end if
  call GPTLfinalize()
  call log_print_master("END: DIDA Program")
  call log_print_master('DIDA elapsed time (s): '//to_str(elapsed, 8))
  call MPI_Finalize(ierr)

END program
