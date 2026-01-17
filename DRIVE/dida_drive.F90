program dida

    use mpi
    use coupler_config
    use coupler_mod
    use flogger

    ! use gmcore_mod

    use da_mod
    use da_parallel
    use da_coupler

    use cnn_coupler

    implicit none

    integer :: i, ierr
    character(256) namelist_path_dida, namelist_path_ATM

    call MPI_INIT(ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, globalsize, ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, myglobalrank, ierr)
    call GPTLinitialize()
    call GPTLstart("total")
    call log_notice("globalsize="//to_str(globalsize))
    call log_notice("myglobalrank="//to_str(myglobalrank))

#ifdef RSL_LOG
    call rsl_error_dup1(myglobalrank)
#endif

    call log_print_master("Start DIDA Program!")
    call get_command_argument(1, namelist_path_dida)
    call log_print_master("read namelist:"//trim(namelist_path_dida))
    call init_coupler_config(namelist_path_dida)
    call log_print_master("init_coupler_config done!")
    call init_coupler()
    call log_print_master("init_coupler done!")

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
    call GPTLstart("da total time")
    if (atm_gcolor(cinfo%globalrank) .eq. DA_Color) then
        call log_print_master("DA MODEL BEGIN!")
        call init_da_parallel(namelist_path_dida, atm_groupmember%atm_subcomm)
        call log_notice("2")
        ! print *,'init_da_parallel sucess'
        call init_da_coupler(atm_groupmember%atm_subcomm)
        call log_notice("3")
        call dafatm_coupling(atm_groupmember%atm_subcomm)
        call log_print_master("DA MODEL END!")
        ! call clean_da_coupler()
    end if
    call GPTLstop("da total time")
#endif

    if (.not. ai_use_python) then
        if (atm_gcolor(cinfo%globalrank) .eq. CNN_Color .and. .not. ai_share_process) then
            call cnn_init(atm_groupmember%atm_subcomm)
            call cnn_run(atm_groupmember%atm_subcomm)
            call cnn_final()
        end if
    else
        if (atm_gcolor(cinfo%globalrank) .eq. DEFAULT_Color) then
            call log_print_root("SOME NODES ARE FREE IN DEFAULE COMM!")
            call Default_driver(atm_groupmember%atm_subcomm)
            call clean_default_coupler()
        end if
    end if

    call GPTLstop("total")

    call GPTLpr(myglobalrank)
    call log_notice("GPTL fin before")
    !call GPTLpr_summary()
    call log_notice("GPTL summary")
    call GPTLfinalize()
    call log_notice("after GPTL fin")

    call log_print_master("DIDA End!")
    call MPI_Finalize(ierr)

END program
