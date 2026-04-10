module coupler_log

  use iso_c_binding, only: c_int
  use hash_table_mod
  use string
  use face
  use mpi
#ifdef INTEL
  use ifport
#endif
#ifdef LOG_MINFO
  use coupler_config
#else
  use coupler_config, only: DIDA_verbose
#endif

  implicit none

  interface
    integer function isatty(fd) bind(C, name="isatty")
      import :: C_INT
      integer(C_INT), value :: fd
    end function isatty
  end interface

  integer :: fid=6
  character*8  :: mydate
  character*10 :: mytime
  ! 与 dida_drive 对齐：YYYY-MM-DD hh:mm:ss.ss（由 log_refresh_ts 填充）
  character(len=32) :: myts
  integer  :: myrank
  integer :: ierr
  logical :: log_from_root = .false.
  private

  public log_init
#ifdef LOG_MINFO
  public log_init_file
  public log_close_file
#endif
  public log_add_diag
  public log_notice_root
  public log_warning_root
  public log_error_root
  public log_notice
  public log_warning
  public log_error
  public log_print_diag
  public log_print
  public log_print_root
  public log_print_master
  public log_print_namelist
  public log_print_couplerinfo
  public log_flush

  type(hash_table_type) diags

contains

  ! 人可读时间戳，与 DIDA MPI 启动横幅一致（date_and_time 之后调用）
  subroutine log_refresh_ts()
#ifdef DIDA_SW
    myts = '---'
#else
    myts = mydate(1:4)//'-'//mydate(5:6)//'-'//mydate(7:8)//' '// &
      mytime(1:2)//':'//mytime(3:4)//':'//mytime(5:10)
#endif
  end subroutine log_refresh_ts

  ! 将缓冲的日志立即刷出（stdout 与 LOG_MINFO 下的日志文件 fid）
  subroutine log_flush()
    flush (6)
#ifdef LOG_MINFO
    if (fid /= 6) flush (fid)
#endif
  end subroutine log_flush

  subroutine log_init()
    diags = hash_table()
  end subroutine log_init

#ifdef LOG_MINFO
  subroutine log_init_file()
    character(128) :: filename

#ifdef DIDA_SW
#warning "Ignore time intrinsic for log file naming on SW."
    mytime = ' '
    mydate = ' '
#else
#warning "Using date_and_time intrinsic for log file naming."
    call date_and_time(mydate, mytime)
#endif

    if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
        filename = 'da_log_' // trim(mydate) //"-"//trim(mytime) // '.log'
        fid=60
        open(UNIT = fid , FILE = trim(filename))
    else
        filename = 'atm_log_' // trim(mydate) //"-"//trim(mytime) // '.log'
        fid=70
        open(UNIT = fid , FILE = trim(filename))
    endif

  end subroutine

  subroutine log_close_file()
    character(128) :: filename

#ifdef DIDA_SW
    mytime = ' '
    mydate = ' '
#else
    call date_and_time(mydate, mytime)
#endif

    if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
        close(UNIT = fid)
    else
        close(UNIT = fid)
    endif

  end subroutine
#endif

  subroutine log_add_diag(name, value)
    character(*), intent(in) :: name
    class(*), intent(in) :: value

    select type (value)
    type is (integer)
    type is (real(4))
    type is (real(8))
    class default
      call log_error('Unsupported diagnostic value type!')
    end select

    call diags%insert(name, value)
  end subroutine log_add_diag

  subroutine log_notice(message, file, line)
    character(*), intent(in) :: message
    character(*), intent(in), optional :: file
    integer, intent(in), optional :: line

    logical is_redirected
    if (.not. DIDA_verbose .and. .not. log_from_root) return
    is_redirected = (isatty(6) == 0)

#ifdef DIDA_SW
    mytime = ' '
    mydate = ' '
#else
    call date_and_time(mydate, mytime)
#endif
    call log_refresh_ts()

    if (present(file) .and. present(line)) then
      if (is_redirected) then
#ifdef LOG_MINFO
        if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Notice', trim(myts), trim(file), line, &
              "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else if(atm_groupmember%atm_subgid .eq. (NN_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Notice', trim(myts), trim(file), line, &
              "[M: NN"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Notice', trim(myts), trim(file), line, &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
              "/" // to_str(atm_ensemble_group) //")"// "]" // &
              "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "//trim(message)
        end if
#else
        write(6, '("[", A, "]: ", A, ":", I0, ": ", A)') 'Notice', trim(file), line, trim(message)
#endif
      else
        write(6, '("[", A, "]: ", A, ":", I0, ": ", A)') colorize('Notice', color_fg='green'), trim(file), line, trim(message)
      end if
    else
      if (is_redirected) then
#ifdef LOG_MINFO
        if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Notice', trim(myts),&
              "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
                          "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else if(atm_groupmember%atm_subgid .eq. (NN_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Notice', trim(myts),&
              "[M: NN"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
                          "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Notice', trim(myts), &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
                                          "/" // to_str(atm_ensemble_group) //")"// "]" // &
                          "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
                          "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        end if
#else
        write(6, '("[", A, "]: ", A)') 'Notice', trim(message)
#endif
      else
        write(6, '("[", A, "]: ", A)') colorize('Notice', color_fg='green'), trim(message)
      end if
    end if
  end subroutine log_notice

  subroutine log_warning(message, file, line)
    character(*), intent(in) :: message
    character(*), intent(in), optional :: file
    integer, intent(in), optional :: line

    logical is_redirected
    is_redirected = (isatty(6) == 0)

#ifdef DIDA_SW
    mytime = ' '
    mydate = ' '
#else
    call date_and_time(mydate, mytime)
#endif
    call log_refresh_ts()

    if (present(file) .and. present(line)) then
      if (is_redirected) then
#ifdef LOG_MINFO
        if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Warning', trim(myts), trim(file), line, &
              "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Warning', trim(myts), trim(file), line, &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
              "/" // to_str(atm_ensemble_group) //")"// "]" // &
              "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "//trim(message)
        end if
#else
        write(6, '("[", A, "]: ", A, ":", I0, ": ", A)') 'Warning', trim(file), line, trim(message)
#endif
      else
        write(6, '("[", A, "]: ", A, ":", I0, ": ", A)') colorize('Warning', color_fg='yellow'), trim(file), line, trim(message)
      end if
    else
      if (is_redirected) then
#ifdef LOG_MINFO
        if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Warning', trim(myts), &
              "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
                          "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Warning', trim(myts), &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
                                          "/" // to_str(atm_ensemble_group) //")"// "]" // &
                          "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
                          "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        end if
#else
        write(6, '("[", A, "]: ", A)') 'Warning', trim(message)
#endif
      else
        write(6, '("[", A, "]: ", A)') colorize('Warning', color_fg='yellow'), trim(message)
      end if
    end if
  end subroutine log_warning

  subroutine log_error(message, file, line)
    character(*), intent(in) :: message
    character(*), intent(in), optional :: file
    integer, intent(in), optional :: line
    integer :: errorcode, ierrs

    logical is_redirected
    is_redirected = (isatty(6) == 0)

#ifdef DIDA_SW
    mytime = ' '
    mydate = ' '
#else
    call date_and_time(mydate, mytime)
#endif
    call log_refresh_ts()

    if (present(file) .and. present(line)) then
      if (is_redirected) then
#ifdef LOG_MINFO
        if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Error', trim(myts), trim(file), line, &
              "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else
          write(fid, '("[", A7, "]","[", A25, "]",  A, ":", I0, A)') 'Error', trim(myts), trim(file), line, &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
              "/" // to_str(atm_ensemble_group) //")"// "]" // &
              "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "//trim(message)
        end if
#else
        write(6, '("[", A, "]: ", A, ":", I0, ": ", A)') 'Error', trim(file), line, trim(message)
#endif
      else
        write(6, '("[", A, "]: ", A, ":", I0, ": ", A)') colorize('Error', color_fg='red'), trim(file), line, trim(message)
      end if
    else
      if (is_redirected) then
#ifdef LOG_MINFO
        if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Error', trim(myts), &
              "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
        else
          write(fid, '("[", A7, "]","[", A25, "]",  A)') 'Error', trim(myts), &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
              "/" // to_str(atm_ensemble_group) //")"// "]" // &
              "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "//trim(message)
        end if
#else
        write(6, '("[", A, "]: ", A)') 'Error', trim(message)
#endif
      else
        write(6, '("[", A, "]: ", A)') colorize('Error', color_fg='red'), trim(message)
      end if
    end if
    call MPI_Abort(MPI_COMM_WORLD, errorcode, ierrs)
  end subroutine log_error

  subroutine log_print_diag(prefix)
    character(*), intent(in) :: prefix
    type(hash_table_iterator_type) iter

    logical is_redirected
    is_redirected = (isatty(6) == 0)

    if (is_redirected) then
      write(6, '(A)', advance='no') '==> ' // trim(prefix)
    else
      write(6, '(A)', advance='no') colorize('==> ', color_fg='blue') // trim(prefix)
    end if

    iter = hash_table_iterator(diags)
    do while (.not. iter%ended())
      select type (value => iter%value)
      type is (integer)
        write(6, '(X, A)', advance='no') trim(to_str(value))
      type is (real(4))
        write(6, '(X, A)', advance='no') trim(to_str(value, 14, 20))
      type is (real(8))
        write(6, '(X, A)', advance='no') trim(to_str(value, 14, 20))
      class default
        write(6, '(X, A)', advance='no') iter%key
      end select
      call iter%next()
    end do
    write(6, *)
  end subroutine log_print_diag

  subroutine log_print(message)
    character(*), intent(in) :: message

    logical is_redirected
    is_redirected = (isatty(6) == 0)

#ifdef DIDA_SW
    mytime = ' '
    mydate = ' '
#else
    call date_and_time(mydate, mytime)
#endif
    call log_refresh_ts()

    if (is_redirected) then
#ifdef LOG_MINFO
      if(atm_groupmember%atm_subgid .eq. (DA_Color + 1)) then
        write(fid, '("[", A7, "]","[", A25, "]", A)') "===> ", trim(myts), &
           "[M: DA"// "][RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "// trim(message)
      else
        write(fid, '("[", A7, "]","[", A25, "]",  A)') '===> ', trim(myts),  &
              "[M: ATMGROUP"// " " //to_str(atm_groupmember%atm_subgid) // &
              "/" // to_str(atm_ensemble_group) //")"// "]" // &
              "[RANK: " // to_str(atm_groupmember%atm_subrank) // &
              "/" // to_str(atm_groupmember%atm_subsize) //"] "//trim(message)
      end if
#else
      write(6, '(A)') '==> ' // trim(message)
#endif
    else
      write(6, '(A)') colorize('==> ', color_fg='blue') // trim(message)
    end if
  end subroutine log_print

  subroutine log_print_root(message)
    character(*), intent(in) :: message
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)
#ifdef LOG_MINFO
    if(atm_groupmember%atm_subrank == 0) then
#else
    if(myrank == 0) then
#endif
      call log_print(message)
    end if
  end subroutine

  subroutine log_print_master(message)
    character(*), intent(in) :: message
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)

#ifdef DIDA_SW
    mytime = ' '
    mydate = ' '
#else
    call date_and_time(mydate, mytime)
#endif
    call log_refresh_ts()

    if(myrank == 0) then
#ifdef LOG_MINFO
          write(fid, '("[", A7, "]","[", A25, "]", A)') '===> ', &
              trim(myts), "[M: COUPLER] " // trim(message)
#else
      write(6, '(A)') '==> ' // trim(message)
#endif
    end if
  end subroutine

  subroutine log_notice_root(message, file, line)
    character(*), intent(in) :: message
    character(*), intent(in), optional :: file
    integer, intent(in), optional :: line
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)
#ifdef LOG_MINFO
    if(atm_groupmember%atm_subrank == 0) then
#else
    if(myrank == 0) then
#endif
      log_from_root = .true.
      call log_notice(message, file, line)
      log_from_root = .false.
    end if
  end subroutine

  subroutine log_warning_root(message, file, line)
    character(*), intent(in) :: message
    character(*), intent(in), optional :: file
    integer, intent(in), optional :: line
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)
#ifdef LOG_MINFO
    if(atm_groupmember%atm_subrank == 0) then
#else
    if(myrank == 0) then
#endif
      call log_warning(message, file, line)
    end if
  end subroutine

  subroutine log_error_root(message, file, line)
    character(*), intent(in) :: message
    character(*), intent(in), optional :: file
    integer, intent(in), optional :: line
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)
#ifdef LOG_MINFO
    if(atm_groupmember%atm_subrank == 0) then
#else
    if(myrank == 0) then
#endif
      call log_error(message, file, line)
    end if
  end subroutine

  subroutine log_print_namelist()
    call log_print_root("=========== total namelists ========")
    call log_print_root("case_name          :" // case_name)
    call log_print_root("redis_address      :" // (redis_address))
    call log_print_root("atm_mpas_sceneid   :" // (atm_mpas_sceneid   ))
    call log_print_root("num_lon            :" // to_str(num_lon            ))
    call log_print_root("num_lat            :" // to_str(num_lat            ))
    call log_print_root("num_lev            :" // to_str(num_lev            ))
    call log_print_root("atm_mpas2atm_time  :" // (atm_mpas2atm_time  ))
    call log_print_root("atm_phase_diff     :" // to_str(atm_phase_diff     ))
    call log_print_root("da_endnn_in_seconds:" // to_str(da_endnn_in_seconds))
    call log_print_root("da_start_time      :" // to_str(da_start_time      ))
    call log_print_root("end_time           :" // to_str(end_time           ))
    call log_print_root("da_in_seconds      :" // to_str(da_in_seconds      ))
    call log_print_root("atm_ensemble_total :" // to_str(atm_ensemble_total ))
    call log_print_root("atm_ensemble_group :" // to_str(atm_ensemble_group ))
    call log_print_root("da_ensemble        :" // to_str(da_ensemble        ))
    call log_print_root("da_var_name        :" // (da_var_name        ))
    call log_print_root("da_asynchronous    :" // to_str(da_asynchronous    ))
    call log_print_root("da_mode            :" // to_str(da_mode            ))
    call log_print_root("atm_group          :" // to_str(atm_group          ))
    call log_print_root("atm_group_num      :" // to_str(atm_group_num      ))
    call log_print_root("atm_stride         :" // to_str(atm_stride         ))
    call log_print_root("atm_root           :" // to_str(atm_root           ))
    call log_print_root("da_group           :" // to_str(da_group           ))
    call log_print_root("da_group_num       :" // to_str(da_group_num       ))
    call log_print_root("da_stride          :" // to_str(da_stride          ))
    call log_print_root("da_proc_partition  :" // trim(da_proc_partition))
    call log_print_root("da_root            :" // to_str(da_root            ))
  end subroutine

  subroutine log_print_couplerinfo()
    call log_print_root("=========== COUPLER INFO ========")
    call log_print_root("Total PROCS        :" // to_str(cinfo%globalsize))
    call log_print_root("ATM TOTAL PROCS    :" // to_str(cinfo%atm_np))
    call log_print_root("DA TOTAL PROCS     :" // to_str(cinfo%da_np))
    call log_print_root("MCT ncomps         :" // to_str(cinfo%ncomps))
    call log_print_root("ATM comps          :" // to_str(cinfo%atm_comps))
    call log_print_root("DA comps           :" // to_str(cinfo%da_comps))
  end subroutine

end module coupler_log
