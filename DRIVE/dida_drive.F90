program dida

  use mpi
  use coupler_config
  use coupler_mod
  use coupler_log
  use flogger
  ! use gmcore_mod
  use da_parallel
  use da_coupler
  use nn_coupler
  use fe_coupler
  use dragon_coupler, only: dragon_enabled, dragon_role, dragon_finish
  use string
  use dida_timing_mod
  use letkf_workspace_mod

  implicit none

  ! ============================================================
  ! 派生类型：存储peer的网格重叠信息
  ! ============================================================
  type peer_overlap_t
    integer :: peer_rank            ! peer进程的world rank
    integer :: peer_color           ! peer进程的color (DA_Color或NN_Color)
    integer :: overlap_xst          ! 重叠区域经度起点
    integer :: overlap_xed          ! 重叠区域经度终点
    integer :: overlap_yst          ! 重叠区域纬度起点
    integer :: overlap_yed          ! 重叠区域纬度终点
    integer :: overlap_memst        ! 重叠区域集合成员起点
    integer :: overlap_memed        ! 重叠区域集合成员终点
  end type peer_overlap_t

  ! ============================================================
  ! 派生类型：存储peer的MPI通信描述信息
  ! ============================================================
  type peer_comm_desc_t
    integer :: payload_count        ! overlap区域的元素数量
    integer :: src_rank             ! 源进程的world rank (发送方)
    integer :: dst_rank             ! 目标进程的world rank (接收方)
    integer :: forwarder_rank       ! 转发进程的world rank (-1表示直接通信)
  end type peer_comm_desc_t

  integer :: i, ierr
  integer :: env_status, summary_rank
  character(len=16) :: test_env
  character(256) namelist_path_dida, namelist_path_ATM
  real(8) :: t0, t1
  real(8) :: tpn0, tpn1
  real(8) :: elapsed
  real(8) :: elapsedpn
  character(8) :: mpi_init_date
  character(10) :: mpi_init_time
  character(len=32) :: mpi_ts_str
  character(len=24) :: mpi_elapsed_str
  character(len=512) :: mpi_init_banner
  character(len=512) :: mpi_barrier_banner

  call MPI_INIT(ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, globalsize, ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, myglobalrank, ierr)

  call date_and_time(date=mpi_init_date, time=mpi_init_time)
  mpi_ts_str = mpi_init_date(1:4)//'-'//mpi_init_date(5:6)//'-'//mpi_init_date(7:8)//' '// &
    mpi_init_time(1:2)//':'//mpi_init_time(3:4)//':'//mpi_init_time(5:10)

  ! rank 0：MPI 初始化消息（buffer 一次打印）
  if (myglobalrank == 0) then
    mpi_init_banner = new_line('a')//'----------------------------------------------------------------'//new_line('a')// &
      ' [DIDA] MPI_INIT finished'//new_line('a')// &
      '        local timestamp: '//trim(mpi_ts_str)//new_line('a')// &
      '----------------------------------------------------------------'//new_line('a')
    print '(a)', trim(mpi_init_banner)
  end if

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

  ! post-MPI_INIT barrier：rank 0 墙钟耗时（barrier 后再用 buffer 打印）
  if (.not. ai_use_python) then
    t0 = MPI_Wtime()
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    t1 = MPI_Wtime()
    elapsed = t1 - t0

    ! tpn0 = MPI_Wtime()
    ! call MPI_Barrier(MPI_COMM_WORLD, ierr)
    ! tpn1 = MPI_Wtime()
    ! elapsedpn = tpn1 - tpn0
    ! if (myglobalrank == 0) then
    !   write (*, '(a,f14.6,a)') ' [DIDA] second MPI_Barrier elapsed: ', elapsedpn, ' s'
    ! end if

    ! tpn0 = MPI_Wtime()
    ! call MPI_Barrier(MPI_COMM_WORLD, ierr)
    ! tpn1 = MPI_Wtime()
    ! elapsedpn = tpn1 - tpn0
    ! if (myglobalrank == 0) then
    !   write (*, '(a,f14.6,a)') ' [DIDA] third MPI_Barrier elapsed: ', elapsedpn, ' s'
    ! end if

    if (myglobalrank == 0) then
      call date_and_time(date=mpi_init_date, time=mpi_init_time)
      mpi_ts_str = mpi_init_date(1:4)//'-'//mpi_init_date(5:6)//'-'//mpi_init_date(7:8)//' '// &
        mpi_init_time(1:2)//':'//mpi_init_time(3:4)//':'//mpi_init_time(5:10)
      write (mpi_elapsed_str, '(f14.6)') elapsed
      mpi_barrier_banner = new_line('a')//'----------------------------------------------------------------'//new_line('a')// &
        ' [DIDA] MPI post-MPI_INIT barrier (rank 0 wall time)'//new_line('a')// &
        '        local timestamp: '//trim(mpi_ts_str)//new_line('a')// &
        '        elapsed: '//trim(adjustl(mpi_elapsed_str))//' s'//new_line('a')// &
        '----------------------------------------------------------------'//new_line('a')
      print '(a)', trim(mpi_barrier_banner)
    end if
  end if
  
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
    if (trim(test_env) .eq. "overlap") then
      call log_print_master("BEGIN: Test test_env="//trim(test_env))
      call test_grid_overlap()
      call log_print_master("END: Test Directly exit program.")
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
    call dida_timing_init(atm_groupmember%atm_subrank, "DA")
    call GPTLstart("da")

    ! call letkf_core_workspace_init(16, atm_groupmember%atm_subcomm)

    call begin_log_and_timing(TID_INIT_DA_PARALLEL)
    call GPTLstart("init_da_parallel")
    call init_da_parallel(namelist_path_dida, atm_groupmember%atm_subcomm)
    call GPTLstop("init_da_parallel")
    call end_log_and_timing(TID_INIT_DA_PARALLEL)

    call begin_log_and_timing(TID_INIT_DA_COUPLER)
    call GPTLstart("init_da_coupler")
    call init_da_coupler(atm_groupmember%atm_subcomm)
    call GPTLstop("init_da_coupler")
    call end_log_and_timing(TID_INIT_DA_COUPLER)

    call begin_log_and_timing(TID_DAFATM_COUPLING)
    call dafatm_coupling(atm_groupmember%atm_subcomm)
    call end_log_and_timing(TID_DAFATM_COUPLING)

    call GPTLstop("da")
    call dida_timing_print_summary()
  end if
#endif

  if (.not. ai_use_python) then
    if (atm_gcolor(cinfo%globalrank) .eq. NN_Color .and. .not. ai_share_process) then
      call dida_timing_init(atm_groupmember%atm_subrank, "NN")

      call GPTLstart("nn")
      call begin_log_and_timing(TID_NN_INIT_DRV)
      call GPTLstart("nn_init")
      call nn_init(atm_groupmember%atm_subcomm)
      call GPTLstop("nn_init")
      call end_log_and_timing(TID_NN_INIT_DRV)

      call begin_log_and_timing(TID_NN_RUN_DRV)
      call GPTLstart("nn_run")
      call nn_run(atm_groupmember%atm_subcomm)
      call GPTLstop("nn_run")
      call end_log_and_timing(TID_NN_RUN_DRV)

      call begin_log_and_timing(TID_NN_FINAL_DRV)
      call GPTLstart("nn_final")
      call nn_final()
      call GPTLstop("nn_final")
      call end_log_and_timing(TID_NN_FINAL_DRV)
      call GPTLstop("nn")

      call dida_timing_print_summary()

      if (fe_enabled()) then
        ! Engine two-task mode: this follower never reaches the tail below
        ! (the DA task keeps writing dida.summary there), so print this
        ! task's summary under a role-specific name, then park: a coupled
        ! follower returning on its own is a lifecycle protocol failure.
        if (GPTLpr_summary_enabled) then
          call GPTLpr_summary_file(MPI_COMM_WORLD, "dida-nn.summary")
        end if
        ! gtc3: every NN rank publishes its final confirmation and releases
        ! its data client before parking; DA rank 0 collects them.
        call nn_gtc3_close(atm_groupmember%atm_subcomm)
        call fe_park(atm_groupmember%atm_subcomm)
      end if
    end if
  else
    if (atm_gcolor(cinfo%globalrank) .eq. DEFAULT_Color) then
      call log_print_root("SOME NODES ARE FREE IN DEFAULE COMM!")
      call Default_driver(atm_groupmember%atm_subcomm)
      call clean_default_coupler()
    end if
  end if

  if (dragon_enabled()) call dragon_finish(MPI_COMM_WORLD)
  t1 = MPI_Wtime()
  elapsed = t1 - t0

  call log_print_master("BEGIN: DIDA GPTL summary")
  ! Dragon's two worlds both finalize normally and can share the same output directory.
  summary_rank = myglobalrank
  if (dragon_enabled() .and. dragon_role() == 'nn') summary_rank = da_group*da_group_num + myglobalrank
  if (GPTLpr_enabled .and. summary_rank < 512) call GPTLpr(summary_rank)
  if (GPTLpr_summary_enabled .and. .not. ai_use_python) then
    if (dragon_enabled() .and. dragon_role() == 'nn') then
      call GPTLpr_summary_file(MPI_COMM_WORLD, "dida-nn.summary")
    else
      call GPTLpr_summary_file(MPI_COMM_WORLD, "dida.summary")
    end if
  end if
  call log_print_master("END: DIDA GPTL summary")
  call GPTLfinalize()
  call log_print_master("END: DIDA Program")
  call log_print_master('DIDA elapsed time (s): '//to_str(elapsed, 8))
  call MPI_Finalize(ierr)

contains

  ! ============================================================
  ! 主子程序：计算LETKF(DA)和AI(NN)的网格重叠
  ! 通过MPI_Allgather收集所有进程的区域信息，然后计算与不同color进程的重叠
  ! 重叠条件：lon、lat、member三个维度都必须有交集
  ! ============================================================
  subroutine calc_letkf_ai_grid_overlap(mpi_comm, my_color, &
                                        my_xst, my_xed, my_yst, my_yed, my_memst, my_memed, &
                                        num_lon, num_lat, num_lev, &
                                        num_peers, my_peers, my_comm_descs, verbose)
    implicit none
    integer, intent(in) :: mpi_comm            ! MPI通信域 (通常是MPI_COMM_WORLD)
    integer, intent(in) :: my_color            ! 本进程的color (DA_Color或NN_Color)
    integer, intent(in) :: my_xst, my_xed      ! 本进程负责的经度范围
    integer, intent(in) :: my_yst, my_yed      ! 本进程负责的纬度范围
    integer, intent(in) :: my_memst, my_memed  ! 本进程负责的集合成员范围
    integer, intent(in) :: num_lon             ! 全场经度数 (未使用，保留用于未来扩展)
    integer, intent(in) :: num_lat             ! 全场纬度数 (未使用，保留用于未来扩展)
    integer, intent(in) :: num_lev             ! 层数
    integer, intent(out) :: num_peers          ! 输出：peer数量
    type(peer_overlap_t), allocatable, intent(out) :: my_peers(:)       ! 输出：网格重叠信息数组
    type(peer_comm_desc_t), allocatable, intent(out) :: my_comm_descs(:) ! 输出：通信描述信息数组
    logical, intent(in), optional :: verbose   ! 可选：是否打印调试信息

    integer, parameter :: GATHER_SIZE = 7
    integer :: my_data(GATHER_SIZE)
    integer, allocatable :: all_data(:)
    integer :: world_rank, world_size, ierr
    integer :: i, count
    integer :: peer_rank, peer_color
    integer :: peer_xst, peer_xed, peer_yst, peer_yed
    integer :: peer_mem_st, peer_mem_ed
    logical :: do_print

    ! 本地数组维度
    integer :: my_nlev

    ! overlap区域大小计算变量
    integer :: overlap_nx, overlap_ny, overlap_nmem

    ! 处理可选参数
    do_print = .false.
    if (present(verbose)) do_print = verbose

    call MPI_Comm_rank(mpi_comm, world_rank, ierr)
    call MPI_Comm_size(mpi_comm, world_size, ierr)

    my_nlev = num_lev

    my_data(1) = my_color
    my_data(2) = my_xst
    my_data(3) = my_xed
    my_data(4) = my_yst
    my_data(5) = my_yed
    my_data(6) = my_memst
    my_data(7) = my_memed
    allocate(all_data(world_size * GATHER_SIZE))
    call MPI_Allgather(my_data, GATHER_SIZE, MPI_INTEGER, &
                       all_data, GATHER_SIZE, MPI_INTEGER, &
                       mpi_comm, ierr)

    ! 第一遍：统计有多少个peer与自己有重叠 (color不同且三维都有交集)
    count = 0
    do i = 0, world_size - 1
      peer_color = all_data(i * GATHER_SIZE + 1)
      if (peer_color /= my_color) then
        peer_xst = all_data(i * GATHER_SIZE + 2)
        peer_xed = all_data(i * GATHER_SIZE + 3)
        peer_yst = all_data(i * GATHER_SIZE + 4)
        peer_yed = all_data(i * GATHER_SIZE + 5)
        peer_mem_st = all_data(i * GATHER_SIZE + 6)
        peer_mem_ed = all_data(i * GATHER_SIZE + 7)
        if (my_xst <= peer_xed .and. my_xed >= peer_xst .and. &
            my_yst <= peer_yed .and. my_yed >= peer_yst .and. &
            my_memst <= peer_mem_ed .and. my_memed >= peer_mem_st) then
          count = count + 1
        end if
      end if
    end do
    num_peers = count

    ! 第二遍：填充peer信息和通信描述
    allocate(my_peers(num_peers))
    allocate(my_comm_descs(num_peers))

    count = 0
    do i = 0, world_size - 1
      peer_rank = i
      peer_color = all_data(i * GATHER_SIZE + 1)
      if (peer_color /= my_color) then
        peer_xst = all_data(i * GATHER_SIZE + 2)
        peer_xed = all_data(i * GATHER_SIZE + 3)
        peer_yst = all_data(i * GATHER_SIZE + 4)
        peer_yed = all_data(i * GATHER_SIZE + 5)
        peer_mem_st = all_data(i * GATHER_SIZE + 6)
        peer_mem_ed = all_data(i * GATHER_SIZE + 7)
        if (my_xst <= peer_xed .and. my_xed >= peer_xst .and. &
            my_yst <= peer_yed .and. my_yed >= peer_yst .and. &
            my_memst <= peer_mem_ed .and. my_memed >= peer_mem_st) then
          count = count + 1
          my_peers(count)%peer_rank = peer_rank
          my_peers(count)%peer_color = peer_color
          my_peers(count)%overlap_xst = max(my_xst, peer_xst)
          my_peers(count)%overlap_xed = min(my_xed, peer_xed)
          my_peers(count)%overlap_yst = max(my_yst, peer_yst)
          my_peers(count)%overlap_yed = min(my_yed, peer_yed)
          my_peers(count)%overlap_memst = max(my_memst, peer_mem_st)
          my_peers(count)%overlap_memed = min(my_memed, peer_mem_ed)

          ! 计算 overlap 区域大小
          overlap_nx = my_peers(count)%overlap_xed - my_peers(count)%overlap_xst + 1
          overlap_ny = my_peers(count)%overlap_yed - my_peers(count)%overlap_yst + 1
          overlap_nmem = my_peers(count)%overlap_memed - my_peers(count)%overlap_memst + 1

          ! payload_count = overlap区域元素总数 (lon * lat * lev * mem)
          my_comm_descs(count)%payload_count = overlap_nx * overlap_ny * my_nlev * overlap_nmem

          ! src_rank 和 dst_rank 取决于本进程的角色
          ! DA进程发送数据给NN进程，NN进程从DA进程接收数据
          if (my_color == DA_Color) then
            my_comm_descs(count)%src_rank = world_rank   ! DA是发送方
            my_comm_descs(count)%dst_rank = peer_rank    ! NN是接收方
          else
            my_comm_descs(count)%src_rank = peer_rank    ! DA是发送方
            my_comm_descs(count)%dst_rank = world_rank   ! NN是接收方
          end if
          my_comm_descs(count)%forwarder_rank = -1       ! 暂时不使用转发

          ! 打印该peer的调试信息
          if (do_print) then
            call log_print_master("  peer["//to_str(count)//"]: rank="//to_str(my_peers(count)%peer_rank)// &
                            " color="//to_str(my_peers(count)%peer_color)// &
                            " overlap_lon["//to_str(my_peers(count)%overlap_xst)//":"//to_str(my_peers(count)%overlap_xed)//"]"// &
                            " overlap_lat["//to_str(my_peers(count)%overlap_yst)//":"//to_str(my_peers(count)%overlap_yed)//"]"// &
                            " overlap_mem["//to_str(my_peers(count)%overlap_memst)//":"//to_str(my_peers(count)%overlap_memed)//"]"// &
                            " payload_count="//to_str(my_comm_descs(count)%payload_count))
          end if
        end if
      end if
    end do

    deallocate(all_data)

    ! 打印汇总信息
    if (do_print) then
      call log_print_master("calc_letkf_ai_grid_overlap: my_range lon["//to_str(my_xst)//":"//to_str(my_xed)//"]"// &
                      " lat["//to_str(my_yst)//":"//to_str(my_yed)//"]"// &
                      " mem["//to_str(my_memst)//":"//to_str(my_memed)//"]"// &
                      " num_peers="//to_str(num_peers))
    end if

  end subroutine calc_letkf_ai_grid_overlap

  ! ============================================================
  ! 辅助子程序：计算并填充forwarder_rank
  ! 采用分组对齐策略：DA进程按nn_size分组，组内第i个DA作为发往NN[i]的forwarder
  ! ============================================================
  subroutine calc_forwarder_mapping(mpi_comm, my_color, sender_color, recv_color, &
                                    num_peers, my_comm_descs)
    implicit none
    integer, intent(in) :: mpi_comm             ! MPI通信域
    integer, intent(in) :: my_color             ! 本进程的color
    integer, intent(in) :: sender_color         ! 发送方的color
    integer, intent(in) :: recv_color           ! 接收方的color
    integer, intent(in) :: num_peers            ! peer数量
    type(peer_comm_desc_t), intent(inout) :: my_comm_descs(:)  ! 通信描述数组

    integer :: world_rank, world_size, ierr
    integer :: i, j, recv_idx
    integer :: group_size, group_idx, slot, fwd_sender_local_idx
    integer :: my_sender_local_idx
    integer :: dst_recv_rank, src_sender_rank
    logical :: is_sender, is_receiver

    ! 收集所有进程的color
    integer, allocatable :: all_colors(:)
    integer :: sender_size, recv_size
    integer, allocatable :: sender_ranks(:), recv_ranks(:)

    if (num_peers <= 0) return

    call MPI_Comm_rank(mpi_comm, world_rank, ierr)
    call MPI_Comm_size(mpi_comm, world_size, ierr)

    is_sender = (my_color == sender_color)
    is_receiver = (my_color == recv_color)

    ! 收集所有进程的color
    allocate(all_colors(0:world_size-1))
    call MPI_Allgather(my_color, 1, MPI_INTEGER, all_colors, 1, MPI_INTEGER, mpi_comm, ierr)

    ! 构建sender_ranks和recv_ranks数组
    sender_size = 0
    recv_size = 0
    do i = 0, world_size - 1
      if (all_colors(i) == sender_color) sender_size = sender_size + 1
      if (all_colors(i) == recv_color) recv_size = recv_size + 1
    end do

    allocate(sender_ranks(sender_size))
    allocate(recv_ranks(recv_size))
    sender_size = 0
    recv_size = 0
    do i = 0, world_size - 1
      if (all_colors(i) == sender_color) then
        sender_size = sender_size + 1
        sender_ranks(sender_size) = i
      end if
      if (all_colors(i) == recv_color) then
        recv_size = recv_size + 1
        recv_ranks(recv_size) = i
      end if
    end do

    if (is_sender) then
      ! Sender进程：计算本进程在Sender组内的索引
      my_sender_local_idx = -1
      do i = 1, sender_size
        if (sender_ranks(i) == world_rank) then
          my_sender_local_idx = i
          exit
        end if
      end do

      ! 分组对齐策略
      group_size = recv_size
      group_idx = (my_sender_local_idx - 1) / group_size  ! 0-based组号

      do i = 1, num_peers
        dst_recv_rank = my_comm_descs(i)%dst_rank
        ! 找到dst_recv在recv_ranks中的索引
        recv_idx = -1
        do j = 1, recv_size
          if (recv_ranks(j) == dst_recv_rank) then
            recv_idx = j
            exit
          end if
        end do

        ! 计算forwarder
        slot = recv_idx
        fwd_sender_local_idx = group_idx * group_size + slot
        if (fwd_sender_local_idx > sender_size) then
          fwd_sender_local_idx = mod(fwd_sender_local_idx - 1, sender_size) + 1
        end if
        my_comm_descs(i)%forwarder_rank = sender_ranks(fwd_sender_local_idx)
      end do

    else if (is_receiver) then
      ! Receiver进程：根据src_sender计算其对应的forwarder
      do i = 1, num_peers
        src_sender_rank = my_comm_descs(i)%src_rank
        ! 找到src_sender在sender_ranks中的索引
        my_sender_local_idx = -1
        do j = 1, sender_size
          if (sender_ranks(j) == src_sender_rank) then
            my_sender_local_idx = j
            exit
          end if
        end do

        ! 找到本Receiver在recv_ranks中的索引
        recv_idx = -1
        do j = 1, recv_size
          if (recv_ranks(j) == world_rank) then
            recv_idx = j
            exit
          end if
        end do

        ! 计算forwarder (与Sender侧相同的逻辑)
        group_size = recv_size
        group_idx = (my_sender_local_idx - 1) / group_size
        slot = recv_idx
        fwd_sender_local_idx = group_idx * group_size + slot
        if (fwd_sender_local_idx > sender_size) then
          fwd_sender_local_idx = mod(fwd_sender_local_idx - 1, sender_size) + 1
        end if
        my_comm_descs(i)%forwarder_rank = sender_ranks(fwd_sender_local_idx)
      end do
    end if

    deallocate(all_colors)
    deallocate(sender_ranks)
    deallocate(recv_ranks)

  end subroutine calc_forwarder_mapping

  ! ============================================================
  ! 辅助子程序：将overlap区域数据打包到连续缓冲区
  ! 打包顺序 (Fortran order): lon变化最快, 然后lat, lev, mem
  ! 最内层使用数组切片赋值，充分利用lon维度的连续性
  ! ============================================================
  subroutine pack_overlap_segment(data_array, my_xst, my_yst, my_memst, &
                                  ov_xst, ov_xed, ov_yst, ov_yed, ov_mst, ov_med, &
                                  buf)
    implicit none
    integer(8), intent(in) :: data_array(:,:,:,:)     ! (lon, lat, lev, mem)
    integer, intent(in) :: my_xst, my_yst, my_memst   ! 本进程的全局坐标起点
    integer, intent(in) :: ov_xst, ov_xed             ! overlap区域的经度范围 (全局坐标)
    integer, intent(in) :: ov_yst, ov_yed             ! overlap区域的纬度范围 (全局坐标)
    integer, intent(in) :: ov_mst, ov_med             ! overlap区域的成员范围 (全局坐标)
    integer(8), intent(out) :: buf(:)                 ! 输出缓冲区

    integer :: nx, ix1, ix2
    integer :: im, iz, iy
    integer :: lm, ly
    integer :: pos

    nx  = ov_xed - ov_xst + 1
    ix1 = ov_xst - my_xst + 1     ! 本地经度起始索引
    ix2 = ix1 + nx - 1            ! 本地经度结束索引
    pos = 1

    do im = ov_mst, ov_med
      lm = im - my_memst + 1      ! 本地成员索引
      do iz = 1, size(data_array, 3)
        do iy = ov_yst, ov_yed
          ly = iy - my_yst + 1    ! 本地纬度索引
          buf(pos:pos+nx-1) = data_array(ix1:ix2, ly, iz, lm)
          pos = pos + nx
        end do
      end do
    end do
  end subroutine pack_overlap_segment

  ! ============================================================
  ! 辅助子程序：将连续缓冲区数据解包到overlap区域
  ! 解包顺序与打包顺序一致 (Fortran order): lon变化最快
  ! ============================================================
  subroutine unpack_overlap_segment(buf, data_array, my_xst, my_yst, my_memst, &
                                    ov_xst, ov_xed, ov_yst, ov_yed, ov_mst, ov_med)
    implicit none
    integer(8), intent(in) :: buf(:)                  ! 输入缓冲区
    integer(8), intent(inout) :: data_array(:,:,:,:) ! (lon, lat, lev, mem)
    integer, intent(in) :: my_xst, my_yst, my_memst  ! 本进程的全局坐标起点
    integer, intent(in) :: ov_xst, ov_xed            ! overlap区域的经度范围 (全局坐标)
    integer, intent(in) :: ov_yst, ov_yed            ! overlap区域的纬度范围 (全局坐标)
    integer, intent(in) :: ov_mst, ov_med            ! overlap区域的成员范围 (全局坐标)

    integer :: nx, ix1, ix2
    integer :: im, iz, iy
    integer :: lm, ly
    integer :: pos

    nx  = ov_xed - ov_xst + 1
    ix1 = ov_xst - my_xst + 1     ! 本地经度起始索引
    ix2 = ix1 + nx - 1            ! 本地经度结束索引
    pos = 1

    do im = ov_mst, ov_med
      lm = im - my_memst + 1      ! 本地成员索引
      do iz = 1, size(data_array, 3)
        do iy = ov_yst, ov_yed
          ly = iy - my_yst + 1    ! 本地纬度索引
          data_array(ix1:ix2, ly, iz, lm) = buf(pos:pos+nx-1)
          pos = pos + nx
        end do
      end do
    end do
  end subroutine unpack_overlap_segment

  ! ============================================================
  ! 子程序：执行网格数据传输 (naive版本，直接通信，无forwarder)
  ! 根据本进程的color和peer的color决定发送或接收
  ! sender_color -> recv_color 方向传输
  ! 使用手动打包/解包方式传输overlap区域数据
  ! ============================================================
  subroutine grid_transfer_naive(mpi_comm, my_color, sender_color, recv_color, &
                                 my_xst, my_yst, my_memst, &
                                 num_peers, my_peers, my_comm_descs, data_array, tag)
    implicit none
    integer, intent(in) :: mpi_comm             ! MPI通信域
    integer, intent(in) :: my_color             ! 本进程的color
    integer, intent(in) :: sender_color         ! 发送方的color
    integer, intent(in) :: recv_color           ! 接收方的color
    integer, intent(in) :: my_xst, my_yst       ! 本进程的全局坐标起点
    integer, intent(in) :: my_memst             ! 本进程的成员起点
    integer, intent(in) :: num_peers            ! peer数量
    type(peer_overlap_t), intent(in) :: my_peers(:)         ! 网格重叠信息数组
    type(peer_comm_desc_t), intent(in) :: my_comm_descs(:)  ! 通信描述数组
    integer(8), intent(inout) :: data_array(:,:,:,:)        ! 数据数组 (lon, lat, lev, mem)
    integer, intent(in) :: tag                  ! MPI消息tag

    integer, allocatable :: send_reqs(:), recv_reqs(:)
    integer(8), allocatable :: send_bufs(:), recv_bufs(:)
    integer, allocatable :: send_offsets(:), recv_offsets(:)
    integer :: i, ierr, send_count, recv_count
    integer :: world_rank
    integer :: total_send_size, total_recv_size
    integer :: payload_count

    if (num_peers <= 0) return

    call MPI_Comm_rank(mpi_comm, world_rank, ierr)

    ! 统计发送和接收数量，计算缓冲区大小
    send_count = 0
    recv_count = 0
    total_send_size = 0
    total_recv_size = 0

    do i = 1, num_peers
      if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
        send_count = send_count + 1
        total_send_size = total_send_size + my_comm_descs(i)%payload_count
      else if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
        recv_count = recv_count + 1
        total_recv_size = total_recv_size + my_comm_descs(i)%payload_count
      end if
    end do

    ! 分配发送缓冲区并打包
    if (send_count > 0) then
      allocate(send_bufs(total_send_size))
      allocate(send_offsets(num_peers))
      allocate(send_reqs(send_count))

      total_send_size = 0
      do i = 1, num_peers
        send_offsets(i) = total_send_size
        if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
          payload_count = my_comm_descs(i)%payload_count
          call pack_overlap_segment(data_array, my_xst, my_yst, my_memst, &
                                    my_peers(i)%overlap_xst, my_peers(i)%overlap_xed, &
                                    my_peers(i)%overlap_yst, my_peers(i)%overlap_yed, &
                                    my_peers(i)%overlap_memst, my_peers(i)%overlap_memed, &
                                    send_bufs(send_offsets(i)+1 : send_offsets(i)+payload_count))
          total_send_size = total_send_size + payload_count
        end if
      end do
    end if

    ! 分配接收缓冲区
    if (recv_count > 0) then
      allocate(recv_bufs(total_recv_size))
      allocate(recv_offsets(num_peers))
      allocate(recv_reqs(recv_count))

      total_recv_size = 0
      do i = 1, num_peers
        recv_offsets(i) = total_recv_size
        if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
          total_recv_size = total_recv_size + my_comm_descs(i)%payload_count
        end if
      end do
    end if

    ! 发送数据
    send_count = 0
    do i = 1, num_peers
      if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
        send_count = send_count + 1
        payload_count = my_comm_descs(i)%payload_count
        call MPI_Isend(send_bufs(send_offsets(i) + 1), payload_count, MPI_INTEGER8, &
                       my_comm_descs(i)%dst_rank, tag, mpi_comm, send_reqs(send_count), ierr)
      end if
    end do

    ! 接收数据
    recv_count = 0
    do i = 1, num_peers
      if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
        recv_count = recv_count + 1
        payload_count = my_comm_descs(i)%payload_count
        call MPI_Irecv(recv_bufs(recv_offsets(i) + 1), payload_count, MPI_INTEGER8, &
                       my_comm_descs(i)%src_rank, tag, mpi_comm, recv_reqs(recv_count), ierr)
      end if
    end do

    ! 等待接收完成并解包
    if (recv_count > 0) then
      call MPI_Waitall(recv_count, recv_reqs, MPI_STATUSES_IGNORE, ierr)
      do i = 1, num_peers
        if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
          payload_count = my_comm_descs(i)%payload_count
          call unpack_overlap_segment( &
            recv_bufs(recv_offsets(i)+1 : recv_offsets(i)+payload_count), &
            data_array, my_xst, my_yst, my_memst, &
            my_peers(i)%overlap_xst, my_peers(i)%overlap_xed, &
            my_peers(i)%overlap_yst, my_peers(i)%overlap_yed, &
            my_peers(i)%overlap_memst, my_peers(i)%overlap_memed)
        end if
      end do
      deallocate(recv_bufs)
      deallocate(recv_offsets)
      deallocate(recv_reqs)
    end if

    ! 等待发送完成并清理
    if (send_count > 0) then
      call MPI_Waitall(send_count, send_reqs, MPI_STATUSES_IGNORE, ierr)
      deallocate(send_bufs)
      deallocate(send_offsets)
      deallocate(send_reqs)
    end if

  end subroutine grid_transfer_naive

  ! ============================================================
  ! 子程序：执行两阶段网格数据传输
  ! Stage 1: Sender -> Forwarder (组内聚合)
  ! Stage 2: Forwarder -> Receiver (跨组传输)
  ! 通过forwarder聚合减少消息数量，从O(da*nn)降到O(da+nn)
  ! 注意：调用前需先调用 calc_forwarder_mapping 填充 forwarder_rank
  ! ============================================================
  subroutine grid_transfer_2stage(mpi_comm, my_color, sender_color, recv_color, &
                                  my_xst, my_yst, my_memst, &
                                  num_peers, my_peers, my_comm_descs, &
                                  data_array, tag)
    implicit none
    integer, intent(in) :: mpi_comm             ! MPI通信域
    integer, intent(in) :: my_color             ! 本进程的color
    integer, intent(in) :: sender_color         ! 发送方的color
    integer, intent(in) :: recv_color           ! 接收方的color
    integer, intent(in) :: my_xst, my_yst       ! 本进程的全局坐标起点 (经度, 纬度)
    integer, intent(in) :: my_memst             ! 本进程的成员起点
    integer, intent(in) :: num_peers            ! peer数量
    type(peer_overlap_t), intent(in) :: my_peers(:)         ! 网格重叠信息数组
    type(peer_comm_desc_t), intent(in) :: my_comm_descs(:)  ! 通信描述数组 (forwarder_rank已填充)
    integer(8), intent(inout) :: data_array(:,:,:,:)        ! 数据数组 (lon, lat, lev, mem)
    integer, intent(in) :: tag                  ! MPI消息tag基础值

    ! MPI变量
    integer :: world_rank, world_size, ierr
    logical :: is_sender, is_receiver

    ! Stage 1 描述信息
    ! desc = [payload_count, src_rank, forwarder_rank, dst_rank]
    integer, parameter :: DESC_SIZE = 4
    integer :: tag_desc_s1, tag_desc_s2, tag_payload_s1, tag_payload_s2
    integer, allocatable :: n_desc_per_fwd(:)      ! (world_size) 每个forwarder收到的描述数
    integer :: my_n_fwd_recv                       ! 本进程作为forwarder收到的描述数
    integer, allocatable :: n_desc_per_recv(:)    ! (world_size) 每个receiver收到的描述数
    integer, allocatable :: stage1_send_descs(:,:) ! (DESC_SIZE, num_peers) 发送的描述
    integer, allocatable :: fwd_recv_descs(:,:)    ! (DESC_SIZE, my_n_fwd_recv) forwarder收到的描述
    integer, allocatable :: stage1_desc_send_reqs(:)
    integer, allocatable :: stage2_desc_send_reqs(:)

    ! Forwarder缓冲区
    integer :: fwd_buf_total_size
    integer, allocatable :: fwd_buf_offsets(:)     ! (my_n_fwd_recv) 每个segment在fwd_buf中的偏移
    integer(8), allocatable :: fwd_buf(:)          ! forwarder接收缓冲区
    integer, allocatable :: fwd_recv_reqs(:)       ! forwarder接收请求

    ! 聚合发送 (Forwarder -> Receiver)
    integer :: n_unique_dst                        ! unique目标Receiver数量
    integer, allocatable :: seg_to_agg(:)          ! (my_n_fwd_recv) segment到聚合组的映射
    integer, allocatable :: agg_dst(:)             ! (n_unique_dst) 每个聚合组的目标Receiver
    integer, allocatable :: agg_count(:)           ! (n_unique_dst) 每个聚合组的元素数
    integer, allocatable :: agg_offset(:)          ! (n_unique_dst) 每个聚合组在agg_buf中的偏移
    integer(8), allocatable :: agg_buf(:)          ! 聚合发送缓冲区
    integer, allocatable :: bucket_pos(:)          ! (n_unique_dst) 每个bucket的写入位置
    integer, allocatable :: fwd_send_reqs(:)       ! forwarder发送请求

    ! Sender stage1发送
    integer, allocatable :: stage1_payload_send_reqs(:)
    integer(8), allocatable :: send_buf(:)            ! 发送缓冲区 (连续)
    integer, allocatable :: send_offsets(:)           ! 每个peer在send_buf中的偏移
    integer :: total_send_size                        ! send_buf总大小

    ! Receiver接收
    integer :: n_stage2_recv                       ! Receiver收到的描述数 (通过Allreduce获取)
    integer, allocatable :: stage2_recv_descs(:,:) ! (DESC_SIZE, n_stage2_recv)
    integer :: recv_total_size
    integer, allocatable :: recv_offsets(:)        ! (n_stage2_recv)
    integer :: n_fwd_for_recv                      ! 向本Receiver发送数据的forwarder数量
    integer, allocatable :: recv_fwd_ranks(:)      ! (n_fwd_for_recv) forwarder的rank
    integer, allocatable :: recv_fwd_counts(:)     ! (n_fwd_for_recv) 每个forwarder发送的元素数
    integer, allocatable :: recv_fwd_offsets(:)    ! (n_fwd_for_recv) 每个forwarder数据在recv_agg_buf中的偏移
    integer(8), allocatable :: recv_agg_buf(:)     ! Receiver聚合接收缓冲区
    integer, allocatable :: recv_agg_reqs(:)       ! Receiver接收请求

    ! 循环和临时变量
    integer :: i, j, min_idx, temp_desc(DESC_SIZE)
    integer :: fwd_rank, peer_idx, dst_rank
    integer :: src_rank, payload_count
    logical :: found

    if (num_peers <= 0 .and. my_color /= recv_color) return

    call MPI_Comm_rank(mpi_comm, world_rank, ierr)
    call MPI_Comm_size(mpi_comm, world_size, ierr)
    is_sender = (my_color == sender_color)
    is_receiver = (my_color == recv_color)

    ! 使用 tag 参数作为 base，避免与其他通信冲突
    tag_desc_s1    = tag + 0
    tag_desc_s2    = tag + 1
    tag_payload_s1 = tag + 2
    tag_payload_s2 = tag + 3

    ! ============================================================
    ! Phase 1: 描述信息分发 (Sender -> Forwarder)
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 1: 描述信息分发 (Sender -> Forwarder)")

    ! 统计每个forwarder将收到多少条描述 (在整个mpi_comm中统计)
    allocate(n_desc_per_fwd(0:world_size-1))
    n_desc_per_fwd = 0
    if (is_sender) then
      do i = 1, num_peers
        fwd_rank = my_comm_descs(i)%forwarder_rank
        n_desc_per_fwd(fwd_rank) = n_desc_per_fwd(fwd_rank) + 1
      end do
    end if

    ! Allreduce获取全局统计 (所有进程向每个forwarder发送的描述总数)
    call MPI_Allreduce(MPI_IN_PLACE, n_desc_per_fwd, world_size, &
                       MPI_INTEGER, MPI_SUM, mpi_comm, ierr)
    my_n_fwd_recv = n_desc_per_fwd(world_rank)

    if (is_sender) then
      ! Sender: 准备并发送描述信息
      allocate(stage1_send_descs(DESC_SIZE, num_peers))
      allocate(stage1_desc_send_reqs(num_peers))
      do i = 1, num_peers
        stage1_send_descs(1, i) = my_comm_descs(i)%payload_count
        stage1_send_descs(2, i) = world_rank                        ! src sender
        stage1_send_descs(3, i) = my_comm_descs(i)%forwarder_rank   ! forwarder
        stage1_send_descs(4, i) = my_comm_descs(i)%dst_rank         ! dst receiver
        call MPI_Isend(stage1_send_descs(1, i), DESC_SIZE, MPI_INTEGER, &
                       my_comm_descs(i)%forwarder_rank, tag_desc_s1, mpi_comm, &
                       stage1_desc_send_reqs(i), ierr)
      end do
    end if

    ! Forwarder: 接收描述信息
    if (my_n_fwd_recv > 0) then
      allocate(fwd_recv_descs(DESC_SIZE, my_n_fwd_recv))
      do i = 1, my_n_fwd_recv
        call MPI_Recv(fwd_recv_descs(1, i), DESC_SIZE, MPI_INTEGER, &
                      MPI_ANY_SOURCE, tag_desc_s1, mpi_comm, MPI_STATUS_IGNORE, ierr)
      end do

      ! 按dst排序，使同一目标的segment连续
      do i = 1, my_n_fwd_recv - 1
        min_idx = i
        do j = i + 1, my_n_fwd_recv
          if (fwd_recv_descs(4, j) < fwd_recv_descs(4, min_idx) .or. &
              (fwd_recv_descs(4, j) == fwd_recv_descs(4, min_idx) .and. &
               fwd_recv_descs(2, j) < fwd_recv_descs(2, min_idx))) then
            min_idx = j
          end if
        end do
        if (min_idx /= i) then
          temp_desc = fwd_recv_descs(:, i)
          fwd_recv_descs(:, i) = fwd_recv_descs(:, min_idx)
          fwd_recv_descs(:, min_idx) = temp_desc
        end if
      end do

      ! 计算fwd_buf偏移
      allocate(fwd_buf_offsets(my_n_fwd_recv))
      fwd_buf_total_size = 0
      do i = 1, my_n_fwd_recv
        fwd_buf_offsets(i) = fwd_buf_total_size
        fwd_buf_total_size = fwd_buf_total_size + fwd_recv_descs(1, i)
      end do
    end if

    if (is_sender) then
      call MPI_Waitall(num_peers, stage1_desc_send_reqs, MPI_STATUSES_IGNORE, ierr)
      deallocate(stage1_desc_send_reqs)
    end if
    deallocate(n_desc_per_fwd)

    ! DEBUG: 进程0打印发送和转发的详细信息
    if (world_rank == 0) then
      if (is_sender) then
        call log_notice("[2STAGE DEBUG] Rank 0 as SENDER, num_peers="//to_str(num_peers))
        do i = 1, num_peers
          call log_notice("[2STAGE DEBUG]   send["//to_str(i)//"]: "// &
                          "payload="//to_str(my_comm_descs(i)%payload_count)// &
                          ", dst="//to_str(my_comm_descs(i)%dst_rank)// &
                          ", via_fwd="//to_str(my_comm_descs(i)%forwarder_rank))
        end do
      end if
      if (my_n_fwd_recv > 0) then
        call log_notice("[2STAGE DEBUG] Rank 0 as FORWARDER, my_n_fwd_recv="//to_str(my_n_fwd_recv))
        do i = 1, my_n_fwd_recv
          call log_notice("[2STAGE DEBUG]   fwd["//to_str(i)//"]: "// &
                          "payload="//to_str(fwd_recv_descs(1, i))// &
                          ", src="//to_str(fwd_recv_descs(2, i))// &
                          ", fwd="//to_str(fwd_recv_descs(3, i))// &
                          " -> dst="//to_str(fwd_recv_descs(4, i))// &
                          ", offset="//to_str(fwd_buf_offsets(i)))
        end do
      end if
    end if

    ! ============================================================
    ! Phase 2: Forwarder聚合预处理
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 2: Forwarder聚合预处理")
    if (my_n_fwd_recv > 0) then
      allocate(fwd_buf(fwd_buf_total_size))
      allocate(fwd_recv_reqs(my_n_fwd_recv))

      ! 统计unique dst数量
      n_unique_dst = 0
      allocate(seg_to_agg(my_n_fwd_recv))
      do i = 1, my_n_fwd_recv
        if (i == 1) then
          n_unique_dst = 1
          seg_to_agg(i) = 1
        else
          if (fwd_recv_descs(4, i) /= fwd_recv_descs(4, i-1)) then
            n_unique_dst = n_unique_dst + 1
          end if
          seg_to_agg(i) = n_unique_dst
        end if
      end do

      ! 构建聚合计划
      allocate(agg_dst(n_unique_dst))
      allocate(agg_count(n_unique_dst))
      allocate(agg_offset(n_unique_dst))
      allocate(fwd_send_reqs(n_unique_dst))
      agg_count = 0
      do i = 1, my_n_fwd_recv
        j = seg_to_agg(i)
        if (agg_count(j) == 0) then
          agg_dst(j) = fwd_recv_descs(4, i)
        end if
        agg_count(j) = agg_count(j) + fwd_recv_descs(1, i)
      end do
      agg_offset(1) = 0
      do i = 2, n_unique_dst
        agg_offset(i) = agg_offset(i-1) + agg_count(i-1)
      end do

      allocate(agg_buf(fwd_buf_total_size))
      allocate(bucket_pos(n_unique_dst))
    end if

    ! ============================================================
    ! Phase 3: 描述信息转发 (Forwarder -> Receiver)
    ! Forwarder可以是sender或receiver进程
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 3: 描述信息转发 (Forwarder -> Receiver)")

    ! 统计每个receiver将收到多少条描述（来自forwarder转发）
    allocate(n_desc_per_recv(0:world_size-1))
    n_desc_per_recv = 0
    if (my_n_fwd_recv > 0) then
      do i = 1, my_n_fwd_recv
        dst_rank = fwd_recv_descs(4, i)
        n_desc_per_recv(dst_rank) = n_desc_per_recv(dst_rank) + 1
      end do
    end if

    ! Allreduce获取全局统计 (所有forwarder向每个receiver发送的描述总数)
    call MPI_Allreduce(MPI_IN_PLACE, n_desc_per_recv, world_size, &
                       MPI_INTEGER, MPI_SUM, mpi_comm, ierr)
    n_stage2_recv = n_desc_per_recv(world_rank)
    deallocate(n_desc_per_recv)

    ! Forwarder: 发送描述信息 (MPI_Isend)
    if (my_n_fwd_recv > 0) then
      allocate(stage2_desc_send_reqs(my_n_fwd_recv))
      do i = 1, my_n_fwd_recv
        dst_rank = fwd_recv_descs(4, i)
        call MPI_Isend(fwd_recv_descs(1, i), DESC_SIZE, MPI_INTEGER, &
                       dst_rank, tag_desc_s2, mpi_comm, &
                       stage2_desc_send_reqs(i), ierr)
      end do
    end if

    ! Receiver: 接收描述信息 (MPI_Recv 阻塞)
    if (is_receiver) then
      allocate(stage2_recv_descs(DESC_SIZE, n_stage2_recv))
      do i = 1, n_stage2_recv
        call MPI_Recv(stage2_recv_descs(1, i), DESC_SIZE, MPI_INTEGER, &
                      MPI_ANY_SOURCE, tag_desc_s2, mpi_comm, MPI_STATUS_IGNORE, ierr)
      end do
    end if

    ! Forwarder: 等待发送完成
    if (my_n_fwd_recv > 0) then
      call MPI_Waitall(my_n_fwd_recv, stage2_desc_send_reqs, MPI_STATUSES_IGNORE, ierr)
      deallocate(stage2_desc_send_reqs)
    end if

    ! Receiver处理描述信息
    if (is_receiver) then

      ! 按forwarder排序，便于聚合接收
      do i = 1, n_stage2_recv - 1
        min_idx = i
        do j = i + 1, n_stage2_recv
          if (stage2_recv_descs(3, j) < stage2_recv_descs(3, min_idx) .or. &
              (stage2_recv_descs(3, j) == stage2_recv_descs(3, min_idx) .and. &
               stage2_recv_descs(2, j) < stage2_recv_descs(2, min_idx))) then
            min_idx = j
          end if
        end do
        if (min_idx /= i) then
          temp_desc = stage2_recv_descs(:, i)
          stage2_recv_descs(:, i) = stage2_recv_descs(:, min_idx)
          stage2_recv_descs(:, min_idx) = temp_desc
        end if
      end do

      ! 计算接收缓冲区偏移
      allocate(recv_offsets(n_stage2_recv))
      recv_total_size = 0
      do i = 1, n_stage2_recv
        recv_offsets(i) = recv_total_size
        recv_total_size = recv_total_size + stage2_recv_descs(1, i)
      end do

      ! 统计unique forwarder数量
      n_fwd_for_recv = 0
      allocate(recv_fwd_ranks(n_stage2_recv))
      allocate(recv_fwd_counts(n_stage2_recv))
      recv_fwd_counts = 0
      do i = 1, n_stage2_recv
        fwd_rank = stage2_recv_descs(3, i)
        found = .false.
        do j = 1, n_fwd_for_recv
          if (recv_fwd_ranks(j) == fwd_rank) then
            found = .true.
            recv_fwd_counts(j) = recv_fwd_counts(j) + stage2_recv_descs(1, i)
            exit
          end if
        end do
        if (.not. found) then
          n_fwd_for_recv = n_fwd_for_recv + 1
          recv_fwd_ranks(n_fwd_for_recv) = fwd_rank
          recv_fwd_counts(n_fwd_for_recv) = stage2_recv_descs(1, i)
        end if
      end do

      ! 计算每个forwarder的偏移
      if (n_fwd_for_recv > 0) then
        allocate(recv_fwd_offsets(n_fwd_for_recv))
        recv_fwd_offsets(1) = 0
        do i = 2, n_fwd_for_recv
          recv_fwd_offsets(i) = recv_fwd_offsets(i-1) + recv_fwd_counts(i-1)
        end do
        allocate(recv_agg_reqs(n_fwd_for_recv))
      end if

      if (recv_total_size > 0) then
        allocate(recv_agg_buf(recv_total_size))
      end if
    end if

    ! ============================================================
    ! DEBUG: 输出通信统计信息
    ! ============================================================
    if (is_sender) then
      call log_notice("[2STAGE] Rank "//to_str(world_rank)//" as SENDER: "// &
                      "send to "//to_str(num_peers)//" forwarders, "// &
                      "total "//to_str(num_peers)//" msgs")
    end if
    if (my_n_fwd_recv > 0) then
      call log_notice("[2STAGE] Rank "//to_str(world_rank)//" as FORWARDER: "// &
                      "recv from "//to_str(my_n_fwd_recv)//" senders, "// &
                      "send to "//to_str(n_unique_dst)//" receivers, "// &
                      "fwd_buf_size="//to_str(fwd_buf_total_size))
    end if
    if (is_receiver) then
      call log_notice("[2STAGE] Rank "//to_str(world_rank)//" as RECEIVER: "// &
                      "recv from "//to_str(n_fwd_for_recv)//" forwarders, "// &
                      "total "//to_str(n_stage2_recv)//" msgs, "// &
                      "recv_buf_size="//to_str(recv_total_size))
    end if

    ! DEBUG: 进程0打印接收的详细信息
    if (world_rank == 0 .and. is_receiver .and. n_stage2_recv > 0) then
      call log_notice("[2STAGE DEBUG] Rank 0 as RECEIVER, n_stage2_recv="//to_str(n_stage2_recv))
      do i = 1, n_stage2_recv
        call log_notice("[2STAGE DEBUG]   recv["//to_str(i)//"]: "// &
                        "payload="//to_str(stage2_recv_descs(1, i))// &
                        ", src="//to_str(stage2_recv_descs(2, i))// &
                        ", fwd="//to_str(stage2_recv_descs(3, i))// &
                        ", dst="//to_str(stage2_recv_descs(4, i))// &
                        ", offset="//to_str(recv_offsets(i)))
      end do
    end if

    ! ============================================================
    ! Phase 4: Stage 1 数据传输 (Sender -> Forwarder)
    ! Sender 手动打包 overlap 数据到连续缓冲区，然后发送
    ! Forwarder 用连续 buffer 接收 (MPI_INTEGER8)
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 4: Stage 1 数据传输 (Sender -> Forwarder)")
    if (is_sender .and. num_peers > 0) then
      ! 计算总发送大小并分配缓冲区
      total_send_size = 0
      allocate(send_offsets(num_peers))
      do i = 1, num_peers
        send_offsets(i) = total_send_size
        total_send_size = total_send_size + my_comm_descs(i)%payload_count
      end do
      allocate(send_buf(total_send_size))
      allocate(stage1_payload_send_reqs(num_peers))

      ! 打包每个 peer 的 overlap 数据到连续缓冲区
      do i = 1, num_peers
        payload_count = my_comm_descs(i)%payload_count
        call pack_overlap_segment(data_array, my_xst, my_yst, my_memst, &
                                  my_peers(i)%overlap_xst, my_peers(i)%overlap_xed, &
                                  my_peers(i)%overlap_yst, my_peers(i)%overlap_yed, &
                                  my_peers(i)%overlap_memst, my_peers(i)%overlap_memed, &
                                  send_buf(send_offsets(i)+1 : send_offsets(i)+payload_count))
      end do

      ! 发送各 peer 的数据段
      do i = 1, num_peers
        payload_count = my_comm_descs(i)%payload_count
        call MPI_Isend(send_buf(send_offsets(i) + 1), payload_count, MPI_INTEGER8, &
                       my_comm_descs(i)%forwarder_rank, tag_payload_s1, mpi_comm, &
                       stage1_payload_send_reqs(i), ierr)
      end do
    end if

    ! Forwarder (可以是sender或receiver): 接收数据
    if (my_n_fwd_recv > 0) then
      do i = 1, my_n_fwd_recv
        call MPI_Irecv(fwd_buf(fwd_buf_offsets(i) + 1), fwd_recv_descs(1, i), &
                       MPI_INTEGER8, fwd_recv_descs(2, i), tag_payload_s1, &
                       mpi_comm, fwd_recv_reqs(i), ierr)
      end do
      call MPI_Waitall(my_n_fwd_recv, fwd_recv_reqs, MPI_STATUSES_IGNORE, ierr)
    end if

    if (is_sender .and. num_peers > 0) then
      call MPI_Waitall(num_peers, stage1_payload_send_reqs, MPI_STATUSES_IGNORE, ierr)
      deallocate(stage1_payload_send_reqs)
      deallocate(send_buf)
      deallocate(send_offsets)
    end if

    ! ============================================================
    ! Phase 5: 聚合打包 & Stage 2 发送 (Forwarder -> Receiver)
    ! 注意：先让receiver post非阻塞接收，再让forwarder发送，避免死锁
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 5: 聚合打包 & Stage 2 发送 (Forwarder -> Receiver)")
    
    ! Receiver先post非阻塞接收
    if (is_receiver .and. n_fwd_for_recv > 0) then
      do i = 1, n_fwd_for_recv
        call MPI_Irecv(recv_agg_buf(recv_fwd_offsets(i) + 1), recv_fwd_counts(i), &
                       MPI_INTEGER8, recv_fwd_ranks(i), tag_payload_s2, &
                       mpi_comm, recv_agg_reqs(i), ierr)
      end do
    end if

    ! Forwarder聚合打包并发送
    if (my_n_fwd_recv > 0) then
      ! 按dst重新打包数据
      bucket_pos = 0
      do i = 1, my_n_fwd_recv
        j = seg_to_agg(i)
        agg_buf(agg_offset(j) + bucket_pos(j) + 1 : &
                agg_offset(j) + bucket_pos(j) + fwd_recv_descs(1, i)) = &
          fwd_buf(fwd_buf_offsets(i) + 1 : &
                  fwd_buf_offsets(i) + fwd_recv_descs(1, i))
        bucket_pos(j) = bucket_pos(j) + fwd_recv_descs(1, i)
      end do

      ! ! DEBUG: 注入毒值测试验证逻辑 (取消注释以启用)
      ! if (world_rank == 0 .and. fwd_buf_total_size > 0) then
      !   agg_buf(1) = -999999_8
      !   call log_notice("DEBUG: Forwarder rank "//to_str(world_rank)//" injected poison value at agg_buf(1)")
      ! end if

      ! 发送聚合后的数据给每个unique dst
      do i = 1, n_unique_dst
        call MPI_Isend(agg_buf(agg_offset(i) + 1), agg_count(i), MPI_INTEGER8, &
                       agg_dst(i), tag_payload_s2, mpi_comm, &
                       fwd_send_reqs(i), ierr)
      end do
      call MPI_Waitall(n_unique_dst, fwd_send_reqs, MPI_STATUSES_IGNORE, ierr)
    end if

    ! Receiver等待接收完成
    if (is_receiver .and. n_fwd_for_recv > 0) then
      call MPI_Waitall(n_fwd_for_recv, recv_agg_reqs, MPI_STATUSES_IGNORE, ierr)
    end if

    ! ============================================================
    ! Phase 6: 解包到 data_array
    ! 使用 unpack_overlap_segment 将连续缓冲区数据写入 data_array
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 6: 解包到 data_array")
    if (is_receiver .and. n_stage2_recv > 0) then
      do i = 1, n_stage2_recv
        src_rank = stage2_recv_descs(2, i)

        ! 找到对应的peer信息
        peer_idx = -1
        do j = 1, num_peers
          if (my_comm_descs(j)%src_rank == src_rank) then
            peer_idx = j
            exit
          end if
        end do

        if (peer_idx > 0) then
          payload_count = stage2_recv_descs(1, i)
          call unpack_overlap_segment( &
            recv_agg_buf(recv_offsets(i)+1 : recv_offsets(i)+payload_count), &
            data_array, my_xst, my_yst, my_memst, &
            my_peers(peer_idx)%overlap_xst, my_peers(peer_idx)%overlap_xed, &
            my_peers(peer_idx)%overlap_yst, my_peers(peer_idx)%overlap_yed, &
            my_peers(peer_idx)%overlap_memst, my_peers(peer_idx)%overlap_memed)
        end if
      end do
    end if

    ! ============================================================
    ! Phase 7: 清理
    ! ============================================================
    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Entering Phase 7: 清理")
    if (allocated(n_desc_per_fwd)) deallocate(n_desc_per_fwd)

    if (is_sender) then
      if (allocated(stage1_send_descs)) deallocate(stage1_send_descs)
    end if

    if (my_n_fwd_recv > 0) then
      if (allocated(fwd_recv_descs)) deallocate(fwd_recv_descs)
      if (allocated(fwd_buf_offsets)) deallocate(fwd_buf_offsets)
      if (allocated(fwd_buf)) deallocate(fwd_buf)
      if (allocated(fwd_recv_reqs)) deallocate(fwd_recv_reqs)
      if (allocated(seg_to_agg)) deallocate(seg_to_agg)
      if (allocated(agg_dst)) deallocate(agg_dst)
      if (allocated(agg_count)) deallocate(agg_count)
      if (allocated(agg_offset)) deallocate(agg_offset)
      if (allocated(agg_buf)) deallocate(agg_buf)
      if (allocated(bucket_pos)) deallocate(bucket_pos)
      if (allocated(fwd_send_reqs)) deallocate(fwd_send_reqs)
    end if

    if (is_receiver) then
      if (allocated(stage2_recv_descs)) deallocate(stage2_recv_descs)
      if (allocated(recv_offsets)) deallocate(recv_offsets)
      if (allocated(recv_fwd_ranks)) deallocate(recv_fwd_ranks)
      if (allocated(recv_fwd_counts)) deallocate(recv_fwd_counts)
      if (allocated(recv_fwd_offsets)) deallocate(recv_fwd_offsets)
      if (allocated(recv_agg_buf)) deallocate(recv_agg_buf)
      if (allocated(recv_agg_reqs)) deallocate(recv_agg_reqs)
    end if

    call MPI_Barrier(mpi_comm, ierr)
    call log_print_master("[2STAGE] Completed grid_transfer_2stage")

  end subroutine grid_transfer_2stage

  subroutine test_grid_overlap()
    implicit none
    ! MPI相关变量
    integer :: world_rank, world_size, ierr
    integer :: my_color
    integer :: i, da_size, nn_size, da_idx, nn_idx
    integer, allocatable :: da_ranks(:), nn_ranks(:)
    logical :: is_da, is_nn
    integer :: my_da_rank, my_nn_rank  ! 在各自组内的rank (0-based)

    ! 网格分解变量
    integer :: dims(2), coords(2)
    integer :: x_sec, x_res, y_sec, y_res
    integer :: xst_l, xed_l, yst_l, yed_l

    ! NN模式相关变量
    integer :: nn_mode  ! 1=一推一, 2=一推多, 3=多推一
    integer :: nn_per_member      ! 多推一模式：每个member有多少个NN进程
    integer :: mem_per_nn         ! 一推多模式：每个NN进程负责多少个member
    integer :: my_member_group    ! 多推一模式：本进程属于哪个member组 (0-based)
    integer :: my_rank_in_group   ! 多推一模式：本进程在member组内的rank (0-based)
    integer :: nn_dims(2), nn_coords(2)  ! NN进程的2D网格分解

    ! overlap计算输入
    integer :: my_xst, my_xed, my_yst, my_yed
    integer :: my_memst, my_memed

    ! 本地数据维度
    integer :: my_nx, my_ny, my_nlev, my_nmem

    ! 数据数组
    ! DA (LETKF) 格式: (mem, lev, lat, lon)
    ! NN 格式: (lon, lat, lev, mem)
    integer(8), allocatable :: da_data(:,:,:,:)           ! (mem, lev, lat, lon)
    integer(8), allocatable :: da_reshaped_data(:,:,:,:)  ! (lon, lat, lev, mem) - DA数据reshape为NN格式
    integer(8), allocatable :: nn_data_naive(:,:,:,:)     ! (lon, lat, lev, mem) - naive传输结果
    integer(8), allocatable :: nn_data_2stage(:,:,:,:)    ! (lon, lat, lev, mem) - 2stage传输结果

    ! overlap计算输出
    integer :: num_peers
    type(peer_overlap_t), allocatable :: my_peers(:)
    type(peer_comm_desc_t), allocatable :: my_comm_descs(:)

    ! MPI通信变量
    integer :: tag

    ! 验证变量
    integer :: ix, iy, iz, im      ! 循环索引
    integer :: global_x, global_y  ! 全局坐标
    integer(8) :: fill_val, expect_val
    integer :: err_count, total_err_count

    ! 测试控制开关
    logical :: do_naive_comm, do_2stage_comm

    ! ============================================================
    ! 1. 获取MPI基本信息
    ! ============================================================
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)

    ! 设置测试控制开关
    do_naive_comm = .false.
    do_2stage_comm = .true.

    ! ============================================================
    ! 2. 检查atm_gcolor是否初始化
    ! ============================================================
    if (.not. allocated(atm_gcolor)) then
      if (world_rank .eq. 0) then
        call log_error("test_grid_overlap: atm_gcolor not initialized")
      end if
      return
    end if

    ! ============================================================
    ! 3. 确定本进程的color和角色
    ! ============================================================
    my_color = atm_gcolor(world_rank)
    is_da = (my_color .eq. DA_Color)
    is_nn = (my_color .eq. NN_Color)

    if (.not. is_da .and. .not. is_nn) then
      call log_notice("test_grid_overlap: process is neither DA nor NN, skipping")
      return
    end if

    ! ============================================================
    ! 4. 统计DA和NN进程数，构建rank数组
    ! ============================================================
    da_size = 0
    nn_size = 0
    do i = 0, world_size - 1
      if (atm_gcolor(i) .eq. DA_Color) da_size = da_size + 1
      if (atm_gcolor(i) .eq. NN_Color) nn_size = nn_size + 1
    end do

    if (da_size .eq. 0 .or. nn_size .eq. 0) then
      if (world_rank .eq. 0) then
        call log_error("test_grid_overlap: DA or NN size is zero")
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

    ! 计算本进程在各自组内的rank (0-based)
    my_da_rank = -1
    my_nn_rank = -1
    if (is_da) then
      do i = 1, da_size
        if (da_ranks(i) .eq. world_rank) then
          my_da_rank = i - 1  ! 转为0-based
          exit
        end if
      end do
    end if
    if (is_nn) then
      do i = 1, nn_size
        if (nn_ranks(i) .eq. world_rank) then
          my_nn_rank = i - 1  ! 转为0-based
          exit
        end if
      end do
    end if

    ! ============================================================
    ! 5. DA进程：计算2D网格分块
    ! ============================================================
    if (is_da) then
      dims(1) = 0
      dims(2) = 0
      call MPI_Dims_create(da_size, 2, dims, ierr)

      call da_rank_to_coords(my_da_rank, dims(1), dims(2), coords(1), coords(2))

      x_sec = num_lon / dims(1)
      x_res = mod(num_lon, dims(1))
      y_sec = num_lat / dims(2)
      y_res = mod(num_lat, dims(2))

      if (coords(1) < x_res) then
        xst_l = coords(1) * (x_sec + 1) + 1
        xed_l = xst_l + x_sec
      else
        xst_l = coords(1) * x_sec + x_res + 1
        xed_l = xst_l + x_sec - 1
      end if

      if (coords(2) < y_res) then
        yst_l = coords(2) * (y_sec + 1) + 1
        yed_l = yst_l + y_sec
      else
        yst_l = coords(2) * y_sec + y_res + 1
        yed_l = yst_l + y_sec - 1
      end if
    end if

    ! ============================================================
    ! 6. 设置本进程的数据范围
    ! ============================================================
    if (is_da) then
      ! DA进程: 部分经纬度，所有成员
      my_xst = xst_l
      my_xed = xed_l
      my_yst = yst_l
      my_yed = yed_l
      my_memst = 1
      my_memed = svr_ensemble
    else if (is_nn) then
      ! 判断NN模式
      if (nn_size == svr_ensemble) then
        nn_mode = 1  ! 一推一
      else if (nn_size < svr_ensemble) then
        nn_mode = 2  ! 一推多
      else
        nn_mode = 3  ! 多推一
      end if

      if (nn_mode == 1) then
        ! ============================================================
        ! 一推一模式: 每个NN进程负责1个member的整场
        ! ============================================================
        my_xst = 1
        my_xed = num_lon
        my_yst = 1
        my_yed = num_lat
        my_memst = my_nn_rank + 1
        my_memed = my_nn_rank + 1

      else if (nn_mode == 2) then
        ! ============================================================
        ! 一推多模式: 每个NN进程负责多个member的整场
        ! ============================================================
        my_xst = 1
        my_xed = num_lon
        my_yst = 1
        my_yed = num_lat
        mem_per_nn = svr_ensemble / nn_size
        my_memst = mem_per_nn * my_nn_rank + 1
        my_memed = mem_per_nn * (my_nn_rank + 1)
        ! 最后一个进程处理余数
        if (my_nn_rank == nn_size - 1) then
          my_memed = svr_ensemble
        end if

      else  ! nn_mode == 3
        ! ============================================================
        ! 多推一模式: 多个NN进程负责1个member的部分经纬度
        ! ============================================================
        nn_per_member = nn_size / svr_ensemble
        my_member_group = my_nn_rank / nn_per_member      ! 属于哪个member (0-based)
        my_rank_in_group = mod(my_nn_rank, nn_per_member) ! 在member组内的rank (0-based)

        ! 使用MPI_Dims_create对每个member组的NN进程进行2D分解
        nn_dims(1) = 0
        nn_dims(2) = 0
        call MPI_Dims_create(nn_per_member, 2, nn_dims, ierr)

        nn_coords(1) = my_rank_in_group / nn_dims(2)
        nn_coords(2) = mod(my_rank_in_group, nn_dims(2))

        x_sec = num_lon / nn_dims(1)
        x_res = mod(num_lon, nn_dims(1))
        y_sec = num_lat / nn_dims(2)
        y_res = mod(num_lat, nn_dims(2))

        if (nn_coords(1) < x_res) then
          my_xst = nn_coords(1) * (x_sec + 1) + 1
          my_xed = my_xst + x_sec
        else
          my_xst = nn_coords(1) * x_sec + x_res + 1
          my_xed = my_xst + x_sec - 1
        end if

        if (nn_coords(2) < y_res) then
          my_yst = nn_coords(2) * (y_sec + 1) + 1
          my_yed = my_yst + y_sec
        else
          my_yst = nn_coords(2) * y_sec + y_res + 1
          my_yed = my_yst + y_sec - 1
        end if

        ! 每个NN进程只负责1个member
        my_memst = my_member_group + 1
        my_memed = my_member_group + 1

        ! 处理nn_size不能被svr_ensemble整除的情况（最后几个进程分给最后一个member）
        if (my_nn_rank >= nn_per_member * svr_ensemble) then
          my_memst = svr_ensemble
          my_memed = svr_ensemble
        end if
      end if

      call log_print_master("test_grid_overlap: NN mode="//to_str(nn_mode)// &
                      " (1=one-to-one, 2=one-to-many, 3=many-to-one)")
    end if

    ! ============================================================
    ! 7. 计算本地数据维度并创建数据数组
    ! ============================================================
    my_nx = my_xed - my_xst + 1
    my_ny = my_yed - my_yst + 1
    my_nlev = num_lev
    my_nmem = my_memed - my_memst + 1

    if (is_da) then
      ! DA (LETKF) 数据格式: (mem, lev, lat, lon)
      allocate(da_data(my_nmem, my_nlev, my_ny, my_nx))
      da_data = 0
      call log_print_master("test_grid_overlap: DA data allocated, shape=("// &
                      to_str(my_nmem)//","//to_str(my_nlev)//","// &
                      to_str(my_ny)//","//to_str(my_nx)//") = "// &
                      to_str(my_nmem * my_nlev * my_ny * my_nx)//" elements")

      ! 将DA数据reshape为NN格式: (mem, lev, lat, lon) -> (lon, lat, lev, mem)
      ! shape=[my_nx, my_ny, my_nlev, my_nmem] 表示:
      ! 转置结果da_reshaped_data的第1维为lon, 第2维为lat, 第3维为lev, 第4维为mem
      ! order=[4,3,2,1] 表示:
      ! 转置结果da_reshaped_data的第1维是转置源da_data的第4维(lon),
      ! 第2维是转置源da_data的第3维(lat),
      ! 第3维是转置源da_data的第2维(lev),
      ! 第4维是转置源da_data的第1维(mem)
      allocate(da_reshaped_data(my_nx, my_ny, my_nlev, my_nmem))
      da_reshaped_data = reshape(da_data(1:my_nmem, 1:my_nlev, 1:my_ny, 1:my_nx), &
                                 shape=[my_nx, my_ny, my_nlev, my_nmem], &
                                 order=[4, 3, 2, 1])
      call log_print_master("test_grid_overlap: DA data reshaped to NN format, shape=("// &
                      to_str(my_nx)//","//to_str(my_ny)//","// &
                      to_str(my_nlev)//","//to_str(my_nmem)//")")
    else if (is_nn) then
      ! NN 数据格式: (lon, lat, lev, mem)
      ! 分配两个数组分别用于 naive 和 2stage 传输
      allocate(nn_data_naive(my_nx, my_ny, my_nlev, my_nmem))
      allocate(nn_data_2stage(my_nx, my_ny, my_nlev, my_nmem))
      nn_data_naive = 0
      nn_data_2stage = 0
      call log_print_master("test_grid_overlap: NN data allocated, shape=("// &
                      to_str(my_nx)//","//to_str(my_ny)//","// &
                      to_str(my_nlev)//","//to_str(my_nmem)//") = "// &
                      to_str(my_nx * my_ny * my_nlev * my_nmem)//" elements")
    end if

    ! ============================================================
    ! 8. 调用overlap计算函数 (同时创建MPI subarray，verbose=.true.打印调试信息)
    ! ============================================================
    call calc_letkf_ai_grid_overlap(MPI_COMM_WORLD, my_color, &
                                    my_xst, my_xed, my_yst, my_yed, &
                                    my_memst, my_memed, &
                                    num_lon, num_lat, num_lev, &
                                    num_peers, my_peers, my_comm_descs, verbose=.true.)

    ! ============================================================
    ! 9. 填充DA数据 (用于验证)
    ! ============================================================
    if (is_da) then
      do im = 1, my_nmem
        do iz = 1, my_nlev
          do iy = 1, my_ny
            do ix = 1, my_nx
              global_x = my_xst + ix - 1
              global_y = my_yst + iy - 1
              fill_val = int(my_memst + im - 1, 8) * 100000000_8 + &
                         int(global_x, 8) * 100000_8 + int(global_y, 8) * 100_8 + int(iz, 8)
              da_reshaped_data(ix, iy, iz, im) = fill_val
            end do
          end do
        end do
      end do
      call log_print_master("test_grid_overlap: DA data filled with global coordinates encoding")
    end if

    ! ============================================================
    ! 10. DA->NN 直接通信 (naive)
    ! ============================================================
    if (do_naive_comm) then
      tag = 3001
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
      call log_print_master("test_grid_overlap: Testing grid_transfer_naive...")

      ! DA->NN 传输: sender_color=DA_Color, recv_color=NN_Color
      if (is_da) then
        call grid_transfer_naive(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                                 my_xst, my_yst, my_memst, &
                                 num_peers, my_peers, my_comm_descs, da_reshaped_data, tag)
      else if (is_nn) then
        call grid_transfer_naive(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                                 my_xst, my_yst, my_memst, &
                                 num_peers, my_peers, my_comm_descs, nn_data_naive, tag)
      end if

      call MPI_Barrier(MPI_COMM_WORLD, ierr)

      ! ============================================================
      ! 11. 验证NN接收的数据 (naive)
      ! ============================================================
      err_count = 0
      if (is_nn) then
        do im = 1, my_nmem
          do iz = 1, my_nlev
            do iy = 1, my_ny
              do ix = 1, my_nx
                global_x = my_xst + ix - 1
                global_y = my_yst + iy - 1
                expect_val = int(my_memst + im - 1, 8) * 100000000_8 + &
                             int(global_x, 8) * 100000_8 + int(global_y, 8) * 100_8 + int(iz, 8)
                if (nn_data_naive(ix, iy, iz, im) /= expect_val) then
                  err_count = err_count + 1
                  if (err_count <= 5) then
                    call log_error("test_grid_overlap NAIVE: MISMATCH at local("// &
                                   to_str(ix)//","//to_str(iy)//","//to_str(iz)//","//to_str(im)//") "// &
                                   "global_mem="//to_str(my_memst + im - 1)//" "// &
                                   "global("//to_str(global_x)//","//to_str(global_y)//") "// &
                                   "got="//to_str(nn_data_naive(ix, iy, iz, im))//" expect="//to_str(expect_val))
                  end if
                end if
              end do
            end do
          end do
        end do
      end if

      ! 汇总所有进程的错误数
      call MPI_Allreduce(err_count, total_err_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
      if (total_err_count == 0) then
        call log_print_master("test_grid_overlap: NAIVE VALIDATION PASSED!")
      else
        call log_print_master("test_grid_overlap: NAIVE VALIDATION FAILED! total_errors="//to_str(total_err_count))
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if

      call MPI_Barrier(MPI_COMM_WORLD, ierr)
    end if  ! do_naive_comm

    ! ============================================================
    ! 12. DA->NN 两阶段通信
    ! ============================================================
    if (do_2stage_comm) then
      ! 计算forwarder映射 (为两阶段通信做准备)
      call calc_forwarder_mapping(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                                  num_peers, my_comm_descs)

      tag = 4001
      call log_print_master("test_grid_overlap: Testing grid_transfer_2stage...")

      if (is_da) then
        call grid_transfer_2stage(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                                  my_xst, my_yst, my_memst, &
                                  num_peers, my_peers, my_comm_descs, da_reshaped_data, tag)
      else if (is_nn) then
        call grid_transfer_2stage(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                                  my_xst, my_yst, my_memst, &
                                  num_peers, my_peers, my_comm_descs, nn_data_2stage, tag)
      end if

      call MPI_Barrier(MPI_COMM_WORLD, ierr)

      ! ============================================================
      ! 13. 验证两阶段通信结果
      ! ============================================================
      err_count = 0
      if (is_nn) then
        do im = 1, my_nmem
          do iz = 1, my_nlev
            do iy = 1, my_ny
              do ix = 1, my_nx
                global_x = my_xst + ix - 1
                global_y = my_yst + iy - 1
                expect_val = int(my_memst + im - 1, 8) * 100000000_8 + &
                             int(global_x, 8) * 100000_8 + int(global_y, 8) * 100_8 + int(iz, 8)
                if (nn_data_2stage(ix, iy, iz, im) /= expect_val) then
                  err_count = err_count + 1
                  if (err_count <= 5) then
                    call log_error("test_grid_overlap 2STAGE: MISMATCH at local("// &
                                   to_str(ix)//","//to_str(iy)//","//to_str(iz)//","//to_str(im)//") "// &
                                   "global_mem="//to_str(my_memst + im - 1)//" "// &
                                   "global("//to_str(global_x)//","//to_str(global_y)//") "// &
                                   "got="//to_str(nn_data_2stage(ix, iy, iz, im))//" expect="//to_str(expect_val))
                  end if
                end if
              end do
            end do
          end do
        end do
      end if

      ! 汇总所有进程的错误数
      call MPI_Allreduce(err_count, total_err_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
      if (total_err_count == 0) then
        call log_print_master("test_grid_overlap: 2STAGE VALIDATION PASSED!")
      else
        call log_print_master("test_grid_overlap: 2STAGE VALIDATION FAILED! total_errors="//to_str(total_err_count))
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if

      call MPI_Barrier(MPI_COMM_WORLD, ierr)
    end if  ! do_2stage_comm

    ! ============================================================
    ! 14. 对比验证: 2stage结果 vs naive结果 (仅当两个都运行时)
    ! ============================================================
    if (do_naive_comm .and. do_2stage_comm) then
      err_count = 0
      if (is_nn) then
        do im = 1, my_nmem
          do iz = 1, my_nlev
            do iy = 1, my_ny
              do ix = 1, my_nx
                if (nn_data_2stage(ix, iy, iz, im) /= nn_data_naive(ix, iy, iz, im)) then
                  err_count = err_count + 1
                  if (err_count <= 5) then
                    global_x = my_xst + ix - 1
                    global_y = my_yst + iy - 1
                    call log_error("test_grid_overlap COMPARE: MISMATCH at local("// &
                                   to_str(ix)//","//to_str(iy)//","//to_str(iz)//","//to_str(im)//") "// &
                                   "global("//to_str(global_x)//","//to_str(global_y)//") "// &
                                   "2stage="//to_str(nn_data_2stage(ix, iy, iz, im))//" naive="//to_str(nn_data_naive(ix, iy, iz, im)))
                  end if
                end if
              end do
            end do
          end do
        end do
      end if

      ! 汇总对比验证的错误数
      call MPI_Allreduce(err_count, total_err_count, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
      if (total_err_count == 0) then
        call log_print_master("test_grid_overlap: 2STAGE vs NAIVE COMPARISON PASSED!")
      else
        call log_print_master("test_grid_overlap: 2STAGE vs NAIVE COMPARISON FAILED! total_errors="//to_str(total_err_count))
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
      end if

      call MPI_Barrier(MPI_COMM_WORLD, ierr)
    end if  ! do_naive_comm .and. do_2stage_comm

    call log_print_master("END: test_grid_overlap")

    ! ============================================================
    ! 16. 清理
    ! ============================================================
    ! 释放通信描述数组
    if (allocated(my_comm_descs)) deallocate(my_comm_descs)
    if (allocated(my_peers)) deallocate(my_peers)
    if (allocated(da_ranks)) deallocate(da_ranks)
    if (allocated(nn_ranks)) deallocate(nn_ranks)
    if (allocated(da_data)) deallocate(da_data)
    if (allocated(da_reshaped_data)) deallocate(da_reshaped_data)
    if (allocated(nn_data_naive)) deallocate(nn_data_naive)
    if (allocated(nn_data_2stage)) deallocate(nn_data_2stage)

  end subroutine test_grid_overlap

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

      call da_rank_to_coords(da_idx - 1, dims(1), dims(2), coords(1), coords(2))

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
        call da_rank_to_coords(da_idx - 1, dims(1), dims(2), coords(1), coords(2))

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
