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
    ! MPI subarray类型 (用于通信)
    ! 数据格式: (lon, lat, lev, mem) - DA reshape后的格式，与NN格式一致
    integer :: subarray             ! MPI subarray类型，用于发送/接收overlap区域
    ! 通信描述信息 (类似stage1_send_desc)
    integer :: payload_count        ! MPI subarray的元素数量
    integer :: src_rank             ! 源进程的world rank (发送方)
    integer :: dst_rank             ! 目标进程的world rank (接收方)
    integer :: forwarder_rank       ! 转发进程的world rank (-1表示直接通信)
  end type peer_comm_desc_t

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

  ! ============================================================
  ! 主子程序：计算LETKF(DA)和AI(NN)的网格重叠
  ! 通过MPI_Allgather收集所有进程的区域信息，然后计算与不同color进程的重叠
  ! 重叠条件：lon、lat、member三个维度都必须有交集
  ! 同时为每个peer创建MPI subarray类型用于通信
  ! ============================================================
  subroutine calc_letkf_ai_grid_overlap(mpi_comm, my_color, &
                                        my_xst, my_xed, my_yst, my_yed, my_memst, my_memed, &
                                        num_lon, num_lat, num_lev, mpi_datatype, &
                                        num_peers, my_peers, my_comm_descs, verbose)
    implicit none
    integer, intent(in) :: mpi_comm            ! MPI通信域 (通常是MPI_COMM_WORLD)
    integer, intent(in) :: my_color            ! 本进程的color (DA_Color或NN_Color)
    integer, intent(in) :: my_xst, my_xed      ! 本进程负责的经度范围
    integer, intent(in) :: my_yst, my_yed      ! 本进程负责的纬度范围
    integer, intent(in) :: my_memst, my_memed  ! 本进程负责的集合成员范围
    integer, intent(in) :: num_lon             ! 全场经度数
    integer, intent(in) :: num_lat             ! 全场纬度数
    integer, intent(in) :: num_lev             ! 层数
    integer, intent(in) :: mpi_datatype        ! MPI基本数据类型 (如MPI_INTEGER8, MPI_REAL8等)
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

    ! 本地数组维度 (用于MPI subarray)
    integer :: my_nx, my_ny, my_nlev, my_nmem

    ! MPI subarray参数
    ! 数据格式: (lon, lat, lev, mem)
    integer :: array_of_sizes(4)     ! 完整本地数组各维度大小
    integer :: subarray_size         ! MPI_Type_size返回的subarray字节大小
    integer :: basetype_size         ! 基本数据类型的字节大小
    integer :: array_of_subsizes(4)  ! 子数组各维度大小
    integer :: array_of_starts(4)    ! 子数组起始位置 (0-based)

    ! 处理可选参数
    do_print = .false.
    if (present(verbose)) do_print = verbose

    call MPI_Comm_rank(mpi_comm, world_rank, ierr)
    call MPI_Comm_size(mpi_comm, world_size, ierr)

    ! 计算本地数组维度
    my_nx = my_xed - my_xst + 1
    my_ny = my_yed - my_yst + 1
    my_nlev = num_lev
    my_nmem = my_memed - my_memst + 1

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

    ! 第二遍：填充peer信息并创建MPI subarray
    allocate(my_peers(num_peers))
    allocate(my_comm_descs(num_peers))

    ! 设置完整本地数组大小 (lon, lat, lev, mem)
    array_of_sizes(1) = my_nx
    array_of_sizes(2) = my_ny
    array_of_sizes(3) = my_nlev
    array_of_sizes(4) = my_nmem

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

          ! ============================================================
          ! 创建MPI subarray类型
          ! 数据格式: (lon, lat, lev, mem)
          ! 本地数组的第1个元素对应全局坐标 (my_xst, my_yst, 1, my_memst)
          ! ============================================================

          ! 子数组大小 = overlap区域大小
          array_of_subsizes(1) = my_peers(count)%overlap_xed - my_peers(count)%overlap_xst + 1  ! lon
          array_of_subsizes(2) = my_peers(count)%overlap_yed - my_peers(count)%overlap_yst + 1  ! lat
          array_of_subsizes(3) = my_nlev                                                         ! lev (全部层)
          array_of_subsizes(4) = my_peers(count)%overlap_memed - my_peers(count)%overlap_memst + 1  ! mem

          ! 起始位置 (0-based, 全局坐标转本地坐标)
          ! 本地Fortran索引: local_idx = global_coord - my_start + 1
          ! MPI starts (0-based): starts = local_idx - 1 = global_coord - my_start
          array_of_starts(1) = my_peers(count)%overlap_xst - my_xst      ! lon
          array_of_starts(2) = my_peers(count)%overlap_yst - my_yst      ! lat
          array_of_starts(3) = 0                                          ! lev (从第1层开始)
          array_of_starts(4) = my_peers(count)%overlap_memst - my_memst  ! mem

          ! 创建并提交subarray类型
          call MPI_Type_create_subarray(4, array_of_sizes, array_of_subsizes, &
                                        array_of_starts, MPI_ORDER_FORTRAN, &
                                        mpi_datatype, my_comm_descs(count)%subarray, ierr)
          call MPI_Type_commit(my_comm_descs(count)%subarray, ierr)

          ! 填充通信描述信息
          ! payload_count = 子数组元素总数
          my_comm_descs(count)%payload_count = array_of_subsizes(1) * array_of_subsizes(2) * &
                                               array_of_subsizes(3) * array_of_subsizes(4)

          ! 断言：验证MPI subarray大小与计算的payload_count一致
          call MPI_Type_size(my_comm_descs(count)%subarray, subarray_size, ierr)
          call MPI_Type_size(mpi_datatype, basetype_size, ierr)
          if (subarray_size /= my_comm_descs(count)%payload_count * basetype_size) then
            call log_error("calc_letkf_ai_grid_overlap: ASSERT FAILED! "// &
                           "subarray_size="//to_str(subarray_size)// &
                           " != payload_count*basetype_size="// &
                           to_str(my_comm_descs(count)%payload_count * basetype_size)// &
                           " (payload_count="//to_str(my_comm_descs(count)%payload_count)// &
                           ", basetype_size="//to_str(basetype_size)//")")
          end if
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
            call log_notice("  peer["//to_str(count)//"]: rank="//to_str(my_peers(count)%peer_rank)// &
                            " color="//to_str(my_peers(count)%peer_color)// &
                            " overlap_lon["//to_str(my_peers(count)%overlap_xst)//":"//to_str(my_peers(count)%overlap_xed)//"]"// &
                            " overlap_lat["//to_str(my_peers(count)%overlap_yst)//":"//to_str(my_peers(count)%overlap_yed)//"]"// &
                            " overlap_mem["//to_str(my_peers(count)%overlap_memst)//":"//to_str(my_peers(count)%overlap_memed)//"]")
            call log_notice("    subarray: sizes=("// &
                            to_str(array_of_sizes(1))//","//to_str(array_of_sizes(2))//","// &
                            to_str(array_of_sizes(3))//","//to_str(array_of_sizes(4))//") "// &
                            "subsizes=("// &
                            to_str(array_of_subsizes(1))//","//to_str(array_of_subsizes(2))//","// &
                            to_str(array_of_subsizes(3))//","//to_str(array_of_subsizes(4))//") "// &
                            "starts=("// &
                            to_str(array_of_starts(1))//","//to_str(array_of_starts(2))//","// &
                            to_str(array_of_starts(3))//","//to_str(array_of_starts(4))//")")
            call log_notice("    comm_desc: payload_count="//to_str(my_comm_descs(count)%payload_count)// &
                            " src_rank="//to_str(my_comm_descs(count)%src_rank)// &
                            " dst_rank="//to_str(my_comm_descs(count)%dst_rank)// &
                            " forwarder_rank="//to_str(my_comm_descs(count)%forwarder_rank))
          end if
        end if
      end if
    end do

    deallocate(all_data)

    ! 打印汇总信息
    if (do_print) then
      call log_notice("calc_letkf_ai_grid_overlap: my_range lon["//to_str(my_xst)//":"//to_str(my_xed)//"]"// &
                      " lat["//to_str(my_yst)//":"//to_str(my_yed)//"]"// &
                      " mem["//to_str(my_memst)//":"//to_str(my_memed)//"]"// &
                      " num_peers="//to_str(num_peers))
    end if

  end subroutine calc_letkf_ai_grid_overlap

  ! ============================================================
  ! 辅助子程序：释放通信描述数组中的MPI subarray类型
  ! 调用者在使用完my_comm_descs后应调用此函数释放资源
  ! ============================================================
  subroutine free_comm_desc_subarrays(num_peers, my_comm_descs)
    implicit none
    integer, intent(in) :: num_peers
    type(peer_comm_desc_t), intent(inout) :: my_comm_descs(:)
    integer :: i, ierr

    do i = 1, num_peers
      call MPI_Type_free(my_comm_descs(i)%subarray, ierr)
    end do
  end subroutine free_comm_desc_subarrays

  ! ============================================================
  ! 子程序：执行网格数据传输
  ! 根据本进程的color和peer的color决定发送或接收
  ! sender_color -> recv_color 方向传输
  ! ============================================================
  subroutine grid_transfer_naive(mpi_comm, my_color, sender_color, recv_color, &
                           num_peers, my_peers, my_comm_descs, data_array, tag)
    implicit none
    integer, intent(in) :: mpi_comm             ! MPI通信域
    integer, intent(in) :: my_color             ! 本进程的color
    integer, intent(in) :: sender_color         ! 发送方的color
    integer, intent(in) :: recv_color           ! 接收方的color
    integer, intent(in) :: num_peers            ! peer数量
    type(peer_overlap_t), intent(in) :: my_peers(:)         ! 网格重叠信息数组 (用于获取peer_color)
    type(peer_comm_desc_t), intent(in) :: my_comm_descs(:)  ! 通信描述数组
    integer(8), intent(inout) :: data_array(:,:,:,:)        ! 数据数组 (lon, lat, lev, mem)
    integer, intent(in) :: tag                  ! MPI消息tag

    integer, allocatable :: reqs(:)
    integer :: i, ierr, req_count
    integer :: world_rank

    if (num_peers <= 0) return

    call MPI_Comm_rank(mpi_comm, world_rank, ierr)

    allocate(reqs(num_peers))
    req_count = 0

    do i = 1, num_peers
      if (my_color == sender_color .and. my_peers(i)%peer_color == recv_color) then
        ! 本进程是发送方，peer是接收方 -> 发送数据
        req_count = req_count + 1
        if (world_rank == 78) then
          call log_notice("grid_transfer_naive: SEND payload_count="//to_str(my_comm_descs(i)%payload_count)// &
                          " to rank="//to_str(my_comm_descs(i)%dst_rank)// &
                          " overlap_lon["//to_str(my_peers(i)%overlap_xst)//":"//to_str(my_peers(i)%overlap_xed)//"]"// &
                          " overlap_lat["//to_str(my_peers(i)%overlap_yst)//":"//to_str(my_peers(i)%overlap_yed)//"]"// &
                          " overlap_mem["//to_str(my_peers(i)%overlap_memst)//":"//to_str(my_peers(i)%overlap_memed)//"]")
        end if
        call MPI_Isend(data_array, 1, my_comm_descs(i)%subarray, &
                       my_comm_descs(i)%dst_rank, tag, mpi_comm, reqs(req_count), ierr)
      else if (my_color == recv_color .and. my_peers(i)%peer_color == sender_color) then
        ! 本进程是接收方，peer是发送方 -> 接收数据
        req_count = req_count + 1
        if (world_rank == 78) then
          call log_notice("grid_transfer_naive: RECV payload_count="//to_str(my_comm_descs(i)%payload_count)// &
                          " from rank="//to_str(my_comm_descs(i)%src_rank)// &
                          " overlap_lon["//to_str(my_peers(i)%overlap_xst)//":"//to_str(my_peers(i)%overlap_xed)//"]"// &
                          " overlap_lat["//to_str(my_peers(i)%overlap_yst)//":"//to_str(my_peers(i)%overlap_yed)//"]"// &
                          " overlap_mem["//to_str(my_peers(i)%overlap_memst)//":"//to_str(my_peers(i)%overlap_memed)//"]")
        end if
        call MPI_Irecv(data_array, 1, my_comm_descs(i)%subarray, &
                       my_comm_descs(i)%src_rank, tag, mpi_comm, reqs(req_count), ierr)
      end if
    end do

    if (req_count > 0) then
      call MPI_Waitall(req_count, reqs, MPI_STATUSES_IGNORE, ierr)
    end if
    deallocate(reqs)

  end subroutine grid_transfer_naive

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
    integer(8), allocatable :: nn_data(:,:,:,:)           ! (lon, lat, lev, mem)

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

    ! ============================================================
    ! 1. 获取MPI基本信息
    ! ============================================================
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)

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

      coords(1) = my_da_rank / dims(2)
      coords(2) = mod(my_da_rank, dims(2))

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

      call log_notice("test_grid_overlap: NN mode="//to_str(nn_mode)// &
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
      call log_notice("test_grid_overlap: DA data allocated, shape=("// &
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
      call log_notice("test_grid_overlap: DA data reshaped to NN format, shape=("// &
                      to_str(my_nx)//","//to_str(my_ny)//","// &
                      to_str(my_nlev)//","//to_str(my_nmem)//")")
    else if (is_nn) then
      ! NN 数据格式: (lon, lat, lev, mem)
      allocate(nn_data(my_nx, my_ny, my_nlev, my_nmem))
      nn_data = 0
      call log_notice("test_grid_overlap: NN data allocated, shape=("// &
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
                                    num_lon, num_lat, num_lev, MPI_INTEGER8, &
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
      call log_notice("test_grid_overlap: DA data filled with global coordinates encoding")
    end if

    ! ============================================================
    ! 10. DA->NN 直接通信 (无2-stage转发)
    ! DA进程：发送overlap区域给每个NN peer
    ! NN进程：从每个DA peer接收overlap区域
    ! ============================================================
    tag = 3001
    call MPI_Barrier(MPI_COMM_WORLD, ierr)

    ! ! 打印通信信息
    ! if (is_da) then
    !   do i = 1, num_peers
    !     call log_notice("test_grid_overlap: DA send to NN rank="//to_str(my_comm_descs(i)%dst_rank)// &
    !                     " payload_count="//to_str(my_comm_descs(i)%payload_count))
    !   end do
    ! end if
    ! if (is_nn) then
    !   do i = 1, num_peers
    !     call log_notice("test_grid_overlap: NN recv from DA rank="//to_str(my_comm_descs(i)%src_rank)// &
    !                     " payload_count="//to_str(my_comm_descs(i)%payload_count))
    !   end do
    ! end if

    ! DA->NN 传输: sender_color=DA_Color, recv_color=NN_Color
    if (is_da) then
      call grid_transfer_naive(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                         num_peers, my_peers, my_comm_descs, da_reshaped_data, tag)
    else if (is_nn) then
      call grid_transfer_naive(MPI_COMM_WORLD, my_color, DA_Color, NN_Color, &
                         num_peers, my_peers, my_comm_descs, nn_data, tag)
    end if

    call MPI_Barrier(MPI_COMM_WORLD, ierr)

    ! ============================================================
    ! 11. 验证NN接收的数据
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
              if (nn_data(ix, iy, iz, im) /= expect_val) then
                err_count = err_count + 1
                if (err_count <= 5) then
                  call log_error("test_grid_overlap: MISMATCH at local("// &
                                 to_str(ix)//","//to_str(iy)//","//to_str(iz)//","//to_str(im)//") "// &
                                 "global_mem="//to_str(my_memst + im - 1)//" "// &
                                 "global("//to_str(global_x)//","//to_str(global_y)//") "// &
                                 "got="//to_str(nn_data(ix, iy, iz, im))//" expect="//to_str(expect_val))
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
      call log_print_master("test_grid_overlap: VALIDATION PASSED!")
    else
      call log_print_master("test_grid_overlap: VALIDATION FAILED! total_errors="//to_str(total_err_count))
    end if

    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call log_print_master("END: test_grid_overlap")

    ! ============================================================
    ! 11. 清理
    ! ============================================================
    ! 释放MPI subarray类型 (存储在my_comm_descs中)
    if (allocated(my_comm_descs)) then
      call free_comm_desc_subarrays(num_peers, my_comm_descs)
      deallocate(my_comm_descs)
    end if
    if (allocated(my_peers)) deallocate(my_peers)
    if (allocated(da_ranks)) deallocate(da_ranks)
    if (allocated(nn_ranks)) deallocate(nn_ranks)
    if (allocated(da_data)) deallocate(da_data)
    if (allocated(da_reshaped_data)) deallocate(da_reshaped_data)
    if (allocated(nn_data)) deallocate(nn_data)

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
