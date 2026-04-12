!===============================================================================
! Perlin 球面噪声集合成员生成程序
!
! 功能：
!   - 从 153 个初值场生成指定数量的集合成员
!   - 使用 MPI 并行处理，每个进程生成 1 个成员
!   - 组内广播减少 I/O 压力
!
!===============================================================================
module perlin_ensemble
  use mpi
  use iso_c_binding
  use perlin_c_interface
  use flogger
  use string
  implicit none

contains
  subroutine generate_members_main(required_num_members, num_members_files, input_base_path, &
                                   octaves, persistence, amplitude, stretch, &
                                   perlin_member_counts, perlin_std_profile, &
                                   num_lon, num_lat, num_lev_vars, num_grids, &
                                   comm, seed_perturb, output_field, log_verbose)
    !---------------------------------------------------------------------------
    ! 变量声明
    !---------------------------------------------------------------------------
    integer, intent(in) :: required_num_members, num_members_files
    character(len=1024), intent(in) :: input_base_path
    ! perlin参数
    integer, intent(in) :: octaves
    real(c_float), intent(in) :: persistence, amplitude, stretch
    ! 场常量
    integer, intent(in) :: num_lon, num_lat, num_lev_vars, num_grids
    ! 扰动
    integer, dimension(num_members_files), intent(in) :: perlin_member_counts
    real(c_float), dimension(num_lev_vars), intent(in) :: perlin_std_profile
    ! 调用方 MPI 通信子 (如 LETKF 或 NN 的通信子)
    integer, intent(in) :: comm
    logical, intent(in) :: seed_perturb
    real(c_float), intent(out):: output_field(num_grids)   ! 输出场 [num_lev_vars * num_lat * num_lon]
    ! 是否打印日志，默认 .true.；Python 调用时传 .false. 关闭
    logical, intent(in), optional :: log_verbose

    ! MPI 变量
    integer :: ierr
    integer :: rank, comm_size
    integer :: group_comm, group_rank, group_size
    integer :: color, key

    ! 任务分配
    integer :: file_idx          ! 当前进程负责的文件索引 (0-based)
    integer :: perlin_total_members     ! 总成员数

    ! 数据数组
    real(c_float), allocatable :: input_field(:)    ! 初值场 [num_lev_vars * num_lat * num_lon]
    real(c_float), allocatable :: std_field(:)      ! 标准差场 [num_lev_vars * num_lat * num_lon]

    ! 文件操作（路径缓冲 1024，与 C 传入一致）
    character(len=1024) :: input_filename, output_filename
    ! character(len=256) :: output_base_path
    integer :: file_unit

    character(len=2048) :: msg_buffer

    ! 计时
    double precision :: start_time, end_time
    double precision :: t_init_start, t_init_end
    double precision :: t_io_start, t_io_end
    double precision :: t_bcast_start, t_bcast_end
    double precision :: t_compute_start, t_compute_end
    double precision :: t_expand_start, t_expand_end
    double precision :: t_generate_start, t_generate_end
    double precision :: t_local_end, t_global_end

    ! 验证
    integer :: verify_idx
    real(c_float) :: verify_value

    ! 是否打印（默认 true，Python 调用时传 false）
    logical :: verbose

#ifdef PERLIN_USE_GPTL
    call GPTLstart("perlin_ensemble")
    call GPTLstart("perlin_init")
#endif
    start_time = MPI_Wtime()
    t_init_start = start_time

    !---------------------------------------------------------------------------
    ! 初始化 MPI
    !---------------------------------------------------------------------------
    call MPI_Comm_rank(comm, rank, ierr)
    call MPI_Comm_size(comm, comm_size, ierr)

    verbose = .true.
    if (present(log_verbose)) verbose = log_verbose

    !---------------------------------------------------------------------------
    ! 计算总任务量 (所有文件需要生成的成员总数)
    !---------------------------------------------------------------------------
    perlin_total_members = sum(perlin_member_counts)
    !---------------------------------------------------------------------------
    ! 检查进程数是否足够
    !---------------------------------------------------------------------------
    if (verbose) then
      if (perlin_total_members /= required_num_members) then
        call log_error("perlin扰动后的集合成员数"//to_str(perlin_total_members)//"!="//to_str(required_num_members))
      end if
      if (comm_size < perlin_total_members) then
        call log_error("进程数小于集合成员数!")
      end if
      call log_print_root('[提示] 空闲进程数: '//to_str(comm_size - perlin_total_members))
    end if
    ! 使用 // 拼接字符串，并用 new_line('A') 换行
    if (verbose) then
      msg_buffer = new_line('A')// &
        '================================================'//new_line('A')// &
        ' Perlin 球面噪声集合成员生成程序'//new_line('A')// &
        '================================================'//new_line('A')// &
        ' 总 MPI 进程数:     '//to_str(comm_size)//new_line('A')// &
        ' 需要成员总数:      '//to_str(perlin_total_members)//new_line('A')// &
        ' 初值文件数:        '//to_str(num_members_files)//new_line('A')// &
        ' 经度格点 (num_lon):  '//to_str(num_lon)//new_line('A')// &
        ' 纬度格点 (num_lat):  '//to_str(num_lat)//new_line('A')// &
        ' 总变量数 (num_lev_vars):  '//to_str(num_lev_vars)//new_line('A')// &
        ' 单场大小 (格点):   '//to_str(num_grids)//new_line('A')// &
        '------------------------------------------------'
      call log_print_root(trim(msg_buffer))
    end if

    !---------------------------------------------------------------------------
    ! 设置文件路径
    !---------------------------------------------------------------------------
    ! input_base_path = '/home/share/weihao/member_test'   ! 输入文件目录
    ! output_base_path = './file/output' ! 输出文件目录

    !---------------------------------------------------------------------------
    ! Step 1: 确定当前进程负责的文件并根据文件分组
    !---------------------------------------------------------------------------

    if (rank < perlin_total_members) then
      file_idx = get_file_index(num_members_files, rank, perlin_member_counts)
    else
      file_idx = -1
    end if

    !---------------------------------------------------------------------------
    ! Step 2: 创建 MPI 通信子 (按文件分组)
    !---------------------------------------------------------------------------
    if (file_idx >= 0) then
      color = file_idx
    else
      color = MPI_UNDEFINED
    end if

    key = rank
    call MPI_Comm_split(comm, color, key, group_comm, ierr)

    t_init_end = MPI_Wtime()
#ifdef PERLIN_USE_GPTL
    call GPTLstop("perlin_init")
#endif

    if (group_comm /= MPI_COMM_NULL) then
#ifdef PERLIN_USE_GPTL
      call GPTLstart("perlin_io")
#endif
      t_io_start = MPI_Wtime()

      call MPI_Comm_rank(group_comm, group_rank, ierr)
      call MPI_Comm_size(group_comm, group_size, ierr)

      ! 打印分组信息
      if (verbose .and. group_rank == 0) then
        call log_notice('[组长进程] rank='//to_str(rank)// &
                        '  group_idx='//to_str(file_idx)// &
                        '  group_size='//to_str(group_size))
      end if
      !---------------------------------------------------------------------------
      ! Step 3: 分配内存
      !---------------------------------------------------------------------------
      allocate (input_field(num_grids))
      allocate (std_field(num_grids))
      ! allocate(output_field(num_grids))

      !---------------------------------------------------------------------------
      ! Step 4: 获取初值场 (组长读取，组内广播)
      !---------------------------------------------------------------------------
      if (group_rank == 0) then
        ! 组长：读取二进制文件
        call get_input_filename(input_base_path, file_idx, input_filename)
        if (verbose) call log_notice('[读取] 组长进程读取文件: '//trim(input_filename))
        ! TODO: 单精度初值场
        open (newunit=file_unit, file=trim(input_filename), &
              status='old', access='direct', form='unformatted', iostat=ierr, recl=4*num_grids)
        if (ierr /= 0) then
          if (verbose) call log_error('[错误] 无法打开文件: '//trim(input_filename))
        end if

        read (file_unit, rec=1) input_field
        close (file_unit)
      end if

      t_io_end = MPI_Wtime()
#ifdef PERLIN_USE_GPTL
      call GPTLstop("perlin_io")
      call GPTLstart("perlin_bcast")
#endif

      ! TODO: 单精度初值场
      ! 组内广播初值场
      t_bcast_start = MPI_Wtime()
      call MPI_Bcast(input_field, int(num_grids), MPI_REAL, 0, group_comm, ierr)
      t_bcast_end = MPI_Wtime()
#ifdef PERLIN_USE_GPTL
      call GPTLstop("perlin_bcast")
#endif

      !---------------------------------------------------------------------------
      ! Step 5: 准备标准差场 (从 69 维剖面扩展为 3D)
      !---------------------------------------------------------------------------
      t_compute_start = MPI_Wtime()

#ifdef PERLIN_USE_GPTL
      call GPTLstart("perlin_expand_std")
#endif
      t_expand_start = MPI_Wtime()
      call expand_perlin_std_profile(num_lon, num_lat, num_lev_vars, perlin_std_profile, std_field)
      t_expand_end = MPI_Wtime()
#ifdef PERLIN_USE_GPTL
      call GPTLstop("perlin_expand_std")
#endif

      !---------------------------------------------------------------------------
      ! Step 6: 生成集合成员
      !   - 组长 (group_rank=0): 直接使用原始初值场作为种子成员，不做扰动
      !   - 组员 (group_rank>0): 调用 C 函数生成扰动成员
      !---------------------------------------------------------------------------
#ifdef PERLIN_USE_GPTL
      call GPTLstart("perlin_generate")
#endif
      t_generate_start = MPI_Wtime()
      if (group_rank == 0 .and. .not. seed_perturb) then
        ! 组长：直接复制初值场作为种子成员（不做扰动）
        call log_notice('[种子] 进程 '//to_str(rank)//' 使用原始初值场 (无扰动)')
        output_field(:) = input_field(:)
      else
        ! 组员/带perturb组长：调用 C 函数生成扰动成员
        call log_notice('[种子] 进程 '//to_str(rank)//' 开始生成扰动成员..')

        call generate_members( &
          input_field, &  ! 初值场
          std_field, &  ! 标准差场
          output_field, &  ! 输出场
          1, &  ! num_members = 1 (每个进程生成1个成员)
          num_lev_vars, &  ! 层数
          num_lon, &  ! 经度格点数
          num_lat, &  ! 纬度格点数
          octaves, & ! 倍频数
          persistence, & ! 持续性
          amplitude, &! 振幅
          stretch, &! 伸缩因子
          rank &  ! 使用调用方通信子内的 rank 作为随机种子
          )
      end if
      t_generate_end = MPI_Wtime()
#ifdef PERLIN_USE_GPTL
      call GPTLstop("perlin_generate")
#endif

      !---------------------------------------------------------------------------
      ! Step 7: 验证 - 输出相同区域的数值
      !---------------------------------------------------------------------------
      verify_idx = 999  ! 验证第999个格点的值
      verify_value = output_field(verify_idx)

      if (verbose) call log_notice('[验证] output['//to_str(verify_idx)//'] = '// &
                      to_str(verify_value, 8))

      !---------------------------------------------------------------------------
      ! Step 8: (可选) 写入输出文件
      !---------------------------------------------------------------------------
      ! 取消注释以启用输出
      ! call get_output_filename(output_base_path, rank, output_filename)
      ! open(newunit=file_unit, file=trim(output_filename), &
      !      status='replace', access='stream', form='unformatted')
      ! write(file_unit) output_field
      ! close(file_unit)
      ! print '(A, I6, A, A)', '[输出] 进程 ', rank, ' 写入文件: ', trim(output_filename)

      t_compute_end = MPI_Wtime()

      !---------------------------------------------------------------------------
      ! 清理资源
      !---------------------------------------------------------------------------
      deallocate (input_field)
      deallocate (std_field)
      ! deallocate(output_field)
    else
      ! 空闲进程
      if (verbose) call log_notice('[空闲] 等待结束...')
      t_io_start = 0d0; t_io_end = 0d0
      t_bcast_start = 0d0; t_bcast_end = 0d0
      t_compute_start = 0d0; t_compute_end = 0d0
      t_expand_start = 0d0; t_expand_end = 0d0
      t_generate_start = 0d0; t_generate_end = 0d0
      group_rank = -1; group_size = 0
    end if

    !---------------------------------------------------------------------------
    ! 统计时间
    !---------------------------------------------------------------------------
    t_local_end = MPI_Wtime()
#ifdef PERLIN_USE_GPTL
    call GPTLstart("perlin_barrier")
#endif
    call MPI_Barrier(comm, ierr)
#ifdef PERLIN_USE_GPTL
    call GPTLstop("perlin_barrier")
#endif
    t_global_end = MPI_Wtime()

    if (verbose .and. group_rank == 0) then
      msg_buffer = &
        '================================================'//new_line('A')// &
        ' Perlin 计时统计 (rank '//to_str(rank)// &
        ', group '//to_str(file_idx)// &
        ', group_size '//to_str(group_size)//')'//new_line('A')// &
        '------------------------------------------------'//new_line('A')// &
        ' 初始化时间:   '//to_str(t_init_end - t_init_start, 8)//' 秒'//new_line('A')// &
        ' IO 读取时间:  '//to_str(t_io_end - t_io_start, 8)//' 秒'//new_line('A')// &
        ' 广播时间:     '//to_str(t_bcast_end - t_bcast_start, 8)//' 秒'//new_line('A')// &
        ' expand 标准差: '//to_str(t_expand_end - t_expand_start, 8)//' 秒'//new_line('A')// &
        ' generate 成员: '//to_str(t_generate_end - t_generate_start, 8)//' 秒'//new_line('A')// &
        ' 计算时间(合计): '//to_str(t_compute_end - t_compute_start, 8)//' 秒 (含验证等)'//new_line('A')// &
        '------------------------------------------------'//new_line('A')// &
        ' 本地时间(无barrier): '//to_str(t_local_end - start_time, 8)//' 秒'//new_line('A')// &
        ' 全局时间(含barrier): '//to_str(t_global_end - start_time, 8)//' 秒'//new_line('A')// &
        '================================================'
      call log_notice(trim(msg_buffer))
    end if
    if (verbose) then
      msg_buffer = ' Perlin 在线生成完成! 本地: '//to_str(t_local_end - start_time, 8)// &
        ' 秒, 全局: '//to_str(t_global_end - start_time, 8)//' 秒'
      call log_print_root(trim(msg_buffer))
    end if
#ifdef PERLIN_USE_GPTL
    call GPTLstop("perlin_ensemble")
#endif

  end subroutine generate_members_main

  !---------------------------------------------------------------------------
  ! 将 69 维标准差剖面扩展为完整的 3D 场
  ! 同一层的所有经纬度格点使用相同的标准差值
  !---------------------------------------------------------------------------
  subroutine expand_perlin_std_profile(num_lon, num_lat, num_lev_vars, perlin_std_profile, std_3d)
    integer, intent(in) :: num_lon, num_lat, num_lev_vars
    real(c_float), intent(in) :: perlin_std_profile(:)
    real(c_float), intent(out) :: std_3d(:)
    integer :: k, lat, lon, idx
    integer :: grid_per_lev

    grid_per_lev = num_lat*num_lon

    do k = 1, num_lev_vars
      do lat = 1, num_lat
        do lon = 1, num_lon
          ! 索引计算: (k-1) * num_lat * num_lon + (lat-1) * num_lon + lon
          idx = (k - 1)*grid_per_lev + (lat - 1)*num_lon + lon
          std_3d(idx) = perlin_std_profile(k)
        end do
      end do
    end do
  end subroutine expand_perlin_std_profile

  !---------------------------------------------------------------------------
  ! 根据全局 rank 计算对应的文件索引 (0-based)
  ! 使用前缀和算法进行分组
  !---------------------------------------------------------------------------
  function get_file_index(num_members_files, global_rank, perlin_member_counts) result(file_idx)
    integer, intent(in) :: num_members_files, global_rank
    integer, dimension(num_members_files), intent(in) :: perlin_member_counts
    integer :: file_idx
    integer :: cumsum, i

    cumsum = 0
    file_idx = -1

    do i = 1, num_members_files
      if (global_rank < cumsum + perlin_member_counts(i)) then
        file_idx = i - 1  ! 返回 0-based 索引
        return
      end if
      cumsum = cumsum + perlin_member_counts(i)
    end do

    ! 如果 rank 超出范围，返回 -1
    file_idx = -1
  end function get_file_index

  !---------------------------------------------------------------------------
  ! 生成初值文件路径
  ! 根据 namelist 中的 da_start_time 动态生成日期前缀：
  !   init_root_path + YYYY-MM-DD-HH_MM_00 + _{file_idx}.bin
  ! base_path 可能含 C 传入的 null/乱码，只取到第一个 null 或非可打印字符为止
  !---------------------------------------------------------------------------
  subroutine get_input_filename(base_path, file_idx, filename)
    use datetime
    use coupler_config, only: da_start_time_array => da_start_time
    character(len=*), intent(in)  :: base_path
    integer, intent(in)           :: file_idx  ! 0-based
    character(len=1024), intent(out) :: filename
    integer :: max_base, j, path_end  ! 预留最长后缀约 32 字节
    type(datetime_type) :: da_start_time
    character(len=32) :: date_char

    path_end = 0
    do j = 1, min(len(base_path), 1024 - 32)
      if (ichar(base_path(j:j)) < 32 .or. ichar(base_path(j:j)) > 126) exit  ! null 或非可打印
      path_end = j
    end do
    ! 去掉尾部空格，避免调用方 1024 字符变量右侧 padding 导致路径错误
    max_base = path_end
    do j = path_end, 1, -1
      if (base_path(j:j) /= ' ') then
        max_base = j
        exit
      end if
    end do
    da_start_time = create_datetime(year=da_start_time_array(1), &
                                    month=da_start_time_array(2), &
                                    day=da_start_time_array(3), &
                                    hour=da_start_time_array(4), &
                                    minute=da_start_time_array(5))
    date_char = da_start_time%format('%Y-%m-%d-%H_%M_00')

    if (max_base > 0 .and. base_path(max_base:max_base) == '/') then
      write (filename, '(A, A, "_", I0, ".bin")') base_path(1:max_base), trim(date_char), file_idx
    else
      write (filename, '(A, "/", A, "_", I0, ".bin")') base_path(1:max_base), trim(date_char), file_idx
    end if
  end subroutine get_input_filename

  !---------------------------------------------------------------------------
  ! 生成输出文件路径
  ! 格式: base_path/member_{global_rank}.bin
  !---------------------------------------------------------------------------
  subroutine get_output_filename(base_path, global_rank, filename)
    character(len=*), intent(in)  :: base_path
    integer, intent(in)           :: global_rank
    character(len=1024), intent(out) :: filename
    integer :: max_base, j, path_end  ! 预留 "/member_" + I0(6位) + ".bin" = 18

    path_end = 0
    do j = 1, min(len(base_path), 1024 - 18)
      if (ichar(base_path(j:j)) < 32 .or. ichar(base_path(j:j)) > 126) exit
      path_end = j
    end do
    max_base = path_end
    do j = path_end, 1, -1
      if (base_path(j:j) /= ' ') then
        max_base = j
        exit
      end if
    end do
    write (filename, '(A, "/member_", I0, ".bin")') base_path(1:max_base), global_rank
  end subroutine get_output_filename

  !---------------------------------------------------------------------------
  ! BIND(C) 包装：供 Python (ctypes) 直接调用 Fortran generate_members_main
  ! 与 generate_members_main 参数一致，数组用 C 指针传入
  !---------------------------------------------------------------------------
  subroutine generate_members_main_c( &
      required_num_members, num_members_files, input_base_path_c, path_len, &
      octaves, persistence, amplitude, stretch, &
      perlin_member_counts_c, num_members_files_dim, &
      perlin_std_profile_c, num_lev_vars_dim, &
      num_lon, num_lat, num_lev_vars, num_grids, &
      comm_f, seed_perturb_c, output_field_c, log_verbose_c) bind(C, name="generate_members_main_c")
    use, intrinsic :: iso_c_binding
    integer(c_int), value :: required_num_members, num_members_files
    character(kind=c_char), intent(in) :: input_base_path_c(*)
    integer(c_int), value :: path_len
    integer(c_int), value :: octaves
    real(c_float), value :: persistence, amplitude, stretch
    type(c_ptr), value :: perlin_member_counts_c
    integer(c_int), value :: num_members_files_dim
    type(c_ptr), value :: perlin_std_profile_c
    integer(c_int), value :: num_lev_vars_dim
    integer(c_int), value :: num_lon, num_lat, num_lev_vars, num_grids
    integer(c_int), value :: comm_f
    integer(c_int), value :: seed_perturb_c  ! 1=启用 seed 扰动, 0=不启用（Python 用）
    type(c_ptr), value :: output_field_c
    integer(c_int), value :: log_verbose_c  ! 1=打印, 0=不打印（Python 用）

    character(len=1024) :: input_base_path
    integer(c_int), pointer :: perlin_member_counts_f(:)
    real(c_float), pointer :: perlin_std_profile_f(:)
    real(c_float), pointer :: output_field_f(:)
    integer :: i, ncopy

    ! C 字符串 -> Fortran 字符串：遇 null 或 path_len 即停，避免路径中混入乱码
    input_base_path = ' '
    ncopy = min(max(0, path_len), 1024)
    do i = 1, ncopy
      if (input_base_path_c(i) == c_null_char) exit
      input_base_path(i:i) = input_base_path_c(i)
    end do
    if (i <= 1024) input_base_path(i:1024) = ' '

    call c_f_pointer(perlin_member_counts_c, perlin_member_counts_f, [num_members_files_dim])
    call c_f_pointer(perlin_std_profile_c, perlin_std_profile_f, [num_lev_vars_dim])
    call c_f_pointer(output_field_c, output_field_f, [num_grids])

    call generate_members_main(required_num_members, num_members_files, trim(input_base_path), &
                               octaves, persistence, amplitude, stretch, &
                               perlin_member_counts_f, perlin_std_profile_f, &
                               num_lon, num_lat, num_lev_vars, num_grids, &
                               comm_f, (seed_perturb_c /= 0), output_field_f, log_verbose=(log_verbose_c /= 0))
  end subroutine generate_members_main_c

end module perlin_ensemble
