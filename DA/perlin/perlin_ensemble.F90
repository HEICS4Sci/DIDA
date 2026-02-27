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
                                   letkf_comm, &
                                   output_field)
    !---------------------------------------------------------------------------
    ! 变量声明
    !---------------------------------------------------------------------------
    integer, intent(in) :: required_num_members, num_members_files
    character(len=256), intent(in) :: input_base_path
    ! perlin参数
    integer, intent(in) :: octaves
    real(c_float), intent(in) :: persistence, amplitude, stretch
    ! 场常量
    integer, intent(in) :: num_lon, num_lat, num_lev_vars, num_grids
    ! 扰动
    integer, dimension(num_members_files), intent(in) :: perlin_member_counts
    real(c_float), dimension(num_lev_vars), intent(in) :: perlin_std_profile
    ! LETKF通信子
    integer, intent(in) :: letkf_comm
    real(c_float), intent(out):: output_field(num_grids)   ! 输出场 [num_lev_vars * num_lat * num_lon]

    ! MPI 变量
    integer :: ierr
    integer :: letkf_rank, letkf_size
    integer :: letkf_group_comm, letkf_group_rank, letkf_group_size
    integer :: color, key

    ! 任务分配
    integer :: file_idx          ! 当前进程负责的文件索引 (0-based)
    integer :: perlin_total_members     ! 总成员数

    ! 数据数组
    real(c_float), allocatable :: input_field(:)    ! 初值场 [num_lev_vars * num_lat * num_lon]
    real(c_float), allocatable :: std_field(:)      ! 标准差场 [num_lev_vars * num_lat * num_lon]

    ! 文件操作
    character(len=256) :: input_filename, output_filename
    ! character(len=256) :: output_base_path
    integer :: file_unit

    character(len=2048) :: msg_buffer

    ! 计时
    double precision :: start_time, end_time

    ! 验证
    integer :: verify_idx
    real(c_float) :: verify_value

    !---------------------------------------------------------------------------
    ! 初始化 MPI
    !---------------------------------------------------------------------------
    call MPI_Comm_rank(letkf_comm, letkf_rank, ierr)
    call MPI_Comm_size(letkf_comm, letkf_size, ierr)

    start_time = MPI_Wtime()
    !---------------------------------------------------------------------------
    ! 计算总任务量 (所有文件需要生成的成员总数)
    !---------------------------------------------------------------------------
    perlin_total_members = sum(perlin_member_counts)
    !---------------------------------------------------------------------------
    ! 检查进程数是否足够
    !---------------------------------------------------------------------------
    if (perlin_total_members /= required_num_members) then
      call log_error("perlin扰动后的集合成员数"//to_str(perlin_total_members)//"!="//to_str(required_num_members))
    end if
    if (letkf_size < perlin_total_members) then
      call log_error("LETKF进程数小于集合成员数!")
    end if
    call log_print_root('[提示] 空闲进程数: '//to_str(letkf_size - perlin_total_members))
    ! 使用 // 拼接字符串，并用 new_line('A') 换行
    msg_buffer = new_line('A')// &
      '================================================'//new_line('A')// &
      ' Perlin 球面噪声集合成员生成程序'//new_line('A')// &
      '================================================'//new_line('A')// &
      ' 总 MPI 进程数:     '//to_str(letkf_size)//new_line('A')// &
      ' 需要成员总数:      '//to_str(perlin_total_members)//new_line('A')// &
      ' 初值文件数:        '//to_str(num_members_files)//new_line('A')// &
      ' 经度格点 (num_lon):  '//to_str(num_lon)//new_line('A')// &
      ' 纬度格点 (num_lat):  '//to_str(num_lat)//new_line('A')// &
      ' 总变量数 (num_lev_vars):  '//to_str(num_lev_vars)//new_line('A')// &
      ' 单场大小 (格点):   '//to_str(num_grids)//new_line('A')// &
      '------------------------------------------------'
    ! 只调用一次打印函数
    call log_print_root(trim(msg_buffer))

    !---------------------------------------------------------------------------
    ! 设置文件路径
    !---------------------------------------------------------------------------
    ! input_base_path = '/home/share/weihao/member_test'   ! 输入文件目录
    ! output_base_path = './file/output' ! 输出文件目录

    !---------------------------------------------------------------------------
    ! Step 1: 确定当前进程负责的文件并根据文件分组
    !---------------------------------------------------------------------------

    if (letkf_rank < perlin_total_members) then
      file_idx = get_file_index(num_members_files, letkf_rank, perlin_member_counts)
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

    key = letkf_rank
    call MPI_Comm_split(letkf_comm, color, key, letkf_group_comm, ierr)

    if (letkf_group_comm /= MPI_COMM_NULL) then

      call MPI_Comm_rank(letkf_group_comm, letkf_group_rank, ierr)
      call MPI_Comm_size(letkf_group_comm, letkf_group_size, ierr)

      ! 打印分组信息
      if (letkf_group_rank == 0) then
        call log_notice('[组长进程] letkf_rank='//to_str(letkf_rank)// &
                        '  letkf_group_idx='//to_str(file_idx)// &
                        '  letkf_group_size='//to_str(letkf_group_size))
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
      if (letkf_group_rank == 0) then
        ! 组长：读取二进制文件
        call get_input_filename(input_base_path, file_idx, input_filename)
        call log_notice('[读取] 组长进程读取文件: '//trim(input_filename))
        ! TODO: 单精度初值场
        open (newunit=file_unit, file=trim(input_filename), &
              status='old', access='direct', form='unformatted', iostat=ierr, recl=4*num_grids)
        if (ierr /= 0) then
          call log_error('[错误] 无法打开文件: '//trim(input_filename))
        end if

        read (file_unit, rec=1) input_field
        close (file_unit)
      end if

      ! TODO: 单精度初值场
      ! 组内广播初值场
      call MPI_Bcast(input_field, int(num_grids), MPI_REAL, 0, letkf_group_comm, ierr)

      !---------------------------------------------------------------------------
      ! Step 5: 准备标准差场 (从 69 维剖面扩展为 3D)
      !---------------------------------------------------------------------------
      call expand_perlin_std_profile(num_lon, num_lat, num_lev_vars, perlin_std_profile, std_field)

      !---------------------------------------------------------------------------
      ! Step 6: 生成集合成员
      !   - 组长 (letkf_group_rank=0): 直接使用原始初值场作为种子成员，不做扰动
      !   - 组员 (letkf_group_rank>0): 调用 C 函数生成扰动成员
      !---------------------------------------------------------------------------
      if (letkf_group_rank == 0) then
        ! 组长：直接复制初值场作为种子成员（不做扰动）
        !print '(A, I6, A)', '[种子] 进程 ', letkf_rank, ' 使用原始初值场 (无扰动)'
        output_field(:) = input_field(:)
      else
        ! 组员：调用 C 函数生成扰动成员
        !print '(A, I6, A)', '[计算] 进程 ', letkf_rank, ' 开始生成扰动成员...'
        ! output_field(:) = input_field(:)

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
          letkf_rank &  ! 使用全局 rank 作为随机种子
          )
      end if

      !---------------------------------------------------------------------------
      ! Step 7: 验证 - 输出相同区域的数值
      !---------------------------------------------------------------------------
      verify_idx = 999  ! 验证第999个格点的值
      verify_value = output_field(verify_idx)

      call log_notice('[验证] output['//to_str(verify_idx)//'] = '// &
                      to_str(verify_value, 8))

      !---------------------------------------------------------------------------
      ! Step 8: (可选) 写入输出文件
      !---------------------------------------------------------------------------
      ! 取消注释以启用输出
      ! call get_output_filename(output_base_path, letkf_rank, output_filename)
      ! open(newunit=file_unit, file=trim(output_filename), &
      !      status='replace', access='stream', form='unformatted')
      ! write(file_unit) output_field
      ! close(file_unit)
      ! print '(A, I6, A, A)', '[输出] 进程 ', letkf_rank, ' 写入文件: ', trim(output_filename)

      !---------------------------------------------------------------------------
      ! 清理资源
      !---------------------------------------------------------------------------
      deallocate (input_field)
      deallocate (std_field)
      ! deallocate(output_field)
    else
      ! 空闲进程
      call log_notice('[空闲] 等待结束...')
    end if

    !---------------------------------------------------------------------------
    ! 统计时间
    !---------------------------------------------------------------------------
    call MPI_Barrier(letkf_comm, ierr)
    end_time = MPI_Wtime()

    ! 拼接所有信息到缓冲区，使用 new_line('A') 实现换行
    msg_buffer = &
      '================================================'//new_line('A')// &
      ' 总运行时间: '//to_str(end_time - start_time, 8)//' 秒'//new_line('A')// &
      ' 在线生成完成!'//new_line('A')// &
      '================================================'

    ! 一次性打印
    call log_print_root(trim(msg_buffer))

  end subroutine generate_members_main

  !---------------------------------------------------------------------------
  ! NN 侧单秩生成 local_nmem 个成员（供 module_nn_coupler 初值阶段调用）
  ! 每秩读一个种子文件、扩展 std、调 C 生成，输出为 C 序 (member,lev,lat,lon) 的 1D 数组
  !---------------------------------------------------------------------------
  subroutine generate_members_nn_rank(init_root_path, mem_st, local_nmem, &
                                     num_lon, num_lat, num_lev_vars, &
                                     octaves, persistence, amplitude, stretch, &
                                     perlin_std_profile, task_id, output_field)
    character(len=256), intent(in) :: init_root_path
    integer, intent(in) :: mem_st, local_nmem, num_lon, num_lat, num_lev_vars
    integer, intent(in) :: octaves, task_id
    real(c_float), intent(in) :: persistence, amplitude, stretch
    real(c_float), intent(in) :: perlin_std_profile(num_lev_vars)
    real(c_float), intent(out) :: output_field(local_nmem*num_lev_vars*num_lat*num_lon)

    integer :: num_grids, grid_per_lev, lth, lens, file_unit, ierr
    character(len=256) :: input_filename
    character(len=10) :: s_id
    real(c_float), allocatable :: input_field(:), std_field(:)
    integer :: ix, iy, iz, im, idx
    real(4), allocatable :: temp_data(:, :, :)

    num_grids = num_lev_vars*num_lat*num_lon
    grid_per_lev = num_lat*num_lon

    allocate (input_field(num_grids))
    allocate (std_field(num_grids))
    allocate (temp_data(num_lon, num_lat, num_lev_vars))

    ! 种子文件：与 DA 一致，用 member 0 的路径（占位为末 4 字符，替换为数字与 .bin）
    input_filename = init_root_path
    lth = len_trim(init_root_path)
    write (s_id, "(i0)") 0
    lens = len_trim(s_id)
    if (lth >= 5) then
      input_filename(lth - 4:lth - 4 + lens - 1) = s_id
      input_filename(lth - 4 + lens:lth - 4 + lens + 3) = '.bin'
    end if

    open (newunit=file_unit, file=trim(input_filename), status='old', access='direct', &
          form='unformatted', iostat=ierr, recl=4*num_grids)
    if (ierr /= 0) then
      call log_error("generate_members_nn_rank: cannot open "//trim(input_filename))
    end if
    read (file_unit, rec=1) temp_data
    close (file_unit)

    ! (lon,lat,lev) -> (lev,lat,lon) 的 C 序 1D
    do iz = 1, num_lev_vars
      do iy = 1, num_lat
        do ix = 1, num_lon
          idx = (iz - 1)*grid_per_lev + (iy - 1)*num_lon + ix
          input_field(idx) = real(temp_data(ix, iy, iz), c_float)
        end do
      end do
    end do
    deallocate (temp_data)

    call expand_perlin_std_profile(num_lon, num_lat, num_lev_vars, perlin_std_profile, std_field)

    call generate_members(input_field, std_field, output_field, &
                          int(local_nmem, c_int), int(num_lev_vars, c_int), &
                          int(num_lon, c_int), int(num_lat, c_int), &
                          int(octaves, c_int), persistence, amplitude, stretch, int(task_id, c_int))

    deallocate (input_field)
    deallocate (std_field)
  end subroutine generate_members_nn_rank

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
  ! 格式: base_path/20171217_336_{file_idx}.bin
  !---------------------------------------------------------------------------
  subroutine get_input_filename(base_path, file_idx, filename)
    character(len=*), intent(in)  :: base_path
    integer, intent(in)           :: file_idx  ! 0-based
    character(len=256), intent(out) :: filename

    write (filename, '(A, "/20171217_336_", I0, ".bin")') trim(base_path), file_idx
  end subroutine get_input_filename

  !---------------------------------------------------------------------------
  ! 生成输出文件路径
  ! 格式: base_path/member_{global_rank}.bin
  !---------------------------------------------------------------------------
  subroutine get_output_filename(base_path, global_rank, filename)
    character(len=*), intent(in)  :: base_path
    integer, intent(in)           :: global_rank
    character(len=256), intent(out) :: filename

    write (filename, '(A, "/member_", I0, ".bin")') trim(base_path), global_rank
  end subroutine get_output_filename

end module perlin_ensemble
