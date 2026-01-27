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
    use perlin_config
    use perlin_c_interface
    use flogger
    implicit none

contains
    subroutine generate_members_main(letkf_comm, input_base_path, output_field)
        !---------------------------------------------------------------------------
        ! 变量声明
        !---------------------------------------------------------------------------
        integer, intent(in) :: letkf_comm
        character(len=256), intent(in) :: input_base_path
        real(c_float), intent(out):: output_field(GRID_SIZE)   ! 输出场 [N_LEV * N_LAT * N_LON]

        ! MPI 变量
        integer :: ierr, letkf_rank, letkf_size
        integer :: letkf_group_comm, letkf_group_rank, letkf_group_size
        integer :: color, key

        ! 任务分配
        integer :: file_idx          ! 当前进程负责的文件索引 (0-based)
        integer :: total_members     ! 总成员数

        ! 数据数组
        real(c_float), allocatable :: input_field(:)    ! 初值场 [N_LEV * N_LAT * N_LON]
        real(c_float), allocatable :: std_field(:)      ! 标准差场 [N_LEV * N_LAT * N_LON]

        ! 文件操作
        character(len=256) :: input_filename, output_filename
        character(len=256) :: output_base_path
        integer :: file_unit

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
        ! 检查进程数是否足够
        !---------------------------------------------------------------------------
        total_members = get_total_members()

        if (letkf_rank == 0) then
            print '(A)', '================================================'
            print '(A)', ' Perlin 球面噪声集合成员生成程序'
            print '(A)', '================================================'
            print '(A, I8)',    ' 总 MPI 进程数:     ', letkf_size
            print '(A, I8)',    ' 需要成员总数:      ', total_members
            print '(A, I8)',    ' 初值文件数:        ', N_FILES
            print '(A, I8)',    ' 垂直层数 (N_LEV):  ', N_LEV
            print '(A, I8)',    ' 纬度格点 (N_LAT):  ', N_LAT
            print '(A, I8)',    ' 经度格点 (N_LON):  ', N_LON
            print '(A, I12)',   ' 单场大小 (格点):   ', GRID_SIZE
            print '(A)', '------------------------------------------------'
        end if

        if (letkf_size < total_members) then
            if (letkf_rank == 0) then
                print '(A)', '[Perlin错误] MPI 进程数不足！'
                print '(A, I8, A, I8)', '需要至少 ', total_members, ' 个进程，当前只有 ', letkf_size
            end if
            call MPI_Finalize(ierr)
            stop 1
        end if

        !---------------------------------------------------------------------------
        ! 设置文件路径
        !---------------------------------------------------------------------------
        ! input_base_path = '/home/share/weihao/member_test'   ! 输入文件目录
        output_base_path = './file/output' ! 输出文件目录


        if (letkf_rank == 0 .and. letkf_size > total_members) then
            print '(A, I8)', '[提示] 空闲进程数: ', letkf_size - total_members
        end if

        !---------------------------------------------------------------------------
        ! Step 1: 确定当前进程负责的文件并根据文件分组
        !---------------------------------------------------------------------------

        if(letkf_rank < total_members) then
            file_idx = get_file_index(letkf_rank)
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
            if(letkf_group_rank == 0) then
                print '(A, I6, A, I4, A, I4)', &
                    '[组长进程] letkf_rank=', letkf_rank, &
                    '  letkf_group_idx=', file_idx, &
                    '  letkf_group_size=', letkf_group_size     
            end if
            !---------------------------------------------------------------------------
            ! Step 3: 分配内存
            !---------------------------------------------------------------------------
            allocate(input_field(GRID_SIZE))
            allocate(std_field(GRID_SIZE))
            ! allocate(output_field(GRID_SIZE))
            
            !---------------------------------------------------------------------------
            ! Step 4: 获取初值场 (组长读取，组内广播)
            !---------------------------------------------------------------------------
            if (letkf_group_rank == 0) then
                ! 组长：读取二进制文件
                call get_input_filename(input_base_path, file_idx, input_filename)
                
                print '(A, I6, A, A)', '[读取] 进程 ', letkf_rank, ' 读取文件: ', trim(input_filename)
                
                open(newunit=file_unit, file=trim(input_filename), &
                    status='old', access='stream', form='unformatted', iostat=ierr)
                
                if (ierr /= 0) then
                    print '(A, A)', '[错误] 无法打开文件: ', trim(input_filename)
                    call MPI_Abort(letkf_comm, 1, ierr)
                end if
                
                read(file_unit) input_field
                close(file_unit)
            end if
            
            ! 组内广播初值场
            call MPI_Bcast(input_field, int(GRID_SIZE), MPI_REAL, 0, letkf_group_comm, ierr)
            
            !---------------------------------------------------------------------------
            ! Step 5: 准备标准差场 (从 69 维剖面扩展为 3D)
            !---------------------------------------------------------------------------
            call expand_std_profile(std_field)
            
            !---------------------------------------------------------------------------
            ! Step 6: 生成集合成员
            !   - 组长 (letkf_group_rank=0): 直接使用原始初值场作为种子成员，不做扰动
            !   - 组员 (letkf_group_rank>0): 调用 C 函数生成扰动成员
            !---------------------------------------------------------------------------
            if (letkf_group_rank == 0) then
                ! 组长：直接复制初值场作为种子成员（不做扰动）
                !print '(A, I6, A)', '[种子] 进程 ', letkf_rank, ' 使用原始初值场 (无扰动)'
                output_field = input_field
            else
                ! 组员：调用 C 函数生成扰动成员
                !print '(A, I6, A)', '[计算] 进程 ', letkf_rank, ' 开始生成扰动成员...'
                
                call generate_members( &
                    input_field,       &  ! 初值场
                    std_field,         &  ! 标准差场
                    output_field,      &  ! 输出场
                    1,                 &  ! num_members = 1 (每个进程生成1个成员)
                    N_LEV,             &  ! 层数
                    N_LON,             &  ! 经度格点数
                    N_LAT,             &  ! 纬度格点数
                    OCTAVES,           &  ! 倍频数
                    PERSISTENCE,       &  ! 持续性
                    AMPLITUDE,         &  ! 振幅
                    STRETCH,           &  ! 伸缩因子
                    letkf_rank         &  ! 使用全局 rank 作为随机种子
                )
            end if
            
            !---------------------------------------------------------------------------
            ! Step 7: 验证 - 输出相同区域的数值
            !---------------------------------------------------------------------------
            verify_idx = 999  ! 验证第999个格点的值
            verify_value = output_field(verify_idx)
            
            print '(A, I6, A, I8, A, E15.8)', &
                '[验证] 进程 ', letkf_rank, &
                '  output[', verify_idx, '] = ', verify_value
            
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
            deallocate(input_field)
            deallocate(std_field)
            ! deallocate(output_field)
        else
            ! 空闲进程
            print '(A, I6, A)', '[空闲] 进程 ', letkf_rank, ' 等待结束...'            
        end if


        !---------------------------------------------------------------------------
        ! 统计时间
        !---------------------------------------------------------------------------
        call MPI_Barrier(letkf_comm, ierr)
        end_time = MPI_Wtime()

        ! log_print_root

        if (letkf_rank == 0) then
            print '(A)', '================================================'
            print '(A, F10.3, A)', ' 总运行时间: ', end_time - start_time, ' 秒'
            print '(A)', ' 在线生成完成!'
            print '(A)', '================================================'
        end if
    
    end subroutine generate_members_main
    
    !---------------------------------------------------------------------------
    ! 将 69 维标准差剖面扩展为完整的 3D 场
    ! 同一层的所有经纬度格点使用相同的标准差值
    !---------------------------------------------------------------------------
    subroutine expand_std_profile(std_3d)
        real(c_float), intent(out) :: std_3d(:)
        integer :: k, lat, lon, idx
        integer :: grid_per_lev
        
        grid_per_lev = N_LAT * N_LON
        
        do k = 1, N_LEV
            do lat = 1, N_LAT
                do lon = 1, N_LON
                    ! 索引计算: (k-1) * N_LAT * N_LON + (lat-1) * N_LON + lon
                    idx = (k - 1) * grid_per_lev + (lat - 1) * N_LON + lon
                    std_3d(idx) = std_profile(k)
                end do
            end do
        end do
    end subroutine expand_std_profile

end module perlin_ensemble
