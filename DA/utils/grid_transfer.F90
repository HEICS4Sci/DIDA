!==============================================================================
! Module: grid_transfer
! 
! 提供网格数据传输功能，用于替代或对比 MCT 的 Send/Recv 通信
! 数据类型与 MPI 类型由 prec_config.inc 的 yb_type / yb_size 配置。
!==============================================================================
#include "../../../prec_config.inc"
module grid_transfer
  use mpi
  implicit none
  private
#if yb_size == 4
  integer, parameter, public :: GT_MPI_REAL = MPI_REAL
#else
  integer, parameter, public :: GT_MPI_REAL = MPI_DOUBLE_PRECISION
#endif

  ! 传输模式常量
  integer, parameter, public :: GT_MODE_NAIVE = 1
  integer, parameter, public :: GT_MODE_2STAGE = 2

  ! 公开的派生类型
  public :: gt_peer_t
  public :: gt_peer_comm_desc_t
  public :: gt_grid_t
  public :: gt_transfer_t           ! 统一接口 (推荐使用)
  public :: gt_transfer_naive_t     ! 直接使用也可以
  public :: gt_transfer_2stage_t    ! 直接使用也可以

  ! 公开的子程序 (旧接口，保持向后兼容)
  public :: gt_calc_forwarder_mapping
  public :: pack_overlap_segment_r8
  public :: unpack_overlap_segment_r8

  !============================================================================
  ! 派生类型定义
  !============================================================================

  ! 派生类型：存储 peer 的网格重叠信息
  type :: gt_peer_t
    integer :: peer_rank            ! peer 进程的 world rank
    integer :: peer_color           ! peer 进程的 color (sender_color 或 recv_color)
    integer :: overlap_xst          ! 重叠区域经度起点
    integer :: overlap_xed          ! 重叠区域经度终点
    integer :: overlap_yst          ! 重叠区域纬度起点
    integer :: overlap_yed          ! 重叠区域纬度终点
    integer :: overlap_memst        ! 重叠区域集合成员起点
    integer :: overlap_memed        ! 重叠区域集合成员终点
  end type gt_peer_t

  ! 派生类型：存储 peer 的 MPI 通信描述信息
  type :: gt_peer_comm_desc_t
    integer :: payload_count        ! overlap 区域的元素数量
    integer :: src_rank             ! 源进程的 world rank (发送方)
    integer :: dst_rank             ! 目标进程的 world rank (接收方)
    integer :: forwarder_rank       ! 转发进程的 world rank (-1 表示直接通信)
  end type gt_peer_comm_desc_t

  !============================================================================
  ! 新类型：gt_grid_t - 网格信息与重叠关系
  !============================================================================
  type :: gt_grid_t
    ! 本进程网格信息
    integer :: my_color              ! 本进程的 color
    integer :: my_rank               ! 本进程在 MPI_COMM_WORLD 中的 rank
    integer :: xst, xed              ! 本进程经度范围 (全局坐标)
    integer :: yst, yed              ! 本进程纬度范围 (全局坐标)
    integer :: mem_st, mem_ed        ! 本进程成员范围
    integer :: nlev                  ! 层数
    integer :: nx, ny, nmem          ! 本地维度大小
    
    ! Peer 重叠信息
    integer :: peer_color            ! 对端进程的 color
    integer :: num_peers             ! peer 数量
    type(gt_peer_t), allocatable :: peers(:)  ! 各 peer 的重叠信息
    
    logical :: initialized = .false.
  contains
    procedure :: init => gt_grid_init
    procedure :: cleanup => gt_grid_cleanup
  end type gt_grid_t

  !============================================================================
  ! 新类型：gt_transfer_naive_t - 直接点对点传输执行器
  !============================================================================
  type :: gt_transfer_naive_t
    integer :: sender_color          ! 发送方 color
    integer :: recv_color            ! 接收方 color
    type(gt_grid_t), pointer :: grid => null()  ! 指向 grid
    type(gt_peer_comm_desc_t), allocatable :: comm_descs(:)
    logical :: initialized = .false.
  contains
    procedure :: init => gt_transfer_naive_init
    procedure :: execute => gt_transfer_naive_execute
    procedure :: cleanup => gt_transfer_naive_cleanup
  end type gt_transfer_naive_t

  !============================================================================
  ! 新类型：gt_transfer_2stage_t - 两阶段聚合传输执行器
  ! 在 init 时完成 Phase 1-3 (描述信息交换和聚合计划)
  ! 在 execute 时只做 Phase 4-6 (实际数据传输)
  !============================================================================
  integer, parameter :: GT_2STAGE_DESC_SIZE = 4  ! desc = [payload_count, src_rank, forwarder_rank, dst_rank]
  
  type :: gt_transfer_2stage_t
    integer :: sender_color          ! 发送方 color
    integer :: recv_color            ! 接收方 color
    type(gt_grid_t), pointer :: grid => null()  ! 指向 grid
    type(gt_peer_comm_desc_t), allocatable :: comm_descs(:)
    logical :: initialized = .false.
    
    ! ---- Forwarder 信息 (Phase 1-2 计算) ----
    integer :: my_n_fwd_recv = 0                  ! 本进程作为 forwarder 收到的描述数
    integer, allocatable :: fwd_recv_descs(:,:)  ! (DESC_SIZE, my_n_fwd_recv) forwarder 收到的描述
    integer, allocatable :: fwd_buf_offsets(:)   ! (my_n_fwd_recv) 每个 segment 在 fwd_buf 中的偏移
    integer :: fwd_buf_total_size = 0            ! forwarder 缓冲区总大小
    integer :: n_unique_dst = 0                  ! unique 目标 Receiver 数量
    integer, allocatable :: seg_to_agg(:)        ! (my_n_fwd_recv) segment 到聚合组的映射
    integer, allocatable :: agg_dst(:)           ! (n_unique_dst) 每个聚合组的目标 Receiver
    integer, allocatable :: agg_count(:)         ! (n_unique_dst) 每个聚合组的元素数
    integer, allocatable :: agg_offset(:)        ! (n_unique_dst) 每个聚合组在 agg_buf 中的偏移
    
    ! ---- Receiver 信息 (Phase 3 计算) ----
    integer :: n_stage2_recv = 0                 ! Receiver 收到的描述数
    integer, allocatable :: stage2_recv_descs(:,:)  ! (DESC_SIZE, n_stage2_recv)
    integer, allocatable :: recv_offsets(:)      ! (n_stage2_recv) 接收偏移
    integer :: recv_total_size = 0               ! 接收缓冲区总大小
    integer :: n_fwd_for_recv = 0                ! 向本 Receiver 发送数据的 forwarder 数量
    integer, allocatable :: recv_fwd_ranks(:)    ! (n_fwd_for_recv) forwarder 的 rank
    integer, allocatable :: recv_fwd_counts(:)   ! (n_fwd_for_recv) 每个 forwarder 发送的元素数
    integer, allocatable :: recv_fwd_offsets(:)  ! (n_fwd_for_recv) 每个 forwarder 数据的偏移
    
    ! ---- Sender 信息 ----
    integer, allocatable :: send_offsets(:)      ! (num_peers) 每个 peer 在 send_buf 中的偏移
    integer :: total_send_size = 0               ! send_buf 总大小
  contains
    procedure :: init => gt_transfer_2stage_init
    procedure :: execute => gt_transfer_2stage_execute
    procedure :: cleanup => gt_transfer_2stage_cleanup
  end type gt_transfer_2stage_t

  !============================================================================
  ! 统一接口：gt_transfer_t - 根据 mode 自动选择 naive 或 2stage
  !============================================================================
  type :: gt_transfer_t
    integer :: mode = 0              ! GT_MODE_NAIVE 或 GT_MODE_2STAGE
    type(gt_transfer_naive_t) :: naive
    type(gt_transfer_2stage_t) :: twostage
    logical :: initialized = .false.
  contains
    procedure :: init => gt_transfer_init
    procedure :: execute => gt_transfer_execute
    procedure :: cleanup => gt_transfer_cleanup
  end type gt_transfer_t

contains

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    辅助子程序：将 overlap 区域数据打包到连续缓冲区 (yb_type，与 prec_config 一致)
!    打包顺序 (Fortran order): lon 变化最快, 然后 lat, lev, mem
!BOP -------------------------------------------------------------------
subroutine pack_overlap_segment_r8(data_array, my_xst, my_yst, my_memst, &
                                   ov_xst, ov_xed, ov_yst, ov_yed, ov_mst, ov_med, &
                                   buf)
  implicit none
  yb_type, intent(in) :: data_array(:,:,:,:)     ! (lon, lat, lev, mem)
  integer, intent(in) :: my_xst, my_yst, my_memst   ! 本进程的全局坐标起点
  integer, intent(in) :: ov_xst, ov_xed             ! overlap 区域的经度范围 (全局坐标)
  integer, intent(in) :: ov_yst, ov_yed             ! overlap 区域的纬度范围 (全局坐标)
  integer, intent(in) :: ov_mst, ov_med             ! overlap 区域的成员范围 (全局坐标)
  yb_type, intent(out) :: buf(:)                    ! 输出缓冲区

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
end subroutine pack_overlap_segment_r8

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    辅助子程序：将连续缓冲区数据解包到 overlap 区域 (yb_type，与 prec_config 一致)
!    解包顺序与打包顺序一致 (Fortran order): lon 变化最快
!BOP -------------------------------------------------------------------
subroutine unpack_overlap_segment_r8(buf, data_array, my_xst, my_yst, my_memst, &
                                     ov_xst, ov_xed, ov_yst, ov_yed, ov_mst, ov_med)
  implicit none
  yb_type, intent(in) :: buf(:)                     ! 输入缓冲区
  yb_type, intent(inout) :: data_array(:,:,:,:)    ! (lon, lat, lev, mem)
  integer, intent(in) :: my_xst, my_yst, my_memst  ! 本进程的全局坐标起点
  integer, intent(in) :: ov_xst, ov_xed            ! overlap 区域的经度范围 (全局坐标)
  integer, intent(in) :: ov_yst, ov_yed            ! overlap 区域的纬度范围 (全局坐标)
  integer, intent(in) :: ov_mst, ov_med            ! overlap 区域的成员范围 (全局坐标)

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
end subroutine unpack_overlap_segment_r8

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    辅助子程序：计算并填充 forwarder_rank
!    采用分组对齐策略：DA 进程按 nn_size 分组，组内第 i 个 DA 作为发往 NN[i] 的 forwarder
!BOP -------------------------------------------------------------------
subroutine gt_calc_forwarder_mapping(mpi_comm, my_color, sender_color, recv_color, &
                                     num_peers, my_comm_descs)
  implicit none
  integer, intent(in) :: mpi_comm             ! MPI 通信域
  integer, intent(in) :: my_color             ! 本进程的 color
  integer, intent(in) :: sender_color         ! 发送方的 color
  integer, intent(in) :: recv_color           ! 接收方的 color
  integer, intent(in) :: num_peers            ! peer 数量
  type(gt_peer_comm_desc_t), intent(inout) :: my_comm_descs(:)  ! 通信描述数组

  integer :: world_rank, world_size, ierr
  integer :: i, j, recv_idx
  integer :: group_size, group_idx, slot, fwd_sender_local_idx
  integer :: my_sender_local_idx
  integer :: dst_recv_rank, src_sender_rank
  logical :: is_sender, is_receiver

  ! 收集所有进程的 color
  integer, allocatable :: all_colors(:)
  integer :: sender_size, recv_size
  integer, allocatable :: sender_ranks(:), recv_ranks(:)

  if (num_peers <= 0) return

  call MPI_Comm_rank(mpi_comm, world_rank, ierr)
  call MPI_Comm_size(mpi_comm, world_size, ierr)

  is_sender = (my_color == sender_color)
  is_receiver = (my_color == recv_color)

  ! 收集所有进程的 color
  allocate(all_colors(0:world_size-1))
  call MPI_Allgather(my_color, 1, MPI_INTEGER, all_colors, 1, MPI_INTEGER, mpi_comm, ierr)

  ! 构建 sender_ranks 和 recv_ranks 数组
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
    ! Sender 进程：计算本进程在 Sender 组内的索引
    my_sender_local_idx = -1
    do i = 1, sender_size
      if (sender_ranks(i) == world_rank) then
        my_sender_local_idx = i
        exit
      end if
    end do

    ! 分组对齐策略
    group_size = recv_size
    group_idx = (my_sender_local_idx - 1) / group_size  ! 0-based 组号

    do i = 1, num_peers
      dst_recv_rank = my_comm_descs(i)%dst_rank
      ! 找到 dst_recv 在 recv_ranks 中的索引
      recv_idx = -1
      do j = 1, recv_size
        if (recv_ranks(j) == dst_recv_rank) then
          recv_idx = j
          exit
        end if
      end do

      ! 计算 forwarder
      slot = recv_idx
      fwd_sender_local_idx = group_idx * group_size + slot
      if (fwd_sender_local_idx > sender_size) then
        fwd_sender_local_idx = mod(fwd_sender_local_idx - 1, sender_size) + 1
      end if
      my_comm_descs(i)%forwarder_rank = sender_ranks(fwd_sender_local_idx)
    end do

  else if (is_receiver) then
    ! Receiver 进程：根据 src_sender 计算其对应的 forwarder
    do i = 1, num_peers
      src_sender_rank = my_comm_descs(i)%src_rank
      ! 找到 src_sender 在 sender_ranks 中的索引
      my_sender_local_idx = -1
      do j = 1, sender_size
        if (sender_ranks(j) == src_sender_rank) then
          my_sender_local_idx = j
          exit
        end if
      end do

      ! 找到本 Receiver 在 recv_ranks 中的索引
      recv_idx = -1
      do j = 1, recv_size
        if (recv_ranks(j) == world_rank) then
          recv_idx = j
          exit
        end if
      end do

      ! 计算 forwarder (与 Sender 侧相同的逻辑)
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

end subroutine gt_calc_forwarder_mapping

!==============================================================================
! gt_grid_t 方法实现
!==============================================================================

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_grid_t%init - 初始化网格信息并计算与异色进程的重叠
!BOP -------------------------------------------------------------------
subroutine gt_grid_init(this, mpi_comm, my_color, peer_color, &
                        xst, xed, yst, yed, mem_st, mem_ed, nlev)
  implicit none
  class(gt_grid_t), intent(inout) :: this
  integer, intent(in) :: mpi_comm         ! MPI 通信域 (通常是 MPI_COMM_WORLD)
  integer, intent(in) :: my_color         ! 本进程的 color
  integer, intent(in) :: peer_color       ! 对端进程的 color
  integer, intent(in) :: xst, xed         ! 本进程经度范围 (全局坐标)
  integer, intent(in) :: yst, yed         ! 本进程纬度范围 (全局坐标)
  integer, intent(in) :: mem_st, mem_ed   ! 本进程成员范围
  integer, intent(in) :: nlev             ! 层数

  integer, parameter :: GATHER_SIZE = 7
  integer :: my_data(GATHER_SIZE)
  integer, allocatable :: all_data(:)
  integer :: world_rank, world_size, ierr
  integer :: i, cnt
  integer :: p_rank, p_color
  integer :: p_xst, p_xed, p_yst, p_yed
  integer :: p_mem_st, p_mem_ed

  ! 如果已初始化，先清理
  if (this%initialized) call this%cleanup()

  ! 保存本进程网格信息
  call MPI_Comm_rank(mpi_comm, world_rank, ierr)
  call MPI_Comm_size(mpi_comm, world_size, ierr)

  this%my_color = my_color
  this%my_rank = world_rank
  this%xst = xst
  this%xed = xed
  this%yst = yst
  this%yed = yed
  this%mem_st = mem_st
  this%mem_ed = mem_ed
  this%nlev = nlev
  this%nx = xed - xst + 1
  this%ny = yed - yst + 1
  this%nmem = mem_ed - mem_st + 1
  this%peer_color = peer_color

  ! 收集所有进程的区域信息
  my_data(1) = my_color
  my_data(2) = xst
  my_data(3) = xed
  my_data(4) = yst
  my_data(5) = yed
  my_data(6) = mem_st
  my_data(7) = mem_ed
  allocate(all_data(world_size * GATHER_SIZE))
  call MPI_Allgather(my_data, GATHER_SIZE, MPI_INTEGER, &
                     all_data, GATHER_SIZE, MPI_INTEGER, &
                     mpi_comm, ierr)

  ! 第一遍：统计 peer 数量
  cnt = 0
  do i = 0, world_size - 1
    p_color = all_data(i * GATHER_SIZE + 1)
    if (p_color == peer_color) then
      p_xst = all_data(i * GATHER_SIZE + 2)
      p_xed = all_data(i * GATHER_SIZE + 3)
      p_yst = all_data(i * GATHER_SIZE + 4)
      p_yed = all_data(i * GATHER_SIZE + 5)
      p_mem_st = all_data(i * GATHER_SIZE + 6)
      p_mem_ed = all_data(i * GATHER_SIZE + 7)
      ! 检查三维是否都有交集
      if (xst <= p_xed .and. xed >= p_xst .and. &
          yst <= p_yed .and. yed >= p_yst .and. &
          mem_st <= p_mem_ed .and. mem_ed >= p_mem_st) then
        cnt = cnt + 1
      end if
    end if
  end do
  this%num_peers = cnt

  ! 第二遍：填充 peer 信息
  allocate(this%peers(this%num_peers))
  cnt = 0
  do i = 0, world_size - 1
    p_rank = i
    p_color = all_data(i * GATHER_SIZE + 1)
    if (p_color == peer_color) then
      p_xst = all_data(i * GATHER_SIZE + 2)
      p_xed = all_data(i * GATHER_SIZE + 3)
      p_yst = all_data(i * GATHER_SIZE + 4)
      p_yed = all_data(i * GATHER_SIZE + 5)
      p_mem_st = all_data(i * GATHER_SIZE + 6)
      p_mem_ed = all_data(i * GATHER_SIZE + 7)
      if (xst <= p_xed .and. xed >= p_xst .and. &
          yst <= p_yed .and. yed >= p_yst .and. &
          mem_st <= p_mem_ed .and. mem_ed >= p_mem_st) then
        cnt = cnt + 1
        this%peers(cnt)%peer_rank = p_rank
        this%peers(cnt)%peer_color = p_color
        this%peers(cnt)%overlap_xst = max(xst, p_xst)
        this%peers(cnt)%overlap_xed = min(xed, p_xed)
        this%peers(cnt)%overlap_yst = max(yst, p_yst)
        this%peers(cnt)%overlap_yed = min(yed, p_yed)
        this%peers(cnt)%overlap_memst = max(mem_st, p_mem_st)
        this%peers(cnt)%overlap_memed = min(mem_ed, p_mem_ed)
      end if
    end if
  end do

  deallocate(all_data)
  this%initialized = .true.

end subroutine gt_grid_init

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_grid_t%cleanup - 清理资源
!BOP -------------------------------------------------------------------
subroutine gt_grid_cleanup(this)
  implicit none
  class(gt_grid_t), intent(inout) :: this

  if (allocated(this%peers)) deallocate(this%peers)
  this%num_peers = 0
  this%initialized = .false.

end subroutine gt_grid_cleanup

!==============================================================================
! gt_transfer_naive_t 方法实现
!==============================================================================

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_naive_t%init - 初始化直接点对点传输执行器
!    根据 grid 的 overlap 信息和传输方向计算 comm_descs
!BOP -------------------------------------------------------------------
subroutine gt_transfer_naive_init(this, grid, sender_color, recv_color)
  implicit none
  class(gt_transfer_naive_t), intent(inout) :: this
  type(gt_grid_t), target, intent(in) :: grid
  integer, intent(in) :: sender_color     ! 发送方 color
  integer, intent(in) :: recv_color       ! 接收方 color

  integer :: i, overlap_nx, overlap_ny, overlap_nmem

  ! 如果已初始化，先清理
  if (this%initialized) call this%cleanup()

  ! 保存配置
  this%sender_color = sender_color
  this%recv_color = recv_color
  this%grid => grid

  ! 分配并填充 comm_descs
  allocate(this%comm_descs(grid%num_peers))

  do i = 1, grid%num_peers
    ! 计算 overlap 区域大小
    overlap_nx = grid%peers(i)%overlap_xed - grid%peers(i)%overlap_xst + 1
    overlap_ny = grid%peers(i)%overlap_yed - grid%peers(i)%overlap_yst + 1
    overlap_nmem = grid%peers(i)%overlap_memed - grid%peers(i)%overlap_memst + 1

    ! payload_count = overlap 区域元素总数 (lon * lat * lev * mem)
    this%comm_descs(i)%payload_count = overlap_nx * overlap_ny * grid%nlev * overlap_nmem

    ! src_rank 和 dst_rank 取决于本进程的角色
    if (grid%my_color == sender_color) then
      this%comm_descs(i)%src_rank = grid%my_rank
      this%comm_descs(i)%dst_rank = grid%peers(i)%peer_rank
    else
      this%comm_descs(i)%src_rank = grid%peers(i)%peer_rank
      this%comm_descs(i)%dst_rank = grid%my_rank
    end if
    this%comm_descs(i)%forwarder_rank = -1  ! naive 模式不使用 forwarder
  end do

  this%initialized = .true.

end subroutine gt_transfer_naive_init

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_naive_t%execute - 执行直接点对点数据传输
!BOP -------------------------------------------------------------------
subroutine gt_transfer_naive_execute(this, mpi_comm, data_array, tag)
  implicit none
  class(gt_transfer_naive_t), intent(inout) :: this
  integer, intent(in) :: mpi_comm
  yb_type, intent(inout) :: data_array(:,:,:,:)
  integer, intent(in) :: tag

  integer, allocatable :: send_reqs(:), recv_reqs(:)
  yb_type, allocatable :: send_bufs(:), recv_bufs(:)
  integer, allocatable :: send_offsets(:), recv_offsets(:)
  integer :: i, ierr, send_count, recv_count
  integer :: total_send_size, total_recv_size
  integer :: payload_count

  ! 统计发送和接收数量
  send_count = 0
  recv_count = 0
  total_send_size = 0
  total_recv_size = 0

  do i = 1, this%grid%num_peers
    if (this%grid%my_color == this%sender_color .and. &
        this%grid%peers(i)%peer_color == this%recv_color) then
      send_count = send_count + 1
      total_send_size = total_send_size + this%comm_descs(i)%payload_count
    else if (this%grid%my_color == this%recv_color .and. &
             this%grid%peers(i)%peer_color == this%sender_color) then
      recv_count = recv_count + 1
      total_recv_size = total_recv_size + this%comm_descs(i)%payload_count
    end if
  end do

  ! 分配发送缓冲区并打包
  if (send_count > 0) then
    allocate(send_bufs(total_send_size))
    allocate(send_offsets(this%grid%num_peers))
    allocate(send_reqs(send_count))

    total_send_size = 0
    do i = 1, this%grid%num_peers
      send_offsets(i) = total_send_size
      if (this%grid%my_color == this%sender_color .and. &
          this%grid%peers(i)%peer_color == this%recv_color) then
        payload_count = this%comm_descs(i)%payload_count
        call pack_overlap_segment_r8(data_array, &
                                     this%grid%xst, this%grid%yst, this%grid%mem_st, &
                                     this%grid%peers(i)%overlap_xst, this%grid%peers(i)%overlap_xed, &
                                     this%grid%peers(i)%overlap_yst, this%grid%peers(i)%overlap_yed, &
                                     this%grid%peers(i)%overlap_memst, this%grid%peers(i)%overlap_memed, &
                                     send_bufs(send_offsets(i)+1 : send_offsets(i)+payload_count))
        total_send_size = total_send_size + payload_count
      end if
    end do
  end if

  ! 分配接收缓冲区
  if (recv_count > 0) then
    allocate(recv_bufs(total_recv_size))
    allocate(recv_offsets(this%grid%num_peers))
    allocate(recv_reqs(recv_count))

    total_recv_size = 0
    do i = 1, this%grid%num_peers
      recv_offsets(i) = total_recv_size
      if (this%grid%my_color == this%recv_color .and. &
          this%grid%peers(i)%peer_color == this%sender_color) then
        total_recv_size = total_recv_size + this%comm_descs(i)%payload_count
      end if
    end do
  end if

  ! 发送数据
  send_count = 0
  do i = 1, this%grid%num_peers
    if (this%grid%my_color == this%sender_color .and. &
        this%grid%peers(i)%peer_color == this%recv_color) then
      send_count = send_count + 1
      payload_count = this%comm_descs(i)%payload_count
      call MPI_Isend(send_bufs(send_offsets(i) + 1), payload_count, GT_MPI_REAL, &
                     this%comm_descs(i)%dst_rank, tag, mpi_comm, send_reqs(send_count), ierr)
    end if
  end do

  ! 接收数据
  recv_count = 0
  do i = 1, this%grid%num_peers
    if (this%grid%my_color == this%recv_color .and. &
        this%grid%peers(i)%peer_color == this%sender_color) then
      recv_count = recv_count + 1
      payload_count = this%comm_descs(i)%payload_count
      call MPI_Irecv(recv_bufs(recv_offsets(i) + 1), payload_count, GT_MPI_REAL, &
                     this%comm_descs(i)%src_rank, tag, mpi_comm, recv_reqs(recv_count), ierr)
    end if
  end do

  ! 等待接收完成并解包
  if (recv_count > 0) then
    call MPI_Waitall(recv_count, recv_reqs, MPI_STATUSES_IGNORE, ierr)
    do i = 1, this%grid%num_peers
      if (this%grid%my_color == this%recv_color .and. &
          this%grid%peers(i)%peer_color == this%sender_color) then
        payload_count = this%comm_descs(i)%payload_count
        call unpack_overlap_segment_r8( &
          recv_bufs(recv_offsets(i)+1 : recv_offsets(i)+payload_count), &
          data_array, this%grid%xst, this%grid%yst, this%grid%mem_st, &
          this%grid%peers(i)%overlap_xst, this%grid%peers(i)%overlap_xed, &
          this%grid%peers(i)%overlap_yst, this%grid%peers(i)%overlap_yed, &
          this%grid%peers(i)%overlap_memst, this%grid%peers(i)%overlap_memed)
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

end subroutine gt_transfer_naive_execute

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_naive_t%cleanup - 清理资源
!BOP -------------------------------------------------------------------
subroutine gt_transfer_naive_cleanup(this)
  implicit none
  class(gt_transfer_naive_t), intent(inout) :: this

  if (allocated(this%comm_descs)) deallocate(this%comm_descs)
  this%grid => null()
  this%initialized = .false.

end subroutine gt_transfer_naive_cleanup

!==============================================================================
! gt_transfer_2stage_t 方法实现
!==============================================================================

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_2stage_t%init - 初始化两阶段传输执行器
!    执行 Phase 1-3: 计算 comm_descs, forwarder 映射, 描述信息交换, 聚合计划
!BOP -------------------------------------------------------------------
subroutine gt_transfer_2stage_init(this, grid, sender_color, recv_color, mpi_comm)
  implicit none
  class(gt_transfer_2stage_t), intent(inout) :: this
  type(gt_grid_t), target, intent(in) :: grid
  integer, intent(in) :: sender_color     ! 发送方 color
  integer, intent(in) :: recv_color       ! 接收方 color
  integer, intent(in) :: mpi_comm         ! MPI 通信域

  integer :: i, j, overlap_nx, overlap_ny, overlap_nmem
  integer :: world_rank, world_size, ierr
  logical :: is_sender, is_receiver
  integer :: num_peers
  
  ! Phase 1 临时变量
  integer :: tag_desc_s1, tag_desc_s2
  integer, allocatable :: n_desc_per_fwd(:)
  integer, allocatable :: stage1_send_descs(:,:)
  integer, allocatable :: stage1_desc_send_reqs(:)
  integer, allocatable :: stage2_desc_send_reqs(:)
  integer, allocatable :: n_desc_per_recv(:)
  integer :: min_idx, fwd_rank, dst_rank
  integer :: temp_desc(GT_2STAGE_DESC_SIZE)
  logical :: found

  ! 如果已初始化，先清理
  if (this%initialized) call this%cleanup()

  ! 保存配置
  this%sender_color = sender_color
  this%recv_color = recv_color
  this%grid => grid

  call MPI_Comm_rank(mpi_comm, world_rank, ierr)
  call MPI_Comm_size(mpi_comm, world_size, ierr)
  is_sender = (grid%my_color == sender_color)
  is_receiver = (grid%my_color == recv_color)
  num_peers = grid%num_peers

  ! 使用固定的 tag (init 阶段的描述信息交换)
  tag_desc_s1 = 99001
  tag_desc_s2 = 99002

  ! 分配并填充 comm_descs
  allocate(this%comm_descs(num_peers))

  do i = 1, num_peers
    overlap_nx = grid%peers(i)%overlap_xed - grid%peers(i)%overlap_xst + 1
    overlap_ny = grid%peers(i)%overlap_yed - grid%peers(i)%overlap_yst + 1
    overlap_nmem = grid%peers(i)%overlap_memed - grid%peers(i)%overlap_memst + 1
    this%comm_descs(i)%payload_count = overlap_nx * overlap_ny * grid%nlev * overlap_nmem

    if (is_sender) then
      this%comm_descs(i)%src_rank = grid%my_rank
      this%comm_descs(i)%dst_rank = grid%peers(i)%peer_rank
    else
      this%comm_descs(i)%src_rank = grid%peers(i)%peer_rank
      this%comm_descs(i)%dst_rank = grid%my_rank
    end if
    this%comm_descs(i)%forwarder_rank = -1
  end do

  ! 计算 forwarder 映射
  call gt_calc_forwarder_mapping(mpi_comm, grid%my_color, sender_color, recv_color, &
                                 num_peers, this%comm_descs)

  ! ============================================================
  ! Phase 1: 描述信息分发 (Sender -> Forwarder)
  ! ============================================================

  allocate(n_desc_per_fwd(0:world_size-1))
  n_desc_per_fwd = 0
  if (is_sender) then
    do i = 1, num_peers
      fwd_rank = this%comm_descs(i)%forwarder_rank
      n_desc_per_fwd(fwd_rank) = n_desc_per_fwd(fwd_rank) + 1
    end do
  end if

  call MPI_Allreduce(MPI_IN_PLACE, n_desc_per_fwd, world_size, &
                     MPI_INTEGER, MPI_SUM, mpi_comm, ierr)
  this%my_n_fwd_recv = n_desc_per_fwd(world_rank)

  if (is_sender .and. num_peers > 0) then
    allocate(stage1_send_descs(GT_2STAGE_DESC_SIZE, num_peers))
    allocate(stage1_desc_send_reqs(num_peers))
    do i = 1, num_peers
      stage1_send_descs(1, i) = this%comm_descs(i)%payload_count
      stage1_send_descs(2, i) = world_rank
      stage1_send_descs(3, i) = this%comm_descs(i)%forwarder_rank
      stage1_send_descs(4, i) = this%comm_descs(i)%dst_rank
      call MPI_Isend(stage1_send_descs(1, i), GT_2STAGE_DESC_SIZE, MPI_INTEGER, &
                     this%comm_descs(i)%forwarder_rank, tag_desc_s1, mpi_comm, &
                     stage1_desc_send_reqs(i), ierr)
    end do
  end if

  ! Forwarder: 接收描述信息
  if (this%my_n_fwd_recv > 0) then
    allocate(this%fwd_recv_descs(GT_2STAGE_DESC_SIZE, this%my_n_fwd_recv))
    do i = 1, this%my_n_fwd_recv
      call MPI_Recv(this%fwd_recv_descs(1, i), GT_2STAGE_DESC_SIZE, MPI_INTEGER, &
                    MPI_ANY_SOURCE, tag_desc_s1, mpi_comm, MPI_STATUS_IGNORE, ierr)
    end do

    ! 按 dst 排序
    do i = 1, this%my_n_fwd_recv - 1
      min_idx = i
      do j = i + 1, this%my_n_fwd_recv
        if (this%fwd_recv_descs(4, j) < this%fwd_recv_descs(4, min_idx) .or. &
            (this%fwd_recv_descs(4, j) == this%fwd_recv_descs(4, min_idx) .and. &
             this%fwd_recv_descs(2, j) < this%fwd_recv_descs(2, min_idx))) then
          min_idx = j
        end if
      end do
      if (min_idx /= i) then
        temp_desc = this%fwd_recv_descs(:, i)
        this%fwd_recv_descs(:, i) = this%fwd_recv_descs(:, min_idx)
        this%fwd_recv_descs(:, min_idx) = temp_desc
      end if
    end do

    ! 计算 fwd_buf 偏移
    allocate(this%fwd_buf_offsets(this%my_n_fwd_recv))
    this%fwd_buf_total_size = 0
    do i = 1, this%my_n_fwd_recv
      this%fwd_buf_offsets(i) = this%fwd_buf_total_size
      this%fwd_buf_total_size = this%fwd_buf_total_size + this%fwd_recv_descs(1, i)
    end do
  end if

  if (is_sender .and. num_peers > 0) then
    call MPI_Waitall(num_peers, stage1_desc_send_reqs, MPI_STATUSES_IGNORE, ierr)
    deallocate(stage1_desc_send_reqs)
    deallocate(stage1_send_descs)
  end if
  deallocate(n_desc_per_fwd)

  ! ============================================================
  ! Phase 2: Forwarder 聚合预处理
  ! ============================================================
  if (this%my_n_fwd_recv > 0) then
    ! 统计 unique dst 数量
    this%n_unique_dst = 0
    allocate(this%seg_to_agg(this%my_n_fwd_recv))
    do i = 1, this%my_n_fwd_recv
      if (i == 1) then
        this%n_unique_dst = 1
        this%seg_to_agg(i) = 1
      else
        if (this%fwd_recv_descs(4, i) /= this%fwd_recv_descs(4, i-1)) then
          this%n_unique_dst = this%n_unique_dst + 1
        end if
        this%seg_to_agg(i) = this%n_unique_dst
      end if
    end do

    ! 构建聚合计划
    allocate(this%agg_dst(this%n_unique_dst))
    allocate(this%agg_count(this%n_unique_dst))
    allocate(this%agg_offset(this%n_unique_dst))
    this%agg_count = 0
    do i = 1, this%my_n_fwd_recv
      j = this%seg_to_agg(i)
      if (this%agg_count(j) == 0) then
        this%agg_dst(j) = this%fwd_recv_descs(4, i)
      end if
      this%agg_count(j) = this%agg_count(j) + this%fwd_recv_descs(1, i)
    end do
    this%agg_offset(1) = 0
    do i = 2, this%n_unique_dst
      this%agg_offset(i) = this%agg_offset(i-1) + this%agg_count(i-1)
    end do
  end if

  ! ============================================================
  ! Phase 3: 描述信息转发 (Forwarder -> Receiver)
  ! ============================================================

  allocate(n_desc_per_recv(0:world_size-1))
  n_desc_per_recv = 0
  if (this%my_n_fwd_recv > 0) then
    do i = 1, this%my_n_fwd_recv
      dst_rank = this%fwd_recv_descs(4, i)
      n_desc_per_recv(dst_rank) = n_desc_per_recv(dst_rank) + 1
    end do
  end if

  call MPI_Allreduce(MPI_IN_PLACE, n_desc_per_recv, world_size, &
                     MPI_INTEGER, MPI_SUM, mpi_comm, ierr)
  this%n_stage2_recv = n_desc_per_recv(world_rank)
  deallocate(n_desc_per_recv)

  ! Forwarder: 发送描述信息
  if (this%my_n_fwd_recv > 0) then
    allocate(stage2_desc_send_reqs(this%my_n_fwd_recv))
    do i = 1, this%my_n_fwd_recv
      dst_rank = this%fwd_recv_descs(4, i)
      call MPI_Isend(this%fwd_recv_descs(1, i), GT_2STAGE_DESC_SIZE, MPI_INTEGER, &
                     dst_rank, tag_desc_s2, mpi_comm, &
                     stage2_desc_send_reqs(i), ierr)
    end do
  end if

  ! Receiver: 接收描述信息
  if (is_receiver .and. this%n_stage2_recv > 0) then
    allocate(this%stage2_recv_descs(GT_2STAGE_DESC_SIZE, this%n_stage2_recv))
    do i = 1, this%n_stage2_recv
      call MPI_Recv(this%stage2_recv_descs(1, i), GT_2STAGE_DESC_SIZE, MPI_INTEGER, &
                    MPI_ANY_SOURCE, tag_desc_s2, mpi_comm, MPI_STATUS_IGNORE, ierr)
    end do
  end if

  if (this%my_n_fwd_recv > 0) then
    call MPI_Waitall(this%my_n_fwd_recv, stage2_desc_send_reqs, MPI_STATUSES_IGNORE, ierr)
    deallocate(stage2_desc_send_reqs)
  end if

  ! Receiver: 处理描述信息
  if (is_receiver .and. this%n_stage2_recv > 0) then
    ! 按 forwarder 排序
    do i = 1, this%n_stage2_recv - 1
      min_idx = i
      do j = i + 1, this%n_stage2_recv
        if (this%stage2_recv_descs(3, j) < this%stage2_recv_descs(3, min_idx) .or. &
            (this%stage2_recv_descs(3, j) == this%stage2_recv_descs(3, min_idx) .and. &
             this%stage2_recv_descs(2, j) < this%stage2_recv_descs(2, min_idx))) then
          min_idx = j
        end if
      end do
      if (min_idx /= i) then
        temp_desc = this%stage2_recv_descs(:, i)
        this%stage2_recv_descs(:, i) = this%stage2_recv_descs(:, min_idx)
        this%stage2_recv_descs(:, min_idx) = temp_desc
      end if
    end do

    ! 计算接收缓冲区偏移
    allocate(this%recv_offsets(this%n_stage2_recv))
    this%recv_total_size = 0
    do i = 1, this%n_stage2_recv
      this%recv_offsets(i) = this%recv_total_size
      this%recv_total_size = this%recv_total_size + this%stage2_recv_descs(1, i)
    end do

    ! 统计 unique forwarder 数量
    this%n_fwd_for_recv = 0
    allocate(this%recv_fwd_ranks(this%n_stage2_recv))
    allocate(this%recv_fwd_counts(this%n_stage2_recv))
    this%recv_fwd_counts = 0
    do i = 1, this%n_stage2_recv
      fwd_rank = this%stage2_recv_descs(3, i)
      found = .false.
      do j = 1, this%n_fwd_for_recv
        if (this%recv_fwd_ranks(j) == fwd_rank) then
          found = .true.
          this%recv_fwd_counts(j) = this%recv_fwd_counts(j) + this%stage2_recv_descs(1, i)
          exit
        end if
      end do
      if (.not. found) then
        this%n_fwd_for_recv = this%n_fwd_for_recv + 1
        this%recv_fwd_ranks(this%n_fwd_for_recv) = fwd_rank
        this%recv_fwd_counts(this%n_fwd_for_recv) = this%stage2_recv_descs(1, i)
      end if
    end do

    ! 计算每个 forwarder 的偏移
    if (this%n_fwd_for_recv > 0) then
      allocate(this%recv_fwd_offsets(this%n_fwd_for_recv))
      this%recv_fwd_offsets(1) = 0
      do i = 2, this%n_fwd_for_recv
        this%recv_fwd_offsets(i) = this%recv_fwd_offsets(i-1) + this%recv_fwd_counts(i-1)
      end do
    end if
  end if

  ! ============================================================
  ! Sender: 预计算发送偏移
  ! ============================================================
  if (is_sender .and. num_peers > 0) then
    allocate(this%send_offsets(num_peers))
    this%total_send_size = 0
    do i = 1, num_peers
      this%send_offsets(i) = this%total_send_size
      this%total_send_size = this%total_send_size + this%comm_descs(i)%payload_count
    end do
  end if

  this%initialized = .true.

end subroutine gt_transfer_2stage_init

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_2stage_t%execute - 执行两阶段数据传输
!    使用 init 中预计算的通信计划，只执行 Phase 4-6 (数据传输)
!BOP -------------------------------------------------------------------
subroutine gt_transfer_2stage_execute(this, mpi_comm, data_array, tag)
  implicit none
  class(gt_transfer_2stage_t), intent(inout) :: this
  integer, intent(in) :: mpi_comm         ! MPI 通信域
  yb_type, intent(inout) :: data_array(:,:,:,:)  ! 数据数组 (lon, lat, lev, mem)
  integer, intent(in) :: tag              ! MPI 消息 tag 基础值

  ! MPI 变量
  integer :: ierr
  logical :: is_sender, is_receiver
  integer :: tag_payload_s1, tag_payload_s2

  ! 临时缓冲区 (每次 execute 分配/释放)
  yb_type, allocatable :: send_buf(:)            ! Sender 发送缓冲区
  yb_type, allocatable :: fwd_buf(:)             ! Forwarder 接收缓冲区
  yb_type, allocatable :: agg_buf(:)             ! Forwarder 聚合发送缓冲区
  yb_type, allocatable :: recv_agg_buf(:)        ! Receiver 聚合接收缓冲区
  integer, allocatable :: bucket_pos(:)          ! Forwarder 聚合时的写入位置

  ! MPI 请求数组 (临时)
  integer, allocatable :: stage1_payload_send_reqs(:)
  integer, allocatable :: fwd_recv_reqs(:)
  integer, allocatable :: fwd_send_reqs(:)
  integer, allocatable :: recv_agg_reqs(:)

  ! 循环和临时变量
  integer :: i, j, peer_idx, src_rank, payload_count
  integer :: num_peers

  if (.not. this%initialized) return

  num_peers = this%grid%num_peers
  if (num_peers <= 0 .and. this%grid%my_color /= this%recv_color) return

  is_sender = (this%grid%my_color == this%sender_color)
  is_receiver = (this%grid%my_color == this%recv_color)

  ! 使用 tag 参数作为 base
  tag_payload_s1 = tag + 0
  tag_payload_s2 = tag + 1

  ! ============================================================
  ! Phase 4: Stage 1 数据传输 (Sender -> Forwarder)
  ! ============================================================
  if (is_sender .and. num_peers > 0) then
    allocate(send_buf(this%total_send_size))
    allocate(stage1_payload_send_reqs(num_peers))

    ! 打包每个 peer 的 overlap 数据
    do i = 1, num_peers
      payload_count = this%comm_descs(i)%payload_count
      call pack_overlap_segment_r8(data_array, &
                                   this%grid%xst, this%grid%yst, this%grid%mem_st, &
                                   this%grid%peers(i)%overlap_xst, this%grid%peers(i)%overlap_xed, &
                                   this%grid%peers(i)%overlap_yst, this%grid%peers(i)%overlap_yed, &
                                   this%grid%peers(i)%overlap_memst, this%grid%peers(i)%overlap_memed, &
                                   send_buf(this%send_offsets(i)+1 : this%send_offsets(i)+payload_count))
    end do

    ! 发送各 peer 的数据段
    do i = 1, num_peers
      payload_count = this%comm_descs(i)%payload_count
      call MPI_Isend(send_buf(this%send_offsets(i) + 1), payload_count, GT_MPI_REAL, &
                     this%comm_descs(i)%forwarder_rank, tag_payload_s1, mpi_comm, &
                     stage1_payload_send_reqs(i), ierr)
    end do
  end if

  ! Forwarder: 接收数据
  if (this%my_n_fwd_recv > 0) then
    allocate(fwd_buf(this%fwd_buf_total_size))
    allocate(fwd_recv_reqs(this%my_n_fwd_recv))

    do i = 1, this%my_n_fwd_recv
      call MPI_Irecv(fwd_buf(this%fwd_buf_offsets(i) + 1), this%fwd_recv_descs(1, i), &
                     GT_MPI_REAL, this%fwd_recv_descs(2, i), tag_payload_s1, &
                     mpi_comm, fwd_recv_reqs(i), ierr)
    end do
    call MPI_Waitall(this%my_n_fwd_recv, fwd_recv_reqs, MPI_STATUSES_IGNORE, ierr)
    deallocate(fwd_recv_reqs)
  end if

  if (is_sender .and. num_peers > 0) then
    call MPI_Waitall(num_peers, stage1_payload_send_reqs, MPI_STATUSES_IGNORE, ierr)
    deallocate(stage1_payload_send_reqs)
    deallocate(send_buf)
  end if

  ! ============================================================
  ! Phase 5: 聚合打包 & Stage 2 发送 (Forwarder -> Receiver)
  ! ============================================================

  ! Receiver 先 post 非阻塞接收
  if (is_receiver .and. this%n_fwd_for_recv > 0) then
    allocate(recv_agg_buf(this%recv_total_size))
    allocate(recv_agg_reqs(this%n_fwd_for_recv))
    do i = 1, this%n_fwd_for_recv
      call MPI_Irecv(recv_agg_buf(this%recv_fwd_offsets(i) + 1), this%recv_fwd_counts(i), &
                     GT_MPI_REAL, this%recv_fwd_ranks(i), tag_payload_s2, &
                     mpi_comm, recv_agg_reqs(i), ierr)
    end do
  end if

  ! Forwarder 聚合打包并发送
  if (this%my_n_fwd_recv > 0) then
    allocate(agg_buf(this%fwd_buf_total_size))
    allocate(bucket_pos(this%n_unique_dst))
    allocate(fwd_send_reqs(this%n_unique_dst))

    ! 按 dst 重新打包数据
    bucket_pos = 0
    do i = 1, this%my_n_fwd_recv
      j = this%seg_to_agg(i)
      agg_buf(this%agg_offset(j) + bucket_pos(j) + 1 : &
              this%agg_offset(j) + bucket_pos(j) + this%fwd_recv_descs(1, i)) = &
        fwd_buf(this%fwd_buf_offsets(i) + 1 : &
                this%fwd_buf_offsets(i) + this%fwd_recv_descs(1, i))
      bucket_pos(j) = bucket_pos(j) + this%fwd_recv_descs(1, i)
    end do

    ! 发送聚合后的数据
    do i = 1, this%n_unique_dst
      call MPI_Isend(agg_buf(this%agg_offset(i) + 1), this%agg_count(i), GT_MPI_REAL, &
                     this%agg_dst(i), tag_payload_s2, mpi_comm, &
                     fwd_send_reqs(i), ierr)
    end do
    call MPI_Waitall(this%n_unique_dst, fwd_send_reqs, MPI_STATUSES_IGNORE, ierr)

    deallocate(fwd_send_reqs)
    deallocate(bucket_pos)
    deallocate(agg_buf)
    deallocate(fwd_buf)
  end if

  ! Receiver 等待接收完成
  if (is_receiver .and. this%n_fwd_for_recv > 0) then
    call MPI_Waitall(this%n_fwd_for_recv, recv_agg_reqs, MPI_STATUSES_IGNORE, ierr)
    deallocate(recv_agg_reqs)
  end if

  ! ============================================================
  ! Phase 6: 解包到 data_array
  ! ============================================================
  if (is_receiver .and. this%n_stage2_recv > 0) then
    do i = 1, this%n_stage2_recv
      src_rank = this%stage2_recv_descs(2, i)

      ! 找到对应的 peer 信息
      peer_idx = -1
      do j = 1, num_peers
        if (this%comm_descs(j)%src_rank == src_rank) then
          peer_idx = j
          exit
        end if
      end do

      if (peer_idx > 0) then
        payload_count = this%stage2_recv_descs(1, i)
        call unpack_overlap_segment_r8( &
          recv_agg_buf(this%recv_offsets(i)+1 : this%recv_offsets(i)+payload_count), &
          data_array, this%grid%xst, this%grid%yst, this%grid%mem_st, &
          this%grid%peers(peer_idx)%overlap_xst, this%grid%peers(peer_idx)%overlap_xed, &
          this%grid%peers(peer_idx)%overlap_yst, this%grid%peers(peer_idx)%overlap_yed, &
          this%grid%peers(peer_idx)%overlap_memst, this%grid%peers(peer_idx)%overlap_memed)
      end if
    end do

    if (allocated(recv_agg_buf)) deallocate(recv_agg_buf)
  end if

end subroutine gt_transfer_2stage_execute

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_2stage_t%cleanup - 清理资源
!BOP -------------------------------------------------------------------
subroutine gt_transfer_2stage_cleanup(this)
  implicit none
  class(gt_transfer_2stage_t), intent(inout) :: this

  ! 基本字段
  if (allocated(this%comm_descs)) deallocate(this%comm_descs)
  this%grid => null()
  
  ! Forwarder 信息
  this%my_n_fwd_recv = 0
  if (allocated(this%fwd_recv_descs)) deallocate(this%fwd_recv_descs)
  if (allocated(this%fwd_buf_offsets)) deallocate(this%fwd_buf_offsets)
  this%fwd_buf_total_size = 0
  this%n_unique_dst = 0
  if (allocated(this%seg_to_agg)) deallocate(this%seg_to_agg)
  if (allocated(this%agg_dst)) deallocate(this%agg_dst)
  if (allocated(this%agg_count)) deallocate(this%agg_count)
  if (allocated(this%agg_offset)) deallocate(this%agg_offset)
  
  ! Receiver 信息
  this%n_stage2_recv = 0
  if (allocated(this%stage2_recv_descs)) deallocate(this%stage2_recv_descs)
  if (allocated(this%recv_offsets)) deallocate(this%recv_offsets)
  this%recv_total_size = 0
  this%n_fwd_for_recv = 0
  if (allocated(this%recv_fwd_ranks)) deallocate(this%recv_fwd_ranks)
  if (allocated(this%recv_fwd_counts)) deallocate(this%recv_fwd_counts)
  if (allocated(this%recv_fwd_offsets)) deallocate(this%recv_fwd_offsets)
  
  ! Sender 信息
  if (allocated(this%send_offsets)) deallocate(this%send_offsets)
  this%total_send_size = 0
  
  this%initialized = .false.

end subroutine gt_transfer_2stage_cleanup

!==============================================================================
! gt_transfer_t 方法实现 (统一接口)
!==============================================================================

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_t%init - 初始化传输器
!    根据 mode 参数初始化 naive 或 2stage 子类型
!BOP -------------------------------------------------------------------
subroutine gt_transfer_init(this, grid, mode, sender_color, recv_color, mpi_comm)
  implicit none
  class(gt_transfer_t), intent(inout) :: this
  type(gt_grid_t), target, intent(in) :: grid
  integer, intent(in) :: mode             ! GT_MODE_NAIVE 或 GT_MODE_2STAGE
  integer, intent(in) :: sender_color     ! 发送方 color
  integer, intent(in) :: recv_color       ! 接收方 color
  integer, intent(in), optional :: mpi_comm  ! MPI 通信域 (2stage 必须提供)

  ! 如果已初始化，先清理
  if (this%initialized) call this%cleanup()

  this%mode = mode

  if (mode == GT_MODE_NAIVE) then
    call this%naive%init(grid, sender_color, recv_color)
    this%initialized = .true.
  else if (mode == GT_MODE_2STAGE) then
    if (.not. present(mpi_comm)) then
      ! 错误：2stage 模式必须提供 mpi_comm
      this%initialized = .false.
      return
    end if
    call this%twostage%init(grid, sender_color, recv_color, mpi_comm)
    this%initialized = .true.
  else
    ! 未知模式
    this%initialized = .false.
  end if

end subroutine gt_transfer_init

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_t%execute - 执行数据传输
!    根据 mode 调用对应子类型的 execute
!BOP -------------------------------------------------------------------
subroutine gt_transfer_execute(this, mpi_comm, data_array, tag)
  implicit none
  class(gt_transfer_t), intent(inout) :: this
  integer, intent(in) :: mpi_comm
  yb_type, intent(inout) :: data_array(:,:,:,:)
  integer, intent(in) :: tag

  if (.not. this%initialized) return

  if (this%mode == GT_MODE_NAIVE) then
    call this%naive%execute(mpi_comm, data_array, tag)
  else if (this%mode == GT_MODE_2STAGE) then
    call this%twostage%execute(mpi_comm, data_array, tag)
  end if

end subroutine gt_transfer_execute

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!    gt_transfer_t%cleanup - 清理资源
!    根据 mode 调用对应子类型的 cleanup
!BOP -------------------------------------------------------------------
subroutine gt_transfer_cleanup(this)
  implicit none
  class(gt_transfer_t), intent(inout) :: this

  if (.not. this%initialized) return

  if (this%mode == GT_MODE_NAIVE) then
    call this%naive%cleanup()
  else if (this%mode == GT_MODE_2STAGE) then
    call this%twostage%cleanup()
  end if

  this%mode = 0
  this%initialized = .false.

end subroutine gt_transfer_cleanup

end module grid_transfer
