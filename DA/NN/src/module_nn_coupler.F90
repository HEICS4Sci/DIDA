#include "../../../prec_config.inc"

module nn_coupler
  use iso_c_binding

  use m_MCTWorld, only: MCTWorld_init => init
  use m_MCTWorld, only: MCTWorld_clean => clean
  use m_GlobalSegMap, only: GlobalSegMap
  use m_GlobalSegMap, only: GlobalSegMap_init => init
  use m_GlobalSegMap, only: GlobalSegMap_lsize => lsize
  use m_GlobalSegMap, only: GlobalSegMap_clean => clean
  use m_GlobalSegMap, only: GlobalSegMap_Ordpnts => OrderedPoints
  use m_Rearranger, only: Rearranger
  use m_Rearranger, only: Rearranger_init => init
  use m_Rearranger, only: Rearranger_clean => clean
  use m_Rearranger, only: Rearranger_rearrange => rearrange
  use m_AttrVect, only: AttrVect
  use m_AttrVect, only: AttrVect_init => init
  use m_AttrVect, only: AttrVect_clean => clean
  use m_AttrVect, only: AttrVect_indxR => indexRA
  use m_AttrVect, only: AttrVect_importRAttr => importRAttr
  use m_AttrVect, only: AttrVect_exportRAttr => exportRAttr
  use m_Router, only: Router
  use m_Router, only: Router_init => init
  use m_Router, only: Router_clean => clean
  use m_Transfer, only: MCT_Send => send
  use m_Transfer, only: MCT_Recv => recv

  use da_parallel
  use da_coupler
  use grid_transfer
  use coupler_config
  use pro_info
  !use redis_mod
  use string
  use splitchar
  use var_info_mod
  use flogger
  use mpi
  use fengwu_fortran
  implicit none

  ! communicator info
  integer :: nn_global_rk, nn_comm_rk, nn_comm_sz
  ! local lon range
  integer :: lon_st, lon_ed, local_nlon
  ! local lat range
  integer :: lat_st, lat_ed, local_nlat
  ! local mem range
  integer :: mem_st, mem_ed, local_nmem
  ! var name & num
  character(len=20), dimension(10) :: var_name
  integer :: n_var
  ! 2d + 3d*lev
  integer :: dnn_max

  integer :: nn_ierr

  ! grid_transfer 相关模块级变量（gt_grid, gt_da2nn_*, gt_nn2da_* 来自 use da_coupler）
  ! DA_Color/NN_Color 来自 coupler_config

  type(GlobalSegMap)   :: NN_Map
  type(AttrVect) :: NN_AV
  type(Router) :: R_NN2DA
  integer :: nn_lsize

contains

  subroutine nn_init(MPI_NN_GROUP)
    integer, intent(in) :: MPI_NN_GROUP
    integer :: mem_sec, mem_res
    integer, allocatable, dimension(:) :: length_t
    integer*8, allocatable, dimension(:) :: start_t
    integer*8 :: nn_gsize

    ! Get rank & size
    call MPI_Comm_rank(MPI_COMM_WORLD, nn_global_rk, nn_ierr)
    call MPI_Comm_rank(MPI_NN_GROUP, nn_comm_rk, nn_ierr)
    call MPI_Comm_size(MPI_NN_GROUP, nn_comm_sz, nn_ierr)

    ! Calculate mem range
    mem_sec = svr_ensemble/nn_comm_sz
    mem_res = mod(svr_ensemble, nn_comm_sz)
    if (nn_comm_rk < mem_res) then
      mem_st = nn_comm_rk*(mem_sec + 1) + 1
      mem_ed = mem_st + mem_sec
    else
      mem_st = nn_comm_rk*mem_sec + mem_res + 1
      mem_ed = mem_st + mem_sec - 1
    end if

    ! Initialize global vars
    lon_st = 1
    lon_ed = num_lon
    lat_st = 1
    lat_ed = num_lat
    local_nlon = lon_ed - lon_st + 1
    local_nlat = lat_ed - lat_st + 1
    local_nmem = mem_ed - mem_st + 1
    call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
    call log_notice_root("n_var="//to_str(n_var))
    dnn_max = sum(dnn_var_lev(1:n_var))

    call log_notice("member_range=["//to_str(mem_st)//","//to_str(mem_ed)//"]")
    call log_notice("lon_range=["//to_str(lon_st)//","//to_str(lon_ed)//"], lat_range=["//to_str(lat_st)//","//to_str(lat_ed)//"]")

    ! MCT stuffs
    call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_NN_GROUP, NN_Id)
    ![lev,lon,lat,mem]
    allocate (start_t(1))
    allocate (length_t(1))
    start_t(1) = 1
    start_t(1) = start_t(1)*(mem_st - 1)*num_lat*num_lon*dnn_max + 1
    length_t(1) = local_nmem*num_lon*num_lat*dnn_max
    nn_gsize = dnn_max*num_lat*num_lon*svr_ensemble
    call GlobalSegMap_init(NN_Map, start_t, length_t, 0, MPI_NN_GROUP, NN_Id, gsize=nn_gsize)
    nn_lsize = GlobalSegMap_lsize(NN_Map, MPI_NN_GROUP)
    call AttrVect_init(NN_AV, rList="val", lsize=nn_lsize)
    call Router_init_py(DA_Id, NN_Map, MPI_NN_GROUP, R_NN2DA)

    ! ---- grid_transfer 初始化 (MPI_COMM_WORLD 集体操作，DA 和 NN 必须按相同顺序调用) ----
    call gt_grid%init(MPI_COMM_WORLD, NN_Color, DA_Color, &
                      lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, dnn_max)
    call gt_da2nn_naive%init(gt_grid, GT_MODE_NAIVE, DA_Color, NN_Color)
    call gt_da2nn_2stage%init(gt_grid, GT_MODE_2STAGE, DA_Color, NN_Color, MPI_COMM_WORLD)
    call gt_nn2da_naive%init(gt_grid, GT_MODE_NAIVE, NN_Color, DA_Color)
    call gt_nn2da_2stage%init(gt_grid, GT_MODE_2STAGE, NN_Color, DA_Color, MPI_COMM_WORLD)
    call log_notice("grid_transfer: NN grid initialized, num_peers="//to_str(gt_grid%num_peers))
    ! 6. IO 分发 grid (DA[0:15] 全场 → NN[0:15] 全场, 按 member 1-to-1)
    call gt_grid_io%init(MPI_COMM_WORLD, NN_Color, DA_Color, &
                         lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, dnn_max)
    ! 7. IO DA→NN naive (无 MPI)
    call gt_io_da2nn%init(gt_grid_io, GT_MODE_NAIVE, DA_Color, NN_Color)
    call log_notice("grid_transfer: NN IO grid initialized, num_peers="//to_str(gt_grid_io%num_peers))
    
    if (fengwu_enabled) then
      call log_notice_root("BEGIN: fengwu_init")
      nn_ierr = fengwu_init_opt(trim(fengwu_config_file), trim(fengwu_checkpoint_path), &
                                trim(fengwu_mean_file), trim(fengwu_std_file))
      if (nn_ierr /= fengwu_ok) then
        call log_error_root("fengwu_init failed with code "//to_str(nn_ierr))
      else
        call log_notice_root("fengwu_init OK")
      end if
    end if
    deallocate (start_t)
    deallocate (length_t)
  end subroutine nn_init

  subroutine nn_run(MPI_NN_GROUP)
    use datetime
    use coupler_config, only: da_start_time_array => da_start_time, end_time_array => end_time, &
                              da_in_seconds

    integer, intent(in) :: MPI_NN_GROUP
    integer :: da_time
    type(datetime_type) da_start_time
    type(datetime_type) end_time
    type(timedelta_type) delta_time
    integer :: ts, ix, iy, iz, im

    ayb_type, dimension(:), pointer :: recvdata
    ayb_type, pointer :: recvdata_4dview(:, :, :, :)
    yb_type, allocatable, dimension(:, :, :, :), target :: data_in
    yb_type, allocatable, dimension(:, :, :, :), target :: data_out
    real(4), allocatable, dimension(:, :, :), target :: data_in_slice_fp32
    real(4), allocatable, dimension(:, :, :), target :: data_out_slice_fp32

    ! grid_transfer 相关变量 - 数据缓冲区和验证变量（类型和传输器已提升到模块作用域）
    real(8), allocatable :: gt_io_recv_data(:,:,:,:) ! IO 分发 Step 1 接收缓冲区
    real(8), allocatable :: gt_recv_data(:,:,:,:)    ! (lon, lat, lev, mem) 格式 - naive 正向接收
    real(8), allocatable :: gt_recv_data_2stage(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - 2stage 正向接收
    real(8), allocatable :: gt_send_data_reverse(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - 反向发送
    integer :: gt_tag
    ! 验证变量
    integer :: gt_err_count, gt_total_err
    real(8) :: gt_diff, gt_max_diff, gt_tol
    integer :: gt_2stage_err_count, gt_2stage_total_err
    real(8) :: gt_2stage_diff, gt_2stage_max_diff
    character(len=256) :: gt_log_msg
    ! 数据有效性检查变量
    real(8) :: gt_mct_min, gt_mct_max, gt_naive_min, gt_naive_max
    integer :: gt_mct_nonzero, gt_naive_nonzero

    da_start_time = create_datetime(year=da_start_time_array(1), &
                                    month=da_start_time_array(2), &
                                    day=da_start_time_array(3), &
                                    hour=da_start_time_array(4), &
                                    minute=da_start_time_array(5))
    end_time = create_datetime(year=end_time_array(1), &
                               month=end_time_array(2), &
                               day=end_time_array(3), &
                               hour=end_time_array(4), &
                               minute=end_time_array(5))
    delta_time = end_time - da_start_time
    da_time = ceiling((delta_time%days*86400 + delta_time%hours*3600 + delta_time%minutes*60 + delta_time%seconds)/da_in_seconds)

    allocate (recvdata(nn_lsize))
    recvdata_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:local_nmem) => recvdata
    allocate (data_in(local_nlon, local_nlat, dnn_max, local_nmem))
    allocate (data_out(local_nlon, local_nlat, dnn_max, local_nmem))
    if (yb_size == 8) then
      allocate (data_in_slice_fp32(local_nlon, local_nlat, dnn_max))
      allocate (data_out_slice_fp32(local_nlon, local_nlat, dnn_max))
    end if

    ! ============================================================
    ! grid_transfer IO 分发: Step 1 接收 + Step 2 转发
    ! Step 1: 接收来自 DA[0:15] 的完整场 (gt_io_da2nn)
    ! Step 2: 通过现有 NN→DA 传输器分发给所有 DA (gt_nn2da_naive)
    ! ============================================================
    call GPTLstart("grid_transfer_io_dist")
    call log_notice("BEGIN: grid_transfer IO distribution (NN relay)")

    ! Step 1: 接收来自 DA[0:15] 的完整场
    allocate(gt_io_recv_data(local_nlon, local_nlat, dnn_max, local_nmem))
    gt_io_recv_data = 0.0d0
    call gt_io_da2nn%execute(MPI_COMM_WORLD, gt_io_recv_data, 9001)
    call log_notice("grid_transfer IO: Step 1 (DA→NN) received")

    ! Step 2: 通过现有 NN→DA 2stage 传输器分发给所有 DA
    call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_io_recv_data, 9002)
    call log_notice("grid_transfer IO: Step 2 (NN→DA) sent")

    deallocate(gt_io_recv_data)
    call GPTLstop("grid_transfer_io_dist")
    call log_notice("END: grid_transfer IO distribution (NN relay)")

    do ts = 1, da_time
      call log_notice("BEGIN: NN<-LETKF, Cycle "//to_str(ts))
      call GPTLstart("nn_barrier_before_mct_recv")
      call MPI_Barrier(MPI_NN_GROUP, nn_ierr)
      call GPTLstop("nn_barrier_before_mct_recv")

      call GPTLstart("nn_mct_recv")
      call MCT_Recv(NN_AV, R_NN2DA)
      call GPTLstop("nn_mct_recv")

      call GPTLstart("nn_mct_recv_unpack")
      call AttrVect_exportRAttr(NN_AV, "val", recvdata)
      data_in = reshape(recvdata_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:local_nmem), &
                        shape=[local_nlon, local_nlat, dnn_max, local_nmem], &
                        order=[3, 1, 2, 4])
      call log_notice("END: NN<-LETKF, Cycle "//to_str(ts))
      call GPTLstop("nn_mct_recv_unpack")

      ! ============================================================
      ! grid_transfer_naive 接收 (用于对比验证 MCT)
      ! ============================================================
      call GPTLstart("nn_grid_transfer_recv")
      ! 分配接收缓冲区 (lon, lat, lev, mem)
      if (.not. allocated(gt_recv_data)) then
        allocate(gt_recv_data(local_nlon, local_nlat, dnn_max, local_nmem))
      end if
      gt_recv_data = 0.0d0

      gt_tag = 5001 + ts
      call gt_da2nn_naive%execute(MPI_COMM_WORLD, gt_recv_data, gt_tag)
      call GPTLstop("nn_grid_transfer_recv")
      call log_notice("END: grid_transfer NN<-DA, Cycle "//to_str(ts))

      ! ============================================================
      ! 验证: 对比 MCT 接收的 data_in 和 grid_transfer 接收的 gt_recv_data
      ! ============================================================
      call GPTLstart("nn_grid_transfer_validate")
      gt_tol = 1.0d-17
      gt_err_count = 0
      gt_max_diff = 0.0d0
      ! 数据有效性检查：统计最小值、最大值和非零元素数
      gt_mct_min = huge(1.0d0)
      gt_mct_max = -huge(1.0d0)
      gt_naive_min = huge(1.0d0)
      gt_naive_max = -huge(1.0d0)
      gt_mct_nonzero = 0
      gt_naive_nonzero = 0

      do im = 1, local_nmem
        do iz = 1, dnn_max
          do iy = 1, local_nlat
            do ix = 1, local_nlon
              ! 数据有效性检查
              gt_mct_min = min(gt_mct_min, dble(data_in(ix, iy, iz, im)))
              gt_mct_max = max(gt_mct_max, dble(data_in(ix, iy, iz, im)))
              gt_naive_min = min(gt_naive_min, gt_recv_data(ix, iy, iz, im))
              gt_naive_max = max(gt_naive_max, gt_recv_data(ix, iy, iz, im))
              if (abs(dble(data_in(ix, iy, iz, im))) > 1.0d-30) gt_mct_nonzero = gt_mct_nonzero + 1
              if (abs(gt_recv_data(ix, iy, iz, im)) > 1.0d-30) gt_naive_nonzero = gt_naive_nonzero + 1
              ! 差异检查
              gt_diff = abs(dble(data_in(ix, iy, iz, im)) - gt_recv_data(ix, iy, iz, im))
              gt_max_diff = max(gt_max_diff, gt_diff)
              if (gt_diff > gt_tol) then
                gt_err_count = gt_err_count + 1
                if (gt_err_count <= 5) then
                  write(gt_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                    'MCT vs NAIVE MISMATCH at (', ix, ',', iy, ',', iz, ',', im, &
                    ') mct=', dble(data_in(ix,iy,iz,im)), ' naive=', gt_recv_data(ix,iy,iz,im)
                  call log_error(trim(gt_log_msg))
                end if
              end if
            end do
          end do
        end do
      end do

      ! 汇总所有 NN 进程的错误数
      call MPI_Allreduce(gt_err_count, gt_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_NN_GROUP, nn_ierr)

      if (nn_comm_rk == 0) then
        ! 打印数据有效性信息
        write(gt_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
          'DATA CHECK: MCT min=', gt_mct_min, ' max=', gt_mct_max, ' nonzero=', gt_mct_nonzero
        call log_notice(trim(gt_log_msg))
        write(gt_log_msg, '(A,E12.5,A,E12.5,A,I0)') &
          'DATA CHECK: NAIVE min=', gt_naive_min, ' max=', gt_naive_max, ' nonzero=', gt_naive_nonzero
        call log_notice(trim(gt_log_msg))
        ! 警告：如果数据全为0
        if (gt_mct_nonzero == 0 .and. gt_naive_nonzero == 0) then
          call log_warning('WARNING: Both MCT and NAIVE data are all zeros! Validation may be meaningless.')
        end if
        if (gt_total_err == 0) then
          write(gt_log_msg, '(A,I0,A,E15.8)') &
            'grid_transfer VALIDATION PASSED! Cycle ', ts, ' max_diff=', gt_max_diff
          call log_notice(trim(gt_log_msg))
        else
          write(gt_log_msg, '(A,I0,A,I0)') &
            'grid_transfer VALIDATION FAILED! Cycle ', ts, ' total_errors=', gt_total_err
          call log_error(trim(gt_log_msg))
        end if
      end if
      call GPTLstop("nn_grid_transfer_validate")

      ! ============================================================
      ! grid_transfer_2stage 接收 (用于对比验证 naive)
      ! ============================================================
      call GPTLstart("nn_grid_transfer_2stage_recv")
      ! 分配接收缓冲区 (lon, lat, lev, mem)
      if (.not. allocated(gt_recv_data_2stage)) then
        allocate(gt_recv_data_2stage(local_nlon, local_nlat, dnn_max, local_nmem))
      end if
      gt_recv_data_2stage = 0.0d0

      gt_tag = 6001 + ts
      call gt_da2nn_2stage%execute(MPI_COMM_WORLD, gt_recv_data_2stage, gt_tag)
      call GPTLstop("nn_grid_transfer_2stage_recv")
      call log_notice("END: grid_transfer 2stage NN<-DA, Cycle "//to_str(ts))

      ! ============================================================
      ! 验证: 对比 naive 接收的 gt_recv_data 和 2stage 接收的 gt_recv_data_2stage
      ! ============================================================
      call GPTLstart("nn_grid_transfer_2stage_validate")
      gt_2stage_err_count = 0
      gt_2stage_max_diff = 0.0d0

      do im = 1, local_nmem
        do iz = 1, dnn_max
          do iy = 1, local_nlat
            do ix = 1, local_nlon
              gt_2stage_diff = abs(gt_recv_data(ix, iy, iz, im) - gt_recv_data_2stage(ix, iy, iz, im))
              gt_2stage_max_diff = max(gt_2stage_max_diff, gt_2stage_diff)
              if (gt_2stage_diff > gt_tol) then
                gt_2stage_err_count = gt_2stage_err_count + 1
                if (gt_2stage_err_count <= 5) then
                  write(gt_log_msg, '(A,I0,A,I0,A,I0,A,I0,A,E15.8,A,E15.8)') &
                    'NAIVE vs 2STAGE MISMATCH at (', ix, ',', iy, ',', iz, ',', im, &
                    ') naive=', gt_recv_data(ix,iy,iz,im), ' 2stage=', gt_recv_data_2stage(ix,iy,iz,im)
                  call log_error(trim(gt_log_msg))
                end if
              end if
            end do
          end do
        end do
      end do

      ! 汇总所有 NN 进程的错误数
      call MPI_Allreduce(gt_2stage_err_count, gt_2stage_total_err, 1, MPI_INTEGER, MPI_SUM, MPI_NN_GROUP, nn_ierr)

      if (nn_comm_rk == 0) then
        if (gt_2stage_total_err == 0) then
          write(gt_log_msg, '(A,I0,A,E15.8)') &
            'grid_transfer 2STAGE VALIDATION PASSED! Cycle ', ts, ' max_diff=', gt_2stage_max_diff
          call log_notice(trim(gt_log_msg))
        else
          write(gt_log_msg, '(A,I0,A,I0)') &
            'grid_transfer 2STAGE VALIDATION FAILED! Cycle ', ts, ' total_errors=', gt_2stage_total_err
          call log_error(trim(gt_log_msg))
        end if
      end if
      call GPTLstop("nn_grid_transfer_2stage_validate")

    !   ! check recv data
    !   open (10, &
    !         file='nn_cycle_'//to_str(ts)//'_rank_'//to_str(nn_comm_rk)//'.bin', &
    !         access='direct', &
    !         form='unformatted', &
    !         status='replace', &
    !         recl=local_nlon*local_nlat*dnn_max*local_nmem*yb_size)
    !   write (10, rec=1) data_in
    !   close (10)
      data_out = data_in

      call GPTLstart("nn_predict")
      call log_notice("BEGIN: nn_predict")
      if (fengwu_enabled) then
        do im = 1, local_nmem
          if (yb_size == 4) then
            ! 与 Python 一致：送入模型前对输入做 (x - mean) / std 归一化
            nn_ierr = fengwu_apply_input_normalization(c_loc(data_in(1, 1, 1, im)), &
                int(dnn_max, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_input_normalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            nn_ierr = fengwu_run(c_loc(data_in(1, 1, 1, im)), c_loc(data_out(1, 1, 1, im)), &
                                1_c_int, int(dnn_max, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_run failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            ! 与 Python 一致：推理后对输出做 output*std+mean 反归一化，保证返回 DA 的是物理量
            nn_ierr = fengwu_apply_output_denormalization(c_loc(data_out(1, 1, 1, im)), &
                int(dnn_max, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_output_denormalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
          else if (yb_size == 8) then
            data_in_slice_fp32 = real(data_in(:, :, :, im), kind=4)
            ! 与 Python 一致：送入模型前对输入做归一化
            nn_ierr = fengwu_apply_input_normalization(c_loc(data_in_slice_fp32), &
                int(dnn_max, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_input_normalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            nn_ierr = fengwu_run(c_loc(data_in_slice_fp32), c_loc(data_out_slice_fp32), &
                                1_c_int, int(dnn_max, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_run failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            ! 与 Python 一致：推理后对输出做反归一化
            nn_ierr = fengwu_apply_output_denormalization(c_loc(data_out_slice_fp32), &
                int(dnn_max, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_output_denormalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            data_out(:, :, :, im) = real(data_out_slice_fp32, kind=8)
          else
            call log_error_root("unsupported yb_size="//to_str(yb_size)//", expect 4 or 8")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
        end do
      end if
      call log_notice("END: nn_predict")
      call GPTLstop("nn_predict")

      call log_notice("BEGIN: NN->LETKF, Cycle "//to_str(ts))

      ! ! ============================================================
      ! ! 填充测试数据 (用于验证 grid_transfer 反向通信)
      ! ! 使用全局坐标生成唯一值: value = lon + lat*1000 + lev*1000000 + mem*1000000000
      ! ! ============================================================
      !$omp parallel do private(iz, iy, ix)
      do im = 1, local_nmem
        do iz = 1, dnn_max
          do iy = 1, local_nlat
            do ix = 1, local_nlon
              data_out(ix, iy, iz, im) = &
                dble(lon_st + ix - 1) + &                    ! lon (全局)
                dble(lat_st + iy - 1) * 1.0d3 + &            ! lat (全局) * 1000
                dble(iz) * 1.0d6 + &                         ! lev * 1000000
                dble(mem_st + im - 1) * 1.0d9                ! mem (全局) * 1000000000
            end do
          end do
        end do
      end do
      !$omp end parallel do

      call GPTLstart("nn_mct_send_pack")
      recvdata_4dview = reshape(data_out(1:local_nlon, 1:local_nlat, 1:dnn_max, 1:local_nmem), &
                                shape=[dnn_max, local_nlon, local_nlat, local_nmem], &
                                order=[2, 3, 1, 4])
      call AttrVect_importRAttr(NN_AV, "val", recvdata)
      call GPTLstop("nn_mct_send_pack")

      call GPTLstart("nn_mct_send")
      call MCT_Send(NN_AV, R_NN2DA)
      call GPTLstop("nn_mct_send")
      call log_notice("END: MCT NN->LETKF, Cycle "//to_str(ts))

      ! ============================================================
      ! grid_transfer_naive 反向发送 (NN->DA)
      ! ============================================================
      call GPTLstart("nn_grid_transfer_reverse_send")
      ! data_out 是 yb_type (可能是 real(4))，需要转换为 real(8)
      if (.not. allocated(gt_send_data_reverse)) then
        allocate(gt_send_data_reverse(local_nlon, local_nlat, dnn_max, local_nmem))
      end if
      gt_send_data_reverse = dble(data_out)

      gt_tag = 7001 + ts
      call gt_nn2da_naive%execute(MPI_COMM_WORLD, gt_send_data_reverse, gt_tag)
      call GPTLstop("nn_grid_transfer_reverse_send")
      call log_notice("END: grid_transfer naive NN->DA, Cycle "//to_str(ts))

      ! ============================================================
      ! grid_transfer_2stage 反向发送 (NN->DA)
      ! ============================================================
      call GPTLstart("nn_grid_transfer_reverse_2stage_send")
      gt_tag = 8001 + ts
      call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_send_data_reverse, gt_tag)
      call GPTLstop("nn_grid_transfer_reverse_2stage_send")
      call log_notice("END: grid_transfer 2stage NN->DA, Cycle "//to_str(ts))

      call log_notice("END: NN->LETKF, Cycle "//to_str(ts))

      call GPTLpr(nn_global_rk)
      call GPTLpr_summary_file(MPI_NN_GROUP, "nn_cycle"//to_str(ts)//".summary")
    end do
    deallocate (recvdata)
    deallocate (data_in)
    deallocate (data_out)
    if (yb_size == 8) then
      deallocate (data_in_slice_fp32)
      deallocate (data_out_slice_fp32)
    end if
    ! 释放 grid_transfer 相关内存
    if (allocated(gt_recv_data)) deallocate(gt_recv_data)
    if (allocated(gt_recv_data_2stage)) deallocate(gt_recv_data_2stage)
    if (allocated(gt_send_data_reverse)) deallocate(gt_send_data_reverse)
  end subroutine nn_run

  subroutine nn_final()
    call Router_clean(R_NN2DA)
    call AttrVect_clean(NN_AV)
    call GlobalSegMap_clean(NN_Map)
    call MCTWorld_clean()
    ! 清理 grid_transfer
    call gt_io_da2nn%cleanup()
    call gt_grid_io%cleanup()
    call gt_da2nn_naive%cleanup()
    call gt_da2nn_2stage%cleanup()
    call gt_nn2da_naive%cleanup()
    call gt_nn2da_2stage%cleanup()
    call gt_grid%cleanup()
    ! NN_destroy_C_kernel
    if (fengwu_enabled) call fengwu_finalize()
  end subroutine nn_final

end module nn_coupler
