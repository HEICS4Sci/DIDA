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
  implicit none

  ! communicator info
  integer :: nn_comm_rk, nn_comm_sz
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
  type(GlobalSegMap)   :: NN_Map
  type(AttrVect) :: NN_AV
  type(Router) :: R_NN2DA
  integer :: nn_lsize

  interface
    subroutine nn_c_init(dir, index_st, index_len, my_ens, my_lev, my_lat, my_lon) bind(c, name='ModuleCnnInit')
      use iso_c_binding
      ! character(c_char) :: dir(*)
      character(c_char) :: dir(1000)
      integer(c_int), intent(in) :: index_st, index_len, my_ens, my_lev, my_lat, my_lon
    end subroutine

    subroutine nn_c_predict(my_ens, my_lev, my_lat, my_lon, my_index, input_val, output_val, rk) &
      bind(c, name='ModuleCnnPredict')
      use iso_c_binding
      integer(c_int), intent(in) :: my_ens, my_lev, my_lat, my_lon, my_index
      type(c_ptr), value :: input_val, output_val
      integer(c_int), intent(in) :: rk
    end subroutine

    subroutine nn_c_destroy() bind(c, name='ModuleCnnDestroy')
      use iso_c_binding
    end subroutine
  end interface

contains

  subroutine nn_init(MPI_NN_GROUP)
    integer, intent(in) :: MPI_NN_GROUP
    integer :: mem_sec, mem_res
    integer, allocatable, dimension(:) :: length_t
    integer*8, allocatable, dimension(:) :: start_t
    integer*8 :: nn_gsize

    ! Get rank & size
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
    call log_print_root("n_var="//to_str(n_var))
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

    call log_notice("BEGIN: nn_c_init with path "//trim(ai_parameter_path))
    call nn_c_init(trim(ai_parameter_path), mem_st, local_nmem, 1, dnn_max, num_lat, num_lon)
    call log_notice("END: nn_c_init")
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
    yb_type, allocatable, dimension(:, :, :, :) :: data_in
    yb_type, allocatable, dimension(:, :, :, :) :: data_out
    real(4), allocatable, dimension(:, :, :) :: data_in_slice_fp32
    real(4), allocatable, dimension(:, :, :) :: data_out_slice_fp32

    ! grid_transfer 相关变量 - 正向 (DA->NN)
    integer, parameter :: DA_Color = 1, NN_Color = 2
    integer :: gt_num_peers
    type(gt_peer_t), allocatable :: gt_my_peers(:)
    type(gt_peer_comm_desc_t), allocatable :: gt_DA2NN_comm_descs(:)
    real(8), allocatable :: gt_recv_data(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - naive 正向接收
    real(8), allocatable :: gt_recv_data_2stage(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - 2stage 正向接收
    integer :: gt_tag
    logical :: gt_initialized = .false.
    logical :: gt_fwd_initialized = .false.
    ! grid_transfer 相关变量 - 反向 (NN->DA)
    ! 注意: 反向通信复用 gt_my_peers (重叠区域相同), 只需要单独的 gt_NN2DA_comm_descs
    type(gt_peer_comm_desc_t), allocatable :: gt_NN2DA_comm_descs(:)
    real(8), allocatable :: gt_send_data_reverse(:,:,:,:)  ! (lon, lat, lev, mem) 格式 - 反向发送
    logical :: gt_reverse_initialized = .false.
    logical :: gt_fwd_reverse_initialized = .false.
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
      ! 首次调用时计算 overlap
      if (.not. gt_initialized) then
        ! NN 端: lon_st:lon_ed, lat_st:lat_ed 是经纬度范围，mem_st:mem_ed 是成员范围
        call gt_calc_grid_overlap(MPI_COMM_WORLD, NN_Color, DA_Color, NN_Color, &
                               lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, &
                               dnn_max, gt_num_peers, gt_my_peers, gt_DA2NN_comm_descs)
        gt_initialized = .true.
        call log_notice("grid_transfer: NN overlap calculated, num_peers="//to_str(gt_num_peers))
      end if

      ! 分配接收缓冲区 (lon, lat, lev, mem)
      if (.not. allocated(gt_recv_data)) then
        allocate(gt_recv_data(local_nlon, local_nlat, dnn_max, local_nmem))
      end if
      gt_recv_data = 0.0d0

      gt_tag = 5001 + ts
      call gt_transfer_naive_r8(MPI_COMM_WORLD, NN_Color, DA_Color, NN_Color, &
                                  lon_st, lat_st, mem_st, &
                                  gt_num_peers, gt_my_peers, gt_DA2NN_comm_descs, gt_recv_data, gt_tag)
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
      ! 首次调用时计算 forwarder 映射
      if (.not. gt_fwd_initialized) then
        call gt_calc_forwarder_mapping(MPI_COMM_WORLD, NN_Color, DA_Color, NN_Color, &
                                       gt_num_peers, gt_DA2NN_comm_descs)
        gt_fwd_initialized = .true.
        call log_notice("grid_transfer: NN forwarder mapping calculated")
      end if

      ! 分配接收缓冲区 (lon, lat, lev, mem)
      if (.not. allocated(gt_recv_data_2stage)) then
        allocate(gt_recv_data_2stage(local_nlon, local_nlat, dnn_max, local_nmem))
      end if
      gt_recv_data_2stage = 0.0d0

      gt_tag = 6001 + ts
      call gt_transfer_2stage_r8(MPI_COMM_WORLD, NN_Color, DA_Color, NN_Color, &
                                  lon_st, lat_st, mem_st, &
                                  gt_num_peers, gt_my_peers, gt_DA2NN_comm_descs, gt_recv_data_2stage, gt_tag)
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
      do im = 1, local_nmem
        if (yb_size == 8) then
          data_in_slice_fp32 = real(data_in(:, :, :, im), kind=4)
          !   call nn_predict(data_in_slice_fp32, data_out_slice_fp32, im, nn_comm_rk)
          data_out(:, :, :, im) = real(data_out_slice_fp32, kind=8)
        else
          !   call nn_predict(data_in(:, :, :, im), data_out(:, :, :, im), im, nn_comm_rk)
        end if
      end do
      call log_notice("END: nn_predict")
      call GPTLstop("nn_predict")

      call log_notice("BEGIN: NN->LETKF, Cycle "//to_str(ts))

      ! ! ============================================================
      ! ! 填充测试数据 (用于验证 grid_transfer 反向通信)
      ! ! 使用全局坐标生成唯一值: value = lon + lat*1000 + lev*1000000 + mem*1000000000
      ! ! ============================================================
      ! do im = 1, local_nmem
      !   do iz = 1, dnn_max
      !     do iy = 1, local_nlat
      !       do ix = 1, local_nlon
      !         data_out(ix, iy, iz, im) = &
      !           dble(lon_st + ix - 1) + &                    ! lon (全局)
      !           dble(lat_st + iy - 1) * 1.0d3 + &            ! lat (全局) * 1000
      !           dble(iz) * 1.0d6 + &                         ! lev * 1000000
      !           dble(mem_st + im - 1) * 1.0d9                ! mem (全局) * 1000000000
      !       end do
      !     end do
      !   end do
      ! end do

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
      ! 首次调用时计算反向 comm_descs (NN 作为 sender)
      ! 注意: gt_my_peers 会被覆盖，但内容相同（重叠区域不变）
      if (.not. gt_reverse_initialized) then
        call gt_calc_grid_overlap(MPI_COMM_WORLD, NN_Color, NN_Color, DA_Color, &
                               lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, &
                               dnn_max, gt_num_peers, gt_my_peers, gt_NN2DA_comm_descs)
        gt_reverse_initialized = .true.
        call log_notice("grid_transfer: NN reverse comm_descs calculated")
      end if

      ! data_out 是 yb_type (可能是 real(4))，需要转换为 real(8)
      if (.not. allocated(gt_send_data_reverse)) then
        allocate(gt_send_data_reverse(local_nlon, local_nlat, dnn_max, local_nmem))
      end if
      gt_send_data_reverse = dble(data_out)

      gt_tag = 7001 + ts
      call gt_transfer_naive_r8(MPI_COMM_WORLD, NN_Color, NN_Color, DA_Color, &
                                  lon_st, lat_st, mem_st, &
                                  gt_num_peers, gt_my_peers, gt_NN2DA_comm_descs, &
                                  gt_send_data_reverse, gt_tag)
      call GPTLstop("nn_grid_transfer_reverse_send")
      call log_notice("END: grid_transfer naive NN->DA, Cycle "//to_str(ts))

      ! ============================================================
      ! grid_transfer_2stage 反向发送 (NN->DA)
      ! ============================================================
      call GPTLstart("nn_grid_transfer_reverse_2stage_send")
      ! 首次调用时计算反向 forwarder 映射
      if (.not. gt_fwd_reverse_initialized) then
        call gt_calc_forwarder_mapping(MPI_COMM_WORLD, NN_Color, NN_Color, DA_Color, &
                                       gt_num_peers, gt_NN2DA_comm_descs)
        gt_fwd_reverse_initialized = .true.
        call log_notice("grid_transfer: NN reverse forwarder mapping calculated")
      end if

      gt_tag = 8001 + ts
      call gt_transfer_2stage_r8(MPI_COMM_WORLD, NN_Color, NN_Color, DA_Color, &
                                  lon_st, lat_st, mem_st, &
                                  gt_num_peers, gt_my_peers, gt_NN2DA_comm_descs, &
                                  gt_send_data_reverse, gt_tag)
      call GPTLstop("nn_grid_transfer_reverse_2stage_send")
      call log_notice("END: grid_transfer 2stage NN->DA, Cycle "//to_str(ts))

    end do
    deallocate (recvdata)
    deallocate (data_in)
    deallocate (data_out)
    if (yb_size == 8) then
      deallocate (data_in_slice_fp32)
      deallocate (data_out_slice_fp32)
    end if
    ! 释放 grid_transfer 相关内存 - 正向
    if (allocated(gt_recv_data)) deallocate(gt_recv_data)
    if (allocated(gt_recv_data_2stage)) deallocate(gt_recv_data_2stage)
    if (allocated(gt_my_peers)) deallocate(gt_my_peers)
    if (allocated(gt_DA2NN_comm_descs)) deallocate(gt_DA2NN_comm_descs)
    ! 释放 grid_transfer 相关内存 - 反向
    if (allocated(gt_send_data_reverse)) deallocate(gt_send_data_reverse)
    if (allocated(gt_NN2DA_comm_descs)) deallocate(gt_NN2DA_comm_descs)
  end subroutine nn_run

!   subroutine nn_predict(input_buf, output_buf, indx, rk)
!     type(*), target :: input_buf(*), output_buf(*)
!     integer, intent(in) :: indx, rk
!     call nn_c_predict(1, dnn_max, num_lat, num_lon, indx, c_loc(input_buf), c_loc(output_buf), rk)
!   end subroutine

  subroutine nn_final()
    call Router_clean(R_NN2DA)
    call AttrVect_clean(NN_AV)
    call GlobalSegMap_clean(NN_Map)
    call MCTWorld_clean()
    ! NN_destroy_C_kernel
    call nn_c_destroy()
  end subroutine nn_final

end module nn_coupler
