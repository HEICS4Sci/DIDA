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

    call log_notice_root("BEGIN: fengwu_init")
    nn_ierr = fengwu_init_opt(trim(fengwu_config_file), trim(fengwu_checkpoint_path), &
                              trim(fengwu_mean_file), trim(fengwu_std_file))
    if (nn_ierr /= fengwu_ok) then
      call log_error_root("fengwu_init failed with code "//to_str(nn_ierr))
    else
      call log_notice_root("fengwu_init OK")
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

      !   ! check recv data
      !   open (10, &
      !         file='nn_cycle_'//to_str(ts)//'_rank_'//to_str(nn_comm_rk)//'.bin', &
      !         access='direct', &
      !         form='unformatted', &
      !         status='replace', &
      !         recl=local_nlon*local_nlat*dnn_max*local_nmem*yb_size)
      !   write (10, rec=1) data_in
      !   close (10)
      !   data_out = data_in

      call GPTLstart("nn_predict")
      call log_notice("BEGIN: nn_predict")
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
      call log_notice("END: nn_predict")
      call GPTLstop("nn_predict")

      call log_notice("BEGIN: NN->LETKF, Cycle "//to_str(ts))
      call GPTLstart("nn_mct_send_pack")
      recvdata_4dview = reshape(data_out(1:local_nlon, 1:local_nlat, 1:dnn_max, 1:local_nmem), &
                                shape=[dnn_max, local_nlon, local_nlat, local_nmem], &
                                order=[2, 3, 1, 4])
      call AttrVect_importRAttr(NN_AV, "val", recvdata)
      call GPTLstop("nn_mct_send_pack")

      call GPTLstart("nn_mct_send")
      call MCT_Send(NN_AV, R_NN2DA)
      call GPTLstop("nn_mct_send")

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
  end subroutine nn_run

  subroutine nn_final()
    call Router_clean(R_NN2DA)
    call AttrVect_clean(NN_AV)
    call GlobalSegMap_clean(NN_Map)
    call MCTWorld_clean()
    call fengwu_finalize()
  end subroutine nn_final

end module nn_coupler
