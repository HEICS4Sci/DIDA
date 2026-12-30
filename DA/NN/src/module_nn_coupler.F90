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
  use da_namelist_mod, only: octaves, persistence, amplitude, stretch, perlin_std_profile, &
                            num_members_files, perlin_member_counts, perlin_seed_perturb, parse_namelist
  use perlin_ensemble
  !use redis_mod
  use string
  use splitchar
  use var_info_mod
  use flogger
  use mpi
  use fengwu_fortran
  use fuxi_fortran
  use gtc                  ! GTC (C++ grid transfer): native bindings and the FusionEngine transport
  use fe_coupler
  use dragon_coupler, only: dragon_enabled, dragon_shard
  use dida_timing_mod
  implicit none

  ! communicator info
  integer :: nn_profile_rank, nn_comm_rk, nn_comm_sz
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
  ! C 推理时用模型 in/out 通道数分配 buffer（发送给 DA 时只取前 dnn_max 通道）
  integer :: nn_model_in_ch, nn_model_out_ch
  integer, parameter :: NN_MODEL_NONE = 0
  integer, parameter :: NN_MODEL_FENGWU = 1
  integer, parameter :: NN_MODEL_FUXI = 2
  integer :: nn_model_kind = NN_MODEL_NONE

  integer :: nn_ierr

  ! grid_transfer 相关模块级变量（gt_grid, gt_da2nn_*, gt_nn2da_* 来自 use da_coupler）
  ! DA_Color/NN_Color 来自 coupler_config

  type(GlobalSegMap)   :: NN_Map
  type(AttrVect) :: NN_AV
  type(Router) :: R_NN2DA
  integer :: nn_lsize

  ! 复用的缓冲区：init 时分配，nn_run 中复用，final 时释放
  ayb_type, allocatable, dimension(:), target    :: recvdata
  ayb_type, dimension(:), pointer               :: recvdata_ptr   ! MCT AttrVect 要求 pointer
  ayb_type, pointer                             :: recvdata_4dview(:,:,:,:)
  yb_type, pointer, dimension(:,:,:,:)          :: data_in => null(), data_out => null()
  real(4), allocatable, dimension(:,:,:), target  :: data_in_slice_fp32, data_out_slice_fp32
  yb_type, allocatable, dimension(:,:,:,:)        :: gt_io_recv_data, gt_recv_data_2stage, gt_send_data_reverse

  ! GTC 专用缓冲区（替代 GT 的 gt_io_recv_data + gt_recv_data_2stage + gt_send_data_reverse）
  yb_type, allocatable, dimension(:,:,:,:), target :: c_send_buf
  logical :: data_io_uses_c_send_buf = .false.

  ! GTC-DBG 临时缓冲区
  yb_type, allocatable, dimension(:,:,:,:) :: gtc_dbg_nn_recv_buf

  ! fe 交换通信域：nn_init 保存（nn_send_to_letkf 无 comm 哑元，从模块变量取）
  integer :: nn_fe_comm = -1

  ! GTC over FusionEngine (comm_middleware='fe', DIDA_FE_EXCHANGE=gtc3): one
  ! handle per NN rank with its own data client and its actions of both plans.
  type(c_ptr), save :: c_gtc3_nn_ptr = c_null_ptr

contains

  subroutine nn_init(MPI_NN_GROUP)
    integer, intent(in) :: MPI_NN_GROUP
    integer :: mem_sec, mem_res
    integer, allocatable, dimension(:) :: length_t
    integer*8, allocatable, dimension(:) :: start_t
    integer*8 :: nn_gsize
    character(256) :: nml_path
    character(16) :: fuxi_prec
    integer :: ierr

    call GPTLstart("nn_comm_init")
    call begin_log_and_timing(TID_NN_COMM_INIT)
    ! NN 秩也需读取 namelist（含 namelist_perlin），供初值阶段在线 Perlin 使用
    call get_command_argument(1, nml_path)
    if (len_trim(nml_path) > 0) call parse_namelist(trim(nml_path))

    ! Get rank & size
    call MPI_Comm_rank(MPI_COMM_WORLD, nn_profile_rank, nn_ierr)
    ! A separate Dragon world starts rank numbering at zero, just like the DA world.
    if (dragon_enabled()) nn_profile_rank = da_group*da_group_num + nn_profile_rank
    nn_fe_comm = MPI_NN_GROUP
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

    if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg')) then
      call log_notice("comm_middleware: NN coupler using MCT")
      call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_NN_GROUP, NN_Id)
      allocate (start_t(1))
      allocate (length_t(1))
      start_t(1) = 1
      start_t(1) = start_t(1)*(mem_st - 1)*num_lat*num_lon*dnn_max + 1
      length_t(1) = local_nmem*num_lon*num_lat*dnn_max
      ! [TODO] 9km OVERFLOW!!!!
      nn_gsize = dnn_max*num_lat*num_lon*svr_ensemble
      call GlobalSegMap_init(NN_Map, start_t, length_t, 0, MPI_NN_GROUP, NN_Id, gsize=nn_gsize)
      nn_lsize = GlobalSegMap_lsize(NN_Map, MPI_NN_GROUP)
      call AttrVect_init(NN_AV, rList="val", lsize=nn_lsize)
      call Router_init_py(DA_Id, NN_Map, MPI_NN_GROUP, R_NN2DA)
      allocate(recvdata(nn_lsize))
      recvdata_ptr => recvdata
      recvdata_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:local_nmem) => recvdata
      deallocate (start_t)
      deallocate (length_t)
    end if
    if ((.not. decouple_enabled) .and. trim(comm_middleware) == 'gt') then
      call log_notice("comm_middleware: NN coupler using grid_transfer (GT)")
      nn_lsize = local_nlon*local_nlat*dnn_max*local_nmem
      call gt_grid%init(MPI_COMM_WORLD, NN_Color, DA_Color, &
                        lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, dnn_max)
      call gt_da2nn_naive%init(gt_grid, GT_MODE_NAIVE, DA_Color, NN_Color)
      call gt_da2nn_2stage%init(gt_grid, GT_MODE_2STAGE, DA_Color, NN_Color, MPI_COMM_WORLD)
      call gt_nn2da_naive%init(gt_grid, GT_MODE_NAIVE, NN_Color, DA_Color)
      call gt_nn2da_2stage%init(gt_grid, GT_MODE_2STAGE, NN_Color, DA_Color, MPI_COMM_WORLD)
      call log_notice("grid_transfer: NN grid initialized, num_peers="//to_str(gt_grid%num_peers))
      call gt_grid_io%init(MPI_COMM_WORLD, NN_Color, DA_Color, &
                           lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, dnn_max)
      call gt_io_da2nn%init(gt_grid_io, GT_MODE_NAIVE, DA_Color, NN_Color)
      call log_notice("grid_transfer: NN IO grid initialized, num_peers="//to_str(gt_grid_io%num_peers))
      allocate(gt_io_recv_data(local_nlon, local_nlat, dnn_max, local_nmem))
      allocate(gt_recv_data_2stage(local_nlon, local_nlat, dnn_max, local_nmem))
      allocate(gt_send_data_reverse(local_nlon, local_nlat, dnn_max, local_nmem))
    end if
    if ((.not. decouple_enabled) .and. (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg')) then
      call log_notice("comm_middleware: NN coupler using GTC (C++)")
      c_grid_io_ptr = gtc_grid_create(MPI_COMM_WORLD, NN_Color, lon_st, lon_ed, lat_st, lat_ed, 1, dnn_max, mem_st, mem_ed)
      c_grid_ptr = gtc_grid_create(MPI_COMM_WORLD, NN_Color, lon_st, lon_ed, lat_st, lat_ed, 1, dnn_max, mem_st, mem_ed)
      c_da2nn_io_ptr = gtc_trans_create(c_grid_io_ptr, "mstage", DA_Color, NN_Color)
      c_da2nn_ptr = gtc_trans_create(c_grid_ptr, "mstage", DA_Color, NN_Color)
      c_nn2da_ptr = gtc_trans_create(c_grid_ptr, "mstage", NN_Color, DA_Color)
      call gtc_trans_mstage_set_style(c_da2nn_io_ptr, 97)
      call gtc_trans_mstage_set_style(c_da2nn_ptr, 98)
      call gtc_trans_mstage_set_style(c_nn2da_ptr, 99)

      call gtc_trans_setup(c_nn2da_ptr)
      ! call gtc_trans_setup_revert(c_nn2da_ptr, c_da2nn_ptr)
      ! call gtc_trans_setup(c_da2nn_ptr)
      call gtc_trans_setup_revert(c_da2nn_ptr, c_nn2da_ptr)

      call gtc_trans_setup(c_da2nn_io_ptr)
      allocate(c_send_buf(local_nlon, local_nlat, dnn_max, local_nmem))
      call log_notice("GTC: NN grid and transfers initialized")
    end if
    if (trim(comm_middleware) == 'gtc-dbg') then
      allocate(gtc_dbg_nn_recv_buf(local_nlon, local_nlat, dnn_max, local_nmem))
    end if
    if (fe_enabled() .or. dragon_enabled()) then
      ! Both independent-domain transports stage the same send buffer as GTC.
      allocate(c_send_buf(local_nlon, local_nlat, dnn_max, local_nmem))
      if (fe_enabled() .and. fe_gtc3() .and. .not. decouple_enabled) call nn_gtc3_init(MPI_NN_GROUP)
    end if
    call end_log_and_timing(TID_NN_COMM_INIT)
    call GPTLstop("nn_comm_init")

    call GPTLstart("nn_model_init")
    call begin_log_and_timing(TID_NN_MODEL_INIT)
    ! cinference_enabled 时按 ai_model_name 初始化 C 推理模型；否则用 dnn_max 直通
    if (cinference_enabled) then
      select case (to_lower_str(trim(ai_model_name)))
      case ("fengwu")
        block
          integer :: ncopy_eff, iseg, iv, fw_base, fw_rem, fw_thr, l
          character(512) :: fw_dir, fw_cfg, fw_ckpt, fw_mean, fw_std

          ncopy_eff = cfengwu_data_duplication
          if (ncopy_eff < 1) ncopy_eff = 1
          if (nn_comm_sz > 0 .and. ncopy_eff > nn_comm_sz) ncopy_eff = nn_comm_sz

          if (ncopy_eff > 1) then
            fw_base = nn_comm_sz / ncopy_eff
            fw_rem = mod(nn_comm_sz, ncopy_eff)
            fw_thr = fw_rem * (fw_base + 1)
            if (nn_comm_rk < fw_thr) then
              iseg = nn_comm_rk / (fw_base + 1)
            else
              iseg = fw_rem + (nn_comm_rk - fw_thr) / fw_base
            end if
            call log_notice("cfengwu_data_duplication="//to_str(ncopy_eff)//" nn_comm_rk="//to_str(nn_comm_rk)// &
              " -> segment "//to_str(iseg))
            call log_notice_root("cfengwu_data_duplication="//to_str(ncopy_eff)//" nn_comm_sz="//to_str(nn_comm_sz)// &
              ": listing all Fengwu data dirs (segments 0.."//to_str(ncopy_eff - 1)//")")
            do iv = 0, ncopy_eff - 1
              call log_notice_root("fengwu["//to_str(iv)//"] data_dir: "//trim(cfengwu_data_path)//'/'//to_str(iv))
            end do
          else
            iseg = 0
          end if

          fw_dir = trim(cfengwu_data_path)
          if (len_trim(fw_dir) == 0) then
            call log_error_root("cfengwu_data_path is empty")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          l = len_trim(fw_dir)
          do while (l > 1 .and. fw_dir(l:l) == '/')
            l = l - 1
          end do
          fw_dir = fw_dir(:l)
          if (ncopy_eff > 1) fw_dir = trim(fw_dir)//'/'//to_str(iseg)
          fw_cfg = trim(fw_dir)//'/model.yaml'
          fw_ckpt = trim(fw_dir)//'/weights.bin'
          fw_mean = trim(fw_dir)//'/mean.npy'
          fw_std = trim(fw_dir)//'/std.npy'

          call log_notice_root("BEGIN: fengwu_init")
          nn_ierr = fengwu_init_opt(trim(fw_cfg), trim(fw_ckpt), trim(fw_mean), trim(fw_std))
        end block
        if (nn_ierr /= fengwu_ok) then
          call log_error_root("fengwu_init failed with code "//to_str(nn_ierr))
          call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
        end if
        call log_notice_root("fengwu_init OK")
        block
          integer(c_int) :: fw_in_ch, fw_out_ch, fw_height, fw_width
          nn_ierr = fengwu_get_model_info(fw_in_ch, fw_out_ch, fw_height, fw_width)
          if (nn_ierr /= fengwu_ok) then
            call log_error_root("fengwu_get_model_info failed")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          nn_model_in_ch = int(fw_in_ch)
          nn_model_out_ch = int(fw_out_ch)
          if (nn_model_in_ch /= dnn_max) then
            call log_error_root("fengwu in_ch must equal dnn_max, got in_ch="//to_str(nn_model_in_ch)// &
              " dnn_max="//to_str(dnn_max))
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          if (int(fw_height) /= local_nlat .or. int(fw_width) /= local_nlon) then
            call log_error_root("fengwu model spatial mismatch: model (h,w)=("// &
              to_str(int(fw_height))//","//to_str(int(fw_width))//") vs coupler (lat,lon)=("// &
              to_str(local_nlat)//","//to_str(local_nlon)//")")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
        end block
        nn_model_kind = NN_MODEL_FENGWU
        call log_notice_root("nn model selected: Fengwu, in="//to_str(nn_model_in_ch)//" out="//to_str(nn_model_out_ch))

      case ("fuxi")
        block
          integer :: ncopy_eff, iseg, fx_base, fx_rem, fx_thr, l
          character(512) :: fx_root

          ncopy_eff = cfuxi_data_duplication
          if (ncopy_eff < 1) ncopy_eff = 1
          if (nn_comm_sz > 0 .and. ncopy_eff > nn_comm_sz) ncopy_eff = nn_comm_sz

          if (ncopy_eff > 1) then
            fx_base = nn_comm_sz / ncopy_eff
            fx_rem = mod(nn_comm_sz, ncopy_eff)
            fx_thr = fx_rem * (fx_base + 1)
            if (nn_comm_rk < fx_thr) then
              iseg = nn_comm_rk / (fx_base + 1)
            else
              iseg = fx_rem + (nn_comm_rk - fx_thr) / fx_base
            end if
            call log_notice("cfuxi_data_duplication="//to_str(ncopy_eff)//" nn_comm_rk="//to_str(nn_comm_rk)// &
              " -> segment "//to_str(iseg))
          else
            iseg = 0
          end if

          fx_root = trim(cfuxi_data_path)
          if (len_trim(fx_root) == 0) then
            call log_error_root("cfuxi_data_path is empty")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          l = len_trim(fx_root)
          do while (l > 1 .and. fx_root(l:l) == '/')
            l = l - 1
          end do
          if (l <= 0) then
            call log_error_root("cfuxi_data_path is invalid: "//trim(cfuxi_data_path))
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          fx_root = fx_root(:l)
          if (ncopy_eff > 1) fx_root = trim(fx_root)//'/'//to_str(iseg)

          fuxi_prec = 'fp32'
          call get_environment_variable("DIDA_FUXI_PREC", fuxi_prec, status=ierr)
          if (ierr == 0) then
            fuxi_prec = adjustl(trim(fuxi_prec))
            select case (trim(fuxi_prec))
            case ("fp32", "FP32", "bf16", "BF16")
            case default
              call log_error_root("DIDA_FUXI_PREC must be fp32 or bf16, got "//trim(fuxi_prec))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end select
          else
            fuxi_prec = 'fp32'
          end if

          call log_notice_root("BEGIN: fuxi_init, root="//trim(fx_root)//", prec="//trim(fuxi_prec))
          nn_ierr = fuxi_init_opt(trim(fx_root), trim(fuxi_prec))
        end block
        if (nn_ierr /= fuxi_ok) then
          call log_error_root("fuxi_init failed with code "//to_str(nn_ierr)// &
            ", data_path="//trim(cfuxi_data_path))
          call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
        end if
        block
          integer(c_int) :: fx_in_ch, fx_out_ch, fx_height, fx_width
          nn_ierr = fuxi_get_model_info_c(fx_in_ch, fx_out_ch, fx_height, fx_width)
          if (nn_ierr /= fuxi_ok) then
            call log_error_root("fuxi_get_model_info failed")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          nn_model_in_ch = int(fx_in_ch)
          nn_model_out_ch = int(fx_out_ch)
          if (nn_model_in_ch /= dnn_max) then
            call log_error_root("fuxi in_ch must equal dnn_max, got in_ch="//to_str(nn_model_in_ch)// &
              " dnn_max="//to_str(dnn_max))
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
          if (int(fx_height) /= local_nlat .or. int(fx_width) /= local_nlon) then
            call log_error_root("fuxi model spatial mismatch: model (h,w)=("// &
              to_str(int(fx_height))//","//to_str(int(fx_width))//") vs coupler (lat,lon)=("// &
              to_str(local_nlat)//","//to_str(local_nlon)//")")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
        end block
        nn_model_kind = NN_MODEL_FUXI
        call log_notice_root("nn model selected: Fuxi, in="//to_str(nn_model_in_ch)//" out="//to_str(nn_model_out_ch))

      case default
        call log_error_root("Unsupported ai_model_name="//trim(ai_model_name)//", expected Fuxi or Fengwu")
        call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
      end select
    else
      nn_model_kind = NN_MODEL_NONE
      nn_model_in_ch = dnn_max
      nn_model_out_ch = dnn_max
    end if

    data_io_uses_c_send_buf = .false.
    if (nn_model_kind == NN_MODEL_FUXI .and. (trim(comm_middleware) == 'gtc' .or. &
        trim(comm_middleware) == 'gtc-dbg' .or. fe_enabled() .or. dragon_enabled())) then
      if (nn_model_out_ch /= dnn_max) then
        call log_error_root("fuxi out_ch must equal dnn_max for gtc buffer reuse, got out_ch="//to_str(nn_model_out_ch)// &
          " dnn_max="//to_str(dnn_max))
        call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
      end if
      data_in => c_send_buf
      data_out => c_send_buf
      data_io_uses_c_send_buf = .true.
    else
      allocate(data_in(local_nlon, local_nlat, nn_model_in_ch, local_nmem))
      allocate(data_out(local_nlon, local_nlat, nn_model_out_ch, local_nmem))
    end if
    if (yb_size == 8) then
      allocate(data_in_slice_fp32(local_nlon, local_nlat, nn_model_in_ch))
      allocate(data_out_slice_fp32(local_nlon, local_nlat, nn_model_out_ch))
    end if
    call end_log_and_timing(TID_NN_MODEL_INIT)
    call GPTLstop("nn_model_init")

    if ((.not. decouple_enabled) .and. (.not. fe_enabled()) .and. (.not. dragon_enabled()) .and. DIDA_gbar_enabled) then
      call GPTLstart("nn_gbar_before_init_members")
      call begin_log_and_timing(TID_GBAR_BEFORE_INIT)
      call MPI_Barrier(MPI_COMM_WORLD, ierr)
      call end_log_and_timing(TID_GBAR_BEFORE_INIT)
      call GPTLstop("nn_gbar_before_init_members")
    end if

    ! 初值阶段：init_from_nn 为 true 时 NN 提供初值（在线 Perlin 或离线读），不做 rearrange，经 GT/MCT 发 9002 后进入同化循环
    ! init_from_nn 为 false 时由 LETKF 提供初值，NN 仅收 9001 再发 9002（仅 GT），然后进入循环等待 LETKF
    if (init_enabled .and. (.not. decouple_enabled)) then
      call GPTLstart("nn_init_members")
      call begin_log_and_timing(TID_NN_INIT_MEMBERS)
      call nn_init_members()
      call end_log_and_timing(TID_NN_INIT_MEMBERS)
      call GPTLstop("nn_init_members")
    end if

  contains

    subroutine nn_init_members()
      integer :: num_grids
      integer :: ix, iy, iz, im, idx, lth, lens, file_unit, member_id
      character(256) :: init_path, s_id
      real(c_float), allocatable :: perlin_out_1d(:)
      real(4), allocatable :: temp_data(:, :, :)

      if (init_from_nn) then
        if (online_perlin_enabled) then
          call log_notice_root("nn_init_members: NN side online Perlin, then send to LETKF")
          num_grids = dnn_max*num_lon*num_lat
          allocate (perlin_out_1d(num_grids))
          block
            character(len=1024) :: perlin_init_path
            perlin_init_path = trim(init_root_path)
            call GPTLstart("generate_members_main")
            call begin_log_and_timing(TID_GENERATE_MEMBERS)
            call generate_members_main(svr_ensemble, num_members_files, perlin_init_path, &
                                       octaves, persistence, amplitude, stretch, &
                                       perlin_member_counts, perlin_std_profile, &
                                       num_lon, num_lat, dnn_max, num_grids, &
                                       MPI_NN_GROUP, perlin_seed_perturb, perlin_out_1d, .true.)
            call end_log_and_timing(TID_GENERATE_MEMBERS)
            call GPTLstop("generate_members_main")
          end block
          ! 每进程只负责一个场，直接将 perlin_out_1d 拷入本进程的 4D 缓冲 (im=1)
          do iz = 1, dnn_max
            do iy = 1, local_nlat
              do ix = 1, local_nlon
                idx = (iz - 1)*num_lat*num_lon + (iy - 1)*num_lon + ix
                if (trim(comm_middleware) == 'gt') then
                  gt_io_recv_data(ix, iy, iz, 1) = real(perlin_out_1d(idx), kind=kind(gt_io_recv_data))
                end if
                if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
                  c_send_buf(ix, iy, iz, 1) = real(perlin_out_1d(idx), kind=kind(c_send_buf))
                end if
                if (fe_enabled() .or. dragon_enabled()) then
                  c_send_buf(ix, iy, iz, 1) = real(perlin_out_1d(idx), kind=kind(c_send_buf))
                end if
                if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
                  recvdata_4dview(iz, ix, iy, 1) = real(perlin_out_1d(idx), kind=kind(recvdata_4dview))
                end if
              end do
            end do
          end do
          deallocate (perlin_out_1d)
        else
          call log_notice_root("nn_init_members: NN side offline read, then send to LETKF")
          allocate (temp_data(num_lon, num_lat, dnn_max))
          lth = len_trim(init_root_path)
          do im = 1, local_nmem
            ! 文件名用 0-based 成员编号，第一个集合为 0.bin
            member_id = mem_st + im - 2
            init_path = init_root_path
            write (s_id, "(i0)") member_id
            lens = len_trim(s_id)
            if (lth >= 5) then
              init_path(lth - 4:lth - 4 + lens - 1) = s_id
              init_path(lth - 4 + lens:lth - 4 + lens + 3) = '.bin'
            end if
            open (newunit=file_unit, file=trim(init_path), access='direct', form='unformatted', &
                  status='old', recl=4*num_lon*num_lat*dnn_max, iostat=ierr)
            if (ierr /= 0) call log_error("nn_init_members: cannot open "//trim(init_path))
            read (file_unit, rec=1) temp_data
            close (file_unit)
            if (trim(comm_middleware) == 'gt') then
              do iz = 1, dnn_max
                do iy = 1, local_nlat
                  do ix = 1, local_nlon
                    gt_io_recv_data(ix, iy, iz, im) = real(temp_data(ix, iy, iz), kind=kind(gt_io_recv_data))
                  end do
                end do
              end do
            end if
            if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
              do iz = 1, dnn_max
                do iy = 1, local_nlat
                  do ix = 1, local_nlon
                    c_send_buf(ix, iy, iz, im) = real(temp_data(ix, iy, iz), kind=kind(c_send_buf))
                  end do
                end do
              end do
            end if
            if (fe_enabled() .or. dragon_enabled()) then
              do iz = 1, dnn_max
                do iy = 1, local_nlat
                  do ix = 1, local_nlon
                    c_send_buf(ix, iy, iz, im) = real(temp_data(ix, iy, iz), kind=kind(c_send_buf))
                  end do
                end do
              end do
            end if
            if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
              do iz = 1, dnn_max
                do iy = 1, local_nlat
                  do ix = 1, local_nlon
                    recvdata_4dview(iz, ix, iy, im) = real(temp_data(ix, iy, iz), kind=kind(recvdata_4dview))
                  end do
                end do
              end do
            end if
          end do
          deallocate (temp_data)
        end if
        call GPTLstart("nn_init_members_send")
        call begin_log_and_timing(TID_NN_INIT_SEND)
        call nn_send_to_letkf(9002, .true.)
        call end_log_and_timing(TID_NN_INIT_SEND)
        call GPTLstop("nn_init_members_send")    
      else
        if (fe_enabled()) then
          call log_error_root("comm_middleware='fe' requires init_from_nn=.true. (DA side aborts too)")
          call MPI_Abort(MPI_COMM_WORLD, 96, nn_ierr)
        end if
        if (trim(comm_middleware) == 'gt') then
          gt_io_recv_data = 0.0
          call gt_io_da2nn%execute(MPI_COMM_WORLD, gt_io_recv_data, 9001)
          call nn_send_to_letkf(9002, .true.)
        else if (trim(comm_middleware) == 'gtc') then
          c_send_buf = 0.0
          call gtc_trans_run(c_da2nn_io_ptr, c_send_buf, "x:y:z:w")
          call nn_send_to_letkf(9002, .true.)
        else if (trim(comm_middleware) == 'gtc-dbg') then
          c_send_buf = 0.0
          call gtc_trans_run(c_da2nn_io_ptr, c_send_buf, "x:y:z:w")
          call gtc_trans_run(c_nn2da_ptr, c_send_buf, "x:y:z:w")
        end if
      end if
      if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
        call gtc_trans_destroy(c_da2nn_io_ptr)
        c_da2nn_io_ptr = c_null_ptr
        call gtc_grid_destroy(c_grid_io_ptr)
        c_grid_io_ptr = c_null_ptr
        call log_notice("GTC: released c_da2nn_io_ptr and c_grid_io_ptr after init")
      end if
    end subroutine nn_init_members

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
    integer :: ts, ierr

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

    if (restart_ts > 0) then
      call log_notice_root("NN checkpoint restart: skipping ts 1.."//to_str(restart_ts - 1) &
         //", resuming from ts="//to_str(restart_ts))
    end if

    ! 进入同化循环：等待 LETKF 消息 (MCT_Recv / gt 6001+ts)，推理后发回 (MCT_Send / gt 8001+ts)
    do ts = 1, da_time
      ! ts < restart_ts: DA also cycles, skip to avoid communication deadlock
      ! 但第一步 (ts==1) 必须完整执行一次，需与 LETKF 侧保持一致，否则会通信不匹配
      if (ts < restart_ts .and. ts /= 1) cycle


      if ((.not. decouple_enabled) .and. (.not. fe_enabled()) .and. (.not. dragon_enabled()) .and. DIDA_gbar_enabled) then
        call GPTLstart("nn_gbar_before_recv_from_letkf")
        call begin_log_and_timing(TID_GBAR_BEFORE_RECV, to_str(ts))
        call MPI_Barrier(MPI_COMM_WORLD, ierr)
        call end_log_and_timing(TID_GBAR_BEFORE_RECV, to_str(ts))
        call GPTLstop("nn_gbar_before_recv_from_letkf")
      end if

      if (GPTLpr_enabled .and. nn_comm_rk < 1024) call GPTLpr(nn_profile_rank)

      if (.not. decouple_enabled) then
        call GPTLstart("nn_recv_from_letkf")
        call begin_log_and_timing(TID_NN_RECV_FROM_LETKF, to_str(ts))
        call nn_recv_from_letkf(6001 + ts, MPI_NN_GROUP)
        call MPI_Barrier(MPI_NN_GROUP, ierr)
        call end_log_and_timing(TID_NN_RECV_FROM_LETKF, to_str(ts))
        call GPTLstop("nn_recv_from_letkf")
      end if

      if (ts /= da_time) then
        call GPTLstart("nn_predict")
        call begin_log_and_timing(TID_NN_PREDICT, to_str(ts))
        call nn_predict()
        call MPI_Barrier(MPI_NN_GROUP, ierr)
        call end_log_and_timing(TID_NN_PREDICT, to_str(ts))
        call GPTLstop("nn_predict")
      end if

      if ((.not. decouple_enabled) .and. (.not. fe_enabled()) .and. (.not. dragon_enabled()) .and. DIDA_gbar_enabled) then
        call GPTLstart("nn_gbar_before_send_to_letkf")
        call begin_log_and_timing(TID_GBAR_BEFORE_SEND, to_str(ts))
        call MPI_Barrier(MPI_COMM_WORLD, ierr)
        call end_log_and_timing(TID_GBAR_BEFORE_SEND, to_str(ts))
        call GPTLstop("nn_gbar_before_send_to_letkf")
      end if

      if (ts /= da_time .and. .not. decouple_enabled) then
        call GPTLstart("nn_send_to_letkf")
        call begin_log_and_timing(TID_NN_SEND_TO_LETKF, to_str(ts))
        call nn_send_to_letkf(8001 + ts, .false.)
        call end_log_and_timing(TID_NN_SEND_TO_LETKF, to_str(ts))
        call GPTLstop("nn_send_to_letkf")
      end if

      call dida_timing_print_summary()
      if (GPTLpr_enabled .and. nn_comm_rk < 1024) call GPTLpr(nn_profile_rank)
      ! if (GPTLpr_summary_enabled) call GPTLpr_summary_file(MPI_NN_GROUP, "nn_cycle"//to_str(ts)//".summary")
    end do
  end subroutine nn_run

  subroutine nn_predict()
    integer :: im

    if (cinference_enabled) then
      select case (nn_model_kind)
      case (NN_MODEL_FENGWU)
        do im = 1, local_nmem
          if (yb_size == 4) then
            nn_ierr = fengwu_apply_input_normalization(c_loc(data_in(1, 1, 1, im)), &
                int(nn_model_in_ch, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_input_normalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            nn_ierr = fengwu_run(c_loc(data_in(1, 1, 1, im)), c_loc(data_out(1, 1, 1, im)), &
                                 1_c_int, int(nn_model_in_ch, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_run failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            nn_ierr = fengwu_apply_output_denormalization(c_loc(data_out(1, 1, 1, im)), &
                int(nn_model_out_ch, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_output_denormalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
          else if (yb_size == 8) then
            data_in_slice_fp32 = real(data_in(:, :, :, im), kind=4)
            nn_ierr = fengwu_apply_input_normalization(c_loc(data_in_slice_fp32), &
                int(nn_model_in_ch, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_apply_input_normalization failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            nn_ierr = fengwu_run(c_loc(data_in_slice_fp32), c_loc(data_out_slice_fp32), &
                                 1_c_int, int(nn_model_in_ch, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
            if (nn_ierr /= fengwu_ok) then
              call log_error_root("fengwu_run failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            nn_ierr = fengwu_apply_output_denormalization(c_loc(data_out_slice_fp32), &
                int(nn_model_out_ch, c_int), int(local_nlat, c_int), int(local_nlon, c_int))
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

      case (NN_MODEL_FUXI)
        do im = 1, local_nmem
          if (yb_size == 4) then
            nn_ierr = fuxi_run_opt("20240912T00", 0, c_loc(data_in(1, 1, 1, im)), c_loc(data_out(1, 1, 1, im)))
            if (nn_ierr /= fuxi_ok) then
              call log_error_root("fuxi_run failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
          else if (yb_size == 8) then
            data_in_slice_fp32 = real(data_in(:, :, :, im), kind=4)
            nn_ierr = fuxi_run_opt("20240912T00", 0, c_loc(data_in_slice_fp32), c_loc(data_out_slice_fp32))
            if (nn_ierr /= fuxi_ok) then
              call log_error_root("fuxi_run failed member "//to_str(im)//" code "//to_str(nn_ierr))
              call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
            end if
            data_out(:, :, :, im) = real(data_out_slice_fp32, kind=8)
          else
            call log_error_root("unsupported yb_size="//to_str(yb_size)//", expect 4 or 8")
            call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
          end if
        end do

      case default
        call log_error_root("cinference_enabled=true but model is not initialized")
        call MPI_Abort(MPI_COMM_WORLD, 1, nn_ierr)
      end select
    else
      data_out = data_in
    end if
    end subroutine nn_predict

  subroutine nn_recv_from_letkf(gt_tag, MPI_NN_GROUP)
    integer, intent(in) :: gt_tag
    integer, intent(in) :: MPI_NN_GROUP
    integer :: status
    if (dragon_enabled()) then
      data_in = 0.0
      call dragon_shard(MPI_NN_GROUP, data_in, mem_st, local_nmem, nn_model_in_ch, gt_tag, sending=.false.)
    else if (fe_enabled()) then
      data_in = 0.0
      if (fe_gtc3()) then
        ! DA -> NN over the reversed 3stage chains: this rank takes its own
        ! last hop. data_in is the model buffer or c_send_buf; the transport
        ! checks its extents against the registered shard.
        call gtc_fe_run_shard(c_gtc3_nn_ptr, GTC_FE_PLAN_D2N, GTC_FE_EVENT_CYCLE, gt_tag - 6001, data_in, status)
        call nn_gtc3_check(status, "DA->NN exchange (tag "//to_str(gt_tag)//")")
      else if (fe_a2a()) then
        call fe_nn_get_pairs(MPI_NN_GROUP, data_in, mem_st, local_nmem, nn_model_in_ch, &
                             "dida/da2nn/ts"//to_str(gt_tag - 6001))
      else
        call fe_nn_get(MPI_NN_GROUP, data_in, mem_st, local_nmem, nn_model_in_ch, &
                       "dida/da2nn/ts"//to_str(gt_tag - 6001))
      end if
    end if
    ! --- GTC recv (gtc or gtc-dbg) ---
    if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
      data_in = 0.0
      call gtc_trans_run(c_da2nn_ptr, data_in, "x:y:z:w")
      if (trim(comm_middleware) == 'gtc-dbg') gtc_dbg_nn_recv_buf = data_in
    end if
    ! --- MCT recv (mct or gtc-dbg) ---
    if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
      call MCT_Recv(NN_AV, R_NN2DA)
      call AttrVect_exportRAttr(NN_AV, "val", recvdata_ptr)
      data_in = reshape(recvdata_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:local_nmem), &
                        shape=[local_nlon, local_nlat, dnn_max, local_nmem], &
                        order=[3, 1, 2, 4])
    end if
    ! --- GT recv (gt only) ---
    if (trim(comm_middleware) == 'gt') then
      gt_recv_data_2stage = 0.0
      call gt_da2nn_2stage%execute(MPI_COMM_WORLD, gt_recv_data_2stage, gt_tag)
      data_in = gt_recv_data_2stage
    end if
    ! --- GTC-DBG comparison ---
    if (trim(comm_middleware) == 'gtc-dbg') then
      call compare_gtc_vs_mct_4d(gtc_dbg_nn_recv_buf, data_in, &
        local_nlon, local_nlat, dnn_max, local_nmem, &
        "nn_recv tag="//to_str(gt_tag))
    end if
  end subroutine nn_recv_from_letkf

  subroutine nn_send_to_letkf(gt_tag, from_init)
      integer, intent(in) :: gt_tag
      logical, intent(in), optional :: from_init
      logical :: send_init
      integer :: status
      send_init = .false.
      if (present(from_init)) send_init = from_init
      ! Independent tasks use tag 9002 for the initial NN ensemble.
      if (fe_enabled() .or. dragon_enabled()) then
        if (.not. send_init) then
          if (nn_model_kind /= NN_MODEL_FUXI) then
            c_send_buf(:,:,:,:) = data_out(:,:,1:dnn_max,:)
          end if
        end if
        if (dragon_enabled()) then
          call dragon_shard(nn_fe_comm, c_send_buf, mem_st, local_nmem, dnn_max, gt_tag, sending=.true.)
        else if (fe_gtc3()) then
          ! NN -> DA over the 3stage chains: this rank packs its member shard
          ! for every DA tile it overlaps.
          if (send_init) then
            call gtc_fe_run_shard(c_gtc3_nn_ptr, GTC_FE_PLAN_N2D, GTC_FE_EVENT_INIT, 0, c_send_buf, status)
          else
            call gtc_fe_run_shard(c_gtc3_nn_ptr, GTC_FE_PLAN_N2D, GTC_FE_EVENT_CYCLE, gt_tag - 8001, c_send_buf, status)
          end if
          call nn_gtc3_check(status, "NN->DA exchange (tag "//to_str(gt_tag)//")")
        else if (fe_a2a()) then
          if (send_init) then
            call fe_nn_put_pairs(nn_fe_comm, c_send_buf, mem_st, local_nmem, dnn_max, "dida/nn2da/init")
          else
            call fe_nn_put_pairs(nn_fe_comm, c_send_buf, mem_st, local_nmem, dnn_max, &
                                 "dida/nn2da/ts"//to_str(gt_tag - 8001))
          end if
        else if (send_init) then
          call fe_nn_put(nn_fe_comm, c_send_buf, mem_st, local_nmem, dnn_max, "dida/nn2da/init")
        else
          call fe_nn_put(nn_fe_comm, c_send_buf, mem_st, local_nmem, dnn_max, &
                         "dida/nn2da/ts"//to_str(gt_tag - 8001))
        end if
      end if
      ! --- GTC send (gtc or gtc-dbg) ---
      if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
        if (send_init) then
          call gtc_trans_run(c_nn2da_ptr, c_send_buf, "x:y:z:w")
        else
          if (nn_model_kind /= NN_MODEL_FUXI) then
            c_send_buf(:,:,:,:) = data_out(:,:,1:dnn_max,:)
          end if
          call gtc_trans_run(c_nn2da_ptr, c_send_buf, "x:y:z:w")
        end if
      end if
      ! --- MCT send (mct or gtc-dbg) ---
      if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
        if (.not. send_init) then
          recvdata_4dview(1:dnn_max, 1:local_nlon, 1:local_nlat, 1:local_nmem) = &
            reshape(data_out(1:local_nlon, 1:local_nlat, 1:dnn_max, 1:local_nmem), &
                   shape=[dnn_max, local_nlon, local_nlat, local_nmem], &
                   order=[2, 3, 1, 4])
        end if
        call AttrVect_importRAttr(NN_AV, "val", recvdata_ptr)
        call MCT_Send(NN_AV, R_NN2DA)
      end if
      ! --- GT send (gt only) ---
      if (trim(comm_middleware) == 'gt') then
        if (send_init) then
          gt_send_data_reverse = gt_io_recv_data
        else
          gt_send_data_reverse(:,:,:,:) = data_out(:,:,1:dnn_max,:)
        end if
        call gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_send_data_reverse, gt_tag)
      end if
      ! [debug-chk] transport-agnostic checksum of the buffer this rank sent
      block
         real(kind=8) :: chk_sum
         chk_sum = 0.0_8
         if (local_nmem > 0 .and. local_nlon > 0 .and. local_nlat > 0) then
            chk_sum = sum(real(c_send_buf(:, :, 1:dnn_max, 1:local_nmem), kind=8))
            print '("CHK nn_send rk=",i3," tag=",i4," mem_st=",i4, &
               &" nmem=",i3," sum=",es22.14," max=",es12.4," first3=",3es12.4)', &
               nn_comm_rk, gt_tag, mem_st, local_nmem, chk_sum, &
               real(maxval(c_send_buf(:, :, 1:dnn_max, 1:local_nmem)), 8), &
               real(c_send_buf(1, 1, 1, 1), 8), real(c_send_buf(2, 1, 1, 1), 8), &
               real(c_send_buf(3, 1, 1, 1), 8)
         end if
      end block
  end subroutine nn_send_to_letkf

  subroutine nn_final()
    if (trim(comm_middleware) == 'mct' .or. trim(comm_middleware) == 'gtc-dbg') then
      recvdata_ptr => null()
      if (allocated(recvdata)) deallocate(recvdata)
      call Router_clean(R_NN2DA)
      call AttrVect_clean(NN_AV)
      call GlobalSegMap_clean(NN_Map)
      call MCTWorld_clean()
    end if
    if (trim(comm_middleware) == 'gt') then
      if (allocated(gt_io_recv_data)) deallocate(gt_io_recv_data)
      if (allocated(gt_recv_data_2stage)) deallocate(gt_recv_data_2stage)
      if (allocated(gt_send_data_reverse)) deallocate(gt_send_data_reverse)
      call gt_io_da2nn%cleanup()
      call gt_grid_io%cleanup()
      call gt_da2nn_naive%cleanup()
      call gt_da2nn_2stage%cleanup()
      call gt_nn2da_naive%cleanup()
      call gt_nn2da_2stage%cleanup()
      call gt_grid%cleanup()
    end if
    if (trim(comm_middleware) == 'gtc' .or. trim(comm_middleware) == 'gtc-dbg') then
      if (data_io_uses_c_send_buf) then
        nullify(data_in)
        nullify(data_out)
      end if
      if (allocated(c_send_buf)) deallocate(c_send_buf)
      if (c_associated(c_da2nn_io_ptr)) call gtc_trans_destroy(c_da2nn_io_ptr)
      call gtc_trans_destroy(c_da2nn_ptr)
      call gtc_trans_destroy(c_nn2da_ptr)
      if (c_associated(c_grid_io_ptr)) call gtc_grid_destroy(c_grid_io_ptr)
      call gtc_grid_destroy(c_grid_ptr)
    end if
    if (allocated(gtc_dbg_nn_recv_buf)) deallocate(gtc_dbg_nn_recv_buf)
    if (fe_enabled() .or. dragon_enabled()) then
      if (allocated(c_send_buf)) deallocate(c_send_buf)
    end if
    if (.not. data_io_uses_c_send_buf) then
      if (associated(data_in)) deallocate(data_in)
      if (associated(data_out)) deallocate(data_out)
    end if
    if (allocated(data_in_slice_fp32)) deallocate(data_in_slice_fp32)
    if (allocated(data_out_slice_fp32)) deallocate(data_out_slice_fp32)
    if (cinference_enabled) then
      select case (nn_model_kind)
      case (NN_MODEL_FENGWU)
        call fengwu_finalize()
      case (NN_MODEL_FUXI)
        call fuxi_finalize_c()
      end select
    end if
  end subroutine nn_final

  ! ---- GTC over FusionEngine (DIDA_FE_EXCHANGE=gtc3) -----------------------

  ! The handshake blocks until every rank of both tasks registered its box and
  ! DA rank 0 paired all edges. The grid is this rank's shard: the whole grid,
  ! all levels and its member range (the box gtc_grid_create gets natively).
  subroutine nn_gtc3_init(comm)
    integer, intent(in) :: comm
    integer :: rank, nprocs, da_procs, nn_procs, n_init, n_cycles, status
    call fe_gtc_sizes(comm, da_procs, nn_procs)
    call fe_gtc_sequence(n_init, n_cycles)
    if (n_init /= 1) then
      call fe_abort(comm, "comm_middleware='fe' with DIDA_FE_EXCHANGE=gtc3 requires "// &
        "init_from_nn=.true. and init_enabled=.true. (the initial I/O exchange is not ported)")
    end if
    call MPI_Comm_rank(comm, rank, nn_ierr)
    call MPI_Comm_size(comm, nprocs, nn_ierr)
    call log_notice("[gtc3] NN handshake: shard x=["//to_str(lon_st)//","//to_str(lon_ed)//"] "// &
      "y=["//to_str(lat_st)//","//to_str(lat_ed)//"] z=1,"//to_str(dnn_max)//" w=["// &
      to_str(mem_st)//","//to_str(mem_ed)//"] D="//to_str(da_procs)//" N="//to_str(nn_procs))
    c_gtc3_nn_ptr = gtc_fe_create(GTC_FE_ROLE_NN, rank, nprocs, da_procs, nn_procs, DA_Color, NN_Color, &
      lon_st, lon_ed, lat_st, lat_ed, 1, dnn_max, mem_st, mem_ed, yb_size, n_init, n_cycles, status)
    if (status /= 0) call fe_abort(comm, "gtc3 NN handshake failed (status "//to_str(status)// &
      "): "//gtc_fe_error(c_gtc3_nn_ptr))
  end subroutine nn_gtc3_init

  ! A nonzero transport status ends this task: the engine stops the whole
  ! coupled group, so no peer waits for a message that will never come.
  subroutine nn_gtc3_check(status, where)
    integer, intent(in) :: status
    character(len=*), intent(in) :: where
    if (status == 0) return
    call fe_abort(nn_fe_comm, "gtc3 "//where//" failed (status "//to_str(status)//"): "// &
      gtc_fe_error(c_gtc3_nn_ptr))
  end subroutine nn_gtc3_check

  ! Every NN rank publishes its final confirmation and releases its own data
  ! client. DA rank 0 collects the confirmations, so the DA task cannot succeed
  ! before each NN rank got here. Called before fe_park.
  subroutine nn_gtc3_close(comm)
    integer, intent(in) :: comm
    integer :: status
    if (.not. c_associated(c_gtc3_nn_ptr)) return
    status = gtc_fe_final(c_gtc3_nn_ptr)
    call nn_gtc3_check(status, "final confirmation")
    status = gtc_fe_destroy(c_gtc3_nn_ptr)
    c_gtc3_nn_ptr = c_null_ptr                    ! the handle is gone: no gtc_fe_error after this
    if (status /= 0) call fe_abort(comm, "gtc3 shutdown reported status "//to_str(status))
  end subroutine nn_gtc3_close

  function to_lower_str(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ia
    out = s
    do i = 1, len(s)
      ia = iachar(out(i:i))
      if (ia >= iachar('A') .and. ia <= iachar('Z')) then
        out(i:i) = achar(ia + 32)
      end if
    end do
  end function to_lower_str

end module nn_coupler
