#include "../../../prec_config.inc"

#define INDEX(i, j, k, N, L) ((i-1)*(N)*(L)+(j-1)*(L)+(k-1))

module da_coupler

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
    use m_AttrVect, only: AttrVect_zero => zero
    use m_AttrVect, only: AttrVect_clean => clean
    use m_AttrVect, only: AttrVect_indxR => indexRA
    use m_AttrVect, only: AttrVect_importRAttr => importRAttr
    use m_AttrVect, only: AttrVect_exportRAttr => exportRAttr
    use m_Router, only: Router
    use m_Router, only: Router_init => init
    use m_Router, only: Router_init_py => init_py
    use m_Router, only: Router_clean => clean
    use m_Transfer, only: MCT_Send => send
    use m_Transfer, only: MCT_Recv => recv

    use mpi
    use da_parallel
    use coupler_config
    use pro_info
    !use redis_mod
    use da_output_mod
    use da_namelist_mod, only: obs_stat_interval_lon, obs_stat_interval_lat, &
                               obs_stat_interval_vertical, da_halo, onepoint_x, onepoint_y, onepoint_z
    use string
    use splitchar
    use var_info_mod
    use flogger
    use fiona_mod
    !use process_mod

    implicit none

    type(GlobalSegMap)   :: DA_GSMap, DA_N_GSMap, DA_PY_MAP            ! MCT defined type
    type(AttrVect) :: DA_AV, DA_AV_N, DA_AV_PY                     ! MCT defined type
    type(Rearranger) :: DA_Re_back
    type(Router), allocatable, dimension(:) :: R_DA2ATM             ! MCT defined type
    type(Router) :: R_DA2PY, R_PY2DA

    type(GlobalSegMap) :: NC_MAP, DA_IMAP, Bin_Map, Binout_Map
    type(Rearranger) :: R_NC2DA, R_Binout
    type(Rearranger) :: R_DA2NC
    type(AttrVect) :: NC_AV, Av_Bin, Av_Binout
    integer :: nc_memst, nc_memed, nc_sec, nc_res, nc_mem
    integer :: nc_size, da_isize

    !type(Router)          :: R_DA2ATM                      ! MCT defined type

    integer, allocatable, dimension(:) :: length, length_t, length_n, bin_length, bin_sum_ln, bin_start, bin_sum_st
    integer*8, allocatable, dimension(:) :: py_start, start, start_t, start_n
    axb_type, dimension(:), pointer :: avdata
    integer :: avsize, av_nsize, size_nooverlap, py_size
    !type(c_ptr) :: da_rc
    integer :: myid

contains

    subroutine init_da_coupler(MPI_DA_GROUP)

        implicit none
        integer, intent(in) :: MPI_DA_GROUP
        integer :: i, j, k, mem_num, mem_num_local, ij
        integer :: ierr
        integer :: halo2
        integer*8 :: py_gnum, gnum
        integer :: ylength_max
        integer :: groupid
        integer, allocatable, dimension(:) :: var_lev
        character(len=20), dimension(10) :: var_name
        character(len=20), allocatable, dimension(:) :: var_name_ordered
        integer :: n_var, n_max, obs_num_2d, obs_num_3d, da_nmax

        call log_notice("da_coupler init "//to_str(DA_Id)//" "//to_str(xst)//" "//to_str(xed)//" "//to_str(yst)//" "//to_str(yed))

        call MPI_Comm_rank(MPI_DA_GROUP, myid, ierr)

        halo2 = da_halo*2

        call log_notice("[DA] begin mct init")
        call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_DA_GROUP, DA_Id)
        call log_notice("[DA] end mct init")

        ylength_max = yed - yst + 1 + halo2
        allocate (start_t(num_lev*ylength_max*3))
        allocate (length_t(num_lev*ylength_max*3))

        mem_num = svr_ensemble
        mem_num_local = svr_ensemble

#if defined ATM_COUPLING
        mem_num = atm_ensemble_total
        mem_num_local = atm_ensemble_total/atm_ensemble_group
#endif

        gnum = num_lev*num_lat*num_lon*mem_num_local

        ij = 0
        if (xst - da_halo >= 1 .and. xed + da_halo <= num_lon) then
            do j = 1, num_lev
                do i = yst - da_halo, yed + da_halo
                    if (i >= 1 .and. i <= num_lat) then
                        ij = ij + 1
                        length_t(ij) = (xed - xst + 1 + halo2)*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, xst - da_halo, num_lat, num_lon)*mem_num_local + 1
                    end if
                end do
            end do
        end if
        if (xst - da_halo < 1 .and. xed + da_halo <= num_lon) then
            do j = 1, num_lev
                do i = yst - da_halo, yed + da_halo
                    if (i >= 1 .and. i <= num_lat) then
                        ij = ij + 1
                        length_t(ij) = da_halo*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, num_lon - da_halo + 1, num_lat, num_lon)*mem_num_local + 1
                        ij = ij + 1
                        length_t(ij) = (xed - xst + 1 + da_halo)*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
                    end if
                end do
            end do
        end if
        if (xed + da_halo > num_lon .and. xst - da_halo >= 1) then
            do j = 1, num_lev
                do i = yst - da_halo, yed + da_halo
                    if (i >= 1 .and. i <= num_lat) then
                        ij = ij + 1
                        length_t(ij) = (xed - xst + 1 + da_halo)*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, xst - da_halo, num_lat, num_lon)*mem_num_local + 1
                        ij = ij + 1
                        length_t(ij) = da_halo*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, 1, num_lat, num_lon)*mem_num_local + 1
                    end if
                end do
            end do
        end if
        if (xst - da_halo < 1 .and. xed + da_halo > num_lon) then
            do j = 1, num_lev
                do i = yst - da_halo, yed + da_halo
                    if (i >= 1 .and. i <= num_lat) then
                        ij = ij + 1
                        length_t(ij) = da_halo*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, num_lon - da_halo + 1, num_lat, num_lon)*mem_num_local + 1
                        ij = ij + 1
                        length_t(ij) = (xed - xst + 1)*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
                        ij = ij + 1
                        length_t(ij) = da_halo*mem_num_local
                        start_t(ij) = 1
                        start_t(ij) = start_t(ij)*INDEX(j, i, 1, num_lat, num_lon)*mem_num_local + 1
                    end if
                end do
            end do
        end if

        allocate (start(ij))
        allocate (length(ij))
        start(1:ij) = start_t(1:ij)
        length(1:ij) = length_t(1:ij)

        call log_notice("before map_init")

        call GlobalSegMap_init(DA_GSMap, start, length, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)
        ! if (myid == 0) then
        !   ! do i = 1, ij
        !   !   print *, "Seg1Debug ", start(i), length(i)
        !   ! end do
        ! end if

        deallocate (start)
        deallocate (length)
        call log_notice("segmap1 init")

        ij = 0
        do j = 1, num_lev
            do i = yst, yed
                ij = ij + 1
                length_t(ij) = (xed - xst + 1)*mem_num_local
                start_t(ij) = 1
                start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
            end do
        end do

        allocate (start_n(ij))
        allocate (length_n(ij))
        start_n(1:ij) = start_t(1:ij)
        length_n(1:ij) = length_t(1:ij)
        call GlobalSegMap_init(DA_N_GSMap, start_n, length_n, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)
        call log_notice("segmap2 init "//to_str(gnum))
        if (myid == 0) then
            ! do i = 1, ij
            !   print *, "Seg2Debug ", start_n(i), length_n(i)
            ! end do
        end if

        !call Rearranger_init(DA_GSMap, DA_N_GSMAP, MPI_DA_GROUP, DA_Re)
        call log_notice("rearranger1 init")
        call Rearranger_init(DA_N_GSMAP, DA_GSMap, MPI_DA_GROUP, DA_Re_back)
        call log_notice("rearranger2 init")

        deallocate (start_t)
        deallocate (length_t)
        deallocate (start_n)
        deallocate (length_n)

        avsize = GlobalSegMap_lsize(DA_GSMap, MPI_DA_GROUP)
        av_nsize = GlobalSegMap_lsize(DA_N_GSMAP, MPI_DA_GROUP)

        !print *, da_var_name

        call AttrVect_init(DA_AV, rList=dnn_var_name, lsize=avsize)
        call AttrVect_init(DA_AV_N, rList=dnn_var_name, lsize=av_nsize)

        !print *, da_var_name

#if defined ATM_COUPLING
        allocate (R_DA2ATM(1:atm_ensemble_group))
        do groupid = 1, atm_ensemble_group
            call Router_init(atm_subid(groupid), DA_GSMap, MPI_DA_GROUP, R_DA2ATM(groupid))
        end do
#endif

        call log_notice("router init "//to_str(gnum))

        call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
        allocate (var_lev(n_var))
        n_max = 0
        da_nmax = 0
        do i = 1, n_var
            var_lev(i) = dnn_var_lev(i)
            n_max = n_max + var_lev(i)
            if (is_da_var(i) == 1) then
                da_nmax = da_nmax + var_lev(i)
            end if
        end do

        !nc2da
        !lev,lon,lat,mem
        call log_notice("start ncinit")
        nc_sec = svr_ensemble/da_group
        nc_res = mod(svr_ensemble, da_group)
        if (myid < nc_res) then
            nc_memst = nc_sec*myid + myid + 1
            nc_memed = nc_memst + nc_sec
        else
            nc_memst = nc_sec*myid + nc_res + 1
            nc_memed = nc_memst + nc_sec - 1
        end if
        nc_mem = nc_memed - nc_memst + 1

        py_gnum = 1
        py_gnum = py_gnum*num_lon*num_lat*n_max*mem_num

        allocate (start_t(1))
        allocate (length_t(1))
        start_t(1) = 1
        start_t(1) = start_t(1)*(nc_memst - 1)*num_lat*num_lon*n_max + 1
        length_t(1) = nc_mem*num_lon*num_lat*n_max
        call GlobalSegMap_init(NC_MAP, start_t, length_t, 0, MPI_DA_GROUP, DA_Id, gsize=py_gnum)

        call log_notice("start_init_f2py "//to_str(nc_mem)//" "//to_str(n_max))

        !lev,lon,lat,mem
        allocate (py_start(mem_num*(yed - yst + 1)))
        allocate (length_n(mem_num*(yed - yst + 1)))
        ij = 0
        do i = 1, mem_num
            do j = yst, yed
                ij = ij + 1
                length_n(ij) = (xed - xst + 1)*n_max
                py_start(ij) = 1
                py_start(ij) = (py_start(ij)*(i - 1)*num_lon*num_lat + (j - 1)*num_lon + xst - 1)*n_max + 1
            end do
        end do
        call GlobalSegMap_init(DA_PY_MAP, py_start, length_n, 0, MPI_DA_GROUP, DA_Id, gsize=py_gnum)
        py_size = GlobalSegMap_lsize(DA_PY_MAP, MPI_DA_GROUP)
        call AttrVect_init(DA_AV_PY, rList="val", lsize=py_size)

        call log_notice("DA2CNN map init "//to_str(py_gnum)//" "//to_str(py_start(ij)))

        nc_size = GlobalSegMap_lsize(NC_MAP, MPI_DA_GROUP)
        call AttrVect_init(NC_AV, rList="val", lsize=nc_size)

        call Rearranger_init(NC_MAP, DA_PY_MAP, MPI_DA_GROUP, R_NC2DA)
        if (da_nc_enabled) then
            call Rearranger_init(DA_PY_MAP, NC_MAP, MPI_DA_GROUP, R_DA2NC)
        end if

        deallocate (start_t)
        deallocate (length_t)
        deallocate (py_start)
        deallocate (length_n)

        call log_notice("nc_size "//to_str(nc_size)//" "//to_str(py_size))
        if (ai_use_python) then
            call Router_init_py(DA_Id + 1, DA_PY_MAP, MPI_DA_GROUP, R_DA2PY)
            !in this case only one router
            !call Router_init_py(DA_Id+1,DA_PY_MAP,MPI_DA_GROUP,R_PY2DA)
            call log_notice("DA2CNN router init "//to_str(R_DA2PY%locsize(1)))
        else if (.not. ai_share_process) then
            call Router_init_py(CNN_Id, DA_PY_MAP, MPI_DA_GROUP, R_DA2PY)
        end if

        allocate (bin_start(yed - yst + 1))
        allocate (bin_length(yed - yst + 1))
        ij = 0
        do i = yst, yed
            ij = ij + 1
            bin_start(ij) = (i - 1)*num_lon*n_max + (xst - 1)*n_max + 1
            bin_length(ij) = (xed - xst + 1)*n_max
        end do
        call GlobalSegMap_init(Bin_Map, bin_start, bin_length, 0, MPI_DA_GROUP, DA_Id, gsize=num_lat*num_lon*n_max)

        allocate (bin_sum_st(1))
        allocate (bin_sum_ln(1))
        bin_sum_st(1) = 1
        if (myid == 0) then
            bin_sum_ln(1) = num_lon*num_lat*n_max
        else
            bin_sum_ln(1) = 0
        end if
        call GlobalSegMap_init(Binout_Map, bin_sum_st, bin_sum_ln, 0, MPI_DA_GROUP, DA_Id, gsize=num_lat*num_lon*n_max)
        call Rearranger_init(Bin_Map, Binout_Map, MPI_DA_GROUP, R_Binout)
        call AttrVect_init(Av_Bin, rList="val", lsize=n_max*(yed - yst + 1)*(xed - xst + 1))
        call AttrVect_init(Av_Binout, rList="val", lsize=bin_sum_ln(1))

        deallocate (bin_start)
        deallocate (bin_length)

        call log_notice("Da Output Rearrange init ")

    end subroutine

    subroutine dafatm_coupling(MPI_DA_GROUP)

        use datetime
        use coupler_config, only: da_start_time_array => da_start_time, end_time_array => end_time, &
                                  da_in_seconds

        implicit none
        integer, intent(in) :: MPI_DA_GROUP
        integer :: myrank
        integer :: ierr
        integer :: i, ls, j, ij, ts, da_time, isvr, k
        integer :: halo2
        integer :: mem_num, mem_num_local
        integer :: t_mem_num
        ! x : longitude, y : latitude
        integer :: nx, ny
        integer :: lxst, lxed, lyst, lyed
        integer :: ix, iy, iz, debug_int, niz
        integer :: mem_i, mem_st, mem_ed, mem_n

        axb_type, dimension(:), pointer :: recvdata, recv_nooverlap, py_data, recv_ncdata, bin_data, binout_data
        ! N = num of vars
        integer :: n_var, da_nvar
        ! n = num of n dimension (2d + 3d * lev)
        integer :: dnn_max, da_nmax
        integer :: mid
        integer :: n_start, ens_start, obs_num_2d, obs_num_3d

        integer, allocatable, dimension(:) :: var_lev
        integer, allocatable, dimension(:) :: da_var_lev
        integer, allocatable, dimension(:) :: da_var_lev_start
        character(len=20), dimension(10) :: var_name
        character(len=20), allocatable, dimension(:) :: var_name_ordered
        character(len=20), allocatable, dimension(:) :: d_var_name

        character(len=20) :: tname
        integer :: groupid
        character(12) :: curr_time_str

        real*4, allocatable, dimension(:, :, :) :: temp_data !has to be real(4), directed read from bin file
        axb_type, allocatable, dimension(:, :, :, :) :: nc_data
        axb_type, allocatable, dimension(:, :, :, :) :: da_data_t
        axb_type, allocatable, dimension(:, :, :, :) :: da_data
        axb_type, allocatable, dimension(:, :, :, :) :: result_data
        axb_type, allocatable, dimension(:, :, :) :: da_data_mean
        axb_type, allocatable, dimension(:, :, :) :: result_data_mean

        axb_type, allocatable, dimension(:, :, :) :: spread_b
        axb_type, allocatable, dimension(:, :, :) :: spread_a

        xb_type, allocatable, dimension(:, :, :, :) :: data_middle
        xb_type, allocatable, dimension(:, :, :, :) :: data_to_svr
        ! xb_type, allocatable, dimension(:, :, :, :) :: data_to_svr_all
        xb_type, allocatable, dimension(:, :, :, :) :: data_from_svr
        ! xb_type, allocatable, dimension(:, :, :, :) :: data_from_svr_sep
        integer :: data_info(10)
        integer :: send_data_sz, recv_data_sz, global_rank, da_size
        integer :: istat(mpi_status_size)
        integer :: t_send_data_sz, t_recv_data_sz
        type(datetime_type) da_start_time
        type(datetime_type) end_time
        type(datetime_type) curr_time
        type(timedelta_type) delta_time

        character(200) :: bin_path
        character(200) :: init_data_paths(513)
        character(200) :: chk_data_paths(513)
        character(10) :: s_id
        integer :: ens_step, ens_id, lth
        integer :: is, ie, js, je, ks, ke
        integer :: nc_start(3), nc_count(3)
        integer :: tag, da_mem
        integer :: lens, ssz
        real*8 :: obs_debug, bg_sqr
        integer :: checkpoint_fid

        checkpoint_fid = 0

        nx = xed - xst + 1
        ny = yed - yst + 1
        mid = nx/2
        lxst = 1 - da_halo; lxed = nx + da_halo
        lyst = 1 - da_halo; lyed = ny + da_halo
        ! TODO:??
        if (yst == 1) lyst = 1
        if (yed == num_lat) lyed = ny

        mem_num = svr_ensemble
        mem_num_local = svr_ensemble

#if defined ATM_COUPLING
        mem_num = atm_ensemble_total
        mem_num_local = atm_ensemble_total/atm_ensemble_group
#endif

        ! t_mem_num = mem_num/svr_proc_num
        ! !!!!!!!!!!!!!
        ! vars parsing

        obs_num_2d = 0
        obs_num_3d = 0

        call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
        allocate (var_lev(n_var))
        allocate (var_name_ordered(n_var))
        dnn_max = 0
        da_nmax = 0
        da_nvar = 0
        do i = 1, n_var
            var_name_ordered(i) = var_name(i)
            var_lev(i) = dnn_var_lev(i)
            dnn_max = dnn_max + var_lev(i)
            if (is_da_var(i) == 1) then
                da_nvar = da_nvar + 1
                da_nmax = da_nmax + var_lev(i)
                if (var_lev(i) == 1) then
                    obs_num_2d = obs_num_2d + 1
                else
                    obs_num_3d = obs_num_3d + 1
                end if
            end if
        end do

        n_start = 1
        tag = 0
        allocate (d_var_name(da_nvar))
        allocate (da_var_lev(da_nvar))
        allocate (da_var_lev_start(da_nvar))

        do i = 1, n_var
            if (is_da_var(i) == 1) then
                tag = tag + 1
                d_var_name(tag) = var_name(i)
                da_var_lev(tag) = var_lev(i)
                da_var_lev_start(tag) = n_start
            end if
            n_start = n_start + var_lev(i)
        end do

        !print *, "da_debug", da_var_lev
        !print *, "da_debug", da_var_lev_start
        !allocate(var_name_ordered(n_var))
        !allocate(var_lev(n_var))
        !call var_info(var_name, n_var, var_name_ordered, obs_num_2d, obs_num_3d)
        !n_max = 0
        !do i = 1, obs_num_2d
        !  var_lev(i) = 1
        !  n_max = n_max + var_lev(i)
        !end do
        !do i = obs_num_2d + 1, n_var
        !  var_lev(i) = num_lev
        !  n_max = n_max + var_lev(i)
        !end do

        ! !!!!!!!!!!!!!
        ! !!!!!!!!!!!!!

        !era5
        !n_max = 69 ! land(0-3), geo(4-16) specific_humidity(17-29) u(30-42) v(43-55) temp(56-68)
        !n_var = 6
        !allocate(var_lev(n_var))
        !allocate(var_name(n_var))
        !var_lev(1) = 4; var_lev(2) = 13; var_lev(3) = 13; var_lev(4) = 13; var_lev(5) = 13; var_lev(6) = 13
        !var_name(1) = "land"; var_name(2) = "geopotential"; var_name(3) = "specific_humidity"
        !var_name(4) = "u_component_of_wind"; var_name(5) = "v_component_of_wind"; var_name(6) = "temperature"

        ! var_name(1) = "u"; var_name(2) = "v"; var_name(3) = "gz"
        ! var_lev(1) = num_lev; var_lev(2) = num_lev; var_lev(3) = num_lev
        ! n_max = 3 * num_lev

        !allocate(da_data_t(mem_num_local, 1-da_halo:nx+da_halo, &
        !1-da_halo:ny+da_halo, dnn_max))
        allocate (da_data(svr_ensemble, da_nmax, &
                          1 - da_halo:ny + da_halo, 1 - da_halo:nx + da_halo))
        allocate (result_data(svr_ensemble, da_nmax, &
                              1 - da_halo:ny + da_halo, 1 - da_halo:nx + da_halo))
        allocate (da_data_mean(da_nmax, 1:ny, 1:nx))
        allocate (result_data_mean(da_nmax, 1:ny, 1:nx))
        allocate (spread_b(da_nmax, 1:ny, 1:nx))
        allocate (spread_a(da_nmax, 1:ny, 1:nx))

        !allocate(data_middle(mem_num,n_max,1-da_halo:ny+da_halo,1-da_halo:nx+da_halo))
        allocate (data_to_svr(mem_num, dnn_max, 1:ny, 1:nx))
        ! allocate(data_to_svr_all(svr_ensemble,n_max,1:ny,1:nx))
        allocate (data_from_svr(svr_ensemble, dnn_max, 1:ny, 1:nx))
        ! allocate(data_from_svr_sep(svr_ensemble/svr_proc_num,n_max,1:ny,1:nx))
        if (nc_mem > 0) then
            allocate (nc_data(num_lon, num_lat, dnn_max, nc_mem))
            allocate (temp_data(num_lon, num_lat, dnn_max))
        end if

        allocate (recvdata(1:avsize))
        allocate (recv_nooverlap(1:av_nsize))
        allocate (py_data(1:py_size))
        allocate (recv_ncdata(1:nc_size))
        allocate (bin_data(1:dnn_max*ny*nx))
        allocate (binout_data(1:dnn_max*num_lon*num_lat))

        halo2 = 2*da_halo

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
        !call MCT_Recv(DA_AV, R_DA2ATM)
        !print *, "Before receiving"

       da_time = ceiling((delta_time%days*86400 + delta_time%hours*3600 + delta_time%minutes*60 + delta_time%seconds)/da_in_seconds)
        !da_time = da_time + 1
        !da_time = 3 !Warning !
        !print *, "before recving"
        call MPI_COMM_RANK(MPI_DA_GROUP, myrank, ierr)
        if (myrank == 0) then
            call log_notice("da_time "//to_str(da_time))
        end if

        if (da_nc_enabled) then
            call fiona_init()
        end if

        ens_step = 1
        lth = len_trim(init_root_path)

        ! era5-dataset-init-member: 69*721*1440
        if (nc_mem > 0) then

            ens_id = 0 + (nc_memst - 1)*ens_step
            !era5
            do i = 1, nc_mem
                init_data_paths(i) = init_root_path
                write (s_id, "(i0)") ens_id
                lens = len_trim(s_id)

                init_data_paths(i) (lth - 4:lth - 4 + lens - 1) = s_id
                init_data_paths(i) (lth - 4 + lens:lth - 4 + lens + 3) = '.bin'
                ens_id = ens_id + ens_step
            end do

            !GMCORE
            !do i = 1, nc_mem
            !  init_data_paths(i) = init_root_path
            !  write(s_id,"(i3.3)") ens_id
            !  init_data_paths(i)(lth-5:lth-3) = s_id
            !  ens_id = ens_id + ens_step
            !end do

            !call fiona_open_dataset('i0', file_paths=init_data_paths)
            nc_data(:, :, :, :) = 0
            ! do i = 1, nc_mem

            !     da_size = 4*dnn_max*num_lon*num_lat

            !     open (10, file=init_data_paths(i), access='direct', form='unformatted', status='old', recl=da_size)
            !     read (10, rec=1) temp_data
            !     nc_data(:, :, :, i) = temp_data(:, :, :)
            !     close (10)
            !     do is = 1, num_lon
            !         do js = 1, num_lat
            !             do ks = 1, dnn_max
            !                 if (isnan(temp_data(is, js, ks))) then
            !                     print *, nc_memst + i, "nc nan!!!"
            !                     stop
            !                 end if
            !             end do
            !         end do
            !     end do

            !     !call fiona_start_input('i0', file_idx=i)

            !     !is = 1; ie = num_lon
            !     !js = 1; je = num_lat
            !     !ks = 1; ke = num_lev
            !     !nc_start = [is,js,ks]
            !     !nc_count = [ie,je,ke]

            !     !call fiona_input('i0', 'phs', nc_data(is:ie,js:je,1,i), start=nc_start, count=nc_count)
            !     !call fiona_input('i0', 'pt' , nc_data(is:ie,js:je,65+ks:65+ke,i), start=nc_start, count=nc_count)
            !     !call fiona_input('i0', 'u_Agrid', nc_data(is:ie,js:je,1+ks:1+ke,i), start=nc_start, count=nc_count)
            !     !call fiona_input('i0', 'v_Agrid', nc_data(is:ie,js:je,33+ks:33+ke,i), start=nc_start, count=nc_count)
            !     !call fiona_end_input('i0')

            ! end do

            print *, "nc_read_data", myrank, nc_data(1, 10, 1, 1), nc_data(1, 11, 1, 1), nc_data(1, 12, 1, 1), nc_data(1, 13, 1, 1)

            debug_int = 0
            do mem_i = 1, nc_mem
                do iy = 1, num_lat
                    do ix = 1, num_lon
                        do iz = 1, dnn_max
                            recv_ncdata(debug_int + 1) = nc_data(ix, iy, iz, mem_i)
                            debug_int = debug_int + 1
                        end do
                    end do
                end do
            end do

            call AttrVect_importRAttr(NC_AV, "val", recv_ncdata)

        end if
        !call log_notice("nc read data end")
        call Rearranger_rearrange(NC_AV, DA_AV_PY, R_NC2DA)
        !call log_notice("nc rearrange")

        call AttrVect_exportRAttr(DA_AV_PY, "val", py_data, da_isize)

        debug_int = 0

        do mem_i = 1, mem_num
            do iy = 1, ny
                do ix = 1, nx
                    do iz = 1, dnn_max
                        data_to_svr(mem_i, iz, iy, ix) = py_data(debug_int + 1)
                        debug_int = debug_int + 1
                    end do
                end do
            end do
        end do

        n_start = 0
        do i = 1, da_nvar
            do iz = 1, da_var_lev(i)
                do iy = 1, ny
                    do ix = 1, nx
                   da_data(1:svr_ensemble, n_start + iz, iy, ix) = data_to_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix)
                    end do
                end do
            end do
            n_start = n_start + da_var_lev(i)
        end do

        !print *, xst, yst, da_data(1, 1, 1, 1)
        
        ! rearrange halo for letkf at the first step
        call AttrVect_zero(DA_AV_N, .true., .true.)

        n_start = 0
        do i = 1, da_nvar
            debug_int = 0
            do iz = 1, da_var_lev(i)
                do iy = 1, ny
                    do ix = 1, nx
                        recv_nooverlap(debug_int + 1:debug_int + mem_num) = da_data(1:mem_num, n_start + iz, iy, ix)
                        debug_int = debug_int + mem_num
                    end do
                end do
            end do
            n_start = n_start + da_var_lev(i)

            tname = trim(d_var_name(i))
            call AttrVect_importRAttr(DA_AV_N, &
                                      static_string(tname, len_trim(tname)), &
                                      recv_nooverlap)

        end do

        call Rearranger_rearrange(DA_AV_N, DA_AV, DA_Re_back)
        n_start = 0
        do i = 1, da_nvar
            tname = trim(d_var_name(i))
            call AttrVect_exportRAttr(DA_AV, &
                                      static_string(tname, len_trim(tname)), &
                                      recvdata, avsize)
            debug_int = 0
            do iz = 1, da_var_lev(i)
                do iy = lyst, lyed
                    do ix = lxst, lxed
                        da_data(1:mem_num, n_start + iz, iy, ix) = recvdata(debug_int + 1:debug_int + mem_num)
                        debug_int = debug_int + mem_num
                    end do
                end do
            end do
            n_start = n_start + da_var_lev(i)
        end do

        !call GPTLstop("Init_Distribute_time")

        do ix = 1, nx
            do iy = 1, ny
                do iz = 1, da_nmax
                    da_data_mean(iz, iy, ix) = sum(da_data(1:mem_num, iz, iy, ix))/mem_num
                end do
            end do
        end do

        curr_time = da_start_time
        curr_time_str = curr_time%format('%Y%m%d%H%M')
        !call da_output_nc(myrank, MPI_DA_GROUP,yst, yed, xst, xed, obs_num_2d, obs_num_3d, d_var_name, &
        !curr_time_str, da_data_mean, da_data_mean, spread_b, spread_a)

        data_from_svr(:, :, :, :) = data_to_svr(:, :, :, :)
        ! n_start = 0
        ! do i = 1, da_nvar
        !   debug_int = 0
        !   do iz = 1, da_var_lev(i)
        !     do iy = 1, ny
        !       do ix = 1, nx
        !         recv_nooverlap(debug_int+1:debug_int+mem_num) = da_data(1:mem_num,n_start+iz,iy,ix)
        !         debug_int = debug_int + mem_num
        !       end do
        !     end do
        !   end do
        !   n_start = n_start + da_var_lev(i)

        !   tname = trim(d_var_name(i))
        !   call AttrVect_importRAttr(DA_AV_N, &
        !   static_string(tname, len_trim(tname)), &
        !   recv_nooverlap)

        ! end do

        ! call Rearranger_rearrange(DA_AV_N, DA_AV, DA_Re_back)
        ! n_start = 0
        ! do i = 1, da_nvar
        !   tname = trim(d_var_name(i))
        !   call AttrVect_exportRAttr(DA_AV, &
        !   static_string(tname, len_trim(tname)), &
        !   recvdata, avsize)
        !   debug_int = 0
        !   do iz = 1, da_var_lev(i)
        !     do iy = lyst, lyed
        !       do ix = lxst, lxed
        !         da_data(1:mem_num,n_start+iz,iy,ix) = recvdata(debug_int+1:debug_int+mem_num)
        !         debug_int = debug_int + mem_num
        !       end do
        !     end do
        !   end do
        !   n_start = n_start + da_var_lev(i)
        ! end do

        call log_notice("nc_init_end")

        do ts = 1, da_time

            ens_start = 1

#if defined ATM_COUPLING
            if (ts == 1) then
                do groupid = 1, atm_ensemble_group
                    !print *, n_var, groupid
                    call MCT_Recv(DA_AV, R_DA2ATM(groupid))
                    !print *, mem_num_local

                    n_start = 1
                    do i = 1, n_var

                        !print *, trim_len(var_name_ordered(i))
                        tname = trim(var_name_ordered(i))

                        call log_notice(tname)

                        !print *, myrank, "len", len_trim(tname)
                        call AttrVect_exportRAttr(DA_AV, &
                                                  static_string(tname, len_trim(tname)), &
                                                  recvdata, ls)
                        !call AttrVect_exportRAttr(DA_AV, "u", recvdata, ls)

                        !da_data_t(lxst:lxed, lyst:lyed, :) = recvdata(1:ls)
                        !print *, ls, mem_num_local*(lxed-lxst+1)*(lyed-lyst+1)*var_lev(i)

                        !if (i == 1) then
                        !  open(12,file='test_out_'//to_str(myrank)//'.txt')
                        !end if

                        debug_int = 0
                        do iz = 1, var_lev(i)
                            do iy = lyst, lyed
                                do ix = lxst, lxed
                                    da_data_t(1:mem_num_local, ix, iy, iz) = recvdata(debug_int + 1:debug_int + mem_num_local)
                                    if (isnan(da_data_t(1, ix, iy, iz))) print *, rank, ix, iy, iz, "recv data nan"
                                    debug_int = debug_int + mem_num_local
                                    !if (i == 1) then
                                    !  write (12,*), iz, iy, ix, da_data_t(1,ix,iy,iz)
                                    !end if
                                end do
                            end do
                        end do
                        !if (i == 1) then
                        !  close(12)
                        !end if

                        ! da_data_t(1:mem_num, lxst:lxed, lyst:lyed, 1:var_lev(i)) = &
                        ! reshape(recvdata(1:ls), (/mem_num,lxed-lxst+1,lyed-lyst+1,var_lev(i)/))

                        ! (ens_num, lon_num, lat_num, n_2d + lev_num * n_3d)
                        ! transform to
                        !(ens_num, n_2d + lev_num * n_3d, lat_num, lon_num)
                        ! call log_notice(to_str(mem_num_local)//' '//to_str(mem_num))

                      call struct_atm2endnn(mem_num_local, var_lev(i), ny + halo2, nx + halo2, mem_num, n_max, ens_start, n_start, &
                                              da_data_t(:, :, :, :), data_middle(:, :, :, :))
                        !result_data(:, :, :, :) = data_middle(:, :, :, :)

                        n_start = n_start + var_lev(i)

                    end do

                    ens_start = ens_start + mem_num_local

                end do
                do iz = 1, n_max
                    do iy = 1, ny
                        do ix = 1, nx
                            if (iz == 1) then !ps -> ps
                                niz = iz
                            else if (iz >= 2 .and. iz <= 33) then ! pt(svr)
                                niz = iz + 64
                            else !u,v(svr)
                                niz = iz - 32
                            end if
                            data_to_svr(1:mem_num, iz, iy, ix) = data_middle(1:mem_num, niz, iy, ix)
                        end do
                    end do
                end do
            end if
#endif

            call log_notice("Cycle "//to_str(ts))

            ! gmcore[ens, lon_with_halo, lat_with_halo, lev]
            ! to
            ! LETKF [ens, lev, lat_with_halo, lon_with_halo] to svr
            ! ens = atm_ensemble_total, need to change, only 1 gmcore is running
            ! mem_num = atm_ensemble_total(also ensemble_num generated from svr)
            ! only one ensemble send to svr
            !open(12,file='out_'//to_str(myrank)//'.txt')
            ! [ps,u,v,pt] to [ps,pt,u,v]
            !close(12)
            ! t_send_data_sz = n_max  * ny * nx * t_mem_num
            ! send_data_sz = n_max * ny * nx * mem_num
            ! call MPI_Comm_rank(MPI_COMM_WORLD, global_rank, ierr)
            ! call MPI_Comm_size(MPI_DA_GROUP, da_size, ierr)

            ! data_info(9) = t_mem_num !atm_ensemble_total
            ! data_info(1) = t_mem_num
            ! data_info(2) = n_max
            ! data_info(3) = ny
            ! data_info(4) = nx
            ! data_info(5) = yst
            ! data_info(6) = yed
            ! data_info(7) = xst
            ! data_info(8) = xed
            ! data_info(10) = da_time

            ! call log_notice("send data_info to svr")
            !Send data_info
            ! do isvr = 1, svr_proc_num
            !  call log_notice("send data_info to svr")
            !  write(*,*) (global_rank + isvr)
            !  call MPI_Send(data_info, 10, MPI_INT, global_rank + isvr + 3, 0, MPI_COMM_WORLD, ierr)
            ! Send to svr
            ! end do

            !(mem,lev,lat,lon)
            !print *, "before letkf ", da_data(1,1,1,1), da_data(1,14,1,1), da_data(1,27,1,1)

            !print *, "before letkf", da_data(1,1,1,1)

            !result_data(:,:,:,:)=da_data(:,:,:,:)

            if (ts > 1) then

                n_start = 0
                do i = 1, da_nvar
                    do iz = 1, da_var_lev(i)
                        do iy = 1, ny
                            do ix = 1, nx
                 da_data(1:svr_ensemble, n_start + iz, iy, ix) = data_from_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix)
                            end do
                        end do
                    end do
                    n_start = n_start + da_var_lev(i)
                end do

                call AttrVect_zero(DA_AV_N, .true., .true.)

                mem_n = svr_ensemble/mem_num_local
                do mem_i = 1, mem_n
                    recv_nooverlap(:) = 0
                    mem_st = (mem_i - 1)*mem_num_local + 1
                    mem_ed = mem_st + mem_num_local - 1
                    ! gmcore[ens, lon_with_halo, lat_with_halo, lev]
                    ! letkf[ens, lev, lat, lon]
                    n_start = 0
                    do i = 1, da_nvar
                        tname = trim(d_var_name(i))
                        debug_int = 0
                        do iz = 1, da_var_lev(i)
                            do iy = 1, ny
                                do ix = 1, nx
                              recv_nooverlap(debug_int + 1:debug_int + mem_num_local) = da_data(mem_st:mem_ed, n_start + iz, iy, ix)
                                    debug_int = debug_int + mem_num_local
                                end do
                            end do
                        end do
                        n_start = n_start + da_var_lev(i)
                        call AttrVect_importRAttr(DA_AV_N, &
                                                  static_string(tname, len_trim(tname)), &
                                                  recv_nooverlap)
                    end do
                    call Rearranger_rearrange(DA_AV_N, DA_AV, DA_Re_back)
                    n_start = 0
                    do i = 1, da_nvar
                        tname = trim(d_var_name(i))
                        call AttrVect_exportRAttr(DA_AV, &
                                                  static_string(tname, len_trim(tname)), &
                                                  recvdata, ls)
                        debug_int = 0
                        do iz = 1, da_var_lev(i)
                            do iy = lyst, lyed
                                do ix = lxst, lxed
                                    da_data(mem_st:mem_ed, n_start + iz, iy, ix) = recvdata(debug_int + 1:debug_int + mem_num_local)
                                    debug_int = debug_int + mem_num_local
                                    if (isnan(da_data(mem_st, n_start + iz, iy, ix))) then
                                        call log_error("receive nan data from svr!")
                                    end if
                                end do
                            end do
                        end do
                        n_start = n_start + da_var_lev(i)
                    end do
                end do

            end if

            !debug
            ! obs_debug = 0
            ! do i = 1, svr_ensemble
            !   obs_debug = obs_debug + da_data(i,52+onepoint_z,onepoint_y,onepoint_x)
            ! end do
            ! obs_debug = obs_debug / svr_ensemble
            ! bg_sqr = 0
            ! do i = 1, svr_ensemble
            !   bg_sqr = bg_sqr + (da_data(i,52+onepoint_z,onepoint_y,onepoint_x) - obs_debug) * (da_data(i,52+onepoint_z,onepoint_y,onepoint_x) - obs_debug)
            ! end do
            ! bg_sqr = bg_sqr / svr_ensemble
            ! print *, "onepoint_debug bg ", obs_debug, bg_sqr

            print *, "before letkf ", da_data(1, 27, 1, 1), da_data(1, 40, 1, 1), da_data(1, 53, 1, 1)

            call run_da_parallel(da_nmax, ny, nx, ts - 1, da_data, result_data, spread_b, spread_a)

            !call run_da_parallel(da_nmax, ny, nx, ts, da_data, result_data, spread_b, spread_a)

            !do i = 1, svr_ensemble
            ! result_data(i,:,:,:) = da_data(i,:,:,:)
            !end do

            !debug
            ! obs_debug = 0
            ! do i = 1, svr_ensemble
            !   obs_debug = obs_debug + result_data(i,52+onepoint_z,onepoint_y,onepoint_x)
            ! end do
            ! obs_debug = obs_debug / svr_ensemble
            ! print *, "onepoint_debug an ", obs_debug

           print *, "after letkf ", result_data(1, 27, 1, 1), result_data(1, 40, 1, 1), result_data(1, 53, 1, 1), spread_b(27, 1, 1)

            data_to_svr(:, :, :, :) = data_from_svr(:, :, :, :)

            n_start = 0
            do i = 1, da_nvar
                do iz = 1, da_var_lev(i)
                    do iy = 1, ny
                        do ix = 1, nx
               data_to_svr(1:svr_ensemble, da_var_lev_start(i) + iz - 1, iy, ix) = result_data(1:svr_ensemble, n_start + iz, iy, ix)
                        end do
                    end do
                end do
                n_start = n_start + da_var_lev(i)
            end do

            debug_int = 0
            if (ai_use_python .or. .not. ai_share_process) then
                do mem_i = 1, svr_ensemble
                    do iy = 1, ny
                        do ix = 1, nx
                            do iz = 1, dnn_max
                                debug_int = debug_int + 1
                                py_data(debug_int) = data_to_svr(mem_i, iz, iy, ix)
                            end do
                        end do
                    end do
                end do

                print *, "before fengwu ", data_to_svr(1, 31, 1, 1), data_to_svr(1, 44, 1, 1), data_to_svr(1, 57, 1, 1)

                call AttrVect_importRAttr(DA_AV_PY, "val", py_data, py_size)

                !debug LETKF no fengwu
                call MCT_Send(DA_AV_PY, R_DA2PY)

                call log_notice("send to fengwu "//to_str(ts))

                call MCT_Recv(DA_AV_PY, R_DA2PY)

                call log_notice("recv from fengwu "//to_str(ts))

                call AttrVect_exportRAttr(DA_AV_PY, "val", py_data, ls)

                !(lev,lon,lat,mem)
                debug_int = 0
                do mem_i = 1, svr_ensemble
                    do iy = 1, ny
                        do ix = 1, nx
                            do iz = 1, dnn_max
                                debug_int = debug_int + 1
                                data_from_svr(mem_i, iz, iy, ix) = py_data(debug_int)
                            end do
                        end do
                    end do
                end do

                print *, "after fengwu ", data_from_svr(1, 31, 1, 1), data_from_svr(1, 44, 1, 1), data_from_svr(1, 57, 1, 1)
            end if
            ! svr to LETKF [ens, lev, lat_with_halo, lon_with_halo]
            ! call log_notice("recv from svr")
            ! [ps,pt,u,v] to [ps,u,v,pt]

            !result_data(:,:,:,:) = da_data(:,:,:,:)

            !print *, da_data(1, 1, 1, 1), result_data(1, 1, 1, 1)
            ! if (ts > 1) then
            !   result_data(:,:,:,:) = da_data(:,:,:,:)
            ! end if

            !close(12)
            !experiment 1
            !data_middle(1:mem_num,:,:,:) = result_data(1:mem_num,:,:,:)
            !call log_notice("run da parallel done!")

#if defined ATM_COUPLING
            ens_start = 1

            do groupid = 1, atm_ensemble_group
                n_start = 1

                do i = 1, n_var

                    da_data_t(:, :, :, :) = 0

                    call struct_endnn2atm(mem_num_local, var_lev(i), ny + halo2, nx + halo2, mem_num, n_max, ens_start, n_start, &
                                          data_middle(:, :, :, :), da_data_t(:, :, :, :))

                    !da_data_t(:, lxst:lxed, lyst:lyed, :) = 0

                    debug_int = 0
                    do iz = 1, var_lev(i)
                        do iy = lyst, lyed
                            do ix = lxst, lxed
                                recvdata(debug_int + 1:debug_int + mem_num_local) = da_data_t(1:mem_num_local, ix, iy, iz)
                                debug_int = debug_int + mem_num_local
                            end do
                        end do
                    end do

                    !recvdata(1:ls) = &
                    !reshape(da_data_t(1:mem_num, lxst:lxed, lyst:lyed, 1:var_lev(i)), (/ls/))
                    tname = trim(var_name_ordered(i))
                    call AttrVect_importRAttr(DA_AV, &
                                              static_string(tname, len_trim(tname)), &
                                              recvdata)

                    n_start = n_start + var_lev(i)

                end do

                ! call log_notice("before_rearrange_1")
                ! call Rearranger_rearrange(DA_AV, DA_AV_N, DA_Re, sum=.true.)
                ! call log_notice("rearrange_1_ccomplete")
                ! do i = 1, n_var

                !   !recvdata(1:ls) = &
                !   !reshape(da_data_t(1:mem_num, lxst:lxed, lyst:lyed, 1:var_lev(i)), (/ls/))
                !   tname = trim(var_name_ordered(i))
                !   call AttrVect_exportRAttr(DA_AV_N, &
                !   static_string(tname, len_trim(tname)), &
                !   recv_nooverlap, ls)

                !   ! do j = 1, ls
                !   !   recv_nooverlap(j) = recv_nooverlap(j) / area_count_no_overlap(j)
                !   ! end do

                !   call AttrVect_importRAttr(DA_AV_N, &
                !   static_string(tname, len_trim(tname)), &
                !   recv_nooverlap)

                ! end do
                ! call log_notice("before_rearrange_2")
                ! call Rearranger_rearrange(DA_AV_N, DA_AV, DA_Re_back)
                ! call log_notice("rearrange_2_ccomplete")

                if (ts == 1) then
                    call MCT_Send(DA_AV, R_DA2ATM(groupid))
                end if

                ens_start = ens_start + mem_num_local

            end do
#endif

            ! (ens_num, n_2d + lev_num * n_3d, lat_num, lon_num)
            do ix = 1, nx
                do iy = 1, ny
                    do iz = 1, da_nmax
                        da_data_mean(iz, iy, ix) = sum(da_data(1:mem_num, iz, iy, ix))/mem_num
                    end do
                end do
            end do
            do ix = 1, nx
                do iy = 1, ny
                    do iz = 1, da_nmax
                        result_data_mean(iz, iy, ix) = sum(result_data(1:mem_num, iz, iy, ix))/mem_num
                    end do
                end do
            end do

            curr_time = da_start_time + create_timedelta(seconds=ts*da_in_seconds)
            curr_time_str = curr_time%format('%Y%m%d%H%M')

            if (wr_checkpoint == 1 .and. mod(ts, checkpoint_freq) == 0) then

                call log_notice("write checkpoint "//curr_time_str)

                do mem_i = 1, mem_num
                    do iy = 1, ny
                        do ix = 1, nx
                            do iz = 1, dnn_max
                                py_data(debug_int + 1) = data_from_svr(mem_i, iz, iy, ix)
                                debug_int = debug_int + 1
                            end do
                        end do
                    end do
                end do
                call AttrVect_importRAttr(DA_AV_PY, "val", py_data)
                call Rearranger_rearrange(DA_AV_PY, NC_AV, R_DA2NC)

                call AttrVect_exportRAttr(NC_AV, "val", recv_ncdata, nc_size)

                do mem_i = 1, nc_mem
                    do iy = 1, num_lat
                        do ix = 1, num_lon
                            do iz = 1, dnn_max
                                nc_data(ix, iy, iz, mem_i) = recv_ncdata(debug_int + 1)
                                debug_int = debug_int + 1
                            end do
                        end do
                    end do
                end do

                if (nc_mem > 0) then
                    ens_id = 0 + (nc_memst - 1)*ens_step
                    lth = len_trim(checkpoint_path)
                    do i = 1, nc_mem
                        chk_data_paths(i) = checkpoint_path
                        chk_data_paths(i) (lth + 1:lth + 1) = to_str(checkpoint_fid)

                        write (s_id, "(i0)") ens_id
                        lens = len_trim(s_id)

                        chk_data_paths(i) (lth + 2:lth + 2) = '_'
                        chk_data_paths(i) (lth + 3:lth + 3 + lens - 1) = s_id
                        chk_data_paths(i) (lth + 3 + lens:lth + 3 + lens + 3) = '.bin'
                        ens_id = ens_id + ens_step
                        call log_notice("chk_path "//chk_data_paths(i))
                    end do

                    do i = 1, nc_mem

                        if (double_checkpoint == 0) then
                            da_size = 4*dnn_max*num_lon*num_lat
                            open (10, file=chk_data_paths(i), access='direct', form='unformatted', status='replace', recl=da_size)
                            temp_data(:, :, :) = nc_data(:, :, :, i)
                            write (10, rec=1) temp_data
                            close (10)
                        else
                            da_size = 8*dnn_max*num_lon*num_lat
                            open (10, file=chk_data_paths(i), access='direct', form='unformatted', status='replace', recl=da_size)
                            write (10, rec=1) nc_data(:, :, :, i)
                            close (10)
                        end if

                        !call fiona_start_input('i0', file_idx=i)

                        !is = 1; ie = num_lon
                        !js = 1; je = num_lat
                        !ks = 1; ke = num_lev
                        !nc_start = [is,js,ks]
                        !nc_count = [ie,je,ke]

                        !call fiona_input('i0', 'phs', nc_data(is:ie,js:je,1,i), start=nc_start, count=nc_count)
                        !call fiona_input('i0', 'pt' , nc_data(is:ie,js:je,65+ks:65+ke,i), start=nc_start, count=nc_count)
                        !call fiona_input('i0', 'u_Agrid', nc_data(is:ie,js:je,1+ks:1+ke,i), start=nc_start, count=nc_count)
                        !call fiona_input('i0', 'v_Agrid', nc_data(is:ie,js:je,33+ks:33+ke,i), start=nc_start, count=nc_count)
                        !call fiona_end_input('i0')

                    end do

            print *, "nc_write_data", myrank, nc_data(1, 10, 1, 1), nc_data(1, 11, 1, 1), nc_data(1, 12, 1, 1), nc_data(1, 13, 1, 1)

                    call log_notice("success write checkpoint "//to_str(checkpoint_fid)//" "//curr_time_str)
                end if
                checkpoint_fid = 1 - checkpoint_fid

            end if
            !call log_notice("nc read data end")

            !print *, "onepoint_data ", da_data_mean(13, 64, 1), result_data_mean(13, 64, 1)

            ! print *, "haha", result_data_mean(26,61,85)
            !print *, "haha", result_data_mean(2,61,85)
            ! print *, "haha", result_data_mean(72,61,85)
            curr_time = da_start_time + create_timedelta(seconds=(ts - 1)*da_in_seconds)
            curr_time_str = curr_time%format('%Y%m%d%H%M')

            !print *, 'curr time:', curr_time_str
            !print *,'var_name_ordered',var_name_ordered
            if (da_nc_enabled) then
                call mpi_barrier(MPI_DA_GROUP, ierr)
                call GPTLstart("NC Output")

                call da_output_nc(myrank, MPI_DA_GROUP, yst, yed, xst, xed, obs_num_2d, obs_num_3d, d_var_name, &
                                  curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)

                call mpi_barrier(MPI_DA_GROUP, ierr)
                call GPTLstop("NC Output")
                ! if (ts < 11) then
                !   if (mod(ts, 2) == 0) then
                !     call da_output_nc(myrank, MPI_DA_GROUP,yst, yed, xst, xed, obs_num_2d, obs_num_3d, d_var_name, &
                !     curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)
                !   end if
                ! end if
                ! if (ts > 10) then
                !   if (mod(ts, 4) == 0) then
                !     call da_output_nc(myrank, MPI_DA_GROUP,yst, yed, xst, xed, obs_num_2d, obs_num_3d, d_var_name, &
                !     curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)
                !   end if
                ! end if
            else
                !output to binary file
                debug_int = 0
                do j = 1, ny
                    do i = 1, nx
                        do k = 1, dnn_max
                            debug_int = debug_int + 1
                            if (k > (dnn_max - da_nmax)) then
                                bin_data(debug_int) = da_data_mean(k - (dnn_max - da_nmax), j, i)
                            end if
                        end do
                    end do
                end do
                call AttrVect_importRAttr(Av_Bin, "val", bin_data)
                call Rearranger_rearrange(Av_Bin, Av_Binout, R_Binout)
                if (myrank == 0) then
                    call AttrVect_exportRAttr(Av_Binout, "val", binout_data, ssz)
                    debug_int = 0
                    do j = 1, num_lat
                        do i = 1, num_lon
                            do k = 1, dnn_max
                                debug_int = debug_int + 1
                                temp_data(i, j, k) = binout_data(debug_int)
                            end do
                        end do
                    end do
                    bin_path = "axb_"//curr_time_str//".bin"
                    da_size = 4*dnn_max*num_lon*num_lat
                    open (10, file=bin_path, access='direct', form='unformatted', status='replace', recl=da_size)
                    write (10, rec=1) temp_data
                    close (10)
                end if

                debug_int = 0
                do j = 1, ny
                    do i = 1, nx
                        do k = 1, dnn_max
                            debug_int = debug_int + 1
                            if (k > (dnn_max - da_nmax)) then
                                bin_data(debug_int) = result_data_mean(k - (dnn_max - da_nmax), j, i)
                            end if
                        end do
                    end do
                end do
                call AttrVect_importRAttr(Av_Bin, "val", bin_data)
                call Rearranger_rearrange(Av_Bin, Av_Binout, R_Binout)
                if (myrank == 0) then
                    call AttrVect_exportRAttr(Av_Binout, "val", binout_data, ssz)
                    debug_int = 0
                    do j = 1, num_lat
                        do i = 1, num_lon
                            do k = 1, dnn_max
                                debug_int = debug_int + 1
                                temp_data(i, j, k) = binout_data(debug_int)
                            end do
                        end do
                    end do
                    bin_path = "axa_"//curr_time_str//".bin"
                    da_size = 4*dnn_max*num_lon*num_lat
                    open (10, file=bin_path, access='direct', form='unformatted', status='replace', recl=da_size)
                    write (10, rec=1) temp_data
                    close (10)
                end if

                !call da_output_redis(myrank, MPI_DA_GROUP,yst, yed, xst, xed, obs_num_2d, obs_num_3d, var_name_ordered, &
                ! curr_time_str, da_data_mean, result_data_mean, spread_b, spread_a)
            end if

            !print *, myid, "redis done!"

            ! open(51, FILE='test_da_'//to_str(myrank)//'.txt')
            ! write (51, *) myrank, ls, xst, xed, yst, yed
            ! close(51)

        end do

        call log_notice("Out da run")

        deallocate (da_data)
        !dallocate(da_data_t)
        deallocate (result_data)
        deallocate (da_data_mean)
        deallocate (result_data_mean)
        deallocate (var_name_ordered)
        deallocate (var_lev)
        deallocate (spread_b)
        deallocate (spread_a)
        deallocate (data_to_svr)
        deallocate (data_from_svr)

    end subroutine

    subroutine clean_da_coupler()

        implicit none
        integer :: groupid

#if defined ATM_COUPLING
        do groupid = 1, atm_ensemble_group
            call Router_clean(R_DA2ATM(groupid))
        end do
#endif
        deallocate (R_DA2ATM)
        !call Router_clean(R_DA2ATM)
        call Rearranger_clean(DA_Re_back)
        call AttrVect_clean(DA_AV)
        call AttrVect_clean(DA_AV_N)
        call GlobalSegMap_clean(DA_GSMap)
        call GlobalSegMap_clean(DA_N_GSMap)
        call MCTWorld_clean()

    end subroutine

#include "data_trans.F90"

! Fortran string
    function static_string(f_str, f_len)
        character(20), intent(in) :: f_str
        integer, intent(in) :: f_len
        character(len=f_len) static_string
        integer :: i
        character :: ts

        static_string = ""
        do i = 1, f_len
            ts = f_str(i:i)
            static_string(i:i) = ts
        end do
    end function static_string

end module da_coupler
