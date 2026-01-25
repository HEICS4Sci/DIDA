#include "../../../prec_config.inc"

module cnn_coupler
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
    implicit none

    integer :: cnn_rk, cnn_group, cnn_halo
    integer :: lon_st, lon_ed, lat_st, lat_ed, mem_st, mem_ed, lev_max
    integer :: lon_sec, lon_res, lat_sec, lat_res, mem_sec, mem_res
    type(GlobalSegMap)   :: CNN_Map
    type(AttrVect) :: CNN_AV
    type(Router) :: R_CNN2DA
    integer :: cnn_lsize, n_mem
    integer :: nlon, nlat

    interface
        subroutine cnn_c_init(dir, index_st, index_len, my_ens, my_lev, my_lat, my_lon) bind(c, name='ModuleCnnInit')
            use iso_c_binding
            ! character(c_char) :: dir(*)
            character(c_char) :: dir(1000)
            integer(c_int), intent(in) :: index_st, index_len, my_ens, my_lev, my_lat, my_lon
        end subroutine

        subroutine cnn_c_predict(my_ens, my_lev, my_lat, my_lon, my_index, input_val, output_val, rk) &
            bind(c, name='ModuleCnnPredict')
            use iso_c_binding
            integer(c_int), intent(in) :: my_ens, my_lev, my_lat, my_lon, my_index
            type(c_ptr), value :: input_val, output_val
            integer(c_int), intent(in) :: rk
        end subroutine

        subroutine cnn_c_destroy() bind(c, name='ModuleCnnDestroy')
            use iso_c_binding
        end subroutine

    end interface

contains

    subroutine cnn_init(MPI_CNN_GROUP)
        integer, intent(in) :: MPI_CNN_GROUP
        integer :: ierrs
        integer :: comm_cart
        integer :: dims(3), coords(3)
        logical :: periods(3)
        integer :: lrank
        integer, allocatable, dimension(:) :: length_t
        integer*8, allocatable, dimension(:) :: start_t
        character(len=20), dimension(10) :: var_name
        integer :: n_var, n_max, obs_num_2d, obs_num_3d
        character(len=20), allocatable, dimension(:) :: var_name_ordered
        integer :: i, j, k, ij
        integer*8 :: cnn_gsize
        integer, allocatable, dimension(:) :: var_lev

        call MPI_Comm_rank(MPI_CNN_GROUP, cnn_rk, ierrs)
        call MPI_Comm_size(MPI_CNN_GROUP, cnn_group, ierrs)

        mem_sec = svr_ensemble/cnn_group
        mem_res = mod(svr_ensemble, cnn_group)

        if (cnn_rk < mem_res) then
            mem_st = cnn_rk*(mem_sec + 1) + 1
            mem_ed = mem_st + mem_sec
        else
            mem_st = cnn_rk*mem_sec + mem_res + 1
            mem_ed = mem_st + mem_sec - 1
        end if

        lon_st = 1
        lon_ed = num_lon
        lat_st = 1
        lat_ed = num_lat
        nlon = lon_ed - lon_st + 1
        nlat = lat_ed - lat_st + 1
        n_mem = mem_ed - mem_st + 1
        cnn_halo = 0

        call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
        allocate (var_lev(n_var))
        n_max = 0
        do i = 1, n_var
            var_lev(i) = dnn_var_lev(i)
            n_max = n_max + var_lev(i)
        end do
        lev_max = n_max

        call log_notice("cnn init begin "//to_str(mem_st)//" "//to_str(mem_ed))
        call log_notice("cnn range "//to_str(lon_st)//" "//to_str(lon_ed)//" "//to_str(lat_st)//" "//to_str(lat_ed))
        call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_CNN_GROUP, CNN_Id)

        ![lev,lon,lat,mem]
        allocate (start_t(1))
        allocate (length_t(1))
        start_t(1) = 1
        start_t(1) = start_t(1)*(mem_st - 1)*num_lat*num_lon*n_max + 1
        length_t(1) = n_mem*num_lon*num_lat*n_max
        cnn_gsize = 1
        cnn_gsize = cnn_gsize*n_max*num_lat*num_lon*svr_ensemble
        call GlobalSegMap_init(CNN_Map, start_t, length_t, 0, MPI_CNN_GROUP, CNN_Id, gsize=cnn_gsize)
        cnn_lsize = GlobalSegMap_lsize(CNN_Map, MPI_CNN_GROUP)
        call AttrVect_init(CNN_AV, rList="val", lsize=cnn_lsize)

        call Router_init_py(DA_Id, CNN_Map, MPI_CNN_GROUP, R_CNN2DA)

        call log_notice("cnn_mct_init_end")

        print *, "cnn_c_init called with path: ", trim(ai_parameter_path)
        call cnn_c_init(trim(ai_parameter_path), mem_st, n_mem, 1, n_max, num_lat, num_lon)
        call log_notice("cnn_c_init_end")

        deallocate (start_t)
        deallocate (length_t)

    end subroutine cnn_init

    subroutine cnn_run(MPI_CNN_GROUP)
        use datetime
        use coupler_config, only: da_start_time_array => da_start_time, end_time_array => end_time, &
                                  da_in_seconds

        integer, intent(in) :: MPI_CNN_GROUP
        integer :: da_time
        type(datetime_type) da_start_time
        type(datetime_type) end_time
        type(timedelta_type) delta_time
        integer :: ts, ix, iy, iz, mem_i, niz, n_max
        axb_type, dimension(:), pointer :: recvdata
        integer :: lxst, lxed, lyst, lyed
        integer :: m_st, m_ed
        integer :: debug_int
        xb_type, allocatable, dimension(:, :, :, :) :: data_in
        xb_type, allocatable, dimension(:, :, :, :) :: data_out
        real(4), allocatable, dimension(:, :, :) :: data_in_tmp, data_out_tmp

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

        allocate (recvdata(cnn_lsize))

        lxst = lon_st
        lxed = lon_ed
        lyst = lat_st
        lyed = lat_ed
        if (lat_st == 1) then
            lyst = lat_st
        end if
        if (lat_ed == num_lat) then
            lyed = lat_ed
        end if

        n_max = lev_max

        allocate (data_in(num_lon, num_lat, n_max, n_mem))
        allocate (data_out(num_lon, num_lat, n_max, n_mem))
        allocate (data_in_tmp(num_lon, num_lat, n_max))
        allocate (data_out_tmp(num_lon, num_lat, n_max))

        call log_notice("cnn run begin "//to_str(lxst)//" "//to_str(lxed)//" "//to_str(lyst)//" "//to_str(lyed)//" "//to_str(n_max))

        do ts = 1, da_time

            call MCT_Recv(CNN_AV, R_CNN2DA)
            call AttrVect_exportRAttr(CNN_AV, "val", recvdata)

            ![lev,lon,lat,mem]
            debug_int = 0
            do mem_i = 1, n_mem
                do iy = 1, num_lat
                    do ix = 1, num_lon
                        do iz = 1, n_max
                            data_in(ix, iy, iz, mem_i) = recvdata(debug_int + 1)
                            debug_int = debug_int + 1
                        end do
                    end do
                end do
            end do

            call log_notice("before cnn_predict")
            do ix = 1, n_mem
                data_in_tmp(:, :, :) = data_in(:, :, :, ix)
                print *, "cnn_c_predict disabled"
                ! call cnn_predict(data_in_tmp, data_out_tmp, ix, cnn_rk)
                data_out(:, :, :, ix) = data_out_tmp(:, :, :)
            end do

            call log_notice("after cnn_predict")
            debug_int = 0
            ![lev,lon,lat,mem]
            do mem_i = 1, n_mem
                do iy = 1, num_lat
                    do ix = 1, num_lon
                        do iz = 1, n_max
                            recvdata(debug_int + 1) = data_out(ix, iy, iz, mem_i)
                            debug_int = debug_int + 1
                        end do
                    end do
                end do
            end do

            call AttrVect_importRAttr(CNN_AV, "val", recvdata)
            call MCT_Send(CNN_AV, R_CNN2DA)
        end do
        deallocate (recvdata)

    end subroutine cnn_run

    ! subroutine cnn_predict(input_buf, output_buf, indx, rk)

    !     type(*), target :: input_buf(*), output_buf(*)
    !     integer, intent(in) :: indx, rk
    !     call cnn_c_predict(1, lev_max, num_lat, num_lon, indx, c_loc(input_buf), c_loc(output_buf), rk)

    ! end subroutine

    subroutine cnn_final()
        call Router_clean(R_CNN2DA)
        call AttrVect_clean(CNN_AV)
        call GlobalSegMap_clean(CNN_Map)
        call MCTWorld_clean()
        ! CNN_destroy_C_kernel
        call cnn_c_destroy()
    end subroutine cnn_final

end module cnn_coupler
