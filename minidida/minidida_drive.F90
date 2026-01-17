program minidida

    use mpi
    use string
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

    implicit none

    integer :: i, ierr
    integer :: global_size, global_rank
    integer :: letkf_c_ai_size, letkf_c_ai_rank
    integer :: letkf_size, letkf_rank
    integer :: global_group, letkf_c_ai_group, letkf_c_ai_comm, letkf_group, letkf_comm
    integer :: comm_cart
    integer :: range(3, 1)
    integer :: dims(2), coords(2)
    logical :: periods(2)
    integer :: num_lon, num_lat
    integer :: x_sec, x_res, y_sec, y_res
    integer :: xst, xed, yst, yed
    integer :: x_size, y_size
    integer :: nx, ny

    call MPI_INIT(ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, global_size, ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, global_rank, ierr)
    print *, "[DA] global_size="//to_str(global_size)//", global_rank="//to_str(global_rank)

    range(2, 1) = 128 ! 进程数
    range(1, 1) = 0
    range(2, 1) = range(2, 1) - 1
    range(3, 1) = 1

    print *, "[DA] start create group"
    call MPI_COMM_GROUP(MPI_COMM_WORLD, global_group, ierr)
    call MPI_GROUP_RANGE_INCL(global_group, 1, range, letkf_c_ai_group, ierr)
    call MPI_COMM_CREATE_GROUP(MPI_COMM_WORLD, letkf_c_ai_group, 0, letkf_c_ai_comm, ierr)
    print *, "[DA] end create group"

    call MPI_COMM_SIZE(letkf_c_ai_comm, letkf_c_ai_size, ierr)
    call MPI_COMM_RANK(letkf_c_ai_comm, letkf_c_ai_rank, ierr)
    print *, "[DA] letkf_c_ai_size="//to_str(letkf_c_ai_size)//", letkf_c_ai_rank="//to_str(letkf_c_ai_rank)

    ! print *, "[DA] start MPI_COMM_SPLIT"
    ! ! call MPI_COMM_SPLIT(letkf_c_ai_comm, 0, 0, letkf_comm, ierr)
    ! call MPI_COMM_SPLIT(letkf_c_ai_comm, 0, letkf_c_ai_rank, letkf_comm, ierr)
    ! print *, "[DA] end MPI_COMM_SPLIT"

    ! call MPI_COMM_SIZE(letkf_comm, letkf_size, ierr)
    ! call MPI_COMM_RANK(letkf_comm, letkf_rank, ierr)
    ! print *, "[DA] letkf_size="//to_str(letkf_size)//", letkf_rank="//to_str(letkf_rank)

    print *, "[DA] Start DIDA Program!"

    print *, "[DA] begin mct init"
    ! TODO: letkf_c_ai_comm should be letkf_comm
    call MCTWorld_init(2, MPI_COMM_WORLD, letkf_c_ai_comm, 1)
    print *, "[DA] end mct init"

    letkf_size = letkf_c_ai_size
    letkf_rank = letkf_c_ai_rank
    letkf_group = letkf_c_ai_group
    letkf_comm = letkf_c_ai_comm

    print *, "[DA] start MPI_Cart_create"
    call MPI_Dims_create(letkf_size, 2, dims, ierr)
    call MPI_Cart_create(letkf_comm, 2, dims, periods, .false., comm_cart, ierr)
    call MPI_Comm_rank(comm_cart, letkf_rank, ierr)
    call MPI_Cart_coords(comm_cart, letkf_rank, 2, coords, ierr)
    print *, "[DA] end MPI_Cart_create"

    num_lon = 1440
    num_lat = 721
    num_lev = 13
    da_halo = 3
    halo2 = da_halo*2
    mem_num = 16

    x_sec = num_lon/dims(1)
    x_res = mod(num_lon, dims(1))
    y_sec = num_lat/dims(2)
    y_res = mod(num_lat, dims(2))
    x_size = xed - xst
    y_size = yed - yst

    if (coords(1) < x_res) then
        xst = coords(1)*(x_sec + 1) + 1
        xed = xst + x_sec
    else
        xst = coords(1)*x_sec + x_res + 1
        xed = xst + x_sec - 1
    end if

    if (coords(2) < y_res) then
        yst = coords(2)*(y_sec + 1) + 1
        yed = yst + y_sec
    else
        yst = coords(2)*y_sec + y_res + 1
        yed = yst + y_sec - 1
    end if

    nx = xed - xst + 1
    ny = yed - yst + 1

    write (*, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') &
        'MPI dims = (', dims(1), ',', dims(2), '), Rank = ', rank, ', coords = (', &
        coords(1), ',', coords(2), '), lon_range = [', xst, ',', xed, '], lat_range = [', yst, ',', yed, ']'

    ylength_max = yed - yst + 1 + halo2
    allocate (start_t(num_lev*ylength_max*3))
    allocate (length_t(num_lev*ylength_max*3))

    gnum = num_lev*num_lat*num_lon*mem_num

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

    print *, "[DA] start GlobalSegMap_init"
    call GlobalSegMap_init(DA_GSMap, start, length, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)
    print *, "[DA] end GlobalSegMap_init"

    deallocate (start)
    deallocate (length)

    call MPI_Finalize(ierr)
    print *, "[DA] end DIDA Program!"

!     subroutine init_da_coupler(MPI_DA_GROUP)

!         implicit none
!         integer, intent(in) :: MPI_DA_GROUP
!         integer :: i, j, k, mem_num, mem_num_local, ij
!         integer :: ierr
!         integer :: halo2
!         integer*8 :: py_gnum, gnum
!         integer :: ylength_max
!         integer :: groupid
!         integer, allocatable, dimension(:) :: var_lev
!         character(len=20), dimension(10) :: var_name
!         character(len=20), allocatable, dimension(:) :: var_name_ordered
!         integer :: n_var, n_max, obs_num_2d, obs_num_3d, da_nmax

!         call log_notice("da_coupler init "//to_str(DA_Id)//" "//to_str(xst)//" "//to_str(xed)//" "//to_str(yst)//" "//to_str(yed))

!         call MPI_Comm_rank(MPI_DA_GROUP, myid, ierr)

!         halo2 = da_halo*2

!         call log_notice("[DA] begin mct init")
!         call MCTWorld_init(ncomps, MPI_COMM_WORLD, MPI_DA_GROUP, DA_Id)
!         call log_notice("[DA] end mct init")

!         ylength_max = yed - yst + 1 + halo2
!         allocate (start_t(num_lev*ylength_max*3))
!         allocate (length_t(num_lev*ylength_max*3))

!         mem_num = svr_ensemble
!         mem_num_local = svr_ensemble

! #if defined ATM_COUPLING
!         mem_num = atm_ensemble_total
!         mem_num_local = atm_ensemble_total/atm_ensemble_group
! #endif

!         gnum = num_lev*num_lat*num_lon*mem_num_local

!         ij = 0
!         if (xst - da_halo >= 1 .and. xed + da_halo <= num_lon) then
!             do j = 1, num_lev
!                 do i = yst - da_halo, yed + da_halo
!                     if (i >= 1 .and. i <= num_lat) then
!                         ij = ij + 1
!                         length_t(ij) = (xed - xst + 1 + halo2)*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, xst - da_halo, num_lat, num_lon)*mem_num_local + 1
!                     end if
!                 end do
!             end do
!         end if
!         if (xst - da_halo < 1 .and. xed + da_halo <= num_lon) then
!             do j = 1, num_lev
!                 do i = yst - da_halo, yed + da_halo
!                     if (i >= 1 .and. i <= num_lat) then
!                         ij = ij + 1
!                         length_t(ij) = da_halo*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, num_lon - da_halo + 1, num_lat, num_lon)*mem_num_local + 1
!                         ij = ij + 1
!                         length_t(ij) = (xed - xst + 1 + da_halo)*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
!                     end if
!                 end do
!             end do
!         end if
!         if (xed + da_halo > num_lon .and. xst - da_halo >= 1) then
!             do j = 1, num_lev
!                 do i = yst - da_halo, yed + da_halo
!                     if (i >= 1 .and. i <= num_lat) then
!                         ij = ij + 1
!                         length_t(ij) = (xed - xst + 1 + da_halo)*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, xst - da_halo, num_lat, num_lon)*mem_num_local + 1
!                         ij = ij + 1
!                         length_t(ij) = da_halo*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, 1, num_lat, num_lon)*mem_num_local + 1
!                     end if
!                 end do
!             end do
!         end if
!         if (xst - da_halo < 1 .and. xed + da_halo > num_lon) then
!             do j = 1, num_lev
!                 do i = yst - da_halo, yed + da_halo
!                     if (i >= 1 .and. i <= num_lat) then
!                         ij = ij + 1
!                         length_t(ij) = da_halo*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, num_lon - da_halo + 1, num_lat, num_lon)*mem_num_local + 1
!                         ij = ij + 1
!                         length_t(ij) = (xed - xst + 1)*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
!                         ij = ij + 1
!                         length_t(ij) = da_halo*mem_num_local
!                         start_t(ij) = 1
!                         start_t(ij) = start_t(ij)*INDEX(j, i, 1, num_lat, num_lon)*mem_num_local + 1
!                     end if
!                 end do
!             end do
!         end if

!         allocate (start(ij))
!         allocate (length(ij))
!         start(1:ij) = start_t(1:ij)
!         length(1:ij) = length_t(1:ij)

!         call log_notice("before map_init")

!         call GlobalSegMap_init(DA_GSMap, start, length, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)
!         ! if (myid == 0) then
!         !   ! do i = 1, ij
!         !   !   print *, "Seg1Debug ", start(i), length(i)
!         !   ! end do
!         ! end if

!         deallocate (start)
!         deallocate (length)
!         call log_notice("segmap1 init")

!         ij = 0
!         do j = 1, num_lev
!             do i = yst, yed
!                 ij = ij + 1
!                 length_t(ij) = (xed - xst + 1)*mem_num_local
!                 start_t(ij) = 1
!                 start_t(ij) = start_t(ij)*INDEX(j, i, xst, num_lat, num_lon)*mem_num_local + 1
!             end do
!         end do

!         allocate (start_n(ij))
!         allocate (length_n(ij))
!         start_n(1:ij) = start_t(1:ij)
!         length_n(1:ij) = length_t(1:ij)
!         call GlobalSegMap_init(DA_N_GSMap, start_n, length_n, 0, MPI_DA_GROUP, DA_Id, gsize=gnum)
!         call log_notice("segmap2 init "//to_str(gnum))
!         if (myid == 0) then
!             ! do i = 1, ij
!             !   print *, "Seg2Debug ", start_n(i), length_n(i)
!             ! end do
!         end if

!         !call Rearranger_init(DA_GSMap, DA_N_GSMAP, MPI_DA_GROUP, DA_Re)
!         call log_notice("rearranger1 init")
!         call Rearranger_init(DA_N_GSMAP, DA_GSMap, MPI_DA_GROUP, DA_Re_back)
!         call log_notice("rearranger2 init")

!         deallocate (start_t)
!         deallocate (length_t)
!         deallocate (start_n)
!         deallocate (length_n)

!         avsize = GlobalSegMap_lsize(DA_GSMap, MPI_DA_GROUP)
!         av_nsize = GlobalSegMap_lsize(DA_N_GSMAP, MPI_DA_GROUP)

!         !print *, da_var_name

!         call AttrVect_init(DA_AV, rList=dnn_var_name, lsize=avsize)
!         call AttrVect_init(DA_AV_N, rList=dnn_var_name, lsize=av_nsize)

!         !print *, da_var_name

! #if defined ATM_COUPLING
!         allocate (R_DA2ATM(1:atm_ensemble_group))
!         do groupid = 1, atm_ensemble_group
!             call Router_init(atm_subid(groupid), DA_GSMap, MPI_DA_GROUP, R_DA2ATM(groupid))
!         end do
! #endif

!         call log_notice("router init "//to_str(gnum))

!         call stringsplit(dnn_var_name, ':', 20, var_name, n_var)
!         allocate (var_lev(n_var))
!         n_max = 0
!         da_nmax = 0
!         do i = 1, n_var
!             var_lev(i) = dnn_var_lev(i)
!             n_max = n_max + var_lev(i)
!             if (is_da_var(i) == 1) then
!                 da_nmax = da_nmax + var_lev(i)
!             end if
!         end do

!         !nc2da
!         !lev,lon,lat,mem
!         call log_notice("start ncinit")
!         nc_sec = svr_ensemble/da_group
!         nc_res = mod(svr_ensemble, da_group)
!         if (myid < nc_res) then
!             nc_memst = nc_sec*myid + myid + 1
!             nc_memed = nc_memst + nc_sec
!         else
!             nc_memst = nc_sec*myid + nc_res + 1
!             nc_memed = nc_memst + nc_sec - 1
!         end if
!         nc_mem = nc_memed - nc_memst + 1

!         py_gnum = 1
!         py_gnum = py_gnum*num_lon*num_lat*n_max*mem_num

!         allocate (start_t(1))
!         allocate (length_t(1))
!         start_t(1) = 1
!         start_t(1) = start_t(1)*(nc_memst - 1)*num_lat*num_lon*n_max + 1
!         length_t(1) = nc_mem*num_lon*num_lat*n_max
!         call GlobalSegMap_init(NC_MAP, start_t, length_t, 0, MPI_DA_GROUP, DA_Id, gsize=py_gnum)

!         call log_notice("start_init_f2py "//to_str(nc_mem)//" "//to_str(n_max))

!         !lev,lon,lat,mem
!         allocate (py_start(mem_num*(yed - yst + 1)))
!         allocate (length_n(mem_num*(yed - yst + 1)))
!         ij = 0
!         do i = 1, mem_num
!             do j = yst, yed
!                 ij = ij + 1
!                 length_n(ij) = (xed - xst + 1)*n_max
!                 py_start(ij) = 1
!                 py_start(ij) = (py_start(ij)*(i - 1)*num_lon*num_lat + (j - 1)*num_lon + xst - 1)*n_max + 1
!             end do
!         end do
!         call GlobalSegMap_init(DA_PY_MAP, py_start, length_n, 0, MPI_DA_GROUP, DA_Id, gsize=py_gnum)
!         py_size = GlobalSegMap_lsize(DA_PY_MAP, MPI_DA_GROUP)
!         call AttrVect_init(DA_AV_PY, rList="val", lsize=py_size)

!         call log_notice("DA2CNN map init "//to_str(py_gnum)//" "//to_str(py_start(ij)))

!         nc_size = GlobalSegMap_lsize(NC_MAP, MPI_DA_GROUP)
!         call AttrVect_init(NC_AV, rList="val", lsize=nc_size)

!         call Rearranger_init(NC_MAP, DA_PY_MAP, MPI_DA_GROUP, R_NC2DA)
!         if (da_nc_enabled) then
!             call Rearranger_init(DA_PY_MAP, NC_MAP, MPI_DA_GROUP, R_DA2NC)
!         end if

!         deallocate (start_t)
!         deallocate (length_t)
!         deallocate (py_start)
!         deallocate (length_n)

!         call log_notice("nc_size "//to_str(nc_size)//" "//to_str(py_size))
!         if (ai_use_python) then
!             call Router_init_py(DA_Id + 1, DA_PY_MAP, MPI_DA_GROUP, R_DA2PY)
!             !in this case only one router
!             !call Router_init_py(DA_Id+1,DA_PY_MAP,MPI_DA_GROUP,R_PY2DA)
!             call log_notice("DA2CNN router init "//to_str(R_DA2PY%locsize(1)))
!         else if (.not. ai_share_process) then
!             call Router_init_py(CNN_Id, DA_PY_MAP, MPI_DA_GROUP, R_DA2PY)
!         end if

!         allocate (bin_start(yed - yst + 1))
!         allocate (bin_length(yed - yst + 1))
!         ij = 0
!         do i = yst, yed
!             ij = ij + 1
!             bin_start(ij) = (i - 1)*num_lon*n_max + (xst - 1)*n_max + 1
!             bin_length(ij) = (xed - xst + 1)*n_max
!         end do
!         call GlobalSegMap_init(Bin_Map, bin_start, bin_length, 0, MPI_DA_GROUP, DA_Id, gsize=num_lat*num_lon*n_max)

!         allocate (bin_sum_st(1))
!         allocate (bin_sum_ln(1))
!         bin_sum_st(1) = 1
!         if (myid == 0) then
!             bin_sum_ln(1) = num_lon*num_lat*n_max
!         else
!             bin_sum_ln(1) = 0
!         end if
!         call GlobalSegMap_init(Binout_Map, bin_sum_st, bin_sum_ln, 0, MPI_DA_GROUP, DA_Id, gsize=num_lat*num_lon*n_max)
!         call Rearranger_init(Bin_Map, Binout_Map, MPI_DA_GROUP, R_Binout)
!         call AttrVect_init(Av_Bin, rList="val", lsize=n_max*(yed - yst + 1)*(xed - xst + 1))
!         call AttrVect_init(Av_Binout, rList="val", lsize=bin_sum_ln(1))

!         deallocate (bin_start)
!         deallocate (bin_length)

!         call log_notice("Da Output Rearrange init ")

!     end subroutine

END program
