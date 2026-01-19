program minidida
    use mpi
    use string
    use m_MCTWorld, only: MCTWorld_init => init

    implicit none

    integer :: narg
    character(len=256) :: arg
    integer :: stat
    integer :: num_proc_da

    integer :: ierr
    integer :: global_size, global_rank
    integer :: letkf_c_ai_size, letkf_c_ai_rank
    integer :: letkf_size, letkf_rank
    integer :: global_group, letkf_c_ai_group, letkf_c_ai_comm, letkf_comm
    integer :: comm_cart
    integer :: range(3, 1)
    integer :: dims(2), coords(2)
    logical :: periods(2)



    narg = command_argument_count()
    if (narg < 1) then
        print *, "[DA][ERROR] Missing command-line argument: letkf process count"
        print *, "Usage: mpirun -n <N> ./minidida <letkf_size>"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    end if

    call get_command_argument(1, arg, status=stat)
    if (stat /= 0) then
        print *, "[DA][ERROR] Failed to get argument 1"
        call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
    end if

    read(arg, *, iostat=stat) num_proc_da
    if (stat /= 0 .or. num_proc_da <= 0) then
        print *, "[DA][ERROR] Invalid num_proc_da:", trim(arg)
        call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
    end if

    print *, "[DA] receive num_proc_da="//to_str(num_proc_da)
    
    call MPI_INIT(ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, global_size, ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, global_rank, ierr)
    print *, "[DA] global_size="//to_str(global_size)//", global_rank="//to_str(global_rank)

    range(1, 1) = 0
    range(2, 1) = num_proc_da -1 ! 进程数
    range(3, 1) = 1

    print *, "[DA] start create group"
    call MPI_COMM_GROUP(MPI_COMM_WORLD, global_group, ierr)
    call MPI_GROUP_RANGE_INCL(global_group, 1, range, letkf_c_ai_group, ierr)
    call MPI_COMM_CREATE_GROUP(MPI_COMM_WORLD, letkf_c_ai_group, 0, letkf_c_ai_comm, ierr)
    print *, "[DA] end create group"

    call MPI_COMM_SIZE(letkf_c_ai_comm, letkf_c_ai_size, ierr)
    call MPI_COMM_RANK(letkf_c_ai_comm, letkf_c_ai_rank, ierr)
    print *, "[DA] letkf_c_ai_size="//to_str(letkf_c_ai_size)//", letkf_c_ai_rank="//to_str(letkf_c_ai_rank)

    print *, "[DA] start MPI_COMM_SPLIT"
    call MPI_COMM_SPLIT(letkf_c_ai_comm, 0, letkf_c_ai_rank, letkf_comm, ierr)
    print *, "[DA] end MPI_COMM_SPLIT"

    call MPI_COMM_SIZE(letkf_comm, letkf_size, ierr)
    call MPI_COMM_RANK(letkf_comm, letkf_rank, ierr)
    print *, "[DA] letkf_size="//to_str(letkf_size)//", letkf_rank="//to_str(letkf_rank)

    print *, "[DA] start MPI_Cart_create"
    periods = (/.false., .false./)
    call MPI_Dims_create(letkf_size, 2, dims, ierr)
    call MPI_Cart_create(letkf_comm, 2, dims, periods, .false., comm_cart, ierr)
    call MPI_Comm_rank(comm_cart, letkf_rank, ierr)
    call MPI_Cart_coords(comm_cart, letkf_rank, 2, coords, ierr)
    print *, "[DA] end MPI_Cart_create"

    print *, "[DA] begin mct init"
    call MCTWorld_init(2, MPI_COMM_WORLD, letkf_comm, 1)
    print *, "[DA] end mct init"
    
    call MPI_Finalize(ierr)
    print *, "[DA] end DIDA Program!"
END program
