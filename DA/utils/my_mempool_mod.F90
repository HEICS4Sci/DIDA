module my_mempool_mod
  use iso_c_binding, only: c_int, c_int32_t, c_int64_t, c_size_t, c_ptr, c_null_ptr, c_associated, c_f_pointer
  implicit none
  private

  integer(c_int32_t), parameter, public :: MY_MEMPOOL_DDR = 0_c_int32_t
  integer(c_int32_t), parameter, public :: MY_MEMPOOL_HBM = 1_c_int32_t
  integer(c_int32_t), parameter, public :: MY_MEMPOOL_PAGE_4K = 0_c_int32_t
  integer(c_int32_t), parameter, public :: MY_MEMPOOL_PAGE_2M = 1_c_int32_t

  type, bind(C), public :: my_mempool_info_c_t
    integer(c_int32_t) :: mem_type
    integer(c_int32_t) :: page_type
    integer(c_int64_t) :: total_bytes
    integer(c_int64_t) :: used_bytes
    integer(c_int64_t) :: peak_used_bytes
    integer(c_int64_t) :: active_alloc_count
    integer(c_int64_t) :: total_alloc_count
    integer(c_int64_t) :: bump_used_bytes
    integer(c_int64_t) :: remaining_bytes
  end type my_mempool_info_c_t

  public :: my_mempool_create_c, my_mempool_malloc_c, my_mempool_free_c
  public :: my_mempool_query_c, my_mempool_destroy_c, my_mempool_is_active
  public :: my_mempool_create_from_env
  public :: my_mempool_alloc_real64_1d, my_mempool_alloc_real32_1d
  public :: my_mempool_alloc_real64_2d, my_mempool_alloc_real32_2d
  public :: my_mempool_alloc_int32_1d
  public :: my_mempool_get_type_name, my_mempool_get_page_name

  interface
    integer(c_int) function my_mempool_create_c(pool_handle, total_bytes, mem_type, page_type) bind(C, name='my_mempool_create_c')
      import c_int, c_int32_t, c_int64_t, c_ptr
      type(c_ptr) :: pool_handle
      integer(c_int64_t), value :: total_bytes
      integer(c_int32_t), value :: mem_type
      integer(c_int32_t), value :: page_type
    end function my_mempool_create_c

    type(c_ptr) function my_mempool_malloc_c(pool_handle, nbytes) bind(C, name='my_mempool_malloc_c')
      import c_ptr, c_int64_t
      type(c_ptr), value :: pool_handle
      integer(c_int64_t), value :: nbytes
    end function my_mempool_malloc_c

    integer(c_int) function my_mempool_free_c(pool_handle, ptr) bind(C, name='my_mempool_free_c')
      import c_int, c_ptr
      type(c_ptr), value :: pool_handle
      type(c_ptr), value :: ptr
    end function my_mempool_free_c

    integer(c_int) function my_mempool_query_c(pool_handle, out_info) bind(C, name='my_mempool_query_c')
      import c_int, c_ptr, my_mempool_info_c_t
      type(c_ptr), value :: pool_handle
      type(my_mempool_info_c_t) :: out_info
    end function my_mempool_query_c

    integer(c_int) function my_mempool_destroy_c(pool_handle) bind(C, name='my_mempool_destroy_c')
      import c_int, c_ptr
      type(c_ptr) :: pool_handle
    end function my_mempool_destroy_c

    integer(c_int) function my_mempool_is_active(pool_handle) bind(C, name='my_mempool_is_active')
      import c_int, c_ptr
      type(c_ptr), value :: pool_handle
    end function my_mempool_is_active
  end interface

contains

  function my_mempool_get_type_name(t) result(name)
    integer(c_int32_t), intent(in) :: t
    character(len=8) :: name
    if (t == MY_MEMPOOL_HBM) then
      name = 'HBM'
    else
      name = 'DDR'
    end if
  end function my_mempool_get_type_name

  function my_mempool_get_page_name(t) result(name)
    integer(c_int32_t), intent(in) :: t
    character(len=8) :: name
    if (t == MY_MEMPOOL_PAGE_2M) then
      name = '2m'
    else
      name = '4k'
    end if
  end function my_mempool_get_page_name

  subroutine my_mempool_create_from_env(env_name, mem_type, page_type, pool_handle, enabled, ierr)
    character(*), intent(in) :: env_name
    integer(c_int32_t), intent(in) :: mem_type, page_type
    type(c_ptr), intent(out) :: pool_handle
    logical, intent(out) :: enabled
    integer, intent(out) :: ierr
    character(len=128) :: sval
    integer :: slen, st, iv
    real(8) :: gb
    integer(c_int64_t) :: nbytes

    pool_handle = c_null_ptr
    enabled = .false.
    ierr = 0
    call get_environment_variable(env_name, sval, length=slen, status=st)
    if (st /= 0 .or. slen <= 0) return
    read (sval(1:slen), *, iostat=iv) gb
    if (iv /= 0) return
    if (gb <= 0.d0) return
    enabled = .true.
    nbytes = int(gb*1024.d0*1024.d0*1024.d0, c_int64_t)
    if (nbytes <= 0_c_int64_t) then
      ierr = -1
      return
    end if
    if (my_mempool_create_c(pool_handle, nbytes, mem_type, page_type) /= 0_c_int) then
      ierr = -1
    end if
  end subroutine my_mempool_create_from_env

  subroutine my_mempool_alloc_real64_1d(pool_handle, n, ptr, ierr)
    type(c_ptr), value, intent(in) :: pool_handle
    integer(c_size_t), intent(in) :: n
    real(8), pointer, intent(out) :: ptr(:)
    integer, intent(out) :: ierr
    type(c_ptr) :: raw
    integer(8) :: sh
    nullify(ptr)
    ierr = 1
    if (.not. c_associated(pool_handle)) return
    if (n <= 0_c_size_t) return
    raw = my_mempool_malloc_c(pool_handle, int(n*int(8, c_size_t), c_int64_t))
    if (.not. c_associated(raw)) return
    sh = int(n, kind=8)
    call c_f_pointer(raw, ptr, shape=[sh])
    ierr = 0
  end subroutine my_mempool_alloc_real64_1d

  subroutine my_mempool_alloc_real32_1d(pool_handle, n, ptr, ierr)
    type(c_ptr), value, intent(in) :: pool_handle
    integer(c_size_t), intent(in) :: n
    real(4), pointer, intent(out) :: ptr(:)
    integer, intent(out) :: ierr
    type(c_ptr) :: raw
    integer(8) :: sh
    nullify(ptr)
    ierr = 1
    if (.not. c_associated(pool_handle)) return
    if (n <= 0_c_size_t) return
    raw = my_mempool_malloc_c(pool_handle, int(n*int(4, c_size_t), c_int64_t))
    if (.not. c_associated(raw)) return
    sh = int(n, kind=8)
    call c_f_pointer(raw, ptr, shape=[sh])
    ierr = 0
  end subroutine my_mempool_alloc_real32_1d

  subroutine my_mempool_alloc_real64_2d(pool_handle, n1, n2, ptr, ierr)
    type(c_ptr), value, intent(in) :: pool_handle
    integer, intent(in) :: n1, n2
    real(8), pointer, intent(out) :: ptr(:, :)
    integer, intent(out) :: ierr
    type(c_ptr) :: raw
    integer(8) :: sh(2)
    integer(c_size_t) :: nelems
    nullify(ptr)
    ierr = 1
    if (.not. c_associated(pool_handle)) return
    if (n1 <= 0 .or. n2 <= 0) return
    nelems = int(n1, c_size_t)*int(n2, c_size_t)
    raw = my_mempool_malloc_c(pool_handle, int(nelems*int(8, c_size_t), c_int64_t))
    if (.not. c_associated(raw)) return
    sh = [int(n1, kind=8), int(n2, kind=8)]
    call c_f_pointer(raw, ptr, shape=sh)
    ierr = 0
  end subroutine my_mempool_alloc_real64_2d

  subroutine my_mempool_alloc_real32_2d(pool_handle, n1, n2, ptr, ierr)
    type(c_ptr), value, intent(in) :: pool_handle
    integer, intent(in) :: n1, n2
    real(4), pointer, intent(out) :: ptr(:, :)
    integer, intent(out) :: ierr
    type(c_ptr) :: raw
    integer(8) :: sh(2)
    integer(c_size_t) :: nelems
    nullify(ptr)
    ierr = 1
    if (.not. c_associated(pool_handle)) return
    if (n1 <= 0 .or. n2 <= 0) return
    nelems = int(n1, c_size_t)*int(n2, c_size_t)
    raw = my_mempool_malloc_c(pool_handle, int(nelems*int(4, c_size_t), c_int64_t))
    if (.not. c_associated(raw)) return
    sh = [int(n1, kind=8), int(n2, kind=8)]
    call c_f_pointer(raw, ptr, shape=sh)
    ierr = 0
  end subroutine my_mempool_alloc_real32_2d

  subroutine my_mempool_alloc_int32_1d(pool_handle, n, ptr, ierr)
    type(c_ptr), value, intent(in) :: pool_handle
    integer, intent(in) :: n
    integer(4), pointer, intent(out) :: ptr(:)
    integer, intent(out) :: ierr
    type(c_ptr) :: raw
    integer(8) :: sh
    nullify(ptr)
    ierr = 1
    if (.not. c_associated(pool_handle)) return
    if (n <= 0) return
    raw = my_mempool_malloc_c(pool_handle, int(int(n, c_size_t)*int(4, c_size_t), c_int64_t))
    if (.not. c_associated(raw)) return
    sh = int(n, kind=8)
    call c_f_pointer(raw, ptr, shape=[sh])
    ierr = 0
  end subroutine my_mempool_alloc_int32_1d

end module my_mempool_mod

