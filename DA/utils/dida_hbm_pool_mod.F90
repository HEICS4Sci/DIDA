! 大页内存池 Fortran 封装（iso_c_binding），与 dida_hbm_pool.c 对应；默认不在业务中调用。
module dida_hbm_pool_mod
  use iso_c_binding, only: c_int, c_size_t, c_ptr, c_null_ptr, c_associated, c_f_pointer
  implicit none
  private

  public :: dida_hbm_pool_init_from_env
  public :: dida_hbm_pool_active
  public :: dida_hbm_pool_reset
  public :: dida_hbm_pool_destroy
  public :: dida_hbm_pool_alloc
  public :: dida_hbm_pool_get_stats
  public :: dida_hbm_pool_alloc_real64_1d
  public :: dida_hbm_pool_alloc_real32_1d
  public :: dida_hbm_pool_alloc_real64_2d
  public :: dida_hbm_pool_alloc_real32_2d
  public :: dida_hbm_pool_alloc_int32_1d

  integer(c_int), parameter, public :: DIDA_HBM_INIT_OK = 0
  integer(c_int), parameter, public :: DIDA_HBM_INIT_SKIP = 1
  integer(c_int), parameter, public :: DIDA_HBM_INIT_ERR = -1

  interface
    function dida_hbm_pool_init_from_env() bind(C, name='dida_hbm_pool_init_from_env')
      import c_int
      integer(c_int) :: dida_hbm_pool_init_from_env
    end function dida_hbm_pool_init_from_env

    function dida_hbm_pool_active() bind(C, name='dida_hbm_pool_active')
      import c_int
      integer(c_int) :: dida_hbm_pool_active
    end function dida_hbm_pool_active

    subroutine dida_hbm_pool_reset() bind(C, name='dida_hbm_pool_reset')
    end subroutine dida_hbm_pool_reset

    subroutine dida_hbm_pool_destroy() bind(C, name='dida_hbm_pool_destroy')
    end subroutine dida_hbm_pool_destroy

    function dida_hbm_pool_alloc(nbytes, align) bind(C, name='dida_hbm_pool_alloc')
      import c_size_t, c_ptr
      integer(c_size_t), value :: nbytes, align
      type(c_ptr) :: dida_hbm_pool_alloc
    end function dida_hbm_pool_alloc

    subroutine dida_hbm_pool_get_stats(used, capacity, peak, n_allocs) &
        bind(C, name='dida_hbm_pool_get_stats')
      import c_size_t
      integer(c_size_t), intent(out) :: used, capacity, peak, n_allocs
    end subroutine dida_hbm_pool_get_stats
  end interface

contains

  !> 分配 n 个 double，align 默认 64；失败时 ptr 不关联且 ierr/=0
  subroutine dida_hbm_pool_alloc_real64_1d(n, ptr, ierr, align)
    integer(c_size_t), intent(in) :: n
    real(8), pointer, intent(out) :: ptr(:)
    integer, intent(out) :: ierr
    integer(c_size_t), intent(in), optional :: align
    integer(c_size_t) :: nb, al
    integer(8) :: sh
    type(c_ptr) :: raw

    nullify (ptr)
    ierr = 1
    if (n <= 0_c_size_t) return

    nb = n * int(8, c_size_t)
    if (present(align)) then
      al = align
    else
      al = 64_c_size_t
    end if

    raw = dida_hbm_pool_alloc(nb, al)
    if (.not. c_associated(raw)) return

    sh = int(n, kind=8)
    call c_f_pointer(raw, ptr, shape=[sh])
    ierr = 0
  end subroutine dida_hbm_pool_alloc_real64_1d

  !> 分配 n 个 real(4)，align 默认 64；失败时 ptr 不关联且 ierr/=0
  subroutine dida_hbm_pool_alloc_real32_1d(n, ptr, ierr, align)
    integer(c_size_t), intent(in) :: n
    real(4), pointer, intent(out) :: ptr(:)
    integer, intent(out) :: ierr
    integer(c_size_t), intent(in), optional :: align
    integer(c_size_t) :: nb, al
    integer(8) :: sh
    type(c_ptr) :: raw

    nullify (ptr)
    ierr = 1
    if (n <= 0_c_size_t) return

    nb = n * int(4, c_size_t)
    if (present(align)) then
      al = align
    else
      al = 64_c_size_t
    end if

    raw = dida_hbm_pool_alloc(nb, al)
    if (.not. c_associated(raw)) return

    sh = int(n, kind=8)
    call c_f_pointer(raw, ptr, shape=[sh])
    ierr = 0
  end subroutine dida_hbm_pool_alloc_real32_1d

  !> 分配 n1*n2 个 real(8) 二维数组，align 默认 64；失败时 ptr 不关联且 ierr/=0
  subroutine dida_hbm_pool_alloc_real64_2d(n1, n2, ptr, ierr, align)
    integer, intent(in) :: n1, n2
    real(8), pointer, intent(out) :: ptr(:, :)
    integer, intent(out) :: ierr
    integer(c_size_t), intent(in), optional :: align
    integer(c_size_t) :: nb, al, nelems
    integer(8) :: sh(2)
    type(c_ptr) :: raw

    nullify (ptr)
    ierr = 1
    if (n1 <= 0 .or. n2 <= 0) return

    nelems = int(n1, c_size_t) * int(n2, c_size_t)
    nb = nelems * int(8, c_size_t)
    if (present(align)) then
      al = align
    else
      al = 64_c_size_t
    end if

    raw = dida_hbm_pool_alloc(nb, al)
    if (.not. c_associated(raw)) return

    sh = [int(n1, kind=8), int(n2, kind=8)]
    call c_f_pointer(raw, ptr, shape=sh)
    ierr = 0
  end subroutine dida_hbm_pool_alloc_real64_2d

  !> 分配 n1*n2 个 real(4) 二维数组，align 默认 64；失败时 ptr 不关联且 ierr/=0
  subroutine dida_hbm_pool_alloc_real32_2d(n1, n2, ptr, ierr, align)
    integer, intent(in) :: n1, n2
    real(4), pointer, intent(out) :: ptr(:, :)
    integer, intent(out) :: ierr
    integer(c_size_t), intent(in), optional :: align
    integer(c_size_t) :: nb, al, nelems
    integer(8) :: sh(2)
    type(c_ptr) :: raw

    nullify (ptr)
    ierr = 1
    if (n1 <= 0 .or. n2 <= 0) return

    nelems = int(n1, c_size_t) * int(n2, c_size_t)
    nb = nelems * int(4, c_size_t)
    if (present(align)) then
      al = align
    else
      al = 64_c_size_t
    end if

    raw = dida_hbm_pool_alloc(nb, al)
    if (.not. c_associated(raw)) return

    sh = [int(n1, kind=8), int(n2, kind=8)]
    call c_f_pointer(raw, ptr, shape=sh)
    ierr = 0
  end subroutine dida_hbm_pool_alloc_real32_2d

  !> 分配 n 个 integer(4)，align 默认 64；失败时 ptr 不关联且 ierr/=0
  subroutine dida_hbm_pool_alloc_int32_1d(n, ptr, ierr, align)
    integer, intent(in) :: n
    integer(4), pointer, intent(out) :: ptr(:)
    integer, intent(out) :: ierr
    integer(c_size_t), intent(in), optional :: align
    integer(c_size_t) :: nb, al
    integer(8) :: sh
    type(c_ptr) :: raw

    nullify (ptr)
    ierr = 1
    if (n <= 0) return

    nb = int(n, c_size_t) * int(4, c_size_t)
    if (present(align)) then
      al = align
    else
      al = 64_c_size_t
    end if

    raw = dida_hbm_pool_alloc(nb, al)
    if (.not. c_associated(raw)) return

    sh = int(n, kind=8)
    call c_f_pointer(raw, ptr, shape=[sh])
    ierr = 0
  end subroutine dida_hbm_pool_alloc_int32_1d

end module dida_hbm_pool_mod
