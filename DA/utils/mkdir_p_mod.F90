module mkdir_p_mod
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  implicit none
  private

  public :: mkdir_p

  interface
    integer(c_int) function mkdir_p_c(path, pathlen) bind(C, name='mkdir_p_f')
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value :: pathlen
    end function mkdir_p_c
  end interface

contains

  subroutine mkdir_p(path, ierr)
    character(len=*), intent(in)   :: path
    integer, intent(out), optional :: ierr
    integer(c_int) :: rc

    rc = mkdir_p_c(trim(path) // c_null_char, int(len_trim(path), c_int))

    if (present(ierr)) then
      ierr = int(rc)
    end if
  end subroutine mkdir_p

end module mkdir_p_mod
