module check_nan_mod
  use, intrinsic :: ieee_arithmetic
  use flogger
  use string
  implicit none

  private
  public :: check_nan

  interface check_nan
    ! float (real32)
    module procedure check_nan_1d_real32, check_nan_2d_real32, check_nan_3d_real32, check_nan_4d_real32
    ! double (real64)
    module procedure check_nan_1d_real64, check_nan_2d_real64, check_nan_3d_real64, check_nan_4d_real64
  end interface

contains

  !==========================
  ! float (real32) versions
  !==========================

  subroutine check_nan_1d_real32(arr, n, tag)
    implicit none
    integer, intent(in) :: n
    real(kind=kind(1.0)) , intent(in) :: arr(n)
    character(len=*), intent(in) :: tag
    integer :: i
    do i = 1, n
      if (ieee_is_nan(arr(i))) then
        call log_notice("[NaN] "//tag//" index=("//to_str(i)//")")
        return
      end if
    end do
  end subroutine

  subroutine check_nan_2d_real32(arr, n1, n2, tag)
    implicit none
    integer, intent(in) :: n1, n2
    real(kind=kind(1.0)), intent(in) :: arr(n1,n2)
    character(len=*), intent(in) :: tag
    integer :: i,j
    do j = 1, n2
      do i = 1, n1
        if (ieee_is_nan(arr(i,j))) then
          call log_notice("[NaN] "//tag//" index=("//to_str(i)//", "//to_str(j)//")")
          return
        end if
      end do
    end do
  end subroutine

  subroutine check_nan_3d_real32(arr, n1, n2, n3, tag)
    implicit none
    integer, intent(in) :: n1,n2,n3
    real(kind=kind(1.0)), intent(in) :: arr(n1,n2,n3)
    character(len=*), intent(in) :: tag
    integer :: i,j,k
    do k=1,n3
      do j=1,n2
        do i=1,n1
          if (ieee_is_nan(arr(i,j,k))) then
            call log_notice("[NaN] "//tag//" index=("//to_str(i)//", "//to_str(j)//", "//to_str(k)//")")
            return
          end if
        end do
      end do
    end do
  end subroutine

  subroutine check_nan_4d_real32(arr, n1, n2, n3, n4, tag)
    implicit none
    integer, intent(in) :: n1,n2,n3,n4
    real(kind=kind(1.0)), intent(in) :: arr(n1,n2,n3,n4)
    character(len=*), intent(in) :: tag
    integer :: i,j,k,l
    do l=1,n4
      do k=1,n3
        do j=1,n2
          do i=1,n1
            if (ieee_is_nan(arr(i,j,k,l))) then
              call log_notice("[NaN] "//tag//" index=("//to_str(i)//", "//to_str(j)//", "//to_str(k)//", "//to_str(l)//")")
              return
            end if
          end do
        end do
      end do
    end do
  end subroutine


  !==========================
  ! double (real64) versions
  !==========================

  subroutine check_nan_1d_real64(arr, n, tag)
    implicit none
    integer, intent(in) :: n
    real(kind=kind(1.0d0)) , intent(in) :: arr(n)
    character(len=*), intent(in) :: tag
    integer :: i
    do i = 1, n
      if (ieee_is_nan(arr(i))) then
        call log_notice("[NaN] "//tag//" index=("//to_str(i)//")")
        return
      end if
    end do
  end subroutine

  subroutine check_nan_2d_real64(arr, n1, n2, tag)
    implicit none
    integer, intent(in) :: n1, n2
    real(kind=kind(1.0d0)), intent(in) :: arr(n1,n2)
    character(len=*), intent(in) :: tag
    integer :: i,j
    do j = 1, n2
      do i = 1, n1
        if (ieee_is_nan(arr(i,j))) then
          call log_notice("[NaN] "//tag//" index=("//to_str(i)//", "//to_str(j)//")")
          return
        end if
      end do
    end do
  end subroutine

  subroutine check_nan_3d_real64(arr, n1, n2, n3, tag)
    implicit none
    integer, intent(in) :: n1,n2,n3
    real(kind=kind(1.0d0)), intent(in) :: arr(n1,n2,n3)
    character(len=*), intent(in) :: tag
    integer :: i,j,k
    do k=1,n3
      do j=1,n2
        do i=1,n1
          if (ieee_is_nan(arr(i,j,k))) then
            call log_notice("[NaN] "//tag//" index=("//to_str(i)//", "//to_str(j)//", "//to_str(k)//")")
            return
          end if
        end do
      end do
    end do
  end subroutine

  subroutine check_nan_4d_real64(arr, n1, n2, n3, n4, tag)
    implicit none
    integer, intent(in) :: n1,n2,n3,n4
    real(kind=kind(1.0d0)), intent(in) :: arr(n1,n2,n3,n4)
    character(len=*), intent(in) :: tag
    integer :: i,j,k,l
    do l=1,n4
      do k=1,n3
        do j=1,n2
          do i=1,n1
            if (ieee_is_nan(arr(i,j,k,l))) then
              call log_notice("[NaN] "//tag//" index=("//to_str(i)//", "//to_str(j)//", "//to_str(k)//", "//to_str(l)//")")
              return
            end if
          end do
        end do
      end do
    end do
  end subroutine
end module check_nan_mod