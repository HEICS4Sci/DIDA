module fuxi_fortran
  use, intrinsic :: iso_c_binding
  implicit none

  interface
    function fuxi_init_c(data_path, precision) bind(c, name="fuxi_init_c")
      import :: c_int, c_char
      integer(c_int) :: fuxi_init_c
      character(kind=c_char), intent(in) :: data_path(*), precision(*)
    end function fuxi_init_c

    function fuxi_get_model_info_c(in_channels, out_channels, height, width) bind(c, name="fuxi_get_model_info_c")
      import :: c_int
      integer(c_int) :: fuxi_get_model_info_c
      integer(c_int), intent(out) :: in_channels, out_channels, height, width
    end function fuxi_get_model_info_c

    function fuxi_run_c(forecast_time, iternum, received_input, sending_output) bind(c, name="fuxi_run_c")
      import :: c_int, c_char, c_ptr
      integer(c_int) :: fuxi_run_c
      character(kind=c_char), intent(in) :: forecast_time(*)
      integer(c_int), value :: iternum
      type(c_ptr), value :: received_input, sending_output
    end function fuxi_run_c

    subroutine fuxi_finalize_c() bind(c, name="fuxi_finalize_c")
    end subroutine fuxi_finalize_c
  end interface

  integer, parameter :: fuxi_ok = 0

contains

  integer function fuxi_init_opt(data_path, precision)
    character(len=*), intent(in) :: data_path, precision
    character(len=:), allocatable :: data_path_c, precision_c
    integer(c_int) :: rc
    data_path_c = trim(data_path) // c_null_char
    precision_c = trim(precision) // c_null_char
    rc = fuxi_init_c(data_path_c, precision_c)
    fuxi_init_opt = int(rc)
  end function fuxi_init_opt

  integer function fuxi_run_opt(forecast_time, iternum, received_input, sending_output)
    character(len=*), intent(in) :: forecast_time
    integer, intent(in) :: iternum
    type(c_ptr), value :: received_input, sending_output
    character(len=:), allocatable :: forecast_time_c
    integer(c_int) :: rc
    forecast_time_c = trim(forecast_time) // c_null_char
    rc = fuxi_run_c(forecast_time_c, int(iternum, c_int), received_input, sending_output)
    fuxi_run_opt = int(rc)
  end function fuxi_run_opt

end module fuxi_fortran
