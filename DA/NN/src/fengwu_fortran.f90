! FengWu Fortran: 直接通过 iso_c_binding 调用 C API，无单独 C 包装层、无多余内存拷贝。
module fengwu_fortran
  use, intrinsic :: iso_c_binding
  implicit none

  ! BIND(C) 直接对应 fengwu_api.h 中的 C 接口
  interface
    integer(c_int) function fengwu_init(config_file, checkpoint_path, mean_file, std_file) bind(c, name="fengwu_init")
      use iso_c_binding
      character(kind=c_char), intent(in) :: config_file(*), checkpoint_path(*), mean_file(*), std_file(*)
    end function fengwu_init

    integer(c_int) function fengwu_run(input_data, output_buffer, batch_size, in_channels, height, width) bind(c, name="fengwu_run_ptrs")
      use iso_c_binding
      type(c_ptr), value :: input_data
      type(c_ptr), value :: output_buffer
      integer(c_int), value :: batch_size, in_channels, height, width
    end function fengwu_run

    integer(c_int) function fengwu_apply_input_normalization(data, in_channels, height, width) bind(c, name="fengwu_apply_input_normalization")
      use iso_c_binding
      type(c_ptr), value :: data
      integer(c_int), value :: in_channels, height, width
    end function fengwu_apply_input_normalization

    integer(c_int) function fengwu_apply_output_denormalization(data, out_channels, height, width) bind(c, name="fengwu_apply_output_denormalization")
      use iso_c_binding
      type(c_ptr), value :: data
      integer(c_int), value :: out_channels, height, width
    end function fengwu_apply_output_denormalization

    integer(c_int) function fengwu_get_model_info(in_channels, out_channels, height, width) bind(c, name="fengwu_get_model_info")
      use iso_c_binding
      integer(c_int), intent(out) :: in_channels, out_channels, height, width
    end function fengwu_get_model_info

    subroutine fengwu_finalize() bind(c, name="fengwu_finalize")
    end subroutine fengwu_finalize
  end interface

  integer, parameter :: fengwu_ok = 0

contains

  ! 便捷封装：用 Fortran 字符串构造 C 所需的 null 结尾串并调用 fengwu_init（空串表示 omit）
  integer function fengwu_init_opt(config_file, checkpoint_path, mean_file, std_file)
    character(len=*), intent(in) :: config_file, checkpoint_path, mean_file, std_file
    character(len=:), allocatable :: cfg, ckpt, mf, sf
    integer(c_int) :: rc
    cfg = trim(config_file) // c_null_char
    ckpt = trim(checkpoint_path) // c_null_char
    if (len_trim(mean_file) > 0) then
      mf = trim(mean_file) // c_null_char
    else
      mf = c_null_char
    end if
    if (len_trim(std_file) > 0) then
      sf = trim(std_file) // c_null_char
    else
      sf = c_null_char
    end if
    rc = fengwu_init(cfg, ckpt, mf, sf)
    fengwu_init_opt = int(rc)
  end function fengwu_init_opt

end module fengwu_fortran
