#include "../../../prec_config.inc"

module gtc
  use iso_c_binding
  implicit none

  interface
    ! ---- Grid lifecycle ----

    type(c_ptr) function gtc_grid_create(fcomm, my_color, peer_color, &
        xst, xed, yst, yed, zst, zed, wst, wed) bind(C, name="gtc_grid_create_f")
      import :: c_ptr, c_int
      integer(c_int), value :: fcomm, my_color, peer_color
      integer(c_int), value :: xst, xed, yst, yed
      integer(c_int), value :: zst, zed, wst, wed
    end function gtc_grid_create

    subroutine gtc_grid_destroy(grid) bind(C, name="gtc_grid_destroy")
      import :: c_ptr
      type(c_ptr), value :: grid
    end subroutine gtc_grid_destroy

    integer(c_int) function gtc_grid_num_peers(grid) &
        bind(C, name="gtc_grid_num_peers")
      import :: c_ptr, c_int
      type(c_ptr), value :: grid
    end function gtc_grid_num_peers

    integer(c_int) function gtc_grid_peer_rank(grid, peer_idx) &
        bind(C, name="gtc_grid_peer_rank")
      import :: c_ptr, c_int
      type(c_ptr), value :: grid
      integer(c_int), value :: peer_idx
    end function gtc_grid_peer_rank

    ! ---- Trans lifecycle ----

    type(c_ptr) function gtc_trans_create_c(grid, mode, &
        sender_color, recv_color) bind(C, name="gtc_trans_create")
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: grid
      character(c_char), intent(in) :: mode(*)
      integer(c_int), value :: sender_color, recv_color
    end function gtc_trans_create_c

    subroutine gtc_trans_destroy(transfer) bind(C, name="gtc_trans_destroy")
      import :: c_ptr
      type(c_ptr), value :: transfer
    end subroutine gtc_trans_destroy

    subroutine gtc_trans_setup(transfer) &
        bind(C, name="gtc_trans_setup")
      import :: c_ptr
      type(c_ptr), value :: transfer
    end subroutine gtc_trans_setup

    subroutine gtc_trans_2stage_set_style(transfer, style) &
        bind(C, name="gtc_trans_2stage_set_style")
      import :: c_ptr, c_int
      type(c_ptr), value :: transfer
      integer(c_int), value :: style
    end subroutine gtc_trans_2stage_set_style

    subroutine gtc_trans_mstage_set_style(transfer, style) &
        bind(C, name="gtc_trans_mstage_set_style")
      import :: c_ptr, c_int
      type(c_ptr), value :: transfer
      integer(c_int), value :: style
    end subroutine gtc_trans_mstage_set_style

    subroutine gtc_trans_mstage_set_peer_chain_c(transfer, chain, chain_len) &
        bind(C, name="gtc_trans_mstage_set_peer_chain")
      import :: c_ptr, c_int
      type(c_ptr), value :: transfer
      integer(c_int), intent(in) :: chain(*)
      integer(c_int), value :: chain_len
    end subroutine gtc_trans_mstage_set_peer_chain_c

    ! ---- Trans run (with layout string) ----

    subroutine gtc_trans_run_f32(transfer, data, layout) &
        bind(C, name="gtc_trans_run_f32")
      import :: c_ptr, c_float, c_char
      type(c_ptr), value :: transfer
      real(c_float) :: data(*)
      character(c_char), intent(in) :: layout(*)
    end subroutine gtc_trans_run_f32

    subroutine gtc_trans_run_f64(transfer, data, layout) &
        bind(C, name="gtc_trans_run_f64")
      import :: c_ptr, c_double, c_char
      type(c_ptr), value :: transfer
      real(c_double) :: data(*)
      character(c_char), intent(in) :: layout(*)
    end subroutine gtc_trans_run_f64

    subroutine gtc_trans_run_i32(transfer, data, layout) &
        bind(C, name="gtc_trans_run_i32")
      import :: c_ptr, c_int32_t, c_char
      type(c_ptr), value :: transfer
      integer(c_int32_t) :: data(*)
      character(c_char), intent(in) :: layout(*)
    end subroutine gtc_trans_run_i32

    subroutine gtc_trans_run_i64(transfer, data, layout) &
        bind(C, name="gtc_trans_run_i64")
      import :: c_ptr, c_int64_t, c_char
      type(c_ptr), value :: transfer
      integer(c_int64_t) :: data(*)
      character(c_char), intent(in) :: layout(*)
    end subroutine gtc_trans_run_i64

  end interface

interface gtc_trans_run
  module procedure gtc_trans_run_f32_wrap
  module procedure gtc_trans_run_f64_wrap
  module procedure gtc_trans_run_i32_wrap
  module procedure gtc_trans_run_i64_wrap
end interface

interface gtc_trans_mstage_set_peer_chain
  module procedure gtc_trans_mstage_set_peer_chain_wrap
end interface

contains

  function gtc_trans_create(grid, mode, sender_color, recv_color) result(ptr)
    type(c_ptr), intent(in) :: grid
    character(len=*), intent(in) :: mode
    integer, intent(in) :: sender_color, recv_color
    type(c_ptr) :: ptr
    ptr = gtc_trans_create_c(grid, trim(mode)//c_null_char, sender_color, recv_color)
  end function gtc_trans_create

  subroutine gtc_trans_mstage_set_peer_chain_wrap(transfer, chain)
    type(c_ptr), intent(in) :: transfer
    integer, intent(in) :: chain(:)
    call gtc_trans_mstage_set_peer_chain_c(transfer, chain, size(chain))
  end subroutine gtc_trans_mstage_set_peer_chain_wrap

  subroutine gtc_trans_run_f32_wrap(transfer, data, layout)
    type(c_ptr), intent(in) :: transfer
    real(4) :: data(:,:,:,:)
    character(len=*), intent(in) :: layout
    call gtc_trans_run_f32(transfer, data, trim(layout)//c_null_char)
  end subroutine

  subroutine gtc_trans_run_f64_wrap(transfer, data, layout)
    type(c_ptr), intent(in) :: transfer
    real(8) :: data(:,:,:,:)
    character(len=*), intent(in) :: layout
    call gtc_trans_run_f64(transfer, data, trim(layout)//c_null_char)
  end subroutine

  subroutine gtc_trans_run_i32_wrap(transfer, data, layout)
    type(c_ptr), intent(in) :: transfer
    integer(4) :: data(:,:,:,:)
    character(len=*), intent(in) :: layout
    call gtc_trans_run_i32(transfer, data, trim(layout)//c_null_char)
  end subroutine

  subroutine gtc_trans_run_i64_wrap(transfer, data, layout)
    type(c_ptr), intent(in) :: transfer
    integer(8) :: data(:,:,:,:)
    character(len=*), intent(in) :: layout
    call gtc_trans_run_i64(transfer, data, trim(layout)//c_null_char)
  end subroutine

end module gtc
