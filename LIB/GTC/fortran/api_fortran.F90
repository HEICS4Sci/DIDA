#include "../../../prec_config.inc"

module gtc
  use iso_c_binding
  implicit none

  interface
    ! ---- Grid lifecycle ----

    type(c_ptr) function gtc_grid_create_c(fcomm, my_color, &
        xst, xed, yst, yed, zst, zed, wst, wed) bind(C, name="gtc_grid_create_f")
      import :: c_ptr, c_int
      integer(c_int), value :: fcomm, my_color
      integer(c_int), value :: xst, xed, yst, yed
      integer(c_int), value :: zst, zed, wst, wed
    end function gtc_grid_create_c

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

    subroutine gtc_trans_setup_revert(transfer, source) &
        bind(C, name="gtc_trans_setup_revert")
      import :: c_ptr
      type(c_ptr), value :: transfer
      type(c_ptr), value :: source
    end subroutine gtc_trans_setup_revert

    subroutine gtc_trans_2stage_set_style(transfer, style) &
        bind(C, name="gtc_trans_2stage_set_style")
      import :: c_ptr, c_int
      type(c_ptr), value :: transfer
      integer(c_int), value :: style
    end subroutine gtc_trans_2stage_set_style

    subroutine gtc_trans_mstage_set_style_str(transfer, style) &
        bind(C, name="gtc_trans_mstage_set_style")
      import :: c_ptr, c_char
      type(c_ptr), value :: transfer
      character(c_char), intent(in) :: style(*)
    end subroutine gtc_trans_mstage_set_style_str

    subroutine gtc_trans_mstage_set_style_int(transfer, style) &
        bind(C, name="gtc_trans_mstage_set_style_int")
      import :: c_ptr, c_int
      type(c_ptr), value :: transfer
      integer(c_int), value :: style
    end subroutine gtc_trans_mstage_set_style_int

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

    subroutine gtc_trans_run_i8(transfer, data, layout) &
        bind(C, name="gtc_trans_run_i8")
      import :: c_ptr, c_int8_t, c_char
      type(c_ptr), value :: transfer
      integer(c_int8_t) :: data(*)
      character(c_char), intent(in) :: layout(*)
    end subroutine gtc_trans_run_i8

    subroutine gtc_trans_run_i16(transfer, data, layout) &
        bind(C, name="gtc_trans_run_i16")
      import :: c_ptr, c_int16_t, c_char
      type(c_ptr), value :: transfer
      integer(c_int16_t) :: data(*)
      character(c_char), intent(in) :: layout(*)
    end subroutine gtc_trans_run_i16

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

    ! ---- FusionEngine transport (DIDA_FE_EXCHANGE=gtc3): two MPI tasks without
    ! a common communicator exchange through the Engine's native put/get ----

    type(c_ptr) function gtc_fe_create_c(role, rank, nprocs, da_procs, nn_procs, da_color, nn_color, &
        xst, xed, yst, yed, zst, zed, wst, wed, type_code, n_init, n_cycles, status) &
        bind(C, name="gtc_fe_create")
      import :: c_ptr, c_int
      integer(c_int), value :: role, rank, nprocs, da_procs, nn_procs, da_color, nn_color
      integer(c_int), value :: xst, xed, yst, yed, zst, zed, wst, wed
      integer(c_int), value :: type_code, n_init, n_cycles
      integer(c_int), intent(out) :: status
    end function gtc_fe_create_c

    type(c_ptr) function gtc_fe_error_c(fe) bind(C, name="gtc_fe_error")
      import :: c_ptr
      type(c_ptr), value :: fe
    end function gtc_fe_error_c

    integer(c_int) function gtc_fe_run_c(fe, plan, event_kind, seq, layout, dims, buffer) &
        bind(C, name="gtc_fe_run")
      import :: c_ptr, c_int
      type(c_ptr), value :: fe
      integer(c_int), value :: plan, event_kind, seq, layout
      integer(c_int), intent(in) :: dims(4)
      type(c_ptr), value :: buffer
    end function gtc_fe_run_c

    integer(c_int) function gtc_fe_final(fe) bind(C, name="gtc_fe_final")
      import :: c_ptr, c_int
      type(c_ptr), value :: fe
    end function gtc_fe_final

    integer(c_int) function gtc_fe_destroy(fe) bind(C, name="gtc_fe_destroy")
      import :: c_ptr, c_int
      type(c_ptr), value :: fe
    end function gtc_fe_destroy

  end interface

interface gtc_trans_run
  module procedure gtc_trans_run_f32_wrap
  module procedure gtc_trans_run_f64_wrap
  module procedure gtc_trans_run_i8_wrap
  module procedure gtc_trans_run_i16_wrap
  module procedure gtc_trans_run_i32_wrap
  module procedure gtc_trans_run_i64_wrap
end interface

! Generic set_style: dispatches on style type (integer or character string)
interface gtc_trans_mstage_set_style
  module procedure gtc_trans_mstage_set_style_int_wrap
  module procedure gtc_trans_mstage_set_style_str_wrap
end interface

! ---- FusionEngine transport (DIDA_FE_EXCHANGE=gtc3) ----
! Roles, plans and events as in include/gtc_fe.h. Every rank of both tasks calls
! the same events in the same order: INIT (NN -> DA initial members) when
! init_from_nn is set, then D2N(1), N2D(1), ..., D2N(T).
integer, parameter :: GTC_FE_OK = 0
integer, parameter :: GTC_FE_ROLE_DA = 0
integer, parameter :: GTC_FE_ROLE_NN = 1
integer, parameter :: GTC_FE_PLAN_N2D = 0
integer, parameter :: GTC_FE_PLAN_D2N = 1
integer, parameter :: GTC_FE_EVENT_INIT = 1
integer, parameter :: GTC_FE_EVENT_CYCLE = 2

! One exchange event. tile is the DA-side (w, z, y, x) array and shard the
! NN-side (x, y, z, w) array; both must be contiguous with the extents of the
! box this rank registered. The strides are taken from the actual extents, so a
! non-contiguous section is rejected by its shape instead of being sent wrong.
interface gtc_fe_run_tile
  module procedure gtc_fe_run_tile_r4
  module procedure gtc_fe_run_tile_r8
end interface

interface gtc_fe_run_shard
  module procedure gtc_fe_run_shard_r4
  module procedure gtc_fe_run_shard_r8
end interface

contains

  function gtc_grid_create(fcomm, my_color, xst, xed, yst, yed, zst, zed, wst, wed) result(ptr)
    integer, intent(in) :: fcomm, my_color
    integer, intent(in) :: xst, xed, yst, yed, zst, zed, wst, wed
    type(c_ptr) :: ptr
    ptr = gtc_grid_create_c(fcomm, my_color, xst, xed, yst, yed, zst, zed, wst, wed)
  end function gtc_grid_create

  function gtc_trans_create(grid, mode, sender_color, recv_color) result(ptr)
    type(c_ptr), intent(in) :: grid
    character(len=*), intent(in) :: mode
    integer, intent(in) :: sender_color, recv_color
    type(c_ptr) :: ptr
    ptr = gtc_trans_create_c(grid, trim(mode)//c_null_char, sender_color, recv_color)
  end function gtc_trans_create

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

  subroutine gtc_trans_run_i8_wrap(transfer, data, layout)
    type(c_ptr), intent(in) :: transfer
    integer(1) :: data(:,:,:,:)
    character(len=*), intent(in) :: layout
    call gtc_trans_run_i8(transfer, data, trim(layout)//c_null_char)
  end subroutine

  subroutine gtc_trans_run_i16_wrap(transfer, data, layout)
    type(c_ptr), intent(in) :: transfer
    integer(2) :: data(:,:,:,:)
    character(len=*), intent(in) :: layout
    call gtc_trans_run_i16(transfer, data, trim(layout)//c_null_char)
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

  subroutine gtc_trans_mstage_set_style_str_wrap(transfer, style)
    type(c_ptr), intent(in) :: transfer
    character(len=*), intent(in) :: style
    call gtc_trans_mstage_set_style_str(transfer, trim(style)//c_null_char)
  end subroutine

  subroutine gtc_trans_mstage_set_style_int_wrap(transfer, style)
    type(c_ptr), intent(in) :: transfer
    integer, intent(in) :: style
    call gtc_trans_mstage_set_style_int(transfer, style)
  end subroutine

  ! ---- FusionEngine transport (DIDA_FE_EXCHANGE=gtc3) ----

  ! Blocking handshake. status is a GTC_FE_* code (include/gtc_fe.h); a failed
  ! handle still carries gtc_fe_error() and must be released by gtc_fe_destroy().
  function gtc_fe_create(role, rank, nprocs, da_procs, nn_procs, da_color, nn_color, xst, xed, yst, yed, zst, zed, wst, wed, elem_size, n_init, n_cycles, status) result(ptr)
    integer, intent(in) :: role, rank, nprocs, da_procs, nn_procs, da_color, nn_color
    integer, intent(in) :: xst, xed, yst, yed, zst, zed, wst, wed
    integer, intent(in) :: elem_size, n_init, n_cycles
    integer, intent(out) :: status
    type(c_ptr) :: ptr
    integer :: type_code
    type_code = 1                        ! float32
    if (elem_size == 8) type_code = 2    ! float64
    ptr = gtc_fe_create_c(int(role, c_int), int(rank, c_int), int(nprocs, c_int), &
                          int(da_procs, c_int), int(nn_procs, c_int), int(da_color, c_int), int(nn_color, c_int), &
                          int(xst, c_int), int(xed, c_int), int(yst, c_int), int(yed, c_int), &
                          int(zst, c_int), int(zed, c_int), int(wst, c_int), int(wed, c_int), &
                          int(type_code, c_int), int(n_init, c_int), int(n_cycles, c_int), status)
  end function gtc_fe_create

  function gtc_fe_error(fe) result(message)
    type(c_ptr), intent(in) :: fe
    character(len=:), allocatable :: message
    character(kind=c_char), pointer :: chars(:)
    integer :: length, index
    if (.not. c_associated(fe)) then
      message = 'gtc_fe: null handle'
      return
    end if
    call c_f_pointer(gtc_fe_error_c(fe), chars, [1024])
    length = 0
    do index = 1, 1024
      if (chars(index) == c_null_char) exit
      length = length + 1
    end do
    allocate (character(len=length) :: message)
    do index = 1, length
      message(index:index) = chars(index)
    end do
  end function gtc_fe_error

  ! Layout 0 is the DA tile (w, z, y, x), layout 1 the NN shard (x, y, z, w).
  subroutine gtc_fe_run_tile_r4(fe, plan, event_kind, seq, tile, status)
    type(c_ptr), intent(in) :: fe
    integer, intent(in) :: plan, event_kind, seq
    real(4), contiguous, target, intent(inout) :: tile(:,:,:,:)
    integer, intent(out) :: status
    status = gtc_fe_run_c(fe, int(plan, c_int), int(event_kind, c_int), int(seq, c_int), 0_c_int, &
                          int([size(tile, 1), size(tile, 2), size(tile, 3), size(tile, 4)], c_int), c_loc(tile))
  end subroutine gtc_fe_run_tile_r4

  subroutine gtc_fe_run_tile_r8(fe, plan, event_kind, seq, tile, status)
    type(c_ptr), intent(in) :: fe
    integer, intent(in) :: plan, event_kind, seq
    real(8), contiguous, target, intent(inout) :: tile(:,:,:,:)
    integer, intent(out) :: status
    status = gtc_fe_run_c(fe, int(plan, c_int), int(event_kind, c_int), int(seq, c_int), 0_c_int, &
                          int([size(tile, 1), size(tile, 2), size(tile, 3), size(tile, 4)], c_int), c_loc(tile))
  end subroutine gtc_fe_run_tile_r8

  subroutine gtc_fe_run_shard_r4(fe, plan, event_kind, seq, shard, status)
    type(c_ptr), intent(in) :: fe
    integer, intent(in) :: plan, event_kind, seq
    real(4), contiguous, target, intent(inout) :: shard(:,:,:,:)
    integer, intent(out) :: status
    status = gtc_fe_run_c(fe, int(plan, c_int), int(event_kind, c_int), int(seq, c_int), 1_c_int, &
                          int([size(shard, 1), size(shard, 2), size(shard, 3), size(shard, 4)], c_int), c_loc(shard))
  end subroutine gtc_fe_run_shard_r4

  subroutine gtc_fe_run_shard_r8(fe, plan, event_kind, seq, shard, status)
    type(c_ptr), intent(in) :: fe
    integer, intent(in) :: plan, event_kind, seq
    real(8), contiguous, target, intent(inout) :: shard(:,:,:,:)
    integer, intent(out) :: status
    status = gtc_fe_run_c(fe, int(plan, c_int), int(event_kind, c_int), int(seq, c_int), 1_c_int, &
                          int([size(shard, 1), size(shard, 2), size(shard, 3), size(shard, 4)], c_int), c_loc(shard))
  end subroutine gtc_fe_run_shard_r8

end module gtc
