!===============================================================================
! C 语言接口模块
! 提供与 libperlin.a 库的 Fortran 绑定
!===============================================================================
module perlin_c_interface
    use, intrinsic :: iso_c_binding
    implicit none

    ! C 语言函数接口
    interface
        subroutine generate_members(input_field, std_field, output_bundles, &
                                    num_members, num_lev, num_lon, num_lat, &
                                    octaves, persistence, amplitude, stretch, &
                                    task_id) bind(C, name="generate_members_")
            import :: c_float, c_int
            real(c_float), intent(in)  :: input_field(*)
            real(c_float), intent(in)  :: std_field(*)
            real(c_float), intent(out) :: output_bundles(*)
            integer(c_int), value      :: num_members
            integer(c_int), value      :: num_lev
            integer(c_int), value      :: num_lon
            integer(c_int), value      :: num_lat
            integer(c_int), value      :: octaves
            real(c_float), value       :: persistence
            real(c_float), value       :: amplitude
            real(c_float), value       :: stretch
            integer(c_int), value      :: task_id
        end subroutine generate_members
    end interface
    
end module perlin_c_interface
