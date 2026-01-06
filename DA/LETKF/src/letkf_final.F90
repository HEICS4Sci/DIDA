! deallocate obs struct
subroutine letkf_final()

    integer :: i, j, k

    do i = -north_n, south_n
        do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
            do k = 1, obs_type_num
                call obs_final(obs_lc(i)%obs_data(k, j))
            end do
        end do
    end do
    ! obs ordered deallocation
    if (allocated(obs_ordered%obs_varname)) deallocate(obs_ordered%obs_varname)
    if (allocated(obs_ordered%obs_npos)) deallocate(obs_ordered%obs_npos)
    if (allocated(obs_ordered%lat)) deallocate(obs_ordered%lat)
    if (allocated(obs_ordered%lon)) deallocate(obs_ordered%lon)
    if (allocated(obs_ordered%ph)) deallocate(obs_ordered%ph)
    if (allocated(obs_ordered%dis_yo)) deallocate(obs_ordered%dis_yo)
    if (allocated(obs_ordered%pro_yb)) deallocate(obs_ordered%pro_yb)
    if (allocated(obs_ordered%obs_rinv)) deallocate(obs_ordered%obs_rinv)
 
end subroutine