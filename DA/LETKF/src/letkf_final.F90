! deallocate obs struct
subroutine letkf_final()

    integer :: i, j, k

    if (allocated(obs_lc)) then
       do i = -north_n, south_n
          do j = -obs_lc(i)%west_n, obs_lc(i)%east_n
             do k = 1, obs_type_num
                call obs_final(obs_lc(i)%obs_data(k, j))
             end do
          end do
          if (allocated(obs_lc(i)%obs_data)) deallocate(obs_lc(i)%obs_data)
          if (allocated(obs_lc(i)%nid)) deallocate(obs_lc(i)%nid)
       end do
       deallocate(obs_lc)
    end if
    ! obs ordered deallocation
    if (allocated(obs_ordered%obs_varname)) deallocate(obs_ordered%obs_varname)
    if (allocated(obs_ordered%obs_npos)) deallocate(obs_ordered%obs_npos)
    if (allocated(obs_ordered%lat)) deallocate(obs_ordered%lat)
    if (allocated(obs_ordered%lon)) deallocate(obs_ordered%lon)
    if (allocated(obs_ordered%ph)) deallocate(obs_ordered%ph)
    if (allocated(obs_ordered%dis_yo)) deallocate(obs_ordered%dis_yo)
    if (allocated(obs_ordered%pro_yb)) deallocate(obs_ordered%pro_yb)
    if (allocated(obs_ordered%obs_rinv)) deallocate(obs_ordered%obs_rinv)
    if (allocated(obs_ordered%index_obs)) deallocate(obs_ordered%index_obs)
    if (allocated(obs_ordered%index_lat)) deallocate(obs_ordered%index_lat)
    if (allocated(obs_ordered%index_lon)) deallocate(obs_ordered%index_lon)
    if (allocated(obs_ordered%index_type)) deallocate(obs_ordered%index_type)

    call obs_deinit()

end subroutine