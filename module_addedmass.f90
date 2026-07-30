! Added-mass integration for the six rigid-body potential functions.

module module_added_mass

implicit none

real, dimension(6,6) :: am

contains

subroutine addedmass(phi, S, panel_num, cx, cy, cz, n)

    integer, intent(in) :: panel_num
    real,    intent(in) :: phi(panel_num,6)
    real,    intent(in) :: S(panel_num)
    real,    intent(in) :: cx(panel_num), cy(panel_num), cz(panel_num)
    real,    intent(in) :: n(panel_num,3)

    integer                      :: i, j, k
    real, dimension(panel_num,6) :: rigid_normal

    rigid_normal(:,1:3) = n(:,:)
    do k = 1, panel_num
        rigid_normal(k,4) = cy(k)*n(k,3) - cz(k)*n(k,2)
        rigid_normal(k,5) = cz(k)*n(k,1) - cx(k)*n(k,3)
        rigid_normal(k,6) = cx(k)*n(k,2) - cy(k)*n(k,1)
    enddo

    am = 0.0
    do i = 1, 6
        do j = 1, i
            do k = 1, panel_num
                ! The minus sign follows the physical-potential convention used
                ! in the streamlined driver.
                am(i,j) = am(i,j) - S(k)*phi(k,i)*rigid_normal(k,j)
            enddo
            am(j,i) = am(i,j)
        enddo
    enddo

end subroutine addedmass

end module module_added_mass
