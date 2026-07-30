! Right-hand sides for the six unit rigid-body motions.

module module_rhs

use module_utils
implicit none

integer                           :: rhs_err
real, allocatable, dimension(:,:) :: rhs

contains

subroutine rhs_calc(b, panel_num, interactive, n1, n2, n3, cx, cy, cz)

    integer, intent(in) :: panel_num
    integer, intent(in) :: interactive
    real,    intent(in) :: b(panel_num, panel_num)
    real,    intent(in) :: n1(panel_num), n2(panel_num), n3(panel_num)
    real,    intent(in) :: cx(panel_num), cy(panel_num), cz(panel_num)

    integer                           :: alloc_stat
    integer                           :: i
    real, allocatable, dimension(:,:) :: sigma

    rhs_err = 0

    allocate(sigma(panel_num,6), rhs(panel_num,6), stat=alloc_stat)
    if (alloc_stat .ne. 0) then
        call func_message(interactive, "ERROR: Cannot allocate RHS arrays")
        rhs_err = 1
        return
    endif

    do i = 1, panel_num
        ! Unit translations Tx, Ty and Tz.
        sigma(i,1) = -n1(i)
        sigma(i,2) = -n2(i)
        sigma(i,3) = -n3(i)

        ! Unit rotations Rx, Ry and Rz. The normal body velocity is
        ! (omega x r) dot n = omega dot (r x n).
        sigma(i,4) = -(cy(i)*n3(i) - cz(i)*n2(i))
        sigma(i,5) = -(cz(i)*n1(i) - cx(i)*n3(i))
        sigma(i,6) = -(cx(i)*n2(i) - cy(i)*n1(i))
    enddo

    rhs = matmul(b, sigma)
    deallocate(sigma)

end subroutine rhs_calc

end module module_rhs
