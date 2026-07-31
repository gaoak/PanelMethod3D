! Right-hand sides for the six unit rigid-body motions.

module module_rhs

use module_utils
implicit none

integer                           :: rhs_err
real, allocatable, dimension(:,:) :: rhs

interface
    subroutine sgemm(trans_a, trans_b, rows_a, columns_b, columns_a, alpha,  &
                    & matrix_a, leading_a, matrix_b, leading_b, beta,       &
                    & matrix_c, leading_c)
        character(len=1), intent(in) :: trans_a, trans_b
        integer, intent(in)          :: rows_a, columns_b, columns_a
        integer, intent(in)          :: leading_a, leading_b, leading_c
        real, intent(in)             :: alpha, beta
        real, intent(in)             :: matrix_a(leading_a,*)
        real, intent(in)             :: matrix_b(leading_b,*)
        real, intent(inout)          :: matrix_c(leading_c,*)
    end subroutine sgemm
end interface

contains

subroutine rhs_calc(b, panel_num, n1, n2, n3, cx, cy, cz)

    integer, intent(in) :: panel_num
    real,    intent(in) :: b(panel_num, panel_num)
    real,    intent(in) :: n1(panel_num), n2(panel_num), n3(panel_num)
    real,    intent(in) :: cx(panel_num), cy(panel_num), cz(panel_num)

    integer                           :: alloc_stat
    integer                           :: i
    real, allocatable, dimension(:,:) :: sigma

    rhs_err = 0

    allocate(sigma(panel_num,6), rhs(panel_num,6), stat=alloc_stat)
    if (alloc_stat .ne. 0) then
        call func_message("ERROR: Cannot allocate RHS arrays")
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

    call sgemm('N', 'N', panel_num, 6, panel_num, 1.0, b, panel_num,        &
             & sigma, panel_num, 0.0, rhs, panel_num)
    deallocate(sigma)

end subroutine rhs_calc

end module module_rhs
