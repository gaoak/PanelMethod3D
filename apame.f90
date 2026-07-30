! APAME - 3D potential-flow panel solver
!
! This streamlined driver computes the potential functions associated with
! the six unit rigid-body motions and integrates the corresponding added-mass
! matrix.

program apame

use module_utils
use module_input
use module_grid
use module_influence
use module_rhs
use module_added_mass
implicit none

integer, parameter                         :: case_num = 6
integer                                    :: interactive
integer                                    :: info_solver
integer                                    :: alloc_stat
integer, allocatable, dimension(:)         :: ipiv
real,    allocatable, dimension(:,:)       :: potential
character(len=100)                         :: file_name

interface
    subroutine sgesv(n, nrhs, matrix, leading_a, pivots, solutions,          &
                    & leading_b, info)
        integer, intent(in)    :: n, nrhs, leading_a, leading_b
        integer, intent(out)   :: pivots(n)
        integer, intent(out)   :: info
        real,    intent(inout) :: matrix(leading_a,n)
        real,    intent(inout) :: solutions(leading_b,nrhs)
    end subroutine sgesv
end interface

interactive = 1
call get_command_argument(1, file_name)
if (len_trim(file_name) .eq. 0) then
    write(*,'(A)') "Usage: ApameRun <mesh-name-without-.msh>"
    stop 1
endif

open(unit=2, file=trim(file_name)//".log", status="replace")

call func_message(interactive, "Reading Gmsh surface mesh...")
call inputmsh(interactive, file_name)
if (input_err .ne. 0) then
    close(2)
    stop 1
endif

call func_message(interactive, "Calculating panel geometry...")
call grid( interactive, collcalc, panel_num, node_num, panel_type,            &
         & node1, node2, node3, node4, farfield, error, colldist,            &
         & x_node, y_node, z_node )
if (grid_err .ne. 0) then
    close(2)
    stop 1
endif

call func_message(interactive, "Calculating source and doublet influences...")
call influence( panel_num, interactive, panel_type, FF, S, error,            &
              & colx, coly, colz, cx, cy, cz,                               &
              & l1, l2, l3, p1, p2, p3, n1, n2, n3,                         &
              & x1, x2, x3, x4, y1, y2, y3, y4, d1, d2, d3, d4 )
if (influence_err .ne. 0) then
    close(2)
    stop 1
endif

call func_message(interactive, "Building six rigid-body boundary conditions...")
call rhs_calc(b, panel_num, interactive, n1, n2, n3, cx, cy, cz)
if (rhs_err .ne. 0) then
    close(2)
    stop 1
endif
deallocate(b)

allocate(ipiv(panel_num), potential(panel_num, case_num), stat=alloc_stat)
if (alloc_stat .ne. 0) then
    call func_message(interactive, "ERROR: Cannot allocate linear-solver arrays")
    close(2)
    stop 1
endif

! The mesh connectivity is no longer needed after the influence matrices have
! been assembled. Releasing it reduces peak memory during the dense solve.
call freeresource()

call func_message(interactive, "Solving the six potential systems...")
call sgesv( panel_num, case_num, a, panel_num, ipiv, rhs, panel_num,          &
          & info_solver )
if (info_solver .lt. 0) then
    call func_message(interactive, "ERROR: Illegal argument passed to SGESV")
    close(2)
    stop 1
elseif (info_solver .gt. 0) then
    call func_message(interactive, "ERROR: Singular influence matrix")
    close(2)
    stop 1
endif

! APAME's doublet unknown has the opposite sign to the physical potential.
potential = -rhs
call addedmass(potential, S, panel_num, cx, cy, cz, (/n1,n2,n3/))

call write_potential("potential.dat", potential, panel_num, cx, cy, cz)
call write_added_mass("added_mass.dat", am)

write(*,'(/,A)') "Added-mass matrix:"
call print_matrix(am)
write(*,'(/,A)') "Potential functions written to potential.dat"
write(*,'(A)')   "Added-mass matrix written to added_mass.dat"
write(2,'(A)')   "Job complete"

deallocate(a, rhs, ipiv, potential)
close(2)

contains

subroutine write_potential(output_name, phi, panel_count, x, y, z)
    character(len=*), intent(in)                 :: output_name
    integer,          intent(in)                 :: panel_count
    real,             intent(in)                 :: phi(panel_count, case_num)
    real,             intent(in)                 :: x(panel_count)
    real,             intent(in)                 :: y(panel_count)
    real,             intent(in)                 :: z(panel_count)
    integer                                      :: i
    integer                                      :: output_unit

    open(newunit=output_unit, file=output_name, status="replace")
    write(output_unit,'(A)') "# panel x y z phi_Tx phi_Ty phi_Tz phi_Rx phi_Ry phi_Rz"
    do i = 1, panel_count
        write(output_unit,'(I10,9(1X,ES24.15E3))') i, x(i), y(i), z(i), phi(i,:)
    enddo
    close(output_unit)
end subroutine write_potential

subroutine write_added_mass(output_name, matrix)
    character(len=*), intent(in) :: output_name
    real,             intent(in) :: matrix(case_num, case_num)
    integer                      :: i
    integer                      :: output_unit

    open(newunit=output_unit, file=output_name, status="replace")
    write(output_unit,'(A)') "# Rows/columns: Tx Ty Tz Rx Ry Rz"
    do i = 1, case_num
        write(output_unit,'(6(1X,ES24.15E3))') matrix(i,:)
    enddo
    close(output_unit)
end subroutine write_added_mass

subroutine print_matrix(matrix)
    real, intent(in) :: matrix(case_num, case_num)
    integer          :: i

    do i = 1, case_num
        write(*,'(6(1X,ES13.5E3))') matrix(i,:)
    enddo
end subroutine print_matrix

end program apame
