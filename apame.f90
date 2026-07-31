! APAME - 3D potential-flow panel solver
!
! This streamlined driver computes the potential functions associated with
! the six unit rigid-body motions and integrates the corresponding added-mass
! matrix.

program apame

use module_utils
use module_mesh
use module_influence
use module_rhs
use module_added_mass
use module_mkl, only: gesv
implicit none

integer, parameter                        :: numVars = 6
integer                                           :: info_solver
integer                                           :: alloc_stat
integer                                           :: input_err
integer                                           :: grid_err
integer                                           :: argument_count
integer                                           :: argument_index
integer                                           :: argument_status
integer                                           :: field_block_count
integer                                           :: field_block_index
integer                                           :: field_err
integer                                           :: field_parameter_index
integer, allocatable, dimension(:)  :: ipiv
real,    allocatable, dimension(:,:)  :: potential
real,    allocatable, dimension(:,:)  :: field_grid
logical                                 :: field_requested
character(len=100)                       :: argument
character(len=100)                       :: file_name
character(len=100)                       :: field_message
character(len=100)                       :: field_output_name

write(*,'(A,I0,A,I0,A)') "Floating-point precision: ", storage_size(0.0),  &
                        & "-bit (", precision(0.0), " decimal digits)"

call get_command_argument(1, file_name)
argument_count = command_argument_count()
if (len_trim(file_name) .eq. 0 .or. argument_count .lt. 1 .or.             &
    mod(argument_count-1,9) .ne. 0) then
    write(*,'(A)') "Usage: ApameRun <mesh-name-without-.msh> " //          &
                 & "[xmin dx xmax ymin dy ymax zmin dz zmax]..."
    stop 1
endif

field_block_count = (argument_count-1)/9
field_requested = field_block_count .gt. 0
if (field_requested) then
    allocate(field_grid(9,field_block_count), stat=alloc_stat)
    if (alloc_stat .ne. 0) then
        write(*,'(A)') "ERROR: Cannot allocate field-grid arguments."
        stop 1
    endif

    do field_block_index = 1, field_block_count
        do field_parameter_index = 1, 9
            argument_index = 1 + 9*(field_block_index-1)                    &
                           & + field_parameter_index
            call get_command_argument(argument_index, argument)
            read(argument,*,iostat=argument_status)                         &
                & field_grid(field_parameter_index,field_block_index)
            if (argument_status .ne. 0) then
                write(*,'(A,I0,A,I0,A)')                                   &
                    & "ERROR: Invalid field-grid block ",                   &
                    & field_block_index-1, " parameter ",                   &
                    & field_parameter_index, "."
                stop 1
            endif
        enddo
    enddo
endif

open(unit=2, file=trim(file_name)//".log", status="replace")

call func_message("Reading Gmsh surface mesh...")
call inputmsh(file_name, input_err)
if (input_err .ne. 0) then
    close(2)
    stop 1
endif

call func_message("Calculating panel geometry...")
call grid(grid_err)
if (grid_err .ne. 0) then
    close(2)
    stop 1
endif

call func_message("Calculating source and doublet influences...")
call influence( panel_num, panel_type, FF, S, error,                         &
              & colx, coly, colz, cx, cy, cz,                               &
              & l1, l2, l3, p1, p2, p3, n1, n2, n3,                         &
              & x1, x2, x3, x4, y1, y2, y3, y4, d1, d2, d3, d4 )
if (influence_err .ne. 0) then
    close(2)
    stop 1
endif

call func_message("Building six rigid-body boundary conditions...")
call rhs_calc(b, panel_num, n1, n2, n3, cx, cy, cz)
if (rhs_err .ne. 0) then
    close(2)
    stop 1
endif
deallocate(b)

allocate(ipiv(panel_num), potential(panel_num, numVars), stat=alloc_stat)
if (alloc_stat .ne. 0) then
    call func_message("ERROR: Cannot allocate linear-solver arrays")
    close(2)
    stop 1
endif

call func_message("Solving the six potential systems...")
call gesv( panel_num, numVars, a, panel_num, ipiv, rhs, panel_num,          &
         & info_solver )
if (info_solver .lt. 0) then
    call func_message("ERROR: Illegal argument passed to GESV")
    close(2)
    stop 1
elseif (info_solver .gt. 0) then
    call func_message("ERROR: Singular influence matrix")
    close(2)
    stop 1
endif

! APAME's doublet unknown has the opposite sign to the physical potential.
potential = -rhs
deallocate(a, rhs, ipiv)
call addedmass(potential, S, panel_num, cx, cy, cz, (/n1,n2,n3/))

call write_potential("potential.dat", potential)
if (field_requested) then
    do field_block_index = 1, field_block_count
        write(field_message,'(A,I0,A,I0,A,I0,A)')                          &
            & "Calculating field potential block ", field_block_index-1,   &
            & " (", field_block_index, "/", field_block_count, ")..."
        call func_message(trim(field_message))
        write(field_output_name,'(A,I0,A)')                                &
            & "field_potential", field_block_index-1, ".plt"
        call write_field_potential(                                         &
            & trim(field_output_name), potential,                           &
            & field_grid(1,field_block_index),                              &
            & field_grid(2,field_block_index),                              &
            & field_grid(3,field_block_index),                              &
            & field_grid(4,field_block_index),                              &
            & field_grid(5,field_block_index),                              &
            & field_grid(6,field_block_index),                              &
            & field_grid(7,field_block_index),                              &
            & field_grid(8,field_block_index),                              &
            & field_grid(9,field_block_index), field_err)
        if (field_err .ne. 0) then
            close(2)
            stop 1
        endif
    enddo
endif
call freeresource()
call write_added_mass("added_mass.dat", am)

write(*,'(/,A)') "Added-mass matrix:"
call print_matrix(am)
write(*,'(/,A)') "Potential functions written to potential.dat"
if (field_requested) then
    write(*,'(A,I0,A)') "Field potential written to ", field_block_count,  &
                      & " field_potential<N>.plt file(s)"
endif
write(*,'(A)')   "Added-mass matrix written to added_mass.dat"
write(2,'(A)')   "Job complete"

deallocate(potential)
if (allocated(field_grid)) deallocate(field_grid)
close(2)

contains

subroutine write_added_mass(output_name, matrix)
    character(len=*), intent(in) :: output_name
    real,             intent(in) :: matrix(numVars, numVars)
    integer                      :: i
    integer                      :: output_unit

    open(newunit=output_unit, file=output_name, status="replace")
    write(output_unit,'(A)') "# Rows/columns: Tx Ty Tz Rx Ry Rz"
    do i = 1, numVars
        write(output_unit,'(6(1X,ES24.15E3))') matrix(i,:)
    enddo
    close(output_unit)
end subroutine write_added_mass

subroutine print_matrix(matrix)
    real, intent(in) :: matrix(numVars, numVars)
    integer          :: i

    do i = 1, numVars
        write(*,'(6(1X,ES13.5E3))') matrix(i,:)
    enddo
end subroutine print_matrix

end program apame
