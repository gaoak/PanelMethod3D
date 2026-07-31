! Surface-mesh input and panel-geometry preprocessing.

module module_mesh

use iso_fortran_env, only: int32, int64, real32, real64
use omp_lib, only: omp_get_max_threads, omp_get_thread_num
use module_utils
use module_influence, only: influence_src_dub_panel_quad,                   &
                          & influence_src_dub_panel_tri
implicit none

integer :: node_num
integer :: panel_num
integer :: collcalc
real    :: error
real    :: colldist
real    :: farfield

integer, allocatable, dimension(:) :: panel_type
integer, allocatable, dimension(:) :: node1, node2, node3, node4
real,    allocatable, dimension(:) :: x_node, y_node, z_node

real, allocatable, dimension(:) :: FF, S
real, allocatable, dimension(:) :: n1, n2, n3
real, allocatable, dimension(:) :: l1, l2, l3
real, allocatable, dimension(:) :: p1, p2, p3
real, allocatable, dimension(:) :: cx, cy, cz
real, allocatable, dimension(:) :: colx, coly, colz
real, allocatable, dimension(:) :: x1, x2, x3, x4
real, allocatable, dimension(:) :: y1, y2, y3, y4
real, allocatable, dimension(:) :: d1, d2, d3, d4

contains

subroutine inputmsh(file_name, input_err)

    character(len=*), intent(in) :: file_name
    integer, intent(out)          :: input_err

    integer            :: i
    integer            :: io_status
    integer            :: node_id
    integer            :: element_id
    integer            :: element_type
    integer            :: element_total
    integer            :: num_tags
    integer            :: tag_index
    integer            :: ignored_tag
    integer            :: surface_count
    character(len=512) :: line
    logical            :: nodes_found
    logical            :: elements_found

    input_err = 0
    collcalc = 1
    error = 1.0e-7
    colldist = 1.0e-7
    farfield = 5.0
    nodes_found = .false.
    elements_found = .false.

    open(unit=101, file=trim(file_name)//".msh", status="old", iostat=io_status)
    if (io_status .ne. 0) then
        call func_message("ERROR: Cannot open "//trim(file_name)//".msh")
        input_err = 1
        return
    endif

    do
        read(101,'(A)',iostat=io_status) line
        if (io_status .lt. 0) exit
        if (io_status .gt. 0) then
            call func_message("ERROR: Cannot read mesh file")
            input_err = 1
            close(101)
            return
        endif

        select case (trim(adjustl(line)))
        case ("$Nodes")
            read(101,*,iostat=io_status) node_num
            if (io_status .ne. 0 .or. node_num .le. 0) then
                call func_message("ERROR: Invalid $Nodes section")
                input_err = 1
                close(101)
                return
            endif

            allocate(x_node(node_num), y_node(node_num), z_node(node_num),   &
                   & stat=io_status)
            if (io_status .ne. 0) then
                call func_message("ERROR: Cannot allocate mesh nodes")
                input_err = 1
                close(101)
                return
            endif

            do i = 1, node_num
                read(101,*,iostat=io_status) node_id,                        &
                                              x_node(i), y_node(i), z_node(i)
                if (io_status .ne. 0 .or. node_id .ne. i) then
                    call func_message(                                      &
                                     & "ERROR: Node IDs must be contiguous and ordered from 1")
                    input_err = 1
                    close(101)
                    return
                endif
            enddo
            nodes_found = .true.

        case ("$Elements")
            read(101,*,iostat=io_status) element_total
            if (io_status .ne. 0 .or. element_total .le. 0) then
                call func_message("ERROR: Invalid $Elements section")
                input_err = 1
                close(101)
                return
            endif

            allocate(panel_type(element_total), node1(element_total),        &
                   & node2(element_total), node3(element_total),             &
                   & node4(element_total), stat=io_status)
            if (io_status .ne. 0) then
                call func_message("ERROR: Cannot allocate surface panels")
                input_err = 1
                close(101)
                return
            endif

            panel_type = 0
            node1 = 0
            node2 = 0
            node3 = 0
            node4 = 0
            surface_count = 0

            do i = 1, element_total
                read(101,'(A)',iostat=io_status) line
                if (io_status .ne. 0) then
                    call func_message("ERROR: Incomplete $Elements section")
                    input_err = 1
                    close(101)
                    return
                endif

                read(line,*,iostat=io_status) element_id, element_type, num_tags
                if (io_status .ne. 0 .or. num_tags .lt. 0) then
                    call func_message("ERROR: Invalid element record")
                    input_err = 1
                    close(101)
                    return
                endif

                select case (element_type)
                case (2)
                    surface_count = surface_count + 1
                    read(line,*,iostat=io_status) element_id, element_type,   &
                        & num_tags, (ignored_tag, tag_index=1,num_tags),      &
                        & node1(surface_count), node2(surface_count),         &
                        & node3(surface_count)
                    panel_type(surface_count) = 2
                case (3)
                    surface_count = surface_count + 1
                    read(line,*,iostat=io_status) element_id, element_type,   &
                        & num_tags, (ignored_tag, tag_index=1,num_tags),      &
                        & node1(surface_count), node2(surface_count),         &
                        & node3(surface_count), node4(surface_count)
                    panel_type(surface_count) = 1
                case default
                    cycle
                end select

                if (io_status .ne. 0) then
                    call func_message("ERROR: Invalid surface element")
                    input_err = 1
                    close(101)
                    return
                endif
            enddo

            panel_num = surface_count
            elements_found = .true.
        end select
    enddo
    close(101)

    if (.not. nodes_found .or. .not. elements_found .or. panel_num .le. 0) then
        call func_message("ERROR: Mesh contains no surface panel mesh")
        input_err = 1
        return
    endif

    do i = 1, panel_num
        if (min(node1(i), node2(i), node3(i)) .le. 0 .or.                  &
            max(node1(i), node2(i), node3(i), node4(i)) .gt. node_num) then
            call func_message("ERROR: Surface panel references an invalid node")
            input_err = 1
            return
        endif
        if (panel_type(i) .eq. 1 .and. node4(i) .le. 0) then
            call func_message("ERROR: Quadrilateral has an invalid fourth node")
            input_err = 1
            return
        endif
    enddo

end subroutine inputmsh

subroutine freeresource()
    if (allocated(panel_type)) deallocate(panel_type)
    if (allocated(node1)) deallocate(node1)
    if (allocated(node2)) deallocate(node2)
    if (allocated(node3)) deallocate(node3)
    if (allocated(node4)) deallocate(node4)
    if (allocated(x_node)) deallocate(x_node)
    if (allocated(y_node)) deallocate(y_node)
    if (allocated(z_node)) deallocate(z_node)
end subroutine freeresource

subroutine write_potential(output_name, phi)

    character(len=*), intent(in) :: output_name
    real,             intent(in) :: phi(panel_num,6)

    integer :: i
    integer :: variable_index
    integer :: output_unit

    open(newunit=output_unit, file=output_name, status="replace")

    write(output_unit,'(A)') 'TITLE = "APAME boundary potential"'
    write(output_unit,'(A)') 'VARIABLES = "X", "Y", "Z", ' //              &
                           & '"Phi_Tx", "Phi_Ty", "Phi_Tz", ' //            &
                           & '"Phi_Rx", "Phi_Ry", "Phi_Rz", ' //            &
                           & '"Normal_X", "Normal_Y", "Normal_Z"'
    write(output_unit,'(A,I0,A,I0,A)') 'ZONE T="Boundary", N=', node_num,   &
        & ', E=', panel_num, ', DATAPACKING=BLOCK, '                        &
        & //'ZONETYPE=FEQUADRILATERAL, VARLOCATION=([4-12]=CELLCENTERED)'

    write(output_unit,'(5(1X,ES24.15E3))') x_node
    write(output_unit,'(5(1X,ES24.15E3))') y_node
    write(output_unit,'(5(1X,ES24.15E3))') z_node

    do variable_index = 1, 6
        write(output_unit,'(5(1X,ES24.15E3))') phi(:,variable_index)
    enddo
    write(output_unit,'(5(1X,ES24.15E3))') n1
    write(output_unit,'(5(1X,ES24.15E3))') n2
    write(output_unit,'(5(1X,ES24.15E3))') n3

    do i = 1, panel_num
        if (panel_type(i) .eq. 1) then
            write(output_unit,'(4(1X,I10))') node1(i), node2(i), node3(i),  &
                                           & node4(i)
        else
            ! Tecplot represents a triangle in an FEQUADRILATERAL zone by
            ! repeating its third node.
            write(output_unit,'(4(1X,I10))') node1(i), node2(i), node3(i),  &
                                           & node3(i)
        endif
    enddo

    close(output_unit)

end subroutine write_potential

subroutine write_field_potential(output_name, phi,                         &
                                & xmin, dx, xmax,                           &
                                & ymin, dy, ymax,                           &
                                & zmin, dz, zmax, field_err)

    character(len=*), intent(in) :: output_name
    real,             intent(in) :: phi(panel_num,6)
    real,             intent(in) :: xmin, dx, xmax
    real,             intent(in) :: ymin, dy, ymax
    real,             intent(in) :: zmin, dz, zmax
    integer,          intent(out) :: field_err

    integer        :: alloc_stat
    integer        :: axis_err
    integer        :: i_index
    integer        :: j_index
    integer        :: k_index
    integer        :: panel_index
    integer        :: thread_count
    integer        :: thread_index
    integer        :: x_count
    integer        :: y_count
    integer        :: z_count
    integer(int64) :: plane_count
    integer(int64) :: point_count
    integer(int64) :: point_index
    integer(int64) :: remainder
    real           :: doublet_influence
    real           :: field_x
    real           :: field_y
    real           :: field_z
    real           :: source_influence
    real, allocatable :: field_phi(:,:)
    real, allocatable :: panel_sigma(:,:)
    real, allocatable :: partial_phi(:,:)

    field_err = 0

    call grid_axis_size(xmin, dx, xmax, x_count, axis_err)
    if (axis_err .ne. 0) then
        call func_message("ERROR: Invalid x grid [xmin,dx,xmax]")
        field_err = 1
        return
    endif
    call grid_axis_size(ymin, dy, ymax, y_count, axis_err)
    if (axis_err .ne. 0) then
        call func_message("ERROR: Invalid y grid [ymin,dy,ymax]")
        field_err = 1
        return
    endif
    call grid_axis_size(zmin, dz, zmax, z_count, axis_err)
    if (axis_err .ne. 0) then
        call func_message("ERROR: Invalid z grid [zmin,dz,zmax]")
        field_err = 1
        return
    endif

    plane_count = int(x_count,int64)*int(y_count,int64)
    point_count = plane_count*int(z_count,int64)
    thread_count = omp_get_max_threads()

    allocate(field_phi(point_count,6), panel_sigma(panel_num,6),             &
           & partial_phi(16,thread_count),                                   &
           & stat=alloc_stat)
    if (alloc_stat .ne. 0) then
        call func_message("ERROR: Cannot allocate field-potential arrays")
        field_err = 1
        return
    endif
    partial_phi = 0.0

    do panel_index = 1, panel_num
        panel_sigma(panel_index,1) = -n1(panel_index)
        panel_sigma(panel_index,2) = -n2(panel_index)
        panel_sigma(panel_index,3) = -n3(panel_index)
        panel_sigma(panel_index,4) =                                       &
            & -(cy(panel_index)*n3(panel_index) -                           &
              & cz(panel_index)*n2(panel_index))
        panel_sigma(panel_index,5) =                                       &
            & -(cz(panel_index)*n1(panel_index) -                           &
              & cx(panel_index)*n3(panel_index))
        panel_sigma(panel_index,6) =                                       &
            & -(cx(panel_index)*n2(panel_index) -                           &
              & cy(panel_index)*n1(panel_index))
    enddo

!$OMP PARALLEL DEFAULT(SHARED)                                               &
!$OMP& PRIVATE(point_index,remainder,i_index,j_index,k_index,               &
!$OMP&         field_x,field_y,field_z,panel_index,                         &
!$OMP&         doublet_influence,source_influence,thread_index)
    thread_index = omp_get_thread_num() + 1

    do point_index = 1_int64, point_count
        k_index = int((point_index-1_int64)/plane_count) + 1
        remainder = mod(point_index-1_int64, plane_count)
        j_index = int(remainder/int(x_count,int64)) + 1
        i_index = int(mod(remainder,int(x_count,int64))) + 1

        field_x = xmin + real(i_index-1)*dx
        field_y = ymin + real(j_index-1)*dy
        field_z = zmin + real(k_index-1)*dz
        partial_phi(:,thread_index) = 0.0

!$OMP DO SCHEDULE(STATIC)
        do panel_index = 1, panel_num
            if (panel_type(panel_index) .eq. 1) then
                call influence_src_dub_panel_quad(                          &
                    & doublet_influence, source_influence,                  &
                    & FF(panel_index), S(panel_index), error,               &
                    & field_x, field_y, field_z,                            &
                    & cx(panel_index), cy(panel_index), cz(panel_index),    &
                    & l1(panel_index), l2(panel_index), l3(panel_index),    &
                    & p1(panel_index), p2(panel_index), p3(panel_index),    &
                    & n1(panel_index), n2(panel_index), n3(panel_index),    &
                    & x1(panel_index), x2(panel_index),                     &
                    & x3(panel_index), x4(panel_index),                     &
                    & y1(panel_index), y2(panel_index),                     &
                    & y3(panel_index), y4(panel_index),                     &
                    & d1(panel_index), d2(panel_index),                     &
                    & d3(panel_index), d4(panel_index) )
            else
                call influence_src_dub_panel_tri(                           &
                    & doublet_influence, source_influence,                  &
                    & FF(panel_index), S(panel_index), error,               &
                    & field_x, field_y, field_z,                            &
                    & cx(panel_index), cy(panel_index), cz(panel_index),    &
                    & l1(panel_index), l2(panel_index), l3(panel_index),    &
                    & p1(panel_index), p2(panel_index), p3(panel_index),    &
                    & n1(panel_index), n2(panel_index), n3(panel_index),    &
                    & x1(panel_index), x2(panel_index), x3(panel_index),    &
                    & y1(panel_index), y2(panel_index), y3(panel_index),    &
                    & d1(panel_index), d2(panel_index), d3(panel_index) )
            endif

            partial_phi(1:6,thread_index) =                                 &
                & partial_phi(1:6,thread_index)                             &
                & + doublet_influence*phi(panel_index,:)                    &
                & + source_influence*panel_sigma(panel_index,:)
        enddo
!$OMP END DO

!$OMP SINGLE
        field_phi(point_index,:) = sum(partial_phi(1:6,:),dim=2)
!$OMP END SINGLE
    enddo
!$OMP END PARALLEL

    call write_structured_tecplot_binary(                                   &
        & output_name, field_phi, x_count, y_count, z_count,               &
        & xmin, dx, ymin, dy, zmin, dz, field_err)

    deallocate(field_phi, panel_sigma, partial_phi)

end subroutine write_field_potential

subroutine grid_axis_size(axis_min, axis_step, axis_max, point_count,       &
                         & axis_err)

    real,    intent(in)  :: axis_min
    real,    intent(in)  :: axis_step
    real,    intent(in)  :: axis_max
    integer, intent(out) :: point_count
    integer, intent(out) :: axis_err

    real :: endpoint
    real :: interval_count
    real :: tolerance

    axis_err = 0
    point_count = 0

    if (axis_step .le. 0.0 .or. axis_max .lt. axis_min) then
        axis_err = 1
        return
    endif

    interval_count = (axis_max-axis_min)/axis_step
    if (interval_count .gt. real(huge(point_count)-1)) then
        axis_err = 1
        return
    endif

    point_count = nint(interval_count) + 1
    endpoint = axis_min + real(point_count-1)*axis_step
    tolerance = 100.0*epsilon(1.0)*max(1.0,abs(axis_min),abs(axis_max))
    if (abs(endpoint-axis_max) .gt. tolerance) axis_err = 1

end subroutine grid_axis_size

subroutine write_structured_tecplot_binary(                                &
                                          & output_name, field_phi,         &
                                          & x_count, y_count, z_count,      &
                                          & xmin, dx, ymin, dy, zmin, dz,   &
                                          & field_err)

    character(len=*), intent(in)    :: output_name
    real,             intent(in)    :: field_phi(:,:)
    integer,          intent(in)    :: x_count
    integer,          intent(in)    :: y_count
    integer,          intent(in)    :: z_count
    real,             intent(in)    :: xmin, dx
    real,             intent(in)    :: ymin, dy
    real,             intent(in)    :: zmin, dz
    integer,          intent(inout) :: field_err

    character(len=16), parameter :: variable_name(9) =                     &
        & (/ "X               ", "Y               ", "Z               ",   &
           & "Phi_Tx          ", "Phi_Ty          ", "Phi_Tz          ",   &
           & "Phi_Rx          ", "Phi_Ry          ", "Phi_Rz          " /)

    integer        :: dof_index
    integer        :: i_index
    integer        :: io_status
    integer        :: j_index
    integer        :: k_index
    integer        :: output_unit
    integer        :: variable_index
    integer(int32) :: data_type(9)
    integer(int32) :: dimensions(3)
    integer(int32) :: minus_one
    integer(int32) :: zero
    integer(int64) :: plane_count
    integer(int64) :: point_count
    integer(int64) :: point_index
    integer(int64) :: remainder
    real, allocatable :: output_values(:)

    point_count = int(x_count,int64)*int(y_count,int64)*int(z_count,int64)
    plane_count = int(x_count,int64)*int(y_count,int64)
    allocate(output_values(point_count), stat=io_status)
    if (io_status .ne. 0) then
        call func_message("ERROR: Cannot allocate Tecplot output buffer")
        field_err = 1
        return
    endif

    open(newunit=output_unit, file=output_name, status="replace",            &
       & access="stream", form="unformatted", convert="little_endian",      &
       & iostat=io_status)
    if (io_status .ne. 0) then
        call func_message("ERROR: Cannot open "//trim(output_name))
        field_err = 1
        deallocate(output_values)
        return
    endif

    zero = 0_int32
    minus_one = -1_int32
    dimensions = (/ int(x_count,int32), int(y_count,int32),                 &
                  & int(z_count,int32) /)
    if (storage_size(0.0) .eq. 64) then
        data_type = 2_int32
    else
        data_type = 1_int32
    endif

    write(output_unit) "#!TDV112"
    write(output_unit) 1_int32
    write(output_unit) zero
    call write_tecplot_binary_string(output_unit, "")
    write(output_unit) int(size(variable_name),int32)
    do variable_index = 1, size(variable_name)
        call write_tecplot_binary_string(                                   &
                                        & output_unit,                      &
                                        & trim(variable_name(variable_index)))
    enddo

    write(output_unit) real(299.0,real32)
    call write_tecplot_binary_string(output_unit, "ZONE 0")
    write(output_unit) minus_one
    write(output_unit) minus_one
    write(output_unit) real(0.0,real64)
    write(output_unit) minus_one
    write(output_unit) zero
    write(output_unit) zero
    write(output_unit) zero
    write(output_unit) zero
    write(output_unit) dimensions
    write(output_unit) zero

    write(output_unit) real(357.0,real32)
    write(output_unit) real(299.0,real32)
    write(output_unit) data_type
    write(output_unit) zero
    write(output_unit) zero
    write(output_unit) minus_one

    write(output_unit) real(xmin,real64),                                   &
                     & real(xmin+real(x_count-1)*dx,real64)
    write(output_unit) real(ymin,real64),                                   &
                     & real(ymin+real(y_count-1)*dy,real64)
    write(output_unit) real(zmin,real64),                                   &
                     & real(zmin+real(z_count-1)*dz,real64)
    do dof_index = 1, 6
        write(output_unit) real(minval(field_phi(:,dof_index)),real64),      &
                         & real(maxval(field_phi(:,dof_index)),real64)
    enddo

    do variable_index = 1, 3
        do point_index = 1_int64, point_count
            k_index = int((point_index-1_int64)/plane_count) + 1
            remainder = mod(point_index-1_int64, plane_count)
            j_index = int(remainder/int(x_count,int64)) + 1
            i_index = int(mod(remainder,int(x_count,int64))) + 1

            select case (variable_index)
            case (1)
                output_values(point_index) = xmin + real(i_index-1)*dx
            case (2)
                output_values(point_index) = ymin + real(j_index-1)*dy
            case (3)
                output_values(point_index) = zmin + real(k_index-1)*dz
            end select
        enddo
        write(output_unit) output_values
    enddo

    do dof_index = 1, 6
        write(output_unit) field_phi(:,dof_index)
    enddo

    close(output_unit, iostat=io_status)
    if (io_status .ne. 0) then
        call func_message("ERROR: Cannot finish "//trim(output_name))
        field_err = 1
    endif
    deallocate(output_values)

end subroutine write_structured_tecplot_binary

subroutine write_tecplot_binary_string(output_unit, text)

    integer,          intent(in) :: output_unit
    character(len=*), intent(in) :: text

    integer        :: character_index
    integer(int32) :: character_code

    do character_index = 1, len_trim(text)
        character_code = int(iachar(text(character_index:character_index)), &
                           & int32)
        write(output_unit) character_code
    enddo
    write(output_unit) 0_int32

end subroutine write_tecplot_binary_string

subroutine grid(grid_err)

    integer :: panel_index
    integer :: alloc_stat
    integer, intent(out) :: grid_err

    grid_err = 0

    call orient_surface_outward(grid_err)
    if (grid_err .ne. 0) return

    allocate( FF(panel_num), S(panel_num),                                  &
            & n1(panel_num), n2(panel_num), n3(panel_num),                  &
            & l1(panel_num), l2(panel_num), l3(panel_num),                  &
            & p1(panel_num), p2(panel_num), p3(panel_num),                  &
            & cx(panel_num), cy(panel_num), cz(panel_num),                  &
            & colx(panel_num), coly(panel_num), colz(panel_num),            &
            & x1(panel_num), x2(panel_num), x3(panel_num), x4(panel_num),   &
            & y1(panel_num), y2(panel_num), y3(panel_num), y4(panel_num),   &
            & d1(panel_num), d2(panel_num), d3(panel_num), d4(panel_num),   &
            & stat=alloc_stat )
    if (alloc_stat .ne. 0) then
        call func_message("ERROR: Cannot allocate panel geometry")
        grid_err = 1
        return
    endif

    do panel_index = 1, panel_num
        select case (panel_type(panel_index))
        case (1)
            call grid_panel_quad(panel_index, grid_err)
        case (2)
            call grid_panel_tri(panel_index, grid_err)
        end select

        if (grid_err .ne. 0) return
    enddo

end subroutine grid

subroutine orient_surface_outward(grid_err)

    integer, intent(out) :: grid_err

    integer :: panel_index
    integer :: temporary_node
    real    :: mesh_scale
    real    :: orientation_tolerance
    real    :: reference_point(3)
    real    :: signed_volume

    grid_err = 0
    ! Referencing the tetrahedral volume sum to the bounding-box center
    ! reduces cancellation when the body is far from the coordinate origin.
    reference_point = 0.5*(/ minval(x_node)+maxval(x_node),                  &
                           & minval(y_node)+maxval(y_node),                  &
                           & minval(z_node)+maxval(z_node) /)
    mesh_scale = max(maxval(x_node)-minval(x_node),                         &
                   & maxval(y_node)-minval(y_node),                         &
                   & maxval(z_node)-minval(z_node))
    orientation_tolerance = 100.0*epsilon(1.0)*mesh_scale**3

    signed_volume = 0.0
    do panel_index = 1, panel_num
        signed_volume = signed_volume + triangle_signed_volume(             &
            & node1(panel_index), node2(panel_index), node3(panel_index),   &
            & reference_point)
        if (panel_type(panel_index) .eq. 1) then
            signed_volume = signed_volume + triangle_signed_volume(         &
                & node1(panel_index), node3(panel_index),                   &
                & node4(panel_index), reference_point)
        endif
    enddo

    if (abs(signed_volume) .le. orientation_tolerance) then
        call func_message(                                                  &
            & "ERROR: Surface orientation cannot be determined; " //       &
            & "the body mesh must be closed")
        grid_err = 1
        return
    endif

    if (signed_volume .lt. 0.0) then
        ! Reverse the cyclic connectivity, rather than normals alone, so the
        ! local panel coordinates and influence integrals remain consistent.
        call func_message(                                                  &
            & "Inward surface orientation detected; " //                   &
            & "reversing panels in memory...")
        do panel_index = 1, panel_num
            if (panel_type(panel_index) .eq. 1) then
                temporary_node = node2(panel_index)
                node2(panel_index) = node4(panel_index)
                node4(panel_index) = temporary_node
            else
                temporary_node = node2(panel_index)
                node2(panel_index) = node3(panel_index)
                node3(panel_index) = temporary_node
            endif
        enddo
    endif

end subroutine orient_surface_outward

real function triangle_signed_volume(first_node, second_node, third_node,   &
                                    & reference_point)

    integer, intent(in) :: first_node
    integer, intent(in) :: second_node
    integer, intent(in) :: third_node
    real,    intent(in) :: reference_point(3)

    real :: first_vertex(3)
    real :: second_vertex(3)
    real :: third_vertex(3)
    real :: cross_product(3)

    first_vertex = (/ x_node(first_node), y_node(first_node),               &
                    & z_node(first_node) /) - reference_point
    second_vertex = (/ x_node(second_node), y_node(second_node),            &
                     & z_node(second_node) /) - reference_point
    third_vertex = (/ x_node(third_node), y_node(third_node),               &
                    & z_node(third_node) /) - reference_point
    call func_vect_xprod(cross_product, second_vertex, third_vertex)
    triangle_signed_volume = dot_product(first_vertex,cross_product)/6.0

end function triangle_signed_volume

subroutine grid_panel_quad(panel_index, grid_err)

    integer, intent(in) :: panel_index
    integer, intent(out) :: grid_err
    real :: vx1, vx2, vx3, vx4
    real :: vy1, vy2, vy3, vy4
    real :: vz1, vz2, vz3, vz4
    real :: A_mod, B_mod, C_mod
    real :: lx, ly, lz
    real :: cx1, cx2, cx3, cx4
    real :: cy1, cy2, cy3, cy4
    real :: cz1, cz2, cz3, cz4
    real :: l_mod, dsum
    real :: A(3), B(3), C(3), p(3)

    vx1 = x_node(node1(panel_index))
    vx2 = x_node(node2(panel_index))
    vx3 = x_node(node3(panel_index))
    vx4 = x_node(node4(panel_index))
    vy1 = y_node(node1(panel_index))
    vy2 = y_node(node2(panel_index))
    vy3 = y_node(node3(panel_index))
    vy4 = y_node(node4(panel_index))
    vz1 = z_node(node1(panel_index))
    vz2 = z_node(node2(panel_index))
    vz3 = z_node(node3(panel_index))
    vz4 = z_node(node4(panel_index))

    associate( panel_ff => FF(panel_index), area => S(panel_index),           &
             & nx => n1(panel_index), ny => n2(panel_index),                 &
             & nz => n3(panel_index), tx => l1(panel_index),                 &
             & ty => l2(panel_index), tz => l3(panel_index),                 &
             & px => p1(panel_index), py => p2(panel_index),                 &
             & pz => p3(panel_index), center_x => cx(panel_index),           &
             & center_y => cy(panel_index), center_z => cz(panel_index),     &
             & coll_x => colx(panel_index), coll_y => coly(panel_index),     &
             & coll_z => colz(panel_index), local_x1 => x1(panel_index),     &
             & local_x2 => x2(panel_index), local_x3 => x3(panel_index),     &
             & local_x4 => x4(panel_index), local_y1 => y1(panel_index),     &
             & local_y2 => y2(panel_index), local_y3 => y3(panel_index),     &
             & local_y4 => y4(panel_index), side1 => d1(panel_index),        &
             & side2 => d2(panel_index), side3 => d3(panel_index),           &
             & side4 => d4(panel_index) )

    grid_err=0

    ! determining diagonals as vectors
    A=(/(vx3-vx1), (vy3-vy1), (vz3-vz1)/)
    B=(/(vx4-vx2), (vy4-vy2), (vz4-vz2)/)
    
    ! calculating their modules
    call func_vect_mod(A_mod,A)
    call func_vect_mod(B_mod,B)
    
    ! calculating far field distance as longer diagonal multiplied by farfield factor
    panel_ff=farfield*max(A_mod,B_mod)
    
    ! calculating vector normal to diagonals (vector product)
    call func_vect_xprod(C,A,B)
    
    ! calculating modulus of that vector
    call func_vect_mod(C_mod,C)
    
    ! panel surface is exactly half of that modulus
    area=C_mod/2.
    if (C_mod .lt. error) then
        call func_message("ERROR: Panel with zero or negative surface detected")
        grid_err=1
        return
    endif
    
    ! normalizing normal vector to unit vector
    nx=C(1)/C_mod
    ny=C(2)/C_mod
    nz=C(3)/C_mod
    
    ! calculating lengthwise unit vector (/tx,ty,tz/)
    lx=((vx4+vx3)-(vx1+vx2))/2
    ly=((vy4+vy3)-(vy1+vy2))/2
    lz=((vz4+vz3)-(vz1+vz2))/2
    call func_vect_mod(l_mod,(/lx,ly,lz/))
    if (l_mod .lt. error) then
        call func_message("ERROR: Zero length lengthwise unit vector detected")
        grid_err=1
        return
    endif
    tx=lx/l_mod
    ty=ly/l_mod
    tz=lz/l_mod
    
    ! calculating unit vector perpendicular to normal and lengthwise unit vectors (/px,py,pz/)
    call func_vect_xprod(p,(/nx,ny,nz/),(/tx,ty,tz/))
    px=p(1)
    py=p(2)
    pz=p(3)
    
    if (collcalc .eq. 0) then
        ! approximative collocation/center points calculation
        
        ! center points
        center_x=(vx1 + vx2 + vx3 + vx4)/4.
        center_y=(vy1 + vy2 + vy3 + vy4)/4.
        center_z=(vz1 + vz2 + vz3 + vz4)/4.
        
        ! panel node coordinates (in local CS)
        local_x1=(vx1-center_x)*tx + (vy1-center_y)*ty + (vz1-center_z)*tz
        local_x2=(vx2-center_x)*tx + (vy2-center_y)*ty + (vz2-center_z)*tz
        local_x3=(vx3-center_x)*tx + (vy3-center_y)*ty + (vz3-center_z)*tz
        local_x4=(vx4-center_x)*tx + (vy4-center_y)*ty + (vz4-center_z)*tz
        local_y1=(vx1-center_x)*px + (vy1-center_y)*py + (vz1-center_z)*pz
        local_y2=(vx2-center_x)*px + (vy2-center_y)*py + (vz2-center_z)*pz
        local_y3=(vx3-center_x)*px + (vy3-center_y)*py + (vz3-center_z)*pz
        local_y4=(vx4-center_x)*px + (vy4-center_y)*py + (vz4-center_z)*pz
        
        ! panel side lengths
        side1=sqrt((local_x2-local_x1)**2 + (local_y2-local_y1)**2)
        side2=sqrt((local_x3-local_x2)**2 + (local_y3-local_y2)**2)
        side3=sqrt((local_x4-local_x3)**2 + (local_y4-local_y3)**2)
        side4=sqrt((local_x1-local_x4)**2 + (local_y1-local_y4)**2)
    elseif (collcalc .eq. 1) then
        ! accurate collocation/center points calculation
        
        ! panel side lengths and their sum
        call func_vect_mod(side1,(/(vx2-vx1),(vy2-vy1),(vz2-vz1)/))
        call func_vect_mod(side2,(/(vx3-vx2),(vy3-vy2),(vz3-vz2)/))
        call func_vect_mod(side3,(/(vx4-vx3),(vy4-vy3),(vz4-vz3)/))
        call func_vect_mod(side4,(/(vx1-vx4),(vy1-vy4),(vz1-vz4)/))
        dsum=side1 + side2 + side3 + side4
        if (dsum .lt. error) then
            call func_message("ERROR: Zero sum of panel sides detected")
            grid_err=1
            return
        endif
        
        ! panel side centers
        cx1=(vx1+vx2)/2
        cx2=(vx2+vx3)/2
        cx3=(vx3+vx4)/2
        cx4=(vx4+vx1)/2
        cy1=(vy1+vy2)/2
        cy2=(vy2+vy3)/2
        cy3=(vy3+vy4)/2
        cy4=(vy4+vy1)/2
        cz1=(vz1+vz2)/2
        cz2=(vz2+vz3)/2
        cz3=(vz3+vz4)/2
        cz4=(vz4+vz1)/2
        
        ! center of mass of quadrilateral panel
        center_x=(cx1*side1 + cx2*side2 + cx3*side3 + cx4*side4)/dsum
        center_y=(cy1*side1 + cy2*side2 + cy3*side3 + cy4*side4)/dsum
        center_z=(cz1*side1 + cz2*side2 + cz3*side3 + cz4*side4)/dsum
        
        ! calculation of panel coordinates (in local CS)
        local_x1=(vx1-center_x)*tx + (vy1-center_y)*ty + (vz1-center_z)*tz
        local_x2=(vx2-center_x)*tx + (vy2-center_y)*ty + (vz2-center_z)*tz
        local_x3=(vx3-center_x)*tx + (vy3-center_y)*ty + (vz3-center_z)*tz
        local_x4=(vx4-center_x)*tx + (vy4-center_y)*ty + (vz4-center_z)*tz
        local_y1=(vx1-center_x)*px + (vy1-center_y)*py + (vz1-center_z)*pz
        local_y2=(vx2-center_x)*px + (vy2-center_y)*py + (vz2-center_z)*pz
        local_y3=(vx3-center_x)*px + (vy3-center_y)*py + (vz3-center_z)*pz
        local_y4=(vx4-center_x)*px + (vy4-center_y)*py + (vz4-center_z)*pz
    endif

    ! collocation points lowered by colldist
    coll_x=center_x - colldist*nx
    coll_y=center_y - colldist*ny
    coll_z=center_z - colldist*nz

    return

    end associate

end subroutine grid_panel_quad


subroutine grid_panel_tri(panel_index, grid_err)

    integer, intent(in) :: panel_index
    integer, intent(out) :: grid_err
    real :: vx1, vx2, vx3
    real :: vy1, vy2, vy3
    real :: vz1, vz2, vz3
    real :: A_mod, B_mod, C_mod
    real :: lx, ly, lz
    real :: cx1, cx2, cx3
    real :: cy1, cy2, cy3
    real :: cz1, cz2, cz3
    real :: l_mod, dsum
    real :: A(3), B(3), C(3), p(3)

    vx1 = x_node(node1(panel_index))
    vx2 = x_node(node2(panel_index))
    vx3 = x_node(node3(panel_index))
    vy1 = y_node(node1(panel_index))
    vy2 = y_node(node2(panel_index))
    vy3 = y_node(node3(panel_index))
    vz1 = z_node(node1(panel_index))
    vz2 = z_node(node2(panel_index))
    vz3 = z_node(node3(panel_index))

    associate( panel_ff => FF(panel_index), area => S(panel_index),           &
             & nx => n1(panel_index), ny => n2(panel_index),                 &
             & nz => n3(panel_index), tx => l1(panel_index),                 &
             & ty => l2(panel_index), tz => l3(panel_index),                 &
             & px => p1(panel_index), py => p2(panel_index),                 &
             & pz => p3(panel_index), center_x => cx(panel_index),           &
             & center_y => cy(panel_index), center_z => cz(panel_index),     &
             & coll_x => colx(panel_index), coll_y => coly(panel_index),     &
             & coll_z => colz(panel_index), local_x1 => x1(panel_index),     &
             & local_x2 => x2(panel_index), local_x3 => x3(panel_index),     &
             & local_y1 => y1(panel_index), local_y2 => y2(panel_index),     &
             & local_y3 => y3(panel_index), side1 => d1(panel_index),        &
             & side2 => d2(panel_index), side3 => d3(panel_index) )

    grid_err=0

    ! determining diagonals as vectors
    A=(/(vx3-vx1), (vy3-vy1), (vz3-vz1)/)
    B=(/(vx3-vx2), (vy3-vy2), (vz3-vz2)/)
    
    ! calculating their modules
    call func_vect_mod(A_mod,A)
    call func_vect_mod(B_mod,B)
    
    ! calculating far field distance as longer diagonal multiplied by farfield factor
    panel_ff=farfield*max(A_mod,B_mod)
    
    ! calculating vector normal to diagonals (vector product)
    call func_vect_xprod(C,A,B)
    
    ! calculating modulus of that vector
    call func_vect_mod(C_mod,C)
    
    ! panel surface is exactly half of that modulus
    area=C_mod/2.
    if (C_mod .lt. error) then
        call func_message("ERROR: Panel with zero surface detected")
        grid_err=1
        return
    endif
    
    ! normalizing normal vector to unit vector
    nx=C(1)/C_mod
    ny=C(2)/C_mod
    nz=C(3)/C_mod
    
    ! calculating lengthwise unit vector (/tx,ty,tz/)
    lx=vx3-(vx1+vx2)/2
    ly=vy3-(vy1+vy2)/2
    lz=vz3-(vz1+vz2)/2
    call func_vect_mod(l_mod,(/lx,ly,lz/))
    if (l_mod .lt. error) then
        call func_message("ERROR: Zero length lengthwise unit vector detected")
        grid_err=1
        return
    endif
    tx=lx/l_mod
    ty=ly/l_mod
    tz=lz/l_mod
    
    ! calculating unit vector perpendicular to normal and lengthwise unit vectors (/px,py,pz/)
    call func_vect_xprod(p,(/nx,ny,nz/),(/tx,ty,tz/))
    px=p(1)
    py=p(2)
    pz=p(3)
    
    if (collcalc .eq. 0) then
        ! approximative collocation/center points calculation
        
        ! center points
        center_x=(vx1 + vx2 + vx3)/3
        center_y=(vy1 + vy2 + vy3)/3
        center_z=(vz1 + vz2 + vz3)/3
        
        ! panel node coordinates (in local CS)
        local_x1=(vx1-center_x)*tx + (vy1-center_y)*ty + (vz1-center_z)*tz
        local_x2=(vx2-center_x)*tx + (vy2-center_y)*ty + (vz2-center_z)*tz
        local_x3=(vx3-center_x)*tx + (vy3-center_y)*ty + (vz3-center_z)*tz
        local_y1=(vx1-center_x)*px + (vy1-center_y)*py + (vz1-center_z)*pz
        local_y2=(vx2-center_x)*px + (vy2-center_y)*py + (vz2-center_z)*pz
        local_y3=(vx3-center_x)*px + (vy3-center_y)*py + (vz3-center_z)*pz
        
        ! panel side lengths
        side1=sqrt((local_x2-local_x1)**2 + (local_y2-local_y1)**2)
        side2=sqrt((local_x3-local_x2)**2 + (local_y3-local_y2)**2)
        side3=sqrt((local_x1-local_x3)**2 + (local_y1-local_y3)**2)
    elseif (collcalc .eq. 1) then
        ! accurate collocation/center points calculation
        
        ! panel side lengths and their sum
        call func_vect_mod(side1,(/(vx2-vx1),(vy2-vy1),(vz2-vz1)/))
        call func_vect_mod(side2,(/(vx3-vx2),(vy3-vy2),(vz3-vz2)/))
        call func_vect_mod(side3,(/(vx1-vx3),(vy1-vy3),(vz1-vz3)/))
        dsum=side1 + side2 + side3
        if (dsum .lt. error) then
            call func_message("ERROR: Zero sum of panel sides detected")
            grid_err=1
            return
        endif
        
        ! panel side centers
        cx1=(vx1+vx2)/2
        cx2=(vx2+vx3)/2
        cx3=(vx3+vx1)/2
        cy1=(vy1+vy2)/2
        cy2=(vy2+vy3)/2
        cy3=(vy3+vy1)/2
        cz1=(vz1+vz2)/2
        cz2=(vz2+vz3)/2
        cz3=(vz3+vz1)/2
        
        ! center of mass of quadrilateral panel
        center_x=(cx1*side1 + cx2*side2 + cx3*side3)/dsum
        center_y=(cy1*side1 + cy2*side2 + cy3*side3)/dsum
        center_z=(cz1*side1 + cz2*side2 + cz3*side3)/dsum
        
        ! calculation of panel coordinates (in local CS)
        local_x1=(vx1-center_x)*tx + (vy1-center_y)*ty + (vz1-center_z)*tz
        local_x2=(vx2-center_x)*tx + (vy2-center_y)*ty + (vz2-center_z)*tz
        local_x3=(vx3-center_x)*tx + (vy3-center_y)*ty + (vz3-center_z)*tz
        local_y1=(vx1-center_x)*px + (vy1-center_y)*py + (vz1-center_z)*pz
        local_y2=(vx2-center_x)*px + (vy2-center_y)*py + (vz2-center_z)*pz
        local_y3=(vx3-center_x)*px + (vy3-center_y)*py + (vz3-center_z)*pz
    endif

    ! collocation points lowered by colldist
    coll_x=center_x - colldist*nx
    coll_y=center_y - colldist*ny
    coll_z=center_z - colldist*nz

    return

    end associate

end subroutine grid_panel_tri


end module module_mesh
