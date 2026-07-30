! Gmsh surface-mesh input for the six-degree-of-freedom added-mass solver.

module module_input

use module_utils
implicit none

integer :: node_num
integer :: panel_num
integer :: input_err
integer :: collcalc
real    :: error
real    :: colldist
real    :: farfield

integer, allocatable, dimension(:) :: panel_type
integer, allocatable, dimension(:) :: node1, node2, node3, node4
real,    allocatable, dimension(:) :: x_node, y_node, z_node

contains

subroutine inputmsh(interactive, file_name)

    integer,          intent(in) :: interactive
    character(len=*), intent(in) :: file_name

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
        call func_message(interactive, "ERROR: Cannot open "//trim(file_name)//".msh")
        input_err = 1
        return
    endif

    do
        read(101,'(A)',iostat=io_status) line
        if (io_status .lt. 0) exit
        if (io_status .gt. 0) then
            call func_message(interactive, "ERROR: Cannot read mesh file")
            input_err = 1
            close(101)
            return
        endif

        select case (trim(adjustl(line)))
        case ("$Nodes")
            read(101,*,iostat=io_status) node_num
            if (io_status .ne. 0 .or. node_num .le. 0) then
                call func_message(interactive, "ERROR: Invalid $Nodes section")
                input_err = 1
                close(101)
                return
            endif

            allocate(x_node(node_num), y_node(node_num), z_node(node_num),   &
                   & stat=io_status)
            if (io_status .ne. 0) then
                call func_message(interactive, "ERROR: Cannot allocate mesh nodes")
                input_err = 1
                close(101)
                return
            endif

            do i = 1, node_num
                read(101,*,iostat=io_status) node_id,                        &
                                              x_node(i), y_node(i), z_node(i)
                if (io_status .ne. 0 .or. node_id .ne. i) then
                    call func_message(interactive,                           &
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
                call func_message(interactive, "ERROR: Invalid $Elements section")
                input_err = 1
                close(101)
                return
            endif

            allocate(panel_type(element_total), node1(element_total),        &
                   & node2(element_total), node3(element_total),             &
                   & node4(element_total), stat=io_status)
            if (io_status .ne. 0) then
                call func_message(interactive, "ERROR: Cannot allocate surface panels")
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
                    call func_message(interactive, "ERROR: Incomplete $Elements section")
                    input_err = 1
                    close(101)
                    return
                endif

                read(line,*,iostat=io_status) element_id, element_type, num_tags
                if (io_status .ne. 0 .or. num_tags .lt. 0) then
                    call func_message(interactive, "ERROR: Invalid element record")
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
                    call func_message(interactive, "ERROR: Invalid surface element")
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
        call func_message(interactive, "ERROR: Mesh contains no surface panel mesh")
        input_err = 1
        return
    endif

    do i = 1, panel_num
        if (min(node1(i), node2(i), node3(i)) .le. 0 .or.                  &
            max(node1(i), node2(i), node3(i), node4(i)) .gt. node_num) then
            call func_message(interactive, "ERROR: Surface panel references an invalid node")
            input_err = 1
            return
        endif
        if (panel_type(i) .eq. 1 .and. node4(i) .le. 0) then
            call func_message(interactive, "ERROR: Quadrilateral has an invalid fourth node")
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

end module module_input
