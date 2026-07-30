module module_added_mass
real, dimension(6,6):: am !附加质量
contains
! SUBROUTINE addedmass %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!需要六个方向运动对应的速度势才可以调用附加质量函数
    subroutine addedmass(  phi                                            ,&
                         & S                                                ,&
                         & panel_num_no_wake                                ,&
                         & cx,cy,cz                                         ,&
                         & n                                            )
    
    implicit none
    
    ! INTENTS IN ===================================================================
    integer,                                intent(in) :: panel_num_no_wake
    real,    dimension(panel_num_no_wake),  intent(in) :: cx,cy,cz
    real,    dimension(panel_num_no_wake,3),intent(in) :: n
    real,    dimension(panel_num_no_wake,6),intent(in) :: phi
    real,    dimension(panel_num_no_wake),  intent(in) :: S
    ! PRIVATE ======================================================================
    real,    dimension(panel_num_no_wake,6)            :: vn6
    integer i, j, k
    ! ==============================================================================
    vn6(:,1:3) = n(:,:)
    do i = 1,panel_num_no_wake
        call func_vect_prod(vn6(i,4:6),(/cx(i),cy(i),cz(i)/),n(i,:))
    enddo
    am(:,:) = 0.
    do i=1,6
        do j=1,i
            do k = 1,panel_num_no_wake
                am(i,j) = am(i,j) + S(k)*phi(k,i)*vn6(k,j)
            enddo
            am(j,i) = am(i,j)
        enddo
    enddo
    
    write(*,*) "added mass matrix"
    do i = 1,6
        do j = 1,6
            write (*,"(E13.5)",advance="no") am(i,j)
        enddo
        write(*,*)
    enddo
    
    write(*,*) "added mass matrix"
    do i = 1,6
        do j = 1,6
            write (*,"(E17.7)") am(i,j)
        enddo
    enddo
    return
    end subroutine addedmass
    
endmodule module_added_mass