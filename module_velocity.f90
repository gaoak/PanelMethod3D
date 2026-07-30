! Copyright (C) 2010-2011  Daniel Filkovic

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
! %                                                      %
! %            APAME - Aircraft Panel Method             %
! %______________________________________________________%
! %                                                      %
! %              3D potential flow solver                %
! %                                                      %
! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

! This file is part of APAME.

! APAME is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.

! APAME is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.

! You should have received a copy of the GNU General Public License
! along with APAME.  If not, see <http://www.gnu.org/licenses/>.

! file module_velocity.f90

! This module calculates induced velocities from doublet strengths
! Inverse Distance Weighting method used in nodal interpolation method
! developed by Julien Chaussee

module module_velocity

! DECLARATIONS =================================================================
integer                           :: velo_err
real, allocatable, dimension(:,:) :: vs,vx,vy,vz
real realkind
! ==============================================================================

contains

! SUBROUTINE VELOCITIES %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    subroutine velocities( phi                                             ,&
                         & node_num                                         ,&
                         & panel_num                                        ,&
                         & panel_num_no_wake                                ,&
                         & case_num                                         ,&
                         & velorder                                         ,&
                         & method                                           ,&
                         & coplanarity_angle                                ,&
                         & panel_type                                       ,&
                         & interactive                                      ,&
                         & cx,cy,cz                                         ,&
                         & x,y,z                                            ,&
                         & l,p,n                                            ,&
                         & speed                                            ,&
                         & speed_x,speed_y,speed_z                          ,&
                         & omega_x,omega_y,omega_z                          ,&
                         & node1,node2,node3,node4                          ,&
                         & elem1,elem2,elem3,elem4                          )
    
    implicit none
    
    ! INTENTS IN ===================================================================
    integer,                                intent(in) :: node_num          ,&
                                                        & panel_num         ,&
                                                        & panel_num_no_wake ,&
                                                        & interactive       ,&
                                                        & case_num          ,&
                                                        & velorder          ,&
                                                        & method
    real,                                   intent(in) :: speed             ,&
                                                        & coplanarity_angle
    integer, dimension(panel_num),          intent(in) :: panel_type        ,&
                                                        & node1,node2       ,&
                                                        & node3,node4       ,&
                                                        & elem1,elem2       ,&
                                                        & elem3,elem4
    real,    dimension(panel_num),          intent(in) :: cx,cy,cz
    real,    dimension(node_num),           intent(in) :: x,y,z
    real,    dimension(case_num),           intent(in) :: speed_x,speed_y,speed_z
    real,    dimension(case_num),           intent(in) :: omega_x,omega_y,omega_z
    real,    dimension(panel_num,3),        intent(in) :: l,p,n
    real,    dimension(panel_num_no_wake,case_num), intent(in) :: phi
    ! PRIVATE ======================================================================
    integer                                            :: i,j               ,&
                                                        & v_err             ,&
                                                        & interp_error      ,&
                                                        & alloc_stat
    integer, allocatable, dimension(:)                 :: trailing_panel
    real                                               :: gl,gp
    real,    allocatable, dimension(:)                 :: ql,qp,qn
    real,                 dimension(3)                 :: tempvector
    real,    allocatable, dimension(:,:)               :: phi_nodal        ,&
                                                        & node_weight_sum   ,&
                                                        & weights
    ! ==============================================================================

    ! presume no interpolation errors occured
    interp_error=0
    
    ! presume no velocities subroutine allocation errors
    velo_err=0

    allocate (  vs(panel_num_no_wake,case_num)                               ,&
             & vx(panel_num_no_wake,case_num)                               ,&
             & vy(panel_num_no_wake,case_num)                               ,&
             & vz(panel_num_no_wake,case_num)                               ,&
             & stat=alloc_stat                                              )
    if (alloc_stat .ne. 0) then
        call func_message( interactive                                      ,&
                         & "    ERROR: Not enough memory for allocating velocity data fields")
        velo_err=1
        goto 999
    endif

    if (velorder .eq. 0) then
        ! nodal interpolation method
        
        ! allocating variables
        allocate ( weights(panel_num,4)                                     ,&
                 & trailing_panel(panel_num_no_wake)                        ,&
                 & phi_nodal(node_num,case_num)                            ,&
                 & node_weight_sum(node_num,case_num)                       ,&
                 & ql(case_num)                                             ,&
                 & qp(case_num)                                             ,&
                 & qn(case_num)                                             ,&
                 & stat=alloc_stat                                          )
        if (alloc_stat .ne. 0) then
            call func_message( interactive                                  ,&
                             & "    ERROR: Not enough memory for allocating nodal interpolation variables")
            velo_err=1
            goto 999
        endif
        
        ! calculating weights
        call weight_factors( weights                                        ,&
                           & node1                                          ,&
                           & node2                                          ,&
                           & node3                                          ,&
                           & node4                                          ,&
                           & x                                              ,&
                           & y                                              ,&
                           & z                                              ,&
                           & cx                                             ,&
                           & cy                                             ,&
                           & cz                                             ,&
                           & node_num                                       ,&
                           & panel_num                                      ,&
                           & panel_type)
        
        ! reset values to zero
        phi_nodal(:,:)=0.
        node_weight_sum(:,:)=0.
        trailing_panel(:)=0
        
        ! for each panel
        do i=1,panel_num_no_wake
            do j=1,case_num
                phi_nodal(node1(i),j)=phi_nodal(node1(i),j) + phi(i,j)*weights(i,1)
                phi_nodal(node2(i),j)=phi_nodal(node2(i),j) + phi(i,j)*weights(i,2)
                phi_nodal(node3(i),j)=phi_nodal(node3(i),j) + phi(i,j)*weights(i,3)
                node_weight_sum(node1(i),j)=node_weight_sum(node1(i),j) + weights(i,1)
                node_weight_sum(node2(i),j)=node_weight_sum(node2(i),j) + weights(i,2)
                node_weight_sum(node3(i),j)=node_weight_sum(node3(i),j) + weights(i,3)
                if ( panel_type(i) .eq. 1   .or.&
                   & panel_type(i) .eq. 20  )then
                    phi_nodal(node4(i),j)=phi_nodal(node4(i),j) + phi(i,j)*weights(i,4)
                    node_weight_sum(node4(i),j)=node_weight_sum(node4(i),j) + weights(i,4)
                endif
            enddo
        enddo

        ! divide summed influences with weight sum
        do i=1,node_num
            do j=1,case_num
                if (node_weight_sum(i,j) .ne. 0) then
                    phi_nodal(i,j)=phi_nodal(i,j)/node_weight_sum(i,j);
                else
                    phi_nodal(i,j)=0;
                endif
            enddo
        enddo
        
        ! flag trailing panels
        do i=panel_num_no_wake+1,panel_num
            trailing_panel(elem1(i))=1
            trailing_panel(elem2(i))=1
        enddo
        
        ! now interpolate linear surfaces and find velocities
        do i=1,panel_num_no_wake
            if (trailing_panel(i) .eq. 1) then
                ! for trailing panels assume error occured so that free stream velocity is obtained
                v_err=1
            else
                if (panel_type(i) .eq. 1) then
                    do j=1,case_num
                        call linear_4( ql(j),qp(j)                                                      ,&
                                     & (/x(node1(i)),x(node2(i)),x(node3(i)),x(node4(i))/)              ,&
                                     & (/y(node1(i)),y(node2(i)),y(node3(i)),y(node4(i))/)              ,&
                                     & (/z(node1(i)),z(node2(i)),z(node3(i)),z(node4(i))/)              ,&
                                     & l(i,:),p(i,:)                                                    ,&
                                     & (/n(i,:),n(i,:),n(i,:),n(i,:)/)                                  ,&
                                     & v_err                                                            ,&
                                     & 0.0                                                              ,&
                                     & (/ phi_nodal(node1(i),j)                                        ,&
                                     &    phi_nodal(node2(i),j)                                        ,&
                                     &    phi_nodal(node3(i),j)                                        ,&
                                     &    phi_nodal(node4(i),j) /)                                     )
                    enddo
                elseif (panel_type(i) .eq. 2) then
                    do j=1,case_num
                        call linear_3( ql(j),qp(j)                                                      ,&
                                     & (/x(node1(i)),x(node2(i)),x(node3(i))/)                          ,&
                                     & (/y(node1(i)),y(node2(i)),y(node3(i))/)                          ,&
                                     & (/z(node1(i)),z(node2(i)),z(node3(i))/)                          ,&
                                     & l(i,:),p(i,:)                                                    ,&
                                     & (/n(i,:),n(i,:),n(i,:)/)                                         ,&
                                     & v_err                                                            ,&
                                     & 0.0                                                              ,&
                                     & (/ phi_nodal(node1(i),j)                                        ,&
                                     &    phi_nodal(node2(i),j)                                        ,&
                                     &    phi_nodal(node3(i),j) /)                                     )
                    enddo
                endif
            endif
            
            ! check for singularities
            if (v_err .eq. 1) then
                interp_error=1
                ! define free stream speed magnitude
                if (method .eq. 0) then
                    ! in case source/doublet combination is used, perturbations are zero
                    ql(:)=0.
                    qp(:)=0.
                elseif (method .eq. 1) then
                    ! for doublet only, this combination will be closest to free stream velocity
                    ql(:)=sqrt(speed)
                    qp(:)=ql(:)
                endif
            endif
            
            do j=1,case_num
                ! computing v,vx,vy,vz from local induced velocities ql,qp
                call func_vect_prod(tempvector, (/omega_x(j),omega_y(j),omega_z(j)/) ,&
                                              & (/cx(i), cy(i), cz(i)/))
                tempvector = tempvector + (/speed_x(j), speed_y(j), speed_z(j)/)
                call func_vect_inprod(qn(j), tempvector, n(i,:))
                ! calculating velocity components (substituting from free stream components)
                vx(i,j)= ql(j)*l(i,1) + qp(j)*p(i,1) + qn(j)*n(i,1)
                vy(i,j)= ql(j)*l(i,2) + qp(j)*p(i,2) + qn(j)*n(i,2)
                vz(i,j)= ql(j)*l(i,3) + qp(j)*p(i,3) + qn(j)*n(i,3)
                    
                ! calculating total slip velocity
                vs(i,j)=sqrt(ql(j)**2 + qp(j)**2)
            enddo
        enddo
    else
        ! nodal interpolation is not requested so continue surface interpolation method
        allocate ( ql(case_num)                                             ,&
                 & qp(case_num)                                             ,&
                 & stat=alloc_stat                                          )
        if (alloc_stat .ne. 0) then
            call func_message( interactive                                          ,&
                 & "    ERROR: Not enough memory for allocating local velocities")
            velo_err=1
            goto 999
        endif
        
        do i=1,panel_num_no_wake
            ! avoid dummy panels
            if (panel_type(i) .ne. 20 .and. panel_type(i) .ne. 21) then
                ! if four neighbours exist
                if (elem4(i) .ne. 0) then
                    ! if second order interpolation is requested
                    if (velorder .eq. 2) then
                        do j=1,case_num
                        call quadratic_5( ql(j),qp(j)                                                       ,&
                                        & (/cx(i),cx(elem1(i)),cx(elem2(i)),cx(elem3(i)),cx(elem4(i))/)     ,&
                                        & (/cy(i),cy(elem1(i)),cy(elem2(i)),cy(elem3(i)),cy(elem4(i))/)     ,&
                                        & (/cz(i),cz(elem1(i)),cz(elem2(i)),cz(elem3(i)),cz(elem4(i))/)     ,&
                                        & l(i,:),p(i,:)                                                     ,&
                                        & (/n(i,:),n(elem1(i),:),n(elem2(i),:),n(elem3(i),:),n(elem4(i),:)/),&
                                        & v_err                                                             ,&
                                        & coplanarity_angle                                                 ,&
                                        & (/phi(i,j)                                                       ,&
                                        &   phi(elem1(i),j)                                                ,&
                                        &   phi(elem2(i),j)                                                ,&
                                        &   phi(elem3(i),j)                                                ,&
                                        &   phi(elem4(i),j)/)                                              )
                        enddo
                    
                    ! if linear interpolation is requested
                    elseif (velorder .eq. 1) then
                        do j=1,case_num
                        call linear_5( ql(j),qp(j)                                                          ,&
                                     & (/cx(i),cx(elem1(i)),cx(elem2(i)),cx(elem3(i)),cx(elem4(i))/)        ,&
                                     & (/cy(i),cy(elem1(i)),cy(elem2(i)),cy(elem3(i)),cy(elem4(i))/)        ,&
                                     & (/cz(i),cz(elem1(i)),cz(elem2(i)),cz(elem3(i)),cz(elem4(i))/)        ,&
                                     & l(i,:),p(i,:)                                                        ,&
                                     & (/n(i,:),n(elem1(i),:),n(elem2(i),:),n(elem3(i),:),n(elem4(i),:)/)   ,&
                                     & v_err                                                                ,&
                                     & coplanarity_angle                                                    ,&
                                     & (/phi(i,j)                                                          ,&
                                     &   phi(elem1(i),j)                                                   ,&
                                     &   phi(elem2(i),j)                                                   ,&
                                     &   phi(elem3(i),j)                                                   ,&
                                     &   phi(elem4(i),j)/)                                                 )
                        enddo
                    endif
                
                ! if three neighbours exist
                elseif (elem3(i) .ne. 0) then
                    ! if second order interpolation is requested
                    if (velorder .eq. 2) then
                        do j=1,case_num
                        call quadratic_4( ql(j),qp(j)                                           ,&
                                        & (/cx(i),cx(elem1(i)),cx(elem2(i)),cx(elem3(i))/)      ,&
                                        & (/cy(i),cy(elem1(i)),cy(elem2(i)),cy(elem3(i))/)      ,&
                                        & (/cz(i),cz(elem1(i)),cz(elem2(i)),cz(elem3(i))/)      ,&
                                        & l(i,:),p(i,:)                                         ,&
                                        & (/n(i,:),n(elem1(i),:),n(elem2(i),:),n(elem3(i),:)/)  ,&
                                        & v_err                                                 ,&
                                        & coplanarity_angle                                     ,&
                                        & (/phi(i,j)                                           ,&
                                        &   phi(elem1(i),j)                                    ,&
                                        &   phi(elem2(i),j)                                    ,&
                                        &   phi(elem3(i),j)/)                                  )
                        enddo
                    
                    ! if linear interpolation is requested
                    elseif (velorder .eq. 1) then
                        do j=1,case_num
                        call linear_4( ql(j),qp(j)                                          ,&
                                     & (/cx(i),cx(elem1(i)),cx(elem2(i)),cx(elem3(i))/)     ,&
                                     & (/cy(i),cy(elem1(i)),cy(elem2(i)),cy(elem3(i))/)     ,&
                                     & (/cz(i),cz(elem1(i)),cz(elem2(i)),cz(elem3(i))/)     ,&
                                     & l(i,:),p(i,:)                                        ,&
                                     & (/n(i,:),n(elem1(i),:),n(elem2(i),:),n(elem3(i),:)/) ,&
                                     & v_err                                                ,&
                                     & coplanarity_angle                                    ,&
                                     & (/phi(i,j)                                          ,&
                                     &   phi(elem1(i),j)                                   ,&
                                     &   phi(elem2(i),j)                                   ,&
                                     &   phi(elem3(i),j)/)                                 )
                        enddo
                    endif
                
                ! if two neighbours exist only linear interpolation possible
                elseif (elem2(i) .ne. 0) then
                    do j=1,case_num
                    call linear_3( ql(j),qp(j)                                  ,&
                                 & (/cx(i),cx(elem1(i)),cx(elem2(i))/)          ,&
                                 & (/cy(i),cy(elem1(i)),cy(elem2(i))/)          ,&
                                 & (/cz(i),cz(elem1(i)),cz(elem2(i))/)          ,&
                                 & l(i,:),p(i,:)                                ,&
                                 & (/n(i,:),n(elem1(i),:),n(elem2(i),:)/)       ,&
                                 & v_err                                        ,&
                                 & coplanarity_angle                            ,&
                                 & (/phi(i,j)                                  ,&
                                 &   phi(elem1(i),j)                           ,&
                                 &   phi(elem2(i),j)/)                         )
                    enddo
                
                ! if one or no neighbors exist declare freestream velocity
                else
                    v_err=0
                    if (method .eq. 0) then
                        ! in case source/doublet combination is used, perturbations are zero
                        ql(:)=0.
                        qp(:)=0.
                    elseif (method .eq. 1) then
                        ! for doublet only, this combination will be closest to free stream velocity
                        ql(:)=sqrt(speed)
                        qp(:)=ql(:)
                    endif
                endif
                
                ! check for issues in interpolation
                if (v_err .eq. 1) then
                    interp_error=1
                    ! singularity detected so define free stream speed magnitude
                    if (method .eq. 0) then
                        ! in case source/doublet combination is used, perturbations are zero
                        ql(:)=0.
                        qp(:)=0.
                    elseif (method .eq. 1) then
                        ! for doublet only, this combination will be closest to free stream velocity
                        ql(:)=sqrt(speed)
                        qp(:)=ql(:)
                    endif
                endif
                
                do j=1,case_num
                    ! computing v,vx,vy,vz from local induced velocities ql,qp
                    call func_vect_prod(tempvector, (/omega_x(j),omega_y(j),omega_z(j)/) ,&
                                                  & (/cx(i), cy(i), cz(i)/))
                    tempvector = tempvector + (/speed_x(j), speed_y(j), speed_z(j)/)
                    call func_vect_inprod(qn(j), tempvector, n(i,:))
                    ! calculating velocity components (substituting from free stream components)
                    vx(i,j)= ql(j)*l(i,1) + qp(j)*p(i,1) + qn(j)*n(i,1)
                    vy(i,j)= ql(j)*l(i,2) + qp(j)*p(i,2) + qn(j)*n(i,2)
                    vz(i,j)= ql(j)*l(i,3) + qp(j)*p(i,3) + qn(j)*n(i,3)
                    
                    ! calculating total slip velocity
                    vs(i,j)=sqrt(ql(j)**2 + qp(j)**2)
                enddo
            endif
        enddo

        if (interp_error .eq. 1) then
            call func_message( interactive                                          ,&
                & "    WARNING: Velocity interpolation singularities detected, check mesh... ")
        endif
    endif
    
999 continue
    
    return
    end subroutine velocities

! SUBROUTINE QUADRATIC_5 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    ! This function calculates induced velocities (perturbations or total,
    ! depending on method) based on given five dipole values (phi), their
    ! locations (x,y,z) and local unit vectors (l and p).
    ! Method is based on interpolating 5 points into quadratic surface
    ! with equation phi=A*x + B*y + C*x^2 + D*y^2 + E.
    ! Induced velocities in l and p directions will be coefficients A and B.
    
    subroutine quadratic_5( ql,qp                                           ,&
                          & x,y,z                                           ,&
                          & l,p                                             ,&
                          & n                                               ,&
                          & v_err                                           ,&
                          & coplanarity_angle                               ,&
                          & phi                                            )

    implicit none

    ! INTENTS IN ===================================================================
    real,                       intent(in)  :: coplanarity_angle
    real,    dimension(5),      intent(in)  :: x,y,z,phi
    real,    dimension(3),      intent(in)  :: l,p
    real,    dimension(3,5),    intent(in)  :: n
    ! INTENTS OUT ==================================================================
    real,                       intent(out) :: ql,qp
    ! INTENTS INOUT ================================================================
    integer,                    intent(out) :: v_err
    ! PRIVATE ======================================================================
    integer                                 :: i,info
    integer, dimension(5,5)                 :: ipiv
    real                                    :: correcting_factor
    real,    dimension(3)                   :: radius_vector
    real,    dimension(5,5)                 :: T
    ! ==============================================================================

    ! finding point coordinates in local coordinate system and corresponding
    ! "T" coefficients.
    T(1,:)=(/0., 0., 0., 0., 1./)
    do i=2,5    ! for each of five phi points
        ! find radius vector of "i" point relative to first "1" which is origin of
        ! local coordinate system
        radius_vector=(/x(i)-x(1), y(i)-y(1), z(i)-z(1)/)
        
        ! calculate correction factor that will take into account geometry curvature
        call curvature_correction( correcting_factor                        ,&
                                 & coplanarity_angle                        ,&
                                 & radius_vector                            ,&
                                 & n(:,1)                                   ,&
                                 & n(:,i)                                   )
        
        ! transforming this vector to local coordinate system
        T(i,1)=sum(radius_vector*l)*correcting_factor   ! "l" coordinate in local coordinate system (coeff A)
        T(i,2)=sum(radius_vector*p)*correcting_factor   ! "p" coordinate in local coordinate system (coeff B)
        T(i,3)=T(i,1)**2                              ! "l" squared (coeff C)
        T(i,4)=T(i,2)**2                              ! "p" squared (coeff D)
        T(i,5)=1.                                     ! (coeff E)
    enddo

    ! solving system of equations and returning coefficients in phi vector
    if(8 == kind(realkind)) then
        call dgesv( 5                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 5                                                           ,&
                  & ipiv                                                        ,&
                  & phi                                                        ,&
                  & 5                                                           ,&
                  & info                                                        )
    else if(4 == kind(realkind)) then 
        call sgesv( 5                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 5                                                           ,&
                  & ipiv                                                        ,&
                  & phi                                                        ,&
                  & 5                                                           ,&
                  & info                                                        )
    else 
        call func_message(1 , " ERROR: no mkl for the current kind of real")
    endif
    
    if (info .eq. 0) then
        ! localy induced velocities ql,qp
        ql=phi(1)    ! A coefficient
        qp=phi(2)    ! B coefficient
        v_err=0
    else
        ! problem with interpolation occured
        ql=0.
        qp=0.
        v_err=1
    endif

    return
    end subroutine quadratic_5
    
! SUBROUTINE QUADRATIC_4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    ! This function calculates induced velocities (perturbations or total,
    ! depending on method) based on given four dipole values (phi), their
    ! locations (x,y,z) and local unit vectors (l and p).
    ! Method is based on interpolating 4 points into quadratic surface
    ! with equation phi=A*x + B*y + C*(x^2+y^2) + D.
    ! Induced velocities in l and p directions will be coefficients A and B.
    
    subroutine quadratic_4( ql,qp                                           ,&
                          & x,y,z                                           ,&
                          & l,p                                             ,&
                          & n                                               ,&
                          & v_err                                           ,&
                          & coplanarity_angle                               ,&
                          & phi                                            )

    implicit none

    ! INTENTS IN ===================================================================
    real,                       intent(in)  :: coplanarity_angle
    real,    dimension(4),      intent(in)  :: x,y,z,phi
    real,    dimension(3),      intent(in)  :: l,p
    real,    dimension(3,4),    intent(in)  :: n
    ! INTENTS OUT ==================================================================
    real,                       intent(out) :: ql,qp
    ! INTENTS INOUT ================================================================
    integer,                    intent(out) :: v_err
    ! PRIVATE ======================================================================
    integer                                 :: i,info
    integer, dimension(4,4)                 :: ipiv
    real                                    :: correcting_factor
    real,    dimension(3)                   :: radius_vector
    real,    dimension(4,4)                 :: T
    ! ==============================================================================

    ! finding point coordinates in local coordinate system and corresponding
    ! "T" coefficients.
    T(1,:)=(/0., 0., 0., 1./)
    do i=2,4    ! for each of four phi points
        ! find radius vector of "i" point relative to first "1" which is origin of
        ! local coordinate system
        radius_vector=(/x(i)-x(1), y(i)-y(1), z(i)-z(1)/)
        
        ! calculate correction factor that will take into account geometry curvature
        call curvature_correction( correcting_factor                        ,&
                                 & coplanarity_angle                        ,&
                                 & radius_vector                            ,&
                                 & n(:,1)                                   ,&
                                 & n(:,i)                                   )
        
        ! transforming this vector to local coordinate system
        T(i,1)=sum(radius_vector*l)       ! "l" coordinate in local coordinate system (coeff A)
        T(i,2)=sum(radius_vector*p)       ! "p" coordinate in local coordinate system (coeff B)
        T(i,3)=T(i,1)**2 + T(i,2)**2      ! "l**2" + "p**2" (coeff C)
        T(i,4)=1.                         ! (coeff D)
    enddo
    
    ! solving system of equations and returning coefficients in phi vector
    if(8 == kind(realkind)) then
        call dgesv( 4                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 4                                                           ,&
                  & ipiv                                                        ,&
                  & phi                                                        ,&
                  & 4                                                           ,&
                  & info                                                        )
    else if(4 == kind(realkind)) then
        call sgesv( 4                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 4                                                           ,&
                  & ipiv                                                        ,&
                  & phi                                                        ,&
                  & 4                                                           ,&
                  & info                                                        )
    else
        call func_message( 1                                  ,&
            & "    ERROR: no mkl for the current kind of real")
        v_err=2
    endif

    if (info .eq. 0) then
        ! localy induced velocities ql,qp
        ql=phi(1)    ! A coefficient
        qp=phi(2)    ! B coefficient
        v_err=0
    else
        ! problem with interpolation occured
        ql=0.
        qp=0.
        v_err=1
    endif

    return
    end subroutine quadratic_4
    
! SUBROUTINE LINEAR_5 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    ! This function calculates induced velocities (perturbations or total,
    ! depending on method) based on given five dipole values (phi), their
    ! locations (x,y,z) and local unit vectors (l and p).
    ! Method is based on interpolating 5 points into linear surface
    ! with equation phi=A*x + B*y + C.
    ! Induced velocities in l and p directions will be coefficients A and B.
    
    subroutine linear_5( ql,qp                                              ,&
                       & x,y,z                                              ,&
                       & l,p                                                ,&
                       & n                                                  ,&
                       & v_err                                              ,&
                       & coplanarity_angle                                  ,&
                       & phi                                               )

    implicit none

    ! INTENTS IN ===================================================================
    real,                       intent(in)  :: coplanarity_angle
    real,    dimension(5),      intent(in)  :: x,y,z,phi
    real,    dimension(3),      intent(in)  :: l,p
    real,    dimension(3,5),    intent(in)  :: n
    ! INTENTS OUT ==================================================================
    real,                       intent(out) :: ql,qp
    ! INTENTS INOUT ================================================================
    integer,                    intent(out) :: v_err
    ! PRIVATE ======================================================================
    integer                                 :: i,info,lwork
    real                                    :: correcting_factor
    real,    dimension(3)                   :: radius_vector
    real,    dimension(6)                   :: work
    real,    dimension(5,3)                 :: T
    
    parameter (lwork=6)
    ! ==============================================================================

    ! finding point coordinates in local coordinate system and corresponding
    ! "T" coefficients.
    T(1,:)=(/0., 0., 1./)
    do i=2,5    ! for each of five phi points
        ! find radius vector of "i" point relative to first "1" which is origin of
        ! local coordinate system
        radius_vector=(/x(i)-x(1), y(i)-y(1), z(i)-z(1)/)
        
        ! calculate correction factor that will take into account geometry curvature
        call curvature_correction( correcting_factor                        ,&
                                 & coplanarity_angle                        ,&
                                 & radius_vector                            ,&
                                 & n(:,1)                                   ,&
                                 & n(:,i)                                   )
        
        ! transforming this vector to local coordinate system
        T(i,1)=sum(radius_vector*l)         ! "l" coordinate in local coordinate system (coeff A)
        T(i,2)=sum(radius_vector*p)         ! "p" coordinate in local coordinate system (coeff B)
        T(i,3)=1.                         ! (coeff C)
    enddo

    ! solving system of equations and returning coefficients in phi vector
    if(8 == kind(realkind)) then
        call dgels( "N"                                                         ,&
                  & 5                                                           ,&
                  & 3                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 5                                                           ,&
                  & phi                                                        ,&
                  & 5                                                           ,&
                  & work                                                        ,&
                  & lwork                                                       ,&
                  & info                                                        )
    else if(4 == kind(realkind)) then 
        call sgels( "N"                                                         ,&
                  & 5                                                           ,&
                  & 3                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 5                                                           ,&
                  & phi                                                        ,&
                  & 5                                                           ,&
                  & work                                                        ,&
                  & lwork                                                       ,&
                  & info                                                        )
    else 
        call func_message( 1                                  ,&
                & "    ERROR: no mkl for the current kind of real")
        v_err = 2
    endif

    if (info .eq. 0) then
        ! localy induced velocities ql,qp
        ql=phi(1)    ! A coefficient
        qp=phi(2)    ! B coefficient
        v_err=0
    else
        ! problem with interpolation occured
        ql=0.
        qp=0.
        v_err=1
    endif

    return
    end subroutine linear_5

! SUBROUTINE LINEAR_4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    ! This function calculates induced velocities (perturbations or total,
    ! depending on method) based on given four dipole values (phi), their
    ! locations (x,y,z) and local unit vectors (l and p).
    ! Method is based on interpolating 4 points into linear surface
    ! with equation phi=A*x + B*y + C.
    ! Induced velocities in l and p directions will be coefficients A and B.
    
    subroutine linear_4( ql,qp                                              ,&
                       & x,y,z                                              ,&
                       & l,p                                                ,&
                       & n                                                  ,&
                       & v_err                                              ,&
                       & coplanarity_angle                                  ,&
                       & phi                                               )

    implicit none

    ! INTENTS IN ===================================================================
    real,                       intent(in)  :: coplanarity_angle
    real,    dimension(4),      intent(in)  :: x,y,z,phi
    real,    dimension(3),      intent(in)  :: l,p
    real,    dimension(3,4),    intent(in)  :: n
    ! INTENTS OUT ==================================================================
    real,                       intent(out) :: ql,qp
    ! INTENTS INOUT ================================================================
    integer,                    intent(out) :: v_err
    ! PRIVATE ======================================================================
    integer                                 :: i,info,lwork
    real                                    :: correcting_factor
    real,    dimension(3)                   :: radius_vector
    real,    dimension(6)                   :: work
    real,    dimension(4,3)                 :: T
    
    parameter (lwork=6)
    ! ==============================================================================

    ! finding point coordinates in local coordinate system and corresponding
    ! "T" coefficients.
    T(1,:)=(/0., 0., 1./)
    do i=2,4    ! for each of four phi points
        ! find radius vector of "i" point relative to first "1" which is origin of
        ! local coordinate system
        radius_vector=(/x(i)-x(1), y(i)-y(1), z(i)-z(1)/)
        
        ! calculate correction factor that will take into account geometry curvature
        call curvature_correction( correcting_factor                        ,&
                                 & coplanarity_angle                        ,&
                                 & radius_vector                            ,&
                                 & n(:,1)                                   ,&
                                 & n(:,i)                                   )
        
        ! transforming this vector to local coordinate system
        T(i,1)=sum(radius_vector*l)         ! "l" coordinate in local coordinate system (coeff A)
        T(i,2)=sum(radius_vector*p)         ! "p" coordinate in local coordinate system (coeff B)
        T(i,3)=1.                         ! (coeff C)
    enddo

    ! solving system of equations and returning coefficients in phi vector
    if(8 == kind(realkind)) then
        call dgels( "N"                                                         ,&
                  & 4                                                           ,&
                  & 3                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 4                                                           ,&
                  & phi                                                        ,&
                  & 4                                                           ,&
                  & work                                                        ,&
                  & lwork                                                       ,&
                  & info                                                        )
    else if(4 == kind(realkind)) then 
        call sgels( "N"                                                         ,&
                  & 4                                                           ,&
                  & 3                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 4                                                           ,&
                  & phi                                                        ,&
                  & 4                                                           ,&
                  & work                                                        ,&
                  & lwork                                                       ,&
                  & info                                                        )
    else 
        call func_message( 1                                  ,&
                & "    ERROR: no mkl for the current kind of real")
    endif

    if (info .eq. 0) then
        ! localy induced velocities ql,qp
        ql=phi(1)    ! A coefficient
        qp=phi(2)    ! B coefficient
        v_err=0
    else
        ! problem with interpolation occured
        ql=0.
        qp=0.
        v_err=1
    endif

    return
    end subroutine linear_4

! SUBROUTINE LINEAR_3 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    ! This function calculates induced velocities (perturbations or total,
    ! depending on method) based on given three dipole values (phi), their
    ! locations (x,y,z) and local unit vectors (l and p).
    ! Method is based on interpolating 3 points into linear surface
    ! with equation phi=A*x + B*y + C.
    ! Induced velocities in l and p directions will be coefficients A and B.
    
    subroutine linear_3( ql,qp                                              ,&
                       & x,y,z                                              ,&
                       & l,p                                                ,&
                       & n                                                  ,&
                       & v_err                                              ,&
                       & coplanarity_angle                                  ,&
                       & phi                                               )

    implicit none

    ! INTENTS IN ===================================================================
    real,                       intent(in)  :: coplanarity_angle
    real,    dimension(3),      intent(in)  :: x,y,z,phi
    real,    dimension(3),      intent(in)  :: l,p
    real,    dimension(3,3),    intent(in)  :: n
    ! INTENTS OUT ==================================================================
    real,                       intent(out) :: ql,qp
    ! INTENTS INOUT ================================================================
    integer,                    intent(out) :: v_err
    ! PRIVATE ======================================================================
    integer                                 :: i,info
    integer, dimension(3,3)                 :: ipiv
    real                                    :: correcting_factor
    real,    dimension(3)                   :: radius_vector
    real,    dimension(3,3)                 :: T
    ! ==============================================================================

    ! finding point coordinates in local coordinate system and corresponding
    ! "T" coefficients.
    T(1,:)=(/0., 0., 1./)
    do i=2,3    ! for each of three phi points
        ! find radius vector of "i" point relative to first "1" which is origin of
        ! local coordinate system
        radius_vector=(/x(i)-x(1), y(i)-y(1), z(i)-z(1)/)
        
        ! calculate correction factor that will take into account geometry curvature
        call curvature_correction( correcting_factor                        ,&
                                 & coplanarity_angle                        ,&
                                 & radius_vector                            ,&
                                 & n(:,1)                                   ,&
                                 & n(:,i)                                   )
        
        ! transforming this vector to local coordinate system
        T(i,1)=sum(radius_vector*l)         ! "l" coordinate in local coordinate system (coeff A)
        T(i,2)=sum(radius_vector*p)         ! "p" coordinate in local coordinate system (coeff B)
        T(i,3)=1.                         ! (coeff C)
    enddo

    ! solving system of equations and returning coefficients in phi vector
    if(8 == kind(realkind)) then
        call dgesv( 3                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 3                                                           ,&
                  & ipiv                                                        ,&
                  & phi                                                        ,&
                  & 3                                                           ,&
                  & info                                                        )
    else if(4 == kind(realkind)) then 
        call sgesv( 3                                                           ,&
                  & 1                                                           ,&
                  & T                                                           ,&
                  & 3                                                           ,&
                  & ipiv                                                        ,&
                  & phi                                                        ,&
                  & 3                                                           ,&
                  & info                                                        )
    else 
        call func_message( 1                                  ,&
                & "    ERROR: no mkl for the current kind of real")
    endif

    if (info .eq. 0) then
        ! localy induced velocities ql,qp
        ql=phi(1)    ! A coefficient
        qp=phi(2)    ! B coefficient
        v_err=0
    else
        ! problem with interpolation occured
        ql=0.
        qp=0.
        v_err=1
    endif
    
    return
    end subroutine linear_3
    
! SUBROUTINE curvature_correction %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    ! This function calculates correction factor that will take into account geometry 
    ! curvature. Procedure is to assemble a triangle using line that connects center
    ! points (radius_vector) and two angles based on panel normals (normal_1 and normal_2)
    
    subroutine curvature_correction( correcting_factor                      ,&
                                   & coplanarity_angle                      ,&
                                   & radius_vector                          ,&
                                   & normal_1                               ,&
                                   & normal_2                               )

    implicit none

    ! INTENTS IN ===================================================================
    real,                  intent(in)  :: coplanarity_angle
    real,    dimension(3), intent(in)  :: radius_vector                     ,&
                                        & normal_1                          ,&
                                        & normal_2
    ! INTENTS OUT ==================================================================
    real,                  intent(out) :: correcting_factor
    ! PRIVATE ======================================================================
    real                               :: side_c                            ,&
                                        & average_normal_mod                ,&
                                        & scalar                            ,&
                                        & ang1,ang2,ang3                    ,&
                                        & pi
    real,    dimension(3)              :: radius_unit_vector                ,&
                                        & average_normal                    ,&
                                        & plane_unit_vector                 ,&
                                        & normal_1_proj                     ,&
                                        & normal_2_proj
    ! ==============================================================================

    pi=2.0*acos(0.0)

    ! calculating radius vector length (length of triangle base line)
    call func_vect_mod(side_c, radius_vector)
    
    ! calculating unit vector of radius_vector
    radius_unit_vector=radius_vector/side_c
    
    ! calculating average normal that will be used for defining projecting plane
    average_normal=(normal_1+normal_2)/2
    ! calculating modulus of that vector
    call func_vect_mod(average_normal_mod, average_normal)
    ! normalizing to unit vector
    average_normal=average_normal/average_normal_mod
    
    ! calculate projection plane (normal unit vector) that will contain euclidian triangle
    call func_vect_prod(plane_unit_vector, radius_unit_vector, average_normal)
    
    ! projecting normals to projection plane
    call func_vect_inprod(scalar,normal_2,plane_unit_vector)
    normal_2_proj=normal_2-scalar*plane_unit_vector
    call func_vect_inprod(scalar,normal_1,plane_unit_vector)
    normal_1_proj=normal_1-scalar*plane_unit_vector
    
    ! calculating first angle of triangle
    call func_vect_ang(radius_unit_vector, normal_2_proj, ang1)
    ang1=abs(ang1-pi/2)
    ! calculating second angle of triangle
    call func_vect_ang(radius_unit_vector, normal_1_proj, ang2)
    ang2=abs(ang2-pi/2)
    ! calculating third angle of triangle
    ang3=pi-ang1-ang2
    
    if (ang3 .lt. coplanarity_angle .and. ang3 .gt. pi-coplanarity_angle) then
        ! calculate triangle sides using sine law
        correcting_factor=abs((sin(ang1)+sin(ang2))/sin(ang3))
    else
        correcting_factor=1.0
    endif
    
    return
    end subroutine curvature_correction
    
end module module_velocity
