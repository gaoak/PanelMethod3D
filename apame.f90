! Copyright (C) 2010-2012  Daniel Filkovic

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

! file apame.f90

program apame

use module_input
use module_grid
use module_influence
use module_rhs
use module_velocity
use module_pressure
use module_added_mass
implicit none

! DECLARATIONS =================================================================
integer                                   :: interactive                    ,&
                                           & info_solver                    ,&
                                           & slash_position                 ,&
                                           & alloc_stat
real                                      :: pi                             ,&
                                           & start_time
integer,      allocatable, dimension(:,:) :: ipiv
character(len=100)                        :: file_name, job_name
character(len=3)                          :: version, subversion
character(len=6)                          :: build_date
logical                                   :: file_exists
integer i, j, k
parameter (pi=4.*atan(1.))
parameter (version="3")         ! program version
parameter (subversion="1")      ! program subversion
parameter (build_date="160501") ! build date
real maximum, minimum, tempmax, meshalpha, meshbeta, meshmax, meshmin
real,    allocatable, dimension(:) :: meshsize, maxslipvelocity
! off-body velocity field variables
integer                   :: ix, iy, iz, ip, jj, n_pts, kk, gnx, gny, gnz
real                      :: gxmin, gxmax, gymin, gymax, gzmin, gzmax
real                      :: gmargin, gdx, gdy, gdz, xp, yp, zp, rx, ry, rz
real                      :: r, r3, r5, ndotr, factor, fourpi
real                      :: vx_tot, vy_tot, vz_tot, phi_tot
real, allocatable         :: ext_pts(:,:), ext_vel(:,:,:), ext_phi(:,:)
character(len=30)         :: vtk_name
character(len=60)         :: vtm_name, surf_name, vol_name
! surface mesh arrays for VTK output
integer                   :: n_surf, tci, isf, icn
integer, allocatable      :: surf_off(:), surf_nv(:), surf_conn(:)
! ==============================================================================

! READING APAME INPUT FILE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

! getting command line argument
call get_command_argument(1,file_name)
! in case no input file is given as argument, APAME will ask for one and enter interactive mode
if (file_name .eq. "") then
    ! entering interactive mode
    interactive=1
    
    ! printing title
    call func_title( version                                                ,&
                   & subversion                                             ,&
                   & build_date                                             )
    
    ! requesting user for file name
    read *, file_name
else
    ! entering non-interactive mode CHANGE THIS VALUE TO "0" WHEN RELEASING
    interactive=1
endif

call func_tic(start_time)
call func_new_line(interactive)

! check if input file exists
inquire(file=trim(file_name)//".inp",exist=file_exists)
inquire(file=trim(file_name)//".msh",exist=file_exists)
! create (replace) log file
open(unit=2,file=trim(file_name)//".log",status="replace")

! open input file for usage
if (file_exists .neqv. .true.) then
    call func_message( interactive                                          ,&
                     & "    ERROR: Input file "//trim(file_name)//".inp not found")
    goto 999
endif

! print date and time
call subr_write_time(interactive)
call func_new_line(interactive)

! reading input file
!call input(interactive, file_name, version, subversion)
call inputmsh( interactive, file_name)
if (input_err .ne. 0) then
    goto 999
endif

call func_message( interactive                                              ,&
                 & "Done!")
call func_new_line(interactive)
call func_new_line(interactive)

! print jobname
job_name=trim(file_name)
! find slash or backslash position if file was given with path
slash_position=scan(job_name, '\/', back=.true.)
if (slash_position .eq. 0) then
    call func_message( interactive                                          ,&
                     & "    Job name: "//trim(job_name))
else
    call func_message( interactive                                          ,&
                     & "    Job name: "//job_name(slash_position+1:len_trim(job_name)))
endif

call func_new_line(interactive)
call func_new_line(interactive)

! print number of panels
call subr_write_ptot(interactive, panel_num, panel_num_no_wake)

! print keywords
call subr_write_key( interactive                                            ,&
                   & speed                                                  ,&
                   & ro                                                     ,&
                   & p_ref                                                  ,&
                   & mach                                                   ,&
                   & wing_span                                              ,&
                   & mac                                                    ,&
                   & wing_surf                                              ,&
                   & origin                                                 ,&
                   & method                                                 ,&
                   & error                                                  ,&
                   & coplanarity_angle                                      ,&
                   & farfield                                               ,&
                   & collcalc                                               ,&
                   & velorder                                               )

! print cases (angles of attack and sideslip angles)
call subr_write_case(interactive, case_num, &
                     speed_x, speed_y, speed_z, omega_x, omega_y, omega_z)
call func_new_line(interactive)

! CALCULATING GRID INFORMATION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

call func_message( interactive                                              ,&
                 & "Calculating grid information...")

call grid( interactive                                                      ,&
         & collcalc                                                         ,&
         & panel_num                                                        ,&
         & node_num                                                         ,&
         & panel_type                                                       ,&
         & node1,node2,node3,node4                                          ,&
         & farfield                                                         ,&
         & error                                                            ,&
         & colldist                                                         ,&
         & x_node,y_node,z_node                                             )
if (grid_err .ne. 0) then
    goto 999
endif

call func_message( interactive                                              ,&
                 & "Done!")
call func_new_line(interactive)
call func_new_line(interactive)

call func_toc( interactive, start_time                                      ,&
             & "    Time for preprocessing.............................:")
call func_new_line(interactive)


! CALCULATING INFLUENCE COEFFICIENTS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

call func_tic(start_time)
call func_message( interactive                                              ,&
                 & "Calculating influence coefficients...")

call influence( method                                                      ,&
              & panel_num                                                   ,&
              & panel_num_no_wake                                           ,&
              & interactive                                                 ,&
              & panel_type                                                  ,&
              & elem1,elem2                                                 ,&
              & FF                                                          ,&
              & S                                                           ,&
              & error                                                       ,&
              & colx,coly,colz                                              ,&
              & cx,cy,cz                                                    ,&
              & l1,l2,l3                                                    ,&
              & p1,p2,p3                                                    ,&
              & n1,n2,n3                                                    ,&
              & x1,x2,x3,x4                                                 ,&
              & y1,y2,y3,y4                                                 ,&
              & d1,d2,d3,d4                                                 )
if (influence_err .ne. 0) then
    goto 999
endif

deallocate( d1,d2,d3,d4                                                     ,&
          & x1,x2,x3,x4                                                     ,&
          & y1,y2,y3,y4)

call func_message( interactive                                              ,&
                 & "Done!")
call func_new_line(interactive)
call func_new_line(interactive)

call func_toc( interactive, start_time                                      ,&
             & "    Time for calculating influence coefficients........:")
call func_new_line(interactive)

! CALCULATING RIGHT-HAND SIDE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

call func_tic(start_time)
call func_message( interactive                                              ,&
                 & "Calculating right-hand side...")

! allocate b to minimum size for constant doublet method
if (method .eq. 1) allocate (b(1,1))

call rhs_calc( b                                                            ,&
             & method                                                       ,&
             & panel_num                                                    ,&
             & panel_num_no_wake                                            ,&
             & interactive                                                  ,&
             & case_num                                                     ,&
             & speed_x,speed_y,speed_z                                      ,&
             & omega_x,omega_y,omega_z                                      ,&
             & n1,n2,n3                                                     ,&
             & cx,cy,cz                                                     )
if (rhs_err .ne. 0) then
    goto 999
endif

if (method .eq. 0) then
    deallocate(b)
endif

call func_message( interactive                                              ,&
                 & "Done!")
call func_new_line(interactive)
call func_new_line(interactive)

call func_toc( interactive ,start_time                                      ,&
             & "    Time for calculating right-hand side...............:")
call func_new_line(interactive)

! SOLVING SYSTEM OF EQUATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

call func_tic(start_time)
call func_message( interactive                                              ,&
                 & "Solving system of equations...")

allocate ( ipiv(panel_num_no_wake, panel_num_no_wake)                       ,&
         & stat=alloc_stat                                                  )
if (alloc_stat .ne. 0) then
    call func_message( interactive                                          ,&
                     & "    ERROR: Not enough memory for allocating permutation matrix &
                     & (main system of equations)")
    goto 999
endif
call freeresource()
! solving system of equations
if(8 == kind(realkind)) then
    call dgesv( panel_num_no_wake                                               ,&
          & case_num                                                        ,&
          & a                                                               ,&
          & panel_num_no_wake                                               ,&
          & ipiv                                                            ,&
          & rhs                                                             ,&
          & panel_num_no_wake                                               ,&
          & info_solver                                                     )
else if(4 == kind(realkind)) then 
    call sgesv( panel_num_no_wake                                               ,&
          & case_num                                                        ,&
          & a                                                               ,&
          & panel_num_no_wake                                               ,&
          & ipiv                                                            ,&
          & rhs                                                             ,&
          & panel_num_no_wake                                               ,&
          & info_solver                                                     )
else 
    call func_message( interactive                                  ,&
            & "    ERROR: no mkl for the current kind of real")
    rhs_err = 2
endif
call inputmsh( interactive, file_name)
rhs = - rhs!速度势
deallocate(a, ipiv)

call func_message( interactive                                              ,&
                 & "Done!")
call func_new_line(interactive)

if (info_solver .lt. 0) then
    call func_message( interactive                                          ,&
                     & "    ERROR: Illegal value detected in system solver")
    goto 999
elseif (info_solver .gt. 0) then
    call func_message( interactive                                          ,&
                     & "    ERROR: Factorization complete with singular solution")
    goto 999
endif

call func_new_line(interactive)
call func_toc( interactive, start_time                                      ,&
             & "    Time for solving system of equations...............:")
call func_new_line(interactive)

! POSTPROCESSING %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

call func_tic(start_time)
call func_message( interactive                                              ,&
                 & "Postprocessing...")

! calculating induced velocities
call velocities( rhs                                                        ,&
               & node_num                                                   ,&
               & panel_num                                                  ,&
               & panel_num_no_wake                                          ,&
               & case_num                                                   ,&
               & velorder                                                   ,&
               & method                                                     ,&
               & coplanarity_angle                                          ,&
               & panel_type                                                 ,&
               & interactive                                                ,&
               & cx,cy,cz                                                   ,&
               & x_node,y_node,z_node                                       ,&
               & (/l1,l2,l3/)                                               ,&
               & (/p1,p2,p3/)                                               ,&
               & (/n1,n2,n3/)                                               ,&
               & speed                                                      ,&
               & speed_x,speed_y,speed_z                                    ,&
               & omega_x,omega_y,omega_z                                    ,&
               & node1,node2,node3,node4                                    ,&
               & elem1,elem2,elem3,elem4                                    )
if (velo_err .ne. 0) then
    goto 999
endif
!求解附加质量力
rhs = - rhs
call addedmass(  rhs                                            ,&
               & S                                              ,&
               & panel_num_no_wake                              ,&
               & cx,cy,cz                                       ,&
               & (/n1,n2,n3/)                                    )

call func_message( interactive                                              ,&
                 & "Job complete!")
call func_new_line(interactive)

999 continue


    call func_new_line(interactive)

close (2)
!输出gmsh格式的速度场信息
case_num = 6
allocate(maxslipvelocity(node_num))
do j=1,case_num
    maxslipvelocity(j) = 1.E-6
    do i=1,panel_num
        maxslipvelocity(j) = max(maxslipvelocity(j), abs(vs(i,j)))
    enddo
enddo!寻找归一化的速度场
open(unit=111,file="velocity.pos",status="replace")
write(111,*) 'View "velocity" {'
case_num = 6
do i=1,panel_num
    write(111,'("VP(",E11.3,",",E11.3,",",E11.3,"){")',advance="no")cx(i),cy(i),cz(i)
    !write(111,'(E11.3,",",E11.3,",",E11.3)',advance="no") n1(i),n2(i),n3(i)
    do j=1,case_num
        write(111,'(E11.3,",",E11.3,",",E11.3)',advance="no")    &
        & vx(i,j)/maxslipvelocity(j),vy(i,j)/maxslipvelocity(j), &
        & vz(i,j)/maxslipvelocity(j)
        if(j.ne.case_num) write(111,'(",")',advance="no")
    enddo
    write(111,'("};")')
enddo
write(111,*)'TIME{1};'
write(111,*)'};'
close(111)
! ===== 输出表面+空间流场（VTK MultiBlock 格式） =====
k = case_num
if (allocated(sigma)) then
    call func_message(interactive, "Computing combined flow field (surface + volume)...")
    
    ! 计算平均面板尺寸
    gmargin = 0.0
    do jj = 1, panel_num_no_wake
        gmargin = gmargin + S(jj)
    enddo
    gmargin = sqrt(gmargin / panel_num_no_wake)  ! 特征面板边长
    
    ! 计算包围盒并扩展到 10 倍模型尺寸
    gxmin = minval(x_node(1:node_num))
    gxmax = maxval(x_node(1:node_num))
    gymin = minval(y_node(1:node_num))
    gymax = maxval(y_node(1:node_num))
    gzmin = minval(z_node(1:node_num))
    gzmax = maxval(z_node(1:node_num))
    factor = 4.5 * max(gxmax-gxmin, gymax-gymin, gzmax-gzmin)
    gxmin = gxmin - factor; gxmax = gxmax + factor
    gymin = gymin - factor; gymax = gymax + factor
    gzmin = gzmin - factor; gzmax = gzmax + factor
    gdx = gmargin; gdy = gmargin; gdz = gmargin
    gnx = nint((gxmax - gxmin) / gdx) + 1
    gny = nint((gymax - gymin) / gdy) + 1
    gnz = nint((gzmax - gzmin) / gdz) + 1
    
    fourpi = 4.0 * atan(1.0)
    n_pts = gnx * gny * gnz
    allocate(ext_pts(3, n_pts), ext_vel(3, n_pts, k), ext_phi(n_pts, k), stat=alloc_stat)
    if (alloc_stat .ne. 0) then
        call func_message(interactive, "    WARNING: Cannot allocate volume grid, skipping")
        goto 980
    endif
    ext_vel = 0.0
    ext_phi = 0.0
    
    ip = 0
    do iz = 1, gnz
        zp = gzmin + (iz-1)*gdz
        do iy = 1, gny
            yp = gymin + (iy-1)*gdy
            do ix = 1, gnx
                ip = ip + 1
                ext_pts(1, ip) = gxmin + (ix-1)*gdx
                ext_pts(2, ip) = yp
                ext_pts(3, ip) = zp
            enddo
        enddo
    enddo
    
    ! 计算体网格点速度（OpenMP 并行）
    do kk = 1, k
!$OMP PARALLEL DO PRIVATE(xp,yp,zp,rx,ry,rz,r,r3,r5,ndotr,factor,vx_tot,vy_tot,vz_tot,phi_tot,jj)
        do ip = 1, n_pts
            xp = ext_pts(1, ip)
            yp = ext_pts(2, ip)
            zp = ext_pts(3, ip)
            vx_tot = speed_x(kk) + zp*omega_y(kk) - yp*omega_z(kk)
            vy_tot = speed_y(kk) + xp*omega_z(kk) - zp*omega_x(kk)
            vz_tot = speed_z(kk) + yp*omega_x(kk) - xp*omega_y(kk)
            phi_tot = -(speed_x(kk)*xp + speed_y(kk)*yp + speed_z(kk)*zp)
            do jj = 1, panel_num_no_wake
                rx = xp - cx(jj); ry = yp - cy(jj); rz = zp - cz(jj)
                r = sqrt(rx*rx + ry*ry + rz*rz)
                if (r .lt. 1.e-10) cycle
                r3 = r * r * r
                ndotr = n1(jj)*rx + n2(jj)*ry + n3(jj)*rz
                factor = S(jj) / fourpi
                vx_tot = vx_tot + sigma(jj,kk) * factor * rx / r3
                vy_tot = vy_tot + sigma(jj,kk) * factor * ry / r3
                vz_tot = vz_tot + sigma(jj,kk) * factor * rz / r3
                r5 = r3 * r * r
                vx_tot = vx_tot + rhs(jj,kk) * factor * (3.0*ndotr*rx/r5 - n1(jj)/r3)
                vy_tot = vy_tot + rhs(jj,kk) * factor * (3.0*ndotr*ry/r5 - n2(jj)/r3)
                vz_tot = vz_tot + rhs(jj,kk) * factor * (3.0*ndotr*rz/r5 - n3(jj)/r3)
                phi_tot = phi_tot - sigma(jj,kk)*factor/r - rhs(jj,kk)*factor*ndotr/r3
            enddo
            ext_vel(1, ip, kk) = vx_tot
            ext_vel(2, ip, kk) = vy_tot
            ext_vel(3, ip, kk) = vz_tot
            ext_phi(ip, kk) = phi_tot
        enddo
!$OMP END PARALLEL DO
    enddo
    
    ! 统计表面面板数（仅三角形和四边形物面）
    n_surf = 0; tci = 0
    do i = 1, panel_num
        if (panel_type(i) .eq. 1) then
            n_surf = n_surf + 1; tci = tci + 4
        elseif (panel_type(i) .eq. 2) then
            n_surf = n_surf + 1; tci = tci + 3
        endif
    enddo
    allocate(surf_off(n_surf), surf_nv(n_surf), surf_conn(tci), stat=alloc_stat)
    if (alloc_stat .ne. 0) then
        call func_message(interactive, "    WARNING: Cannot allocate surface arrays")
        goto 975
    endif
    isf = 0; icn = 0
    do i = 1, panel_num
        if (panel_type(i) .eq. 1) then
            isf = isf + 1; surf_off(isf) = icn + 4
            surf_nv(isf) = 4
            icn = icn + 1; surf_conn(icn) = node1(i) - 1
            icn = icn + 1; surf_conn(icn) = node2(i) - 1
            icn = icn + 1; surf_conn(icn) = node3(i) - 1
            icn = icn + 1; surf_conn(icn) = node4(i) - 1
        elseif (panel_type(i) .eq. 2) then
            isf = isf + 1; surf_off(isf) = icn + 3
            surf_nv(isf) = 3
            icn = icn + 1; surf_conn(icn) = node1(i) - 1
            icn = icn + 1; surf_conn(icn) = node2(i) - 1
            icn = icn + 1; surf_conn(icn) = node3(i) - 1
        endif
    enddo
    
    ! 输出每个工况
    do kk = 1, k
        ! -- 表面 VTP 文件 --
        write(surf_name,'("surface_",I0,".vtp")') kk
        open(unit=113, file=trim(surf_name), status="replace")
        write(113,'(A)') '<?xml version="1.0"?>'
        write(113,'(A)') '<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">'
        write(113,'(A)') '<PolyData>'
        write(113,'(A,I8,A,I8,A,I8,A)') '<Piece NumberOfPoints="',node_num,&
          '" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="',n_surf,'">'
        write(113,'(A)') '<Points>'
        write(113,'(A)') '<DataArray type="Float32" NumberOfComponents="3" format="ascii">'
        do i = 1, node_num
            write(113,'(3E15.6)') x_node(i), y_node(i), z_node(i)
        enddo
        write(113,'(A)') '</DataArray></Points>'
        write(113,'(A)') '<Polys>'
        write(113,'(A)') '<DataArray type="Int32" Name="connectivity" format="ascii">'
        do i = 1, tci
            write(113,'(I8)') surf_conn(i)
        enddo
        write(113,'(A)') '</DataArray>'
        write(113,'(A)') '<DataArray type="Int32" Name="offsets" format="ascii">'
        do i = 1, n_surf
            write(113,'(I8)') surf_off(i)
        enddo
        write(113,'(A)') '</DataArray></Polys>'
        write(113,'(A)') '<CellData>'
        write(113,'(A)') '<DataArray type="Float32" Name="velocity" NumberOfComponents="3" format="ascii">'
        isf = 0
        do i = 1, panel_num
            if (panel_type(i).eq.1 .or. panel_type(i).eq.2) then
                isf = isf + 1
                if (i .le. panel_num_no_wake) then
                    write(113,'(3E15.6)') vx(i,kk), vy(i,kk), vz(i,kk)
                else
                    write(113,'(3E15.6)') 0.0, 0.0, 0.0
                endif
            endif
        enddo
        write(113,'(A)') '</DataArray>'
        write(113,'(A)') '<DataArray type="Float32" Name="potential" format="ascii">'
        isf = 0
        do i = 1, panel_num
            if (panel_type(i).eq.1 .or. panel_type(i).eq.2) then
                isf = isf + 1
                if (i .le. panel_num_no_wake) then
                    write(113,'(E15.6)') -rhs(i,kk)
                else
                    write(113,'(E15.6)') 0.0
                endif
            endif
        enddo
        write(113,'(A)') '</DataArray></CellData>'
        write(113,'(A)') '</Piece></PolyData></VTKFile>'
        close(113)
        
        ! -- 体 VTS 文件 --
        write(vol_name,'("volume_",I0,".vts")') kk
        open(unit=114, file=trim(vol_name), status="replace")
        write(114,'(A)') '<?xml version="1.0"?>'
        write(114,'(A)') '<VTKFile type="StructuredGrid" version="0.1" byte_order="LittleEndian">'
        write(114,'(A,I6,A,I6,A,I6,A)') '<StructuredGrid WholeExtent="0 ',gnx-1,' 0 ',gny-1,' 0 ',gnz-1,'">'
        write(114,'(A,I6,A,I6,A,I6,A)') '<Piece Extent="0 ',gnx-1,' 0 ',gny-1,' 0 ',gnz-1,'">'
        write(114,'(A)') '<Points>'
        write(114,'(A)') '<DataArray type="Float32" NumberOfComponents="3" format="ascii">'
        do ip = 1, n_pts
            write(114,'(3E15.6)') ext_pts(1,ip), ext_pts(2,ip), ext_pts(3,ip)
        enddo
        write(114,'(A)') '</DataArray></Points>'
        write(114,'(A)') '<PointData>'
        write(114,'(A)') '<DataArray type="Float32" Name="velocity" NumberOfComponents="3" format="ascii">'
        do ip = 1, n_pts
            write(114,'(3E15.6)') ext_vel(1,ip,kk), ext_vel(2,ip,kk), ext_vel(3,ip,kk)
        enddo
        write(114,'(A)') '</DataArray>'
        write(114,'(A)') '<DataArray type="Float32" Name="potential" format="ascii">'
        do ip = 1, n_pts
            write(114,'(E15.6)') ext_phi(ip,kk)
        enddo
        write(114,'(A)') '</DataArray></PointData>'
        write(114,'(A)') '</Piece></StructuredGrid></VTKFile>'
        close(114)
    enddo
    
    deallocate(surf_off, surf_nv, surf_conn)
975 continue
    deallocate(ext_pts, ext_vel, ext_phi)
    call func_message(interactive, "Done! surface_*.vtp + volume_*.vts written")
    write(2,*) "Volume grid: ", gnx, "x", gny, "x", gnz, " = ", n_pts, " points"
    write(2,*) "Surface panels: ", n_surf
endif
980 continue
! ===== 表面+体流场输出结束 =====

!输出gmsh网格信息
case_num = 1
allocate(meshsize(node_num))
meshsize = 0.
maximum = vs(1,1)
minimum = vs(1,1)
do i=1,panel_num
    tempmax = vs(i,1)
    do j=2,case_num
        tempmax = max(tempmax, abs(vs(i,j)))
    enddo
    meshsize(node1(i)) = max(meshsize(node1(i)), tempmax)
    meshsize(node2(i)) = max(meshsize(node2(i)), tempmax)
    meshsize(node3(i)) = max(meshsize(node3(i)), tempmax)
    if(1.eq.panel_type(i)) then!四边形单元
        meshsize(node4(i)) = max(meshsize(node4(i)), tempmax)
    endif
    maximum = max(maximum, tempmax)
    minimum = min(minimum, tempmax)
enddo
meshmax = 1.
meshmin = 0.001
meshbeta = (maximum - minimum)/(1./meshmin - 1./meshmax)
meshalpha = meshbeta/meshmax-minimum
do i = 1,node_num
    meshsize(i) = meshbeta/(meshsize(i) + meshalpha)
enddo
open(unit=111,file="remesh.pos",status="replace")
write(111,*) 'View "background mesh" {'
do i=1,panel_num
    if(1.eq.panel_type(i)) then!四边形单元
        write(111,'("SQ(")',advance="no")
    endif
    if(2.eq.panel_type(i)) then!三角形单元
        write(111,'("ST(")',advance="no")
    endif
    write(111,'(E11.3,",",E11.3,",",E11.3,",")',advance="no")x_node(node1(i)),&
            &y_node(node1(i)),z_node(node1(i))
    write(111,'(E11.3,",",E11.3,",",E11.3,",")',advance="no")x_node(node2(i)),&
            &y_node(node2(i)),z_node(node2(i))
    write(111,'(E11.3,",",E11.3,",",E11.3)'    ,advance="no")x_node(node3(i)),&
            &y_node(node3(i)),z_node(node3(i))
    if(1.eq.panel_type(i)) then!四边形单元
        write(111,'(",")',advance="no")
        write(111,'(E11.3,",",E11.3,",",E11.3)',advance="no")x_node(node4(i)),&
                &y_node(node4(i)),z_node(node4(i))
    endif
    write(111,'("){")',advance="no")
    write(111,'(E11.3,",",E11.3,",",E11.3)',advance="no")meshsize(node1(i))  ,&
                                    & meshsize(node2(i)), meshsize(node3(i))
    if(1.eq.panel_type(i)) then!四边形单元
        write(111,'(",")',advance="no")
        write(111,'(E11.3)',advance="no")meshsize(node4(i))
    endif
    write(111,'("};")')
enddo
write(111,*)'TIME{1};'
write(111,*)'};'
close(111)
! print date and time
call func_new_line(interactive)
call subr_write_time(interactive)
!mkl_intel_lp64.lib  mkl_intel_thread.lib  mkl_core.lib  libiomp5md.lib
end program apame
