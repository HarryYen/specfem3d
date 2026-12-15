!=====================================================================
!
!                          S p e c f e m 3 D
!                          -----------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                              CNRS, France
!                       and Princeton University, USA
!                 (there are currently many more authors!)
!                           (c) October 2017
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
!=====================================================================


!----
!---- test_gf_geometry -- the Cartesian source geometry kernels
!----
!---- gf_geometry and gf_geo_chain are the two files of the extraction
!---- library written for the Cartesian mesh rather than ported, so each of
!---- their pieces is checked here against something independent of it:
!----
!----   1. gf_source_xy, projection off (pass-through) and on (utm_geo):
!----      exact UTM identities on the central meridian, and symmetry
!----   2. gf_elevation_at and gf_elevation_grad_xy on a planar and a curved
!----      (quadratic) elevation field sampled at the GLL points of a
!----      sheared element: both are polynomials the element reproduces, so
!----      value and gradient must be exact to rounding
!----   3. gf_depth_update
!----   4. gf_source_nu
!----   5. gf_source_jacobian, projection on and off, depth and z mode,
!----      through the production route (locate, interpolated elevation,
!----      its gradient) against centred finite differences of the forward
!----      map with an analytic elevation, to 1e-6 relative
!----   6. the 27-anchor consistency check at UTM magnitudes in float32: an
!----      affine and a trilinear (twisted) element pass GF_ANCHOR_TOL *
!----      length_scale, a cubically distorted one fails it
!----   7. gf_find_local_coords: recovery of a known local position in the
!----      float32 element, and the solver's +-1.01 clamp for a point outside
!----
!---- Tier 1: no database, no HDF5, no MPI.
!----

  program test_gf_geometry

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM,GAUSSALPHA,GAUSSBETA,ILONGLAT2UTM,CUSTOM_REAL

  use gf_par, only: t_gfdb,GF_OK,GF_ERR_ARG,GF_ANCHOR_TOL,GF_XI_TOL,GF_NGNOD

  use gf_shared_params, only: gf_init_shared_params

  use gf_shape3D, only: gf_shape3D_map

  use gf_geometry, only: gf_source_xy,gf_elevation_at,gf_elevation_grad_xy,gf_depth_update, &
                         gf_source_nu,gf_find_local_coords,gf_gather_anchors

  use gf_geo_chain, only: gf_source_jacobian

  use gf_manufactured, only: gf_report,gf_report_true,gf_lcg_seed,gf_rand_range,gf_quiet_nan

  implicit none

  ! the element of sections 2, 5, 6 and 7: centred near UTM magnitudes,
  ! 2 km x 2 km x 1 km, sheared so that no axis is aligned
  double precision, parameter :: X0 = 4.0d5, Y0 = 3.7d6, Z0 = -4.0d3
  double precision, dimension(NDIM,NDIM), parameter :: A = reshape( &
    (/ 1000.d0,   50.d0,   0.d0, &
        -30.d0, 1000.d0,   0.d0, &
         10.d0,   20.d0, 500.d0 /), (/ NDIM,NDIM /))

  double precision, dimension(NGLLX) :: xigll,wxgll
  double precision, dimension(NGLLY) :: yigll,wygll
  double precision, dimension(NGLLZ) :: zigll,wzgll

  ! centre of the analytic elevation field of section 5, set per case
  double precision :: xc_saved,yc_saved

  integer :: nfail

  nfail = 0
  xc_saved = 0.d0
  yc_saved = 0.d0

  write(*,*)
  write(*,*) '******************************'
  write(*,*) 'test_gf_geometry'
  write(*,*) '******************************'
  write(*,*)

  call zwgljd(xigll,wxgll,NGLLX,GAUSSALPHA,GAUSSBETA)
  call zwgljd(yigll,wygll,NGLLY,GAUSSALPHA,GAUSSBETA)
  call zwgljd(zigll,wzgll,NGLLZ,GAUSSALPHA,GAUSSBETA)

  call test_source_xy(nfail)
  call test_elevation(nfail)
  call test_depth_update(nfail)
  call test_nu(nfail)
  call test_jacobian(nfail)
  call test_anchors(nfail)
  call test_local_coords(nfail)

  write(*,*)
  if (nfail == 0) then
    write(*,*) 'test_gf_geometry: all assertions passed'
  else
    write(*,*) 'test_gf_geometry: ',nfail,' assertion(s) FAILED'
    stop 1
  endif
  write(*,*)

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine set_projection(suppress,zone)

! installs SUPPRESS_UTM_PROJECTION and UTM_PROJECTION_ZONE as gf_open would

  implicit none

  logical, intent(in) :: suppress
  integer, intent(in) :: zone

  ! local parameters
  type(t_gfdb) :: db
  integer :: ier

  db%suppress_utm = suppress
  db%utm_zone = zone
  call gf_init_shared_params(db,ier)
  if (ier /= GF_OK) stop 'test_gf_geometry: gf_init_shared_params failed'

  end subroutine set_projection

!
!-------------------------------------------------------------------------------------------------
!

  subroutine build_element(xc,yc,zc,twist,cubic,xyz)

! GLL coordinates of the test element: affine about (xc,yc,zc), plus a
! trilinear twist (in the 27-node space) and a cubic distortion (not)

  implicit none

  double precision, intent(in) :: xc,yc,zc,twist,cubic
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ), intent(out) :: xyz

  ! local parameters
  double precision :: xi,eta,gam
  integer :: i,j,k

  do k = 1,NGLLZ
    do j = 1,NGLLY
      do i = 1,NGLLX
        xi = xigll(i) ; eta = yigll(j) ; gam = zigll(k)
        xyz(:,i,j,k) = A(:,1)*xi + A(:,2)*eta + A(:,3)*gam
        xyz(1,i,j,k) = xc + xyz(1,i,j,k) + twist*40.d0*xi*eta*gam + cubic*xi**3
        xyz(2,i,j,k) = yc + xyz(2,i,j,k) - twist*25.d0*xi*eta*gam
        xyz(3,i,j,k) = zc + xyz(3,i,j,k) + twist*15.d0*xi*eta*gam
      enddo
    enddo
  enddo

  end subroutine build_element

!
!-------------------------------------------------------------------------------------------------
!

  double precision function h_field(curved,x,y,xc,yc)

! analytic elevation: planar, or planar plus a quadratic

  implicit none

  logical, intent(in) :: curved
  double precision, intent(in) :: x,y,xc,yc

  ! local parameters
  double precision :: dx,dy

  dx = x - xc
  dy = y - yc
  h_field = 120.d0 + 0.03d0*dx - 0.02d0*dy
  if (curved) h_field = h_field + 2.d-5*dx*dx - 1.d-5*dx*dy + 3.d-5*dy*dy

  end function h_field

!
!-------------------------------------------------------------------------------------------------
!

  subroutine h_grad(curved,x,y,xc,yc,g)

  implicit none

  logical, intent(in) :: curved
  double precision, intent(in) :: x,y,xc,yc
  double precision, dimension(2), intent(out) :: g

  ! local parameters
  double precision :: dx,dy

  dx = x - xc
  dy = y - yc
  g(1) = 0.03d0
  g(2) = -0.02d0
  if (curved) then
    g(1) = g(1) + 4.d-5*dx - 1.d-5*dy
    g(2) = g(2) - 1.d-5*dx + 6.d-5*dy
  endif

  end subroutine h_grad

!
!-------------------------------------------------------------------------------------------------
!

  subroutine sample_elevation(curved,xyz,xc,yc,elev)

! the stored elevation: the field evaluated at each GLL point's (x, y)

  implicit none

  logical, intent(in) :: curved
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ), intent(in) :: xyz
  double precision, intent(in) :: xc,yc
  double precision, dimension(NGLLX,NGLLY,NGLLZ), intent(out) :: elev

  ! local parameters
  integer :: i,j,k

  do k = 1,NGLLZ
    do j = 1,NGLLY
      do i = 1,NGLLX
        elev(i,j,k) = h_field(curved,xyz(1,i,j,k),xyz(2,i,j,k),xc,yc)
      enddo
    enddo
  enddo

  end subroutine sample_elevation

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_source_xy(nfail)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision :: x,y,xr,yr,lon,lat,xp,xm,yp,ym

  write(*,*) '1. gf_source_xy'

  ! no projection: (latorUTM, longorUTM) -> (y, x), unchanged
  call set_projection(.true.,11)
  call gf_source_xy(3.7d6,4.0d5,x,y)
  call gf_report_true('   suppressed: x = longorUTM, y = latorUTM',x == 4.0d5 .and. y == 3.7d6,nfail)

  ! UTM zone 11, central meridian -117: x = 500 km at every latitude,
  ! y = 0 on the equator, and x - 500 km odd about the meridian
  call set_projection(.false.,11)
  call gf_source_xy(34.d0,-117.d0,x,y)
  call gf_report('   zone 11: x on the central meridian',abs(x - 5.d5),1.d-6,nfail)
  call gf_source_xy(0.d0,-117.d0,x,y)
  call gf_report('   zone 11: y on the equator         ',abs(y),1.d-6,nfail)
  call gf_source_xy(34.d0,-117.d0 + 0.7d0,xp,yp)
  call gf_source_xy(34.d0,-117.d0 - 0.7d0,xm,ym)
  call gf_report('   zone 11: x symmetric, m          ',abs((xp - 5.d5) + (xm - 5.d5)),1.d-6,nfail)
  call gf_report('   zone 11: y symmetric, m          ',abs(yp - ym),1.d-6,nfail)

  ! and the same call as the solver's, bit for bit
  call set_projection(.false.,51)
  call gf_source_xy(23.5d0,121.d0,x,y)
  lat = 23.5d0 ; lon = 121.d0 ; xr = 0.d0 ; yr = 0.d0
  call utm_geo(lon,lat,xr,yr,ILONGLAT2UTM)
  call gf_report_true('   zone 51: identical to utm_geo     ',x == xr .and. y == yr,nfail)
  call gf_report_true('   zone 51: Taiwan northing plausible',y > 2.55d6 .and. y < 2.65d6,nfail)

  end subroutine test_source_xy

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_elevation(nfail)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz
  double precision, dimension(NGLLX,NGLLY,NGLLZ) :: elev
  double precision, dimension(GF_NGNOD) :: xelm,yelm,zelm
  double precision, dimension(NDIM) :: xp,gl
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision, dimension(2) :: gxy,gref
  double precision :: xi,eta,gam,jac,h,errh,errg
  integer :: ier,n,ic
  logical :: curved

  write(*,*) '2. gf_elevation_at, gf_elevation_grad_xy'

  call build_element(X0,Y0,Z0,0.d0,0.d0,xyz)
  call gf_gather_anchors(xyz,xelm,yelm,zelm)

  do ic = 1,2
    curved = (ic == 2)
    call sample_elevation(curved,xyz,X0,Y0,elev)

    call gf_lcg_seed(2718 + ic)
    errh = 0.d0
    errg = 0.d0
    do n = 1,25
      xi = gf_rand_range(-1.d0,1.d0)
      eta = gf_rand_range(-1.d0,1.d0)
      gam = gf_rand_range(-1.d0,1.d0)
      call gf_shape3D_map(xelm,yelm,zelm,xi,eta,gam,xp,jinv,jac,ier)
      call gf_elevation_at(elev,xi,eta,gam,h,gl)
      call gf_elevation_grad_xy(gl,jinv,gxy)
      call h_grad(curved,xp(1),xp(2),X0,Y0,gref)
      errh = max(errh,abs(h - h_field(curved,xp(1),xp(2),X0,Y0)))
      errg = max(errg,abs(gxy(1) - gref(1)),abs(gxy(2) - gref(2)))
    enddo

    if (curved) then
      call gf_report('   curved: h, m           ',errh,1.d-8,nfail)
      call gf_report('   curved: dh/dx, dh/dy   ',errg,1.d-11,nfail)
    else
      call gf_report('   planar: h, m           ',errh,1.d-8,nfail)
      call gf_report('   planar: dh/dx, dh/dy   ',errg,1.d-11,nfail)
    endif
  enddo

  end subroutine test_elevation

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_depth_update(nfail)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision :: z
  logical :: conv
  integer :: ier

  write(*,*) '3. gf_depth_update'

  call gf_depth_update(150.d0,30000.d0,-29849.95d0,1000.d0,z,conv,ier)
  call gf_report_true('   z = h - depth          ',ier == GF_OK .and. z == 150.d0 - 30000.d0,nfail)
  call gf_report_true('   0.05 m change, 1 km element: converged',conv,nfail)

  call gf_depth_update(150.d0,30000.d0,-29851.d0,1000.d0,z,conv,ier)
  call gf_report_true('   1 m change, 1 km element: not converged',.not. conv,nfail)

  call gf_depth_update(150.d0,30000.d0,0.d0,0.d0,z,conv,ier)
  call gf_report_true('   element size 0 refused',ier == GF_ERR_ARG,nfail)

  end subroutine test_depth_update

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_nu(nfail)

! rows N, E, Z: (N, E, Z) components map to mesh (x, y, z) = (E, N, Z)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision, dimension(NDIM,NDIM) :: nu
  double precision, dimension(NDIM) :: f
  integer :: i

  write(*,*) '4. gf_source_nu'

  call gf_source_nu(nu)
  ! the force (N, E, Z) = (1, 2, 3), as gf_force_direction contracts it
  do i = 1,NDIM
    f(i) = nu(1,i)*1.d0 + nu(2,i)*2.d0 + nu(3,i)*3.d0
  enddo
  call gf_report_true('   (N,E,Z) = (1,2,3) -> (x,y,z) = (2,1,3)', &
                      f(1) == 2.d0 .and. f(2) == 1.d0 .and. f(3) == 3.d0,nfail)

  end subroutine test_nu

!
!-------------------------------------------------------------------------------------------------
!

  subroutine forward_map(use_z,c,xyz)

! the source position from (c1, c2, c3), with the analytic curved elevation
! centred at (xc_saved, yc_saved); the projection is whatever
! set_projection installed last

  implicit none

  logical, intent(in) :: use_z
  double precision, dimension(3), intent(in) :: c
  double precision, dimension(NDIM), intent(out) :: xyz

  call gf_source_xy(c(1),c(2),xyz(1),xyz(2))
  if (use_z) then
    xyz(3) = c(3)
  else
    xyz(3) = h_field(.true.,xyz(1),xyz(2),xc_saved,yc_saved) - 1000.d0*c(3)
  endif

  end subroutine forward_map

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_jacobian(nfail)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz
  double precision, dimension(NGLLX,NGLLY,NGLLZ) :: elev
  double precision, dimension(GF_NGNOD) :: xelm,yelm,zelm
  double precision, dimension(NDIM,3) :: J,Jfd
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision, dimension(NDIM) :: target,xfound,gl,xp,xm
  double precision, dimension(3) :: c,cp,cm,step
  double precision, dimension(2) :: gxy
  double precision :: xs,ys,xi,eta,gam,jac,h,err,colnorm
  integer :: ier,icase,a
  logical :: suppress,use_z
  character(len=48) :: label

  write(*,*) '5. gf_source_jacobian against finite differences'

  do icase = 1,4
    suppress = (icase == 1 .or. icase == 2)
    use_z = (icase == 2 .or. icase == 4)

    if (suppress) then
      call set_projection(.true.,11)
      c = (/ 3.7003d6, 4.0004d5, 3.2d0 /)
      step = (/ 1.d0, 1.d0, 1.d-3 /)
    else
      call set_projection(.false.,11)
      c = (/ 33.43d0, -118.07d0, 3.2d0 /)
      step = (/ 1.d-4, 1.d-4, 1.d-3 /)
    endif
    if (use_z) then
      c(3) = -3.6d3
      step(3) = 1.d0
    endif

    ! an element around the projected source, and its elevation
    call gf_source_xy(c(1),c(2),xs,ys)
    xc_saved = xs - 40.d0
    yc_saved = ys + 25.d0
    call build_element(xs,ys,0.d0,1.d0,0.d0,xyz)
    call sample_elevation(.true.,xyz,xc_saved,yc_saved,elev)
    call gf_gather_anchors(xyz,xelm,yelm,zelm)

    ! the production route: map, locate, interpolated elevation gradient
    call forward_map(use_z,c,target)
    ! keep the target inside the element vertically (z is irrelevant to h)
    target(3) = 0.d0
    call gf_find_local_coords(xelm,yelm,zelm,xigll,yigll,zigll,target,3,3,3, &
                              xi,eta,gam,xfound,jinv,jac,ier)
    call gf_elevation_at(elev,xi,eta,gam,h,gl)
    call gf_elevation_grad_xy(gl,jinv,gxy)
    call gf_source_jacobian(suppress,use_z,c(1),c(2),c(3),gxy,J,ier)

    ! centred differences of the forward map with the analytic elevation
    do a = 1,3
      cp = c ; cm = c
      cp(a) = c(a) + step(a)
      cm(a) = c(a) - step(a)
      call forward_map(use_z,cp,xp)
      call forward_map(use_z,cm,xm)
      Jfd(:,a) = (xp - xm) / (2.d0*step(a))
    enddo

    err = 0.d0
    do a = 1,3
      colnorm = sqrt(sum(Jfd(:,a)**2))
      err = max(err,sqrt(sum((J(:,a) - Jfd(:,a))**2))/colnorm)
    enddo

    write(label,'(a,l1,a,l1)') '   suppress_utm=',suppress,', use_z=',use_z
    call gf_report(label,err,1.d-6,nfail)
    if (.not. use_z) then
      call gf_report_true('     dz/ddepth = -1000',J(3,3) == -1000.d0,nfail)
    else
      call gf_report_true('     dz/dz = 1, no coupling',J(3,3) == 1.d0 .and. J(3,1) == 0.d0 &
                          .and. J(3,2) == 0.d0,nfail)
    endif
  enddo

  call gf_source_jacobian(.true.,.false.,gf_quiet_nan(),0.d0,0.d0,(/ 0.d0,0.d0 /),J,ier)
  call gf_report_true('   NaN coordinate refused',ier == GF_ERR_ARG,nfail)

  end subroutine test_jacobian


!
!-------------------------------------------------------------------------------------------------
!

  double precision function anchor_residual(xyz)

! worst |27-anchor map - stored point| over the GLL points, in m

  implicit none

  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ), intent(in) :: xyz

  ! local parameters
  double precision, dimension(GF_NGNOD) :: xelm,yelm,zelm
  double precision, dimension(NDIM) :: xp
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision :: jac
  integer :: i,j,k,ier

  call gf_gather_anchors(xyz,xelm,yelm,zelm)

  anchor_residual = 0.d0
  do k = 1,NGLLZ
    do j = 1,NGLLY
      do i = 1,NGLLX
        call gf_shape3D_map(xelm,yelm,zelm,xigll(i),yigll(j),zigll(k),xp,jinv,jac,ier)
        anchor_residual = max(anchor_residual,maxval(abs(xp - xyz(:,i,j,k))))
      enddo
    enddo
  enddo

  end function anchor_residual

!
!-------------------------------------------------------------------------------------------------
!

  subroutine to_float32(xyz)

! the database stores coordinates as real(CUSTOM_REAL) = float32

  implicit none

  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ), intent(inout) :: xyz

  xyz = dble(real(xyz,kind=4))

  end subroutine to_float32

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_anchors(nfail)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz
  double precision :: tol,res,length_scale

  write(*,*) '6. the 27-anchor check at UTM magnitudes, float32 storage'

  if (CUSTOM_REAL /= 4) write(*,*) '   (note: this build has CUSTOM_REAL = ',CUSTOM_REAL,')'

  call build_element(X0,Y0,Z0,0.d0,0.d0,xyz)
  call to_float32(xyz)
  length_scale = maxval(abs(xyz))
  tol = GF_ANCHOR_TOL * length_scale
  res = anchor_residual(xyz)
  write(*,'(a,es12.4,a,es12.4,a)') '    affine residual ',res,' m, tolerance ',tol,' m'
  call gf_report('   affine element passes      ',res,tol,nfail)

  call build_element(X0,Y0,Z0,1.d0,0.d0,xyz)
  call to_float32(xyz)
  res = anchor_residual(xyz)
  call gf_report('   trilinear twist passes     ',res,tol,nfail)

  call build_element(X0,Y0,Z0,0.d0,100.d0,xyz)
  call to_float32(xyz)
  res = anchor_residual(xyz)
  write(*,'(a,es12.4,a)') '    distorted residual ',res,' m'
  call gf_report_true('   cubic distortion fails     ',res > tol,nfail)

  end subroutine test_anchors

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_local_coords(nfail)

  implicit none

  integer, intent(inout) :: nfail

  ! local parameters
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz
  double precision, dimension(GF_NGNOD) :: xelm,yelm,zelm
  double precision, dimension(NDIM) :: target,xfound
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision :: xi,eta,gam,xi0,eta0,gam0,jac,errxi,errd
  integer :: ier,n

  write(*,*) '7. gf_find_local_coords'

  call build_element(X0,Y0,Z0,1.d0,0.d0,xyz)
  call to_float32(xyz)
  call gf_gather_anchors(xyz,xelm,yelm,zelm)

  call gf_lcg_seed(31415)
  errxi = 0.d0
  errd = 0.d0
  do n = 1,25
    xi0 = gf_rand_range(-0.95d0,0.95d0)
    eta0 = gf_rand_range(-0.95d0,0.95d0)
    gam0 = gf_rand_range(-0.95d0,0.95d0)
    call gf_shape3D_map(xelm,yelm,zelm,xi0,eta0,gam0,target,jinv,jac,ier)
    call gf_find_local_coords(xelm,yelm,zelm,xigll,yigll,zigll,target,3,3,3, &
                              xi,eta,gam,xfound,jinv,jac,ier)
    errxi = max(errxi,abs(xi - xi0),abs(eta - eta0),abs(gam - gam0))
    errd = max(errd,sqrt(sum((xfound - target)**2)))
  enddo
  call gf_report('   local coordinates recovered ',errxi,1.d-6,nfail)
  call gf_report('   distance to target, m       ',errd,1.d-3,nfail)

  ! a point 1.5 half-widths along +x: the iterate stops at the clamp
  call gf_shape3D_map(xelm,yelm,zelm,0.d0,0.d0,0.d0,target,jinv,jac,ier)
  target(:) = target(:) + 1.5d0*A(:,1)
  call gf_find_local_coords(xelm,yelm,zelm,xigll,yigll,zigll,target,3,3,3, &
                            xi,eta,gam,xfound,jinv,jac,ier)
  call gf_report_true('   outside point: xi clamped at 1.01',abs(xi - 1.01d0) < 1.d-12,nfail)
  call gf_report_true('   GF_XI_TOL is the clamp, 1.01',GF_XI_TOL == 1.01d0,nfail)

  end subroutine test_local_coords

  end program test_gf_geometry
