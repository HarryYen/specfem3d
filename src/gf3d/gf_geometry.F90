!=====================================================================
!
!                       S p e c f e m 3 D  G l o b e
!                       ----------------------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                        Princeton University, USA
!                and CNRS / University of Marseille, France
!                 (there are currently many more authors!)
! (c) Princeton University and CNRS / University of Marseille, April 2014
!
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
!---- Source geometry in a Cartesian mesh: source-file coordinates to mesh
!---- coordinates, the free-surface elevation above a point, and the local
!---- coordinates of a point inside one element.
!----
!---- The solver places a source in two steps: get_elevation_and_z_coordinate
!---- (get_elevation.f90) projects latorUTM/longorUTM with utm_geo() and,
!---- unless USE_SOURCES_RECEIVERS_Z is set, turns depth into
!----
!----     z = elevation(x,y) - depth
!----
!---- with elevation() the solver's approximate free-surface height; then
!---- locate_point_in_mesh (locate_point.f90) finds the element and its
!---- local coordinates. The library cannot call the first step: it needs
!---- the whole free surface. The database stores, per element, the
!---- elevation the solver would use above each GLL point (spec 5.3), so
!---- this module provides the database-free pieces of the same procedure,
!---- and the locator (gf_locate, which reads elements) iterates them:
!----
!----   gf_source_xy      (latorUTM, longorUTM) -> (x, y), through utm_geo
!----   gf_elevation_at   the stored elevation interpolated at (xi,eta,gamma),
!----                     and its derivatives in the local coordinates
!----   gf_elevation_grad_xy  those derivatives turned into dh/dx, dh/dy
!----   gf_depth_update   z = h - depth, and whether z has settled
!----
!---- The iteration exists because h is read from the element that contains
!---- (x, y, z), and z depends on h; it converges in one or two steps since
!---- the stored elevation hardly changes with z.
!----
!---- gf_find_local_coords is find_local_coordinates() of the Cartesian
!---- solver (locate_point.f90:431-640) with the solver's module arrays turned
!---- into arguments and recompute_jacobian replaced by gf_shape3D_map.
!----
!---- No `use hdf5`, no `use specfem_par`: this is a kernel module.
!----

  module gf_geometry

  use gf_par, only: gf_set_error,GF_OK,GF_ERR_ARG

  use gf_shape3D, only: gf_shape3D_map

  implicit none

  private

  public :: gf_source_xy
  public :: gf_elevation_at
  public :: gf_elevation_grad_xy
  public :: gf_depth_update
  public :: gf_source_nu
  public :: gf_find_local_coords
  public :: gf_gather_anchors

  ! gf_depth_update's convergence test, relative to the element size: 1e-4
  ! of a 1 km element is 0.1 m, below the float32 resolution of the stored
  ! coordinates at UTM magnitudes
  double precision, parameter :: GF_DEPTH_TOL = 1.d-4

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_source_xy(c1,c2,x,y)

! the mesh (x, y) of a source file's latorUTM (c1) and longorUTM (c2)
!
! The same call as get_elevation.f90:68. utm_geo() returns its input
! unchanged when SUPPRESS_UTM_PROJECTION is set, so a mesh in plain metres
! needs no branch here; gf_shared_params installs the zone and the flag.

  use constants, only: ILONGLAT2UTM

  implicit none

  double precision, intent(in) :: c1,c2
  double precision, intent(out) :: x,y

  ! local parameters
  ! utm_geo declares all four coordinates intent(inout)
  double precision :: lon,lat

  lat = c1
  lon = c2
  x = 0.d0
  y = 0.d0

  call utm_geo(lon,lat,x,y,ILONGLAT2UTM)

  end subroutine gf_source_xy

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_elevation_at(elevation_e,xi,eta,gamma,h,grad_local)

! the stored free-surface elevation of one element at a local position
!
!   h = SUM_ijk elevation_e(i,j,k) l_i(xi) l_j(eta) l_k(gamma)
!
! with the GLL Lagrange basis of gf_interp, and its derivatives with
! respect to xi, eta and gamma. The samples are the solver's elevation
! above each GLL point (spec 5.3), so h reproduces the solver's value
! exactly where that is a polynomial of the element's degree (a planar
! surface) and approximates it otherwise (spec A9).

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM

  use gf_interp, only: gf_interp_weights_deriv

  implicit none

  double precision, dimension(NGLLX,NGLLY,NGLLZ), intent(in) :: elevation_e
  double precision, intent(in) :: xi,eta,gamma
  double precision, intent(out) :: h
  double precision, dimension(NDIM), intent(out) :: grad_local

  ! local parameters
  double precision, dimension(NGLLX) :: hxi,hpxi
  double precision, dimension(NGLLY) :: heta,hpeta
  double precision, dimension(NGLLZ) :: hgam,hpgam
  double precision :: e
  integer :: i,j,k

  call gf_interp_weights_deriv(xi,eta,gamma,hxi,hpxi,heta,hpeta,hgam,hpgam)

  h = 0.d0
  grad_local(:) = 0.d0
  do k = 1,NGLLZ
    do j = 1,NGLLY
      do i = 1,NGLLX
        e = elevation_e(i,j,k)
        h = h + e * hxi(i)*heta(j)*hgam(k)
        grad_local(1) = grad_local(1) + e * hpxi(i)*heta(j)*hgam(k)
        grad_local(2) = grad_local(2) + e * hxi(i)*hpeta(j)*hgam(k)
        grad_local(3) = grad_local(3) + e * hxi(i)*heta(j)*hpgam(k)
      enddo
    enddo
  enddo

  end subroutine gf_elevation_at

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_elevation_grad_xy(grad_local,jinv,grad_xy)

! dh/dx and dh/dy from the local derivatives of gf_elevation_at
!
!   dh/dx_m = SUM_b dh/dxi_b dxi_b/dx_m
!
! with jinv the element's inverse Jacobian at the point, rows xi/eta/gamma
! and columns x/y/z, as gf_shape3D_map and gf_find_local_coords return it.
! These are the derivatives at fixed z, which is what the source position
! z = h(x,y) - depth needs.

  use constants, only: NDIM

  implicit none

  double precision, dimension(NDIM), intent(in) :: grad_local
  double precision, dimension(NDIM,NDIM), intent(in) :: jinv
  double precision, dimension(2), intent(out) :: grad_xy

  ! local parameters
  integer :: m

  do m = 1,2
    grad_xy(m) = grad_local(1)*jinv(1,m) + grad_local(2)*jinv(2,m) + grad_local(3)*jinv(3,m)
  enddo

  end subroutine gf_elevation_grad_xy

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_depth_update(h,depth_m,z_old,elem_size,z_new,converged,ierr)

! one step of the depth -> z iteration
!
!   z_new = h - depth_m          (get_elevation.f90: z = elevation - depth)
!   converged = |z_new - z_old| < GF_DEPTH_TOL * elem_size
!
! depth_m is the source file's depth converted to m (the file gives km).

  implicit none

  double precision, intent(in) :: h,depth_m,z_old,elem_size
  double precision, intent(out) :: z_new
  logical, intent(out) :: converged
  integer, intent(out) :: ierr

  z_new = h - depth_m
  converged = .false.

  if (elem_size <= 0.d0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_depth_update: the element size must be positive')
    return
  endif

  converged = (abs(z_new - z_old) < GF_DEPTH_TOL * elem_size)

  ierr = GF_OK

  end subroutine gf_depth_update

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_source_nu(nu)

! orientation matrix of a source: rows are North, East and vertical (up),
! each in mesh x/y/z
!
! The Cartesian solver's nu_source for a buried point is the identity with
! rows East, North, Up (locate_point.f90, define_station_rotation_matrix).
! The library keeps globe's row order N, E, Z, which gf_force_direction and
! the stored force components (N, E, Z) use, so its rows are those of the
! identity in the order y, x, z: N -> y, E -> x, Z -> z.

  use constants, only: NDIM

  implicit none

  double precision, dimension(NDIM,NDIM), intent(out) :: nu

  nu(:,:) = 0.d0
  ! North
  nu(1,2) = 1.d0
  ! East
  nu(2,1) = 1.d0
  ! Up
  nu(3,3) = 1.d0

  end subroutine gf_source_nu

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_gather_anchors(xyz_elem,xelm,yelm,zelm)

! extracts the 27 anchor coordinates from a stored element
!
! The solver reaches its anchors through ibool and the anchor_ia* tables
! (locate_point.f90:467-472); here the element is already a dense
! xyz(3,NGLLX,NGLLY,NGLLZ) array, so the same tables index it directly.
! hex_nodes_anchor_ijk_NGLL() is called rather than a hand-written table
! so that a future reordering of the 27 nodes changes both this and
! gf_shape3D_functions together.
!
! Always 27 anchors, whatever the mesh's NGNOD: an 8-node element's map is
! trilinear, which the 27-node map reproduces exactly.

  use constants, only: NGLLX,NGLLY,NGLLZ

  use gf_par, only: NGNOD => GF_NGNOD

  implicit none

  double precision, dimension(3,NGLLX,NGLLY,NGLLZ), intent(in) :: xyz_elem
  double precision, dimension(NGNOD), intent(out) :: xelm,yelm,zelm

  ! local parameters
  integer, dimension(NGNOD) :: anchor_iax,anchor_iay,anchor_iaz
  integer :: ia

  call hex_nodes_anchor_ijk_NGLL(NGNOD,anchor_iax,anchor_iay,anchor_iaz,NGLLX,NGLLY,NGLLZ)

  do ia = 1,NGNOD
    xelm(ia) = xyz_elem(1,anchor_iax(ia),anchor_iay(ia),anchor_iaz(ia))
    yelm(ia) = xyz_elem(2,anchor_iax(ia),anchor_iay(ia),anchor_iaz(ia))
    zelm(ia) = xyz_elem(3,anchor_iax(ia),anchor_iay(ia),anchor_iaz(ia))
  enddo

  end subroutine gf_gather_anchors

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_find_local_coords(xelm,yelm,zelm,xigll,yigll,zigll, &
                                  xyz_target,ix0,iy0,iz0, &
                                  xi,eta,gamma,xyz,jinv,jacobian,ierr)

! Newton iteration for the local coordinates of a point inside one element
!
! This is the Cartesian solver's find_local_coordinates()
! (locate_point.f90:431-640) with its module arrays -- ibool,
! xstore/ystore/zstore, anchor_ia*, xigll -- turned into arguments, and
! recompute_jacobian replaced by gf_shape3D_map. Everything numerical is
! preserved deliberately, because matching the solver's element choice is
! the point of the containment rule in gf_par (GF_XI_TOL):
!
!   * NUM_ITER iterations, no residual-based convergence test;
!   * an iterate that is *worse* than the previous one ends the loop, leaving
!     xi/eta/gamma at the values that produced it;
!   * a step longer than 1 in (dxi,deta,dgamma) is damped by 0.33333333333;
!   * each coordinate is clamped to +-1.01 after every update (globe: 1.10);
!   * the refinement pass: if the best squared distance is still above
!     1 m^2 and the point is inside the element, restart from a 1e-4 offset
!     for up to NUM_ITER more iterations, stopping at the clamp or below
!     1e-10 m^2. These two thresholds are the solver's, in m^2, and are kept
!     absolute: the coordinates here are the same metres, and a scaled
!     threshold would make different choices than the solver;
!   * a final map so the returned xyz is consistent with the returned
!     xi/eta/gamma rather than with the last iterate.

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM,NUM_ITER,HUGEVAL

  use gf_par, only: NGNOD => GF_NGNOD

  implicit none

  double precision, dimension(NGNOD), intent(in) :: xelm,yelm,zelm
  double precision, dimension(NGLLX), intent(in) :: xigll
  double precision, dimension(NGLLY), intent(in) :: yigll
  double precision, dimension(NGLLZ), intent(in) :: zigll
  double precision, dimension(NDIM), intent(in) :: xyz_target
  integer, intent(in) :: ix0,iy0,iz0
  double precision, intent(out) :: xi,eta,gamma
  double precision, dimension(NDIM), intent(out) :: xyz
  double precision, dimension(NDIM,NDIM), intent(out) :: jinv
  double precision, intent(out) :: jacobian
  integer, intent(out) :: ierr

  ! local parameters
  integer :: iter_loop
  double precision :: dx,dy,dz
  double precision :: d_sq,d_min_sq
  double precision :: dxi,deta,dgamma

  ! use initial guess in xi and eta
  xi = xigll(ix0)
  eta = yigll(iy0)
  gamma = zigll(iz0)

  d_min_sq = HUGEVAL

  ! iterate to solve the non linear system
  do iter_loop = 1,NUM_ITER

    ! recompute Jacobian for the new point
    call gf_shape3D_map(xelm,yelm,zelm,xi,eta,gamma,xyz,jinv,jacobian,ierr)
    if (ierr /= GF_OK) return

    ! compute distance to target location
    dx = - (xyz(1) - xyz_target(1))
    dy = - (xyz(2) - xyz_target(2))
    dz = - (xyz(3) - xyz_target(3))

    ! distance squared
    d_sq = dx*dx + dy*dy + dz*dz

    ! compute increments
    if (d_sq < d_min_sq) then
      d_min_sq = d_sq

      dxi = jinv(1,1)*dx + jinv(1,2)*dy + jinv(1,3)*dz
      deta = jinv(2,1)*dx + jinv(2,2)*dy + jinv(2,3)*dz
      dgamma = jinv(3,1)*dx + jinv(3,2)*dy + jinv(3,3)*dz
    else
      ! new position is worse than old one, no change necessary
      ! stop, no further improvements
      exit
    endif

    ! decreases step length if step is large
    if ((dxi*dxi + deta*deta + dgamma*dgamma) > 1.0d0) then
      dxi = dxi * 0.33333333333d0
      deta = deta * 0.33333333333d0
      dgamma = dgamma * 0.33333333333d0
    endif

    ! update values
    xi = xi + dxi
    eta = eta + deta
    gamma = gamma + dgamma

    ! impose that we stay in that element
    ! (the Cartesian solver is more conservative here than globe's 1.10)
    if (abs(xi) > 1.01d0) xi = sign(1.01d0,xi)
    if (abs(eta) > 1.01d0) eta = sign(1.01d0,eta)
    if (abs(gamma) > 1.01d0) gamma = sign(1.01d0,gamma)

  ! end of non linear iterations
  enddo

  ! position refinements
  ! check distance and add more refinement if too far off
  if (d_min_sq > 1.d0) then
    ! only refine if still within element
    if (abs(xi) <= 1.d0 .and. abs(eta) <= 1.d0 .and. abs(gamma) <= 1.d0) then
      ! moves point slightly off current position
      ! this will start a new gradient descent, but closer to target position than initial guess
      xi = xi + 0.0001d0
      eta = eta + 0.0001d0
      gamma = gamma + 0.0001d0
      d_min_sq = HUGEVAL

      ! iterate to solve the non linear system
      do iter_loop = 1,NUM_ITER

        ! recompute Jacobian for the new point
        call gf_shape3D_map(xelm,yelm,zelm,xi,eta,gamma,xyz,jinv,jacobian,ierr)
        if (ierr /= GF_OK) return

        ! compute distance to target location
        dx = - (xyz(1) - xyz_target(1))
        dy = - (xyz(2) - xyz_target(2))
        dz = - (xyz(3) - xyz_target(3))

        ! distance squared
        d_sq = dx*dx + dy*dy + dz*dz

        ! compute increments
        if (d_sq < d_min_sq) then
          d_min_sq = d_sq

          dxi = jinv(1,1)*dx + jinv(1,2)*dy + jinv(1,3)*dz
          deta = jinv(2,1)*dx + jinv(2,2)*dy + jinv(2,3)*dz
          dgamma = jinv(3,1)*dx + jinv(3,2)*dy + jinv(3,3)*dz
        else
          ! new position is worse than old one, no change necessary
          ! stop, no further improvement
          exit
        endif

        ! decreases step length if step is large
        if ((dxi*dxi + deta*deta + dgamma*dgamma) > 1.0d0) then
          dxi = dxi * 0.33333333333d0
          deta = deta * 0.33333333333d0
          dgamma = dgamma * 0.33333333333d0
        endif

        ! update values
        xi = xi + dxi
        eta = eta + deta
        gamma = gamma + dgamma

        if (abs(xi) > 1.01d0) xi = sign(1.01d0,xi)
        if (abs(eta) > 1.01d0) eta = sign(1.01d0,eta)
        if (abs(gamma) > 1.01d0) gamma = sign(1.01d0,gamma)

        ! stop if point moves outside of that element
        if (abs(xi) >= 1.01d0) exit
        if (abs(eta) >= 1.01d0) exit
        if (abs(gamma) >= 1.01d0) exit

        ! stop criteria with accuracy below 1.d-10
        if (d_min_sq < 1.d-10) exit
      enddo
    endif
  endif

  ! compute final coordinates of point found
  call gf_shape3D_map(xelm,yelm,zelm,xi,eta,gamma,xyz,jinv,jacobian,ierr)

  end subroutine gf_find_local_coords

  end module gf_geometry
