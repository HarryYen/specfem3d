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
!---- The derivative of the source position map: d(x,y,z)/d(c1,c2,c3).
!----
!---- c1 = latorUTM, c2 = longorUTM and c3 = depth (km) or z (m) are the
!---- three numbers of a source file. The Cartesian solver maps them as
!---- get_elevation_and_z_coordinate (get_elevation.f90) does, and as
!---- gf_geometry reproduces:
!----
!----   (x, y) = utm_geo(c2, c1)                    horizontal
!----   z      = h(x, y) - 1000 c3                  depth mode
!----   z      = c3                                 USE_SOURCES_RECEIVERS_Z
!----
!---- with h the free-surface elevation. So, with J(m,a) = dx_m/dc_a,
!----
!----   horizontal block, projection suppressed:  dx/dc2 = 1, dy/dc1 = 1
!----   horizontal block, UTM: centred finite differences through utm_geo,
!----     step GF_UTM_STEP degrees (about 1 m): the transverse Mercator
!----     series in utm_geo is smooth, and differencing it is the only way
!----     to stay exactly on the solver's projection
!----   vertical row, depth mode: dz/dc_a = dh/dx dx/dc_a + dh/dy dy/dc_a for
!----     a = 1, 2, and dz/dc3 = -1000
!----   vertical row, z mode: dz/dc3 = 1, no coupling
!----
!---- dh/dx and dh/dy are the caller's (gf_geometry's gf_elevation_at and
!---- gf_elevation_grad_xy at the located source), so this stays a kernel
!---- module with no database behind it.
!----
!---- Units of J and of the partials built with it: per degree for c1, c2
!---- (per m when SUPPRESS_UTM_PROJECTION is set), per km for c3 (per m in
!---- z mode). J's rows are mesh x, y, z in m.
!----
!---- This replaces globe's gf_geographic_jacobian, which differentiates the
!---- geocentric colatitude, topography and ellipticity chain. The layout of
!---- J is globe's dxds(NDIM,3), so gf_partials and gf_weights use it
!---- unchanged.
!----
!---- No `use hdf5`, no `use specfem_par`: a kernel module.
!----

  module gf_geo_chain

  use gf_par, only: gf_set_error,gf_is_finite,GF_OK,GF_ERR_ARG

  use gf_geometry, only: gf_source_xy

  implicit none

  private

  public :: gf_source_jacobian

  ! finite-difference step of the UTM block, in degrees: about 1 m on the
  ! ground. The truncation error of the centred difference is of order
  ! (step in radians)^2 = 3e-14 relative; the rounding error is
  ! eps * |x| / (2 * 1 m), about 3e-11 relative at UTM magnitudes.
  double precision, parameter, public :: GF_UTM_STEP = 1.d-5

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_source_jacobian(suppress_utm,use_z,c1,c2,c3,grad_h_xy,J,ierr)

! J(m,a) = d x_m / d c_a at a source position
!
! `suppress_utm` and `use_z` are the database's SUPPRESS_UTM_PROJECTION
! and USE_SOURCES_RECEIVERS_Z; with suppress_utm false, utm_geo projects
! with the zone gf_shared_params installed. `grad_h_xy` is (dh/dx, dh/dy)
! at the located source, in m/m; it is ignored in z mode. c3 is not used
! by the derivative (the map is linear in it) and is taken for symmetry
! with the forward map and for the finiteness check.

  use constants, only: NDIM

  implicit none

  logical, intent(in) :: suppress_utm,use_z
  double precision, intent(in) :: c1,c2,c3
  double precision, dimension(2), intent(in) :: grad_h_xy
  double precision, dimension(NDIM,3), intent(out) :: J
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: xp,yp,xm,ym
  integer :: a

  J(:,:) = 0.d0

  if (.not. (gf_is_finite(c1) .and. gf_is_finite(c2) .and. gf_is_finite(c3) &
             .and. gf_is_finite(grad_h_xy(1)) .and. gf_is_finite(grad_h_xy(2)))) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_source_jacobian: an argument is not finite')
    return
  endif

  !--- horizontal block ----------------------------------------------------
  if (suppress_utm) then
    ! utm_geo passes (c2, c1) through as (x, y)
    J(1,2) = 1.d0
    J(2,1) = 1.d0
  else
    ! d/dc1 (latorUTM)
    call gf_source_xy(c1 + GF_UTM_STEP,c2,xp,yp)
    call gf_source_xy(c1 - GF_UTM_STEP,c2,xm,ym)
    J(1,1) = (xp - xm) / (2.d0*GF_UTM_STEP)
    J(2,1) = (yp - ym) / (2.d0*GF_UTM_STEP)

    ! d/dc2 (longorUTM)
    call gf_source_xy(c1,c2 + GF_UTM_STEP,xp,yp)
    call gf_source_xy(c1,c2 - GF_UTM_STEP,xm,ym)
    J(1,2) = (xp - xm) / (2.d0*GF_UTM_STEP)
    J(2,2) = (yp - ym) / (2.d0*GF_UTM_STEP)
  endif

  !--- vertical row --------------------------------------------------------
  if (use_z) then
    J(3,3) = 1.d0
  else
    ! z = h(x,y) - 1000*depth_km
    do a = 1,2
      J(3,a) = grad_h_xy(1)*J(1,a) + grad_h_xy(2)*J(2,a)
    enddo
    J(3,3) = -1000.d0
  endif

  ierr = GF_OK

  end subroutine gf_source_jacobian

  end module gf_geo_chain
