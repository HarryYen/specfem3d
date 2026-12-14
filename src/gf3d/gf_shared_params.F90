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
!---- The `shared_parameters` bootstrap.
!----
!---- src/gf3d/ reuses routines from src/shared/ and src/specfem3D/ rather
!---- than re-porting them: utm_geo() for the coordinates, get_cmt() and
!---- get_force() for the source files. Those routines read module state
!---- out of `shared_parameters`, which in the solver is filled by
!---- read_parameter_file() from DATA/Par_file. A standalone library has no
!---- Par_file, so the values they depend on are set here, from the
!---- database where the database knows them:
!----
!----   * UTM_PROJECTION_ZONE, SUPPRESS_UTM_PROJECTION: utm_geo() returns its
!----     input unchanged when the projection is suppressed, so a database
!----     built without UTM and a source file in degrees would silently put
!----     the source a few hundred metres from the origin.
!----   * USE_SOURCES_RECEIVERS_Z: whether the third source coordinate is a
!----     depth in km or z in m.
!----   * DT: get_force() takes it from the module (get_cmt() as an
!----     argument) to clamp the half duration to 5*DT.
!----   * USE_EXTERNAL_SOURCE_FILE, NSTEP_STF, NSOURCES_STF,
!----     USE_RICKER_TIME_FUNCTION, NOISE_TOMOGRAPHY: each changes what the
!----     two readers return (an extra line read, a zeroed or clamped half
!----     duration, an overridden force type). They are set to the values of
!----     a plain forward run: no external STF, no Ricker override, no noise.
!----

  module gf_shared_params

  use gf_par, only: t_gfdb,gf_set_error,GF_OK,GF_ERR_MISMATCH

  implicit none

  private

  public :: gf_init_shared_params

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_init_shared_params(db,ierr)

! fills the parts of `shared_parameters` that reused solver routines rely on
!
! Called by gf_open() once the database metadata has been read, and again
! by every source reader, because the module variables are per process and
! a second open handle may have set them for another database.
!
! A blank t_gfdb (dt = 0) is how a test with no database installs the rest
! of this; DT is then left at its current value.

  use constants, only: myrank

  use shared_parameters, only: NUMBER_OF_SIMULTANEOUS_RUNS,NOISE_TOMOGRAPHY, &
                               UTM_PROJECTION_ZONE,SUPPRESS_UTM_PROJECTION,USE_SOURCES_RECEIVERS_Z, &
                               DT,USE_EXTERNAL_SOURCE_FILE,NSTEP_STF,NSOURCES_STF, &
                               USE_RICKER_TIME_FUNCTION

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(out) :: ierr

  ! utm_geo() takes any zone when the projection is suppressed, and a zone
  ! in 1..60 (negative: southern hemisphere) otherwise. Checked before the
  ! first assignment: these are process-wide, and a refused database must
  ! not leave them half set.
  if (.not. db%suppress_utm) then
    if (db%utm_zone == 0 .or. abs(db%utm_zone) > 60) then
      call gf_set_error(ierr,GF_ERR_MISMATCH, &
        'database has a UTM projection but no valid UTM_PROJECTION_ZONE')
      return
    endif
  endif

  !--- from here on nothing returns early ------------------------------

  ! this is a serial library: there is exactly one process, and it is rank 0
  myrank = 0
  NUMBER_OF_SIMULTANEOUS_RUNS = 1

  ! the coordinate conventions the database was built with
  UTM_PROJECTION_ZONE = db%utm_zone
  SUPPRESS_UTM_PROJECTION = db%suppress_utm
  USE_SOURCES_RECEIVERS_Z = db%use_z

  ! get_force reads DT from the module
  if (db%dt > 0.d0) DT = db%dt

  ! a plain forward run's source settings. The solver sets NSTEP_STF and
  ! NSOURCES_STF to 1 when there is no external source file.
  NOISE_TOMOGRAPHY = 0
  USE_EXTERNAL_SOURCE_FILE = .false.
  USE_RICKER_TIME_FUNCTION = .false.
  NSTEP_STF = 1
  NSOURCES_STF = 1

  ierr = GF_OK

  end subroutine gf_init_shared_params

  end module gf_shared_params
