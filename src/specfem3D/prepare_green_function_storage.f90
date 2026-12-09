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

  subroutine prepare_green_function_storage()

! Central wrapper for all Green function database preparation steps.
! Called from prepare_timerun(), after gf_compute_stf().

  use shared_parameters, only: GF_DATABASE_ENABLED

  implicit none

  if (.not. GF_DATABASE_ENABLED) return

  ! note: the Butterworth-filtered STF (gf_stf) is precomputed earlier, in
  !       setup_sources_receivers() right after setup_stf_constants(), so that it
  !       exists before print_stf_file() and prepare_GPU() use the source time function.

  ! write shared mesh info file (rank 0), or check this run against an existing one;
  ! done first so that a mismatching run stops before it writes anything into the database
  call gf_write_mesh_info()

  ! compute Morton codes from element center coordinates
  call gf_compute_morton_codes()

  ! create directory structure
  call gf_create_directories()

  ! free-surface elevation above the GLL points of the stored elements (collective)
  call gf_compute_elevation()

  ! write per-element coordinate files (idempotent — skips if exists)
  call gf_write_coordinates()

  ! write per-station metadata file (rank 0, create-or-skip)
  call gf_write_station_metadata()

  ! initialize HDF5 files and allocate write buffer
  call gf_init_hdf5()

  end subroutine prepare_green_function_storage
