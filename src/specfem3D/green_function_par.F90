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

module green_function_par

  use constants, only: MAX_STRING_LEN,CUSTOM_REAL

  implicit none

  ! on-disk format version written to mesh_info.h5 (flavor 'cartesian')
  integer, parameter :: GF_FORMAT_VERSION = 1

  ! Force component detection (Stage 2)
  ! 1=N, 2=E, 3=Z
  integer :: gf_force_component = 0
  character(len=8) :: gf_network_name = ''
  character(len=32) :: gf_station_name = ''
  ! station position as given in the FORCESOLUTION: latorUTM, longorUTM, depth (km, or z in m)
  double precision :: gf_station_lat = 0.d0
  double precision :: gf_station_lon = 0.d0
  double precision :: gf_station_depth = 0.d0
  ! mesh coordinates of the located station force (m)
  double precision, dimension(3) :: gf_station_xyz = 0.d0
  ! force magnitude of the FORCESOLUTION (N); kept because the solver frees factor_force_source
  double precision :: gf_factor_force_source = 0.d0

  ! STF (Stage 3)
  ! database period in use: GF_MIN_PERIOD if > 0, else the solver's min_resolved_period
  double precision :: gf_period = 0.d0
  ! precomputed source time function: Gaussian filtered with Butterworth lowpass
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: gf_stf
  double precision :: gf_f_cutoff = 0.d0   ! lowpass cutoff frequency (Hz)
  double precision :: gf_hdur = 0.d0       ! half-duration used for Gaussian

  ! Element location (Stage 4)
  integer :: gf_nlocations = 0                                     ! total GF locations read
  ! location coords as in DATA/GF_LOCATIONS: latorUTM, longorUTM, depth (km, or z in m)
  double precision, dimension(:), allocatable :: gf_lat, gf_lon, gf_depth
  integer, dimension(:), allocatable :: gf_location_line             ! line number in DATA/GF_LOCATIONS
  integer, dimension(:), allocatable :: gf_ispec_selected          ! element index per location
  integer, dimension(:), allocatable :: gf_islice_selected         ! MPI rank per location
  integer :: gf_nelem_local = 0                                    ! unique tagged elements on this rank
  integer, dimension(:), allocatable :: gf_local_elements          ! unique local element indices

  ! Morton codes (Stage 6)
  integer(8), dimension(:), allocatable :: gf_morton_codes          ! Morton code per local element
  character(len=16), dimension(:), allocatable :: gf_morton_hex     ! hex string per local element
  real(kind=CUSTOM_REAL), dimension(:,:), allocatable :: gf_center_xyz  ! (3, gf_nelem_local) center coords
  ! global mesh bounding box xmin,xmax,ymin,ymax,zmin,zmax (m), used to normalize element centers
  double precision, dimension(6) :: gf_bbox = 0.d0

  ! free-surface elevation above each GLL point of the stored elements (m)
  real(kind=CUSTOM_REAL), dimension(:,:,:,:), allocatable :: gf_elevation

  ! Completion tracking (Stage 8)
  logical, dimension(:), allocatable :: gf_elem_active     ! .true. if element should be written

  ! HDF5 I/O (Stage 7)
  ! write buffer: (3, NGLLX, NGLLY, NGLLZ, GF_BUFFER_SIZE, gf_nelem_local)
  ! element index is LAST so each element's time slices are contiguous in memory
  real(kind=CUSTOM_REAL), dimension(:,:,:,:,:,:), allocatable, target :: gf_buffer

  integer :: gf_isnap = 0          ! total subsampled snapshots written so far
  integer :: gf_ibuf = 0           ! current position in buffer (1..GF_BUFFER_SIZE)
  integer :: gf_nt_sub = 0         ! total number of subsampled timesteps

end module green_function_par
