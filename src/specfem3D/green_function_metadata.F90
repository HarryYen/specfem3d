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

!----
!---- Green function database: metadata, coordinate, and mesh info writing.
!----
!---- Per-element coordinates.h5: full GLL node coordinates (3,5,5,5), surface
!----                              elevation (5,5,5) and medium tag
!---- Per-database mesh_info.h5: simulation parameters and coordinate convention (write-once)
!---- Per-station stations/{net}.{sta}.h5: station info, STF, completion flags
!---- Completion tracking: computed_N/E/Z/ALL attributes on element and station files
!----

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_coordinates()

! Writes per-element coordinate files:
!   {GF_DATABASE_PATH}/elements/{morton_hex}/coordinates.h5
!
! Contains the full GLL node coordinates (3, NGLLX, NGLLY, NGLLZ)
! needed for point-in-element location and Lagrange interpolation at extraction time,
! the free-surface elevation above each GLL point (NGLLX, NGLLY, NGLLZ), used to turn
! a source depth into mesh z at extraction time, and the medium tag ('elastic').
!
! Idempotent: skips writing if the file already exists (another station run
! may have created it — coordinates are deterministic per element).

#ifdef USE_HDF5
  use hdf5

  use constants, only: CUSTOM_REAL,NGLLX,NGLLY,NGLLZ,IMAIN,MAX_STRING_LEN

  use specfem_par, only: myrank,ibool,xstore,ystore,zstore

  use shared_parameters, only: GF_DATABASE_PATH

  use green_function_par, only: &
    gf_nelem_local, gf_local_elements, gf_morton_hex, gf_center_xyz, gf_elevation

  implicit none

  integer :: ielem, ispec, i, j, k, iglob, hdferr
  character(len=MAX_STRING_LEN) :: filepath
  logical :: file_exists

  ! HDF5 identifiers
  integer(HID_T) :: fid, dspace_id, dset_id, aspace_id, attr_id
  integer(HSIZE_T), dimension(4) :: dims
  integer(HSIZE_T), dimension(3) :: dims_elev
  integer(HSIZE_T), dimension(1) :: adim

  ! coordinate buffer for one element
  real(kind=CUSTOM_REAL), dimension(3, NGLLX, NGLLY, NGLLZ), target :: xyz_elem

  ! attribute values
  double precision :: attr_dp(1)

  integer :: nwritten

  if (gf_nelem_local == 0) return

  ! initialize HDF5 Fortran interface (reference-counted, safe to call multiple times)
  call h5open_f(hdferr)
  if (hdferr /= 0) call exit_MPI(myrank, 'Error initializing HDF5 in gf_write_coordinates')

  dims(1) = 3
  dims(2) = NGLLX
  dims(3) = NGLLY
  dims(4) = NGLLZ

  dims_elev(1) = NGLLX
  dims_elev(2) = NGLLY
  dims_elev(3) = NGLLZ

  adim(1) = 1

  nwritten = 0

  do ielem = 1, gf_nelem_local
    filepath = trim(GF_DATABASE_PATH) // '/elements/' // &
               gf_morton_hex(ielem) // '/coordinates.h5'

    ! skip if file already exists (idempotent)
    inquire(file=trim(filepath), exist=file_exists)
    if (file_exists) cycle

    ispec = gf_local_elements(ielem)

    ! extract GLL node coordinates
    do k = 1, NGLLZ
      do j = 1, NGLLY
        do i = 1, NGLLX
          iglob = ibool(i, j, k, ispec)
          xyz_elem(1, i, j, k) = xstore(iglob)
          xyz_elem(2, i, j, k) = ystore(iglob)
          xyz_elem(3, i, j, k) = zstore(iglob)
        enddo
      enddo
    enddo

    ! create HDF5 file
    !
    ! H5F_ACC_EXCL_F, not H5F_ACC_TRUNC_F, and a lost race is not an error.
    !
    ! coordinates.h5 depends only on the element, not on the station, so
    ! every station's reciprocal run writes the same set of files. When two
    ! of those runs are in flight at once (snakemake -j N over the stations)
    ! the inquire() above is a time-of-check/time-of-use window: both see the
    ! file missing, both create it, and the loser used to die inside HDF5
    ! with "unable to lock file, errno = 11" and abort the whole run.
    !
    ! H5F_ACC_EXCL_F maps to open(O_CREAT|O_EXCL), which is atomic, so
    ! exactly one process creates the file. The loser simply skips: the
    ! contents are a pure function of the element, so whoever won wrote the
    ! same bytes we would have.
    call h5fcreate_f(trim(filepath), H5F_ACC_EXCL_F, fid, hdferr)
    if (hdferr /= 0) then
      ! another process got there first -> nothing to do for this element
      inquire(file=trim(filepath), exist=file_exists)
      if (file_exists) cycle
      call exit_MPI(myrank, 'Error creating coordinates.h5')
    endif

    ! create dataset xyz (3, 5, 5, 5)
    call h5screate_simple_f(4, dims, dspace_id, hdferr)
    if (CUSTOM_REAL == 4) then
      call h5dcreate_f(fid, 'xyz', H5T_NATIVE_REAL, dspace_id, dset_id, hdferr)
    else
      call h5dcreate_f(fid, 'xyz', H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    endif
    if (hdferr /= 0) call exit_MPI(myrank, 'Error creating xyz dataset')

    ! write data
    if (CUSTOM_REAL == 4) then
      call h5dwrite_f(dset_id, H5T_NATIVE_REAL, xyz_elem, dims, hdferr)
    else
      call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, xyz_elem, dims, hdferr)
    endif
    if (hdferr /= 0) call exit_MPI(myrank, 'Error writing xyz dataset')

    call h5dclose_f(dset_id, hdferr)
    call h5sclose_f(dspace_id, hdferr)

    ! create dataset elevation (5, 5, 5): free-surface elevation above each GLL point
    call h5screate_simple_f(3, dims_elev, dspace_id, hdferr)
    if (CUSTOM_REAL == 4) then
      call h5dcreate_f(fid, 'elevation', H5T_NATIVE_REAL, dspace_id, dset_id, hdferr)
    else
      call h5dcreate_f(fid, 'elevation', H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
    endif
    if (hdferr /= 0) call exit_MPI(myrank, 'Error creating elevation dataset')
    if (CUSTOM_REAL == 4) then
      call h5dwrite_f(dset_id, H5T_NATIVE_REAL, gf_elevation(:,:,:,ielem), dims_elev, hdferr)
    else
      call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, gf_elevation(:,:,:,ielem), dims_elev, hdferr)
    endif
    if (hdferr /= 0) call exit_MPI(myrank, 'Error writing elevation dataset')
    call h5dclose_f(dset_id, hdferr)
    call h5sclose_f(dspace_id, hdferr)

    ! write centroid attributes for quick lookup
    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'cx', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = dble(gf_center_xyz(1, ielem))
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'cy', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = dble(gf_center_xyz(2, ielem))
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'cz', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = dble(gf_center_xyz(3, ielem))
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    ! write morton_hex as attribute (16-character string)
    ! note: globe creates this attribute without writing a value
    call gf_write_attr_string(fid, 'morton_hex', gf_morton_hex(ielem))

    ! medium tag: only elastic elements are stored in this format version
    call gf_write_attr_string(fid, 'medium', 'elastic')

    call h5fclose_f(fid, hdferr)

    nwritten = nwritten + 1
  enddo

  if (myrank == 0) then
    write(IMAIN,*) 'Green function database: coordinate files written'
    write(IMAIN,*) '  new files on rank 0: ', nwritten
    write(IMAIN,*)
    call flush_IMAIN()
  endif

#else
  implicit none
  ! stub — nothing to do without HDF5
#endif

  end subroutine gf_write_coordinates

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_mesh_info()

! Writes the shared mesh info file:
!   {GF_DATABASE_PATH}/mesh_info.h5
!
! Attributes only (flavor 'cartesian', format version 1): time axis, subsampling,
! database period, NGLL, the coordinate convention (UTM zone, projection flag,
! USE_SOURCES_RECEIVERS_Z) and the mesh bounding box used for the element ids.
!
! Written by rank 0 only. If the file already exists, the current run is
! checked against it and stops naming the first mismatching attribute.

#ifdef USE_HDF5
  use hdf5

  use constants, only: NGLLX,IMAIN,MAX_STRING_LEN

  use specfem_par, only: myrank, NSTEP, DT, t0

  use shared_parameters, only: GF_DATABASE_PATH, GF_SUBSAMPLE_STEP, GF_BUFFER_SIZE, &
    GF_NEIGHBOR_SHELLS, ATTENUATION, ANISOTROPY, NGNOD, &
    UTM_PROJECTION_ZONE, SUPPRESS_UTM_PROJECTION, USE_SOURCES_RECEIVERS_Z

  use green_function_par, only: gf_period, gf_bbox, GF_FORMAT_VERSION

  implicit none

  character(len=MAX_STRING_LEN) :: filepath
  logical :: file_exists
  integer :: hdferr, ier, i

  ! HDF5 identifiers
  integer(HID_T) :: fid

  ! values of an existing file
  character(len=32) :: str_val
  integer :: ival(1)
  double precision :: dval(6), rel

  if (myrank /= 0) return

  ! initialize HDF5 Fortran interface (reference-counted, safe to call multiple times)
  call h5open_f(hdferr)
  if (hdferr /= 0) call exit_MPI(myrank, 'Error initializing HDF5 in gf_write_mesh_info')

  ! database directory (first writer into this database)
  call execute_command_line('mkdir -p ' // trim(GF_DATABASE_PATH))

  filepath = trim(GF_DATABASE_PATH) // '/mesh_info.h5'

  inquire(file=trim(filepath), exist=file_exists)

  if (file_exists) then
    call h5fopen_f(trim(filepath), H5F_ACC_RDONLY_F, fid, hdferr)

    ! The file exists but will not open. When several stations' reciprocal
    ! runs are in flight at once this is the normal case rather than an
    ! error: another run created mesh_info.h5 moments ago and still holds
    ! the HDF5 write lock on it. Skipping is safe because mesh_info.h5
    ! describes the mesh and the simulation parameters, not the station, so
    ! the run holding the lock is writing exactly what we would have written.
    ! A file left corrupt by a crashed run is caught when the database is
    ! opened for extraction.
    if (hdferr /= 0) then
      write(IMAIN,*) 'Green function database: mesh_info.h5 is being written by a concurrent run, skipping'
      write(IMAIN,*)
      call flush_IMAIN()
      return
    endif

    ! validates that the current run matches the existing database
    ! note: string tags are compared case-insensitively
    call gf_read_attr_string(fid, 'flavor', str_val, ier)
    if (ier == 0) call gf_lowercase(str_val)
    if (ier /= 0 .or. trim(str_val) /= 'cartesian') call gf_mesh_info_mismatch('flavor')

    call gf_read_attr_int(fid, 'format_version', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= GF_FORMAT_VERSION) call gf_mesh_info_mismatch('format_version')

    call gf_read_attr_dp(fid, 'dt', dval, 1, ier)
    if (ier /= 0 .or. abs(dval(1) - DT) > 1.0d-12) call gf_mesh_info_mismatch('dt')

    call gf_read_attr_int(fid, 'nstep', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= NSTEP) call gf_mesh_info_mismatch('nstep')

    call gf_read_attr_int(fid, 'subsample_step', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= GF_SUBSAMPLE_STEP) call gf_mesh_info_mismatch('subsample_step')

    call gf_read_attr_dp(fid, 't0', dval, 1, ier)
    if (ier /= 0 .or. abs(dval(1) - t0) > 1.0d-6 * max(1.d0, abs(t0))) call gf_mesh_info_mismatch('t0')

    call gf_read_attr_int(fid, 'ngllx', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= NGLLX) call gf_mesh_info_mismatch('ngllx')

    call gf_read_attr_dp(fid, 'gf_min_period', dval, 1, ier)
    if (ier /= 0 .or. abs(dval(1) - gf_period) > 1.0d-6 * gf_period) call gf_mesh_info_mismatch('gf_min_period')

    call gf_read_attr_int(fid, 'utm_projection_zone', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= UTM_PROJECTION_ZONE) call gf_mesh_info_mismatch('utm_projection_zone')

    call gf_read_attr_int(fid, 'suppress_utm_projection', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= merge(1, 0, SUPPRESS_UTM_PROJECTION)) &
      call gf_mesh_info_mismatch('suppress_utm_projection')

    call gf_read_attr_int(fid, 'use_sources_receivers_z', ival, 1, ier)
    if (ier /= 0 .or. ival(1) /= merge(1, 0, USE_SOURCES_RECEIVERS_Z)) &
      call gf_mesh_info_mismatch('use_sources_receivers_z')

    call gf_read_attr_dp(fid, 'bbox', dval, 6, ier)
    if (ier /= 0) call gf_mesh_info_mismatch('bbox')
    rel = 1.0d-6 * max(maxval(abs(gf_bbox)), 1.d0)
    do i = 1, 6
      if (abs(dval(i) - gf_bbox(i)) > rel) call gf_mesh_info_mismatch('bbox')
    enddo

    call h5fclose_f(fid, hdferr)
    write(IMAIN,*) 'Green function database: mesh_info.h5 already exists and matches, skipping'
    write(IMAIN,*)
    call flush_IMAIN()
    return
  endif

  ! mesh_info.h5 is shared by every station's reciprocal run, so when
  ! several of those run at once the inquire() above is a
  ! time-of-check/time-of-use window. Create exclusively and let the first
  ! writer win; the contents do not depend on the station. See the longer
  ! note in gf_write_coordinates().
  call h5fcreate_f(trim(filepath), H5F_ACC_EXCL_F, fid, hdferr)
  if (hdferr /= 0) then
    inquire(file=trim(filepath), exist=file_exists)
    if (file_exists) then
      write(IMAIN,*) 'Green function database: mesh_info.h5 written by a concurrent run, skipping'
      write(IMAIN,*)
      call flush_IMAIN()
      return
    endif
    call exit_MPI(myrank, 'Error creating mesh_info.h5')
  endif

  ! database identity
  call gf_write_attr_string(fid, 'flavor', 'cartesian')
  call gf_write_attr_int(fid, 'format_version', (/ GF_FORMAT_VERSION /), 1)

  ! kept from globe so that the reader's scaling code stays the same (SI units)
  call gf_write_attr_dp(fid, 'scale_displ', (/ 1.d0 /), 1)

  ! simulation parameters
  call gf_write_attr_dp(fid, 'dt', (/ DT /), 1)

  ! t0: time of the first time step relative to the source origin.
  ! The simulation time axis is timeval(it) = (it-1)*DT - t0, so the first
  ! stored (subsampled) sample sits at -t0 + (first_snap-1)*DT.
  call gf_write_attr_dp(fid, 't0', (/ t0 /), 1)

  call gf_write_attr_int(fid, 'nstep', (/ NSTEP /), 1)
  call gf_write_attr_int(fid, 'nt_subsampled', (/ NSTEP / GF_SUBSAMPLE_STEP /), 1)
  call gf_write_attr_int(fid, 'subsample_step', (/ GF_SUBSAMPLE_STEP /), 1)
  call gf_write_attr_int(fid, 'buffer_size', (/ GF_BUFFER_SIZE /), 1)
  call gf_write_attr_int(fid, 'neighbor_shells', (/ GF_NEIGHBOR_SHELLS /), 1)
  call gf_write_attr_int(fid, 'ngllx', (/ NGLLX /), 1)
  call gf_write_attr_dp(fid, 'gf_min_period', (/ gf_period /), 1)

  ! coordinate convention
  call gf_write_attr_int(fid, 'utm_projection_zone', (/ UTM_PROJECTION_ZONE /), 1)
  call gf_write_attr_int(fid, 'suppress_utm_projection', (/ merge(1, 0, SUPPRESS_UTM_PROJECTION) /), 1)
  call gf_write_attr_int(fid, 'use_sources_receivers_z', (/ merge(1, 0, USE_SOURCES_RECEIVERS_Z) /), 1)
  call gf_write_attr_dp(fid, 'bbox', gf_bbox, 6)

  ! informational
  call gf_write_attr_int(fid, 'attenuation', (/ merge(1, 0, ATTENUATION) /), 1)
  call gf_write_attr_int(fid, 'anisotropy', (/ merge(1, 0, ANISOTROPY) /), 1)
  call gf_write_attr_int(fid, 'ngnod', (/ NGNOD /), 1)

  call h5fclose_f(fid, hdferr)

  write(IMAIN,*) 'Green function database: mesh_info.h5 written'
  write(IMAIN,*) '  flavor = cartesian, format version = ', GF_FORMAT_VERSION
  write(IMAIN,*) '  database period = ', sngl(gf_period), ' s'
  write(IMAIN,*)
  call flush_IMAIN()

#else
  implicit none
  ! stub — nothing to do without HDF5
#endif

  end subroutine gf_write_mesh_info

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_mesh_info_mismatch(name)

! Stops when an existing mesh_info.h5 does not match the current run.

  use constants, only: IMAIN
  use specfem_par, only: myrank

  implicit none

  character(len=*), intent(in) :: name

  write(IMAIN,*) 'ERROR: the existing mesh_info.h5 does not match the current run in attribute: ', trim(name)
  write(IMAIN,*) 'All reciprocal simulations writing into one database must use the same mesh and simulation'
  write(IMAIN,*) 'parameters. Use another GF_DATABASE_PATH or delete the existing database and restart.'
  call flush_IMAIN()
  print *,'Error: mesh_info.h5 mismatch in attribute: ', trim(name)
  call exit_MPI(myrank, 'mesh_info.h5 mismatch, see output_solver.txt')

  end subroutine gf_mesh_info_mismatch

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_lowercase(str)

! Converts a string to lower case in place (string tags such as flavor and
! medium are compared case-insensitively).

  implicit none

  character(len=*), intent(inout) :: str

  integer :: i, ic

  do i = 1, len(str)
    ic = iachar(str(i:i))
    if (ic >= iachar('A') .and. ic <= iachar('Z')) str(i:i) = achar(ic + 32)
  enddo

  end subroutine gf_lowercase

!
!-------------------------------------------------------------------------------------------------
!
! small HDF5 attribute helpers (1-D arrays of native integers/doubles, fixed-length strings),
! only built with HDF5
!

#ifdef USE_HDF5

  subroutine gf_write_attr_dp(loc_id, name, values, n)

  use hdf5
  implicit none
  integer(HID_T), intent(in) :: loc_id
  character(len=*), intent(in) :: name
  integer, intent(in) :: n
  double precision, dimension(n), intent(in) :: values
  integer(HID_T) :: aspace_id, attr_id
  integer(HSIZE_T), dimension(1) :: adim
  integer :: hdferr
  adim(1) = n
  call h5screate_simple_f(1, adim, aspace_id, hdferr)
  call h5acreate_f(loc_id, trim(name), H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
  if (hdferr /= 0) stop 'Error creating HDF5 attribute in gf_write_attr_dp'
  call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, values, adim, hdferr)
  call h5aclose_f(attr_id, hdferr)
  call h5sclose_f(aspace_id, hdferr)

  end subroutine gf_write_attr_dp

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_attr_int(loc_id, name, values, n)

  use hdf5
  implicit none
  integer(HID_T), intent(in) :: loc_id
  character(len=*), intent(in) :: name
  integer, intent(in) :: n
  integer, dimension(n), intent(in) :: values
  integer(HID_T) :: aspace_id, attr_id
  integer(HSIZE_T), dimension(1) :: adim
  integer :: hdferr
  adim(1) = n
  call h5screate_simple_f(1, adim, aspace_id, hdferr)
  call h5acreate_f(loc_id, trim(name), H5T_NATIVE_INTEGER, aspace_id, attr_id, hdferr)
  if (hdferr /= 0) stop 'Error creating HDF5 attribute in gf_write_attr_int'
  call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, values, adim, hdferr)
  call h5aclose_f(attr_id, hdferr)
  call h5sclose_f(aspace_id, hdferr)

  end subroutine gf_write_attr_int

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_attr_string(loc_id, name, val)

! scalar fixed-length string attribute

  use hdf5
  implicit none
  integer(HID_T), intent(in) :: loc_id
  character(len=*), intent(in) :: name, val
  integer(HID_T) :: aspace_id, attr_id, type_id
  integer(HSIZE_T), dimension(1) :: adim
  integer(SIZE_T) :: slen
  integer :: hdferr
  adim(1) = 1
  slen = int(len_trim(val), kind=SIZE_T)
  call h5tcopy_f(H5T_FORTRAN_S1, type_id, hdferr)
  call h5tset_size_f(type_id, slen, hdferr)
  call h5screate_f(H5S_SCALAR_F, aspace_id, hdferr)
  call h5acreate_f(loc_id, trim(name), type_id, aspace_id, attr_id, hdferr)
  if (hdferr /= 0) stop 'Error creating HDF5 attribute in gf_write_attr_string'
  call h5awrite_f(attr_id, type_id, trim(val), adim, hdferr)
  call h5aclose_f(attr_id, hdferr)
  call h5sclose_f(aspace_id, hdferr)
  call h5tclose_f(type_id, hdferr)

  end subroutine gf_write_attr_string

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_attr_dp(loc_id, name, values, n, ier)

  use hdf5
  implicit none
  integer(HID_T), intent(in) :: loc_id
  character(len=*), intent(in) :: name
  integer, intent(in) :: n
  double precision, dimension(n), intent(out) :: values
  integer, intent(out) :: ier
  integer(HID_T) :: attr_id
  integer(HSIZE_T), dimension(1) :: adim
  values(:) = 0.d0
  adim(1) = n
  call h5aopen_f(loc_id, trim(name), attr_id, ier)
  if (ier /= 0) return
  call h5aread_f(attr_id, H5T_NATIVE_DOUBLE, values, adim, ier)
  call h5aclose_f(attr_id, ier)

  end subroutine gf_read_attr_dp

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_attr_int(loc_id, name, values, n, ier)

  use hdf5
  implicit none
  integer(HID_T), intent(in) :: loc_id
  character(len=*), intent(in) :: name
  integer, intent(in) :: n
  integer, dimension(n), intent(out) :: values
  integer, intent(out) :: ier
  integer(HID_T) :: attr_id
  integer(HSIZE_T), dimension(1) :: adim
  values(:) = 0
  adim(1) = n
  call h5aopen_f(loc_id, trim(name), attr_id, ier)
  if (ier /= 0) return
  call h5aread_f(attr_id, H5T_NATIVE_INTEGER, values, adim, ier)
  call h5aclose_f(attr_id, ier)

  end subroutine gf_read_attr_int

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_attr_string(loc_id, name, val, ier)

  use hdf5
  implicit none
  integer(HID_T), intent(in) :: loc_id
  character(len=*), intent(in) :: name
  character(len=*), intent(out) :: val
  integer, intent(out) :: ier
  integer(HID_T) :: attr_id, type_id
  integer(HSIZE_T), dimension(1) :: adim
  integer(SIZE_T) :: slen
  integer :: hdferr
  val = ''
  adim(1) = 1
  call h5aopen_f(loc_id, trim(name), attr_id, ier)
  if (ier /= 0) return
  call h5aget_type_f(attr_id, type_id, ier)
  call h5tget_size_f(type_id, slen, ier)
  if (ier == 0 .and. slen <= int(len(val), kind=SIZE_T)) then
    call h5aread_f(attr_id, type_id, val(1:int(slen)), adim, ier)
  else
    ier = 1
  endif
  call h5tclose_f(type_id, hdferr)
  call h5aclose_f(attr_id, hdferr)

  end subroutine gf_read_attr_string

#endif

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_station_metadata()

! Writes per-station metadata file:
!   {GF_DATABASE_PATH}/stations/{net}.{sta}.h5
!
! Contains station-specific info, STF array, source parameters and completion flags.
! The station position is stored as given in the FORCESOLUTION (latorUTM,
! longorUTM, depth; attribute names kept from globe) and as located mesh x/y/z.
! Simulation-wide parameters are in mesh_info.h5.
! Written by rank 0. Creates the file on first component run,
! skips if it already exists (idempotent — station info is the same across N/E/Z runs).

#ifdef USE_HDF5
  use hdf5

  use constants, only: CUSTOM_REAL,IMAIN,MAX_STRING_LEN

  use specfem_par, only: myrank, NSTEP, tshift_src

  use shared_parameters, only: GF_DATABASE_PATH

  use green_function_par, only: &
    gf_network_name, gf_station_name, &
    gf_hdur, gf_f_cutoff, gf_stf, &
    gf_station_lat, gf_station_lon, gf_station_depth, gf_station_xyz, gf_factor_force_source

  implicit none

  character(len=MAX_STRING_LEN) :: filepath, dirpath
  character(len=MAX_STRING_LEN) :: command
  logical :: file_exists
  integer :: hdferr

  ! HDF5 identifiers
  integer(HID_T) :: fid, dspace_id, dset_id, aspace_id, attr_id
  integer(HSIZE_T), dimension(1) :: dims1, adim

  ! attribute values
  double precision :: attr_dp(1)

  if (myrank /= 0) return

  ! initialize HDF5 Fortran interface (reference-counted, safe to call multiple times)
  call h5open_f(hdferr)
  if (hdferr /= 0) call exit_MPI(myrank, 'Error initializing HDF5 in gf_write_station_metadata')

  ! create stations directory
  dirpath = trim(GF_DATABASE_PATH) // '/stations'
  command = 'mkdir -p ' // trim(dirpath)
  call execute_command_line(trim(command))

  filepath = trim(dirpath) // '/' // &
             trim(gf_network_name) // '.' // trim(gf_station_name) // '.h5'

  adim(1) = 1

  ! idempotent: skip if file already exists (station info is identical across N/E/Z runs)
  inquire(file=trim(filepath), exist=file_exists)

  if (.not. file_exists) then
    ! create new file with station-specific metadata
    call h5fcreate_f(trim(filepath), H5F_ACC_TRUNC_F, fid, hdferr)
    if (hdferr /= 0) call exit_MPI(myrank, 'Error creating station metadata file')

    ! station info
    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'latitude', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = gf_station_lat
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'longitude', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = gf_station_lon
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'depth', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = gf_station_depth
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    ! located mesh coordinates of the station force (m)
    call gf_write_attr_dp(fid, 'x', gf_station_xyz(1:1), 1)
    call gf_write_attr_dp(fid, 'y', gf_station_xyz(2:2), 1)
    call gf_write_attr_dp(fid, 'z', gf_station_xyz(3:3), 1)

    ! STF parameters
    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'hdur', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = gf_hdur
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'f_cutoff', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = gf_f_cutoff
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'factor_force_source', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = gf_factor_force_source
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    call h5screate_simple_f(1, adim, aspace_id, hdferr)
    call h5acreate_f(fid, 'time_shift', H5T_NATIVE_DOUBLE, aspace_id, attr_id, hdferr)
    attr_dp(1) = tshift_src(1)
    call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, attr_dp, adim, hdferr)
    call h5aclose_f(attr_id, hdferr)
    call h5sclose_f(aspace_id, hdferr)

    ! STF array
    dims1(1) = NSTEP
    call h5screate_simple_f(1, dims1, dspace_id, hdferr)
    if (CUSTOM_REAL == 4) then
      call h5dcreate_f(fid, 'stf', H5T_NATIVE_REAL, dspace_id, dset_id, hdferr)
      call h5dwrite_f(dset_id, H5T_NATIVE_REAL, gf_stf, dims1, hdferr)
    else
      call h5dcreate_f(fid, 'stf', H5T_NATIVE_DOUBLE, dspace_id, dset_id, hdferr)
      call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, gf_stf, dims1, hdferr)
    endif
    call h5dclose_f(dset_id, hdferr)
    call h5sclose_f(dspace_id, hdferr)

    ! completion tracking attributes (set by gf_update_completion_flags)
    call gf_write_attr_int(fid, 'computed_N', (/ 0 /), 1)
    call gf_write_attr_int(fid, 'computed_E', (/ 0 /), 1)
    call gf_write_attr_int(fid, 'computed_Z', (/ 0 /), 1)
    call gf_write_attr_int(fid, 'computed_ALL', (/ 0 /), 1)

    call h5fclose_f(fid, hdferr)

    write(IMAIN,*) 'Green function database: station metadata created'
    write(IMAIN,*) '  file: ', trim(filepath)
    write(IMAIN,*)
    call flush_IMAIN()
  else
    write(IMAIN,*) 'Green function database: station metadata file exists, will update at finalization'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

#else
  implicit none
  ! stub — nothing to do without HDF5
#endif

  end subroutine gf_write_station_metadata

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_update_completion_flags()

! Updates completion flags on both the per-station metadata file and
! the per-element displacement files after successful data writing.
!
! Sets computed_N, computed_E, or computed_Z = 1 for the current force component,
! and computed_ALL = 1 once all three are set.
! Called from gf_finalize_hdf5() on every rank after all data has been flushed.
! Rank 0 updates the station metadata file; each rank updates its own element files.

#ifdef USE_HDF5
  use hdf5

  use constants, only: IMAIN,MAX_STRING_LEN

  use specfem_par, only: myrank

  use shared_parameters, only: GF_DATABASE_PATH

  use green_function_par, only: &
    gf_nelem_local, gf_morton_hex, &
    gf_network_name, gf_station_name, gf_force_component

  implicit none

  integer :: ielem, hdferr
  character(len=MAX_STRING_LEN) :: filepath
  character(len=16) :: comp_attr_name

  ! HDF5 identifiers
  integer(HID_T) :: fid

  ! determine attribute name for current component
  select case (gf_force_component)
    case (1)
      comp_attr_name = 'computed_N'
    case (2)
      comp_attr_name = 'computed_E'
    case default
      comp_attr_name = 'computed_Z'
  end select

  ! initialize HDF5 Fortran interface (reference-counted; ranks without elements did not open it yet)
  call h5open_f(hdferr)

  ! update per-element station files
  do ielem = 1, gf_nelem_local
    filepath = trim(GF_DATABASE_PATH) // '/elements/' // &
               gf_morton_hex(ielem) // '/' // &
               trim(gf_network_name) // '.' // trim(gf_station_name) // '.h5'

    call h5fopen_f(trim(filepath), H5F_ACC_RDWR_F, fid, hdferr)
    if (hdferr /= 0) cycle

    call gf_set_completion_flag(fid, comp_attr_name)

    call h5fclose_f(fid, hdferr)
  enddo

  ! update station metadata file
  if (myrank == 0) then
    filepath = trim(GF_DATABASE_PATH) // '/stations/' // &
               trim(gf_network_name) // '.' // trim(gf_station_name) // '.h5'

    call h5fopen_f(trim(filepath), H5F_ACC_RDWR_F, fid, hdferr)
    if (hdferr == 0) then
      call gf_set_completion_flag(fid, comp_attr_name)
      call h5fclose_f(fid, hdferr)
    else
      write(IMAIN,*) 'Warning: could not open station metadata file to set completion flag: ', trim(filepath)
    endif

    write(IMAIN,*) 'Green function database: completion flags updated'
    write(IMAIN,*) '  component: ', trim(comp_attr_name), ' = 1'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

#else
  implicit none
  ! stub — nothing to do without HDF5
#endif

  end subroutine gf_update_completion_flags

!
!-------------------------------------------------------------------------------------------------
!

#ifdef USE_HDF5
  subroutine gf_set_completion_flag(fid, comp_attr_name)

! Sets the attribute comp_attr_name = 1 on an open file, and computed_ALL = 1
! if computed_N, computed_E and computed_Z are all set.

  use hdf5

  implicit none

  integer(HID_T), intent(in) :: fid
  character(len=*), intent(in) :: comp_attr_name

  integer :: hdferr, ier
  integer :: attr_int(1), comp_N, comp_E, comp_Z

  ! delete old attribute and write new value = 1
  call h5adelete_f(fid, trim(comp_attr_name), hdferr)
  call gf_write_attr_int(fid, trim(comp_attr_name), (/ 1 /), 1)

  ! check if all components are done
  call gf_read_attr_int(fid, 'computed_N', attr_int, 1, ier)
  comp_N = attr_int(1)
  call gf_read_attr_int(fid, 'computed_E', attr_int, 1, ier)
  comp_E = attr_int(1)
  call gf_read_attr_int(fid, 'computed_Z', attr_int, 1, ier)
  comp_Z = attr_int(1)

  ! set computed_ALL if all three are done
  if (comp_N == 1 .and. comp_E == 1 .and. comp_Z == 1) then
    call h5adelete_f(fid, 'computed_ALL', hdferr)
    call gf_write_attr_int(fid, 'computed_ALL', (/ 1 /), 1)
  endif

  end subroutine gf_set_completion_flag
#endif
