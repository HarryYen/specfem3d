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
!---- Opening, validating and inspecting a Green function database.
!----
!---- Layout written by src/specfem3D/green_function_*.F90:
!----
!----   {GFDB}/mesh_info.h5                       simulation-wide parameters
!----   {GFDB}/elements/{morton_hex}/coordinates.h5     xyz(3,5,5,5) + elevation(5,5,5) + centroid + medium
!----   {GFDB}/elements/{morton_hex}/{net}.{sta}.h5     displacement(3,3,5,5,5,nt_sub)
!----   {GFDB}/stations/{net}.{sta}.h5            station metadata + stf
!----
!---- and, only after utils/green_function/gf_build_manifest.py has been
!---- run over it:
!----
!----   {GFDB}/centroids.bin                      nelem * (int64 morton + 3 * float64)
!----   {GFDB}/manifest.csv                       morton_hex,cx,cy,cz
!----
!---- The element index therefore has to be recoverable without those two
!---- files: a database straight out of the solver has neither. (The
!---- solver contains gf_write_manifest() in green_function_morton.F90,
!---- which would write its own copies under {GFDB}/elements/, but nothing
!---- calls it.) gf_open() tries, in order:
!----
!----   1. {GFDB}/centroids.bin        fast path, one read
!----   2. {GFDB}/manifest.csv         text, one read
!----   3. {GFDB}/elements/centroids.bin, {GFDB}/elements/manifest.csv
!----                                  the paths gf_write_manifest() uses
!----   4. a scan of the {GFDB}/elements/ subdirectories
!----                                  always works, costs nelem file opens
!----
!---- Every route yields the same index in the same order (ascending
!---- Morton code), so nothing downstream depends on which one ran.
!----
!---- Precision policy: read float32, compute and store double.
!----

  module gf_database

  use gf_par

  use gf_hdf5_read, only: GF_HID,gf_h5_init,gf_h5_file_open,gf_h5_file_close, &
                          gf_h5_has_attr,gf_h5_has_dset, &
                          gf_h5_read_attr_i,gf_h5_read_attr_d, &
                          gf_h5_read_attr_dn,gf_h5_read_attr_s, &
                          gf_h5_dset_dims,gf_h5_read_1d_d

  use gf_shared_params, only: gf_init_shared_params

  implicit none

  private

  public :: gf_open
  public :: gf_close
  public :: gf_cache_stats
  public :: gf_check_completion
  public :: gf_print_info
  ! exported for gf_seismograms.F90, which must check an output directory
  ! before writing into it. Fortran's inquire(file=) does not answer
  ! reliably for directories, so this goes through gf_dirlist.c.
  public :: gf_dir_exists
  ! exported for gf_element_io.F90, so that an element gf_open did not look
  ! at is still refused when its coordinates are read
  public :: gf_check_element_file

  ! unit numbers used for the plain-text / stream reads
  integer, parameter :: IIN_GF = 71

  ! Counter behind t_gfdb%open_id: incremented on every successful gf_open,
  ! never reused within a process. See the field's comment in gf_par.
  integer :: last_open_id = 0

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_open(path,db,ierr,check_completion,max_elements,coord_capacity)

! opens a Green function database and reads all of its metadata
!
! The contract is "open once, extract many": this reads the element index,
! every station's metadata and source time function, and validates the
! database against the current build — but none of the bulk arrays.
!
! check_completion (default .true.) additionally opens every element's
! coordinates.h5, to refuse an element that is not elastic or that lacks the
! surface elevation, and every element-station file to verify its
! computed_ALL flag. That is nelem * (1 + nstations) file opens; later stages
! that have already validated a handle may pass .false. The first element is
! checked either way, and every element is checked again when its coordinates
! are read (gf_read_element_coords).
!
! max_elements (default 0) is how many elements the handle keeps in memory
! between extractions, each gf_element_bytes(db) large, allocated when
! first used. 0 keeps none, and every extraction reads its element from
! disk. More than the database holds is the same as all of them.
!
! Whatever max_elements is, the handle keeps the coordinates its locates
! read, for max(GF_NCOORD_MIN, max_elements) elements (at most nelem, 3 kB
! each), allocated here. coord_capacity overrides that number; 0 keeps no
! coordinates. It is for tests and tuning, and deliberately not in the C
! ABI: the test fixture has fewer elements than GF_NCOORD_MIN, so only an
! override lets a test see the store evict.

  use constants, only: NDIM,NGLLX,NGLLY,NGLLZ

  implicit none

  character(len=*), intent(in) :: path
  type(t_gfdb), intent(inout) :: db
  integer, intent(out) :: ierr
  logical, intent(in), optional :: check_completion
  integer, intent(in), optional :: max_elements
  integer, intent(in), optional :: coord_capacity

  ! local parameters
  logical :: do_check,exists
  integer :: nincomplete,ier,nkeep,ncoord

  ! starts from a clean handle
  call gf_close(db)

  nkeep = 0
  if (present(max_elements)) nkeep = max_elements
  if (nkeep < 0) then
    call gf_set_error(ierr,GF_ERR_ARG,'max_elements must not be negative')
    return
  endif
  ncoord = max(GF_NCOORD_MIN,nkeep)
  if (present(coord_capacity)) ncoord = coord_capacity
  if (ncoord < 0) then
    call gf_set_error(ierr,GF_ERR_ARG,'coord_capacity must not be negative')
    return
  endif

  if (len_trim(path) == 0) then
    call gf_set_error(ierr,GF_ERR_ARG,'empty database path')
    return
  endif
  if (len_trim(path) > len(db%path)) then
    call gf_set_error(ierr,GF_ERR_ARG,'database path is too long')
    return
  endif

  db%path = trim(path)

  ! strips a trailing slash so that path joining below is unambiguous
  do while (len_trim(db%path) > 1)
    if (db%path(len_trim(db%path):len_trim(db%path)) /= '/') exit
    db%path = db%path(1:len_trim(db%path)-1)
  enddo

  call gf_dir_exists(db%path,exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_NO_PATH,'no such database directory: '//trim(db%path))
    return
  endif

  call gf_h5_init(ierr)
  if (ierr /= GF_OK) return

  ! From here on the handle holds allocated arrays, so a failure exits
  ! through 99 and closes it: a caller that ignores ierr must not be handed
  ! a half-read database that answers nelem and nstations plausibly.

  call gf_read_mesh_info(db,ierr)
  if (ierr /= GF_OK) goto 99

  call gf_read_element_index(db,ierr)
  if (ierr /= GF_OK) goto 99

  call gf_read_stations(db,ierr)
  if (ierr /= GF_OK) goto 99

  call gf_validate(db,ierr)
  if (ierr /= GF_OK) goto 99

  do_check = .true.
  if (present(check_completion)) do_check = check_completion

  call gf_check_elements(db,do_check,ierr)
  if (ierr /= GF_OK) goto 99

  if (do_check) then
    call gf_check_completion(db,nincomplete,ierr)
    if (ierr /= GF_OK) goto 99
  endif

  ! the reused src/shared/ routines read module state that nothing else
  ! initialises in a standalone program. After every refusal above: a database that
  ! is refused must not have configured the process for itself.
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) goto 99

  ! last, so that no failure above has a cache to leak. The slots are
  ! small; what they hold is allocated by the extraction that fills them.
  ! The coordinate store is allocated whole: 3 kB per entry, 30 kB at the
  ! default, more only for a handle that keeps more elements than that.
  allocate(db%cache,stat=ier)
  if (ier == 0) then
    db%cache%capacity = min(nkeep,db%nelem)
    if (db%cache%capacity > 0) allocate(db%cache%slot(db%cache%capacity),stat=ier)
  endif
  if (ier == 0) then
    db%cache%xyz_capacity = min(ncoord,db%nelem)
    if (db%cache%xyz_capacity > 0) then
      allocate(db%cache%xyz_slot(db%nelem), &
               db%cache%xyz_ielem(db%cache%xyz_capacity), &
               db%cache%xyz_last(db%cache%xyz_capacity), &
               db%cache%xyz_pool(NDIM,NGLLX,NGLLY,NGLLZ,db%cache%xyz_capacity),stat=ier)
      if (ier == 0) then
        db%cache%xyz_slot(:) = 0
        db%cache%xyz_ielem(:) = 0
        db%cache%xyz_last(:) = 0
      endif
      ! in z mode the stored elevation is all zeros and never read
      if (ier == 0 .and. .not. db%use_z) &
        allocate(db%cache%elev_pool(NGLLX,NGLLY,NGLLZ,db%cache%xyz_capacity),stat=ier)
    endif
  endif
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the element cache')
    goto 99
  endif

  last_open_id = last_open_id + 1
  db%open_id = last_open_id

  db%is_open = .true.
  ierr = GF_OK
  return

99 continue
  ! gf_close resets the handle to t_gfdb(), so the error code and gf_errmsg
  ! set above are what the caller still has
  call gf_close(db)

  end subroutine gf_open

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_close(db)

! releases everything held by a handle
!
! Safe to call on a handle that was never opened, and safe to call twice.

  implicit none

  type(t_gfdb), intent(inout) :: db

  ! local parameters
  integer :: i

  if (allocated(db%morton)) deallocate(db%morton)
  if (allocated(db%morton_hex)) deallocate(db%morton_hex)
  if (allocated(db%centroid)) deallocate(db%centroid)

  if (allocated(db%stations)) then
    do i = 1,size(db%stations)
      if (allocated(db%stations(i)%stf)) deallocate(db%stations(i)%stf)
    enddo
    deallocate(db%stations)
  endif

  ! deallocating the target frees everything it holds
  if (associated(db%cache)) deallocate(db%cache)
  nullify(db%cache)

  db%is_open = .false.
  db%open_id = 0
  db%path = ''
  db%nelem = 0
  db%nstations = 0
  db%index_source = ''

  end subroutine gf_close

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_cache_stats(db,hits,misses,evictions,n_cached,files_read,ierr)

! what the handle's element cache has done since the database was opened
!
! See t_gf_cache for what each counter counts.

  implicit none

  type(t_gfdb), intent(in) :: db
  integer(kind=8), intent(out) :: hits,misses,evictions,files_read
  integer, intent(out) :: n_cached
  integer, intent(out) :: ierr

  hits = 0
  misses = 0
  evictions = 0
  files_read = 0
  n_cached = 0

  if (.not. db%is_open .or. .not. associated(db%cache)) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_cache_stats: database is not open')
    return
  endif

  hits = db%cache%hits
  misses = db%cache%misses
  evictions = db%cache%evictions
  files_read = db%cache%files_read
  n_cached = db%cache%n_cached

  ierr = GF_OK

  end subroutine gf_cache_stats

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_mesh_info(db,ierr)

! reads {GFDB}/mesh_info.h5
!
! The flavor and the format version come first, each refused with its own
! message: they say whether the rest of the file means what this reader
! takes it to mean. A specfem3d_globe database has no flavor attribute.

  implicit none

  type(t_gfdb), intent(inout) :: db
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename,msg
  integer(kind=GF_HID) :: fid
  integer :: i,ierr2

  filename = trim(db%path)//'/mesh_info.h5'

  call gf_h5_file_open(filename,fid,ierr)
  if (ierr /= GF_OK) then
    call gf_set_error(ierr,GF_ERR_NO_FILE,'cannot open '//trim(filename))
    return
  endif

  !--- what kind of database this is ---
  if (.not. gf_h5_has_attr(fid,'flavor')) then
    call gf_set_error(ierr,GF_ERR_MISMATCH, &
      'the database has no flavor attribute; it was not written by SPECFEM3D Cartesian ' // &
      '(a SPECFEM3D_GLOBE database is read by that package''s own xgf3d)')
    goto 99
  endif
  call gf_h5_read_attr_s(fid,'flavor',db%flavor,ierr)
  if (ierr /= GF_OK) goto 99
  ! compared case-insensitively, as the solver does
  if (.not. gf_same_tag(db%flavor,GF_FLAVOR)) then
    call gf_set_error(ierr,GF_ERR_MISMATCH, &
      'the database has flavor "'//trim(db%flavor)//'"; this library reads "'//GF_FLAVOR//'"')
    goto 99
  endif

  call gf_h5_read_attr_i(fid,'format_version',db%format_version,ierr)
  if (ierr /= GF_OK) goto 99
  if (db%format_version /= GF_FORMAT_VERSION) then
    write(msg,'(a,i0,a,i0)') 'the database has format version ',db%format_version, &
                             '; this library reads version ',GF_FORMAT_VERSION
    call gf_set_error(ierr,GF_ERR_MISMATCH,trim(msg))
    goto 99
  endif

  !--- time axis ---
  call gf_h5_read_attr_d(fid,'dt',db%dt,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_h5_read_attr_d(fid,'t0',db%t0,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_h5_read_attr_i(fid,'nstep',db%nstep,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_h5_read_attr_i(fid,'nt_subsampled',db%nt_subsampled,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_h5_read_attr_i(fid,'subsample_step',db%subsample_step,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_h5_read_attr_d(fid,'gf_min_period',db%gf_min_period,ierr)
  if (ierr /= GF_OK) goto 99

  !--- storage parameters ---
  call gf_h5_read_attr_i(fid,'buffer_size',db%buffer_size,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_h5_read_attr_i(fid,'neighbor_shells',db%neighbor_shells,ierr)
  if (ierr /= GF_OK) goto 99

  !--- element discretisation ---
  ! the writer stores ngllx only: NGLLX = NGLLY = NGLLZ in this code
  call gf_h5_read_attr_i(fid,'ngllx',db%ngllx,ierr)
  if (ierr /= GF_OK) goto 99
  db%nglly = db%ngllx
  db%ngllz = db%ngllx

  !--- units: 1.0 in Cartesian ---
  call gf_h5_read_attr_d(fid,'scale_displ',db%scale_displ,ierr)
  if (ierr /= GF_OK) goto 99

  !--- informational: what the solver ran with ---
  call gf_h5_read_attr_i(fid,'ngnod',db%ngnod,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_read_flag(fid,'attenuation',db%attenuation,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_read_flag(fid,'anisotropy',db%anisotropy,ierr)
  if (ierr /= GF_OK) goto 99

  !--- the coordinate conventions of the source files ---
  call gf_h5_read_attr_i(fid,'utm_projection_zone',db%utm_zone,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_read_flag(fid,'suppress_utm_projection',db%suppress_utm,ierr)
  if (ierr /= GF_OK) goto 99
  call gf_read_flag(fid,'use_sources_receivers_z',db%use_z,ierr)
  if (ierr /= GF_OK) goto 99

  !--- the mesh extent, and the scale of the geometric tolerances ---
  call gf_h5_read_attr_dn(fid,'bbox',6,db%bbox,ierr)
  if (ierr /= GF_OK) goto 99
  db%length_scale = 0.d0
  do i = 1,6
    if (.not. gf_is_finite(db%bbox(i))) then
      call gf_set_error(ierr,GF_ERR_FORMAT,'the mesh bounding box (bbox) is not finite')
      goto 99
    endif
    db%length_scale = max(db%length_scale,abs(db%bbox(i)))
  enddo

  call gf_h5_file_close(fid,ierr)
  return

99 continue
  call gf_h5_file_close(fid,ierr2)

  end subroutine gf_read_mesh_info

!
!-------------------------------------------------------------------------------------------------
!

  logical function gf_same_tag(a,b)

! true when two string tags are equal, whatever their case
!
! The solver compares flavor and medium this way too, so that a writer whose
! literals were recapitalised still produces readable databases.

  implicit none

  character(len=*), intent(in) :: a,b

  ! local parameters
  integer :: i,ia,ib

  gf_same_tag = .false.
  if (len_trim(a) /= len_trim(b)) return

  do i = 1,len_trim(a)
    ia = iachar(a(i:i))
    ib = iachar(b(i:i))
    if (ia >= iachar('A') .and. ia <= iachar('Z')) ia = ia + 32
    if (ib >= iachar('A') .and. ib <= iachar('Z')) ib = ib + 32
    if (ia /= ib) return
  enddo

  gf_same_tag = .true.

  end function gf_same_tag

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_elements(db,check_all,ierr)

! refuses a database with an element this library cannot extract from
!
! Opens coordinates.h5 of every element, or of the first one only. The
! medium must be elastic (the strain of an acoustic element's field is not
! stored), and the surface elevation must be there unless the source files
! give z directly.

  implicit none

  type(t_gfdb), intent(in) :: db
  logical, intent(in) :: check_all
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename
  integer(kind=GF_HID) :: fid
  integer :: ielem,ielem_last,ierr2

  ielem_last = 1
  if (check_all) ielem_last = db%nelem

  do ielem = 1,ielem_last
    filename = trim(db%path)//'/elements/'//db%morton_hex(ielem)//'/coordinates.h5'
    call gf_h5_file_open(filename,fid,ierr)
    if (ierr /= GF_OK) return
    call gf_check_element_file(fid,db%use_z,filename,ierr)
    call gf_h5_file_close(fid,ierr2)
    if (ierr /= GF_OK) return
  enddo

  ierr = GF_OK

  end subroutine gf_check_elements

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_element_file(fid,use_z,filename,ierr)

! the two refusals of one open coordinates.h5, see gf_check_elements

  implicit none

  integer(kind=GF_HID), intent(in) :: fid
  logical, intent(in) :: use_z
  character(len=*), intent(in) :: filename
  integer, intent(out) :: ierr

  ! local parameters
  character(len=16) :: medium

  call gf_h5_read_attr_s(fid,'medium',medium,ierr)
  if (ierr /= GF_OK) return

  if (.not. gf_same_tag(medium,'elastic')) then
    call gf_set_error(ierr,GF_ERR_MISMATCH, &
      'the medium of an element is "'//trim(medium)//'", only elastic is supported: '//trim(filename))
    return
  endif

  if (.not. use_z) then
    if (.not. gf_h5_has_dset(fid,'elevation')) then
      call gf_set_error(ierr,GF_ERR_FORMAT, &
        'no elevation dataset, which the depth of a source is measured from: '//trim(filename))
      return
    endif
  endif

  ierr = GF_OK

  end subroutine gf_check_element_file

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_flag(fid,name,flag,ierr)

! reads an integer attribute written as merge(1,0,logical)

  implicit none

  integer(kind=GF_HID), intent(in) :: fid
  character(len=*), intent(in) :: name
  logical, intent(out) :: flag
  integer, intent(out) :: ierr

  ! local parameters
  integer :: ival

  flag = .false.

  call gf_h5_read_attr_i(fid,name,ival,ierr)
  if (ierr /= GF_OK) return

  flag = (ival /= 0)

  end subroutine gf_read_flag

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_element_index(db,ierr)

! builds the element index: Morton codes and centroids, ascending
!
! See the header of this file for the order in which the four possible
! sources are tried.

  implicit none

  type(t_gfdb), intent(inout) :: db
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: elemdir
  logical :: exists,ok
  integer :: nelem_csv

  elemdir = trim(db%path)//'/elements'

  call gf_dir_exists(elemdir,exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_NO_PATH,'no such directory: '//trim(elemdir))
    return
  endif

  ! the reference count, when a manifest is available at all: the plan's
  ! "nelem must equal wc -l manifest.csv minus 1"
  nelem_csv = -1
  call gf_count_manifest(trim(db%path)//'/manifest.csv',nelem_csv)
  if (nelem_csv < 0) call gf_count_manifest(trim(elemdir)//'/manifest.csv',nelem_csv)

  ! 1. {GFDB}/centroids.bin
  call gf_try_centroids_bin(trim(db%path)//'/centroids.bin',nelem_csv,db,ok)
  if (ok) then
    db%index_source = 'centroids.bin'
    goto 10
  endif

  ! 2. {GFDB}/manifest.csv
  call gf_try_manifest_csv(trim(db%path)//'/manifest.csv',db,ok)
  if (ok) then
    db%index_source = 'manifest.csv'
    goto 10
  endif

  ! 3. the paths gf_write_manifest() in the solver would use
  call gf_try_centroids_bin(trim(elemdir)//'/centroids.bin',nelem_csv,db,ok)
  if (ok) then
    db%index_source = 'centroids.bin'
    goto 10
  endif

  call gf_try_manifest_csv(trim(elemdir)//'/manifest.csv',db,ok)
  if (ok) then
    db%index_source = 'manifest.csv'
    goto 10
  endif

  ! 4. scan the element directories themselves
  call gf_scan_element_dirs(db,ierr)
  if (ierr /= GF_OK) return
  db%index_source = 'element scan'

10 continue

  if (db%nelem <= 0) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'the database contains no elements')
    return
  endif

  ! cross-check against the manifest line count when there was one
  if (nelem_csv >= 0 .and. nelem_csv /= db%nelem) then
    call gf_set_error(ierr,GF_ERR_FORMAT, &
      'element count disagrees with manifest.csv; the database index is stale, ' // &
      'please re-run utils/green_function/gf_build_manifest.py')
    return
  endif

  ierr = GF_OK

  end subroutine gf_read_element_index

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_try_centroids_bin(filename,nelem_expected,db,ok)

! reads the packed element index: nelem records of int64 Morton + 3 float64
!
! Written by Python as little-endian '<Qddd' (gf_build_manifest.py) and by
! Fortran stream I/O (green_function_morton.F90); both are native on every
! platform this runs on. Rather than assume that, the records are sanity
! checked after the read: centroids lie inside the mesh bounding box and
! Morton codes ascend. A byte-swapped or otherwise unreadable file
! fails those and we fall through to the text manifest, which cannot be
! misread.

  implicit none

  character(len=*), intent(in) :: filename
  integer, intent(in) :: nelem_expected
  type(t_gfdb), intent(inout) :: db
  logical, intent(out) :: ok

  ! local parameters
  integer(kind=8) :: fsize,mval
  integer :: nrec,i,ier
  double precision :: cx,cy,cz
  logical :: exists

  ok = .false.

  call gf_file_exists(filename,exists)
  if (.not. exists) return

  inquire(file=trim(filename),size=fsize)
  if (fsize <= 0) return

  ! 8 bytes of Morton code + 3 * 8 bytes of centroid
  if (mod(fsize,32_8) /= 0) return

  nrec = int(fsize / 32_8)
  if (nrec <= 0) return
  if (nelem_expected >= 0 .and. nrec /= nelem_expected) return

  open(unit=IIN_GF,file=trim(filename),form='unformatted',access='stream', &
       status='old',action='read',iostat=ier)
  if (ier /= 0) return

  allocate(db%morton(nrec),db%morton_hex(nrec),db%centroid(3,nrec),stat=ier)
  if (ier /= 0) then
    close(IIN_GF)
    return
  endif

  do i = 1,nrec
    read(IIN_GF,iostat=ier) mval,cx,cy,cz
    if (ier /= 0) goto 99

    db%morton(i) = mval
    db%centroid(1,i) = cx
    db%centroid(2,i) = cy
    db%centroid(3,i) = cz
    write(db%morton_hex(i),'(Z16.16)') mval
  enddo

  close(IIN_GF)

  ! raw bytes: apply the range test too, so that an unreadable file makes us
  ! fall through to the text manifest rather than trusting nonsense
  if (.not. gf_index_is_sane(db,nrec,check_range = .true.)) goto 98

  db%nelem = nrec
  ok = .true.
  return

99 continue
  close(IIN_GF)
98 continue
  deallocate(db%morton,db%morton_hex,db%centroid)

  end subroutine gf_try_centroids_bin

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_try_manifest_csv(filename,db,ok)

! reads the text element index: a header line then 'morton_hex,cx,cy,cz'

  implicit none

  character(len=*), intent(in) :: filename
  type(t_gfdb), intent(inout) :: db
  logical, intent(out) :: ok

  ! local parameters
  character(len=MAX_STRING_LEN) :: line
  integer :: nrec,i,ier,ic1,ic2,ic3
  logical :: exists

  ok = .false.

  call gf_file_exists(filename,exists)
  if (.not. exists) return

  call gf_count_manifest(filename,nrec)
  if (nrec <= 0) return

  open(unit=IIN_GF,file=trim(filename),form='formatted',status='old',action='read',iostat=ier)
  if (ier /= 0) return

  ! header
  read(IIN_GF,'(a)',iostat=ier) line
  if (ier /= 0) then
    close(IIN_GF)
    return
  endif

  allocate(db%morton(nrec),db%morton_hex(nrec),db%centroid(3,nrec),stat=ier)
  if (ier /= 0) then
    close(IIN_GF)
    return
  endif

  do i = 1,nrec
    read(IIN_GF,'(a)',iostat=ier) line
    if (ier /= 0) goto 99

    ic1 = index(line,',')
    if (ic1 <= 1) goto 99
    ic2 = index(line(ic1+1:),',')
    if (ic2 <= 0) goto 99
    ic2 = ic1 + ic2
    ic3 = index(line(ic2+1:),',')
    if (ic3 <= 0) goto 99
    ic3 = ic2 + ic3

    if (ic1 - 1 /= GF_MORTON_HEXLEN) goto 99
    db%morton_hex(i) = line(1:ic1-1)

    read(db%morton_hex(i),'(Z16)',iostat=ier) db%morton(i)
    if (ier /= 0) goto 99

    read(line(ic1+1:ic2-1),*,iostat=ier) db%centroid(1,i)
    if (ier /= 0) goto 99
    read(line(ic2+1:ic3-1),*,iostat=ier) db%centroid(2,i)
    if (ier /= 0) goto 99
    read(line(ic3+1:),*,iostat=ier) db%centroid(3,i)
    if (ier /= 0) goto 99
  enddo

  close(IIN_GF)

  ! as for centroids.bin: a failure here falls through to the element scan
  if (.not. gf_index_is_sane(db,nrec,check_range = .true.)) then
    deallocate(db%morton,db%morton_hex,db%centroid)
    return
  endif

  db%nelem = nrec
  ok = .true.
  return

99 continue
  close(IIN_GF)
  deallocate(db%morton,db%morton_hex,db%centroid)

  end subroutine gf_try_manifest_csv

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_scan_element_dirs(db,ierr)

! builds the element index straight from {GFDB}/elements/, by reading the
! cx/cy/cz attributes of each coordinates.h5
!
! This is the only route that works on a database that has never been
! post-processed, which is what the solver actually produces today.
! Directory names are the Morton codes in Z16.16 format, and sorting them
! as strings gives the same ascending order as sorting the codes: they are
! fixed width, upper case, and never exceed 2^63 (21 bits per axis,
! interleaved into bits 0..62).

  implicit none

  type(t_gfdb), intent(inout) :: db
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: elemdir,filename
  character(len=GF_MORTON_HEXLEN), dimension(:), allocatable :: names
  integer(kind=GF_HID) :: fid
  integer :: nfound,i,ier,ierr2

  elemdir = trim(db%path)//'/elements'

  call gf_list_dir(elemdir,'',.true.,GF_MORTON_HEXLEN,names,nfound,ierr)
  if (ierr /= GF_OK) return

  if (nfound <= 0) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'no element directories under '//trim(elemdir))
    return
  endif

  allocate(db%morton(nfound),db%morton_hex(nfound),db%centroid(3,nfound),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the element index')
    return
  endif

  do i = 1,nfound
    db%morton_hex(i) = names(i)

    read(db%morton_hex(i),'(Z16)',iostat=ier) db%morton(i)
    if (ier /= 0) then
      call gf_set_error(ierr,GF_ERR_FORMAT, &
        'element directory name is not a 16-digit Morton code: '//trim(names(i)))
      return
    endif

    filename = trim(elemdir)//'/'//db%morton_hex(i)//'/coordinates.h5'

    call gf_h5_file_open(filename,fid,ierr)
    if (ierr /= GF_OK) return

    call gf_h5_read_attr_d(fid,'cx',db%centroid(1,i),ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'cy',db%centroid(2,i),ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'cz',db%centroid(3,i),ierr)

    call gf_h5_file_close(fid,ierr2)
    if (ierr /= GF_OK) return
  enddo

  ! last route, nothing to fall through to: structural invariants only, so an
  ! unusual but legitimate database is never rejected on its centroid range
  if (.not. gf_index_is_sane(db,nfound,check_range = .false.)) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'implausible element centroids or Morton ordering')
    return
  endif

  db%nelem = nfound
  ierr = GF_OK

  end subroutine gf_scan_element_dirs

!
!-------------------------------------------------------------------------------------------------
!

  logical function gf_index_is_sane(db,n,check_range)

! sanity check on a freshly parsed element index
!
! Two tiers, because a failure means different things on different routes.
!
! Structural, always applied: centroids must be finite, and Morton codes
! must be non-negative and strictly ascending. Codes are 21 bits per axis
! interleaved into bits 0..62, so the sign bit is never set; both writers
! sort, and the directory scan sorts lexicographically over fixed-width
! upper-case hex, which is the same order. A duplicate would mean two
! element directories collided. None of this can misfire on a database that
! was written correctly.
!
! Range, applied only where falling through to another route is possible:
! each centroid must lie inside the mesh bounding box of mesh_info.h5, with
! a margin of 1e-6 of the largest coordinate for round-off. This is what
! catches a byte-swapped or otherwise unreadable centroids.bin, or a
! manifest.csv whose columns are not what we assume — in both cases we then
! read the index from somewhere safer. It is deliberately *not* applied to
! the element-directory scan, which has nowhere to fall through to: values
! read from HDF5 attributes cannot be misinterpreted the way raw bytes can,
! so an unusual-but-legitimate database must not be rejected there.
!
! Note the order of the tests. This runs on bytes that came straight off
! disk and have not been validated by anything, so it must reach no
! floating-point operation that could trap: the project compiles with
! -ffpe-trap=invalid,zero,overflow, under which squaring a NaN or a 1e300
! read out of a corrupt file kills the process. Finiteness is therefore
! established first, by the non-signalling bit test in gf_is_finite(), and
! each component is bounded before anything is squared.

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(in) :: n
  logical, intent(in) :: check_range

  ! local parameters
  double precision, parameter :: BBOX_MARGIN = 1.d-6
  double precision :: margin
  integer :: i,j

  gf_index_is_sane = .false.

  margin = BBOX_MARGIN * db%length_scale

  do i = 1,n
    do j = 1,3
      if (.not. gf_is_finite(db%centroid(j,i))) return
      if (check_range) then
        if (db%centroid(j,i) < db%bbox(2*j-1) - margin) return
        if (db%centroid(j,i) > db%bbox(2*j) + margin) return
      endif
    enddo

    if (db%morton(i) < 0) return
    if (i > 1) then
      if (db%morton(i) <= db%morton(i-1)) return
    endif
  enddo

  gf_index_is_sane = .true.

  end function gf_index_is_sane

!
!-------------------------------------------------------------------------------------------------
!

! gf_is_finite() moved to gf_par in Stage 9: the C facade screens every
! value that crosses the boundary with it, and gf_source (a kernel module,
! below the HDF5 tier) needs it too. It is used unchanged here, by use
! association.

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_count_manifest(filename,nrec)

! counts the data lines of a manifest.csv, i.e. its line count minus the header
!
! returns -1 when the file does not exist or cannot be read

  implicit none

  character(len=*), intent(in) :: filename
  integer, intent(out) :: nrec

  ! local parameters
  character(len=MAX_STRING_LEN) :: line
  integer :: ier,n
  logical :: exists

  nrec = -1

  call gf_file_exists(filename,exists)
  if (.not. exists) return

  open(unit=IIN_GF,file=trim(filename),form='formatted',status='old',action='read',iostat=ier)
  if (ier /= 0) return

  ! header
  read(IIN_GF,'(a)',iostat=ier) line
  if (ier /= 0) then
    close(IIN_GF)
    return
  endif

  n = 0
  do
    read(IIN_GF,'(a)',iostat=ier) line
    if (ier /= 0) exit
    if (len_trim(line) == 0) cycle
    n = n + 1
  enddo

  close(IIN_GF)

  nrec = n

  end subroutine gf_count_manifest

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_stations(db,ierr)

! enumerates the .h5 files under {GFDB}/stations/ and reads each station's
! metadata and stf
!
! Nothing in the database records the station list, so this is a directory
! scan; see src/gf3d/gf_dirlist.c.

  implicit none

  type(t_gfdb), intent(inout) :: db
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: stadir,filename
  character(len=GF_STATION_ID_LEN+3), dimension(:), allocatable :: names
  integer(kind=GF_HID) :: fid
  integer :: nfound,i,ier,ierr2,idot,nlen
  integer :: ndims
  integer(kind=8), dimension(1) :: dims
  logical :: exists

  stadir = trim(db%path)//'/stations'

  call gf_dir_exists(stadir,exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_NO_PATH,'no such directory: '//trim(stadir))
    return
  endif

  call gf_list_dir(stadir,'.h5',.false.,GF_STATION_ID_LEN+3,names,nfound,ierr)
  if (ierr /= GF_OK) return

  if (nfound <= 0) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'no station files under '//trim(stadir))
    return
  endif

  allocate(db%stations(nfound),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the station table')
    return
  endif
  db%nstations = nfound

  do i = 1,nfound
    ! '{net}.{sta}.h5' -> network, station
    nlen = len_trim(names(i)) - 3
    if (nlen <= 0) then
      call gf_set_error(ierr,GF_ERR_FORMAT,'unexpected station file name: '//trim(names(i)))
      return
    endif

    db%stations(i)%id = names(i)(1:nlen)

    idot = index(db%stations(i)%id,'.')
    if (idot <= 1 .or. idot >= nlen) then
      call gf_set_error(ierr,GF_ERR_FORMAT, &
        'station file name is not NET.STA.h5: '//trim(names(i)))
      return
    endif
    db%stations(i)%network = db%stations(i)%id(1:idot-1)
    db%stations(i)%station = db%stations(i)%id(idot+1:nlen)

    filename = trim(stadir)//'/'//trim(names(i))

    call gf_h5_file_open(filename,fid,ierr)
    if (ierr /= GF_OK) return

    call gf_h5_read_attr_d(fid,'latitude',db%stations(i)%latitude,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'longitude',db%stations(i)%longitude,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'depth',db%stations(i)%depth,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'x',db%stations(i)%x,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'y',db%stations(i)%y,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'z',db%stations(i)%z,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'hdur',db%stations(i)%hdur,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'f_cutoff',db%stations(i)%f_cutoff,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'factor_force_source', &
                                              db%stations(i)%factor_force_source,ierr)
    if (ierr == GF_OK) call gf_h5_read_attr_d(fid,'time_shift',db%stations(i)%time_shift,ierr)
    if (ierr /= GF_OK) then
      call gf_h5_file_close(fid,ierr2)
      return
    endif

    ! source time function, on the unsubsampled solver time axis
    ndims = 1
    call gf_h5_dset_dims(fid,'stf',ndims,dims,ierr)
    if (ierr /= GF_OK) then
      call gf_h5_file_close(fid,ierr2)
      return
    endif

    if (ndims /= 1 .or. dims(1) /= int(db%nstep,kind=8)) then
      call gf_h5_file_close(fid,ierr2)
      call gf_set_error(ierr,GF_ERR_FORMAT, &
        'stf of station '//trim(db%stations(i)%id)//' does not have nstep samples')
      return
    endif

    allocate(db%stations(i)%stf(db%nstep),stat=ier)
    if (ier /= 0) then
      call gf_h5_file_close(fid,ierr2)
      call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate an stf array')
      return
    endif

    call gf_h5_read_1d_d(fid,'stf',db%nstep,db%stations(i)%stf,ierr)

    call gf_h5_file_close(fid,ierr2)
    if (ierr /= GF_OK) return
  enddo

  ierr = GF_OK

  end subroutine gf_read_stations

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_validate(db,ierr)

! hard failures, not warnings
!
! Anything here that were allowed through as a warning would corrupt memory
! or produce a plausible wrong answer further down.

  use constants, only: NGLLX,NGLLY,NGLLZ

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: msg

  ! The GLL count is a compile-time parameter here (setup/constants.h:57) and
  ! the reused shape functions and anchor tables read it from `constants`. A
  ! database written with a different one would silently corrupt memory.
  if (db%ngllx /= NGLLX .or. db%nglly /= NGLLY .or. db%ngllz /= NGLLZ) then
    write(msg,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') &
      'database was written with NGLL = ',db%ngllx,' x ',db%nglly,' x ',db%ngllz, &
      ' but this build has ',NGLLX,' x ',NGLLY,' x ',NGLLZ, &
      '; rebuild with a matching NGLLX in setup/constants.h.in'
    call gf_set_error(ierr,GF_ERR_MISMATCH,trim(msg))
    return
  endif

  if (db%nstep <= 0 .or. db%nt_subsampled <= 0 .or. db%subsample_step <= 0) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'non-positive nstep / nt_subsampled / subsample_step')
    return
  endif

  if (db%nt_subsampled /= db%nstep / db%subsample_step) then
    call gf_set_error(ierr,GF_ERR_FORMAT, &
      'nt_subsampled does not equal nstep / subsample_step')
    return
  endif

  if (db%dt <= 0.d0) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'non-positive time step dt')
    return
  endif

  if (db%bbox(2) <= db%bbox(1) .or. db%bbox(4) <= db%bbox(3) .or. db%bbox(6) <= db%bbox(5)) then
    call gf_set_error(ierr,GF_ERR_FORMAT,'the mesh bounding box (bbox) is empty')
    return
  endif

  ierr = GF_OK

  end subroutine gf_validate

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_completion(db,nincomplete,ierr)

! verifies that every element-station file exists and has computed_ALL set
!
! This matters because the HDF5 fill value is 0: a force component that was
! never written reads back as a plausible-looking array of zeros rather than
! as an error. The writer sets computed_N / computed_E / computed_Z as each
! reciprocal run finishes and computed_ALL once all three have.

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(out) :: nincomplete
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename,first_bad
  integer(kind=GF_HID) :: fid
  integer :: ielem,ista,ival,ierr2
  logical :: exists

  nincomplete = 0
  first_bad = ''

  do ista = 1,db%nstations
    do ielem = 1,db%nelem

      filename = trim(db%path)//'/elements/'//db%morton_hex(ielem)//'/' &
                 //trim(db%stations(ista)%id)//'.h5'

      call gf_file_exists(filename,exists)
      if (.not. exists) then
        nincomplete = nincomplete + 1
        if (len_trim(first_bad) == 0) first_bad = trim(filename)//' (missing)'
        cycle
      endif

      call gf_h5_file_open(filename,fid,ierr)
      if (ierr /= GF_OK) then
        nincomplete = nincomplete + 1
        if (len_trim(first_bad) == 0) first_bad = trim(filename)//' (unreadable)'
        cycle
      endif

      ival = 0
      if (gf_h5_has_attr(fid,'computed_ALL')) then
        call gf_h5_read_attr_i(fid,'computed_ALL',ival,ierr)
        if (ierr /= GF_OK) ival = 0
      endif

      call gf_h5_file_close(fid,ierr2)

      if (ival == 0) then
        nincomplete = nincomplete + 1
        if (len_trim(first_bad) == 0) first_bad = trim(filename)//' (computed_ALL not set)'
      endif
    enddo
  enddo

  if (nincomplete > 0) then
    call gf_set_error(ierr,GF_ERR_INCOMPLETE, &
      'incomplete database: first offender '//trim(first_bad))
    return
  endif

  ierr = GF_OK

  end subroutine gf_check_completion

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_print_info(db,iunit)

! prints every number in the handle, one 'key = value' per line
!
! Kept diffable on purpose: the Stage 1 acceptance test is a comparison of
! this output against `h5dump -A`, and this stays the first thing to run
! when a database will not load.

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(in) :: iunit

  ! local parameters
  integer :: i

  write(iunit,'(a)') 'database'
  write(iunit,'(a,a)')      '  path                 = ',trim(db%path)
  write(iunit,'(a,a)')      '  element index from   = ',trim(db%index_source)
  write(iunit,'(a,a)')      '  flavor               = ',trim(db%flavor)
  write(iunit,'(a,i0)')     '  format_version       = ',db%format_version
  write(iunit,'(a)') ''

  write(iunit,'(a)') 'time axis'
  write(iunit,'(a,es22.14)') '  dt                   = ',db%dt
  write(iunit,'(a,es22.14)') '  t0                   = ',db%t0
  write(iunit,'(a,i0)')      '  nstep                = ',db%nstep
  write(iunit,'(a,i0)')      '  nt_subsampled        = ',db%nt_subsampled
  write(iunit,'(a,i0)')      '  subsample_step       = ',db%subsample_step
  write(iunit,'(a,es22.14)') '  dt_subsampled        = ',db%dt * dble(db%subsample_step)
  write(iunit,'(a)') ''

  write(iunit,'(a)') 'mesh'
  write(iunit,'(a,i0,a,i0,a,i0)') '  ngll                 = ',db%ngllx,' x ',db%nglly,' x ',db%ngllz
  write(iunit,'(a,i0)')     '  neighbor_shells      = ',db%neighbor_shells
  write(iunit,'(a,i0)')     '  buffer_size          = ',db%buffer_size
  write(iunit,'(a,es22.14)') '  scale_displ          = ',db%scale_displ
  write(iunit,'(a,i0)')     '  ngnod                = ',db%ngnod
  write(iunit,'(a,es22.14)') '  gf_min_period        = ',db%gf_min_period
  write(iunit,'(a,2es22.14)') '  x min/max            = ',db%bbox(1),db%bbox(2)
  write(iunit,'(a,2es22.14)') '  y min/max            = ',db%bbox(3),db%bbox(4)
  write(iunit,'(a,2es22.14)') '  z min/max            = ',db%bbox(5),db%bbox(6)
  write(iunit,'(a)') ''

  write(iunit,'(a)') 'simulation flags'
  write(iunit,'(a,l1)')     '  ATTENUATION          = ',db%attenuation
  write(iunit,'(a,l1)')     '  ANISOTROPY           = ',db%anisotropy
  write(iunit,'(a)') ''

  write(iunit,'(a)') 'source coordinates'
  write(iunit,'(a,i0)')     '  UTM_PROJECTION_ZONE  = ',db%utm_zone
  write(iunit,'(a,l1)')     '  SUPPRESS_UTM_PROJECTION = ',db%suppress_utm
  write(iunit,'(a,l1)')     '  USE_SOURCES_RECEIVERS_Z = ',db%use_z
  write(iunit,'(a)') ''

  write(iunit,'(a)') 'elements'
  write(iunit,'(a,i0)')  '  nelem                = ',db%nelem
  if (db%nelem > 0) then
    write(iunit,'(a,a,a,3(es22.14,1x))') '  first                = ',db%morton_hex(1), &
      '  ',db%centroid(1,1),db%centroid(2,1),db%centroid(3,1)
    write(iunit,'(a,a,a,3(es22.14,1x))') '  last                 = ',db%morton_hex(db%nelem), &
      '  ',db%centroid(1,db%nelem),db%centroid(2,db%nelem),db%centroid(3,db%nelem)
  endif
  write(iunit,'(a)') ''

  write(iunit,'(a)') 'stations'
  write(iunit,'(a,i0)')  '  nstations            = ',db%nstations
  do i = 1,db%nstations
    write(iunit,'(a)') ''
    write(iunit,'(a,a)')       '  station              = ',trim(db%stations(i)%id)
    write(iunit,'(a,es22.14)') '    latitude           = ',db%stations(i)%latitude
    write(iunit,'(a,es22.14)') '    longitude          = ',db%stations(i)%longitude
    write(iunit,'(a,es22.14)') '    depth              = ',db%stations(i)%depth
    write(iunit,'(a,3es22.14)') '    x, y, z            = ',db%stations(i)%x,db%stations(i)%y,db%stations(i)%z
    write(iunit,'(a,es22.14)') '    hdur               = ',db%stations(i)%hdur
    write(iunit,'(a,es22.14)') '    f_cutoff           = ',db%stations(i)%f_cutoff
    write(iunit,'(a,es22.14)') '    factor_force_source= ',db%stations(i)%factor_force_source
    write(iunit,'(a,es22.14)') '    time_shift         = ',db%stations(i)%time_shift
    write(iunit,'(a,i0)')      '    stf samples        = ',size(db%stations(i)%stf)
    write(iunit,'(a,es22.14)') '    stf max            = ',maxval(abs(db%stations(i)%stf))
  enddo

  end subroutine gf_print_info

!
!-------------------------------------------------------------------------------------------------
!

!
!-------------------------------------------------------------------------------------------------
!
!  filesystem helpers
!
!  Fortran's inquire(file=...) is not required to report on directories and
!  compilers disagree, and there is no portable way to read a directory at
!  all — hence src/gf3d/gf_dirlist.c.
!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_file_exists(filename,exists)

  implicit none

  character(len=*), intent(in) :: filename
  logical, intent(out) :: exists

  ! local parameters
  integer :: n,want_dirs,iexists

  n = len_trim(filename)
  want_dirs = 0
  iexists = 0

  call gf_path_exists(trim(filename),n,want_dirs,iexists)

  exists = (iexists /= 0)

  end subroutine gf_file_exists

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_dir_exists(dirname,exists)

  implicit none

  character(len=*), intent(in) :: dirname
  logical, intent(out) :: exists

  ! local parameters
  integer :: n,want_dirs,iexists

  n = len_trim(dirname)
  want_dirs = 1
  iexists = 0

  call gf_path_exists(trim(dirname),n,want_dirs,iexists)

  exists = (iexists /= 0)

  end subroutine gf_dir_exists

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_list_dir(dirname,suffix,want_dirs,namelen,names,nfound,ierr)

! sorted listing of a directory
!
! Scans twice: once to count, once to fill, so the caller never has to guess
! a capacity.

  implicit none

  character(len=*), intent(in) :: dirname
  character(len=*), intent(in) :: suffix
  logical, intent(in) :: want_dirs
  integer, intent(in) :: namelen
  character(len=namelen), dimension(:), allocatable, intent(out) :: names
  integer, intent(out) :: nfound
  integer, intent(out) :: ierr

  ! local parameters
  ! note: `sfx` is a fixed-size buffer rather than trim(suffix) so that C is
  !       never handed the address of a zero-length string; `slen` alone says
  !       how much of it to look at
  character(len=32) :: sfx
  integer :: ndir,slen,nmax,ier,iwant

  nfound = 0
  ndir = len_trim(dirname)
  slen = len_trim(suffix)
  if (slen > len(sfx)) then
    call gf_set_error(ierr,GF_ERR_ARG,'suffix filter is too long')
    return
  endif
  sfx = suffix

  iwant = 0
  if (want_dirs) iwant = 1

  ! first pass: count only. Uses the same declared type for `names` as the
  ! second pass, so that there is one consistent implicit interface here.
  allocate(names(1),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate a directory listing')
    return
  endif
  names(:) = ''

  nmax = 0
  call gf_dir_scan(trim(dirname),ndir,sfx,slen,iwant,nmax,namelen,names,nfound,ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_IO,'could not list directory: '//trim(dirname))
    return
  endif

  if (nfound <= 0) then
    deallocate(names)
    allocate(names(0),stat=ier)
    if (ier /= 0) then
      call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate a directory listing')
      return
    endif
    ierr = GF_OK
    return
  endif

  deallocate(names)
  allocate(names(nfound),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate a directory listing')
    return
  endif
  names(:) = ''

  nmax = nfound
  call gf_dir_scan(trim(dirname),ndir,sfx,slen,iwant,nmax,namelen,names,nfound,ier)
  if (ier == 2) then
    call gf_set_error(ierr,GF_ERR_FORMAT, &
      'an entry name in '//trim(dirname)//' is longer than this reader expects')
    return
  else if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_IO,'could not list directory: '//trim(dirname))
    return
  endif

  ierr = GF_OK

  end subroutine gf_list_dir

  end module gf_database
