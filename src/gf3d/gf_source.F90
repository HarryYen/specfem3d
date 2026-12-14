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
!---- Reading a seismic source.
!----
!---- A thin wrapper over src/specfem3D/get_force.f90 and get_cmt.f90
!---- rather than a second parser. That is the whole point of going
!---- in-repo: those readers also apply the unit conversion and the
!---- half-duration clamps --
!----
!----     moment tensor: dyne-cm * 1.d-7 -> N.m           (get_cmt.f90)
!----     force:         factor force source, already N  (get_force.f90)
!----
!---- so the amplitude scaling comes from the solver's own source and cannot
!---- drift away from it. A pure scale error is invisible in waveform shape
!---- and fatal for a moment inversion, which is exactly the kind of mistake
!---- a re-implementation would be free to make.
!----
!---- Both readers take the file name as their first argument, a
!---- character(len=MAX_STRING_LEN), and a user_source_time_function array
!---- of shape (NSTEP_STF,NSOURCES_STF) that stays untouched because
!---- gf_shared_params turns USE_EXTERNAL_SOURCE_FILE off. They call
!---- read_external_stf() only when it is on; gf_mpi_stubs provides a stub.
!----
!---- Coordinate labels (spec A11)
!---- ----------------------------
!---- The readers take the number after the ':' and ignore the label, so a
!---- file may say `latitude:` or `latorUTM:`. A file that says `latitude`/
!---- `longitude` gives geographic coordinates, which mean nothing in a mesh
!---- built with SUPPRESS_UTM_PROJECTION; gf_check_coord_labels refuses that
!---- combination before the reader runs.
!----
!---- Units of the position: latorUTM and longorUTM in degrees (in m when
!---- the database has SUPPRESS_UTM_PROJECTION), depth in km (z in m when it
!---- has USE_SOURCES_RECEIVERS_Z), exactly as the files give them.
!----
!---- What lives outside the readers, and is a silent bug if missed
!---- ------------------------------------------------------------
!---- * get_force stores its `f0:` field in `hdur` (a Gaussian half
!----   duration for types 0 and 2, a dominant frequency for a Ricker).
!----   get_cmt stores the raw *triangle* half duration; the conversion to a
!----   Gaussian width is hdur/SOURCE_DECAY_MIMIC_TRIANGLE and happens at
!----   setup_sources_receivers.f90:480, in the caller (both kinds).
!---- * Both zero `tshift_src` when NSOURCES == 1 and return the original in
!----   min_tshift_src_original, so t = 0 is the centroid time. Those seconds are origin-time metadata for Stage
!----   10's SAC headers, not part of the trace.
!----
!---- The `stop`s in the readers, and the way round them (Stage 9)
!---- -----------------------------------------------------------
!---- get_force `stop`s on malformed input (a zero period or rise time, an
!---- unknown force type, a zero direction vector) and both readers on a
!---- missing file, which breaks this library's no-stop
!---- invariant. A `stop` inside lib/libgf3d.so kills the calling Python
!---- interpreter with no traceback, so the C facade must not be able to
!---- reach one.
!----
!---- The common case -- a missing file -- is pre-empted below with an
!---- inquire(). For the rest, Stage 9 does not fork the readers (that would
!---- give up the arithmetic reuse that motivates using them) and does not
!---- add a validating pre-pass (that would amount to a second parser).
!---- Instead the *file* route stays exactly as it is, for xgf3d and for a
!---- Fortran caller, and the C/Python route never enters it: the caller
!---- passes values, and gf_source_set_cmt/gf_source_set_force apply the
!---- readers' own post-parse arithmetic to them, returning an error code
!---- where the reader would stop. Parsing a CMTSOLUTION is then the Python
!---- side's job, which is where a malformed file should be diagnosed anyway.
!----
!---- The two routes are pinned against each other by tests/gf3d/
!---- 4d.test_gf_source, at the suite's derived tolerance: they are separate
!---- compilation units evaluating the same expressions.
!----
!---- No `use hdf5`: this is a kernel module.
!----

  module gf_source

  use gf_par, only: t_gfdb,t_gf_source,gf_set_error,gf_is_finite,gf_all_finite, &
                    GF_OK,GF_ERR_ARG,GF_ERR_NO_FILE,GF_ERR_FORMAT, &
                    GF_SRC_FORCE,GF_SRC_CMT

  use gf_shared_params, only: gf_init_shared_params

  implicit none

  private

  public :: gf_read_force_source
  public :: gf_read_cmt_source
  public :: gf_read_source
  public :: gf_source_set_cmt
  public :: gf_source_set_force
  public :: gf_detect_source_type
  public :: gf_check_coord_labels
  public :: gf_force_direction
  public :: gf_print_source

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_force_source(db,filename,src,ierr)

! reads a FORCESOLUTION through the solver's own get_force()
!
! The database supplies the solver time step the reciprocal runs used.
! get_force reads it from shared_parameters (gf_shared_params sets it)
! because several of its source time function branches clamp hdur to 5*DT,
! and a different DT here would put a different floor on the source it
! reports.

  use constants, only: MAX_STRING_LEN,CUSTOM_REAL

  implicit none

  type(t_gfdb), intent(in) :: db
  character(len=*), intent(in) :: filename
  type(t_gf_source), intent(out) :: src
  integer, intent(out) :: ierr

  ! one source per file: this library extracts for one source at a time, and
  ! get_force's NSOURCES > 1 machinery exists for the solver's multi-source
  ! runs, where it also rebases tshift_src onto the earliest source
  integer, parameter :: NSOURCES = 1

  ! local parameters
  double precision, dimension(NSOURCES) :: tshift_src,hdur,lat,lon,depth
  double precision, dimension(NSOURCES) :: factor_force_source
  double precision, dimension(NSOURCES) :: comp_E,comp_N,comp_Z_UP
  integer, dimension(NSOURCES) :: force_stf
  double precision :: min_tshift_src_original,dt
  real(kind=CUSTOM_REAL), dimension(1,1) :: user_stf
  character(len=MAX_STRING_LEN) :: fname
  logical :: exists

  src = t_gf_source()

  ! get_force reads the globals this installs from the handle; see
  ! gf_source_set_cmt
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  dt = db%dt

  if (len_trim(filename) == 0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_read_force_source: no FORCESOLUTION path given')
    return
  endif

  if (dt <= 0.d0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_read_force_source: the database time step must be positive')
    return
  endif

  ! get_force stops on a missing file, so catch that here: it is by far
  ! the most likely way a caller gets this wrong
  inquire(file=trim(filename),exist=exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_NO_FILE,'no such FORCESOLUTION file: '//trim(filename))
    return
  endif

  ! spec A11: geographic labels on a mesh that is not in UTM
  call gf_check_coord_labels(filename,db%suppress_utm,ierr)
  if (ierr /= GF_OK) return

  fname = filename
  call get_force(fname,tshift_src,hdur,lat,lon,depth,NSOURCES, &
                 min_tshift_src_original,force_stf,factor_force_source, &
                 comp_E,comp_N,comp_Z_UP,user_stf)

  src%source_type = GF_SRC_FORCE
  src%filename = filename

  src%latitude  = lat(1)
  src%longitude = lon(1)
  src%depth     = depth(1)

  ! the file's f0: field (a half duration for types 0 and 2); the name is
  ! get_force's
  src%hdur = hdur(1)

  src%tshift_src = tshift_src(1)
  src%min_tshift_src_original = min_tshift_src_original

  src%force_stf = force_stf(1)
  src%factor_force_source = factor_force_source(1)
  src%comp_dir_vect_source_E    = comp_E(1)
  src%comp_dir_vect_source_N    = comp_N(1)
  src%comp_dir_vect_source_Z_UP = comp_Z_UP(1)

  ierr = GF_OK

  end subroutine gf_read_force_source

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_cmt_source(db,filename,src,ierr)

! reads a CMTSOLUTION through the solver's own get_cmt()
!
! Three things live *outside* get_cmt and are silent bugs if a caller
! forgets them; all three are recorded here rather than in a stage document
! that a future reader may not have:
!
!  1. `hdur` comes back as the raw *triangle* half duration. The conversion
!     to a Gaussian width is hdur/SOURCE_DECAY_MIMIC_TRIANGLE and happens at
!     setup_sources_receivers.f90:480, in the caller. Miss it and every
!     trace is wrong by a factor of 1.628 in duration. gf_stf applies it in
!     Stage 5; nothing here does.
!  2. `tshift_src` is zeroed when NSOURCES == 1 and the original returned in
!     min_tshift_src_original, so t = 0 is the centroid time. Those seconds
!     are origin-time metadata, not part of the trace.
!  3. USE_EXTERNAL_SOURCE_FILE (shared_parameters) zeroes hdur entirely;
!     gf_shared_params turns it off.

  use constants, only: MAX_STRING_LEN,CUSTOM_REAL

  implicit none

  type(t_gfdb), intent(in) :: db
  character(len=*), intent(in) :: filename
  type(t_gf_source), intent(out) :: src
  integer, intent(out) :: ierr

  ! one source per file, as for the force case
  integer, parameter :: NSOURCES = 1

  ! local parameters
  double precision, dimension(NSOURCES) :: tshift_src,hdur,lat,lon,depth
  double precision, dimension(6,NSOURCES) :: moment_tensor
  double precision :: min_tshift_src_original,sec,dt
  integer :: yr,jda,mo,da,ho,mi
  real(kind=CUSTOM_REAL), dimension(1,1) :: user_stf
  character(len=MAX_STRING_LEN) :: fname
  logical :: exists

  src = t_gf_source()

  ! get_cmt reads the globals this installs from the handle; see
  ! gf_source_set_cmt
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  dt = db%dt

  if (len_trim(filename) == 0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_read_cmt_source: no CMTSOLUTION path given')
    return
  endif

  if (dt <= 0.d0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_read_cmt_source: the database time step must be positive')
    return
  endif

  ! get_cmt stops on a missing file
  inquire(file=trim(filename),exist=exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_NO_FILE,'no such CMTSOLUTION file: '//trim(filename))
    return
  endif

  ! spec A11: geographic labels on a mesh that is not in UTM
  call gf_check_coord_labels(filename,db%suppress_utm,ierr)
  if (ierr /= GF_OK) return

  fname = filename
  call get_cmt(fname,yr,jda,mo,da,ho,mi,sec, &
               tshift_src,hdur,lat,lon,depth,moment_tensor, &
               dt,NSOURCES,min_tshift_src_original,user_stf)

  src%source_type = GF_SRC_CMT
  src%filename = filename

  src%latitude  = lat(1)
  src%longitude = lon(1)
  src%depth     = depth(1)

  ! the raw triangle half duration -- see note 1 above
  src%hdur = hdur(1)

  src%tshift_src = tshift_src(1)
  src%min_tshift_src_original = min_tshift_src_original

  ! (Mrr,Mtt,Mpp,Mrt,Mrp,Mtp) in N.m: get_cmt has already multiplied the
  ! file's dyne-cm by 1.d-7
  src%moment_tensor(1:6) = moment_tensor(1:6,1)

  ! the inverse of that factor: the moment-tensor partials are per dyne-cm,
  ! i.e. per unit of what the file says, so it has to be known here
  src%scale_moment = 1.d7

  src%yr = yr ; src%jda = jda ; src%mo = mo
  src%da = da ; src%ho = ho ; src%mi = mi
  src%sec = sec

  ! the one header field get_cmt reads past
  call gf_cmt_event_name(filename,src%event_name)

  ierr = GF_OK

  end subroutine gf_read_cmt_source

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_source_set_cmt(db,src,lat,lon,depth_km,hdur,time_shift,moment_dynecm,ierr)

! builds a CMT source from values rather than from a file
!
! This is what the C facade calls, so that no path reachable from Python
! enters get_cmt() and its stop statements (see the module header).
!
! Everything get_cmt does to the numbers *after* it has parsed them is
! applied here, line by line, so that the two routes cannot drift:
!
!   get_cmt.f90:367-374 hdur = max(hdur, 5*DT); with USE_RICKER_TIME_FUNCTION
!                       max(hdur, TINYVAL) instead. A null half duration
!                       means a Heaviside, replaced by a very short error
!                       function.
!   get_cmt.f90:405     NOISE_TOMOGRAPHY /= 0 zeroes hdur entirely
!   get_cmt.f90:408     USE_EXTERNAL_SOURCE_FILE does the same; this and the
!                       two flags above are fixed by gf_shared_params, and
!                       all three are mirrored so that changing one cannot
!                       make the two routes disagree
!   get_cmt.f90:411-413 NSOURCES == 1 zeroes tshift_src and returns the file's
!                       value in min_tshift_src_original, so t = 0 is the
!                       centroid time
!   get_cmt.f90:429     moment_tensor * 1.d-7, dyne-cm to N.m
!
! `moment_dynecm` is (Mrr,Mtt,Mpp,Mrt,Mrp,Mtp) in dyne-cm, i.e. the
! CMTSOLUTION's own numbers and units. `lat` and `lon` are latorUTM and
! longorUTM, `depth_km` is km (z in m with USE_SOURCES_RECEIVERS_Z), `hdur` the raw
! triangle half duration in seconds, `time_shift` the file's `time shift:`
! in seconds. The database supplies the solver step the hdur clamp needs.
!
! The PDE header fields and the event name are left blank: they exist for
! Stage 10's SAC headers, which the in-memory API does not write.

  use constants, only: TINYVAL

  use shared_parameters, only: NOISE_TOMOGRAPHY,USE_EXTERNAL_SOURCE_FILE,USE_RICKER_TIME_FUNCTION

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(out) :: src
  double precision, intent(in) :: lat,lon,depth_km,hdur,time_shift
  double precision, dimension(6), intent(in) :: moment_dynecm
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: hdur_use,dt

  src = t_gf_source()

  ! this handle's coordinate conventions and time step: the globals the
  ! reused solver routines read are per process, so a second open database
  ! would otherwise be the one they describe
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  dt = db%dt

  ! screened before anything arithmetic touches them: a NaN latitude would
  ! pass reduce()'s range test in gf_locate (both comparisons are false)
  ! and reach the kd-tree, which stops when it finds no point
  if (.not. (gf_is_finite(lat) .and. gf_is_finite(lon) .and. gf_is_finite(depth_km) &
       .and. gf_is_finite(hdur) .and. gf_is_finite(time_shift) .and. gf_is_finite(dt))) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_source_set_cmt: a source parameter is not finite')
    return
  endif
  if (.not. gf_all_finite(moment_dynecm)) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_source_set_cmt: a moment tensor component is not finite')
    return
  endif

  if (dt <= 0.d0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_source_set_cmt: the database time step must be positive')
    return
  endif

  src%source_type = GF_SRC_CMT
  src%filename = ''

  src%latitude  = lat
  src%longitude = lon
  src%depth     = depth_km

  ! get_cmt.f90:367-374, and then :405/:408
  hdur_use = hdur
  if (USE_RICKER_TIME_FUNCTION) then
    if (hdur_use < TINYVAL) hdur_use = TINYVAL
  else
    if (hdur_use < 5.d0 * dt) hdur_use = 5.d0 * dt
  endif
  if (NOISE_TOMOGRAPHY /= 0) hdur_use = 0.d0
  if (USE_EXTERNAL_SOURCE_FILE) hdur_use = 0.d0

  src%hdur = hdur_use

  ! get_cmt.f90:411-413
  src%tshift_src = 0.d0
  src%min_tshift_src_original = time_shift

  ! get_cmt.f90:429
  src%moment_tensor(1:6) = moment_dynecm(1:6) * 1.d-7
  src%scale_moment = 1.d7

  ierr = GF_OK

  end subroutine gf_source_set_cmt

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_source_set_force(db,src,lat,lon,depth_km,f0,time_shift,force_stf, &
                                 factor_newton,dir_E,dir_N,dir_Z_UP,ierr)

! builds a force source from values rather than from a file
!
! The force half of gf_source_set_cmt, and the one that matters more for the
! no-stop invariant: get_force stops on three malformed inputs, and each of
! them is an error code here.
!
!   get_force.f90:226     USE_RICKER_TIME_FUNCTION overrides the type with 1
!   get_force.f90:230-271 per force_stf, the half-duration check:
!                           0, 2, 4  hdur = max(f0, 5*DT)
!                           1        Ricker, hdur = max(f0, TINYVAL)
!                           3, 5, 6  monochromatic, Brune, smoothed Brune;
!                                    f0 < TINYVAL *stops*
!                           other    *stops*
!                         (the reader writes `5. * DT`, a default-real
!                          literal that is exactly 5, so 5.d0*dt agrees
!                          bit for bit)
!   get_force.f90:277-283 a second, unconditional hdur = max(hdur, TINYVAL)
!   get_force.f90:285-296 a (near) zero-length direction vector *stops*
!   get_force.f90:299-305 NSOURCES == 1 zeroes tshift_src
!
! The factor is not rescaled: `factor force source:` is in N in the file
! and in the solver.
!
! `f0` is the FORCESOLUTION's `f0:` field -- a dominant frequency for a
! Ricker, a Gaussian half duration for types 0 and 2 -- which the reader
! stores in `hdur`. `lat`, `lon`, `depth_km` as for gf_source_set_cmt.
! The direction vector has arbitrary length; gf_force_direction
! normalises it.

  use constants, only: TINYVAL

  use shared_parameters, only: USE_RICKER_TIME_FUNCTION

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(out) :: src
  double precision, intent(in) :: lat,lon,depth_km,f0,time_shift
  integer, intent(in) :: force_stf
  double precision, intent(in) :: factor_newton,dir_E,dir_N,dir_Z_UP
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: hdur_use,norm,dt
  integer :: stf_type

  src = t_gf_source()

  ! see gf_source_set_cmt
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  dt = db%dt

  if (.not. (gf_is_finite(lat) .and. gf_is_finite(lon) .and. gf_is_finite(depth_km) &
       .and. gf_is_finite(f0) .and. gf_is_finite(time_shift) .and. gf_is_finite(dt) &
       .and. gf_is_finite(factor_newton) &
       .and. gf_is_finite(dir_E) .and. gf_is_finite(dir_N) .and. gf_is_finite(dir_Z_UP))) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_source_set_force: a source parameter is not finite')
    return
  endif

  if (dt <= 0.d0) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_source_set_force: the database time step must be positive')
    return
  endif

  ! get_force.f90:226
  stf_type = force_stf
  if (USE_RICKER_TIME_FUNCTION) stf_type = 1

  ! get_force.f90:230-271, with the stops turned into error codes
  hdur_use = f0
  select case (stf_type)
  case (0,2,4)
    ! Gaussian, step, or Meschede Gaussian: a null width means a Dirac,
    ! replaced by a very short function
    if (hdur_use < 5.d0 * dt) hdur_use = 5.d0 * dt
  case (1)
    ! Ricker: f0 is the dominant frequency
    if (hdur_use < TINYVAL) hdur_use = TINYVAL
  case (3)
    ! monochromatic: f0 is the period, and there is no sensible default
    if (hdur_use < TINYVAL) then
      call gf_set_error(ierr,GF_ERR_ARG, &
        'gf_source_set_force: a monochromatic force (source time function 3) needs a non-zero period')
      return
    endif
  case (5,6)
    ! Brune and smoothed Brune: f0 is the rise time
    if (hdur_use < TINYVAL) then
      call gf_set_error(ierr,GF_ERR_ARG, &
        'gf_source_set_force: a Brune force (source time function 5 or 6) needs a non-zero rise time')
      return
    endif
  case default
    call gf_set_error(ierr,GF_ERR_ARG, &
      'gf_source_set_force: unsupported source time function type (force_stf), expected 0 to 6')
    return
  end select

  ! get_force.f90:277-283
  if (hdur_use < TINYVAL) hdur_use = TINYVAL

  ! get_force.f90:285-296
  norm = sqrt(dir_E**2 + dir_N**2 + dir_Z_UP**2)
  if (norm < TINYVAL) then
    call gf_set_error(ierr,GF_ERR_ARG, &
      'gf_source_set_force: the force direction vector has (almost) zero length')
    return
  endif

  src%source_type = GF_SRC_FORCE
  src%filename = ''

  src%latitude  = lat
  src%longitude = lon
  src%depth     = depth_km

  src%hdur = hdur_use

  ! get_force.f90:299-305
  src%tshift_src = 0.d0
  src%min_tshift_src_original = time_shift

  src%force_stf = stf_type

  ! in N, as the file gives it
  src%factor_force_source = factor_newton

  src%comp_dir_vect_source_E    = dir_E
  src%comp_dir_vect_source_N    = dir_N
  src%comp_dir_vect_source_Z_UP = dir_Z_UP

  ierr = GF_OK

  end subroutine gf_source_set_force

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_cmt_event_name(filename,event_name)

! the `event name:` line of a CMTSOLUTION, or '' if there is none
!
! get_cmt parses everything else in the file but skips this line, and the
! solver takes the name from get_event_info_serial(), which reads a
! hard-coded DATA/CMTSOLUTION. The SAC KEVNM header (Stage 10) wants it, so
! it is scanned here: one line, one field, no numbers.

  use constants, only: MAX_STRING_LEN

  implicit none

  character(len=*), intent(in) :: filename
  character(len=*), intent(out) :: event_name

  ! local parameters
  character(len=MAX_STRING_LEN) :: line
  integer :: iunit,ios,icolon

  event_name = ''

  open(newunit=iunit,file=trim(filename),status='old',action='read',iostat=ios)
  if (ios /= 0) return

  do
    read(iunit,'(a)',iostat=ios) line
    if (ios /= 0) exit
    line = adjustl(line)
    if (line(1:11) == 'event name:') then
      icolon = index(line,':')
      event_name = adjustl(line(icolon+1:))
      exit
    endif
  enddo

  close(iunit)

  end subroutine gf_cmt_event_name

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_coord_labels(filename,suppress_utm,ierr)

! refuses geographic coordinates for a mesh that is not in UTM (spec A11)
!
! get_cmt and get_force read the number after each ':' and ignore the
! label, so `latitude: 23.5` and `latorUTM: 23.5` parse the same. When the
! database was built with SUPPRESS_UTM_PROJECTION the mesh is in plain
! metres and utm_geo() passes the two numbers through unchanged: a file in
! degrees would then put the source within a few hundred metres of the
! origin, without any error. A line labelled latitude or longitude
! (case-insensitive, before its ':') is taken as a statement that the file
! is in degrees.

  use constants, only: MAX_STRING_LEN

  implicit none

  character(len=*), intent(in) :: filename
  logical, intent(in) :: suppress_utm
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: line,label
  integer :: iin,ios,icolon,i,ic

  ierr = GF_OK
  if (.not. suppress_utm) return

  open(newunit=iin,file=trim(filename),status='old',action='read',iostat=ios)
  if (ios /= 0) then
    call gf_set_error(ierr,GF_ERR_NO_FILE,'could not open the source file: '//trim(filename))
    return
  endif

  do
    read(iin,'(a)',iostat=ios) line
    if (ios /= 0) exit
    icolon = index(line,':')
    if (icolon <= 1) cycle
    label = adjustl(line(1:icolon-1))
    ! lower case, ASCII only
    do i = 1,len_trim(label)
      ic = iachar(label(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) label(i:i) = achar(ic + 32)
    enddo
    if (label(1:8) == 'latitude' .or. label(1:9) == 'longitude') then
      close(iin)
      call gf_set_error(ierr,GF_ERR_ARG, &
        'source file gives latitude/longitude but the database mesh is not in UTM ' // &
        '(SUPPRESS_UTM_PROJECTION = .true.): '//trim(filename))
      return
    endif
  enddo

  close(iin)

  end subroutine gf_check_coord_labels

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_detect_source_type(filename,source_type,ierr)

! decides whether a file is a FORCESOLUTION or a CMTSOLUTION
!
! The two formats are distinguishable on their first non-blank line: a
! FORCESOLUTION opens with the literal token FORCE (get_force.f90 skips it as
! a header label), while a CMTSOLUTION opens with a PDE line whose first
! token is the data source, e.g. " PDE 1994 6 9 ...". Sniffing for FORCE is
! therefore both sufficient and stable -- and it beats asking the user to
! say which they meant, since getting it wrong would otherwise surface as a
! parse error deep inside a solver reader that answers with `stop`.

  use constants, only: MAX_STRING_LEN

  implicit none

  character(len=*), intent(in) :: filename
  integer, intent(out) :: source_type
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: line
  integer :: iin,ios
  logical :: exists

  source_type = 0

  inquire(file=trim(filename),exist=exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_NO_FILE,'no such source file: '//trim(filename))
    return
  endif

  open(newunit=iin,file=trim(filename),status='old',action='read',iostat=ios)
  if (ios /= 0) then
    call gf_set_error(ierr,GF_ERR_NO_FILE,'could not open the source file: '//trim(filename))
    return
  endif

  do
    read(iin,'(a)',iostat=ios) line
    if (ios /= 0) then
      close(iin)
      call gf_set_error(ierr,GF_ERR_FORMAT,'source file is empty: '//trim(filename))
      return
    endif
    if (len_trim(line) > 0) exit
  enddo

  close(iin)

  line = adjustl(line)
  if (line(1:5) == 'FORCE' .or. line(1:5) == 'force') then
    source_type = GF_SRC_FORCE
  else
    source_type = GF_SRC_CMT
  endif

  ierr = GF_OK

  end subroutine gf_detect_source_type

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_read_source(db,filename,src,ierr)

! reads either kind of source file, deciding which from its contents

  implicit none

  type(t_gfdb), intent(in) :: db
  character(len=*), intent(in) :: filename
  type(t_gf_source), intent(out) :: src
  integer, intent(out) :: ierr

  ! local parameters
  integer :: source_type

  call gf_detect_source_type(filename,source_type,ierr)
  if (ierr /= GF_OK) return

  if (source_type == GF_SRC_FORCE) then
    call gf_read_force_source(db,filename,src,ierr)
  else
    call gf_read_cmt_source(db,filename,src,ierr)
  endif

  end subroutine gf_read_source

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_force_direction(src,nu,fhat,ierr)

! the Cartesian unit direction of a force source
!
! The Cartesian solver normalises (E,N,Z_UP) (setup_sources_receivers.f90:
! 1254-1256) and contracts it with nu_source (compute_arrays_source.f90:
! 187-189), which is the identity with rows E, N, Z for a buried point
! (locate_point.f90, define_station_rotation_matrix): the force is
! (E,N,Z_UP)/norm in mesh (x,y,z).
!
! This routine keeps globe's form,
!
!     comp_x = N/norm, comp_y = E/norm, comp_z = Z_UP/norm
!     f = nu(1,:)*comp_x + nu(2,:)*comp_y + nu(3,:)*comp_z
!
! with gf_source_nu's rows N, E, Z (N -> y, E -> x, Z -> z), which gives
! the same vector.
!
! Note the normalisation: FORCESOLUTION gives a direction vector of arbitrary
! length and the magnitude lives entirely in factor_force_source, so the
! length of the given vector must not leak into the amplitude. The solver
! divides it out; so does this.
!
! `nu` rows are N, E, Z-up in mesh coordinates, as gf_source_nu builds
! them -- the ordering above pairs N with row 1 and E with row 2. Getting
! this pairing backwards swaps x and y, mirrors the source about the
! diagonal and is invisible until a forward comparison.

  use constants, only: NDIM,TINYVAL

  implicit none

  type(t_gf_source), intent(in) :: src
  double precision, dimension(NDIM,NDIM), intent(in) :: nu
  double precision, dimension(NDIM), intent(out) :: fhat
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: norm,comp_x,comp_y,comp_z
  integer :: i

  fhat(:) = 0.d0

  norm = sqrt(src%comp_dir_vect_source_E**2 &
            + src%comp_dir_vect_source_N**2 &
            + src%comp_dir_vect_source_Z_UP**2)

  ! get_force stops on this; reached only if a caller built a
  ! t_gf_source by hand, since the reader would have stopped first
  if (norm < TINYVAL) then
    call gf_set_error(ierr,GF_ERR_ARG, &
      'force source has a (almost) zero-length direction vector')
    return
  endif

  comp_x = src%comp_dir_vect_source_N / norm
  comp_y = src%comp_dir_vect_source_E / norm
  comp_z = src%comp_dir_vect_source_Z_UP / norm

  do i = 1,NDIM
    fhat(i) = nu(1,i)*comp_x + nu(2,i)*comp_y + nu(3,i)*comp_z
  enddo

  ierr = GF_OK

  end subroutine gf_force_direction

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_print_source(src,iunit)

! reports a source, in the 'key = value' layout gf_print_info uses

  implicit none

  type(t_gf_source), intent(in) :: src
  integer, intent(in) :: iunit

  write(iunit,'(a)')         'source'
  write(iunit,'(a,a)')       '  file                 = ',trim(src%filename)
  if (src%source_type == GF_SRC_FORCE) then
    write(iunit,'(a)')       '  type                 = FORCESOLUTION'
  else
    write(iunit,'(a)')       '  type                 = CMTSOLUTION'
  endif
  write(iunit,'(a,es22.14)') '  latorUTM             = ',src%latitude
  write(iunit,'(a,es22.14)') '  longorUTM            = ',src%longitude
  write(iunit,'(a,es22.14)') '  depth (km) or z (m)  = ',src%depth
  write(iunit,'(a,es22.14)') '  tshift_src           = ',src%tshift_src
  write(iunit,'(a,es22.14)') '  origin time shift    = ',src%min_tshift_src_original

  if (src%source_type == GF_SRC_FORCE) then
    write(iunit,'(a,i0)')      '  force_stf            = ',src%force_stf
    write(iunit,'(a,es22.14)') '  f0                   = ',src%hdur
    write(iunit,'(a,es22.14)') '  factor, N            = ',src%factor_force_source
    write(iunit,'(a,es22.14)') '  comp dir vect E      = ',src%comp_dir_vect_source_E
    write(iunit,'(a,es22.14)') '  comp dir vect N      = ',src%comp_dir_vect_source_N
    write(iunit,'(a,es22.14)') '  comp dir vect Z_UP   = ',src%comp_dir_vect_source_Z_UP
  else
    ! the raw triangle half duration; the /1.628 conversion to a Gaussian
    ! width is Stage 5's, so both are printed to keep them distinguishable
    write(iunit,'(a,es22.14)') '  hdur (triangle)      = ',src%hdur
    write(iunit,'(a,es22.14)') '  Mrr, N.m            = ',src%moment_tensor(1)
    write(iunit,'(a,es22.14)') '  Mtt, N.m            = ',src%moment_tensor(2)
    write(iunit,'(a,es22.14)') '  Mpp, N.m            = ',src%moment_tensor(3)
    write(iunit,'(a,es22.14)') '  Mrt, N.m            = ',src%moment_tensor(4)
    write(iunit,'(a,es22.14)') '  Mrp, N.m            = ',src%moment_tensor(5)
    write(iunit,'(a,es22.14)') '  Mtp, N.m            = ',src%moment_tensor(6)
  endif

  end subroutine gf_print_source

  end module gf_source
