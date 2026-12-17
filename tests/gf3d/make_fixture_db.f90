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
!---- make_fixture_db -- a synthetic Green function database, ~42 MB
!----
!---- Writes a database that gf_open accepts and that gf_locate_source and
!---- the extraction path can run against, so that the database-backed tests
!---- run on a bare checkout instead of needing a solver run. It is built into
!---- a temporary directory and removed again, never committed.
!---- tests/gf3d/gfdb_env.bash builds one whenever GF3D_TEST_GFDB is unset.
!----
!---- usage: make_fixture_db <directory> [option ...]
!----
!---- writes <directory>/GFDB/..., and beside it a CMTSOLUTION and a
!---- FORCESOLUTION at a position inside it, and reference.txt: where that
!---- position is, from the closed-form geometry below and not from the
!---- library. Options:
!----
!----   chunked   displacement chunked as the solver's writer chunks it
!----   bump      a surface that is not planar
!----   xy        SUPPRESS_UTM_PROJECTION: source files in mesh coordinates
!----   z         USE_SOURCES_RECEIVERS_Z: the third coordinate is z in m
!----   noflavor, globe, version, ngll, acoustic, noelevation
!----             a database gf_open must refuse; no displacement is written
!----
!---- The displacement datasets are contiguous unless `chunked` is given. With
!---- it they are chunked as the solver's writer chunks them,
!---- (1,3,NGLLX,NGLLY,NGLLZ,n) with no filter (green_function_io.F90),
!---- with n = NT_CHUNK = 7: NT_SUB = 256 is not a multiple of it, so the last
!---- chunk is partial, and it is shorter than any realistic GF_BUFFER_SIZE,
!---- so there are many. The contiguous default keeps the h5dread_f fallback
!---- of gf_h5_read_displ_chunks covered; the chunked variant, its raw route.
!----
!---- What this is NOT
!---- ----------------
!---- It is not an oracle. The displacement it writes is a smooth analytic
!---- function chosen to be finite, causal and reproducible, not a Green
!---- function; no test may assert a physical value against it. The solver's
!---- forward run remains the only oracle for anything physical
!---- (EXAMPLES/applications/green_function_database). What the fixture pins is
!---- everything structural: that gf_open reads the layout, that handles are
!---- independent, that the kd-tree is owned correctly, and that the error
!---- paths fire -- and the geometry, which is closed-form.
!----
!---- The elements
!---- ------------
!---- A 3 x 3 x 2 block of 2 km elements at UTM-sized coordinates, so that the
!---- float32 rounding of the stored coordinates (0.25 m in y) is exercised.
!---- One affine map covers the block: a tri-quadratic reproduces an affine
!---- map exactly, so the 27-anchor check sees that rounding and nothing else.
!---- The map is sheared, so that no entry of the Jacobian that matters is
!---- zero, but its columns stay vertical, as a mesh's do.
!----

  program make_fixture_db

  use hdf5

  implicit none

  ! the build's own values; a database whose ngll differs is refused by
  ! gf_validate, so there is nothing to choose here
  integer, parameter :: NG = 5
  integer, parameter :: NCOMP = 3

  ! nt_subsampled must be exactly nstep/subsample_step
  integer, parameter :: NSTEP = 2048
  integer, parameter :: SUBSAMPLE_STEP = 8
  integer, parameter :: NT_SUB = NSTEP / SUBSAMPLE_STEP

  ! the time length of a chunk in the `chunked` variant, see the header
  integer, parameter :: NT_CHUNK = 7

  double precision, parameter :: DT = 0.1d0
  double precision, parameter :: T0 = 3.0d0
  double precision, parameter :: SCALE_DISPL = 1.d0
  double precision, parameter :: FACTOR_FORCE = 1.d10
  double precision, parameter :: PI_ = 3.141592653589793d0

  ! the block: origin, element size and element counts. Three elements along
  ! y, because an element cache needs three to show its eviction order (with
  ! room for two, A B C A evicts A), and the tests find them by walking north.
  double precision, parameter :: ORIGIN(3) = (/ 4.0d5, 3.7d6, -4.0d3 /)
  double precision, parameter :: ELEM_SIZE = 2000.d0
  double precision, parameter :: HALF_WIDTH = 0.5d0*ELEM_SIZE
  integer, parameter :: NEX = 3, NEY = 3, NEZ = 2
  integer, parameter :: NELEM = NEX*NEY*NEZ
  integer, parameter :: NSTA = 2

  ! x = ORIGIN + AMAT u, u the position in the unsheared block, m
  double precision, parameter :: AMAT(3,3) = reshape( &
    (/ 1.d0, -0.08d0, 0.06d0,  0.12d0, 1.d0, -0.09d0,  0.d0, 0.d0, 1.d0 /), (/ 3,3 /))

  ! The source: geographic coordinates, and the UTM position PROJ gives for
  ! them (EPSG:4326 to EPSG:32611). In the upper layer, in the first of the
  ! three elements along y and more than 500 m from any face.
  integer, parameter :: UTM_ZONE = 11
  double precision, parameter :: SRC_LAT = 33.446251d0
  double precision, parameter :: SRC_LON = -118.044663d0
  double precision, parameter :: SRC_X = 402904.031298d0
  double precision, parameter :: SRC_Y = 3701248.043221d0
  double precision, parameter :: SRC_DEPTH_KM = 1.6d0

  character(len=8), parameter :: NET(NSTA) = (/ 'II      ', 'IU      ' /)
  character(len=8), parameter :: STA(NSTA) = (/ 'FIX1    ', 'FIX2    ' /)

  character(len=512) :: root,gfdb,edir,fname,variant
  character(len=16) :: hexcode
  double precision :: centroid(3),xyz(3,NG,NG,NG)
  real :: elev32(NG,NG,NG)
  real :: displ(NCOMP,NCOMP,NG,NG,NG,NT_SUB)
  real :: stf(NSTEP)
  integer :: ie,ix,iy,iz,i,j,k,is,ierr,iarg
  logical :: chunked,bump,suppress_utm,use_z
  logical :: no_flavor,globe,bad_version,bad_ngll,acoustic,no_elevation

  if (command_argument_count() < 1) call usage()
  call get_command_argument(1,root)

  chunked = .false. ; bump = .false. ; suppress_utm = .false. ; use_z = .false.
  no_flavor = .false. ; globe = .false. ; bad_version = .false.
  bad_ngll = .false. ; acoustic = .false. ; no_elevation = .false.
  do iarg = 2,command_argument_count()
    call get_command_argument(iarg,variant)
    select case (trim(variant))
    case ('chunked')     ; chunked = .true.
    case ('bump')        ; bump = .true.
    case ('xy')          ; suppress_utm = .true.
    case ('z')           ; use_z = .true.
    case ('noflavor')    ; no_flavor = .true.
    case ('globe')       ; globe = .true.
    case ('version')     ; bad_version = .true.
    case ('ngll')        ; bad_ngll = .true.
    case ('acoustic')    ; acoustic = .true.
    case ('noelevation') ; no_elevation = .true.
    case default         ; call usage()
    end select
  enddo

  gfdb = trim(root)//'/GFDB'

  call h5open_f(ierr)
  if (ierr /= 0) call die('could not initialise HDF5')

  call make_dir(trim(gfdb))
  call make_dir(trim(gfdb)//'/elements')
  call make_dir(trim(gfdb)//'/stations')

  !--- mesh_info.h5 -----------------------------------------------------

  call write_mesh_info(trim(gfdb)//'/mesh_info.h5')

  !--- the elements -----------------------------------------------------

  ! The codes are made up: the library only requires 16 uppercase hex
  ! digits, strictly ascending.
  ie = 0
  do iz = 1,NEZ
    do iy = 1,NEY
      do ix = 1,NEX
        ie = ie + 1
        write(hexcode,'(Z16.16)') 16*ie
        edir = trim(gfdb)//'/elements/'//hexcode
        call make_dir(trim(edir))

        call affine_element(ix,iy,iz,xyz,centroid)

        do k = 1,NG
          do j = 1,NG
            do i = 1,NG
              elev32(i,j,k) = 0.0
              if (.not. use_z) elev32(i,j,k) = real(surface(xyz(1,i,j,k),xyz(2,i,j,k)))
            enddo
          enddo
        enddo

        call write_coordinates(trim(edir)//'/coordinates.h5',real(xyz),elev32,centroid,hexcode)

        if (no_flavor .or. globe .or. bad_version .or. bad_ngll .or. acoustic .or. no_elevation) cycle

        do is = 1,NSTA
          call fill_displacement(xyz,centroid,is,element_scale(ie),displ)
          fname = trim(edir)//'/'//trim(NET(is))//'.'//trim(STA(is))//'.h5'
          call write_element_station(trim(fname),displ)
        enddo
      enddo
    enddo
  enddo

  !--- the stations -----------------------------------------------------

  do is = 1,NSTA
    call fill_stf(stf)
    fname = trim(gfdb)//'/stations/'//trim(NET(is))//'.'//trim(STA(is))//'.h5'
    call write_station(trim(fname),is,stf)
  enddo

  call h5close_f(ierr)

  !--- a source in it, and where that is --------------------------------

  call write_sources()

  write(*,'(a,a)') 'fixture database written to ',trim(gfdb)
  write(*,'(a,i0,a,i0,a,i0,a)') '  ',NELEM,' elements, ',NSTA,' stations, ',NT_SUB,' samples'

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine die(msg)

  implicit none
  character(len=*), intent(in) :: msg

  write(*,'(a)') 'make_fixture_db: '//msg
  stop 1

  end subroutine die

!
!-------------------------------------------------------------------------------------------------
!

  subroutine make_dir(path)

! mkdir -p. execute_command_line rather than a C shim: this is a test
! generator, it runs once, and the shim would be one more thing to build.

  implicit none
  character(len=*), intent(in) :: path

  integer :: stat

  call execute_command_line('mkdir -p '''//path//'''',exitstat=stat)
  if (stat /= 0) call die('could not create '//path)

  end subroutine make_dir

!
!-------------------------------------------------------------------------------------------------
!

  subroutine usage()

  implicit none

  write(*,'(a)') 'usage: make_fixture_db <directory> [chunked] [bump] [xy] [z]'
  write(*,'(a)') '                       [noflavor | globe | version | ngll | acoustic | noelevation]'
  stop 1

  end subroutine usage

!
!-------------------------------------------------------------------------------------------------
!

  double precision function surface(x,y)

! the elevation of the free surface at (x,y), m

  implicit none
  double precision, intent(in) :: x,y

  surface = 300.d0 + 0.05d0*(x - ORIGIN(1)) + 0.02d0*(y - ORIGIN(2))
  if (bump) surface = surface + 100.d0*sin(PI_*(x - ORIGIN(1))/(dble(NEX)*ELEM_SIZE))

  end function surface

!
!-------------------------------------------------------------------------------------------------
!

  subroutine affine_element(ix,iy,iz,xyz_out,centroid)

! the GLL points and the centre of element (ix,iy,iz) of the block

  implicit none
  integer, intent(in) :: ix,iy,iz
  double precision, dimension(3,NG,NG,NG), intent(out) :: xyz_out
  double precision, dimension(3), intent(out) :: centroid

  double precision, dimension(NG) :: xi
  double precision, dimension(3) :: uc
  integer :: i,j,k

  call gll_points(xi)

  uc(:) = (/ dble(ix)-0.5d0, dble(iy)-0.5d0, dble(iz)-0.5d0 /)*ELEM_SIZE
  centroid(:) = ORIGIN(:) + matmul(AMAT,uc)

  do k = 1,NG
    do j = 1,NG
      do i = 1,NG
        xyz_out(:,i,j,k) = ORIGIN(:) + matmul(AMAT,uc(:) + HALF_WIDTH*(/ xi(i),xi(j),xi(k) /))
      enddo
    enddo
  enddo

  end subroutine affine_element

!
!-------------------------------------------------------------------------------------------------
!

  subroutine write_sources()

! CMTSOLUTION, FORCESOLUTION and reference.txt beside the database
!
! The reference is the inverse of the affine map above, so it shares nothing
! with the library. The six moment-tensor components and the three force
! components are all different, so that a swapped slot changes the traces.

  implicit none

  double precision, dimension(3) :: c,x,u,d
  integer, parameter :: IOUT_ = 41
  integer, dimension(3) :: icell

  c(:) = (/ SRC_LAT, SRC_LON, SRC_DEPTH_KM /)
  if (suppress_utm) c(1:2) = (/ SRC_Y, SRC_X /)

  x(:) = (/ SRC_X, SRC_Y, surface(SRC_X,SRC_Y) - 1000.d0*SRC_DEPTH_KM /)
  if (use_z) c(3) = x(3)

  ! forward substitution: AMAT is lower block triangular, x and y first
  d(:) = x(:) - ORIGIN(:)
  u(1) = (d(1)*AMAT(2,2) - d(2)*AMAT(1,2)) / (AMAT(1,1)*AMAT(2,2) - AMAT(1,2)*AMAT(2,1))
  u(2) = (d(2) - AMAT(2,1)*u(1)) / AMAT(2,2)
  u(3) = (d(3) - AMAT(3,1)*u(1) - AMAT(3,2)*u(2)) / AMAT(3,3)
  icell(:) = int(u(:)/ELEM_SIZE)

  open(unit=IOUT_,file=trim(root)//'/reference.txt',status='replace',action='write')
  write(IOUT_,'(a)') '# the source''s position from the closed-form geometry (make_fixture_db.f90)'
  write(IOUT_,'(a,f20.8)') 'x ',x(1)
  write(IOUT_,'(a,f20.8)') 'y ',x(2)
  write(IOUT_,'(a,f20.8)') 'z ',x(3)
  write(IOUT_,'(a,f20.12)') 'xi ',2.d0*(u(1)/ELEM_SIZE - dble(icell(1))) - 1.d0
  write(IOUT_,'(a,f20.12)') 'eta ',2.d0*(u(2)/ELEM_SIZE - dble(icell(2))) - 1.d0
  write(IOUT_,'(a,f20.12)') 'gamma ',2.d0*(u(3)/ELEM_SIZE - dble(icell(3))) - 1.d0
  if (.not. use_z .and. .not. bump) then
    write(IOUT_,'(a)') 'slope_x 0.05'
    write(IOUT_,'(a)') 'slope_y 0.02'
  endif
  close(IOUT_)

  open(unit=IOUT_,file=trim(root)//'/CMTSOLUTION',status='replace',action='write')
  write(IOUT_,'(a)') 'PDE  1999 01 01 00 00 00.00  33.4463 -118.0447 1.6 4.6 4.6 GF3D_FIXTURE'
  write(IOUT_,'(a)') 'event name:       gf3d_fixture'
  write(IOUT_,'(a)') 'time shift:       1.5000'
  write(IOUT_,'(a)') 'half duration:    5.0'
  write(IOUT_,'(a,f18.8)') 'latorUTM:       ',c(1)
  write(IOUT_,'(a,f18.8)') 'longorUTM:      ',c(2)
  write(IOUT_,'(a,f18.8)') 'depth:          ',c(3)
  write(IOUT_,'(a)') 'Mrr:       6.200000e+22'
  write(IOUT_,'(a)') 'Mtt:      -4.900000e+22'
  write(IOUT_,'(a)') 'Mpp:      -2.300000e+22'
  write(IOUT_,'(a)') 'Mrt:       3.700000e+22'
  write(IOUT_,'(a)') 'Mrp:      -8.100000e+22'
  write(IOUT_,'(a)') 'Mtp:       1.700000e+22'
  close(IOUT_)

  open(unit=IOUT_,file=trim(root)//'/FORCESOLUTION',status='replace',action='write')
  write(IOUT_,'(a)') 'FORCE  001'
  write(IOUT_,'(a)') 'time shift:     0.0000'
  write(IOUT_,'(a)') 'hdurorf0:       5.0'
  write(IOUT_,'(a,f18.8)') 'latorUTM:       ',c(1)
  write(IOUT_,'(a,f18.8)') 'longorUTM:      ',c(2)
  write(IOUT_,'(a,f18.8)') 'depth:          ',c(3)
  write(IOUT_,'(a)') 'source time function:            0'
  write(IOUT_,'(a)') 'factor force source:             1.d10'
  write(IOUT_,'(a)') 'component dir vect source E:     0.6d0'
  write(IOUT_,'(a)') 'component dir vect source N:     -0.4d0'
  write(IOUT_,'(a)') 'component dir vect source Z_UP:  0.9d0'
  close(IOUT_)

  end subroutine write_sources

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gll_points(xi)

! the 5-point Gauss-Lobatto-Legendre abscissae on [-1,1]
!
! Written out rather than obtained from zwgljd: the anchors only have to be
! consistent with the stored coordinates, and an affine map is reproduced
! exactly at any node placement, so this file need not link the solver's GLL
! machinery to be correct.

  implicit none
  double precision, dimension(NG), intent(out) :: xi

  xi(1) = -1.d0
  xi(2) = -sqrt(3.d0/7.d0)
  xi(3) = 0.d0
  xi(4) = sqrt(3.d0/7.d0)
  xi(5) = 1.d0

  end subroutine gll_points

!
!-------------------------------------------------------------------------------------------------
!

  subroutine fill_displacement(xyz_in,centroid,ista,scale,d)

! a smooth, finite, causal analytic field -- not a Green function
!
! Indices are the reader's: d(force component, displacement component, i,j,k,
! time), see gf_element_io.F90's header.
!
! Causal on purpose. gf_seismograms warns when a trace is not silent before
! the reciprocal source switches on, because the conversion zero-extends
! there and would be in error -- a real Green function has nothing before the
! first arrival. A field that is non-zero at t = 0 makes every extraction
! from this fixture print that warning, which would read as a defect in the
! library rather than a property of the fixture. So the field is exactly zero
! until T_ONSET and leaves it with a C2 ramp.

  implicit none
  double precision, dimension(3,NG,NG,NG), intent(in) :: xyz_in
  double precision, dimension(3), intent(in) :: centroid
  integer, intent(in) :: ista
  double precision, intent(in) :: scale
  real, dimension(NCOMP,NCOMP,NG,NG,NG,NT_SUB), intent(out) :: d

  ! a fifth of the record, comfortably past the kernel half-length
  double precision, parameter :: T_ONSET = 0.2d0*dble(NSTEP)*DT

  ! Chosen so the *extracted seismogram* lands around 1e-6 m, a range in
  ! which neither the stored float32 values nor the written ones come near
  ! the subnormal floor. The number is meaningless as a displacement.
  double precision, parameter :: AMPLITUDE = 1.d-13

  integer :: i,j,k,a,b,it
  double precision :: t,s,env,tau

  do it = 1,NT_SUB
    t = dble(it-1)*DT*dble(SUBSAMPLE_STEP)

    if (t <= T_ONSET) then
      env = 0.d0
    else
      tau = t - T_ONSET
      ! tau**3 makes value, slope and curvature vanish at the onset, so the
      ! trace is smooth where it starts rather than stepping
      env = tau**3 * exp(-0.05d0*tau) * sin(0.35d0*tau + 0.4d0*dble(ista))
    endif

    do k = 1,NG
      do j = 1,NG
        do i = 1,NG
          s = shape_factor(xyz_in(:,i,j,k),centroid)
          do b = 1,NCOMP
            do a = 1,NCOMP
              d(a,b,i,j,k,it) = real(AMPLITUDE*scale*env*(1.d0 + 0.1d0*dble(a) + 0.03d0*dble(b))*s)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo

  end subroutine fill_displacement

!
!-------------------------------------------------------------------------------------------------
!

  double precision function element_scale(ie)

! the amplitude of element ie's field, relative to element 1's
!
! Without it every element would store the same numbers: the field depends
! only on the position relative to the element's own centroid, and every
! element is the same affine box. A test that a cache handed back the right
! element's block would then pass for the wrong one too. Exactly 1 for
! element 1, so that the source element's stored bytes, and every test that
! extracts from it, are what they were.

  implicit none
  integer, intent(in) :: ie

  element_scale = 1.d0 + 0.5d0*dble(ie-1)

  end function element_scale

!
!-------------------------------------------------------------------------------------------------
!

  double precision function shape_factor(x,centroid)

! how the field varies across the element, in element-local coordinates
!
! A *quartic*, and that is the point. test_gf_partials_db checks that a
! central difference of the seismogram against position converges at second
! order, by taking the ratio of the errors at its two largest steps and
! requiring it in [3,5]. The truncation error of a central difference is
! (h^2/6) g''', and g is the strain, one derivative of this field: with a
! cubic here g is quadratic, g''' is zero, the finite difference sees only
! round-off, and there is nothing to measure. Quartic, the relative
! truncation error at the test's largest step (about 0.04 of the half-width
! u is scaled by) is near 1e-3, and it falls by four for each halving.
!
! Degree 4 in each variable is what the GLL basis holds, so what is stored
! at the nodes is reproduced exactly between them: the interpolant the
! library differentiates is this polynomial and not an approximation of it.

  implicit none
  double precision, dimension(3), intent(in) :: x,centroid

  double precision :: u1,u2,u3

  u1 = (x(1) - centroid(1))/HALF_WIDTH
  u2 = (x(2) - centroid(2))/HALF_WIDTH
  u3 = (x(3) - centroid(3))/HALF_WIDTH

  shape_factor = 1.d0 &
               + 0.60d0*u1 + 0.50d0*u1*u1 + 0.40d0*u1*u1*u1 &
               + 0.25d0*u2 + 0.22d0*u2*u2 + 0.30d0*u2*u2*u2 &
               + 0.05d0*u3 + 0.35d0*u3*u3 + 1.20d0*u3*u3*u3 &
               + 0.20d0*u1*u2 - 0.15d0*u2*u3 &
               + 0.35d0*u1**4 + 0.28d0*u2**4 + 0.60d0*u3**4

  end function shape_factor

!
!-------------------------------------------------------------------------------------------------
!

  subroutine fill_stf(s)

! the reciprocal run's source time function, on the *unsubsampled* axis:
! gf_read_stations requires exactly nstep samples

  implicit none
  real, dimension(NSTEP), intent(out) :: s

  integer :: it
  double precision :: t,hd,arg

  hd = 4.d0*DT
  do it = 1,NSTEP
    t = dble(it-1)*DT - T0
    ! cap the exponent so glibc's aarch64 vector exp never gets the underflow-range inputs
    ! that trip its special_case handler (SIGFPE under -ffpe-trap);
    ! the capped value rounds to 0 in real anyway
    arg = (t/hd)**2
    if (arg > 676.d0) arg = 676.d0
    s(it) = real(exp(-arg))
  enddo

  end subroutine fill_stf

!
!-------------------------------------------------------------------------------------------------
!

  subroutine write_mesh_info(path)

! the root attributes gf_read_mesh_info reads
!
! Table 5.1 of the format: attributes only, no datasets. The options that
! gf_open must refuse are written here, except the two of coordinates.h5.

  implicit none
  character(len=*), intent(in) :: path

  integer(kind=HID_T) :: fid
  integer :: ier

  call h5fcreate_f(path,H5F_ACC_TRUNC_F,fid,ier)
  if (ier /= 0) call die('could not create '//path)

  if (globe) then
    call put_attr_s(fid,'flavor','globe')
  else if (.not. no_flavor) then
    call put_attr_s(fid,'flavor','cartesian')
  endif
  call put_attr_i(fid,'format_version',merge(2,1,bad_version))

  call put_attr_d(fid,'dt',DT)
  call put_attr_d(fid,'t0',T0)
  call put_attr_i(fid,'nstep',NSTEP)
  call put_attr_i(fid,'nt_subsampled',NT_SUB)
  call put_attr_i(fid,'subsample_step',SUBSAMPLE_STEP)
  call put_attr_i(fid,'buffer_size',1)
  call put_attr_i(fid,'neighbor_shells',0)
  call put_attr_i(fid,'ngllx',merge(NG+2,NG,bad_ngll))
  call put_attr_i(fid,'ngnod',8)
  call put_attr_d(fid,'scale_displ',SCALE_DISPL)
  call put_attr_d(fid,'gf_min_period',2.d0)
  call put_attr_i(fid,'attenuation',0)
  call put_attr_i(fid,'anisotropy',0)
  call put_attr_i(fid,'utm_projection_zone',UTM_ZONE)
  call put_attr_i(fid,'suppress_utm_projection',merge(1,0,suppress_utm))
  call put_attr_i(fid,'use_sources_receivers_z',merge(1,0,use_z))

  ! of the whole mesh, which is larger than what is stored
  call put_attr_d6(fid,'bbox',(/ ORIGIN(1)-2.d4, ORIGIN(1)+4.d4, ORIGIN(2)-2.d4, ORIGIN(2)+4.d4, &
                                 -3.d4, 1.d3 /))

  call h5fclose_f(fid,ier)

  end subroutine write_mesh_info

!
!-------------------------------------------------------------------------------------------------
!

  subroutine write_coordinates(path,xyz32_in,elev32_in,centroid,hexcode_in)

  implicit none
  character(len=*), intent(in) :: path
  real, dimension(3,NG,NG,NG), intent(in) :: xyz32_in
  real, dimension(NG,NG,NG), intent(in) :: elev32_in
  double precision, dimension(3), intent(in) :: centroid
  character(len=16), intent(in) :: hexcode_in

  integer(kind=HID_T) :: fid,sid,did
  integer(kind=HSIZE_T) :: dims(4)
  integer :: ier

  call h5fcreate_f(path,H5F_ACC_TRUNC_F,fid,ier)
  if (ier /= 0) call die('could not create '//path)

  dims = (/ 3_HSIZE_T, int(NG,HSIZE_T), int(NG,HSIZE_T), int(NG,HSIZE_T) /)
  call h5screate_simple_f(4,dims,sid,ier)
  call h5dcreate_f(fid,'xyz',H5T_NATIVE_REAL,sid,did,ier)
  call h5dwrite_f(did,H5T_NATIVE_REAL,xyz32_in,dims,ier)
  call h5dclose_f(did,ier)
  call h5sclose_f(sid,ier)

  if (.not. no_elevation) then
    call h5screate_simple_f(3,dims(2:4),sid,ier)
    call h5dcreate_f(fid,'elevation',H5T_NATIVE_REAL,sid,did,ier)
    call h5dwrite_f(did,H5T_NATIVE_REAL,elev32_in,dims(2:4),ier)
    call h5dclose_f(did,ier)
    call h5sclose_f(sid,ier)
  endif
  if (acoustic) then
    call put_attr_s(fid,'medium','acoustic')
  else
    call put_attr_s(fid,'medium','elastic')
  endif
  call put_attr_s(fid,'morton_hex',hexcode_in)

  ! read by the directory-scan index route (gf_scan_element_dirs)
  call put_attr_d(fid,'cx',centroid(1))
  call put_attr_d(fid,'cy',centroid(2))
  call put_attr_d(fid,'cz',centroid(3))

  call h5fclose_f(fid,ier)

  end subroutine write_coordinates

!
!-------------------------------------------------------------------------------------------------
!

  subroutine write_element_station(path,d)

  implicit none
  character(len=*), intent(in) :: path
  real, dimension(NCOMP,NCOMP,NG,NG,NG,NT_SUB), intent(in) :: d

  integer(kind=HID_T) :: fid,sid,did,pid
  integer(kind=HSIZE_T) :: dims(6),cdims(6)
  integer :: ier

  call h5fcreate_f(path,H5F_ACC_TRUNC_F,fid,ier)
  if (ier /= 0) call die('could not create '//path)

  dims = (/ int(NCOMP,HSIZE_T), int(NCOMP,HSIZE_T), int(NG,HSIZE_T), &
            int(NG,HSIZE_T), int(NG,HSIZE_T), int(NT_SUB,HSIZE_T) /)
  call h5screate_simple_f(6,dims,sid,ier)
  if (chunked) then
    cdims = (/ 1_HSIZE_T, int(NCOMP,HSIZE_T), int(NG,HSIZE_T), &
               int(NG,HSIZE_T), int(NG,HSIZE_T), int(NT_CHUNK,HSIZE_T) /)
    call h5pcreate_f(H5P_DATASET_CREATE_F,pid,ier)
    call h5pset_chunk_f(pid,6,cdims,ier)
    if (ier /= 0) call die('could not set the chunking of '//path)
    call h5dcreate_f(fid,'displacement',H5T_NATIVE_REAL,sid,did,ier,dcpl_id=pid)
    call h5pclose_f(pid,ier)
  else
    call h5dcreate_f(fid,'displacement',H5T_NATIVE_REAL,sid,did,ier)
  endif
  call h5dwrite_f(did,H5T_NATIVE_REAL,d,dims,ier)
  call h5dclose_f(did,ier)
  call h5sclose_f(sid,ier)

  ! the only completion flag gf_check_completion inspects
  call put_attr_i(fid,'computed_ALL',1)

  call h5fclose_f(fid,ier)

  end subroutine write_element_station

!
!-------------------------------------------------------------------------------------------------
!

  subroutine write_station(path,ista,s)

  implicit none
  character(len=*), intent(in) :: path
  integer, intent(in) :: ista
  real, dimension(NSTEP), intent(in) :: s

  integer(kind=HID_T) :: fid,sid,did
  integer(kind=HSIZE_T) :: dims(1)
  integer :: ier

  call h5fcreate_f(path,H5F_ACC_TRUNC_F,fid,ier)
  if (ier /= 0) call die('could not create '//path)

  ! all of these are required by gf_read_stations
  call put_attr_d(fid,'latitude',33.3d0 + 0.1d0*dble(ista))
  call put_attr_d(fid,'longitude',-118.3d0 + 0.1d0*dble(ista))
  call put_attr_d(fid,'depth',0.d0)
  call put_attr_d(fid,'x',ORIGIN(1) - 1.d4*dble(ista))
  call put_attr_d(fid,'y',ORIGIN(2) - 5.d3*dble(ista))
  call put_attr_d(fid,'z',3.d2)
  call put_attr_d(fid,'hdur',4.d0*DT)
  call put_attr_d(fid,'f_cutoff',0.d0)
  call put_attr_d(fid,'factor_force_source',FACTOR_FORCE)
  call put_attr_d(fid,'time_shift',0.d0)

  ! nstep samples, not nt_subsampled: gf_read_stations checks this
  dims = (/ int(NSTEP,HSIZE_T) /)
  call h5screate_simple_f(1,dims,sid,ier)
  call h5dcreate_f(fid,'stf',H5T_NATIVE_REAL,sid,did,ier)
  call h5dwrite_f(did,H5T_NATIVE_REAL,s,dims,ier)
  call h5dclose_f(did,ier)
  call h5sclose_f(sid,ier)

  call h5fclose_f(fid,ier)

  end subroutine write_station

!
!-------------------------------------------------------------------------------------------------
!

  subroutine put_attr_d6(loc,name,val)

  implicit none
  integer(kind=HID_T), intent(in) :: loc
  character(len=*), intent(in) :: name
  double precision, dimension(6), intent(in) :: val

  integer(kind=HID_T) :: sid,aid
  integer(kind=HSIZE_T) :: dims(1)
  integer :: ier

  dims(1) = 6
  call h5screate_simple_f(1,dims,sid,ier)
  call h5acreate_f(loc,name,H5T_NATIVE_DOUBLE,sid,aid,ier)
  call h5awrite_f(aid,H5T_NATIVE_DOUBLE,val,dims,ier)
  call h5aclose_f(aid,ier)
  call h5sclose_f(sid,ier)

  end subroutine put_attr_d6

!
!-------------------------------------------------------------------------------------------------
!

  subroutine put_attr_s(loc,name,val)

! a fixed-length string, as the solver's writer stores one

  implicit none
  integer(kind=HID_T), intent(in) :: loc
  character(len=*), intent(in) :: name,val

  integer(kind=HID_T) :: sid,aid,tid
  integer(kind=HSIZE_T) :: dims(1)
  integer :: ier

  dims(1) = 1
  call h5tcopy_f(H5T_FORTRAN_S1,tid,ier)
  call h5tset_size_f(tid,int(len(val),SIZE_T),ier)
  call h5screate_f(H5S_SCALAR_F,sid,ier)
  call h5acreate_f(loc,name,tid,sid,aid,ier)
  call h5awrite_f(aid,tid,val,dims,ier)
  call h5aclose_f(aid,ier)
  call h5sclose_f(sid,ier)
  call h5tclose_f(tid,ier)

  end subroutine put_attr_s

!
!-------------------------------------------------------------------------------------------------
!

  subroutine put_attr_d(loc,name,val)

! a scalar written as a 1-element array, which is the shape the writer uses
! and therefore the shape the reader expects

  implicit none
  integer(kind=HID_T), intent(in) :: loc
  character(len=*), intent(in) :: name
  double precision, intent(in) :: val

  integer(kind=HID_T) :: sid,aid
  integer(kind=HSIZE_T) :: dims(1)
  double precision :: buf(1)
  integer :: ier

  dims = (/ 1_HSIZE_T /)
  buf(1) = val
  call h5screate_simple_f(1,dims,sid,ier)
  call h5acreate_f(loc,name,H5T_NATIVE_DOUBLE,sid,aid,ier)
  call h5awrite_f(aid,H5T_NATIVE_DOUBLE,buf,dims,ier)
  call h5aclose_f(aid,ier)
  call h5sclose_f(sid,ier)

  end subroutine put_attr_d

!
!-------------------------------------------------------------------------------------------------
!

  subroutine put_attr_i(loc,name,val)

  implicit none
  integer(kind=HID_T), intent(in) :: loc
  character(len=*), intent(in) :: name
  integer, intent(in) :: val

  integer(kind=HID_T) :: sid,aid
  integer(kind=HSIZE_T) :: dims(1)
  integer :: buf(1)
  integer :: ier

  dims = (/ 1_HSIZE_T /)
  buf(1) = val
  call h5screate_simple_f(1,dims,sid,ier)
  call h5acreate_f(loc,name,H5T_NATIVE_INTEGER,sid,aid,ier)
  call h5awrite_f(aid,H5T_NATIVE_INTEGER,buf,dims,ier)
  call h5aclose_f(aid,ier)
  call h5sclose_f(sid,ier)

  end subroutine put_attr_i

  end program make_fixture_db
