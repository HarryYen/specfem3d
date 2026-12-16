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
!---- test_gf_locate -- from the three numbers of a source file to a position
!---- in an element
!----
!---- The reference file holds where the source is, from outside the library:
!---- the fixture's closed-form geometry with the UTM position PROJ gives
!---- (make_fixture_db.f90). Keys: x, y, z (m), xi, eta, gamma, and for a
!---- planar surface its slopes slope_x, slope_y. Without one those
!---- comparisons are reported as not made and everything else still runs.
!----
!---- usage:
!----   test_gf_locate <GFDB> <latorUTM> <longorUTM> <depth_km | z_m> [<reference>]
!----

  program test_gf_locate

  use gf_par, only: t_gfdb,t_gf_location,gf_errmsg,gf_error_string, &
                    GF_OK,GF_ERR_ARG,GF_ERR_NO_ELEMENT,GF_XI_TOL,GF_ANCHOR_TOL
  use gf_database, only: gf_open,gf_close
  use gf_locate, only: gf_locate_source,gf_locate_release,gf_locate_tree_owner,gf_check_anchors

  use gf_manufactured, only: gf_report,gf_report_true,gf_quiet_nan

  use constants, only: MAX_STRING_LEN,NDIM

  implicit none

  ! UTM: the solver's series against PROJ's, and a latitude written to 1e-6
  ! degrees; far below the 0.25 m of a float32 northing either way
  double precision, parameter :: TOL_POSITION = 1.d-2
  ! z = elevation - depth, the elevation interpolated from float32 values
  double precision, parameter :: TOL_DEPTH = 1.d-3
  ! the interpolation error of a surface that is not planar, over 2 km
  double precision, parameter :: TOL_DEPTH_BUMP = 5.d-2
  ! the float32 rounding of y, 0.25 m, over the 1 km half width of an element
  double precision, parameter :: TOL_LOCAL_COORD = 3.d-4
  double precision, parameter :: TOL_SLOPE = 1.d-5

  ! |mapped - target| after the Newton iteration, in m: a double precision
  ! northing resolves 5e-10 m
  double precision, parameter :: TOL_CLOSURE_M = 1.d-6

  ! what the depth -> z iteration may need
  integer, parameter :: NITER_MAX = 4

  ! local parameters
  character(len=MAX_STRING_LEN) :: dbpath,reffile
  type(t_gfdb) :: db,db2
  type(t_gf_location) :: loc,loc2,loc_again
  integer :: nfail,ierr,nargs,i,j
  double precision :: lat,lon,depth_km
  double precision, dimension(NDIM) :: xyz_ref,slope_ref
  double precision :: far1,tol_z
  double precision :: err,worst,dot
  integer :: owner_first,owner_second
  logical :: have_reference,have_slope,found
  double precision, dimension(NDIM) :: xi_ref

  nfail = 0

  nargs = command_argument_count()
  if (nargs < 4) then
    write(*,'(a)') 'usage: test_gf_locate <GFDB> <latorUTM> <longorUTM> <depth> [<reference>]'
    stop 1
  endif

  call get_command_argument(1,dbpath)
  call read_double_arg(2,lat)
  call read_double_arg(3,lon)
  call read_double_arg(4,depth_km)

  have_reference = .false.
  have_slope = .false.
  xyz_ref(:) = 0.d0
  xi_ref(:) = 0.d0
  slope_ref(:) = 0.d0
  if (nargs >= 5) then
    call get_command_argument(5,reffile)
    call read_reference('x',xyz_ref(1),have_reference)
    call read_reference('y',xyz_ref(2),found) ; have_reference = have_reference .and. found
    call read_reference('z',xyz_ref(3),found) ; have_reference = have_reference .and. found
    call read_reference('xi',xi_ref(1),found) ; have_reference = have_reference .and. found
    call read_reference('eta',xi_ref(2),found) ; have_reference = have_reference .and. found
    call read_reference('gamma',xi_ref(3),found) ; have_reference = have_reference .and. found
    if (.not. have_reference) then
      write(*,'(a)') 'incomplete reference file: '//trim(reffile)
      stop 1
    endif
    call read_reference('slope_x',slope_ref(1),have_slope)
    call read_reference('slope_y',slope_ref(2),found) ; have_slope = have_slope .and. found
  endif

  write(*,'(a)') ''
  write(*,'(a)') 'test_gf_locate'
  write(*,'(a)') ''
  write(*,'(a,a)')       '  database   = ',trim(dbpath)
  write(*,'(a,3es22.14)') '  request    = ',lat,lon,depth_km
  if (have_reference) then
    write(*,'(a,3es22.14)') '  reference  = ',xyz_ref(1),xyz_ref(2),xyz_ref(3)
  else
    write(*,'(a)')          '  reference  = (none supplied; position not compared)'
  endif
  write(*,'(a)') ''

  call gf_open(dbpath,db,ierr,check_completion = .false.)
  if (ierr /= GF_OK) then
    write(*,'(a)') '  could not open the database'
    write(*,'(a)') '  '//trim(gf_error_string(ierr))//': '//trim(gf_errmsg)
    stop 1
  endif
  write(*,'(a,l1,a,l1)') '  SUPPRESS_UTM_PROJECTION = ',db%suppress_utm, &
                         ', USE_SOURCES_RECEIVERS_Z = ',db%use_z

  !--------------------------------------------------------------------
  ! 1. the locate itself
  !--------------------------------------------------------------------

  call gf_locate_source(db,lat,lon,depth_km,loc,ierr)
  call gf_report_true('locate succeeded                  ',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) then
    write(*,'(a)') '  '//trim(gf_error_string(ierr))//': '//trim(gf_errmsg)
    call gf_locate_release()
    call gf_close(db)
    stop 1
  endif

  write(*,'(a,a,a,i0,a,i0,a)') '  element    = ',loc%morton_hex,'  (',loc%ielem,' of ',db%nelem,')'
  write(*,'(a,3es22.14)')      '  xi,eta,gam = ',loc%xi,loc%eta,loc%gamma
  write(*,'(a,3es22.14)')      '  x,y,z      = ',loc%xyz(1),loc%xyz(2),loc%xyz(3)
  write(*,'(a)') ''

  call gf_report_true('element index is in range         ', &
                      loc%ielem >= 1 .and. loc%ielem <= db%nelem,nfail)
  call gf_report_true('morton_hex is set                 ',len_trim(loc%morton_hex) > 0,nfail)

  !--------------------------------------------------------------------
  ! 2. physical position, against the reference
  !
  ! Both the target -- projection and depth -> z -- and the mapped point,
  ! which comes out of the element map at the located xi/eta/gamma. They
  ! test different things: the first the conventions, the second that the
  ! Newton iteration actually converged onto it.
  !--------------------------------------------------------------------

  if (have_reference) then
    call gf_report('x, y of the target vs reference, m',max(abs(loc%xyz_target(1) - xyz_ref(1)), &
                   abs(loc%xyz_target(2) - xyz_ref(2))),TOL_POSITION,nfail)
    tol_z = TOL_DEPTH
    if (.not. db%use_z .and. .not. have_slope) tol_z = TOL_DEPTH_BUMP
    call gf_report('z of the target vs reference, m   ',abs(loc%xyz_target(3) - xyz_ref(3)),tol_z,nfail)

    worst = 0.d0
    do i = 1,NDIM
      worst = max(worst,abs(loc%xyz(i) - xyz_ref(i)))
    enddo
    call gf_report('mapped position vs reference, m   ',worst,max(TOL_POSITION,tol_z),nfail)

    worst = max(abs(loc%xi - xi_ref(1)),abs(loc%eta - xi_ref(2)),abs(loc%gamma - xi_ref(3)))
    call gf_report('xi,eta,gamma vs reference         ',worst,TOL_LOCAL_COORD,nfail)
  else
    write(*,'(a)') '     no reference for this database: the position is not compared'
  endif

  call gf_report('Newton closure |mapped-target|, m ',loc%distance_m,TOL_CLOSURE_M,nfail)

  ! the depth -> z iteration
  if (db%use_z) then
    call gf_report_true('z is the source file''s own        ',loc%xyz_target(3) == depth_km,nfail)
    call gf_report_true('no iteration, no elevation, slope ', &
                        loc%niter_depth == 0 .and. loc%elevation == 0.d0 .and. all(loc%grad_h == 0.d0),nfail)
  else
    write(*,'(a,i0)') '     depth iterations = ',loc%niter_depth
    call gf_report_true('the iteration ran, and converged  ', &
                        loc%niter_depth >= 1 .and. loc%niter_depth <= NITER_MAX,nfail)
    call gf_report('z == elevation - depth, m         ', &
                   abs(loc%xyz_target(3) - (loc%elevation - 1000.d0*depth_km)),TOL_DEPTH,nfail)
    if (have_slope) call gf_report('surface slope vs reference        ', &
                   max(abs(loc%grad_h(1)-slope_ref(1)),abs(loc%grad_h(2)-slope_ref(2))),TOL_SLOPE,nfail)
  endif

  !--------------------------------------------------------------------
  ! 3. containment and geometry
  !--------------------------------------------------------------------

  call gf_report_true('containment rule satisfied        ', &
                      max(abs(loc%xi),abs(loc%eta),abs(loc%gamma)) <= GF_XI_TOL,nfail)

  call gf_report('accepted element anchor residual,m',loc%anchor_err,GF_ANCHOR_TOL*db%length_scale,nfail)

  ! The locate checks the anchors on the coordinates it already read rather
  ! than reading them again. Same routine, same doubles, so bitwise: this is
  ! what says the check ran on the accepted element and not on another
  ! candidate the loop had in hand.
  call gf_check_anchors(db,loc%ielem,err,ierr)
  call gf_report_true('anchor check read afresh completed',ierr == GF_OK,nfail)
  call gf_report_true('locate anchor residual == re-read ',loc%anchor_err == err,nfail)
  if (loc%anchor_err /= err) then
    write(*,'(a,2es24.16)') '     mismatch: anchor_err, re-read = ',loc%anchor_err,err
  endif

  call gf_report_true('jacobian is positive              ',loc%jacobian > 0.d0,nfail)

  !--------------------------------------------------------------------
  ! 4. nu is a rotation
  !
  ! The rows are North, East and vertical in mesh directions, so nu nu^T
  ! must be the identity. A sign or ordering slip in gf_source_nu shows up
  ! here rather than as a mirrored seismogram component later.
  !--------------------------------------------------------------------

  worst = 0.d0
  do i = 1,NDIM
    do j = 1,NDIM
      dot = loc%nu(i,1)*loc%nu(j,1) + loc%nu(i,2)*loc%nu(j,2) + loc%nu(i,3)*loc%nu(j,3)
      if (i == j) then
        worst = max(worst,abs(dot - 1.d0))
      else
        worst = max(worst,abs(dot))
      endif
    enddo
  enddo
  call gf_report('nu is orthonormal                 ',worst,1.d-14,nfail)

  ! (N,E,Z-up) is left-handed, so the determinant is -1. Asserting the value
  ! rather than the magnitude is the point: it pins the handedness that the
  ! reciprocal force components inherit.
  dot = loc%nu(1,1)*(loc%nu(2,2)*loc%nu(3,3) - loc%nu(2,3)*loc%nu(3,2)) &
      - loc%nu(1,2)*(loc%nu(2,1)*loc%nu(3,3) - loc%nu(2,3)*loc%nu(3,1)) &
      + loc%nu(1,3)*(loc%nu(2,1)*loc%nu(3,2) - loc%nu(2,2)*loc%nu(3,1))
  call gf_report('det(nu) = -1 (N,E,Z-up handedness)',abs(dot + 1.d0),1.d-14,nfail)

  !--------------------------------------------------------------------
  ! 5. a position outside the database is an error, not a guess
  !
  ! The search always has a nearest element, and extracting there would give
  ! a seismogram that looks entirely plausible and is wrong.
  !--------------------------------------------------------------------

  ! 10 degrees, or 1000 km, to the north
  far1 = lat + 10.d0
  if (db%suppress_utm) far1 = lat + 1.d6
  call gf_locate_source(db,far1,lon,depth_km,loc2,ierr)
  call gf_report_true('far away is rejected, not guessed ',ierr == GF_ERR_NO_ELEMENT,nfail)
  if (ierr == GF_ERR_NO_ELEMENT) write(*,'(a,a)') '     reported: ',trim(gf_errmsg)

  ! under the stored elements, by less than one element
  if (db%use_z) then
    call gf_locate_source(db,lat,lon,minval(db%centroid(3,:)) - 3.d3,loc2,ierr)
  else
    call gf_locate_source(db,lat,lon,depth_km + 1.d-3*(loc%xyz(3) - minval(db%centroid(3,:)) + 3.d3),loc2,ierr)
  endif
  if (have_reference) then
    call gf_report_true('just below the block is rejected  ',ierr == GF_ERR_NO_ELEMENT,nfail)
    if (ierr == GF_ERR_NO_ELEMENT) write(*,'(a,a)') '     reported: ',trim(gf_errmsg)
  endif
  ! far below and far above
  call gf_locate_source(db,lat,lon,depth_km + 1.d6,loc2,ierr)
  call gf_report_true('far above or below is rejected    ',ierr == GF_ERR_NO_ELEMENT,nfail)
  call gf_locate_source(db,lat,lon,depth_km - 1.d6,loc2,ierr)
  call gf_report_true('and the other way                 ',ierr == GF_ERR_NO_ELEMENT,nfail)

  ! A NaN would reach the kd-tree, whose "found no point" branch is a stop.
  ! The screen is in gf_locate_source, and the process is still here to
  ! assert that.
  call gf_locate_source(db,gf_quiet_nan(),lon,depth_km,loc2,ierr)
  call gf_report_true('a NaN latitude is refused         ',ierr == GF_ERR_ARG,nfail)
  call gf_locate_source(db,lat,lon,gf_quiet_nan(),loc2,ierr)
  call gf_report_true('a NaN depth is refused            ',ierr == GF_ERR_ARG,nfail)
  call gf_report_true('and the process is still running  ',.true.,nfail)

  !--------------------------------------------------------------------
  ! 6. the kd-tree ownership guard
  !
  ! src/shared/search_kdtree.f90 keeps one tree per process in module
  ! variables, so which open it describes is tracked by t_gfdb%open_id.
  ! Opening the same directory a second time is a different open, and is
  ! therefore the same exercise as a second database would be -- without
  ! needing one.
  !
  ! The owner is what is asserted. Two handles on one directory hold
  ! identical centroids, so a tree that was never rebuilt would still return
  ! the right element: only gf_locate_tree_owner() distinguishes the two.
  !--------------------------------------------------------------------

  write(*,'(a)') ''

  call gf_open(dbpath,db2,ierr,check_completion = .false.)
  call gf_report_true('the same database opens twice     ',ierr == GF_OK,nfail)

  if (ierr == GF_OK) then
    call gf_report_true('the second open has its own id    ', &
                        db2%open_id /= db%open_id .and. db2%open_id /= 0,nfail)

    call gf_locate_source(db2,lat,lon,depth_km,loc2,ierr)
    call gf_report_true('locate through the second handle  ',ierr == GF_OK,nfail)
    call gf_report_true('the tree belongs to the second    ', &
                        gf_locate_tree_owner() == db2%open_id,nfail)

    ! back to the first
    call gf_locate_source(db,lat,lon,depth_km,loc_again,ierr)
    call gf_report_true('locate again through the first    ',ierr == GF_OK,nfail)
    call gf_report_true('and the tree is the first''s again ', &
                        gf_locate_tree_owner() == db%open_id,nfail)

    if (ierr == GF_OK) then
      call gf_report_true('same element after the switch     ', &
                          loc_again%ielem == loc%ielem .and. &
                          loc_again%morton_hex == loc%morton_hex,nfail)
      err = max(abs(loc_again%xi - loc%xi), &
                abs(loc_again%eta - loc%eta), &
                abs(loc_again%gamma - loc%gamma))
      call gf_report('identical xi,eta,gamma after switch',err,0.d0,nfail)
    endif

    call gf_close(db2)
  endif

  !--------------------------------------------------------------------
  ! 7. the same path, opened twice, is two different opens
  !
  ! The tree used to be owned by the database's path, which made a handle
  ! closed and reopened indistinguishable from the one that built the tree:
  ! gf_tree_ensure would keep a tree built for arrays that gf_close had
  ! already deallocated. Ownership is t_gfdb%open_id, so the reopen is a
  ! different owner and the tree is rebuilt -- onto the same answer.
  !--------------------------------------------------------------------

  owner_first = gf_locate_tree_owner()
  call gf_report_true('the tree belongs to this open     ', &
                      owner_first == db%open_id .and. db%open_id /= 0,nfail)

  call gf_close(db)
  call gf_open(dbpath,db,ierr,check_completion = .false.)
  call gf_report_true('the same path reopens             ',ierr == GF_OK,nfail)
  call gf_report_true('with a different open id          ',db%open_id /= owner_first,nfail)

  call gf_locate_source(db,lat,lon,depth_km,loc_again,ierr)
  call gf_report_true('and locates again                 ',ierr == GF_OK,nfail)

  owner_second = gf_locate_tree_owner()
  call gf_report_true('the tree was rebuilt for it       ', &
                      owner_second == db%open_id .and. owner_second /= owner_first,nfail)

  if (ierr == GF_OK) then
    call gf_report_true('onto the same element             ', &
                        loc_again%ielem == loc%ielem .and. &
                        loc_again%morton_hex == loc%morton_hex,nfail)
    err = max(abs(loc_again%xi - loc%xi), &
              abs(loc_again%eta - loc%eta), &
              abs(loc_again%gamma - loc%gamma))
    call gf_report('identical xi,eta,gamma after reopen',err,0.d0,nfail)
  endif

  !--------------------------------------------------------------------

  call gf_locate_release()
  call gf_close(db)

  write(*,'(a)') ''
  if (nfail /= 0) then
    write(*,'(a,i0,a)') 'test_gf_locate: ',nfail,' assertion(s) FAILED'
    stop 1
  endif

  write(*,'(a)') 'test_gf_locate: all assertions passed'

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_double_arg(iarg,val)

! reads a command-line argument as a double

  implicit none

  integer, intent(in) :: iarg
  double precision, intent(out) :: val

  ! local parameters
  character(len=MAX_STRING_LEN) :: str
  integer :: ios

  call get_command_argument(iarg,str)
  read(str,*,iostat=ios) val
  if (ios /= 0) then
    write(*,'(a,i0,a,a,a)') 'could not read argument ',iarg,' ("',trim(str),'") as a number'
    stop 1
  endif

  end subroutine read_double_arg

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_reference(key,val,found)

! the value of `key` in the reference file

  implicit none

  character(len=*), intent(in) :: key
  double precision, intent(out) :: val
  logical, intent(out) :: found

  ! local parameters
  character(len=MAX_STRING_LEN) :: line
  integer :: iunit,ios

  val = 0.d0
  found = .false.
  open(newunit=iunit,file=trim(reffile),status='old',action='read',iostat=ios)
  if (ios /= 0) return
  do
    read(iunit,'(a)',iostat=ios) line
    if (ios /= 0) exit
    if (index(line,key//' ') /= 1) cycle
    read(line(len(key)+1:),*,iostat=ios) val
    found = (ios == 0)
    exit
  enddo
  close(iunit)

  end subroutine read_reference

  end program test_gf_locate
