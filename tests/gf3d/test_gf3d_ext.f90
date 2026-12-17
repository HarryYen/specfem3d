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
!---- test_gf3d_ext -- the external program's view of the library
!----
!---- This is the "downstream caller" test: it is compiled with -I./include
!---- and linked against ./lib/libgf3d.a and nothing else -- no ./obj, no
!---- gf_* module files -- so it can only see what an installed library
!---- offers. If `use gf3d` does not by itself name everything a caller
!---- needs, this test does not compile, which is the point.
!----
!---- What it asserts: the entry points agree with each other (get_partials,
!---- get_seismograms and gf_extract are one sequence), and the part of
!---- gf_extract's contract the other two do not expose -- that its optional
!---- loc, tax and stf outputs describe every stage that completed, including
!---- when the call failed at a later one.
!----
!---- Usage: test_gf3d_ext <GFDB directory> <CMTSOLUTION> [FORCESOLUTION]
!----

  program test_gf3d_ext

! everything below comes from this one module: that is the claim being tested
  use gf3d

  implicit none

  double precision, parameter :: TOL = 1.d-12

  type(t_gfdb) :: db
  type(t_gf_source) :: src
  double precision, dimension(:,:,:), allocatable :: synt,synt_ref,synt_again
  double precision, dimension(:,:,:,:), allocatable :: dp

  ! walk north in these steps until the element changes: degrees, or m
  ! when the source files are in mesh coordinates
  double precision, parameter :: WALK_STEP_DEG = 4.d-3, WALK_STEP_M = 450.d0
  integer, parameter :: WALK_MAX = 80
  type(t_gf_source) :: far
  type(t_gf_location) :: loc_a,loc_b,loc_back
  double precision, dimension(:,:,:), allocatable :: synt_far
  integer :: iw
  logical :: crossed
  double precision, dimension(:), allocatable :: t,t_again
  type(t_gfdb) :: db2
  type(t_gf_location) :: loc2

  ! one element's block. A single-precision build: gf_element_export's
  ! buffer is CUSTOM_REAL, which this program cannot name (gf3d does not
  ! re-export it), and the routine refuses any other.
  integer, dimension(2), parameter :: SEL_BLK = (/ 2, 1 /)
  real, dimension(:,:,:,:), allocatable :: blk,blk1
  integer :: nt_blk

  ! the weights and the kernel
  double precision, dimension(375) :: w
  double precision, dimension(375,9) :: dw
  double precision, dimension(:), allocatable :: scale,taps
  type(t_gf_location) :: loc_w
  integer :: ntaps

  ! gf_extract's own outputs
  type(t_gf_location) :: locx
  type(t_gf_taxis) :: taxx,taxx2
  type(t_gf_stf) :: stfx
  double precision, dimension(:), allocatable :: onset

  character(len=512) :: dbpath,cmtpath,forcepath
  double precision :: t0,worst
  integer :: ierr,nfail,narg,ista,ic,it

  nfail = 0

  write(*,*)
  write(*,*) '******************************'
  write(*,*) 'test_gf3d_ext'
  write(*,*) '******************************'
  write(*,*)

  narg = command_argument_count()
  if (narg < 2) then
    write(*,*) 'usage: test_gf3d_ext <GFDB> <CMTSOLUTION> [FORCESOLUTION]'
    stop 1
  endif
  call get_command_argument(1,dbpath)
  call get_command_argument(2,cmtpath)
  forcepath = ''
  if (narg >= 3) call get_command_argument(3,forcepath)

  !--- the Fortran route ---

  write(*,*) '1. the public Fortran module'

  call gf_open(trim(dbpath),db,ierr)
  call report_true('   gf_open',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) then
    write(*,*) '   ',trim(gf_errmsg)
    stop 1
  endif

  call gf_read_cmt_source(db,trim(cmtpath),src,ierr)
  call report_true('   gf_read_cmt_source',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) stop 1

  call gf_default_t0(src,t0,ierr)
  call report_true('   gf_default_t0',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) stop 1

  call get_partials(db,src,t0,2,synt,dp,ierr,t)
  call report_true('   get_partials, kind 2   ',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) then
    write(*,*) '   ',trim(gf_errmsg)
    stop 1
  endif

  call report_true('   synt is (nsta,3,nt)', &
    size(synt,1) == db%nstations .and. size(synt,2) == GF_NCOMP .and. &
    size(synt,3) == size(t),nfail)
  call report_true('   dp is (10,nsta,3,nt)', &
    size(dp,1) == GF_NDP_LOC .and. size(dp,2) == db%nstations,nfail)
  call report_true('   the partial names are the GF3DF order', &
    GF_DP_NAME(1) == 'Mrr' .and. GF_DP_NAME(GF_DP_TIM) == 'tim',nfail)

  write(*,'(a,i0,a,i0,a)') '       ',db%nstations,' stations, ',size(t),' samples'

  allocate(synt_ref,source=synt)

  deallocate(synt,dp,t)

  !--- 2. gf_extract, the sequence get_partials runs ---
  !
  ! The numbers agree by construction. What is asserted here is the part of
  ! gf_extract's contract that get_partials does not expose: the optional
  ! loc, tax and onset outputs, and their validity after a failure. That
  ! contract is what lets xgf3d report a location for an extraction that
  ! never finished, without a printer inside the compute path.

  write(*,*) '2. gf_extract and its optional outputs'

  call gf_extract(db,src,t0,2,synt,dp,ierr,t = t,onset = onset, &
                  loc = locx,tax = taxx,stf = stfx)
  call report_true('   gf_extract, kind 2',ierr == GF_OK,nfail)
  taxx2 = taxx

  if (ierr == GF_OK) then
    call report_true('   it reports the element it used',locx%ielem > 0,nfail)
    call report_true('   and the axis it returned',taxx%nt == size(t),nfail)
    call report_true('   the conversion plan came back too', &
                     stfx%kind_stf == GF_STF_HEAVI,nfail)
    call report_true('   one onset ratio per station',size(onset) == db%nstations,nfail)
    call report_true('   get_partials'' seismograms, bitwise',all(synt == synt_ref),nfail)
    deallocate(synt,dp,t,onset)
  endif

  ! a failure after the locate: an unresolved t0 is refused by the plan, so
  ! the location is complete and the axis is not
  call gf_extract(db,src,-1.d0,0,synt,dp,ierr,loc=locx,tax=taxx)
  call report_true('   an unresolved t0 is refused',ierr /= GF_OK,nfail)
  call report_true('   the location survives the failure',locx%ielem > 0,nfail)
  call report_true('   and the axis reports none',taxx%nt == 0,nfail)

  ! a failure at the locate: nothing located, so nothing to report
  far = src
  far%depth = 1.d6
  call gf_extract(db,far,t0,0,synt,dp,ierr,loc=locx)
  call report_true('   a source outside the mesh is refused',ierr /= GF_OK,nfail)
  call report_true('   with no element to report',locx%ielem < 1,nfail)

  !--- a force source, if the example ships one ---

  if (len_trim(forcepath) > 0) then
    write(*,*) '3. a force source'
    call test_force(db,forcepath,nfail)
  endif

  !--- a second handle on the same database, through the Fortran route ---
  !
  ! The second open is of the same directory on purpose. Ownership of the one
  ! process-wide kd-tree is by open id, not by path, so two handles on one
  ! database exercise it exactly as two databases would.
  !
  ! The rebuild is asserted through gf_locate_tree_owner() and not inferred
  ! from the result. Two handles on one directory hold identical centroids,
  ! so a tree that was never rebuilt would still give the right answer: only
  ! the owner says whether the mechanism worked.

  write(*,*) '4. a second handle on the same database'

  call gf_open(trim(dbpath),db2,ierr,check_completion = .false.)
  call report_true('   a second handle opens',ierr == GF_OK,nfail)
  call report_true('   with a different open id',db2%open_id /= db%open_id,nfail)

  if (ierr == GF_OK) then
    call gf_locate_source(db2,src%latitude,src%longitude,src%depth,loc2,ierr)
    call report_true('   the second handle locates',ierr == GF_OK,nfail)
    call report_true('   and the tree is now its own', &
                     gf_locate_tree_owner() == db2%open_id,nfail)

    call get_seismograms(db,src,t0,synt_again,ierr,t_again)
    call report_true('   the first still extracts',ierr == GF_OK,nfail)
    call report_true('   taking the tree back', &
                     gf_locate_tree_owner() == db%open_id,nfail)

    if (ierr == GF_OK) then
      worst = 0.d0
      do it = 1,size(t_again)
        do ic = 1,GF_NCOMP
          do ista = 1,db%nstations
            worst = max(worst,abs(synt_again(ista,ic,it) - synt_ref(ista,ic,it)))
          enddo
        enddo
      enddo
      call report('   and returns what it did before',worst, &
                  1.d-15*maxval(abs(synt_ref)),nfail)
      deallocate(synt_again,t_again)
    endif

    call gf_close(db2)
  endif

  deallocate(synt_ref)

  !--- 5. a source that leaves its element ---
  !
  ! Extraction from a neighboring element must work exactly as from the
  ! first: the element index, the kd-tree and the read path are all shared
  ! state, and a source that moves is the whole point of the library.
  !
  ! The crossing distance is found by walking rather than hard-coded, so
  ! this runs on the fixture and on any other database. A step that lands
  ! between elements is skipped: a database covers the region its sources
  ! need, not the whole mesh.

  write(*,*) '5. a source in a second element'

  call gf_locate_source(db,src%latitude,src%longitude,src%depth,loc_a,ierr)
  call report_true('   the original position locates',ierr == GF_OK,nfail)

  far = src
  crossed = .false.
  do iw = 1,WALK_MAX
    far%latitude = src%latitude + dble(iw)*merge(WALK_STEP_M,WALK_STEP_DEG,db%suppress_utm)
    call gf_locate_source(db,far%latitude,far%longitude,far%depth,loc_b,ierr)
    if (ierr /= GF_OK) cycle
    if (loc_b%morton_hex /= loc_a%morton_hex) then
      crossed = .true.
      exit
    endif
  enddo

  call report_true('   a second element is reachable    ',crossed,nfail)

  if (crossed) then
    call report_true('   its Morton code differs          ', &
                     loc_b%morton_hex /= loc_a%morton_hex,nfail)
    call report_true('   its element index differs        ', &
                     loc_b%ielem /= loc_a%ielem,nfail)

    call get_seismograms(db,far,t0,synt_far,ierr)
    call report_true('   extraction from it returns GF_OK ',ierr == GF_OK,nfail)

    if (ierr == GF_OK) then
      call report_true('   its traces are finite            ', &
                       all(synt_far == synt_far) .and. &
                       maxval(abs(synt_far)) < huge(1.d0),nfail)
      call report_true('   and not identically zero         ', &
                       maxval(abs(synt_far)) > 0.d0,nfail)
      deallocate(synt_far)
    endif

    ! moving back must recover the first element: nothing about the crossing
    ! may leave the index or the tree wedged
    call gf_locate_source(db,src%latitude,src%longitude,src%depth,loc_back,ierr)
    call report_true('   moving back recovers element A   ', &
                     ierr == GF_OK .and. loc_back%ielem == loc_a%ielem,nfail)
  endif

  !--- one element's raw block ---
  !
  ! Stations 2 and 1 in that order, the element the source sits in, and a
  ! prefix of half the record: the fixture's first samples are all zero, so
  ! a short prefix would compare zeros. Against one station at a time.

  write(*,*) '6. one element block'

  if (db%nstations >= 2) then

    nt_blk = db%nt_subsampled/2 + 1
    allocate(blk(375,nt_blk,GF_NCOMP,2),blk1(375,nt_blk,GF_NCOMP,1))

    call gf_element_export(db,loc_a%ielem,2,SEL_BLK,nt_blk,blk,ierr)
    call report_true('   gf_element_export',ierr == GF_OK,nfail)
    call report_true('   its last sample is not all zero',any(blk(:,nt_blk,:,:) /= 0.0),nfail)
    do ista = 1,2
      call gf_element_export(db,loc_a%ielem,1,SEL_BLK(ista:ista),nt_blk,blk1,ierr)
      call report_true('   one station alone is its slot of the two', &
                       ierr == GF_OK .and. all(blk1(:,:,:,1) == blk(:,:,:,ista)),nfail)
    enddo
    call report_true('   and the stations differ',any(blk(:,:,:,1) /= blk(:,:,:,2)),nfail)

    deallocate(blk,blk1)

  else
    write(*,*) '   (fewer than two stations; not exercised)'
  endif

  !--- the weights and the kernel ---
  !
  ! That they reproduce the traces is test_gf_partials_db's; this is that
  ! they can be called from here.

  write(*,*) '7. the weights and the kernel'

  allocate(scale(db%nstations))

  call gf_source_weights(db,src,2,9,w,dw,scale,loc_w,ierr)
  call report_true('   gf_source_weights, kind 2',ierr == GF_OK,nfail)
  call report_true('   not all zero',any(w /= 0.d0) .and. any(dw /= 0.d0) .and. all(scale /= 0.d0),nfail)
  call report_true('   at the same location',loc_w%ielem == loc_a%ielem .and. &
                   loc_w%xi == loc_a%xi .and. loc_w%eta == loc_a%eta .and. &
                   loc_w%gamma == loc_a%gamma,nfail)

  ! the kernel at the plan of section 2
  call gf_stf_taps_size(stfx%kind_stf,stfx%hdur_corr,taxx2%dt_sub,stfx%trunc,ntaps,ierr)
  call report_true('   gf_stf_taps_size',ierr == GF_OK .and. ntaps == 2*stfx%khalf+1,nfail)
  if (ierr == GF_OK) then
    allocate(taps(ntaps))
    call gf_stf_taps(stfx%kind_stf,stfx%hdur_corr,taxx2%dt_sub,stfx%trunc,ntaps,taps,ierr)
    call report_true('   gf_stf_taps',ierr == GF_OK,nfail)
    deallocate(taps)
  endif

  deallocate(scale)

  ! the pair a long-lived caller must use: gf_close alone leaves the
  ! kd-tree allocated
  call gf_release(db)
  call report_true('   gf_release',.not. db%is_open,nfail)

  write(*,*)
  if (nfail == 0) then
    write(*,*) 'test_gf3d_ext: all assertions passed'
  else
    write(*,*) 'test_gf3d_ext: ',nfail,' assertion(s) FAILED'
    stop 1
  endif
  write(*,*)

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine report_true(name,cond,nfail)

  implicit none

  character(len=*), intent(in) :: name
  logical, intent(in) :: cond
  integer, intent(inout) :: nfail

  if (cond) then
    write(*,'(a,a)') '  ok   ',name
  else
    write(*,'(a,a)') '  FAIL ',name
    nfail = nfail + 1
  endif

  end subroutine report_true

!
!-------------------------------------------------------------------------------------------------
!

  subroutine report(name,err,tol,nfail)

  implicit none

  character(len=*), intent(in) :: name
  double precision, intent(in) :: err,tol
  integer, intent(inout) :: nfail

  if (err <= tol) then
    write(*,'(a,a,a,es12.5,a,es12.5,a)') '  ok   ',name,'   error = ',err,'  (tol ',tol,')'
  else
    write(*,'(a,a,a,es12.5,a,es12.5,a)') '  FAIL ',name,'   error = ',err,'  (tol ',tol,')'
    nfail = nfail + 1
  endif

  end subroutine report

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_force(db,forcepath,nfail)

! the force path, seismograms only

  implicit none

  type(t_gfdb), intent(inout) :: db
  character(len=*), intent(in) :: forcepath
  integer, intent(inout) :: nfail

  ! local parameters
  type(t_gf_source) :: fsrc
  double precision, dimension(:,:,:), allocatable :: fsynt
  double precision, dimension(:), allocatable :: ft
  double precision :: ft0
  integer :: ierr

  call gf_read_force_source(db,trim(forcepath),fsrc,ierr)
  call report_true('   gf_read_force_source',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) return

  call gf_default_t0(fsrc,ft0,ierr)
  call report_true('   gf_default_t0, force',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) return

  call get_seismograms(db,fsrc,ft0,fsynt,ierr,ft)
  call report_true('   get_seismograms, force',ierr == GF_OK,nfail)
  if (ierr /= GF_OK) return

  call report_true('   finite, and not identically zero',all(fsynt == fsynt) .and. &
                   maxval(abs(fsynt)) < huge(1.d0) .and. maxval(abs(fsynt)) > 0.d0,nfail)
  call report_true('   one time per sample',size(ft) == size(fsynt,3),nfail)

  deallocate(fsynt,ft)

  end subroutine test_force

  end program test_gf3d_ext
