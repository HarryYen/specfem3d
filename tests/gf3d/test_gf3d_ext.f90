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
!---- It also reaches the C entry points, and it does so the way a foreign
!---- caller would: by transcribing include/gf3d.h into its own interface
!---- blocks and bind(C) types. gf3d_capi.mod is deliberately not installed,
!---- so this is not a shortcut but the real exercise -- and it means the
!---- header and the Fortran facade are checked against a third, independent
!---- transcription of the same layout.
!----
!---- What it asserts: the two routes to the same numbers agree. The file
!---- route reads the CMTSOLUTION through the solver's own reader and calls
!---- the public Fortran API; the C route parses the same file's numbers
!---- here, as a C caller would, and passes them through the ABI. Both then
!---- apply the same arithmetic to the same values (gf_source_set_cmt mirrors
!---- get_cmt line by line), so seismograms, all ten partials, the element
!---- block, the weights and the kernel must be equal bit for bit.
!----
!---- Both routes are one call to gf_extract, so section 4 asserts the part
!---- of its contract neither of them exposes: that its optional loc, tax and
!---- stf outputs describe every stage that completed, including when the
!---- call failed at a later one.
!----
!---- Usage: test_gf3d_ext <GFDB directory> <CMTSOLUTION> [FORCESOLUTION]
!----

  program test_gf3d_ext

! everything below comes from this one module: that is the claim being tested
  use gf3d

  use, intrinsic :: iso_c_binding, only: c_int,c_long_long,c_double,c_char,c_ptr,c_null_char, &
                                         c_null_ptr,c_loc,c_float

  implicit none

  !--- the C ABI, transcribed from include/gf3d.h ---

  integer, parameter :: MORTON_STRLEN_C = 24

  type, bind(C) :: gf3d_source_t
    integer(c_int) :: source_type
    integer(c_int) :: force_stf
    integer(c_int) :: geographic
    integer(c_int) :: pad_
    real(c_double) :: latorutm
    real(c_double) :: longorutm
    real(c_double) :: depth
    real(c_double) :: hdur
    real(c_double) :: time_shift
    real(c_double), dimension(6) :: moment
    real(c_double) :: force_factor
    real(c_double), dimension(3) :: force_dir
  end type gf3d_source_t

  type, bind(C) :: gf3d_plan_t
    integer(c_int) :: nt,nt_db,npad,subsample_step,khalf,guard,kind_stf,pad_
    real(c_double) :: dt,dt_sub,t0_db,t0_req,t0,t_first
    real(c_double) :: hdur_src,hdur_target,hdur_db,hdur_corr,trunc
  end type gf3d_plan_t

  type, bind(C) :: gf3d_info_t
    integer(c_int) :: nelem,nstations,nstep,nt_subsampled,subsample_step
    integer(c_int) :: ngllx,nglly,ngllz,ngnod
    integer(c_int) :: attenuation,anisotropy,suppress_utm,use_z,utm_zone,format_version,pad_
    real(c_double) :: dt,t0,scale_displ,gf_min_period,length_scale
    real(c_double), dimension(6) :: bbox
    integer(c_long_long) :: bytes_per_element
  end type gf3d_info_t

  type, bind(C) :: gf3d_location_t
    integer(c_int) :: ielem,niter_depth
    character(kind=c_char), dimension(MORTON_STRLEN_C) :: morton_hex
    real(c_double) :: xi,eta,gamma
    real(c_double), dimension(3) :: xyz
    real(c_double), dimension(3) :: xyz_target
    real(c_double) :: distance_m,anchor_err,elevation
    real(c_double), dimension(2) :: grad_h
  end type gf3d_location_t

  interface

    integer(c_int) function c_gf3d_open(path,check_completion,max_elements,h) &
      bind(C,name='gf3d_open')
      import :: c_int,c_char
      character(kind=c_char), dimension(*), intent(in) :: path
      integer(c_int), value :: check_completion
      integer(c_int), value :: max_elements
      integer(c_int), intent(out) :: h
    end function c_gf3d_open

    integer(c_int) function c_gf3d_close(h) bind(C,name='gf3d_close')
      import :: c_int
      integer(c_int), value :: h
    end function c_gf3d_close

    integer(c_int) function c_gf3d_get_info(h,info) bind(C,name='gf3d_get_info')
      import :: c_int,gf3d_info_t
      integer(c_int), value :: h
      type(gf3d_info_t), intent(out) :: info
    end function c_gf3d_get_info

    integer(c_int) function c_gf3d_get_plan(h,src,t0_req,plan) bind(C,name='gf3d_get_plan')
      import :: c_int,c_double,gf3d_source_t,gf3d_plan_t
      integer(c_int), value :: h
      type(gf3d_source_t), intent(in) :: src
      real(c_double), value :: t0_req
      type(gf3d_plan_t), intent(out) :: plan
    end function c_gf3d_get_plan

    integer(c_int) function c_gf3d_seismograms(h,src,t0_req,nt,seis,t,onset,loc) &
      bind(C,name='gf3d_seismograms')
      import :: c_int,c_double,c_ptr,gf3d_source_t
      integer(c_int), value :: h
      type(gf3d_source_t), intent(in) :: src
      real(c_double), value :: t0_req
      integer(c_int), value :: nt
      real(c_double), dimension(*), intent(out) :: seis,t,onset
      type(c_ptr), value :: loc
    end function c_gf3d_seismograms

    integer(c_int) function c_gf3d_partials(h,src,t0_req,kind,nt,ndp, &
                                            seis,dp,t,onset,loc) bind(C,name='gf3d_partials')
      import :: c_int,c_double,c_ptr,gf3d_source_t
      integer(c_int), value :: h
      type(gf3d_source_t), intent(in) :: src
      real(c_double), value :: t0_req
      integer(c_int), value :: kind,nt,ndp
      real(c_double), dimension(*), intent(out) :: seis,dp,t,onset
      type(c_ptr), value :: loc
    end function c_gf3d_partials

    integer(c_int) function c_gf3d_element_block(h,ielem,nsel,ista_sel,nt_out,buf) &
      bind(C,name='gf3d_element_block')
      import :: c_int,c_float
      integer(c_int), value :: h
      integer(c_int), value :: ielem
      integer(c_int), value :: nsel
      integer(c_int), dimension(*), intent(in) :: ista_sel
      integer(c_int), value :: nt_out
      real(c_float), dimension(*), intent(out) :: buf
    end function c_gf3d_element_block

    integer(c_int) function c_gf3d_weights(h,src,kind,ndw,w,dw,scale,loc) &
      bind(C,name='gf3d_weights')
      import :: c_int,c_double,c_ptr,gf3d_source_t
      integer(c_int), value :: h
      type(gf3d_source_t), intent(in) :: src
      integer(c_int), value :: kind,ndw
      real(c_double), dimension(*), intent(out) :: w,dw,scale
      type(c_ptr), value :: loc
    end function c_gf3d_weights

    integer(c_int) function c_gf3d_stf_kernel_size(kind,hdur,dt,trunc,nk) &
      bind(C,name='gf3d_stf_kernel_size')
      import :: c_int,c_double
      integer(c_int), value :: kind
      real(c_double), value :: hdur,dt,trunc
      integer(c_int), intent(out) :: nk
    end function c_gf3d_stf_kernel_size

    integer(c_int) function c_gf3d_stf_kernel(kind,hdur,dt,trunc,nk,kernel) &
      bind(C,name='gf3d_stf_kernel')
      import :: c_int,c_double
      integer(c_int), value :: kind
      real(c_double), value :: hdur,dt,trunc
      integer(c_int), value :: nk
      real(c_double), dimension(*), intent(out) :: kernel
    end function c_gf3d_stf_kernel

  end interface

  !--- the test ---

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
  real(c_float), dimension(:,:,:,:), allocatable :: blk,blk1,blk_c
  integer :: nt_blk
  integer(c_int), dimension(2) :: csel

  ! the weights and the kernel, both routes
  double precision, dimension(375) :: w,w_c
  double precision, dimension(375,9) :: dw,dw_c
  double precision, dimension(:), allocatable :: scale,scale_c,taps,taps_c
  type(t_gf_location) :: loc_w
  integer :: ntaps
  integer(c_int) :: ntaps_c

  type(gf3d_source_t) :: csrc
  type(gf3d_plan_t) :: cplan
  type(gf3d_info_t) :: cinfo
  ! target: its address is handed across the C boundary
  type(gf3d_location_t), target :: cloc
  real(c_double), dimension(:), allocatable :: cseis,cdp,ct,consetd
  integer(c_int) :: ch,cerr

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

  !--- the same thing through the C ABI ---

  write(*,*) '2. the same source through the C entry points'

  cerr = c_gf3d_open(trim(dbpath)//c_null_char,0_c_int,0_c_int,ch)
  call report_true('   gf3d_open',cerr == GF_OK,nfail)
  if (cerr /= GF_OK) stop 1

  cerr = c_gf3d_get_info(ch,cinfo)
  call report_true('   gf3d_get_info agrees with the handle', &
    cerr == GF_OK .and. int(cinfo%nstations) == db%nstations .and. &
    int(cinfo%nelem) == db%nelem .and. int(cinfo%ngnod) == db%ngnod .and. &
    (cinfo%suppress_utm /= 0 .eqv. db%suppress_utm) .and. &
    (cinfo%use_z /= 0 .eqv. db%use_z) .and. int(cinfo%utm_zone) == db%utm_zone .and. &
    all(cinfo%bbox(:) == db%bbox(:)) .and. cinfo%length_scale == db%length_scale .and. &
    int(cinfo%bytes_per_element,8) == gf_element_bytes(db),nfail)

  ! the CMTSOLUTION's own numbers, parsed here as a C caller parses them
  csrc%source_type = GF_SRC_CMT
  csrc%force_stf = 0
  csrc%geographic = 0
  csrc%pad_ = 0
  csrc%force_factor = 0.d0
  csrc%force_dir(1:3) = 0.d0
  call read_cmtsolution(cmtpath,csrc,ierr)
  call report_true('   CMTSOLUTION parsed',ierr == 0,nfail)
  if (ierr /= 0) stop 1
  call report_true('   to the numbers the solver''s reader found', &
    csrc%latorutm == src%latitude .and. csrc%longorutm == src%longitude .and. &
    csrc%depth == src%depth .and. csrc%time_shift == src%min_tshift_src_original,nfail)

  cerr = c_gf3d_get_plan(ch,csrc,-1.0_c_double,cplan)
  call report_true('   gf3d_get_plan',cerr == GF_OK,nfail)
  call report_true('   the plan lengths agree',int(cplan%nt) == size(t),nfail)
  if (cerr /= GF_OK) stop 1

  allocate(cseis(db%nstations*GF_NCOMP*int(cplan%nt)), &
           cdp(db%nstations*GF_NDP_LOC*GF_NCOMP*int(cplan%nt)), &
           ct(int(cplan%nt)),consetd(db%nstations))

  cerr = c_gf3d_partials(ch,csrc,-1.0_c_double,2_c_int,cplan%nt, &
                         int(GF_NDP_LOC,kind=c_int),cseis,cdp,ct,consetd,c_loc(cloc))
  call report_true('   gf3d_partials',cerr == GF_OK,nfail)
  if (cerr /= GF_OK) stop 1

  !--- and they must be the same numbers ---

  write(*,*) '3. the two routes against each other'

  call compare_seis(db%nstations,int(cplan%nt),synt,cseis,nfail)
  call compare_time(int(cplan%nt),t,ct,nfail)
  call compare_dp(db%nstations,int(cplan%nt),dp,cdp,nfail)

  ! the same extraction for seismograms only, through gf3d_seismograms
  cerr = c_gf3d_seismograms(ch,csrc,-1.0_c_double,cplan%nt,cseis,ct,consetd,c_null_ptr)
  call report_true('   gf3d_seismograms',cerr == GF_OK,nfail)
  if (cerr == GF_OK) call compare_seis(db%nstations,int(cplan%nt),synt,cseis,nfail)

  allocate(synt_ref,source=synt)

  deallocate(synt,dp,t)

  !--- 4. gf_extract, the sequence both routes above run ---
  !
  ! get_partials and gf3d_partials are each one call to gf_extract, so the
  ! numbers agree by construction. What is asserted here is the part of
  ! gf_extract's contract that neither entry point exposes: the optional
  ! loc, tax and onset outputs, and their validity after a failure. That
  ! contract is what lets xgf3d report a location for an extraction that
  ! never finished, without a printer inside the compute path.

  write(*,*) '4. gf_extract and its optional outputs'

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
    call report_true('   the element is the C route''s', &
                     locx%ielem == int(cloc%ielem),nfail)
    call report_true('   xi, eta, gamma are the C route''s, bitwise', &
                     locx%xi == cloc%xi .and. locx%eta == cloc%eta .and. &
                     locx%gamma == cloc%gamma,nfail)
    call report_true('   elevation and slope are the C route''s, bitwise', &
                     locx%elevation == cloc%elevation .and. &
                     all(locx%grad_h(:) == cloc%grad_h(:)),nfail)
    call report_true('   the onsets are the C route''s, bitwise', &
                     all(onset(:) == consetd(1:db%nstations)),nfail)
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

  deallocate(cseis,cdp,ct,consetd)

  !--- a force source, if the example ships one ---

  if (len_trim(forcepath) > 0) then
    write(*,*) '5. a force source, both routes'
    call test_force(db,ch,forcepath,nfail)
  endif

  cerr = c_gf3d_close(ch)
  call report_true('   gf3d_close',cerr == GF_OK,nfail)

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

  write(*,*) '6. a second handle on the same database'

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

  !--- 7. a source that leaves its element ---
  !
  ! Extraction from a neighboring element must work exactly as from the
  ! first: the element index, the kd-tree and the read path are all shared
  ! state, and a source that moves is the whole point of the library.
  !
  ! The crossing distance is found by walking rather than hard-coded, so
  ! this runs on the fixture and on any other database. A step that lands
  ! between elements is skipped: a database covers the region its sources
  ! need, not the whole mesh.

  write(*,*) '7. a source in a second element'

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

  !--- one element's raw block, both routes ---
  !
  ! Stations 2 and 1 in that order, the element the source sits in, and a
  ! prefix of half the record: the fixture's first samples are all zero, so
  ! a short prefix would compare zeros. Against one station at a time, and
  ! against the C entry point, which reads the same stored numbers: bitwise.

  write(*,*) '8. one element block, both routes'

  if (db%nstations >= 2) then

    nt_blk = db%nt_subsampled/2 + 1
    allocate(blk(375,nt_blk,GF_NCOMP,2),blk1(375,nt_blk,GF_NCOMP,1), &
             blk_c(375,nt_blk,GF_NCOMP,2))

    call gf_element_export(db,loc_a%ielem,2,SEL_BLK,nt_blk,blk,ierr)
    call report_true('   gf_element_export',ierr == GF_OK,nfail)
    call report_true('   its last sample is not all zero',any(blk(:,nt_blk,:,:) /= 0.0),nfail)
    do ista = 1,2
      call gf_element_export(db,loc_a%ielem,1,SEL_BLK(ista:ista),nt_blk,blk1,ierr)
      call report_true('   one station alone is its slot of the two', &
                       ierr == GF_OK .and. all(blk1(:,:,:,1) == blk(:,:,:,ista)),nfail)
    enddo
    call report_true('   and the stations differ',any(blk(:,:,:,1) /= blk(:,:,:,2)),nfail)

    cerr = c_gf3d_open(trim(dbpath)//c_null_char,0_c_int,0_c_int,ch)
    call report_true('   gf3d_open',cerr == GF_OK,nfail)
    if (cerr == GF_OK) then
      csel = int(SEL_BLK - 1,kind=c_int)
      cerr = c_gf3d_element_block(ch,int(loc_a%ielem,kind=c_int),2_c_int,csel, &
                                  int(nt_blk,kind=c_int),blk_c)
      call report_true('   gf3d_element_block',cerr == GF_OK,nfail)
      if (cerr == GF_OK) &
        call report_true('   the two routes'' blocks are bitwise equal',all(blk == blk_c),nfail)
      cerr = c_gf3d_close(ch)
      call report_true('   gf3d_close',cerr == GF_OK,nfail)
    endif

    deallocate(blk,blk1,blk_c)

  else
    write(*,*) '   (fewer than two stations; not exercised)'
  endif

  !--- the weights and the kernel, both routes ---
  !
  ! That they reproduce the traces is test_gf_partials_db's (and
  ! test_gf_capi's, through the header's formula). This is that both routes
  ! are the one Fortran routine: the facade only copies, so bitwise.

  write(*,*) '9. the weights and the kernel, both routes'

  allocate(scale(db%nstations),scale_c(db%nstations))

  call gf_source_weights(db,src,2,9,w,dw,scale,loc_w,ierr)
  call report_true('   gf_source_weights, kind 2',ierr == GF_OK,nfail)
  call report_true('   not all zero',any(w /= 0.d0) .and. any(dw /= 0.d0) .and. all(scale /= 0.d0),nfail)
  call report_true('   at the same location',loc_w%ielem == loc_a%ielem .and. &
                   loc_w%xi == loc_a%xi .and. loc_w%eta == loc_a%eta .and. &
                   loc_w%gamma == loc_a%gamma,nfail)

  cerr = c_gf3d_open(trim(dbpath)//c_null_char,0_c_int,0_c_int,ch)
  call report_true('   gf3d_open',cerr == GF_OK,nfail)
  if (cerr == GF_OK) then
    cerr = c_gf3d_weights(ch,csrc,2_c_int,9_c_int,w_c,dw_c,scale_c,c_loc(cloc))
    call report_true('   gf3d_weights, kind 2',cerr == GF_OK,nfail)
    if (cerr == GF_OK .and. ierr == GF_OK) then
      call report_true('   w equal',all(w == w_c),nfail)
      call report_true('   dw equal',all(dw == dw_c),nfail)
      call report_true('   scale equal',all(scale == scale_c),nfail)
      call report_true('   the location equal',cloc%ielem == loc_w%ielem .and. &
                       cloc%xi == loc_w%xi .and. cloc%eta == loc_w%eta .and. &
                       cloc%gamma == loc_w%gamma,nfail)
    endif
    cerr = c_gf3d_close(ch)
    call report_true('   gf3d_close',cerr == GF_OK,nfail)
  endif

  ! the kernel at the plan of section 4, and at the C route's plan of
  ! section 2, which must be the same plan
  call report_true('   the two routes planned the same kernel', &
                   cplan%kind_stf == stfx%kind_stf .and. cplan%hdur_corr == stfx%hdur_corr .and. &
                   cplan%dt_sub == taxx2%dt_sub .and. cplan%trunc == stfx%trunc .and. &
                   cplan%khalf == stfx%khalf,nfail)
  call gf_stf_taps_size(stfx%kind_stf,stfx%hdur_corr,taxx2%dt_sub,stfx%trunc,ntaps,ierr)
  call report_true('   gf_stf_taps_size',ierr == GF_OK .and. ntaps == 2*stfx%khalf+1,nfail)
  cerr = c_gf3d_stf_kernel_size(cplan%kind_stf,cplan%hdur_corr,cplan%dt_sub,cplan%trunc,ntaps_c)
  call report_true('   gf3d_stf_kernel_size',cerr == GF_OK,nfail)
  if (ierr == GF_OK .and. cerr == GF_OK) then
    call report_true('   the lengths agree',ntaps == int(ntaps_c),nfail)
    allocate(taps(ntaps),taps_c(ntaps))
    call gf_stf_taps(stfx%kind_stf,stfx%hdur_corr,taxx2%dt_sub,stfx%trunc,ntaps,taps,ierr)
    call report_true('   gf_stf_taps',ierr == GF_OK,nfail)
    cerr = c_gf3d_stf_kernel(cplan%kind_stf,cplan%hdur_corr,cplan%dt_sub,cplan%trunc, &
                             int(ntaps,kind=c_int),taps_c)
    call report_true('   gf3d_stf_kernel',cerr == GF_OK,nfail)
    if (ierr == GF_OK .and. cerr == GF_OK) &
      call report_true('   the taps equal',all(taps == taps_c),nfail)
    deallocate(taps,taps_c)
  endif

  deallocate(scale,scale_c)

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

  subroutine compare_seis(nsta,nt,synt,cseis,nfail)

! the Fortran (nsta,3,nt) against the C [ista][icomp][it], bit for bit

  implicit none

  integer, intent(in) :: nsta,nt
  double precision, dimension(nsta,GF_NCOMP,nt), intent(in) :: synt
  real(c_double), dimension(nt,GF_NCOMP,nsta), intent(in) :: cseis
  integer, intent(inout) :: nfail

  ! local parameters
  integer :: ista,icomp,it
  double precision :: worst
  logical :: same

  worst = 0.d0
  same = .true.
  do ista = 1,nsta
    do icomp = 1,GF_NCOMP
      do it = 1,nt
        if (synt(ista,icomp,it) /= cseis(it,icomp,ista)) same = .false.
        worst = max(worst,abs(synt(ista,icomp,it) - cseis(it,icomp,ista)))
      enddo
    enddo
  enddo

  call report_true('   seismograms equal, bitwise',same .and. maxval(abs(synt)) > 0.d0,nfail)
  if (.not. same) write(*,'(a,es12.5)') '       largest difference ',worst

  end subroutine compare_seis

!
!-------------------------------------------------------------------------------------------------
!

  subroutine compare_time(nt,t,ct,nfail)

  implicit none

  integer, intent(in) :: nt
  double precision, dimension(nt), intent(in) :: t
  real(c_double), dimension(nt), intent(in) :: ct
  integer, intent(inout) :: nfail

  call report_true('   time axis equal, bitwise',all(t(:) == ct(1:nt)),nfail)

  end subroutine compare_time

!
!-------------------------------------------------------------------------------------------------
!

  subroutine compare_dp(nsta,nt,dp,cdp,nfail)

! the Fortran (ndp,nsta,3,nt) against the C [ista][ip][icomp][it]
!
! Reported per partial, because the ten of them carry four different units
! and a mistake in the packing would show in one slot, not all ten.

  implicit none

  integer, intent(in) :: nsta,nt
  double precision, dimension(GF_NDP_LOC,nsta,GF_NCOMP,nt), intent(in) :: dp
  real(c_double), dimension(nt,GF_NCOMP,GF_NDP_LOC,nsta), intent(in) :: cdp
  integer, intent(inout) :: nfail

  ! local parameters
  integer :: ista,icomp,it,ip
  logical :: same,nonzero

  do ip = 1,GF_NDP_LOC
    same = .true.
    nonzero = .false.
    do ista = 1,nsta
      do icomp = 1,GF_NCOMP
        do it = 1,nt
          if (dp(ip,ista,icomp,it) /= cdp(it,icomp,ip,ista)) same = .false.
          if (dp(ip,ista,icomp,it) /= 0.d0) nonzero = .true.
        enddo
      enddo
    enddo
    call report_true('   dp '//GF_DP_NAME(ip)//' equal, bitwise, and not all zero', &
                     same .and. nonzero,nfail)
  enddo

  end subroutine compare_dp

!
!-------------------------------------------------------------------------------------------------
!

  subroutine test_force(db,ch,forcepath,nfail)

! the force path, both routes, seismograms only

  implicit none

  type(t_gfdb), intent(inout) :: db
  integer(c_int), intent(in) :: ch
  character(len=*), intent(in) :: forcepath
  integer, intent(inout) :: nfail

  ! local parameters
  type(t_gf_source) :: fsrc
  double precision, dimension(:,:,:), allocatable :: fsynt
  double precision, dimension(:), allocatable :: ft
  double precision :: ft0
  type(gf3d_source_t) :: cf
  type(gf3d_plan_t) :: fplan
  real(c_double), dimension(:), allocatable :: fseis,fct,fonset
  integer(c_int) :: cerr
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

  ! The C side takes the file's own numbers, in the file's own units, so
  ! they are read from the file rather than recovered from the reader's
  ! output.
  cf%source_type = GF_SRC_FORCE
  cf%geographic = 0
  cf%pad_ = 0
  cf%moment(1:6) = 0.d0
  call read_forcesolution(forcepath,cf,ierr)
  call report_true('   FORCESOLUTION parsed',ierr == 0,nfail)
  if (ierr /= 0) return

  cerr = c_gf3d_get_plan(ch,cf,-1.0_c_double,fplan)
  call report_true('   gf3d_get_plan, force',cerr == GF_OK,nfail)
  if (cerr /= GF_OK) return

  call report_true('   the force plan lengths agree',int(fplan%nt) == size(ft),nfail)

  allocate(fseis(db%nstations*GF_NCOMP*int(fplan%nt)),fct(int(fplan%nt)), &
           fonset(db%nstations))

  cerr = c_gf3d_seismograms(ch,cf,-1.0_c_double,fplan%nt,fseis,fct,fonset,c_null_ptr)
  call report_true('   gf3d_seismograms, force',cerr == GF_OK,nfail)

  if (cerr == GF_OK) call compare_seis(db%nstations,int(fplan%nt),fsynt,fseis,nfail)

  deallocate(fseis,fct,fonset)
  deallocate(fsynt,ft)

  end subroutine test_force

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_values(filename,nlines,iskip,v,ierr)

! the value after the last colon of lines 2..nlines of a source file
!
! Every line but the first is "name: value"; list-directed input accepts
! the Fortran `d` exponent the factors are usually written with. This is
! what a caller outside the tree has to do, and it is the reason the C API
! takes values rather than a path: reading the file with get_cmt() or
! get_force() would put their stop statements back in reach. Line iskip
! (the CMTSOLUTION's event name) carries text and is skipped.

  implicit none

  character(len=*), intent(in) :: filename
  integer, intent(in) :: nlines,iskip
  double precision, dimension(nlines), intent(out) :: v
  integer, intent(out) :: ierr

  ! local parameters
  character(len=512) :: line
  integer :: iline,icolon,ios,iunit

  ierr = 1
  v(:) = 0.d0

  open(newunit=iunit,file=trim(filename),status='old',action='read',iostat=ios)
  if (ios /= 0) return

  do iline = 1,nlines
    read(iunit,'(a)',iostat=ios) line
    if (ios /= 0) then
      close(iunit)
      return
    endif
    if (iline == 1 .or. iline == iskip) cycle

    icolon = index(line,':',back = .true.)
    if (icolon < 1) then
      close(iunit)
      return
    endif
    read(line(icolon+1:),*,iostat=ios) v(iline)
    if (ios /= 0) then
      close(iunit)
      return
    endif
  enddo

  close(iunit)

  ierr = 0

  end subroutine read_values

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_cmtsolution(filename,cs,ierr)

! the thirteen lines of a CMTSOLUTION, in the file's own units

  implicit none

  character(len=*), intent(in) :: filename
  type(gf3d_source_t), intent(inout) :: cs
  integer, intent(out) :: ierr

  ! local parameters
  double precision, dimension(13) :: v

  call read_values(filename,13,2,v,ierr)
  if (ierr /= 0) return

  cs%time_shift = v(3)
  cs%hdur = v(4)
  cs%latorutm = v(5)
  cs%longorutm = v(6)
  cs%depth = v(7)
  cs%moment(1:6) = v(8:13)

  end subroutine read_cmtsolution

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_forcesolution(filename,cf,ierr)

! the eleven lines of a FORCESOLUTION, in the file's own units

  implicit none

  character(len=*), intent(in) :: filename
  type(gf3d_source_t), intent(inout) :: cf
  integer, intent(out) :: ierr

  ! local parameters
  double precision, dimension(11) :: v

  call read_values(filename,11,0,v,ierr)
  if (ierr /= 0) return

  cf%time_shift = v(2)
  cf%hdur = v(3)
  cf%latorutm = v(4)
  cf%longorutm = v(5)
  cf%depth = v(6)
  cf%force_stf = int(v(7),kind=c_int)
  cf%force_factor = v(8)
  cf%force_dir(1:3) = v(9:11)

  end subroutine read_forcesolution

  end program test_gf3d_ext
