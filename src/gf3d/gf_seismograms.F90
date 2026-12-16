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
!---- Seismograms from a force or a moment-tensor source, and the ASCII output.
!----
!---- Reciprocity, written out once because every index below follows from it
!---- --------------------------------------------------------------------
!---- The database holds, per element and station,
!----
!----   displacement(a, d, i,j,k, t)
!----     = the displacement at the GLL point, in mesh direction d (x, y, z),
!----       produced by a force at the *station* along its local direction a
!----       (a: N=1, E=2, Z=3).
!----
!---- Reciprocity exchanges source and receiver:
!----
!----   u_a(x_r ; force at x_s along d) = u_d(x_s ; force at x_r along a)
!----
!---- so the seismogram at the station in component a, from a source force
!---- along the Cartesian unit vector fhat, is
!----
!----   seis(a,t) = SUM_d fhat(d) * displacement(a, d, x_s, t)
!----
!---- The first index is therefore the *output component* and the second is
!---- contracted with the source direction. Getting that pair the wrong way
!---- round is not a crash; it is a plausible seismogram with the wrong
!---- radiation pattern.
!----
!---- Amplitude -- the factor gf_cross_validate.py omits
!---- ------------------------------------------------
!---- The stored field was produced by a force of magnitude
!---- `factor_force_source` at the station, so per unit force it is that
!---- divided out, and the source's own magnitude multiplied back in:
!----
!----   scale = src%factor_force_source / db%stations(ista)%factor_force_source
!----
!---- gf_cross_validate.py:reconstruct_force applies no such factor. That is
!---- correct only by accident on globe's examples: the Snakefile's
!---- reciprocal runs use FACTOR_FORCE = 1.0d15 and validation_data's
!---- FORCESOLUTION also says 1.0d15, so the ratio is one. Both values are
!---- in N.
!----
!---- For a moment-tensor source the same reciprocal normalisation applies,
!---- but there is no source *force* to multiply back in -- the moment tensor
!---- carries the magnitude itself:
!----
!----   scale = 1 / db%stations(ista)%factor_force_source
!----
!---- with M in N.m, as get_cmt returns it.
!----
!---- The source time function, and the order of operations
!---- ------------------------------------------------------
!---- The stored field is the response to the reciprocal run's Gaussian.
!---- The seismogram a caller wants is the response to the source time
!---- function specfem would use for the source file in hand, and getting
!---- from one to the other is a single convolution, planned by
!---- gf_seis_plan and applied by gf_stf (see the header of gf_stf.F90 for
!---- the derivation and for why there is no time integration).
!----
!---- That convolution acts on the *contracted* trace, after the spatial
!---- derivative for a moment tensor and after the direction contraction for
!---- a force, never on the raw displacement. For a moment tensor that order
!---- is required, not preferred: the reciprocal force pulse can leave the
!---- model with a rigid motion, which the raw displacement carries and only
!---- the strain removes.
!----
!---- Time axis
!---- ---------
!---- The stored axis is
!----
!----   t(i) = (i*subsample_step - 1)*dt - t0,   i = 1..nt_subsampled
!----
!---- verified against the writer rather than assumed: green_function_io.F90
!---- :394 snapshots when mod(it,GF_SUBSAMPLE_STEP) == 0, so snapshot i is
!---- solver step i*subsample_step, whose simulation time is (it-1)*dt - t0.
!----
!---- The output axis is that axis extended to the left by whole samples,
!---- with zeros, so that a requested start time -- by default the forward
!---- run's own, gf_default_t0 -- is covered (gf_taxis_plan). Nothing is resampled
!---- and nothing removed: every stored sample and its time survive bitwise.
!----
!---- Use dt_sub = dt*subsample_step for anything that steps along this axis,
!---- not the solver step dt.
!----

  module gf_seismograms

  ! at module scope because the derived types below are sized by them; the
  ! procedures re-import the same names, which is legal and keeps each one's
  ! dependencies readable
  use constants, only: CUSTOM_REAL,NGLLX,NGLLY,NGLLZ,NDIM

  use gf_par, only: t_gfdb,t_gf_location,t_gf_source,t_gf_stf,t_gf_taxis,gf_set_error, &
                    gf_is_finite,gf_cache_enabled, &
                    GF_OK,GF_ERR_ARG,GF_ERR_ALLOC,GF_ERR_IO,GF_ERR_MISMATCH, &
                    GF_NCOMP,GF3D_VERSION,GF_STF_TRUNC,GF_STF_HEAVI, &
                    GF_SRC_FORCE,GF_SRC_CMT

  use gf_database, only: gf_dir_exists

  use gf_shared_params, only: gf_init_shared_params

  use gf_element_io, only: gf_read_element_displ,gf_element_block

  use gf_interp, only: gf_interp_weights,gf_interp_weights_deriv,gf_interp_weights_deriv2, &
                       gf_interp_trace

  use gf_strain, only: gf_strain_dweights,gf_strain_ddweights,gf_strain_trace,GF_VOIGT

  use gf_moment, only: gf_rotate_moment_tensor,gf_rotate_moment_tensor_deriv,gf_moment_contract

  use gf_stf, only: gf_stf_plan,gf_taxis_plan,gf_taxis_times,gf_stf_onset,gf_stf_kind_name, &
                    t_gf_stf_work,gf_stf_work_init,gf_stf_convert,gf_stf_work_free

  use gf_source, only: gf_force_direction

  use gf_partials, only: gf_partials_time,gf_partials_ndp, &
                         GF_NDP_LOC,GF_DP_NAME,GF_DP_UNIT,GF_DP_TIM

  use gf_geo_chain, only: gf_source_jacobian

  use gf_weights, only: gf_weights_moment,gf_weights_force,gf_weights_mt,gf_weights_loc, &
                        gf_weights_replicate,gf_weights_contract,GF_NW_MT,GF_NW_LOC,GF_NW_MAX

  implicit none

  private

  public :: gf_time_axis
  public :: gf_seis_plan
  public :: gf_seis
  public :: gf_seis_weights
  public :: gf_seis_station_scale
  public :: gf_write_seis
  public :: gf_write_partials
  public :: gf_write_dump

  ! channel component letters, in the stored force order N, E, Z: the
  ! solver's write_channel_name uses E/N/Z with a UTM projection and X/Y/Z
  ! without one, where N is the mesh's y and E its x
  character(len=1), dimension(GF_NCOMP), parameter :: GF_COMP_UTM  = (/ 'N','E','Z' /)
  character(len=1), dimension(GF_NCOMP), parameter :: GF_COMP_MESH = (/ 'Y','X','Z' /)

  !-----------------------------------------------------------------
  ! everything about a source's position that does not depend on the
  ! station, built once by gf_seis_geometry
  !
  ! Which parts are filled depends on what is being extracted: the force
  ! direction for a force source, the strain weights and the rotated moment
  ! tensor for a moment tensor, and the second-derivative tables and the
  ! geographic Jacobian only when the centroid partials are wanted.
  ! Fixed-size, apart from the weights (gf_weights), which are built from
  ! the rest, last: w(:,:,:,:,1) is the seismogram's, 2..7 the
  ! moment-tensor partials', 8..10 the position partials'; wscale is each
  ! one's factor beside the station's (1, 1/scale_moment, 1); wr is w laid
  ! out for gf_weights_contract. w and wr are allocatable, sized to the nw
  ! vectors used: fixed at GF_NW_MAX they made the type ~130 kB, past
  ! gfortran's stack limit for a local, which then goes to static storage
  ! with a -Wsurprising warning -- an error in a --enable-debug build.
  !-----------------------------------------------------------------

  type :: t_gf_seis_geom
    !--- every kind ---
    ! from gf_interp_weights_deriv, i.e. lagrange_any. See gf_seis_geometry
    ! for why these must NOT come from gf_interp_weights_deriv2.
    double precision, dimension(NGLLX) :: hxi  = 0.d0
    double precision, dimension(NGLLY) :: heta = 0.d0
    double precision, dimension(NGLLZ) :: hgam = 0.d0

    !--- GF_SRC_FORCE ---
    double precision, dimension(NDIM) :: fhat = 0.d0

    !--- GF_SRC_CMT ---
    double precision, dimension(NGLLX,NGLLY,NGLLZ,NDIM) :: dw = 0.d0
    double precision, dimension(NDIM,NDIM) :: m_cart = 0.d0

    !--- kind = 2 only ---
    logical :: want_loc = .false.
    double precision, dimension(NGLLX,NGLLY,NGLLZ,NDIM,NDIM) :: ddw = 0.d0
    double precision, dimension(NDIM,NDIM) :: dm_dtheta = 0.d0, dm_dphi = 0.d0
    double precision, dimension(NDIM,3) :: dxds = 0.d0
    double precision :: dtheta_dlat = 0.d0, dphi_dlon = 0.d0

    !--- the weights, every kind: nw = 1, 7 or 10 of them ---
    integer :: nw = 0
    double precision, dimension(:,:,:,:,:), allocatable :: w     ! (3,NGLLX,NGLLY,NGLLZ,nw)
    double precision, dimension(GF_NW_MAX) :: wscale = 0.d0
    double precision, dimension(:,:), allocatable :: wr          ! (3*3*NGLLX*NGLLY*NGLLZ,nw)
  end type t_gf_seis_geom

  !-----------------------------------------------------------------
  ! the per-extraction buffers, allocated once and reused for every station
  !
  ! `displ` is the large one -- megabytes -- which
  ! is why the element is read once and the stations looped inside it. It
  ! is allocated only for a handle that keeps no elements: one that does
  ! reads straight into its cache and hands gf_seis_station that instead.
  !
  ! `x` holds one station's block contracted with each of the extraction's
  ! weight vectors, before any scale; `dp10` the centroid-time partial,
  ! kind 2 only.
  !-----------------------------------------------------------------

  type :: t_gf_seis_work
    real(kind=CUSTOM_REAL), dimension(:,:,:,:,:,:), allocatable :: displ
    double precision, dimension(:,:,:), allocatable :: x       ! (nt_db,3,geom%nw)
    double precision, dimension(:), allocatable :: dp10        ! (nt)             kind 2
    type(t_gf_stf_work) :: stfw
  end type t_gf_seis_work

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_time_axis(db,nt,t)

! sample times of the stored traces, in seconds relative to the origin
!
! The output axis with no extension: one expression in the tree for the
! axis, in gf_taxis_times, so the two cannot drift apart.

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(in) :: nt
  double precision, dimension(nt), intent(out) :: t

  ! local parameters
  type(t_gf_taxis) :: tax

  tax%npad = 0
  tax%subsample_step = db%subsample_step
  tax%dt = db%dt
  tax%t0_db = db%t0

  call gf_taxis_times(tax,nt,t)

  end subroutine gf_time_axis

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_plan(db,src,t0_req,tax,stf,ierr)

! decides the source time function conversion and the output axis for a
! source, before any element is read
!
! `t0_req` is the start time in seconds before the origin, and must be a
! real one: a caller that wants specfem's own rule calls gf_default_t0
! first and passes the result. Only the two boundaries with a human user --
! `xgf3d --t0` left off, and a negative t0_req through the C ABI -- still
! carry a sentinel, and each resolves it before calling here.
!
! The database's half duration is a per-station attribute; it is T_min/10
! by construction and therefore the same for every station of one mesh,
! and a database where it is not was assembled from two runs.

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  double precision, intent(in) :: t0_req
  type(t_gf_taxis), intent(out) :: tax
  type(t_gf_stf), intent(out) :: stf
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: hdur_db,t0,dt_sub
  integer :: ista

  if (.not. db%is_open) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_plan: database is not open')
    return
  endif
  if (db%nstations < 1) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_plan: the database holds no stations')
    return
  endif

  hdur_db = db%stations(1)%hdur
  do ista = 2,db%nstations
    if (db%stations(ista)%hdur /= hdur_db) then
      call gf_set_error(ierr,GF_ERR_MISMATCH, &
        'stations '//trim(db%stations(1)%id)//' and '//trim(db%stations(ista)%id)// &
        ' were built with different half durations')
      return
    endif
  enddo

  ! see gf_locate_source: the per-process globals must be this handle's
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  ! t0_req and hdur both reach the kernel widths and the padding count; a
  ! NaN there produces an array bound, not a NaN, so it is screened here
  if (.not. (gf_is_finite(t0_req) .and. gf_is_finite(src%hdur))) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_plan: t0 or the source half duration is not finite')
    return
  endif

  if (t0_req < 0.d0) then
    call gf_set_error(ierr,GF_ERR_ARG, &
      'gf_seis_plan: t0_req must be a resolved start time; call gf_default_t0 for specfem''s rule')
    return
  endif
  t0 = t0_req

  dt_sub = db%dt*dble(db%subsample_step)

  call gf_stf_plan(src%source_type,src%force_stf,src%hdur,hdur_db,dt_sub,GF_STF_TRUNC,stf,ierr)
  if (ierr /= GF_OK) return

  call gf_taxis_plan(db%nt_subsampled,db%dt,db%subsample_step,db%t0,t0,tax,ierr)

  end subroutine gf_seis_plan

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_geometry(db,src,loc,kind,geom,ierr)

! everything about the source's position that does not depend on the station
!
! The three extraction routines each built their own copy of this, in the
! same order, from the same inputs. `kind` selects how much is needed:
! every kind gives the interpolation weights, and the force direction or
! the strain weights and rotated moment tensor; 2 adds the
! second-derivative tables and the geographic Jacobian. Last, from all of
! that, the weight vectors the extraction contracts with (geom%w, wscale,
! wr): the seismogram's, and for a moment tensor at kind 1 and 2 its
! partials'.
!
! `dw` comes from gf_interp_weights_deriv (lagrange_any, hand-unrolled for
! NGLL = 5 with a fixed association order, lagrange_poly.f90:67-81) and `ddw`
! from gf_interp_weights_deriv2 (lagrange_any_2nd, a generic loop
! accumulating in a different order, :245). The two are kept in separate
! variables rather than sharing one table.
!
! Measured, not assumed: building dw from deriv2's tables instead leaves
! every reference output bitwise unchanged on both examples, so the two
! routines do agree to the last bit there. The separation is kept anyway
! because nothing guarantees that for every xi, and because the code this
! replaces got the same effect by overwriting hxi/hpxi in place *after* dw
! had been built -- correct, but resting on the order of two statements
! twenty lines apart.

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_location), intent(in) :: loc
  integer, intent(in) :: kind
  type(t_gf_seis_geom), intent(out) :: geom
  integer, intent(out) :: ierr

  ! local parameters
  double precision, dimension(NGLLX) :: hpxi
  double precision, dimension(NGLLY) :: hpeta
  double precision, dimension(NGLLZ) :: hpgam
  ! the deriv2 tables, deliberately separate from geom%hxi -- see above
  double precision, dimension(NGLLX) :: hxi2,hpxi2,hppxi
  double precision, dimension(NGLLY) :: heta2,hpeta2,hppeta
  double precision, dimension(NGLLZ) :: hgam2,hpgam2,hppgam
  ! the angles gf_moment takes for globe's rotation and ignores here: a
  ! Cartesian moment tensor does not turn with the source
  double precision, parameter :: NO_ANGLE = 0.d0
  integer :: iw,nw,ier

  geom%want_loc = (kind == 2)

  call gf_interp_weights_deriv(loc%xi,loc%eta,loc%gamma, &
                               geom%hxi,hpxi,geom%heta,hpeta,geom%hgam,hpgam)

  if (src%source_type == GF_SRC_FORCE) then
    call gf_force_direction(src,loc%nu,geom%fhat,ierr)
    if (ierr /= GF_OK) return
  else
    call gf_strain_dweights(geom%hxi,hpxi,geom%heta,hpeta,geom%hgam,hpgam,loc%jinv,geom%dw)
    call gf_rotate_moment_tensor(NO_ANGLE,NO_ANGLE,src%moment_tensor,geom%m_cart)
  endif

  if (geom%want_loc) then
    ! the differentiated weight table, the moment tensor map's derivative
    ! (zero) and the source position map's, once: none depends on the station
    call gf_interp_weights_deriv2(loc%xi,loc%eta,loc%gamma,hxi2,hpxi2,hppxi,heta2,hpeta2,hppeta, &
                                  hgam2,hpgam2,hppgam)
    call gf_strain_ddweights(hxi2,hpxi2,hppxi,heta2,hpeta2,hppeta,hgam2,hpgam2,hppgam, &
                             loc%jinv,loc%djinv,geom%ddw)

    call gf_rotate_moment_tensor_deriv(NO_ANGLE,NO_ANGLE,src%moment_tensor, &
                                       geom%dm_dtheta,geom%dm_dphi)

    call gf_source_jacobian(db%suppress_utm,db%use_z,src%latitude,src%longitude,src%depth, &
                            loc%grad_h,geom%dxds,ierr)
    if (ierr /= GF_OK) return
  endif

  !--- the weights: what the above does to a block, as vectors ---------------

  nw = 1
  if (kind >= 1 .and. src%source_type == GF_SRC_CMT) nw = 1 + GF_NW_MT
  if (geom%want_loc .and. src%source_type == GF_SRC_CMT) nw = GF_NW_MAX
  allocate(geom%w(GF_NCOMP,NGLLX,NGLLY,NGLLZ,nw), &
           geom%wr(GF_NCOMP*GF_NCOMP*NGLLX*NGLLY*NGLLZ,nw),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the weight vectors')
    return
  endif

  if (src%source_type == GF_SRC_FORCE) then
    call gf_weights_force(geom%hxi,geom%heta,geom%hgam,geom%fhat,geom%w(:,:,:,:,1))
  else
    call gf_weights_moment(geom%dw,geom%m_cart,geom%w(:,:,:,:,1))
  endif
  geom%wscale(1) = 1.d0
  geom%nw = 1

  ! the partials: a moment tensor only, as gf_seis requires
  if (kind >= 1 .and. src%source_type == GF_SRC_CMT) then
    call gf_weights_mt(geom%dw,NO_ANGLE,NO_ANGLE,geom%w(:,:,:,:,2:1+GF_NW_MT))
    geom%wscale(2:1+GF_NW_MT) = 1.d0/src%scale_moment
    geom%nw = 1 + GF_NW_MT
    if (geom%want_loc) then
      call gf_weights_loc(geom%dw,geom%ddw,geom%m_cart,geom%dm_dtheta,geom%dm_dphi, &
                          geom%dtheta_dlat,geom%dphi_dlon,loc%jinv,geom%dxds, &
                          geom%w(:,:,:,:,2+GF_NW_MT:GF_NW_MAX))
      geom%wscale(2+GF_NW_MT:GF_NW_MAX) = 1.d0
      geom%nw = GF_NW_MAX
    endif
  endif

  do iw = 1,geom%nw
    call gf_weights_replicate(geom%w(:,:,:,:,iw),geom%wr(:,iw))
  enddo

  ierr = GF_OK

  end subroutine gf_seis_geometry

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_work_init(db,tax,stf,kind,swork,ierr)

! the buffers one extraction needs, sized from the plan

  use constants, only: CUSTOM_REAL,NGLLX,NGLLY,NGLLZ

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_taxis), intent(in) :: tax
  type(t_gf_stf), intent(in) :: stf
  integer, intent(in) :: kind
  type(t_gf_seis_work), intent(inout) :: swork
  integer, intent(out) :: ierr

  ! local parameters
  integer :: ier,nt_db,nt,nw

  call gf_seis_work_free(swork)

  nt_db = db%nt_subsampled
  nt = tax%nt

  ! a handle that keeps elements hands out its own copy instead
  if (.not. gf_cache_enabled(db)) then
    allocate(swork%displ(GF_NCOMP,GF_NCOMP,NGLLX,NGLLY,NGLLZ,nt_db),stat=ier)
    if (ier /= 0) then
      call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the element displacement buffer')
      return
    endif
  endif

  ! the contracted traces: the seismogram's, and one per partial column,
  ! as many as gf_seis_geometry builds for this kind (gf_seis refuses a
  ! force source with kind > 0, so kind decides it)
  nw = 1
  if (kind >= 1) nw = nw + GF_NW_MT
  if (kind == 2) nw = nw + GF_NW_LOC
  allocate(swork%x(nt_db,GF_NCOMP,nw),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the contracted trace buffer')
    return
  endif

  if (kind == 2) then
    allocate(swork%dp10(nt),stat=ier)
    if (ier /= 0) then
      call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the centroid-time partial buffer')
      return
    endif
  endif

  call gf_stf_work_init(stf,tax,swork%stfw,ierr)
  if (ierr /= GF_OK) return

  ! the database's own axis, for the onset check: gf_stf_work_init leaves it
  ! to the caller (gf_stf.F90), and here, with the database in hand, every
  ! extraction's buffers get it in the one place
  call gf_time_axis(db,nt_db,swork%stfw%tdb)

  end subroutine gf_seis_work_init

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_work_free(swork)

! releases the buffers; safe on an object that was never initialised

  implicit none

  type(t_gf_seis_work), intent(inout) :: swork

  if (allocated(swork%displ)) deallocate(swork%displ)
  if (allocated(swork%x)) deallocate(swork%x)
  if (allocated(swork%dp10)) deallocate(swork%dp10)
  call gf_stf_work_free(swork%stfw)

  end subroutine gf_seis_work_free

!
!-------------------------------------------------------------------------------------------------
!

  double precision function gf_seis_station_scale(db,src,ista)

! the amplitude factor of station ista's traces: what gf_seis_station
! multiplies the contracted field by, before the source time function
!
! Two derivations, two statements: see the amplitude section of the module
! header. They are not one expression because they are not one idea. The
! station's factor_force_source must not be 0 (gf_seis refuses that).

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  integer, intent(in) :: ista

  if (src%source_type == GF_SRC_FORCE) then
    gf_seis_station_scale = src%factor_force_source / db%stations(ista)%factor_force_source
  else
    gf_seis_station_scale = 1.d0 / db%stations(ista)%factor_force_source
  endif

  end function gf_seis_station_scale

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_weights(db,src,loc,kind,ncol,w,wcols,colscale,ierr)

! the weights that make gf_seis's traces from an element block
!
! For station ista, force component a and database sample t, with u the
! station's block (gf_read_element_displ) seen as u(a,m,t), m = 1..375:
!
!   seismogram      STF[ sta * SUM_m u(a,m,t) w(m) ]
!   partial col     STF[ sta * colscale(col) * SUM_m u(a,m,t) wcols(m,col) ]
!
! sta = gf_seis_station_scale(db,src,ista), and STF[.] is gf_stf_convert
! with the plan gf_seis used. The columns are gf_seis's partial slots
! 1..ncol: kind 0 none (ncol = 0), kind 1 the six moment-tensor ones
! (ncol = 6), kind 2 those and latitude, longitude, depth (ncol = 9). The
! centroid-time partial is not a weight: it is a shift of the trace.
! colscale is 1/scale_moment for the moment-tensor columns and 1 for the
! position ones, and gf_seis applies it the same way, as sta*colscale. It
! is kept apart from the
! weights so that the moment-tensor column of a unit tensor and that
! tensor's seismogram weight are one routine's output on one input.
!
! These are the very vectors gf_seis contracts with (gf_seis_geometry
! builds them for both); gf_seis's own contraction (gf_weights_contract)
! sums in a fixed lane order that a caller's need not reproduce. A force
! source has kind 0 only.

  use constants, only: NGLLX,NGLLY,NGLLZ

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_location), intent(in) :: loc
  integer, intent(in) :: kind,ncol
  double precision, dimension(GF_NCOMP,NGLLX,NGLLY,NGLLZ), intent(out) :: w
  double precision, dimension(GF_NCOMP,NGLLX,NGLLY,NGLLZ,ncol), intent(out) :: wcols
  double precision, dimension(ncol), intent(out) :: colscale
  integer, intent(out) :: ierr

  ! local parameters
  type(t_gf_seis_geom) :: geom
  integer :: ncol_want

  w(:,:,:,:) = 0.d0
  wcols(:,:,:,:,:) = 0.d0
  colscale(:) = 0.d0

  if (.not. db%is_open) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_weights: database is not open')
    return
  endif
  if (loc%ielem < 1) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_weights: the source has not been located')
    return
  endif
  if (src%source_type /= GF_SRC_FORCE .and. src%source_type /= GF_SRC_CMT) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_weights: the source has no type set')
    return
  endif
  select case (kind)
  case (0) ; ncol_want = 0
  case (1) ; ncol_want = GF_NW_MT
  case (2) ; ncol_want = GF_NW_MT + GF_NW_LOC
  case default
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_weights: kind must be 0, 1 or 2')
    return
  end select
  if (ncol /= ncol_want) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_weights: ncol does not match kind')
    return
  endif
  if (kind > 0) then
    if (src%source_type /= GF_SRC_CMT) then
      call gf_set_error(ierr,GF_ERR_ARG, &
        'gf_seis_weights: partial derivatives are defined for a moment-tensor source only')
      return
    endif
    if (src%scale_moment <= 0.d0) then
      call gf_set_error(ierr,GF_ERR_ARG,'gf_seis_weights: the source carries no moment scale')
      return
    endif
  endif
  ! see gf_locate_source: the per-process globals must be this handle's.
  ! kind 2 projects through them (gf_source_jacobian), and a locate or open
  ! on another handle since may have left that one's there.
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  call gf_seis_geometry(db,src,loc,kind,geom,ierr)
  if (ierr /= GF_OK) return

  ! the weights gf_seis contracts with, as it builds them
  w(:,:,:,:) = geom%w(:,:,:,:,1)
  if (ncol > 0) then
    wcols(:,:,:,:,1:ncol) = geom%w(:,:,:,:,2:1+ncol)
    colscale(1:ncol) = geom%wscale(2:1+ncol)
  endif

  ierr = GF_OK

  end subroutine gf_seis_weights

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_station(db,src,tax,stf,geom,kind,ista,displ,swork, &
                             seis,ndp,dp,onset,ierr)

! one station's traces, from that station's element block `displ`
!
! Contract the block with the extraction's weight vectors, scale, convert:
! the seismogram, then -- when partials are wanted -- each partial column,
! the centroid-time partial coming from the seismogram's own padded trace.
! The caller has the block, read or cached, and has built `geom`, weights
! included; everything here depends on the station.
!
! `seis`, `dp` and `onset` are intent(inout): onset(ista) accumulates the
! worst component with max(), and the zeroing belongs to gf_seis, which owns
! the whole array.

  use constants, only: CUSTOM_REAL,NGLLX,NGLLY,NGLLZ

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_taxis), intent(in) :: tax
  type(t_gf_stf), intent(in) :: stf
  type(t_gf_seis_geom), intent(in) :: geom
  integer, intent(in) :: kind,ista,ndp
  real(kind=CUSTOM_REAL), dimension(GF_NCOMP,GF_NCOMP,NGLLX,NGLLY,NGLLZ,db%nt_subsampled), &
    intent(in) :: displ
  type(t_gf_seis_work), intent(inout) :: swork
  double precision, dimension(db%nstations,GF_NCOMP,tax%nt), intent(inout) :: seis
  double precision, dimension(ndp,db%nstations,GF_NCOMP,tax%nt), intent(inout) :: dp
  double precision, dimension(db%nstations), intent(inout) :: onset
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: scale_amp,sc,ratio,wsum_raw
  integer :: it,icomp,iw,nt_db,nt,nbefore

  nt_db = db%nt_subsampled
  nt = tax%nt

  !--- the block against every weight vector, once ---------------------------

  call gf_weights_contract(displ,nt_db,geom%wr,geom%nw,swork%x)

  ! factor_force_source /= 0 for every station: gf_seis checks it before
  ! any station runs, so that no station's error is raised from inside its
  ! threaded loop.
  scale_amp = gf_seis_station_scale(db,src,ista)

  !--- the seismogram, component by component ----------------------------

  do icomp = 1,GF_NCOMP

    do it = 1,nt_db
      swork%stfw%trace(it) = scale_amp * swork%x(it,icomp,1)
    enddo

    call gf_stf_onset(swork%stfw%trace,nt_db,swork%stfw%tdb,stf%hdur_db,ratio,nbefore)
    onset(ista) = max(onset(ista),ratio)

    ! extend, then convert: the kernel reaches into the padded region. For a
    ! moment tensor this is also the Gaussian -> Heaviside step.
    call gf_stf_convert(stf,tax,swork%stfw,ierr)
    if (ierr /= GF_OK) return

    do it = 1,nt
      seis(ista,icomp,it) = swork%stfw%y(it)
    enddo

    !--- the centroid-time partial, from the same padded trace -----------

    if (kind == 2) then
      call gf_partials_time(swork%stfw%xpad,nt,tax%dt_sub,stf,swork%dp10,wsum_raw,ierr)
      if (ierr /= GF_OK) return
      do it = 1,nt
        dp(GF_DP_TIM,ista,icomp,it) = swork%dp10(it)
      enddo
    endif

  enddo

  !--- the moment-tensor and position partials, column by column -----------

  ! weight iw is partial slot iw-1 (GF_DP_MRR .. GF_DP_DEP); each is
  ! converted exactly as the seismogram is, with its own scale
  do iw = 2,geom%nw
    sc = scale_amp * geom%wscale(iw)
    do icomp = 1,GF_NCOMP
      do it = 1,nt_db
        swork%stfw%trace(it) = sc * swork%x(it,icomp,iw)
      enddo
      call gf_stf_convert(stf,tax,swork%stfw,ierr)
      if (ierr /= GF_OK) return
      do it = 1,nt
        dp(iw-1,ista,icomp,it) = swork%stfw%y(it)
      enddo
    enddo
  enddo

  ierr = GF_OK

  end subroutine gf_seis_station

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis(db,src,loc,tax,stf,kind,ndp,seis,dp,t,onset,ierr)

! seismograms, and optionally their partial derivatives, for either kind of
! source on a planned axis
!
!   kind = 0   seismograms only; ndp = 0 and dp is a zero-sized array
!        = 1   plus the six moment-tensor partials
!        = 2   plus latitude, longitude, depth and centroid time
!
! `ndp` must be what gf_partials_ndp returns for `kind`; it is the
! first extent of `dp` and is checked rather than inferred, so that a caller
! who sized its array from the wrong kind is told rather than silently given
! the wrong slots.
!
! `seis` is (nstations, 3 components N/E/Z, tax%nt) in metres, on the output
! axis `t`. `onset(ista)` is the worst silence-before-the-record ratio over
! the station's three components; see gf_stf_onset.
!
! The element is read once and the stations looped inside it, because the
! per-(element,station) array is the large object here -- 21 MB in the
! shipped global example. Without a cache nothing here holds two of them;
! with one, the handle holds whole elements (gf_open's max_elements). Raw
! displacement is never handed back to a caller either way.

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_location), intent(in) :: loc
  type(t_gf_taxis), intent(in) :: tax
  type(t_gf_stf), intent(in) :: stf
  integer, intent(in) :: kind,ndp
  double precision, dimension(db%nstations,GF_NCOMP,tax%nt), intent(out) :: seis
  double precision, dimension(ndp,db%nstations,GF_NCOMP,tax%nt), intent(out) :: dp
  double precision, dimension(tax%nt), intent(out) :: t
  double precision, dimension(db%nstations), intent(out) :: onset
  integer, intent(out) :: ierr

  ! local parameters
  type(t_gf_seis_geom) :: geom
  type(t_gf_seis_work) :: swork
  integer :: ista,nt,ndp_want,ier,islot

  seis(:,:,:) = 0.d0
  dp(:,:,:,:) = 0.d0
  onset(:) = 0.d0

  !--- what this request must satisfy -------------------------------------

  if (.not. db%is_open) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: database is not open')
    return
  endif
  if (loc%ielem < 1) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: the source has not been located')
    return
  endif
  if (db%nstations < 1) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: the database holds no stations')
    return
  endif
  if (src%source_type /= GF_SRC_FORCE .and. src%source_type /= GF_SRC_CMT) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: the source has no type set')
    return
  endif
  if (tax%nt_db /= db%nt_subsampled .or. tax%nt < tax%nt_db) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: the time axis was not planned for this database')
    return
  endif

  ! the kind, and the array size it implies
  call gf_partials_ndp(kind,ndp_want,ierr)
  if (ierr /= GF_OK) return
  if (ndp /= ndp_want) then
    call gf_set_error(ierr,GF_ERR_ARG, &
      'gf_seis: dp is not sized for this kind of partial; ask gf_partials_ndp for the count')
    return
  endif

  if (kind > 0) then
    if (src%source_type /= GF_SRC_CMT) then
      call gf_set_error(ierr,GF_ERR_ARG, &
        'gf_seis: partial derivatives are defined for a moment-tensor source only')
      return
    endif
    if (src%scale_moment <= 0.d0) then
      call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: the source carries no moment scale')
      return
    endif
  endif

  ! a force source plans a Gaussian; only the moment-tensor route integrates
  if (src%source_type == GF_SRC_CMT .and. stf%kind_stf /= GF_STF_HEAVI) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_seis: the plan is not a Heaviside conversion')
    return
  endif

  ! as in gf_seis_weights: kind 2 projects through the per-process globals
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  ! every station's amplitude factor, before any station runs
  do ista = 1,db%nstations
    if (db%stations(ista)%factor_force_source == 0.d0) then
      call gf_set_error(ierr,GF_ERR_ARG, &
        'station '//trim(db%stations(ista)%id)//' has factor_force_source = 0')
      return
    endif
  enddo

  !--- everything that does not depend on the station ---------------------

  nt = tax%nt

  call gf_taxis_times(tax,nt,t)

  call gf_seis_geometry(db,src,loc,kind,geom,ierr)
  if (ierr /= GF_OK) return

  !--- and the stations ----------------------------------------------------

  ! Both routes run gf_seis_station on the same bytes. A handle that keeps
  ! elements has every station's block in one slot, found or filled here,
  ! and its stations run over threads; otherwise each station's block is
  ! read in turn into swork%displ, serially.
  if (gf_cache_enabled(db)) then
    call gf_element_block(db,loc%ielem,islot,ierr)
    if (ierr /= GF_OK) return
    call gf_seis_stations_cached(db,src,tax,stf,geom,kind,islot,seis,ndp,dp,onset,ierr)
    return
  endif

  ! the element is loaded from disk: one miss, however many stations
  if (associated(db%cache)) db%cache%misses = db%cache%misses + 1

  call gf_seis_work_init(db,tax,stf,kind,swork,ier)
  if (ier /= GF_OK) then
    ierr = ier
    goto 99
  endif

  do ista = 1,db%nstations
    call gf_read_element_displ(db,loc%ielem,ista,swork%displ,ierr)
    if (ierr /= GF_OK) goto 99
    call gf_seis_station(db,src,tax,stf,geom,kind,ista,swork%displ,swork, &
                         seis,ndp,dp,onset,ierr)
    if (ierr /= GF_OK) goto 99
  enddo

  ierr = GF_OK

99 continue
  call gf_seis_work_free(swork)

  end subroutine gf_seis

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_stations_cached(db,src,tax,stf,geom,kind,islot,seis,ndp,dp,onset,ierr)

! gf_seis's stations, for a handle whose cache slot `islot` holds the element
!
! With every station's block already in memory the stations are
! independent, so they run over OpenMP threads in a library built with
! --enable-openmp (OMP_NUM_THREADS sets how many). Each thread has its own
! work buffers. Each station is one thread's from start to finish, with
! gf_seis_station's own statement order, and writes only seis(ista,:,:),
! dp(:,ista,:,:) and onset(ista): every number is the one a serial loop
! computes, at any thread count.
!
! Nothing may branch out of the threaded loop, so a station's error is kept
! in ierr_sta and the first one, in station order, is returned after it.
! gf_set_error serialises the message it records (gf_par), but the message
! is the last one written, which need not be that station's. On an error the
! other stations are still computed; the outputs are not to be used, as
! after any error. A thread that gets no station fails nothing, even when it
! could not allocate its buffers (its message may then remain in gf_errmsg
! after a call that returns GF_OK, which is not one to read it after).
!
! The route without a cache stays serial in gf_seis: it reads HDF5 for each
! station, and the HDF5 library is not built thread-safe.

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_taxis), intent(in) :: tax
  type(t_gf_stf), intent(in) :: stf
  type(t_gf_seis_geom), intent(in) :: geom
  integer, intent(in) :: kind,islot,ndp
  double precision, dimension(db%nstations,GF_NCOMP,tax%nt), intent(inout) :: seis
  double precision, dimension(ndp,db%nstations,GF_NCOMP,tax%nt), intent(inout) :: dp
  double precision, dimension(db%nstations), intent(inout) :: onset
  integer, intent(out) :: ierr

  ! local parameters
  integer, dimension(db%nstations) :: ierr_sta
  integer :: ista

  ierr_sta(:) = GF_OK

  !$omp parallel default(shared)
  call gf_seis_stations_team(db,src,tax,stf,geom,kind,islot,seis,ndp,dp,onset,ierr_sta)
  !$omp end parallel

  ierr = GF_OK
  do ista = 1,db%nstations
    if (ierr_sta(ista) /= GF_OK) then
      ierr = ierr_sta(ista)
      return
    endif
  enddo

  end subroutine gf_seis_stations_cached

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_seis_stations_team(db,src,tax,stf,geom,kind,islot,seis,ndp,dp,onset,ierr_sta)

! one thread's part of gf_seis_stations_cached: its own work buffers, which
! are local here and so private to the thread, and the stations the
! schedule gives it. Without OpenMP, every station.

  use constants, only: CUSTOM_REAL

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_taxis), intent(in) :: tax
  type(t_gf_stf), intent(in) :: stf
  type(t_gf_seis_geom), intent(in) :: geom
  integer, intent(in) :: kind,islot,ndp
  double precision, dimension(db%nstations,GF_NCOMP,tax%nt), intent(inout) :: seis
  double precision, dimension(ndp,db%nstations,GF_NCOMP,tax%nt), intent(inout) :: dp
  double precision, dimension(db%nstations), intent(inout) :: onset
  integer, dimension(db%nstations), intent(inout) :: ierr_sta

  ! local parameters
  type(t_gf_seis_work) :: work
  real(kind=CUSTOM_REAL), dimension(:,:,:,:,:,:), pointer, contiguous :: displ_sta
  integer :: ista,ier_init

  call gf_seis_work_init(db,tax,stf,kind,work,ier_init)

  ! every thread reaches the loop, also one whose buffers could not be
  ! allocated: a worksharing loop must be met by the whole team
  !$OMP DO schedule(dynamic)
  do ista = 1,db%nstations
    if (ier_init /= GF_OK) then
      ierr_sta(ista) = ier_init
    else
      displ_sta => db%cache%slot(islot)%displ(:,:,:,:,:,:,ista)
      call gf_seis_station(db,src,tax,stf,geom,kind,ista,displ_sta,work, &
                           seis,ndp,dp,onset,ierr_sta(ista))
    endif
  enddo
  !$OMP ENDDO

  call gf_seis_work_free(work)

  end subroutine gf_seis_stations_team

!
!-------------------------------------------------------------------------------------------------
!

  function gf_channel_name(db,icomp) result(channel)

! the channel name the solver gives component icomp (1 N, 2 E, 3 Z) of a
! trace sampled like the stored ones
!
! The rule of write_channel_name and band_instrument_code
! (write_seismograms.f90), which cannot be linked: their object file brings
! the solver's MPI output routines with it. The band letter follows the
! sampling of what is written. A forward run writes every
! NTSTEP_BETWEEN_OUTPUT_SAMPLE steps and the database every subsample_step,
! so the two can name the same component BXN and MXN.

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(in) :: icomp
  character(len=3) :: channel

  ! local parameters
  double precision :: sampling_rate
  character(len=2) :: bic

  sampling_rate = db%dt * dble(db%subsample_step)

  bic = 'FX'
  if (sampling_rate > 0.001d0)  bic = 'CX'
  if (sampling_rate > 0.004d0)  bic = 'HX'
  if (sampling_rate > 0.0125d0) bic = 'BX'
  if (sampling_rate > 0.1d0)    bic = 'MX'
  if (sampling_rate >= 1.0d0)   bic = 'LX'

  if (db%suppress_utm) then
    channel = bic//GF_COMP_MESH(icomp)
  else
    channel = bic//GF_COMP_UTM(icomp)
  endif

  end function gf_channel_name

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_trace(filename,nt,t,x,ierr)

! one trace in the solver's ASCII format: time and value, list-directed, in
! CUSTOM_REAL (write_output_ASCII_or_binary.f90)

  use constants, only: CUSTOM_REAL

  implicit none

  character(len=*), intent(in) :: filename
  integer, intent(in) :: nt
  double precision, dimension(nt), intent(in) :: t,x
  integer, intent(out) :: ierr

  ! local parameters
  integer :: it,iout,ios

  open(newunit=iout,file=trim(filename),status='replace',action='write',iostat=ios)
  if (ios /= 0) then
    call gf_set_error(ierr,GF_ERR_IO,'could not open for writing: '//trim(filename))
    return
  endif

  do it = 1,nt
    write(iout,*,iostat=ios) real(t(it),kind=CUSTOM_REAL),real(x(it),kind=CUSTOM_REAL)
    if (ios /= 0) exit
  enddo

  if (ios /= 0) then
    close(iout,iostat=ios)
    call gf_set_error(ierr,GF_ERR_IO,'could not write: '//trim(filename))
    return
  endif

  close(iout,iostat=ios)
  if (ios /= 0) then
    call gf_set_error(ierr,GF_ERR_IO,'could not write: '//trim(filename))
    return
  endif

  ierr = GF_OK

  end subroutine gf_write_trace

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_seis(db,tax,seis,t,outdir,ierr)

! writes the seismograms as the solver does: one file NET.STA.CHA.semd per
! trace, displacement in m against time in s

  use constants, only: MAX_STRING_LEN

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_taxis), intent(in) :: tax
  double precision, dimension(db%nstations,GF_NCOMP,tax%nt), intent(in) :: seis
  double precision, dimension(tax%nt), intent(in) :: t
  character(len=*), intent(in) :: outdir
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename
  integer :: ista,icomp
  logical :: exists

  call gf_dir_exists(outdir,exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_ARG,'output directory does not exist: '//trim(outdir))
    return
  endif

  do ista = 1,db%nstations
    do icomp = 1,GF_NCOMP
      filename = trim(outdir)//'/'//trim(db%stations(ista)%id)//'.'//gf_channel_name(db,icomp)//'.semd'
      call gf_write_trace(filename,tax%nt,t,seis(ista,icomp,:),ierr)
      if (ierr /= GF_OK) return
    enddo
  enddo

  ierr = GF_OK

  end subroutine gf_write_seis

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_partials(db,tax,ndp,dp,t,outdir,ierr)

! writes the partial derivatives, one file per trace and parameter:
! NET.STA.CHA.semd.PAR with PAR = Mrr .. tim (GF_DP_NAME), in the format of
! gf_write_seis and the units of GF_DP_UNIT

  use constants, only: MAX_STRING_LEN

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_taxis), intent(in) :: tax
  integer, intent(in) :: ndp
  double precision, dimension(ndp,db%nstations,GF_NCOMP,tax%nt), intent(in) :: dp
  double precision, dimension(tax%nt), intent(in) :: t
  character(len=*), intent(in) :: outdir
  integer, intent(out) :: ierr

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename
  integer :: ista,ip,icomp
  logical :: exists

  if (ndp < 1 .or. ndp > GF_NDP_LOC) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_write_partials: ndp must be between 1 and 10')
    return
  endif

  call gf_dir_exists(outdir,exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_ARG,'output directory does not exist: '//trim(outdir))
    return
  endif

  do ista = 1,db%nstations
    do icomp = 1,GF_NCOMP
      do ip = 1,ndp
        filename = trim(outdir)//'/'//trim(db%stations(ista)%id)//'.'//gf_channel_name(db,icomp) &
                   //'.semd.'//GF_DP_NAME(ip)
        call gf_write_trace(filename,tax%nt,t,dp(ip,ista,icomp,:),ierr)
        if (ierr /= GF_OK) return
      enddo
    enddo
  enddo

  ierr = GF_OK

  end subroutine gf_write_partials

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_dump(db,src,loc,outdir,station_filter,ierr)

! writes the interpolated displacement, before any contraction
!
! This is the honest replacement for what a Fortran-versus-Python differ used
! to provide. The manufactured-solution unit tests pin the *operators* on
! synthetic input; they cannot show that gf_element_io read the real HDF5
! layout in the right index order, nor that the nu convention is right. Both
! are forward-run-only and both fail non-locally at Stage 5. This mode
! answers "which operator is wrong", not "is the answer right" -- a debugging
! instrument, not a second implementation.
!
! Writes <NET>.<STA>.dump.txt with nine columns after the time: g(a,d), with
! a the station force component (N,E,Z) and d the Cartesian displacement
! component (x,y,z), d varying fastest.
!
! For a moment-tensor source it also writes <NET>.<STA>.strain.txt with the
! Voigt strain (6 slots x 3 force components) and the contracted trace
! *before* the source time function conversion -- the two intermediates
! between the raw field and the seismogram, so a disagreement can be
! attributed to the geometric chain, the contraction, or the conversion
! separately.
!
! Everything here is on the database's own axis: these are the stored
! quantities, and the output axis is a property of the seismogram.
!
! `station_filter` of '' dumps every station; 21 MB is read per station, so
! naming one is usually what is wanted.

  use gf_par, only: GF_SRC_CMT

  use constants, only: CUSTOM_REAL,MAX_STRING_LEN,NGLLX,NGLLY,NGLLZ,NDIM

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_location), intent(in) :: loc
  character(len=*), intent(in) :: outdir
  character(len=*), intent(in) :: station_filter
  integer, intent(out) :: ierr

  ! local parameters
  real(kind=CUSTOM_REAL), dimension(:,:,:,:,:,:), allocatable :: displ
  double precision, dimension(:,:,:), allocatable :: g,eps
  double precision, dimension(:,:), allocatable :: pre_stf
  double precision, dimension(:), allocatable :: t
  type(t_gf_seis_geom) :: geom
  character(len=MAX_STRING_LEN) :: filename
  integer :: ista,it,ia,id,iv,iout,ios,ier,nt,nwritten
  logical :: exists,do_strain

  if (.not. db%is_open) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_write_dump: database is not open')
    return
  endif
  if (loc%ielem < 1) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_write_dump: the source has not been located')
    return
  endif

  call gf_dir_exists(outdir,exists)
  if (.not. exists) then
    call gf_set_error(ierr,GF_ERR_ARG,'output directory does not exist: '//trim(outdir))
    return
  endif

  nt = db%nt_subsampled

  do_strain = (src%source_type == GF_SRC_CMT)

  ! the same weights, strain table and rotated moment tensor the seismogram
  ! path uses, from the same routine, so that a disagreement between --dump
  ! and --seis cannot come from the geometry
  call gf_seis_geometry(db,src,loc,0,geom,ierr)
  if (ierr /= GF_OK) return

  allocate(displ(GF_NCOMP,GF_NCOMP,NGLLX,NGLLY,NGLLZ,nt),g(GF_NCOMP,GF_NCOMP,nt), &
           eps(GF_VOIGT,GF_NCOMP,nt),pre_stf(GF_NCOMP,nt),t(nt),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the element displacement buffer')
    return
  endif

  call gf_time_axis(db,nt,t)

  nwritten = 0

  do ista = 1,db%nstations

    if (len_trim(station_filter) > 0) then
      if (trim(db%stations(ista)%id) /= trim(station_filter)) cycle
    endif

    call gf_read_element_displ(db,loc%ielem,ista,displ,ierr)
    if (ierr /= GF_OK) goto 99

    call gf_interp_trace(displ,geom%hxi,geom%heta,geom%hgam,nt,g)

    filename = trim(outdir)//'/'//trim(db%stations(ista)%id)//'.dump.txt'

    open(newunit=iout,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) then
      call gf_set_error(ierr,GF_ERR_IO,'could not open for writing: '//trim(filename))
      goto 99
    endif

    call gf_write_header(db,src,loc,ista,iout)
    write(iout,'(a)') '# interpolated displacement, before the source contraction'
    write(iout,'(a)') '# columns: t[s]  then g(a,d) for a = N,E,Z (force at the station)'
    write(iout,'(a)') '#          and d = x,y,z (Cartesian displacement), d varying fastest'

    do it = 1,nt
      write(iout,'(10es24.16)') t(it),((g(ia,id,it),id = 1,GF_NCOMP),ia = 1,GF_NCOMP)
    enddo

    close(iout)

    !--- the moment-tensor intermediates -------------------------------

    if (do_strain) then

      call gf_strain_trace(displ,geom%dw,nt,eps)

      ! The seismogram path refuses this rather than dividing by zero
      ! (gf_seis); --dump used to divide anyway.
      if (db%stations(ista)%factor_force_source == 0.d0) then
        call gf_set_error(ierr,GF_ERR_ARG, &
          'station '//trim(db%stations(ista)%id)//' has factor_force_source = 0')
        goto 99
      endif

      ! In the seismogram's units, so the dumped trace differs from it by
      ! the source time function conversion -- and by rounding: the
      ! seismogram contracts the block with one weight vector (gf_weights),
      ! this route forms the strain first.
      !
      ! Note this divides where gf_seis_station multiplies by a reciprocal
      ! it formed once: x/f and x*(1/f) differ in the last bit whenever 1/f
      ! is inexact, so the two are not bitwise equal and are not meant to be.
      ! The .strain.txt files are in the reference set, so making them agree
      ! is an output change with its own entry in
      ! allowed_output_changes.md -- not something to tidy in passing.
      do ia = 1,GF_NCOMP
        do it = 1,nt
          call gf_moment_contract(geom%m_cart,eps(:,ia,it),pre_stf(ia,it))
          pre_stf(ia,it) = pre_stf(ia,it) / db%stations(ista)%factor_force_source
        enddo
      enddo

      filename = trim(outdir)//'/'//trim(db%stations(ista)%id)//'.strain.txt'

      open(newunit=iout,file=trim(filename),status='replace',action='write',iostat=ios)
      if (ios /= 0) then
        call gf_set_error(ierr,GF_ERR_IO,'could not open for writing: '//trim(filename))
        goto 99
      endif

      call gf_write_header(db,src,loc,ista,iout)
      write(iout,'(a)') '# Voigt strain of the reciprocal field, and the moment-tensor'
      write(iout,'(a)') '# contraction before the time integration'
      write(iout,'(a)') '# columns: t[s]  then eps(v,a) for a = N,E,Z (force at the station)'
      write(iout,'(a)') '#          and v = xx,yy,zz,xy,xz,yz, v varying fastest (18 columns)'
      write(iout,'(a)') '#          then the pre-integration trace for a = N,E,Z (3 columns)'

      do it = 1,nt
        write(iout,'(22es24.16)') t(it), &
          ((eps(iv,ia,it),iv = 1,GF_VOIGT),ia = 1,GF_NCOMP), &
          (pre_stf(ia,it),ia = 1,GF_NCOMP)
      enddo

      close(iout)

    endif

    nwritten = nwritten + 1

  enddo

  if (nwritten == 0) then
    call gf_set_error(ierr,GF_ERR_ARG,'no station matched: '//trim(station_filter))
    goto 99
  endif

  ierr = GF_OK

99 continue
  if (allocated(displ)) deallocate(displ)
  if (allocated(g)) deallocate(g)
  if (allocated(eps)) deallocate(eps)
  if (allocated(pre_stf)) deallocate(pre_stf)
  if (allocated(t)) deallocate(t)

  end subroutine gf_write_dump

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_write_header(db,src,loc,ista,iout)

! the '#' provenance block of the --dump files
!
! Everything needed to reproduce the trace: which database, which source,
! which element and where in it, and the time axis. The seismogram files
! have no such block: they are the solver's two columns.

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_source), intent(in) :: src
  type(t_gf_location), intent(in) :: loc
  integer, intent(in) :: ista
  integer, intent(in) :: iout

  write(iout,'(a)')  '# xgf3d '//GF3D_VERSION
  write(iout,'(a)')  '# database    : '//trim(db%path)
  write(iout,'(a)')  '# source      : '//trim(src%filename)
  write(iout,'(a,3es24.16)') '# source coordinates      : ', &
                             src%latitude,src%longitude,src%depth
  write(iout,'(a)')  '# element     : '//loc%morton_hex
  write(iout,'(a,3es24.16)') '# xi,eta,gamma            : ',loc%xi,loc%eta,loc%gamma
  write(iout,'(a)')  '# station     : '//trim(db%stations(ista)%id)
  write(iout,'(a,3es24.16)') '# station coordinates     : ', &
                             db%stations(ista)%latitude,db%stations(ista)%longitude, &
                             db%stations(ista)%depth
  write(iout,'(a,2es24.16,i12)') '# t0, dt_sub, nt          : ', &
                             db%t0,db%dt*dble(db%subsample_step),db%nt_subsampled

  end subroutine gf_write_header

  end module gf_seismograms
