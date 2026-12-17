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
!---- Source location against a Green function database.
!----
!---- (latorUTM, longorUTM, depth or z) -> (element, xi, eta, gamma, inverse
!---- Jacobian, nu), reproducing what the solver itself does. The pieces live one level
!---- down in gf_geometry.F90 and gf_shape3D.F90; this module supplies the
!---- database: which elements to try, in what order, and which answer to
!---- accept.
!----
!---- Element search
!---- --------------
!---- Candidates come from a kd-tree over the element centroids, built with
!---- src/shared/search_kdtree.f90 -- the solver's own tree, not a second
!---- implementation. The alternative the format invites, and that
!---- gf_cross_validate.py:find_containing_element takes, is to open every
!---- every element's own coordinates.h5 and read three attributes; that
!---- is 70,000
!---- file opens per source at production scale, which is exactly what
!---- centroids.bin exists to avoid.
!----
!---- kdtree_search is a **singleton**: one tree per process, held in module
!---- variables that the caller also owns. Stage 9 loads this library into a
!---- Python interpreter where two open databases are ordinary, and there
!---- the singleton would silently hand database B's elements to database
!---- A's queries. So the tree records which handle built it and is rebuilt
!---- when a different one asks -- O(n log n), milliseconds, against a 21 MB
!---- element read. Wrong answers become a rebuild.
!----
!---- On `stop`. Nothing in src/gf3d/ may stop, because a stop inside a
!---- shared object kills the interpreter that loaded it, and kdtree_search
!---- has thirty of them. Auditing the ones this module can reach, every one
!---- guards a precondition it is our job to meet:
!----   * kdtree_num_nodes > 0 and kdtree_nodes_location allocated (:163-164)
!----     -- gf_tree_ensure checks nelem before calling kdtree_setup;
!----   * a non-negative search radius (:356,420,462) -- always positive here;
!----   * kdtree_search_index allocated with a matching
!----     kdtree_search_num_nodes (:360-364,466-470) -- allocated from the
!----     count immediately before the get;
!----   * a valid point index (:305,311,381,496) -- follows from a non-empty
!----     tree over a validated element index.
!---- The verbose block at :245-266 is unreachable (be_verbose is .false.).
!---- What remains is allocation failure (:203,221,678), which is a stop we
!---- cannot take away without forking the module.
!----
!---- Which element
!---- -------------
!---- The one whose mapped position is closest to the target, with the
!---- solver's preference for a position inside its element when two are
!---- equally close (find_best_neighbor, locate_point.f90). Not globe's "first
!---- candidate with max(|xi|,|eta|,|gamma|) <= GF_XI_TOL": the Cartesian
!---- Newton search clamps at that same 1.01, so every element, however far
!---- away, would pass that test. A position outside every stored element is
!---- told by its distance instead: one that is left farther than
!---- GF_LOC_TOL element sizes from its target is a hard error, not a
!---- plausible-looking and wrong seismogram at the nearest element's edge.
!----
!---- The candidates are tried by nearest centroid. Past the first GF_NCAND
!---- the search goes on, to GF_NCAND_MAX, only while nothing found is close
!---- enough: in a layer of thin, wide elements the element that holds a
!---- point can have many others' centroids nearer than its own.
!----
!---- Depth
!---- -----
!---- A depth is measured from the free surface above the source, and the
!---- solver's elevation of that surface is stored per element. Which element
!---- depends on z, so z = elevation(x,y) - depth is iterated
!---- (gf_locate_depth); it settles in two or three steps because the
!---- elevation belongs to (x,y) and hardly changes from one element of a
!---- column to the next.
!----

  module gf_locate

  use gf_par, only: t_gfdb,t_gf_location,gf_set_error,gf_is_finite,MAX_STRING_LEN, &
                    GF_OK,GF_ERR_ARG,GF_ERR_ALLOC,GF_ERR_MISMATCH, &
                    GF_ERR_NO_ELEMENT,GF_ERR_GEOMETRY,GF_XI_TOL,GF_NCAND,GF_ANCHOR_TOL

  ! for the module-scope type below; the procedures re-import what they use
  use constants, only: NDIM,NGLLX,NGLLY,NGLLZ

  use gf_shared_params, only: gf_init_shared_params

  use gf_element_io, only: gf_read_element_coords,gf_element_coords

  use gf_geometry, only: gf_source_xy,gf_source_nu,gf_depth_update, &
                         gf_elevation_at,gf_elevation_grad_xy, &
                         gf_gather_anchors,gf_find_local_coords

  use gf_shape3D, only: gf_shape3D_map,gf_shape3D_map_2nd

  implicit none

  private

  public :: gf_locate_source
  public :: gf_locate_release
  public :: gf_check_anchors
  public :: gf_check_anchors_all
  public :: gf_locate_tree_owner
  public :: gf_print_location

  !-----------------------------------------------------------------
  ! kd-tree ownership
  !
  ! kdtree_search keeps its tree in module variables, so these track which
  ! database the live tree describes. Zero `tree_owner` means no tree.
  !
  ! The owner is t_gfdb%open_id, not the path: two handles may be open on
  ! the same directory, and a handle closed and reopened is a different
  ! open. Comparing paths made those indistinguishable, so a close could
  ! take the tree from a handle that was still using it -- or leave a tree
  ! built for a closed handle looking current.
  !-----------------------------------------------------------------

  integer :: tree_owner = 0
  logical :: tree_ready = .false.

  ! representative element size, m, from the centroid cloud;
  ! only used to seed the search radius, which grows if it comes up empty
  double precision :: tree_typical_size = 0.d0

  ! how far, in element sizes, a located position may be from its target
  double precision, parameter :: GF_LOC_TOL = 1.d-3

  ! the most candidates tried when the first GF_NCAND do not hold the point
  integer, parameter :: GF_NCAND_MAX = 160

  ! the most steps of the depth -> z iteration
  integer, parameter :: GF_NITER_DEPTH = 8

  !-----------------------------------------------------------------
  ! the best element found for one mesh position, by gf_locate_xyz
  !-----------------------------------------------------------------

  type :: t_gf_hit
    integer :: ielem = 0                                  ! 0: none
    double precision :: xi = 0.d0,eta = 0.d0,gamma = 0.d0
    double precision, dimension(NDIM) :: xyz = 0.d0
    double precision, dimension(NDIM,NDIM) :: jinv = 0.d0
    double precision :: jacobian = 0.d0
    double precision :: dist = 0.d0                       ! |mapped - target|, m
    double precision :: elem_size = 0.d0                  ! 2 * jacobian**(1/3), m
    logical :: accepted = .false.                         ! dist within GF_LOC_TOL
    double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz_elem = 0.d0
    double precision, dimension(NGLLX,NGLLY,NGLLZ) :: elev_elem = 0.d0
  end type t_gf_hit

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_tree_ensure(db,ierr)

! makes sure the live kd-tree describes this database
!
! kdtree_nodes_index is filled with the identity. That is not cosmetic:
! kdtree_find_nearest_neighbor returns kdtree_nodes_index(ipoint) (:308)
! while the radius searches return the raw ipoint (:1114), so the two APIs
! only agree when the mapping is the identity. Keeping it that way lets both
! be used interchangeably below.

  use kdtree_search, only: kdtree_setup,kdtree_num_nodes, &
                           kdtree_nodes_location,kdtree_nodes_index

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(out) :: ierr

  ! local parameters
  integer :: i,ier
  double precision, dimension(3) :: cmin,cmax,ext
  double precision :: diag

  if (tree_ready) then
    if (tree_owner == db%open_id .and. db%open_id /= 0) then
      ierr = GF_OK
      return
    endif
  endif

  call gf_locate_release()

  ! kdtree_setup stops on an empty tree (search_kdtree.f90:163)
  if (db%nelem < 1) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_tree_ensure: database has no elements')
    return
  endif
  if (.not. allocated(db%centroid)) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_tree_ensure: database has no element centroids')
    return
  endif

  allocate(kdtree_nodes_location(3,db%nelem),kdtree_nodes_index(db%nelem),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the element kd-tree')
    return
  endif

  kdtree_num_nodes = db%nelem
  do i = 1,db%nelem
    kdtree_nodes_location(1,i) = db%centroid(1,i)
    kdtree_nodes_location(2,i) = db%centroid(2,i)
    kdtree_nodes_location(3,i) = db%centroid(3,i)
    kdtree_nodes_index(i) = i
  enddo

  call kdtree_setup()

  ! a representative element size, used only to seed the search radius.
  ! The bounding-box form is deliberately crude but never degenerate: a
  ! database that is one element thick still gives a sane number, which
  ! volume**(1/3) would not.
  do i = 1,3
    cmin(i) = minval(kdtree_nodes_location(i,1:db%nelem))
    cmax(i) = maxval(kdtree_nodes_location(i,1:db%nelem))
    ext(i) = cmax(i) - cmin(i)
  enddo
  diag = sqrt(ext(1)*ext(1) + ext(2)*ext(2) + ext(3)*ext(3))
  tree_typical_size = diag / max(1.d0,dble(db%nelem)**(1.d0/3.d0))
  if (tree_typical_size <= 0.d0) tree_typical_size = 1.d-3

  tree_owner = db%open_id
  tree_ready = .true.

  ierr = GF_OK

  end subroutine gf_tree_ensure

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_locate_release()

! frees the kd-tree
!
! kdtree_delete() only walks the nodes; the two location/index arrays are
! the caller's, as setup_sources_receivers.f90:94 shows, so they are freed
! here too.
!
! Callers: gf3d_main before exit, and Stage 9's binding from its destructor.
! gf_close does *not* call this -- gf_locate depends on gf_database, so the
! reverse dependency would be circular. Leaving a tree behind is harmless:
! the next gf_tree_ensure for a different path rebuilds it.

  use kdtree_search, only: kdtree_delete,kdtree_num_nodes, &
                           kdtree_nodes_location,kdtree_nodes_index, &
                           kdtree_search_index,kdtree_search_num_nodes

  implicit none

  if (tree_ready) call kdtree_delete()

  if (allocated(kdtree_nodes_location)) deallocate(kdtree_nodes_location)
  if (allocated(kdtree_nodes_index)) deallocate(kdtree_nodes_index)
  if (allocated(kdtree_search_index)) deallocate(kdtree_search_index)

  kdtree_num_nodes = 0
  kdtree_search_num_nodes = 0

  tree_owner = 0
  tree_ready = .false.
  tree_typical_size = 0.d0

  end subroutine gf_locate_release

!
!-------------------------------------------------------------------------------------------------
!

  integer function gf_locate_tree_owner()

! the open_id the live kd-tree was built for, or zero when there is no tree

  implicit none

  gf_locate_tree_owner = 0
  if (tree_ready) gf_locate_tree_owner = tree_owner

  end function gf_locate_tree_owner

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_find_candidates(db,xyz,cand,nfound,ierr)

! the GF_NCAND_MAX elements whose centroids are nearest a point, nearest first
!
! Follows the count -> allocate -> get idiom of
! src/tomography/postprocess_sensitivity_kernels/create_cross_section.F90:1544.
! The radius searches are radius searches, not k-nearest, so the radius is
! seeded from the actual nearest-centroid distance and doubled while it comes
! back short.

  use kdtree_search, only: kdtree_find_nearest_neighbor, &
                           kdtree_count_nearest_n_neighbors, &
                           kdtree_get_nearest_n_neighbors, &
                           kdtree_nodes_location, &
                           kdtree_search_index,kdtree_search_num_nodes

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, dimension(3), intent(in) :: xyz
  integer, dimension(GF_NCAND_MAX), intent(out) :: cand
  integer, intent(out) :: nfound
  integer, intent(out) :: ierr

  ! how many times the radius may double before we give up on finding
  ! GF_NCAND_MAX neighbors and work with what we have
  integer, parameter :: NGROW = 6

  ! local parameters
  integer :: n,ngot,nwant,igrow,i,j,ibest,ier,inear
  double precision :: r,dist_min,dx,dy,dz,dbest
  double precision, dimension(:), allocatable :: dist
  integer, dimension(:), allocatable :: idx
  logical, dimension(:), allocatable :: taken

  cand(:) = 0
  nfound = 0

  call gf_tree_ensure(db,ierr)
  if (ierr /= GF_OK) return

  nwant = min(GF_NCAND_MAX,db%nelem)

  ! nearest centroid: gives a length scale without having to guess one
  call kdtree_find_nearest_neighbor(xyz,inear,dist_min)

  r = max(3.d0*dist_min,2.d0*tree_typical_size)
  if (r <= 0.d0) r = tree_typical_size

  n = 0
  do igrow = 1,NGROW
    call kdtree_count_nearest_n_neighbors(xyz,r,n)
    if (n >= nwant) exit
    r = 2.d0*r
  enddo

  if (n < 1) then
    ! the tree is non-empty and the radius has grown 2^NGROW times, so this
    ! means the point is nowhere near the database
    call gf_set_error(ierr,GF_ERR_NO_ELEMENT, &
      'no element centroid found near the requested position')
    return
  endif

  allocate(kdtree_search_index(n),dist(n),idx(n),taken(n),stat=ier)
  if (ier /= 0) then
    call gf_set_error(ierr,GF_ERR_ALLOC,'could not allocate the kd-tree search result')
    return
  endif
  kdtree_search_num_nodes = n

  ngot = n
  call kdtree_get_nearest_n_neighbors(xyz,r,ngot)

  ! kdtree_search_index holds point indices, which are element indices here
  ! because gf_tree_ensure set kdtree_nodes_index to the identity. The module
  ! returns them sorted by *index*, not by distance, so order them properly.
  do i = 1,ngot
    idx(i) = kdtree_search_index(i)
    dx = xyz(1) - kdtree_nodes_location(1,idx(i))
    dy = xyz(2) - kdtree_nodes_location(2,idx(i))
    dz = xyz(3) - kdtree_nodes_location(3,idx(i))
    dist(i) = dx*dx + dy*dy + dz*dz
    taken(i) = .false.
  enddo

  ! selection sort of the first nwant only: ngot is a few hundred at most, so
  ! this needs no more than scratch `taken`
  nfound = 0
  do j = 1,min(nwant,ngot)
    ibest = 0
    dbest = huge(1.d0)
    do i = 1,ngot
      if (taken(i)) cycle
      if (dist(i) < dbest) then
        dbest = dist(i)
        ibest = i
      endif
    enddo
    if (ibest == 0) exit
    taken(ibest) = .true.
    nfound = nfound + 1
    cand(nfound) = idx(ibest)
  enddo

  deallocate(dist,idx,taken)
  if (allocated(kdtree_search_index)) deallocate(kdtree_search_index)
  kdtree_search_num_nodes = 0

  ierr = GF_OK

  end subroutine gf_find_candidates

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_locate_source(db,c1,c2,c3,loc,ierr)

! locates a source position in the database
!
! c1, c2, c3 are the three numbers of a source file, in the conventions of
! the run that wrote the database: latorUTM and longorUTM (degrees, or m when
! SUPPRESS_UTM_PROJECTION is set), and the depth in km below the free
! surface (or z in m when USE_SOURCES_RECEIVERS_Z is set).

  use constants, only: NDIM

  use gf_par, only: NGNOD => GF_NGNOD

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, intent(in) :: c1,c2,c3
  type(t_gf_location), intent(out) :: loc
  integer, intent(out) :: ierr

  ! local parameters
  type(t_gf_hit) :: hit
  double precision, dimension(NDIM) :: xyz_target,xyz,grad_local
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision, dimension(NGNOD) :: xelm,yelm,zelm
  double precision, dimension(2) :: grad_h
  double precision :: elevation,h,jacobian,anchor_err
  integer :: niter

  loc = t_gf_location()

  if (.not. db%is_open) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_locate_source: database is not open')
    return
  endif

  ! utm_geo() below reads per-process globals; this handle's must be the
  ! ones installed
  call gf_init_shared_params(db,ierr)
  if (ierr /= GF_OK) return

  ! A NaN reaching the kd-tree stops the process (search_kdtree.f90), so
  ! the screen belongs here, where the position first becomes a coordinate,
  ! rather than in every route that leads here.
  if (.not. (gf_is_finite(c1) .and. gf_is_finite(c2) .and. gf_is_finite(c3))) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_locate_source: latitude, longitude or depth is not finite')
    return
  endif
  ! and a latitude utm_geo() has no answer for
  if (.not. db%suppress_utm .and. (abs(c1) >= 90.d0 .or. abs(c2) > 360.d0)) then
    call gf_set_error(ierr,GF_ERR_ARG, &
      'gf_locate_source: not a latitude and longitude in degrees, which this database''s UTM projection needs')
    return
  endif

  !--- the element -------------------------------------------------------

  call gf_source_xy(c1,c2,xyz_target(1),xyz_target(2))

  elevation = 0.d0
  niter = 0
  if (db%use_z) then
    xyz_target(3) = c3
    call gf_locate_xyz(db,xyz_target,hit,ierr)
  else
    call gf_locate_depth(db,1000.d0*c3,xyz_target,hit,elevation,niter,ierr)
  endif
  if (ierr /= GF_OK) return

  if (.not. hit%accepted) then
    call gf_outside_error(db,xyz_target,hit,ierr)
    return
  endif

  ! accepted: check the element geometry is the tri-quadratic one this
  ! whole approach assumes, then fill the result
  call gf_check_anchors_xyz(hit%xyz_elem,anchor_err,ierr)
  if (ierr /= GF_OK) return

  if (anchor_err > GF_ANCHOR_TOL*db%length_scale) then
    call gf_set_error(ierr,GF_ERR_MISMATCH, &
      'the 27 anchors do not reproduce the stored GLL coordinates of the located element: ' &
      //trim(gf_ftoa(anchor_err))//' m off')
    return
  endif

  loc%ielem = hit%ielem
  loc%morton_hex = db%morton_hex(hit%ielem)
  loc%xi = hit%xi
  loc%eta = hit%eta
  loc%gamma = hit%gamma
  loc%xyz(:) = hit%xyz(:)
  loc%xyz_target(:) = xyz_target(:)
  loc%jinv(:,:) = hit%jinv(:,:)
  loc%jacobian = hit%jacobian

  ! the derivative of the inverse Jacobian, once, on the accepted element;
  ! its first-order part is the map just made, so jinv above and the one
  ! inside agree bitwise
  call gf_gather_anchors(hit%xyz_elem,xelm,yelm,zelm)
  call gf_shape3D_map_2nd(xelm,yelm,zelm,hit%xi,hit%eta,hit%gamma,xyz,jinv,jacobian,loc%djinv,ierr)
  if (ierr /= GF_OK) return

  call gf_source_nu(loc%nu)

  ! the surface above the source and its slope, which the position partials
  ! need: at fixed depth the source follows the surface
  if (.not. db%use_z) then
    call gf_elevation_at(hit%elev_elem,hit%xi,hit%eta,hit%gamma,h,grad_local)
    call gf_elevation_grad_xy(grad_local,hit%jinv,grad_h)
    loc%elevation = elevation
    loc%grad_h(:) = grad_h(:)
  endif
  loc%niter_depth = niter

  loc%distance_m = hit%dist
  loc%anchor_err = anchor_err

  ierr = GF_OK

  end subroutine gf_locate_source

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_locate_depth(db,depth_m,xyz_target,hit,elevation,niter,ierr)

! the depth -> z iteration: z = elevation(x,y) - depth_m
!
! xyz_target(1:2) is given and xyz_target(3) returned. The elevation is read
! from the element that holds the point, which depends on z, so:
!
!   start   z from the elevation at the centre of the shallowest stored
!           element below which (x,y) lies
!   repeat  locate (x,y,z); interpolate that element's elevation there;
!           z = elevation - depth_m; until z moves less than
!           gf_depth_update's tolerance
!   finish  locate the last z, so that the position returned satisfies
!           z = elevation - depth_m and not only to that tolerance
!
! A step may land outside every stored element: the starting z can be off by
! the surface's slope over half an element, and a source close to the edge of
! the stored volume is then missed although it lies inside. Such a step uses
! the closest element, whose elevation is still that of nearly the same
! (x,y), and only the final position has to be inside. The caller tests
! hit%accepted.

  use constants, only: NDIM

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, intent(in) :: depth_m
  double precision, dimension(NDIM), intent(inout) :: xyz_target
  type(t_gf_hit), intent(out) :: hit
  double precision, intent(out) :: elevation
  integer, intent(out) :: niter
  integer, intent(out) :: ierr

  ! local parameters
  double precision, dimension(NDIM) :: grad_local
  double precision :: z_new
  logical :: converged

  niter = 0

  call gf_start_elevation(db,xyz_target(1),xyz_target(2),elevation,ierr)
  if (ierr /= GF_OK) return
  xyz_target(3) = elevation - depth_m

  converged = .false.
  do while (niter < GF_NITER_DEPTH .and. .not. converged)
    niter = niter + 1

    call gf_locate_xyz(db,xyz_target,hit,ierr)
    if (ierr /= GF_OK) return

    call gf_elevation_at(hit%elev_elem,hit%xi,hit%eta,hit%gamma,elevation,grad_local)

    call gf_depth_update(elevation,depth_m,xyz_target(3),hit%elem_size,z_new,converged,ierr)
    if (ierr /= GF_OK) return
    if (converged .and. z_new == xyz_target(3)) return
    xyz_target(3) = z_new
  enddo

  if (.not. converged) then
    ! a point outside the stored volume has no elevation to converge to, so
    ! that is the more useful thing to say about it
    if (.not. hit%accepted) then
      call gf_outside_error(db,xyz_target,hit,ierr)
    else
      call gf_set_error(ierr,GF_ERR_GEOMETRY, &
        'the depth to z iteration did not converge in '//trim(gf_itoa(GF_NITER_DEPTH))//' steps')
    endif
    return
  endif

  call gf_locate_xyz(db,xyz_target,hit,ierr)

  end subroutine gf_locate_depth

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_start_elevation(db,x,y,elevation,ierr)

! a first guess of the surface elevation above (x,y): the stored one at the
! centre of the shallowest of the elements horizontally nearest to it

  use constants, only: NDIM,NGLLX,NGLLY,NGLLZ

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, intent(in) :: x,y
  double precision, intent(out) :: elevation
  integer, intent(out) :: ierr

  ! the elements of one column have their centres on one vertical only
  ! nearly: how much farther than the nearest still counts, in element sizes
  double precision, parameter :: COLUMN_TOL = 1.d-2

  ! local parameters
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz_elem
  double precision, dimension(NGLLX,NGLLY,NGLLZ) :: elev_elem
  double precision :: d,dmin,cz_max
  integer :: i,ielem

  elevation = 0.d0

  ! for tree_typical_size
  call gf_tree_ensure(db,ierr)
  if (ierr /= GF_OK) return

  dmin = huge(1.d0)
  do i = 1,db%nelem
    d = hypot(db%centroid(1,i) - x,db%centroid(2,i) - y)
    if (d < dmin) dmin = d
  enddo

  ielem = 0
  cz_max = -huge(1.d0)
  do i = 1,db%nelem
    d = hypot(db%centroid(1,i) - x,db%centroid(2,i) - y)
    if (d <= dmin + COLUMN_TOL*tree_typical_size .and. db%centroid(3,i) > cz_max) then
      cz_max = db%centroid(3,i)
      ielem = i
    endif
  enddo

  call gf_element_coords(db,ielem,xyz_elem,elev_elem,ierr)
  if (ierr /= GF_OK) return

  elevation = elev_elem((NGLLX+1)/2,(NGLLY+1)/2,(NGLLZ+1)/2)

  end subroutine gf_start_elevation

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_locate_xyz(db,xyz_target,hit,ierr)

! the stored element closest to a mesh position, and where in it
!
! Closest by the distance between the target and the position the Newton
! search reaches inside the element; see the module header. hit%accepted
! says whether that distance is small enough for the point to be in it.

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM,GAUSSALPHA,GAUSSBETA

  use gf_par, only: NGNOD => GF_NGNOD

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, dimension(NDIM), intent(in) :: xyz_target
  type(t_gf_hit), intent(out) :: hit
  integer, intent(out) :: ierr

  ! the solver's thresholds, m^2 (find_best_neighbor, locate_point.f90)
  double precision, parameter :: TOL_POINT_DISTANCE = 1.d-10
  double precision, parameter :: TOL_RELATIVE_POINT_DISTANCE = 1.d-15

  ! local parameters
  double precision, dimension(NDIM) :: xyz
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision, dimension(NGNOD) :: xelm,yelm,zelm
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz_elem
  double precision, dimension(NGLLX,NGLLY,NGLLZ) :: elev_elem
  double precision, dimension(NGLLX) :: xigll,wxgll
  double precision, dimension(NGLLY) :: yigll,wygll
  double precision, dimension(NGLLZ) :: zigll,wzgll
  integer, dimension(GF_NCAND_MAX) :: cand
  double precision :: xi,eta,gamma,jacobian,d_sq,d_sq_best
  integer :: nfound,icand,ielem,ix0,iy0,iz0
  logical :: inside,inside_best,better

  call gf_find_candidates(db,xyz_target,cand,nfound,ierr)
  if (ierr /= GF_OK) return

  ! GLL abscissae for the initial guess; GAUSSALPHA/GAUSSBETA are 0, i.e.
  ! plain Gauss-Lobatto-Legendre, as in the solver
  call zwgljd(xigll,wxgll,NGLLX,GAUSSALPHA,GAUSSBETA)
  call zwgljd(yigll,wygll,NGLLY,GAUSSALPHA,GAUSSBETA)
  call zwgljd(zigll,wzgll,NGLLZ,GAUSSALPHA,GAUSSBETA)

  d_sq_best = huge(1.d0)
  inside_best = .false.

  do icand = 1,nfound
    if (icand > GF_NCAND .and. hit%accepted) exit

    ielem = cand(icand)

    call gf_element_coords(db,ielem,xyz_elem,elev_elem,ierr)
    if (ierr /= GF_OK) return

    call gf_gather_anchors(xyz_elem,xelm,yelm,zelm)

    call gf_initial_guess(xyz_elem,xyz_target,ix0,iy0,iz0)

    call gf_find_local_coords(xelm,yelm,zelm,xigll,yigll,zigll,xyz_target, &
                              ix0,iy0,iz0,xi,eta,gamma,xyz,jinv,jacobian,ierr)
    ! a degenerate element is a property of that element, not of the
    ! request: try the next candidate rather than failing the whole locate
    if (ierr /= GF_OK) cycle

    inside = (abs(xi) <= 1.d0 .and. abs(eta) <= 1.d0 .and. abs(gamma) <= 1.d0)
    d_sq = (xyz(1)-xyz_target(1))**2 + (xyz(2)-xyz_target(2))**2 + (xyz(3)-xyz_target(3))**2

    ! the solver's choice between two elements
    better = (d_sq < TOL_POINT_DISTANCE .and. inside .and. .not. inside_best)
    if (d_sq < d_sq_best) then
      better = .true.
      if (abs(d_sq - d_sq_best) < TOL_RELATIVE_POINT_DISTANCE .and. .not. inside .and. inside_best) better = .false.
    endif
    if (.not. better) cycle

    d_sq_best = d_sq
    inside_best = inside

    hit%ielem = ielem
    hit%xi = xi
    hit%eta = eta
    hit%gamma = gamma
    hit%xyz(:) = xyz(:)
    hit%jinv(:,:) = jinv(:,:)
    hit%jacobian = jacobian
    hit%dist = sqrt(d_sq)
    hit%elem_size = 2.d0 * abs(jacobian)**(1.d0/3.d0)
    hit%accepted = (hit%dist <= GF_LOC_TOL*hit%elem_size)
    hit%xyz_elem(:,:,:,:) = xyz_elem(:,:,:,:)
    hit%elev_elem(:,:,:) = elev_elem(:,:,:)

    ! strictly inside and on the target: no other element can hold it
    if (d_sq < TOL_POINT_DISTANCE .and. &
        abs(xi) < 1.d0 .and. abs(eta) < 1.d0 .and. abs(gamma) < 1.d0) exit
  enddo

  if (hit%ielem == 0) then
    call gf_set_error(ierr,GF_ERR_NO_ELEMENT, &
      'no database element could be evaluated at this position')
    return
  endif

  ierr = GF_OK

  end subroutine gf_locate_xyz

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_outside_error(db,xyz_target,hit,ierr)

! the error for a position that no stored element holds

  use constants, only: NDIM

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, dimension(NDIM), intent(in) :: xyz_target
  type(t_gf_hit), intent(in) :: hit
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: d,dmin
  integer :: i

  dmin = huge(1.d0)
  do i = 1,db%nelem
    d = sqrt((db%centroid(1,i) - xyz_target(1))**2 + (db%centroid(2,i) - xyz_target(2))**2 &
             + (db%centroid(3,i) - xyz_target(3))**2)
    if (d < dmin) dmin = d
  enddo

  call gf_set_error(ierr,GF_ERR_NO_ELEMENT, &
    'source outside the stored elements: x, y, z = '//trim(gf_ftoa(xyz_target(1)))//', ' &
    //trim(gf_ftoa(xyz_target(2)))//', '//trim(gf_ftoa(xyz_target(3)))//' m is ' &
    //trim(gf_ftoa(hit%dist))//' m from the closest element, ' &
    //trim(gf_ftoa(dmin))//' m from the nearest element centre')

  end subroutine gf_outside_error

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_initial_guess(xyz_elem,xyz_target,ix0,iy0,iz0)

! nearest GLL point of an element, as the Newton starting point
!
! The solver does the same scan over ibool (locate_point.f90); the stored
! element array makes the indirection unnecessary. All points, the faces
! included, as the Cartesian solver does (globe: interior points only).

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM

  implicit none

  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ), intent(in) :: xyz_elem
  double precision, dimension(NDIM), intent(in) :: xyz_target
  integer, intent(out) :: ix0,iy0,iz0

  ! local parameters
  integer :: i,j,k
  double precision :: dx,dy,dz,d_sq,d_min_sq

  ix0 = (NGLLX+1)/2
  iy0 = (NGLLY+1)/2
  iz0 = (NGLLZ+1)/2
  d_min_sq = huge(1.d0)

  do k = 1,NGLLZ
    do j = 1,NGLLY
      do i = 1,NGLLX
        dx = xyz_target(1) - xyz_elem(1,i,j,k)
        dy = xyz_target(2) - xyz_elem(2,i,j,k)
        dz = xyz_target(3) - xyz_elem(3,i,j,k)
        d_sq = dx*dx + dy*dy + dz*dz
        if (d_sq < d_min_sq) then
          d_min_sq = d_sq
          ix0 = i
          iy0 = j
          iz0 = k
        endif
      enddo
    enddo
  enddo

  end subroutine gf_initial_guess

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_anchors(db,ielem,max_err,ierr)

! reconstructs every stored GLL coordinate of an element from its 27 anchors
!
! This is the guard on the library's central geometric premise. The mesh
! builds its GLL points from 8 or 27 control nodes with the shape functions,
! so the stored xyz *is* a tri-quadratic sampled at GLL points and the 27
! anchors must reproduce it. If they do not, the whole anchor route -- the
! coordinate map, the Jacobian, the strain -- is invalid.
!
! It reads the coordinates directly, not through the handle's coordinate
! store: gf_check_anchors_all visits every element once, which would only
! push out what the locate keeps there.
!
! The floor is float32 storage, not arithmetic: see GF_ANCHOR_TOL in
! gf_par.F90. `max_err` is returned rather than compared here so that
! callers can report the measured value, in m; they compare it against
! GF_ANCHOR_TOL * db%length_scale.

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM

  implicit none

  type(t_gfdb), intent(in) :: db
  integer, intent(in) :: ielem
  double precision, intent(out) :: max_err
  integer, intent(out) :: ierr

  ! local parameters
  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ) :: xyz_elem

  max_err = 0.d0

  call gf_read_element_coords(db,ielem,xyz_elem,ierr)
  if (ierr /= GF_OK) return

  call gf_check_anchors_xyz(xyz_elem,max_err,ierr)

  end subroutine gf_check_anchors

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_anchors_xyz(xyz_elem,max_err,ierr)

! gf_check_anchors on coordinates already read
!
! gf_locate_source has the accepted element's coordinates in hand; reading
! them again only to check them would open the same file twice per locate.

  use constants, only: NGLLX,NGLLY,NGLLZ,NDIM,GAUSSALPHA,GAUSSBETA

  use gf_par, only: NGNOD => GF_NGNOD

  implicit none

  double precision, dimension(NDIM,NGLLX,NGLLY,NGLLZ), intent(in) :: xyz_elem
  double precision, intent(out) :: max_err
  integer, intent(out) :: ierr

  ! local parameters
  double precision, dimension(NGNOD) :: xelm,yelm,zelm
  double precision, dimension(NGLLX) :: xigll,wxgll
  double precision, dimension(NGLLY) :: yigll,wygll
  double precision, dimension(NGLLZ) :: zigll,wzgll
  double precision, dimension(NDIM) :: xyz
  double precision, dimension(NDIM,NDIM) :: jinv
  double precision :: jacobian,err
  integer :: i,j,k,idim

  max_err = 0.d0

  call gf_gather_anchors(xyz_elem,xelm,yelm,zelm)

  call zwgljd(xigll,wxgll,NGLLX,GAUSSALPHA,GAUSSBETA)
  call zwgljd(yigll,wygll,NGLLY,GAUSSALPHA,GAUSSBETA)
  call zwgljd(zigll,wzgll,NGLLZ,GAUSSALPHA,GAUSSBETA)

  do k = 1,NGLLZ
    do j = 1,NGLLY
      do i = 1,NGLLX
        call gf_shape3D_map(xelm,yelm,zelm,xigll(i),yigll(j),zigll(k),xyz,jinv,jacobian,ierr)
        if (ierr /= GF_OK) return

        do idim = 1,NDIM
          err = abs(xyz(idim) - xyz_elem(idim,i,j,k))
          if (err > max_err) max_err = err
        enddo
      enddo
    enddo
  enddo

  ierr = GF_OK

  end subroutine gf_check_anchors_xyz

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_check_anchors_all(db,worst_err,ielem_worst,ierr)

! gf_check_anchors over the whole database
!
! Not run at open time: it opens every element's coordinates.h5, which is
! 70,000 file opens at production scale. gf_locate_source checks the element
! it accepted, once; this sweep is the deliberate, explicit form behind
! `xgf3d --check-anchors` and tests/gf3d/test_gf_anchors.f90.

  implicit none

  type(t_gfdb), intent(in) :: db
  double precision, intent(out) :: worst_err
  integer, intent(out) :: ielem_worst
  integer, intent(out) :: ierr

  ! local parameters
  double precision :: err
  integer :: ielem

  worst_err = 0.d0
  ielem_worst = 0

  if (.not. db%is_open) then
    call gf_set_error(ierr,GF_ERR_ARG,'gf_check_anchors_all: database is not open')
    return
  endif

  do ielem = 1,db%nelem
    call gf_check_anchors(db,ielem,err,ierr)
    if (ierr /= GF_OK) return
    if (err > worst_err) then
      worst_err = err
      ielem_worst = ielem
    endif
  enddo

  ierr = GF_OK

  end subroutine gf_check_anchors_all

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_print_location(db,loc,lat,lon,depth_km,iunit)

! reports a located source
!
! The layout follows gf_print_info: 'key = value', one per line, es22.14 for
! doubles, so the output can be diffed against the solver's own
! OUTPUT_FILES/output_solver.txt -- which is the only oracle this step has.
! `lat`, `lon` and `depth_km` are the source file's three numbers, whatever
! they mean in this database (gf_locate_source).

  implicit none

  type(t_gfdb), intent(in) :: db
  type(t_gf_location), intent(in) :: loc
  double precision, intent(in) :: lat,lon,depth_km
  integer, intent(in) :: iunit

  ! local parameters
  integer :: i

  write(iunit,'(a)')         'source location'
  write(iunit,'(a,a)')       '  database             = ',trim(db%path)
  write(iunit,'(a,es22.14)') '  latitude             = ',lat
  write(iunit,'(a,es22.14)') '  longitude            = ',lon
  if (db%use_z) then
    write(iunit,'(a,es22.14)') '  z, m                 = ',depth_km
  else
    write(iunit,'(a,es22.14)') '  depth, km            = ',depth_km
  endif
  write(iunit,'(a)')         ''
  write(iunit,'(a,a)')       '  morton_hex           = ',loc%morton_hex
  write(iunit,'(a,i0,a,i0)') '  element              = ',loc%ielem,' of ',db%nelem
  write(iunit,'(a)')         ''
  write(iunit,'(a,es22.14)') '  xi                   = ',loc%xi
  write(iunit,'(a,es22.14)') '  eta                  = ',loc%eta
  write(iunit,'(a,es22.14)') '  gamma                = ',loc%gamma
  write(iunit,'(a,es22.14)') '  max|xi,eta,gamma|    = ',max(abs(loc%xi),abs(loc%eta),abs(loc%gamma))
  write(iunit,'(a,es22.14)') '  containment tolerance= ',GF_XI_TOL
  write(iunit,'(a)')         ''
  write(iunit,'(a,es22.14)') '  x                    = ',loc%xyz(1)
  write(iunit,'(a,es22.14)') '  y                    = ',loc%xyz(2)
  write(iunit,'(a,es22.14)') '  z                    = ',loc%xyz(3)
  write(iunit,'(a,es22.14)') '  x_target             = ',loc%xyz_target(1)
  write(iunit,'(a,es22.14)') '  y_target             = ',loc%xyz_target(2)
  write(iunit,'(a,es22.14)') '  z_target             = ',loc%xyz_target(3)
  write(iunit,'(a,es22.14)') '  location error, m    = ',loc%distance_m
  write(iunit,'(a)')         ''
  if (.not. db%use_z) then
    write(iunit,'(a,es22.14)') '  surface elevation, m = ',loc%elevation
    write(iunit,'(a,2es22.14)') '  surface slope x, y   = ',loc%grad_h(1),loc%grad_h(2)
    write(iunit,'(a,i0)')      '  depth iterations     = ',loc%niter_depth
    write(iunit,'(a)')         ''
  endif
  do i = 1,3
    select case (i)
    case (1) ; write(iunit,'(a,3es22.14)') '  nu(N,:)              = ',loc%nu(i,1),loc%nu(i,2),loc%nu(i,3)
    case (2) ; write(iunit,'(a,3es22.14)') '  nu(E,:)              = ',loc%nu(i,1),loc%nu(i,2),loc%nu(i,3)
    case (3) ; write(iunit,'(a,3es22.14)') '  nu(Z,:)              = ',loc%nu(i,1),loc%nu(i,2),loc%nu(i,3)
    end select
  enddo
  write(iunit,'(a)')         ''
  write(iunit,'(a,es22.14)') '  jacobian             = ',loc%jacobian
  write(iunit,'(a,es22.14)') '  anchor residual, m   = ',loc%anchor_err

  end subroutine gf_print_location

!
!-------------------------------------------------------------------------------------------------
!

  function gf_itoa(i) result(str)

! integer to string, for error messages

  implicit none

  integer, intent(in) :: i
  character(len=16) :: str

  write(str,'(i0)') i

  end function gf_itoa

!
!-------------------------------------------------------------------------------------------------
!

  function gf_ftoa(x) result(str)

! double to a short string, for error messages

  implicit none

  double precision, intent(in) :: x
  character(len=24) :: str

  write(str,'(f0.6)') x

  end function gf_ftoa

  end module gf_locate
