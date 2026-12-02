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
!---- Green function database: read GF_LOCATIONS, locate containing elements,
!---- and compute the surface elevation of the stored GLL points
!----

  subroutine gf_read_locations()

! Reads DATA/GF_LOCATIONS file on rank 0 and broadcasts to all ranks.
! Each line: latorUTM longorUTM depth_km
! (same order and units as in FORCESOLUTION/CMTSOLUTION; the third column is
!  z in m when USE_SOURCES_RECEIVERS_Z = .true.)
! Lines starting with '#' are comments, empty lines are skipped.

  use constants, only: IMAIN,MAX_STRING_LEN,IIN
  use specfem_par, only: myrank

  use green_function_par, only: gf_nlocations,gf_lat,gf_lon,gf_depth,gf_location_line

  implicit none

  ! local parameters
  integer :: ier,igf,iline
  character(len=MAX_STRING_LEN) :: line
  character(len=MAX_STRING_LEN) :: gf_locations_file
  double precision :: lat,lon,depth_km

  ! counts valid lines and reads coordinates on main process
  gf_locations_file = 'DATA/GF_LOCATIONS'

  if (myrank == 0) then
    ! first pass: count valid lines
    gf_nlocations = 0
    open(unit=IIN,file=trim(gf_locations_file),status='old',action='read',iostat=ier)
    if (ier /= 0) then
      print *, 'Error: GF_DATABASE_ENABLED is .true. but could not open ',trim(gf_locations_file)
      call exit_MPI(myrank,'GF_DATABASE_ENABLED requires a DATA/GF_LOCATIONS file')
    else
      do
        read(IIN,'(a)',iostat=ier) line
        if (ier /= 0) exit
        ! skip comments and blank lines
        line = adjustl(line)
        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') cycle
        gf_nlocations = gf_nlocations + 1
      enddo
      close(IIN)
    endif

    write(IMAIN,*)
    write(IMAIN,*) '********************'
    write(IMAIN,*) ' Green function database: reading GF_LOCATIONS'
    write(IMAIN,*) '********************'
    write(IMAIN,*)
    write(IMAIN,*) 'Number of GF locations: ',gf_nlocations
    call flush_IMAIN()
  endif

  ! broadcast count
  call bcast_all_singlei(gf_nlocations)

  ! error if no locations found
  if (gf_nlocations == 0) then
    if (myrank == 0) print *, 'Error: GF_LOCATIONS file has no valid entries'
    call exit_MPI(myrank,'GF_DATABASE_ENABLED requires at least one location in DATA/GF_LOCATIONS')
  endif

  ! allocate coordinate arrays on all ranks
  allocate(gf_lat(gf_nlocations), &
           gf_lon(gf_nlocations), &
           gf_depth(gf_nlocations), &
           gf_location_line(gf_nlocations),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF location arrays')

  ! second pass: read coordinates on main
  if (myrank == 0) then
    open(unit=IIN,file=trim(gf_locations_file),status='old',action='read',iostat=ier)
    if (ier /= 0) call exit_MPI(myrank,'Error re-opening GF_LOCATIONS file')

    igf = 0
    iline = 0
    do
      read(IIN,'(a)',iostat=ier) line
      if (ier /= 0) exit
      iline = iline + 1
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle

      igf = igf + 1
      read(line,*,iostat=ier) lat, lon, depth_km
      if (ier /= 0) then
        write(IMAIN,*) 'Error parsing GF_LOCATIONS line ',iline,': ',trim(line)
        call exit_MPI(myrank,'Error reading GF_LOCATIONS coordinates')
      endif

      gf_lat(igf) = lat
      gf_lon(igf) = lon
      gf_depth(igf) = depth_km
      gf_location_line(igf) = iline
    enddo
    close(IIN)

    ! print locations
    do igf = 1,gf_nlocations
      write(IMAIN,'(a,i6,a,es16.7,a,es16.7,a,es14.5)') &
        '  Location #',igf, &
        ':  latorUTM=',gf_lat(igf), &
        '  longorUTM=',gf_lon(igf), &
        '  depth=',gf_depth(igf)
    enddo
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! broadcast coordinates to all ranks
  call bcast_all_dp(gf_lat,gf_nlocations)
  call bcast_all_dp(gf_lon,gf_nlocations)
  call bcast_all_dp(gf_depth,gf_nlocations)

  end subroutine gf_read_locations

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_locate_elements()

! Locates which spectral elements contain the GF locations.
!
! Uses the solver's own chain for sources (locate_source.F90):
! get_elevation_and_z_coordinate_all() turns latorUTM/longorUTM/depth into
! mesh x/y/z (UTM projection, surface elevation, USE_SOURCES_RECEIVERS_Z),
! locate_point_in_mesh() finds the element on each rank, and
! locate_MPI_slice() selects the best slice.
!
! A GF location that is not in an elastic element, or whose location error
! exceeds the largest element size, is an error: a stored element that does
! not contain the location is useless.
!
! After locating, builds a unique list of tagged elements per rank using
! O(n) boolean mask deduplication.

  use constants, only: CUSTOM_REAL,NDIM,HUGEVAL,IMAIN,IDOMAIN_ELASTIC,NSOURCES_SUBSET_MAX

  use shared_parameters, only: USE_SOURCES_RECEIVERS_Z

  use specfem_par, only: myrank,NSPEC_AB,NGLOB_AB,ibool,xstore,ystore,zstore

  use green_function_par, only: &
    gf_nlocations,gf_lat,gf_lon,gf_depth,gf_location_line, &
    gf_ispec_selected,gf_islice_selected, &
    gf_nelem_local,gf_local_elements,gf_bbox

  implicit none

  ! local parameters
  integer :: igf,igf_in_this_subset,igf_already_done,ier
  integer :: ngf_SUBSET_current_size
  integer :: ispec_found,idomain_found,ispec,j
  double precision :: xi,eta,gamma,x_new,y_new,z_new,final_distance_squared
  double precision, dimension(NDIM,NDIM) :: nu_found

  ! mesh dimensions
  real(kind=CUSTOM_REAL) :: x_min_glob,x_max_glob,y_min_glob,y_max_glob,z_min_glob,z_max_glob
  real(kind=CUSTOM_REAL) :: elemsize_min_glob,elemsize_max_glob
  real(kind=CUSTOM_REAL) :: distance_min_glob,distance_max_glob
  real(kind=CUSTOM_REAL) :: val_loc,val_glob

  ! target positions
  double precision, allocatable, dimension(:) :: depth_m,utm_x,utm_y,elevation
  double precision, allocatable, dimension(:) :: x_target,y_target,z_target

  ! subset arrays for locate_MPI_slice
  integer, dimension(NSOURCES_SUBSET_MAX) :: ispec_selected_subset,idomain_subset
  double precision, dimension(NSOURCES_SUBSET_MAX) :: xi_subset,eta_subset,gamma_subset
  double precision, dimension(NSOURCES_SUBSET_MAX) :: x_found_subset,y_found_subset,z_found_subset
  double precision, dimension(NSOURCES_SUBSET_MAX) :: final_distance_subset
  double precision, dimension(NDIM,NDIM,NSOURCES_SUBSET_MAX) :: nu_subset

  ! full arrays for MPI gathering
  integer, allocatable, dimension(:) :: idomain
  double precision, allocatable, dimension(:) :: x_found,y_found,z_found
  double precision, allocatable, dimension(:) :: xi_all,eta_all,gamma_all
  double precision, allocatable, dimension(:) :: final_distance
  double precision, allocatable, dimension(:,:,:) :: nu_all

  ! deduplication mask
  logical, allocatable, dimension(:) :: ispec_tagged

  logical, parameter :: POINT_CAN_BE_BURIED = .true.

  ! nothing to do
  if (gf_nlocations == 0) then
    gf_nelem_local = 0
    return
  endif

  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) '********************'
    write(IMAIN,*) ' Green function database: locating elements'
    write(IMAIN,*) '********************'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! typical element size (same call as in locate_source())
  call check_mesh_distances(myrank,NSPEC_AB,NGLOB_AB,ibool,xstore,ystore,zstore, &
                            x_min_glob,x_max_glob,y_min_glob,y_max_glob,z_min_glob,z_max_glob, &
                            elemsize_min_glob,elemsize_max_glob, &
                            distance_min_glob,distance_max_glob)

  ! global mesh bounding box on all ranks (used to normalize element centers for the Morton codes)
  val_loc = minval(xstore); call min_all_all_cr(val_loc,val_glob); gf_bbox(1) = dble(val_glob)
  val_loc = maxval(xstore); call max_all_all_cr(val_loc,val_glob); gf_bbox(2) = dble(val_glob)
  val_loc = minval(ystore); call min_all_all_cr(val_loc,val_glob); gf_bbox(3) = dble(val_glob)
  val_loc = maxval(ystore); call max_all_all_cr(val_loc,val_glob); gf_bbox(4) = dble(val_glob)
  val_loc = minval(zstore); call min_all_all_cr(val_loc,val_glob); gf_bbox(5) = dble(val_glob)
  val_loc = maxval(zstore); call max_all_all_cr(val_loc,val_glob); gf_bbox(6) = dble(val_glob)

  ! allocate result arrays
  allocate(gf_ispec_selected(gf_nlocations), &
           gf_islice_selected(gf_nlocations), &
           idomain(gf_nlocations), &
           x_found(gf_nlocations),y_found(gf_nlocations),z_found(gf_nlocations), &
           xi_all(gf_nlocations), &
           eta_all(gf_nlocations), &
           gamma_all(gf_nlocations), &
           nu_all(NDIM,NDIM,gf_nlocations), &
           final_distance(gf_nlocations), &
           depth_m(gf_nlocations),utm_x(gf_nlocations),utm_y(gf_nlocations),elevation(gf_nlocations), &
           x_target(gf_nlocations),y_target(gf_nlocations),z_target(gf_nlocations),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF element location arrays')

  gf_ispec_selected(:) = 0
  gf_islice_selected(:) = -1
  idomain(:) = 0
  x_found(:) = 0.d0; y_found(:) = 0.d0; z_found(:) = 0.d0
  xi_all(:) = 0.d0
  eta_all(:) = 0.d0
  gamma_all(:) = 0.d0
  nu_all(:,:,:) = 0.d0
  final_distance(:) = HUGEVAL
  utm_x(:) = 0.d0; utm_y(:) = 0.d0; elevation(:) = 0.d0
  x_target(:) = 0.d0; y_target(:) = 0.d0; z_target(:) = 0.d0

  ! third column: depth in km, or z in m with USE_SOURCES_RECEIVERS_Z (as for sources)
  if (USE_SOURCES_RECEIVERS_Z) then
    depth_m(:) = gf_depth(:)
  else
    depth_m(:) = gf_depth(:) * 1000.d0
  endif

  ! mesh x/y/z of all GF locations (collective)
  ! note: the routine takes longitude (or UTM x) first, then latitude (or UTM y)
  call get_elevation_and_z_coordinate_all(gf_nlocations,gf_lon,gf_lat,depth_m,utm_x,utm_y,elevation, &
                                          x_target,y_target,z_target)

  ! loop over subsets (same pattern as locate_source)
  do igf_already_done = 0, gf_nlocations, NSOURCES_SUBSET_MAX

    ngf_SUBSET_current_size = min(NSOURCES_SUBSET_MAX, gf_nlocations - igf_already_done)
    if (ngf_SUBSET_current_size <= 0) exit

    ! locate points in this subset
    do igf_in_this_subset = 1, ngf_SUBSET_current_size
      igf = igf_in_this_subset + igf_already_done

      call locate_point_in_mesh(x_target(igf), y_target(igf), z_target(igf), &
                                POINT_CAN_BE_BURIED, elemsize_max_glob, &
                                ispec_found, xi, eta, gamma, &
                                x_new, y_new, z_new, &
                                idomain_found, nu_found, final_distance_squared)

      ! store results
      ispec_selected_subset(igf_in_this_subset) = ispec_found
      xi_subset(igf_in_this_subset) = xi
      eta_subset(igf_in_this_subset) = eta
      gamma_subset(igf_in_this_subset) = gamma
      x_found_subset(igf_in_this_subset) = x_new
      y_found_subset(igf_in_this_subset) = y_new
      z_found_subset(igf_in_this_subset) = z_new
      idomain_subset(igf_in_this_subset) = idomain_found
      nu_subset(:,:,igf_in_this_subset) = nu_found(:,:)
      final_distance_subset(igf_in_this_subset) = sqrt(final_distance_squared)
    enddo

    ! gather across MPI ranks to find best location
    call locate_MPI_slice(ngf_SUBSET_current_size,igf_already_done, &
                          ispec_selected_subset, &
                          x_found_subset,y_found_subset,z_found_subset, &
                          xi_subset,eta_subset,gamma_subset, &
                          idomain_subset,nu_subset,final_distance_subset, &
                          gf_nlocations,gf_ispec_selected,gf_islice_selected, &
                          x_found,y_found,z_found, &
                          xi_all,eta_all,gamma_all, &
                          idomain,nu_all,final_distance)
  enddo

  ! user output and checks on main
  if (myrank == 0) then
    do igf = 1,gf_nlocations
      write(IMAIN,'(a,i6,a,i6,a,3es16.7,a,i6,a,i9,a,es12.4,a)') &
        '  GF location #',igf,' (line ',gf_location_line(igf),'):  x/y/z = ', &
        x_found(igf),y_found(igf),z_found(igf), &
        '  in slice ',gf_islice_selected(igf), &
        '  element ',gf_ispec_selected(igf), &
        '  (error ',final_distance(igf),' m)'
    enddo
    write(IMAIN,*)
    call flush_IMAIN()

    do igf = 1,gf_nlocations
      if (idomain(igf) /= IDOMAIN_ELASTIC) then
        print *,'Error: GF location #',igf,' on line ',gf_location_line(igf),' of DATA/GF_LOCATIONS'
        print *,'       is not in an elastic element (domain = ',idomain(igf),')'
        call exit_MPI(myrank,'Error: GF locations must be in elastic elements')
      endif
      if (final_distance(igf) > dble(elemsize_max_glob)) then
        print *,'Error: GF location #',igf,' on line ',gf_location_line(igf),' of DATA/GF_LOCATIONS'
        print *,'       location error ',final_distance(igf),' m exceeds the maximum element size ', &
                elemsize_max_glob,' m'
        print *,'       the location is probably outside the mesh'
        call exit_MPI(myrank,'Error: GF location could not be located in the mesh')
      endif
    enddo
  endif

  ! broadcast results to all ranks
  call bcast_all_i(gf_ispec_selected,gf_nlocations)
  call bcast_all_i(gf_islice_selected,gf_nlocations)

  ! free temporary arrays
  deallocate(idomain,x_found,y_found,z_found)
  deallocate(xi_all,eta_all,gamma_all,nu_all)
  deallocate(final_distance)
  deallocate(depth_m,utm_x,utm_y,elevation,x_target,y_target,z_target)

  ! O(n) deduplication: build unique element list per rank using boolean mask
  allocate(ispec_tagged(NSPEC_AB),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating ispec_tagged')
  ispec_tagged(:) = .false.

  do igf = 1, gf_nlocations
    if (gf_islice_selected(igf) == myrank) then
      ispec_tagged(gf_ispec_selected(igf)) = .true.
    endif
  enddo

  ! count unique elements
  gf_nelem_local = count(ispec_tagged)

  ! pack into compact array
  if (gf_nelem_local > 0) then
    allocate(gf_local_elements(gf_nelem_local),stat=ier)
    if (ier /= 0) call exit_MPI(myrank,'Error allocating gf_local_elements')

    j = 0
    do ispec = 1, NSPEC_AB
      if (ispec_tagged(ispec)) then
        j = j + 1
        gf_local_elements(j) = ispec
      endif
    enddo
  endif

  deallocate(ispec_tagged)

  ! gather and report per-rank element counts and IDs on rank 0
  call gf_report_tagged_elements('initial tagging')

  end subroutine gf_locate_elements

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_compute_elevation()

! Computes gf_elevation(i,j,k,ielem): the free-surface elevation above each
! GLL point of the stored elements, i.e. the value the solver's
! get_topo_elevation_free() returns for the point's (x,y), taken from the MPI
! slice with the smallest distance (as get_elevation_and_z_coordinate_all()
! does for sources). Extraction uses it to turn a source depth into mesh z.
!
! With USE_SOURCES_RECEIVERS_Z the array is filled with zeros and never read.
!
! The points are de-duplicated (unique global nodes per rank), gathered on
! rank 0 and processed in batches of at most GF_ELEV_BATCH points, so that
! rank 0 never holds more than 2 x GF_ELEV_BATCH x NPROC doubles of
! per-slice candidates.

  use constants, only: CUSTOM_REAL,NGLLX,NGLLY,NGLLZ,IMAIN,HUGEVAL

  use shared_parameters, only: USE_SOURCES_RECEIVERS_Z,BOTTOM_FREE_SURFACE

  use specfem_par, only: myrank,NPROC,NSPEC_AB,NGLOB_AB,ibool,xstore,ystore,zstore, &
    num_free_surface_faces,free_surface_ispec,free_surface_ijk,NSPEC2D_BOTTOM

  use green_function_par, only: gf_nelem_local,gf_local_elements,gf_elevation

  implicit none

  ! local parameters
  integer :: ielem,ispec,i,j,k,iglob,ier,ipoin,iproc,ib,nb,nloc,ntot
  integer :: iface_offset,num_topo_faces,num_topo_faces_all
  integer :: GF_ELEV_BATCH
  integer, dimension(:), allocatable :: iglob_to_ipoin,counts,offsets
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: xloc,yloc,xall,yall,xb,yb
  real(kind=CUSTOM_REAL) :: loc_ele,loc_distmin
  double precision, dimension(:), allocatable :: elev_b,dist_b,elev_loc,elev_all
  ! gathered per-slice candidates; slice iproc of a batch of nb points is at iproc*nb + 1 .. iproc*nb + nb
  double precision, dimension(:), allocatable :: elev_b_all,dist_b_all
  double precision :: distmin,tstart
  double precision, external :: wtime

  ! allocate on all ranks (dummy size on ranks without stored elements)
  allocate(gf_elevation(NGLLX,NGLLY,NGLLZ,max(1,gf_nelem_local)),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating gf_elevation')
  gf_elevation(:,:,:,:) = 0.0_CUSTOM_REAL

  ! z given directly: elevation not needed
  if (USE_SOURCES_RECEIVERS_Z) return

  tstart = wtime()

  ! top free-surface faces (skips bottom faces as get_elevation_and_z_coordinate_all() does)
  if (BOTTOM_FREE_SURFACE) then
    iface_offset = NSPEC2D_BOTTOM
  else
    iface_offset = 0
  endif
  num_topo_faces = num_free_surface_faces - iface_offset
  call sum_all_all_i(num_topo_faces,num_topo_faces_all)
  if (num_topo_faces_all <= 0) then
    if (myrank == 0) then
      print *,'Error: the mesh has no top free surface, so a depth below the surface is undefined.'
      print *,'       Set USE_SOURCES_RECEIVERS_Z = .true. and give z (m) in GF_LOCATIONS and the source files.'
    endif
    call exit_MPI(myrank,'Error: GF database with depths requires a top free surface (or USE_SOURCES_RECEIVERS_Z)')
  endif

  ! unique global nodes of the local stored elements
  allocate(iglob_to_ipoin(NGLOB_AB),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating iglob_to_ipoin')
  iglob_to_ipoin(:) = 0
  nloc = 0
  do ielem = 1,gf_nelem_local
    ispec = gf_local_elements(ielem)
    do k = 1,NGLLZ
      do j = 1,NGLLY
        do i = 1,NGLLX
          iglob = ibool(i,j,k,ispec)
          if (iglob_to_ipoin(iglob) == 0) then
            nloc = nloc + 1
            iglob_to_ipoin(iglob) = nloc
          endif
        enddo
      enddo
    enddo
  enddo

  allocate(xloc(max(1,nloc)),yloc(max(1,nloc)),elev_loc(max(1,nloc)),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF elevation point arrays')
  xloc(:) = 0.0_CUSTOM_REAL; yloc(:) = 0.0_CUSTOM_REAL; elev_loc(:) = 0.d0
  do iglob = 1,NGLOB_AB
    ipoin = iglob_to_ipoin(iglob)
    if (ipoin > 0) then
      xloc(ipoin) = xstore(iglob)
      yloc(ipoin) = ystore(iglob)
    endif
  enddo

  ! point counts and offsets of all ranks
  allocate(counts(0:NPROC-1),offsets(0:NPROC-1),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF elevation counts')
  call all_gather_all_i(nloc,counts,NPROC)
  offsets(0) = 0
  do iproc = 1,NPROC-1
    offsets(iproc) = offsets(iproc-1) + counts(iproc-1)
  enddo
  ntot = offsets(NPROC-1) + counts(NPROC-1)

  ! gathers all points on main
  if (myrank == 0) then
    allocate(xall(max(1,ntot)),yall(max(1,ntot)),elev_all(max(1,ntot)),stat=ier)
  else
    allocate(xall(1),yall(1),elev_all(1),stat=ier)
  endif
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF elevation gather arrays')
  elev_all(:) = 0.d0
  call gatherv_all_cr(xloc,nloc,xall,counts,offsets,max(1,ntot),NPROC)
  call gatherv_all_cr(yloc,nloc,yall,counts,offsets,max(1,ntot),NPROC)

  ! batches: rank 0 holds 2 x GF_ELEV_BATCH x NPROC doubles of candidates
  GF_ELEV_BATCH = max(1000, 10000000 / NPROC)

  allocate(xb(GF_ELEV_BATCH),yb(GF_ELEV_BATCH),elev_b(GF_ELEV_BATCH),dist_b(GF_ELEV_BATCH),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF elevation batch arrays')
  if (myrank == 0) then
    allocate(elev_b_all(GF_ELEV_BATCH*NPROC),dist_b_all(GF_ELEV_BATCH*NPROC),stat=ier)
  else
    allocate(elev_b_all(1),dist_b_all(1),stat=ier)
  endif
  if (ier /= 0) call exit_MPI(myrank,'Error allocating GF elevation batch gather arrays')

  do ib = 1,ntot,GF_ELEV_BATCH
    nb = min(GF_ELEV_BATCH, ntot - ib + 1)

    ! broadcast batch of points
    if (myrank == 0) then
      xb(1:nb) = xall(ib:ib+nb-1)
      yb(1:nb) = yall(ib:ib+nb-1)
    endif
    call bcast_all_cr(xb,nb)
    call bcast_all_cr(yb,nb)

    ! local estimate on every slice (same routine and arguments as get_elevation_and_z_coordinate_all())
    do ipoin = 1,nb
      call get_topo_elevation_free(xb(ipoin),yb(ipoin),loc_ele,loc_distmin, &
                                   NSPEC_AB,NGLOB_AB,ibool,xstore,ystore,zstore, &
                                   num_topo_faces,free_surface_ispec(iface_offset+1:), &
                                   free_surface_ijk(:,:,iface_offset+1:))
      elev_b(ipoin) = dble(loc_ele)
      dist_b(ipoin) = dble(loc_distmin)
    enddo

    ! main selects the closest slice
    call gather_all_dp(elev_b,nb,elev_b_all,nb,NPROC)
    call gather_all_dp(dist_b,nb,dist_b_all,nb,NPROC)

    if (myrank == 0) then
      do ipoin = 1,nb
        distmin = HUGEVAL
        do iproc = 0,NPROC-1
          if (dist_b_all(iproc*nb + ipoin) < distmin) then
            distmin = dist_b_all(iproc*nb + ipoin)
            elev_all(ib+ipoin-1) = elev_b_all(iproc*nb + ipoin)
          endif
        enddo
      enddo
    endif
  enddo

  ! returns each rank its elevations
  if (myrank == 0) then
    if (counts(0) > 0) elev_loc(1:counts(0)) = elev_all(1:counts(0))
    do iproc = 1,NPROC-1
      if (counts(iproc) > 0) call send_dp(elev_all(offsets(iproc)+1),counts(iproc),iproc,0)
    enddo
  else
    if (nloc > 0) call recv_dp(elev_loc,nloc,0,0)
  endif

  ! fills GLL values
  do ielem = 1,gf_nelem_local
    ispec = gf_local_elements(ielem)
    do k = 1,NGLLZ
      do j = 1,NGLLY
        do i = 1,NGLLX
          iglob = ibool(i,j,k,ispec)
          gf_elevation(i,j,k,ielem) = real(elev_loc(iglob_to_ipoin(iglob)),kind=CUSTOM_REAL)
        enddo
      enddo
    enddo
  enddo

  ! user output
  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) 'Green function database: surface elevation of stored GLL points'
    write(IMAIN,*) '  unique points:               ',ntot
    write(IMAIN,*) '  batch size:                  ',GF_ELEV_BATCH
    write(IMAIN,*) '  main gather arrays:          ', &
                   sngl(2.d0 * 8.d0 * dble(GF_ELEV_BATCH) * dble(NPROC) / 1024.d0**2),' MB'
    write(IMAIN,*) '  elapsed time:                ',sngl(wtime() - tstart),' s'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  deallocate(iglob_to_ipoin,xloc,yloc,elev_loc,counts,offsets,xall,yall,elev_all)
  deallocate(xb,yb,elev_b,dist_b,elev_b_all,dist_b_all)

  end subroutine gf_compute_elevation

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_report_tagged_elements(label)

! Gathers per-rank tagged element counts and element IDs on rank 0 and prints them.
! Called after initial tagging (Stage 4) and after neighbor expansion (Stage 5).

  use constants, only: IMAIN

  use specfem_par, only: myrank,NPROC

  use green_function_par, only: gf_nelem_local,gf_local_elements

  implicit none

  character(len=*), intent(in) :: label

  ! number of element IDs to print per line
  integer, parameter :: ELEMS_PER_LINE = 10

  ! local parameters
  integer :: irank, ier, j, nelem_total
  integer, allocatable :: counts_all(:)       ! element count per rank (on rank 0)
  integer, allocatable :: offsets(:)           ! offsets for gatherv
  integer, allocatable :: elems_all(:)         ! all element IDs gathered (on rank 0)
  integer :: sendcount_dummy(1)

  if (myrank == 0) then
    allocate(counts_all(0:NPROC-1),stat=ier)
    if (ier /= 0) call exit_MPI(myrank,'Error allocating counts_all')
  else
    allocate(counts_all(1),stat=ier)
  endif

  ! gather element counts from all ranks to rank 0
  sendcount_dummy(1) = gf_nelem_local
  call gather_all_i(sendcount_dummy, 1, counts_all, 1, NPROC)

  ! gather element IDs using gatherv
  if (myrank == 0) then
    nelem_total = sum(counts_all)

    allocate(offsets(0:NPROC-1),stat=ier)
    if (ier /= 0) call exit_MPI(myrank,'Error allocating offsets')

    ! compute offsets for gatherv
    offsets(0) = 0
    do irank = 1, NPROC - 1
      offsets(irank) = offsets(irank - 1) + counts_all(irank - 1)
    enddo

    if (nelem_total > 0) then
      allocate(elems_all(nelem_total),stat=ier)
    else
      allocate(elems_all(1),stat=ier)
    endif
    if (ier /= 0) call exit_MPI(myrank,'Error allocating elems_all')
  else
    allocate(offsets(1),stat=ier)
    allocate(elems_all(1),stat=ier)
    nelem_total = 0
  endif

  ! gatherv: each rank sends its gf_local_elements
  if (gf_nelem_local > 0) then
    call gatherv_all_i(gf_local_elements, gf_nelem_local, &
                       elems_all, counts_all, offsets, &
                       max(nelem_total,1), NPROC)
  else
    ! send a dummy (zero-length send is handled by MPI)
    call gatherv_all_i(sendcount_dummy, 0, &
                       elems_all, counts_all, offsets, &
                       max(nelem_total,1), NPROC)
  endif

  ! print on rank 0
  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) 'Green function database: tagged elements (',trim(label),')'
    write(IMAIN,*) '  Total elements across all ranks: ',nelem_total
    write(IMAIN,*)

    do irank = 0, NPROC - 1
      write(IMAIN,'(a,i6,a,i6,a)') &
        '  Rank ',irank,': ',counts_all(irank),' elements'
      if (counts_all(irank) > 0) then
        write(IMAIN,'(a)',advance='no') '    ['
        do j = 1, counts_all(irank)
          if (j > 1) write(IMAIN,'(a)',advance='no') ', '
          ! line break every ELEMS_PER_LINE elements
          if (j > 1 .and. mod(j - 1, ELEMS_PER_LINE) == 0) then
            write(IMAIN,*)
            write(IMAIN,'(a)',advance='no') '     '
          endif
          write(IMAIN,'(i0)',advance='no') elems_all(offsets(irank) + j)
        enddo
        write(IMAIN,'(a)') ']'
      endif
    enddo

    write(IMAIN,*)
    call flush_IMAIN()

    deallocate(offsets)
  else
    deallocate(offsets)
  endif

  deallocate(counts_all)
  deallocate(elems_all)

  end subroutine gf_report_tagged_elements
