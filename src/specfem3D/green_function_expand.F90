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
!---- Green function database: expand tagged elements to include neighbor shells
!----

  subroutine gf_expand_neighbors()

! Expands the set of tagged elements by GF_NEIGHBOR_SHELLS layers of neighbors.
!
! Local expansion tags every element that shares a node with an element of
! the current set (within-rank). Cross-MPI expansion uses
! ibool_interfaces_ext_mesh to find elements on neighboring ranks that share
! nodes with tagged boundary elements. Both use the set of elements tagged at
! the start of the shell, so that each shell adds exactly one layer.
!
! Note: unlike globe's xadj/adjncy, the Cartesian neighbors_xadj/neighbors_adjncy
!       arrays also contain the neighbors of neighbors (ADD_NEIGHBOR_OF_NEIGHBORS
!       in setup_mesh_adjacency.f90, for the point search), so they are not used here.
!
! Elements outside the elastic domain reached by the expansion are dropped
! (only elastic elements are stored).

  use constants, only: IMAIN

  use shared_parameters, only: GF_NEIGHBOR_SHELLS

  use specfem_par, only: &
    myrank, NPROC, &
    nspec => NSPEC_AB, &
    nglob => NGLOB_AB, &
    ibool

  use specfem_par, only: &
    num_interfaces_ext_mesh, &
    max_nibool_interfaces_ext_mesh, &
    my_neighbors_ext_mesh, &
    nibool_interfaces_ext_mesh, &
    ibool_interfaces_ext_mesh

  use specfem_par_elastic, only: ispec_is_elastic

  use green_function_par, only: &
    gf_nelem_local, gf_local_elements

  implicit none

  ! local parameters
  integer :: ishell, ispec, j, ier
  integer :: nelem_after, ndropped, ndropped_all

  ! boolean mask for tagged elements (O(n) deduplication)
  logical, allocatable, dimension(:) :: ispec_tagged, tagged_snapshot

  ! nothing to do if no expansion requested or no local elements
  if (GF_NEIGHBOR_SHELLS <= 0) then
    if (myrank == 0) then
      write(IMAIN,*) 'Green function database: GF_NEIGHBOR_SHELLS = 0, no expansion'
      write(IMAIN,*)
      call flush_IMAIN()
    endif
    return
  endif

  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) '********************'
    write(IMAIN,*) ' Green function database: expanding neighbor shells'
    write(IMAIN,*) '********************'
    write(IMAIN,*)
    write(IMAIN,*) 'GF_NEIGHBOR_SHELLS = ',GF_NEIGHBOR_SHELLS
    call flush_IMAIN()
  endif

  ! build boolean mask from current tagged elements
  allocate(ispec_tagged(nspec),tagged_snapshot(nspec),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating ispec_tagged in gf_expand_neighbors')
  ispec_tagged(:) = .false.

  do j = 1, gf_nelem_local
    ispec_tagged(gf_local_elements(j)) = .true.
  enddo

  ! expand by GF_NEIGHBOR_SHELLS layers
  do ishell = 1, GF_NEIGHBOR_SHELLS

    ! snapshot: which elements are tagged at the START of this layer
    tagged_snapshot(:) = ispec_tagged(:)

    ! --- local expansion: elements sharing a node ---
    call gf_expand_local(nspec,nglob,tagged_snapshot,ispec_tagged,ibool)

    ! --- cross-MPI expansion ---
    if (NPROC > 1) then
      call gf_expand_cross_mpi(nspec,nglob,tagged_snapshot,ispec_tagged,ibool, &
                               num_interfaces_ext_mesh, &
                               max_nibool_interfaces_ext_mesh, &
                               my_neighbors_ext_mesh, &
                               nibool_interfaces_ext_mesh, &
                               ibool_interfaces_ext_mesh)
    endif

  enddo

  ! drops elements outside the elastic domain (tagged elements are elastic, see gf_locate_elements)
  ndropped = 0
  do ispec = 1, nspec
    if (ispec_tagged(ispec) .and. .not. ispec_is_elastic(ispec)) then
      ispec_tagged(ispec) = .false.
      ndropped = ndropped + 1
    endif
  enddo
  call sum_all_i(ndropped,ndropped_all)
  if (myrank == 0) then
    write(IMAIN,*) 'non-elastic neighbor elements dropped: ',ndropped_all
    call flush_IMAIN()
  endif

  ! rebuild gf_local_elements from updated mask
  nelem_after = count(ispec_tagged)

  ! reallocate if size changed
  if (nelem_after /= gf_nelem_local) then
    if (allocated(gf_local_elements)) deallocate(gf_local_elements)
    gf_nelem_local = nelem_after
    if (gf_nelem_local > 0) then
      allocate(gf_local_elements(gf_nelem_local),stat=ier)
      if (ier /= 0) call exit_MPI(myrank,'Error allocating gf_local_elements after expansion')
      j = 0
      do ispec = 1, nspec
        if (ispec_tagged(ispec)) then
          j = j + 1
          gf_local_elements(j) = ispec
        endif
      enddo
    endif
  endif

  deallocate(ispec_tagged,tagged_snapshot)

  ! gather and report per-rank element counts and IDs on rank 0
  call gf_report_tagged_elements('after neighbor expansion')

  end subroutine gf_expand_neighbors

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_expand_local(nspec,nglob,tagged_snapshot,ispec_tagged,ibool)

! Expands tagged elements by one layer within the rank: tags every element
! with a corner node that belongs to an element tagged at the start of the
! layer (tagged_snapshot), the same criterion as gf_expand_cross_mpi.

  use constants, only: NGLLX,NGLLY,NGLLZ

  use specfem_par, only: myrank

  implicit none

  integer, intent(in) :: nspec, nglob
  logical, dimension(nspec), intent(in) :: tagged_snapshot
  logical, dimension(nspec), intent(inout) :: ispec_tagged
  integer, dimension(NGLLX,NGLLY,NGLLZ,nspec), intent(in) :: ibool

  ! local parameters
  integer :: ispec, i, j, k, ier
  logical, allocatable :: node_tagged(:)

  ! marks all GLL nodes of the elements tagged at the start of this layer
  allocate(node_tagged(nglob),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating node_tagged in gf_expand_local')
  node_tagged(:) = .false.

  do ispec = 1, nspec
    if (.not. tagged_snapshot(ispec)) cycle
    do k = 1, NGLLZ
      do j = 1, NGLLY
        do i = 1, NGLLX
          node_tagged(ibool(i,j,k,ispec)) = .true.
        enddo
      enddo
    enddo
  enddo

  ! tags elements with a marked corner node
  do ispec = 1, nspec
    if (ispec_tagged(ispec)) cycle
    if (node_tagged(ibool(1,1,1,ispec)) .or. &
        node_tagged(ibool(NGLLX,1,1,ispec)) .or. &
        node_tagged(ibool(NGLLX,NGLLY,1,ispec)) .or. &
        node_tagged(ibool(1,NGLLY,1,ispec)) .or. &
        node_tagged(ibool(1,1,NGLLZ,ispec)) .or. &
        node_tagged(ibool(NGLLX,1,NGLLZ,ispec)) .or. &
        node_tagged(ibool(NGLLX,NGLLY,NGLLZ,ispec)) .or. &
        node_tagged(ibool(1,NGLLY,NGLLZ,ispec))) then
      ispec_tagged(ispec) = .true.
    endif
  enddo

  deallocate(node_tagged)

  end subroutine gf_expand_local

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_expand_cross_mpi(nspec,nglob,tagged_snapshot,ispec_tagged,ibool, &
                                 num_interfaces,max_nibool_interfaces, &
                                 my_neighbors,nibool_interfaces, &
                                 ibool_interfaces)

! Cross-MPI neighbor expansion.
!
! For boundary elements tagged at the start of the layer (tagged_snapshot),
! finds which of their GLL nodes are shared
! with neighboring MPI ranks via ibool_interfaces. Sends those shared node
! indices to the neighbor rank, which then tags any of its elements that
! contain those nodes.
!
! All interface exchanges are posted with non-blocking isend_i/irecv_i and
! completed with a single wait. This avoids the circular-wait deadlock that
! a per-pair blocking send/recv ordering cannot prevent: each rank iterates
! its interfaces in its own local order, so blocking calls can form a cycle
! (rank A waits on B, B waits on C, C waits on A) even when each individual
! pair is ordered "lower rank sends first".

  use constants, only: NGLLX,NGLLY,NGLLZ,itag

  use specfem_par, only: myrank

  implicit none

  integer, intent(in) :: nspec, nglob
  logical, dimension(nspec), intent(in) :: tagged_snapshot
  logical, dimension(nspec), intent(inout) :: ispec_tagged
  integer, dimension(NGLLX,NGLLY,NGLLZ,nspec), intent(in) :: ibool
  integer, intent(in) :: num_interfaces, max_nibool_interfaces
  integer, dimension(num_interfaces), intent(in) :: my_neighbors, nibool_interfaces
  integer, dimension(max_nibool_interfaces,num_interfaces), intent(in) :: ibool_interfaces

  ! local parameters
  integer :: iinterface, ipoin, iglob, ispec, i, j, k, ier
  integer :: nsend, neighbor_rank

  ! node-is-tagged lookup (built from tagged elements)
  logical, allocatable :: node_tagged(:)

  ! send/recv buffers for shared node flags, one column per interface so all
  ! exchanges can be in flight simultaneously
  integer, allocatable :: send_flags(:,:), recv_flags(:,:)
  integer, allocatable :: send_req(:), recv_req(:)

  ! reverse lookup: which boundary nodes were flagged by neighbors
  logical, allocatable :: node_is_shared(:)

  ! nothing to do with single process
  if (num_interfaces == 0) return

  ! build node_tagged: mark all GLL nodes of tagged elements
  allocate(node_tagged(nglob),stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating node_tagged')
  node_tagged(:) = .false.

  do ispec = 1, nspec
    if (.not. tagged_snapshot(ispec)) cycle
    do k = 1, NGLLZ
      do j = 1, NGLLY
        do i = 1, NGLLX
          node_tagged(ibool(i,j,k,ispec)) = .true.
        enddo
      enddo
    enddo
  enddo

  ! allocate per-interface exchange buffers and request handles
  allocate(send_flags(max_nibool_interfaces,num_interfaces), &
           recv_flags(max_nibool_interfaces,num_interfaces), &
           send_req(num_interfaces), recv_req(num_interfaces), stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating MPI exchange buffers')

  ! pack send buffers: 1 if a shared node belongs to a tagged element, else 0
  send_flags(:,:) = 0
  do iinterface = 1, num_interfaces
    do ipoin = 1, nibool_interfaces(iinterface)
      iglob = ibool_interfaces(ipoin, iinterface)
      if (node_tagged(iglob)) send_flags(ipoin, iinterface) = 1
    enddo
  enddo

  ! post all non-blocking receives, then all non-blocking sends
  do iinterface = 1, num_interfaces
    neighbor_rank = my_neighbors(iinterface)
    nsend = nibool_interfaces(iinterface)  ! symmetric interface
    call irecv_i(recv_flags(1,iinterface), nsend, neighbor_rank, itag, recv_req(iinterface))
  enddo
  do iinterface = 1, num_interfaces
    neighbor_rank = my_neighbors(iinterface)
    nsend = nibool_interfaces(iinterface)
    call isend_i(send_flags(1,iinterface), nsend, neighbor_rank, itag, send_req(iinterface))
  enddo

  ! complete all exchanges
  do iinterface = 1, num_interfaces
    call wait_req(recv_req(iinterface))
  enddo
  do iinterface = 1, num_interfaces
    call wait_req(send_req(iinterface))
  enddo

  ! process received flags: mark every boundary node that a neighbor flagged
  allocate(node_is_shared(nglob), stat=ier)
  if (ier /= 0) call exit_MPI(myrank,'Error allocating node_is_shared')
  node_is_shared(:) = .false.

  do iinterface = 1, num_interfaces
    do ipoin = 1, nibool_interfaces(iinterface)
      if (recv_flags(ipoin, iinterface) == 1) then
        iglob = ibool_interfaces(ipoin, iinterface)
        node_is_shared(iglob) = .true.
      endif
    enddo
  enddo

  ! scan all elements: if any corner node is in the received set, tag it
  do ispec = 1, nspec
    if (ispec_tagged(ispec)) cycle  ! already tagged

    ! check 8 corner nodes (same criterion as gf_expand_local)
    if (node_is_shared(ibool(1,1,1,ispec)) .or. &
        node_is_shared(ibool(NGLLX,1,1,ispec)) .or. &
        node_is_shared(ibool(NGLLX,NGLLY,1,ispec)) .or. &
        node_is_shared(ibool(1,NGLLY,1,ispec)) .or. &
        node_is_shared(ibool(1,1,NGLLZ,ispec)) .or. &
        node_is_shared(ibool(NGLLX,1,NGLLZ,ispec)) .or. &
        node_is_shared(ibool(NGLLX,NGLLY,NGLLZ,ispec)) .or. &
        node_is_shared(ibool(1,NGLLY,NGLLZ,ispec))) then
      ispec_tagged(ispec) = .true.
    endif
  enddo

  deallocate(node_is_shared)
  deallocate(send_flags, recv_flags, send_req, recv_req)
  deallocate(node_tagged)

  end subroutine gf_expand_cross_mpi
