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
!---- Green function database: Morton code computation and directory creation
!----
!---- The element id is the Morton code of the element center, normalized to
!---- [-1,1] per axis with the global mesh bounding box gf_bbox.
!----

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_compute_morton_codes()

! Computes center coordinates and Morton codes for all tagged local elements.

  use constants, only: CUSTOM_REAL,MIDX,MIDY,MIDZ

  use specfem_par, only: myrank,ibool,xstore,ystore,zstore

  use green_function_par, only: &
    gf_nelem_local, gf_local_elements, &
    gf_morton_codes, gf_morton_hex, gf_center_xyz

  implicit none

  ! external functions
  integer(8), external :: gf_morton_encode_xyz

  ! local parameters
  integer :: i, ispec, iglob_center, ier

  ! NOTE: do not early-return on empty ranks. gf_report_morton_codes() below
  ! contains a collective (gather_all_i) that every rank must reach, otherwise
  ! ranks with no local GF elements would skip it and the run would deadlock.
  if (gf_nelem_local > 0) then
    ! allocate arrays
    allocate(gf_center_xyz(3, gf_nelem_local), stat=ier)
    if (ier /= 0) call exit_MPI(myrank, 'Error allocating gf_center_xyz')

    allocate(gf_morton_codes(gf_nelem_local), stat=ier)
    if (ier /= 0) call exit_MPI(myrank, 'Error allocating gf_morton_codes')

    allocate(gf_morton_hex(gf_nelem_local), stat=ier)
    if (ier /= 0) call exit_MPI(myrank, 'Error allocating gf_morton_hex')

    ! extract center GLL node coordinates and compute Morton codes
    do i = 1, gf_nelem_local
      ispec = gf_local_elements(i)
      iglob_center = ibool(MIDX, MIDY, MIDZ, ispec)

      gf_center_xyz(1, i) = xstore(iglob_center)
      gf_center_xyz(2, i) = ystore(iglob_center)
      gf_center_xyz(3, i) = zstore(iglob_center)

      ! normalizes with the mesh bounding box and encodes (functions defined below)
      gf_morton_codes(i) = gf_morton_encode_xyz( &
        gf_center_xyz(1, i), gf_center_xyz(2, i), gf_center_xyz(3, i))

      write(gf_morton_hex(i), '(Z16.16)') gf_morton_codes(i)
    enddo
  endif

  ! report on rank 0 (collective: all ranks must call this)
  call gf_report_morton_codes()

  end subroutine gf_compute_morton_codes

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_report_morton_codes()

! Gathers element counts from all ranks and prints Morton code info on rank 0.
! Gathers all element centers on rank 0 and stops if two stored elements
! share an id (globe has no such check).

  use constants, only: IMAIN,CUSTOM_REAL

  use specfem_par, only: myrank,NPROC

  use green_function_par, only: &
    gf_nelem_local, gf_morton_hex, gf_center_xyz, gf_bbox

  implicit none

  integer :: irank, ier, i, j, nelem_total
  integer, allocatable :: counts_all(:), offsets(:), isort(:)
  integer :: sendcount_dummy(1)
  real(kind=CUSTOM_REAL), allocatable :: center_loc(:), center_all(:)
  integer(8), allocatable :: codes_all(:)

  ! external functions
  integer(8), external :: gf_morton_encode_xyz

  ! gather counts on rank 0
  allocate(counts_all(0:NPROC-1), offsets(0:NPROC-1), stat=ier)
  if (ier /= 0) call exit_MPI(myrank, 'Error allocating counts_all in gf_report_morton_codes')

  sendcount_dummy(1) = gf_nelem_local
  call gather_all_i(sendcount_dummy, 1, counts_all, 1, NPROC)

  if (myrank == 0) then
    nelem_total = sum(counts_all)

    write(IMAIN,*)
    write(IMAIN,*) '********************'
    write(IMAIN,*) ' Green function database: Morton codes'
    write(IMAIN,*) '********************'
    write(IMAIN,*)
    write(IMAIN,*) 'Total tagged elements across all ranks: ', nelem_total
    write(IMAIN,*)

    do irank = 0, NPROC - 1
      write(IMAIN,'(a,i6,a,i6,a)') '  Rank ', irank, ': ', counts_all(irank), ' elements'
    enddo

    write(IMAIN,*)
    write(IMAIN,*) 'Rank 0 Morton codes (sample):'
    do j = 1, min(gf_nelem_local, 10)
      write(IMAIN,'(a,i6,a,a,a,3(es16.7))') '  elem ', j, ': ', &
        gf_morton_hex(j), '  center=', &
        gf_center_xyz(1,j), gf_center_xyz(2,j), gf_center_xyz(3,j)
    enddo
    if (gf_nelem_local > 10) then
      write(IMAIN,'(a,i6,a)') '  ... (', gf_nelem_local - 10, ' more)'
    endif
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! duplicate id check: gathers all centers (x,y,z interleaved) on rank 0
  if (myrank == 0) then
    offsets(0) = 0
    do irank = 1, NPROC - 1
      offsets(irank) = offsets(irank - 1) + 3 * counts_all(irank - 1)
    enddo
    counts_all(:) = 3 * counts_all(:)
    allocate(center_all(max(1, 3 * nelem_total)), stat=ier)
  else
    nelem_total = 0
    allocate(center_all(1), stat=ier)
  endif
  if (ier /= 0) call exit_MPI(myrank, 'Error allocating center_all in gf_report_morton_codes')

  allocate(center_loc(max(1, 3 * gf_nelem_local)), stat=ier)
  if (ier /= 0) call exit_MPI(myrank, 'Error allocating center_loc in gf_report_morton_codes')
  center_loc(:) = 0.0_CUSTOM_REAL
  do i = 1, gf_nelem_local
    center_loc(3*i-2:3*i) = gf_center_xyz(1:3, i)
  enddo

  call gatherv_all_cr(center_loc, 3 * gf_nelem_local, center_all, counts_all, offsets, &
                      max(1, 3 * nelem_total), NPROC)

  if (myrank == 0 .and. nelem_total > 1) then
    allocate(codes_all(nelem_total), isort(nelem_total), stat=ier)
    if (ier /= 0) call exit_MPI(myrank, 'Error allocating codes_all in gf_report_morton_codes')
    do i = 1, nelem_total
      codes_all(i) = gf_morton_encode_xyz(center_all(3*i-2), center_all(3*i-1), center_all(3*i))
    enddo
    call gf_sort_morton_codes(nelem_total, codes_all, isort)
    do j = 2, nelem_total
      if (codes_all(isort(j)) == codes_all(isort(j-1))) then
        i = isort(j-1)
        write(IMAIN,*) 'Error: two stored elements have the same Morton id ', codes_all(isort(j))
        write(IMAIN,*) '  center 1: ', center_all(3*i-2:3*i)
        i = isort(j)
        write(IMAIN,*) '  center 2: ', center_all(3*i-2:3*i)
        write(IMAIN,*) '  Morton bin size (m) in x/y/z: ', &
          (gf_bbox(2) - gf_bbox(1)) / 2.d0**21, (gf_bbox(4) - gf_bbox(3)) / 2.d0**21, &
          (gf_bbox(6) - gf_bbox(5)) / 2.d0**21
        write(IMAIN,*) '  elements smaller than a bin cannot be stored in a Green function database'
        call flush_IMAIN()
        call exit_MPI(myrank, 'Error: duplicate Morton id of stored elements, see output_solver.txt')
      endif
    enddo
    deallocate(codes_all, isort)
  endif

  deallocate(counts_all, offsets, center_loc, center_all)

  end subroutine gf_report_morton_codes

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_sort_morton_codes(n, codes, isort)

! Heap sort of 64-bit codes: returns the permutation isort such that
! codes(isort(:)) is ascending. codes is not modified.

  implicit none

  integer, intent(in) :: n
  integer(8), dimension(n), intent(in) :: codes
  integer, dimension(n), intent(out) :: isort

  ! local parameters
  integer :: i, iend, itmp

  do i = 1, n
    isort(i) = i
  enddo
  if (n < 2) return

  ! build max-heap
  do i = n / 2, 1, -1
    call gf_sift_down(i, n)
  enddo
  ! extract
  do iend = n, 2, -1
    itmp = isort(1)
    isort(1) = isort(iend)
    isort(iend) = itmp
    call gf_sift_down(1, iend - 1)
  enddo

  contains

    subroutine gf_sift_down(istart, iend_heap)

    integer, intent(in) :: istart, iend_heap
    integer :: iroot, ichild, iswap

    iroot = istart
    do while (2 * iroot <= iend_heap)
      ichild = 2 * iroot
      iswap = iroot
      if (codes(isort(iswap)) < codes(isort(ichild))) iswap = ichild
      if (ichild + 1 <= iend_heap) then
        if (codes(isort(iswap)) < codes(isort(ichild + 1))) iswap = ichild + 1
      endif
      if (iswap == iroot) return
      itmp = isort(iroot)
      isort(iroot) = isort(iswap)
      isort(iswap) = itmp
      iroot = iswap
    enddo

    end subroutine gf_sift_down

  end subroutine gf_sort_morton_codes

!
!-------------------------------------------------------------------------------------------------
!

  subroutine gf_create_directories()

! Creates the database directory structure:
!   {GF_DATABASE_PATH}/elements/{morton_hex}/
! Each rank creates directories for its own elements.

  use constants, only: IMAIN,MAX_STRING_LEN

  use shared_parameters, only: GF_DATABASE_PATH

  use specfem_par, only: myrank

  use green_function_par, only: &
    gf_nelem_local, gf_morton_hex

  implicit none

  integer :: i
  character(len=MAX_STRING_LEN) :: dirpath
  character(len=MAX_STRING_LEN) :: command

  ! rank 0 creates base directories
  if (myrank == 0) then
    command = 'mkdir -p ' // trim(GF_DATABASE_PATH) // '/elements'
    call execute_command_line(trim(command))

    write(IMAIN,*) 'Green function database: creating directories'
    write(IMAIN,*) '  base path: ', trim(GF_DATABASE_PATH)
    call flush_IMAIN()
  endif

  ! synchronize so base directory exists before ranks create subdirectories
  call synchronize_all()

  ! each rank creates directories for its local elements
  do i = 1, gf_nelem_local
    dirpath = trim(GF_DATABASE_PATH) // '/elements/' // gf_morton_hex(i)
    command = 'mkdir -p ' // trim(dirpath)
    call execute_command_line(trim(command))
  enddo

  call synchronize_all()

  if (myrank == 0) then
    write(IMAIN,*) 'Green function database: directories created'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  end subroutine gf_create_directories

!
!-------------------------------------------------------------------------------------------------
!

  function gf_morton_encode_xyz(x, y, z) result(morton)

! Morton code of a point in mesh coordinates (m): maps each coordinate to
! [-1,1] with the global bounding box gf_bbox, c' = 2 (c - min) / (max - min) - 1,
! and calls gf_morton_encode. One bin is (max - min) / 2**21 per axis.

  use constants, only: CUSTOM_REAL

  use green_function_par, only: gf_bbox

  implicit none

  real(kind=CUSTOM_REAL), intent(in) :: x, y, z
  integer(8) :: morton

  ! local parameters
  real(kind=CUSTOM_REAL) :: cx, cy, cz

  ! external functions
  integer(8), external :: gf_morton_encode

  cx = real(gf_normalize(dble(x), gf_bbox(1), gf_bbox(2)), kind=CUSTOM_REAL)
  cy = real(gf_normalize(dble(y), gf_bbox(3), gf_bbox(4)), kind=CUSTOM_REAL)
  cz = real(gf_normalize(dble(z), gf_bbox(5), gf_bbox(6)), kind=CUSTOM_REAL)

  morton = gf_morton_encode(cx, cy, cz)

  contains

    double precision function gf_normalize(c, cmin, cmax)

    double precision, intent(in) :: c, cmin, cmax

    if (cmax > cmin) then
      gf_normalize = 2.d0 * (c - cmin) / (cmax - cmin) - 1.d0
    else
      ! degenerate axis
      gf_normalize = 0.d0
    endif

    end function gf_normalize

  end function gf_morton_encode_xyz

!
!-------------------------------------------------------------------------------------------------
!

  function gf_morton_encode(cx, cy, cz) result(morton)

! Standalone Morton encoder (not inside a contains block); inputs in [-1,1].

  use constants, only: CUSTOM_REAL

  implicit none

  real(kind=CUSTOM_REAL), intent(in) :: cx, cy, cz
  integer(8) :: morton
  integer(8) :: ix, iy, iz

  ! external functions
  integer(8), external :: gf_spread_bits

  integer, parameter :: MORTON_BITS = 21
  integer, parameter :: MORTON_BINS = 2**MORTON_BITS  ! 2,097,152

  ! quantize from [-1, 1] to [0, MORTON_BINS - 1]
  ix = int((real(cx) + 1.0) * 0.5 * real(MORTON_BINS - 1), 8)
  iy = int((real(cy) + 1.0) * 0.5 * real(MORTON_BINS - 1), 8)
  iz = int((real(cz) + 1.0) * 0.5 * real(MORTON_BINS - 1), 8)

  ! clamp to valid range
  ix = max(int(0, 8), min(ix, int(MORTON_BINS - 1, 8)))
  iy = max(int(0, 8), min(iy, int(MORTON_BINS - 1, 8)))
  iz = max(int(0, 8), min(iz, int(MORTON_BINS - 1, 8)))

  ! bit-interleave: x in bits 0,3,6,...; y in bits 1,4,7,...; z in bits 2,5,8,...
  morton = ior(ior(gf_spread_bits(ix), ishft(gf_spread_bits(iy), 1)), &
               ishft(gf_spread_bits(iz), 2))

  end function gf_morton_encode

!
!-------------------------------------------------------------------------------------------------
!

  function gf_spread_bits(v) result(spread)

! Spread 21 low bits of v into every-third-bit positions.
! Standalone version callable from gf_morton_encode.

  implicit none
  integer(8), intent(in) :: v
  integer(8) :: spread

  spread = v
  spread = iand(ior(spread, ishft(spread, 32)), int(Z'001F00000000FFFF', 8))
  spread = iand(ior(spread, ishft(spread, 16)), int(Z'001F0000FF0000FF', 8))
  spread = iand(ior(spread, ishft(spread,  8)), int(Z'100F00F00F00F00F', 8))
  spread = iand(ior(spread, ishft(spread,  4)), int(Z'10C30C30C30C30C3', 8))
  spread = iand(ior(spread, ishft(spread,  2)), int(Z'1249249249249249', 8))

  end function gf_spread_bits
