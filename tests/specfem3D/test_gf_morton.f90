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

program test_gf_morton

! Unit test for the Green function database element ids (Morton codes).
!
! Tests:
! 1. bounding-box normalization maps the box corners to -1 and +1
! 2. the code is monotone along each axis with the other two fixed
! 3. two centers a few bins apart get different ids, two within one bin collide
! 4. the duplicate check (sort + compare neighbors) finds a duplicate id

  implicit none

  integer, parameter :: CUSTOM_REAL = 4

  ! bounding box of a UTM-sized mesh: xmin,xmax,ymin,ymax,zmin,zmax (m)
  double precision, parameter :: bbox(6) = (/ 3.3d5, 4.3d5, 3.66d6, 3.78d6, -3.0d4, 1.5d3 /)
  integer, parameter :: NBINS = 2**21

  integer(8), external :: test_morton_encode_xyz
  double precision, external :: test_normalize

  double precision :: binsize(3), x0, y0, z0
  integer(8) :: code_prev, code, codes(5)
  integer :: nfail, i, iaxis, isort(5), ndup, nsame
  real(kind=CUSTOM_REAL) :: p(3)

  nfail = 0
  nsame = 0

  print *, 'program: test_gf_morton'
  print *

  ! Test 1: normalization of the corners
  print *, 'Test 1: bounding-box normalization'
  do iaxis = 1, 3
    if (abs(test_normalize(bbox(2*iaxis-1), bbox(2*iaxis-1), bbox(2*iaxis)) + 1.d0) > 1.d-14 .or. &
        abs(test_normalize(bbox(2*iaxis), bbox(2*iaxis-1), bbox(2*iaxis)) - 1.d0) > 1.d-14) then
      print *, '  FAIL: corners of axis ', iaxis, ' do not map to -1/+1'
      nfail = nfail + 1
    endif
  enddo
  ! corner codes: all bits zero / all 63 bits set
  code = test_morton_encode_xyz(real(bbox(1),CUSTOM_REAL), real(bbox(3),CUSTOM_REAL), real(bbox(5),CUSTOM_REAL), bbox)
  if (code /= 0_8) then
    print *, '  FAIL: minimum corner code is ', code, ' expected 0'
    nfail = nfail + 1
  endif
  code = test_morton_encode_xyz(real(bbox(2),CUSTOM_REAL), real(bbox(4),CUSTOM_REAL), real(bbox(6),CUSTOM_REAL), bbox)
  if (code /= huge(code)) then
    print *, '  FAIL: maximum corner code is ', code, ' expected 2**63-1'
    nfail = nfail + 1
  endif
  print *, '  done.'
  print *

  ! bin sizes (m)
  do iaxis = 1, 3
    binsize(iaxis) = (bbox(2*iaxis) - bbox(2*iaxis-1)) / dble(NBINS - 1)
  enddo
  print *, '  bin sizes (m): ', binsize(:)

  ! reference point near the middle, at a bin center
  x0 = bbox(1) + (dble(NBINS/3) + 0.5d0) * binsize(1)
  y0 = bbox(3) + (dble(NBINS/2) + 0.5d0) * binsize(2)
  z0 = bbox(5) + (dble(NBINS/5) + 0.5d0) * binsize(3)

  ! Test 2: monotone along each axis (steps of 7 bins)
  print *, 'Test 2: monotone per axis'
  do iaxis = 1, 3
    code_prev = -1_8
    do i = 0, 100
      p(:) = (/ real(x0,CUSTOM_REAL), real(y0,CUSTOM_REAL), real(z0,CUSTOM_REAL) /)
      p(iaxis) = real(bbox(2*iaxis-1) + (dble(i) * dble(NBINS/101) + 0.5d0) * binsize(iaxis), CUSTOM_REAL)
      code = test_morton_encode_xyz(p(1), p(2), p(3), bbox)
      if (code <= code_prev) then
        print *, '  FAIL: code not increasing along axis ', iaxis, ' at step ', i
        nfail = nfail + 1
        exit
      endif
      code_prev = code
    enddo
  enddo
  print *, '  done.'
  print *

  ! Test 3: bin resolution, for the UTM-sized box and for a local box (0..100 km)
  ! note: coordinates are CUSTOM_REAL; at UTM northings (~3.7e6 m) the single-precision
  !       spacing (~0.25 m) is coarser than a bin, so offsets are taken in units of
  !       max(bin size, coordinate spacing); the same-bin case is only testable where
  !       coordinates resolve a fraction of a bin (local box)
  print *, 'Test 3: different bins differ, same bin collides'
  call check_bins(bbox, nfail, nsame)
  call check_bins((/ 0.d0, 1.d5, 0.d0, 1.d5, -3.d4, 0.d0 /), nfail, nsame)
  if (nsame == 0) then
    print *, '  FAIL: same-bin case was not tested'
    nfail = nfail + 1
  endif
  print *, '  done.'
  print *

  ! Test 4: duplicate check
  print *, 'Test 4: duplicate id check'
  codes(:) = (/ 40_8, 7_8, 1234567_8, 7000_8, 40_8 /)
  call test_sort_codes(5, codes, isort)
  do i = 2, 5
    if (codes(isort(i)) < codes(isort(i-1))) then
      print *, '  FAIL: codes not sorted'
      nfail = nfail + 1
      exit
    endif
  enddo
  ndup = 0
  do i = 2, 5
    if (codes(isort(i)) == codes(isort(i-1))) ndup = ndup + 1
  enddo
  if (ndup /= 1) then
    print *, '  FAIL: found ', ndup, ' duplicates, expected 1'
    nfail = nfail + 1
  endif
  codes(5) = 41_8
  call test_sort_codes(5, codes, isort)
  ndup = 0
  do i = 2, 5
    if (codes(isort(i)) == codes(isort(i-1))) ndup = ndup + 1
  enddo
  if (ndup /= 0) then
    print *, '  FAIL: found ', ndup, ' duplicates in unique codes'
    nfail = nfail + 1
  endif
  print *, '  done.'
  print *

  ! Summary
  if (nfail > 0) then
    print *, 'FAILED: ', nfail, ' test(s)'
    stop 1
  endif
  print *, 'all tests passed'

contains

  subroutine check_bins(box, nfail, nsame)

  double precision, intent(in) :: box(6)
  integer, intent(inout) :: nfail, nsame

  double precision :: bsize(3), q0(3), dres
  real(kind=CUSTOM_REAL) :: q(3)
  integer(8) :: c1, c2
  integer :: iax

  do iax = 1, 3
    bsize(iax) = (box(2*iax) - box(2*iax-1)) / dble(NBINS - 1)
  enddo
  q0(:) = (/ box(1) + (dble(NBINS/3) + 0.5d0) * bsize(1), &
             box(3) + (dble(NBINS/2) + 0.5d0) * bsize(2), &
             box(5) + (dble(NBINS/5) + 0.5d0) * bsize(3) /)
  do iax = 1, 3
    dres = max(bsize(iax), dble(spacing(real(q0(iax),CUSTOM_REAL))))
    q(:) = real(q0(:), CUSTOM_REAL)
    c1 = test_morton_encode_xyz(q(1), q(2), q(3), box)
    ! 3 resolution units away
    q(iax) = real(q0(iax) + 3.d0 * dres, CUSTOM_REAL)
    c2 = test_morton_encode_xyz(q(1), q(2), q(3), box)
    if (c2 == c1) then
      print *, '  FAIL: centers ', 3.d0 * dres, ' m apart along axis ', iax, ' have the same id'
      nfail = nfail + 1
    endif
    ! 0.2 bins away: same bin
    if (dble(spacing(real(q0(iax),CUSTOM_REAL))) < 0.1d0 * bsize(iax)) then
      q(iax) = real(q0(iax) + 0.2d0 * bsize(iax), CUSTOM_REAL)
      c2 = test_morton_encode_xyz(q(1), q(2), q(3), box)
      nsame = nsame + 1
      if (c2 /= c1) then
        print *, '  FAIL: centers 0.2 bins apart along axis ', iax, ' have different ids'
        nfail = nfail + 1
      endif
    endif
  enddo

  end subroutine check_bins

end program test_gf_morton

!
!-------------------------------------------------------------------------------------------------
!
! Local copies of the routines of src/specfem3D/green_function_morton.F90
! (gf_morton_encode_xyz takes gf_bbox from a module there, an argument here)
!

double precision function test_normalize(c, cmin, cmax)

  implicit none
  double precision, intent(in) :: c, cmin, cmax

  if (cmax > cmin) then
    test_normalize = 2.d0 * (c - cmin) / (cmax - cmin) - 1.d0
  else
    test_normalize = 0.d0
  endif

end function test_normalize

!
!-------------------------------------------------------------------------------------------------
!

function test_morton_encode_xyz(x, y, z, bbox) result(morton)

  implicit none

  integer, parameter :: CUSTOM_REAL = 4
  real(kind=CUSTOM_REAL), intent(in) :: x, y, z
  double precision, intent(in) :: bbox(6)
  integer(8) :: morton

  real(kind=CUSTOM_REAL) :: cx, cy, cz
  integer(8), external :: test_morton_encode
  double precision, external :: test_normalize

  cx = real(test_normalize(dble(x), bbox(1), bbox(2)), kind=CUSTOM_REAL)
  cy = real(test_normalize(dble(y), bbox(3), bbox(4)), kind=CUSTOM_REAL)
  cz = real(test_normalize(dble(z), bbox(5), bbox(6)), kind=CUSTOM_REAL)

  morton = test_morton_encode(cx, cy, cz)

end function test_morton_encode_xyz

!
!-------------------------------------------------------------------------------------------------
!

function test_morton_encode(cx, cy, cz) result(morton)

  implicit none

  integer, parameter :: CUSTOM_REAL = 4
  real(kind=CUSTOM_REAL), intent(in) :: cx, cy, cz
  integer(8) :: morton
  integer(8) :: ix, iy, iz

  integer(8), external :: test_spread_bits

  integer, parameter :: MORTON_BITS = 21
  integer, parameter :: MORTON_BINS = 2**MORTON_BITS

  ix = int((real(cx) + 1.0) * 0.5 * real(MORTON_BINS - 1), 8)
  iy = int((real(cy) + 1.0) * 0.5 * real(MORTON_BINS - 1), 8)
  iz = int((real(cz) + 1.0) * 0.5 * real(MORTON_BINS - 1), 8)

  ix = max(int(0, 8), min(ix, int(MORTON_BINS - 1, 8)))
  iy = max(int(0, 8), min(iy, int(MORTON_BINS - 1, 8)))
  iz = max(int(0, 8), min(iz, int(MORTON_BINS - 1, 8)))

  morton = ior(ior(test_spread_bits(ix), ishft(test_spread_bits(iy), 1)), &
               ishft(test_spread_bits(iz), 2))

end function test_morton_encode

!
!-------------------------------------------------------------------------------------------------
!

function test_spread_bits(v) result(spread)

  implicit none
  integer(8), intent(in) :: v
  integer(8) :: spread

  spread = v
  spread = iand(ior(spread, ishft(spread, 32)), int(Z'001F00000000FFFF', 8))
  spread = iand(ior(spread, ishft(spread, 16)), int(Z'001F0000FF0000FF', 8))
  spread = iand(ior(spread, ishft(spread,  8)), int(Z'100F00F00F00F00F', 8))
  spread = iand(ior(spread, ishft(spread,  4)), int(Z'10C30C30C30C30C3', 8))
  spread = iand(ior(spread, ishft(spread,  2)), int(Z'1249249249249249', 8))

end function test_spread_bits

!
!-------------------------------------------------------------------------------------------------
!

subroutine test_sort_codes(n, codes, isort)

  implicit none

  integer, intent(in) :: n
  integer(8), dimension(n), intent(in) :: codes
  integer, dimension(n), intent(out) :: isort

  integer :: i, iend, itmp

  do i = 1, n
    isort(i) = i
  enddo
  if (n < 2) return

  do i = n / 2, 1, -1
    call sift_down(i, n)
  enddo
  do iend = n, 2, -1
    itmp = isort(1)
    isort(1) = isort(iend)
    isort(iend) = itmp
    call sift_down(1, iend - 1)
  enddo

  contains

    subroutine sift_down(istart, iend_heap)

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

    end subroutine sift_down

end subroutine test_sort_codes
