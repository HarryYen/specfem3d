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

  subroutine gf_detect_force_component()

! Detects which force component (N/E/Z) is being simulated and extracts
! the station identity from the FORCESOLUTION header.
!
! Called after setup_sources() when GF_DATABASE_ENABLED = .true.
! At that point, comp_dir_vect_source_E/N/Z_UP have already been read
! and broadcast to all ranks, and the force has been located.
!
! Note: the FORCESOLUTION gives the direction as E, N, Z_UP; the database
!       stores the force components in the order N=1, E=2, Z=3 (as globe).

  use constants, only: IIN,IMAIN,MAX_STRING_LEN,TINYVAL,IN_DATA_FILES

  use shared_parameters, only: NSOURCES,HAS_FINITE_FAULT_SOURCE

  use specfem_par, only: myrank,OUTPUT_FILES, &
    comp_dir_vect_source_E,comp_dir_vect_source_N,comp_dir_vect_source_Z_UP, &
    islice_selected_source,ispec_selected_source,factor_force_source

  use specfem_par_elastic, only: ispec_is_elastic

  use green_function_par, only: gf_force_component,gf_network_name,gf_station_name, &
    gf_station_lat,gf_station_lon,gf_station_depth,gf_station_xyz,gf_factor_force_source

  implicit none

  ! local variables
  character(len=MAX_STRING_LEN) :: string,header_line,FORCESOLUTION
  integer :: ier,idot,ipos
  logical :: has_N,has_E,has_Z
  integer :: ncomp

  ! validate: GF database requires exactly one source
  if (NSOURCES /= 1 .or. HAS_FINITE_FAULT_SOURCE) then
    stop 'Error: GF_DATABASE_ENABLED requires exactly 1 source (NSOURCES must be 1, no finite-fault source)'
  endif

  ! the station force must be in an elastic element
  if (myrank == islice_selected_source(1)) then
    if (.not. ispec_is_elastic(ispec_selected_source(1))) &
      call exit_MPI(myrank,'Error: GF_DATABASE_ENABLED requires the station force to be in an elastic element')
  endif

  ! detect force component from direction vectors (available on all ranks after broadcast)
  has_N = abs(comp_dir_vect_source_N(1)) > TINYVAL
  has_E = abs(comp_dir_vect_source_E(1)) > TINYVAL
  has_Z = abs(comp_dir_vect_source_Z_UP(1)) > TINYVAL

  ncomp = 0
  if (has_N) ncomp = ncomp + 1
  if (has_E) ncomp = ncomp + 1
  if (has_Z) ncomp = ncomp + 1

  if (ncomp /= 1) then
    print *, 'Error: GF database requires exactly one nonzero force direction component'
    print *, '  comp_dir_vect_source_N = ', comp_dir_vect_source_N(1)
    print *, '  comp_dir_vect_source_E = ', comp_dir_vect_source_E(1)
    print *, '  comp_dir_vect_source_Z_UP = ', comp_dir_vect_source_Z_UP(1)
    stop 'Error: GF_DATABASE_ENABLED requires exactly one nonzero force component (N, E, or Z)'
  endif

  ! force magnitude (available on all ranks)
  gf_factor_force_source = factor_force_source(1)

  if (has_N) gf_force_component = 1
  if (has_E) gf_force_component = 2
  if (has_Z) gf_force_component = 3

  ! parse station identity from FORCESOLUTION header (rank 0 only, then broadcast)
  if (myrank == 0) then
    FORCESOLUTION = IN_DATA_FILES(1:len_trim(IN_DATA_FILES))//'FORCESOLUTION'

    open(unit=IIN,file=trim(FORCESOLUTION),status='old',action='read',iostat=ier)
    if (ier /= 0) then
      print *,'Error opening file: ',trim(FORCESOLUTION)
      stop 'Error opening FORCESOLUTION file for GF station detection'
    endif

    ! read header line (e.g., "FORCE  IU.SJG")
    read(IIN,"(a)") header_line
    ! skip empty lines
    do while (len_trim(header_line) == 0)
      read(IIN,"(a)") header_line
    enddo

    ! skip time shift line
    read(IIN,"(a)") string
    ! skip f0/hdur line
    read(IIN,"(a)") string

    ! read latitude
    read(IIN,"(a)") string
    ipos = index(string,':')
    if (ipos > 1 .and. ipos < len_trim(string)) then
      read(string(ipos+1:len_trim(string)),*) gf_station_lat
    else
      read(string(10:len_trim(string)),*) gf_station_lat
    endif

    ! read longitude
    read(IIN,"(a)") string
    ipos = index(string,':')
    if (ipos > 1 .and. ipos < len_trim(string)) then
      read(string(ipos+1:len_trim(string)),*) gf_station_lon
    else
      read(string(11:len_trim(string)),*) gf_station_lon
    endif

    ! read depth
    read(IIN,"(a)") string
    ipos = index(string,':')
    if (ipos > 1 .and. ipos < len_trim(string)) then
      read(string(ipos+1:len_trim(string)),*) gf_station_depth
    else
      read(string(7:len_trim(string)),*) gf_station_depth
    endif

    close(IIN)

    ! mesh coordinates of the located force, as written by locate_source()
    open(unit=IIN,file=trim(OUTPUT_FILES)//'/output_list_sources.txt',status='old',action='read',iostat=ier)
    if (ier /= 0) stop 'Error opening output_list_sources.txt for GF station position'
    read(IIN,*,iostat=ier) gf_station_xyz(1),gf_station_xyz(2),gf_station_xyz(3)
    if (ier /= 0) stop 'Error reading output_list_sources.txt for GF station position'
    close(IIN)

    ! extract station identity from the saved header line
    ! header format: "FORCE  IU.SJG" or "FORCE  001"
    ! skip the first 5 characters ("FORCE"), then trim leading spaces
    string = adjustl(header_line(6:))

    ! split on '.' to get network and station
    idot = index(trim(string), '.')
    if (idot > 0) then
      gf_network_name = string(1:idot-1)
      gf_station_name = string(idot+1:len_trim(string))
    else
      ! no dot found — use entire label as station name, empty network
      gf_network_name = ''
      gf_station_name = trim(string)
    endif
    if (len_trim(gf_station_name) == 0) &
      stop 'Error: GF_DATABASE_ENABLED requires a station name on the first FORCESOLUTION line (e.g. FORCE  NET.STA)'

    ! user output
    write(IMAIN,*)
    write(IMAIN,*) 'Green function database:'
    write(IMAIN,*) '  network: ', trim(gf_network_name)
    write(IMAIN,*) '  station: ', trim(gf_station_name)
    write(IMAIN,*) '  located at (x,y,z): ', gf_station_xyz(:)
    if (gf_force_component == 1) then
      write(IMAIN,*) '  force component: N (1)'
    else if (gf_force_component == 2) then
      write(IMAIN,*) '  force component: E (2)'
    else
      write(IMAIN,*) '  force component: Z (3)'
    endif
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! broadcast station identity and location to all ranks
  call bcast_all_ch_array(gf_network_name, 1, 8)
  call bcast_all_ch_array(gf_station_name, 1, 32)
  call bcast_all_singledp(gf_station_lat)
  call bcast_all_singledp(gf_station_lon)
  call bcast_all_singledp(gf_station_depth)
  call bcast_all_dp(gf_station_xyz,3)

  end subroutine gf_detect_force_component
