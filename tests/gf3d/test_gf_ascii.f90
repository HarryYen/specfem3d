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
!---- test_gf_ascii -- the files `xgf3d --seis --format ascii` writes
!----
!---- They must be the solver's: NET.STA.CHA.semd, two columns written
!---- list-directed in single precision (write_output_ASCII_or_binary.f90),
!---- and the numbers in them must be get_partials'. The partials are the same
!---- with the parameter's name appended.
!----
!---- The expected channel names come from the runner, spelled out, and the
!---- expected lines from a list-directed write here: nothing of the writer
!---- is reused.
!----
!---- usage: test_gf_ascii <GFDB> <CMTSOLUTION> <directory> <chaN> <chaE> <chaZ>
!----

  program test_gf_ascii

  use gf3d

  implicit none

  character(len=512) :: dbpath,cmtpath,outdir,arg,filename
  character(len=3), dimension(3) :: cha
  type(t_gfdb) :: db
  type(t_gf_source) :: src
  double precision, dimension(:,:,:), allocatable :: synt
  double precision, dimension(:,:,:,:), allocatable :: dp
  double precision, dimension(:), allocatable :: t
  double precision :: t0
  integer :: ierr,nfail,ista,ic,ip,nbad,nfiles

  nfail = 0

  if (command_argument_count() < 6) then
    write(*,'(a)') 'usage: test_gf_ascii <GFDB> <CMTSOLUTION> <directory> <chaN> <chaE> <chaZ>'
    stop 1
  endif
  call get_command_argument(1,dbpath)
  call get_command_argument(2,cmtpath)
  call get_command_argument(3,outdir)
  do ic = 1,3
    call get_command_argument(3+ic,arg)
    cha(ic) = arg(1:3)
  enddo

  write(*,'(a)') ''
  write(*,'(a)') 'test_gf_ascii'
  write(*,'(a)') ''
  write(*,'(a,a)') '  database = ',trim(dbpath)
  write(*,'(a,a)') '  files    = ',trim(outdir)

  call gf_open(dbpath,db,ierr)
  if (ierr /= GF_OK) call die('gf_open')
  call gf_read_source(db,cmtpath,src,ierr)
  if (ierr /= GF_OK) call die('gf_read_source')
  call gf_default_t0(src,t0,ierr)
  if (ierr /= GF_OK) call die('gf_default_t0')
  call get_partials(db,src,t0,2,synt,dp,ierr,t)
  if (ierr /= GF_OK) call die('get_partials')

  nbad = 0
  nfiles = 0
  do ista = 1,db%nstations
    do ic = 1,GF_NCOMP
      filename = trim(outdir)//'/'//trim(db%stations(ista)%id)//'.'//cha(ic)//'.semd'
      call compare_file(filename,synt(ista,ic,:))
      do ip = 1,GF_NDP_LOC
        call compare_file(trim(filename)//'.'//GF_DP_NAME(ip),dp(ip,ista,ic,:))
      enddo
    enddo
  enddo
  write(*,'(a,i0,a,i0,a)') '  ',nfiles,' files compared, ',size(t),' samples each'
  call check('every file exists and is the solver''s format',nbad == 0)
  call check('every file was looked at',nfiles == db%nstations*GF_NCOMP*(1+GF_NDP_LOC))
  call check('the traces are not all zero',maxval(abs(synt)) > 0.d0)

  call gf_release(db)

  write(*,'(a)') ''
  if (nfail /= 0) then
    write(*,'(a,i0,a)') 'test_gf_ascii: ',nfail,' assertion(s) FAILED'
    stop 1
  endif
  write(*,'(a)') 'test_gf_ascii: all assertions passed'

  contains

!
!-------------------------------------------------------------------------------------------------
!

  subroutine compare_file(name,x)

! the file line by line against (t,x) written list-directed; the first
! difference of a file is printed, and counts it as bad

  implicit none

  character(len=*), intent(in) :: name
  double precision, dimension(:), intent(in) :: x

  ! local parameters
  character(len=200) :: line,want
  integer :: iunit,ios,it

  nfiles = nfiles + 1

  open(newunit=iunit,file=trim(name),status='old',action='read',iostat=ios)
  if (ios /= 0) then
    write(*,'(a,a)') '  missing: ',trim(name)
    nbad = nbad + 1
    return
  endif

  do it = 1,size(x)
    read(iunit,'(a)',iostat=ios) line
    write(want,*) real(t(it)),real(x(it))
    if (ios /= 0 .or. line /= want) then
      write(*,'(a,a,a,i0)') '  differs: ',trim(name),' at line ',it
      write(*,'(a,a)') '    file: ',trim(line)
      write(*,'(a,a)') '    want: ',trim(want)
      nbad = nbad + 1
      close(iunit)
      return
    endif
  enddo

  ! and nothing after the last sample
  read(iunit,'(a)',iostat=ios) line
  if (ios == 0) then
    write(*,'(a,a)') '  too long: ',trim(name)
    nbad = nbad + 1
  endif
  close(iunit)

  end subroutine compare_file

!
!-------------------------------------------------------------------------------------------------
!

  subroutine check(what,ok)

  implicit none
  character(len=*), intent(in) :: what
  logical, intent(in) :: ok

  if (ok) then
    write(*,'(a,a)') '  ok   ',what
  else
    write(*,'(a,a)') '  FAIL ',what
    nfail = nfail + 1
  endif

  end subroutine check

!
!-------------------------------------------------------------------------------------------------
!

  subroutine die(what)

  implicit none
  character(len=*), intent(in) :: what

  write(*,'(a,a,a,a)') '  ',what,' failed: ',trim(gf_errmsg)
  stop 1

  end subroutine die

  end program test_gf_ascii
