program decompose_mesh
!
! Purpose:
!   Domain decomposition of a freeCappuccino case (native polyMesh format + initial fields in 0/) for SPMD
!   (single program, multiple data) runs with MPI.
!
! Description:
!   The cells are partitioned into nparts subdomains. Every subdomain becomes a complete, stand-alone native case
!   in the directory processor<rank>/ of the case (rank = 0..nparts-1):
!
!     processorN/polyMesh/points, faces, owner, neighbour, boundary, size, cells   - the subdomain mesh
!     processorN/polyMesh/process   - ranks of the neighbouring subdomains, one line per 'process' patch
!                                     (the format of the legacy src-par code)
!     processorN/polyMesh/cellmap   - global (1-based) index of every local cell
!     processorN/polyMesh/facemap   - global (1-based) index of every local face (for a face on a process
!                                     boundary: the inner face of the undecomposed mesh)
!     processorN/0/<field>          - the initial fields of 0/, restricted to the subdomain
!
!   Numbering: local cells, inner faces, boundary faces and points keep the relative order of the global mesh,
!   so the bandwidth/locality of the original numbering is kept. All boundary patches of the global mesh are
!   kept in every subdomain, in the same order (some may have zero faces), so a boundary region has the same
!   index on every process. They are followed by one patch of type 'process' per neighbouring subdomain,
!   named procBoundary<p>to<q>, in increasing order of the neighbour rank q. The faces of a process patch are the
!   inner faces of the global mesh between the two subdomains, ordered by their global index - the same order
!   on both sides, which is what the halo exchange relies on. Each side owns the face: where the local cell was
!   the global neighbour, the node order of the face is reversed (outward normal).
!   In the field files the process patches get the boundary type 'process' (no data).
!
!   Partitioning methods:
!     'metis' - multilevel k-way (nparts > 8) or recursive bisection (nparts <= 8) graph partitioning of the
!               cell-to-cell graph with METIS (Karypis & Kumar, SIAM J. Sci. Comput. 20 (1998) 359-392),
!               contiguous parts. Minimises the edge cut, i.e. the number of process faces (communication
!               volume) at a given load balance. Default when the tool is built with -DMETIS -lmetis.
!     'rib'   - recursive inertial bisection: the cell centres of a part are split by the plane normal to the
!               principal axis of inertia, at the weighted median (any nparts). Default without METIS.
!     'rcb'   - recursive coordinate bisection (split normal to the longest extent of the part).
!
!     'file=<name>' - the part (0-based) of every cell is read from the file <name>, one line per cell, for example the
!               partition by the refinement tree written by the application amr (amr/partition).
!
!   Restart file ('restart' as the last argument): the restart file of the case (the undecomposed one, in the case
!   directory) is split in processorN/restart: fields, fluxes and wall face fields go to the cells and faces of the
!   subdomain (the halo slots of the process faces get the values of the neighbouring cells). The records are recognised
!   by their size (numTotal reals: field, numFaces: mass flux, number of wall faces: wall field, anything else is
!   copied), like in the application amr.
!
!   Reconstruction: 'decomposeMesh reconstruct <nparts> [file]' puts the restart files of processor0..processor<n-1>
!   together in one restart file of the undecomposed mesh (default name restart.reconstructed). Together with the
!   application amr this makes adaptive mesh refinement of parallel runs possible: reconstruct, amr, decompose again with 'restart'.
!
!   Usage (in the case directory):
!     decomposeMesh <nparts> [metis|rib|rcb|file=<name>] [restart]
!     decomposeMesh reconstruct <nparts> [file]
!
!  Author:
!    freeCappuccino contributors.
!
use types
use utils, only: get_unit
#ifdef METIS
use iso_c_binding, only: c_int, c_ptr, c_null_ptr
#endif

implicit none

! Global mesh
integer :: nn, nc, nfi, nfb, nf
real(dp), allocatable :: px(:,:)                 ! points (3,nn)
integer,  allocatable :: fptr(:), fnod(:)         ! face nodes (CSR, 1-based node numbers)
integer,  allocatable :: own(:), nei(:)
integer :: nbnd
character(len=64), allocatable :: bname(:), btype(:)
integer, allocatable :: bnf(:), bstart(:)
logical :: have_cells
integer,  allocatable :: ctype(:), cptr(:), cnod(:)   ! cells file (VTK type, 0-based node numbers)
real(dp), allocatable :: cxc(:,:)                     ! approximate cell centres (3,nc)

! Partition
integer :: nparts
character(len=16) :: method
integer, allocatable :: part(:)

integer :: i, ios
character(len=64) :: arg
character(len=256) :: partfile = ''
logical :: split_restart = .false.
type rec_t
  integer(1), allocatable :: raw(:)
end type
type(rec_t), allocatable :: grec(:)          ! records of the global restart file
integer :: ngrec = 0
integer, allocatable :: gwall(:)             ! wall face number of the global faces (0: not a wall face)
integer :: nwallG = 0

!
! > Arguments
!
if ( command_argument_count() < 1 ) then
  write(*,'(a)') '  Usage: decomposeMesh <nparts> [metis|rib|rcb]'
  stop
endif
call get_command_argument( 1, arg )
if ( trim(arg) == 'reconstruct' ) then
  if ( command_argument_count() < 2 ) then
    write(*,'(a)') '  Usage: decomposeMesh reconstruct <nparts> [file]'
    stop
  endif
  call get_command_argument( 2, arg )
  read( arg, *, iostat=ios ) nparts
  if ( ios /= 0 .or. nparts < 1 ) then
    write(*,'(a)') '  decomposeMesh: the number of parts must be a positive integer'
    stop
  endif
  partfile = 'restart.reconstructed'
  if ( command_argument_count() > 2 ) call get_command_argument( 3, partfile )
  call read_global_mesh
  call reconstruct_restart
  stop
endif
read( arg, *, iostat=ios ) nparts
if ( ios /= 0 .or. nparts < 1 ) then
  write(*,'(a)') '  decomposeMesh: the number of parts must be a positive integer'
  stop
endif
#ifdef METIS
method = 'metis'
#else
method = 'rib'
#endif
do i = 2, command_argument_count()
  call get_command_argument( i, arg )
  if ( trim(arg) == 'restart' ) then
    split_restart = .true.
  elseif ( arg(1:5) == 'file=' ) then
    method = 'file'
    partfile = arg(6:)
  else
    method = arg
  endif
enddo
select case ( method )
  case ( 'rib', 'rcb' )
  case ( 'file' )
  case ( 'metis' )
#ifndef METIS
    write(*,'(a)') "  decomposeMesh: built without METIS (-DMETIS -lmetis), use 'rib' or 'rcb'"
    stop
#endif
  case default
    write(*,'(a)') "  decomposeMesh: unknown method '"//trim(method)//"' (metis, rib, rcb)"
    stop
end select

write(*,'(a)') ' '
write(*,'(a,i0,a)') '  decomposeMesh: ', nparts, ' parts, method '//trim(method)
write(*,'(a)') ' '

call read_global_mesh

!
! > Partition the cells
!
allocate( part(nc) )
if ( nparts == 1 ) then
  part = 0
else
  select case ( method )
#ifdef METIS
    case ( 'metis' )
      call partition_metis
#endif
    case ( 'rib' )
      call partition_bisection( .true. )
    case ( 'rcb' )
      call partition_bisection( .false. )
    case ( 'file' )
      call partition_from_file
  end select
endif

! AMI interfaces: the cells on both sides of the interface of the patches of type 'ami' go to one part (the interface of
! the solver is built from the complete patches).
if ( nparts > 1 ) call colocate_ami

do i = 0, nparts-1
  if ( count( part == i ) == 0 ) then
    write(*,'(a,i0,a)') '  decomposeMesh: part ', i, ' is empty - use fewer parts'
    stop
  endif
enddo

call report_partition

if ( split_restart ) call read_global_restart

!
! > Write the subdomains
!
do i = 0, nparts-1
  call write_subdomain( i )
enddo

write(*,'(a)') ' '
write(*,'(a,i0,a)') '  decomposeMesh: done, run with  mpirun -np ', nparts, ' <solver>-mpi <input>'
write(*,'(a)') ' '

contains


!=======================================================================================================
! Reading
!=======================================================================================================

subroutine read_global_mesh
  implicit none
  integer :: u, k, n, iface, j, nline, ic
  integer :: tmp(64)
  character(len=512) :: line

  call get_unit( u )
  open( unit=u, file='polyMesh/size', status='old', iostat=ios )
  if ( ios /= 0 ) then
    write(*,'(a)') '  decomposeMesh: polyMesh/size not found - run in a case directory with a native mesh'
    stop
  endif
  read(u,*) nn
  read(u,*) nc
  read(u,*) nfi
  read(u,*) nfb
  read(u,*) nf
  close(u)
  if ( nfb /= nf - nfi ) then
    write(*,'(a)') '  decomposeMesh: inconsistent polyMesh/size'
    stop
  endif

  ! Points
  allocate( px(3,nn) )
  open( unit=u, file='polyMesh/points', status='old' )
  do i = 1, nn
    read(u,*) px(:,i)
  enddo
  close(u)

  ! Faces (CSR)
  allocate( fptr(nf+1) )
  open( unit=u, file='polyMesh/faces', status='old' )
  fptr(1) = 1
  do iface = 1, nf
    read(u,*) n
    fptr(iface+1) = fptr(iface) + n
  enddo
  allocate( fnod(fptr(nf+1)-1) )
  rewind(u)
  do iface = 1, nf
    read(u,*) n, fnod(fptr(iface):fptr(iface+1)-1)
  enddo
  close(u)

  ! Owner, neighbour
  allocate( own(nf), nei(nfi) )
  open( unit=u, file='polyMesh/owner', status='old' )
  do iface = 1, nf
    read(u,*) own(iface)
  enddo
  close(u)
  open( unit=u, file='polyMesh/neighbour', status='old' )
  do iface = 1, nfi
    read(u,*) nei(iface)
  enddo
  close(u)

  ! Boundary
  open( unit=u, file='polyMesh/boundary', status='old' )
  nbnd = 0
  do
    read(u,'(a)',iostat=ios) line
    if ( ios /= 0 ) exit
    line = adjustl(line)
    if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    nbnd = nbnd + 1
  enddo
  allocate( bname(nbnd), btype(nbnd), bnf(nbnd), bstart(nbnd) )
  rewind(u)
  k = 0
  do
    read(u,'(a)',iostat=ios) line
    if ( ios /= 0 ) exit
    line = adjustl(line)
    if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    k = k + 1
    read(line,*) bname(k), btype(k), bnf(k), bstart(k)
    if ( btype(k) == 'periodic' .or. btype(k) == 'process' ) then
      write(*,'(a)') "  decomposeMesh: boundary type '"//trim(btype(k))//"' is not supported"
      stop
    endif
  enddo
  close(u)
  if ( sum(bnf) /= nfb ) then
    write(*,'(a)') '  decomposeMesh: the boundary patches do not cover all boundary faces'
    stop
  endif

  ! Cells file (for ParaView output; optional)
  open( unit=u, file='polyMesh/cells', status='old', iostat=ios )
  have_cells = ( ios == 0 )
  if ( have_cells ) then
    allocate( ctype(nc), cptr(nc+1) )
    cptr(1) = 1
    do ic = 1, nc
      read(u,*) ctype(ic)
      cptr(ic+1) = cptr(ic) + vtk_nodes( ctype(ic) )
    enddo
    allocate( cnod(cptr(nc+1)-1) )
    rewind(u)
    do ic = 1, nc
      nline = vtk_nodes( ctype(ic) )
      read(u,*) j, tmp(1:nline)
      cnod(cptr(ic):cptr(ic+1)-1) = tmp(1:nline)
    enddo
    close(u)
  else
    write(*,'(a)') '  decomposeMesh: no polyMesh/cells file - the subdomains will have none either'
  endif

  ! Approximate cell centres: mean of the face centres (node averages) of each cell
  block
    real(dp), allocatable :: cnt(:)
    real(dp) :: fc(3)
    allocate( cxc(3,nc), cnt(nc) )
    cxc = 0.0_dp; cnt = 0.0_dp
    do iface = 1, nf
      fc = 0.0_dp
      do j = fptr(iface), fptr(iface+1)-1
        fc = fc + px(:,fnod(j))
      enddo
      fc = fc/real(fptr(iface+1)-fptr(iface),dp)
      cxc(:,own(iface)) = cxc(:,own(iface)) + fc; cnt(own(iface)) = cnt(own(iface)) + 1.0_dp
      if ( iface <= nfi ) then
        cxc(:,nei(iface)) = cxc(:,nei(iface)) + fc; cnt(nei(iface)) = cnt(nei(iface)) + 1.0_dp
      endif
    enddo
    do ic = 1, nc
      cxc(:,ic) = cxc(:,ic)/max(cnt(ic),1.0_dp)
    enddo
  end block

  write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') '  Global mesh: points ', nn, ', cells ', nc, ', faces ', nf, &
                                        ' (inner ', nfi, ', boundary ', nfb
  write(*,'(a,i0)') '  Boundary patches: ', nbnd

end subroutine


integer function vtk_nodes(t)
! Number of nodes of a VTK cell type
  implicit none
  integer, intent(in) :: t
  select case ( t )
    case ( 10 ); vtk_nodes = 4     ! tetra
    case ( 12 ); vtk_nodes = 8     ! hexahedron
    case ( 13 ); vtk_nodes = 6     ! wedge
    case ( 14 ); vtk_nodes = 5     ! pyramid
    case ( 5 );  vtk_nodes = 3     ! triangle
    case ( 9 );  vtk_nodes = 4     ! quad
    case default
      write(*,'(a,i0)') '  decomposeMesh: unsupported VTK cell type in polyMesh/cells: ', t
      stop
  end select
end function


!=======================================================================================================
! Partitioning
!=======================================================================================================

subroutine partition_from_file
  implicit none
  integer :: u, k
  call get_unit( u )
  open( unit=u, file=trim(partfile), status='old', iostat=ios )
  if ( ios /= 0 ) then
    write(*,'(a)') '  decomposeMesh: partition file '//trim(partfile)//' not found'
    stop
  endif
  do k = 1, nc
    read(u,*,iostat=ios) part(k)
    if ( ios /= 0 ) then
      write(*,'(a)') '  decomposeMesh: partition file '//trim(partfile)//' is too short'
      stop
    endif
  enddo
  close(u)
  if ( minval(part) < 0 .or. maxval(part) >= nparts ) then
    write(*,'(a)') '  decomposeMesh: partition file '//trim(partfile)//' has parts outside 0..nparts-1'
    stop
  endif
end subroutine


!=======================================================================================================
! Restart files
!=======================================================================================================

subroutine read_records( fname, nrec, rec, ok )
!
! Records of an unformatted sequential file (4 byte record markers) as bytes.
!
  implicit none
  character(len=*), intent(in) :: fname
  integer, intent(out) :: nrec
  type(rec_t), allocatable, intent(out) :: rec(:)
  logical, intent(out) :: ok
  type(rec_t), allocatable :: tmp(:)
  integer :: u, n, n2, ios
  integer(1), allocatable :: raw(:)

  nrec = 0
  allocate( rec(64) )
  call get_unit( u )
  open( unit=u, file=trim(fname), status='old', access='stream', form='unformatted', iostat=ios )
  ok = ( ios == 0 )
  if ( .not. ok ) return
  do
    read(u,iostat=ios) n
    if ( ios /= 0 ) exit
    allocate( raw(n) )
    read(u,iostat=ios) raw
    if ( ios /= 0 ) then
      write(*,'(a)') '  decomposeMesh: restart file '//trim(fname)//' is truncated'
      stop
    endif
    read(u,iostat=ios) n2
    if ( ios /= 0 .or. n2 /= n ) then
      write(*,'(a)') '  decomposeMesh: record markers of '//trim(fname)//' do not match'
      stop
    endif
    nrec = nrec + 1
    if ( nrec > size(rec) ) then
      allocate( tmp(2*size(rec)) )
      tmp(1:size(rec)) = rec
      call move_alloc( tmp, rec )
    endif
    call move_alloc( raw, rec(nrec)%raw )
  enddo
  close(u)
end subroutine


subroutine write_records( fname, nrec, rec )
  implicit none
  character(len=*), intent(in) :: fname
  integer, intent(in) :: nrec
  type(rec_t), intent(in) :: rec(:)
  integer :: u, k, n
  call get_unit( u )
  open( unit=u, file=trim(fname), status='replace', access='stream', form='unformatted' )
  do k = 1, nrec
    n = size( rec(k)%raw )
    write(u) n
    write(u) rec(k)%raw
    write(u) n
  enddo
  close(u)
end subroutine


integer function record_kind( nbytes, nTot, nFace, nWall )
!
! 1: field (numTotal reals), 2: flux (numFaces reals), 3: wall face field, 0: anything else.
!
  implicit none
  integer, intent(in) :: nbytes, nTot, nFace, nWall
  record_kind = 0
  if ( nbytes == 8*nTot ) then
    record_kind = 1
  elseif ( nbytes == 8*nFace ) then
    record_kind = 2
  elseif ( nbytes == 8*nWall ) then
    record_kind = 3
  endif
end function


subroutine global_wall_numbers
  implicit none
  integer :: ib, j
  allocate( gwall(nf) )
  gwall = 0
  nwallG = 0
  do ib = 1, nbnd
    if ( trim(btype(ib)) /= 'wall' ) cycle
    do j = 1, bnf(ib)
      nwallG = nwallG + 1
      gwall( bstart(ib)+j ) = nwallG
    enddo
  enddo
end subroutine


subroutine read_global_restart
  implicit none
  logical :: ok
  call read_records( 'restart', ngrec, grec, ok )
  if ( .not. ok ) then
    write(*,'(a)') "  decomposeMesh: 'restart' given, but the file restart of the case directory cannot be read"
    stop
  endif
  call global_wall_numbers
  if ( nc + nfb == nf ) then
    write(*,'(a)') '  decomposeMesh: numTotal equals numFaces, the records of the restart file cannot be recognised by size'
    stop
  endif
  write(*,'(a,i0,a)') '  Restart file: ', ngrec, ' records'
end subroutine


subroutine split_restart_file( dir, ncl, nfil, nfl, gcell, lface, fdir )
!
! Restart file of one subdomain from the global one (see the header).
!
  implicit none
  character(len=*), intent(in) :: dir
  integer, intent(in) :: ncl, nfil, nfl, gcell(:), lface(:), fdir(:)

  type(rec_t), allocatable :: lrec(:)
  real(dp), allocatable :: g(:), l(:)
  integer :: r, k, j, n, kind, nwl, gf, other

  allocate( lrec(ngrec) )

  nwl = 0
  do k = nfil+1, nfl
    if ( gwall(lface(k)) > 0 ) nwl = nwl + 1
  enddo

  do r = 1, ngrec
    n = size( grec(r)%raw )
    kind = record_kind( n, nc+nfb, nf, nwallG )
    select case ( kind )
      case ( 1 )
        allocate( g(nc+nfb), l(ncl+nfl-nfil) )
        g = transfer( grec(r)%raw, g )
        do k = 1, ncl
          l(k) = g(gcell(k))
        enddo
        do j = 1, nfl-nfil
          gf = lface(nfil+j)
          if ( gf > nfi ) then
            l(ncl+j) = g(nc+gf-nfi)
          else
            ! process face: the value of the cell on the other side
            if ( fdir(nfil+j) > 0 ) then
              other = nei(gf)
            else
              other = own(gf)
            endif
            l(ncl+j) = g(other)
          endif
        enddo
      case ( 2 )
        allocate( g(nf), l(nfl) )
        g = transfer( grec(r)%raw, g )
        do k = 1, nfl
          l(k) = real(fdir(k),dp) * g(lface(k))
        enddo
      case ( 3 )
        allocate( g(nwallG), l(max(nwl,1)) )
        g = transfer( grec(r)%raw, g )
        j = 0
        do k = nfil+1, nfl
          if ( gwall(lface(k)) > 0 ) then
            j = j + 1
            l(j) = g( gwall(lface(k)) )
          endif
        enddo
      case default
        allocate( lrec(r)%raw(n) )
        lrec(r)%raw = grec(r)%raw
        cycle
    end select
    if ( kind == 3 .and. nwl == 0 ) then
      allocate( lrec(r)%raw(0) )
    else
      allocate( lrec(r)%raw(8*size(l)) )
      lrec(r)%raw = transfer( l, lrec(r)%raw )
    endif
    deallocate( g, l )
  enddo

  call write_records( trim(dir)//'/restart', ngrec, lrec )
end subroutine


subroutine reconstruct_restart
!
! restart files of processor0..processor<nparts-1> -> one restart file of the global mesh (file name in partfile).
!
  implicit none
  integer :: ip, r, k, j, n, kind, u, ios, ncl, nnl, nfil, nfbl, nfl, nrec0, nrecp, ib, nb, m, gf, nwl
  character(len=64) :: dir
  character(len=512) :: line
  logical :: ok
  type(rec_t), allocatable :: rec(:), rec0(:), out(:)
  integer, allocatable :: cmap(:), fmap(:), lown(:), kinds(:)
  integer, allocatable :: pcnt(:), pstart(:)
  character(len=64), allocatable :: ptype(:)
  real(dp), allocatable :: g(:,:), v(:)
  real(dp), allocatable :: gf1(:), gf2(:), gf3(:)

  call global_wall_numbers
  if ( nc + nfb == nf ) then
    write(*,'(a)') '  decomposeMesh: numTotal equals numFaces, the records of the restart file cannot be recognised by size'
    stop
  endif

  allocate( kinds(0) )
  do ip = 0, nparts-1
    write(dir,'(a,i0)') 'processor', ip
    call get_unit( u )
    open( unit=u, file=trim(dir)//'/polyMesh/size', status='old', iostat=ios )
    if ( ios /= 0 ) then
      write(*,'(a)') '  decomposeMesh: '//trim(dir)//'/polyMesh/size not found'
      stop
    endif
    read(u,*) nnl, ncl, nfil, nfbl, nfl
    close(u)

    allocate( cmap(ncl), fmap(nfl), lown(nfl) )
    open( unit=u, file=trim(dir)//'/polyMesh/cellmap', status='old' )
    read(u,'(a)') line
    read(u,*) k
    do k = 1, ncl
      read(u,*) cmap(k)
    enddo
    close(u)
    open( unit=u, file=trim(dir)//'/polyMesh/facemap', status='old' )
    read(u,'(a)') line
    read(u,*) k
    do k = 1, nfl
      read(u,*) fmap(k)
    enddo
    close(u)
    open( unit=u, file=trim(dir)//'/polyMesh/owner', status='old' )
    do k = 1, nfl
      read(u,*) lown(k)
    enddo
    close(u)

    ! Local patches
    nb = 0
    open( unit=u, file=trim(dir)//'/polyMesh/boundary', status='old' )
    do
      read(u,'(a)',iostat=ios) line
      if ( ios /= 0 ) exit
      line = adjustl(line)
      if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
      nb = nb + 1
    enddo
    allocate( ptype(nb), pcnt(nb), pstart(nb) )
    rewind(u)
    k = 0
    do
      read(u,'(a)',iostat=ios) line
      if ( ios /= 0 ) exit
      line = adjustl(line)
      if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
      k = k + 1
      read(line,*) arg, ptype(k), pcnt(k), pstart(k)
    enddo
    close(u)
    nwl = 0
    do ib = 1, nb
      if ( trim(ptype(ib)) == 'wall' ) nwl = nwl + pcnt(ib)
    enddo

    call read_records( trim(dir)//'/restart', nrecp, rec, ok )
    if ( .not. ok ) then
      write(*,'(a)') '  decomposeMesh: '//trim(dir)//'/restart not found'
      stop
    endif

    if ( ip == 0 ) then
      nrec0 = nrecp
      allocate( out(nrec0), rec0(nrec0) )
      deallocate( kinds )
      allocate( kinds(nrec0) )
      do r = 1, nrec0
        n = size( rec(r)%raw )
        kinds(r) = record_kind( n, ncl+nfl-nfil, nfl, nwl )
        select case ( kinds(r) )
          case ( 1 )
            allocate( out(r)%raw(8*(nc+nfb)) )
            out(r)%raw = 0
          case ( 2 )
            allocate( out(r)%raw(8*nf) )
            out(r)%raw = 0
          case ( 3 )
            allocate( out(r)%raw(8*nwallG) )
            out(r)%raw = 0
          case default
            allocate( out(r)%raw(n) )
            out(r)%raw = rec(r)%raw
        end select
      enddo
      allocate( gf1(nc+nfb), gf2(nf), gf3(max(nwallG,1)) )
    elseif ( nrecp /= nrec0 ) then
      write(*,'(a)') '  decomposeMesh: the restart files of the processes have different numbers of records'
      stop
    endif

    do r = 1, nrec0
      n = size( rec(r)%raw )
      if ( record_kind( n, ncl+nfl-nfil, nfl, nwl ) /= kinds(r) ) then
        write(*,'(a)') '  decomposeMesh: a record of '//trim(dir)//'/restart has a size that does not fit the mesh'
        stop
      endif
      select case ( kinds(r) )
        case ( 1 )
          allocate( v(ncl+nfl-nfil) )
          v = transfer( rec(r)%raw, v )
          gf1 = transfer( out(r)%raw, gf1 )
          do k = 1, ncl
            gf1( cmap(k) ) = v(k)
          enddo
          do j = 1, nfl-nfil
            gf = fmap(nfil+j)
            if ( gf > nfi ) gf1( nc+gf-nfi ) = v(ncl+j)
          enddo
          deallocate( out(r)%raw )
          allocate( out(r)%raw(8*(nc+nfb)) )
          out(r)%raw = transfer( gf1, out(r)%raw )
          deallocate( v )
        case ( 2 )
          allocate( v(nfl) )
          v = transfer( rec(r)%raw, v )
          gf2 = transfer( out(r)%raw, gf2 )
          do k = 1, nfl
            gf = fmap(k)
            if ( gf > nfi .or. k <= nfil ) then
              gf2(gf) = v(k)
            elseif ( cmap(lown(k)) == own(gf) ) then
              gf2(gf) = v(k)         ! process face: the side of the global owner
            endif
          enddo
          deallocate( out(r)%raw )
          allocate( out(r)%raw(8*nf) )
          out(r)%raw = transfer( gf2, out(r)%raw )
          deallocate( v )
        case ( 3 )
          if ( nwl > 0 ) then
            allocate( v(nwl) )
            v = transfer( rec(r)%raw, v )
            gf3(1:nwallG) = transfer( out(r)%raw, gf3(1:nwallG) )
            m = 0
            do k = nfil+1, nfl
              gf = fmap(k)
              if ( gwall(gf) > 0 ) then
                m = m + 1
                gf3( gwall(gf) ) = v(m)
              endif
            enddo
            deallocate( out(r)%raw )
            allocate( out(r)%raw(8*nwallG) )
            out(r)%raw = transfer( gf3(1:nwallG), out(r)%raw )
            deallocate( v )
          endif
        case default
      end select
    enddo

    deallocate( cmap, fmap, lown, ptype, pcnt, pstart, rec )
  enddo

  call write_records( trim(partfile), nrec0, out )
  write(*,'(a,i0,a)') '  decomposeMesh: restart files of ', nparts, ' processes put together in '//trim(partfile)

end subroutine


subroutine colocate_ami
!
! All the cells that own a face of a patch of type 'ami' are moved to the part that holds most of them. The supermesh of the
! AMI interface connects the cells of the two patches, which have to be in one subdomain (see doc/parallel_cappuccino.md).
!
  implicit none
  integer :: ib, j, f, k, nami, best
  integer, allocatable :: cnt(:)
  logical, allocatable :: amicell(:)

  allocate( amicell(nc), cnt(0:nparts-1) )
  amicell = .false.
  do ib = 1, nbnd
    if ( trim(btype(ib)) /= 'ami' ) cycle
    do j = 1, bnf(ib)
      f = bstart(ib) + j
      amicell(own(f)) = .true.
    enddo
  enddo
  nami = count( amicell )
  if ( nami == 0 ) return

  cnt = 0
  do k = 1, nc
    if ( amicell(k) ) cnt(part(k)) = cnt(part(k)) + 1
  enddo
  best = maxloc( cnt, 1 ) - 1
  do k = 1, nc
    if ( amicell(k) ) part(k) = best
  enddo

  write(*,'(a,i0,a,i0,a,f6.2,a)') '  decomposeMesh: ', nami, ' cells at the AMI interface are in part ', best, ' (', &
                                  100.0*real(nami)/real(nc), ' % of the cells)'

end subroutine


#ifdef METIS
subroutine partition_metis
!
! METIS graph partitioning of the cell-to-cell graph (inner faces), 0-based CSR.
!
  implicit none

  interface
    function METIS_SetDefaultOptions(options) bind(C, name='METIS_SetDefaultOptions') result(ierr)
      import :: c_int
      integer(c_int) :: options(*)
      integer(c_int) :: ierr
    end function
    function METIS_PartGraphKway(nvtxs, ncon, xadj, adjncy, vwgt, vsize, adjwgt, nparts, tpwgts, ubvec, &
                                 options, objval, part) bind(C, name='METIS_PartGraphKway') result(ierr)
      import :: c_int, c_ptr
      integer(c_int) :: nvtxs, ncon, nparts, objval
      integer(c_int) :: xadj(*), adjncy(*), options(*), part(*)
      type(c_ptr), value :: vwgt, vsize, adjwgt, tpwgts, ubvec
      integer(c_int) :: ierr
    end function
    function METIS_PartGraphRecursive(nvtxs, ncon, xadj, adjncy, vwgt, vsize, adjwgt, nparts, tpwgts, ubvec, &
                                      options, objval, part) bind(C, name='METIS_PartGraphRecursive') result(ierr)
      import :: c_int, c_ptr
      integer(c_int) :: nvtxs, ncon, nparts, objval
      integer(c_int) :: xadj(*), adjncy(*), options(*), part(*)
      type(c_ptr), value :: vwgt, vsize, adjwgt, tpwgts, ubvec
      integer(c_int) :: ierr
    end function
  end interface

  integer(c_int), allocatable :: xadj(:), adjncy(:), cpart(:)
  integer(c_int) :: options(40), nv, ncon, np, objval, ierr
  integer, allocatable :: cnt(:)
  integer :: f, a, b

  allocate( cnt(nc), xadj(nc+1), adjncy(2*nfi), cpart(nc) )
  cnt = 0
  do f = 1, nfi
    cnt(own(f)) = cnt(own(f)) + 1
    cnt(nei(f)) = cnt(nei(f)) + 1
  enddo
  xadj(1) = 0
  do a = 1, nc
    xadj(a+1) = xadj(a) + cnt(a)
  enddo
  cnt = 0
  do f = 1, nfi
    a = own(f); b = nei(f)
    adjncy(xadj(a)+cnt(a)+1) = b-1; cnt(a) = cnt(a) + 1
    adjncy(xadj(b)+cnt(b)+1) = a-1; cnt(b) = cnt(b) + 1
  enddo

  ierr = METIS_SetDefaultOptions( options )
  options(12) = 1          ! METIS_OPTION_CONTIG: contiguous parts (no islands - better for the agglomeration)
  nv = nc; ncon = 1; np = nparts
  if ( nparts <= 8 ) then
    ierr = METIS_PartGraphRecursive( nv, ncon, xadj, adjncy, c_null_ptr, c_null_ptr, c_null_ptr, np, &
                                     c_null_ptr, c_null_ptr, options, objval, cpart )
  else
    ierr = METIS_PartGraphKway( nv, ncon, xadj, adjncy, c_null_ptr, c_null_ptr, c_null_ptr, np, &
                                c_null_ptr, c_null_ptr, options, objval, cpart )
  endif
  if ( ierr /= 1 ) then
    ! contiguity cannot always be enforced (e.g. a disconnected mesh): retry without it
    ierr = METIS_SetDefaultOptions( options )
    if ( nparts <= 8 ) then
      ierr = METIS_PartGraphRecursive( nv, ncon, xadj, adjncy, c_null_ptr, c_null_ptr, c_null_ptr, np, &
                                       c_null_ptr, c_null_ptr, options, objval, cpart )
    else
      ierr = METIS_PartGraphKway( nv, ncon, xadj, adjncy, c_null_ptr, c_null_ptr, c_null_ptr, np, &
                                  c_null_ptr, c_null_ptr, options, objval, cpart )
    endif
  endif
  if ( ierr /= 1 ) then
    write(*,'(a,i0)') '  decomposeMesh: METIS failed, error code ', ierr
    stop
  endif
  part = cpart

end subroutine
#endif


subroutine partition_bisection(inertial)
!
! Recursive bisection of the cell centres: inertial (principal axis) or coordinate (longest extent).
!
  implicit none
  logical, intent(in) :: inertial
  integer, allocatable :: ids(:)
  integer :: k
  allocate( ids(nc) )
  do k = 1, nc
    ids(k) = k
  enddo
  call bisect( ids, nparts, 0, inertial )
end subroutine


recursive subroutine bisect(ids, np, p0, inertial)
  implicit none
  integer, intent(inout) :: ids(:)
  integer, intent(in) :: np, p0
  logical, intent(in) :: inertial

  integer :: n, n1, k, d
  real(dp) :: cm(3), a(3,3), ax(3), ev(3,3), lam(3), ext(3)
  real(dp), allocatable :: key(:)
  integer, allocatable :: perm(:), tmp(:)

  n = size(ids)
  if ( np == 1 ) then
    part(ids) = p0
    return
  endif

  cm = 0.0_dp
  do k = 1, n
    cm = cm + cxc(:,ids(k))
  enddo
  cm = cm/n

  if ( inertial ) then
    a = 0.0_dp
    do k = 1, n
      ax = cxc(:,ids(k)) - cm
      do d = 1, 3
        a(:,d) = a(:,d) + ax*ax(d)
      enddo
    enddo
    call jacobi3( a, lam, ev )
    ax = ev(:,maxloc(lam,1))          ! axis of largest spread
  else
    do d = 1, 3
      ext(d) = maxval( cxc(d,ids) ) - minval( cxc(d,ids) )
    enddo
    ax = 0.0_dp
    ax(maxloc(ext,1)) = 1.0_dp
  endif

  allocate( key(n), perm(n), tmp(n) )
  do k = 1, n
    key(k) = dot_product( cxc(:,ids(k)) - cm, ax )
  enddo
  call merge_sort_real( n, key, perm )
  tmp = ids(perm)
  ids = tmp

  n1 = np/2
  k = nint( real(n,dp)*real(n1,dp)/real(np,dp) )
  k = min( max( k, 1 ), n-1 )
  call bisect( ids(1:k), n1, p0, inertial )
  call bisect( ids(k+1:n), np-n1, p0+n1, inertial )

end subroutine


subroutine jacobi3(a0, lam, v)
! Eigenvalues lam and eigenvectors (columns of v) of a symmetric 3x3 matrix, cyclic Jacobi.
  implicit none
  real(dp), intent(in) :: a0(3,3)
  real(dp), intent(out) :: lam(3), v(3,3)
  real(dp) :: a(3,3), r(3,3), th, t, c, s, g
  integer :: sweep, p, q, k
  a = a0
  v = 0.0_dp
  do k = 1, 3
    v(k,k) = 1.0_dp
  enddo
  do sweep = 1, 50
    g = abs(a(1,2)) + abs(a(1,3)) + abs(a(2,3))
    if ( g <= 1.0e-300_dp ) exit
    do p = 1, 2
      do q = p+1, 3
        if ( abs(a(p,q)) <= 1.0e-300_dp ) cycle
        th = ( a(q,q) - a(p,p) )/( 2.0_dp*a(p,q) )
        t = sign( 1.0_dp, th )/( abs(th) + sqrt( th**2 + 1.0_dp ) )
        c = 1.0_dp/sqrt( t**2 + 1.0_dp ); s = t*c
        r = 0.0_dp
        r(1,1) = 1.0_dp; r(2,2) = 1.0_dp; r(3,3) = 1.0_dp
        r(p,p) = c; r(q,q) = c; r(p,q) = s; r(q,p) = -s
        a = matmul( transpose(r), matmul( a, r ) )
        v = matmul( v, r )
      enddo
    enddo
  enddo
  do k = 1, 3
    lam(k) = a(k,k)
  enddo
end subroutine


subroutine merge_sort_real(n, key, perm)
! Stable merge sort: key(perm) ascending.
  implicit none
  integer, intent(in) :: n
  real(dp), intent(in) :: key(n)
  integer, intent(out) :: perm(n)
  integer, allocatable :: tmp(:)
  integer :: width, i, lo, mid, hi, a, b, k
  allocate( tmp(n) )
  do i = 1, n
    perm(i) = i
  enddo
  width = 1
  do while ( width < n )
    lo = 1
    do while ( lo <= n )
      mid = min( lo+width-1, n ); hi = min( lo+2*width-1, n )
      a = lo; b = mid+1; k = lo
      do while ( a <= mid .and. b <= hi )
        if ( key(perm(b)) < key(perm(a)) ) then
          tmp(k) = perm(b); b = b + 1
        else
          tmp(k) = perm(a); a = a + 1
        endif
        k = k + 1
      enddo
      do while ( a <= mid )
        tmp(k) = perm(a); a = a + 1; k = k + 1
      enddo
      do while ( b <= hi )
        tmp(k) = perm(b); b = b + 1; k = k + 1
      enddo
      lo = lo + 2*width
    enddo
    perm = tmp
    width = 2*width
  enddo
end subroutine


subroutine report_partition
  implicit none
  integer :: f, p, ncut, nmin, nmax, nnbmax
  integer, allocatable :: ncell(:)
  logical, allocatable :: conn(:,:)

  allocate( ncell(0:nparts-1), conn(0:nparts-1,0:nparts-1) )
  conn = .false.
  ncut = 0
  do f = 1, nfi
    if ( part(own(f)) /= part(nei(f)) ) then
      ncut = ncut + 1
      conn( part(own(f)), part(nei(f)) ) = .true.
      conn( part(nei(f)), part(own(f)) ) = .true.
    endif
  enddo
  do p = 0, nparts-1
    ncell(p) = count( part == p )
  enddo
  nmin = minval(ncell); nmax = maxval(ncell)
  nnbmax = 0
  do p = 0, nparts-1
    nnbmax = max( nnbmax, count(conn(p,:)) )
  enddo
  write(*,'(a)') ' '
  write(*,'(a,i0,a,i0,a,f6.3)') '  Cells per part: min ', nmin, ', max ', nmax, ', imbalance max/mean = ', &
                                real(nmax,dp)*nparts/real(nc,dp)
  write(*,'(a,i0,a,f6.2,a)') '  Process faces (edge cut): ', ncut, '  (', 100.0_dp*ncut/max(nfi,1), &
                             ' % of the inner faces)'
  write(*,'(a,i0)') '  Max. number of neighbouring parts: ', nnbmax
  write(*,'(a)') ' '

end subroutine


!=======================================================================================================
! Writing a subdomain
!=======================================================================================================

subroutine write_subdomain(ip)
  implicit none
  integer, intent(in) :: ip

  integer, allocatable :: lcell(:), lpoint(:), gcell(:), gpoint(:), lface(:), fdir(:)
  integer, allocatable :: pnb(:), pcnt(:), bloc(:)
  integer :: ncl, nnl, nfil, nfbl, nfl, f, k, j, q, ib, n, u, nproc_nb, ic
  character(len=32) :: dir, pname
  logical, allocatable :: isnb(:)

  write(dir,'(a,i0)') 'processor', ip
  call execute_command_line( 'mkdir -p '//trim(dir)//'/polyMesh '//trim(dir)//'/0' )

  ! Local cells (global order)
  allocate( lcell(nc) )
  lcell = 0
  ncl = 0
  do ic = 1, nc
    if ( part(ic) == ip ) then
      ncl = ncl + 1
      lcell(ic) = ncl
    endif
  enddo
  allocate( gcell(ncl) )
  do ic = 1, nc
    if ( lcell(ic) > 0 ) gcell(lcell(ic)) = ic
  enddo

  ! Faces of the subdomain: lface(k) = global face, fdir(k) = +1 as in the global mesh, -1 reversed
  allocate( lface(nf), fdir(nf), bloc(nbnd) )
  nfl = 0
  do f = 1, nfi
    if ( part(own(f)) == ip .and. part(nei(f)) == ip ) then
      nfl = nfl + 1; lface(nfl) = f; fdir(nfl) = 1
    endif
  enddo
  nfil = nfl
  do ib = 1, nbnd
    bloc(ib) = 0
    do j = 1, bnf(ib)
      f = bstart(ib) + j
      if ( part(own(f)) == ip ) then
        nfl = nfl + 1; lface(nfl) = f; fdir(nfl) = 1
        bloc(ib) = bloc(ib) + 1
      endif
    enddo
  enddo
  ! Process faces: per neighbour part (ascending), global face order
  allocate( isnb(0:nparts-1), pcnt(0:nparts-1) )
  isnb = .false.; pcnt = 0
  do f = 1, nfi
    if ( part(own(f)) == ip .and. part(nei(f)) /= ip ) then
      isnb(part(nei(f))) = .true.; pcnt(part(nei(f))) = pcnt(part(nei(f))) + 1
    elseif ( part(nei(f)) == ip .and. part(own(f)) /= ip ) then
      isnb(part(own(f))) = .true.; pcnt(part(own(f))) = pcnt(part(own(f))) + 1
    endif
  enddo
  nproc_nb = count(isnb)
  allocate( pnb(nproc_nb) )
  k = 0
  do q = 0, nparts-1
    if ( isnb(q) ) then
      k = k + 1; pnb(k) = q
    endif
  enddo
  do k = 1, nproc_nb
    q = pnb(k)
    do f = 1, nfi
      if ( part(own(f)) == ip .and. part(nei(f)) == q ) then
        nfl = nfl + 1; lface(nfl) = f; fdir(nfl) = 1
      elseif ( part(nei(f)) == ip .and. part(own(f)) == q ) then
        nfl = nfl + 1; lface(nfl) = f; fdir(nfl) = -1
      endif
    enddo
  enddo
  nfbl = nfl - nfil

  ! Local points (global order)
  allocate( lpoint(nn) )
  lpoint = 0
  do k = 1, nfl
    f = lface(k)
    do j = fptr(f), fptr(f+1)-1
      lpoint(fnod(j)) = 1
    enddo
  enddo
  if ( have_cells ) then
    do k = 1, ncl
      ic = gcell(k)
      do j = cptr(ic), cptr(ic+1)-1
        lpoint(cnod(j)+1) = 1
      enddo
    enddo
  endif
  nnl = 0
  do j = 1, nn
    if ( lpoint(j) > 0 ) then
      nnl = nnl + 1; lpoint(j) = nnl
    endif
  enddo
  allocate( gpoint(nnl) )
  do j = 1, nn
    if ( lpoint(j) > 0 ) gpoint(lpoint(j)) = j
  enddo

  call get_unit( u )

  ! size
  open( unit=u, file=trim(dir)//'/polyMesh/size', status='replace' )
  write(u,'(i0)') nnl, ncl, nfil, nfbl, nfl
  close(u)

  ! points
  open( unit=u, file=trim(dir)//'/polyMesh/points', status='replace' )
  do j = 1, nnl
    write(u,'(3(es24.16e3,1x))') px(:,gpoint(j))
  enddo
  close(u)

  ! faces
  open( unit=u, file=trim(dir)//'/polyMesh/faces', status='replace' )
  do k = 1, nfl
    f = lface(k)
    n = fptr(f+1) - fptr(f)
    if ( fdir(k) > 0 ) then
      write(u,'(i0,*(1x,i0))') n, ( lpoint(fnod(j)), j = fptr(f), fptr(f+1)-1 )
    else
      write(u,'(i0,*(1x,i0))') n, ( lpoint(fnod(j)), j = fptr(f+1)-1, fptr(f), -1 )
    endif
  enddo
  close(u)

  ! owner
  open( unit=u, file=trim(dir)//'/polyMesh/owner', status='replace' )
  do k = 1, nfl
    f = lface(k)
    if ( fdir(k) > 0 ) then
      write(u,'(i0)') lcell(own(f))
    else
      write(u,'(i0)') lcell(nei(f))
    endif
  enddo
  close(u)

  ! neighbour
  open( unit=u, file=trim(dir)//'/polyMesh/neighbour', status='replace' )
  do k = 1, nfil
    write(u,'(i0)') lcell(nei(lface(k)))
  enddo
  close(u)

  ! boundary
  open( unit=u, file=trim(dir)//'/polyMesh/boundary', status='replace' )
  write(u,'(a)') '# bcName bcType nFaces startFace'
  j = nfil
  do ib = 1, nbnd
    write(u,'(a,1x,a,1x,i0,1x,i0)') trim(bname(ib)), trim(btype(ib)), bloc(ib), j
    j = j + bloc(ib)
  enddo
  do k = 1, nproc_nb
    write(pname,'(a,i0,a,i0)') 'procBoundary', ip, 'to', pnb(k)
    write(u,'(a,1x,a,1x,i0,1x,i0,1x,i0)') trim(pname), 'process', pcnt(pnb(k)), j, pnb(k)
    j = j + pcnt(pnb(k))
  enddo
  close(u)

  ! process: neighbour ranks of the process patches, in patch order
  open( unit=u, file=trim(dir)//'/polyMesh/process', status='replace' )
  write(u,'(a)') '# Neighbour process (rank) of each process patch, in the order of polyMesh/boundary'
  do k = 1, nproc_nb
    write(u,'(i0)') pnb(k)
  enddo
  close(u)

  ! cells
  if ( have_cells ) then
    open( unit=u, file=trim(dir)//'/polyMesh/cells', status='replace' )
    do k = 1, ncl
      ic = gcell(k)
      write(u,'(i0,*(1x,i0))') ctype(ic), ( lpoint(cnod(j)+1)-1, j = cptr(ic), cptr(ic+1)-1 )
    enddo
    close(u)
  endif

  ! cellmap, facemap
  open( unit=u, file=trim(dir)//'/polyMesh/cellmap', status='replace' )
  write(u,'(a,i0)') '# global cell index of each local cell; global number of cells: ', nc
  write(u,'(i0)') nc
  do k = 1, ncl
    write(u,'(i0)') gcell(k)
  enddo
  close(u)
  open( unit=u, file=trim(dir)//'/polyMesh/facemap', status='replace' )
  write(u,'(a,i0)') '# global face index of each local face; global number of faces: ', nf
  write(u,'(i0)') nf
  do k = 1, nfl
    write(u,'(i0)') lface(k)
  enddo
  close(u)

  ! Fields
  call write_fields( ip, dir, lcell, nproc_nb, pnb )

  ! Restart file
  if ( split_restart ) call split_restart_file( dir, ncl, nfil, nfl, gcell, lface, fdir )

  write(*,'(a,a,a,i8,a,i8,a,i7,a,i3,a)') '  ', trim(dir), ': cells ', ncl, ', faces ', nfl, &
                                         ', process faces ', nfl-nfil-sum(bloc), ' (', nproc_nb, ' neighbours)'

end subroutine


subroutine write_fields(ip, dir, lcell, nproc_nb, pnb)
!
! Every file of 0/ restricted to subdomain ip. The files are line-structured as expected by the
! field_initialization module: 'internalField' / uniform|nonuniform / values (one entry per line),
! 'boundaryField' / per patch: name, type, and for Dirichlet/Neumann the distribution and its values.
!
  implicit none
  integer, intent(in) :: ip, nproc_nb
  character(len=*), intent(in) :: dir
  integer, intent(in) :: lcell(nc), pnb(nproc_nb)

  character(len=256) :: fname
  character(len=512), allocatable :: lines(:)
  character(len=64) :: tok, typ, dist
  integer :: u, uo, ul, nl, il, k, ib, j, nv, ios2

  call get_unit( ul )
  call execute_command_line( 'ls -1 0 > .decompose_fields 2> /dev/null' )
  open( unit=ul, file='.decompose_fields', status='old', iostat=ios2 )
  if ( ios2 /= 0 ) return

  do
    read(ul,'(a)',iostat=ios2) fname
    if ( ios2 /= 0 ) exit
    if ( len_trim(fname) == 0 ) cycle

    ! Read the file into lines
    call get_unit( u )
    open( unit=u, file='0/'//trim(fname), status='old', iostat=ios2 )
    if ( ios2 /= 0 ) cycle
    nl = 0
    do
      read(u,'(a)',iostat=ios2)
      if ( ios2 /= 0 ) exit
      nl = nl + 1
    enddo
    allocate( lines(nl) )
    rewind(u)
    do il = 1, nl
      read(u,'(a)') lines(il)
    enddo
    close(u)

    call get_unit( uo )
    open( unit=uo, file=trim(dir)//'/0/'//trim(fname), status='replace' )

    il = 0
    do while ( il < nl )
      il = il + 1
      tok = first_token( lines(il) )

      if ( tok == 'internalField' ) then
        write(uo,'(a)') trim(lines(il))
        il = il + 1; write(uo,'(a)') trim(lines(il))
        typ = first_token( lines(il) )
        if ( typ == 'uniform' ) then
          il = il + 1; write(uo,'(a)') trim(lines(il))
        elseif ( typ == 'nonuniform' ) then
          do k = 1, nc
            if ( lcell(k) > 0 ) write(uo,'(a)') trim(lines(il+k))
          enddo
          il = il + nc
        endif

      elseif ( tok == 'boundaryField' ) then
        write(uo,'(a)') trim(lines(il))
        do ib = 1, nbnd
          il = il + 1; write(uo,'(a)') trim(lines(il))                 ! name
          il = il + 1; write(uo,'(a)') trim(lines(il))                 ! type
          typ = first_token( lines(il) )
          if ( typ == 'Dirichlet' .or. typ == 'Neumann' ) then
            il = il + 1; write(uo,'(a)') trim(lines(il))
            dist = first_token( lines(il) )
            select case ( dist )
              case ( 'uniform' )
                il = il + 1; write(uo,'(a)') trim(lines(il))
              case ( 'zeroGradient' )
              case ( 'interpolated' )
                il = il + 1; write(uo,'(a)') trim(lines(il))
                read(lines(il),*) nv
                do j = 1, nv
                  il = il + 1; write(uo,'(a)') trim(lines(il))
                enddo
              case default                                   ! nonuniform: one line per face of the patch
                do j = 1, bnf(ib)
                  if ( part(own(bstart(ib)+j)) == ip ) write(uo,'(a)') trim(lines(il+j))
                enddo
                il = il + bnf(ib)
            end select
          endif
        enddo
        ! the process patches
        do k = 1, nproc_nb
          write(uo,'(a,i0,a,i0)') 'procBoundary', ip, 'to', pnb(k)
          write(uo,'(a)') '  process'
        enddo

      else
        write(uo,'(a)') trim(lines(il))
      endif
    enddo

    close(uo)
    deallocate( lines )
  enddo
  close( ul, status='delete' )

end subroutine


function first_token(s) result(t)
! First blank-separated token of a line (blank for an empty line)
  implicit none
  character(len=*), intent(in) :: s
  character(len=64) :: t
  integer :: ios3
  t = ' '
  if ( len_trim(s) == 0 ) return
  read(s,*,iostat=ios3) t
  if ( ios3 /= 0 ) t = ' '
end function

end program decompose_mesh
