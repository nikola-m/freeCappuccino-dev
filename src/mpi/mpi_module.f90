module mpi_module
!
! Purpose:
!   Data and utilities for the SPMD (domain decomposition) execution of freeCappuccino solvers with MPI.
!
! Description:
!   The case is decomposed beforehand (applications/decomposeMesh) into processorN/ directories, each a complete
!   native case. At process boundaries the subdomains have patches of type 'process' (one per neighbouring
!   process, the neighbour ranks listed in polyMesh/process). A face on a process boundary is a boundary face of
!   both subdomains, with the same position in the patch on both sides; the boundary slot ijb = numCells + (face
!   number among the boundary faces) of a field array then holds the value of the cell on the other side (halo
!   cell), received from the neighbouring process.
!
!   Every process runs in its own processorN/ directory (parallel_start changes into it), so the serial mesh and
!   field readers work unchanged; files of the whole case (input namelist, monitor, collected output) are
!   addressed with the prefix case_dir = '../'. The standard output of the processes other than 0 goes to
!   processorN/log.
!
!   Halo exchange: type(halo_t) describes a communication pattern - the neighbour processes, and for each halo
!   face the local cell whose value is sent and the position where the received value is stored. Exchanges are
!   non-blocking: all receives are posted (MPI_Irecv), then all sends (MPI_Isend), then MPI_Waitall. They can be
!   split in halo_start / halo_finish to overlap the communication with computation that does not need the halo
!   (e.g. the inner-face loop). The halo of the mesh in module geometry is fine_halo (positions = boundary slots);
!   other halos (e.g. agglomerated multigrid levels) are built with halo_build.
!
!   Serial build: without -DUSE_MPI no MPI call is compiled; nproc = 1, parallel = .false., the halos are empty,
!   the reductions return their argument. The same sources give the serial and the parallel executable.
!
!   Legacy data of the src-par code (numConnections, neighbProcNo, neighbProcOffset, lenbuf, bufind, buffer) are
!   filled as well; they are used by src/mpi/exchange.f90.
!
#ifdef USE_MPI
  use mpi
#endif
  use types

  implicit none

  integer :: myid = 0                ! rank of this process
  integer :: nproc = 1               ! number of processes
  logical :: parallel = .false.      ! more than one process: decomposed case, processorN/ directories
  character(len=3) :: case_dir = ''  ! prefix of the paths of files of the whole case ('../' in a parallel run)

  ! Legacy description of the process boundaries (src-par, exchange.f90)
  integer :: numConnections = 0                      ! number of neighbouring processes
  integer, dimension(:), allocatable :: neighbProcNo     ! [numConnections] their ranks
  integer, dimension(:), allocatable :: neighbProcOffset ! [numConnections+1] start of each connection in the buffer
  integer :: lenbuf = 0                              ! number of process-boundary faces
  integer, dimension(:), allocatable :: bufind           ! [lenbuf] owner cell of each process-boundary face
  real(dp), dimension(:), allocatable :: buffer          ! [lenbuf] work

  ! Global numbering (processorN/polyMesh/cellmap, facemap) and global sizes
  integer :: numCellsGlobal = 0
  integer :: numFacesGlobal = 0
  integer, dimension(:), allocatable :: cellGlobal   ! [numCells] global index of a local cell
  integer, dimension(:), allocatable :: faceGlobal   ! [numFaces] global index of a local face

  type halo_t
    integer :: nnb = 0                            ! number of neighbouring processes
    integer :: n = 0                              ! number of halo faces
    integer :: tag = 0                            ! message tag of this pattern
    integer :: nv = 0                             ! components of the exchange in progress
    integer,  allocatable :: rank(:)              ! [nnb] neighbour ranks
    integer,  allocatable :: off(:)               ! [nnb+1] first halo face of each neighbour
    integer,  allocatable :: cell(:)              ! [n] local cell whose value is sent
    integer,  allocatable :: slot(:)              ! [n] position of the received value
    real(dp), allocatable :: sbuf(:), rbuf(:)     ! [nv*n] send / receive buffers, value k of face i at nv*(i-1)+k
    integer,  allocatable :: req(:)               ! [2*nnb] requests
  end type

  type(halo_t), save :: fine_halo   ! the mesh of module geometry: slot = iBndValueStart(ib)+i

  ! General halo of a distributed matrix level (algebraic multigrid): the rows sent to a neighbour and the number of
  ! rows received from it differ. Received values are stored contiguously after the n local rows, in the order of the
  ! neighbours; the rows requested from neighbour k are roff(k):roff(k+1)-1, the rows sent soff(k):soff(k+1)-1.
  type xhalo_t
    integer :: nnb = 0                            ! number of neighbouring processes
    integer :: ns = 0, nr = 0                     ! number of rows sent / received
    integer,  allocatable :: rank(:)              ! [nnb] neighbour ranks
    integer,  allocatable :: soff(:), roff(:)     ! [nnb+1]
    integer,  allocatable :: scell(:)             ! [ns] local row sent
    real(dp), allocatable :: sbuf(:), rbuf(:)
    integer,  allocatable :: req(:)
  end type
  logical, allocatable :: isproc(:)    ! [numBoundaryFaces] the boundary face belongs to a 'process' patch (set in setup_process_connectivity)

  integer, private :: ntags = 0

  interface halo_exchange
    module procedure halo_exchange_1d
    module procedure halo_exchange_2d
  end interface

  interface par_sum
    module procedure par_sum_r
    module procedure par_sum_i
    module procedure par_sum_ra
  end interface

  interface par_max
    module procedure par_max_r
    module procedure par_max_i
  end interface

  interface par_min
    module procedure par_min_r
    module procedure par_min_i
  end interface

  public

contains


!=======================================================================================================
! Start / stop
!=======================================================================================================

subroutine parallel_start
!
! MPI initialisation. In a run with more than one process: change into processor<myid>/ and send the standard
! output of the ranks > 0 to processor<myid>/log.
!
  use iso_c_binding, only: c_int, c_char, c_null_char
  use iso_fortran_env, only: output_unit
  implicit none

  interface
    integer(c_int) function c_chdir(path) bind(C, name='chdir')
      import :: c_int, c_char
      character(kind=c_char), dimension(*), intent(in) :: path
    end function
  end interface

  character(len=32) :: dir
  logical :: there
  integer :: ierr

#ifdef USE_MPI
  call MPI_Init( ierr )
  call MPI_Comm_rank( MPI_COMM_WORLD, myid, ierr )
  call MPI_Comm_size( MPI_COMM_WORLD, nproc, ierr )
#endif
  parallel = ( nproc > 1 )
  ierr = 0

  if ( .not. parallel ) return

  case_dir = '../'
  write(dir,'(a,i0)') 'processor', myid
  inquire( file=trim(dir)//'/polyMesh/size', exist=there )
  if ( .not. there ) then
    write(*,'(a)') '  MPI run: '//trim(dir)//'/polyMesh not found - decompose the case first (decomposeMesh <nproc>)'
    call abort_run( ' ' )
  endif
  if ( myid == 0 ) then
    write(dir,'(a,i0)') 'processor', nproc
    inquire( file=trim(dir)//'/polyMesh/size', exist=there )
    if ( there ) then
      write(*,'(a,i0,a)') '  MPI run: the case is decomposed into more than ', nproc, ' parts'
      call abort_run( ' ' )
    endif
  endif
  write(dir,'(a,i0)') 'processor', myid
  if ( c_chdir( trim(dir)//c_null_char ) /= 0 ) call abort_run( '  MPI run: cannot change into '//trim(dir) )

  if ( myid > 0 ) open( unit=output_unit, file='log', status='replace' )

end subroutine


subroutine parallel_stop
! Normal end of a run.
  implicit none
#ifdef USE_MPI
  integer :: ierr
  call MPI_Barrier( MPI_COMM_WORLD, ierr )
  call MPI_Finalize( ierr )
#endif
end subroutine


subroutine abort_run(msg)
! Error stop of all processes.
  implicit none
  character(len=*), intent(in) :: msg
#ifdef USE_MPI
  integer :: ierr
#endif
  if ( len_trim(msg) > 0 ) write(*,'(a)') trim(msg)
  flush(6)
#ifdef USE_MPI
  call MPI_Abort( MPI_COMM_WORLD, 1, ierr )
#endif
  stop 1
end subroutine


logical function is_root()
  implicit none
  is_root = ( myid == 0 )
end function


!=======================================================================================================
! Process connectivity of the mesh in module geometry
!=======================================================================================================

subroutine setup_process_connectivity(fmap)
!
! After read_mesh: the 'process' patches, their neighbour ranks (polyMesh/process), the legacy buffer data,
! fine_halo, the global numbering (polyMesh/cellmap, facemap), and the centres of the halo cells in
! geometry:xcb, ycb, zcb (the halo exchange of the cell centres). In a serial run only the global sizes are set.
!
  use geometry, only: numCells, numFaces, numInnerFaces, numBoundaries, nfaces, startFace, iBndValueStart, &
                      owner, bctype, xc, yc, zc, xcb, ycb, zcb, vol
  use utils, only: get_unit
  implicit none

  integer, intent(in), optional :: fmap(:)   ! AMI: face number in the file of the mesh -> face number now (0: removed)
  integer :: ib, i, k, u, ios, iface, nconn, kk
  integer, allocatable :: gtmp(:)
  integer, allocatable :: ranks(:), counts(:), cells(:), slots(:)
  character(len=256) :: line
  real(dp), allocatable :: w(:,:)

  numCellsGlobal = numCells
  numFacesGlobal = numFaces

  if ( allocated(isproc) ) deallocate( isproc )
  allocate( isproc(numFaces-numInnerFaces) )
  isproc = .false.
  do ib = 1, numBoundaries
    if ( bctype(ib) == 'process' ) isproc( startFace(ib)+1-numInnerFaces : startFace(ib)+nfaces(ib)-numInnerFaces ) = .true.
  enddo

  if ( .not. parallel ) then
    if ( any( bctype(1:numBoundaries) == 'process' ) ) &
      call abort_run( "  The mesh has 'process' patches: run the parallel executable with mpirun." )
    return
  endif

  ! Neighbour ranks of the process patches
  nconn = count( bctype(1:numBoundaries) == 'process' )
  allocate( ranks(nconn), counts(nconn) )
  call get_unit( u )
  open( unit=u, file='polyMesh/process', status='old', iostat=ios )
  if ( ios /= 0 ) call abort_run( '  MPI run: polyMesh/process not found' )
  k = 0
  do
    read(u,'(a)',iostat=ios) line
    if ( ios /= 0 ) exit
    line = adjustl(line)
    if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    k = k + 1
    if ( k > nconn ) call abort_run( '  MPI run: polyMesh/process does not match the process patches' )
    read(line,*) ranks(k)
  enddo
  close(u)
  if ( k /= nconn ) call abort_run( '  MPI run: polyMesh/process does not match the process patches' )

  ! Legacy arrays and fine_halo
  numConnections = nconn
  allocate( neighbProcNo(nconn), neighbProcOffset(nconn+1) )
  neighbProcNo = ranks
  lenbuf = 0
  k = 0
  neighbProcOffset(1) = 1
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    k = k + 1
    counts(k) = nfaces(ib)
    lenbuf = lenbuf + nfaces(ib)
    neighbProcOffset(k+1) = neighbProcOffset(k) + nfaces(ib)
  enddo
  allocate( bufind(lenbuf), buffer(lenbuf), cells(lenbuf), slots(lenbuf) )
  kk = 0
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      kk = kk + 1
      bufind(kk) = owner(iface)
      cells(kk) = owner(iface)
      slots(kk) = iBndValueStart(ib) + i
    enddo
  enddo
  call halo_build( fine_halo, nconn, ranks, counts, cells, slots )

  ! Global numbering
  open( unit=u, file='polyMesh/cellmap', status='old', iostat=ios )
  if ( ios /= 0 ) call abort_run( '  MPI run: polyMesh/cellmap not found (decompose the case again)' )
  read(u,'(a)') line
  read(u,*) numCellsGlobal
  allocate( cellGlobal(numCells) )
  do i = 1, numCells
    read(u,*) cellGlobal(i)
  enddo
  close(u)
  open( unit=u, file='polyMesh/facemap', status='old', iostat=ios )
  if ( ios /= 0 ) call abort_run( '  MPI run: polyMesh/facemap not found (decompose the case again)' )
  read(u,'(a)') line
  read(u,*) numFacesGlobal
  allocate( faceGlobal(numFaces) )
  if ( present(fmap) ) then
    ! Faces of the AMI supermesh have no number in the global mesh: they get numbers beyond the global ones
    allocate( gtmp(size(fmap)) )
    do i = 1, size(fmap)
      read(u,*) gtmp(i)
    enddo
    faceGlobal = 0
    do i = 1, size(fmap)
      if ( fmap(i) > 0 ) faceGlobal(fmap(i)) = gtmp(i)
    enddo
    k = numFacesGlobal
    do i = 1, numFaces
      if ( faceGlobal(i) == 0 ) then
        k = k + 1
        faceGlobal(i) = k
      endif
    enddo
    deallocate( gtmp )
  else
    do i = 1, numFaces
      read(u,*) faceGlobal(i)
    enddo
  endif
  close(u)

  ! Centres of the halo cells
  allocate( w(3,numCells+size(xcb)) )
  w(1,1:numCells) = xc(1:numCells); w(2,1:numCells) = yc(1:numCells); w(3,1:numCells) = zc(1:numCells)
  call halo_exchange( fine_halo, w )
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i = 1, nfaces(ib)
      k = startFace(ib) + i - numInnerFaces
      xcb(k) = w(1,numCells+k); ycb(k) = w(2,numCells+k); zcb(k) = w(3,numCells+k)
    enddo
  enddo
  deallocate( w )

  ! xc, yc, zc have numTotal elements: the halo slots hold the centres of the halo cells (xc(ijn) of a process face
  ! is then valid like for an inner face)
  xc(numCells+1:numCells+size(xcb)) = xcb
  yc(numCells+1:numCells+size(xcb)) = ycb
  zc(numCells+1:numCells+size(xcb)) = zcb

  ! Volumes of the halo cells (needed in the Rhie-Chow coefficients at process faces)
  call halo_exchange( fine_halo, vol )

  call process_face_geometry

  if ( myid == 0 ) then
    write(*,'(a,i0,a)') '  Parallel run: ', nproc, ' processes (MPI), domain decomposition'
    write(*,'(a,i0,a,i0)') '  Global mesh: cells ', numCellsGlobal, ', faces ', numFacesGlobal
  endif
  k = par_sum( lenbuf )
  i = par_max( numCells )
  kk = par_min( numCells )
  if ( myid == 0 ) then
    write(*,'(a,i0,a,i0,a,f6.3)') '  Process-boundary faces (both sides): ', k, ',  cells per process: min ', kk, &
                                  ', imbalance max/mean ', real(i,dp)*nproc/real(numCellsGlobal,dp)
    write(*,'(a)') ' '
  endif

end subroutine


subroutine process_face_geometry
!
! Interpolation factor facint(iface) and the diffusion coefficient Df(iface) = Sf.Sf/(Sf.dPN) of the faces of the process
! patches (iface = numInnerFaces+1 ... , where neighbour cell = the halo cell, centre xc(numCells+k)): the same
! formulas as for the inner faces in geometry (interpolation_coeff_variant), so that a process face is an inner face for
! the discretization routines. facint and Df have numFaces elements. Both sides of a process face compute the same values.
!
  use geometry, only: numInnerFaces, numBoundaries, nfaces, startFace, iBndValueStart, owner, bctype, &
                      xc, yc, zc, xf, yf, zf, arx, ary, arz, facint, Df, x, y, z, node, find_intersection_point, &
                      interpolation_coeff_variant
  implicit none

  integer :: ib, i, iface, inp, inn
  real(dp) :: xpn, ypn, zpn, dpn, djp, djn, xjp, yjp, zjp, are

  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      inp = owner(iface)
      inn = iBndValueStart(ib) + i

      if ( interpolation_coeff_variant == 1 ) then
        xpn = xc(inn)-xc(inp); ypn = yc(inn)-yc(inp); zpn = zc(inn)-zc(inp)
        dpn = sqrt( xpn**2 + ypn**2 + zpn**2 )
        call find_intersection_point( x(node(1,iface)), y(node(1,iface)), z(node(1,iface)), &
                                      x(node(2,iface)), y(node(2,iface)), z(node(2,iface)), &
                                      x(node(3,iface)), y(node(3,iface)), z(node(3,iface)), &
                                      xc(inp),yc(inp),zc(inp), xc(inn),yc(inn),zc(inn), xjp,yjp,zjp )
        djn = sqrt( (xjp-xc(inp))**2 + (yjp-yc(inp))**2 + (zjp-zc(inp))**2 )
        facint(iface) = djn / dpn
      elseif ( interpolation_coeff_variant == 2 ) then
        djp = sqrt( (xf(iface)-xc(inp))**2 + (yf(iface)-yc(inp))**2 + (zf(iface)-zc(inp))**2 )
        djn = sqrt( (xf(iface)-xc(inn))**2 + (yf(iface)-yc(inn))**2 + (zf(iface)-zc(inn))**2 )
        facint(iface) = djp / ( djp + djn )
      else
        djp = abs( arx(iface)*(xf(iface)-xc(inp)) + ary(iface)*(yf(iface)-yc(inp)) + arz(iface)*(zf(iface)-zc(inp)) )
        dpn = abs( arx(iface)*(xc(inn)-xc(inp)) + ary(iface)*(yc(inn)-yc(inp)) + arz(iface)*(zc(inn)-zc(inp)) )
        facint(iface) = djp / dpn
      endif

      xpn = xc(inn)-xc(inp); ypn = yc(inn)-yc(inp); zpn = zc(inn)-zc(inp)
      are = arx(iface)**2 + ary(iface)**2 + arz(iface)**2
      Df(iface) = are / ( arx(iface)*xpn + ary(iface)*ypn + arz(iface)*zpn )
    enddo
  enddo

end subroutine


!=======================================================================================================
! Halo exchange
!=======================================================================================================

subroutine halo_build(h, nnb, ranks, counts, cells, slots)
!
! Communication pattern: nnb neighbours ranks(1:nnb) with counts(1:nnb) halo faces each; for halo face i
! (ordered by neighbour) cells(i) is the local cell sent and slots(i) the position of the received value.
! The faces of a neighbour must be listed in the same order on both processes. Collective: all processes
! must build their halos in the same order (the message tag is a running number).
!
  implicit none
  type(halo_t), intent(inout) :: h
  integer, intent(in) :: nnb, ranks(:), counts(:), cells(:), slots(:)
  integer :: k

  if ( allocated(h%rank) ) deallocate( h%rank, h%off, h%cell, h%slot, h%req )
  if ( allocated(h%sbuf) ) deallocate( h%sbuf, h%rbuf )
  ntags = ntags + 1
  h%tag = 100 + ntags
  h%nnb = nnb
  allocate( h%rank(nnb), h%off(nnb+1), h%req(max(2*nnb,1)) )
  h%off(1) = 1
  do k = 1, nnb
    h%rank(k) = ranks(k)
    h%off(k+1) = h%off(k) + counts(k)
  enddo
  h%n = h%off(nnb+1) - 1
  allocate( h%cell(h%n), h%slot(h%n) )
  h%cell = cells(1:h%n)
  h%slot = slots(1:h%n)
  h%nv = 0

end subroutine


subroutine halo_reserve(h, nv)
! Buffers for exchanges of nv components.
  implicit none
  type(halo_t), intent(inout) :: h
  integer, intent(in) :: nv
  if ( allocated(h%sbuf) ) then
    if ( size(h%sbuf) >= nv*h%n ) return
    deallocate( h%sbuf, h%rbuf )
  endif
  allocate( h%sbuf(max(nv*h%n,1)), h%rbuf(max(nv*h%n,1)) )
end subroutine


subroutine halo_start(h, nv)
!
! Posts the non-blocking receives and sends of an exchange of nv components per halo face. The caller has
! filled h%sbuf(nv*(i-1)+k), k = 1..nv, for every halo face i (value of cell h%cell(i)); use halo_reserve first.
!
  implicit none
  type(halo_t), intent(inout) :: h
  integer, intent(in) :: nv
#ifdef USE_MPI
  integer :: k, i0, len, ierr
#endif

  h%nv = nv
  if ( h%nnb == 0 ) return
#ifdef USE_MPI
  do k = 1, h%nnb
    i0 = nv*(h%off(k)-1) + 1
    len = nv*(h%off(k+1) - h%off(k))
    call MPI_Irecv( h%rbuf(i0), len, MPI_DOUBLE_PRECISION, h%rank(k), h%tag, MPI_COMM_WORLD, h%req(k), ierr )
  enddo
  do k = 1, h%nnb
    i0 = nv*(h%off(k)-1) + 1
    len = nv*(h%off(k+1) - h%off(k))
    call MPI_Isend( h%sbuf(i0), len, MPI_DOUBLE_PRECISION, h%rank(k), h%tag, MPI_COMM_WORLD, h%req(h%nnb+k), ierr )
  enddo
#endif

end subroutine


subroutine halo_finish(h)
! Completes the exchange started by halo_start; the received values are in h%rbuf.
  implicit none
  type(halo_t), intent(inout) :: h
#ifdef USE_MPI
  integer :: ierr
  if ( h%nnb == 0 ) return
  call MPI_Waitall( 2*h%nnb, h%req, MPI_STATUSES_IGNORE, ierr )
#else
  if ( h%nnb == 0 ) return
#endif
end subroutine


subroutine halo_exchange_1d(h, a)
! a(h%slot(i)) <- a(h%cell(i)) of the neighbouring process.
  implicit none
  type(halo_t), intent(inout) :: h
  real(dp), intent(inout) :: a(:)
  integer :: i
  if ( h%n == 0 ) return
  call halo_reserve( h, 1 )
  do i = 1, h%n
    h%sbuf(i) = a(h%cell(i))
  enddo
  call halo_start( h, 1 )
  call halo_finish( h )
  do i = 1, h%n
    a(h%slot(i)) = h%rbuf(i)
  enddo
end subroutine


subroutine halo_exchange_2d(h, a)
! a(:,h%slot(i)) <- a(:,h%cell(i)) of the neighbouring process.
  implicit none
  type(halo_t), intent(inout) :: h
  real(dp), intent(inout) :: a(:,:)
  integer :: i, nv
  if ( h%n == 0 ) return
  nv = size(a,1)
  call halo_reserve( h, nv )
  do i = 1, h%n
    h%sbuf(nv*(i-1)+1:nv*i) = a(:,h%cell(i))
  enddo
  call halo_start( h, nv )
  call halo_finish( h )
  do i = 1, h%n
    a(:,h%slot(i)) = h%rbuf(nv*(i-1)+1:nv*i)
  enddo
end subroutine


subroutine halo_add(h, a)
!
! The reverse of halo_exchange_1d: what was accumulated in the halo slots of a (contributions for the cells of the
! neighbouring processes) is added to the cells h%cell(i) of the neighbour, and the slots are cleared.
!
  implicit none
  type(halo_t), intent(inout) :: h
  real(dp), intent(inout) :: a(:)
  integer :: i
  if ( h%n == 0 ) return
  call halo_reserve( h, 1 )
  do i = 1, h%n
    h%sbuf(i) = a(h%slot(i))
    a(h%slot(i)) = 0.0_dp
  enddo
  call halo_start( h, 1 )
  call halo_finish( h )
  do i = 1, h%n
    a(h%cell(i)) = a(h%cell(i)) + h%rbuf(i)
  enddo
end subroutine



subroutine xhalo_from_halo(xh, h)
!
! The halo of the mesh (fine_halo) as xhalo_t: sent rows h%cell, received value i of the halo goes to row n+i.
!
  implicit none
  type(xhalo_t), intent(inout) :: xh
  type(halo_t), intent(in) :: h
  xh%nnb = h%nnb
  xh%ns = h%n
  xh%nr = h%n
  if ( allocated(xh%rank) ) deallocate( xh%rank, xh%soff, xh%roff, xh%req )
  if ( allocated(xh%scell) ) deallocate( xh%scell )
  allocate( xh%rank(max(h%nnb,1)), xh%soff(h%nnb+1), xh%roff(h%nnb+1), xh%req(max(2*h%nnb,1)), xh%scell(max(h%n,1)) )
  if ( h%nnb > 0 ) then
    xh%rank(1:h%nnb) = h%rank
    xh%soff = h%off
    xh%roff = h%off
  else
    xh%soff = 1
    xh%roff = 1
  endif
  if ( h%n > 0 ) xh%scell(1:h%n) = h%cell
end subroutine


subroutine xhalo_setup(xh, nnb, ranks, nreq, reqlist)
!
! Builds the halo from the requests: this process needs nreq(k) rows of neighbour ranks(k); reqlist holds their
! indices (local to the neighbour), concatenated in the order of the neighbours. The requests are exchanged here, so
! that the sent rows are known. Collective among the neighbours (a neighbour with nothing to ask is told 0).
!
  implicit none
  type(xhalo_t), intent(inout) :: xh
  integer, intent(in) :: nnb, ranks(:), nreq(:), reqlist(:)
  integer :: k
#ifdef USE_MPI
  integer :: ierr, nsend(max(nnb,1)), nq(max(nnb,1))
#endif

  if ( allocated(xh%rank) ) deallocate( xh%rank, xh%soff, xh%roff, xh%req )
  if ( allocated(xh%scell) ) deallocate( xh%scell )
  if ( allocated(xh%sbuf) ) deallocate( xh%sbuf, xh%rbuf )
  xh%nnb = nnb
  allocate( xh%rank(max(nnb,1)), xh%soff(nnb+1), xh%roff(nnb+1), xh%req(max(2*nnb,1)) )
  xh%roff(1) = 1
  xh%soff(1) = 1
  do k = 1, nnb
    xh%rank(k) = ranks(k)
    xh%roff(k+1) = xh%roff(k) + nreq(k)
  enddo
  xh%nr = xh%roff(nnb+1) - 1
#ifdef USE_MPI
  nsend = 0
  do k = 1, nnb
    nq(k) = nreq(k)
    call MPI_Irecv( nsend(k), 1, MPI_INTEGER, ranks(k), 77001, MPI_COMM_WORLD, xh%req(k), ierr )
  enddo
  do k = 1, nnb
    call MPI_Isend( nq(k), 1, MPI_INTEGER, ranks(k), 77001, MPI_COMM_WORLD, xh%req(nnb+k), ierr )
  enddo
  if ( nnb > 0 ) call MPI_Waitall( 2*nnb, xh%req, MPI_STATUSES_IGNORE, ierr )
  do k = 1, nnb
    xh%soff(k+1) = xh%soff(k) + nsend(k)
  enddo
  xh%ns = xh%soff(nnb+1) - 1
  allocate( xh%scell(max(xh%ns,1)) )
  do k = 1, nnb
    call MPI_Irecv( xh%scell(xh%soff(k)), nsend(k), MPI_INTEGER, ranks(k), 77002, MPI_COMM_WORLD, xh%req(k), ierr )
  enddo
  do k = 1, nnb
    call MPI_Isend( reqlist(xh%roff(k)), nreq(k), MPI_INTEGER, ranks(k), 77002, MPI_COMM_WORLD, xh%req(nnb+k), ierr )
  enddo
  if ( nnb > 0 ) call MPI_Waitall( 2*nnb, xh%req, MPI_STATUSES_IGNORE, ierr )
#else
  xh%soff = 1
  xh%ns = 0
  allocate( xh%scell(1) )
#endif

end subroutine


subroutine xhalo_exchange(xh, nv, n, x)
!
! x(1:nv, n+i) <- x(1:nv, row) of the neighbours, for the nr halo rows; rows scell are sent.
!
  implicit none
  type(xhalo_t), intent(inout) :: xh
  integer, intent(in) :: nv, n
  real(dp), intent(inout) :: x(nv,*)
  integer :: i
#ifdef USE_MPI
  integer :: k, i0, len, ierr
#endif

  if ( xh%nnb == 0 ) return
  if ( allocated(xh%sbuf) ) then
    if ( size(xh%sbuf) < nv*max(xh%ns,xh%nr,1) ) deallocate( xh%sbuf, xh%rbuf )
  endif
  if ( .not. allocated(xh%sbuf) ) allocate( xh%sbuf(nv*max(xh%ns,xh%nr,1)), xh%rbuf(nv*max(xh%ns,xh%nr,1)) )
  do i = 1, xh%ns
    xh%sbuf(nv*(i-1)+1:nv*i) = x(1:nv,xh%scell(i))
  enddo
#ifdef USE_MPI
  do k = 1, xh%nnb
    i0 = nv*(xh%roff(k)-1) + 1
    len = nv*(xh%roff(k+1) - xh%roff(k))
    call MPI_Irecv( xh%rbuf(i0), len, MPI_DOUBLE_PRECISION, xh%rank(k), 77003, MPI_COMM_WORLD, xh%req(k), ierr )
  enddo
  do k = 1, xh%nnb
    i0 = nv*(xh%soff(k)-1) + 1
    len = nv*(xh%soff(k+1) - xh%soff(k))
    call MPI_Isend( xh%sbuf(i0), len, MPI_DOUBLE_PRECISION, xh%rank(k), 77003, MPI_COMM_WORLD, xh%req(xh%nnb+k), ierr )
  enddo
  call MPI_Waitall( 2*xh%nnb, xh%req, MPI_STATUSES_IGNORE, ierr )
#endif
  do i = 1, xh%nr
    x(1:nv,n+i) = xh%rbuf(nv*(i-1)+1:nv*i)
  enddo
end subroutine


!=======================================================================================================
! Reductions (all processes get the result)
!=======================================================================================================

integer function local_cell(ig)
!
! Local index of the cell with the (case-global) index ig; 0 if the cell belongs to another process.
! In a serial run the index is returned unchanged.
!
  implicit none
  integer, intent(in) :: ig
  integer :: i
  local_cell = 0
  if ( .not. parallel ) then
    local_cell = ig
    return
  endif
  if ( .not. allocated(cellGlobal) ) return
  do i = 1, size(cellGlobal)
    if ( cellGlobal(i) == ig ) then
      local_cell = i
      return
    endif
  enddo
end function


real(dp) function global_cell_value(f, ig)
!
! Value of the field f in the cell with the case-global index ig, known on all processes.
!
  implicit none
  real(dp), intent(in) :: f(:)
  integer, intent(in) :: ig
  integer :: il
  il = local_cell(ig)
  if ( .not. parallel ) then
    global_cell_value = f(ig)
    return
  endif
  global_cell_value = 0.0_dp
  if ( il > 0 ) global_cell_value = f(il)
  global_cell_value = par_sum( global_cell_value )
end function


real(dp) function par_sum_r(x)
  implicit none
  real(dp), intent(in) :: x
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( x, par_sum_r, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr )
#else
  par_sum_r = x
#endif
end function

function par_sum_ra(x) result(s)
  implicit none
  real(dp), intent(in) :: x(:)
  real(dp) :: s(size(x))
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( x, s, size(x), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr )
#else
  s = x
#endif
end function

integer function par_sum_i(i)
  implicit none
  integer, intent(in) :: i
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( i, par_sum_i, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr )
#else
  par_sum_i = i
#endif
end function

real(dp) function par_max_r(x)
  implicit none
  real(dp), intent(in) :: x
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( x, par_max_r, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr )
#else
  par_max_r = x
#endif
end function

integer function par_max_i(i)
  implicit none
  integer, intent(in) :: i
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( i, par_max_i, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr )
#else
  par_max_i = i
#endif
end function

real(dp) function par_min_r(x)
  implicit none
  real(dp), intent(in) :: x
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( x, par_min_r, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, ierr )
#else
  par_min_r = x
#endif
end function

integer function par_min_i(i)
  implicit none
  integer, intent(in) :: i
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( i, par_min_i, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr )
#else
  par_min_i = i
#endif
end function

logical function par_any(l)
  implicit none
  logical, intent(in) :: l
#ifdef USE_MPI
  integer :: ierr
  call MPI_Allreduce( l, par_any, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr )
#else
  par_any = l
#endif
end function

real(dp) function wall_time()
! Elapsed wall-clock time [s]
  implicit none
#ifdef USE_MPI
  wall_time = MPI_Wtime()
#else
  integer(8) :: cnt, rate
  call system_clock( cnt, rate )
  wall_time = real(cnt,dp)/real(rate,dp)
#endif
end function


!=======================================================================================================
! Gathers
!=======================================================================================================

subroutine gather_root(nv, nloc, gid, val, nglob, gval)
!
! Process 0 receives the values val(nv,nloc) of all processes and stores them by global index:
! gval(:,gid(i)) = val(:,i). gval(nv,nglob) is only defined on process 0 (it must be allocated everywhere).
!
  implicit none
  integer,  intent(in)  :: nv, nloc, gid(nloc), nglob
  real(dp), intent(in)  :: val(nv,nloc)
  real(dp), intent(out) :: gval(nv,nglob)
#ifdef USE_MPI
  integer, allocatable :: cnt(:), dsp(:), cntv(:), dspv(:), gids(:)
  real(dp), allocatable :: vals(:)
  integer :: ierr, k, ntot
#endif
  integer :: i

  if ( .not. parallel ) then
    do i = 1, nloc
      gval(:,gid(i)) = val(:,i)
    enddo
    return
  endif

#ifdef USE_MPI
  allocate( cnt(nproc), dsp(nproc), cntv(nproc), dspv(nproc) )
  call MPI_Gather( nloc, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr )
  ntot = 0
  if ( myid == 0 ) then
    dsp(1) = 0
    do k = 2, nproc
      dsp(k) = dsp(k-1) + cnt(k-1)
    enddo
    ntot = sum(cnt)
    cntv = nv*cnt; dspv = nv*dsp
  endif
  allocate( gids(max(ntot,1)), vals(max(nv*ntot,1)) )
  call MPI_Gatherv( gid, nloc, MPI_INTEGER, gids, cnt, dsp, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr )
  call MPI_Gatherv( val, nv*nloc, MPI_DOUBLE_PRECISION, vals, cntv, dspv, MPI_DOUBLE_PRECISION, 0, &
                    MPI_COMM_WORLD, ierr )
  if ( myid == 0 ) then
    do i = 1, ntot
      gval(:,gids(i)) = vals(nv*(i-1)+1:nv*i)
    enddo
  endif
#endif

end subroutine


subroutine allgather_real(nloc, val, nglob, gval)
!
! Concatenation of the arrays val(1:nloc) of all processes (rank order) on every process:
! gval(1:nglob) allocated here.
!
  implicit none
  integer,  intent(in) :: nloc
  real(dp), intent(in) :: val(:)
  integer,  intent(out) :: nglob
  real(dp), allocatable, intent(out) :: gval(:)
#ifdef USE_MPI
  integer, allocatable :: cnt(:), dsp(:)
  integer :: ierr, k
#endif

  if ( .not. parallel ) then
    nglob = nloc
    allocate( gval(max(nloc,1)) )
    gval(1:nloc) = val(1:nloc)
    return
  endif

#ifdef USE_MPI
  allocate( cnt(nproc), dsp(nproc) )
  call MPI_Allgather( nloc, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr )
  dsp(1) = 0
  do k = 2, nproc
    dsp(k) = dsp(k-1) + cnt(k-1)
  enddo
  nglob = sum(cnt)
  allocate( gval(max(nglob,1)) )
  call MPI_Allgatherv( val, nloc, MPI_DOUBLE_PRECISION, gval, cnt, dsp, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr )
#endif

end subroutine

end module mpi_module
