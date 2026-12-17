module ami
!
!********************************************************************************************************************************132
!
!  Purpose:
!
!    Arbitrary Mesh Interface (AMI): conservative coupling of two meshes that are joined over a non-conformal interface, i.e.
!    meshes whose boundary faces on the interface do not match one to one (different resolution, different cell shapes,
!    meshes generated separately for the two sides of the interface).
!
!  Discussion:
!
!    Two boundary patches of type 'ami' (the patches A and B) describe the two sides of the interface. The supermesh of the
!    interface is the set of polygons that are the overlaps of a face of A and a face of B (module ami_supermesh,
!    intersection by intersection, advancing front search). Every overlap is a face between the cell of A that owns the face
!    of A and the cell of B that owns the face of B. The supermesh faces are inserted in the mesh as ordinary INNER faces, and
!    the faces of the patches A and B are removed from the boundary: the patches stay in the list of the boundaries with zero
!    faces. The solver therefore does not know about the interface: convection, diffusion, gradients, pressure-velocity
!    coupling, scalar and turbulence equations, all work on the supermesh faces as on any other inner face, and every flux is
!    exactly the same for the two cells that share the supermesh face. This makes the discretization conservative.
!
!    The overlaps are first estimated geometrically. Their area vectors, which are normal to the interface, are then
!    corrected as little as possible so that the supermesh faces of every face of A add up exactly to the area vector of that
!    face, and the supermesh faces of every face of B add up exactly to the area vector of that face of B (with the opposite
!    sign). The corrected area vectors satisfy
!
!        sum over the overlaps of the face i of A:    S_ij = S_i,
!        sum over the overlaps of the face j of B:    S_ij = - S_j,
!
!    so every cell remains a closed polyhedron (sum of its face area vectors vanishes), and a uniform flow field has zero
!    divergence in every cell across the interface to the round-off error. This is the property that is lost if the weights
!    are normalized on one side only. The correction is the solution of a weighted least squares problem (the change
!    of an area vector is proportional to the overlap area), solved by the conjugate gradient method, see ami_balance. For
!    plane interfaces the geometric overlaps already satisfy the sums and the correction is of the order of the round-off.
!
!    The Galerkin projection weights of the supermesh are the fractions of the face area covered by an overlap:
!
!        wA_ij = |S_ij| / sum_k |S_ik|,   wB_ij = |S_ij| / sum_k |S_kj|,
!
!    The value of a piecewise constant face field on the face j of B is the weighted sum of the values on the faces of A
!    that overlap it with the weights wB_ij (this is the L2 (Galerkin) projection, and it preserves the integral of the
!    field), and vice versa with wA. See ami_AtoB and ami_BtoA.
!
!    Pairing of the patches: the patches are paired with the namelist entries ami_patchA(k), ami_patchB(k) (names of the
!    patches), or automatically if there are only two patches of type 'ami'.
!
!    Supported: stationary non-conformal interface between two mesh blocks that are in contact, i.e. the interface is not
!    cyclic (use 'periodic' for that) and the meshes do not move relative to each other. The surfaces of the two patches
!    may differ (e.g. a cylinder approximated by different number of facets). The overlap of the patches has to be complete,
!    see ami_tol. Moving meshes (mm_*) are not supported.
!
!    The patches of the interface need a dummy entry in the files of the initial fields in the directory 0/, e.g.
!    'Neumann' 'zeroGradient', that is not used.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license.
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!  Reference:
!
!    Farrell P.E., Maddison J.R., Conservative interpolation between volume meshes by local Galerkin projection,
!      Comput. Methods Appl. Mech. Engrg. 200 (2011) 89-100.
!    Farrell P.E., Piggott M.D., Pain C.C., Gorman G.J., Wilson C.R., Conservative interpolation between unstructured meshes
!      via supermesh construction, Comput. Methods Appl. Mech. Engrg. 198 (2009) 2632-2642.
!
  use types
  use geometry, only: numCells, numInnerFaces, numBoundaryFaces, numFaces, numTotal, numBoundaries, nper, nomax,           &
                      nfaces, startFace, iBndValueStart, startFaceTwin, bcname, bctype,                                     &
                      owner, neighbour, node, nnodes, arx, ary, arz, xf, yf, zf, xc, yc, zc, xcb, ycb, zcb, facint, Df,  &
                      interpolation_coeff_variant
  use ami_supermesh
  use mpi_module, only: parallel, abort_run, halo_exchange, fine_halo, par_any, par_sum, par_max, is_root, numCellsGlobal

  implicit none

  integer, parameter :: ami_maxpairs = 8   ! Max. no. of interfaces

  ! Parameters set in the namelist of the input file
  character(len=30), save :: ami_patchA(ami_maxpairs) = ''   ! Patches (type 'ami') of the side A of the interfaces.
  character(len=30), save :: ami_patchB(ami_maxpairs) = ''   ! The coupled patches, side B.
  real(dp), save :: ami_tol = 1.0e-2_dp      ! Max. tolerated error of the coverage of a face by the overlaps (fraction of its area).
  real(dp), save :: ami_cosMin = 0.5_dp      ! Faces overlap only if the angle between normals is less than acos(ami_cosMin) from 180.
  real(dp), save :: ami_gap = 0.25_dp        ! Bounding boxes are expanded by this fraction of the face size (gap between patches).
  real(dp), save :: ami_epsArea = 1.0e-9_dp  ! Overlaps below this fraction of the smaller face are dropped.
  character(len=10), save :: ami_search = 'front' ! Search of overlapping faces: 'front' (advancing front) or 'brute' (all pairs).
  logical, save :: ami_verbose = .false.     ! Report in detail and verify the advancing front against the brute force search.
  logical, save :: ami_slide = .false.       ! Sliding interface: the supermesh is rebuilt in every time step (see moving_mesh).
  character(len=1), save :: ami_slide_side = 'A' ! The region of the mesh that is connected to this side of the interface ('A' or 'B') moves.

  ! Data of one interface
  type ami_interface
    character(len=30) :: nameA = ''
    character(len=30) :: nameB = ''
    integer :: ibA = 0, ibB = 0                         ! Boundary regions of the patches.
    integer :: nA = 0, nB = 0                           ! No. of faces of the patches.
    integer :: npair = 0                                ! No. of overlaps (supermesh faces).
    integer, dimension(:), allocatable :: pA, pB        ! Overlap p: face pA(p) of A and face pB(p) of B (local numbers in the patches).
    real(dp), dimension(:), allocatable :: sx, sy, sz   ! Area vector of the overlap, directed from A to B (outward from the cell of A).
    real(dp), dimension(:), allocatable :: cx, cy, cz   ! Centroid of the overlap.
    real(dp), dimension(:), allocatable :: wA, wB       ! Galerkin weights: wA is the fraction of the face of A, wB of the face of B.
    integer, dimension(:), allocatable :: ptrA, lstA    ! Overlaps of the faces of A, CSR: lstA(ptrA(i):ptrA(i+1)-1).
    integer, dimension(:), allocatable :: ptrB, lstB    ! The same for the faces of B.
    integer, dimension(:), allocatable :: face          ! Inner face of the mesh that carries the overlap p.
    type(face_set) :: sA, sB                            ! Faces of the patches: nodes, owner cells, current area vectors and centroids.
    real(dp) :: covA(2) = 1.0_dp, covB(2) = 1.0_dp      ! Coverage of the faces by the overlaps (min, max), last build.
    real(dp) :: dXmax = 0.0_dp, mism = 0.0_dp           ! Max. relative correction of an area vector, mismatch of the patches, last build.
    real(dp) :: resA = 0.0_dp, resB = 0.0_dp            ! Residuals of the sums of the area vectors, last build.
  end type

  integer, save :: nAMI = 0        ! No. of AMI interfaces (pairs of patches).
  integer, save :: nAMIfaces = 0   ! No. of inner faces added to the mesh (merged overlaps of all interfaces).
  type(ami_interface), dimension(:), allocatable, save, target :: amiface

  ! Sliding interface: region of the mesh that moves, and the change of the face numbering in the last update of the supermesh.
  logical, dimension(:), allocatable, save :: ami_zone            ! Cells of the moving region, [numCells].
  logical, save :: ami_changed = .false.                          ! The pairs of cells connected by the supermesh faces have changed.
  integer, dimension(:), allocatable, save :: ami_map             ! Face number before the update -> after (0: removed face).
  integer, save :: ami_nFacesPrev = 0                             ! No. of faces before the last update.
  real(dp), save :: ami_closure = 0.0_dp                          ! Closure of the cells at the interface after the last update.

  private

  public :: ami_maxpairs, ami_patchA, ami_patchB, ami_tol, ami_cosMin, ami_gap, ami_epsArea, ami_search, ami_verbose
  public :: ami_slide, ami_slide_side, ami_zone, ami_changed, ami_map, ami_nFacesPrev, ami_closure
  public :: ami_interface, nAMI, nAMIfaces, amiface
  public :: ami_find_zone_par, ami_setup, ami_update, ami_remap_faces, ami_AtoB, ami_BtoA

contains


subroutine ami_setup
!
! Detects the AMI patches, builds the supermesh of every interface and inserts its faces in the mesh. Called after read_mesh,
! before the sparse matrix is created.
!
  implicit none

  integer :: ib, k, np
  integer, dimension(ami_maxpairs) :: pairA, pairB
  integer, dimension(:), allocatable :: used
  real(dp) :: t0, t1

  np = 0
  do ib=1,numBoundaries
    if ( trim(bctype(ib)) == 'ami' ) np = np + 1
  enddo

  ! Parallel run: the interface is complete in one subdomain (decomposeMesh); the other processes have the patches without faces.
  if ( parallel .and. np > 0 ) then
    if ( sum( nfaces( pack( (/ (ib, ib=1,numBoundaries) /), bctype(1:numBoundaries) == 'ami' ) ) ) == 0 ) then
      nAMI = 0
      return
    endif
  endif

  if ( np == 0 ) then
    if ( len_trim(ami_patchA(1)) > 0 .or. len_trim(ami_patchB(1)) > 0 ) &
      call ami_fatal('ami_patchA/ami_patchB are given, but there are no boundary patches of type ami.')
    return
  endif

  call cpu_time(t0)

  write(*,'(a)') ' '
  write(*,'(a)') '  Arbitrary Mesh Interface (AMI):'
  write(*,'(a,i0)') '  Number of patches of type ami: ', np

  if ( mod(np,2) /= 0 ) call ami_fatal('the patches of type ami come in pairs, the number of them is odd.')

  allocate( used(numBoundaries) )
  used = 0

  !
  ! > Pairs of the patches
  !
  nAMI = 0

  if ( len_trim(ami_patchA(1)) > 0 ) then

    do k=1,ami_maxpairs

      if ( len_trim(ami_patchA(k)) == 0 .and. len_trim(ami_patchB(k)) == 0 ) exit

      nAMI = nAMI + 1
      pairA(nAMI) = patch_index( ami_patchA(k) )
      pairB(nAMI) = patch_index( ami_patchB(k) )

      if ( pairA(nAMI) == 0 ) call ami_fatal('no boundary patch named '//trim(ami_patchA(k)))
      if ( pairB(nAMI) == 0 ) call ami_fatal('no boundary patch named '//trim(ami_patchB(k)))

      used( pairA(nAMI) ) = used( pairA(nAMI) ) + 1
      used( pairB(nAMI) ) = used( pairB(nAMI) ) + 1

    enddo

  elseif ( np == 2 ) then

    nAMI = 1
    k = 0
    do ib=1,numBoundaries
      if ( trim(bctype(ib)) == 'ami' ) then
        k = k + 1
        if ( k == 1 ) pairA(1) = ib
        if ( k == 2 ) pairB(1) = ib
        used(ib) = 1
      endif
    enddo

  else

    call ami_fatal('more than one pair of patches of type ami: pair them in the namelist with ami_patchA, ami_patchB.')

  endif

  do ib=1,numBoundaries
    if ( trim(bctype(ib)) == 'ami' .and. used(ib) /= 1 ) &
      call ami_fatal('patch '//trim(bcname(ib))//' of type ami is not in exactly one pair.')
    if ( trim(bctype(ib)) /= 'ami' .and. used(ib) /= 0 ) &
      call ami_fatal('patch '//trim(bcname(ib))//' is paired, but it is not of type ami in the boundary file.')
  enddo

  !
  ! > Supermesh and corrected area vectors for every interface
  !
  allocate( amiface(nAMI) )

  do k=1,nAMI
    call ami_init_patches( amiface(k), pairA(k), pairB(k) )
  enddo

  if ( ami_slide .and. .not. parallel ) call ami_find_zone   ! (parallel run: ami_find_zone_par, called after the setup of the halo)

  do k=1,nAMI
    call ami_build_interface( amiface(k), .true. )
  enddo

  !
  ! > Insert the supermesh faces in the mesh
  !
  call ami_insert_faces( .true. )

  ami_changed = .false. ! The sparse matrix is created for this numbering of the faces.

  call cpu_time(t1)

  write(*,'(a)') ' '
  write(*,'(a,f8.3,a)') '  AMI setup time: ', t1-t0, ' s'
  write(*,'(a)') ' '

  deallocate( used )

end subroutine


subroutine ami_init_patches(a,ibA,ibB)
!
! Data of the patches of one interface: the nodes, the owner cells and the geometry of their faces. Called once, before the
! faces of the patches are removed from the mesh: later the patches exist only here.
!
  implicit none

  type(ami_interface), intent(inout) :: a
  integer, intent(in) :: ibA, ibB

  a%nameA = bcname(ibA)
  a%nameB = bcname(ibB)
  a%ibA = ibA
  a%ibB = ibB
  a%nA = nfaces(ibA)
  a%nB = nfaces(ibB)

  if ( a%nA == 0 .or. a%nB == 0 ) call ami_fatal('the patch '//trim(a%nameA)//' or '//trim(a%nameB)//' has no faces.')

  call copy_patch( a%sA, ibA )
  call copy_patch( a%sB, ibB )

contains

  subroutine copy_patch(s,ib)
    type(face_set), intent(inout) :: s
    integer, intent(in) :: ib
    integer :: i, f

    s%n = nfaces(ib)
    allocate( s%nn(s%n), s%nd(nomax,s%n), s%cell(s%n), s%S(3,s%n), s%C(3,s%n) )

    do i=1,s%n
      f = startFace(ib) + i
      s%nn(i) = nnodes(f)
      s%nd(:,i) = node(:,f)
      s%cell(i) = owner(f)
      s%S(:,i) = (/ arx(f), ary(f), arz(f) /)
      s%C(:,i) = (/ xf(f), yf(f), zf(f) /)
    enddo

  end subroutine

end subroutine


subroutine ami_build_interface(a,talk)
!
! Supermesh of one interface: the overlaps of the faces, their corrected area vectors and the weights. The geometry of the faces
! of the patches (a%sA, a%sB) has to be up to date. talk: full report in the monitor file.
!
  implicit none

  type(ami_interface), intent(inout) :: a
  logical, intent(in) :: talk

  integer :: i, j, p, nA, nB, ip
  type(overlap_list) :: ov, ovb
  real(dp) :: t0, t1, cm, cs, wsum
  real(dp), dimension(3) :: nAi, nBj, nm
  real(dp), dimension(:), allocatable :: covA, covB, areaA, areaB, w
  real(dp), dimension(:,:), allocatable :: X, X0, bA, bB
  real(dp) :: covminA, covmaxA, covminB, covmaxB, dX, dXmax, resA, resB, mism, totA, totB
  integer :: iworstA, iworstB, nmin, nmax
  logical :: brute

  nA = a%nA
  nB = a%nB

  call ami_free_overlaps( a )

  if ( talk ) then
    write(*,'(a)') ' '
    write(*,'(a)') '  AMI interface: '//trim(a%nameA)//' <-> '//trim(a%nameB)
    write(*,'(a,i0,a,i0)') '  Faces of the patches: ', nA, ' and ', nB
  endif

  !
  ! > Overlaps
  !
  brute = ( trim(ami_search) == 'brute' )

  call cpu_time(t0)
  call supermesh_search( a%sA, a%sB, ami_cosMin, ami_gap, ami_epsArea, brute, ov )
  call cpu_time(t1)

  if ( talk ) then

    write(*,'(a,i0,a,f8.3,a)') '  Supermesh faces (overlaps): ', ov%n, ',  search time ', t1-t0, ' s'

    if ( brute ) then
      write(*,'(a,i0,a,i0)') '  Search by brute force over all pairs: pair tests ', ss_ntest, ', clippings ', ss_nclip
    else
      write(*,'(a,i0,a,i0,a,i0)') '  Advancing front: pair tests ', ss_ntest, ' (all pairs: ', nA*nB, '), clippings ', ss_nclip
      write(*,'(a,i0)') '  Seed searches over the whole patch B: ', ss_nfallback
    endif

  endif

  if ( ami_verbose .and. .not. brute ) then
    call supermesh_search( a%sA, a%sB, ami_cosMin, ami_gap, ami_epsArea, .true., ovb )
    if ( talk ) write(*,'(a,i0,a,es10.3)') '  Verification, brute force search: overlaps ', ovb%n, ', total area difference ', &
                              abs( sum( ov%area(1:ov%n) ) - sum( ovb%area(1:ovb%n) ) )
    if ( ovb%n /= ov%n ) call ami_fatal('advancing front and brute force search differ in the number of overlaps.')
  endif

  if ( ov%n == 0 ) call ami_fatal('the patches '//trim(a%nameA)//' and '//trim(a%nameB)//' do not overlap.')

  a%npair = ov%n

  !
  ! > Areas of the faces and the coverage of the faces by the overlaps
  !
  allocate( areaA(nA), areaB(nB), covA(nA), covB(nB) )

  do i=1,nA
    areaA(i) = sqrt( sum( a%sA%S(:,i)**2 ) )
  enddo

  do j=1,nB
    areaB(j) = sqrt( sum( a%sB%S(:,j)**2 ) )
  enddo

  covA = 0.0_dp
  covB = 0.0_dp

  allocate( X(3,a%npair), X0(3,a%npair), w(a%npair) )

  do p=1,a%npair

    i = ov%ia(p)
    j = ov%ib(p)

    nAi = a%sA%S(:,i) / areaA(i)
    nBj = a%sB%S(:,j) / areaB(j)

    ! Normal of the overlap: bisector of the normal of A and the reversed normal of B.
    nm = nAi - nBj
    nm = nm / sqrt( nm(1)**2 + nm(2)**2 + nm(3)**2 )

    ! Overlap is measured in the plane of the face of A. The area of the same overlap on the plane with the normal nm is larger
    ! by 1/(nm.nAi). Likewise, in the plane of the face B the area is the area in the plane of A, divided by cos between the planes.
    cm = nm(1)*nAi(1) + nm(2)*nAi(2) + nm(3)*nAi(3)
    cs = -( nAi(1)*nBj(1) + nAi(2)*nBj(2) + nAi(3)*nBj(3) )

    covA(i) = covA(i) + ov%area(p)
    covB(j) = covB(j) + ov%area(p) / cs

    X(:,p) = ( ov%area(p) / cm ) * nm
    w(p) = sqrt( X(1,p)**2 + X(2,p)**2 + X(3,p)**2 )

  enddo

  covA = covA / areaA
  covB = covB / areaB

  covminA = minval(covA) ; covmaxA = maxval(covA)
  covminB = minval(covB) ; covmaxB = maxval(covB)

  a%covA = (/ covminA, covmaxA /)
  a%covB = (/ covminB, covmaxB /)

  iworstA = maxloc( abs(covA-1.0_dp), 1 )
  iworstB = maxloc( abs(covB-1.0_dp), 1 )

  if ( talk ) then
    write(*,'(a,2f10.6)') '  Coverage of the faces by overlaps, patch A (min, max): ', covminA, covmaxA
    write(*,'(a,2f10.6)') '  Coverage of the faces by overlaps, patch B (min, max): ', covminB, covmaxB
  endif

  if ( maxval( abs(covA-1.0_dp) ) > ami_tol ) then
    write(*,'(a,i0,a,3es12.4)') '  Worst face of A: ', iworstA, ', centroid ', a%sA%C(:,iworstA)
    call ami_fatal('the faces of '//trim(a%nameA)//' are not covered by the faces of '//trim(a%nameB)// &
                   ': the patches do not overlap completely (see ami_tol).')
  endif

  if ( maxval( abs(covB-1.0_dp) ) > ami_tol ) then
    write(*,'(a,i0,a,3es12.4)') '  Worst face of B: ', iworstB, ', centroid ', a%sB%C(:,iworstB)
    call ami_fatal('the faces of '//trim(a%nameB)//' are not covered by the faces of '//trim(a%nameA)// &
                   ': the patches do not overlap completely (see ami_tol).')
  endif

  !
  ! > Corrected area vectors: the supermesh faces of a face add up exactly to the area vector of the face.
  !
  allocate( bA(3,nA), bB(3,nB) )

  bA = a%sA%S
  bB = -a%sB%S

  X0 = X

  call ami_balance( a%npair, ov%ia, ov%ib, w, nA, nB, bA, bB, X, resA, resB, mism )

  dXmax = 0.0_dp
  do p=1,a%npair
    dX = sqrt( sum( (X(:,p)-X0(:,p))**2 ) ) / w(p)
    dXmax = max( dXmax, dX )
    ! The corrected area vector has to point in the direction of the original one.
    if ( sum( X(:,p)*X0(:,p) ) <= 0.0_dp ) &
      call ami_fatal('the area vector of a supermesh face changed direction in the correction, check the interface meshes.')
  enddo

  a%dXmax = dXmax
  a%mism = mism
  a%resA = resA
  a%resB = resB

  totA = sum(areaA)
  totB = sum(areaB)

  if ( talk ) then
    write(*,'(a,es10.3,a,es10.3)') '  Area of patch A: ', totA, ',  patch B: ', totB
    write(*,'(a,es10.3)') '  Mismatch of the area vectors of the patches (relative): ', mism
    write(*,'(a,es10.3)') '  Max. relative correction of the area vector of an overlap: ', dXmax
    write(*,'(a,2es10.3)') '  Residual of the sums of area vectors, patches A and B (relative): ', resA, resB
  endif

  !
  ! > Store the overlaps
  !
  allocate( a%pA(a%npair), a%pB(a%npair), a%sx(a%npair), a%sy(a%npair), a%sz(a%npair) )
  allocate( a%cx(a%npair), a%cy(a%npair), a%cz(a%npair), a%wA(a%npair), a%wB(a%npair), a%face(a%npair) )

  a%pA = ov%ia(1:a%npair)
  a%pB = ov%ib(1:a%npair)
  a%sx = X(1,:)
  a%sy = X(2,:)
  a%sz = X(3,:)
  a%cx = ov%cx(1:a%npair)
  a%cy = ov%cy(1:a%npair)
  a%cz = ov%cz(1:a%npair)
  a%face = 0

  call group_pairs( a%npair, a%pA, nA, a%ptrA, a%lstA )
  call group_pairs( a%npair, a%pB, nB, a%ptrB, a%lstB )

  !
  ! > Galerkin weights
  !
  do p=1,a%npair
    w(p) = sqrt( a%sx(p)**2 + a%sy(p)**2 + a%sz(p)**2 )
  enddo

  do i=1,nA
    wsum = sum( w( a%lstA( a%ptrA(i):a%ptrA(i+1)-1 ) ) )
    do ip=a%ptrA(i),a%ptrA(i+1)-1
      a%wA( a%lstA(ip) ) = w( a%lstA(ip) ) / wsum
    enddo
  enddo

  do j=1,nB
    wsum = sum( w( a%lstB( a%ptrB(j):a%ptrB(j+1)-1 ) ) )
    do ip=a%ptrB(j),a%ptrB(j+1)-1
      a%wB( a%lstB(ip) ) = w( a%lstB(ip) ) / wsum
    enddo
  enddo

  if ( talk ) then

    nmin = nA
    nmax = 0
    do i=1,nA
      nmin = min( nmin, a%ptrA(i+1)-a%ptrA(i) )
      nmax = max( nmax, a%ptrA(i+1)-a%ptrA(i) )
    enddo

    write(*,'(a,i0,a,i0,a,f6.2)') '  Overlaps per face of A: min ', nmin, ', max ', nmax, ', average ', real(a%npair,dp)/real(nA,dp)

    call ami_report_interpolation( a )

  endif

  deallocate( areaA, areaB, covA, covB, X, X0, w, bA, bB )

end subroutine


subroutine ami_free_overlaps(a)
!
! Deallocates the overlaps of the previous build of the interface.
!
  implicit none

  type(ami_interface), intent(inout) :: a

  if ( allocated(a%pA) ) deallocate( a%pA, a%pB, a%sx, a%sy, a%sz, a%cx, a%cy, a%cz, a%wA, a%wB, a%face )
  if ( allocated(a%ptrA) ) deallocate( a%ptrA, a%lstA, a%ptrB, a%lstB )

end subroutine


subroutine ami_find_zone
!
! Region of the mesh that moves in a sliding interface: the cells that are connected through inner faces to the cells at the patch
! of the side ami_slide_side. The other side of the interface must not be connected to it other than over the interface.
!
  implicit none

  integer :: k, i, f, nz, head, c1, c2, nmov, nfix
  integer, dimension(:), allocatable :: queue
  logical :: sideA

  sideA = ( ami_slide_side == 'A' .or. ami_slide_side == 'a' )

  if ( .not. ( sideA .or. ami_slide_side == 'B' .or. ami_slide_side == 'b' ) ) &
    call ami_fatal('ami_slide_side has to be A or B.')

  if ( nAMI /= 1 ) call ami_fatal('a sliding interface is supported for a single pair of AMI patches (nAMI = 1).')

  allocate( ami_zone(numCells), queue(numCells) )
  ami_zone = .false.
  nz = 0

  k = 1
  ! (merge evaluates both of its arguments, so the cells of the two sides are not selected with it)
  if ( sideA ) then
    nmov = amiface(k)%sA%n
  else
    nmov = amiface(k)%sB%n
  endif

  do i=1,nmov
    if ( sideA ) then
      c1 = amiface(k)%sA%cell(i)
    else
      c1 = amiface(k)%sB%cell(i)
    endif
    if ( .not. ami_zone(c1) ) then
      ami_zone(c1) = .true.
      nz = nz + 1
      queue(nz) = c1
    endif
  enddo

  head = 1
  do while ( head <= nz )
    c1 = queue(head)
    head = head + 1
    do f=1,numInnerFaces
      if ( owner(f) == c1 ) then
        c2 = neighbour(f)
      elseif ( neighbour(f) == c1 ) then
        c2 = owner(f)
      else
        cycle
      endif
      if ( .not. ami_zone(c2) ) then
        ami_zone(c2) = .true.
        nz = nz + 1
        queue(nz) = c2
      endif
    enddo
  enddo

  deallocate( queue )

  ! No cell of the other side may be in the moving region.
  if ( sideA ) then
    nfix = amiface(k)%sB%n
  else
    nfix = amiface(k)%sA%n
  endif

  do i=1,nfix
    if ( sideA ) then
      c1 = amiface(k)%sB%cell(i)
    else
      c1 = amiface(k)%sA%cell(i)
    endif
    if ( ami_zone(c1) ) call ami_fatal('the two sides of the interface are connected through other faces: the region of '// &
                                       'the moving mesh would include both.')
  enddo

  write(*,'(a)') ' '
  write(*,'(a,i0,a,i0,a)') '  AMI, sliding interface: the moving region has ', nz, ' of ', numCells, ' cells.'

end subroutine


subroutine ami_find_zone_par
!
! Parallel run: the region of the mesh that moves in a sliding interface (see ami_find_zone). The seed is the cells at the patch of
! the moving side, which are all in one subdomain; the flag is propagated through the inner faces of every subdomain (not the
! supermesh faces) and across the process faces, until nothing changes anywhere. Called by all processes after the halo
! is set up.
!
  use geometry, only: numTotal
  implicit none

  integer :: i, f, ib, ijp, nInnerBase, nmovg
  logical :: sideA, changed, ch
  real(dp), dimension(:), allocatable :: zone

  sideA = ( ami_slide_side == 'A' .or. ami_slide_side == 'a' )

  if ( .not. ( sideA .or. ami_slide_side == 'B' .or. ami_slide_side == 'b' ) ) &
    call ami_fatal('ami_slide_side has to be A or B.')

  if ( par_max( nAMI ) /= 1 ) call ami_fatal('a sliding interface is supported for a single pair of AMI patches (nAMI = 1).')

  allocate( ami_zone(numCells), zone(numTotal) )
  zone = 0.0_dp

  if ( nAMI == 1 ) then
    if ( sideA ) then
      do i=1,amiface(1)%sA%n
        zone( amiface(1)%sA%cell(i) ) = 1.0_dp
      enddo
    else
      do i=1,amiface(1)%sB%n
        zone( amiface(1)%sB%cell(i) ) = 1.0_dp
      enddo
    endif
  endif

  nInnerBase = numInnerFaces - nAMIfaces

  do

    changed = .false.

    do
      ch = .false.
      do f=1,nInnerBase
        if ( ( zone(owner(f)) > 0.5_dp ) .neqv. ( zone(neighbour(f)) > 0.5_dp ) ) then
          zone(owner(f)) = 1.0_dp
          zone(neighbour(f)) = 1.0_dp
          ch = .true.
        endif
      enddo
      if ( .not. ch ) exit
      changed = .true.
    enddo

    call halo_exchange( fine_halo, zone )

    do ib=1,numBoundaries
      if ( trim(bctype(ib)) /= 'process' ) cycle
      do i=1,nfaces(ib)
        ijp = owner( startFace(ib) + i )
        if ( zone( iBndValueStart(ib) + i ) > 0.5_dp .and. zone(ijp) < 0.5_dp ) then
          zone(ijp) = 1.0_dp
          changed = .true.
        endif
      enddo
    enddo

    if ( .not. par_any( changed ) ) exit

  enddo

  ami_zone = ( zone(1:numCells) > 0.5_dp )

  ! No cell of the other side may be in the moving region.
  if ( nAMI == 1 ) then
    if ( sideA ) then
      do i=1,amiface(1)%sB%n
        if ( ami_zone( amiface(1)%sB%cell(i) ) ) call ami_fatal('the two sides of the interface are connected through other ' &
             //'faces: the region of the moving mesh would include both.')
      enddo
    else
      do i=1,amiface(1)%sA%n
        if ( ami_zone( amiface(1)%sA%cell(i) ) ) call ami_fatal('the two sides of the interface are connected through other ' &
             //'faces: the region of the moving mesh would include both.')
      enddo
    endif
  endif

  nmovg = par_sum( count( ami_zone ) )
  if ( is_root() ) then
    write(*,'(a)') ' '
    write(*,'(a,i0,a,i0,a)') '  AMI, sliding interface: the moving region has ', nmovg, ' of ', numCellsGlobal, ' cells.'
  endif

  deallocate( zone )

end subroutine


subroutine ami_update(talk)
!
! Sliding interface: rebuilds the supermesh for the current coordinates of the nodes and replaces the supermesh faces of the
! mesh. The area vectors and centroids of all other faces, and the centers of the cells, have to be up to date. If the pairs of
! cells connected over the interface have changed (ami_changed), the face numbers have changed too: ami_map maps the old face
! numbers to the new ones, and the arrays of the faces have to be remapped with ami_remap_faces. New faces get zero values.
!
  implicit none

  logical, intent(in) :: talk

  integer :: k

  do k=1,nAMI
    call face_set_geometry( amiface(k)%sA )
    call face_set_geometry( amiface(k)%sB )
    call ami_build_interface( amiface(k), talk )
  enddo

  call ami_insert_faces( talk )

end subroutine


subroutine ami_remap_faces(arr)
!
! Array of the faces (size of the number of faces before the last update of the interface) -> size numFaces of the new
! numbering. The values of the faces that are kept are copied, the new faces (supermesh faces) are set to zero.
!
  implicit none

  real(dp), dimension(:), allocatable, intent(inout) :: arr

  real(dp), dimension(:), allocatable :: t
  integer :: f

  if ( .not. ami_changed ) return

  allocate( t(numFaces) )
  t = 0.0_dp

  do f=1,min( size(arr), ami_nFacesPrev )
    if ( ami_map(f) > 0 ) t( ami_map(f) ) = arr(f)
  enddo

  call move_alloc( t, arr )

end subroutine


subroutine ami_balance(np,pa,pb,wi,nA,nB,bA,bB,X,resA,resB,mism)
!
! Weighted least squares correction of the area vectors X(:,p) of the overlaps p = 1..np (overlap p joins the face pa(p) of A
! and the face pb(p) of B), such that
!
!    sum of X over the overlaps of the face i of A  = bA(:,i),
!    sum of X over the overlaps of the face j of B  = bB(:,j).
!
! The correction of the overlap p is w(p)*( lambda(pa(p)) + mu(pb(p)) ), which minimizes sum (dX)^2/w for the given sums.
! The multipliers lambda, mu follow from a symmetric positive semi-definite system (a weighted graph Laplacian of the
! bipartite graph of the overlaps), solved by the conjugate gradient method with the Jacobi preconditioner for every
! component. The system is solvable only if the sum of bA equals the sum of bB (the patches have the same total area
! vector); the small difference (mism, relative to the sum of the magnitudes of bA) is distributed over the faces of B.
!
  implicit none

  integer, intent(in) :: np, nA, nB
  integer, dimension(np), intent(in) :: pa, pb
  real(dp), dimension(np), intent(in) :: wi
  real(dp), dimension(3,nA), intent(in) :: bA
  real(dp), dimension(3,nB), intent(in) :: bB
  real(dp), dimension(3,np), intent(inout) :: X
  real(dp), intent(out) :: resA, resB, mism

  integer, parameter :: maxit = 20000, maxrestart = 4
  integer :: kc, p, i, j, it, irestart
  real(dp), dimension(:), allocatable :: dA, dB, rhs, zz, rr, qq, pp, Ap, dsum, w
  integer, dimension(:), allocatable :: comp
  real(dp), dimension(:), allocatable :: cA, cB, cD
  real(dp) :: delta, alpha, beta, rz, rzn, bnorm, tol, scal, rnorm, rprev
  real(dp), dimension(3) :: tA, tB
  real(dp), dimension(:,:), allocatable :: sumA, sumB

  allocate( sumA(3,nA), sumB(3,nB) )
  allocate( dA(nA), dB(nB), w(np), comp(nA+nB), cA(nA+nB), cB(nA+nB), cD(nA+nB) )

  w = wi
  allocate( rhs(nA+nB), zz(nA+nB), rr(nA+nB), qq(nA+nB), pp(nA+nB), Ap(nA+nB), dsum(nA+nB) )

  ! Diagonal of the system: sum of the weights of the overlaps of a face.
  dA = 0.0_dp
  dB = 0.0_dp

  do p=1,np
    dA(pa(p)) = dA(pa(p)) + w(p)
    dB(pb(p)) = dB(pb(p)) + w(p)
  enddo

  dsum(1:nA) = dA
  dsum(nA+1:nA+nB) = dB

  ! Mismatch of the total area vectors of the patches.
  tA = 0.0_dp
  tB = 0.0_dp
  do i=1,nA
    tA = tA + bA(:,i)
  enddo
  do j=1,nB
    tB = tB + bB(:,j)
  enddo

  scal = 0.0_dp
  do i=1,nA
    scal = scal + sqrt( sum( bA(:,i)**2 ) )
  enddo

  mism = sqrt( sum( (tA-tB)**2 ) ) / scal

  ! Connected parts of the bipartite graph (union-find).
  do i=1,nA+nB
    comp(i) = i
  enddo
  do p=1,np
    i = find_root( pa(p) )
    j = find_root( nA + pb(p) )
    if ( i /= j ) comp(max(i,j)) = min(i,j)
  enddo
  do i=1,nA+nB
    comp(i) = find_root(i)
  enddo

  do kc=1,3

    ! Residual of the sums of the area vectors of the faces before the correction.
    sumA(kc,:) = 0.0_dp
    sumB(kc,:) = 0.0_dp

    do p=1,np
      sumA(kc,pa(p)) = sumA(kc,pa(p)) + X(kc,p)
      sumB(kc,pb(p)) = sumB(kc,pb(p)) + X(kc,p)
    enddo

    rhs(1:nA) = bA(kc,:) - sumA(kc,:)
    rhs(nA+1:nA+nB) = bB(kc,:) - sumB(kc,:)

    ! Make the system compatible: in every connected part of the graph the sums of the two parts of the right hand side must be
    ! equal (the null space of the matrix has one vector for every connected part).
    cA = 0.0_dp
    cB = 0.0_dp
    do i=1,nA
      cA(comp(i)) = cA(comp(i)) + rhs(i)
    enddo
    do j=1,nB
      cB(comp(nA+j)) = cB(comp(nA+j)) + rhs(nA+j)
      cD(comp(nA+j)) = 0.0_dp
    enddo
    do j=1,nB
      cD(comp(nA+j)) = cD(comp(nA+j)) + dB(j)
    enddo
    do j=1,nB
      rhs(nA+j) = rhs(nA+j) + ( cA(comp(nA+j)) - cB(comp(nA+j)) ) * dB(j) / cD(comp(nA+j))
    enddo

    ! Preconditioned conjugate gradient method, starting from zero. The recurrence of the residual loses its accuracy when
    ! the weights differ by orders of magnitude (slivers of the supermesh): the method is restarted from the true residual
    ! rhs - A.zz until the true residual is small.
    zz = 0.0_dp
    bnorm = sqrt( sum(rhs**2) )
    tol = max( 1.0e-14_dp * bnorm, 1.0e-14_dp * scal / sqrt( real(nA,dp) ) )
    rnorm = bnorm
    rprev = huge(1.0_dp)

    if ( bnorm > 1e-300_dp ) then

      do irestart=1,maxrestart

        call matvec( zz, Ap )
        rr = rhs - Ap
        rnorm = sqrt( sum(rr**2) )
        if ( rnorm <= tol .or. rnorm > 0.5_dp*rprev ) exit
        rprev = rnorm

        qq = rr / dsum
        pp = qq
        rz = sum( rr * qq )

        do it=1,maxit

          call matvec( pp, Ap )

          alpha = rz / sum( pp * Ap )

          zz = zz + alpha * pp
          rr = rr - alpha * Ap

          if ( sqrt( sum(rr**2) ) <= tol ) exit

          qq = rr / dsum
          rzn = sum( rr * qq )
          beta = rzn / rz
          rz = rzn
          pp = qq + beta * pp

        enddo

      enddo

      call matvec( zz, Ap )
      rnorm = sqrt( sum( (rhs - Ap)**2 ) )

      if ( rnorm > 100.0_dp*tol ) write(*,'(a,i0,a,es10.3)') '  Warning: AMI area vector correction, component ', kc, &
                                                    ' not converged, residual ', rnorm / bnorm

    endif

    do p=1,np
      X(kc,p) = X(kc,p) + w(p) * ( zz(pa(p)) + zz(nA+pb(p)) )
    enddo

  enddo

  ! Residual of the sums after the correction (relative to the sum of the magnitudes of the area vectors of A).
  sumA = 0.0_dp
  sumB = 0.0_dp

  do p=1,np
    sumA(:,pa(p)) = sumA(:,pa(p)) + X(:,p)
    sumB(:,pb(p)) = sumB(:,pb(p)) + X(:,p)
  enddo

  resA = 0.0_dp
  resB = 0.0_dp

  do i=1,nA
    resA = max( resA, sqrt( sum( (sumA(:,i)-bA(:,i))**2 ) ) / sqrt( sum( bA(:,i)**2 ) ) )
  enddo

  do j=1,nB
    resB = max( resB, sqrt( sum( (sumB(:,j)-bB(:,j))**2 ) ) / sqrt( sum( bB(:,j)**2 ) ) )
  enddo

  deallocate( dA, dB, w, comp, cA, cB, cD, rhs, zz, rr, qq, pp, Ap, dsum, sumA, sumB )

contains

  integer function find_root(k)
    integer, intent(in) :: k
    integer :: m
    m = k
    do while ( comp(m) /= m )
      m = comp(m)
    enddo
    find_root = m
  end function

  subroutine matvec(v,Av)
  ! Product of the system matrix and the vector v = (lambda, mu).
    real(dp), dimension(nA+nB), intent(in) :: v
    real(dp), dimension(nA+nB), intent(out) :: Av
    integer :: q

    Av(1:nA) = dA * v(1:nA)
    Av(nA+1:nA+nB) = dB * v(nA+1:nA+nB)

    do q=1,np
      Av(pa(q)) = Av(pa(q)) + w(q) * v(nA+pb(q))
      Av(nA+pb(q)) = Av(nA+pb(q)) + w(q) * v(pa(q))
    enddo

  end subroutine

end subroutine


subroutine group_pairs(np,pidx,nf,ptr,lst)
!
! Overlaps grouped by the face: the overlaps of the face i are lst(ptr(i):ptr(i+1)-1) (counting sort).
!
  implicit none

  integer, intent(in) :: np, nf
  integer, dimension(np), intent(in) :: pidx
  integer, dimension(:), allocatable, intent(out) :: ptr, lst

  integer :: p, i
  integer, dimension(:), allocatable :: fill

  allocate( ptr(nf+1), lst(np), fill(nf) )

  ptr = 0
  do p=1,np
    ptr(pidx(p)+1) = ptr(pidx(p)+1) + 1
  enddo

  ptr(1) = 1
  do i=1,nf
    ptr(i+1) = ptr(i+1) + ptr(i)
  enddo

  fill = 0
  do p=1,np
    i = pidx(p)
    lst( ptr(i) + fill(i) ) = p
    fill(i) = fill(i) + 1
  enddo

  deallocate( fill )

end subroutine


subroutine ami_insert_faces(talk)
!
! Inserts the supermesh faces of all interfaces in the mesh as inner faces, and removes the faces of the AMI patches from the
! boundary. In the update of a sliding interface the supermesh faces of the previous update are removed as well. Overlaps that join the same pair of cells (a cell with more faces on the interface) are merged into one face, and
! the faces are oriented from the cell with the lower number to the cell with the higher number, as other inner faces.
!
! Face arrays are rebuilt: first the old inner faces, then the new inner faces (sorted by owner and neighbour), then the
! boundary faces without the AMI patches. The data of the boundaries (nfaces, startFace, iBndValueStart) and the numbers of
! faces are updated. If the supermesh faces of the previous update connect the same pairs of cells as the new ones, only their
! values change and the numbering stays (ami_changed = .false.). Otherwise ami_map is the old -> new face number.
!
  implicit none

  logical, intent(in) :: talk

  logical :: same
  integer :: k, p, g, q, i, ib, f
  integer :: npTot, nNew, nRemoved, numInnerOld, numFacesOld, numInnerNew, numBndNew, numFacesNew, inew, cum, ngrp
  integer :: P1, N1
  integer(8), dimension(:), allocatable :: key
  integer, dimension(:), allocatable :: idx, gk, gp, map, grp, ownNew, neiNew
  integer, dimension(:), allocatable :: pairIface, pairLocal
  real(dp), dimension(:,:), allocatable :: S, C, fS, fC
  real(dp), dimension(:), allocatable :: rtmp
  integer, dimension(:), allocatable :: itmp
  integer, dimension(:,:), allocatable :: ntmp
  real(dp) :: sm(3), cc(3), dd, ar, wdist

  numInnerOld = numInnerFaces - nAMIfaces  ! Inner faces that are not supermesh faces: they keep their numbers.

  !
  ! > All overlaps of all interfaces in one list: owner, neighbour, area vector, centroid.
  !
  npTot = 0
  do k=1,nAMI
    npTot = npTot + amiface(k)%npair
  enddo

  allocate( key(npTot), gk(npTot), gp(npTot), S(3,npTot), C(3,npTot), pairIface(npTot), pairLocal(npTot) )

  q = 0
  do k=1,nAMI
    do p=1,amiface(k)%npair

      q = q + 1

      P1 = amiface(k)%sA%cell( amiface(k)%pA(p) )
      N1 = amiface(k)%sB%cell( amiface(k)%pB(p) )

      if ( P1 == N1 ) call ami_fatal('a cell has faces on both sides of the interface.')

      S(:,q) = (/ amiface(k)%sx(p), amiface(k)%sy(p), amiface(k)%sz(p) /)
      C(:,q) = (/ amiface(k)%cx(p), amiface(k)%cy(p), amiface(k)%cz(p) /)

      ! Owner is the cell with the lower number: reverse the area vector if the cell of A has the higher number.
      if ( P1 > N1 ) then
        gk(q) = N1
        gp(q) = P1
        S(:,q) = -S(:,q)
      else
        gk(q) = P1
        gp(q) = N1
      endif

      key(q) = int(gk(q),8) * int(numCells+1,8) + int(gp(q),8)

      pairIface(q) = k
      pairLocal(q) = p

    enddo
  enddo

  allocate( idx(npTot) )
  call sort_keys( npTot, key, idx )

  !
  ! > Merge the overlaps of the same pair of cells
  !
  allocate( grp(npTot) )  ! group of the sorted overlap
  ngrp = 0
  do q=1,npTot
    if ( q == 1 ) then
      ngrp = 1
    elseif ( key(idx(q)) /= key(idx(q-1)) ) then
      ngrp = ngrp + 1
    endif
    grp(q) = ngrp
  enddo

  nNew = ngrp

  allocate( fS(3,nNew), fC(3,nNew), ownNew(nNew), neiNew(nNew) )
  fS = 0.0_dp
  fC = 0.0_dp

  do q=1,npTot

    g = grp(q)
    i = idx(q)

    ar = sqrt( sum( S(:,i)**2 ) )

    fS(:,g) = fS(:,g) + S(:,i)
    fC(:,g) = fC(:,g) + ar * C(:,i) ! accumulate the centroid weighted by the area, divided below

    ownNew(g) = gk(i)
    neiNew(g) = gp(i)

    amiface( pairIface(i) )%face( pairLocal(i) ) = numInnerOld + g

  enddo

  call finish_centroids( )

  !
  ! > Same pairs of cells as in the supermesh faces that are in the mesh already: only the values change.
  !
  same = ( nNew == nAMIfaces .and. nNew > 0 )

  if ( same ) then
    do g=1,nNew
      if ( owner(numInnerOld+g) /= ownNew(g) .or. neighbour(numInnerOld+g) /= neiNew(g) ) then
        same = .false.
        exit
      endif
    enddo
  endif

  if ( same ) then

    do g=1,nNew
      f = numInnerOld + g
      arx(f) = fS(1,g)
      ary(f) = fS(2,g)
      arz(f) = fS(3,g)
      xf(f) = fC(1,g)
      yf(f) = fC(2,g)
      zf(f) = fC(3,g)
    enddo

    call new_face_coefficients( )

    ami_changed = .false.

    call ami_report_closure( talk )

    deallocate( key, gk, gp, S, C, pairIface, pairLocal, idx, grp, fS, fC, ownNew, neiNew )

    return

  endif

  !
  ! > Renumbering of the faces: old inner faces keep their numbers, new inner faces follow, boundary faces move up.
  !
  numFacesOld = numFaces

  allocate( map(numFacesOld) )
  map = 0

  do f=1,numInnerOld
    map(f) = f
  enddo

  nRemoved = 0
  inew = numInnerOld + nNew
  cum = numInnerFaces

  do ib=1,numBoundaries

    if ( startFace(ib) /= cum ) &
      call ami_fatal('the boundary patches are not listed in the order of their faces (startFace) in the boundary file.')

    do i=1,nfaces(ib)

      f = startFace(ib) + i

      if ( trim(bctype(ib)) == 'ami' ) then
        map(f) = 0
        nRemoved = nRemoved + 1
      else
        inew = inew + 1
        map(f) = inew
      endif

    enddo

    cum = cum + nfaces(ib)

  enddo

  numInnerNew = numInnerOld + nNew
  numBndNew = numBoundaryFaces - nRemoved
  numFacesNew = numInnerNew + numBndNew

  if ( talk ) then
    write(*,'(a)') ' '
    write(*,'(a,i0,a,i0,a)') '  AMI: ', nRemoved, ' boundary faces of the AMI patches replaced with ', nNew, ' inner faces'
  endif

  !
  ! > Rebuild the face arrays
  !
  call remap_real( arx, 1 )
  call remap_real( ary, 2 )
  call remap_real( arz, 3 )
  call remap_real( xf, 4 )
  call remap_real( yf, 5 )
  call remap_real( zf, 6 )

  ! owner
  allocate( itmp(numFacesNew) )
  itmp = 0
  itmp(1:numInnerOld) = owner(1:numInnerOld)
  itmp(numInnerOld+1:numInnerNew) = ownNew
  do f=numInnerOld+1,numFacesOld
    if ( map(f) > 0 ) itmp(map(f)) = owner(f)
  enddo
  call move_alloc( itmp, owner )

  ! neighbour
  allocate( itmp(numInnerNew) )
  itmp(1:numInnerOld) = neighbour(1:numInnerOld)
  itmp(numInnerOld+1:numInnerNew) = neiNew
  call move_alloc( itmp, neighbour )

  ! Vertices of the faces: the supermesh faces have no vertices in the list of the mesh nodes.
  allocate( ntmp(nomax,numFacesNew), itmp(numFacesNew) )
  ntmp = 0
  itmp = 0
  ntmp(:,1:numInnerOld) = node(:,1:numInnerOld)
  itmp(1:numInnerOld) = nnodes(1:numInnerOld)
  do f=numInnerOld+1,numFacesOld
    if ( map(f) > 0 ) then
      ntmp(:,map(f)) = node(:,f)
      itmp(map(f)) = nnodes(f)
    endif
  enddo
  call move_alloc( ntmp, node )
  call move_alloc( itmp, nnodes )

  ! Interpolation factor and diffusion coefficient, inner faces.
  ! (size numFaces as in module geometry: in a parallel run the faces of the process patches use them as inner faces)
  allocate( rtmp(numFacesNew) )
  rtmp = 0.0_dp
  rtmp(1:numInnerOld) = facint(1:numInnerOld)
  do f=numInnerOld+1,min( numFacesOld, size(facint) )
    if ( map(f) > 0 ) rtmp(map(f)) = facint(f)
  enddo
  call move_alloc( rtmp, facint )

  allocate( rtmp(numFacesNew) )
  rtmp = 0.0_dp
  rtmp(1:numInnerOld) = Df(1:numInnerOld)
  do f=numInnerOld+1,min( numFacesOld, size(Df) )
    if ( map(f) > 0 ) rtmp(map(f)) = Df(f)
  enddo
  call move_alloc( rtmp, Df )

  !
  ! > Data of the boundaries and numbers of faces
  !
  cum = numInnerNew

  do ib=1,numBoundaries

    if ( trim(bctype(ib)) == 'ami' ) nfaces(ib) = 0

    startFace(ib) = cum
    iBndValueStart(ib) = numCells + ( startFace(ib) - numInnerNew )

    cum = cum + nfaces(ib)

  enddo

  ! Periodic boundaries (the face of the twin patch is addressed with startFaceTwin + i).
  do i=1,nper
    startFaceTwin(i) = map( startFaceTwin(i) + 1 ) - 1
  enddo

  numInnerFaces = numInnerNew
  numBoundaryFaces = numBndNew
  numFaces = numFacesNew
  numTotal = numCells + numBoundaryFaces

  ! Point across each boundary face (used by the least-squares gradients): the face centre.
  if ( allocated(xcb) ) deallocate( xcb, ycb, zcb )
  allocate( xcb(numBoundaryFaces), ycb(numBoundaryFaces), zcb(numBoundaryFaces) )
  xcb = xf(numInnerFaces+1:numFaces)
  ycb = yf(numInnerFaces+1:numFaces)
  zcb = zf(numInnerFaces+1:numFaces)

  nAMIfaces = nNew

  call new_face_coefficients( )

  ! The numbering of the faces has changed: the map for the arrays of other modules.
  if ( allocated(ami_map) ) deallocate( ami_map )
  call move_alloc( map, ami_map )
  ami_nFacesPrev = numFacesOld
  ami_changed = .true.

  call ami_report_closure( talk )

  deallocate( key, gk, gp, S, C, pairIface, pairLocal, idx, grp, fS, fC, ownNew, neiNew )

contains

  subroutine new_face_coefficients
  ! Interpolation factor and Df of the new faces, as in module geometry.
    integer :: gg, ff, PP, NN

    do gg=1,nNew

      ff = numInnerOld + gg
      PP = owner(ff)
      NN = neighbour(ff)

      sm = (/ xc(NN)-xc(PP), yc(NN)-yc(PP), zc(NN)-zc(PP) /)

      dd = arx(ff)*sm(1) + ary(ff)*sm(2) + arz(ff)*sm(3)

      if ( dd <= 0.0_dp ) &
        call ami_fatal('a supermesh face is not directed from the owner cell to the neighbour cell (S.dPN <= 0), check the meshes.')

      Df(ff) = ( arx(ff)**2 + ary(ff)**2 + arz(ff)**2 ) / dd

      if ( interpolation_coeff_variant == 1 .or. interpolation_coeff_variant == 3 ) then

        ! Line P-N intersects the plane of the face: ratio |Pj'|/|PN|.
        facint(ff) = abs( arx(ff)*(xf(ff)-xc(PP)) + ary(ff)*(yf(ff)-yc(PP)) + arz(ff)*(zf(ff)-zc(PP)) ) / dd

      else

        ! |jP|/(|jP|+|jN|), j is the face centroid.
        cc = (/ xf(ff)-xc(PP), yf(ff)-yc(PP), zf(ff)-zc(PP) /)
        wdist = sqrt( sum(cc**2) )
        cc = (/ xf(ff)-xc(NN), yf(ff)-yc(NN), zf(ff)-zc(NN) /)
        facint(ff) = wdist / ( wdist + sqrt( sum(cc**2) ) )

      endif

    enddo

  end subroutine

  subroutine finish_centroids
  ! Centroids of the merged faces: divide the accumulated area-weighted centroids by the sum of the magnitudes of the overlaps.
    real(dp), dimension(nNew) :: asum
    integer :: qq, gg
    asum = 0.0_dp
    do qq=1,npTot
      gg = grp(qq)
      asum(gg) = asum(gg) + sqrt( sum( S(:,idx(qq))**2 ) )
    enddo
    do gg=1,nNew
      fC(:,gg) = fC(:,gg) / asum(gg)
    enddo
  end subroutine

  subroutine remap_real(arr,kind_)
  ! Face array of the size numFacesOld -> numFacesNew, with the new inner faces and without the removed boundary faces.
    real(dp), dimension(:), allocatable, intent(inout) :: arr
    integer, intent(in) :: kind_
    real(dp), dimension(:), allocatable :: t
    integer :: ff

    allocate( t(numFacesNew) )
    t = 0.0_dp

    t(1:numInnerOld) = arr(1:numInnerOld)

    if ( kind_ <= 3 ) then
      t(numInnerOld+1:numInnerNew) = fS(kind_,:)   ! arx, ary, arz
    else
      t(numInnerOld+1:numInnerNew) = fC(kind_-3,:) ! xf, yf, zf
    endif

    do ff=numInnerOld+1,numFacesOld
      if ( map(ff) > 0 ) t(map(ff)) = arr(ff)
    enddo

    call move_alloc( t, arr )

  end subroutine

end subroutine


subroutine sort_keys(n,key,idx)
!
! Heap sort of the integer keys; idx is the permutation that sorts them in the ascending order.
!
  implicit none

  integer, intent(in) :: n
  integer(8), dimension(n), intent(in) :: key
  integer, dimension(n), intent(out) :: idx

  integer :: i, l, ir, j, ii

  do i=1,n
    idx(i) = i
  enddo

  if ( n < 2 ) return

  l = n/2 + 1
  ir = n

  do
    if ( l > 1 ) then
      l = l - 1
      ii = idx(l)
    else
      ii = idx(ir)
      idx(ir) = idx(1)
      ir = ir - 1
      if ( ir == 1 ) then
        idx(1) = ii
        exit
      endif
    endif

    i = l
    j = l + l

    do while ( j <= ir )
      if ( j < ir ) then
        if ( key(idx(j)) < key(idx(j+1)) ) j = j + 1
      endif
      if ( key(ii) < key(idx(j)) ) then
        idx(i) = idx(j)
        i = j
        j = j + j
      else
        j = ir + 1
      endif
    enddo

    idx(i) = ii

  enddo

end subroutine


subroutine ami_report_closure(talk)
!
! Closure of the cells (sum of the face area vectors, relative to the sum of their magnitudes) after the supermesh faces have
! been inserted: the maximum over all cells, and over the cells that have a face on an interface.
!
  implicit none

  logical, intent(in) :: talk

  integer :: f, c
  real(dp), dimension(:,:), allocatable :: cl
  real(dp), dimension(:), allocatable :: mg
  logical, dimension(:), allocatable :: onAMI
  real(dp) :: r, rAll, rAMI

  allocate( cl(3,numCells), mg(numCells), onAMI(numCells) )

  cl = 0.0_dp
  mg = 0.0_dp
  onAMI = .false.

  do f=1,numInnerFaces
    cl(1,owner(f)) = cl(1,owner(f)) + arx(f)
    cl(2,owner(f)) = cl(2,owner(f)) + ary(f)
    cl(3,owner(f)) = cl(3,owner(f)) + arz(f)
    cl(1,neighbour(f)) = cl(1,neighbour(f)) - arx(f)
    cl(2,neighbour(f)) = cl(2,neighbour(f)) - ary(f)
    cl(3,neighbour(f)) = cl(3,neighbour(f)) - arz(f)
    r = sqrt( arx(f)**2 + ary(f)**2 + arz(f)**2 )
    mg(owner(f)) = mg(owner(f)) + r
    mg(neighbour(f)) = mg(neighbour(f)) + r
  enddo

  do f=numInnerFaces+1,numFaces
    cl(1,owner(f)) = cl(1,owner(f)) + arx(f)
    cl(2,owner(f)) = cl(2,owner(f)) + ary(f)
    cl(3,owner(f)) = cl(3,owner(f)) + arz(f)
    mg(owner(f)) = mg(owner(f)) + sqrt( arx(f)**2 + ary(f)**2 + arz(f)**2 )
  enddo

  do f=numInnerFaces-nAMIfaces+1,numInnerFaces
    onAMI(owner(f)) = .true.
    onAMI(neighbour(f)) = .true.
  enddo

  rAll = 0.0_dp
  rAMI = 0.0_dp

  do c=1,numCells
    r = sqrt( sum( cl(:,c)**2 ) ) / mg(c)
    rAll = max( rAll, r )
    if ( onAMI(c) ) rAMI = max( rAMI, r )
  enddo

  ami_closure = rAMI

  if ( talk ) then
    write(*,'(a,es10.3)') '  Cell closure, max over all cells (sum S_f / sum |S_f|): ', rAll
    write(*,'(a,es10.3)') '  Cell closure, max over cells at the interface:          ', rAMI
  endif

  deallocate( cl, mg, onAMI )

end subroutine


subroutine ami_report_interpolation(a)
!
! Check of the Galerkin interpolation weights: a constant field has to be reproduced exactly, and the integral of a linear
! field over the patch has to be the same on both patches after the interpolation from the patch A to the patch B.
!
  implicit none

  type(ami_interface), intent(in) :: a

  integer :: i, j
  real(dp), dimension(:), allocatable :: phiA, oneA, phiB, oneB
  real(dp) :: intA, intB, e1, e2, ar
  real(dp) :: wsMinA, wsMaxA, wsMinB, wsMaxB, ws

  allocate( phiA(a%nA), oneA(a%nA), phiB(a%nB), oneB(a%nB) )

  do i=1,a%nA
    phiA(i) = 1.0_dp + a%sA%C(1,i) + 2.0_dp*a%sA%C(2,i) + 3.0_dp*a%sA%C(3,i)
  enddo

  oneA = 1.0_dp

  call ami_AtoB( a, phiA, phiB )
  call ami_AtoB( a, oneA, oneB )

  intA = 0.0_dp
  do i=1,a%nA
    ar = sqrt( sum( a%sA%S(:,i)**2 ) )
    intA = intA + ar * phiA(i)
  enddo

  intB = 0.0_dp
  do j=1,a%nB
    ar = sqrt( sum( a%sB%S(:,j)**2 ) )
    intB = intB + ar * phiB(j)
  enddo

  e1 = abs( intB - intA ) / abs( intA )
  e2 = maxval( abs( oneB - 1.0_dp ) )

  ! Range of the sums of weights.
  wsMinA = huge(1.0_dp) ; wsMaxA = -huge(1.0_dp)
  wsMinB = huge(1.0_dp) ; wsMaxB = -huge(1.0_dp)

  do i=1,a%nA
    ws = sum( a%wA( a%lstA( a%ptrA(i):a%ptrA(i+1)-1 ) ) )
    wsMinA = min(wsMinA,ws)
    wsMaxA = max(wsMaxA,ws)
  enddo

  do j=1,a%nB
    ws = sum( a%wB( a%lstB( a%ptrB(j):a%ptrB(j+1)-1 ) ) )
    wsMinB = min(wsMinB,ws)
    wsMaxB = max(wsMaxB,ws)
  enddo

  write(*,'(a,2es11.3)') '  Sums of Galerkin weights per face of A (min, max): ', wsMinA, wsMaxA
  write(*,'(a,2es11.3)') '  Sums of Galerkin weights per face of B (min, max): ', wsMinB, wsMaxB
  write(*,'(a,es10.3)') '  Interpolation A->B of a constant field, max error:      ', e2
  write(*,'(a,es10.3)') '  Interpolation A->B of a linear field, integral error:   ', e1

  deallocate( phiA, oneA, phiB, oneB )

end subroutine


subroutine ami_AtoB(a,phiA,phiB)
!
! Galerkin projection of a piecewise constant field from the faces of the patch A to the faces of the patch B (face values in
! the order of the faces in the patches).
!
  implicit none

  type(ami_interface), intent(in) :: a
  real(dp), dimension(a%nA), intent(in) :: phiA
  real(dp), dimension(a%nB), intent(out) :: phiB

  integer :: j, ip

  do j=1,a%nB
    phiB(j) = 0.0_dp
    do ip=a%ptrB(j),a%ptrB(j+1)-1
      phiB(j) = phiB(j) + a%wB( a%lstB(ip) ) * phiA( a%pA( a%lstB(ip) ) )
    enddo
  enddo

end subroutine


subroutine ami_BtoA(a,phiB,phiA)
!
! Galerkin projection of a piecewise constant field from the faces of the patch B to the faces of the patch A.
!
  implicit none

  type(ami_interface), intent(in) :: a
  real(dp), dimension(a%nB), intent(in) :: phiB
  real(dp), dimension(a%nA), intent(out) :: phiA

  integer :: i, ip

  do i=1,a%nA
    phiA(i) = 0.0_dp
    do ip=a%ptrA(i),a%ptrA(i+1)-1
      phiA(i) = phiA(i) + a%wA( a%lstA(ip) ) * phiB( a%pB( a%lstA(ip) ) )
    enddo
  enddo

end subroutine


integer function patch_index(name)
!
! Index of the boundary region with the given name, 0 if there is none.
!
  implicit none

  character(len=*), intent(in) :: name
  integer :: ib

  patch_index = 0

  do ib=1,numBoundaries
    if ( trim(bcname(ib)) == trim(name) ) then
      patch_index = ib
      return
    endif
  enddo

end function


subroutine ami_fatal(msg)
!
! Message and stop.
!
  implicit none

  character(len=*), intent(in) :: msg

  write(*,'(a)') ' '
  write(*,'(a)') '  Fatal error in AMI: '//trim(msg)
  write(*,'(a)') ' '

  if ( parallel ) call abort_run( '' )

  stop

end subroutine


end module ami
