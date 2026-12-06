module candidates_hessian
!
! Purpose:
!   Selection of the cells to refine or to coarsen, and of the direction in which a cell is split,
!   based on the Hessian of a scalar field.
!
! Description:
!   The error of a piecewise linear representation of a field phi in a cell is governed by the second
!   derivatives of phi. For a cut of the cell by a plane of the normal n, which halves the extent h_n of the cell in
!   the direction n, the quantity
!
!       eta(n) = n^T |H| n * h_n^2
!
!   is the interpolation error estimate in that direction, with |H| = R |Lambda| R^T the Hessian with the
!   absolute values of its eigenvalues. The cell is a candidate for refinement if the largest eta over the candidate
!   directions is large, and the direction with the largest eta is the one the cell is split in. Directions are either
!   the normals of the faces of the cell (mode 'faces', keeps the cells of a block mesh aligned with the mesh), or
!   the eigenvectors of the Hessian (mode 'hessian', the most effective direction according to the Hessian, gives
!   oblique cuts). Any other error estimate can be used instead of the Hessian by filling the array eta and
!   calling candidates_select_cells, which applies the thresholds and the refinement constraints only.
!
!   The Hessian is computed in the face based way of the code: the gradient is computed with the Gauss theorem
!   and the gradient components are differentiated once more with the Gauss theorem, with the gradient
!   interpolated linearly to the inner faces and taken from the cell on the boundary faces.
!
!   Refinement constraints:
!     - maximum level of the refinement tree (maxLevel),
!     - minimum volume of a cell produced by refinement (minVol),
!     - maximum number of cells of the mesh (maxCells),
!     - grading: a cell is not split if the half of its volume would be smaller than the volume of the smallest
!       neighbour divided by gradeRatio (gradeRatio <= 0: no grading constraint). Since a face based finite
!       volume method needs no hanging node treatment, this constraint is for the smoothness of the mesh only.
!
!   Coarsening: two sibling leaves of the tree are merged if both have eta below the coarsening threshold.
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use geometry
  use refinement_tree, only: reftree_type, sort_keys
  use mesh_cutter, only: polymesh_type, polymesh_cell_extent

  implicit none

  private

  ! Options of the selection of candidates and the refinement constraints.
  type, public :: candidate_options_type
    character(len=8) :: mode = 'faces'          ! directions of splitting: 'faces' or 'hessian'
    real(dp) :: etaRefine = 1.0e-2_dp           ! refine the cells with eta >= etaRefine (used if fracRefine <= 0)
    real(dp) :: fracRefine = 0.0_dp             ! if > 0: refine this fraction of the cells with the largest eta
    real(dp) :: etaCoarsen = -1.0_dp            ! coarsen siblings with eta < etaCoarsen; < 0: 0.1 * refinement threshold
    integer :: maxLevel = 4                     ! maximum level of the refinement tree
    real(dp) :: minVol = 0.0_dp                 ! minimum volume of a cell produced by refinement
    integer :: maxCells = 100000000             ! maximum number of cells
    real(dp) :: gradeRatio = 0.0_dp             ! maximum volume ratio of neighbouring cells (<= 0: not used)
    real(dp) :: dirTol = 0.99_dp                ! candidate directions with |n.m| > dirTol are the same direction
  end type

  public :: hessian_scalar_field
  public :: eigen_sym3
  public :: candidates_direction
  public :: candidates_error
  public :: candidates_select_cells

contains


subroutine hessian_scalar_field(phi,hess)
!
! Purpose:
!   Hessian of the scalar field phi (cell values 1:numCells and boundary face values numCells+1:numTotal).
!   hess(:,i) = (xx, xy, xz, yy, yz, zz) components of the Hessian of cell i.
!
  implicit none
  real(dp), dimension(numTotal), intent(in) :: phi
  real(dp), dimension(6,numCells), intent(out) :: hess

  integer :: i,ijp,ijn,ijb,iface,ib
  real(dp) :: fxn,fxp,fi,volr
  real(dp), dimension(3) :: gf
  real(dp), dimension(3,3) :: hm
  real(dp), dimension(:,:), allocatable :: g
  real(dp), dimension(:,:,:), allocatable :: h

  allocate( g(3,numCells) )
  allocate( h(3,3,numCells) )

  g = 0.0_dp
  h = 0.0_dp

  ! Gradient, Gauss theorem
  do i=1,numInnerFaces
    ijp = owner(i)
    ijn = neighbour(i)
    fxn = facint(i)
    fxp = 1.0_dp - fxn
    fi = phi(ijp)*fxp + phi(ijn)*fxn
    g(1,ijp) = g(1,ijp) + fi*arx(i)
    g(2,ijp) = g(2,ijp) + fi*ary(i)
    g(3,ijp) = g(3,ijp) + fi*arz(i)
    g(1,ijn) = g(1,ijn) - fi*arx(i)
    g(2,ijn) = g(2,ijn) - fi*ary(i)
    g(3,ijn) = g(3,ijn) - fi*arz(i)
  enddo

  do ib=1,numBoundaries
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = numCells + iface - numInnerFaces
      g(1,ijp) = g(1,ijp) + phi(ijb)*arx(iface)
      g(2,ijp) = g(2,ijp) + phi(ijb)*ary(iface)
      g(3,ijp) = g(3,ijp) + phi(ijb)*arz(iface)
    enddo
  enddo

  do i=1,numCells
    g(:,i) = g(:,i) / vol(i)
  enddo

  ! Hessian: gradient of the gradient components, h(k,j) = d g_j / d x_k
  do i=1,numInnerFaces
    ijp = owner(i)
    ijn = neighbour(i)
    fxn = facint(i)
    fxp = 1.0_dp - fxn
    gf = g(:,ijp)*fxp + g(:,ijn)*fxn
    h(1,:,ijp) = h(1,:,ijp) + arx(i)*gf
    h(2,:,ijp) = h(2,:,ijp) + ary(i)*gf
    h(3,:,ijp) = h(3,:,ijp) + arz(i)*gf
    h(1,:,ijn) = h(1,:,ijn) - arx(i)*gf
    h(2,:,ijn) = h(2,:,ijn) - ary(i)*gf
    h(3,:,ijn) = h(3,:,ijn) - arz(i)*gf
  enddo

  do ib=1,numBoundaries
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      gf = g(:,ijp)
      h(1,:,ijp) = h(1,:,ijp) + arx(iface)*gf
      h(2,:,ijp) = h(2,:,ijp) + ary(iface)*gf
      h(3,:,ijp) = h(3,:,ijp) + arz(iface)*gf
    enddo
  enddo

  do i=1,numCells
    volr = 1.0_dp / vol(i)
    hm = h(:,:,i)*volr
    hm = 0.5_dp*( hm + transpose(hm) )
    hess(1,i) = hm(1,1)
    hess(2,i) = hm(1,2)
    hess(3,i) = hm(1,3)
    hess(4,i) = hm(2,2)
    hess(5,i) = hm(2,3)
    hess(6,i) = hm(3,3)
  enddo

  deallocate( g, h )

end subroutine


subroutine eigen_sym3(a,lam,vec)
!
! Purpose:
!   Eigenvalues and eigenvectors of a symmetric 3x3 matrix by the Jacobi method.
!   a = (xx, xy, xz, yy, yz, zz). lam(1:3) in descending order of |lam|, vec(:,k) is the unit eigenvector of lam(k).
!
  implicit none
  real(dp), dimension(6), intent(in) :: a
  real(dp), dimension(3), intent(out) :: lam
  real(dp), dimension(3,3), intent(out) :: vec

  integer :: sweep,p,q,r,k
  real(dp) :: m(3,3),t,c,s,tau,theta,off,mpq,mrp,mrq,vp,vq
  integer :: ord(3)

  m(1,1) = a(1); m(1,2) = a(2); m(1,3) = a(3)
  m(2,1) = a(2); m(2,2) = a(4); m(2,3) = a(5)
  m(3,1) = a(3); m(3,2) = a(5); m(3,3) = a(6)

  vec = 0.0_dp
  vec(1,1) = 1.0_dp
  vec(2,2) = 1.0_dp
  vec(3,3) = 1.0_dp

  do sweep=1,50

    off = abs(m(1,2)) + abs(m(1,3)) + abs(m(2,3))
    if( off <= 1.0e-15_dp * ( abs(m(1,1)) + abs(m(2,2)) + abs(m(3,3)) ) + 1.0e-300_dp ) exit

    do p=1,2
      do q=p+1,3

        if( abs(m(p,q)) <= 1.0e-300_dp ) cycle

        theta = ( m(q,q) - m(p,p) ) / ( 2.0_dp*m(p,q) )
        t = sign( 1.0_dp, theta ) / ( abs(theta) + sqrt( theta*theta + 1.0_dp ) )
        c = 1.0_dp / sqrt( t*t + 1.0_dp )
        s = t*c
        tau = s / ( 1.0_dp + c )

        mpq = m(p,q)
        m(p,p) = m(p,p) - t*mpq
        m(q,q) = m(q,q) + t*mpq
        m(p,q) = 0.0_dp
        m(q,p) = 0.0_dp

        r = 6 - p - q
        mrp = m(r,p)
        mrq = m(r,q)
        m(r,p) = mrp - s*( mrq + tau*mrp )
        m(r,q) = mrq + s*( mrp - tau*mrq )
        m(p,r) = m(r,p)
        m(q,r) = m(r,q)

        do k=1,3
          vp = vec(k,p)
          vq = vec(k,q)
          vec(k,p) = vp - s*( vq + tau*vp )
          vec(k,q) = vq + s*( vp - tau*vq )
        enddo

      enddo
    enddo

  enddo

  lam = [ m(1,1), m(2,2), m(3,3) ]

  ! Sort by decreasing absolute value
  ord = [ 1, 2, 3 ]
  do p=1,2
    do q=p+1,3
      if( abs(lam(ord(q))) > abs(lam(ord(p))) ) then
        k = ord(p); ord(p) = ord(q); ord(q) = k
      endif
    enddo
  enddo

  m = vec
  do k=1,3
    vec(:,k) = m(:,ord(k))
  enddo
  lam = lam(ord)

end subroutine


subroutine candidates_direction(pm,c,hess,opt,nvec,eta)
!
! Purpose:
!   Direction of the split of cell c and the error estimate of the cell, eta = max over directions of
!   n^T |H| n h_n^2. nvec is the unit normal of the best direction. The face lists of pm must exist.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  integer, intent(in) :: c
  real(dp), dimension(6), intent(in) :: hess
  type(candidate_options_type), intent(in) :: opt
  real(dp), dimension(3), intent(out) :: nvec
  real(dp), intent(out) :: eta

  integer, parameter :: maxDir = 64
  integer :: i,k,nd,f,m,np
  real(dp) :: lam(3),vec(3,3),absH(3,3),smin,smax,sc,nx,ny,nz,nn,dd
  real(dp) :: dir(3,maxDir)
  real(dp) :: x1,y1,z1,x2,y2,z2
  logical :: same

  call eigen_sym3( hess, lam, vec )

  ! |H| = R |Lambda| R^T
  absH = 0.0_dp
  do k=1,3
    do i=1,3
      do m=1,3
        absH(i,m) = absH(i,m) + abs(lam(k))*vec(i,k)*vec(m,k)
      enddo
    enddo
  enddo

  ! Candidate directions
  nd = 0
  if( opt%mode == 'hessian' ) then

    do k=1,3
      nd = nd + 1
      dir(:,nd) = vec(:,k)
    enddo

  else

    do i=1,pm%cface(c)%n
      f = pm%cface(c)%v(i)
      np = pm%fnn(f)
      ! Newell's normal of the face
      nx = 0.0_dp; ny = 0.0_dp; nz = 0.0_dp
      do k=1,np
        m = k + 1
        if( m > np ) m = 1
        x1 = pm%px(pm%fnode(k,f)); y1 = pm%py(pm%fnode(k,f)); z1 = pm%pz(pm%fnode(k,f))
        x2 = pm%px(pm%fnode(m,f)); y2 = pm%py(pm%fnode(m,f)); z2 = pm%pz(pm%fnode(m,f))
        nx = nx + ( y1 - y2 )*( z1 + z2 )
        ny = ny + ( z1 - z2 )*( x1 + x2 )
        nz = nz + ( x1 - x2 )*( y1 + y2 )
      enddo
      nn = sqrt( nx*nx + ny*ny + nz*nz )
      if( nn <= 1.0e-300_dp ) cycle
      nx = nx/nn; ny = ny/nn; nz = nz/nn

      same = .false.
      do k=1,nd
        if( abs( dir(1,k)*nx + dir(2,k)*ny + dir(3,k)*nz ) > opt%dirTol ) then
          same = .true.
          exit
        endif
      enddo
      if( .not. same .and. nd < maxDir ) then
        nd = nd + 1
        dir(:,nd) = [ nx, ny, nz ]
      endif
    enddo

  endif

  eta = -1.0_dp
  nvec = [ 1.0_dp, 0.0_dp, 0.0_dp ]

  do k=1,nd
    nx = dir(1,k); ny = dir(2,k); nz = dir(3,k)
    call polymesh_cell_extent( pm, c, nx, ny, nz, smin, smax )
    dd = smax - smin
    sc = ( nx*( absH(1,1)*nx + absH(1,2)*ny + absH(1,3)*nz ) &
         + ny*( absH(2,1)*nx + absH(2,2)*ny + absH(2,3)*nz ) &
         + nz*( absH(3,1)*nx + absH(3,2)*ny + absH(3,3)*nz ) ) * dd*dd
    if( sc > eta ) then
      eta = sc
      nvec = dir(:,k)
    endif
  enddo

end subroutine


subroutine candidates_error(pm,phi,opt,eta,ndir)
!
! Purpose:
!   Hessian based error estimate eta(1:numCells) and the best split direction ndir(1:3,1:numCells) of
!   every cell for the field phi.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  real(dp), dimension(numTotal), intent(in) :: phi
  type(candidate_options_type), intent(in) :: opt
  real(dp), dimension(numCells), intent(out) :: eta
  real(dp), dimension(3,numCells), intent(out) :: ndir

  integer :: c
  real(dp), dimension(:,:), allocatable :: hess

  allocate( hess(6,numCells) )

  call hessian_scalar_field( phi, hess )

  do c=1,numCells
    call candidates_direction( pm, c, hess(:,c), opt, ndir(:,c), eta(c) )
  enddo

  deallocate( hess )

end subroutine


subroutine candidates_select_cells(pm,tree,cellnode,cvol,eta,ndir,opt,nref,refCell,refD,nco,coNode,thrRefine)
!
! Purpose:
!   Selects the cells to refine and the pairs of sibling leaves to coarsen, from the error estimate eta and the
!   split directions ndir, and applies the refinement constraints.
!
! Description:
!   cvol(c) is the volume of cell c.
!   cellnode(c) is the leaf of the refinement tree that is the cell c of the mesh pm.
!   On exit refCell(1:nref) are the cells to split (the cell with the largest eta first), refD their cutting
!   plane offsets: the plane is  ndir(:,c).x = refD(i), at the middle of the extent of the cell in the direction ndir.
!   coNode(1:nco) are the nodes of the tree whose two children are to be merged.
!   A cell selected for refinement is never coarsened.
!
  implicit none
  type(polymesh_type), intent(in) :: pm
  type(reftree_type), intent(in) :: tree
  integer, dimension(:), intent(in) :: cellnode
  real(dp), dimension(:), intent(in) :: cvol
  real(dp), dimension(:), intent(in) :: eta
  real(dp), dimension(:,:), intent(in) :: ndir
  type(candidate_options_type), intent(in) :: opt
  integer, intent(out) :: nref,nco
  integer, dimension(:), allocatable, intent(out) :: refCell,coNode
  real(dp), dimension(:), allocatable, intent(out) :: refD
  real(dp), intent(out), optional :: thrRefine

  integer :: c,i,k,f,o,n,nn,p,s,sc,ncand,room,nc
  real(dp) :: thr,thrco,lo,hi,mid,etamax,smin,smax,vmin
  integer(8), dimension(:), allocatable :: key
  integer, dimension(:), allocatable :: idx,cellOfNode,mark

  nc = size(eta)

  ! Threshold of refinement
  etamax = maxval( eta )
  if( opt%fracRefine > 0.0_dp ) then
    lo = 0.0_dp
    hi = etamax
    do k=1,60
      mid = 0.5_dp*( lo + hi )
      if( real( count( eta >= mid ), dp ) > opt%fracRefine*nc ) then
        lo = mid
      else
        hi = mid
      endif
    enddo
    thr = hi
  else
    thr = opt%etaRefine
  endif

  thrco = opt%etaCoarsen
  if( thrco < 0.0_dp ) thrco = 0.1_dp*thr

  if( present(thrRefine) ) thrRefine = thr

  ! Candidates sorted by decreasing eta
  ncand = count( eta >= thr .and. eta > 0.0_dp )
  allocate( key(ncand), idx(ncand) )
  k = 0
  do c=1,nc
    if( eta(c) >= thr .and. eta(c) > 0.0_dp ) then
      k = k + 1
      idx(k) = c
      key(k) = -nint( eta(c)/etamax * 1.0e15_dp, 8 )
    endif
  enddo
  call sort_keys( key, idx )

  allocate( refCell(max(ncand,1)), refD(max(ncand,1)) )
  allocate( mark(nc) )
  mark = 0
  nref = 0
  room = opt%maxCells - nc

  do i=1,ncand
    c = idx(i)
    n = cellnode(c)

    if( nref >= room ) exit
    if( tree%level(n) >= opt%maxLevel ) cycle
    if( 0.5_dp*cvol(c) < opt%minVol ) cycle

    if( opt%gradeRatio > 0.0_dp ) then
      vmin = huge(1.0_dp)
      do k=1,pm%cface(c)%n
        f = pm%cface(c)%v(k)
        o = pm%fown(f)
        nn = pm%fnbr(f)
        if( nn == 0 ) cycle
        if( o == c ) then
          vmin = min( vmin, cvol(nn) )
        else
          vmin = min( vmin, cvol(o) )
        endif
      enddo
      if( 0.5_dp*cvol(c) < vmin/opt%gradeRatio ) cycle
    endif

    call polymesh_cell_extent( pm, c, ndir(1,c), ndir(2,c), ndir(3,c), smin, smax )

    nref = nref + 1
    refCell(nref) = c
    refD(nref) = 0.5_dp*( smin + smax )
    mark(c) = 1
  enddo

  deallocate( key, idx )

  ! Coarsening: both children of a node are leaves, with small eta, and not refined
  allocate( cellOfNode(tree%nNodes) )
  cellOfNode = 0
  do c=1,nc
    cellOfNode(cellnode(c)) = c
  enddo

  allocate( coNode(max(nc/2,1)) )
  nco = 0

  do c=1,nc
    n = cellnode(c)
    p = tree%parent(n)
    if( p == 0 ) cycle
    if( tree%child(1,p) /= n ) cycle        ! visit every pair once, from the first child
    s = tree%child(2,p)
    sc = cellOfNode(s)
    if( sc == 0 ) cycle                     ! the sibling is not a leaf
    if( mark(c) /= 0 .or. mark(sc) /= 0 ) cycle
    if( eta(c) >= thrco .or. eta(sc) >= thrco ) cycle
    nco = nco + 1
    coNode(nco) = p
  enddo

  deallocate( cellOfNode, mark )

end subroutine

end module
