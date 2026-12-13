module dbns_agglomeration
!
! Purpose:
!   Sequence of agglomerated (coarse) grids for the FAS / FMG-FAS multigrid of the density-based solver.
!
! Description:
!   Agglomeration multigrid after Lygidakis, Sarakinos & Nikolos, Adv. Eng. Softw. 101 (2016) 77-97 (sec. 3.1),
!   transferred from their node-centred (median-dual) setting to the cell-centred freeCappuccino mesh: the
!   control volumes are the mesh cells, "nodes" are cells, "edges" are inner faces.
!
!   Level 1 is the fine mesh (copied from module geometry). Level l+1 is built from level l by fusing
!   neighbouring control volumes:
!     * Advancing front from the walls: the first seed list holds the cells touching a 'wall' patch
!       (any boundary cell if there is no wall); the next seed list holds the not yet agglomerated
!       neighbours of the new agglomerates, ordered by the number of times they were touched by the front
!       (most touched first), ties broken by the smaller number of neighbours (Lygidakis et al. step 5).
!     * Growth of an agglomerate from its seed: the eligible neighbour with the strongest connection to the
!       agglomerate is added until the size limit is reached. Strength = sum over the shared faces of
!       |S_f|/d_PN ('directional': in stretched boundary-layer cells the wall-normal neighbours are taken
!       first, the agglomerates become lines normal to the wall and the coarse cells are less stretched -
!       the directional agglomeration of Mavriplis 1997 / Nishikawa et al. 2010) or the number of shared faces
!       ('isotropic'). On a uniform quad/hex mesh both give 2x2 (2x2x2) blocks.
!     * Size limits (rule g): mg_max_agg interior (4 in 2D, 8 in 3D), mg_max_agg_bnd for boundary cells
!       (2 in 2D, 4 in 3D).
!     * Boundary rules (a)-(e): a cell may only be fused with cells touching exactly the same set of
!       boundary patches (interior with interior, wall with wall of the same patch, ...); a cell touching two
!       or more patches other than symmetry/empty, or whose own boundary faces form a corner (normals more
!       than 30 deg apart), stays a singleton on all coarser levels; two boundary cells are fused only if their
!       mean boundary normals differ by less than mg_max_angle.
!     * Left-over singletons are added to the eligible neighbouring agglomerate with the fewest members
!       (step 7).
!   The coarse geometry: volume = sum, centroid = volume-weighted mean, a coarse inner face for each pair of
!   adjacent agglomerates with the summed (consistently oriented) area vectors of the fine faces between them,
!   and one coarse boundary face per (agglomerate, boundary patch) with the summed area vector, area-weighted
!   centre and area-weighted reference boundary state (qbnd, Tbnd) (step 10). 'empty' faces are kept per
!   patch as well, so a one-layer 2D mesh stays 2D on every level.
!
!   Parallel run (domain decomposition): the agglomerates do not cross process boundaries - every process
!   agglomerates its subdomain. 'process' faces take no part in the boundary rules (like 'empty'). A coarse process
!   face is built for every pair (local agglomerate, remote agglomerate) that shares fine process faces (the parent
!   of the remote cell is received through the halo of the finer level); the coarse process faces of a neighbour
!   are ordered by the pair (agglomerate of the lower rank, agglomerate of the higher rank), the same order on both
!   sides. Every level has its own halo (communication pattern, received values at position nc + boundary face)
!   and the centres of the remote coarse cells (bxn). The number of levels is the same on all processes.
!
use types
use geometry, only: numCells, numInnerFaces, numBoundaries, nfaces, startFace, owner, neighbour, &
                    arx, ary, arz, xf, yf, zf, xc, yc, zc, vol, bctype, xcb, ycb, zcb
use dbns_parameters
use dbns_fields, only: qbnd, Tbnd, agg_map
use dbns_lines, only: line_set
use mpi_module, only: halo_t, halo_build, halo_exchange, par_sum, par_max, myid, nproc
use dbns_parallel, only: zone_rank

implicit none

type mg_level
  integer :: nc = 0, nfi = 0, nfb = 0
  ! geometry
  real(dp), allocatable :: vol(:), xc(:,:)
  integer,  allocatable :: own(:), nei(:)            ! inner faces
  real(dp), allocatable :: sf(:,:), dpn(:)           ! area vector (own -> nei), centroid distance
  integer,  allocatable :: bown(:), bzone(:)         ! boundary faces: owner cell, boundary region
  real(dp), allocatable :: bsf(:,:), bxf(:,:), bdn(:)  ! area vector (outward), face centre, normal distance
  real(dp), allocatable :: bq(:,:), bT(:)            ! reference boundary state (primitive) and temperature
  integer,  allocatable :: adj_ptr(:), adj(:)        ! cell neighbours (CSR)
  real(dp), allocatable :: adjw(:)                   ! connection strength |S|/d of each adjacency entry
  integer(8), allocatable :: mask(:)                 ! bit set of the (non-empty) boundary regions touched
  real(dp), allocatable :: bnrm(:,:)                 ! mean unit boundary normal of a boundary cell
  logical,  allocatable :: fixed(:)                  ! singleton by the boundary rules (all coarser levels)
  integer,  allocatable :: nmem(:)                   ! number of level l-1 cells in this cell
  integer,  allocatable :: parent(:)                 ! cell of level l+1 containing this cell
  ! solution storage of the coarse levels (level 1 uses the global arrays of dbns_fields)
  real(dp), allocatable :: con(:,:), con_r(:,:), force(:,:), con0(:,:), con_nm1(:,:), conk(:,:), g(:,:)
  real(dp), allocatable :: res(:,:), specrad(:), specrad_pc(:), dtau(:), sdt(:)
  real(dp), allocatable :: mut(:)                    ! eddy viscosity (volume-weighted from the fine level)
  type(line_set) :: lines                           ! lines of the block line-implicit smoother (levels >= 2)
  ! parallel run
  type(halo_t) :: halo                              ! halo of the process faces (received value at nc + face)
  real(dp), allocatable :: bxn(:,:)                  ! centre of the remote cell across a process face
end type

type(mg_level), allocatable, target :: lev(:)
integer :: nlev = 1

private
public :: mg_level, lev, nlev, build_levels

contains


subroutine build_levels
!
! Builds lev(1:nlev), nlev <= mg_levels (stops earlier when a level has fewer than 8 cells or coarsening
! stalls), and fills agg_map for the VTU output.
!
  implicit none
  integer :: l, i, c, n2d
  logical :: is2d

  is2d = any( bctype(1:numBoundaries) == 'empty' )
  n2d = 3
  if ( is2d ) n2d = 2
  if ( mg_max_agg <= 0 ) mg_max_agg = 2**n2d
  if ( mg_max_agg_bnd <= 0 ) mg_max_agg_bnd = 2**(n2d-1)

  allocate( lev(mg_levels) )
  call fine_level( lev(1) )
  call level_halo( lev(1) )
  call adjacency( lev(1) )
  call boundary_marks( lev(1) )

  write(*,'(a)') '  Agglomeration multigrid ('//trim(mg_agglomeration)//', max. cells per agglomerate: interior ' &
                 //trim(itoa(mg_max_agg))//', boundary '//trim(itoa(mg_max_agg_bnd))//'):'
  write(*,'(4x,a)') 'level     cells   inner f.  bnd faces  ratio  singletons  max. members'
  write(*,'(4x,i3,3i11,f7.2,i12,i14)') 1, par_sum(lev(1)%nc), par_sum(lev(1)%nfi), par_sum(lev(1)%nfb), 1.0, 0, 1

  ! (global counts, so that all processes have the same number of levels)
  nlev = 1
  do l = 1, mg_levels-1
    if ( par_sum(lev(l)%nc) < 8*nproc ) exit
    call agglomerate( lev(l), lev(l+1) )
    if ( real(par_sum(lev(l+1)%nc),dp) > 0.8_dp*par_sum(lev(l)%nc) ) then
      write(*,'(4x,a,i0,a)') 'coarsening stalls at level ', l+1, ': not used'
      deallocate( lev(l)%parent )
      exit
    endif
    call adjacency( lev(l+1) )
    call boundary_marks( lev(l+1) )
    nlev = l+1
    write(*,'(4x,i3,3i11,f7.2,i12,i14)') l+1, par_sum(lev(l+1)%nc), par_sum(lev(l+1)%nfi), par_sum(lev(l+1)%nfb), &
         real(par_sum(lev(l)%nc),dp)/par_sum(lev(l+1)%nc), par_sum(count(lev(l+1)%nmem == 1)), &
         par_max(maxval(lev(l+1)%nmem))
  enddo
  write(*,'(a)') ' '

  ! Storage of the coarse levels
  do l = 1, nlev
    associate( L_ => lev(l) )
      allocate( L_%con(nvar,L_%nc), L_%con_r(nvar,L_%nc), L_%force(nvar,L_%nc), L_%con0(nvar,L_%nc), &
                L_%con_nm1(nvar,L_%nc), L_%conk(nvar,L_%nc), L_%g(nvar,L_%nc), L_%res(nvar,L_%nc), &
                L_%specrad(L_%nc), L_%specrad_pc(L_%nc), L_%dtau(L_%nc), L_%sdt(L_%nc), L_%mut(L_%nc) )
      L_%mut = 0.0_dp
      L_%con = 0.0_dp; L_%con_r = 0.0_dp; L_%force = 0.0_dp; L_%con0 = 0.0_dp; L_%con_nm1 = 0.0_dp
      L_%conk = 0.0_dp; L_%g = 0.0_dp; L_%res = 0.0_dp; L_%specrad = 0.0_dp; L_%specrad_pc = 0.0_dp
      L_%dtau = 0.0_dp; L_%sdt = 0.0_dp
    end associate
  enddo

  ! Agglomerate index of each fine cell on every coarse level
  if ( nlev > 1 ) then
    allocate( agg_map(numCells, nlev-1) )
    do i = 1, numCells
      c = i
      do l = 1, nlev-1
        c = lev(l)%parent(c)
        agg_map(i,l) = real( c, dp )
      enddo
    enddo
  endif

end subroutine


subroutine fine_level(L)
! Level 1 = the fine mesh.
  implicit none
  type(mg_level), intent(inout) :: L
  integer :: f, ib, i, iface, k
  real(dp) :: n(3), are

  L%nc  = numCells
  L%nfi = numInnerFaces
  L%nfb = sum( nfaces(1:numBoundaries) )
  allocate( L%vol(L%nc), L%xc(3,L%nc), L%nmem(L%nc) )
  L%vol = vol(1:numCells)
  L%xc(1,:) = xc(1:numCells); L%xc(2,:) = yc(1:numCells); L%xc(3,:) = zc(1:numCells)
  L%nmem = 1

  allocate( L%own(L%nfi), L%nei(L%nfi), L%sf(3,L%nfi), L%dpn(L%nfi) )
  do f = 1, numInnerFaces
    L%own(f) = owner(f)
    L%nei(f) = neighbour(f)
    L%sf(:,f) = [ arx(f), ary(f), arz(f) ]
    L%dpn(f) = sqrt( sum( (L%xc(:,L%nei(f)) - L%xc(:,L%own(f)))**2 ) )
  enddo

  allocate( L%bown(L%nfb), L%bzone(L%nfb), L%bsf(3,L%nfb), L%bxf(3,L%nfb), L%bdn(L%nfb), &
            L%bq(nvar,L%nfb), L%bT(L%nfb) )
  k = 0
  do ib = 1, numBoundaries
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      k = k + 1
      L%bown(k) = owner(iface)
      L%bzone(k) = ib
      L%bsf(:,k) = [ arx(iface), ary(iface), arz(iface) ]
      L%bxf(:,k) = [ xf(iface), yf(iface), zf(iface) ]
      are = sqrt( sum(L%bsf(:,k)**2) )
      n = L%bsf(:,k)/are
      L%bdn(k) = max( dot_product( L%bxf(:,k) - L%xc(:,L%bown(k)), n ), 1.0e-3_dp*sqrt(sum((L%bxf(:,k)-L%xc(:,L%bown(k)))**2)) )
      L%bq(:,k) = qbnd(:,iface-numInnerFaces)
      L%bT(k) = Tbnd(iface-numInnerFaces)
    enddo
  enddo

  ! Centres of the halo cells (process faces)
  allocate( L%bxn(3,L%nfb) )
  L%bxn = L%bxf
  do k = 1, L%nfb
    if ( zone_rank(L%bzone(k)) >= 0 ) L%bxn(:,k) = [ xcb(k), ycb(k), zcb(k) ]
  enddo

end subroutine


subroutine level_halo(L)
!
! Halo of a level: the process faces (boundary faces of 'process' regions), grouped by region = neighbour
! process, in the order of the boundary faces; received values are stored at position nc + boundary face.
! Collective (every process calls it for every level).
!
  implicit none
  type(mg_level), intent(inout) :: L
  integer :: k, ib, nz, n
  integer, allocatable :: ranks(:), counts(:), cells(:), slots(:)

  nz = count( zone_rank >= 0 )
  allocate( ranks(max(nz,1)), counts(max(nz,1)), cells(max(L%nfb,1)), slots(max(L%nfb,1)) )
  nz = 0
  n = 0
  do ib = 1, numBoundaries
    if ( zone_rank(ib) < 0 ) cycle
    nz = nz + 1
    ranks(nz) = zone_rank(ib)
    counts(nz) = 0
    do k = 1, L%nfb
      if ( L%bzone(k) /= ib ) cycle
      n = n + 1
      cells(n) = L%bown(k)
      slots(n) = L%nc + k
      counts(nz) = counts(nz) + 1
    enddo
  enddo
  call halo_build( L%halo, nz, ranks, counts, cells, slots )

end subroutine


subroutine adjacency(L)
! Cell-to-cell adjacency (CSR) through the inner faces.
  implicit none
  type(mg_level), intent(inout) :: L
  integer :: f, i, j
  real(dp) :: w
  integer, allocatable :: cnt(:)

  allocate( L%adj_ptr(L%nc+1), cnt(L%nc) )
  cnt = 0
  do f = 1, L%nfi
    cnt(L%own(f)) = cnt(L%own(f)) + 1
    cnt(L%nei(f)) = cnt(L%nei(f)) + 1
  enddo
  L%adj_ptr(1) = 1
  do i = 1, L%nc
    L%adj_ptr(i+1) = L%adj_ptr(i) + cnt(i)
  enddo
  allocate( L%adj(L%adj_ptr(L%nc+1)-1), L%adjw(L%adj_ptr(L%nc+1)-1) )
  cnt = 0
  do f = 1, L%nfi
    i = L%own(f); j = L%nei(f)
    w = sqrt( sum(L%sf(:,f)**2) )/max( L%dpn(f), tiny(1.0_dp) )
    L%adj(L%adj_ptr(i)+cnt(i)) = j; L%adjw(L%adj_ptr(i)+cnt(i)) = w; cnt(i) = cnt(i) + 1
    L%adj(L%adj_ptr(j)+cnt(j)) = i; L%adjw(L%adj_ptr(j)+cnt(j)) = w; cnt(j) = cnt(j) + 1
  enddo

end subroutine


subroutine boundary_marks(L)
!
! mask: set of boundary regions (other than 'empty') touched by the cell; bnrm: mean unit normal of these
! boundary faces; fixed: corner cells (two or more regions other than symmetry, or a corner between the
! cell's own boundary faces) - these remain singletons.
!
  implicit none
  type(mg_level), intent(inout) :: L
  integer :: k, c, ib, nreg
  real(dp) :: n(3), cmin
  real(dp), allocatable :: nfirst(:,:)
  logical, allocatable :: has(:)

  if ( count( bctype(1:numBoundaries) /= 'process' ) > 62 ) then
    write(*,'(a)') '  dbns: the agglomeration supports at most 62 boundary regions'
    stop
  endif

  allocate( L%mask(L%nc), L%bnrm(3,L%nc), nfirst(3,L%nc), has(L%nc) )
  if ( .not. allocated(L%fixed) ) then
    allocate( L%fixed(L%nc) )
    L%fixed = .false.
  endif
  L%mask = 0_8
  L%bnrm = 0.0_dp
  has = .false.

  do k = 1, L%nfb
    ib = L%bzone(k)
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'process' ) cycle
    c = L%bown(k)
    L%mask(c) = ibset( L%mask(c), ib-1 )
    n = L%bsf(:,k)/sqrt( sum(L%bsf(:,k)**2) )
    L%bnrm(:,c) = L%bnrm(:,c) + L%bsf(:,k)
    if ( .not. has(c) ) then
      nfirst(:,c) = n
      has(c) = .true.
    else
      ! corner within the cell's own boundary faces (normals more than 30 deg apart)
      cmin = dot_product( nfirst(:,c), n )
      if ( cmin < cos(30.0_dp*acos(-1.0_dp)/180.0_dp) ) L%fixed(c) = .true.
    endif
  enddo

  do c = 1, L%nc
    if ( L%mask(c) == 0_8 ) cycle
    L%bnrm(:,c) = L%bnrm(:,c)/max( sqrt(sum(L%bnrm(:,c)**2)), tiny(1.0_dp) )
    nreg = 0
    do ib = 1, numBoundaries
      if ( btest(L%mask(c), ib-1) .and. bctype(ib) /= 'symmetry' ) nreg = nreg + 1
    enddo
    if ( nreg >= 2 ) L%fixed(c) = .true.
  enddo

end subroutine


subroutine agglomerate(FL, CL)
!
! Builds the coarse level C from the fine level F (sets FL%parent).
!
  implicit none
  type(mg_level), intent(inout) :: FL
  type(mg_level), intent(inout) :: CL

  integer, allocatable :: assign(:), touch(:), list(:), next(:), members(:), cand(:), csize(:), keyv(:), perm(:)
  real(dp), allocatable :: strength(:)
  logical, allocatable :: innext(:), iscand(:)
  integer :: nc2, nlist, nnext, i, k, c, m, j, nb, best, nmem, ncand, limit, s, nleft, isel
  real(dp) :: bests, cosmax, wgt

  allocate( assign(FL%nc), touch(FL%nc), list(FL%nc), next(FL%nc), members(max(mg_max_agg,mg_max_agg_bnd)+1), &
            cand(FL%nc), strength(FL%nc), innext(FL%nc), iscand(FL%nc), csize(FL%nc) )
  assign = 0; touch = 0; innext = .false.; iscand = .false.; strength = 0.0_dp; csize = 0
  cosmax = cos( mg_max_angle*acos(-1.0_dp)/180.0_dp )

  ! First seed list: wall cells, else boundary cells, else cell 1
  nlist = 0
  do k = 1, FL%nfb
    c = FL%bown(k)
    if ( bctype(FL%bzone(k)) == 'wall' .and. .not. innext(c) ) then
      nlist = nlist + 1; list(nlist) = c; innext(c) = .true.
    endif
  enddo
  if ( nlist == 0 ) then
    do c = 1, FL%nc
      if ( FL%mask(c) /= 0_8 ) then
        nlist = nlist + 1; list(nlist) = c
      endif
    enddo
  endif
  if ( nlist == 0 ) then
    nlist = 1; list(1) = 1
  endif
  innext = .false.

  nc2 = 0
  nleft = FL%nc
  do while ( nleft > 0 )

    nnext = 0
    do i = 1, nlist
      c = list(i)
      if ( assign(c) /= 0 ) cycle

      ! New agglomerate grown from seed c
      nc2 = nc2 + 1
      nmem = 1; members(1) = c; assign(c) = nc2; nleft = nleft - 1
      limit = mg_max_agg
      if ( FL%mask(c) /= 0_8 ) limit = mg_max_agg_bnd
      if ( FL%fixed(c) ) limit = 1

      do while ( nmem < limit )
        ! candidates: eligible neighbours of the members, strength of the connection to the agglomerate
        ncand = 0
        do m = 1, nmem
          do j = FL%adj_ptr(members(m)), FL%adj_ptr(members(m)+1)-1
            nb = FL%adj(j)
            if ( assign(nb) /= 0 ) cycle
            if ( .not. eligible(c, nb) ) cycle
            if ( .not. iscand(nb) ) then
              iscand(nb) = .true.; ncand = ncand + 1; cand(ncand) = nb; strength(nb) = 0.0_dp
            endif
          enddo
        enddo
        if ( ncand == 0 ) exit
        call face_strengths( members, nmem )
        best = 0; bests = -1.0_dp
        do k = 1, ncand
          nb = cand(k)
          if ( strength(nb) > bests*(1.0_dp+1.0e-9_dp) .or. &
               ( abs(strength(nb)-bests) <= 1.0e-9_dp*bests .and. nadj(nb) < nadj(best) ) ) then
            best = nb; bests = strength(nb)
          endif
        enddo
        do k = 1, ncand
          iscand(cand(k)) = .false.
        enddo
        nmem = nmem + 1; members(nmem) = best; assign(best) = nc2; nleft = nleft - 1
      enddo
      csize(nc2) = nmem

      ! Advancing front: touched neighbours go to the next seed list
      do m = 1, nmem
        do j = FL%adj_ptr(members(m)), FL%adj_ptr(members(m)+1)-1
          nb = FL%adj(j)
          if ( assign(nb) /= 0 ) cycle
          touch(nb) = touch(nb) + 1
          if ( .not. innext(nb) ) then
            innext(nb) = .true.; nnext = nnext + 1; next(nnext) = nb
          endif
        enddo
      enddo
    enddo

    if ( nleft == 0 ) exit

    ! Remove agglomerated cells, order: most touched first, then fewest neighbours
    k = 0
    do i = 1, nnext
      innext(next(i)) = .false.
      if ( assign(next(i)) == 0 ) then
        k = k + 1; next(k) = next(i)
      endif
    enddo
    nnext = k
    if ( nnext == 0 ) then
      do c = 1, FL%nc
        if ( assign(c) == 0 ) then
          nnext = 1; next(1) = c
          exit
        endif
      enddo
    endif
    allocate( keyv(nnext), perm(nnext) )
    do i = 1, nnext
      keyv(i) = -touch(next(i))*1000 + min( nadj(next(i)), 999 )
    enddo
    call index_sort( nnext, keyv, perm )
    do i = 1, nnext
      list(i) = next(perm(i))
    enddo
    nlist = nnext
    deallocate( keyv, perm )

  enddo

  ! Step 7: unconstrained singletons join the eligible neighbouring agglomerate with the fewest members
  do c = 1, FL%nc
    s = assign(c)
    if ( csize(s) /= 1 .or. FL%fixed(c) ) cycle
    isel = 0
    do j = FL%adj_ptr(c), FL%adj_ptr(c+1)-1
      nb = FL%adj(j)
      if ( assign(nb) == s ) cycle
      if ( FL%fixed(nb) ) cycle
      if ( .not. eligible(nb, c) ) cycle
      if ( isel == 0 ) then
        isel = assign(nb)
      elseif ( csize(assign(nb)) < csize(isel) ) then
        isel = assign(nb)
      endif
    enddo
    if ( isel /= 0 ) then
      csize(s) = 0
      assign(c) = isel
      csize(isel) = csize(isel) + 1
    endif
  enddo

  ! Renumber (agglomerates emptied in step 7 disappear)
  allocate( keyv(nc2) )
  keyv = 0
  k = 0
  do c = 1, FL%nc
    if ( keyv(assign(c)) == 0 ) then
      k = k + 1; keyv(assign(c)) = k
    endif
  enddo
  allocate( FL%parent(FL%nc) )
  do c = 1, FL%nc
    FL%parent(c) = keyv(assign(c))
  enddo
  nc2 = k

  call coarse_geometry( FL, CL, nc2 )

contains

  integer function nadj(i)
    integer, intent(in) :: i
    if ( i == 0 ) then
      nadj = huge(1)
    else
      nadj = FL%adj_ptr(i+1) - FL%adj_ptr(i)
    endif
  end function

  logical function eligible(seed, cell)
    ! cell may join the agglomerate of seed (boundary rules a-e)
    integer, intent(in) :: seed, cell
    eligible = .false.
    if ( FL%fixed(cell) .or. FL%fixed(seed) ) return
    if ( FL%mask(cell) /= FL%mask(seed) ) return
    if ( FL%mask(cell) /= 0_8 ) then
      if ( dot_product( FL%bnrm(:,cell), FL%bnrm(:,seed) ) < cosmax ) return
    endif
    eligible = .true.
  end function

  subroutine face_strengths(mem, nm)
    ! strength(cand) = sum over the faces between cand and the members of |S|/d (directional) or 1 (isotropic)
    integer, intent(in) :: mem(:), nm
    integer :: mm, jj, b
    do mm = 1, nm
      do jj = FL%adj_ptr(mem(mm)), FL%adj_ptr(mem(mm)+1)-1
        b = FL%adj(jj)
        if ( .not. iscand(b) ) cycle
        if ( mg_agglomeration == 'isotropic' ) then
          wgt = 1.0_dp
        else
          wgt = FL%adjw(jj)
        endif
        strength(b) = strength(b) + wgt
      enddo
    enddo
  end subroutine

end subroutine


subroutine coarse_geometry(FL, CL, nc2)
!
! Volumes, centroids, coarse inner and boundary faces of C from F and FL%parent.
!
  implicit none
  type(mg_level), intent(inout) :: FL
  type(mg_level), intent(inout) :: CL
  integer, intent(in) :: nc2

  integer :: f, i, j, a, b, k, cc, nf, nb, ib, rem, np, kk
  integer, allocatable :: head(:), nxt(:), oth(:), bhead(:), bnxt(:), bzn(:), brm(:), rpar(:), plist(:), pown(:), &
                          k1(:), k2(:), perm(:), tmpl(:)
  real(dp), allocatable :: sacc(:,:), bsacc(:,:), bxacc(:,:), bqacc(:,:), bTacc(:), barea(:), wk(:), wx(:,:)
  real(dp) :: are, n(3)
  logical :: found

  CL%nc = nc2
  allocate( CL%vol(nc2), CL%xc(3,nc2), CL%nmem(nc2) )
  CL%vol = 0.0_dp; CL%xc = 0.0_dp; CL%nmem = 0
  do i = 1, FL%nc
    cc = FL%parent(i)
    CL%vol(cc) = CL%vol(cc) + FL%vol(i)
    CL%xc(:,cc) = CL%xc(:,cc) + FL%vol(i)*FL%xc(:,i)
    CL%nmem(cc) = CL%nmem(cc) + 1
  enddo
  do cc = 1, nc2
    CL%xc(:,cc) = CL%xc(:,cc)/CL%vol(cc)
  enddo

  ! Corner cells stay singletons on all coarser levels
  allocate( CL%fixed(nc2) )
  CL%fixed = .false.
  do i = 1, FL%nc
    if ( FL%fixed(i) ) CL%fixed(FL%parent(i)) = .true.
  enddo

  ! Inner faces: one per pair of adjacent agglomerates (linked list per lower-numbered agglomerate)
  allocate( head(nc2), nxt(FL%nfi), oth(FL%nfi), sacc(3,FL%nfi) )
  head = 0; nf = 0
  do f = 1, FL%nfi
    a = FL%parent(FL%own(f)); b = FL%parent(FL%nei(f))
    if ( a == b ) cycle
    i = min(a,b); j = max(a,b)
    k = head(i); found = .false.
    do while ( k > 0 )
      if ( oth(k) == j ) then
        found = .true.; exit
      endif
      k = nxt(k)
    enddo
    if ( .not. found ) then
      nf = nf + 1; oth(nf) = j; nxt(nf) = head(i); head(i) = nf; sacc(:,nf) = 0.0_dp
      k = nf
    endif
    if ( a < b ) then
      sacc(:,k) = sacc(:,k) + FL%sf(:,f)
    else
      sacc(:,k) = sacc(:,k) - FL%sf(:,f)
    endif
  enddo
  CL%nfi = nf
  allocate( CL%own(nf), CL%nei(nf), CL%sf(3,nf), CL%dpn(nf) )
  do i = 1, nc2
    k = head(i)
    do while ( k > 0 )
      CL%own(k) = i; CL%nei(k) = oth(k); CL%sf(:,k) = sacc(:,k)
      CL%dpn(k) = sqrt( sum( (CL%xc(:,oth(k)) - CL%xc(:,i))**2 ) )
      k = nxt(k)
    enddo
  enddo

  ! Parallel: agglomerate (on the neighbouring process) of the remote cell of every process face
  allocate( rpar(FL%nfb) )
  rpar = 0
  if ( FL%halo%n > 0 ) then
    allocate( wk(FL%nc+FL%nfb) )
    wk(1:FL%nc) = real( FL%parent, dp )
    call halo_exchange( FL%halo, wk )
    do f = 1, FL%nfb
      if ( zone_rank(FL%bzone(f)) >= 0 ) rpar(f) = nint( wk(FL%nc+f) )
    enddo
    deallocate( wk )
  endif

  ! Boundary faces: one per (agglomerate, boundary region); on a process boundary one per
  ! (agglomerate, remote agglomerate)
  allocate( bhead(nc2), bnxt(FL%nfb), bzn(FL%nfb), brm(FL%nfb), bsacc(3,FL%nfb), bxacc(3,FL%nfb), &
            bqacc(nvar,FL%nfb), bTacc(FL%nfb), barea(FL%nfb) )
  bhead = 0; nb = 0
  do f = 1, FL%nfb
    a = FL%parent(FL%bown(f)); ib = FL%bzone(f); rem = rpar(f)
    k = bhead(a); found = .false.
    do while ( k > 0 )
      if ( bzn(k) == ib .and. brm(k) == rem ) then
        found = .true.; exit
      endif
      k = bnxt(k)
    enddo
    if ( .not. found ) then
      nb = nb + 1; bzn(nb) = ib; brm(nb) = rem; bnxt(nb) = bhead(a); bhead(a) = nb
      bsacc(:,nb) = 0.0_dp; bxacc(:,nb) = 0.0_dp; bqacc(:,nb) = 0.0_dp; bTacc(nb) = 0.0_dp; barea(nb) = 0.0_dp
      k = nb
    endif
    are = sqrt( sum(FL%bsf(:,f)**2) )
    bsacc(:,k) = bsacc(:,k) + FL%bsf(:,f)
    bxacc(:,k) = bxacc(:,k) + are*FL%bxf(:,f)
    bqacc(:,k) = bqacc(:,k) + are*FL%bq(:,f)
    bTacc(k) = bTacc(k) + are*FL%bT(f)
    barea(k) = barea(k) + are
  enddo
  CL%nfb = nb
  allocate( CL%bown(nb), CL%bzone(nb), CL%bsf(3,nb), CL%bxf(3,nb), CL%bdn(nb), CL%bq(nvar,nb), CL%bT(nb) )
  allocate( plist(max(nb,1)), pown(max(nb,1)) )
  ! keep the boundary faces ordered by region (as on the fine mesh)
  k = 0
  do ib = 1, numBoundaries
    ! process region: the faces ordered by (agglomerate of the lower rank, agglomerate of the higher rank)
    np = 0
    if ( zone_rank(ib) >= 0 ) then
      do a = 1, nc2
        f = bhead(a)
        do while ( f > 0 )
          if ( bzn(f) == ib ) then
            np = np + 1; plist(np) = f; pown(np) = a
          endif
          f = bnxt(f)
        enddo
      enddo
      allocate( k1(np), k2(np), perm(np), tmpl(np) )
      do kk = 1, np
        if ( myid < zone_rank(ib) ) then
          k1(kk) = pown(kk); k2(kk) = brm(plist(kk))
        else
          k1(kk) = brm(plist(kk)); k2(kk) = pown(kk)
        endif
      enddo
      call index_sort( np, k2, perm )                ! secondary key, then (stable) primary key
      tmpl = perm
      call index_sort( np, k1(tmpl), perm )
      perm = tmpl(perm)
      plist(1:np) = plist(perm); pown(1:np) = pown(perm)
      deallocate( k1, k2, perm, tmpl )
    endif
    do a = 1, nc2
      if ( zone_rank(ib) >= 0 ) then
        if ( a > np ) exit
        f = plist(a)
      else
        f = bhead(a)
      endif
      do while ( f > 0 )
        if ( bzn(f) == ib ) then
          k = k + 1
          if ( zone_rank(ib) >= 0 ) then
            CL%bown(k) = pown(a)
          else
            CL%bown(k) = a
          endif
          CL%bzone(k) = ib; CL%bsf(:,k) = bsacc(:,f)
          CL%bxf(:,k) = bxacc(:,f)/barea(f); CL%bq(:,k) = bqacc(:,f)/barea(f); CL%bT(k) = bTacc(f)/barea(f)
          are = sqrt( sum(CL%bsf(:,k)**2) )
          if ( are < 1.0e-12_dp*barea(f) ) then
            ! opposite faces of the same region cancel (cannot happen for planar regions): keep the area
            CL%bsf(:,k) = 0.0_dp
            n = 0.0_dp
          else
            n = CL%bsf(:,k)/are
          endif
          cc = CL%bown(k)
          CL%bdn(k) = max( dot_product( CL%bxf(:,k) - CL%xc(:,cc), n ), 1.0e-3_dp*sqrt(sum((CL%bxf(:,k)-CL%xc(:,cc))**2)), &
                          1.0e-300_dp )
        endif
        if ( zone_rank(ib) >= 0 ) exit       ! one face per list entry
        f = bnxt(f)
      enddo
    enddo
  enddo

  ! Halo of the coarse level and the centres of the remote coarse cells
  call level_halo( CL )
  allocate( CL%bxn(3,nb) )
  CL%bxn = CL%bxf
  if ( CL%halo%n > 0 ) then
    allocate( wx(3,nc2+nb) )
    wx(:,1:nc2) = CL%xc
    call halo_exchange( CL%halo, wx )
    do k = 1, nb
      if ( zone_rank(CL%bzone(k)) >= 0 ) CL%bxn(:,k) = wx(:,nc2+k)
    enddo
    deallocate( wx )
  endif

end subroutine


subroutine index_sort(n, key, perm)
! Stable merge sort: perm such that key(perm) is ascending.
  implicit none
  integer, intent(in) :: n, key(n)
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
    perm(1:n) = tmp(1:n)
    width = 2*width
  enddo

end subroutine


function itoa(i) result(s)
  integer, intent(in) :: i
  character(len=12) :: s
  write(s,'(i0)') i
end function

end module dbns_agglomeration
