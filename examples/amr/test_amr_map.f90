program test_amr_map
!
! Purpose:
!   Test of the adaptation cycle of the module amr on the mesh in polyMesh of the current directory:
!   refinement and coarsening passes with a moving feature, and the transfer of fields between the meshes.
!
! Description:
!   The feature is a slab |x - xk| < 0.12 that moves, the passes are 0.30, 0.30, 0.70, 0.70, none, none, none.
!   After every pass the following is tested:
!     1. the new mesh: closure of the cells, volumes, orientation of the faces;
!     2. a linear field is transferred exactly (without the limiter) to the cells (the boundary face values are those
!        of the old boundary faces and are set again to the exact ones before the next pass, as a solver does);
!     3. the integral of a non linear field is conserved by the transfer (with the limiter) and the field has
!        no new extremum;
!     4. the mass flux of a constant velocity is transferred exactly: it equals U.S on all the new faces, and
!        every new cell is conservative.
!   At the end the mesh must be the initial mesh again (the slab is gone): the cells and the linear field are compared.
!   Usage:  test_amr_map          (in a case directory with polyMesh)
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use parameters, only: mesh_format
  use geometry, only: read_mesh
  use refinement_tree
  use mesh_cutter
  use candidates_hessian
  use amr

  implicit none

  integer, parameter :: npass = 7
  real(dp), dimension(npass), parameter :: xk = [ 0.30_dp, 0.30_dp, 0.70_dp, 0.70_dp, -9.0_dp, -9.0_dp, -9.0_dp ]
  real(dp), dimension(3), parameter :: uc = [ 1.0_dp, 2.0_dp, 3.0_dp ]

  type(amr_type) :: a
  type(amr_map_type) :: map
  type(amr_stats_type) :: stats
  type(candidate_options_type) :: opt
  type(meshgeom_type) :: g
  type(meshcheck_type) :: chk

  integer :: ip,c,f,i,nOld,nNew,nInner,nB,nfail,nFall
  real(dp), dimension(:), allocatable :: eta,phiLin,phiNl,phiLinNew,phiNlNew,flux,fluxNew,u,v,w,res
  real(dp), dimension(:,:), allocatable :: ndir
  real(dp) :: errLin,errFlux,errCons,iOld,iNew,errClosure,errExt,xx,minOld,maxOld,minNew,maxNew,vtot0
  real(dp), dimension(6) :: hunit
  integer :: nCells0
  real(dp), dimension(:), allocatable :: vol0,phi0

  mesh_format = 'nativeMesh'
  call read_mesh
  call amr_init( a )

  nfail = 0
  nCells0 = a%cur%nCells

  opt%mode = 'faces'
  opt%etaRefine = 0.5_dp
  opt%etaCoarsen = 0.5_dp
  opt%maxLevel = 3
  hunit = [ 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp ]

  ! initial fields
  call polymesh_geometry( a%cur, g )
  nOld = a%cur%nCells
  nB = a%cur%nBoundary
  nInner = a%cur%nInner
  allocate( phiLin(nOld+nB), phiNl(nOld+nB), flux(a%cur%nFaces) )
  call fill_fields( g, nOld, nInner, nB, phiLin, phiNl, flux )
  deallocate( phiNl )
  allocate( vol0(nOld), phi0(nOld) )
  vol0 = g%vol(1:nOld)
  phi0 = phiLin(1:nOld)
  vtot0 = sum( vol0 )

  write(*,'(a)') ' pass   cells   refined coarsened pruned  closure     lin.error   flux.error  flux.cont.  integral.err extremum'

  do ip=1,npass

    allocate( eta(nOld), ndir(3,nOld) )
    do c=1,nOld
      call polymesh_geometry_center( c, xx )
      eta(c) = 0.0_dp
      if( abs(xx - xk(ip)) < 0.12_dp ) eta(c) = 1.0_dp
      call candidates_direction( a%cur, c, hunit, opt, ndir(:,c), errExt )
    enddo

    call amr_adapt( a, eta, ndir, opt, map, stats )
    deallocate( eta, ndir )

    nNew = a%cur%nCells
    nB = a%cur%nBoundary
    nInner = a%cur%nInner

    call polymesh_geometry( a%cur, g )
    call polymesh_check( a%cur, g, chk )
    errClosure = chk%maxClosure
    if( errClosure > 1.0e-12_dp .or. chk%nNegVol > 0 .or. chk%nBadOrient > 0 .or. &
        abs(chk%totalVol-vtot0) > 1.0e-12_dp ) nfail = nfail + 1

    ! 2. linear field
    allocate( phiLinNew(nNew+nB), phiNlNew(nNew+nB), fluxNew(a%cur%nFaces), u(nNew+nB), v(nNew+nB), w(nNew+nB) )
    call amr_map_field( map, phiLin, phiLinNew, limit=.false. )
    allocate( phiNl(nOld+map%nOldB), res(map%pmOld%nFaces) )
    call fill_fields( map%gOld, nOld, map%pmOld%nInner, map%nOldB, phiLinNew(1:1), phiNl, res )
    deallocate( res )
    call amr_map_field( map, phiNl, phiNlNew )

    errLin = 0.0_dp
    do c=1,nNew
      errLin = max( errLin, abs( phiLinNew(c) - lin( g%xc(c), g%yc(c), g%zc(c) ) ) )
    enddo
    if( errLin > 1.0e-12_dp ) nfail = nfail + 1

    ! The boundary values are piecewise constant (the value of the old boundary face), a solver sets them again from
    ! the boundary conditions; here they are set to the exact values of the field.
    do i=1,nB
      f = nInner + i
      phiLinNew(nNew+i) = lin( g%xf(f), g%yf(f), g%zf(f) )
    enddo

    ! 3. integral and extrema of the non linear field
    iOld = sum( map%gOld%vol(1:nOld)*phiNl(1:nOld) )
    iNew = sum( g%vol(1:nNew)*phiNlNew(1:nNew) )
    errCons = abs( iNew - iOld ) / abs( iOld )
    if( errCons > 1.0e-12_dp ) nfail = nfail + 1
    minOld = minval( phiNl(1:nOld+map%nOldB) )
    maxOld = maxval( phiNl(1:nOld+map%nOldB) )
    minNew = minval( phiNlNew(1:nNew) )
    maxNew = maxval( phiNlNew(1:nNew) )
    errExt = max( minOld - minNew, maxNew - maxOld, 0.0_dp )
    if( errExt > 1.0e-12_dp ) nfail = nfail + 1

    ! 4. flux
    u = uc(1)
    v = uc(2)
    w = uc(3)
    call amr_map_flux( map, a%cur, 1.0_dp, flux, u, v, w, fluxNew, nFall )
    errFlux = 0.0_dp
    do f=1,a%cur%nFaces
      errFlux = max( errFlux, abs( fluxNew(f) - ( uc(1)*g%arx(f) + uc(2)*g%ary(f) + uc(3)*g%arz(f) ) ) )
    enddo
    allocate( res(nNew) )
    res = 0.0_dp
    do f=1,a%cur%nFaces
      res( a%cur%fown(f) ) = res( a%cur%fown(f) ) + fluxNew(f)
      if( a%cur%fnbr(f) > 0 ) res( a%cur%fnbr(f) ) = res( a%cur%fnbr(f) ) - fluxNew(f)
    enddo
    if( errFlux > 1.0e-12_dp .or. maxval(abs(res)) > 1.0e-12_dp .or. nFall > 0 ) nfail = nfail + 1

    write(*,'(i4,3i9,i7,5es12.3,es10.2)') ip, nNew, stats%nRefineDone, stats%nCoarsenDone, stats%nPruned, &
                                           errClosure, errLin, errFlux, maxval(abs(res)), errCons, errExt

    ! next pass starts from the new fields
    deallocate( phiLin, flux )
    allocate( phiLin(nNew+nB), flux(a%cur%nFaces) )
    phiLin = phiLinNew
    flux = fluxNew
    nOld = nNew

    deallocate( phiLinNew, phiNlNew, phiNl, fluxNew, u, v, w, res )

  enddo

  ! At the end: the initial mesh again
  write(*,'(a,i0,a,i0)') ' cells at the end: ',a%cur%nCells,', initial: ',nCells0
  if( a%cur%nCells /= nCells0 ) then
    nfail = nfail + 1
  else
    ! cell volumes and the linear field, the cell numbering is that of the replay (roots keep their numbers)
    errLin = 0.0_dp
    errCons = 0.0_dp
    do c=1,nCells0
      errCons = max( errCons, abs( g%vol(a%tree%nRoots*0+c) - vol0(c) ) / vol0(c) )
      errLin = max( errLin, abs( phiLin(c) - phi0(c) ) )
    enddo
    write(*,'(a,es10.3,a,es10.3)') ' max relative volume difference ',errCons,', max difference of the linear field ',errLin
    if( errCons > 1.0e-12_dp .or. errLin > 1.0e-12_dp ) nfail = nfail + 1
  endif

  write(*,'(a,i0)') ' memory of the state, bytes: ',amr_memory(a)

  if( nfail == 0 ) then
    write(*,'(a)') ' All tests passed.'
  else
    write(*,'(a,i0,a)') ' FAILED: ',nfail,' checks.'
    stop 1
  endif

contains

  real(dp) function lin(x1,y1,z1)
    real(dp), intent(in) :: x1,y1,z1
    lin = 1.0_dp + 2.0_dp*x1 - 3.0_dp*y1 + 0.5_dp*z1
  end function

  real(dp) function nonlin(x1,y1,z1)
    real(dp), intent(in) :: x1,y1,z1
    nonlin = sin(3.0_dp*x1)*cos(2.0_dp*y1) + z1*z1
  end function

  subroutine polymesh_geometry_center(cc,xcc)
    integer, intent(in) :: cc
    real(dp), intent(out) :: xcc
    xcc = g%xc(cc)
  end subroutine

  subroutine fill_fields(gg,nc,ni,nbf,fl,fn,fx)
    type(meshgeom_type), intent(in) :: gg
    integer, intent(in) :: nc,ni,nbf
    real(dp), dimension(:), intent(out) :: fl,fn,fx
    integer :: k,ff
    do k=1,nc
      if( size(fl) >= nc+nbf ) fl(k) = lin( gg%xc(k), gg%yc(k), gg%zc(k) )
      fn(k) = nonlin( gg%xc(k), gg%yc(k), gg%zc(k) )
    enddo
    do k=1,nbf
      ff = ni + k
      if( size(fl) >= nc+nbf ) fl(nc+k) = lin( gg%xf(ff), gg%yf(ff), gg%zf(ff) )
      fn(nc+k) = nonlin( gg%xf(ff), gg%yf(ff), gg%zf(ff) )
    enddo
    do ff=1,ni+nbf
      fx(ff) = uc(1)*gg%arx(ff) + uc(2)*gg%ary(ff) + uc(3)*gg%arz(ff)
    enddo
  end subroutine

end program
