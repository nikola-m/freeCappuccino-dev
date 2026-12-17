module concentration
!
! Implementation of scalar transport equation for concentration.
!
! Discussion:
!   d(eps rho C)/dt + div(rho U C) = div( Gamma grad C ) + eps rho S
!
!   eps is the porosity of porous zones (porous_media module, por_storage, 1 elsewhere), U is the superficial velocity.
!   With con_age = T the equation is the equation of the mean age of fluid (S = 1, C = mean age in seconds; Sandberg 1981,
!   Ghirelli & Leckner 2004): C = 0 at inlets, zero gradient at outlets and walls. The mass flow averaged age at an
!   outlet is the mean residence time V/Q, and the age field shows where fluid stays long (dead zones). Without con_age
!   the equation is a passive tracer: a step or pulse of C at an inlet in a transient run gives the residence time
!   distribution (F(t) or E(t) curve) as the mass flow averaged C at an outlet (porous_history.dat).
!   Initial and boundary values are read from 0/C.
!
  use types
  use scalar_fluxes, only: facefluxsc
  use porous_media, only: porous, por_storage

  implicit none

  !
  ! Discrtetization and solution parameters - modified trough input.nml file
  !
  logical  :: calcCon = .False.                               ! To activate the solution of this field in the main function. 
  real(dp) :: urfCon  = 0.9                                   ! Under-relaxation factors.
  real(dp) :: gdsCon = 1.0                                    ! Deferred correction factor.
  character ( len=30 ) :: cSchemeCon = 'linearUpwind'         ! Convection scheme - default is second order upwind.
  character ( len=12 ) :: dSchemeCon = 'skewness' ! Difussion scheme, i.e. the method for normal gradient at face skewness/offset.
  integer :: nrelaxCon = 0 ! Type of non-orthogonal correction for face gradient minimal/orthogonal/over-relaxed. 1/0/-1.
  character ( len=12 ) :: lSolverCon = 'bicgstab'             ! Linear algebraic solver.
  integer  :: maxiterCon = 10                                 ! Max number of iterations in linear solver.
  real(dp) :: tolAbsCon = 1e-13                               ! Absolute residual level.
  real(dp) :: tolRelCon = 0.025                               ! Relative drop in residual to exit linear solver.
  real(dp) :: sigCon = 0.9_dp                                 ! Prandtl-Schmidt
  logical  :: con_age = .False.                               ! Solve for the mean age of fluid (source eps*rho).
  real(dp) :: schmidtCon = -1.0_dp                            ! Laminar Schmidt number (<0: use pranl).
  
  public :: calcCon, urfCon, gdsCon, cSchemeCon, dSchemeCon, nrelaxCon, lSolverCon, maxiterCon, tolAbsCon, tolRelCon, sigCon ! params
  public :: con_age, schmidtCon

  public :: calculate_concentration_field, con_init, con_write_restart

contains


subroutine calculate_concentration_field
!
! Purpose: 
!   Assemble and solve transport equation for a passive scalar field.
!
  use types
  use parameters
  use geometry
  use variables
  use sparse_matrix
  use gradients
  use linear_solvers
  use moving_mesh, only: vol_unsteady
  use mpi_module, only: halo_exchange, fine_halo, par_min, par_max
  
  implicit none

!
! Local variables
!
  integer ::  i, k, inp, ijp, ijn, ijb, ib, iface, iWall
  integer :: iPer, l, if, iftwin
  real(dp) :: gam, prtr, prl, apotime
  real(dp) :: cap, can, suadd
  real(dp) :: off_diagonal_terms
  real(dp) :: fimax,fimin
  real(dp) :: urfr,urfm
  real(dp) :: are,nxf,nyf,nzf,dcoef,dCn
  real(dp) :: epsc


  ! Variable specific coefficients:
  gam = gdsCon          !< first to higher order convection scheme blending parameter gamma.
  prtr = 1./sigCon   !< reciprocal value of Prandtl-Schmidt number
  prl = 1./pranl
  if ( schmidtCon > 0.0_dp ) prl = 1.0_dp/schmidtCon

! Calculate gradient: 
  ! Parallel run: halo cell values of fields used for the face fluxes
  if ( fine_halo%n > 0 ) then
    call halo_exchange( fine_halo, Con )
    call halo_exchange( fine_halo, vis )
    call halo_exchange( fine_halo, den )
  endif

  call grad(Con,dCondxi)

! Initialize matrix and source arrays
  a  = 0.0_dp
  su = 0.0d0
  sp = 0.0d0

  !
  ! Volume source terms 
  !

  do inp=1,numCells

    ! Porosity (fluid volume fraction) of porous zones
    epsc = 1.0_dp
    if ( porous ) epsc = por_storage(inp)

    ! Mean age of fluid: source eps*rho per unit volume
    if ( con_age ) su(inp) = su(inp) + epsc*den(inp)*vol(inp)

    ! UNSTEADY TERM
    if (ltransient) then

      apotime = epsc*den(inp)*vol_unsteady(inp)/timestep ! old volume on a moving mesh

      if( bdf .or. cn ) then
        su(inp) = su(inp) + apotime*Cono(inp)
        sp(inp) = sp(inp) + apotime

      elseif( bdf2 ) then
        su(inp) = su(inp) + apotime*( 2*Cono(inp) - 0.5_dp*Conoo(inp) )
        sp(inp) = sp(inp) + 1.5_dp*apotime

      endif
    endif

  enddo


  !
  ! Calculate terms integrated over faces
  !

  ! Inner faces:                                             
  do i=1,numInnerFaces                                                       
    ijp = owner(i)
    ijn = neighbour(i)

    ! Diffusion coefficient
    dcoef = viscos*prl+( ( vis(ijp) + (vis(ijn)-vis(ijp))*facint(i) ) - viscos )*prtr

    call facefluxsc( i, ijp, ijn, &
                     xf(i), yf(i), zf(i), arx(i), ary(i), arz(i), &
                     flmass(i), facint(i), gam, cSchemeCon,  &
                     Con, dCondxi, dcoef, cap, can, suadd )

    ! > Off-diagonal elements:

    ! (icell,jcell) matrix element:
    k = icell_jcell_csr_index(i)
    a(k) = can

    ! (jcell,icell) matrix element:
    k = jcell_icell_csr_index(i)
    a(k) = cap


    ! > Elements on main diagonal:

    ! ! (icell,icell) main diagonal element
    k = diag(ijp)
    a(k) = a(k) - can

    ! ! (jcell,jcell) main diagonal element
    k = diag(ijn)
    a(k) = a(k) - cap

    ! > Sources:

    su(ijp) = su(ijp) + suadd
    su(ijn) = su(ijn) - suadd 

  enddo

  ! Process faces (parallel run): the neighbour is a halo cell, only the row of the owner cell is assembled.
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i

      dcoef = viscos*prl+( ( vis(ijp) + (vis(ijn)-vis(ijp))*facint(iface) ) - viscos )*prtr

      call facefluxsc( iface, ijp, ijn, &
                       xf(iface), yf(iface), zf(iface), arx(iface), ary(iface), arz(iface), &
                       flmass(iface), facint(iface), gam, cSchemeCon,  &
                       Con, dCondxi, dcoef, cap, can, suadd )

      a( kpro(iface-numInnerFaces) ) = can
      a( diag(ijp) ) = a( diag(ijp) ) - can
      su(ijp) = su(ijp) + suadd
    enddo
  enddo


  !
  ! Boundary conditions
  !
  iWall = 0
  iPer = 0
  l = numInnerFaces

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' .or. &
         bctype(ib) == 'outlet' .or. &
         bctype(ib) == 'pressure' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        ! Diffusion coefficient
        dcoef = viscos*prl + (vis(ijb)-viscos)*prtr  

        call facefluxsc( ijp, &
                         xf(iface), yf(iface), zf(iface), &
                         arx(iface), ary(iface), arz(iface), &
                         flmass(iface), &
                         dCondxi, dcoef, cap, can, suadd)

        Sp(ijp) = Sp(ijp)-can

        Su(ijp) = Su(ijp)-can*Con(ijb) + suadd

      end do

    elseif ( bctype(ib) == 'wall' .and. bcDFraction(9,ib)==0.0_dp ) then

      ! Wall with zdro grad

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        Con(ijb) = Con(ijp)

      enddo

    elseif ( bctype(ib) == 'wall' .and. bcDFraction(9,ib)==1.0_dp ) then

      ! Prescribed concentration flux wall boundaries (that's actually non homo Neumann)

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        dcoef = viscos*prl+(vis(ijp)-viscos)*prtr
        dcoef = dcoef*srdw(iWall)

        ! Value of the concentration gradient in normal direction is set trough 
        ! proper choice of component values. Let's project in to normal direction
        ! to recover normal gradient.

        ! Face area 
        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)

        ! Face normals
        nxf = arx(iface)/are
        nyf = ary(iface)/are
        nzf = arz(iface)/are

        ! Gradient in face-normal direction        
        dCn = dCondxi(1,ijb)*nxf+dCondxi(2,ijb)*nyf+dCondxi(3,ijb)*nzf

        ! Explicit source
        su(ijp) = su(ijp) + dcoef*dCn

      enddo

    elseif ( bctype(ib) == 'periodic') then

      iPer = iPer + 1 ! count periodic boundary pairs

      ! Faces trough periodic boundaries
      do i=1,nfaces(ib)

        if = startFace(ib) + i
        ijp = owner(if)

        iftwin = startFaceTwin(iPer) + i ! Where does the face data for twin start, looking at periodic boundary pair with index iPer.
        ijn = owner(iftwin)              ! Owner cell of the twin periodic face

        ! Diffusion coefficient 
        dcoef = viscos*prl+( half*(vis(ijp)+vis(ijn))-viscos )*prtr

        ! face flux scalar but for periodic boundaries - it will be recognized by arguments
        call facefluxsc( i, ijp, ijn, &
                         xf(if), yf(if), zf(if), &
                         arx(if), ary(if), arz(if), &
                         flmass(if), gam, &
                         Con, dCondxi, dcoef, cap, can, suadd )


        ! > Off-diagonal elements:

        ! l is in interval [numInnerFaces+1, numInnerFaces+numPeriodic]
        l = l + 1

        ! (icell,jcell) matrix element:
        k = icell_jcell_csr_index(l)
        a(k) = can

        ! (jcell,icell) matrix element:
        k = jcell_icell_csr_index(l)
        a(k) = cap

        ! > Elements on main diagonal:

        ! ! (icell,icell) main diagonal element
        k = diag(ijp)
        a(k) = a(k) - can

        ! ! (jcell,jcell) main diagonal element
        k = diag(ijn)
        a(k) = a(k) - cap

        ! > Sources:

        su(ijp) = su(ijp) + suadd
        su(ijn) = su(ijn) - suadd 


      end do 


    endif
    
  enddo ! Boundary conditions loop  



  ! Modify coefficients for Crank-Nicolson
  if (cn) then

    a = 0.5_dp*a ! Doesn't affect the main diagonal because it's still zero.

    do i = 1,numInnerFaces
      ijp = owner(i)
      ijn = neighbour(i)

      k = icell_jcell_csr_index(i)
      su(ijp) = su(ijp) - a(k)*Cono(ijn)

      k = jcell_icell_csr_index(i)
      su(ijn) = su(ijn) - a(k)*Cono(ijp)

    enddo

    ! Process faces (parallel run)
    if ( fine_halo%n > 0 ) then
      call halo_exchange( fine_halo, Cono )
      do ib=1,numBoundaries
        if ( bctype(ib) /= 'process' ) cycle
        do i=1,nfaces(ib)
          iface = startFace(ib) + i
          su(owner(iface)) = su(owner(iface)) - a( kpro(iface-numInnerFaces) )*Cono( iBndValueStart(ib) + i )
        enddo
      enddo
    endif

    do ijp=1,numCells
      apotime=den(ijp)*vol(ijp)/timestep
      if ( porous ) apotime = apotime*por_storage(ijp)
      off_diagonal_terms = sum( a( ia(ijp) : ia(ijp+1)-1 ) ) - a(diag(ijp))
      su(ijp) = su(ijp) + (apotime + off_diagonal_terms)*Cono(ijp)
      sp(ijp) = sp(ijp)+apotime

    enddo

  endif

  ! Underrelaxation factors
  urfr = 1.0_dp / urfCon
  urfm = 1.0_dp - urfCon

  ! Main diagonal term assembly:
  do inp = 1,numCells
    ! Main diagonal term assembly:
    ! Sum all coefs in a row of a sparse matrix, but since we also included diagonal element 
    ! we substract it from the sum, to eliminate it from the sum.
    off_diagonal_terms  = sum( a(ia(inp) : ia(inp+1)-1) ) - a(diag(inp))
    a(diag(inp)) = sp(inp) - off_diagonal_terms

    ! Underelaxation:
    a(diag(inp)) = a(diag(inp))*urfr
    su(inp) = su(inp) + urfm*a(diag(inp))*Con(inp)

  enddo

  ! Solve linear system:
  call csrsolve(lSolverCon, Con, su, resor(9), maxiterCon, tolAbsCon, tolRelCon, 'Conc')

  !
  ! Update field values at boundaries
  !
  call updateBoundary( Con )

! Report range of scalar values and clip if negative
  fimin = par_min( minval( Con(1:numCells)) )
  fimax = par_max( maxval( Con(1:numCells)) )
  
  write(6,'(2x,es11.4,a,es11.4)') fimin,' <= Concentration <= ',fimax

! These field values cannot be negative
  if(fimin.lt.0.0_dp) Con(1:numCells) = max( Con(1:numCells),small)

end subroutine



!***********************************************************************
subroutine con_init
!
!  Initial and boundary values of the concentration from 0/C (boundary types as for the other scalars: inlet Dirichlet,
!  walls Neumann/zeroGradient...), field of the restart file concentration.restart in a restarted run.
!
  use types
  use parameters
  use geometry, only: numCells, numTotal
  use variables, only: con, cono, conoo, dCondxi
  use field_initialization, only: initialize_scalar_field

  implicit none

  integer :: iu, n
  logical :: ex

  call initialize_scalar_field( con, dCondxi, 9, 'C' )

  if ( lread ) then
    inquire( file='concentration.restart', exist=ex )
    if ( ex ) then
      open( newunit=iu, file='concentration.restart', form='unformatted', access='stream', status='old' )
      read(iu) n
      if ( n == numTotal ) then
        read(iu) con
        write(6,'(a)') '  Concentration read from concentration.restart.'
      endif
      close(iu)
    endif
  endif

  if ( allocated(cono) ) cono = con
  if ( allocated(conoo) ) conoo = con

end subroutine


subroutine con_write_restart
  use geometry, only: numTotal
  use variables, only: con
  implicit none
  integer :: iu
  open( newunit=iu, file='concentration.restart', form='unformatted', access='stream', status='replace' )
  write(iu) numTotal
  write(iu) con
  close(iu)
end subroutine

end module