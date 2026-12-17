module velocity

!********************************************************************************************************************************132 
!
!  Purpose: 
!
!    A module containing discretization and solution of momentum equations.
!
!  Discussion:
!
!    This one is called for laminar and turbulent flow.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
  use types

  implicit none

  !
  ! Discrretization and solution parameters - modified trough input.nml file
  !
  logical  :: calcU = .True.                         ! To activate the solution of this field in the main function. 
  real(dp) :: urfU(3) = (/ 0.7, 0.7, 0.7 /)          ! Under-relaxation factors.
  real(dp) :: gdsU = 1.0                             ! Deferred correction factor.
  character ( len=30 ) :: cSchemeU = 'linearUpwind'  ! Convection scheme - default is second order upwind.
  character ( len=12 ) :: dSchemeU = 'skewness'      ! Difussion scheme, i.e. the method for normal gradient at face skewness/offset.
  integer :: nrelaxU = 0  ! Type of non-orthogonal correction for face gradient minimal/orthogonal/over-relaxed (-1/0/1).
  character ( len=12 ) :: lSolverU = 'bicgstab'  ! Linear algebraic solver.
  integer  :: maxiterU = 5                       ! Max number of iterations in linear solver.
  real(dp) :: tolAbsU = 1e-13                    ! Absolute residual level.
  real(dp) :: tolRelU = 0.025                    ! Relative drop in residual to exit linear solver.

  ! !...or =>
  ! type( FieldEquation ) :: Vel
  ! ! Now access data as: Vel%urf, Vel%cScheme, Vel%maxiter,...etc.
  
  private 

  public :: calcuvw, calcuvw_assemble, updateVelocityAtBoundary, calc_wall_shear
  public :: calcU, urfU, gdsU, cSchemeU, dSchemeU, nrelaxU, lSolverU, maxiterU, tolAbsU, tolRelU ! params



contains



subroutine calcuvw_assemble(pressure_implicit)
!
!  Purpose: 
!
!    Assembles discrete momentum equations (convection, diffusion, sources, BCs, unsteady term)
!    up to the point where the main diagonal would be formed and the linear systems solved.
!    Used by calcuvw (segregated solution) and by the block-coupled p-U solver.
!
!  Parameters:
!
!    pressure_implicit - if .true. the explicit pressure-gradient source is NOT put into su,sv,sw,
!                        because the coupled solver treats the pressure gradient implicitly.
!
!
!  Discussion:
!
!    Made for seqential solution method such as SIMPLE or PISO.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    --
!
!  Author:
!
!    Nikola Mirkov
!    Email: largeddysimulation@gmail.com/nikolamirkov@yahoo.com
!
!  Reference:
!
!    Ferziger & Perić, 
!    Mirkov et al JCP 2015
!
!  Parameters:
!
!    None.
!
  use types
  use parameters
  use geometry
  use sparse_matrix
  use variables
  use gradients, only: grad
  use linear_solvers
  use nablap
  use mhd
  use fieldManipulation, only: explDiv
  use clsvof, only: twoPhase, fst
  use phase_change, only: phaseChange, pc_Cd
  use porous_media, only: porous, por_update, por_momentum_sources
  use moving_mesh, only: vol_unsteady
  use mpi_module, only: halo_exchange, fine_halo
  
  implicit none

  logical, intent(in) :: pressure_implicit


!
! Local variables
!
  integer :: i, k, l, inp, ijp, ijn, ijb, iface
  integer :: ib,if,iftwin
  integer :: iWall, iSym, iPer      
  real(dp) :: apotime, heat
  real(dp) :: sup, svp, swp
  real(dp) :: cp, cb        ! Temp. for eq. coeficients
  real(dp) :: cap, can      ! Temp. for eq. coeficients
  real(dp) :: cf            ! Diffusion coefficient
  real(dp) :: nxf, nyf, nzf ! Boundary face normals
  real(dp) :: are,arer      ! Face area, reciprocal area
  real(dp) :: dpb           ! distance cell center to face center
  real(dp) :: vsol          ! Diffusion coefficient (II)
  real(dp) :: Upb, Vpb, Wpb ! Velocity difference
  real(dp) :: viss

  ! logical :: ScndOrderWallBC_Model = .false.
  ! real(dp) :: FdUi,FdVi,FdWi! Diffusive flux auxiliary
  ! real(dp) :: Utp, Vtp, Wtp
  ! real(dp) :: Vnp,fdne


  ! ! Initialize sources (no need, it is done below in gradp_and_sources)
  ! su = 0.0_dp
  ! sv = 0.0_dp
  ! sw = 0.0_dp

  ! For u  sp => spu; for v  sp => spv; for w  sp => sp 
  spu = 0.0_dp
  spv = 0.0_dp
  sp  = 0.0_dp

  ! Parallel run: values in halo cells (neighbours across process boundaries) of fields used in assembly.
  if ( fine_halo%n > 0 ) then
    call halo_exchange( fine_halo, u )
    call halo_exchange( fine_halo, v )
    call halo_exchange( fine_halo, w )
    call halo_exchange( fine_halo, vis )
    call halo_exchange( fine_halo, den )
  endif


  if ( piso .and. bdf ) then

    ! If you want to use midpoint timestepping method to improve piso to 2nd order,
    ! extrapolate using Adams-Bashfort method extrapolation to time interval midpoint, t^n+1/2
    ! flmass = 1.5_dp*flmasso - 0.5_dp*flmassoo
    ! p = 1.5_dp*po - 0.5_dp*poo
    ! u = 1.5_dp*uo - 0.5_dp*uoo
    ! v = 1.5_dp*vo - 0.5_dp*voo
    ! w = 1.5_dp*wo - 0.5_dp*woo

  ! For consistent 2nd order PISO algorithm.
  ! Estimate mass flux, velocity components and pressure for the current timestep 
  ! using 2nd order Adams-Bashfort extrapolation from previous two time steps.
  elseif ( piso .and. bdf2 ) then 

    flmass = 2*flmasso - flmassoo
    p = 2*po - poo
    u = 2*uo - uoo
    v = 2*vo - voo
    w = 2*wo - woo

  elseif ( piso .and. bdf3 ) then 

    ! Extrapolation from three time levels to n+1 time level
    flmass = 3*flmasso - 8*flmassoo + 6*flmassooo
    p = 3*po - 8*poo + 6*pooo
    u = 3*uo - 8*uoo + 6*uooo
    v = 3*vo - 8*voo + 6*vooo
    w = 3*wo - 8*woo + 6*wooo

  endif

  ! Velocity gradients: 
  call updateVelocityAtBoundary
  call grad(U,dUdxi)
  call grad(V,dVdxi)
  call grad(W,dWdxi)
  
  ! Calc pressure gradient and (as a side effect-for better or for worse),
  ! su,sv,sw source vectors are filled with -Sum(pfSf.i), i=x,y,z.
  call gradp_and_sources(p)

  ! Block-coupled solver: pressure gradient is implicit in the matrix, remove explicit part.
  if ( pressure_implicit ) then
    su = 0.0_dp
    sv = 0.0_dp
    sw = 0.0_dp
  endif


  ! Update values of Lorentz force vector components in MHD case.
  if( calcEpot)  call calculate_Lorentz_force

  ! Porous zones: resistance tensor (Picard/Newton linearisation) from the current velocity, implicit/deferred sources.
  if( porous ) then
    call por_update
    call por_momentum_sources( pressure_implicit )
  endif

  !----------------------------------------------------------------------------
  ! CALCULATE SOURCE TERMS INTEGRATED OVER VOLUME
  !----------------------------------------------------------------------------

  do inp=1,numCells

    !
    ! Constant mass flow forcing - used only on U velocity component
    !
    if(const_mflux) then
      su(inp) = su(inp) + gradPcmf*vol(inp)
    endif

    !
    ! Buoyancy source terms
    !
    if( lbuoy ) then

      if( boussinesq ) then
        ! Boussinesq-ova aproximacija:
        heat = beta*densit*(t(inp)-tref)*vol(inp)
      else
        heat = (densit-den(inp))*vol(inp)
      endif

      su(inp) = su(inp) - gravx*heat
      sv(inp) = sv(inp) - gravy*heat
      sw(inp) = sw(inp) - gravz*heat

    endif

    !
    ! Two-phase flow: surface tension (CSF) and gravity force (clsvof module)
    !
    if( twoPhase ) then
      su(inp) = su(inp) + fst(1,inp)*vol(inp)
      sv(inp) = sv(inp) + fst(2,inp)*vol(inp)
      sw(inp) = sw(inp) + fst(3,inp)*vol(inp)
    endif

    !
    ! Phase change (enthalpy-porosity): Darcy sink - C (1-fl)^2/(fl^3+eps) U, implicit, switches the velocity off in the solid
    !
    if( phaseChange ) then
      spu(inp) = spu(inp) + pc_Cd(inp)*vol(inp)
      spv(inp) = spv(inp) + pc_Cd(inp)*vol(inp)
      sp(inp)  = sp(inp)  + pc_Cd(inp)*vol(inp)
    endif

    !
    ! MHD: Lorentz force source terms
    !
    if( calcEpot )  then

      ! Add Lorentz force volume source terms.
      su(inp) = su(inp) + sigma*florx(inp)*vol(inp)
      sv(inp) = sv(inp) + sigma*flory(inp)*vol(inp)
      sw(inp) = sw(inp) + sigma*florz(inp)*vol(inp)  

    endif


    !
    ! Unsteady term
    !
    if( ltransient ) then

      if( bdf .or. cn ) then
      !
      ! Backward differentiation formula of 1st order.
      ! (On a moving mesh the old volume is used, see moving_mesh module.)
      !
        apotime = den(inp)*vol_unsteady(inp)/timestep

        ! RHS vector contribution
        su(inp) = su(inp) + apotime*uo(inp)
        sv(inp) = sv(inp) + apotime*vo(inp)
        sw(inp) = sw(inp) + apotime*wo(inp)

        ! Matrix diagonal element contribution
        spu(inp) = spu(inp) + apotime
        spv(inp) = spv(inp) + apotime
        sp(inp)  = sp(inp)  + apotime

      elseif( bdf2 ) then
      !
      ! Three Level Implicit Time Integration (BDF2) - 2nd order.
      !
        apotime = den(inp)*vol(inp)/timestep

        ! RHS vector contribution
        su(inp) = su(inp) + apotime*( 2*uo(inp) - 0.5_dp*uoo(inp) )
        sv(inp) = sv(inp) + apotime*( 2*vo(inp) - 0.5_dp*voo(inp) ) 
        sw(inp) = sw(inp) + apotime*( 2*wo(inp) - 0.5_dp*woo(inp) )

        ! Matrix diagonal element contribution
        spu(inp) = spu(inp) + 1.5_dp*apotime
        spv(inp) = spv(inp) + 1.5_dp*apotime
        sp(inp)  = sp(inp)  + 1.5_dp*apotime


      elseif( bdf3 ) then

        apotime = den(inp)*vol(inp)/timestep

        ! RHS vector contribution
        su(inp) = su(inp) + apotime*( 3*uo(inp) - 1.5_dp*uoo(inp) + 1./3.0_dp*uooo(inp) )
        sv(inp) = sv(inp) + apotime*( 3*vo(inp) - 1.5_dp*voo(inp) + 1./3.0_dp*vooo(inp) ) 
        sw(inp) = sw(inp) + apotime*( 3*wo(inp) - 1.5_dp*woo(inp) + 1./3.0_dp*wooo(inp) )

        ! Matrix diagonal element contribution
        spu(inp) = spu(inp) + 11./6.0_dp*apotime
        spv(inp) = spv(inp) + 11./6.0_dp*apotime
        sp(inp)  = sp(inp)  + 11./6.0_dp*apotime

      endif

    endif ! unsteady term

  end do

  !
  ! > Fluxes trough faces:
  !

  ! Inner faces
  do i = 1,numInnerFaces

    ijp = owner(i)
    ijn = neighbour(i)

    call facefluxuvw( i, ijp, ijn, xf(i), yf(i), zf(i), arx(i), ary(i), arz(i), flmass(i), facint(i), gdsU, &
      cap, can, sup, svp, swp )

    ! > Off-diagonal elements:

    ! (icell,jcell) matrix element:
    k = icell_jcell_csr_index(i)
    a(k) = can

    ! (jcell,icell) matrix element:
    k = jcell_icell_csr_index(i)
    a(k) = cap

    ! > Sources: 

    su(ijp) = su(ijp) + sup
    sv(ijp) = sv(ijp) + svp
    sw(ijp) = sw(ijp) + swp

    su(ijn) = su(ijn) - sup
    sv(ijn) = sv(ijn) - svp
    sw(ijn) = sw(ijn) - swp

  end do 

  ! Process faces (parallel run): faces between this subdomain and its neighbours. They are treated as inner faces,
  ! the neighbour cell is a halo cell stored in a boundary slot of the field arrays. Both processes compute the face
  ! coefficients independently, each one fills only the matrix row of its own cell (a(kpro) is the element
  ! in the row of the owner cell and in the column of the halo cell).
  do ib=1,numBoundaries

    if ( bctype(ib) /= 'process' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i

      call facefluxuvw( iface, ijp, ijn, xf(iface), yf(iface), zf(iface), arx(iface), ary(iface), arz(iface), &
        flmass(iface), facint(iface), gdsU, cap, can, sup, svp, swp )

      a( kpro(iface-numInnerFaces) ) = can

      su(ijp) = su(ijp) + sup
      sv(ijp) = sv(ijp) + svp
      sw(ijp) = sw(ijp) + swp

    end do

  end do

  !
  ! Implement boundary conditions
  !

  iSym = 0
  iWall = 0
  iPer = 0
  l = numInnerFaces
      
 
  do ib=1,numBoundaries

    if (  bctype(ib) == 'inlet' .or. &
          bctype(ib) == 'outlet' .or. &
          bctype(ib) == 'pressure' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        call facefluxuvw_boundary( ijp, ijb, &
                              xf(iface), yf(iface), zf(iface), &
                              arx(iface), ary(iface), arz(iface), &
                              flmass(iface), &
                              cp, cb, sup, svp, swp)

        spu(ijp) = spu(ijp) - cb
        spv(ijp) = spv(ijp) - cb
        sp(ijp)  = sp(ijp)  - cb

        su(ijp) = su(ijp) - cb*u(ijb) + sup
        sv(ijp) = sv(ijp) - cb*v(ijb) + svp
        sw(ijp) = sw(ijp) - cb*w(ijb) + swp

      end do

    elseif ( bctype(ib) == 'symmetry') then

      ! Symmetry
      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i


        ! Face area 
        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)
        arer = 1.0_dp/are

        ! Face normals
        nxf = arx(iface)*arer
        nyf = ary(iface)*arer
        nzf = arz(iface)*arer

        ! dpb - Dist from cc of owner cell to cf @boundary,
        ! cannot expect dpb to be normal to boundary face in general...
        ! ->    ->
        ! dpb . nf
        dpb = (xf(iface)-xc(ijp))*nxf + (yf(iface)-yc(ijp))*nyf + (zf(iface)-zc(ijp))*nzf

        cf = 2*vis(ijp)*are/dpb

        su(ijp) = su(ijp)-cf*nxf*(nyf*v(ijp)+nzf*w(ijp))
        sv(ijp) = sv(ijp)-cf*nyf*(nxf*u(ijp)+nzf*w(ijp))
        sw(ijp) = sw(ijp)-cf*nzf*(nxf*u(ijp)+nyf*v(ijp))

        spu(ijp) = spu(ijp)+cf*nxf**2
        spv(ijp) = spv(ijp)+cf*nyf**2
        sp(ijp)  = sp(ijp) +cf*nzf**2


      end do


    elseif (  bctype(ib) == 'periodic' ) then

      iPer = iPer + 1 ! count periodic boundary pairs

      ! Faces trough periodic boundaries
      do i=1,nfaces(ib)

        if = startFace(ib) + i
        ijp = owner(if)

        iftwin = startFaceTwin(iPer) + i ! Where does the face data for twin start, looking at periodic boundary pair with index iPer.
        ijn = owner(iftwin)              ! Owner cell of the twin periodic face


        call facefluxuvw_periodic(ijp, ijn, xf(if), yf(if), zf(if), arx(if), ary(if), arz(if), flmass(if), gdsU, &
          cap, can, sup, svp, swp)

        ! > Off-diagonal elements:

        ! l is in interval [numInnerFaces+1, numInnerFaces+numPeriodic]
        l = l + 1

        ! (icell,jcell) matrix element:
        k = icell_jcell_csr_index(l)
        a(k) = can

        ! (jcell,icell) matrix element:
        k = jcell_icell_csr_index(l)
        a(k) = cap

        ! > Sources: 

        su(ijp) = su(ijp) + sup
        sv(ijp) = sv(ijp) + svp
        sw(ijp) = sw(ijp) + swp

        su(ijn) = su(ijn) - sup
        sv(ijn) = sv(ijn) - svp
        sw(ijn) = sw(ijn) - swp


      end do 


    elseif ( bctype(ib) == 'wall') then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        ! viss = viscos ! viskoznost interpolirana na boundary face
        ! if(lturb.and.ypl(iWall).gt.ctrans) viss=visw(iWall)
        viss=max(viscos,visw(iWall))

        ! Face area
        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)
        arer = 1.0_dp/are

        ! Face normals
        nxf = arx(iface)*arer
        nyf = ary(iface)*arer
        nzf = arz(iface)*arer

        ! dpb - Dist from cc of owner cell to cf @boundary,
        ! cannot expect dpb to be normal to boundary face in general...
        ! ->    ->
        ! dpb . nf
        dpb = (xf(iface)-xc(ijp))*nxf + (yf(iface)-yc(ijp))*nyf + (zf(iface)-zc(ijp))*nzf

        ! Diffusion coef. 
        vsol = viss*are/dpb

        ! Velocity difference vector components
        upb = u(ijp)-u(ijb)
        vpb = v(ijp)-v(ijb)
        wpb = w(ijp)-w(ijb)

        ! Explicit contribution to main diagonal
        spu(ijp) = spu(ijp) + vsol*(1.-nxf**2)
        spv(ijp) = spv(ijp) + vsol*(1.-nyf**2)
        sp(ijp)  = sp(ijp)  + vsol*(1.-nzf**2)

        su(ijp) = su(ijp) + vsol*( u(ijb)*(1.-nxf**2) + vpb*nyf*nxf         + wpb*nzf*nxf )
        sv(ijp) = sv(ijp) + vsol*( upb*nxf*nyf        + v(ijb)*(1.-nyf**2)  + wpb*nzf*nyf )
        sw(ijp) = sw(ijp) + vsol*( upb*nxf*nzf        + vpb*nyf*nzf         + w(ijb)*(1.-nzf**2) )

      enddo


    endif 

  enddo


  ! Non-Boussinesq Reynolds stresses (EASM, full RSM): add the difference to the eddy-viscosity stress used above.
  if ( lasm ) call asm_stress_terms

  ! For PISO, we need to save only EXPLICIT TERMS OF CONVECTION AND DIFFUSION.
  if (piso) then
    rU = su
    rV = sv
    rW = sw
  endif


  ! If the flow is compressible add the bulk part of the viscous stress, -2/3 grad( mu div(U) ), as explicit source.
  if ( compressible ) call add_bulk_viscous_term


end subroutine calcuvw_assemble



subroutine add_bulk_viscous_term
!
!  Purpose:
!    Compressible flow: viscous stress tensor  tau = mu ( grad U + grad U^T ) - 2/3 mu div(U) I.
!    The first part is in the momentum equation (implicit diffusion + explicit transpose part), here we add the
!    second part, - 2/3 grad( mu div(U) ), integrated over the cell volume with Gauss theorem:
!
!        - 2/3 sum_f  mu_f (div U)_f  S_f
!
!    (div U)_f is the linearly interpolated cell-centre divergence, on boundary faces the divergence of the owner cell
!    and the boundary viscosity are used. The term is explicit (lagged velocity gradients). Periodic face pairs are
!    treated like inner faces, empty faces are skipped. Added to su, sv, sw.
!
  use types
  use parameters
  use geometry
  use sparse_matrix
  use variables
  use mpi_module, only: halo_exchange, fine_halo

  implicit none

  integer :: i, ib, ijp, ijn, ijb, iface, iftwin, iPer
  real(dp) :: lam, muf, divf, f
  real(dp), dimension(:), allocatable :: divU

  allocate( divU(numTotal) )
  divU = 0.0_dp
  divU(1:numCells) = dUdxi(1,1:numCells) + dVdxi(2,1:numCells) + dWdxi(3,1:numCells)
  if ( fine_halo%n > 0 ) call halo_exchange( fine_halo, divU )

  ! Inner faces
  do i = 1,numInnerFaces
    ijp = owner(i)
    ijn = neighbour(i)
    lam = facint(i)
    muf  = vis(ijp) + ( vis(ijn)-vis(ijp) )*lam
    divf = divU(ijp) + ( divU(ijn)-divU(ijp) )*lam
    f = -twothirds*muf*divf
    su(ijp) = su(ijp) + f*arx(i)
    sv(ijp) = sv(ijp) + f*ary(i)
    sw(ijp) = sw(ijp) + f*arz(i)
    su(ijn) = su(ijn) - f*arx(i)
    sv(ijn) = sv(ijn) - f*ary(i)
    sw(ijn) = sw(ijn) - f*arz(i)
  enddo

  ! Periodic faces
  iPer = 0
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'periodic' ) cycle
    iPer = iPer + 1
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      iftwin = startFaceTwin(iPer) + i
      ijp = owner(iface)
      ijn = owner(iftwin)
      muf  = 0.5_dp*( vis(ijp) + vis(ijn) )
      divf = 0.5_dp*( divU(ijp) + divU(ijn) )
      f = -twothirds*muf*divf
      su(ijp) = su(ijp) + f*arx(iface)
      sv(ijp) = sv(ijp) + f*ary(iface)
      sw(ijp) = sw(ijp) + f*arz(iface)
      su(ijn) = su(ijn) - f*arx(iface)
      sv(ijn) = sv(ijn) - f*ary(iface)
      sw(ijn) = sw(ijn) - f*arz(iface)
    enddo
  enddo

  ! Process faces (parallel run): like inner faces, only the owner cell gets the contribution
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i
      lam = facint(iface)
      muf  = vis(ijp) + ( vis(ijn)-vis(ijp) )*lam
      divf = divU(ijp) + ( divU(ijn)-divU(ijp) )*lam
      f = -twothirds*muf*divf
      su(ijp) = su(ijp) + f*arx(iface)
      sv(ijp) = sv(ijp) + f*ary(iface)
      sw(ijp) = sw(ijp) + f*arz(iface)
    enddo
  enddo

  ! Boundary faces
  do ib=1,numBoundaries
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'periodic' .or. bctype(ib) == 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      f = -twothirds*vis(ijb)*divU(ijp)
      su(ijp) = su(ijp) + f*arx(iface)
      sv(ijp) = sv(ijp) + f*ary(iface)
      sw(ijp) = sw(ijp) + f*arz(iface)
    enddo
  enddo

  deallocate( divU )

end subroutine add_bulk_viscous_term



subroutine cn_process_faces( sc, fo )
!
! Crank-Nicolson: explicit part of the convection-diffusion operator at the old time level on the process faces
! (parallel run). The matrix coefficients a(kpro) are already halved, fo is the field at the old time level.
!
  use types
  use geometry, only: numInnerFaces, numBoundaries, nfaces, startFace, bctype, owner, iBndValueStart, numTotal
  use sparse_matrix, only: a, kpro
  use mpi_module, only: halo_exchange, fine_halo
  implicit none
  real(dp), dimension(*), intent(inout) :: sc
  real(dp), dimension(numTotal), intent(inout) :: fo
  integer :: ib, i, iface, ijp, ijn

  if ( fine_halo%n == 0 ) return

  call halo_exchange( fine_halo, fo )

  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i
      sc(ijp) = sc(ijp) - a( kpro(iface-numInnerFaces) )*fo(ijn)
    enddo
  enddo

end subroutine



subroutine calcuvw
!
!  Purpose: 
!
!    Assembles and solves discrete momentum equations.
!
!  Discussion:
!
!    Made for seqential solution method such as SIMPLE or PISO.
!    Assembly is done in calcuvw_assemble, here we form the main diagonal,
!    apply under-relaxation and solve for u, v and w.
!
  use types
  use parameters
  use geometry
  use sparse_matrix
  use variables
  use linear_solvers

  implicit none

  integer :: i, inp, ijp, ijn, k
  real(dp) :: apotime
  real(dp) :: sum_off_diagonal_terms
  real(dp) :: urfr,urfm

  call calcuvw_assemble(.false.)

!
! Assemble and solve system for U component of velocity
!

  ! Crank-Nicolson time stepping source terms
  if ( CN ) then

    ! Modify coefficients for Crank-Nicolson 
    ! Note: this doesn't affect the main diagonal because it's still zero.
    a = half*a   

    do i = 1,numInnerFaces
        ijp = owner(i)
        ijn = neighbour(i)

        k = icell_jcell_csr_index(i)
        su(ijp) = su(ijp) - a(k)*uo(ijn)

        k = jcell_icell_csr_index(i)
        su(ijn) = su(ijn) - a(k)*uo(ijp)
    enddo

    call cn_process_faces( su, uo )

    do ijp=1,numCells
        apotime = den(ijp)*vol(ijp)/timestep
        sum_off_diagonal_terms = sum( a(ia(ijp) : ia(ijp+1)-1) ) - a(diag(ijp))
        su(ijp) = su(ijp) + (apotime + sum_off_diagonal_terms)*uo(ijp)
        spu(ijp) = spu(ijp) + apotime
    enddo

  endif

  urfr = 1.0_dp/urfU(1)
  urfm = 1.0_dp-urfU(1)

  do inp = 1,numCells

    ! Main diagonal term assembly:
    ! Sum all coefs in a row of a sparse matrix, but since we also included diagonal element 
    ! we substract it from the sum, to eliminate it from the sum.
    sum_off_diagonal_terms  = sum( a(ia(inp) : ia(inp+1)-1) ) - a(diag(inp)) 
    
    a(diag(inp)) = spu(inp) - sum_off_diagonal_terms

    apu(inp) = 1./(a(diag(inp))+small)

    ! Alternative way, loop instead of array slice:
    ! a(diag(inp)) = spu(inp) 
    ! do k = ia(inp),ia(inp+1)-1
    !   if (k.eq.diag(inp)) cycle
    !   a(diag(inp)) = a(diag(inp)) -  a(k)
    ! enddo


    ! Underelaxation:
    a(diag(inp)) = a(diag(inp))*urfr
    su(inp) = su(inp) + urfm*a(diag(inp))*u(inp)


  enddo

  ! Solve linear system of equations
  call csrsolve(lSolverU, u, su, resor(1), maxiterU, tolAbsU, tolRelU, 'U')

!
! Assemble and solve system for V component of velocity
!

  ! Crank-Nicolson time stepping source terms
  if( CN ) then

    do i = 1,numInnerFaces
        ijp = owner(i)
        ijn = neighbour(i)

        k = icell_jcell_csr_index(i)
        sv(ijp) = sv(ijp) - a(k)*vo(ijn)

        k = jcell_icell_csr_index(i)
        sv(ijn) = sv(ijn) - a(k)*vo(ijp)
    enddo

    call cn_process_faces( sv, vo )

    do ijp=1,numCells
        apotime=den(ijp)*vol(ijp)/timestep
        sum_off_diagonal_terms = sum( a(ia(ijp) : ia(ijp+1)-1) ) - a(diag(ijp))
        sv(ijp) = sv(ijp) + (apotime + sum_off_diagonal_terms)*vo(ijp)
        spv(ijp) = spv(ijp)+apotime
    enddo

  endif

  ! Clear main diagonal and source vector
  do inp=1,numCells
    a(diag(inp)) = 0.0_dp
    su(inp) = 0.0_dp
  enddo

  ! Under-relaxation factors
  urfr = 1.0_dp/urfU(2)
  urfm = 1.0_dp-urfU(2)

  do inp = 1,numCells

    ! Main diagonal term assembly:
    sum_off_diagonal_terms  = sum( a(ia(inp) : ia(inp+1)-1) ) - a(diag(inp))

    a(diag(inp)) = spv(inp) - sum_off_diagonal_terms

    apv(inp) = 1./(a(diag(inp))+small)

    ! Underelaxation:
    a(diag(inp)) = a(diag(inp))*urfr
    su(inp) = sv(inp) + urfm*a(diag(inp))*v(inp)

  enddo

  ! Solve linear system of equations
  call csrsolve(lSolverU, v, su, resor(2), maxiterU, tolAbsU, tolRelU, 'V') 

!
! Assemble and solve system for W component of velocity
!

  ! Crank-Nicolson time stepping source terms
  if( CN ) then

    do i = 1,numInnerFaces
        ijp = owner(i)
        ijn = neighbour(i)

        k = icell_jcell_csr_index(i)
        sw(ijp) = sw(ijp) - a(k)*wo(ijn)

        k = jcell_icell_csr_index(i)
        sw(ijn) = sw(ijn) - a(k)*wo(ijp)
    enddo

    call cn_process_faces( sw, wo )

    do ijp=1,numCells
        apotime = den(ijp)*vol(ijp)/timestep
        sum_off_diagonal_terms = sum( a(ia(ijp) : ia(ijp+1)-1) ) - a(diag(ijp))
        sw(ijp) = sw(ijp) + (apotime + sum_off_diagonal_terms)*wo(ijp)
        sp(ijp) = sp(ijp) + apotime
    enddo

  endif 

  ! Clear main diagonal and source vector
  do inp=1,numCells
    a(diag(inp)) = 0.0_dp
    su(inp) = 0.0_dp
  enddo
  
  ! Set under-relaxation factors
  urfr = 1.0_dp/urfU(3)
  urfm = 1.0_dp-urfU(3)

  do inp = 1,numCells

    ! Main diagonal term assembly:
    sum_off_diagonal_terms  = sum( a(ia(inp) : ia(inp+1)-1) ) - a(diag(inp)) 
   
    a(diag(inp)) = sp(inp) - sum_off_diagonal_terms

    apw(inp) = 1./(a(diag(inp))+small)

    ! Underelaxation:
    a(diag(inp)) = a(diag(inp))*urfr
    su(inp) = sw(inp) + urfm*a(diag(inp))*w(inp)

  enddo

  ! Solve linear system of equations
  call csrsolve(lSolverU, w, su, resor(3), maxiterU, tolAbsU, tolRelU, 'W')

end subroutine



subroutine facefluxuvw(i, ijp, ijn, xf, yf, zf, arx, ary, arz, flomass, lambda, gam, cap, can, sup, svp, swp)
!
!  Puprose: 
!   Face fluxes of momentum eq for inner faces.
!
! 
  use types
  use parameters
  use geometry, only: Df
  use variables
  use gradients, only: sngrad
  use interpolation, only: face_value

  implicit none

  integer, intent(in) :: i,ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: flomass
  real(dp), intent(in) :: lambda
  real(dp), intent(in) :: gam
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: sup, svp, swp

  ! Local variables
  real(dp) :: cp,ce
  real(dp) :: duxi,duyi,duzi, &
              dvxi,dvyi,dvzi, &
              dwxi,dwyi,dwzi
  real(dp) :: duxii,dvxii,dwxii, &
              duyii,dvyii,dwyii, &
              duzii,dvzii,dwzii
  real(dp) :: de, game
  real(dp) :: fxp,fxn
  real(dp) :: fuuds,fvuds,fwuds,fuhigh,fvhigh,fwhigh
  real(dp) :: ue, ve, we
  real(dp) :: fdue,fdve,fdwe,fdui,fdvi,fdwi
!----------------------------------------------------------------------


  ! > Geometry:

  ! Face interpolation factor
  fxn=lambda 
  fxp=1.0_dp-lambda


  ! > Equation coefficients:

  ! Cell face viscosity
  game = vis(ijp) + ( vis(ijn)-vis(ijp) )*lambda

  ! Difusion coefficient
  de = game*Df(i)

  ! > Equation coefficients - implicit diffusion and convection
  ce = min(flomass,zero) 
  cp = max(flomass,zero)

  can = -de + ce
  cap = -de - cp



  ! > Explicit diffusion: 

  ! Face normal gradient of all three velocity components
  call sngrad(i, ijp, ijn, arx, ary, arz, lambda, u, dudxi, duxi, duyi, duzi, duxii, duyii, duzii)
  call sngrad(i, ijp, ijn, arx, ary, arz, lambda, v, dvdxi, dvxi, dvyi, dvzi, dvxii, dvyii, dvzii)
  call sngrad(i, ijp, ijn, arx, ary, arz, lambda, w, dwdxi, dwxi, dwyi, dwzi, dwxii, dwyii, dwzii)


  ! Explicit diffussion: diff_coef*(dUjdxi)*Sf == diff_coef*transpose( grad(U) )*Sf 
  fdue = game*( duxii*arx + dvxii*ary + dwxii*arz )
  fdve = game*( duyii*arx + dvyii*ary + dwyii*arz )
  fdwe = game*( duzii*arx + dvzii*ary + dwzii*arz )

  ! ONLY nonorthogonal correction to the implicit diffussion:
  fdui = game*( duxi + duyi + duzi )
  fdvi = game*( dvxi + dvyi + dvzi )
  fdwi = game*( dwxi + dwyi + dwzi )

  ! On the RHS nonorthogonal correction of impicit diffusion is ADDED to the explicit diffusion
  fdue = fdue+fdui
  fdve = fdve+fdvi
  fdwe = fdwe+fdwi


  ! > Explicit convection: 

  ! Explicit convective fluxes for UDS
  fuuds = cp*u(ijp)+ce*u(ijn)
  fvuds = cp*v(ijp)+ce*v(ijn)
  fwuds = cp*w(ijp)+ce*w(ijn)


! EXPLICIT CONVECTIVE FLUXES FOR HIGH ORDER BOUNDED SCHEMES
! Flux_high_order_scheme[N] = mass_flow_rate_in_cell_face_f[kg/s] * Phi_f[m/s]$

  if( flomass .ge. zero ) then 
    ! Flow goes from p to pj - > p is the upwind node
    ue = face_value(ijp, ijn, xf, yf, zf, fxp, u, dUdxi, cSchemeU)
    ve = face_value(ijp, ijn, xf, yf, zf, fxp, v, dVdxi, cSchemeU)
    we = face_value(ijp, ijn, xf, yf, zf, fxp, w, dWdxi, cSchemeU)
  else
    ! Other way, flow goes from pj, to p -> pj is the upwind node.
    ue = face_value(ijn, ijp, xf, yf, zf, fxn, u, dUdxi, cSchemeU)
    ve = face_value(ijn, ijp, xf, yf, zf, fxn, v, dVdxi, cSchemeU)
    we = face_value(ijn, ijp, xf, yf, zf, fxn, w, dWdxi, cSchemeU)
  endif

  fuhigh = flomass*ue
  fvhigh = flomass*ve
  fwhigh = flomass*we



! > Explicit part of diffusion fluxes and sources due to deffered correction.

  sup = -gam*(fuhigh-fuuds)+fdue
  svp = -gam*(fvhigh-fvuds)+fdve
  swp = -gam*(fwhigh-fwuds)+fdwe
  

end subroutine



subroutine facefluxuvw_boundary(ijp, ijb, xf, yf, zf, arx, ary, arz, flomass, cap, can, sup, svp, swp)
!
!
! Facefluxuvw routine used for inlet and outlet boundaries. 
! Constant gradient is assumed between cell center and boundary face center.
!

  use types
  use parameters
  use geometry, only: xc,yc,zc
  use variables

  implicit none

  integer, intent(in) :: ijp, ijb
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: flomass
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: sup, svp, swp

! Local variables
  real(dp) :: xpn,ypn,zpn

  real(dp) :: duxi,duyi,duzi, &
              dvxi,dvyi,dvzi, &
              dwxi,dwyi,dwzi

  real(dp) :: duxii,dvxii,dwxii, &
              duyii,dvyii,dwyii, &
              duzii,dvzii,dwzii

  real(dp) :: de, Dfi, vole, game
  real(dp) :: fdue,fdve,fdwe,fdui,fdvi,fdwi
!----------------------------------------------------------------------

  ! [NOTE]: Leaving things commented out so people can see the difference 
  !         between this and the version for iner faces.

  ! > Geometry:

  ! Distance vector between cell center and boundary cell face center:
  xpn=xf-xc(ijp)
  ypn=yf-yc(ijp)
  zpn=zf-zc(ijp)

  ! dpn * sf
  vole=xpn*arx+ypn*ary+zpn*arz

  ! (sf*sf)/(dpn * sf)
  Dfi = (arx*arx+ary*ary+arz*arz)/vole


  ! > Equation coefficients:

  ! Cell face viscosity
  game = vis(ijb)

  ! Difusion coefficient
  de = game*Dfi


  ! Equation coefficients - implicit diffusion and convection
  can = -de + min(flomass,zero)
  cap = -de - max(flomass,zero)


  !-------------------------------------------------------
  ! Explicit part of fluxes
  !-------------------------------------------------------
  
  !+++ u sngrad
  
  ! interpolate gradients defined at cv centers to faces

  ![NOTE]: Commented out version is for inner faces..
  !        fxn = 1.0, so we should take values of gradient from
  !        face center (ijb index, b as 'boundary'), 
  !        but since we have constant gradient for
  !        inlet and outlet, for which this routine is called,
  !        we take adjecent cell center value of the gradient instead.
  !
  ! duxi = dUdxi(1,ijp)*fxp+dUdxi(1,ijb)*fxn
  ! duyi = dUdxi(2,ijp)*fxp+dUdxi(2,ijb)*fxn
  ! duzi = dUdxi(3,ijp)*fxp+dUdxi(3,ijb)*fxn
  duxi = dUdxi(1,ijp)
  duyi = dUdxi(2,ijp)
  duzi = dUdxi(3,ijp) 

  ! du/dx_i interpolated at cell face:
  duxii = duxi + arx/vole*( u(ijb)-u(ijp)-duxi*xpn-duyi*ypn-duzi*zpn ) 
  duyii = duyi + ary/vole*( u(ijb)-u(ijp)-duxi*xpn-duyi*ypn-duzi*zpn ) 
  duzii = duzi + arz/vole*( u(ijb)-u(ijp)-duxi*xpn-duyi*ypn-duzi*zpn ) 

  ! Create non-orthogonal correction to gradient only
  duxi = duxi*(arx-Dfi*xpn)
  duyi = duyi*(ary-Dfi*ypn)
  duzi = duzi*(arz-Dfi*zpn)


  !+++ v sngrad

  dvxi = dVdxi(1,ijp)
  dvyi = dVdxi(2,ijp)
  dvzi = dVdxi(3,ijp) 

  ! dv/dx_i interpolated at cell face:
  dvxii = dvxi + arx/vole*( v(ijb)-v(ijp)-dvxi*xpn-dvyi*ypn-dvzi*zpn ) 
  dvyii = dvyi + ary/vole*( v(ijb)-v(ijp)-dvxi*xpn-dvyi*ypn-dvzi*zpn ) 
  dvzii = dvzi + arz/vole*( v(ijb)-v(ijp)-dvxi*xpn-dvyi*ypn-dvzi*zpn ) 

  ! Create non-orthogonal correction to gradient only
  dvxi = dvxi*(arx-Dfi*xpn)
  dvyi = dvyi*(ary-Dfi*ypn)
  dvzi = dvzi*(arz-Dfi*zpn)


  !+++ w sngrad

  dwxi = dWdxi(1,ijp)
  dwyi = dWdxi(2,ijp)
  dwzi = dWdxi(3,ijp) 

  ! dw/dx_i interpolated at cell face:
  dwxii = dwxi + arx/vole*( w(ijb)-w(ijp)-dwxi*xpn-dwyi*ypn-dwzi*zpn ) 
  dwyii = dwyi + ary/vole*( w(ijb)-w(ijp)-dwxi*xpn-dwyi*ypn-dwzi*zpn ) 
  dwzii = dwzi + arz/vole*( w(ijb)-w(ijp)-dwxi*xpn-dwyi*ypn-dwzi*zpn ) 

  ! Create non-orthogonal correction to gradient only
  dwxi = dwxi*(arx-Dfi*xpn)
  dwyi = dwyi*(ary-Dfi*ypn)
  dwzi = dwzi*(arz-Dfi*zpn)

  !+++


  ! Explicit diffussion: diff_coef*(dUjdxi)*Sf == diff_coef*transpose( grad(U) )*Sf 
  fdue = game*( duxii*arx + dvxii*ary + dwxii*arz )
  fdve = game*( duyii*arx + dvyii*ary + dwyii*arz )
  fdwe = game*( duzii*arx + dvzii*ary + dwzii*arz )


  ! ONLY nonorthogonal correction to the implicit diffussion:
  fdui = game*( duxi + duyi + duzi )
  fdvi = game*( dvxi + dvyi + dvzi )
  fdwi = game*( dwxi + dwyi + dwzi )

  ! On the RHS nonorthogonal correction of impicit diffusion is ADDED to the explicit diffusion
  sup = fdue+fdui
  svp = fdve+fdvi
  swp = fdwe+fdwi 

end subroutine



subroutine facefluxuvw_periodic(ijp, ijn, xf, yf, zf, arx, ary, arz, flomass, gam, cap, can, sup, svp, swp)
!
!  Puprose: 
!   Face fluxes of momentum eq for periodic boundary faces.
!
!  Discussion:
!    ijp and ijn are paired cells on different sides of the domain.
!
! 
  use types
  use parameters
  use geometry, only: xc,yc,zc
  use variables
  use interpolation, only: face_value_cds

  implicit none

  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: flomass
  real(dp), intent(in) :: gam
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: sup, svp, swp

  ! Local variables
  real(dp) :: xpn,ypn,zpn
  real(dp) :: cp,ce
  real(dp) :: duxi,duyi,duzi,dvxi,dvyi,dvzi,dwxi,dwyi,dwzi
  real(dp) :: de, game
  real(dp) :: fxp,fxn
  real(dp) :: fuuds,fvuds,fwuds,fuhigh,fvhigh,fwhigh
  real(dp) :: ue, ve, we
  real(dp) :: fdue,fdve,fdwe,fdui,fdvi,fdwi
!----------------------------------------------------------------------


  ! > Geometry:

  ! Face interpolation factor
  fxn = 0.5_dp ! Assumption for periodic boundaries
  fxp = fxn

  ! Distance vector between cell centers
  xpn = 2*( xf-xc(ijp) )
  ypn = 2*( yf-yc(ijp) )
  zpn = 2*( zf-zc(ijp) )


  ! > Equation coefficients:

  ! Cell face viscosity
  game = vis(ijp)*fxp+vis(ijn)*fxn

  ! Difusion coefficient
  de = game*(arx*arx+ary*ary+arz*arz)/(xpn*arx+ypn*ary+zpn*arz)

  ! > Equation coefficients - implicit diffusion and convection
  ce = min(flomass,zero) 
  cp = max(flomass,zero)

  can = -de + ce
  cap = -de - cp



  ! > Explicit diffusion: 
  !-----------------------------------------------------------------------------
  !     We calculate explicit and implicit diffusion fde and fdi,
  !     later we put their difference (fde-fdi) to rhs vector:
  !     su = su + (fdue-fdui)
  !     sv = sv + (fdve-fdvi)
  !     sw = sw + (fdwe-fdwi)
  !-----------------------------------------------------------------------------

  ! Interpolate gradients defined at CV centers to faces
  dUxi = dUdxi(1,ijp)*fxp+dUdxi(1,ijn)*fxn
  dUyi = dUdxi(2,ijp)*fxp+dUdxi(2,ijn)*fxn
  dUzi = dUdxi(3,ijp)*fxp+dUdxi(3,ijn)*fxn

  dVxi = dVdxi(1,ijp)*fxp+dVdxi(1,ijn)*fxn
  dVyi = dVdxi(2,ijp)*fxp+dVdxi(2,ijn)*fxn
  dVzi = dVdxi(3,ijp)*fxp+dVdxi(3,ijn)*fxn

  dWxi = dWdxi(1,ijp)*fxp+dWdxi(1,ijn)*fxn
  dWyi = dWdxi(2,ijp)*fxp+dWdxi(2,ijn)*fxn
  dWzi = dWdxi(3,ijp)*fxp+dWdxi(3,ijn)*fxn

  ! Explicit diffussion: 
  fdue = game*( (duxi+duxi)*arx + (duyi+dvxi)*ary + (duzi+dwxi)*arz )
  fdve = game*( (duyi+dvxi)*arx + (dvyi+dvyi)*ary + (dvzi+dwyi)*arz )
  fdwe = game*( (duzi+dwxi)*arx + (dwyi+dvzi)*ary + (dwzi+dwzi)*arz )

  ! Implicit diffussion:
  ! The deferred counterpart of the implicit part uses the same coefficient 'de' = game |S|^2/(S.d) (over-relaxed).
  fdui = de*(duxi*xpn+duyi*ypn+duzi*zpn)
  fdvi = de*(dvxi*xpn+dvyi*ypn+dvzi*zpn)
  fdwi = de*(dwxi*xpn+dwyi*ypn+dwzi*zpn)


  ! > Explicit convection: 

  ! Explicit convective fluxes for UDS
  fuuds = cp*u(ijp)+ce*u(ijn)
  fvuds = cp*v(ijp)+ce*v(ijn)
  fwuds = cp*w(ijp)+ce*w(ijn)


! EXPLICIT CONVECTIVE FLUXES FOR HIGH ORDER BOUNDED SCHEMES
! Flux_high_order_scheme[N] = mass_flow_rate_in_cell_face_f[kg/s] * Phi_f[m/s]$

  if( flomass .ge. zero ) then 
    ! Flow goes from p to pj - > p is the upwind node
    ue = face_value_cds(ijp, ijn, fxp, u) 
    ve = face_value_cds(ijp, ijn, fxp, v) 
    we = face_value_cds(ijp, ijn, fxp, w) 
  else
    ! Other way, flow goes from pj, to p -> pj is the upwind node.
    ue = face_value_cds(ijn, ijp, fxn, u) 
    ve = face_value_cds(ijn, ijp, fxn, v) 
    we = face_value_cds(ijn, ijp, fxn, w) 
  endif

  fuhigh = flomass*ue
  fvhigh = flomass*ve
  fwhigh = flomass*we



! > Explicit part of diffusion fluxes and sources due to deffered correction.

  sup = -gam*(fuhigh-fuuds)+fdue-fdui
  svp = -gam*(fvhigh-fvuds)+fdve-fdvi
  swp = -gam*(fwhigh-fwuds)+fdwe-fdwi

end subroutine




subroutine updateVelocityAtBoundary
!  
!******************************************************************************
!
!     Updates values at symmetry boundaries 
! 
!******************************************************************************
!
  use types
  use parameters
  use geometry
  use variables
  use mpi_module, only: halo_exchange, fine_halo

  implicit none

!
!     Local variables
!
  integer :: i,ijp,ijn,ijb,ib,iface,iPer
  real(dp) :: Unmag,flowo, are2

  ! Update velocity components along outlet boundaries
  ! and correct mass flux to satisfy global mass conservation

  flowo=0.0_dp


  do ib=1,numBoundaries

    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'periodic' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        U(ijb) = U(ijp)
        V(ijb) = V(ijp)
        W(ijb) = W(ijp)

      enddo

    elseif ( bctype(ib) == 'symmetry') then

      ! Symmetry
      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        ! Face area squared
        are2 = arx(iface)**2+ary(iface)**2+arz(iface)**2

        ! Project velocity vector to face normal direction and divide by are again:
        Unmag = (u(ijp)*arx(iface)+v(ijp)*ary(iface)+w(ijp)*arz(iface))/are2

        U(ijb) = U(ijp)-Unmag*arx(iface)
        V(ijb) = V(ijp)-Unmag*ary(iface)
        W(ijb) = W(ijp)-Unmag*arz(iface)

      end do

    endif 

  enddo

  ! Periodic boundaries: the face value is the average of the two cells that share the face. Done after the loop above
  ! because the twin patch is of type 'empty' and has just received the owner values.
  iPer = 0

  do ib=1,numBoundaries

    if ( bctype(ib) /= 'periodic' ) cycle

    iPer = iPer + 1

    do i=1,nfaces(ib)

      ijp = owner( startFace(ib) + i )
      ijn = owner( startFaceTwin(iPer) + i )
      ijb = iBndValueStart(ib) + i

      u(ijb) = half*( u(ijp)+u(ijn) )
      v(ijb) = half*( v(ijp)+v(ijn) )
      w(ijb) = half*( w(ijp)+w(ijn) )

      ! Storage of the twin face
      ijp = numCells + ( startFaceTwin(iPer) - numInnerFaces ) + i
      u(ijp) = u(ijb)
      v(ijp) = v(ijb)
      w(ijp) = w(ijb)

    enddo

  enddo

  call halo_exchange(fine_halo, u)
  call halo_exchange(fine_halo, v)
  call halo_exchange(fine_halo, w)

end subroutine

subroutine calc_wall_shear
!
! Purpose: 
! Returns wall shear stress - tau and non-dimensional wall distance of the first cell layer - y+.
! Usually needed for post processing.
!
  use types
  use parameters
  use geometry
  use variables
  ! use statistics !!

  implicit none 

  integer :: iWall, ib, i, iface, ijp, ijb
  real(dp) :: are 
  real(dp) :: nxf,nyf,nzf 
  real(dp) :: upb,vpb,wpb,vsol,fshearx,fsheary,fshearz

  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) == 'wall') then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        ! Face area 
        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)

        ! Face normals
        nxf = arx(iface)/are
        nyf = ary(iface)/are
        nzf = arz(iface)/are

       
        ! Note: I have commented out below the variant where we calculate tau and ypl from time-averaged values.
        ! Maybe that should be a separate routine called when simulation is nonstationary...

        ! Velocity difference vector components
        upb = u(ijp)-u(ijb)
        vpb = v(ijp)-v(ijb)
        wpb = w(ijp)-w(ijb)
        ! ! Velocity difference vector components
        ! upb = u_aver(ijp)
        ! vpb = v_aver(ijp)
        ! wpb = w_aver(ijp)

        vsol = max(viscos,visw(iWall))*srdw(iWall)

        ! Shear forces at wall in x, y and z direction.
        fshearx = vsol * ( (u(ijb)-u(ijp))*(1.-nxf**2) + vpb*nyf*nxf                  + wpb*nzf*nxf )
        fsheary = vsol * ( upb*nxf*nyf                 + (v(ijb)-v(ijp))*(1.-nyf**2)  + wpb*nzf*nyf )
        fshearz = vsol * ( upb*nxf*nzf                 + vpb*nyf*nzf                  + (w(ijb)-w(ijp))*(1.-nzf**2) )
        ! fshearx = vsol * ( (u(ijb)-u_aver(ijp))*(1.-nxf**2) + vpb*nyf*nxf                  + wpb*nzf*nxf )
        ! fsheary = vsol * ( upb*nxf*nyf                 + (v(ijb)-v_aver(ijp))*(1.-nyf**2)  + wpb*nzf*nyf )
        ! fshearz = vsol * ( upb*nxf*nzf                 + vpb*nyf*nzf                  + (w(ijb)-w_aver(ijp))*(1.-nzf**2) )

        tau(iWall) = sqrt(fshearx**2+fsheary**2+fshearz**2)/are

        ! ypl(iWall) = den(ijb)*sqrt( Tau(iWall) / den(ijb) )*dnw(iWall)/viscos ! reduce to =>
          ypl(iWall) =          sqrt( Tau(iWall) * den(ijb) )*dnw(iWall)/viscos


      enddo

      ! ! Let's print the skin friction coefficient - Cf
      ! ! Below we print Cf_wall v.s. Rex ( this is hardcoded for turb flat plate case)
      ! write(*,'(a)') ' '  
      ! write(*,'(a)') '  Skin friction coefficient: '//trim( bcname(ib) )  
      ! write(*,'(a)') ' '  

      ! iwall = iwall - nfaces(ib)
      ! do i=1,nfaces(ib)
      !   iface = startFace(ib) + i
      !   iWall = iWall + 1       
      !   write(*,*) xf(iFace), rhoref*xf(iFace)*Uref/viscos, tau(iWall) / (0.5*rhoref*uref**2)
      ! enddo



    endif 

  enddo


end subroutine


end module


