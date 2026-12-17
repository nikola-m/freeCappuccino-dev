! ***********************************************************************
!
subroutine init
!
!***********************************************************************
!   Contents:
!
!   Various initialisations:
!       Parameter Initialisation
!       Field Initialisation
!       Mass flow at faces initialization
!   Read Restart File And Set Field Values
!   Initial Gradient Calculation
!   Calculate distance to the nearest wall.
!
!***********************************************************************
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use sparse_matrix
  use utils, only: get_unit
  use field_initialization
  use output
  use temperature, only: calcT
  use energy_equation, only: calcEn
  use TurbModelData
  use mhd
  use clsvof, only: twoPhase, clsvof_init
  use phase_change, only: phaseChange, pc_init
  use porous_media, only: porous, por_init, por_withCon
  use concentration, only: calcCon, con_init
  use simple_allspeeds, only: asimple
  use coupled_pU, only: coupled
  use moving_mesh, only: DynamicMesh, mm_init, mm_unsupported
  use wall_distance
  use hemodynamic_inflow, only: inflow_init, inflow_apply
  use wall_hemodynamics, only: wss_calc, hemo_init
  use node_interpolation
  use mpi_module, only: halo_exchange, fine_halo, par_sum

#ifdef LIS
  use LIS_linear_solvers, only: lis_create_solver
  use pressure, only: lSolverP ! we need lSolverP as an argument in lis_create_solver
#endif

  implicit none

  ! 
  ! Local variables 
  !

  integer :: i, ijp, ijn, ib, iface
  ! integer :: inp
  real(dp) :: fxp, fxn, ui, vi, wi
  real(dp) :: outare, uav, are

  ! real(dp) :: cosa,sina,velmag,distance,xvel,zvel
  ! real(dp) :: nx,ny,xvel,yvel
!
!***********************************************************************
!

!
! Various initialisations
!

  ! Initial time iz zero, unless we restart simulation.
  itime = 0
  time = 0.0_dp


! 1.2)  Field Initialisation

  call initialize_vector_field(u,v,w,dUdxi,1,'U')

    !
    ! Definition of initial velocity field directly - recompile fCp for specific case.
    ! Sometimes it is better just to print data obtained below and copy to 0/U file.
    ! Like this you can generate profiles for inlet boundaries, for inner field, etc.
    !

    ! ! > Rotating cylinders-Taylor-Couette; velocities at boundary faces for constant angular velocity.
    ! ! Loop over inlet boundaries
    ! do ib=1,numBoundaries   
    !   if ( bcname(ib) == 'wallInner' ) then
    !     do i=1,nfaces(ib)
    !       iface = startFace(ib) + i
    !       ijp = owner(ib)
    !       ijn = iBndValueStart(ib) + i
    !       are = sqrt(arx(iface)**2 + ary(iface)**2 + arz(iface)*2)
    !       nx = arx(iface)/are
    !       ny = ary(iface)/are
    !       xvel = -ny
    !       yvel = nx
    !       write(*,*) xvel, yvel, 0.0
    !     end do
    !   endif 
    ! enddo

    ! > Rotating lid - velocities at boundary faces for constant angular velocity.
    ! ! Loop over inlet boundaries
    ! do ib=1,numBoundaries  
    !   if ( bcname(ib) == 'lid' ) then
    !     do i=1,nfaces(ib)
    !       iface = startFace(ib) + i
    !       ijp = owner(ib)
    !       ijn = iBndValueStart(ib) + i
    !       distance = sqrt(xf(iface)**2 + zf(iface)**2)
    !       cosa = xf(iface)/(distance+1e-20)
    !       sina = zf(iface)/(distance+1e-20)
    !       velmag = distance
    !       xvel = velmag*sina
    !       zvel = -velmag*cosa
    !       write(*,*) xvel, 0.0, zvel
    !     end do
    !   endif 
    ! enddo

    ! ! Create initial disturbances for turbulent channel and pipe (below) flow
    !  do inp = 1,numCells
    !    call channel_disturbances(xc(inp),yc(inp),zc(inp),u(inp),v(inp),w(inp))
    !  enddo
    !** 
    !do inp = 1,numCells
    !  call pipe_disturbances(xc(inp),yc(inp),zc(inp),u(inp),v(inp),w(inp))
    !enddo
    !\***

    ! Curved tube case
    ! ! Loop over boundaries
    ! do ib=1,numBoundaries 
    !   if ( bctype(ib) == 'inlet' ) then
    !     do i=1,nfaces(ib)
    !       iface = startFace(ib) + i
    !       ijp = owner(ib)
    !       ijn = iBndValueStart(ib) + i
    !       U(ijn) = magUbar*1.5*( 1. - ( sqrt( yf(iface)**2+zf(iface)**2 )/0.004 )**2 )
    !     end do
    !   endif 
    ! enddo

    ! ! Initialize field values for Taylor-Green vortex
    ! do ijp=1,numCells
    !   call initialize_tgv( xc(ijp),yc(ijp),zc(ijp),u(ijp),v(ijp),w(ijp),p(ijp) )
    ! enddo



  ! > Pressure
  if(compressible) call initialize_scalar_field(p,dPdxi,4,'p')

  ! > TE Turbulent kinetic energy, 
  if(solveTKE) call initialize_scalar_field(te,dTEdxi,5,'k')

  ! > Nutilda - for Spallart-Allmaras,
  if (solveNuTilda) call initialize_scalar_field(te,dTEdxi,5,'nutilda')

  ! > ED Specific turbulent kinetic energy dissipation rate, also turbulence frequency - omega
  if (solveOmega) call initialize_scalar_field(ed,dEDdxi,6,'omega')
  if (solveEpsilon) call initialize_scalar_field(ed,dEDdxi,6,'epsilon')


  ! > Temperature
  if( calcT .or. compressible )   call initialize_scalar_field(t,dTdxi,7,'T')

  ! > Total energy / enthalpy / internal energy
  if( calcEn )   call initialize_scalar_field(En,dEndxi,7,'Energy')

  ! > Magnetic field
  if ( calcEpot ) call initialize_vector_field(bmagx,bmagy,bmagz,dEpotdxi,10,'B')

  ! > Density
  den = densit

  ! Effective viscosity
  vis = viscos

    ! > Set effective viscosity at inlet for appropriate turbulence model
    if(lturb) call modify_viscosity_inlet

    ! > Wall effective viscosity
    visw = viscos  


  ! Inlets with prescribed flow rate and velocity profile, outlet flow split (module hemodynamic_inflow).
  ! Needs density (den) already set.
  if ( hemodynamics ) then
    call inflow_init
    call inflow_apply( 0.0_dp )
  endif
  

!%%%%%%%
!******* Initialization of mass fluxes at inner and boundary faces ******
!

  ! Parallel run: halo cells values of the initial fields
  if ( fine_halo%n > 0 ) then
    call halo_exchange( fine_halo, u )
    call halo_exchange( fine_halo, v )
    call halo_exchange( fine_halo, w )
    call halo_exchange( fine_halo, den )
    if ( calcEpot ) then
      call halo_exchange( fine_halo, bmagx )
      call halo_exchange( fine_halo, bmagy )
      call halo_exchange( fine_halo, bmagz )
    endif
  endif

  ! Initialize mass flow on inner faces
  do i=1,numInnerFaces

    ijp = owner(i)
    ijn = neighbour(i)

    fxn = facint(i)
    fxp = 1.0_dp-facint(i)

    ui = u(ijp)*fxp + u(ijn)*fxn
    vi = v(ijp)*fxp + v(ijn)*fxn
    wi = w(ijp)*fxp + w(ijn)*fxn

    flmass(i) = den(ijp)*(arx(i)*ui+ary(i)*vi+arz(i)*wi)

  enddo

  ! Process faces (parallel run): the neighbour cell is the halo cell
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i
      fxn = facint(iface)
      fxp = 1.0_dp-fxn
      ui = u(ijp)*fxp + u(ijn)*fxn
      vi = v(ijp)*fxp + v(ijn)*fxn
      wi = w(ijp)*fxp + w(ijn)*fxn
      flmass(iface) = den(ijp)*(arx(iface)*ui+ary(iface)*vi+arz(iface)*wi)
    enddo
  enddo

  flomas = 0.0_dp   ! summed over all inlets below

  ! Initialize mass flow over inlet faces
  do ib=1,numBoundaries
    
    if ( bctype(ib) == 'inlet' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijn = iBndValueStart(ib) + i

        flmass(iface) = den(ijn)*(arx(iface)*u(ijn)+ary(iface)*v(ijn)+arz(iface)*w(ijn))

        ! Face normal vector is faced outwards, while velocity vector at inlet
        ! is faced inwards. That means their scalar product will be negative,
        ! so minus signs here is to turn net mass influx - flomas, into positive value.
        flomas = flomas - flmass(iface)         

      end do

    endif 

  enddo

  ! Outlet area
  outare = 0.0_dp

  ! Loop over outlet boundaries
  do ib=1,numBoundaries
    
    if ( bctype(ib) == 'outlet' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        outare = outare + sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)

      end do

    endif 

  enddo

  ! Total (over all processes) mass flow in and outlet area
  flomas = par_sum( flomas )
  outare = par_sum( outare )

  ! Average velocity at outlet boundary
  uav = flomas/(densit*max(outare,1.0e-300_dp))   ! no outlet: outare = 0

  ! Mass flow trough outlet faces using Uav velocity

  ! Loop over outlet boundaries
  do ib=1,numBoundaries
    
    if ( bctype(ib) == 'outlet' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijn = iBndValueStart(ib) + i

        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)

        u(ijn) = uav * arx(iface)/are
        v(ijn) = uav * ary(iface)/are
        w(ijn) = uav * arz(iface)/are

        flmass(iface)=den(ijn)*(arx(iface)*u(ijn)+ary(iface)*v(ijn)+arz(iface)*w(ijn))

      end do

    endif 

  enddo

  write ( *, '(a)' ) ' '
  write ( *, '(a)' ) '  Initialized mass flow.'
  write ( *, '(a)' ) ' '
  
  ! write ( *, '(a)' ) ' '
  ! write ( *, '(a)' ) '  Inlet boundary condition information:'
  ! write ( *, '(a,e12.6)' ) '  Mass inflow: ', flomas
  ! write ( *, '(a)' ) ' '

!
!******* END: Initialization of mass fluxes at inner and boundary faces ******
!%%%%%%%


!
! > Read Restart File And Set Field Values
!
  if(lread) call readfiles

  ! Unsteady run started from a steady solution (time = 0): old time level equals the initial field.
  ! TODO check this logic, after steady solution time is not allways zero
  if( lread .and. ltransient .and. time == 0.0_dp ) then
    uo = u
    vo = v
    wo = w
  endif

!
! > Initialization for hemodynamics (wss calculation)
!
  if( hemodynamics .and. wss_calc ) call hemo_init


!
! > Set interpolation weights for cell-to-node interpolation
!
  call set_interpolation_weights

  
!
! > Set matrix with geometric coefficients for Least-squares gradient reconstruction.
!
  if (lstsq .or. lstsq_qr .or. lstsq_dm .or. lstsq_fw) call create_lsq_grad_matrix
  
!
! > Create data structures for LIS solver (for pressure/pressure-correction).
!
#ifdef LIS
  call lis_create_solver( lSolverP )
#endif
 
!
! > Distance to the nearest wall (needed for some turbulence models) for all cells via Poisson equation.
!

  if (lturb) call wall_distance_poisson

!
! > Two-phase flow: interface initialization (volume fraction, level set), density, viscosity, forces.
!
  if( twoPhase ) call clsvof_init

!
! > Phase change: liquid fraction from the initial temperature (or restart file), Darcy sink.
!
  if( phaseChange ) call pc_init

!
! > Porous zones: cells of the zones, coefficients, fouling state (or restart file), monitors.
!
  if( porous ) then
    if( .not. coupled ) then
      if( asimple .or. PISO .or. .not. SIMPLE ) then
        write(*,'(a)') ' *** Porous media: use SIMPLE = T or coupled = T (not PISO, asimple).'
        stop
      endif
    endif
    if( twoPhase .or. compressible .or. DynamicMesh ) then
      write(*,'(a)') ' *** Porous media: two-phase, compressible and moving mesh flows are not supported.'
      stop
    endif
    por_withCon = calcCon
    call por_init
  endif

!
! > Passive scalar / mean age of fluid: initial and boundary values from 0/C, restart.
!
  if( calcCon ) call con_init

!
! > Moving mesh: check of the setup, control points and RBF matrix, old coordinates and volumes. In a restarted run the mesh
!   is moved to the time of the restart file.
!
  if( DynamicMesh ) then
    if( coupled )   call mm_unsupported('the block-coupled p-U solver (coupled = T)')
    if( twoPhase )  call mm_unsupported('two-phase flow (twoPhase = T)')
    if( phaseChange ) call mm_unsupported('phase change (phaseChange = T)')
    if( calcEn )    call mm_unsupported('the energy equation (calcEn = T)')
    if( calcEpot )  call mm_unsupported('magnetohydrodynamics (calcEpot = T)')
    if( lstsq .or. lstsq_qr .or. lstsq_dm .or. lstsq_fw .or. node_gauss ) &
                    call mm_unsupported('least-squares or node based gradients (use gauss = T)')
    call mm_init
  endif


end subroutine
