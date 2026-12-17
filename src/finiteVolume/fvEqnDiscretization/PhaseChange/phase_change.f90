module phase_change
!
!********************************************************************************************************************************132
!
!  Purpose:
!
!    Melting and solidification of pure substances and of alloys with a mushy zone, by the enthalpy-porosity method
!    on unstructured meshes.
!
!  Discussion:
!
!    The method is a fixed grid method: the phase boundary is not tracked, it is a by-product of the liquid fraction field fl.
!    Three ingredients, in the notation of this module:
!
!      1. Energy. The enthalpy per unit mass is H = cp T + L fl, with liquid fraction fl(T) rising from 0 at the solidus Tsol to 1 at
!         the liquidus Tliq (pure substance: Tsol = Tliq = Tmelt, fl is a step). Following the convention of the 'temperature' module
!         the energy equation is divided by cp, and the unknown is the enthalpy in kelvin, h = H/cp = T + Lc fl, Lc = L/cp:
!
!           d(rho h)/dt + div( rho U h ) = div( (k(fl)/cp) grad T(h) ),
!
!         k(fl) is the conductivity of the mixture. Latent heat is convected with the flow because the convected quantity is h.
!         Density and specific heat are the same in both phases.
!
!      2. Enthalpy-temperature relation. T(h) is piecewise linear and monotone:
!
!                 h <= Tsol              : T = h,                          fl = 0,                   dT/dh = 1  (solid)
!           Tsol < h < Tliq + Lc         : T = Tsol + (h - Tsol)/(1 + Lc/(Tliq - Tsol)),  fl = (T - Tsol)/(Tliq - Tsol)   (mushy)
!                 h >= Tliq + Lc         : T = h - Lc,                     fl = 1,                   dT/dh = 1  (liquid)
!
!         For a pure substance the middle branch is the interface cell: T = Tmelt, fl = (h - Tmelt)/Lc, dT/dh = 0.
!         The equation is nonlinear through T(h) only. It is solved by the (semi-smooth) Newton method, T(h) = c + tau h around the
!         iterate h^k, with tau = dT/dh and c = T^k - tau h^k, so the neighbour coupling is implicit. In the matrix for h the
!         diffusion terms have the coefficients de tau_N (neighbour) and de tau_P (diagonal), the convection is the usual upwind with
!         deferred correction of the 'temperature' module. Newton iterations are repeated until the change of h is small.
!         In contrast to the update of the liquid fraction in the source based method, where the cell is updated
!         with frozen neighbours, this converges for any diffusion number alpha dt/dx^2 (see the examples).
!
!      3. Momentum. The mushy zone is a porous medium of porosity fl. The Carman-Kozeny type Darcy sink
!
!           S = - C (1 - fl)^2 / ( fl^3 + eps ) U,
!
!         is added to the momentum equations (velocity module, implicitly, to the diagonal), it switches the velocity off in the solid.
!         Buoyancy is the Boussinesq force of the velocity module (lbuoy, boussinesq, beta, tref, grav*).
!
!    Accuracy of the energy balance is monitored: file phasechange_history.dat has the melt fraction, the heat entering through
!    isothermal walls and the imbalance of the total enthalpy sum( rho V ( cp T + L fl ) ).
!
!    Limitations: laminar flow, constant density and equal specific heats of the phases, no shrinkage, first and second order
!    backward time stepping (bdf, bdf2), no moving mesh, no periodic and no prescribed heat flux (wallQFlux) boundaries,
!    no solute transport. The linear solver for h must be a solver for nonsymmetric matrices (lSolverT = 'bicgstab').
!    Under-relaxation urfT is not used: the time stepping is implicit and Newton iterations are converged within a call.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license.
!
!  Reference:
!
!    Voller V.R., Prakash C., A fixed grid numerical modelling methodology for convection-diffusion mushy region phase change
!      problems, Int. J. Heat Mass Transfer 30 (1987) 1709-1719.
!    Brent A.D., Voller V.R., Reid K.J., Enthalpy-porosity technique for modeling convection-diffusion phase change:
!      application to the melting of a pure metal, Numer. Heat Transfer 13 (1988) 297-318.
!    Voller V.R., Swaminathan C.R., General source-based method for solidification phase change,
!      Numer. Heat Transfer B 19 (1991) 175-189.
!    Swaminathan C.R., Voller V.R., On the enthalpy method, Int. J. Numer. Meth. Heat Fluid Flow 3 (1993) 233-244.
!    Hannoun N., Alexiades V., Mai T.Z., Resolving the controversy over tin and gallium melting in a rectangular cavity heated
!      from the side, Numer. Heat Transfer B 44 (2003) 253-276.
!
  use types
  use parameters
  use geometry
  use mpi_module, only: parallel, myid, abort_run, par_sum, par_min, par_max, halo_exchange, fine_halo, case_dir

  implicit none

  !
  ! Parameters - modified trough input.nml file
  !
  logical  :: phaseChange = .false.            ! Activates the phase change solver (the temperature equation is solved by this module).
  real(dp) :: pc_Tsol = 302.78_dp              ! Solidus temperature [K]: below it the material is solid.
  real(dp) :: pc_Tliq = 302.78_dp              ! Liquidus temperature [K]: above it the material is liquid. Pure substance: Tliq = Tsol.
  real(dp) :: pc_cp = 381.5_dp                 ! Specific heat of both phases [J/(kg K)].
  real(dp) :: pc_L = 80160.0_dp                ! Latent heat of fusion [J/kg].
  real(dp) :: pc_ks = 32.0_dp                  ! Thermal conductivity of the solid [W/(m K)].
  real(dp) :: pc_kl = 32.0_dp                  ! Thermal conductivity of the liquid [W/(m K)].
  real(dp) :: pc_Amush = 1.0e8_dp              ! Mushy zone constant C of the Darcy sink [kg/(m3 s)].
  real(dp) :: pc_eps = 1.0e-3_dp               ! Small number eps in the Darcy sink, avoids division by zero in the solid.
  integer  :: pc_maxit = 20                    ! Max. number of Newton iterations of the enthalpy equation per outer iteration.
  real(dp) :: pc_tolF = 1.0e-8_dp              ! Newton iterations stop when the largest change of h, divided by max(Lc,1 K), is below this.

  ! Fields
  real(dp), dimension(:), allocatable :: pc_h        ! Enthalpy h = T + Lc fl [K], [numTotal]
  real(dp), dimension(:), allocatable :: pc_fl       ! Liquid fraction, [numTotal]
  real(dp), dimension(:), allocatable :: pc_flo      ! Liquid fraction, previous time level, [numCells]
  real(dp), dimension(:), allocatable :: pc_floo     ! Liquid fraction, two time levels back (BDF2), [numCells]
  real(dp), dimension(:), allocatable :: pc_Cd       ! Coefficient of the Darcy sink [kg/(m3 s)], [numCells]

  real(dp) :: pc_dhmax = 0.0_dp                      ! Largest change of h (divided by max(Lc,1 K)) in the last Newton iteration.
  integer  :: pc_nsub = 0                            ! Number of Newton iterations done in the last outer iteration.

  ! Private data
  real(dp), dimension(:), allocatable, private :: pc_tau      ! dT/dh in cells [numTotal]
  real(dp), dimension(:), allocatable, private :: pc_c        ! Intercept of the linearization T = c + tau h [numTotal]
  real(dp), dimension(:), allocatable, private :: pc_hk       ! Enthalpy of the previous Newton iteration [numCells]
  real(dp), dimension(:), allocatable, private :: pc_flk      ! Liquid fraction used for the conductivity (damped after a few iterations) [numTotal]
  real(dp), dimension(:,:), allocatable, private :: pc_dhdxi  ! Gradient of h [3,numTotal]
  real(dp), dimension(:), allocatable, private :: pc_cn, pc_cpn, pc_sc, pc_sd   ! Inner faces: convection coefficients (owner row,
                                                                                !  neighbour row), explicit convection, explicit
                                                                                !  non-orthogonal diffusion for unit diffusivity
  real(dp), dimension(:), allocatable, private :: pc_bce, pc_bD, pc_bsd         ! Boundary faces: convection coefficient, geometric
                                                                                !  diffusion coefficient, explicit diffusion
  real(dp), private :: pc_E0 = 0.0_dp                         ! Total enthalpy at the start of the simulation [J]
  real(dp), private :: pc_dEw = 0.0_dp                         ! Heat which entered in the last time step [J]
  real(dp), private :: pc_Eacc = 0.0_dp                       ! Heat which entered through the walls since the start [J]
  integer, private :: pc_unit = 0

  private

  public :: phaseChange, pc_Tsol, pc_Tliq, pc_cp, pc_L, pc_ks, pc_kl, pc_Amush, pc_eps, pc_maxit, pc_tolF
  public :: pc_fl, pc_Cd, pc_dhmax, pc_nsub
  public :: pc_init, pc_time_shift, calc_phase_change, pc_monitor, pc_write_restart, pc_liquid_fraction


contains


!***********************************************************************
!
subroutine pc_init
!
!***********************************************************************
!
!  Purpose:
!
!    Checks the setup, allocates the fields and initializes the liquid fraction, the enthalpy and the Darcy sink.
!
!  Discussion:
!
!    Called from init after the temperature field is read, hence the initial liquid fraction is fl(T).
!    In a restarted run (lread) the liquid fraction is read from the file phasechange.restart. This is necessary because
!    a cell of a pure substance with T = Tmelt can have any 0 < fl < 1.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license.
!
!  Modified:
!
!    27 November 2026
!
  use variables, only: T
  use temperature, only: calcT, lSolverT

  implicit none
!
! Local variables
!
  integer :: inp, ib
  real(dp) :: prl

  if( .not. phaseChange ) return

!
! > Check the setup
!
  if( .not. calcT ) then
    write(6,'(a)') ' *** Phase change: the temperature field is not allocated (calcT = F). Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  if( .not. ltransient ) then
    write(6,'(a)') ' *** Phase change: only unsteady simulations are supported (ltransient = T). Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  if( .not. ( bdf .or. bdf2 ) ) then
    write(6,'(a)') ' *** Phase change: time stepping must be bdf or bdf2. Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  if( lturb ) then
    write(6,'(a)') ' *** Phase change: turbulence models are not supported. Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  if( pc_Tliq < pc_Tsol ) then
    write(6,'(a)') ' *** Phase change: pc_Tliq must not be lower than pc_Tsol. Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  if( pc_L < 0.0_dp .or. pc_cp <= 0.0_dp .or. pc_ks <= 0.0_dp .or. pc_kl <= 0.0_dp ) then
    write(6,'(a)') ' *** Phase change: pc_L must be non-negative, pc_cp, pc_ks and pc_kl positive. Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  if( trim(lSolverT) /= 'bicgstab' ) then
    write(6,'(a)') ' *** Phase change: the matrix of the enthalpy equation is nonsymmetric, set lSolverT = bicgstab. Stop.'
    call abort_run('phase change setup failed, see the message above')
  endif

  do ib=1,numBoundaries
    if( bctype(ib) == 'periodic' .or. bctype(ib) == 'wallQFlux' ) then
      write(6,'(3a)') ' *** Phase change: boundary type ', trim(bctype(ib)), ' is not supported. Stop.'
      call abort_run('phase change setup failed, see the message above')
    endif
  enddo

  prl = viscos*pc_cp/pc_kl
  if( abs(prl/pranl - 1.0_dp) > 0.01_dp ) then
    write(6,'(a,f8.4,a,f8.4,a)') ' *** Phase change: warning, Prandtl number viscos*pc_cp/pc_kl = ', prl, &
                                 ' differs from pranl = ', pranl, ' (pranl is not used by the phase change solver).'
  endif

!
! > Allocate
!
  allocate( pc_h(numTotal) )
  allocate( pc_fl(numTotal) )
  allocate( pc_flo(numCells) )
  allocate( pc_floo(numCells) )
  allocate( pc_Cd(numCells) )
  allocate( pc_tau(numTotal) )
  allocate( pc_c(numTotal) )
  allocate( pc_hk(numCells) )
  allocate( pc_flk(numTotal) )
  allocate( pc_dhdxi(3,numTotal) )
  ! Inner faces and, in a parallel run, process faces (indexed by the face number)
  allocate( pc_cn(numFaces), pc_cpn(numFaces), pc_sc(numFaces), pc_sd(numFaces) )
  allocate( pc_bce(numBoundaryFaces), pc_bD(numBoundaryFaces), pc_bsd(numBoundaryFaces) )

  pc_h = 0.0_dp
  pc_fl = 0.0_dp
  pc_flo = 0.0_dp
  pc_floo = 0.0_dp
  pc_Cd = 0.0_dp
  pc_dhdxi = 0.0_dp
  pc_tau = 0.0_dp
  pc_c = 0.0_dp
  pc_flk = 0.0_dp

!
! > Initial liquid fraction, from restart file or from the initial temperature.
!
  if( lread ) then
    call pc_read_restart
  else
    do inp=1,numCells
      pc_fl(inp) = pc_liquid_fraction( T(inp) )
    enddo
    call pc_boundary_fraction
    pc_E0 = pc_total_enthalpy()
    pc_Eacc = 0.0_dp
  endif

  do inp=1,numCells
    pc_h(inp) = T(inp) + pc_L/pc_cp*pc_fl(inp)
  enddo

  pc_flo = pc_fl(1:numCells)
  pc_floo = pc_flo
  pc_flk(1:numCells) = pc_flo

  call halo_exchange( fine_halo, pc_h )
  call halo_exchange( fine_halo, pc_fl )
  call halo_exchange( fine_halo, pc_flk )

  call pc_update_sink

!
! > Report and open the history file
!
  write(6,'(a)') ' '
  write(6,'(a)') '  Phase change (enthalpy-porosity method) is active:'
  write(6,'(a,f10.3,a,f10.3,a)') '    Solidus / liquidus temperature : ', pc_Tsol, ' /', pc_Tliq, ' K'
  write(6,'(a,es12.4,a)')        '    Latent heat                    : ', pc_L, ' J/kg'
  write(6,'(a,es12.4,a)')        '    Specific heat                  : ', pc_cp, ' J/(kg K)'
  write(6,'(a,2es12.4,a)')       '    Conductivity solid / liquid    : ', pc_ks, pc_kl, ' W/(m K)'
  write(6,'(a,es12.4,a,es10.3)') '    Darcy sink constant C, eps     : ', pc_Amush, ',', pc_eps
  write(6,'(a,f10.3,a)')         '    Latent heat Lc = L/cp          : ', pc_L/pc_cp, ' K'
  write(6,'(a,f8.4)')            '    Initial melt fraction (volume) : ', pc_melt_fraction()
  write(6,'(a)') ' '

  ! The history of the whole case is written by the process 0 (to the case directory)
  pc_unit = -1
  if( myid /= 0 ) then
    continue
  elseif( lread ) then
    open( newunit=pc_unit, file=trim(case_dir)//'phasechange_history.dat', status='unknown', position='append' )
  else
    open( newunit=pc_unit, file=trim(case_dir)//'phasechange_history.dat', status='replace' )
    write(pc_unit,'(a)') '# time  itime  meltFraction  Vliquid  Tmin  Tmax  Umax  Qwall  E-E0  Ewall  imbalance  dhmax  nNewton'
  endif

end subroutine


!***********************************************************************
!
subroutine pc_time_shift
!
!***********************************************************************
!
!  Purpose:
!
!    Transfers the liquid fraction to the previous time levels. Called at the start of every time step.
!    (The temperature of the previous time levels is shifted in time_shift.)
!
  implicit none

  if( .not. phaseChange ) return

  if( bdf2 ) pc_floo = pc_flo
  pc_flo = pc_fl(1:numCells)

end subroutine


!***********************************************************************
!
function pc_liquid_fraction( Tc ) result( fl )
!
!***********************************************************************
!
!  Purpose:
!
!    Liquid fraction as a function of temperature: 0 below the solidus, 1 above the liquidus and linear in between.
!    For a pure substance (Tliq = Tsol) it is a step, a cell exactly at the melting temperature is solid.
!
  implicit none

  real(dp), intent(in) :: Tc
  real(dp) :: fl

  if( Tc <= pc_Tsol ) then
    fl = 0.0_dp
  elseif( Tc >= pc_Tliq ) then
    fl = 1.0_dp
  else
    fl = ( Tc - pc_Tsol ) / ( pc_Tliq - pc_Tsol )
  endif

end function


!***********************************************************************
!
subroutine pc_state( hc, Tc, fl, tau )
!
!***********************************************************************
!
!  Purpose:
!
!    Temperature, liquid fraction and the slope tau = dT/dh for the enthalpy hc (in K), see the module header.
!
  implicit none

  real(dp), intent(in)  :: hc
  real(dp), intent(out) :: Tc, fl, tau
!
! Local variables
!
  real(dp) :: Lc

  Lc = pc_L / pc_cp

  if( hc <= pc_Tsol ) then

    Tc = hc
    fl = 0.0_dp
    tau = 1.0_dp

  elseif( hc >= pc_Tliq + Lc ) then

    Tc = hc - Lc
    fl = 1.0_dp
    tau = 1.0_dp

  elseif( pc_Tliq > pc_Tsol ) then

    ! Mushy zone: both the temperature and liquid fraction change
    tau = 1.0_dp / ( 1.0_dp + Lc/( pc_Tliq - pc_Tsol ) )
    Tc = pc_Tsol + ( hc - pc_Tsol )*tau
    fl = ( Tc - pc_Tsol ) / ( pc_Tliq - pc_Tsol )

  else

    ! Pure substance, interface cell: temperature is the melting temperature
    Tc = pc_Tsol
    fl = ( hc - pc_Tsol ) / Lc
    tau = 0.0_dp

  endif

end subroutine


!***********************************************************************
!
subroutine pc_state_cells
!
!***********************************************************************
!
!  Purpose:
!
!    Temperature, liquid fraction, slope tau and the intercept c = T - tau h of all cells from the enthalpy field.
!
  use variables, only: T

  implicit none

  integer :: inp
  real(dp) :: Tc, fc, tc_

  do inp=1,numCells
    call pc_state( pc_h(inp), Tc, fc, tc_ )
    T(inp) = Tc
    pc_fl(inp) = fc
    pc_tau(inp) = tc_
    pc_c(inp) = Tc - tc_*pc_h(inp)
  enddo

  ! Halo values of the process faces
  call halo_exchange( fine_halo, T )
  call halo_exchange( fine_halo, pc_fl )
  call halo_exchange( fine_halo, pc_tau )
  call halo_exchange( fine_halo, pc_c )

end subroutine


!***********************************************************************
!
subroutine calc_phase_change
!
!***********************************************************************
!
!  Purpose:
!
!    Solves the enthalpy equation by Newton iterations, updates temperature, liquid fraction and the Darcy sink.
!
!  Discussion:
!
!    One call is one outer iteration (momentum - pressure - this). The convection coefficients, the deferred corrections and
!    the explicit non-orthogonal diffusion terms are evaluated once (pc_prepare) with the frozen velocity field.
!    Then, until the largest change of h is below pc_tolF, or pc_maxit iterations are done:
!
!      - T, fl, tau = dT/dh and c are evaluated from the current h,
!      - the linear system for the new h is assembled (pc_assemble) and solved with the linear solver of the temperature equation.
!
!    Boundary conditions follow the 'temperature' module: inlet/outlet/pressure (convection+diffusion),
!    wall with Dirichlet (bcDFraction(7,ib) = 1) or zero gradient temperature, symmetry and empty are adiabatic.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license.
!
!  Modified:
!
!    27 November 2026
!
!  Reference:
!
!    Swaminathan C.R., Voller V.R., On the enthalpy method, Int. J. Numer. Meth. Heat Fluid Flow 3 (1993) 233-244.
!
  use variables, only: T
  use sparse_matrix, only: su
  use linear_solvers
  use temperature, only: lSolverT, maxiterT, tolAbsT, tolRelT

  implicit none
!
! Local variables
!
  integer :: inp, kit
  real(dp) :: Lc, fimin, fimax

  Lc = pc_L / pc_cp

  call pc_prepare

  pc_nsub = 0

  do kit=1,pc_maxit

    pc_nsub = kit

    ! T, fl, tau, c from the current iterate of the enthalpy
    call pc_state_cells
    call updateBoundary( T )

    ! Conductivity is lagged. After a few iterations the update is damped with a geometrically decreasing factor, which
    ! removes the cycles which appear when the conductivities of the phases differ (the heat flux in a cell which melts depends 
    ! on its liquid fraction). The conductivity is then frozen and the iteration on h converges for it. 
    if( kit <= 3 ) then
      pc_flk(1:numCells) = pc_fl(1:numCells)
    else
      pc_flk(1:numCells) = pc_flk(1:numCells) + 0.5_dp**(kit-3)*( pc_fl(1:numCells) - pc_flk(1:numCells) )
    endif
    call halo_exchange( fine_halo, pc_flk )

    call pc_assemble

    pc_hk = pc_h(1:numCells)

    call csrsolve(lSolverT, pc_h, su, resor(7), maxiterT, tolAbsT, tolRelT, 'Enth')

    pc_dhmax = 0.0_dp
    do inp=1,numCells
      pc_dhmax = max( pc_dhmax, abs( pc_h(inp) - pc_hk(inp) ) )
    enddo
    pc_dhmax = par_max( pc_dhmax ) / max( Lc, 1.0_dp )

    call halo_exchange( fine_halo, pc_h )

    if( pc_dhmax < pc_tolF ) exit

  enddo

  ! Converged fields
  call pc_state_cells
  call updateBoundary( T )
  call pc_wall_temperature
  call pc_boundary_fraction
  call pc_update_sink

  fimin = par_min( minval( T(1:numCells) ) )
  fimax = par_max( maxval( T(1:numCells) ) )

  write(6,'(2x,es11.4,a,es11.4,a,f8.5,a,es9.2,a,i0,a)') fimin,' <= Temperature <= ',fimax, &
        ',  melt fraction = ', pc_melt_fraction(), ',  d(h) = ', pc_dhmax, ' in ', pc_nsub, ' Newton iterations'

end subroutine


!***********************************************************************
!
subroutine pc_prepare
!
!***********************************************************************
!
!  Purpose:
!
!    Coefficients which do not change during the Newton iterations: for every face the upwind convection coefficients and the
!    deferred high order correction of the convection of h, and the explicit (non-orthogonal) part of the diffusion of T for unit
!    diffusivity. The gradients of h and T are those of the current iterate.
!
  use variables, only: T, dTdxi, flmass
  use gradients, only: grad
  use scalar_fluxes, only: facefluxsc
  use temperature, only: gdsT, cSchemeT

  implicit none
!
! Local variables
!
  integer :: i, ib, iface, ijp, ijn, ibf
  real(dp) :: gam, cap, can, suadd

  gam = gdsT

  call pc_state_cells
  call updateBoundary( T )
  call pc_wall_temperature
  call pc_boundary_enthalpy

  call halo_exchange( fine_halo, pc_h )

  call grad(T,dTdxi)
  call grad(pc_h,pc_dhdxi)

!
! > Inner faces
!
  do i=1,numInnerFaces

    ijp = owner(i)
    ijn = neighbour(i)

    ! Convection of the enthalpy, no diffusion
    call facefluxsc( i, ijp, ijn, &
                     xf(i), yf(i), zf(i), &
                     arx(i), ary(i), arz(i), &
                     flmass(i), facint(i), gam, cSchemeT, &
                     pc_h, pc_dhdxi, 0.0_dp, cap, can, suadd )

    pc_cn(i)  = can
    pc_cpn(i) = cap
    pc_sc(i)  = suadd

    ! Diffusion of the temperature, unit diffusivity, no convection
    call facefluxsc( i, ijp, ijn, &
                     xf(i), yf(i), zf(i), &
                     arx(i), ary(i), arz(i), &
                     0.0_dp, facint(i), gam, cSchemeT, &
                     T, dTdxi, 1.0_dp, cap, can, suadd )

    pc_sd(i) = suadd

  enddo

!
! > Process faces (parallel run): the neighbour is a halo cell
!
  do ib=1,numBoundaries

    if ( bctype(ib) /= 'process' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i

      call facefluxsc( iface, ijp, ijn, &
                       xf(iface), yf(iface), zf(iface), &
                       arx(iface), ary(iface), arz(iface), &
                       flmass(iface), facint(iface), gam, cSchemeT, &
                       pc_h, pc_dhdxi, 0.0_dp, cap, can, suadd )

      pc_cn(iface)  = can
      pc_cpn(iface) = cap
      pc_sc(iface)  = suadd

      call facefluxsc( iface, ijp, ijn, &
                       xf(iface), yf(iface), zf(iface), &
                       arx(iface), ary(iface), arz(iface), &
                       0.0_dp, facint(iface), gam, cSchemeT, &
                       T, dTdxi, 1.0_dp, cap, can, suadd )

      pc_sd(iface) = suadd

    enddo

  enddo

!
! > Boundary faces with convection and diffusion
!
  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' .or. bctype(ib) == 'outlet' .or. bctype(ib) == 'pressure' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ibf = iface - numInnerFaces

        call facefluxsc( ijp, &
                         xf(iface), yf(iface), zf(iface), &
                         arx(iface), ary(iface), arz(iface), &
                         flmass(iface), &
                         pc_dhdxi, 0.0_dp, cap, can, suadd )

        pc_bce(ibf) = can

        call facefluxsc( ijp, &
                         xf(iface), yf(iface), zf(iface), &
                         arx(iface), ary(iface), arz(iface), &
                         0.0_dp, &
                         dTdxi, 1.0_dp, cap, can, suadd )

        pc_bD(ibf)  = -can
        pc_bsd(ibf) = suadd

      enddo

    endif

  enddo

end subroutine


!***********************************************************************
!
subroutine pc_assemble
!
!***********************************************************************
!
!  Purpose:
!
!    Matrix and the right hand side of the linearized enthalpy equation, see the module header.
!
!  Discussion:
!
!    The diagonal is accumulated explicitly (not as the negative sum of the off-diagonal coefficients), because the diffusion terms
!    have tau_P on the diagonal and tau_N off the diagonal. Face conductivity is the harmonic mean of the conductivities of
!    the mixture in the two cells. Note that the wall counter iWall must count all wall faces,
!    the same as in the geometry module, because srdw is indexed with it.
!
  use variables, only: T, den, To, Too
  use sparse_matrix

  implicit none
!
! Local variables
!
  integer :: i, k, inp, ijp, ijn, ijb, ib, iface, iWall, ibf
  real(dp) :: Lc, apotime, ho, hoo
  real(dp) :: dcf, de, kp, kn, kf, expl

  Lc = pc_L / pc_cp

  a  = 0.0_dp
  su = 0.0_dp

!
! > Unsteady term
!
  do inp=1,numCells

    apotime = den(inp)*vol(inp)/timestep

    ho = To(inp) + Lc*pc_flo(inp)

    if( bdf .or. itime == itimes ) then

      ! BDF1. Also the first time step of BDF2, because Too is not initialized at that moment.

      su(inp) = apotime*ho
      a(diag(inp)) = apotime

    else

      hoo = Too(inp) + Lc*pc_floo(inp)
      su(inp) = apotime*( 2*ho - 0.5_dp*hoo )
      a(diag(inp)) = 1.5_dp*apotime

    endif

  enddo

!
! > Inner faces
!
  do i=1,numInnerFaces

    ijp = owner(i)
    ijn = neighbour(i)

    kp = pc_ks + (pc_kl-pc_ks)*pc_flk(ijp)
    kn = pc_ks + (pc_kl-pc_ks)*pc_flk(ijn)
    kf = 1.0_dp / ( (1.0_dp-facint(i))/kp + facint(i)/kn )

    dcf = kf / pc_cp
    de = dcf * Df(i)

    ! Explicit parts: deferred convection, non-orthogonal diffusion
    expl = pc_sc(i) + dcf*pc_sd(i)

    ! (icell,jcell) matrix element:
    k = icell_jcell_csr_index(i)
    a(k) = pc_cn(i) - de*pc_tau(ijn)

    ! (jcell,icell) matrix element:
    k = jcell_icell_csr_index(i)
    a(k) = pc_cpn(i) - de*pc_tau(ijp)

    ! Main diagonal: upwind convection (non-conservative form of the code) and Newton linearized diffusion
    k = diag(ijp)
    a(k) = a(k) - pc_cn(i) + de*pc_tau(ijp)

    k = diag(ijn)
    a(k) = a(k) - pc_cpn(i) + de*pc_tau(ijn)

    su(ijp) = su(ijp) - de*( pc_c(ijp) - pc_c(ijn) ) + expl
    su(ijn) = su(ijn) - de*( pc_c(ijn) - pc_c(ijp) ) - expl

  enddo

!
! > Process faces (parallel run): only the row of the owner cell, the other side is assembled by the neighbour process
!
  do ib=1,numBoundaries

    if ( bctype(ib) /= 'process' ) cycle

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijp = owner(iface)
      ijn = iBndValueStart(ib) + i

      kp = pc_ks + (pc_kl-pc_ks)*pc_flk(ijp)
      kn = pc_ks + (pc_kl-pc_ks)*pc_flk(ijn)
      kf = 1.0_dp / ( (1.0_dp-facint(iface))/kp + facint(iface)/kn )

      dcf = kf / pc_cp
      de = dcf * Df(iface)

      a( kpro(iface-numInnerFaces) ) = pc_cn(iface) - de*pc_tau(ijn)

      k = diag(ijp)
      a(k) = a(k) - pc_cn(iface) + de*pc_tau(ijp)

      su(ijp) = su(ijp) - de*( pc_c(ijp) - pc_c(ijn) ) + pc_sc(iface) + dcf*pc_sd(iface)

    enddo

  enddo

!
! > Boundary conditions
!
  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' .or. &
         bctype(ib) == 'outlet' .or. &
         bctype(ib) == 'pressure' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        ibf = iface - numInnerFaces

        dcf = ( pc_ks + (pc_kl-pc_ks)*pc_flk(ijp) ) / pc_cp
        de = dcf * pc_bD(ibf)

        ! Convection of h: upwind, boundary value of h is known
        k = diag(ijp)
        a(k) = a(k) - pc_bce(ibf)
        su(ijp) = su(ijp) - pc_bce(ibf)*pc_h(ijb)

        ! Diffusion of T = c + tau h: de ( T_P - T_b )
        a(k) = a(k) + de*pc_tau(ijp)
        su(ijp) = su(ijp) + de*( T(ijb) - pc_c(ijp) ) + dcf*pc_bsd(ibf)

      enddo

    elseif ( bctype(ib) == 'wall' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        ! Isothermal wall: Dirichlet on temperature. Adiabatic wall: nothing to add.
        if( bcDFraction(7,ib) == 1.0_dp ) then

          de = ( pc_ks + (pc_kl-pc_ks)*pc_flk(ijp) ) / pc_cp * srdw(iWall)

          k = diag(ijp)
          a(k) = a(k) + de*pc_tau(ijp)
          su(ijp) = su(ijp) + de*( T(ijb) - pc_c(ijp) )

        endif

      enddo

    endif

  enddo ! Boundary conditions loop

end subroutine


!***********************************************************************
!
subroutine pc_wall_temperature
!
!***********************************************************************
!
!  Purpose:
!
!    Temperature at the adiabatic wall boundary faces (zero gradient).
!
  use variables, only: T

  implicit none

  integer :: ib, i, iface, ijb

  do ib=1,numBoundaries

    if( bctype(ib) == 'wall' .and. bcDFraction(7,ib) /= 1.0_dp ) then

      do i=1,nfaces(ib)
        iface = startFace(ib) + i
        ijb = iBndValueStart(ib) + i
        T(ijb) = T(owner(iface))
      enddo

    endif

  enddo

end subroutine


!***********************************************************************
!
subroutine pc_boundary_enthalpy
!
!***********************************************************************
!
!  Purpose:
!
!    Enthalpy at boundary faces: h = T + Lc fl(T) for faces with given temperature (inlet, isothermal wall),
!    zero gradient for the others.
!
  use variables, only: T

  implicit none

  integer :: ib, i, iface, ijb
  logical :: given

  do ib=1,numBoundaries

    if( bctype(ib) == 'process' ) cycle

    given = bctype(ib) == 'inlet' .or. ( bctype(ib) == 'wall' .and. bcDFraction(7,ib) == 1.0_dp )

    do i=1,nfaces(ib)

      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i

      if( given ) then
        pc_h(ijb) = T(ijb) + pc_L/pc_cp*pc_liquid_fraction( T(ijb) )
      else
        pc_h(ijb) = pc_h(owner(iface))
      endif

    enddo

  enddo

end subroutine


!***********************************************************************
!
subroutine pc_update_sink
!
!***********************************************************************
!
!  Purpose:
!
!    Coefficient of the Darcy sink, S = - Cd U with Cd = C (1 - fl)^2 / ( fl^3 + eps ). Used by the velocity module.
!
  implicit none

  integer :: inp

  do inp=1,numCells
    pc_Cd(inp) = pc_Amush * ( 1.0_dp - pc_fl(inp) )**2 / ( pc_fl(inp)**3 + pc_eps )
  enddo

end subroutine


!***********************************************************************
!
subroutine pc_boundary_fraction
!
!***********************************************************************
!
!  Purpose:
!
!    Liquid fraction at boundary faces, zero gradient (needed for output).
!
  implicit none

  integer :: ib, i, iface, ijb

  do ib=1,numBoundaries
    if( bctype(ib) == 'process' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      pc_fl(ijb) = pc_fl(owner(iface))
    enddo
  enddo

end subroutine


!***********************************************************************
!
function pc_melt_fraction() result( fm )
!
!***********************************************************************
!
!  Purpose:
!
!    Volume fraction of the liquid in the domain.
!
  implicit none

  real(dp) :: fm

  fm = par_sum( sum( pc_fl(1:numCells)*vol(1:numCells) ) ) / par_sum( sum( vol(1:numCells) ) )

end function


!***********************************************************************
!
function pc_total_enthalpy() result( E )
!
!***********************************************************************
!
!  Purpose:
!
!    Total enthalpy of the domain [J], sum( rho V ( cp T + L fl ) ). Only its changes are meaningful.
!
  use variables, only: T, den

  implicit none

  real(dp) :: E
  integer :: inp

  E = 0.0_dp
  do inp=1,numCells
    E = E + den(inp)*vol(inp)*( pc_cp*T(inp) + pc_L*pc_fl(inp) )
  enddo
  E = par_sum( E )

end function


!***********************************************************************
!
subroutine pc_monitor
!
!***********************************************************************
!
!  Purpose:
!
!    Writes one line of the file phasechange_history.dat at the end of the time step:
!
!      time, time step, melt fraction (volume), volume of liquid, min and max T, max |U|,
!      heat flow through isothermal walls (into the domain) Qwall, E - E0, Ewall = integral of Qwall dt,
!      imbalance = ( E - E0 - Ewall ) / max( |E - E0|, |Ewall| ), the last change of h and the number of Newton iterations.
!
!    The energy balance is complete only when there is no flow through inlet/outlet/pressure boundaries.
!
  use variables, only: T, u, v, w

  implicit none
!
! Local variables
!
  integer :: ib, i, iface, ijp, ijb, iWall
  real(dp) :: Qwall, E, kp, scal, umax, imb, Vliq, Tmn, Tmx, fmelt

  if( .not. phaseChange ) return

  ! Heat entering through isothermal walls, k (Tb-Tp) A/dn, positive into the domain
  Qwall = 0.0_dp
  iWall = 0

  do ib=1,numBoundaries

    if( bctype(ib) == 'wall' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        if( bcDFraction(7,ib) == 1.0_dp ) then
          kp = pc_ks + (pc_kl-pc_ks)*pc_flk(ijp)
          Qwall = Qwall + kp*srdw(iWall)*( T(ijb) - T(ijp) )
        endif

      enddo

    endif

  enddo

  Qwall = par_sum( Qwall )

  ! Heat which entered in this time step, consistent with the time discretization of the enthalpy equation:
  ! BDF1: E^n - E^(n-1) = Q dt; BDF2: E^n - E^(n-1) = ( E^(n-1) - E^(n-2) )/3 + 2/3 Q dt.
  if( bdf .or. itime == itimes ) then
    pc_dEw = Qwall*timestep
  else
    pc_dEw = pc_dEw/3.0_dp + 2.0_dp/3.0_dp*Qwall*timestep
  endif
  pc_Eacc = pc_Eacc + pc_dEw

  E = pc_total_enthalpy() - pc_E0

  scal = max( abs(E), abs(pc_Eacc), small )
  imb = ( E - pc_Eacc ) / scal

  umax = sqrt( par_max( maxval( u(1:numCells)**2 + v(1:numCells)**2 + w(1:numCells)**2 ) ) )

  Vliq = par_sum( sum( pc_fl(1:numCells)*vol(1:numCells) ) )
  Tmn = par_min( minval(T(1:numCells)) )
  Tmx = par_max( maxval(T(1:numCells)) )
  fmelt = pc_melt_fraction()

  if( myid /= 0 ) return

  write(pc_unit,'(es14.6,i8,2es14.6,3es14.6,es14.6,3es14.6,es12.3,i5)') &
        time, itime, fmelt, Vliq, &
        Tmn, Tmx, umax, Qwall, E, pc_Eacc, imb, pc_dhmax, pc_nsub

  flush( pc_unit )

end subroutine


!***********************************************************************
!
subroutine pc_write_restart
!
!***********************************************************************
!
!  Purpose:
!
!    Writes the liquid fraction and the energy accounting to the file phasechange.restart.
!
  implicit none

  integer :: iu

  if( .not. phaseChange ) return

  open( newunit=iu, file='phasechange.restart', form='unformatted', access='stream', status='replace' )
  write(iu) pc_fl(1:numCells), pc_E0, pc_Eacc
  close(iu)

end subroutine


!***********************************************************************
!
subroutine pc_read_restart
!
!***********************************************************************
!
!  Purpose:
!
!    Reads the file phasechange.restart. Without it the liquid fraction is evaluated from the temperature.
!
  use variables, only: T

  implicit none

  integer :: iu, inp
  logical :: ex

  inquire( file='phasechange.restart', exist=ex )

  if( ex ) then

    open( newunit=iu, file='phasechange.restart', form='unformatted', access='stream', status='old' )
    read(iu) pc_fl(1:numCells), pc_E0, pc_Eacc
    close(iu)

  else

    write(6,'(a)') ' *** Phase change: lread = T but phasechange.restart does not exist, fl is evaluated from T.'

    do inp=1,numCells
      pc_fl(inp) = pc_liquid_fraction( T(inp) )
    enddo
    pc_E0 = pc_total_enthalpy()
    pc_Eacc = 0.0_dp

  endif

  call pc_boundary_fraction

end subroutine


end module phase_change
