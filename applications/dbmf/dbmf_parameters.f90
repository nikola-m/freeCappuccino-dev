module dbmf_parameters
!
! Purpose:
!   Parameters of the density-based multifluid solver 'dbmf': the two fluids and their equations of state,
!   numerical schemes, time integration and output control. All of them are read from the namelist 'dbmf_input'
!   (see read_dbmf_input below and examples/dbmf/QUICK-REFERENCE.md for the full list).
!
! Description:
!   Two compressible fluids (stiffened gas or perfect gas) separated by a diffuse interface, the five-equation
!   model of Allaire, Clerc & Kokh (2002) in the quasi-conservative form of Abgrall (1996) / Johnsen & Colonius (2006):
!
!     d(den)/dt   + div(den U)              = 0
!     d(den U)/dt + div(den U U + p I)      = div(tau)
!     d(den E)/dt + div((den E + p) U)      = div(tau.U + k grad T)
!     d(den Y)/dt + div(den Y U)            = 0                   Y   mass fraction of fluid 1
!     d(alpha)/dt + div(alpha U) - alpha div U = 0                alpha volume fraction of fluid 1
!
!   with the mixture stiffened-gas equation of state  den e = Gamma(alpha) p + Pi(alpha),
!     Gamma = alpha/(g1-1) + (1-alpha)/(g2-1),  Pi = alpha g1 pinf1/(g1-1) + (1-alpha) g2 pinf2/(g2-1).
!   The state vectors are
!     con  = [ den, den*u, den*v, den*w, den*E, den*Y, alpha ]
!     prim = [ den, u,     v,     w,     p,     Y,     alpha ]
!   Fluid 1 is the "bubble" gas (default helium), fluid 2 the ambient gas (default air).
!
use types
use parameters, only: mesh_format

implicit none

!
! > State vector layout
!
integer, parameter :: nvar = 7

integer, parameter :: ieq_den = 1   ! continuity            | density
integer, parameter :: ieq_mx  = 2   ! x-momentum            | u
integer, parameter :: ieq_my  = 3   ! y-momentum            | v
integer, parameter :: ieq_mz  = 4   ! z-momentum            | w
integer, parameter :: ieq_en  = 5   ! total energy den*E    | p
integer, parameter :: ieq_Y   = 6   ! den*Y (mass of fluid 1) | Y
integer, parameter :: ieq_al  = 7   ! alpha (volume fraction of fluid 1), the same in con and prim

!
! > Fluid 1 (bubble gas, default helium) and fluid 2 (ambient gas, default air)
!   gamma, pinf: stiffened-gas parameters (pinf = 0: perfect gas), Rgas: gas constant [J/(kg K)]
!   (used for the temperature), molar mass [kg/mol], Sutherland viscosity law and Prandtl number (transport).
!
real(dp) :: gamma1 = 1.6667_dp, pinf1 = 0.0_dp, Rgas1 = 2077.1_dp, molmass1 = 0.004003_dp
real(dp) :: gamma2 = 1.4_dp,    pinf2 = 0.0_dp, Rgas2 = 287.058_dp, molmass2 = 0.02897_dp

! Viscosity: viscous = F - Euler equations; T - Navier-Stokes with the transport model below
logical  :: viscous = .false.
character(len=12) :: viscosity_law = 'wilke'   ! 'wilke' : Sutherland for each gas + Wilke mixing rule (viscosity, conductivity)
                                               ! 'constant' : mu_const and Prandtl_const for the mixture
real(dp) :: mu_const = 1.8e-5_dp               ! viscosity for viscosity_law = 'constant'
real(dp) :: Prandtl_const = 0.72_dp
real(dp) :: mu_ref1 = 1.963e-5_dp, T_ref1 = 273.15_dp, S_suth1 = 79.4_dp,  Prandtl1 = 0.67_dp   ! helium
real(dp) :: mu_ref2 = 1.716e-5_dp, T_ref2 = 273.15_dp, S_suth2 = 110.4_dp, Prandtl2 = 0.72_dp   ! air

!
! > Spatial discretization
!
character(len=12) :: flux_scheme = 'hllc'            ! 'hllc' or 'rusanov'
character(len=12) :: reconstruction = 'linear'       ! 'linear' (2nd order, MUSCL, primitive variables) or 'constant' (1st order)
character(len=20) :: gradient_scheme = 'gauss'       ! 'gauss', 'lsq', 'wlsq' (fC gradients module)
character(len=20) :: slope_limiter = 'Venkatakrishnan'  ! face-based fC limiters: 'Barth-Jespersen', 'Venkatakrishnan', 'Michalak', 'none'
real(dp) :: venkat_K = 0.01_dp                           ! Venkatakrishnan eps^2 = K^3 (vol/vol_tot) range^2
logical  :: limiter_ghosts = .true.                       ! ghost-cell values enter the limiter bounds
character(len=12) :: interface_sharpening = 'none'   ! 'none' or 'thinc' (face-wise THINC reconstruction of alpha)
real(dp) :: thinc_beta = 1.6_dp                           ! THINC steepness (1.1 smooth ... 2.0 sharp)
real(dp) :: thinc_eps  = 1.0e-4_dp                        ! THINC is applied to cells with eps < alpha < 1-eps
real(dp) :: alpha_tol  = 1.0e-3_dp                        ! alpha is kept in [-alpha_tol, 1+alpha_tol] (see dbmf_time:enforce_bounds)

!
! > Time integration (explicit)
!
character(len=12) :: time_scheme = 'rk3'   ! 'euler', 'rk2', 'rk3' (SSP, Shu-Osher), 'rk4'
real(dp) :: cfl = 0.4_dp                   ! Courant number for the adaptive global time step
real(dp) :: dt_fixed = 0.0_dp              ! >0: fixed time step instead of CFL-based one
real(dp) :: t_end = 1.0_dp                 ! End time
integer  :: max_steps = 10000000           ! Maximum number of time steps

! Restart
logical  :: restart = .false.              ! start from restart_file
character(len=80) :: restart_file = 'restart_dbmf'   ! written together with every solution output

!
! > Output
!
character(len=70) :: title = 'dbmf'
integer  :: monitor_interval = 10          ! Write a line to the monitor file every N steps
integer  :: write_interval = 0             ! >0: write VTU every N steps
real(dp) :: write_times(200) = -1.0_dp     ! List of times at which VTU files are written (time step is clipped to hit them)
integer  :: nwrite_times = 0               ! Number of valid entries in write_times (computed)
real(dp) :: write_dt = 0.0_dp              ! >0: additionally write at t = write_dt, 2 write_dt, ... (when write_times is empty)

! Sampling of boundary-patch data (face centre, den, u, v, w, p, Y, alpha) to text files 'sample_<patch>.dat'
character(len=30) :: sample_patches(10) = ' '
integer  :: sample_interval = 0            ! Sample every N steps (0 = off)

! Derived: stiffened-gas coefficients of the two fluids
real(dp) :: Gam1, Gam2, Pi1, Pi2           ! 1/(g-1) and g pinf/(g-1)
real(dp) :: cp1, cp2                       ! specific heats at constant pressure (T-independent)

character(len=40) :: input_file = 'dbmf.nml'

namelist /dbmf_input/ title, mesh_format, &
                      gamma1, pinf1, Rgas1, molmass1, gamma2, pinf2, Rgas2, molmass2, &
                      viscous, viscosity_law, mu_const, Prandtl_const, &
                      mu_ref1, T_ref1, S_suth1, Prandtl1, mu_ref2, T_ref2, S_suth2, Prandtl2, &
                      flux_scheme, reconstruction, gradient_scheme, slope_limiter, venkat_K, limiter_ghosts, &
                      interface_sharpening, thinc_beta, thinc_eps, alpha_tol, &
                      time_scheme, cfl, dt_fixed, t_end, max_steps, restart, restart_file, &
                      monitor_interval, write_interval, write_times, write_dt, &
                      sample_patches, sample_interval

contains


subroutine read_dbmf_input
!
! Reads namelist 'dbmf_input' from the file whose name is given as the first command line argument
! (default 'dbmf.nml') and checks the options.
!
  use utils, only: get_unit

  implicit none

  integer :: input_unit, ios, i
  character(len=200) :: msg

  if ( command_argument_count() > 0 ) call get_command_argument(1, input_file)

  mesh_format = 'nativeMesh'

  call get_unit( input_unit )
  open( unit=input_unit, file=trim(input_file), status='old', action='read', iostat=ios )
  if ( ios /= 0 ) then
    write(*,'(a)') '  dbmf: cannot open input file '//trim(input_file)
    stop
  endif

  read( input_unit, nml=dbmf_input, iostat=ios, iomsg=msg )
  if ( ios /= 0 ) then
    write(*,'(a)') '  dbmf: error reading namelist dbmf_input: '//trim(msg)
    stop
  endif
  close( input_unit )

  if ( gamma1 <= 1.0_dp .or. gamma2 <= 1.0_dp ) then
    write(*,'(a)') '  dbmf: gamma1 and gamma2 must be larger than 1'
    stop
  endif

  Gam1 = 1.0_dp/(gamma1-1.0_dp)
  Gam2 = 1.0_dp/(gamma2-1.0_dp)
  Pi1  = gamma1*pinf1*Gam1
  Pi2  = gamma2*pinf2*Gam2
  cp1  = gamma1*Rgas1*Gam1
  cp2  = gamma2*Rgas2*Gam2

  ! Valid output times are the leading positive entries of write_times, sorted ascending.
  nwrite_times = 0
  do i = 1, size(write_times)
    if ( write_times(i) <= 0.0_dp ) exit
    nwrite_times = i
  enddo
  if ( nwrite_times == 0 .and. write_dt > 0.0_dp ) then
    nwrite_times = min( size(write_times), int( t_end/write_dt + 1.0e-9_dp ) )
    do i = 1, nwrite_times
      write_times(i) = i*write_dt
    enddo
  endif

  select case ( flux_scheme )
    case ( 'hllc', 'rusanov' )
    case default
      write(*,'(a)') "  dbmf: unknown flux_scheme '"//trim(flux_scheme)//"' (hllc, rusanov)"
      stop
  end select

  select case ( time_scheme )
    case ( 'euler', 'rk2', 'rk3', 'rk4' )
    case default
      write(*,'(a)') "  dbmf: unknown time_scheme '"//trim(time_scheme)//"' (euler, rk2, rk3, rk4)"
      stop
  end select

  select case ( viscosity_law )
    case ( 'wilke', 'constant' )
    case default
      write(*,'(a)') "  dbmf: unknown viscosity_law '"//trim(viscosity_law)//"' (wilke, constant)"
      stop
  end select

  select case ( gradient_scheme )
    case ( 'gauss', 'lsq', 'wlsq' )
    case default
      write(*,'(a)') "  dbmf: unknown gradient_scheme '"//trim(gradient_scheme)//"' (gauss, lsq, wlsq)"
      stop
  end select

  select case ( slope_limiter )
    case ( 'Barth-Jespersen', 'Venkatakrishnan', 'Michalak', 'none' )
    case default
      write(*,'(a)') "  dbmf: unknown slope_limiter '"//trim(slope_limiter)//"' (Barth-Jespersen, Venkatakrishnan, Michalak, none)"
      stop
  end select

  select case ( reconstruction )
    case ( 'linear', 'constant' )
    case default
      write(*,'(a)') "  dbmf: unknown reconstruction '"//trim(reconstruction)//"' (linear, constant)"
      stop
  end select

  select case ( interface_sharpening )
    case ( 'none', 'thinc' )
    case default
      write(*,'(a)') "  dbmf: unknown interface_sharpening '"//trim(interface_sharpening)//"' (none, thinc)"
      stop
  end select
  if ( interface_sharpening == 'thinc' .and. reconstruction /= 'linear' ) then
    write(*,'(a)') "  dbmf: interface_sharpening = 'thinc' needs reconstruction = 'linear'"
    stop
  endif

  write(*,'(a)') ' '
  write(*,'(a)') '  dbmf input ('//trim(input_file)//'):'
  write(*,'(4x,a,a)')      'title           = ', trim(title)
  write(*,'(4x,a,2es12.4,a,2es12.4)') 'fluid 1: gamma, pinf = ', gamma1, pinf1, '   R, M = ', Rgas1, molmass1
  write(*,'(4x,a,2es12.4,a,2es12.4)') 'fluid 2: gamma, pinf = ', gamma2, pinf2, '   R, M = ', Rgas2, molmass2
  write(*,'(4x,a,a)')      'flux_scheme     = ', trim(flux_scheme)
  write(*,'(4x,a,a)')      'reconstruction  = ', trim(reconstruction)
  write(*,'(4x,a,a)')      'gradient_scheme = ', trim(gradient_scheme)
  write(*,'(4x,a,a)')      'slope_limiter   = ', trim(slope_limiter)
  write(*,'(4x,a,a)')      'interface_sharp = ', trim(interface_sharpening)
  write(*,'(4x,a,es10.3)') 'alpha_tol       = ', alpha_tol
  write(*,'(4x,a,a)')      'time_scheme     = ', trim(time_scheme)
  write(*,'(4x,a,f8.4)')   'cfl             = ', cfl
  write(*,'(4x,a,es12.5)') 't_end           = ', t_end
  write(*,'(4x,a,l2,a,a)') 'viscous         = ', viscous, '   law = ', trim(viscosity_law)
  if ( restart ) write(*,'(4x,a,a)') 'restart from    = ', trim(restart_file)
  write(*,'(a)') ' '

end subroutine

end module dbmf_parameters
