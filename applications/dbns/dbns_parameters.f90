module dbns_parameters
!
! Purpose:
!   Parameters of the density-based Navier-Stokes solver 'dbns': gas properties, numerical schemes,
!   time integration and output control. All of them are read from the namelist 'dbns_input'
!   (see read_dbns_input below and examples/dbns/QUICK_REFERENCE.md for the full list).
!
! Description:
!   The solver works with a perfect gas: p = den*Rgas*T, e = p/((gamma-1)*den).
!   Indices of the conservative (con) and primitive (prim) state vectors are defined here as well:
!     con  = [ den, den*u, den*v, den*w, den*E ]
!     prim = [ den, u,     v,     w,     p     ]
!
use types
use parameters, only: mesh_format

implicit none

!
! > State vector layout
!
integer, parameter :: nvar = 5

integer, parameter :: ieq_den = 1   ! continuity          | density
integer, parameter :: ieq_mx  = 2   ! x-momentum          | u
integer, parameter :: ieq_my  = 3   ! y-momentum          | v
integer, parameter :: ieq_mz  = 4   ! z-momentum          | w
integer, parameter :: ieq_en  = 5   ! total energy den*E  | p

!
! > Gas properties (defaults: air)
!
real(dp) :: gamma = 1.4_dp          ! Ratio of specific heats
real(dp) :: Rgas  = 287.058_dp      ! Specific gas constant [J/(kg K)]
real(dp) :: Prandtl = 0.72_dp       ! Prandtl number (heat conduction k = mu*cp/Pr)

! Viscosity
logical  :: viscous = .false.       ! Euler (F) or Navier-Stokes (T)
character(len=12) :: viscosity_law = 'constant'  ! 'constant' or 'sutherland'
real(dp) :: mu_ref  = 1.716e-5_dp   ! constant viscosity, or Sutherland reference viscosity
real(dp) :: T_ref   = 273.15_dp     ! Sutherland reference temperature
real(dp) :: S_suth  = 110.4_dp      ! Sutherland constant

!
! > Spatial discretization
!
character(len=12) :: flux_scheme = 'hllc'            ! 'roe', 'hllc', 'ausm+', 'rusanov'
real(dp) :: entropy_fix = 0.1_dp                     ! Harten entropy fix for Roe, fraction of (|un|+c)
character(len=12) :: reconstruction = 'linear'       ! 'linear' (2nd order, MUSCL) or 'constant' (1st order)
character(len=20) :: gradient_scheme = 'gauss'       ! 'gauss', 'lsq', 'wlsq' (fC gradients module)
character(len=20) :: slope_limiter = 'Venkatakrishnan'  ! fC limiters: 'Barth-Jespersen', 'Venkatakrishnan', 'R3', 'multidimensional', 'none'

!
! > Time integration
!
character(len=12) :: time_scheme = 'rk3'   ! 'euler', 'rk2', 'rk3' (SSP, Shu-Osher), 'rk4'
real(dp) :: cfl = 0.5_dp                   ! Courant number for the adaptive global time step
real(dp) :: dt_fixed = 0.0_dp              ! >0: fixed time step instead of CFL-based one
real(dp) :: t_end = 1.0_dp                 ! End time
integer  :: max_steps = 1000000            ! Maximum number of time steps

!
! > Output
!
character(len=70) :: title = 'dbns'
integer  :: monitor_interval = 10          ! Write a line to the monitor file every N steps
integer  :: write_interval = 0             ! >0: write VTU every N steps
real(dp) :: write_times(50) = -1.0_dp      ! List of times at which VTU files are written (time step is clipped to hit them)
integer  :: nwrite_times = 0               ! Number of valid entries in write_times (computed)

! Sampling of boundary-patch data (face centre, den, u, v, w, p) to text files 'sample_<patch>.dat'
character(len=30) :: sample_patches(10) = ' '
integer  :: sample_interval = 0            ! Sample every N steps (0 = off)

! Derived
real(dp) :: cp_gas, cv_gas                 ! Specific heats

character(len=40) :: input_file = 'dbns.nml'

namelist /dbns_input/ title, mesh_format, &
                      gamma, Rgas, Prandtl, viscous, viscosity_law, mu_ref, T_ref, S_suth, &
                      flux_scheme, entropy_fix, reconstruction, gradient_scheme, slope_limiter, &
                      time_scheme, cfl, dt_fixed, t_end, max_steps, &
                      monitor_interval, write_interval, write_times, &
                      sample_patches, sample_interval

contains


subroutine read_dbns_input
!
! Reads namelist 'dbns_input' from the file whose name is given as the first command line argument
! (default 'dbns.nml') and checks the options.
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
    write(*,'(a)') '  dbns: cannot open input file '//trim(input_file)
    stop
  endif

  read( input_unit, nml=dbns_input, iostat=ios, iomsg=msg )
  if ( ios /= 0 ) then
    write(*,'(a)') '  dbns: error reading namelist dbns_input: '//trim(msg)
    stop
  endif
  close( input_unit )

  cv_gas = Rgas / (gamma - 1.0_dp)
  cp_gas = gamma * cv_gas

  ! Valid output times are the leading positive entries of write_times, sorted ascending.
  nwrite_times = 0
  do i = 1, size(write_times)
    if ( write_times(i) <= 0.0_dp ) exit
    nwrite_times = i
  enddo

  select case ( flux_scheme )
    case ( 'roe', 'hllc', 'ausm+', 'rusanov' )
    case default
      write(*,'(a)') "  dbns: unknown flux_scheme '"//trim(flux_scheme)//"' (roe, hllc, ausm+, rusanov)"
      stop
  end select

  select case ( time_scheme )
    case ( 'euler', 'rk2', 'rk3', 'rk4' )
    case default
      write(*,'(a)') "  dbns: unknown time_scheme '"//trim(time_scheme)//"' (euler, rk2, rk3, rk4)"
      stop
  end select

  select case ( gradient_scheme )
    case ( 'gauss', 'lsq', 'wlsq' )
    case default
      write(*,'(a)') "  dbns: unknown gradient_scheme '"//trim(gradient_scheme)//"' (gauss, lsq, wlsq)"
      stop
  end select

  select case ( reconstruction )
    case ( 'linear', 'constant' )
    case default
      write(*,'(a)') "  dbns: unknown reconstruction '"//trim(reconstruction)//"' (linear, constant)"
      stop
  end select

  write(*,'(a)') ' '
  write(*,'(a)') '  dbns input ('//trim(input_file)//'):'
  write(*,'(4x,a,a)')      'title           = ', trim(title)
  write(*,'(4x,a,a)')      'flux_scheme     = ', trim(flux_scheme)
  write(*,'(4x,a,a)')      'reconstruction  = ', trim(reconstruction)
  write(*,'(4x,a,a)')      'gradient_scheme = ', trim(gradient_scheme)
  write(*,'(4x,a,a)')      'slope_limiter   = ', trim(slope_limiter)
  write(*,'(4x,a,a)')      'time_scheme     = ', trim(time_scheme)
  write(*,'(4x,a,f8.4)')   'cfl             = ', cfl
  write(*,'(4x,a,es12.5)') 't_end           = ', t_end
  write(*,'(4x,a,2f10.4)') 'gamma, Rgas     = ', gamma, Rgas
  write(*,'(4x,a,l2)')     'viscous         = ', viscous
  write(*,'(a)') ' '

end subroutine

end module dbns_parameters
