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
use mpi_module, only: case_dir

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

! Subgrid-scale model (LES): 'none', 'smagorinsky', 'wale', 'sigma', 'vreman'
character(len=12) :: sgs_model = 'none'
real(dp) :: C_sgs = -1.0_dp         ! model constant (<0: model default: Smagorinsky 0.17, WALE 0.325, sigma 1.35, Vreman 0.0681)
real(dp) :: Pr_t = 0.9_dp           ! turbulent Prandtl number (k_t = mu_t cp / Pr_t)

! RANS turbulence model (needs viscous, time_scheme = 'steady' or 'dual'): 'none', 'sst'
character(len=12) :: turbulence_model = 'none'
character(len=12) :: turb_production = 'vorticity'  ! 'vorticity' (SST-V) | 'strain' in the production terms
character(len=12) :: turb_limiter = 'strain'        ! 'strain' (SST-2003) | 'vorticity' in the mu_t limiter
real(dp) :: turb_a1 = 0.31_dp          ! Bradshaw constant of the mu_t limiter (smaller: earlier separation)
real(dp) :: turb_Tu = 2.0e-3_dp        ! free-stream turbulence intensity
real(dp) :: turb_mut_ratio = 0.1_dp    ! free-stream mu_t/mu
real(dp) :: turb_dtau_factor = 5.0_dp  ! pseudo time step of k, omega relative to the mean flow
logical  :: turb_second_order = .false. ! second-order (limited) upwind convection of k, omega
logical  :: write_wall = .true.        ! write vtk/wall_<step>.dat (p, heat flux, shear, y+) with the solution

!
! > Spatial discretization
!
character(len=12) :: flux_scheme = 'hllc'            ! 'roe', 'hllc', 'ausm+', 'ausm+up', 'slau', 'slau2', 'rusanov'
logical  :: lowmach_fix = .false.                    ! Thornber et al. (2008) velocity-jump scaling of the face states
                                                     ! (any flux): correct pressure scaling for M -> 0
real(dp) :: entropy_fix = 0.1_dp                     ! Harten entropy fix for Roe, fraction of (|un|+c)
character(len=12) :: reconstruction = 'linear'       ! 'linear' (2nd order, MUSCL) or 'constant' (1st order)
character(len=20) :: gradient_scheme = 'gauss'       ! 'gauss', 'lsq', 'wlsq' (fC gradients module)
character(len=20) :: slope_limiter = 'Venkatakrishnan'  ! face-based fC limiters: 'Barth-Jespersen', 'Venkatakrishnan', 'Michalak', 'none'
real(dp) :: venkat_K = 0.01_dp                           ! Venkatakrishnan eps^2 = K^3 (vol/vol_tot) range^2
logical :: limiter_ghosts = .true.                       ! ghost-cell values enter the limiter bounds
logical :: limiter_pressure_damping = .false.            ! multiply the limited gradients by sigma^power, sigma = min over
real(dp) :: pressure_damping_power = 3.0_dp              ! the cell faces of min(p_P/p_N, p_N/p_P) (shock sensor of RoeM)

!
! > Time integration
!
character(len=12) :: time_scheme = 'rk3'   ! explicit: 'euler', 'rk2', 'rk3' (SSP, Shu-Osher), 'rk4'
                                           ! implicit in physical time: 'dual' (BDF1/2 + pseudo-time iterations)
                                           ! steady: 'steady' (pseudo-time iterations only, local time step)
real(dp) :: cfl = 0.5_dp                   ! Courant number for the adaptive global time step
real(dp) :: dt_fixed = 0.0_dp              ! >0: fixed time step instead of CFL-based one
real(dp) :: t_end = 1.0_dp                 ! End time
integer  :: max_steps = 1000000            ! Maximum number of time steps (steady: pseudo-time iterations)

! Dual time stepping / pseudo-time iterations (time_scheme = 'dual' or 'steady')
integer  :: bdf_order = 2                  ! 'dual': physical time BDF1 or BDF2 (variable step)
integer  :: inner_iterations = 50          ! 'dual': max pseudo-time iterations per physical step
real(dp) :: inner_tolerance = 1.0e-3_dp    ! 'dual': stop when the residual has dropped by this factor
real(dp) :: pseudo_cfl = 1.5_dp            ! CFL number of the 4-stage pseudo-time scheme
logical  :: positivity_fix = .true.        ! fine grid: a cell whose stage state is not physical keeps its old state
logical  :: local_dtau = .true.            ! local (per cell) pseudo time step
real(dp) :: steady_tolerance = 1.0e-8_dp   ! 'steady': stop when the residual has dropped by this factor

! Low-Mach preconditioning of the pseudo-time derivative (dual/steady only)
logical  :: preconditioning = .false.
real(dp) :: mach_floor = 0.1_dp            ! lower bound of the reference Mach number (about the free-stream Mach);
                                           ! also the cut-off Mach number of 'ausm+up'

! Derived
logical :: has_mut = .false.     ! eddy viscosity present (SGS or RANS)
logical :: turbulent = .false.   ! RANS model active

! Derived (set by dbns_dualtime): velocity scale of the physical time step, L_ref/(pi dt), used as a lower
! bound of the reference velocity of the preconditioner in dual time stepping (unsteady preconditioning,
! Venkateswaran & Merkle 1995): M_r = min(1, max(|u|/c, mach_floor, u_unsteady/c)).
real(dp) :: u_unsteady = 0.0_dp
! Length L_ref of the unsteady bound: < 0 - largest extent of the domain (default), = 0 - no unsteady bound
! (the point-implicit K_eff of the dual-time stages still weakens the preconditioner for small dt), > 0 - given
! length, e.g. the chord of an airfoil in a large far field (with the domain extent, 40 chords, and a
! convective time step the bound switches the preconditioner and the low-Mach scaling of 'ausm+up' off).
real(dp) :: unsteady_lref = -1.0_dp

! Restart
logical  :: restart = .false.              ! start from restart_file
logical  :: restart_reset = .false.        ! restart the solution only: step = 0, t = 0 (e.g. dual time from a steady run)
character(len=80) :: restart_file = 'restart_dbns'   ! written together with every solution output

!
! > Agglomeration multigrid, FAS / FMG-FAS (time_scheme = 'steady' or 'dual'; Lygidakis, Sarakinos & Nikolos 2016)
!
integer  :: mg_levels = 4                  ! number of grid levels incl. the finest (1 = single grid)
character(len=12) :: mg_agglomeration = 'isotropic'    ! 'isotropic' (face count) | 'directional' (strength |S|/d)
integer  :: mg_max_agg = 0                 ! max. fine cells per interior agglomerate (0: 4 in 2D, 8 in 3D)
integer  :: mg_max_agg_bnd = 0             ! max. per boundary agglomerate (0: 2 in 2D, 4 in 3D)
real(dp) :: mg_max_angle = 20.0_dp         ! boundary cells merge only if their boundary normals differ by less [deg]
character(len=1)  :: mg_cycle = 'V'        ! 'V' | 'W'
integer  :: mg_pre = 1                     ! smoothing steps before going to the coarser level (V(pre,post))
integer  :: mg_post = 0                    ! smoothing steps after the coarse-grid correction
character(len=10) :: mg_prolongation = 'distance'   ! 'injection' | 'distance' (|r|^-4 weights, Eq. 20)
logical  :: mg_smooth_correction = .true.  ! volume-weighted averaging of the prolongated correction (Eq. 21)
real(dp) :: mg_correction_factor = 1.0_dp ! relaxation factor of the prolongated coarse-grid correction
real(dp) :: mg_coarse_cfl = -1.0_dp        ! pseudo CFL on the coarse levels (<0: pseudo_cfl)
character(len=5) :: mg_smoother = 'point'  ! 'point' (point-implicit 4-stage) | 'line' (block line-implicit, Mavriplis)
real(dp) :: mg_line_aniso = 8.0_dp         ! cells with max w / min w >= this (w = |S|/d, = AR^2) start a line
integer  :: mg_line_levels = 99            ! the line smoother is used on the first mg_line_levels levels
real(dp) :: mg_line_cfl = 0.4_dp          ! CFL of the line smoother in the weak (off-line) directions; <= 0: pseudo_cfl
logical  :: mg_fmg = .false.               ! FMG-FAS: preliminary FAS stages starting on level mg_fmg_start
integer  :: mg_fmg_start = 3               ! first (coarsest) top level of the FMG preliminary stage
integer  :: mg_fmg_cycles = 100            ! max. FAS cycles per preliminary stage
real(dp) :: mg_fmg_tol = 1.0e-2_dp         ! a preliminary stage ends at this relative residual drop
logical  :: mg_write_levels = .true.       ! write the agglomerate index of each level to the VTU files
logical  :: mg_verbose = .false.           ! print the residual of every level for every cycle (dual time)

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
                      flux_scheme, entropy_fix, reconstruction, gradient_scheme, slope_limiter, venkat_K, limiter_ghosts, &
                      limiter_pressure_damping, pressure_damping_power, &
                      lowmach_fix, sgs_model, C_sgs, Pr_t, &
                      turbulence_model, turb_production, turb_limiter, turb_a1, turb_Tu, turb_mut_ratio, &
                      turb_dtau_factor, turb_second_order, write_wall, positivity_fix, restart_reset, &
                      time_scheme, cfl, dt_fixed, t_end, max_steps, &
                      bdf_order, inner_iterations, inner_tolerance, pseudo_cfl, local_dtau, steady_tolerance, &
                      preconditioning, mach_floor, unsteady_lref, restart, restart_file, &
                      mg_levels, mg_agglomeration, mg_max_agg, mg_max_agg_bnd, mg_max_angle, mg_cycle, mg_pre, mg_post, &
                      mg_prolongation, mg_smooth_correction, mg_correction_factor, mg_coarse_cfl, &
                      mg_smoother, mg_line_aniso, mg_line_cfl, mg_line_levels, &
                      mg_fmg, mg_fmg_start, mg_fmg_cycles, &
                      mg_fmg_tol, mg_write_levels, mg_verbose, &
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
  ! parallel run: the processes work in processorN/, the input file is in the case directory
  if ( input_file(1:1) == '/' ) then
    open( unit=input_unit, file=trim(input_file), status='old', action='read', iostat=ios )
  else
    open( unit=input_unit, file=trim(case_dir)//trim(input_file), status='old', action='read', iostat=ios )
  endif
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
    case ( 'roe', 'hllc', 'ausm+', 'ausm+up', 'slau', 'slau2', 'rusanov' )
    case default
      write(*,'(a)') "  dbns: unknown flux_scheme '"//trim(flux_scheme)//"' (roe, hllc, ausm+, ausm+up, slau, slau2, rusanov)"
      stop
  end select

  select case ( time_scheme )
    case ( 'euler', 'rk2', 'rk3', 'rk4', 'steady' )
    case ( 'dual' )
      if ( dt_fixed <= 0.0_dp ) then
        write(*,'(a)') "  dbns: time_scheme = 'dual' needs the physical time step dt_fixed > 0"
        stop
      endif
    case default
      write(*,'(a)') "  dbns: unknown time_scheme '"//trim(time_scheme)//"' (euler, rk2, rk3, rk4, dual, steady)"
      stop
  end select

  if ( preconditioning .and. .not. any( time_scheme == ['dual  ', 'steady'] ) ) then
    write(*,'(a)') "  dbns: preconditioning changes the time derivative: use it with time_scheme = 'dual' or 'steady'"
    stop
  endif
  mach_floor = min( max( mach_floor, 1.0e-6_dp ), 1.0_dp )

  select case ( sgs_model )
    case ( 'none', 'smagorinsky', 'wale', 'sigma', 'vreman' )
    case default
      write(*,'(a)') "  dbns: unknown sgs_model '"//trim(sgs_model)//"' (none, smagorinsky, wale, sigma, vreman)"
      stop
  end select
  if ( sgs_model /= 'none' .and. .not. viscous ) then
    write(*,'(a)') "  dbns: sgs_model needs viscous = .true."
    stop
  endif
  if ( C_sgs < 0.0_dp ) then
    select case ( sgs_model )
      case ( 'smagorinsky' ); C_sgs = 0.17_dp
      case ( 'wale' );        C_sgs = 0.325_dp
      case ( 'sigma' );       C_sgs = 1.35_dp
      case ( 'vreman' );      C_sgs = 0.0681_dp
    end select
  endif

  select case ( turbulence_model )
    case ( 'none' )
    case ( 'sst' )
      if ( .not. viscous .or. sgs_model /= 'none' .or. .not. any( time_scheme == ['dual  ', 'steady'] ) ) then
        write(*,'(a)') "  dbns: turbulence_model = 'sst' needs viscous = T, no sgs_model, time_scheme 'steady' or 'dual'"
        stop
      endif
      mg_fmg = .false.
    case default
      write(*,'(a)') "  dbns: unknown turbulence_model '"//trim(turbulence_model)//"' (none, sst)"
      stop
  end select
  has_mut = ( sgs_model /= 'none' .or. turbulence_model /= 'none' )
  turbulent = ( turbulence_model /= 'none' )

  select case ( gradient_scheme )
    case ( 'gauss', 'lsq', 'wlsq' )
    case default
      write(*,'(a)') "  dbns: unknown gradient_scheme '"//trim(gradient_scheme)//"' (gauss, lsq, wlsq)"
      stop
  end select

  select case ( slope_limiter )
    case ( 'Barth-Jespersen', 'Venkatakrishnan', 'Michalak', 'none' )
    case default
      write(*,'(a)') "  dbns: unknown slope_limiter '"//trim(slope_limiter)//"' (Barth-Jespersen, Venkatakrishnan, Michalak, none)"
      stop
  end select

  select case ( reconstruction )
    case ( 'linear', 'constant' )
    case default
      write(*,'(a)') "  dbns: unknown reconstruction '"//trim(reconstruction)//"' (linear, constant)"
      stop
  end select

  mg_levels = max( mg_levels, 1 )
  if ( .not. any( time_scheme == ['dual  ', 'steady'] ) ) mg_levels = 1
  if ( mg_coarse_cfl <= 0.0_dp ) mg_coarse_cfl = pseudo_cfl
  select case ( mg_smoother )
    case ( 'point', 'line' )
    case default
      write(*,'(a)') "  dbns: unknown mg_smoother '"//trim(mg_smoother)//"' (point, line)"
      stop
  end select
  if ( mg_smoother == 'line' ) then
    if ( .not. any( time_scheme == ['dual  ', 'steady'] ) ) mg_smoother = 'point'
    if ( mg_smoother == 'line' .and. .not. local_dtau ) then
      write(*,'(a)') "  dbns: mg_smoother = 'line' needs local_dtau = T"
      stop
    endif
    if ( mg_line_cfl <= 0.0_dp ) mg_line_cfl = pseudo_cfl
    mg_line_aniso = max( mg_line_aniso, 1.0_dp )
  endif
  select case ( mg_agglomeration )
    case ( 'directional', 'isotropic' )
    case default
      write(*,'(a)') "  dbns: unknown mg_agglomeration '"//trim(mg_agglomeration)//"' (directional, isotropic)"
      stop
  end select
  select case ( mg_prolongation )
    case ( 'injection', 'distance' )
    case default
      write(*,'(a)') "  dbns: unknown mg_prolongation '"//trim(mg_prolongation)//"' (injection, distance)"
      stop
  end select
  if ( mg_cycle /= 'V' .and. mg_cycle /= 'W' ) then
    write(*,'(a)') "  dbns: mg_cycle must be 'V' or 'W'"
    stop
  endif
  mg_pre = max( mg_pre, 1 )
  mg_post = max( mg_post, 0 )
  mg_fmg_start = max( mg_fmg_start, 2 )

  write(*,'(a)') ' '
  write(*,'(a)') '  dbns input ('//trim(input_file)//'):'
  write(*,'(4x,a,a)')      'title           = ', trim(title)
  write(*,'(4x,a,a)')      'flux_scheme     = ', trim(flux_scheme)
  write(*,'(4x,a,a)')      'reconstruction  = ', trim(reconstruction)
  if ( limiter_pressure_damping ) write(*,'(4x,a,f5.2)') 'pressure damping of the limiter, power = ', pressure_damping_power
  write(*,'(4x,a,a)')      'gradient_scheme = ', trim(gradient_scheme)
  write(*,'(4x,a,a)')      'slope_limiter   = ', trim(slope_limiter)
  write(*,'(4x,a,a)')      'time_scheme     = ', trim(time_scheme)
  write(*,'(4x,a,f8.4)')   'cfl             = ', cfl
  write(*,'(4x,a,es12.5)') 't_end           = ', t_end
  write(*,'(4x,a,2f10.4)') 'gamma, Rgas     = ', gamma, Rgas
  write(*,'(4x,a,l2)')     'viscous         = ', viscous
  if ( sgs_model /= 'none' ) write(*,'(4x,a,a,a,f7.4)') 'sgs_model       = ', trim(sgs_model), ', C = ', C_sgs
  if ( any( time_scheme == ['dual  ', 'steady'] ) ) then
    write(*,'(4x,a,f8.3,a,l2)')  'pseudo_cfl      = ', pseudo_cfl, ',  local_dtau = ', local_dtau
    write(*,'(4x,a,l2,a,f8.4)')  'preconditioning = ', preconditioning, ',  mach_floor = ', mach_floor
    if ( time_scheme == 'dual' .and. preconditioning ) write(*,'(4x,a,es10.3,a)') 'unsteady_lref   = ', unsteady_lref, &
                                                         '  (<0: domain extent, 0: off)'
  endif
  if ( lowmach_fix ) write(*,'(4x,a)') 'lowmach_fix     = T'
  if ( mg_smoother == 'line' ) write(*,'(4x,a,es9.2,a,f7.3)') 'line smoother    = block line-implicit, aniso >= ', &
                                                           mg_line_aniso, ', CFL ', mg_line_cfl
  if ( mg_levels > 1 ) then
    write(*,'(4x,a,i0,a,a,a,i0,a,i0,a,a)') 'multigrid       = ', mg_levels, ' levels, ', mg_cycle, '(', mg_pre, ',', mg_post, &
                                          ') FAS, ', trim(mg_agglomeration)
    if ( mg_fmg ) write(*,'(4x,a,i0,a,i0,a,es9.2)') 'FMG             = from level ', mg_fmg_start, ', ', mg_fmg_cycles, &
                                                   ' cycles max, drop ', mg_fmg_tol
  endif
  if ( restart ) write(*,'(4x,a,a)') 'restart from    = ', trim(restart_file)
  write(*,'(a)') ' '

end subroutine

end module dbns_parameters
