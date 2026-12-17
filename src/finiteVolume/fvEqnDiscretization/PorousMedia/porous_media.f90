module porous_media
!
!********************************************************************************************************************************132
!
!  Purpose:
!
!    Flow through porous media and perforated walls (filters, screens, packed beds, tube bundles, perforated plates) on
!    unstructured meshes, for the pressure-based solvers SIMPLE (segregated) and coupledPU (block-coupled).
!
!  Discussion:
!
!    Superficial velocity formulation (velocity = volume flux per unit total area). In a porous cell zone the momentum
!    equation has the resistance force per unit volume
!
!      f = - R(u) u ,     R = R_n n n^T + R_t ( I - n n^T )        (transversely isotropic, principal direction n)
!                         R = R_n I                                   (isotropic)
!
!    with the Darcy-Forchheimer law in the principal direction
!
!      R_n = mu/K + 1/2 rho C2 |u_n| ,        u_n = u . n
!
!    and R_t = r_t R_n (r_t = por_tratio, r_t >> 1 for a perforated wall: only flow through the holes). The direction n is
!    a fixed vector or the local radial direction of a cylinder (cartridges, candles, pleated filters wound on a core).
!    Forward and reverse flow (u_n > 0, u_n < 0 relative to por_fwdSign*n) can have different coefficients, e.g. conical
!    holes in a filter wall: filtration and back-flushing have different entrance and exit losses.
!
!    The coefficients are given as
!      'darcyForchheimer': permeability K [m2] and inertial resistance C2 [1/m] of the medium. When the medium is
!                          modelled by a zone of different thickness h than its real thickness t (thin perforated wall
!                          resolved by a few cell layers), the pressure drop is conserved by K_h = K h/t, C2_h = C2 t/h.
!      'jump':             pressure drop law of a thin wall (porous jump)  dp = A u_n + B u_n|u_n|  [Pa], mapped on the zone
!                          of thickness h:  R_n = A/h + B|u_n|/h.
!
!    Fouling and cleaning: each cell of a zone carries a blocked fraction of the open area beta and a deposit (cake) mass
!    per unit wall area m_d. The resistance is scaled
!
!      mu/K -> mu/K/(1-beta) + mu alpha_c m_d / h ,     C2 -> C2/(1-beta)^2
!
!    (each open hole carries a larger flow when part of the holes is plugged). The state evolves by
!
!      dm_d/dt = k_dep |u_n|_fwd                 - lambda_s m_d ,  lambda_s = k_s  max( (tau_h - tau_c)/tau_ref, 0 )^n_s
!      dbeta/dt = k_plug |u_n|_fwd (1 - beta)  - lambda_p beta,  lambda_p = k_p  max( (|dp_w| - dp_c)/dp_ref, 0 )^n_p
!
!    (deposition and plugging in filtration only, shear removal of the deposit by the wall shear stress in the holes,
!    pressure driven removal of plugs). The equations are integrated once per physical time step with the rates frozen at the
!    beginning of the step, exactly (exponential solution of a linear ODE), so the update is unconditionally stable.
!
!    Hole scale reconstruction (perforated walls with open area fraction phi and hole diameter d):
!      V_h = |u_n|/(phi (1-beta)) hole velocity, Re_h = rho V_h d/mu, tau_h = tau*(Re_h) mu V_h/d mean shear stress on the
!      hole wall, gamma_h = tau_h/mu. The dimensionless shear tau*(Re) is read from a table (e.g. pore-scale simulations of
!      one hole); without a table tau* = 8 (Hagen-Poiseuille).
!
!    Pressure-velocity coupling. The resistance is implicit: R_xx, R_yy, R_zz on the diagonals of the u, v, w equations;
!    the off-diagonal parts of the tensor are implicit in the 3x3 velocity blocks of the coupled solver, and deferred
!    (explicit) in SIMPLE. The Rhie-Chow face coefficient is the directional one of the 3x3 momentum block,
!    D_m = V m.A^-1.m with A = diag(a_u, a_v, a_w)/V + offdiag(R) (linear or harmonic face average), and the SIMPLE
!    velocity correction in porous cells is u' = A^-1 (-grad p') with the same block, so that anisotropic media converge
!    to the same solution as the coupled solver.
!    At a fluid/porous (or zone/zone) interface the pressure has a kink. Linear interpolation of the face pressure smears
!    it over the two cells, and the Gauss gradients drive a spurious velocity peak in the first fluid cell (2-3 times the
!    true velocity in a 1D plug flow test) and lose part of the pressure drop. Interface faces therefore use the body
!    force weighted face pressure (por_bfw = T; Mencinger and Zun 2007): continuity of dp/dn - f.n across the face, with
!    f = -R u the resistance force averaged over each half cell, exact for plug flow through a resistance jump. At
!    non-pressure boundaries (walls, symmetry planes, inlets) of porous cells p_b = p_P + d <f.n>. Inside a zone the face
!    pressure is linear (the force is smooth; the force term there would admit an odd-even mode). Used in the pressure
!    gradient (nablap, SIMPLE) and in the implicit pressure force of the coupled solver.
!
!    Residence time: por_storage is the porosity (fluid volume fraction) eps of the zones; it multiplies the time derivative
!    and the volume source of the mean age equation of the concentration module (con_age = T). For a zone that models a
!    perforated wall of thickness t by a layer of thickness h, the fluid fraction is phi t/h.
!
!  Output:
!    porous_history.dat           per zone: flow through the zone, mean pressure drop across the wall, max Re_h, tau_h, beta;
!                                 per monitored patch: mass flow, volume flow, area and mass averaged pressure, total pressure,
!                                 mass averaged concentration (age) -> dp(Q) of the device, outlet RTD curves.
!    porous_profile_<zone>.dat    distributions along the zone axis: flow per unit length, normal velocity, wall pressure
!                                 drop, hole velocity, Reynolds number, shear stress and shear rate, blockage, deposit, age.
!    VTK fields                   por_zone, por_un, por_dpw, por_Vh, por_Reh, por_tauh, por_gamh, por_beta, por_md.
!    porous.restart               blockage and deposit state.
!
!  Limitations:
!    Incompressible flow. Viscous term of the Brinkman equation with the fluid viscosity (mu_eff = mu). The convection
!    term is written with the superficial velocity (no 1/eps^2 factor). Transient term rho/eps du/dt: the extra part
!    rho (1/eps-1) du/dt is implicit Euler or BDF2 (Euler also when the velocity equation uses Crank-Nicolson).
!    Cell velocities in the first cells at curved interfaces carry a first order error ~ h/r (fluxes and pressure drop
!    are second order); the fouling state of a time step is advanced with the rates of the previous step (O(dt) lag).
!    SIMPLE (calcp_simple) and coupled pressure-velocity coupling; not PISO, asimple, two-phase or moving meshes.
!
!  References:
!    Nield D.A., Bejan A., Convection in Porous Media, 5th ed., Springer, 2017.
!    Patankar S.V., Spalding D.B., A calculation procedure for the transient and steady-state behaviour of shell-and-tube
!      heat exchangers, in: Heat Exchangers: Design and Theory Sourcebook, 1974 (distributed resistance).
!    Nordlund M., Stanic M., Kuczaj A.K., Frederix E.M.A., Geurts B.J., Improved PISO algorithms for modeling density varying
!      flow in conjugate fluid-porous domains, J. Comput. Phys. 306 (2016) 199-215 (Rhie-Chow at porous interfaces).
!    Mencinger J., Zun I., On the finite volume discretization of discontinuous body force field on collocated grid:
!      Application to VOF method, J. Comput. Phys. 221 (2007) 524-538 (body force weighted face pressure).
!    Moukalled F., Mangani L., Darwish M., The Finite Volume Method in Computational Fluid Dynamics, Springer, 2016
!      (Rhie-Chow interpolation, body forces).
!    Idelchik I.E., Handbook of Hydraulic Resistance, 4th ed., 2007 (perforated plates, screens).
!
!  Licensing:
!    This code is distributed under the GNU GPL license.
!
  use types
  use parameters
  use geometry
  use mpi_module, only: parallel, myid, abort_run, par_sum, par_min, par_max, halo_exchange, fine_halo, case_dir, &
                        local_cell, numCellsGlobal

  implicit none

  integer, parameter :: POR_MAXZ = 8      ! Max. number of porous zones
  integer, parameter :: POR_MAXP = 8      ! Max. number of monitored patches
  integer, parameter :: POR_NOUT = 9      ! Number of output fields

  !
  ! Parameters - modified trough input.nml file
  !
  logical :: porous = .false.                                       ! Activates porous zones.
  integer :: por_nzones = 1                                         ! Number of zones.
  character(len=32)  :: por_name(POR_MAXZ) = 'zone'                 ! Name of a zone (used for profile file names).
  character(len=16)  :: por_shape(POR_MAXZ) = 'all'                 ! all, box, cylinder, file.
  real(dp) :: por_min(3,POR_MAXZ) = -1.0e30_dp                      ! box: lower corner.
  real(dp) :: por_max(3,POR_MAXZ) =  1.0e30_dp                      ! box: upper corner.
  real(dp) :: por_center(3,POR_MAXZ) = 0.0_dp                       ! cylinder: point on the axis (origin of s).
  real(dp) :: por_axis(3,POR_MAXZ) = spread([0.0_dp,0.0_dp,1.0_dp],2,POR_MAXZ) ! axis
  real(dp) :: por_rmin(POR_MAXZ) = 0.0_dp, por_rmax(POR_MAXZ) = 1.0e30_dp   ! cylinder: radial band [rmin,rmax].
  real(dp) :: por_smin(POR_MAXZ) = -1.0e30_dp, por_smax(POR_MAXZ) = 1.0e30_dp ! cylinder: axial band.
  character(len=128) :: por_file(POR_MAXZ) = ' '                    ! file: list of cell indices (1-based).
  character(len=16)  :: por_frame(POR_MAXZ) = 'isotropic'           ! isotropic, fixed, radial.
  real(dp) :: por_dir(3,POR_MAXZ) = spread([1.0_dp,0.0_dp,0.0_dp],2,POR_MAXZ) ! fixed n
  real(dp) :: por_fwdSign(POR_MAXZ) = 1.0_dp                        ! Forward flow is along por_fwdSign*n.
  character(len=20)  :: por_model(POR_MAXZ) = 'darcyForchheimer'    ! darcyForchheimer or jump.
  real(dp) :: por_K(POR_MAXZ) = 1.0e30_dp                           ! Permeability [m2], forward.
  real(dp) :: por_C2(POR_MAXZ) = 0.0_dp                             ! Inertial resistance [1/m], forward.
  real(dp) :: por_Krev(POR_MAXZ) = -1.0_dp                          ! Reverse flow (<= 0: same as forward).
  real(dp) :: por_C2rev(POR_MAXZ) = -1.0_dp                         ! Reverse flow (< 0: same as forward).
  real(dp) :: por_A(POR_MAXZ) = 0.0_dp                              ! jump: dp = A u + B u|u|, A [Pa s/m], forward.
  real(dp) :: por_B(POR_MAXZ) = 0.0_dp                              !       B [Pa s2/m2], forward.
  real(dp) :: por_Arev(POR_MAXZ) = -1.0_dp, por_Brev(POR_MAXZ) = -1.0_dp  ! Reverse flow (< 0: same as forward).
  real(dp) :: por_t(POR_MAXZ) = 0.0_dp                              ! Real thickness of the medium the K, C2 belong to.
  real(dp) :: por_h(POR_MAXZ) = 0.0_dp                              ! Thickness of the zone in direction n.
  real(dp) :: por_tratio(POR_MAXZ) = 1.0_dp                         ! R_t/R_n.
  real(dp) :: por_eps(POR_MAXZ) = 1.0_dp                            ! Porosity (fluid volume fraction), storage terms.
  real(dp) :: por_phi(POR_MAXZ) = 0.0_dp                            ! Open area fraction of the holes (0: no hole model).
  real(dp) :: por_dhole(POR_MAXZ) = 0.0_dp                          ! Hole diameter [m].
  character(len=128) :: por_tauTable(POR_MAXZ) = ' '                ! Table Re_h, tau* (tau* = tau d/(mu V_h)).
  real(dp) :: por_beta0(POR_MAXZ) = 0.0_dp                          ! Initial blocked fraction.
  real(dp) :: por_md0(POR_MAXZ) = 0.0_dp                            ! Initial deposit mass per wall area [kg/m2].
  real(dp) :: por_alphac(POR_MAXZ) = 0.0_dp                         ! Specific cake resistance [m/kg].
  real(dp) :: por_kdep(POR_MAXZ) = 0.0_dp                           ! Deposition rate coefficient [kg/m3].
  real(dp) :: por_kplug(POR_MAXZ) = 0.0_dp                          ! Plugging rate coefficient [1/m].
  real(dp) :: por_ks(POR_MAXZ) = 0.0_dp                             ! Shear removal rate [1/s].
  real(dp) :: por_tauc(POR_MAXZ) = 0.0_dp                           ! Critical shear stress [Pa].
  real(dp) :: por_tauref(POR_MAXZ) = 1.0_dp                         ! Reference shear stress [Pa].
  real(dp) :: por_ns(POR_MAXZ) = 1.0_dp                             ! Exponent of shear removal.
  real(dp) :: por_kp(POR_MAXZ) = 0.0_dp                             ! Pressure removal rate [1/s].
  real(dp) :: por_dpc(POR_MAXZ) = 0.0_dp                            ! Critical wall pressure drop [Pa].
  real(dp) :: por_dpref(POR_MAXZ) = 1.0_dp                          ! Reference pressure drop [Pa].
  real(dp) :: por_np(POR_MAXZ) = 1.0_dp                             ! Exponent of pressure removal.
  real(dp) :: por_betaMax = 0.999_dp                                ! Upper bound of beta.
  integer  :: por_nbins(POR_MAXZ) = 50                              ! Bins of the axial profiles (0: none).
  character(len=8)  :: por_linearization = 'picard'                 ! picard or newton (Forchheimer term).
  logical :: por_bfw = .true.                                       ! Body force weighted face pressure at porous faces.
  logical :: por_rcHarmonic = .false.                               ! Harmonic Rhie-Chow face coefficient at porous faces.
  logical :: por_unsteadyEps = .true.                               ! rho/eps du/dt in transient runs.
  character(len=32) :: por_monPatch(POR_MAXP) = ' '                 ! Patches monitored in porous_history.dat.
  integer  :: por_monFreq = 10                                      ! Monitoring frequency in steady runs [iterations].
  logical  :: por_withCon = .false.                                 ! Concentration (age) solved: set in init.

  ! Fields [numCells]
  integer,  dimension(:),   allocatable :: por_zone      ! Zone of a cell, 0 outside of porous zones.
  real(dp), dimension(:,:), allocatable :: por_R         ! Implicit resistance tensor xx,xy,xz,yy,yz,zz [kg/(m3 s)].
  real(dp), dimension(:,:), allocatable :: por_Sx        ! Explicit force (Newton linearisation) [N/m3].
  real(dp), dimension(:,:), allocatable :: por_n         ! Principal direction.
  real(dp), dimension(:),   allocatable :: por_storage   ! Porosity eps (1 outside of zones).
  real(dp), dimension(:),   allocatable :: por_un        ! Superficial normal velocity, forward positive [m/s].
  real(dp), dimension(:),   allocatable :: por_Rn        ! Normal resistance (Picard value) [kg/(m3 s)].
  real(dp), dimension(:),   allocatable :: por_dpw       ! Pressure drop across the wall R_n u_n h [Pa].
  real(dp), dimension(:),   allocatable :: por_Vh, por_Reh, por_tauh, por_gamh   ! Hole scale quantities.
  real(dp), dimension(:),   allocatable :: por_beta, por_md                    ! Fouling state.
  real(dp), dimension(:,:), allocatable :: por_out       ! Output fields [numTotal, POR_NOUT].
  character(len=8), dimension(POR_NOUT), parameter :: por_outname = &
     [character(len=8) :: 'por_zone','por_un','por_dpw','por_Vh','por_Reh','por_tauh','por_gamh','por_beta','por_md']

  ! Private data
  real(dp), private :: av_f(POR_MAXZ), bv_f(POR_MAXZ), av_r(POR_MAXZ), bv_r(POR_MAXZ)  ! mu/K and rho C2/2 (h-scaled)
  logical,  private :: av_mu(POR_MAXZ)               ! .true.: av must be multiplied by mu (darcyForchheimer)
  real(dp), private :: zone_vol(POR_MAXZ)
  type tau_table
    integer :: n = 0
    real(dp), allocatable :: re(:), ts(:)
  end type
  type(tau_table), private :: ttab(POR_MAXZ)
  integer, private :: hist_unit = 0
  integer, private :: nmon = 0
  integer, private :: imon(POR_MAXP) = 0
  integer, private :: ncall = 0

  private
  public :: porous, por_nzones, por_name, por_shape, por_min, por_max, por_center, por_axis, por_rmin, por_rmax, &
            por_smin, por_smax, por_file, por_frame, por_dir, por_fwdSign, por_model, por_K, por_C2, por_Krev, por_C2rev, &
            por_A, por_B, por_Arev, por_Brev, por_t, por_h, por_tratio, por_eps, por_phi, por_dhole, por_tauTable, &
            por_beta0, por_md0, por_alphac, por_kdep, por_kplug, por_ks, por_tauc, por_tauref, por_ns, por_kp, por_dpc, &
            por_dpref, por_np, por_betaMax, por_nbins, por_linearization, por_bfw, por_rcHarmonic, por_unsteadyEps, &
            por_monPatch, por_monFreq, por_withCon
  public :: por_zone, por_R, por_storage, por_un, por_dpw, por_Vh, por_Reh, por_tauh, por_gamh, por_beta, por_md, &
            por_out, por_outname, POR_NOUT
  public :: por_init, por_update, por_momentum_sources, por_coupled_block, por_Dcell, por_rc_face, por_time_advance, &
            por_monitor, por_write_profiles, por_write_restart, por_prepare_output, por_tau_star, por_face_pressure, &
            por_simple_correction, por_Ainv, por_bnd_offset, por_bnd_pressure

contains


!***********************************************************************************************************************************
subroutine por_init
!
!  Zones, coefficients, state, tables, history file. Called once from init, after the fields are initialized.
!
  implicit none

  integer :: iz, inp, ib, k, ios, iu, ic, ncz(POR_MAXZ), nfound
  real(dp) :: ax(3), cv(3), s, r, Kr, C2r, hz, tz
  character(len=256) :: line
  logical :: ex
  real(dp), allocatable :: zr(:)

  if ( por_nzones < 1 .or. por_nzones > POR_MAXZ ) call por_error('por_nzones must be in 1..8')

  ! Zone, resistance tensor and force are also needed in the halo cells (neighbours of the process faces): numTotal
  allocate( por_zone(numTotal), por_R(6,numTotal), por_Sx(3,numTotal), por_n(3,numCells), por_storage(numCells) )
  allocate( por_un(numCells), por_Rn(numCells), por_dpw(numCells), por_Vh(numCells), por_Reh(numCells) )
  allocate( por_tauh(numCells), por_gamh(numCells), por_beta(numCells), por_md(numCells), por_out(numTotal,POR_NOUT) )
  por_zone = 0;  por_R = 0.0_dp;  por_Sx = 0.0_dp;  por_n = 0.0_dp;  por_storage = 1.0_dp
  por_un = 0.0_dp; por_Rn = 0.0_dp; por_dpw = 0.0_dp; por_Vh = 0.0_dp; por_Reh = 0.0_dp; por_tauh = 0.0_dp
  por_gamh = 0.0_dp; por_beta = 0.0_dp; por_md = 0.0_dp; por_out = 0.0_dp

  !
  ! > Zones (a later zone overwrites an earlier one)
  !
  do iz=1,por_nzones

    ax = por_axis(:,iz)/max( norm2(por_axis(:,iz)), small )
    por_axis(:,iz) = ax
    por_dir(:,iz) = por_dir(:,iz)/max( norm2(por_dir(:,iz)), small )

    select case( trim(por_shape(iz)) )

    case('all')
      por_zone = iz

    case('box')
      do inp=1,numCells
        if ( xc(inp) >= por_min(1,iz) .and. xc(inp) <= por_max(1,iz) .and. &
             yc(inp) >= por_min(2,iz) .and. yc(inp) <= por_max(2,iz) .and. &
             zc(inp) >= por_min(3,iz) .and. zc(inp) <= por_max(3,iz) ) por_zone(inp) = iz
      enddo

    case('cylinder')
      do inp=1,numCells
        cv = [ xc(inp), yc(inp), zc(inp) ] - por_center(:,iz)
        s = dot_product( cv, ax )
        r = norm2( cv - s*ax )
        if ( r >= por_rmin(iz) .and. r <= por_rmax(iz) .and. s >= por_smin(iz) .and. s <= por_smax(iz) ) por_zone(inp) = iz
      enddo

    case('file')
      ! The file lists the (case-global) cell indices; in a parallel run it is read from the case directory
      inquire( file=trim(case_dir)//trim(por_file(iz)), exist=ex )
      if ( .not. ex ) call por_error('zone file '//trim(por_file(iz))//' not found')
      open( newunit=iu, file=trim(case_dir)//trim(por_file(iz)), status='old' )
      do
        read( iu, '(a)', iostat=ios ) line
        if ( ios /= 0 ) exit
        line = adjustl(line)
        if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
        read( line, *, iostat=ios ) ic
        if ( ios /= 0 ) cycle
        if ( ic < 1 .or. ic > max( numCells, numCellsGlobal ) ) call por_error('cell index out of range in '//trim(por_file(iz)))
        ic = local_cell( ic )
        if ( ic > 0 ) por_zone(ic) = iz
      enddo
      close(iu)

    case default
      call por_error('unknown por_shape '//trim(por_shape(iz))//' (all, box, cylinder, file)')
    end select

    select case( trim(por_frame(iz)) )
    case('isotropic','fixed','radial')
    case default
      call por_error('unknown por_frame '//trim(por_frame(iz))//' (isotropic, fixed, radial)')
    end select

    !
    ! > Coefficients: av = viscous resistance (times mu for darcyForchheimer), bv = inertial resistance (times rho)
    !
    hz = por_h(iz);  tz = por_t(iz)

    select case( trim(por_model(iz)) )

    case('darcyForchheimer')
      av_mu(iz) = .true.
      Kr  = por_Krev(iz);   if ( Kr <= 0.0_dp ) Kr = por_K(iz)
      C2r = por_C2rev(iz);  if ( C2r < 0.0_dp ) C2r = por_C2(iz)
      if ( por_K(iz) <= 0.0_dp ) call por_error('por_K must be > 0')
      av_f(iz) = 1.0_dp/por_K(iz);  bv_f(iz) = 0.5_dp*por_C2(iz)
      av_r(iz) = 1.0_dp/Kr;         bv_r(iz) = 0.5_dp*C2r
      if ( tz > 0.0_dp .and. hz > 0.0_dp ) then          ! same pressure drop over the zone thickness h
        av_f(iz) = av_f(iz)*tz/hz;  bv_f(iz) = bv_f(iz)*tz/hz
        av_r(iz) = av_r(iz)*tz/hz;  bv_r(iz) = bv_r(iz)*tz/hz
      endif

    case('jump')
      av_mu(iz) = .false.
      if ( hz <= 0.0_dp ) call por_error('por_model = jump needs the zone thickness por_h')
      av_f(iz) = por_A(iz)/hz;  bv_f(iz) = por_B(iz)/hz
      av_r(iz) = av_f(iz);      bv_r(iz) = bv_f(iz)
      if ( por_Arev(iz) >= 0.0_dp ) av_r(iz) = por_Arev(iz)/hz
      if ( por_Brev(iz) >= 0.0_dp ) bv_r(iz) = por_Brev(iz)/hz

    case default
      call por_error('unknown por_model '//trim(por_model(iz))//' (darcyForchheimer, jump)')
    end select

    ! darcyForchheimer: av, bv are multiplied by mu and rho in por_update; jump: A/h, B/h are used as they are.

    ! Tau* table
    if ( len_trim(por_tauTable(iz)) > 0 ) call read_tau_table( iz )

  enddo

  ! Porosity, principal directions, initial state
  ncz = 0
  zone_vol = 0.0_dp
  do inp=1,numCells
    iz = por_zone(inp)
    if ( iz == 0 ) cycle
    ncz(iz) = ncz(iz) + 1
    zone_vol(iz) = zone_vol(iz) + vol(inp)
    por_storage(inp) = por_eps(iz)
    por_n(:,inp) = principal_direction( iz, inp )
    por_beta(inp) = min( max( por_beta0(iz), 0.0_dp ), por_betaMax )
    por_md(inp) = max( por_md0(iz), 0.0_dp )
  enddo

  ! Parallel run: zone of the halo cells (integer field exchanged as real) and global zone statistics
  if ( fine_halo%n > 0 ) then
    allocate( zr(numTotal) )
    zr = real( por_zone, dp )
    call halo_exchange( fine_halo, zr )
    por_zone = nint( zr )
    deallocate( zr )
  endif
  do iz=1,por_nzones
    ncz(iz) = par_sum( ncz(iz) )
    zone_vol(iz) = par_sum( zone_vol(iz) )
  enddo

  if ( lread ) then
    call por_read_restart
    call por_update            ! rates of the restart state for the first update of the fouling state
  endif

  ! Monitored patches
  nmon = 0
  do k=1,POR_MAXP
    if ( len_trim(por_monPatch(k)) == 0 ) cycle
    nfound = 0
    do ib=1,numBoundaries
      if ( trim(bcname(ib)) == trim(por_monPatch(k)) ) then
        nmon = nmon + 1
        imon(nmon) = ib
        nfound = 1
        exit
      endif
    enddo
    if ( nfound == 0 ) call por_error('monitored patch '//trim(por_monPatch(k))//' not found')
  enddo

  write(6,'(a)') ' '
  write(6,'(a)') '  Porous zones:'
  do iz=1,por_nzones
    write(6,'(4x,a,i0,3a,i0,a,es11.4,a)') 'zone ',iz,' (',trim(por_name(iz)),'): ',ncz(iz),' cells, volume ',zone_vol(iz),' m3'
    write(6,'(6x,6a)') 'shape ',trim(por_shape(iz)),', frame ',trim(por_frame(iz)),', model ',trim(por_model(iz))
    if ( av_mu(iz) ) then
      write(6,'(6x,a,4es11.4)') '1/K, C2/2 (forward, reverse) in the zone [1/m2, 1/m]: ', av_f(iz),bv_f(iz),av_r(iz),bv_r(iz)
    else
      write(6,'(6x,a,4es11.4)') 'A/h, B/h (forward, reverse) [Pa s/m2, Pa s2/m3]: ', av_f(iz),bv_f(iz),av_r(iz),bv_r(iz)
    endif
    if ( por_phi(iz) > 0.0_dp ) write(6,'(6x,a,2es11.4,a,i0,a)') 'hole model: phi, d = ',por_phi(iz),por_dhole(iz), &
                                     ', tau* table with ',ttab(iz)%n,' points (0: Hagen-Poiseuille tau* = 8)'
    if ( ncz(iz) == 0 ) write(6,'(6x,a)') '*** Warning: the zone contains no cells.'
  enddo
  write(6,'(a)') ' '

  ! History file
  ! The history is written by the process 0 only (global values), into the case directory
  if ( myid /= 0 ) then
    hist_unit = -1
  elseif ( lread ) then
    open( newunit=hist_unit, file=trim(case_dir)//'porous_history.dat', status='unknown', position='append' )
  else
    open( newunit=hist_unit, file=trim(case_dir)//'porous_history.dat', status='replace' )
    write(hist_unit,'(a)', advance='no') '# itime time'
    do iz=1,por_nzones
      write(hist_unit,'(5(1x,a,i0))',advance='no') 'Q_z',iz,'dpw_z',iz,'Remax_z',iz,'taumax_z',iz,'beta_z',iz
    enddo
    do k=1,nmon
      ib = imon(k)
      write(hist_unit,'(6(1x,2a))',advance='no') 'mdot_',trim(bcname(ib)),'Q_',trim(bcname(ib)),'pA_',trim(bcname(ib)), &
                                                'pM_',trim(bcname(ib)),'p0M_',trim(bcname(ib)),'CM_',trim(bcname(ib))
    enddo
    write(hist_unit,*)
  endif

end subroutine


subroutine por_error( msg )
  character(len=*), intent(in) :: msg
  write(*,'(2a)') ' *** Porous media: ', trim(msg)
  write(6,'(2a)') ' *** Porous media: ', trim(msg)
  call abort_run( 'porous media: '//trim(msg) )
end subroutine


function principal_direction( iz, inp ) result( nv )
  integer, intent(in) :: iz, inp
  real(dp) :: nv(3), cv(3), s, r
  select case( trim(por_frame(iz)) )
  case('radial')
    cv = [ xc(inp), yc(inp), zc(inp) ] - por_center(:,iz)
    s = dot_product( cv, por_axis(:,iz) )
    cv = cv - s*por_axis(:,iz)
    r = norm2(cv)
    if ( r > small ) then
      nv = cv/r
    else
      nv = por_dir(:,iz)
    endif
  case('fixed')
    nv = por_dir(:,iz)
  case default
    nv = 0.0_dp
  end select
end function


subroutine read_tau_table( iz )
  integer, intent(in) :: iz
  integer :: iu, ios, n
  real(dp) :: a, b
  character(len=256) :: line
  logical :: ex
  real(dp) :: re(1000), ts(1000)

  inquire( file=trim(case_dir)//trim(por_tauTable(iz)), exist=ex )
  if ( .not. ex ) call por_error('tau* table '//trim(por_tauTable(iz))//' not found')
  open( newunit=iu, file=trim(case_dir)//trim(por_tauTable(iz)), status='old' )
  n = 0
  do
    read( iu, '(a)', iostat=ios ) line
    if ( ios /= 0 ) exit
    line = adjustl(line)
    if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    read( line, *, iostat=ios ) a, b
    if ( ios /= 0 ) cycle
    if ( n >= 1000 ) exit
    n = n + 1
    re(n) = a;  ts(n) = b
    if ( n > 1 ) then
      if ( re(n) <= re(n-1) ) call por_error('tau* table must have increasing Re: '//trim(por_tauTable(iz)))
    endif
  enddo
  close(iu)
  if ( n < 1 ) call por_error('empty tau* table '//trim(por_tauTable(iz)))
  ttab(iz)%n = n
  allocate( ttab(iz)%re(n), ttab(iz)%ts(n) )
  ttab(iz)%re = re(1:n);  ttab(iz)%ts = ts(1:n)
end subroutine


function por_tau_star( iz, re ) result( ts )
!
!  Dimensionless hole wall shear stress tau* = tau d/(mu V_h) at hole Reynolds number re: linear interpolation in the table,
!  constant extrapolation, Hagen-Poiseuille value 8 without a table.
!
  integer, intent(in) :: iz
  real(dp), intent(in) :: re
  real(dp) :: ts, w
  integer :: k, n
  n = ttab(iz)%n
  if ( n == 0 ) then
    ts = 8.0_dp
  elseif ( re <= ttab(iz)%re(1) ) then
    ts = ttab(iz)%ts(1)
  elseif ( re >= ttab(iz)%re(n) ) then
    ts = ttab(iz)%ts(n)
  else
    do k=2,n
      if ( re <= ttab(iz)%re(k) ) exit
    enddo
    w = ( re - ttab(iz)%re(k-1) )/( ttab(iz)%re(k) - ttab(iz)%re(k-1) )
    ts = ttab(iz)%ts(k-1) + w*( ttab(iz)%ts(k) - ttab(iz)%ts(k-1) )
  endif
end function


!***********************************************************************************************************************************
subroutine por_update
!
!  Resistance tensor and hole scale fields from the current velocity (Picard or Newton linearisation). Called at the
!  beginning of the assembly of the momentum equations, once per outer iteration.
!
  use variables, only: u, v, w, den, vis

  implicit none

  integer :: inp, iz
  real(dp) :: nv(3), uv(3), un, s, mu, rho, av, bv, umag, ut, Rn, Rt, Rni, h, phe, fb, tstar

  por_Sx = 0.0_dp

  do inp=1,numCells

    iz = por_zone(inp)
    if ( iz == 0 ) cycle

    mu = viscos
    if ( .not. lturb ) mu = vis(inp)
    rho = den(inp)
    uv = [ u(inp), v(inp), w(inp) ]
    umag = norm2(uv)
    nv = por_n(:,inp)

    if ( trim(por_frame(iz)) == 'isotropic' ) then
      un = umag
      s = 1.0_dp
    else
      un = dot_product( uv, nv )
      s = por_fwdSign(iz)*un               ! > 0 forward
    endif

    ! Forward/reverse coefficients, blockage and cake
    if ( s >= 0.0_dp ) then
      av = av_f(iz);  bv = bv_f(iz)
    else
      av = av_r(iz);  bv = bv_r(iz)
    endif
    if ( av_mu(iz) ) then
      av = av*mu
      bv = bv*rho
    endif
    fb = 1.0_dp - por_beta(inp)
    av = av/fb
    bv = bv/fb**2
    h = por_h(iz)
    if ( por_alphac(iz) > 0.0_dp .and. h > 0.0_dp ) av = av + mu*por_alphac(iz)*por_md(inp)/h

    Rn  = av + bv*abs(un)                   ! Picard (secant) coefficient
    Rni = Rn                                ! implicit coefficient
    if ( trim(por_linearization) == 'newton' ) Rni = av + 2.0_dp*bv*abs(un)
    por_Rn(inp) = Rn

    if ( trim(por_frame(iz)) == 'isotropic' ) then

      por_R(:,inp) = [ Rni, 0.0_dp, 0.0_dp, Rni, 0.0_dp, Rni ]
      if ( Rni /= Rn ) por_Sx(:,inp) = ( Rni - Rn )*uv           ! f = -Rn u = -Rni u + (Rni-Rn) u_old

    else

      ut = norm2( uv - un*nv )
      Rt = por_tratio(iz)*( av + bv*sqrt(un**2+ut**2) )
      por_R(1,inp) = Rt + (Rni-Rt)*nv(1)*nv(1)
      por_R(2,inp) =      (Rni-Rt)*nv(1)*nv(2)
      por_R(3,inp) =      (Rni-Rt)*nv(1)*nv(3)
      por_R(4,inp) = Rt + (Rni-Rt)*nv(2)*nv(2)
      por_R(5,inp) =      (Rni-Rt)*nv(2)*nv(3)
      por_R(6,inp) = Rt + (Rni-Rt)*nv(3)*nv(3)
      if ( Rni /= Rn ) por_Sx(:,inp) = ( Rni - Rn )*un*nv

    endif

    ! Hole scale and wall quantities (forward positive normal velocity)
    if ( trim(por_frame(iz)) == 'isotropic' ) then
      por_un(inp) = umag
    else
      por_un(inp) = por_fwdSign(iz)*un
    endif
    if ( h > 0.0_dp ) then
      por_dpw(inp) = Rn*por_un(inp)*h
    else
      por_dpw(inp) = Rn*por_un(inp)            ! pressure gradient [Pa/m] if the thickness is not given
    endif
    if ( por_phi(iz) > 0.0_dp .and. por_dhole(iz) > 0.0_dp ) then
      phe = por_phi(iz)*fb
      por_Vh(inp)  = abs(por_un(inp))/phe
      por_Reh(inp) = rho*por_Vh(inp)*por_dhole(iz)/mu
      tstar = por_tau_star( iz, por_Reh(inp) )
      por_tauh(inp) = tstar*mu*por_Vh(inp)/por_dhole(iz)
      por_gamh(inp) = por_tauh(inp)/mu
    endif

  enddo

  ! Parallel run: resistance and force in the halo cells (used by the face assembly on the process faces)
  if ( fine_halo%n > 0 ) then
    call halo_exchange( fine_halo, por_R )
    call halo_exchange( fine_halo, por_Sx )
  endif

end subroutine


!***********************************************************************************************************************************
subroutine por_momentum_sources( pressure_implicit )
!
!  Resistance in the momentum equations: implicit diagonal, Newton explicit part, off-diagonal tensor parts deferred
!  (only if the pressure is not implicit, i.e. SIMPLE; the coupled solver puts them in the velocity blocks), transient
!  term rho (1/eps - 1) du/dt.
!
  use variables, only: u, v, w, uo, vo, wo, uoo, voo, woo, den
  use sparse_matrix, only: su, sv, sw, spu, spv, sp

  implicit none

  logical, intent(in) :: pressure_implicit
  integer :: inp, iz
  real(dp) :: vl, ape, ce

  do inp=1,numCells

    iz = por_zone(inp)
    if ( iz == 0 ) cycle
    vl = vol(inp)

    spu(inp) = spu(inp) + por_R(1,inp)*vl
    spv(inp) = spv(inp) + por_R(4,inp)*vl
    sp(inp)  = sp(inp)  + por_R(6,inp)*vl

    su(inp) = su(inp) + por_Sx(1,inp)*vl
    sv(inp) = sv(inp) + por_Sx(2,inp)*vl
    sw(inp) = sw(inp) + por_Sx(3,inp)*vl

    if ( .not. pressure_implicit ) then
      su(inp) = su(inp) - vl*( por_R(2,inp)*v(inp) + por_R(3,inp)*w(inp) )
      sv(inp) = sv(inp) - vl*( por_R(2,inp)*u(inp) + por_R(5,inp)*w(inp) )
      sw(inp) = sw(inp) - vl*( por_R(3,inp)*u(inp) + por_R(5,inp)*v(inp) )
    endif

    ! Unsteady term of the superficial velocity formulation, rho/eps du/dt: the velocity module has rho du/dt.
    if ( ltransient .and. por_unsteadyEps .and. por_storage(inp) < 1.0_dp ) then
      ce = 1.0_dp/max( por_storage(inp), 1.0e-6_dp ) - 1.0_dp
      ape = ce*den(inp)*vl/timestep
      if ( bdf2 ) then
        su(inp) = su(inp) + ape*( 2*uo(inp) - 0.5_dp*uoo(inp) )
        sv(inp) = sv(inp) + ape*( 2*vo(inp) - 0.5_dp*voo(inp) )
        sw(inp) = sw(inp) + ape*( 2*wo(inp) - 0.5_dp*woo(inp) )
        ape = 1.5_dp*ape
      else
        su(inp) = su(inp) + ape*uo(inp)
        sv(inp) = sv(inp) + ape*vo(inp)
        sw(inp) = sw(inp) + ape*wo(inp)
      endif
      spu(inp) = spu(inp) + ape
      spv(inp) = spv(inp) + ape
      sp(inp)  = sp(inp)  + ape
    endif

  enddo

end subroutine


!***********************************************************************************************************************************
subroutine por_coupled_block( bval )
!
!  Coupled solver: off-diagonal parts of the resistance tensor in the 3x3 velocity block of the diagonal of the block matrix.
!
  use sparse_matrix, only: diag

  implicit none

  real(dp), dimension(:,:,:), intent(inout) :: bval
  integer :: inp, kd
  real(dp) :: vl

  do inp=1,numCells
    if ( por_zone(inp) == 0 ) cycle
    kd = diag(inp)
    vl = vol(inp)
    bval(1,2,kd) = bval(1,2,kd) + por_R(2,inp)*vl
    bval(1,3,kd) = bval(1,3,kd) + por_R(3,inp)*vl
    bval(2,1,kd) = bval(2,1,kd) + por_R(2,inp)*vl
    bval(2,3,kd) = bval(2,3,kd) + por_R(5,inp)*vl
    bval(3,1,kd) = bval(3,1,kd) + por_R(3,inp)*vl
    bval(3,2,kd) = bval(3,2,kd) + por_R(5,inp)*vl
  enddo

end subroutine


!***********************************************************************************************************************************
function por_Ainv( inp ) result( ai )
!
!  Inverse of the 3x3 momentum coefficient block of a porous cell, A = diag(1/apu, 1/apv, 1/apw) + V (off-diagonal part
!  of R): the response of the cell velocity to a force,  du = A^-1 dF.
!
  use sparse_matrix, only: apu, apv, apw

  implicit none

  integer, intent(in) :: inp
  real(dp) :: ai(3,3), a(3,3), det
  real(dp) :: vl

  vl = vol(inp)
  a(1,1) = 1.0_dp/apu(inp);  a(2,2) = 1.0_dp/apv(inp);  a(3,3) = 1.0_dp/apw(inp)
  a(1,2) = vl*por_R(2,inp);  a(2,1) = a(1,2)
  a(1,3) = vl*por_R(3,inp);  a(3,1) = a(1,3)
  a(2,3) = vl*por_R(5,inp);  a(3,2) = a(2,3)

  ai(1,1) = a(2,2)*a(3,3) - a(2,3)*a(3,2)
  ai(1,2) = a(1,3)*a(3,2) - a(1,2)*a(3,3)
  ai(1,3) = a(1,2)*a(2,3) - a(1,3)*a(2,2)
  ai(2,1) = a(2,3)*a(3,1) - a(2,1)*a(3,3)
  ai(2,2) = a(1,1)*a(3,3) - a(1,3)*a(3,1)
  ai(2,3) = a(1,3)*a(2,1) - a(1,1)*a(2,3)
  ai(3,1) = a(2,1)*a(3,2) - a(2,2)*a(3,1)
  ai(3,2) = a(1,2)*a(3,1) - a(1,1)*a(3,2)
  ai(3,3) = a(1,1)*a(2,2) - a(1,2)*a(2,1)
  det = a(1,1)*ai(1,1) + a(1,2)*ai(2,1) + a(1,3)*ai(3,1)
  ai = ai/det

end function


!***********************************************************************************************************************************
function por_Dcell( inp, sx, sy, sz ) result( dc )
!
!  Rhie-Chow coefficient of a cell for the direction m of the face normal S: the normal velocity response to a normal
!  pressure gradient,  D_m = V m.A^-1.m  (A: momentum coefficient block with the resistance tensor, por_Ainv). For an
!  isotropic medium and outside of the zones this is V*apu.
!
  use sparse_matrix, only: apu

  implicit none

  integer, intent(in) :: inp
  real(dp), intent(in) :: sx, sy, sz
  real(dp) :: dc, m(3), are, ai(3,3)

  if ( .not. porous ) then
    dc = vol(inp)*apu(inp)
    return
  endif
  if ( por_zone(inp) == 0 ) then
    dc = vol(inp)*apu(inp)
    return
  endif

  are = sqrt( sx*sx+sy*sy+sz*sz )
  m = [ sx, sy, sz ]/are
  ai = por_Ainv( inp )
  dc = vol(inp)*dot_product( m, matmul( ai, m ) )

end function


!***********************************************************************************************************************************
subroutine por_simple_correction
!
!  SIMPLE velocity correction  u' = A^-1 F'  (F' = -sum_f p'_f S_f in su, sv, sw) with the full 3x3 block in porous cells,
!  the usual u' = apu F'_x ... elsewhere. Consistent with the coefficient D_m = V m.A^-1.m of the pressure correction.
!
  use variables, only: u, v, w
  use sparse_matrix, only: su, sv, sw, apu, apv, apw

  implicit none

  integer :: inp
  real(dp) :: ai(3,3), f(3)

  do inp=1,numCells
    if ( por_zone(inp) == 0 ) then
      u(inp) = u(inp) + su(inp)*apu(inp)
      v(inp) = v(inp) + sv(inp)*apv(inp)
      w(inp) = w(inp) + sw(inp)*apw(inp)
    else
      ai = por_Ainv( inp )
      f = [ su(inp), sv(inp), sw(inp) ]
      f = matmul( ai, f )
      u(inp) = u(inp) + f(1)
      v(inp) = v(inp) + f(2)
      w(inp) = w(inp) + f(3)
    endif
  enddo

end subroutine


!***********************************************************************************************************************************
subroutine por_rc_face( ijp, ijn, lam, sx, sy, sz, Kj )
!
!  Rhie-Chow face coefficient Kj = (V/a)_f at a face of a porous cell (no change elsewhere): cell coefficients for the
!  direction of the face normal, linear or harmonic average. The mass flux is rho [ u_f.S - Kj Df (p_N - p_P - gd) ].
!
  implicit none

  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: lam, sx, sy, sz
  real(dp), intent(inout) :: Kj
  real(dp) :: dpc, dnc

  if ( .not. porous ) return
  if ( por_zone(ijp) == 0 .and. por_zone(ijn) == 0 ) return

  dpc = por_Dcell( ijp, sx, sy, sz )
  dnc = por_Dcell( ijn, sx, sy, sz )

  if ( por_rcHarmonic ) then
    Kj = dpc*dnc/( (1.0_dp-lam)*dnc + lam*dpc + small )
  else
    Kj = (1.0_dp-lam)*dpc + lam*dnc
  endif

end subroutine


!***********************************************************************************************************************************
function por_face_pressure( ijp, ijn, iface, wn, cf ) result( isporous )
!
!  Body force weighted interpolation of the pressure at an inner face of a porous cell:  p_f = (1-wn) p_P + wn p_N + cf.
!  The normal derivative of p minus the resistance force f = -R u (per unit volume) is continuous across the face,
!
!    (p_f - p_P)/d_P - f_P.m = (p_N - p_f)/d_N - f_N.m ,   d_P = (x_f - x_P).m,  d_N = (x_N - x_f).m,
!
!  so the pressure is exact (kink at the face) for plug flow through a resistance jump, and the cell gradients (Gauss)
!  and the Rhie-Chow interpolation are free of the spurious velocity peaks of linear interpolation at fluid/porous
!  interfaces. f.m over each half cell is the mean of its value at the cell centre and at the face, where the normal
!  velocity is the one of the face mass flux (lagged): second order where the force varies within the cell (radial
!  flow, u ~ 1/r), exact for plug flow. Returns .false. (wn, cf unchanged) for faces whose two cells belong to the same
!  zone (or both to none).
!
  use variables, only: u, v, w, den, flmass

  implicit none

  integer, intent(in) :: ijp, ijn, iface
  real(dp), intent(inout) :: wn, cf
  logical :: isporous
  real(dp) :: m(3), are, dsp, dsn, fP, fN, gP, gN, ufn

  isporous = .false.
  if ( .not. porous ) return
  if ( .not. por_bfw ) return
  ! Only at zone interfaces (fluid/porous or zone/zone), where the resistance force jumps. Inside a zone the force is
  ! smooth and linear interpolation is consistent; applying cf there would give the cell (Gauss) gradient an odd-even
  ! null mode of the force (f_P/2 + (f_N+f_S)/4 = const admits f = (-1)^j), seen as checkerboard velocities.
  if ( por_zone(ijp) == por_zone(ijn) ) return
  isporous = .true.

  are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
  m = [ arx(iface), ary(iface), arz(iface) ]/are
  dsp = max( (xf(iface)-xc(ijp))*m(1) + (yf(iface)-yc(ijp))*m(2) + (zf(iface)-zc(ijp))*m(3), small )
  dsn = max( (xc(ijn)-xf(iface))*m(1) + (yc(ijn)-yf(iface))*m(2) + (zc(ijn)-zf(iface))*m(3), small )
  ufn = flmass(iface)/( 0.5_dp*( den(ijp) + den(ijn) )*are )     ! normal velocity at the face
  fP = por_force_half( ijp, m, ufn )
  fN = por_force_half( ijn, m, ufn )
  gP = 1.0_dp/dsp
  gN = 1.0_dp/dsn
  wn = gN/(gP+gN)
  cf = (fP - fN)/(gP+gN)

end function


!***********************************************************************************************************************************
real(dp) function por_force_half( ic, m, ufn )
!
!  Mean normal resistance force f.m (f = -(R u - Sx), per unit volume) over the half cell between the centre of cell ic and
!  its face with unit normal m: average of the value at the centre and at the face, where the velocity has the normal
!  component ufn of the face mass flux and the tangential components of the cell. Zero for cells outside the zones.
!
  use variables, only: u, v, w

  implicit none

  integer, intent(in) :: ic
  real(dp), intent(in) :: m(3), ufn
  real(dp) :: uc(3), uf(3), fv(3)

  por_force_half = 0.0_dp
  if ( por_zone(ic) == 0 ) return
  uc = [ u(ic), v(ic), w(ic) ]
  uf = uc + ( ufn - dot_product(uc,m) )*m
  uc = 0.5_dp*( uc + uf )                   ! R u is linear in u: mean force = force of the mean velocity
  fv(1) = por_R(1,ic)*uc(1) + por_R(2,ic)*uc(2) + por_R(3,ic)*uc(3) - por_Sx(1,ic)
  fv(2) = por_R(2,ic)*uc(1) + por_R(4,ic)*uc(2) + por_R(5,ic)*uc(3) - por_Sx(2,ic)
  fv(3) = por_R(3,ic)*uc(1) + por_R(5,ic)*uc(2) + por_R(6,ic)*uc(3) - por_Sx(3,ic)
  por_force_half = -dot_product( fv, m )

end function


!***********************************************************************************************************************************
function por_bnd_offset( ib, iface, ijp, off ) result( isporous )
!
!  Boundary pressure of a porous cell at a non-pressure boundary (wall, symmetry, inlet, ...): the momentum balance
!  normal to the face, dp/dn = f.m with the resistance force f = -(R u - Sx), gives p_b = p_P + d_P <f.m> (half cell
!  mean, por_force_half, with the normal velocity of the boundary mass flux). Zero
!  gradient extrapolation (p_b = p_P) would miss the force normal to the boundary, e.g. the off-diagonal resistance
!  of an anisotropic medium next to a symmetry plane, and spoil the gradient of the boundary cells.
!  Returns .false. (off unchanged) for non-porous cells and pressure, periodic and empty boundaries.
!
  use variables, only: den, flmass

  implicit none

  integer, intent(in) :: ib, iface, ijp
  real(dp), intent(inout) :: off
  logical :: isporous
  real(dp) :: m(3), are, dsp

  isporous = .false.
  if ( .not. porous ) return
  if ( .not. por_bfw ) return
  if ( por_zone(ijp) == 0 ) return
  if ( bctype(ib) == 'pressure' .or. bctype(ib) == 'periodic' .or. bctype(ib) == 'empty' .or. bctype(ib) == 'process' ) return
  isporous = .true.

  are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
  m = [ arx(iface), ary(iface), arz(iface) ]/are
  dsp = (xf(iface)-xc(ijp))*m(1) + (yf(iface)-yc(ijp))*m(2) + (zf(iface)-zc(ijp))*m(3)
  off = dsp*por_force_half( ijp, m, flmass(iface)/( den(ijp)*are ) )

end function


!***********************************************************************************************************************************
subroutine por_bnd_pressure( p )
!
!  Boundary pressure of porous cells at non-pressure boundaries, p_b = p_P + d_P f_P.m (see por_bnd_offset).
!  Called after bpres when the face pressures for the momentum equation are built (not for pressure corrections).
!
  implicit none

  real(dp), dimension(numTotal), intent(inout) :: p
  integer :: ib, i, iface, ijp
  real(dp) :: off

  if ( .not. porous ) return
  do ib = 1, numBoundaries
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      if ( por_bnd_offset( ib, iface, ijp, off ) ) p( iBndValueStart(ib) + i ) = p(ijp) + off
    enddo
  enddo

end subroutine


!***********************************************************************************************************************************
subroutine por_time_advance
!
!  Fouling state of the zones over the time step that is about to be computed, with the rates of the last (converged) state:
!  exact solution of the linear equations
!    dm/dt = J - lambda_s m,          J = k_dep max(u_n,0)
!    dbeta/dt = k - (k + lambda_p) beta,   k = k_plug max(u_n,0)
!
  implicit none

  integer :: inp, iz
  real(dp) :: J, ls, lp, kk, L, x, xeq, dt, ex

  if ( .not. ltransient ) return
  dt = timestep

  do inp=1,numCells

    iz = por_zone(inp)
    if ( iz == 0 ) cycle

    ! Deposit
    J = por_kdep(iz)*max( por_un(inp), 0.0_dp )
    ls = 0.0_dp
    if ( por_ks(iz) > 0.0_dp ) ls = por_ks(iz)*max( (por_tauh(inp)-por_tauc(iz))/por_tauref(iz), 0.0_dp )**por_ns(iz)
    x = por_md(inp)
    if ( ls > 0.0_dp ) then
      xeq = J/ls
      ex = exp( -ls*dt )
      x = xeq + ( x - xeq )*ex
    else
      x = x + J*dt
    endif
    por_md(inp) = max( x, 0.0_dp )

    ! Blocked fraction
    kk = por_kplug(iz)*max( por_un(inp), 0.0_dp )
    lp = 0.0_dp
    if ( por_kp(iz) > 0.0_dp ) lp = por_kp(iz)*max( (abs(por_dpw(inp))-por_dpc(iz))/por_dpref(iz), 0.0_dp )**por_np(iz)
    L = kk + lp
    x = por_beta(inp)
    if ( L > 0.0_dp ) then
      xeq = kk/L
      x = xeq + ( x - xeq )*exp( -L*dt )
    endif
    por_beta(inp) = min( max( x, 0.0_dp ), por_betaMax )

  enddo

end subroutine


!***********************************************************************************************************************************
subroutine por_monitor( force )
!
!  One line of porous_history.dat: zone flow rates, mean wall pressure drop (flow weighted), max hole Re and shear, mean
!  blockage; mass flow, volume flow, area and mass averaged static and total pressure and concentration on the monitored
!  patches. In steady runs every por_monFreq calls unless force.
!
  use variables, only: u, v, w, p, den, flmass, con

  implicit none

  logical, intent(in) :: force
  integer :: iz, inp, k, ib, i, iface, ijp, ijb
  real(dp) :: Q(POR_MAXZ), dpq(POR_MAXZ), qw(POR_MAXZ), remax(POR_MAXZ), tmax(POR_MAXZ), bet(POR_MAXZ)
  real(dp) :: md, qv, pa, aa, pm, p0m, cm, wm, are, rf

  ncall = ncall + 1
  if ( .not. ltransient .and. .not. force .and. mod(ncall-1,max(por_monFreq,1)) /= 0 ) return

  Q = 0.0_dp; dpq = 0.0_dp; qw = 0.0_dp; remax = 0.0_dp; tmax = 0.0_dp; bet = 0.0_dp
  do inp=1,numCells
    iz = por_zone(inp)
    if ( iz == 0 ) cycle
    Q(iz) = Q(iz) + por_un(inp)*vol(inp)
    dpq(iz) = dpq(iz) + por_dpw(inp)*abs(por_un(inp))*vol(inp)
    qw(iz) = qw(iz) + abs(por_un(inp))*vol(inp)
    remax(iz) = max( remax(iz), por_Reh(inp) )
    tmax(iz) = max( tmax(iz), por_tauh(inp) )
    bet(iz) = bet(iz) + por_beta(inp)*vol(inp)
  enddo

  ! Global zone values
  Q = par_sum( Q );  dpq = par_sum( dpq );  qw = par_sum( qw );  bet = par_sum( bet )
  do iz=1,por_nzones
    remax(iz) = par_max( remax(iz) );  tmax(iz) = par_max( tmax(iz) )
  enddo
  if ( myid == 0 ) write(hist_unit,'(i8,es16.8)',advance='no') itime, time
  do iz=1,por_nzones
    if ( por_h(iz) > 0.0_dp ) Q(iz) = Q(iz)/por_h(iz)
    if ( myid == 0 ) write(hist_unit,'(5es16.8)',advance='no') Q(iz), dpq(iz)/max(qw(iz),1.0e-300_dp), remax(iz), tmax(iz), &
                                               bet(iz)/max(zone_vol(iz),1.0e-300_dp)
  enddo

  do k=1,nmon
    ib = imon(k)
    md = 0.0_dp; qv = 0.0_dp; pa = 0.0_dp; aa = 0.0_dp; pm = 0.0_dp; p0m = 0.0_dp; cm = 0.0_dp; wm = 0.0_dp
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
      rf = den(ijp)
      md = md + flmass(iface)
      qv = qv + flmass(iface)/rf
      pa = pa + p(ijb)*are
      aa = aa + are
      pm  = pm  + p(ijb)*abs(flmass(iface))
      p0m = p0m + ( p(ijb) + 0.5_dp*rf*(u(ijb)**2+v(ijb)**2+w(ijb)**2) )*abs(flmass(iface))
      if ( por_withCon ) cm = cm + con(ijb)*abs(flmass(iface))
      wm = wm + abs(flmass(iface))
    enddo
    md = par_sum( md ); qv = par_sum( qv ); pa = par_sum( pa ); aa = par_sum( aa ); pm = par_sum( pm )
    p0m = par_sum( p0m ); cm = par_sum( cm ); wm = par_sum( wm )
    wm = max( wm, 1.0e-300_dp )
    if ( myid == 0 ) write(hist_unit,'(6es16.8)',advance='no') md, qv, pa/max(aa,1.0e-300_dp), pm/wm, p0m/wm, cm/wm
  enddo
  if ( myid == 0 ) then
    write(hist_unit,*)
    flush(hist_unit)
  endif

end subroutine


!***********************************************************************************************************************************
subroutine por_write_profiles
!
!  Distributions along the axis of every zone (cylinder: por_axis, otherwise por_dir) in porous_profile_<name>.dat.
!  Per bin: s, cell volume, flow per unit length q' = sum(u_n V)/h/ds [m2/s], volume averages of u_n, dp_w, V_h, Re_h,
!  tau_h, gamma_h, beta, m_d and of the concentration (mean age).
!
  use variables, only: con

  implicit none

  integer, parameter :: NQ = 11
  integer :: iz, inp, nb, ib, iu, k
  real(dp) :: ax(3), s, smin, smax, ds, cv(3)
  real(dp), allocatable :: acc(:,:)

  do iz=1,por_nzones

    nb = por_nbins(iz)
    if ( nb <= 0 ) cycle
    if ( trim(por_shape(iz)) == 'cylinder' .or. trim(por_frame(iz)) == 'radial' ) then
      ax = por_axis(:,iz)
    else
      ax = por_dir(:,iz)
    endif

    smin = huge(1.0_dp); smax = -huge(1.0_dp)
    do inp=1,numCells
      if ( por_zone(inp) /= iz ) cycle
      cv = [ xc(inp), yc(inp), zc(inp) ] - por_center(:,iz)
      s = dot_product( cv, ax )
      smin = min( smin, s ); smax = max( smax, s )
    enddo
    smin = par_min( smin );  smax = par_max( smax )
    if ( smax < smin ) cycle
    ds = max( (smax-smin)/nb, small )
    smax = smin + nb*ds

    allocate( acc(0:NQ,nb) )
    acc = 0.0_dp
    do inp=1,numCells
      if ( por_zone(inp) /= iz ) cycle
      cv = [ xc(inp), yc(inp), zc(inp) ] - por_center(:,iz)
      s = dot_product( cv, ax )
      ib = min( max( int( (s-smin)/ds ) + 1, 1 ), nb )
      acc(0,ib) = acc(0,ib) + vol(inp)
      acc(1,ib) = acc(1,ib) + por_un(inp)*vol(inp)
      acc(2,ib) = acc(2,ib) + por_un(inp)*vol(inp)
      acc(3,ib) = acc(3,ib) + por_dpw(inp)*vol(inp)
      acc(4,ib) = acc(4,ib) + por_Vh(inp)*vol(inp)
      acc(5,ib) = acc(5,ib) + por_Reh(inp)*vol(inp)
      acc(6,ib) = acc(6,ib) + por_tauh(inp)*vol(inp)
      acc(7,ib) = acc(7,ib) + por_gamh(inp)*vol(inp)
      acc(8,ib) = acc(8,ib) + por_beta(inp)*vol(inp)
      acc(9,ib) = acc(9,ib) + por_md(inp)*vol(inp)
      if ( por_withCon ) acc(10,ib) = acc(10,ib) + con(inp)*vol(inp)
      acc(11,ib) = acc(11,ib) + 1.0_dp
    enddo

    do k=0,NQ
      acc(k,:) = par_sum( acc(k,:) )
    enddo
    if ( myid /= 0 ) then
      deallocate( acc )
      cycle
    endif
    open( newunit=iu, file=trim(case_dir)//'porous_profile_'//trim(por_name(iz))//'.dat', status='replace' )
    write(iu,'(a,i0,a,es16.8)') '# porous zone ', iz, ' '//trim(por_name(iz))//', time ', time
    write(iu,'(a,3es14.6)') '# axis direction ', ax
    write(iu,'(a)') '# s[m] V[m3] q[m2/s] un[m/s] dpw[Pa] Vh[m/s] Reh[-] tauh[Pa] gamh[1/s] beta[-] md[kg/m2] C ncells'
    do ib=1,nb
      if ( acc(0,ib) <= 0.0_dp ) cycle
      acc(1,ib) = acc(1,ib)/ds
      if ( por_h(iz) > 0.0_dp ) acc(1,ib) = acc(1,ib)/por_h(iz)
      do k=2,10
        acc(k,ib) = acc(k,ib)/acc(0,ib)
      enddo
      write(iu,'(12es15.7,i8)') smin+(ib-0.5_dp)*ds, (acc(k,ib),k=0,10), nint(acc(11,ib))
    enddo
    close(iu)
    deallocate( acc )

  enddo

end subroutine


!***********************************************************************************************************************************
subroutine por_prepare_output
!
!  Output fields with boundary values equal to the values in the boundary cells.
!
  implicit none
  integer :: k, i, ib, iface

  por_out = 0.0_dp
  por_out(1:numCells,1) = real( por_zone(1:numCells), dp )
  por_out(1:numCells,2) = por_un
  por_out(1:numCells,3) = por_dpw
  por_out(1:numCells,4) = por_Vh
  por_out(1:numCells,5) = por_Reh
  por_out(1:numCells,6) = por_tauh
  por_out(1:numCells,7) = por_gamh
  por_out(1:numCells,8) = por_beta
  por_out(1:numCells,9) = por_md

  do ib=1,numBoundaries
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      do k=1,POR_NOUT
        por_out( iBndValueStart(ib)+i, k ) = por_out( owner(iface), k )
      enddo
    enddo
  enddo

end subroutine


!***********************************************************************************************************************************
subroutine por_write_restart
  integer :: iu
  open( newunit=iu, file='porous.restart', form='unformatted', access='stream', status='replace' )
  write(iu) numCells
  write(iu) por_beta, por_md
  close(iu)
end subroutine


subroutine por_read_restart
  integer :: iu, n
  logical :: ex
  inquire( file='porous.restart', exist=ex )
  if ( .not. ex ) then
    write(6,'(a)') ' *** Porous media: lread = T but porous.restart does not exist, initial fouling state is used.'
    return
  endif
  open( newunit=iu, file='porous.restart', form='unformatted', access='stream', status='old' )
  read(iu) n
  if ( n /= numCells ) call por_error('porous.restart belongs to another mesh')
  read(iu) por_beta, por_md
  close(iu)
  write(6,'(a)') '  Porous media: fouling state read from porous.restart.'
end subroutine

end module
