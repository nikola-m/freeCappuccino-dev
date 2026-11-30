module elast_parameters
!
! Purpose:
!   Parameters of the block-coupled finite volume solver for linear elasticity, application 'elasticity'.
!   All of them are read from the namelist 'elasticity_input' (see read_elasticity_input below and
!   examples/blockCoupledElasticity/QUICK_REFERENCE.md for the complete list).
!
! Description:
!   Small strains, small rotations, Hooke's law for an isotropic material (Cardiff et al. 2016, Eqs. 1-5):
!
!     sigma = mu grad(u) + mu grad(u)^T + lambda tr(grad(u)) I,    mu = E / (2 (1+nu)),
!     lambda = nu E / ((1+nu)(1-2 nu))   (3-D and plane strain),
!     lambda = nu E / ((1+nu)(1-nu))     (plane stress).
!
!   Boundary conditions are attached to the patches of polyMesh/boundary by name:
!
!     'displacement' : fixed displacement of the boundary-face centre, u_b = U_b,           Eq. (17)
!     'traction'     : prescribed traction T_b [Pa], F_b(u) = T_b |S_b|,                    Eq. (18)
!     'pressure'     : normal pressure p [Pa] acting on the body, T_b = -p n,
!     'symmetry'     : zero normal displacement, zero normal gradient of tangential one,    Eqs. (20,21)
!     'free'         : traction-free surface (default for every patch that is not listed).
!
!   Patches of type 'empty' or 'symmetry' in polyMesh/boundary which are not listed get 'symmetry': this is how a
!   one-cell-thick 2-D mesh becomes a plane-strain (or plane-stress) problem.
!
!   For testing, a patch may use a 'linear' displacement field u = u0 + G x instead of a uniform value: a displacement patch
!   takes u_b = u0 + G x_b, a traction patch takes the exact traction n.sigma(G). A solution which is a linear function
!   of the coordinates is then reproduced to round-off on every mesh (patch test), see elast_post.
!
! Reference:
!   P. Cardiff, Z. Tukovic, H. Jasak, A. Ivankovic, A block-coupled Finite Volume methodology for linear elasticity
!   and unstructured meshes, Computers and Structures 175 (2016) 100-122.
!
use types
use parameters, only: mesh_format

implicit none

!
! > Boundary condition kinds
!
integer, parameter :: bc_free         = 1
integer, parameter :: bc_displacement = 2
integer, parameter :: bc_traction     = 3
integer, parameter :: bc_pressure     = 4
integer, parameter :: bc_symmetry     = 5

integer, parameter :: nbcmax = 30   ! Max number of patches in the namelist

!
! > Case
!
character(len=70) :: title = 'elasticity'

!
! > Material (uniform): Young's modulus [Pa], Poisson's ratio [-]
!
real(dp) :: E_young  = 200.0e9_dp
real(dp) :: nu_poisson = 0.3_dp
logical  :: plane_stress = .false.         ! F: 3-D / plane strain, T: plane stress Lame coefficient lambda
real(dp) :: body_force(3) = 0.0_dp         ! Body force per unit volume [N/m3], e.g. (0,-rho*g,0)

!
! > Boundary conditions, patches are matched to polyMesh/boundary by bc_patch(i) == bcname(ib)
!
character(len=30) :: bc_patch(nbcmax) = ' '
character(len=14) :: bc_type(nbcmax)  = ' '       ! 'displacement', 'traction', 'pressure', 'symmetry', 'free'
real(dp) :: bc_value(3,nbcmax) = 0.0_dp           ! U_b [m] or T_b [Pa]; for 'pressure' the first component is p
logical  :: bc_linear(nbcmax) = .false.           ! Use the linear field below instead of bc_value

real(dp) :: linear_u0(3) = 0.0_dp                 ! Linear field u_i = linear_u0(i) + sum_j G_ij x_j
real(dp) :: linear_G(9)  = 0.0_dp                 ! G_ij = d u_i / d x_j, row by row: G11 G12 G13 G21 G22 G23 G31 G32 G33

!
! > Discretisation
!
character(len=20) :: pc_weighting = 'arithmetic'  ! Weights of the point-cell neighbours in the least squares
                                                  ! interpolation: 'arithmetic', 'inverse_distance', 'inverse_distance_sq'
logical :: nonorth_correction = .true.            ! Implicit non-orthogonal correction (F: orthogonal approximation only)

!
! > Linear solver
!
character(len=12) :: linear_solver = 'bicgstab'   ! 'bicgstab', 'gmres', 'amg' (FGMRES + 3x3 block AMG), 'direct' (dense LU, small cases)
character(len=12) :: preconditioner = 'ilu0'      ! 'ilu0' (block ILU(0)), 'jacobi' (3x3 block Jacobi), 'none'
real(dp) :: solver_tol = 1.0e-10_dp               ! Relative drop of the residual norm
real(dp) :: solver_tol_abs = 1.0e-30_dp           ! Absolute residual norm (of the block-diagonally scaled system)
integer  :: solver_maxit = 2000                   ! Max number of iterations
integer  :: gmres_restart = 40                    ! Restart length of GMRES(m)

!
! > Algebraic multigrid ('amg' solver): strength threshold, smoother ('ilu0' or 'gs'), cycle (1 = V, 2 = W),
!   pre- and post-smoothing sweeps, coarse-grid over-correction factor, size of the dense coarsest level, FGMRES restart
!
real(dp) :: amg_strength = 0.25_dp
character(len=8) :: amg_smooth = 'ilu0'
integer  :: amg_cycle_type = 2
integer  :: amg_sweeps = 1
real(dp) :: amg_overcorr = 1.0_dp
integer  :: amg_coarse_rows = 16
integer  :: amg_restart = 100                      ! Restart length of the FGMRES(m) outer iteration (40 is clearly worse)

!
! > Output
!
logical  :: write_vtk = .true.                    ! vtk/elasticity.vtu and vtk/elasticity.dat
character(len=30) :: sample_patches(10) = ' '     ! Patches whose boundary-face values are written to sample_<patch>.dat
logical  :: check_linear_field = .false.          ! Compare the solution with the exact linear field (patch test)

character(len=40) :: input_file = 'elasticity.nml'

namelist /elasticity_input/ title, mesh_format, &
                            E_young, nu_poisson, plane_stress, body_force, &
                            bc_patch, bc_type, bc_value, bc_linear, linear_u0, linear_G, &
                            pc_weighting, nonorth_correction, &
                            linear_solver, preconditioner, solver_tol, solver_tol_abs, solver_maxit, gmres_restart, &
                            amg_strength, amg_smooth, amg_cycle_type, amg_sweeps, amg_overcorr, amg_coarse_rows, amg_restart, &
                            write_vtk, sample_patches, check_linear_field

contains


subroutine read_elasticity_input
!
! Purpose:
!   Reads namelist 'elasticity_input' from the file whose name is given as the first command line argument
!   (default 'elasticity.nml') and checks the options.
!
  use utils, only: get_unit

  implicit none

  integer :: input_unit, ios
  character(len=200) :: msg

  if ( command_argument_count() > 0 ) call get_command_argument(1, input_file)

  mesh_format = 'nativeMesh'

  call get_unit( input_unit )
  open( unit=input_unit, file=trim(input_file), status='old', action='read', iostat=ios )
  if ( ios /= 0 ) then
    write(*,'(a)') '  elasticity: cannot open input file '//trim(input_file)
    stop
  endif

  read( input_unit, nml=elasticity_input, iostat=ios, iomsg=msg )
  if ( ios /= 0 ) then
    write(*,'(a)') '  elasticity: error reading namelist elasticity_input: '//trim(msg)
    stop
  endif
  close( input_unit )

  if ( E_young <= 0.0_dp ) call input_error( 'E_young must be positive' )
  if ( nu_poisson <= -1.0_dp .or. nu_poisson >= 0.5_dp ) call input_error( 'nu_poisson must be in (-1, 0.5)' )

  select case ( trim(pc_weighting) )
    case ( 'arithmetic', 'inverse_distance', 'inverse_distance_sq' )
    case default
      call input_error( "pc_weighting must be 'arithmetic', 'inverse_distance' or 'inverse_distance_sq'" )
  end select

  select case ( trim(linear_solver) )
    case ( 'bicgstab', 'gmres', 'amg', 'direct' )
    case default
      call input_error( "linear_solver must be 'bicgstab', 'gmres', 'amg' or 'direct'" )
  end select

  select case ( trim(preconditioner) )
    case ( 'ilu0', 'jacobi', 'none' )
    case default
      call input_error( "preconditioner must be 'ilu0', 'jacobi' or 'none'" )
  end select

  if ( gmres_restart < 2 ) call input_error( 'gmres_restart must be at least 2' )

  select case ( trim(amg_smooth) )
    case ( 'ilu0', 'gs' )
    case default
      call input_error( "amg_smooth must be 'ilu0' or 'gs'" )
  end select
  if ( amg_cycle_type < 1 .or. amg_cycle_type > 2 ) call input_error( 'amg_cycle_type must be 1 (V) or 2 (W)' )
  if ( amg_restart < 2 ) call input_error( 'amg_restart must be at least 2' )
  if ( amg_sweeps < 1 .or. amg_coarse_rows < 1 ) call input_error( 'amg_sweeps and amg_coarse_rows must be positive' )

end subroutine


subroutine input_error( message )
  implicit none
  character(len=*), intent(in) :: message
  write(*,'(a)') '  elasticity: input error: '//message
  stop
end subroutine


subroutine lame_coefficients( E, nu, mu, lam )
!
! Purpose:
!   Lame coefficients from Young's modulus and Poisson's ratio, Eqs. (3) and (4) of the paper.
!
  implicit none
  real(dp), intent(in)  :: E, nu
  real(dp), intent(out) :: mu, lam

  mu = E / ( 2.0_dp*(1.0_dp + nu) )

  if ( plane_stress ) then
    lam = nu*E / ( (1.0_dp + nu)*(1.0_dp - nu) )
  else
    lam = nu*E / ( (1.0_dp + nu)*(1.0_dp - 2.0_dp*nu) )
  endif

end subroutine

end module elast_parameters
