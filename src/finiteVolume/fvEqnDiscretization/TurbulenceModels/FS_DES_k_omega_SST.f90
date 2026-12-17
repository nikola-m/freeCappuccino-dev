module FS_DES_k_omega_SST
!
! FS-DES: Fjortoft-shielded Detached Eddy Simulation with the SST k-omega model.
!
! DDES in which the shielding function f_d (built from the wall distance) is replaced by a flow-based trigger of inviscid
! shear-layer instability. By Rayleigh's and Fjortoft's criteria a shear layer can roll up (Kelvin-Helmholtz) only if the
! vorticity magnitude has an interior maximum. Attached zero pressure gradient boundary layers have vorticity decreasing
! monotonically from the wall; free shear layers, wakes, separated shear layers - and resolved vortex cores - have a maximum.
! The sign of the curvature of Omega = |omega| detects it:
!
!   Pi   = Omega lap(Omega) / ( |grad Omega|^2 + (c_r Omega/L_t)^2 ),   L_t = sqrt(k)/(c_mu^1/4 omega)
!          Pi = 2 in a log layer (Omega ~ 1/y), Pi -> -inf at a maximum of Omega.
!   f_Pi = tanh( max(-Pi,0)^p ) * tanh( (nu_t/(c_nu nu))^2 ) * min( Omega/(sqrt(beta*) omega), 1 )
!          second factor: no trigger in the viscous sublayer; third: no trigger where the vorticity is insignificant compared
!          with the turbulence frequency (uniform core flow, free stream: Pi there is the curvature of numerical noise).
!          In equilibrium shear Omega/(sqrt(beta*) omega) is about 11, so the factor is 1 in any real shear layer.
!
!   l_FSDES = L_RANS - f_Pi max( 0, L_RANS - C_DES Delta ),   L_RANS = sqrt(k)/(beta* omega),  Delta = max cell edge
!   D_k = rho k^3/2 / l_FSDES
!
! The trigger contains neither the wall distance nor the grid size: it only permits the LES mode, the grid decides it
! (C_DES Delta < L_RANS). lap(Omega) is evaluated with the poor man's curvature stencil of 'curvature_sensor'.
! The SST blending functions F1, F2 still use the wall distance.
!
! Mode 2 (fs_mode = 2, or FS_MODE=2): f_d = max( f_d,DDES , f_Pi ). Away from walls the DDES shield is open anyway (f_d = 1),
! so mode 1 is more RANS-like than DDES in free shear flows (LES mode only at vorticity maxima, measured in a mixing layer:
! mean nu_t/nu 68 vs 22 for DDES); mode 2 keeps DDES there and lets the trigger open the shield near walls where the
! vorticity maximum lifts off (separation). Mode 2 uses the wall distance through f_d,DDES.
!
! Use in transient simulations.
!
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use k_omega_SST, only: sst_blending, sst_production, sst_solve, sst_f1, sst_max_edge_length, modify_mu_eff, &
                         sst_bettast, sst_cmu25, modify_viscosity_inlet_k_omega_sst
  use curvature_sensor, only: pm_laplacian_scalar
  use mpi_module, only: halo_exchange, fine_halo, par_sum, par_min, par_max

  implicit none

  real(dp), parameter :: cdes1 = 0.78_dp
  real(dp), parameter :: cdes2 = 0.61_dp

  real(dp) :: c_r = 0.1_dp      ! Regularisation of Pi where grad Omega -> 0
  real(dp) :: c_nu = 10.0_dp    ! Viscous gate nu_t/nu
  real(dp) :: p_pi = 2.0_dp     ! Exponent of the trigger
  integer :: fs_mode = 1        ! 1: f_d = f_Pi (pure, no wall distance in the switch)
                                ! 2: f_d = max( f_d,DDES , f_Pi ) (DDES with the shield opened by the trigger)
                                ! Environment variable FS_MODE=2 selects mode 2 at run time.
  real(dp), parameter :: cd1 = 20.0_dp
  integer, parameter :: cd2 = 3

  real(dp), dimension(:), allocatable :: hmax, fpi, pisens, om, lapom
  real(dp), dimension(:,:), allocatable :: gom
  integer :: ncalls = 0

  private

  public :: modify_viscosity_FS_DES_k_omega_sst, modify_viscosity_inlet_FS_DES_k_omega_sst
  public :: fpi, pisens, c_r, c_nu, p_pi, fs_mode

contains


subroutine modify_viscosity_FS_DES_k_omega_sst
  implicit none

  character(len=8) :: env
  integer :: st

  if ( .not. allocated(hmax) ) then
    allocate( hmax(numCells), fpi(numCells), pisens(numCells), om(numTotal), lapom(numCells), gom(3,numTotal) )
    call sst_max_edge_length( hmax )
    call get_environment_variable( 'FS_MODE', env, status=st )
    if ( st == 0 ) read(env,*) fs_mode
    write(*,'(a,i2)') '  FS-DES mode: ', fs_mode
  endif

  call sst_blending
  call fs_trigger
  call sst_production
  call sst_solve( kdest_fsdes )
  call modify_mu_eff

end subroutine


subroutine fs_trigger
!
! Evaluate Pi and f_Pi from the current vorticity magnitude.
!
  implicit none
  integer :: inp, ib, i, iface, ijb, nact
  real(dp) :: lt, nut, gm2, fdump

  om(1:numCells) = Vorticity(1:numCells)
  do ib=1,numBoundaries         ! boundary value of Omega: the owner cell value (zero gradient)
    if ( bctype(ib) == 'process' ) cycle     ! halo slots: values of the neighbouring subdomain, exchanged below
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      om(ijb) = om(owner(iface))
    enddo
  enddo

  call halo_exchange( fine_halo, om )
  call grad( om, gom )
  call pm_laplacian_scalar( om, gom, lapom )

  nact = 0
  do inp=1,numCells
    lt = sqrt(max(te(inp),small))/(sst_cmu25*max(ed(inp),small))
    gm2 = sum(gom(:,inp)**2)
    pisens(inp) = om(inp)*lapom(inp)/( gm2 + (c_r*om(inp)/lt)**2 + small )
    nut = max( (vis(inp)-viscos)/den(inp), 0.0_dp )
    fpi(inp) = tanh( max(-pisens(inp),0.0_dp)**p_pi ) * tanh( (nut/(c_nu*viscos/den(inp)))**2 ) &
             * min( om(inp)/(sqrt(sst_bettast)*max(ed(inp),small)), 1.0_dp )
    if ( fpi(inp) > 0.5_dp ) nact = nact + 1
  enddo

  ncalls = ncalls + 1
  if ( mod(ncalls,50) == 1 ) then
    write(*,'(a,f6.2,a,f9.2,a,f9.2)') '  FS-DES: cells with f_Pi > 0.5: ',100.0_dp*par_sum(nact)/par_sum(numCells), &
                                      ' %,  min Pi: ',par_min(minval(pisens)),',  max Pi: ',par_max(maxval(pisens))
    if ( fdump_on() ) then
      open(unit=78,file='fsdes_dump.txt')
      do inp=1,numCells
        fdump = (vis(inp)-viscos)/viscos
        write(78,'(8es14.6)') xc(inp), yc(inp), zc(inp), om(inp), pisens(inp), fpi(inp), fdump, walldistance(inp)
      enddo
      close(78)
    endif
  endif

end subroutine


logical function fdump_on()
  implicit none
  character(len=8) :: env
  integer :: st
  call get_environment_variable( 'FS_DUMP', env, status=st )   ! FS_DUMP=1: write fsdes_dump.txt every 50 calls
  fdump_on = ( st == 0 )
end function


function kdest_fsdes( inp ) result( c )
!
! Destruction of k, D_k = c k = rho k^3/2/l_FSDES, implicit coefficient c = rho sqrt(k)/l_FSDES.
!
  implicit none
  integer, intent(in) :: inp
  real(dp) :: c
  real(dp) :: cdes, lenles, lenrans, l, fd, rd, vist

  cdes = cdes1*sst_f1(inp) + cdes2*(1.0_dp-sst_f1(inp))
  lenles = cdes*hmax(inp)
  lenrans = sqrt(te(inp))/(sst_bettast*ed(inp))

  if ( fs_mode == 2 ) then
    vist = (vis(inp)-viscos)/den(inp)
    rd = ( vist + viscos/den(inp) ) &
       / ( CAPPA**2 * walldistance(inp)**2 * sqrt( 0.5_dp*(magStrain(inp)**2+Vorticity(inp)**2) ) + small )
    fd = max( 1.0_dp - tanh( (cd1*rd)**cd2 ), fpi(inp) )
  else
    fd = fpi(inp)
  endif

  l = lenrans - fd*max(0.0_dp, lenrans-lenles)

  c = den(inp)*sqrt(te(inp))/(l+small)

end function


subroutine modify_viscosity_inlet_FS_DES_k_omega_sst
  implicit none
  call modify_viscosity_inlet_k_omega_sst
end subroutine


end module
