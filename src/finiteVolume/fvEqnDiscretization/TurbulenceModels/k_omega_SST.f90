module k_omega_SST
!
! Implementation of k-omega Shear Stress Transport (SST) two equation turbulence model.
!
! The transport equations are assembled and solved by the engine of 'turb_transport', the wall treatment is in 'turb_wall'
! (Menter's automatic wall treatment). This module provides what is specific to the SST model:
!
!    k:      P_k - rho beta* k omega                               (P_k limited to 10 beta* rho k omega)
!    omega:  alpha P_k/nu_t - rho beta omega^2 + 2(1-F1) rho sigma_w2 (grad k . grad omega)/omega
!
! with the blending function F1, the eddy viscosity mu_t = rho a1 k/max(a1 omega, S F2), and the model coefficients.
! It is organised so that the models that differ from SST in a term only can use it:
!
!    sst_blending, sst_production, sst_solve( kdest )     - DDES, IDDES: the destruction of k, rho k^3/2/l, with the hybrid
!                                                           length scale l instead of rho beta* k omega (optional argument),
!    the coefficients 'sstc'                              - EARSM k-omega (different constants, cross-diffusion term),
!                                                           which also computes its own production.
!
! REFERENCES:
!     * ANSYS FLUENT Theory Guide
!     * Menter, F. R., "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications",
!       AIAA Journal, Vol. 32, No. 8, August 1994, pp. 1598-1605.
!     * Menter, F. R., Kuntz, M., and Langtry, R., "Ten Years of Industrial Experience with the SST Turbulence Model",
!       Turbulence, Heat and Mass Transfer 4, ed: K. Hanjalic, Y. Nagano, and M. Tummers, Begell House, Inc., 2003, pp. 625 - 632.
!
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use TurbModelData, only: TurbModel
  use turb_transport
  use turb_wall

  implicit none

  logical :: LowRe = .false. ! Has to be set in calling routine or in main program.

  ! Model coefficients which differ between the members of the SST family (the EARSM models set them)
  type :: sst_coefficients
    real(dp) :: sigmk1, sigmk2, sigmom1, sigmom2, betai1, betai2, alpha1, alpha2
    logical  :: wj_crossdiff  ! Cross-diffusion term of the Wallin-Johansson EARSM, (0.4+0.6 F1) rho/omega max( grad k . grad omega, 0 )
  end type

  ! SST-2003 coefficients. (SST-1994: alpha_i = beta_i/beta* - kappa^2/(sqrt(beta*) sigma_wi); the first value of the 2003 version
  ! is higher by approximately 0.43 %, the second lower by less than 0.08 %.)
  type(sst_coefficients) :: sstc = sst_coefficients( 0.85_dp, 1.0_dp, 0.5_dp, 0.856_dp, &
                                                      0.075_dp, 0.0828_dp, 5.0_dp/9.0_dp, 0.44_dp, .false. )

  ! Turbulence model constants
  real(dp), parameter :: BETTAST = 0.09_dp
  real(dp), parameter :: A1 = 0.31_dp
  real(dp), parameter :: C3 = 1.44_dp

  ! Derived constants
  real(dp), parameter :: CMU25 = sqrt(sqrt(BETTAST))

  real(dp), dimension(:), allocatable :: fsst                 ! Blending function F1
  real(dp), dimension(:), allocatable :: suv, spv, dif, fixval
  logical, dimension(:), allocatable :: fixed

  abstract interface
    function sst_kdest_interface( inp ) result( c )
      import :: dp
      integer, intent(in) :: inp
      real(dp) :: c   ! Implicit coefficient of the destruction of k per unit volume, D_k = c k;  rho beta* omega for SST.
    end function
  end interface

  private

  public :: LowRe
  public :: modify_viscosity_k_omega_sst
  public :: modify_viscosity_inlet_k_omega_sst
  public :: modify_mu_eff ! Eddy viscosity with automatic wall treatment - reused by the transition model and DDES/IDDES
  public :: sst_coefficients, sstc, sst_kdest_interface
  public :: sst_bettast, sst_cmu25
  public :: sst_blending, sst_production, sst_solve, sst_f1, sst_max_edge_length

  real(dp), parameter :: sst_bettast = bettast
  real(dp), parameter :: sst_cmu25 = cmu25

contains


subroutine modify_viscosity_k_omega_sst()
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  call sst_blending    ! F1 first, then k and omega
  call sst_production
  call sst_solve
  call modify_mu_eff

end subroutine


pure function sst_f1( inp ) result( f1 )
  implicit none
  integer, intent(in) :: inp
  real(dp) :: f1
  f1 = fsst(inp)
end function


subroutine sst_blending
!
! Menter's F1 blending function.
!
! It is needed by the k equation (diffusion coefficient, hybrid length scale) as well as by the omega equation, so it has to be
! evaluated BEFORE the k equation is assembled. (It used to be computed inside the omega branch, i.e. after the k equation:
! the k equation used F1 of the previous iteration and, in the very first call, an uninitialised array.)
!
  implicit none
  integer :: inp
  real(dp) :: wldist, domegapl, ksi

  if ( .not. allocated(fsst) ) then
    allocate( fsst(numTotal) )
    fsst = 0.0_dp
    write(*,'(a)') ' '
    write(*,'(a)') '  **Allocated SST blending function.'
    write(*,'(a)') ' '
  endif

  call grad(te,dTEdxi)
  call grad(ed,dEDdxi)

  do inp=1,numCells

    wldist = walldistance(inp)

    ! Cross-diffusion limited from below, CD_kw+ = max( 2 rho sigma_w2 (1/w) grad(k).grad(w), 1e-10 ) (Menter 1994/2003).
    domegapl = max( 2*den(inp)*sstc%sigmom2/(ed(inp)+small) * sum(dTEdxi(:,inp)*dEDdxi(:,inp)), 1.0e-10_dp )

    ksi = min( max( sqrt(te(inp))/(BETTAST*wldist*ed(inp)+small),                 &
                    500.0_dp*viscos/den(inp)/(wldist**2*ed(inp)+small) ),         &
               4.0_dp*den(inp)*sstc%sigmom2*te(inp)/(domegapl*wldist**2) )

    fsst(inp) = tanh(ksi**4)

  enddo

end subroutine


subroutine sst_production
!
! Production of k, G = mu_t S^2 (S = sqrt(2 Sij Sij) is 'magStrain'), limited to 10 beta* rho k omega.
!
  implicit none
  integer :: inp
  real(dp) :: tmp

  do inp=1,numCells

    gen(inp) = abs(vis(inp)-viscos)*magStrain(inp)*magStrain(inp)

    ! Production limiter: 10*beta* = 0.9 (high-Re version)
    gen(inp) = min( gen(inp), 0.9_dp*den(inp)*te(inp)*ed(inp) )

    if ( LowRe ) then
      ! Low-Re version of Wilcox and SST k-omega
      tmp = 10*bettast*(4.0_dp/15.0_dp+(den(inp)*te(inp)/(8.0_dp*viscos*ed(inp)))**4) &
                      /(1.0_dp        +(den(inp)*te(inp)/(8.0_dp*viscos*ed(inp)))**4)
      gen(inp) = min( gen(inp), tmp*den(inp)*te(inp)*ed(inp) )
    endif

  enddo

end subroutine


subroutine sst_solve( kdest, qomega )
!
! Assemble and solve the k and omega equations of the SST family. The production 'gen' has to be evaluated (sst_production
! or the model's own) and F1 updated (sst_blending). 'kdest' is the optional destruction of k, 'qomega' an optional extra
! source of omega (volumetric, explicit).
!
  implicit none
  procedure(sst_kdest_interface), optional :: kdest
  real(dp), dimension(numCells), intent(in), optional :: qomega   ! Additional explicit source of omega per unit volume (SAS)

  integer :: inp
  real(dp) :: genp, genn, tmp, vist, alphasst, bettasst, alphast, domega, domegan, dkdw, xx

  if ( .not. allocated(suv) ) then
    allocate( suv(numCells), spv(numCells), dif(numTotal), fixval(numCells), fixed(numCells) )
  endif

  ! The freshest turbulent heat fluxes utt,vtt,wtt are needed for buoyancy - evaluate once, not inside the cell loop.
  if ( lbuoy ) call calcheatflux

  !
  ! Wall-function production in wall-adjacent cells in the log layer; in the viscous sublayer k keeps its own production.
  !
  call wall_apply_production( gen, WCRIT_YPLUS, cmu25 )

  !
  ! Turbulence kinetic energy
  !
  do inp=1,numCells

    genp = max(gen(inp),zero)
    genn = min(gen(inp),zero)

    suv(inp) = genp*vol(inp)

    ! Destruction, implicit
    if ( present(kdest) ) then
      spv(inp) = kdest(inp)*vol(inp)
    elseif ( LowRe ) then
      xx = (den(inp)*te(inp)/(8.0_dp*viscos*ed(inp)))**4
      tmp = BETTAST*(4.0_dp/15.0_dp+xx)/(1.0_dp+xx)
      spv(inp) = tmp*ed(inp)*den(inp)*vol(inp)
    else
      spv(inp) = bettast*ed(inp)*den(inp)*vol(inp)
    endif

    ! Negative production is moved to the lhs
    spv(inp) = spv(inp) - genn*vol(inp)/(te(inp)+small)

    if ( lbuoy ) call buoyancy_add( inp, den(inp)*vol(inp), te(inp), suv(inp), spv(inp) )

  enddo

  call sst_diffusivity( sstc%sigmk1, sstc%sigmk2 )

  call transport_scalar( te, dTEdxi, teo, teoo, 1, 'k', suv, spv, dif )
  resor(5) = TurbModel%Scalar(1)%resor

  !
  ! Specific dissipation rate
  !
  do inp=1,numCells

    genp = max(gen(inp),zero)
    genn = min(gen(inp),zero)

    vist = (vis(inp)-viscos)/den(inp)

    ! Production coefficient alpha_sst
    if ( LowRe ) then
      alphast = (0.024_dp+(den(inp)*te(inp))/(6.0_dp*viscos*ed(inp))) / (1.0_dp+(den(inp)*te(inp))/(6.0_dp*viscos*ed(inp)))
      tmp = sstc%alpha1/alphast*(1.0_dp/9.0_dp+(den(inp)*te(inp))/(2.95_dp*viscos*ed(inp))) &
                               /(1.0_dp       +(den(inp)*te(inp))/(2.95_dp*viscos*ed(inp)))
      alphasst = fsst(inp)*tmp + (1.0_dp-fsst(inp))*sstc%alpha2
    else
      alphasst = fsst(inp)*sstc%alpha1 + (1.0_dp-fsst(inp))*sstc%alpha2
    endif

    suv(inp) = alphasst*genp*vol(inp)/(vist+small)

    ! Cross-diffusion. SST keeps its sign (Menter 1994/2003, NASA TMR): the positive part is an explicit source,
    ! the negative part (a sink ~ omega) is implicit. (It used to be clipped at zero.)
    ! The Wallin-Johansson EARSM has its own form and clips it.
    dkdw = sum(dTEdxi(:,inp)*dEDdxi(:,inp))

    if ( sstc%wj_crossdiff ) then
      domega  = max( (0.4_dp+0.6_dp*fsst(inp))*den(inp)/(ed(inp)+small)*dkdw, 0.0_dp )
      domegan = 0.0_dp
    else
      domega  = 2*(1.0_dp-fsst(inp))*den(inp)*sstc%sigmom2/(ed(inp)+small)*dkdw
      domegan = min(domega,0.0_dp)
      domega  = max(domega,0.0_dp)
    endif

    suv(inp) = suv(inp) + domega*vol(inp)
    if ( present(qomega) ) suv(inp) = suv(inp) + qomega(inp)*vol(inp)

    ! Destruction coefficient beta_sst, destruction -beta rho omega^2 is implicit
    bettasst = fsst(inp)*sstc%betai1 + (1.0_dp-fsst(inp))*sstc%betai2

    spv(inp) = bettasst*den(inp)*ed(inp)*vol(inp) - domegan*vol(inp)/(ed(inp)+small)

    ! Negative value of production moved to lhs
    spv(inp) = spv(inp) - alphasst*genn*vol(inp)/(vist*ed(inp)+small)

    if ( lbuoy ) call buoyancy_add( inp, c3*den(inp)*ed(inp)*vol(inp)/(te(inp)+small), ed(inp), suv(inp), spv(inp) )

  enddo

  fixed = .false.
  fixval = 0.0_dp
  call wall_omega( fixed, fixval, cmu25, sstc%betai1 )

  call sst_diffusivity( sstc%sigmom1, sstc%sigmom2 )

  call transport_scalar( ed, dEDdxi, edo, edoo, 2, 'omega', suv, spv, dif, fixed=fixed, fixval=fixval )
  resor(6) = TurbModel%Scalar(2)%resor

end subroutine


subroutine sst_diffusivity( sig1, sig2 )
!
! Diffusivity of k or omega, mu + mu_t sigma(F1), sigma = F1 sig1 + (1-F1) sig2 at cells; at boundary faces the sigma of the
! owner cell (F1 is not defined there).
!
  implicit none
  real(dp), intent(in) :: sig1, sig2
  integer :: inp, ib, i, iface, ijp, ijb
  real(dp) :: sig

  do inp=1,numCells
    sig = fsst(inp)*sig1 + (1.0_dp-fsst(inp))*sig2
    dif(inp) = viscos + (vis(inp)-viscos)*sig
  enddo

  do ib=1,numBoundaries
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      sig = fsst(ijp)*sig1 + (1.0_dp-fsst(ijp))*sig2
      dif(ijb) = viscos + (vis(ijb)-viscos)*sig
    enddo
  enddo

end subroutine


subroutine sst_max_edge_length( hmax )
!
! Maximum edge length estimate of the cells, twice the largest distance between a cell centre and the centre of its faces.
! The LES length scale of DDES and IDDES.
!
  implicit none
  real(dp), dimension(numCells), intent(out) :: hmax
  integer :: i, ijp, ijn, iface
  real(dp) :: dpf

  hmax = 0.0_dp

  do iface=1,numInnerFaces
    ijp = owner(iface)
    ijn = neighbour(iface)

    dpf = sqrt( (xf(iface)-xc(ijp))**2 + (yf(iface)-yc(ijp))**2 + (zf(iface)-zc(ijp))**2 )
    hmax(ijp) = max( hmax(ijp), dpf )

    dpf = sqrt( (xf(iface)-xc(ijn))**2 + (yf(iface)-yc(ijn))**2 + (zf(iface)-zc(ijn))**2 )
    hmax(ijn) = max( hmax(ijn), dpf )
  enddo

  do i=1,numBoundaryFaces
    iface = numInnerFaces + i
    ijp = owner(iface)

    dpf = sqrt( (xf(iface)-xc(ijp))**2 + (yf(iface)-yc(ijp))**2 + (zf(iface)-zc(ijp))**2 )
    hmax(ijp) = max( hmax(ijp), dpf )
  enddo

  hmax = 2*hmax

end subroutine


subroutine modify_mu_eff
!
! Update turbulent and effective viscosity: cell values with the F2 limiter, boundary values, and the wall-face viscosity of
! the automatic wall treatment.
!
  implicit none
  integer :: inp
  real(dp) :: urf, wldist, etha, f2_sst, alphast, vist

  urf = TurbModel%urfVis

  do inp=1,numCells

    wldist = walldistance(inp)

    etha = max( 2*sqrt(te(inp))/(bettast*wldist*ed(inp)+small), (500*viscos/den(inp))/(wldist**2*ed(inp)+small) )
    f2_sst = tanh(etha*etha)

    vist = den(inp)*a1*te(inp)/(max(a1*ed(inp), magStrain(inp)*f2_sst)+small)

    if ( LowRe ) then
      ! Low-Re version: alpha* damping of the eddy viscosity
      alphast = (0.024_dp+(den(inp)*te(inp))/(6*viscos*ed(inp))) / (1.0_dp+(den(inp)*te(inp))/(6*viscos*ed(inp)))
      vist = den(inp)*te(inp)/(ed(inp)+small) * 1.0_dp/max(1.0_dp/alphast, magStrain(inp)*f2_sst/(a1*ed(inp)))
    endif

    vis(inp) = urf*(viscos+vist) + (1.0_dp-urf)*vis(inp)

  enddo

  ! Every boundary face type except 'wall', which is treated by wall_update
  call updateBoundary( vis )

  call wall_update( WALL_AUTOMATIC, cmu25 )

end subroutine modify_mu_eff


subroutine modify_viscosity_inlet_k_omega_sst()
!
! Update turbulent and effective viscosity at inlet.
!
  implicit none
  integer :: i, ib, ijb

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' ) then

      do i=1,nfaces(ib)
        ijb = iBndValueStart(ib) + i
        vis(ijb) = viscos + den(ijb)*te(ijb)/(ed(ijb)+small)
      end do

    endif

  enddo

end subroutine


end module
