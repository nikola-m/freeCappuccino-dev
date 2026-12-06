module Spalart_Allmaras
!
! Implementation of Spalart-Allmaras turbulence model (without the trip terms), on top of the engine of 'turb_transport'
! and the wall treatment of 'turb_wall'.
!
!   d(rho nu~)/dt + div(rho U nu~) - div( rho (nu + nu~)/sigma grad nu~ ) =
!        rho [ Cb1 (1 - ft2) S~ nu~ + Cb2/sigma |grad nu~|^2 - ( Cw1 fw - Cb1/kappa^2 ft2 ) (nu~/d)^2 ]
!
!   nu_t = nu~ fv1,  S~ = max( Omega + nu~/(kappa d)^2 fv2, 0.3 Omega )
!
! Reference:
! * Spalart, P. R. and Allmaras, S. R., "A One-Equation Turbulence Model for Aerodynamic Flows",
!   Recherche Aerospatiale, No. 1, 1994, pp. 5-21.
! * https://turbmodels.larc.nasa.gov/spalart.html (for implementation)
! ***
! * NOTE: We use TKE array to store nu_tilda!
! ***
!
! Wall: nu~ = 0 (Dirichlet, taken from the boundary condition file) when the mesh resolves the viscous sublayer.
! In wall-adjacent cells in the log layer (y+ > 30) nu~ = kappa u_tau y is prescribed. The wall shear stress for the momentum
! equation is that of Reichardt's law with u_tau from the velocity of the first cell, valid for any y+.
!
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use TurbModelData, only: TurbModel
  use turb_transport
  use turb_wall, only: wall_update, wall_nutilda, WALL_REICHARDT_UTAU

  implicit none

  ! Turbulence model constants
  real(dp), parameter :: Cb1 = 0.1355_dp
  real(dp), parameter :: Cb2 = 0.622_dp
  real(dp), parameter :: sigma = twothirds
  real(dp), parameter :: Cw1 = 3.2390678167757287_dp ! = Cb1/cappa**2 + (1.0_dp+Cb2)/sigma
  real(dp), parameter :: Cw2 = 0.3_dp
  real(dp), parameter :: Cw3 = 2.0_dp
  real(dp), parameter :: Cv1 = 7.1_dp
  real(dp), parameter :: Ct3 = 1.2_dp
  real(dp), parameter :: Ct4 = 0.5_dp

  real(dp), parameter :: one_sixth = 1._dp/6._dp
  logical :: notf2 = .false. ! Set to .true. for SA model without f_t2 term. Also for DES and DDES.

  real(dp), dimension(:), allocatable :: suv, spv, dif, fixval
  logical, dimension(:), allocatable :: fixed

  private

  public :: modify_viscosity_spalart_allmaras
  public :: modify_viscosity_inlet_spalart_allmaras

contains


subroutine modify_viscosity_spalart_allmaras()
!
! Main module routine to solve turbulence model equations and update effective viscosity.
! ***
! * NOTE: We use TKE array to store nu_tilda here!
! ***
!
  implicit none

  call sa_solve
  call modify_mu_eff

end subroutine


subroutine sa_solve
!
! Assemble and solve the transport equation for nu_tilda.
!
  implicit none
  integer :: inp, ib, i, iface, ijb
  real(dp) :: nu_tilda, nu, xi, fv1, fv2, ft2, r, g, fw, strain_tilda, gen_sa, genp, genn

  if ( .not. allocated(suv) ) then
    allocate( suv(numCells), spv(numCells), dif(numTotal), fixval(numCells), fixed(numCells) )
  endif

  ! Gradient of nu_tilda for the cross-diffusion term
  call grad(te,dTEdxi)

  do inp=1,numCells

    nu_tilda = te(inp)   ! we store nu_tilda in tke field.
    nu = viscos/den(inp) ! kinematic viscosity
    xi = nu_tilda / nu
    fv1 = xi**3 / (xi**3 + Cv1**3)
    fv2 = 1.0_dp - xi / (1.0_dp + xi*fv1)
    strain_tilda = vorticity(inp) + (nu_tilda / (cappa*wallDistance(inp))**2) * fv2 ! Shat

    ! Limiting strain - this is very important, there are other ways besides clipping implemented here.
    ! Clipping implemented here originates from a note referencing private communication with P. Spalart on turbmodels.larc.nasa.gov
    strain_tilda = max(strain_tilda, 0.3_dp*vorticity(inp))

    ft2 = Ct3 * exp(-Ct4 * xi**2)
    if (notf2) ft2 = 0.0_dp ! If we want to eliminate ft2 term, other method is setting ct3 = 0.

    gen_sa = Cb1 * (1.0_dp - ft2) * strain_tilda * nu_tilda
    genp = max(gen_sa,zero)
    genn = min(gen_sa,zero)

    ! Production. (The density was missing here and in the cross-diffusion term, but not in the destruction term and
    ! the diffusivity of the equation: every term of the equation for rho*nu_tilda carries it.)
    suv(inp) = den(inp)*genp*vol(inp)

    ! Cross-diffusion
    suv(inp) = suv(inp) + den(inp)*( Cb2/sigma * sum(dTEdxi(:,inp)**2) ) * vol(inp)

    ! Destruction, implicit
    r = min(nu_tilda/(strain_tilda*(cappa*wallDistance(inp))**2 + small), 10.0_dp)
    g = r + Cw2*(r**6-r)
    fw = g*((1.0_dp+Cw3**6)/(g**6+Cw3**6))**one_sixth

    spv(inp) = (Cw1*fw-(Cb1/cappa**2)*ft2)*(nu_tilda/wallDistance(inp))**2 * den(inp)*vol(inp)/(nu_tilda+small)

    ! Negative production moved to the lhs
    spv(inp) = spv(inp) - den(inp)*genn*vol(inp)/(nu_tilda+small)

  enddo

  ! Diffusivity rho (nu + nu_tilda)/sigma = ( mu + rho nu_tilda )/sigma, at cells and boundary faces. At the inlet, outlet and
  ! wall faces nu_tilda is the boundary value. (At inlet and outlet it was evaluated with the neighbour index and the
  ! interpolation factor of the last INNER face: stale cell index, and facint indexed past numInnerFaces.)
  do inp=1,numCells
    dif(inp) = ( viscos + den(inp)*te(inp) )/sigma
  enddo

  do ib=1,numBoundaries
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      dif(ijb) = ( viscos + den(ijb)*te(ijb) )/sigma
    enddo
  enddo

  fixed = .false.
  fixval = 0.0_dp
  call wall_nutilda( fixed, fixval, 30.0_dp )

  call transport_scalar( te, dTEdxi, teo, teoo, 1, 'nutilda', suv, spv, dif, wallDirichlet=.true., fixed=fixed, fixval=fixval )
  resor(5) = TurbModel%Scalar(1)%resor

end subroutine


subroutine modify_mu_eff
!
! Update turbulent and effective viscosity: mu_t = rho nu~ fv1, boundary values, wall-face viscosity.
!
  implicit none
  integer :: inp
  real(dp) :: urf, nu_tilda, nu, xi, fv1

  urf = TurbModel%urfVis

  do inp=1,numCells

    nu_tilda = te(inp)
    nu = viscos/den(inp)
    xi = nu_tilda / nu
    fv1 = xi**3 / (xi**3 + Cv1**3)

    vis(inp) = urf*( viscos + den(inp)*nu_tilda*fv1 ) + (1.0_dp-urf)*vis(inp)

  enddo

  ! Every boundary face type except 'wall', which is treated by wall_update
  call updateBoundary( vis )

  ! Wall shear stress and wall-face viscosity from Reichardt's law for any y+, u_tau from the first cell's velocity (there is no k)
  call wall_update( WALL_REICHARDT_UTAU, 0.0_dp )

end subroutine


subroutine modify_viscosity_inlet_spalart_allmaras()
!
! Update turbulent and effective viscosity at inlet.
!
  implicit none

  integer :: i,ib,ijb
  real(dp) :: nu_tilda,nu,fv1,xi

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' ) then

      do i=1,nfaces(ib)

        ijb = iBndValueStart(ib) + i

        nu_tilda = te(ijb) ! nu_tilda stored in TKE array..
        nu = viscos/den(ijb)
        xi = nu_tilda / nu
        fv1 = xi**3 / (xi**3 + Cv1**3)

        vis(ijb) = viscos + den(ijb)*nu_tilda*fv1

      end do

    endif

  enddo

end subroutine


end module
