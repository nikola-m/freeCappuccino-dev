module k_epsilon_rlzb
!
! Implementation of Realizable k-epsilon two equation turbulence model (Shih et al. 1994), with standard wall functions.
! See k_epsilon_std for the structure. Specific to this model:
!
!   * source terms of the epsilon equation,   S_eps = rho C1 S eps - rho C2 eps^2/( k + sqrt(nu eps) ),
!       C1 = max( 0.43, eta/(eta+5) ),  eta = S k/eps,  S = sqrt(2 Sij Sij),
!   * variable C_mu = 1/( A0 + As U* k/eps ),  U* = sqrt( Sij Sij + Omega_ij Omega_ij ),
!       As = sqrt(6) cos(phi),  phi = 1/3 acos( sqrt(6) W ),  W = Sij Sjk Ski/ sqrt(Sij Sij)^3.
!
! The solve routine and the eddy viscosity are public: the two-layer version differs from this model in the wall treatment only.
!
  use types
  use parameters
  use geometry
  use variables
  use TurbModelData, only: TurbModel
  use turb_keps, only: keps_solve
  use turb_wall, only: wall_update, WALL_LOGLAW

  implicit none

  ! Turbulence model constants
  real(dp), parameter :: CMU = 0.09_dp
  real(dp), parameter :: C2 = 1.90_dp
  real(dp), parameter :: C3 = 1.44_dp
  real(dp), parameter :: sigma_k = 1.0_dp
  real(dp), parameter :: sigma_epsilon = 1.2_dp
  real(dp), parameter :: a0 = 4.04_dp ! Original version 4.0, Fluent uses calibrated value of 4.04.

  ! Derived constants
  real(dp), parameter :: CMU25 = sqrt(sqrt(cmu))

  private

  public :: modify_viscosity_k_epsilon_rlzb
  public :: modify_viscosity_inlet_k_epsilon_rlzb
  public :: solve_keps_rlzb, mut_keps_rlzb, cmu25_keps_rlzb

  real(dp), parameter :: cmu25_keps_rlzb = cmu25

contains


subroutine modify_viscosity_k_epsilon_rlzb
!
! Main module routine to solve turbulence model equations and update effective viscosity.
!
  implicit none

  call solve_keps_rlzb( .false. )
  call modify_mu_eff

end subroutine


subroutine solve_keps_rlzb( twolayer )
  implicit none
  logical, intent(in) :: twolayer

  call keps_solve( sigma_k, sigma_epsilon, cmu25, c3, eps_sources, twolayer )

end subroutine


subroutine eps_sources( suv, spv )
!
! Realizable k-epsilon: production rho C1 S eps (the density used to be missing), destruction rho C2 eps^2/(k + sqrt(nu eps)).
!
  implicit none
  real(dp), dimension(:), intent(out) :: suv, spv
  integer :: inp
  real(dp) :: etarlzb, c1

  do inp=1,numCells

    etarlzb = magStrain(inp)*te(inp)/(ed(inp)+small)
    c1 = max( 0.43_dp, etarlzb/(etarlzb+5.0_dp) )

    suv(inp) = c1*den(inp)*magStrain(inp)*ed(inp)*vol(inp)
    spv(inp) = c2*den(inp)*ed(inp)*vol(inp)/( te(inp) + sqrt(viscos/den(inp)*ed(inp)) + small )

  enddo

end subroutine


function mut_keps_rlzb( inp ) result( mut )
!
! Eddy viscosity with the variable C_mu of the realizable model.
!
  implicit none
  integer, intent(in) :: inp
  real(dp) :: mut

  real(dp) :: dudx,dudy,dudz,dvdx,dvdy,dvdz,dwdx,dwdy,dwdz
  real(dp) :: s11,s12,s13,s21,s22,s23,s31,s32,s33,w12,w13,w23
  real(dp) :: wrlzb,ffi,ass,ust,cmur,stild

  dudx = dudxi(1,inp);  dudy = dudxi(2,inp);  dudz = dudxi(3,inp)
  dvdx = dvdxi(1,inp);  dvdy = dvdxi(2,inp);  dvdz = dvdxi(3,inp)
  dwdx = dwdxi(1,inp);  dwdy = dwdxi(2,inp);  dwdz = dwdxi(3,inp)

  ! Strain rate tensor
  s11 = dudx
  s12 = 0.5_dp*(dudy+dvdx)
  s13 = 0.5_dp*(dudz+dwdx)
  s22 = dvdy
  s23 = 0.5_dp*(dvdz+dwdy)
  s33 = dwdz
  s21 = s12
  s31 = s13
  s32 = s23

  ! Antisymmetric part of the velocity gradient tensor
  w12 = 0.5_dp*(dudy-dvdx)
  w13 = 0.5_dp*(dudz-dwdx)
  w23 = 0.5_dp*(dvdz-dwdy)

  ! Stilda = sqrt(Sij*Sij) - NOTE there is no factor of 2 here, unlike in S = sqrt(2 Sij Sij)
  stild = sqrt(s11**2+s22**2+s33**2 + 2.0_dp*(s12**2+s13**2+s23**2))

  ! W = Sij*Sjk*Ski/S^3 (guarded: 0/0 for uniform flow)
  wrlzb = (s11*s11*s11+s11*s12*s21+s11*s13*s31+ &
           s12*s21*s11+s12*s22*s21+s12*s23*s31+ &
           s13*s31*s11+s13*s32*s21+s13*s33*s31+ &
           s21*s11*s12+s21*s12*s22+s21*s13*s32+ &
           s22*s21*s12+s22*s22*s22+s22*s23*s32+ &
           s23*s31*s12+s23*s32*s22+s23*s33*s32+ &
           s31*s11*s13+s31*s12*s23+s31*s13*s33+ &
           s32*s21*s13+s32*s22*s23+s32*s23*s33+ &
           s33*s31*s13+s33*s32*s23+s33*s33*s33)/(max(stild,small)**3)

  ffi = acos(max(-1.0_dp, min( sqrt(6.0_dp)*wrlzb, 1.0_dp )))/3.0_dp ! argument of arccos kept in [-1,1]
  ass = sqrt(6.0_dp)*cos(ffi)
  ust = sqrt(s11**2+s22**2+s33**2 + 2.0_dp*(s12**2+s13**2+s23**2 + w12**2+w13**2+w23**2))

  cmur = 1.0_dp/(a0 + ass*ust*te(inp)/(ed(inp)+small))

  mut = den(inp)*cmur*te(inp)**2/(ed(inp)+small)

end function


subroutine modify_mu_eff
!
! Update turbulent and effective viscosity: cell values, boundary values, wall-face viscosity (standard wall function).
!
  implicit none
  integer :: inp
  real(dp) :: urf

  urf = TurbModel%urfVis

  do inp=1,numCells
    vis(inp) = urf*( viscos + mut_keps_rlzb(inp) ) + (1.0_dp-urf)*vis(inp)
  enddo

  call updateBoundary( vis )

  call wall_update( WALL_LOGLAW, cmu25 )

end subroutine


subroutine modify_viscosity_inlet_k_epsilon_rlzb
!
! Update effective viscosity at inlet boundaries.
! NOTE: Although this is the realizable model, the simple standard k-epsilon expression is used at inlet.
!
  implicit none
  integer :: i, ib, ijb

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' ) then

      do i=1,nfaces(ib)
        ijb = iBndValueStart(ib) + i
        vis(ijb) = viscos + den(ijb)*te(ijb)**2*cmu/(ed(ijb)+small)
      end do

    endif

  enddo

end subroutine


end module k_epsilon_rlzb
