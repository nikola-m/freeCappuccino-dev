module faceflux_mass
!
! Purpose:
!   Compute mass fluxes and compute matrix elements for discretized Poisson equation.
!
! Discussion:
!   In corrector phase of SIMPLE/PISO we assemble and solve Poisson equation for 
!   pressure correction, in PISO we assemble and solve Poisson equation for pressure.
!   Same thing basically.
!   What we do here is within the inner faces loop in subroutine where we solve pressure-correction
!   or pressure equation we call a function to compute mass fluxes,
!   where Rhie-Chow correction is incorporated (which is very important, i.e. crucial for collocated solvers).
!   Along the way we compute elements of matrix which represents linear system of equations obtained
!   by discretizing Poisson PDE for pressure-correction or pressure.
!   So in one call we produce both elements or RHS vector and elements of the MATRIX of linear algebraic system 
!   coefficients. 
!
! Reference:
!   Freziger&Peric book.
!
  use types
  use parameters
  use geometry, only: xc,yc,zc,vol,Df
  use variables, only: den,U,V,W,dUdxi,dVdxi,dWdxi,p,pp,dpdxi
  use sparse_matrix, only: apu,apv,apw
  use interpolation
  use porous_media, only: porous, por_rc_face, por_Dcell

  implicit none

  public 


contains


!***********************************************************************
!
subroutine facefluxmass(i, ijp, ijn, xf, yf, zf, arx, ary, arz, lambda, cap, can, fluxmass)
!
!***********************************************************************
!
  implicit none

  integer, intent(in) :: i, ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: lambda
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: fluxmass

  ! Local variables
  real(dp) :: fxn, fxp
  real(dp) :: are
  ! real(dp) :: dpn
  real(dp) :: xpn,ypn,zpn,dene
  real(dp) :: nxx,nyy,nzz
  real(dp) :: ui,vi,wi
  ! real(dp) :: sfdpnr
  real(dp) :: xpp,ypp,zpp,xep,yep,zep
  real(dp) :: dpe
  ! real(dp) :: dpx,dpy,dpz
  real(dp) :: dpxi,dpyi,dpzi
  real(dp) :: Dpu!,Dpv,Dpw


  ! > Geometry:

  ! Face interpolation factor
  fxn = lambda 
  fxp = 1.0_dp-lambda

  ! Distance vector between cell centers
  xpn = xc(ijn)-xc(ijp)
  ypn = yc(ijn)-yc(ijp)
  zpn = zc(ijn)-zc(ijp)

  ! Distance between cell centers
  ! dpn = sqrt(xpn**2+ypn**2+zpn**2)

  ! cell face area
  are = sqrt(arx**2+ary**2+arz**2)

  ! Unit vectors of the normal
  nxx = arx/are
  nyy = ary/are
  nzz = arz/are

  !  ______
  ! (Vol/Ap)_f
  Dpu = fxn*Vol(ijn)*Apu(ijn)+fxp*Vol(ijp)*Apu(ijp)
  ! Dpv = fxn*Vol(ijn)*Apv(ijn)+fxp*Vol(ijp)*Apv(ijp)
  ! Dpw = fxn*Vol(ijn)*Apw(ijn)+fxp*Vol(ijp)*Apw(ijp)

  ! Density at the cell face
  dene = den(ijp)*fxp+den(ijn)*fxn

  ! COEFFICIENTS OF PRESSURE-CORRECTION EQUATION
  cap = -dene*Dpu*Df(i)
  can = cap



!////////////////////////////////////////////////////////////
!   RHIE-CHOW velocity interolation at face    
!         __     ______________      ______
!   Uf = (U)f + (dPdxi*(vol/ap))f - (vol/ap)f*(Pn'-Pp')/dp'n'
!   
!   Fluxmass = Densit*dot(Uf,Sf)
!////////////////////////////////////////////////////////////


  ! UI-> (U)f -> second order interpolation at face
  !+Interpolate velocities to face center:

  ui = face_value_cds( ijp, ijn, lambda, u )
  vi = face_value_cds( ijp, ijn, lambda, v )
  wi = face_value_cds( ijp, ijn, lambda, w )
  
  ! ui = face_value_cds_corrected( ijp, ijn, xf, yf, zf, lambda, u, dUdxi )
  ! vi = face_value_cds_corrected( ijp, ijn, xf, yf, zf, lambda, v, dVdxi )
  ! wi = face_value_cds_corrected( ijp, ijn, xf, yf, zf, lambda, w, dWdxi )

  ! ui = face_value_central( ijp, ijn, xf, yf, zf, u, dUdxi )
  ! vi = face_value_central( ijp, ijn, xf, yf, zf, v, dVdxi )
  ! wi = face_value_central( ijp, ijn, xf, yf, zf, w, dWdxi )


  !+Interpolate pressure gradients to cell face center
  dpxi = ( dPdxi(1,ijn)*fxn + dPdxi(1,ijp)*fxp ) * xpn
  dpyi = ( dPdxi(2,ijn)*fxn + dPdxi(2,ijp)*fxp ) * ypn
  dpzi = ( dPdxi(3,ijn)*fxn + dPdxi(3,ijp)*fxp ) * zpn

  !+Face centered pressure gradient along cell-face normal

  ! Values at points p' and e' due to non-orthogonality. 
  xpp = xf-(xf-xc(ijp))*nxx
  ypp = yf-(yf-yc(ijp))*nyy
  zpp = zf-(zf-zc(ijp))*nzz
  xep = xf-(xf-xc(ijn))*nxx
  yep = yf-(yf-yc(ijn))*nyy
  zep = zf-(zf-zc(ijn))*nzz

  ! Distances |P'P| and |E'E| projected ionto x,y,z-axis
  xpp = xpp-xc(ijp)
  ypp = ypp-yc(ijp)
  zpp = zpp-zc(ijp)
  xep = xep-xc(ijn)
  yep = yep-yc(ijn)
  zep = zep-zc(ijn)

  dpe = p(ijn) + dPdxi(1,ijn)*xep+dPdxi(2,ijn)*yep+dPdxi(3,ijn)*zep - &
        p(ijp) + dPdxi(1,ijp)*xpp+dPdxi(2,ijp)*ypp+dPdxi(3,ijp)*zpp 

  ! 1)
  ! MASS FLUX via Rhie-Chow Interpolation
  fluxmass = dene*(ui*arx+vi*ary+wi*arz) + cap*(dpe-dpxi-dpyi-dpzi)  

  ! 2)
  ! ! Pressure gradient along normal between N' and P' point which are on face normal direction.
  ! dpn = dpe/(xpn*nxx+ypn*nyy+zpn*nzz)
  ! ! Rhie-Chow Interpolation 
  ! ui = ui - Dpu * (dpn - dpxi)
  ! vi = vi - Dpv * (dpn - dpyi)
  ! wi = wi - Dpw * (dpn - dpzi)
  ! ! MASS FLUX via Rhie-Chow Interpolation
  ! fluxmass = dene*(ui*arx+vi*ary+wi*arz)

end subroutine


!***********************************************************************
!
subroutine facefluxmass2(i, ijp, ijn, arx, ary, arz, lambda, cap, can, fluxmass)
!
!***********************************************************************
!
  implicit none

  integer, intent(in) :: i, ijp, ijn
  ! real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: lambda
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: fluxmass

  ! Local variables
  real(dp) :: fxn, fxp
  real(dp) :: xpn,ypn,zpn,dene
  real(dp) :: ui,vi,wi
  real(dp) :: dpxi,dpyi,dpzi
  real(dp) :: Kj ! notation from Muzaferija&Gosman JCP paper


  ! > Geometry:

  ! Face interpolation factor
  fxn = lambda 
  fxp = 1.0_dp-lambda

  ! Distance vector between cell centers
  xpn = xc(ijn)-xc(ijp)
  ypn = yc(ijn)-yc(ijp)
  zpn = zc(ijn)-zc(ijp)

  ! density at the cell face
  dene = den(ijp)*fxp+den(ijn)*fxn

  ! COEFFICIENTS OF PRESSURE-CORRECTION EQUATION
  Kj = vol(ijp)*apu(ijp)*fxp + vol(ijn)*apu(ijn)*fxn

  cap = -dene*Kj*Df(i)
  can = cap

  !////////////////////////////////////////////////////////
  !     RHIE-CHOW velocity interpolation at face
  !////////////////////////////////////////////////////////


  ! UI-> (U)f -> second order interpolation at face

  ui = face_value_cds( ijp, ijn, lambda, u )
  vi = face_value_cds( ijp, ijn, lambda, v )
  wi = face_value_cds( ijp, ijn, lambda, w )

  ! ui = face_value_cds_corrected( ijp, ijn, xf, yf, zf, lambda, u, dUdxi )
  ! vi = face_value_cds_corrected( ijp, ijn, xf, yf, zf, lambda, v, dVdxi )
  ! wi = face_value_cds_corrected( ijp, ijn, xf, yf, zf, lambda, w, dWdxi )

  ! ui = face_value_central( ijp,ijn, xf, yf, zf, u, dUdxi )
  ! vi = face_value_central( ijp,ijn, xf, yf, zf, v, dVdxi )
  ! wi = face_value_central( ijp,ijn, xf, yf, zf, w, dWdxi )

  ! ! Try this - like in Fluent Theory Guide - mass flow weighted interpolation
  ! Kj = ( Apu(ijp) + Apu(ijn) + small )
  ! ui = ( u(ijp)*Apu(ijn)+u(ijn)*Apu(ijp) ) / Kj
  ! vi = ( v(ijp)*Apv(ijn)+v(ijn)*Apv(ijp) ) / Kj
  ! wi = ( w(ijp)*Apw(ijn)+w(ijn)*Apw(ijp) ) / Kj

  dpxi = ( dPdxi(1,ijn)*fxn + dPdxi(1,ijp)*fxp ) * xpn
  dpyi = ( dPdxi(2,ijn)*fxn + dPdxi(2,ijp)*fxp ) * ypn
  dpzi = ( dPdxi(3,ijn)*fxn + dPdxi(3,ijp)*fxp ) * zpn

  ! Porous zones: direction aware Rhie-Chow coefficient at faces of porous cells (porous_media module).
  if ( porous ) then
    call porous_face_correction( ijp, ijn, lambda, arx, ary, arz, Df(i), dene, cap )
    can = cap
  endif

  ! MASS FLUX via Rhie-Chow Interpolation
  fluxmass = dene*(ui*arx+vi*ary+wi*arz) + cap*(p(ijn)-p(ijp)-dpxi-dpyi-dpzi)


end subroutine




!***********************************************************************
subroutine porous_face_correction( ijp, ijn, lambda, arx, ary, arz, dff, dene, cap )
!
!  Rhie-Chow coefficient at a face of a porous cell: cap = -rho (V/a)_f Df with direction aware cell coefficients
!  (porous_media module). No change at other faces.
!
  implicit none
  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: lambda, arx, ary, arz, dff, dene
  real(dp), intent(inout) :: cap
  real(dp) :: Kj

  Kj = -cap/(dene*dff)
  call por_rc_face( ijp, ijn, lambda, arx, ary, arz, Kj )
  cap = -dene*Kj*dff

end subroutine

!***********************************************************************
!
subroutine facefluxmass3(i, ijp, ijn, xf, yf, zf, arx, ary, arz, lambda, cap, can, fluxmass)
!
!***********************************************************************
!
  implicit none

  integer, intent(in) :: i, ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: lambda
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: fluxmass

  ! Local variables
  real(dp) :: fxn, fxp
  real(dp) :: dpe
  real(dp) :: dene
  real(dp) :: ui,vi,wi
  real(dp) :: Kj


  ! > Geometry:

  ! Face interpolation factor
  fxn = lambda 
  fxp = 1.0_dp-lambda

  ! density at the cell face
  dene = den(ijp)*fxp+den(ijn)*fxn

  ! COEFFICIENTS OF PRESSURE-CORRECTION EQUATION
  Kj = vol(ijp)*apu(ijp)*fxp + vol(ijn)*apu(ijn)*fxn
  cap = -dene*Kj*Df(i)
  can = cap


  !////////////////////////////////////////////////////////
  !     RHIE-CHOW velocity interpolation at face
  !////////////////////////////////////////////////////////

  ! UI-> (U)f -> second order interpolation at face
  ! Try this - like in Fluent Theory Guide - mass flow weighted interpolation
  ! (each component with its own weights: the diagonals of u, v, w differ e.g. with anisotropic porous resistance)
  ui = ( u(ijp)*Apu(ijn)+u(ijn)*Apu(ijp) ) / ( Apu(ijp) + Apu(ijn) + small )
  vi = ( v(ijp)*Apv(ijn)+v(ijn)*Apv(ijp) ) / ( Apv(ijp) + Apv(ijn) + small )
  wi = ( w(ijp)*Apw(ijn)+w(ijn)*Apw(ijp) ) / ( Apw(ijp) + Apw(ijn) + small )

  dpe = p(ijn) + dPdxi(1,ijn)*(xf-xc(ijn))+dPdxi(2,ijn)*(yf-yc(ijn))+dPdxi(3,ijn)*(zf-zc(ijn)) - &
        p(ijp) + dPdxi(1,ijp)*(xf-xc(ijp))+dPdxi(2,ijp)*(yf-yc(ijp))+dPdxi(3,ijp)*(zf-zc(ijp))

  ! MASS FLUX via Rhie-Chow Interpolation
  fluxmass = dene*(ui*arx+vi*ary+wi*arz) + cap*dpe


end subroutine

!***********************************************************************
!
subroutine facefluxmass2_periodic(i, ijp, ijn, xf, yf, zf, arx, ary, arz, lambda, cap, can, fluxmass)
!
!***********************************************************************

  implicit none

  integer, intent(in) :: i, ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: lambda
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: fluxmass

  ! Local variables
  real(dp) :: fxn, fxp
  real(dp) :: xpn,ypn,zpn,dene
  real(dp) :: ui,vi,wi
  real(dp) :: dpxi,dpyi,dpzi
  real(dp) :: Kj, dfp


  ! > Geometry:

  ! Face interpolation factor
  fxn = lambda 
  fxp = 1.0_dp-lambda

  ! Distance vector between cell centers
  xpn = 2*( xf-xc(ijp) )
  ypn = 2*( yf-yc(ijp) )
  zpn = 2*( zf-zc(ijp) )

  ! density at the cell face
  dene = den(ijp)*fxp+den(ijn)*fxn

  ! COEFFICIENTS OF PRESSURE-CORRECTION EQUATION
  Kj = vol(ijp)*apu(ijp)*fxp + vol(ijn)*apu(ijn)*fxn

  ! Df is stored for inner faces only ('i' is the face number within the periodic patch), compute it here.
  dfp = (arx*arx+ary*ary+arz*arz)/(xpn*arx+ypn*ary+zpn*arz)
  cap = -dene*Kj*dfp
  can = cap



  !////////////////////////////////////////////////////////
  !     RHIE-CHOW velocity interpolation at face
  !////////////////////////////////////////////////////////

  ! UI-> (U)f -> second order interpolation at face

  ! ui = face_value_cds( ijp, ijn, half, u )
  ! vi = face_value_cds( ijp, ijn, half, v )
  ! wi = face_value_cds( ijp, ijn, half, w )

  ! ui = face_value_central( ijp, ijn, xf, yf, zf, u, dUdxi )
  ! vi = face_value_central( ijp, ijn, xf, yf, zf, v, dVdxi )
  ! wi = face_value_central( ijp, ijn, xf, yf, zf, w, dWdxi )

  ! ! Try this - like in Fluent Theory Guide - mass flow weighted interpolation
  ! (each component with its own weights: the diagonals of u, v, w differ e.g. with anisotropic porous resistance)
  ui = ( u(ijp)*Apu(ijn)+u(ijn)*Apu(ijp) ) / ( Apu(ijp) + Apu(ijn) + small )
  vi = ( v(ijp)*Apv(ijn)+v(ijn)*Apv(ijp) ) / ( Apv(ijp) + Apv(ijn) + small )
  wi = ( w(ijp)*Apw(ijn)+w(ijn)*Apw(ijp) ) / ( Apw(ijp) + Apw(ijn) + small )

  dpxi = ( dPdxi(1,ijn)*fxn + dPdxi(1,ijp)*fxp ) * xpn
  dpyi = ( dPdxi(2,ijn)*fxn + dPdxi(2,ijp)*fxp ) * ypn
  dpzi = ( dPdxi(3,ijn)*fxn + dPdxi(3,ijp)*fxp ) * zpn

  ! Porous zones: direction aware Rhie-Chow coefficient at faces of porous cells (porous_media module).
  if ( porous ) then
    call porous_face_correction( ijp, ijn, lambda, arx, ary, arz, dfp, dene, cap )
    can = cap
  endif

  ! MASS FLUX via Rhie-Chow Interpolation
  fluxmass = dene*(ui*arx+vi*ary+wi*arz) + cap*(p(ijn)-p(ijp)-dpxi-dpyi-dpzi)


end subroutine


!***********************************************************************
!
subroutine facefluxmass_piso_periodic(ijp, ijn, xf, yf, zf, arx, ary, arz, cap, can, flmass)
!
!  PISO pressure equation: coefficient and H(U)/a_P mass flux for a periodic face. 'ijn' is the owner of the twin face.
!
!***********************************************************************
!
  use types
  use geometry, only: xc,yc,zc,vol
  use sparse_matrix, only: apu
  use variables, only: den,U,V,W

  implicit none

  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: flmass

  real(dp) :: xpn,ypn,zpn,dene,Kj,dfp

  ! Distance vector between cell centers (mirrored cells at the periodic plane)
  xpn = 2*( xf-xc(ijp) )
  ypn = 2*( yf-yc(ijp) )
  zpn = 2*( zf-zc(ijp) )

  dene = half*( den(ijp)+den(ijn) )
  Kj = half*( vol(ijp)*apu(ijp) + vol(ijn)*apu(ijn) )
  dfp = (arx*arx+ary*ary+arz*arz)/(xpn*arx+ypn*ary+zpn*arz)

  cap = -dene*Kj*dfp
  can = cap

  flmass = dene*half*( (u(ijp)+u(ijn))*arx + (v(ijp)+v(ijn))*ary + (w(ijp)+w(ijn))*arz )

end subroutine


!***********************************************************************
!
subroutine facefluxmass_piso(i, ijp, ijn, arx, ary, arz, lambda, cap, can, flmass)!, fmo, fmoo,fmooo)
!
!***********************************************************************
!
  use types
  use parameters
  use geometry, only: xc,yc,zc,vol
  use sparse_matrix, only: apu
  use variables, only: den,U,V,W !,dUdxi,dVdxi,dWdxi
  use gradients
  use interpolation

  implicit none

  integer, intent(in) :: i, ijp, ijn
  ! real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: lambda
  real(dp), intent(inout) :: cap, can
  real(dp), intent(inout) :: flmass
  ! real(dp), intent(in) :: fmo,fmoo,fmooo

  ! Local variables
  real(dp) :: fxn, fxp
  real(dp) :: xpn,ypn,zpn,dene
  real(dp) :: ui,vi,wi
  real(dp) :: Kj
  ! real(dp) :: ufo, vfo, wfo
  ! real(dp) :: are
  ! real(dp) :: nx,ny,nz


  ! > Geometry:

  ! Face interpolation factor
  fxn=lambda 
  fxp=1.0_dp-lambda

  ! Distance vector between cell centers
  xpn=xc(ijn)-xc(ijp)
  ypn=yc(ijn)-yc(ijp)
  zpn=zc(ijn)-zc(ijp)

  ! density at the cell face
  dene=den(ijp)*fxp+den(ijn)*fxn

  ! COEFFICIENTS OF PRESSURE EQUATION
  Kj = vol(ijp)*apu(ijp)*fxp + vol(ijn)*apu(ijn)*fxn

  cap = -dene*Kj*Df(i)
  can = cap

  ! Interpolate velocities (H/Ap) to face center:

  ui = face_value_cds( ijp, ijn, lambda, u )
  vi = face_value_cds( ijp, ijn, lambda, v )
  wi = face_value_cds( ijp, ijn, lambda, w )

  ! ui = face_value_central( ijp, ijn, xf, yf, zf, u, dUdxi )
  ! vi = face_value_central( ijp, ijn, xf, yf, zf, v, dVdxi )
  ! wi = face_value_central( ijp, ijn, xf, yf, zf, w, dWdxi )

  ! ! Try this - like in Fluent Theory Guide - mass flow weighted interpolation
  ! Kj = ( Apu(ijp) + Apu(ijn) + small )
  ! ui = ( u(ijp)*Apu(ijn)+u(ijn)*Apu(ijp) ) / Kj
  ! vi = ( v(ijp)*Apv(ijn)+v(ijn)*Apv(ijp) ) / Kj
  ! wi = ( w(ijp)*Apw(ijn)+w(ijn)*Apw(ijp) ) / Kj

  ! MASS FLUX
  ! Calculate the fluxes by dotting the interpolated velocity (to cell faces) with face normals
  flmass = dene*(ui*arx+vi*ary+wi*arz) 

  !
  ! Create the difference of face velocity derived from previous time-step mass flows, satisfying  continuity equation, i.e. flmaso/(den*are) and flmassoo(den*are),
  ! and projection to face normal of face interpolated value of velocity from previous timesteps, i.e. dot_protuct((Uo)f, nf) , and dot_product((Uoo)f, nf),
  ! and correct mass flow trough face with it.
  ! This is needed FOR TIME-STEPPING CONSISTENT INTERPOLATION.
  !

  ! den*Vol/(ap*dt)
  ! Kj = dene*Kj/timestep

  ! ! cell face area
  ! are=sqrt(arx**2+ary**2+arz**2)

  ! ! Face unit normal
  ! nx = arx/are
  ! ny = ary/are
  ! nz = arz/are

  ! if (bdf) then
    
  !   ! From timestep n-1
  !   ufo = face_value_cds( ijp, ijn, lambda, uo ) 
  !   vfo = face_value_cds( ijp, ijn, lambda, vo ) 
  !   wfo = face_value_cds( ijp, ijn, lambda, wo )  

  !   ui = Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nx )
  !   vi = Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * ny )
  !   wi = Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nz )

  !   flmass = flmass + (ui*arx+vi*ary+wi*arz)

  ! endif

  ! if (bdf2) then

  !   ! From timestep n-1
  !   ufo = face_value_cds( ijp, ijn, lambda, uo ) 
  !   vfo = face_value_cds( ijp, ijn, lambda, vo ) 
  !   wfo = face_value_cds( ijp, ijn, lambda, wo )  

  !   ui = 2*Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nx )
  !   vi = 2*Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * ny )
  !   wi = 2*Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nz )

  !   flmass = flmass + (ui*arx+vi*ary+wi*arz)

  !   ! From timestep n-2
  !   ufo = face_value_cds( ijp, ijn, lambda, uoo ) 
  !   vfo = face_value_cds( ijp, ijn, lambda, voo ) 
  !   wfo = face_value_cds( ijp, ijn, lambda, woo )  

  !   ui = -0.5_dp * Kj * ( ( fmoo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nx )
  !   vi = -0.5_dp * Kj * ( ( fmoo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * ny )
  !   wi = -0.5_dp * Kj * ( ( fmoo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nz )

  !   flmass = flmass + (ui*arx+vi*ary+wi*arz)

  ! endif 


  ! if (bdf3) then

  !   ! From timestep n-1
  !   ufo = face_value_cds( ijp, ijn, lambda, uo ) 
  !   vfo = face_value_cds( ijp, ijn, lambda, vo ) 
  !   wfo = face_value_cds( ijp, ijn, lambda, wo )  

  !   ui = 3*Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nx )
  !   vi = 3*Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * ny )
  !   wi = 3*Kj * ( ( fmo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nz )

  !   flmass = flmass + (ui*arx+vi*ary+wi*arz)

  !   ! From timestep n-2
  !   ufo = face_value_cds( ijp, ijn, lambda, uoo ) 
  !   vfo = face_value_cds( ijp, ijn, lambda, voo ) 
  !   wfo = face_value_cds( ijp, ijn, lambda, woo )  

  !   ui = -1.5_dp * Kj * ( ( fmoo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nx )
  !   vi = -1.5_dp * Kj * ( ( fmoo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * ny )
  !   wi = -1.5_dp * Kj * ( ( fmoo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nz )

  !   flmass = flmass + (ui*arx+vi*ary+wi*arz)


  !   ! From timestep n-3
  !   ufo = face_value_cds( ijp, ijn, lambda, uooo ) 
  !   vfo = face_value_cds( ijp, ijn, lambda, vooo ) 
  !   wfo = face_value_cds( ijp, ijn, lambda, wooo )  

  !   ui = 1./3.0_dp * Kj * ( ( fmooo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nx )
  !   vi = 1./3.0_dp * Kj * ( ( fmooo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * ny )
  !   wi = 1./3.0_dp * Kj * ( ( fmooo / (dene*are) - (ufo*nx+vfo*ny+wfo*nz) ) * nz )

  !   flmass = flmass + (ui*arx+vi*ary+wi*arz)

  ! endif

end subroutine


!***********************************************************************
!
subroutine fluxmc(ijp, ijn, xf, yf, zf, arx, ary, arz, lambda, fmcor)
!
!***********************************************************************
!
!   This routine calculates mass flux correction in the
!   second pressure-correction step which accounts for the
!   effects of non-orthogonality.
!            ___________                             ->       ->         ->      ->
!   FMCOR = (rho*Vol/Apu)f * |Sf| / |d_{P'N'}| * [ grad(p)_N.r_{NN'} - grad(p)_P.r_{PP'} ]
!
!***********************************************************************
!
  use types
  use parameters
  use geometry, only: xc,yc,zc,vol
  use variables
  use sparse_matrix, only: apu

  implicit none
!
!***********************************************************************
!
  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(in) :: lambda
  real(dp), intent(inout) :: fmcor
  !
  ! Local variables
  !
  real(dp) :: fxn,fxp
  real(dp) :: xpn,ypn,zpn
  real(dp) :: rapr
  real(dp) :: are
  real(dp) :: nxx,nyy,nzz
  real(dp) :: xep,yep,zep,xpp,ypp,zpp

  ! > Geometry:

  ! Face interpolation factor
  fxn=lambda 
  fxp=1.0_dp-lambda

  ! Distance vector between cell centers
  xpn=xc(ijn)-xc(ijp)
  ypn=yc(ijn)-yc(ijp)
  zpn=zc(ijn)-zc(ijp)

  ! cell face area
  are=sqrt(arx**2+ary**2+arz**2)

  ! Unit vectors of the normal
  nxx=arx/are
  nyy=ary/are
  nzz=arz/are

  ! Values at points p' and e' due to non-orthogonality. 
  xpp=xf-(xf-xc(ijp))*nxx
  ypp=yf-(yf-yc(ijp))*nyy
  zpp=zf-(zf-zc(ijp))*nzz

  xep=xf-(xf-xc(ijn))*nxx
  yep=yf-(yf-yc(ijn))*nyy
  zep=zf-(zf-zc(ijn))*nzz

  ! Distances |P'P| and |E'E| projected onto x,y,z-axis
  xpp=xpp-xc(ijp)
  ypp=ypp-yc(ijp)
  zpp=zpp-zc(ijp)

  xep=xep-xc(ijn)
  yep=yep-yc(ijn)
  zep=zep-zc(ijn)

  ! -(den*Vol/ap)f x Sf/(dpn.nf)         
  rapr = -(apu(ijp)*den(ijp)*vol(ijp)*fxp+apu(ijn)*den(ijn)*vol(ijn)*fxn) * are/(xpn*nxx+ypn*nyy+zpn*nzz)


  ! Mass flux correction for the second p'-equation (source term)
  fmcor = rapr*((dPdxi(1,ijn)*xep-dPdxi(1,ijp)*xpp)+&
                (dPdxi(2,ijn)*yep-dPdxi(2,ijp)*ypp)+&
                (dPdxi(3,ijn)*zep-dPdxi(3,ijp)*zpp))

end subroutine


SUBROUTINE FLUXMC2(IJP,IJN,SX,SY,SZ,FMC,DPN)
!
!  Purpose:
!   This routine calculates mass flux correction in the
!   second pressure-correction step which accounts for the
!   effects of non-orthogonality.
!
!  Reference: 
!   Ferziger&Peric (Eq. (8.61), 2nd printing).
!   This subroutine is adapted from code that was provided with the book.
!   The code differs slightly from the referenced equation in the book
!   since it is writen for the situation where the grid is skewed, but
!   the line connecting cell centers still passed through the cell face centroid.
! 
  use types
  use parameters
  use geometry, only: xc,yc,zc
  use variables, only: dPdxi
  use sparse_matrix, only: apu

  implicit none
!
!***********************************************************************
!
  integer, intent(in) :: ijp, ijn
  real(dp), intent(in) :: sx, sy, sz
  real(dp), intent(out) :: fmc
  real(dp), dimension(3), intent(in), optional :: dpn  ! distance P->N, given for periodic faces
  !
  ! Local variables
  !
  real(dp) :: XPN,YPN,ZPN
  real(dp) :: S2,DN,DPX,DPY,DPZ,RAPR
!
!.....MASS FLUX CORRECTION FOR THE SECOND P'-EQUATION (SOURCE TERM)
!
  XPN=XC(IJN)-XC(IJP)
  YPN=YC(IJN)-YC(IJP)
  ZPN=ZC(IJN)-ZC(IJP)
  if ( present(dpn) ) then
    XPN=dpn(1); YPN=dpn(2); ZPN=dpn(3)
  endif
  S2=SX**2+SY**2+SZ**2
  DN=XPN*SX+YPN*SY+ZPN*SZ
  RAPR=-0.5*(APU(IJP)*DEN(IJP)+APU(IJN)*DEN(IJN))
  DPX=0.5*(DPDXI(1,IJN)+DPDXI(1,IJP))
  DPY=0.5*(DPDXI(2,IJN)+DPDXI(2,IJP))
  DPZ=0.5*(DPDXI(3,IJN)+DPDXI(3,IJP))
  FMC=RAPR*((DN*SX-XPN*S2)*DPX+(DN*SY-YPN*S2)*DPY+(DN*SZ-ZPN*S2)*DPZ)

END SUBROUTINE


subroutine facefluxmassCorrPressBnd(ijp, ijb, xf, yf, zf, arx, ary, arz, fluxmass)
!
!  Purpose: 
!
!    Correct mass fluxes trough pressure boundaries.
!
!  Discussion:
!
!    One should note, that if we have a pressure set at boundary, then
!    pressure correction p' or pp in fCp is zero at boundary, pp(ijb)=0.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    07/12/2020
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com / nikolamirkov@yahoo.com
!
!  Reference:
!
!    Milovan Peric/Hidajet Hadzic - caffa source code.
!    Basara - RSM on unstructured meshes paper
!
!  Parameters:
!
!    Input, integer, IJP, owner cell index.
!    Input, integer, IJB, pressure boudnary face index.
!    Input, real*8, XF, YF, ZF, coordinates of face center.
!    Input, real*8, ARX, ARY, ARZ, face area vector components.
!    Input/Output, real*8, FLUXMASS, mass flux to be corrected at this boundary.
!
  implicit none

  integer, intent(in) :: ijp, ijb
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(inout) :: fluxmass

  ! Local variables
  real(dp) :: dpcor
  real(dp) :: cap
  real(dp) :: xpn,ypn,zpn

  ! Distance vector between cell center and face center
  xpn = xf-xc(ijp)
  ypn = yf-yc(ijp)
  zpn = zf-zc(ijp)

  cap = por_Dcell(ijp,arx,ary,arz)/(arx*xpn+ary*ypn+arz*zpn)    ! = vol*apu outside of porous zones

  dpcor = -pp(ijp) ! it's pp(ijb)-pp(ijp) with p' at pressure bnd is zero by default.

  u(ijb) = u(ijb)-arx*cap*dpcor
  v(ijb) = v(ijb)-ary*cap*dpcor
  w(ijb) = w(ijb)-arz*cap*dpcor

  fluxmass = fluxmass - den(ijp)*(arx*arx+ary*ary+arz*arz)*cap*dpcor

end subroutine


subroutine facefluxmassPressBnd(ijp, ijb, xf, yf, zf, arx, ary, arz, cap, fluxmass)
!
!  Purpose: 
!
!    Compute mass fluxes trough pressure boundaries, 
!    form pressure correction equation coefficient - cap.
!
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    07 December 2020.
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com / nikolamirkov@yahoo.com
!
!  Reference:
!
!    Milovan Peric/Hidajet Hadzic - caffa source code.
!    Basara - RSM on unstructured meshes paper (Int. J. Num. Meth. Fluids)
!
!  Parameters:
!
!    Input, integer, IJP, owner cell index.
!    Input, integer, IJB, pressure boudnary face index.
!    Input, real*8, XF, YF, ZF, coordinates of face center.
!    Input, real*8, ARX, ARY, ARZ, face area vector components.
!    Output, real*8, CAP, matrix coefficient resulting from discretization.
!    Input/Output, real*8, FLUXMASS, masss flux to be corrected at this boundary.
!
  implicit none

  integer, intent(in) :: ijp, ijb
  real(dp), intent(in) :: xf,yf,zf
  real(dp), intent(in) :: arx, ary, arz
  real(dp), intent(inout) :: cap  
  real(dp), intent(inout) :: fluxmass

  ! Local variables
  real(dp) :: dpcor
  real(dp) :: capp
  real(dp) :: xpn,ypn,zpn

  ! Distance vector between cell center and face center
  xpn = xf-xc(ijp)
  ypn = yf-yc(ijp)
  zpn = zf-zc(ijp)


  capp = por_Dcell(ijp,arx,ary,arz)/(arx*xpn+ary*ypn+arz*zpn)   ! = vol*apu outside of porous zones

  dpcor = p(ijb)-p(ijp)-( dpdxi(1,ijp)*xpn+dpdxi(2,ijp)*ypn+dpdxi(3,ijp)*zpn )

  u(ijb) = u(ijp)-arx*capp*dpcor
  v(ijb) = v(ijp)-ary*capp*dpcor
  w(ijb) = w(ijp)-arz*capp*dpcor

  fluxmass = den(ijp)*( u(ijb)*arx+v(ijb)*ary+w(ijb)*arz )

  cap = -den(ijp)*(arx*arx+ary*ary+arz*arz)*capp

end subroutine


subroutine adjustMassFlow
!
! Purpose:
!   Correct mass flow at outflow boundaries to satisfy global mass conservation.
!
! Description:
!   Loop over all outlet boundaries and add up mass flows to get total mass flow - flowo.
!   Compare it to total mass flow that enters the computational doman - flomas. 
!   Find ratio - fac.
!   Adjust the massflow to outlet proportionally, also the velocity components at outlet boundary.
!
  use types
  use parameters, only: flomas, small
  use geometry, only: numBoundaries, owner, bctype, nfaces, startFace, iBndValueStart, arx, ary, arz
  use variables, only: u,v,w,flmass,den
  use hemodynamic_inflow, only: split_active, outflow_split
  use mpi_module, only: par_sum

  implicit none

  integer :: i,ib,ijb,ijp,iface
  real(dp) :: flowo,fac

  ! Prescribed flow split between the outlets for hemodynamics
  if ( hemodynamics .and. split_active ) then
    call outflow_split
    return
  endif


  ! Mass flow trough all inlet boundaries (prescribed in routine 'bcin') adds up to give 'flmass'.

  ! Loop Outlet faces, first to get flowo, then again after calculating fac.

  ! Extrapolated velocity at outlet boundary, outlet mass fluxes
  flowo = 0.0_dp

  ! Loop over outlet boundaries
  do ib=1,numBoundaries
    
    if ( bctype(ib) == 'outlet' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        u(ijb) = u(ijp)
        v(ijb) = v(ijp)
        w(ijb) = w(ijp)

        flmass(iface) = den(ijp)*( u(ijb)*arx(iface)+v(ijb)*ary(iface)+w(ijb)*arz(iface) )        

        flowo = flowo + flmass(iface)

      end do

    endif 

  enddo


  ! Parallel run: outlet mass flow summed over all subdomains
  flowo = par_sum( flowo )

  ! Correct mass flux to satisfy global mass conservation & add to source
  fac = flomas/(flowo+small)


  ! Loop over outlet boundaries
  do ib=1,numBoundaries
    
    if ( bctype(ib) == 'outlet' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i

        flmass(iface) = flmass(iface)*fac

        u(ijb) = u(ijb)*fac
        v(ijb) = v(ijb)*fac
        w(ijb) = w(ijb)*fac
            
      end do

    endif 

  enddo


end subroutine


subroutine facefluxCompressible( ijp, ijn, xf, yf, zf, fm, lambda, fi, dfidxi, cap, can, suadd )
!
!  Purpose:
!    Compressible contribution to mass fluxes for All Speeds SIMPLE algorithm.
!
  use types
  use parameters
  use variables
  use interpolation

  implicit none

  integer, intent(in) :: ijp, ijn       ! owner and neighbor cell indices
  real(dp), intent(in) :: xf,yf,zf      ! Face centroid coordinates
  real(dp), intent(in) :: fm            ! mass flow
  real(dp), intent(in) :: lambda        ! interpolation factor
  real(dp), dimension(numTotal), intent(in) :: fi ! this is pressure correction of course...
  real(dp), dimension(3,numTotal), intent(in) :: dfidxi ! pressure gradient
  real(dp), intent(inout) :: cap, can, suadd   ! matrix elements and source value to add to rhs vector su.


! Local variables
  real(dp) :: fii
  real(dp) :: fcfie,fcfii
  real(dp) :: fxp,fxn
  ! real(dp) :: Crhof
  character ( len=30 ) :: cScheme = 'muscl'
!----------------------------------------------------------------------


  ! Face interpolation factor
  fxn=lambda 
  fxp=1.0_dp-lambda

  ! Coeff in convection-like term
  ! Crhof = fxp/( Rair*T(ijp) + small ) + fxn/( Rair*T(ijn) + small ) 

 
  ! System matrix coefficients
  cap = min( fm/( Rair*T(ijn) + small ) ,zero )
  can = max( fm/( Rair*T(ijp) + small ), zero )


  ! Explicit higher order convection

  if( fm .ge. zero ) then 
    ! Flow goes from p to pj - > p is the upwind node
    fii = face_value(ijp, ijn, xf, yf, zf, fxp, fi, dFidxi, cScheme)
  else
    ! Other way, flow goes from pj, to p -> pj is the upwind node.
    fii = face_value(ijn, ijp, xf, yf, zf, fxn, fi, dFidxi, cScheme)
  endif

  fcfie = fm*fii

  ! Explicit first order convection
  fcfii = min(fm,zero)*fi(ijn)+max(fm,zero)*fi(ijp)
 

  ! Explicit part of fluxes - Deffered correction for convection = gama_blending*(high-low) 
  ! I have taken gama_blending or gam to be one by default.
  suadd = -(fcfie-fcfii)

end subroutine


end module