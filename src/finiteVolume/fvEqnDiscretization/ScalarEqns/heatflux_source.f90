!***********************************************************************
!
subroutine heatflux_source
!
!***********************************************************************
!  Calculates the additional agebraic heatflux terms for temperature eq.
!  and adds them to the rhs vector.
!
!***********************************************************************
  use types, only: dp
  use parameters, only: viscos
  use geometry, only: numInnerFaces,facint,arx,ary,arz,owner,neighbour,numBoundaries,bctype,nfaces,startFace,iBndValueStart
  use sparse_matrix, only: su
  use mpi_module, only: halo_exchange, fine_halo
  use variables, only: vis,den, dTdxi, utt,vtt,wtt

  implicit none
!
!***********************************************************************
!

!
!     Local variables
!
  integer :: i, ib, iface, ijp, ijn
  real(dp) :: term1i, term2i,term3i
  real(dp) :: fxp, fxn
  real(dp) :: prant,prtr

  prant=0.86_dp
  prtr=1./prant

!-------------------------------------------------------
!
!     TERM1,2 and 3 are interpolated to faces.
!     TERM1 is \rho*utt + dTdx*prtr*\mu_t
!     where: 
!       \mu_t = \mu_eff - \mu_molecular,
!       utt - heat flux
!
!     TERM2 is \rho*vtt + dTdy*prtr*\mu_t
!
!     TERM3 is \rho*wtt + dTdz*prtr*\mu_t
!
!     Then negative divergence is added to source.
!     su(inp)=su(inp)- sum_over_faces(TERM_i*Sf_i)
!-------------------------------------------------------

! Parallel run: halo cell values of the fields used below
if ( fine_halo%n > 0 ) then
  call halo_exchange( fine_halo, utt )
  call halo_exchange( fine_halo, vtt )
  call halo_exchange( fine_halo, wtt )
  call halo_exchange( fine_halo, den )
  call halo_exchange( fine_halo, vis )
endif

do i=1,numInnerFaces
  ijp = owner(i)
  ijn = neighbour(i)

  fxn = facint(i)
  fxp = 1.0_dp-facint(i)

  ! Interpolate term1:
  term1i = (den(ijn)*utt(ijn)+dTdxi(1,ijn)*prtr*(vis(ijn)-viscos))*fxn+ &
           (den(ijp)*utt(ijp)+dTdxi(1,ijp)*prtr*(vis(ijp)-viscos))*fxp

  ! Interpolate term2:
  term2i = (den(ijn)*vtt(ijn)+dTdxi(2,ijn)*prtr*(vis(ijn)-viscos))*fxn+ &
           (den(ijp)*vtt(ijp)+dTdxi(2,ijp)*prtr*(vis(ijp)-viscos))*fxp

  ! Interpolate term3:
  term3i = (den(ijn)*wtt(ijn)+dTdxi(3,ijn)*prtr*(vis(ijn)-viscos))*fxn+ &
           (den(ijp)*wtt(ijp)+dTdxi(3,ijp)*prtr*(vis(ijp)-viscos))*fxp

  su(ijp) = su(ijp) - ( term1i * arx(i) + term2i * ary(i) + term3i * arz(i) )

  su(ijn) = su(ijn) + ( term1i * arx(i) + term2i * ary(i) + term3i * arz(i) )
enddo

! Process faces (parallel run): only the owner cell gets the contribution
do ib=1,numBoundaries
  if ( bctype(ib) /= 'process' ) cycle
  do i=1,nfaces(ib)
    iface = startFace(ib) + i
    ijp = owner(iface)
    ijn = iBndValueStart(ib) + i
    fxn = facint(iface)
    fxp = 1.0_dp-fxn
    term1i = (den(ijn)*utt(ijn)+dTdxi(1,ijn)*prtr*(vis(ijn)-viscos))*fxn+ &
             (den(ijp)*utt(ijp)+dTdxi(1,ijp)*prtr*(vis(ijp)-viscos))*fxp
    term2i = (den(ijn)*vtt(ijn)+dTdxi(2,ijn)*prtr*(vis(ijn)-viscos))*fxn+ &
             (den(ijp)*vtt(ijp)+dTdxi(2,ijp)*prtr*(vis(ijp)-viscos))*fxp
    term3i = (den(ijn)*wtt(ijn)+dTdxi(3,ijn)*prtr*(vis(ijn)-viscos))*fxn+ &
             (den(ijp)*wtt(ijp)+dTdxi(3,ijp)*prtr*(vis(ijp)-viscos))*fxp
    su(ijp) = su(ijp) - ( term1i * arx(iface) + term2i * ary(iface) + term3i * arz(iface) )
  enddo
enddo


end subroutine