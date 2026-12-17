module nablap

use types
use interpolation, only: face_value_central, face_value_cds

implicit none

  character(len=10) :: pscheme = 'linear' ! Interpolation scheme for pressure: "linear", "central" or "weighted".

private

public :: gradp_and_sources
public :: pscheme ! parameter for input.nml

contains
    
!***********************************************************************
!
subroutine gradp_and_sources(p, correction)
!
!***********************************************************************

  use geometry
  use parameters, only: small
  use variables, only: dPdxi
  use sparse_matrix, only: su,sv,sw,apu
  use porous_media, only: porous, por_face_pressure, por_bnd_pressure
  use mpi_module, only: isproc, fine_halo, halo_exchange

  implicit none

  real(dp), dimension(numTotal), intent(inout) :: p
  logical, intent(in), optional :: correction   ! p is a pressure correction: no resistance force term in the porous
                                                ! body force weighted face pressure (its weights are used)

  ! Local
  integer :: i,ijp,ijn,ijb,iface,istage
  real(dp) :: dfxe,dfye,dfze
  real(dp) :: pf
  real(dp) :: volr
  real(dp) :: wpn, cpf
  real(dp) :: pb
  logical :: corr

  corr = .false.
  if ( present(correction) ) corr = correction

!
!***********************************************************************
!
  ! Clear source arrays
  su = 0.0_dp
  sv = 0.0_dp
  sw = 0.0_dp  

  ! Parallel run: pressure and diagonal coefficients in halo cells (process faces are interpolated like inner faces)
  if ( fine_halo%n > 0 ) then
    call halo_exchange( fine_halo, p )
    call halo_exchange( fine_halo, apu )
  endif


  ! Accumulate  sum(-pf*Sf.x), sum(-pf*Sf.y), and sum(-pf*Sf.x) in source vectors su, sv, and sw.
  ! for each cell, by looping over inner faces at first.


  if ( pscheme == 'linear' .or. pscheme == 'central' ) then

    do i=1,numInnerFaces
      ijp = owner(i)
      ijn = neighbour(i)

      ! Value of the variable at cell-face center
      pf = face_value_cds( ijp, ijn, facint(i), p )

      ! Porous zones: body force weighted face pressure at faces of porous cells
      if ( porous ) then
        if ( por_face_pressure( ijp, ijn, i, wpn, cpf ) ) pf = (1.0_dp-wpn)*p(ijp) + wpn*p(ijn) + merge(0.0_dp, cpf, corr)
      endif


      ! Contribution =(interpolated mid-face value)x(area)
      dfxe = pf*arx(i)
      dfye = pf*ary(i)
      dfze = pf*arz(i)

      ! Accumulate contribution at cell center and neighbour.
      ! ***NOTE, we calculate negative Divergence, therefore opposite sign (minus in front of e.g. dfxe, etc.) 
      su(ijp) = su(ijp)-dfxe
      sv(ijp) = sv(ijp)-dfye
      sw(ijp) = sw(ijp)-dfze
       
      su(ijn) = su(ijn)+dfxe
      sv(ijn) = sv(ijn)+dfye
      sw(ijn) = sw(ijn)+dfze

    enddo

  elseif ( pscheme == 'weighted' ) then

    do i=1,numInnerFaces
      ijp = owner(i)
      ijn = neighbour(i)

      ! Pressure on face based on "Standard" interpolation in Fluent.
      ! This is weighted interpolation where weights are mass flows estimated at respective cell center
      pf = ( p(ijp)*Apu(ijp)+p(ijn)*Apu(ijn) ) / ( Apu(ijp) + Apu(ijn) + small )
      if ( porous ) then
        if ( por_face_pressure( ijp, ijn, i, wpn, cpf ) ) pf = (1.0_dp-wpn)*p(ijp) + wpn*p(ijn) + merge(0.0_dp, cpf, corr)
      endif


      ! Contribution =(interpolated mid-face value)x(area)
      dfxe = pf*arx(i)
      dfye = pf*ary(i)
      dfze = pf*arz(i)

      ! Accumulate contribution at cell center and neighbour.
      ! ***NOTE, we calculate negative Divergence, therefore opposite sign (minus in front of e.g. dfxe, etc.) 
      su(ijp) = su(ijp)-dfxe
      sv(ijp) = sv(ijp)-dfye
      sw(ijp) = sw(ijp)-dfze
       
      su(ijn) = su(ijn)+dfxe
      sv(ijn) = sv(ijn)+dfye
      sw(ijn) = sw(ijn)+dfze

    enddo

  else

    write(*,'(a)') ' '
    write(*,'(a)') 'Fatal error: non-existing interpolation scheme for pressure!'
    stop

  endif


  ! From accumulation in su, sv, and sw we'll calculate the pressure gradient dPdxi.

 
  ! Update pressure at boundary faces and calculate gradient in two stages.
  ! Stage 1: by simple zero gradient extrapolation to boundaries;
  ! Stage 2: by linear extrapolation using newly created gradients to update p at wall boundries.
  do istage=1,2

    ! Update boundary pressure
    call bpres(p,istage)
    if ( porous .and. .not. corr ) call por_bnd_pressure(p)   ! dp/dn = f.n at walls/symmetry of porous cells


    ! Recalculate sum(-pf*Sf) over inner faces in second stage only if we use 'central' scheme
    ! because in the first stage we didn't have necessary pressure gradients dPdxi.
    if ( istage == 2 .and. pscheme == 'central' ) then

      ! Clear source arrays
      su = 0.0_dp
      sv = 0.0_dp
      sw = 0.0_dp 

      do i=1,numInnerFaces
        ijp = owner(i)
        ijn = neighbour(i)

        pf = face_value_central( ijp, ijn, xf(i), yf(i), zf(i),  p, dPdxi ) 
        if ( porous ) then
          if ( por_face_pressure( ijp, ijn, i, wpn, cpf ) ) pf = (1.0_dp-wpn)*p(ijp) + wpn*p(ijn) + merge(0.0_dp, cpf, corr)
        endif


        ! Contribution =(interpolated mid-face value)x(area)
        dfxe = pf*arx(i)
        dfye = pf*ary(i)
        dfze = pf*arz(i)

        ! Accumulate contribution at cell center and neighbour.
        ! ***NOTE, we calculate negative Divergence, therefore opposite sign (minus in front of e.g. dfxe, etc.) 
        su(ijp) = su(ijp)-dfxe
        sv(ijp) = sv(ijp)-dfye
        sw(ijp) = sw(ijp)-dfze
         
        su(ijn) = su(ijn)+dfxe
        sv(ijn) = sv(ijn)+dfye
        sw(ijn) = sw(ijn)+dfze

      enddo

    endif


    ! Take stored accumulation - note the minus sign because in su,sv and sw, we have negative divergence.
    dpdxi(1,1:numCells) = -su(1:numCells) 
    dpdxi(2,1:numCells) = -sv(1:numCells) 
    dpdxi(3,1:numCells) = -sw(1:numCells) 


    ! Contribution from boundaries.
    do i=1,numBoundaryFaces
      iface = numInnerFaces + i
      ijp = owner(iface)
      ijb = numCells + i
    
      pb = p(ijb)
      if ( isproc(i) ) pb = process_face_pressure( p, ijp, ijb, iface, corr )

      dpdxi(1,ijp) = dpdxi(1,ijp) + pb*arx(iface)
      dpdxi(2,ijp) = dpdxi(2,ijp) + pb*ary(iface)
      dpdxi(3,ijp) = dpdxi(3,ijp) + pb*arz(iface)

    enddo

    ! Finally calculate gradient components at cv-centers by dividing the accumulated sum by vol(inp)
    do ijp=1,numCells
      volr = 1.0_dp/vol(ijp)
      dpdxi(:,ijp) = dpdxi(:,ijp)*volr
    enddo

    ! Parallel run: pressure gradient in halo cells
    if ( fine_halo%n > 0 ) call halo_exchange( fine_halo, dpdxi )

  end do


  ! Now when we have the correct p values at boundaries we'll add 
  ! boundary faces contribution to su,sv, and sw vectors.


  ! Contribution from boundaries.
  do i=1,numBoundaryFaces
    iface = numInnerFaces + i
    ijp = owner(iface)
    ijb = numCells + i
  
    pb = p(ijb)
    if ( isproc(i) ) pb = process_face_pressure( p, ijp, ijb, iface, corr )

    su(ijp) = su(ijp) - pb*arx(iface)
    sv(ijp) = sv(ijp) - pb*ary(iface)
    sw(ijp) = sw(ijp) - pb*arz(iface)

  enddo



end subroutine


real(dp) function process_face_pressure( p, ijp, ijn, iface, corr )
!
! Face value of the pressure at a process face (parallel run): interpolation between the owner cell and the halo cell
! like on an inner face, the same scheme in the neighbouring subdomain gives the same value.
!
  use geometry, only: numTotal, facint
  use parameters, only: small
  use sparse_matrix, only: apu
  use porous_media, only: porous, por_face_pressure
  implicit none
  real(dp), dimension(numTotal), intent(in) :: p
  integer, intent(in) :: ijp, ijn, iface
  logical, intent(in) :: corr
  real(dp) :: wpn, cpf

  if ( pscheme == 'weighted' ) then
    process_face_pressure = ( p(ijp)*apu(ijp) + p(ijn)*apu(ijn) ) / ( apu(ijp) + apu(ijn) + small )
  else
    process_face_pressure = face_value_cds( ijp, ijn, facint(iface), p )
  endif

  ! Porous zones: body force weighted face pressure at faces between the zones (same as on inner faces)
  if ( porous ) then
    if ( por_face_pressure( ijp, ijn, iface, wpn, cpf ) ) &
      process_face_pressure = (1.0_dp-wpn)*p(ijp) + wpn*p(ijn) + merge(0.0_dp, cpf, corr)
  endif

end function


end module