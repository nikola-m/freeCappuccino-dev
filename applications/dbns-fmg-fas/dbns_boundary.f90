module dbns_boundary
!
! Purpose:
!   Boundary conditions of the density-based solver, implemented as ghost states.
!
! Description:
!   The boundary type is the 'bctype' of the region in polyMesh/boundary. For a boundary face with outward
!   unit normal n and interior (primitive) state qi the routine 'boundary_state' returns the ghost state qg.
!   It is used twice:
!     1) with the CELL-CENTRE state of the owner, to fill the ghost positions ijb of den,u,v,w,p,T
!        (these feed gradients, limiters and viscous fluxes),
!     2) with the RECONSTRUCTED face state of the owner, to get the right state of the Riemann problem at the
!        boundary face (so that e.g. a slip wall sees the exact mirror image of the face state and the mass
!        flux through it vanishes to round-off).
!
!   Reference data qbnd/Tbnd come from the boundary entries of 0/U, 0/p, 0/T (see dbns.f90:initialize_dbns).
!
!   bctype          condition
!   ------------    ----------------------------------------------------------------------------------------
!   wall            Euler: slip wall (normal velocity mirrored). Navier-Stokes: no-slip wall moving with the
!                   velocity given in 0/U; adiabatic, or isothermal if 0/T is 'Dirichlet' on that patch.
!   symmetry        mirror of the normal velocity, zero normal gradient of the scalars.
!   empty           2D front/back planes: as symmetry (their flux is the exact pressure flux, see dbns_residual).
!   inlet           supersonic or "reservoir" inflow: the full reference state (den from p,T; U) is imposed,
!                   unless the interior flow leaves the domain supersonically (then extrapolation).
!   subsonicInlet   U and T from 0/U, 0/T, static pressure extrapolated from the interior (subsonic inflow).
!   outlet,pressure subsonic: static pressure from 0/p, other variables extrapolated; supersonic: extrapolation.
!   farfield        characteristic (Riemann invariant) condition with the reference state as free stream.
!   transmissive    zero-gradient extrapolation of all variables.
!
use types
use geometry, only: arx, ary, arz, bctype
use dbns_parameters
use dbns_physics
use dbns_fields, only: qbnd, Tbnd, isothermal

implicit none

private

public :: boundary_state, boundary_ghost

contains


subroutine boundary_state(ib, iface, ibf, qi, qg)
!
! ib    - boundary region,  iface - global face index,  ibf - boundary face number (iface-numInnerFaces)
! qi    - interior primitive state,  qg - ghost primitive state.
!
  implicit none

  integer,  intent(in)  :: ib, iface, ibf
  real(dp), intent(in)  :: qi(nvar)
  real(dp), intent(out) :: qg(nvar)

  real(dp) :: are

  are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
  call boundary_ghost( ib, arx(iface)/are, ary(iface)/are, arz(iface)/are, qbnd(:,ibf), Tbnd(ibf), qi, qg )

end subroutine


subroutine boundary_ghost(ib, nx, ny, nz, qref, Tref, qi, qg)
!
! Ghost state for a face of boundary region ib with outward unit normal (nx,ny,nz), reference (primitive)
! state qref and wall/inflow temperature Tref. Used on the fine mesh (boundary_state) and on the agglomerated
! levels of the multigrid (their boundary faces carry area-weighted reference states).
!
  implicit none

  integer,  intent(in)  :: ib
  real(dp), intent(in)  :: nx, ny, nz, qref(nvar), Tref, qi(nvar)
  real(dp), intent(out) :: qg(nvar)

  real(dp) :: un, ci, Ti, Tg, uwn

  un = qi(2)*nx + qi(3)*ny + qi(4)*nz

  select case ( trim(bctype(ib)) )

  case ( 'wall' )

    qg = qi

    if ( viscous ) then
      ! No-slip: face velocity = wall velocity
      qg(2) = 2.0_dp*qref(2) - qi(2)
      qg(3) = 2.0_dp*qref(3) - qi(3)
      qg(4) = 2.0_dp*qref(4) - qi(4)
      if ( isothermal(ib) ) then
        ! Face temperature = wall temperature, pressure extrapolated
        Ti = temperature( qi(1), qi(5) )
        Tg = 2.0_dp*Tref - Ti
        ! T_P > 2 T_wall (hot gas next to a cold wall): keep a positive ghost temperature below the wall value
        ! (the viscous flux takes the wall temperature itself)
        Tg = max( Tg, 0.2_dp*Tref )
        qg(1) = qi(5)/( Rgas*Tg )
      endif
    else
      ! Slip wall, may move in its normal direction with the velocity given in 0/U
      uwn = qref(2)*nx + qref(3)*ny + qref(4)*nz
      qg(2) = qi(2) - 2.0_dp*(un-uwn)*nx
      qg(3) = qi(3) - 2.0_dp*(un-uwn)*ny
      qg(4) = qi(4) - 2.0_dp*(un-uwn)*nz
    endif

  case ( 'symmetry', 'empty' )

    qg = qi
    qg(2) = qi(2) - 2.0_dp*un*nx
    qg(3) = qi(3) - 2.0_dp*un*ny
    qg(4) = qi(4) - 2.0_dp*un*nz

  case ( 'inlet' )

    ci = sound_speed( qi(1), qi(5) )
    if ( un >= ci ) then
      qg = qi                  ! supersonic outflow through an inlet patch
    else
      qg = qref
    endif

  case ( 'subsonicInlet' )

    ! U and T prescribed, static pressure from the interior (one outgoing characteristic)
    qg = qref
    qg(5) = qi(5)
    qg(1) = qi(5)/( Rgas*Tref )

  case ( 'outlet', 'pressure' )

    ci = sound_speed( qi(1), qi(5) )
    qg = qi
    if ( un < ci ) qg(5) = qref(5)  ! subsonic: impose static pressure

  case ( 'farfield' )

    call farfield_state( qi, qref, nx, ny, nz, qg )

  case ( 'transmissive' )

    qg = qi

  case default

    write(*,'(a)') "  dbns: unsupported boundary type '"//trim(bctype(ib))//"'"
    stop

  end select

end subroutine


pure subroutine farfield_state(qi, qinf, nx, ny, nz, qg)
!
! Characteristic far-field condition based on the 1D Riemann invariants normal to the boundary:
!   R+ = un_i + 2 c_i/(gamma-1) (from the interior),  R- = un_inf - 2 c_inf/(gamma-1) (from outside),
! entropy and tangential velocity from upstream. Supersonic in/outflow: free stream / extrapolation.
!
  implicit none
  real(dp), intent(in)  :: qi(nvar), qinf(nvar), nx, ny, nz
  real(dp), intent(out) :: qg(nvar)

  real(dp) :: ci, cinf, uni, uninf, rp, rm, unb, cb, sb, denb

  ci   = sound_speed( qi(1), qi(5) )
  cinf = sound_speed( qinf(1), qinf(5) )
  uni   = qi(2)*nx + qi(3)*ny + qi(4)*nz
  uninf = qinf(2)*nx + qinf(3)*ny + qinf(4)*nz

  if ( uni <= -ci ) then        ! supersonic inflow
    qg = qinf
    return
  elseif ( uni >= ci ) then     ! supersonic outflow
    qg = qi
    return
  endif

  rp = uni   + 2.0_dp*ci  /(gamma-1.0_dp)
  rm = uninf - 2.0_dp*cinf/(gamma-1.0_dp)
  unb = 0.5_dp*(rp+rm)
  cb  = 0.25_dp*(gamma-1.0_dp)*(rp-rm)

  if ( unb < 0.0_dp ) then
    ! inflow: entropy and tangential velocity of the free stream
    sb = qinf(5)/qinf(1)**gamma
    qg(2:4) = qinf(2:4) + (unb-uninf)*[nx,ny,nz]
  else
    ! outflow: entropy and tangential velocity of the interior
    sb = qi(5)/qi(1)**gamma
    qg(2:4) = qi(2:4) + (unb-uni)*[nx,ny,nz]
  endif

  denb = ( cb**2/(gamma*sb) )**(1.0_dp/(gamma-1.0_dp))
  qg(1) = denb
  qg(5) = denb*cb**2/gamma

end subroutine

end module dbns_boundary
