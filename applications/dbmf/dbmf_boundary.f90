module dbmf_boundary
!
! Purpose:
!   Boundary conditions of the density-based multifluid solver, implemented as ghost states.
!
! Description:
!   The boundary type is the 'bctype' of the region in polyMesh/boundary. For a boundary face with outward
!   unit normal n and interior (primitive) state qi the routine 'boundary_state' returns the ghost state qg.
!   It is used twice:
!     1) with the CELL-CENTRE state of the owner, to fill the ghost positions ijb of the primitive fields
!        (these feed gradients, limiters and viscous fluxes),
!     2) with the RECONSTRUCTED face state of the owner, to get the right state of the Riemann problem at the
!        boundary face (so that e.g. a slip wall sees the exact mirror image of the face state and the mass
!        flux through it vanishes to round-off).
!
!   Reference data qbnd/Tbnd come from the boundary entries of 0/U, 0/p, 0/T, 0/alpha (see dbmf.f90:initialize_dbmf).
!   The composition (Y, alpha) is always taken from the interior for outgoing flow and from the reference state
!   for incoming flow.
!
!   bctype          condition
!   ------------    ----------------------------------------------------------------------------------------
!   wall            Euler: slip wall (normal velocity mirrored). Navier-Stokes: no-slip wall moving with the
!                   velocity given in 0/U; adiabatic, or isothermal if 0/T is 'Dirichlet' on that patch.
!   symmetry        mirror of the normal velocity, zero normal gradient of the scalars.
!   empty           2D front/back planes: as symmetry (their flux is the exact pressure flux, see dbmf_residual).
!   inlet           reservoir / supersonic inflow: the full reference state (den from p,T,alpha; U) is imposed,
!                   unless the interior flow leaves the domain supersonically (then extrapolation). This is the
!                   condition for the post-shock inflow of a shock-tube computation.
!   subsonicInlet   U, T, alpha from 0/U, 0/T, 0/alpha, static pressure extrapolated from the interior.
!   outlet,pressure subsonic: static pressure from 0/p, other variables extrapolated; supersonic: extrapolation.
!   farfield        characteristic (acoustic Riemann invariants p +- den c u_n) condition with the reference state
!                   as free stream.
!   transmissive    zero-gradient extrapolation of all variables.
!
use types
use geometry, only: arx, ary, arz, bctype
use dbmf_parameters
use dbmf_physics
use dbmf_fields, only: qbnd, Tbnd, isothermal

implicit none

private

public :: boundary_state

contains


subroutine boundary_state(ib, iface, ibf, qi, qg)
!
! ib    - boundary region,
! iface - global face index,
! ibf   - boundary face number (iface-numInnerFaces)
! qi    - interior primitive state,
! qg    - ghost primitive state.
!
  implicit none

  integer,  intent(in)  :: ib, iface, ibf
  real(dp), intent(in)  :: qi(nvar)
  real(dp), intent(out) :: qg(nvar)

  real(dp) :: are, nx, ny, nz, un, ci, Ti, Tg, uwn

  are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
  nx = arx(iface)/are
  ny = ary(iface)/are
  nz = arz(iface)/are

  un = qi(2)*nx + qi(3)*ny + qi(4)*nz

  select case ( trim(bctype(ib)) )

  case ( 'wall' )

    qg = qi

    if ( viscous ) then
      ! No-slip: face velocity = wall velocity
      qg(2) = 2.0_dp*qbnd(2,ibf) - qi(2)
      qg(3) = 2.0_dp*qbnd(3,ibf) - qi(3)
      qg(4) = 2.0_dp*qbnd(4,ibf) - qi(4)
      if ( isothermal(ib) ) then
        ! Face temperature = wall temperature, pressure extrapolated
        Ti = temperature( qi(1), qi(5), qi(ieq_al) )
        Tg = 2.0_dp*Tbnd(ibf) - Ti
        if ( Tg <= 0.0_dp ) Tg = Ti
        qg(1) = density_from_pTa( qi(5), Tg, qi(ieq_al) )
      endif
    else
      ! Slip wall, may move in its normal direction with the velocity given in 0/U
      uwn = qbnd(2,ibf)*nx + qbnd(3,ibf)*ny + qbnd(4,ibf)*nz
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

    ci = sound_speed( qi(1), qi(5), qi(ieq_al) )
    if ( un >= ci ) then
      qg = qi                  ! supersonic outflow through an inlet patch
    else
      qg = qbnd(:,ibf)
    endif

  case ( 'subsonicInlet' )

    ! U, T and composition prescribed, static pressure from the interior (one outgoing characteristic)
    qg = qbnd(:,ibf)
    qg(5) = qi(5)
    qg(1) = density_from_pTa( qi(5), Tbnd(ibf), qg(ieq_al) )
    qg(ieq_Y) = massfraction_from_pTa( qi(5), Tbnd(ibf), qg(ieq_al) )

  case ( 'outlet', 'pressure' )

    ci = sound_speed( qi(1), qi(5), qi(ieq_al) )
    qg = qi
    if ( un < ci ) qg(5) = qbnd(5,ibf)  ! subsonic: impose static pressure

  case ( 'farfield' )

    call farfield_state( qi, qbnd(:,ibf), nx, ny, nz, qg )

  case ( 'transmissive' )

    qg = qi

  case default

    write(*,'(a)') "  dbmf: unsupported boundary type '"//trim(bctype(ib))//"'"
    stop

  end select

end subroutine


pure subroutine farfield_state(qi, qinf, nx, ny, nz, qg)
!
! Characteristic far-field condition from the acoustic characteristic variables p +- Z u_n, Z = den c (interior):
!   outgoing  C+ = p_i + Z u_n,i,   incoming  C- = p_inf - Z u_n,inf
!   p_b = (C+ + C-)/2,  u_n,b = (C+ - C-)/(2 Z).
! Inflow (u_n,b < 0): tangential velocity, composition and entropy-like variables from the free stream; outflow: from the
! interior; the density follows from the isentropic relation d den = d p/c^2. Supersonic in/outflow: free stream / extrapolation.
!
  implicit none
  real(dp), intent(in)  :: qi(nvar), qinf(nvar), nx, ny, nz
  real(dp), intent(out) :: qg(nvar)

  real(dp) :: ci, cinf, uni, uninf, Z, pb, unb

  ci   = sound_speed( qi(1), qi(5), qi(ieq_al) )
  cinf = sound_speed( qinf(1), qinf(5), qinf(ieq_al) )
  uni   = qi(2)*nx + qi(3)*ny + qi(4)*nz
  uninf = qinf(2)*nx + qinf(3)*ny + qinf(4)*nz

  if ( uni <= -ci ) then        ! supersonic inflow
    qg = qinf
    return
  elseif ( uni >= ci ) then     ! supersonic outflow
    qg = qi
    return
  endif

  Z   = qi(1)*ci
  pb  = 0.5_dp*( qi(5) + qinf(5) + Z*( uni - uninf ) )
  unb = 0.5_dp*( uni + uninf + ( qi(5) - qinf(5) )/Z )

  if ( unb < 0.0_dp ) then
    qg = qinf
    qg(2:4) = qinf(2:4) + ( unb - uninf )*[nx,ny,nz]
    qg(5) = pb
    qg(1) = max( qinf(1) + ( pb - qinf(5) )/cinf**2, 0.1_dp*qinf(1) )
  else
    qg = qi
    qg(2:4) = qi(2:4) + ( unb - uni )*[nx,ny,nz]
    qg(5) = pb
    qg(1) = max( qi(1) + ( pb - qi(5) )/ci**2, 0.1_dp*qi(1) )
  endif

end subroutine

end module dbmf_boundary
