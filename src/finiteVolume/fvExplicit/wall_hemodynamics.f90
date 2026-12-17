module wall_hemodynamics
!
!  Purpose:
!    Wall shear stress (WSS) based hemodynamic indicators on the boundaries of type 'wall'.
!
!      WSS   : traction vector of the fluid on the wall, tangential part,  mu_w (U_P - U_b)_t / d_n   [Pa]
!      TAWSS : 1/T int |WSS| dt                                                                       [Pa]
!      OSI   : 0.5 ( 1 - |int WSS dt| / int |WSS| dt ),  0 <= OSI <= 0.5                              [-]
!      RRT   : 1 / ( (1 - 2 OSI) TAWSS )                                                              [1/Pa]
!
!    The wall viscosity is the one used in the momentum equations, so Non-Newtonian models are included.
!    Time integrals are accumulated after every time step with time > wss_start (unsteady runs only). They are
!    saved to the file 'wss_accum' together with the restart file, so averaging survives a restart.
!    A region of interest (sphere, e.g. the aneurysm sac) gives separate statistics.
!
!    Parallel run: the time integrals are local to the process (wall faces of its subdomain, file wss_accum in processor<N>),
!    the area statistics and the flow rates of the openings are reduced over all processes and written by process 0.
!
  use types
  use parameters
  use geometry
  use variables, only: u, v, w, p, visw, flmass
  use utils, only: get_unit
  use mpi_module, only: myid, par_sum, par_max

  implicit none

  private

  logical  :: wss_calc = .false.
  real(dp) :: wss_start = 0.0_dp                              ! Start of time averaging [s]
  real(dp) :: wss_roi_center(3) = 0.0_dp                      ! Region of interest: sphere ...
  real(dp) :: wss_roi_radius = 0.0_dp                         ! ... of this radius (0 = off)
  real(dp) :: wss_low = 0.4_dp                                ! Threshold of low WSS [Pa]

  real(dp), allocatable, save :: sumv(:,:), summ(:)           ! int WSS dt, int |WSS| dt
  real(dp), save :: tacc = 0.0_dp
  logical, save :: initialized = .false.

  public :: wss_calc, wss_start, wss_roi_center, wss_roi_radius, wss_low
  public :: hemo_init, hemo_accumulate, hemo_write_patch, hemo_report, hemo_write_restart

contains


subroutine hemo_init
  integer :: unit, os, n
  real(dp) :: t

  if ( initialized ) return
  allocate( sumv(3,nwal), summ(nwal) )
  sumv = 0.0_dp; summ = 0.0_dp; tacc = 0.0_dp
  initialized = .true.

  if ( lread .and. ltransient ) then
    call get_unit( unit )
    open( unit=unit, file='wss_accum', form='unformatted', status='old', iostat=os )
    if ( os == 0 ) then
      read(unit,iostat=os) n, t, tacc
      if ( os == 0 .and. n == nwal .and. abs(t-time) < 1.0e-8_dp ) then
        read(unit) sumv, summ
        write(6,'(a,es12.4,a)') '  Read WSS time integrals, accumulated time = ', tacc, ' s'
      else
        tacc = 0.0_dp
        write(6,'(a)') '  File wss_accum does not match the restart file, time averaging starts anew.'
      endif
      close(unit)
    endif
  endif

end subroutine


subroutine wall_stress( iface, iWall, tw )
  integer, intent(in) :: iface, iWall
  real(dp), intent(out) :: tw(3)
  integer :: ijp, ijb
  real(dp) :: n(3), du(3)

  ijp = owner(iface)
  ijb = numCells + (iface - numInnerFaces)
  n = (/ arx(iface), ary(iface), arz(iface) /)
  n = n/norm2(n)
  du = (/ u(ijp)-u(ijb), v(ijp)-v(ijb), w(ijp)-w(ijb) /)
  du = du - dot_product(du,n)*n
  tw = max(viscos,visw(iWall))*du/dnw(iWall)

end subroutine


subroutine hemo_accumulate( dt )
  real(dp), intent(in) :: dt
  integer :: ib, i, iWall
  real(dp) :: tw(3)

  if ( .not. wss_calc .or. .not. ltransient ) return
  if ( time <= wss_start + 1.0e-6_dp*dt ) return

  iWall = 0
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'wall' ) cycle
    do i=1,nfaces(ib)
      iWall = iWall + 1
      call wall_stress( startFace(ib)+i, iWall, tw )
      sumv(:,iWall) = sumv(:,iWall) + tw*dt
      summ(iWall) = summ(iWall) + norm2(tw)*dt
    enddo
  enddo
  tacc = tacc + dt

end subroutine


subroutine indices( iWall, tawss, osi, rrt )
  integer, intent(in) :: iWall
  real(dp), intent(out) :: tawss, osi, rrt
  tawss = summ(iWall)/tacc
  osi = 0.0_dp
  if ( summ(iWall) > 0.0_dp ) osi = 0.5_dp*max( 0.0_dp, 1.0_dp - norm2(sumv(:,iWall))/summ(iWall) )
  rrt = 1.0_dp/max( (1.0_dp-2.0_dp*osi)*tawss, 1.0e-6_dp )
end subroutine


subroutine hemo_write_patch( unit, ib, iWall0 )
!
!  Cell data of the wall patch ib in .vtp format; iWall0 = number of wall faces of the preceding wall patches.
!
  integer, intent(in) :: unit, ib, iWall0
  integer :: i, iw
  real(dp) :: tw(3), tawss, osi, rrt
  real(dp), allocatable :: val(:,:)

  if ( .not. wss_calc ) return

  allocate( val(7,nfaces(ib)) )
  val = 0.0_dp
  do i=1,nfaces(ib)
    iw = iWall0 + i
    call wall_stress( startFace(ib)+i, iw, tw )
    val(1:3,i) = tw
    val(4,i) = norm2(tw)
    if ( tacc > 0.0_dp ) then
      call indices( iw, tawss, osi, rrt )
      val(5,i) = tawss; val(6,i) = osi; val(7,i) = rrt
    endif
  enddo

  write(unit,'(8x,a)') '<DataArray type="Float32" Name="WSS" NumberOfComponents="3" Format="ascii">'
  do i=1,nfaces(ib)
    write(unit,'(10x,3(1x,es15.7))') val(1:3,i)
  enddo
  write(unit,'(8x,a)') '</DataArray>'
  call scalar( 'WSSmag', val(4,:) )
  if ( tacc > 0.0_dp ) then
    call scalar( 'TAWSS', val(5,:) )
    call scalar( 'OSI', val(6,:) )
    call scalar( 'RRT', val(7,:) )
  endif

contains

  subroutine scalar( name, f )
    character( len=* ), intent(in) :: name
    real(dp), intent(in) :: f(:)
    integer :: j
    write(unit,'(8x,3a)') '<DataArray type="Float32" Name="', name, '" Format="ascii">'
    do j=1,size(f)
      write(unit,'(10x,es15.7)') f(j)
    enddo
    write(unit,'(8x,a)') '</DataArray>'
  end subroutine

end subroutine


subroutine hemo_report
!
!  Area weighted statistics of whole wall and region of interest, pressure and flow rate of openings.
!  Printed to the monitor file and appended to wall_hemodynamics.dat and openings.dat.
!
  integer :: ib, i, iface, ijb, iWall, ir, unit
  real(dp) :: a, tw(3), m, tawss, osi, rrt, q, pm, area
  real(dp) :: s(8,2)       ! area, WSS, maxWSS, low area, TAWSS, OSI, maxOSI, low TAWSS area
  character( len=5 ) :: region(2) = (/ 'wall ', 'roi  ' /)
  logical :: ex

  if ( .not. wss_calc ) return

  s = 0.0_dp
  iWall = 0
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'wall' ) cycle
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      iWall = iWall + 1
      a = sqrt( arx(iface)**2+ary(iface)**2+arz(iface)**2 )
      call wall_stress( iface, iWall, tw )
      m = norm2(tw)
      tawss = 0.0_dp; osi = 0.0_dp
      if ( tacc > 0.0_dp ) call indices( iWall, tawss, osi, rrt )
      do ir=1,2
        if ( ir == 2 ) then
          if ( norm2( (/ xf(iface), yf(iface), zf(iface) /) - wss_roi_center ) > wss_roi_radius ) cycle
        endif
        s(1,ir) = s(1,ir) + a
        s(2,ir) = s(2,ir) + a*m
        s(3,ir) = max( s(3,ir), m )
        if ( m < wss_low ) s(4,ir) = s(4,ir) + a
        s(5,ir) = s(5,ir) + a*tawss
        s(6,ir) = s(6,ir) + a*osi
        s(7,ir) = max( s(7,ir), osi )
        if ( tacc > 0.0_dp .and. tawss < wss_low ) s(8,ir) = s(8,ir) + a
      enddo
    enddo
  enddo

  ! Parallel run: sums and maxima over all processes
  do ir=1,2
    s(1,ir) = par_sum( s(1,ir) )
    s(2,ir) = par_sum( s(2,ir) )
    s(3,ir) = par_max( s(3,ir) )
    s(4,ir) = par_sum( s(4,ir) )
    s(5,ir) = par_sum( s(5,ir) )
    s(6,ir) = par_sum( s(6,ir) )
    s(7,ir) = par_max( s(7,ir) )
    s(8,ir) = par_sum( s(8,ir) )
  enddo

  if ( myid == 0 ) then
    inquire( file='wall_hemodynamics.dat', exist=ex )
    call get_unit( unit )
    open( unit=unit, file='wall_hemodynamics.dat', position='append' )
    if ( .not. ex ) write(unit,'(a)') '# step time region area[m2] WSSavg[Pa] WSSmax[Pa] lowWSSfrac '//&
                                      'TAWSSavg[Pa] OSIavg OSImax lowTAWSSfrac t_accum[s]'
  endif
  do ir=1,2
    if ( s(1,ir) <= 0.0_dp ) cycle
    s(2,ir) = s(2,ir)/s(1,ir); s(4:6,ir) = s(4:6,ir)/s(1,ir); s(8,ir) = s(8,ir)/s(1,ir)
    if ( myid /= 0 ) cycle
    write(unit,'(i8,es14.6,1x,a,9es13.5)') itime, time, region(ir), s(1:8,ir), tacc
    write(6,'(3a,es10.3,a,es10.3,a,f6.3)') '  WSS (', trim(region(ir)), '): area average =', s(2,ir), &
                                           ' Pa, max =', s(3,ir), ' Pa, low-WSS area fraction =', s(4,ir)
    if ( tacc > 0.0_dp ) write(6,'(3a,es10.3,a,f7.4,a,f7.4)') '  TAWSS (', trim(region(ir)), '): area average =', &
                                           s(5,ir), ' Pa, OSI average =', s(6,ir), ', OSI max =', s(7,ir)
  enddo
  if ( myid == 0 ) close(unit)

  if ( myid == 0 ) then
    inquire( file='openings.dat', exist=ex )
    call get_unit( unit )
    open( unit=unit, file='openings.dat', position='append' )
    if ( .not. ex ) write(unit,'(a)') '# step time patch Q_outward[m3/s] p_average[Pa]'
  endif
  do ib=1,numBoundaries
    if ( bctype(ib) == 'wall' .or. bctype(ib) == 'process' ) cycle
    q = 0.0_dp; pm = 0.0_dp; area = 0.0_dp
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      a = sqrt( arx(iface)**2+ary(iface)**2+arz(iface)**2 )
      q = q + flmass(iface)/densit
      pm = pm + a*p(owner(iface))
      area = area + a
    enddo
    q = par_sum( q ); pm = par_sum( pm ); area = par_sum( area )   ! the patch can be split between processes
    if ( myid /= 0 ) cycle
    write(unit,'(i8,es14.6,1x,a,2es15.6)') itime, time, trim(bcname(ib)), q, pm/area
    write(6,'(3a,es12.4,a,es12.4,a)') '  Opening ', trim(bcname(ib)), ': Q(out) =', q, ' m3/s, p =', pm/area, ' Pa'
  enddo
  if ( myid == 0 ) close(unit)

end subroutine


subroutine hemo_write_restart
  integer :: unit
  if ( .not. wss_calc .or. .not. ltransient .or. .not. initialized ) return
  call get_unit( unit )
  open( unit=unit, file='wss_accum', form='unformatted' )
  write(unit) nwal, time, tacc
  write(unit) sumv, summ
  close(unit)
end subroutine


end module
