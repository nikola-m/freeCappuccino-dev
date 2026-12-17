module hemodynamic_inflow
!
!  Purpose:
!    Boundary conditions for flow in vascular geometries with arbitrarily oriented, nearly circular openings.
!
!    1) Inlets (bctype 'inlet') listed in inflow_name: the volumetric flow rate Q(t) is prescribed. The velocity is
!       directed along the inward normal of the patch, with the profile
!         'plug'      : uniform,
!         'parabolic' : Poiseuille, 1 - (r/R)^2,
!         'womersley' : Poiseuille for the mean flow plus the Womersley solution for every harmonic of Q(t).
!       The radius R is taken from the rim of the patch in the angular direction of the face (non-circular openings).
!       Every harmonic is normalized with the discrete patch flux, so that the sum of face fluxes is exactly Q(t).
!       Q(t) is mean flow rate inflow_Q times a periodic waveform read from a file with lines "t/T  q" (q is
!       normalized by its own mean). Without a waveform file the inflow is steady.
!
!    2) Outlets (bctype 'outlet') listed in outflow_name: patch i takes the fraction outflow_fraction(i) of the total
!       inflow (e.g. Murray's law). The boundary velocity is the zero-gradient extrapolation plus a uniform normal
!       correction on the patch, which also works for vanishing or reversed flow.
!
!    Parallel run: a patch can be split between processes. The shape of the inlet profile (radius of the patch rim, normal,
!    area, normalisation) is calculated from the faces of the whole patch, gathered on all processes (a patch is small compared
!    to the mesh); flow rates and the outlet flux are sums over all processes.
!
!  Reference:
!    J.R. Womersley, J. Physiol. 127 (1955) 553-563.
!
  use types
  use parameters, only: densit, viscos, flomas, pi
  use geometry
  use variables, only: u, v, w, den, flmass
  use utils, only: get_unit
  use mpi_module, only: parallel, myid, case_dir, abort_run, allgather_real, par_sum

  implicit none

  private

  integer, parameter :: maxp = 10      ! Max. no. of controlled inlets and outlets
  integer, parameter :: maxharm = 30   ! Max. no. of harmonics
  integer, parameter :: nsample = 512  ! Samples of the waveform for the Fourier transform

  ! Parameters set through namelist - see read_input.f90
  character( len=30 ) :: inflow_name(maxp) = ''
  real(dp)            :: inflow_Q(maxp) = 0.0_dp             ! Mean volumetric flow rate into the domain [m3/s]
  character( len=30 ) :: inflow_profile = 'parabolic'
  character( len=80 ) :: inflow_waveform(maxp) = ''
  real(dp)            :: inflow_period = 1.0_dp              ! Period of the waveform [s]
  integer             :: inflow_nharm = 10                   ! Number of harmonics retained
  real(dp)            :: inflow_mu = -1.0_dp                 ! Viscosity for the Womersley number (<=0: viscos)
  character( len=30 ) :: outflow_name(maxp) = ''
  real(dp)            :: outflow_fraction(maxp) = 0.0_dp

  type inlet_type
    integer :: ib = 0
    real(dp) :: normal(3) = 0.0_dp                           ! Inward unit normal
    complex(dp) :: c(0:maxharm) = (0.0_dp,0.0_dp)            ! Q(t) = Re sum_k c_k exp(i k omega t)
    complex(dp), allocatable :: shp(:,:)                     ! Face velocity for unit amplitude (face, harmonic)
  end type

  type(inlet_type) :: inl(maxp)
  integer :: nctl = 0 ! no. of controlled inlets and outlets (up to maxp see above)
  integer :: nh = 0 ! no. of harmonics (up to maxharm see above)
  logical :: pulsatile = .false.
  logical :: split_active = .false.
  real(dp), allocatable :: frac(:)                           ! Outflow fraction per boundary region

  public :: inflow_name, inflow_Q, inflow_profile, inflow_waveform, inflow_period, inflow_nharm, inflow_mu
  public :: outflow_name, outflow_fraction
  public :: inflow_init, inflow_apply, outflow_split, split_active, pulsatile

contains


integer function find_patch( name, type )
  character( len=* ), intent(in) :: name, type
  integer :: ib
  find_patch = 0
  do ib=1,numBoundaries
    if ( trim(bcname(ib)) == trim(name) ) find_patch = ib
  enddo
  if ( find_patch == 0 ) then
    call abort_run( 'Fatal error: boundary region '//trim(name)//' does not exist.' )
  endif
  if ( trim(bctype(find_patch)) /= type ) then
    call abort_run( 'Fatal error: boundary region '//trim(name)//' has to be of type '//type//'.' )
  endif
end function


subroutine inflow_init
  integer :: i, ib, k
  real(dp) :: s

  nctl = 0
  do i=1,maxp
    if ( len_trim(inflow_name(i)) == 0 ) cycle
    nctl = nctl + 1
    inl(nctl)%ib = find_patch( inflow_name(i), 'inlet' )
    inl(nctl)%c = (0.0_dp,0.0_dp)
    inl(nctl)%c(0) = cmplx( inflow_Q(i), 0.0_dp, dp )
    if ( len_trim(inflow_waveform(i)) > 0 ) then
      call read_waveform( inflow_waveform(i), inflow_Q(i), inl(nctl)%c )
      pulsatile = .true.
    endif
  enddo

  nh = 0
  if ( pulsatile ) nh = min( inflow_nharm, maxharm )

  do i=1,nctl
    call face_shapes( inl(i) )
  enddo

  ! Outflow split
  allocate( frac(numBoundaries) )
  frac = 0.0_dp
  s = 0.0_dp
  do i=1,maxp
    if ( len_trim(outflow_name(i)) == 0 ) cycle
    ib = find_patch( outflow_name(i), 'outlet' )
    frac(ib) = outflow_fraction(i)
    s = s + outflow_fraction(i)
    split_active = .true.
  enddo
  if ( split_active ) then
    do ib=1,numBoundaries
      if ( bctype(ib) == 'outlet' .and. frac(ib) <= 0.0_dp ) then
        call abort_run( 'Fatal error: no positive outflow_fraction for outlet '//trim(bcname(ib))//'.' )
      endif
    enddo
    frac = frac/s
    do ib=1,numBoundaries
      if ( bctype(ib) == 'outlet' ) write(6,'(3a,f8.4)') '  Outflow fraction of ', trim(bcname(ib)), ': ', frac(ib)
    enddo
  endif

  if ( pulsatile ) then
    do i=1,nctl
      write(6,'(3a)') '  Waveform harmonics (k, |c_k|/Qmean) of ', trim(bcname(inl(i)%ib)), ':'
      do k=1,nh
        write(6,'(4x,i3,es12.4)') k, abs(inl(i)%c(k))/abs(inl(i)%c(0))
      enddo
    enddo
  endif

end subroutine


subroutine read_waveform( file, qmean, c )
  character( len=* ), intent(in) :: file
  real(dp), intent(in) :: qmean
  complex(dp), intent(inout) :: c(0:maxharm)

  integer, parameter :: maxpts = 2000
  integer :: unit, os, n, i, j, k
  character( len=200 ) :: line
  real(dp) :: tp(0:maxpts+1), qp(0:maxpts+1), q(0:nsample-1), t, mean

  call get_unit( unit )
  open( unit=unit, file=trim(file), status='old', iostat=os )
  if ( os /= 0 .and. parallel ) then   ! parallel run: the working directory is processor<N>, the file is in the case directory
    open( unit=unit, file=trim(case_dir)//trim(file), status='old', iostat=os )
  endif
  if ( os /= 0 ) then
    call abort_run( 'Fatal error: cannot open waveform file '//trim(file) )
  endif
  n = 0
  do
    read(unit,'(a)',iostat=os) line
    if ( os /= 0 ) exit
    line = adjustl(line)
    if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    if ( n == maxpts ) exit
    n = n + 1
    read(line,*) tp(n), qp(n)
  enddo
  close(unit)
  if ( n < 3 ) then
    call abort_run( 'Fatal error: waveform needs at least 3 points with 0 <= t/T < 1.' )
  endif
  if ( tp(n) >= 1.0_dp - 1.0e-9_dp ) n = n - 1     ! the point t/T = 1 repeats t/T = 0

  ! Periodic extension and linear resampling
  tp(0) = tp(n) - 1.0_dp;   qp(0) = qp(n)
  tp(n+1) = tp(1) + 1.0_dp; qp(n+1) = qp(1)
  do j=0,nsample-1
    t = real(j,dp)/nsample
    do i=0,n
      if ( t >= tp(i) .and. t <= tp(i+1) ) exit
    enddo
    q(j) = qp(i) + ( qp(i+1)-qp(i) )*( t-tp(i) )/( tp(i+1)-tp(i) )
  enddo
  mean = sum(q)/nsample

  c = (0.0_dp,0.0_dp)
  c(0) = cmplx( qmean, 0.0_dp, dp )
  do k=1,min(inflow_nharm,maxharm)
    do j=0,nsample-1
      t = 2.0_dp*pi*real(k,dp)*real(j,dp)/nsample
      c(k) = c(k) + q(j)*cmplx( cos(t), -sin(t), dp )
    enddo
    c(k) = c(k)*2.0_dp*qmean/(mean*nsample)
  enddo

end subroutine


complex(dp) function j0_complex( z )
!  Power series, adequate for |z| < ~25 in double precision (Womersley number of arteries below the aorta).
  complex(dp), intent(in) :: z
  complex(dp) :: term, q
  integer :: m
  q = -0.25_dp*z*z
  term = (1.0_dp,0.0_dp)
  j0_complex = term
  do m=1,200
    term = term*q/real(m*m,dp)
    j0_complex = j0_complex + term
    if ( abs(term) < 1.0e-17_dp*abs(j0_complex) ) exit
  enddo
end function


pure logical function pt_before( x1, y1, z1, x2, y2, z2 )
!  Lexicographic order of two points (canonical order of the end points of an edge in a parallel run)
  real(dp), intent(in) :: x1, y1, z1, x2, y2, z2
  if( x1 /= x2 ) then
    pt_before = x1 < x2
  elseif( y1 /= y2 ) then
    pt_before = y1 < y2
  else
    pt_before = z1 < z2
  endif
end function


subroutine face_shapes( s )
!
!  Shape of the profile over the faces of the inlet patch. The patch geometry is gathered from all processes (in a serial run
!  it is just the patch): gxf(6,ngf) face centre and area vector, gex(6,nge) end points of the face edges. The shape functions
!  are calculated for all faces of the patch, every process keeps those of its own faces (offset in the gathered list).
!
  type(inlet_type), intent(inout) :: s

  integer :: ib, i, j, k, iface, n1, n2, nf, ne, m, ngf, nge, ntmp, offset
  real(dp) :: area, cen(3), sn(3), e1(3), e2(3), d(3), r, rr, rmax, a, req, alpha, mu, om, flux1
  real(dp) :: px, py, ax, ay, bx, by, det, t, lam, p1(3), p2(3)
  real(dp), allocatable :: sr(:), an(:), lf(:), le(:), gf(:), ge(:), cnt(:)
  real(dp), allocatable :: gxf(:,:), gex(:,:)
  complex(dp), allocatable :: gshp(:)
  logical, allocatable :: rim(:)
  complex(dp) :: lambda, j0l, sumc

  ib = s%ib
  nf = nfaces(ib)

  ! Local faces: centre and area vector; local edges (end points)
  ne = sum( nnodes(startFace(ib)+1:startFace(ib)+nf) )
  allocate( lf(6*nf), le(6*ne) )
  m = 0
  do i=1,nf
    iface = startFace(ib) + i
    lf(6*(i-1)+1:6*(i-1)+6) = (/ xf(iface), yf(iface), zf(iface), arx(iface), ary(iface), arz(iface) /)
    do j=1,nnodes(iface)
      n1 = node(j,iface)
      n2 = node(mod(j,nnodes(iface))+1,iface)
      p1 = (/ x(n1), y(n1), z(n1) /)
      p2 = (/ x(n2), y(n2), z(n2) /)
      ! order of the end points: by node number (serial run) or by coordinates (parallel run: node numbers are local)
      if ( parallel ) then
        if ( .not. pt_before( p1(1),p1(2),p1(3), p2(1),p2(2),p2(3) ) ) then
          d = p1; p1 = p2; p2 = d
        endif
      else
        if ( n1 > n2 ) then
          d = p1; p1 = p2; p2 = d
        endif
      endif
      le(6*m+1:6*m+6) = (/ p1, p2 /)
      m = m + 1
    enddo
  enddo

  call allgather_real( 6*nf, lf, ntmp, gf );  ngf = ntmp/6
  call allgather_real( 6*ne, le, ntmp, ge );  nge = ntmp/6
  allocate( gxf(6,ngf), gex(6,nge) )
  gxf = reshape( gf(1:6*ngf), (/ 6, ngf /) )
  gex = reshape( ge(1:6*nge), (/ 6, nge /) )

  ! Position of the local faces in the gathered list
  call allgather_real( 1, (/ real(nf,dp) /), ntmp, cnt )
  offset = nint( sum( cnt(1:myid) ) )

  area = 0.0_dp; cen = 0.0_dp; sn = 0.0_dp
  do i=1,ngf
    a = sqrt( gxf(4,i)**2 + gxf(5,i)**2 + gxf(6,i)**2 )
    area = area + a
    cen = cen + a*gxf(1:3,i)
    sn = sn - gxf(4:6,i)
  enddo
  cen = cen/area
  s%normal = sn/norm2(sn)
  req = sqrt(area/pi)

  ! Basis in the plane of the opening
  e1 = (/ 1.0_dp, 0.0_dp, 0.0_dp /)
  if ( abs(s%normal(1)) > 0.9_dp ) e1 = (/ 0.0_dp, 1.0_dp, 0.0_dp /)
  e1 = e1 - dot_product(e1,s%normal)*s%normal
  e1 = e1/norm2(e1)
  e2 = (/ s%normal(2)*e1(3)-s%normal(3)*e1(2), s%normal(3)*e1(1)-s%normal(1)*e1(3), s%normal(1)*e1(2)-s%normal(2)*e1(1) /)

  ! Rim of the patch: edges which belong to one face only
  allocate( rim(nge) )
  rim = .true.
  do i=1,nge
    do j=i+1,nge
      if ( all( gex(:,i) == gex(:,j) ) ) then
        rim(i) = .false.
        rim(j) = .false.
      endif
    enddo
  enddo

  ! Relative radius r/R(theta) of every face centre
  allocate( sr(ngf), an(ngf) )
  do i=1,ngf
    d = gxf(1:3,i) - cen
    px = dot_product(d,e1); py = dot_product(d,e2)
    r = sqrt(px*px+py*py)
    an(i) = -( gxf(4,i)*s%normal(1) + gxf(5,i)*s%normal(2) + gxf(6,i)*s%normal(3) )
    rmax = 0.0_dp
    if ( r > 1.0e-10_dp*req ) then
      do m=1,nge
        if ( .not. rim(m) ) cycle
        d = gex(1:3,m) - cen
        ax = dot_product(d,e1); ay = dot_product(d,e2)
        d = gex(4:6,m) - cen
        bx = dot_product(d,e1) - ax; by = dot_product(d,e2) - ay
        ! ray t*(px,py)/r  =  a + lam*b
        det = -(px*by - py*bx)/r
        if ( abs(det) < 1.0e-30_dp ) cycle
        t = -(ax*by - ay*bx)/det
        lam = (px*ay - py*ax)/r/det
        if ( t > 0.0_dp .and. lam >= -1.0e-8_dp .and. lam <= 1.0_dp+1.0e-8_dp ) rmax = max(rmax,t)
      enddo
    endif
    rr = rmax
    if ( rr <= 0.0_dp ) rr = req
    sr(i) = min( r/rr, 1.0_dp )
  enddo

  mu = inflow_mu
  if ( mu <= 0.0_dp ) mu = viscos

  allocate( s%shp(nf,0:nh), gshp(ngf) )
  flux1 = 0.0_dp
  do k=0,nh
    alpha = 0.0_dp
    if ( k > 0 ) then
      om = 2.0_dp*pi*real(k,dp)/inflow_period
      alpha = req*sqrt( om*densit/mu )
    endif
    if ( trim(inflow_profile) == 'plug' ) then
      gshp = (1.0_dp,0.0_dp)
    elseif ( trim(inflow_profile) == 'parabolic' .or. k == 0 ) then
      gshp = cmplx( 1.0_dp - sr**2, 0.0_dp, dp )
    elseif ( trim(inflow_profile) == 'womersley' ) then
      if ( alpha > 25.0_dp ) then
        call abort_run( 'Fatal error: Womersley number above 25, reduce inflow_nharm.' )
      endif
      lambda = alpha*cmplx( cos(0.75_dp*pi), sin(0.75_dp*pi), dp )
      j0l = j0_complex( lambda )
      do i=1,ngf
        gshp(i) = (1.0_dp,0.0_dp) - j0_complex( lambda*sr(i) )/j0l
      enddo
    else
      call abort_run( 'Fatal error: unknown inflow_profile '//trim(inflow_profile) )
    endif
    ! Normalization: unit volumetric flow rate into the domain
    sumc = sum( gshp*an )
    gshp = gshp/sumc
    if ( k == 0 ) flux1 = real( sum( gshp*an ) )
    s%shp(:,k) = gshp(offset+1:offset+nf)
  enddo

  if ( myid == 0 ) then
    write(6,'(3a)') '  Inlet ', trim(bcname(ib)), ':'
    write(6,'(4x,a,es12.4,a,es12.4,a)') 'area =', area, ' m2,  equivalent radius =', req, ' m'
    write(6,'(4x,a,3f9.5)') 'inward normal =', s%normal
    write(6,'(4x,a,es12.4,a,es12.4,a)') 'mean flow rate =', real(s%c(0))*flux1, ' m3/s,  mean velocity =', real(s%c(0))/area, ' m/s'
    write(6,'(4x,a,f8.1)') 'Reynolds number (mean flow, viscosity mu) =', densit*real(s%c(0))/area*2.0_dp*req/mu
    if ( nh > 0 ) write(6,'(4x,a,f7.3)') 'Womersley number of the first harmonic =', req*sqrt(2.0_dp*pi/inflow_period*densit/mu)
  endif

end subroutine


subroutine inflow_apply( t )
!
!  Set velocity and mass flux of the controlled inlets at time t, and the total mass inflow flomas.
!
  real(dp), intent(in) :: t

  integer :: n, i, k, ib, iface, ijb
  real(dp) :: un, om, q
  complex(dp) :: ph(0:maxharm)

  if ( nctl == 0 ) return

  om = 2.0_dp*pi/inflow_period
  do k=0,nh
    ph(k) = cmplx( cos(k*om*t), sin(k*om*t), dp )
  enddo

  do n=1,nctl
    ib = inl(n)%ib
    q = 0.0_dp
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijb = iBndValueStart(ib) + i
      un = 0.0_dp
      do k=0,nh
        un = un + real( inl(n)%c(k)*inl(n)%shp(i,k)*ph(k) )
      enddo
      u(ijb) = un*inl(n)%normal(1)
      v(ijb) = un*inl(n)%normal(2)
      w(ijb) = un*inl(n)%normal(3)
      den(ijb) = densit
      flmass(iface) = den(ijb)*( u(ijb)*arx(iface) + v(ijb)*ary(iface) + w(ijb)*arz(iface) )
      q = q - flmass(iface)/densit
    enddo
    q = par_sum( q )
    if ( myid == 0 ) write(6,'(3a,es12.4,a)') '  Inlet ', trim(bcname(ib)), ': Q =', q, ' m3/s'
  enddo

  ! Total mass inflow through all inlets
  flomas = 0.0_dp
  do ib=1,numBoundaries
    if ( bctype(ib) /= 'inlet' ) cycle
    flomas = flomas - sum( flmass(startFace(ib)+1:startFace(ib)+nfaces(ib)) )
  enddo
  flomas = par_sum( flomas )   ! parallel run: inlets are split between processes

end subroutine


subroutine outflow_split
!
!  Velocity and mass flux at outlets: zero gradient plus a uniform normal correction giving the prescribed fraction.
!
  integer :: ib, i, iface, ijp, ijb
  real(dp) :: flowo, area, a, du

  do ib=1,numBoundaries
    if ( bctype(ib) /= 'outlet' ) cycle
    flowo = 0.0_dp
    area = 0.0_dp
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      flowo = flowo + den(ijp)*( u(ijp)*arx(iface)+v(ijp)*ary(iface)+w(ijp)*arz(iface) )
      area = area + den(ijp)*sqrt( arx(iface)**2+ary(iface)**2+arz(iface)**2 )
    enddo
    flowo = par_sum( flowo )   ! parallel run: the patch can be split between processes
    area  = par_sum( area )
    du = ( frac(ib)*flomas - flowo )/area
    do i=1,nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      a = sqrt( arx(iface)**2+ary(iface)**2+arz(iface)**2 )
      u(ijb) = u(ijp) + du*arx(iface)/a
      v(ijb) = v(ijp) + du*ary(iface)/a
      w(ijb) = w(ijp) + du*arz(iface)/a
      flmass(iface) = den(ijp)*( u(ijb)*arx(iface)+v(ijb)*ary(iface)+w(ijb)*arz(iface) )
    enddo
  enddo

end subroutine


end module
