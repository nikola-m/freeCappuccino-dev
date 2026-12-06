module dbns_output
!
! Purpose:
!   Output of the density-based solver:
!     - ParaView .vtu files (cell data) written with the freeCappuccino 'output' module, collected
!       in vtk/dbns.pvd with their physical times,
!     - plain-text cell data vtk/dbns_<step>.dat (x y z den u v w p T Mach) for post-processing scripts,
!     - monitor file (step, time, dt, residual norms, extrema),
!     - sampling of boundary patches: owner-cell values along chosen patches (sample_<patch>.dat),
!     - restart file (binary stream): written together with every solution output, read with restart = T.
!
use types
use geometry
use utils, only: get_unit
use output, only: vtu_write_XML_header, vtu_write_XML_scalar_field, vtu_write_XML_vector_field, &
                  vtu_write_XML_meshdata
use dbns_parameters
use dbns_physics, only: sound_speed, dynamic_viscosity, thermal_conductivity
use dbns_turbulence, only: turb_write_restart, turb_read_restart, turb_residual
use dbns_fields

implicit none

integer :: monitor_unit
integer :: noutputs = 0
real(dp), dimension(1000) :: output_time
character(len=40), dimension(1000) :: output_file

private :: noutputs, output_time, output_file

contains


subroutine open_monitor
! New monitor file, or append to the existing one when the run is a restart.
  implicit none
  call get_unit( monitor_unit )
  if ( restart ) then
    open( unit=monitor_unit, file='monitor_dbns', position='append' )
    write( monitor_unit, '(a)' ) '# restart from '//trim(restart_file)
  else
    open( unit=monitor_unit, file='monitor_dbns' )
    write( monitor_unit, '(a)' ) '# '//trim(title)
    write( monitor_unit, '(a)' ) '#  step   time            dt              L2(dden/dt)     L2(dmx/dt)      L2(dmy/dt)'// &
                                 '      L2(dmz/dt)      L2(dE/dt)       min(p)          max(p)          max(Mach)'// &
                                 '       inner its  pseudo residual'
  endif
end subroutine


subroutine write_monitor(itime, time, dt, ninner, rres)
!
! Residual norms are the RMS of the time derivative over the last step, (con^{n+1}-con^n)/dt.
! ninner, rres (optional): pseudo-time iterations of the step and the relative pseudo-time residual.
!
  implicit none
  integer, intent(in) :: itime
  real(dp), intent(in) :: time, dt
  integer, intent(in), optional :: ninner
  real(dp), intent(in), optional :: rres

  integer :: nin
  real(dp) :: rr

  integer :: inp, iv
  real(dp) :: rnorm(nvar), mach_max

  rnorm = 0.0_dp
  mach_max = 0.0_dp
  do inp = 1, numCells
    do iv = 1, nvar
      rnorm(iv) = rnorm(iv) + ( (con(iv,inp)-con0(iv,inp))/dt )**2
    enddo
    mach_max = max( mach_max, sqrt(u(inp)**2+v(inp)**2+w(inp)**2)/sound_speed(den(inp),p(inp)) )
  enddo
  rnorm = sqrt( rnorm/numCells )

  nin = 0
  rr = 0.0_dp
  if ( present(ninner) ) nin = ninner
  if ( present(rres) ) rr = rres

  write( monitor_unit, '(i8,1x,10(es15.7,1x),i6,1x,es15.7)' ) itime, time, dt, rnorm, minval(p(1:numCells)), &
                                                maxval(p(1:numCells)), mach_max, nin, rr
  flush( monitor_unit )
  if ( turbulent ) write(*,'(4x,a,es10.3,a,es10.3)') 'SST: rms(domega/omega) = ', turb_residual, &
                                                     '   max mu_t = ', maxval(mu_t(1:numCells))

  if ( present(rres) ) then
    write(*,'(2x,a,i8,a,es12.5,a,es11.4,a,es11.4,a,i4,a,es10.3,a,2es11.4)') 'step ', itime, '  t = ', time, &
        '  dt = ', dt, '  L2(dden/dt) = ', rnorm(1), '  inner = ', nin, '  res = ', rr, &
        '  p min/max = ', minval(p(1:numCells)), maxval(p(1:numCells))
  else
    write(*,'(2x,a,i8,a,es12.5,a,es11.4,a,es11.4,a,2es11.4)') 'step ', itime, '  t = ', time, '  dt = ', dt, &
        '  L2(dden/dt) = ', rnorm(1), '  p min/max = ', minval(p(1:numCells)), maxval(p(1:numCells))
  endif

end subroutine


subroutine write_solution(itime, time)
!
! Writes vtk/dbns_<itime>.vtu (+ .dat) and updates the ParaView collection vtk/dbns.pvd.
!
  implicit none
  integer, intent(in) :: itime
  real(dp), intent(in) :: time

  integer :: ounit, inp, i
  character(len=20) :: fieldname
  character(len=10) :: stepchar
  real(dp), dimension(:), allocatable :: mach

  call execute_command_line( 'mkdir -p vtk' )

  allocate( mach(numCells) )
  do inp = 1, numCells
    mach(inp) = sqrt( u(inp)**2+v(inp)**2+w(inp)**2 )/sound_speed( den(inp), p(inp) )
  enddo

  write( stepchar, '(i0.6)' ) itime

  call get_unit( ounit )
  open( unit=ounit, file='vtk/dbns_'//trim(stepchar)//'.vtu' )
  call vtu_write_XML_header( ounit )
  call vtu_write_XML_scalar_field( ounit, 'density', den(1:numCells) )
  call vtu_write_XML_vector_field( ounit, 'U', u(1:numCells), v(1:numCells), w(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'p', p(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'T', T(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'Mach', mach )
  if ( has_mut ) call vtu_write_XML_scalar_field( ounit, 'mu_t', mu_t(1:numCells) )
  if ( turbulent ) then
    call vtu_write_XML_scalar_field( ounit, 'k', tk(1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'omega', tw(1:numCells) )
  endif
  if ( allocated(agg_map) .and. mg_write_levels ) then
    do i = 1, size(agg_map,2)
      write(fieldname,'(a,i0)') 'agglomerate_L', i+1
      call vtu_write_XML_scalar_field( ounit, trim(fieldname), agg_map(:,i) )
    enddo
  endif
  call vtu_write_XML_meshdata( ounit )
  close( ounit )

  open( unit=ounit, file='vtk/dbns_'//trim(stepchar)//'.dat' )
  write( ounit, '(a,es22.14,a,i0)' ) '# time = ', time, '  step = ', itime
  write( ounit, '(a)' ) '# x y z den u v w p T Mach'
  do inp = 1, numCells
    write( ounit, '(10es17.8e3)' ) xc(inp), yc(inp), zc(inp), den(inp), u(inp), v(inp), w(inp), p(inp), T(inp), mach(inp)
  enddo
  close( ounit )

  if ( write_wall .and. viscous ) call write_wall_data( 'vtk/wall_'//trim(stepchar)//'.dat', time )

  ! ParaView collection with physical times
  if ( noutputs < size(output_time) ) then
    noutputs = noutputs + 1
    output_time(noutputs) = time
    output_file(noutputs) = 'dbns_'//trim(stepchar)//'.vtu'
  endif

  open( unit=ounit, file='vtk/dbns.pvd' )
  write( ounit, '(a)' ) '<?xml version="1.0"?>'
  write( ounit, '(a)' ) '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">'
  write( ounit, '(2x,a)' ) '<Collection>'
  do i = 1, noutputs
    write( ounit, '(4x,a,es22.14,a,a,a)' ) '<DataSet timestep="', output_time(i), '" group="" part="0" file="', &
                                           trim(output_file(i)), '"/>'
  enddo
  write( ounit, '(2x,a)' ) '</Collection>'
  write( ounit, '(a)' ) '</VTKFile>'
  close( ounit )

  deallocate( mach )

  write(*,'(2x,a,es14.6)') 'Solution written: vtk/dbns_'//trim(stepchar)//'.vtu, t = ', time

end subroutine


subroutine write_wall_data(fname, time)
!
! Wall faces: patch, face centre, area, wall pressure (owner cell), heat flux INTO the wall [W/m2]
! (k_lam (T_P - T_w)/d, zero on adiabatic walls), shear stress vector of the fluid on the wall, y+ of the
! first cell centre.
!
  implicit none
  character(len=*), intent(in) :: fname
  real(dp), intent(in) :: time

  integer :: ounit, ib, i, iface, ijp, ijb
  real(dp) :: are, n(3), dn, Tw, mu, du(3), tau(3), q, utau, yp, denw

  if ( .not. any( bctype(1:numBoundaries) == 'wall' ) ) return
  call get_unit( ounit )
  open( unit=ounit, file=fname )
  write( ounit, '(a,es22.14)' ) '# time = ', time
  write( ounit, '(a)' ) '# patch xf yf zf area p qw taux tauy tauz yplus'
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'wall' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
      n = [ arx(iface), ary(iface), arz(iface) ]/are
      dn = (xf(iface)-xc(ijp))*n(1) + (yf(iface)-yc(ijp))*n(2) + (zf(iface)-zc(ijp))*n(3)
      Tw = 0.5_dp*( T(ijp) + T(ijb) )
      if ( isothermal(ib) ) Tw = Tbnd(iface-numInnerFaces)
      mu = dynamic_viscosity( Tw )
      q = thermal_conductivity( mu )*( T(ijp) - Tw )/dn
      du = [ u(ijp), v(ijp), w(ijp) ] - 0.5_dp*[ u(ijp)+u(ijb), v(ijp)+v(ijb), w(ijp)+w(ijb) ]
      du = du - dot_product(du,n)*n
      tau = mu*du/dn
      denw = p(ijp)/( Rgas*Tw )
      utau = sqrt( sqrt(sum(tau**2))/denw )
      yp = denw*utau*dn/mu
      write( ounit, '(a,1x,10es17.8e3)' ) trim(bcname(ib)), xf(iface), yf(iface), zf(iface), are, p(ijp), q, tau, yp
    enddo
  enddo
  close( ounit )

end subroutine


subroutine clear_outputs
! Forget the outputs listed in the restart file (restart_reset).
  implicit none
  noutputs = 0
end subroutine


subroutine write_samples(time)
!
! Appends owner-cell values along the boundary patches listed in sample_patches to sample_<patch>.dat:
! a header line '# t = <time>' followed by lines 'xf yf zf den u v w p' for every face of the patch.
!
  implicit none
  real(dp), intent(in) :: time

  integer :: k, ib, i, iface, ijp, sunit
  logical :: found

  do k = 1, size(sample_patches)

    if ( len_trim(sample_patches(k)) == 0 ) cycle

    found = .false.
    do ib = 1, numBoundaries
      if ( bcname(ib) /= sample_patches(k) ) cycle
      found = .true.
      call get_unit( sunit )
      open( unit=sunit, file='sample_'//trim(bcname(ib))//'.dat', position='append' )
      write( sunit, '(a,es22.14)' ) '# t = ', time
      do i = 1, nfaces(ib)
        iface = startFace(ib) + i
        ijp = owner(iface)
        write( sunit, '(8es17.8e3)' ) xf(iface), yf(iface), zf(iface), den(ijp), u(ijp), v(ijp), w(ijp), p(ijp)
      enddo
      close( sunit )
    enddo

    if ( .not. found ) then
      write(*,'(a)') "  dbns: sample patch '"//trim(sample_patches(k))//"' not found - ignored."
      sample_patches(k) = ' '
    endif

  enddo

end subroutine


subroutine clear_samples
! Remove sample files from a previous run (they are written in append mode).
  implicit none
  integer :: k, sunit, ios
  do k = 1, size(sample_patches)
    if ( len_trim(sample_patches(k)) == 0 ) cycle
    call get_unit( sunit )
    open( unit=sunit, file='sample_'//trim(sample_patches(k))//'.dat', status='replace', iostat=ios )
    if ( ios == 0 ) close( sunit )
  enddo
end subroutine



subroutine write_restart(itime, time, dt_old, nold, rnorm_ref)
!
! Binary (stream) restart file restart_file: everything needed to continue the run exactly -
! step, time, conservative solution, time level n-1 and step size of the dual time stepping,
! reference residual of a steady run, and the list of written outputs (for vtk/dbns.pvd).
!
  implicit none
  integer, intent(in)  :: itime, nold
  real(dp), intent(in) :: time, dt_old, rnorm_ref

  integer :: runit

  call get_unit( runit )
  open( unit=runit, file=trim(restart_file), form='unformatted', access='stream', status='replace' )
  write( runit ) 'dbns-restart-v1 '
  write( runit ) numCells, nvar, itime, nold, noutputs
  write( runit ) time, dt_old, rnorm_ref
  write( runit ) con
  write( runit ) con_nm1
  write( runit ) output_time(1:noutputs), output_file(1:noutputs)
  if ( turbulent ) call turb_write_restart( runit )
  close( runit )

end subroutine


subroutine read_restart(itime, time, dt_old, nold, rnorm_ref)
!
! Reads restart_file written by write_restart (same mesh required).
!
  implicit none
  integer, intent(out)  :: itime, nold
  real(dp), intent(out) :: time, dt_old, rnorm_ref

  integer :: runit, ios, nc, nv
  character(len=16) :: magic

  call get_unit( runit )
  open( unit=runit, file=trim(restart_file), form='unformatted', access='stream', status='old', iostat=ios )
  if ( ios /= 0 ) then
    write(*,'(a)') '  dbns: cannot open restart file '//trim(restart_file)
    stop
  endif
  read( runit ) magic
  if ( magic /= 'dbns-restart-v1 ' ) then
    write(*,'(a)') '  dbns: '//trim(restart_file)//' is not a dbns restart file'
    stop
  endif
  read( runit ) nc, nv, itime, nold, noutputs
  if ( nc /= numCells .or. nv /= nvar ) then
    write(*,'(a,i0,a,i0)') '  dbns: restart file is for ', nc, ' cells, the mesh has ', numCells
    stop
  endif
  noutputs = min( noutputs, size(output_time) )
  read( runit ) time, dt_old, rnorm_ref
  read( runit ) con
  read( runit ) con_nm1
  read( runit ) output_time(1:noutputs), output_file(1:noutputs)
  if ( turbulent ) call turb_read_restart( runit )
  close( runit )

  write(*,'(a,i0,a,es14.6)') '  dbns: restarted from '//trim(restart_file)//' at step ', itime, ', t = ', time

end subroutine

end module dbns_output
