module dbmf_output
!
! Purpose:
!   Output of the density-based multifluid solver:
!     - ParaView .vtu files (cell data) written with the freeCappuccino 'output' module, collected
!       in vtk/dbmf.pvd with their physical times. Fields: density, U, p, T, Mach, alpha (volume fraction of fluid 1),
!       Y (mass fraction of fluid 1), schlieren (|grad den|) and vorticity (|curl U|),
!     - plain-text cell data vtk/dbmf_<step>.dat (x y z den u v w p T alpha Y) for post-processing scripts,
!     - monitor file (step, time, dt, residual norms, extrema, integral quantities, bubble extent),
!     - sampling of boundary patches: owner-cell values along chosen patches (sample_<patch>.dat),
!     - restart file (binary stream): written together with every solution output, read with restart = T.
!
use types
use geometry
use utils, only: get_unit
use output, only: vtu_write_XML_header, vtu_write_XML_scalar_field, vtu_write_XML_vector_field, &
                  vtu_write_XML_meshdata
use dbmf_parameters
use dbmf_physics, only: sound_speed
use dbmf_residual, only: compute_diagnostics
use dbmf_fields

implicit none

integer :: monitor_unit
integer :: noutputs = 0
real(dp), dimension(2000) :: output_time
character(len=40), dimension(2000) :: output_file

private :: noutputs, output_time, output_file

contains


subroutine open_monitor
! New monitor file, or append to the existing one when the run is a restart.
  implicit none
  call get_unit( monitor_unit )
  if ( restart ) then
    open( unit=monitor_unit, file='monitor_dbmf', position='append' )
    write( monitor_unit, '(a)' ) '# restart from '//trim(restart_file)
  else
    open( unit=monitor_unit, file='monitor_dbmf' )
    write( monitor_unit, '(a)' ) '# '//trim(title)
    write( monitor_unit, '(a)' ) '#  step   time            dt              L2(dden/dt)     L2(dE/dt)       min(p)'// &
         '          max(p)          max(Mach)       mass            mass_fluid1     energy          min(alpha)'// &
         '      max(alpha)      x_centroid_1    x_min(a>.5)     x_max(a>.5)     y_max(a>.5)     z_max(a>.5)'
  endif
end subroutine


subroutine write_monitor(itime, time, dt)
!
! Residual norms are the RMS of the time derivative over the last step, (con^{n+1}-con^n)/dt of density and
! total energy. Integral quantities: total mass, mass of fluid 1 (den*Y), total energy; the centroid of the fluid-1 mass
! and the extent of the region alpha > 0.5 (position and transverse size of the bubble).
!
  implicit none
  integer, intent(in) :: itime
  real(dp), intent(in) :: time, dt

  integer :: inp
  real(dp) :: rn_den, rn_en, mach_max, mass, mass1, energy, xm1, xmin, xmax, ymax, zmax, amin, amax

  rn_den = 0.0_dp
  rn_en = 0.0_dp
  mach_max = 0.0_dp
  mass = 0.0_dp
  mass1 = 0.0_dp
  energy = 0.0_dp
  xm1 = 0.0_dp
  xmin = huge(1.0_dp)
  xmax = -huge(1.0_dp)
  ymax = -huge(1.0_dp)
  zmax = -huge(1.0_dp)
  amin = 1.0_dp
  amax = 0.0_dp

  do inp = 1, numCells
    rn_den = rn_den + ( (con(1,inp)-con0(1,inp))/dt )**2
    rn_en  = rn_en  + ( (con(5,inp)-con0(5,inp))/dt )**2
    mach_max = max( mach_max, sqrt(u(inp)**2+v(inp)**2+w(inp)**2)/sound_speed(den(inp),p(inp),alf(inp)) )
    mass   = mass   + con(1,inp)*vol(inp)
    mass1  = mass1  + con(ieq_Y,inp)*vol(inp)
    energy = energy + con(5,inp)*vol(inp)
    xm1    = xm1    + con(ieq_Y,inp)*vol(inp)*xc(inp)
    amin = min( amin, alf(inp) )
    amax = max( amax, alf(inp) )
    if ( alf(inp) > 0.5_dp ) then
      xmin = min( xmin, xc(inp) )
      xmax = max( xmax, xc(inp) )
      ymax = max( ymax, yc(inp) )
      zmax = max( zmax, zc(inp) )
    endif
  enddo
  rn_den = sqrt( rn_den/numCells )
  rn_en  = sqrt( rn_en/numCells )
  if ( mass1 > 0.0_dp ) then
    xm1 = xm1/mass1
  else
    xm1 = 0.0_dp
  endif
  if ( xmin > xmax ) then
    xmin = 0.0_dp; xmax = 0.0_dp; ymax = 0.0_dp; zmax = 0.0_dp
  endif

  write( monitor_unit, '(i8,1x,17(es15.7,1x))' ) itime, time, dt, rn_den, rn_en, minval(p(1:numCells)), &
        maxval(p(1:numCells)), mach_max, mass, mass1, energy, amin, amax, xm1, xmin, xmax, ymax, zmax
  flush( monitor_unit )

  write(*,'(2x,a,i8,a,es12.5,a,es11.4,a,es11.4,a,2es11.4,a,es10.3)') 'step ', itime, '  t = ', time, '  dt = ', dt, &
      '  L2(dden/dt) = ', rn_den, '  p min/max = ', minval(p(1:numCells)), maxval(p(1:numCells)), &
      '  fluid-1 mass = ', mass1

end subroutine


subroutine write_solution(itime, time)
!
! Writes vtk/dbmf_<itime>.vtu (+ .dat) and updates the ParaView collection vtk/dbmf.pvd.
!
  implicit none
  integer, intent(in) :: itime
  real(dp), intent(in) :: time

  integer :: ounit, inp, i
  character(len=10) :: stepchar
  real(dp), dimension(:), allocatable :: mach, schlieren, vorticity

  call execute_command_line( 'mkdir -p vtk' )

  allocate( mach(numCells), schlieren(numCells), vorticity(numCells) )
  do inp = 1, numCells
    mach(inp) = sqrt( u(inp)**2+v(inp)**2+w(inp)**2 )/sound_speed( den(inp), p(inp), alf(inp) )
  enddo
  call compute_diagnostics( schlieren, vorticity )

  write( stepchar, '(i0.6)' ) itime

  call get_unit( ounit )
  open( unit=ounit, file='vtk/dbmf_'//trim(stepchar)//'.vtu' )
  call vtu_write_XML_header( ounit )
  call vtu_write_XML_scalar_field( ounit, 'density', den(1:numCells) )
  call vtu_write_XML_vector_field( ounit, 'U', u(1:numCells), v(1:numCells), w(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'p', p(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'T', T(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'Mach', mach )
  call vtu_write_XML_scalar_field( ounit, 'alpha', min( max( alf(1:numCells), 0.0_dp ), 1.0_dp ) )
  call vtu_write_XML_scalar_field( ounit, 'Y', Ym(1:numCells) )
  call vtu_write_XML_scalar_field( ounit, 'schlieren', schlieren )
  call vtu_write_XML_scalar_field( ounit, 'vorticity', vorticity )
  call vtu_write_XML_meshdata( ounit )
  close( ounit )

  open( unit=ounit, file='vtk/dbmf_'//trim(stepchar)//'.dat' )
  write( ounit, '(a,es22.14,a,i0)' ) '# time = ', time, '  step = ', itime
  write( ounit, '(a)' ) '# x y z den u v w p T alpha Y'
  do inp = 1, numCells
    write( ounit, '(11es17.8e3)' ) xc(inp), yc(inp), zc(inp), den(inp), u(inp), v(inp), w(inp), p(inp), T(inp), &
                                 min( max( alf(inp), 0.0_dp ), 1.0_dp ), Ym(inp)
  enddo
  close( ounit )

  ! ParaView collection with physical times
  if ( noutputs < size(output_time) ) then
    noutputs = noutputs + 1
    output_time(noutputs) = time
    output_file(noutputs) = 'dbmf_'//trim(stepchar)//'.vtu'
  endif

  open( unit=ounit, file='vtk/dbmf.pvd' )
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

  deallocate( mach, schlieren, vorticity )

  write(*,'(2x,a,es14.6)') 'Solution written: vtk/dbmf_'//trim(stepchar)//'.vtu, t = ', time

end subroutine


subroutine write_samples(time)
!
! Appends owner-cell values along the boundary patches listed in sample_patches to sample_<patch>.dat:
! a header line '# t = <time>' followed by lines 'xf yf zf den u v w p Y alpha' for every face of the patch.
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
        write( sunit, '(9es17.8e3)' ) xf(iface), yf(iface), zf(iface), den(ijp), u(ijp), v(ijp), w(ijp), p(ijp), &
                                    alf(ijp)
      enddo
      close( sunit )
    enddo

    if ( .not. found ) then
      write(*,'(a)') "  dbmf: sample patch '"//trim(sample_patches(k))//"' not found - ignored."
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


subroutine write_restart(itime, time)
!
! Binary (stream) restart file restart_file: everything needed to continue the run exactly -
! step, time, conservative solution and the list of written outputs (for vtk/dbmf.pvd).
!
  implicit none
  integer, intent(in)  :: itime
  real(dp), intent(in) :: time

  integer :: runit

  call get_unit( runit )
  open( unit=runit, file=trim(restart_file), form='unformatted', access='stream', status='replace' )
  write( runit ) 'dbmf-restart-v1 '
  write( runit ) numCells, nvar, itime, noutputs
  write( runit ) time
  write( runit ) con
  write( runit ) output_time(1:noutputs), output_file(1:noutputs)
  close( runit )

end subroutine


subroutine read_restart(itime, time)
!
! Reads restart_file written by write_restart (same mesh required).
!
  implicit none
  integer, intent(out)  :: itime
  real(dp), intent(out) :: time

  integer :: runit, ios, nc, nv
  character(len=16) :: magic

  call get_unit( runit )
  open( unit=runit, file=trim(restart_file), form='unformatted', access='stream', status='old', iostat=ios )
  if ( ios /= 0 ) then
    write(*,'(a)') '  dbmf: cannot open restart file '//trim(restart_file)
    stop
  endif
  read( runit ) magic
  if ( magic /= 'dbmf-restart-v1 ' ) then
    write(*,'(a)') '  dbmf: '//trim(restart_file)//' is not a dbmf restart file'
    stop
  endif
  read( runit ) nc, nv, itime, noutputs
  if ( nc /= numCells .or. nv /= nvar ) then
    write(*,'(a,i0,a,i0)') '  dbmf: restart file is for ', nc, ' cells, the mesh has ', numCells
    stop
  endif
  noutputs = min( noutputs, size(output_time) )
  read( runit ) time
  read( runit ) con
  read( runit ) output_time(1:noutputs), output_file(1:noutputs)
  close( runit )

  write(*,'(a,i0,a,es14.6)') '  dbmf: restarted from '//trim(restart_file)//' at step ', itime, ', t = ', time

end subroutine

end module dbmf_output
