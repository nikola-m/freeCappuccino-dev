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
!   Parallel run: every process writes the .vtu piece of its subdomain to processorN/vtk/; process 0 writes
!   vtk/dbns_<step>.pvtu (the pieces) and vtk/dbns.pvd in the case directory. The text outputs (monitor, .dat in
!   the global cell order, samples and wall data in the global face order) are gathered on process 0 and written
!   to the case directory, so they look exactly as in a serial run. Restart files are per process
!   (processorN/<restart_file>); a parallel run must be restarted on the same decomposition.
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
use mpi_module, only: myid, nproc, parallel, case_dir, cellGlobal, faceGlobal, numCellsGlobal, numFacesGlobal, &
                         par_sum, par_max, par_min, gather_root

implicit none

integer :: monitor_unit
integer :: noutputs = 0
real(dp), dimension(1000) :: output_time
character(len=40), dimension(1000) :: output_file

private :: noutputs, output_time, output_file

contains


subroutine open_monitor
! New monitor file, or append to the existing one when the run is a restart (process 0, case directory).
  implicit none
  if ( myid /= 0 ) return
  call get_unit( monitor_unit )
  if ( restart ) then
    open( unit=monitor_unit, file=trim(case_dir)//'monitor_dbns', position='append' )
    write( monitor_unit, '(a)' ) '# restart from '//trim(restart_file)
  else
    open( unit=monitor_unit, file=trim(case_dir)//'monitor_dbns' )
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
! Collective (global norms and extrema); process 0 writes.
!
  implicit none
  integer, intent(in) :: itime
  real(dp), intent(in) :: time, dt
  integer, intent(in), optional :: ninner
  real(dp), intent(in), optional :: rres

  integer :: nin
  real(dp) :: rr

  integer :: inp, iv
  real(dp) :: rnorm(nvar), mach_max, pmin, pmax, mutmax

  rnorm = 0.0_dp
  mach_max = 0.0_dp
  do inp = 1, numCells
    do iv = 1, nvar
      rnorm(iv) = rnorm(iv) + ( (con(iv,inp)-con0(iv,inp))/dt )**2
    enddo
    mach_max = max( mach_max, sqrt(u(inp)**2+v(inp)**2+w(inp)**2)/sound_speed(den(inp),p(inp)) )
  enddo
  rnorm = sqrt( par_sum(rnorm)/par_sum(numCells) )
  mach_max = par_max( mach_max )
  pmin = par_min( minval(p(1:numCells)) )
  pmax = par_max( maxval(p(1:numCells)) )
  mutmax = 0.0_dp
  if ( turbulent ) mutmax = par_max( maxval(mu_t(1:numCells)) )

  nin = 0
  rr = 0.0_dp
  if ( present(ninner) ) nin = ninner
  if ( present(rres) ) rr = rres

  if ( myid /= 0 ) return

  write( monitor_unit, '(i8,1x,10(es15.7,1x),i6,1x,es15.7)' ) itime, time, dt, rnorm, pmin, pmax, mach_max, nin, rr
  flush( monitor_unit )
  if ( turbulent ) write(*,'(4x,a,es10.3,a,es10.3)') 'SST: rms(domega/omega) = ', turb_residual, &
                                                     '   max mu_t = ', mutmax

  if ( present(rres) ) then
    write(*,'(2x,a,i8,a,es12.5,a,es11.4,a,es11.4,a,i4,a,es10.3,a,2es11.4)') 'step ', itime, '  t = ', time, &
        '  dt = ', dt, '  L2(dden/dt) = ', rnorm(1), '  inner = ', nin, '  res = ', rr, &
        '  p min/max = ', pmin, pmax
  else
    write(*,'(2x,a,i8,a,es12.5,a,es11.4,a,es11.4,a,2es11.4)') 'step ', itime, '  t = ', time, '  dt = ', dt, &
        '  L2(dden/dt) = ', rnorm(1), '  p min/max = ', pmin, pmax
  endif

end subroutine


subroutine write_solution(itime, time)
!
! Writes vtk/dbns_<itime>.vtu (+ .dat) and updates the ParaView collection vtk/dbns.pvd.
! Parallel: pieces processorN/vtk/dbns_<itime>.vtu, vtk/dbns_<itime>.pvtu, gathered vtk/dbns_<itime>.dat.
! Collective.
!
  implicit none
  integer, intent(in) :: itime
  real(dp), intent(in) :: time

  integer :: ounit, inp, i, ngl
  character(len=20) :: fieldname
  character(len=10) :: stepchar
  character(len=12) :: ext
  real(dp), dimension(:), allocatable :: mach
  real(dp), dimension(:,:), allocatable :: loc, glo
  integer, dimension(:), allocatable :: gid

  call execute_command_line( 'mkdir -p vtk' )
  if ( parallel .and. myid == 0 ) call execute_command_line( 'mkdir -p '//trim(case_dir)//'vtk' )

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
  if ( parallel ) call vtu_write_XML_scalar_field( ounit, 'process', spread(real(myid,dp), 1, numCells) )
  call vtu_write_XML_meshdata( ounit )
  close( ounit )

  ! Text output of the cell data in the global cell order (gathered on process 0)
  allocate( loc(10,numCells), gid(numCells) )
  do inp = 1, numCells
    loc(:,inp) = [ xc(inp), yc(inp), zc(inp), den(inp), u(inp), v(inp), w(inp), p(inp), T(inp), mach(inp) ]
    gid(inp) = inp
    if ( parallel ) gid(inp) = cellGlobal(inp)
  enddo
  ngl = numCellsGlobal
  if ( myid == 0 ) then
    allocate( glo(10,ngl) )
  else
    allocate( glo(10,1) )
    ngl = 1
  endif
  call gather_root( 10, numCells, gid, loc, ngl, glo )
  if ( myid == 0 ) then
    open( unit=ounit, file=trim(case_dir)//'vtk/dbns_'//trim(stepchar)//'.dat' )
    write( ounit, '(a,es22.14,a,i0)' ) '# time = ', time, '  step = ', itime
    write( ounit, '(a)' ) '# x y z den u v w p T Mach'
    do inp = 1, numCellsGlobal
      write( ounit, '(10es17.8e3)' ) glo(:,inp)
    enddo
    close( ounit )
  endif
  deallocate( loc, glo, gid )

  if ( write_wall .and. viscous ) call write_wall_data( trim(case_dir)//'vtk/wall_'//trim(stepchar)//'.dat', time )

  ! ParaView collection with physical times
  ext = '.vtu'
  if ( parallel ) ext = '.pvtu'
  if ( noutputs < size(output_time) ) then
    noutputs = noutputs + 1
    output_time(noutputs) = time
    output_file(noutputs) = 'dbns_'//trim(stepchar)//trim(ext)
  endif

  if ( myid == 0 ) then
    if ( parallel ) call write_pvtu( trim(case_dir)//'vtk/dbns_'//trim(stepchar)//'.pvtu', 'dbns_'//trim(stepchar)//'.vtu' )
    open( unit=ounit, file=trim(case_dir)//'vtk/dbns.pvd' )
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
  endif

  deallocate( mach )

  if ( parallel ) then
    write(*,'(2x,a,es14.6)') 'Solution written: vtk/dbns_'//trim(stepchar)//'.pvtu, t = ', time
  else
    write(*,'(2x,a,es14.6)') 'Solution written: vtk/dbns_'//trim(stepchar)//'.vtu, t = ', time
  endif

end subroutine


subroutine write_pvtu(fname, piece)
! Parallel VTU master file: the arrays of the pieces and their files ../processorN/vtk/<piece>.
  implicit none
  character(len=*), intent(in) :: fname, piece
  integer :: ounit, i, ip
  character(len=20) :: fieldname

  call get_unit( ounit )
  open( unit=ounit, file=fname )
  write( ounit, '(a)' ) '<?xml version="1.0"?>'
  write( ounit, '(a)' ) '<VTKFile type="PUnstructuredGrid" version="0.1" byte_order="LittleEndian" header_type="UInt64">'
  write( ounit, '(2x,a)' ) '<PUnstructuredGrid GhostLevel="0">'
  write( ounit, '(4x,a)' ) '<PCellData>'
  write( ounit, '(6x,a)' ) '<PDataArray type="Int32" Name="cellID"/>'
  call pscalar( 'density' )
  write( ounit, '(6x,a)' ) '<PDataArray type="Float32" Name="U" NumberOfComponents="3"/>'
  call pscalar( 'p' )
  call pscalar( 'T' )
  call pscalar( 'Mach' )
  if ( has_mut ) call pscalar( 'mu_t' )
  if ( turbulent ) then
    call pscalar( 'k' )
    call pscalar( 'omega' )
  endif
  if ( allocated(agg_map) .and. mg_write_levels ) then
    do i = 1, size(agg_map,2)
      write(fieldname,'(a,i0)') 'agglomerate_L', i+1
      call pscalar( trim(fieldname) )
    enddo
  endif
  call pscalar( 'process' )
  write( ounit, '(4x,a)' ) '</PCellData>'
  write( ounit, '(4x,a)' ) '<PPoints>'
  write( ounit, '(6x,a)' ) '<PDataArray type="Float32" NumberOfComponents="3"/>'
  write( ounit, '(4x,a)' ) '</PPoints>'
  do ip = 0, nproc-1
    write( ounit, '(4x,a,i0,a,a,a)' ) '<Piece Source="../processor', ip, '/vtk/', trim(piece), '"/>'
  enddo
  write( ounit, '(2x,a)' ) '</PUnstructuredGrid>'
  write( ounit, '(a)' ) '</VTKFile>'
  close( ounit )

contains

  subroutine pscalar(nm)
    character(len=*), intent(in) :: nm
    write( ounit, '(6x,a,a,a)' ) '<PDataArray type="Float32" Name="', nm, '"/>'
  end subroutine

end subroutine


subroutine write_wall_data(fname, time)
!
! Wall faces: patch, face centre, area, wall pressure (owner cell), heat flux INTO the wall [W/m2]
! (k_lam (T_P - T_w)/d, zero on adiabatic walls), shear stress vector of the fluid on the wall, y+ of the
! first cell centre. Collective: gathered on process 0 in the global face order.
!
  implicit none
  character(len=*), intent(in) :: fname
  real(dp), intent(in) :: time

  integer :: ounit, ib, i, iface, ijp, ijb, n, k, ngl
  real(dp) :: are, nv(3), dn, Tw, mu, du(3), tau(3), q, utau, yp, denw
  real(dp), allocatable :: loc(:,:), glo(:,:)
  integer, allocatable :: gid(:)

  if ( .not. any( bctype(1:numBoundaries) == 'wall' ) ) return

  n = 0
  do ib = 1, numBoundaries
    if ( bctype(ib) == 'wall' ) n = n + nfaces(ib)
  enddo
  allocate( loc(12,max(n,1)), gid(max(n,1)) )
  k = 0
  do ib = 1, numBoundaries
    if ( bctype(ib) /= 'wall' ) cycle
    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      ijp = owner(iface)
      ijb = iBndValueStart(ib) + i
      are = sqrt( arx(iface)**2 + ary(iface)**2 + arz(iface)**2 )
      nv = [ arx(iface), ary(iface), arz(iface) ]/are
      dn = (xf(iface)-xc(ijp))*nv(1) + (yf(iface)-yc(ijp))*nv(2) + (zf(iface)-zc(ijp))*nv(3)
      Tw = 0.5_dp*( T(ijp) + T(ijb) )
      if ( isothermal(ib) ) Tw = Tbnd(iface-numInnerFaces)
      mu = dynamic_viscosity( Tw )
      q = thermal_conductivity( mu )*( T(ijp) - Tw )/dn
      du = [ u(ijp), v(ijp), w(ijp) ] - 0.5_dp*[ u(ijp)+u(ijb), v(ijp)+v(ijb), w(ijp)+w(ijb) ]
      du = du - dot_product(du,nv)*nv
      tau = mu*du/dn
      denw = p(ijp)/( Rgas*Tw )
      utau = sqrt( sqrt(sum(tau**2))/denw )
      yp = denw*utau*dn/mu
      k = k + 1
      loc(:,k) = [ 1.0_dp, real(ib,dp), xf(iface), yf(iface), zf(iface), are, p(ijp), q, tau, yp ]
      gid(k) = iface
      if ( parallel ) gid(k) = faceGlobal(iface)
    enddo
  enddo

  ! Gather on process 0 by global face index (component 1 marks the wall faces)
  ngl = numFacesGlobal
  if ( myid /= 0 ) ngl = 1
  allocate( glo(12,ngl) )
  glo = 0.0_dp
  call gather_root( 12, n, gid, loc, ngl, glo )

  if ( myid == 0 ) then
    call get_unit( ounit )
    open( unit=ounit, file=fname )
    write( ounit, '(a,es22.14)' ) '# time = ', time
    write( ounit, '(a)' ) '# patch xf yf zf area p qw taux tauy tauz yplus'
    do ib = 1, numBoundaries
      if ( bctype(ib) /= 'wall' ) cycle
      do k = 1, numFacesGlobal
        if ( glo(1,k) /= 1.0_dp ) cycle
        if ( nint(glo(2,k)) /= ib ) cycle
        write( ounit, '(a,1x,10es17.8e3)' ) trim(bcname(ib)), glo(3:12,k)
      enddo
    enddo
    close( ounit )
  endif
  deallocate( loc, glo, gid )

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
! Collective: gathered on process 0 in the global face order, written to the case directory.
!
  implicit none
  real(dp), intent(in) :: time

  integer :: k, ib, i, iface, ijp, sunit, ngl
  real(dp), allocatable :: loc(:,:), glo(:,:)
  integer, allocatable :: gid(:)
  logical :: found

  do k = 1, size(sample_patches)

    if ( len_trim(sample_patches(k)) == 0 ) cycle

    found = .false.
    do ib = 1, numBoundaries
      if ( bcname(ib) /= sample_patches(k) ) cycle
      found = .true.
      allocate( loc(9,max(nfaces(ib),1)), gid(max(nfaces(ib),1)) )
      do i = 1, nfaces(ib)
        iface = startFace(ib) + i
        ijp = owner(iface)
        loc(:,i) = [ 1.0_dp, xf(iface), yf(iface), zf(iface), den(ijp), u(ijp), v(ijp), w(ijp), p(ijp) ]
        gid(i) = iface
        if ( parallel ) gid(i) = faceGlobal(iface)
      enddo
      ngl = numFacesGlobal
      if ( myid /= 0 ) ngl = 1
      allocate( glo(9,ngl) )
      glo = 0.0_dp
      call gather_root( 9, nfaces(ib), gid, loc, ngl, glo )
      if ( myid == 0 ) then
        call get_unit( sunit )
        open( unit=sunit, file=trim(case_dir)//'sample_'//trim(bcname(ib))//'.dat', position='append' )
        write( sunit, '(a,es22.14)' ) '# t = ', time
        do i = 1, numFacesGlobal
          if ( glo(1,i) /= 1.0_dp ) cycle
          write( sunit, '(8es17.8e3)' ) glo(2:9,i)
        enddo
        close( sunit )
      endif
      deallocate( loc, glo, gid )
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
  if ( myid /= 0 ) return
  do k = 1, size(sample_patches)
    if ( len_trim(sample_patches(k)) == 0 ) cycle
    call get_unit( sunit )
    open( unit=sunit, file=trim(case_dir)//'sample_'//trim(sample_patches(k))//'.dat', status='replace', iostat=ios )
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
