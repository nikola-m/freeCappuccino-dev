module monitors

!********************************************************************************************************************************132 
!
!  Purpose: 
!
!    A module containing functions defining monitored variables during simulation.
!
!  Discussion:
!
!    It is often useful to monitor integral values during simulation to observe convergence process or to
!    follow temporal development of certain values.
!    To define a monitor you need a geometrical entity, such as a wall boundary defined by its name,
!    and integral quantity such as wall flux, force, force coefficient etc. recalculated and logged
!    every iteration and/or timestep.
!    Logged values are written in a dedicated file and can be plot e.g. using gnuplot during simulation run.
!
!
!  The following is the recap od the use of reference values (source: ANSYS Fluent User's guide):
!
!   * Force coefficients use the reference area, density, and velocity. In addition, the pressure force calculation 
!     uses the reference pressure.
!   * Moment coefficients use the reference length, area, density and velocity. In addition, the pressure force calculation 
!     uses the reference pressure.
!   * Reynolds number uses the reference length, density, and viscosity.
!   * Pressure and total pressure coefficients use the reference pressure, density, and velocity.
!   * Entropy uses the reference density, pressure, and temperature.
!   * Skin friction coefficient uses the reference density and velocity.
!   * Heat transfer coefficient uses the reference temperature.
!   * Turbomachinery efficiency calculations use the ratio of specific heats.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
  use types
  use parameters
  use geometry
  use variables
  use utils, only: get_unit
  use mpi_module, only: parallel, myid, nproc, case_dir, par_sum, par_min, gather_root, faceGlobal, numFacesGlobal, abort_run

  implicit none

  integer :: numMonVals = 0
  character( len = 30 ), dimension(:), allocatable :: monitored_value
  character( len = 30 ), dimension(:), allocatable :: monitored_location

  ! Probes (monitors entry 'probes <file>'): points with the cells which contain them, history in probes.dat
  integer :: nprobe = 0
  integer, dimension(:), allocatable :: probe_cell         ! local cell of a probe, 0 if it is in another process
  real(dp), dimension(:,:), allocatable :: probe_xyz
  integer :: probe_unit = -1
  character(len=30) :: probe_file = ' '
  logical :: probes_ready = .false.

  ! Directions to project lift and drag force
  ! real(dp), dimension(3) :: liftDir = (/ 0, 1, 0 /) 
  ! real(dp), dimension(3) :: dragDir = (/ 1, 0, 0 /)

  private

  public :: define_monitors, log_monitored_values, numMonVals

contains

subroutine define_monitors
!
!  Purpose: 
!
!    This is a driver subroutine for monitoring.
!
!  Discussion:
!
!    Read 'monitors' dictionary and define 
!    numMonVals, 
!    monitored_value(1,numMonVals)
!    monitored_location(1,numMonVals)
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    Feb 2021
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!
  use utils, only: get_unit

  implicit none

  integer :: i
  integer :: dfile
  logical :: file_exists

  ! Check if there is monitors file 
  inquire(FILE=trim(case_dir)//'monitors', EXIST=file_exists)

  if (file_exists) then

    call get_unit( dfile )

    open( unit = dfile, file=trim(case_dir)//'monitors' )
    rewind dfile

    read(dfile,*) numMonVals

    allocate( monitored_value(numMonVals), monitored_location(numMonVals) )

    do i=1,numMonVals
      read(dfile,*) monitored_value(i), monitored_location(i)
    enddo

    close( dfile )

    do i=1,numMonVals
      if( monitored_value(i) == 'probes' ) probe_file = monitored_location(i)
    enddo

  endif

end subroutine


subroutine define_probes( fname )
!
!  Reads the coordinates of the probes (x y z per line, # starts a comment) from the file fname (in the case directory) and finds
!  for every probe the cell with the nearest centre. In a parallel run the process with the nearest cell centre keeps the probe.
!
  implicit none
  character(len=*), intent(in) :: fname
  integer :: iu, ios, n, k, inp, ic, owner_rank
  real(dp) :: xx(3), d2, dmin, dloc
  character(len=256) :: line
  logical :: ex
  real(dp), dimension(:,:), allocatable :: tmp

  inquire( file=trim(case_dir)//trim(fname), exist=ex )
  if( .not. ex ) call abort_run( 'probes file '//trim(fname)//' not found' )

  allocate( tmp(3,1000) )
  n = 0
  call get_unit( iu )
  open( unit=iu, file=trim(case_dir)//trim(fname), status='old' )
  do
    read( iu, '(a)', iostat=ios ) line
    if( ios /= 0 ) exit
    line = adjustl(line)
    if( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
    read( line, *, iostat=ios ) xx
    if( ios /= 0 ) cycle
    if( n == 1000 ) exit
    n = n + 1
    tmp(:,n) = xx
  enddo
  close( iu )

  nprobe = n
  allocate( probe_xyz(3,nprobe), probe_cell(nprobe) )
  probe_xyz = tmp(:,1:nprobe)
  deallocate( tmp )

  do k=1,nprobe
    dloc = huge(1.0_dp)
    ic = 0
    do inp=1,numCells
      d2 = (xc(inp)-probe_xyz(1,k))**2 + (yc(inp)-probe_xyz(2,k))**2 + (zc(inp)-probe_xyz(3,k))**2
      if( d2 < dloc ) then
        dloc = d2
        ic = inp
      endif
    enddo
    dmin = par_min( dloc )
    owner_rank = nproc
    if( dloc == dmin ) owner_rank = myid
    owner_rank = int( par_min( real(owner_rank,dp) ) )
    probe_cell(k) = 0
    if( owner_rank == myid ) probe_cell(k) = ic
  enddo

  if( myid == 0 ) then
    call get_unit( probe_unit )
    open( unit=probe_unit, file=trim(case_dir)//'probes.dat', status='replace' )
    write(probe_unit,'(a)') '# time, then u v w p (te) of every probe; probes at:'
    do k=1,nprobe
      write(probe_unit,'(a,i0,3es14.6)') '#  probe ', k, probe_xyz(:,k)
    enddo
  endif

end subroutine


subroutine log_probes
!
!  One line of probes.dat: time and the values (u, v, w, p and the turbulence kinetic energy if there is a turbulence model)
!  of the cells of the probes.
!
  implicit none
  integer :: k, nv, m
  real(dp), dimension(:), allocatable :: vals

  ! The mesh is not read when the monitors are defined: the probes are located at the first call
  if( .not. probes_ready ) then
    call define_probes( probe_file )
    probes_ready = .true.
  endif

  if( nprobe == 0 ) return

  nv = 4
  if( lturb ) nv = 5
  allocate( vals(nv*nprobe) )
  vals = 0.0_dp

  do k=1,nprobe
    if( probe_cell(k) > 0 ) then
      m = nv*(k-1)
      vals(m+1) = u(probe_cell(k))
      vals(m+2) = v(probe_cell(k))
      vals(m+3) = w(probe_cell(k))
      vals(m+4) = p(probe_cell(k))
      if( lturb ) vals(m+5) = te(probe_cell(k))
    endif
  enddo

  vals = par_sum( vals )

  if( myid == 0 ) then
    write(probe_unit,'(*(es14.6))') time, vals
    flush( probe_unit )
  endif

  deallocate( vals )

end subroutine


subroutine log_monitored_values
!
!  Purpose: 
!
!    This is a driver subroutine for monitoring.
!
!  Discussion:
!
!    In the main routine we call this driver. 
!    The module has its own dictionary where we define number of monitored values,
!    we define which exactly are they (chosen from predefined given group, based on the 
!    monitoring subroutines we have here), and finally for each monitored value we have
!    a specific location, whether it's a boundary region, cell region, whole inner domain
!    (if we track volume weigthed averages), or certain points.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    Feb 2021
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!

  implicit none

  integer :: i

  do i=1,numMonVals

    select case( monitored_value(i) )

      case( 'surf_avg_shear' )
        call surf_avg_shear( monitored_location(i) )

      case( 'probes' )
        call log_probes

      case( 'mean_ke_diss')
        call mean_ke_dissipation

      case( 'wall_force' )
        call wall_force( monitored_location(i) )

      case( 'wall_pressure' )
        call wall_pressure( monitored_location(i) )

      ! case( 'field_value' )
      !   call field_value( monitored_location(i) )

    end select

  enddo



end subroutine


subroutine surf_avg_shear( boundary_name )
!
!  Purpose: 
!
!    This subroutine computes and writes to monitor surface average value of Shear (Force).
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    27 December 2020
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!  Parameters:
!
!    Input, character, boundary_name, name of the boundary region for which we calculate wss.
!


  implicit none
!
! Parameters
!
  character (len = *), intent(in) :: boundary_name
!
! Local variables
!
  integer :: i, ib, iface, ijp, ijb, iWall
  real(dp) :: viss,are,nxf,nyf,nzf,vsol,upb,vpb,wpb
  real(dp) :: fshx, fshy, fshz, sumss, sumsf

  sumss = 0.
  sumsf = 0.

  iWall = 0

  ! Loop over boundaries
  do ib=1,numBoundaries
    
    if ( bctype(ib) == 'wall' .and. bcname(ib) /= boundary_name ) then
 
      iWall = iWall + 1

    elseif ( bctype(ib) == 'wall' .and. bcname(ib) == boundary_name ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        ! Diffusion coef. 
        viss=max(viscos,visw(iWall))
        vsol = viss*srdw(iWall)

        ! Face area
        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)

        ! Face normals
        nxf = arx(iface)/are
        nyf = ary(iface)/are
        nzf = arz(iface)/are


        ! Velocity difference vector components
        upb = u(ijp)-u(ijb)
        vpb = v(ijp)-v(ijb)
        wpb = w(ijp)-w(ijb)

        ! Shear force at wall projected in x, y and z direction.
        fshx = vsol*( (u(ijb)-u(ijp))*(1.-nxf**2) + vpb*nyf*nxf                  + wpb*nzf*nxf )
        fshy = vsol*( upb*nxf*nyf                 + (v(ijb)-v(ijp))*(1.-nyf**2)  + wpb*nzf*nyf )
        fshz = vsol*( upb*nxf*nzf                 + vpb*nyf*nzf                  + (w(ijb)-w(ijp))*(1.-nzf**2) )

        sumss = sumss + are * sqrt( fshx**2 + fshy**2 + fshz**2)
        sumsf = sumsf + are

      end do

    endif

  enddo

  sumss = par_sum( sumss )
  sumsf = par_sum( sumsf )

  if( myid == 0 .and. sumsf > 0.0_dp ) write(*,'(3a,es15.7)') '  Shear at ', trim( boundary_name ) ,' =', sumss / sumsf

end subroutine


subroutine wall_force( boundary_name )
!
!  Purpose:
!
!    Logs the force of the fluid on a wall boundary (pressure and viscous parts) and the moment about the point
!    (xmom,ymom,0), every time the monitors are called (end of each time step / iteration), to the file
!    'wall_force_<boundary_name>.dat' with the columns
!       time  Fx_pressure  Fy_pressure  Fx_viscous  Fy_viscous  Mz
!    Dimensional values, for the whole boundary (for a 2D case: per the thickness of the mesh in z).
!    Monitors file entry:   wall_force   <boundary name>
!    The viscous force uses the molecular viscosity 'viscos' (low-Re walls), the pressure is p at the boundary face.
!
  implicit none

  character (len = *), intent(in) :: boundary_name
  integer :: i, ib, iface, ijp, ijb, iWall, iu
  real(dp) :: are, nxf, nyf, nzf, vsol, dx, dy, dz, dn
  real(dp) :: fpx, fpy, fvx, fvy, fvx_f, fvy_f, fy_f, fx_f, mz
  real(dp), parameter :: xmom = 0.25_dp, ymom = 0.0_dp      ! moment reference point (quarter chord)
  logical, save :: opened = .false.
  integer, save :: unit_f = -1

  fpx = 0.; fpy = 0.; fvx = 0.; fvy = 0.; mz = 0.
  iWall = 0

  do ib=1,numBoundaries

    if ( bctype(ib) == 'wall' .and. bcname(ib) /= boundary_name ) then

      iWall = iWall + nfaces(ib)

    elseif ( bctype(ib) == 'wall' .and. bcname(ib) == boundary_name ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijb = iBndValueStart(ib) + i
        iWall = iWall + 1

        ! Molecular viscosity at the no-slip wall (the eddy viscosity vanishes there for low-Re models)
        vsol = viscos*srdw(iWall)

        are = sqrt(arx(iface)**2+ary(iface)**2+arz(iface)**2)
        nxf = arx(iface)/are; nyf = ary(iface)/are; nzf = arz(iface)/are

        ! Pressure force of the fluid on the wall: p*A (the face area vector points out of the fluid domain)
        fx_f = p(ijb)*arx(iface)
        fy_f = p(ijb)*ary(iface)

        ! Viscous force on the wall: tangential part of the velocity jump, times mu*|A|/dn
        dx = u(ijp)-u(ijb); dy = v(ijp)-v(ijb); dz = w(ijp)-w(ijb)
        dn = dx*nxf + dy*nyf + dz*nzf
        fvx_f = vsol*( dx - dn*nxf )
        fvy_f = vsol*( dy - dn*nyf )

        fpx = fpx + fx_f; fpy = fpy + fy_f
        fvx = fvx + fvx_f; fvy = fvy + fvy_f
        mz = mz + (xf(iface)-xmom)*(fy_f+fvy_f) - (yf(iface)-ymom)*(fx_f+fvx_f)

      end do

    else

      continue

    endif

  enddo

  fpx = par_sum( fpx ); fpy = par_sum( fpy ); fvx = par_sum( fvx ); fvy = par_sum( fvy ); mz = par_sum( mz )

  if( myid /= 0 ) return

  if ( .not. opened ) then
    iu = 0
    call get_unit( iu )
    unit_f = iu
    open( unit = unit_f, file = trim(case_dir)//'wall_force_'//trim(boundary_name)//'.dat', position = 'append' )
    opened = .true.
  endif

  write(unit_f,'(6es17.8)') time, fpx, fpy, fvx, fvy, mz
  flush( unit_f )

end subroutine


subroutine wall_pressure( boundary_name )
!
!  Purpose:
!
!    Logs the static pressure at all faces of a boundary (in the order of the faces of the boundary) every time the monitors
!    are called, to 'wall_pressure_<boundary_name>.dat': one row per call, first column the time, then the face pressures.
!    Monitors file entry:   wall_pressure   <boundary name>
!
  implicit none

  character (len = *), intent(in) :: boundary_name
  integer :: ib, ib0, nf, iu, i, ng, n1
  logical, save :: opened = .false.
  integer, save :: unit_p = -1
  integer, dimension(:), allocatable :: gid
  real(dp), dimension(:,:), allocatable :: val, gval

  if ( parallel ) then

    ! Every process contributes the faces of the boundary it has (in the global face numbering), process 0 writes the row
    nf = 0
    ib0 = 0
    do ib=1,numBoundaries
      if ( bcname(ib) == boundary_name ) then
        nf = nfaces(ib)
        ib0 = iBndValueStart(ib)
        n1 = startFace(ib)
      endif
    enddo

    allocate( gid(max(nf,1)), val(2,max(nf,1)), gval(2,numFacesGlobal) )
    gval = 0.0_dp
    do i=1,nf
      gid(i) = faceGlobal( n1 + i )
      val(1,i) = p(ib0+i)
      val(2,i) = 1.0_dp
    enddo
    call gather_root( 2, nf, gid, val, numFacesGlobal, gval )

    if ( myid == 0 ) then
      ng = nint( sum( gval(2,:) ) )
      if ( ng > 0 ) then
        if ( .not. opened ) then
          iu = 0
          call get_unit( iu )
          unit_p = iu
          open( unit = unit_p, file = trim(case_dir)//'wall_pressure_'//trim(boundary_name)//'.dat', position = 'append' )
          opened = .true.
        endif
        write(unit_p,'(*(es14.6))') time, pack( gval(1,:), gval(2,:) > 0.5_dp )
        flush( unit_p )
      endif
    endif

    deallocate( gid, val, gval )
    return

  endif

  do ib=1,numBoundaries

    if ( bcname(ib) == boundary_name ) then

      ib0 = iBndValueStart(ib)
      nf  = nfaces(ib)

      if ( .not. opened ) then
        iu = 0
        call get_unit( iu )
        unit_p = iu
        open( unit = unit_p, file = 'wall_pressure_'//trim(boundary_name)//'.dat', position = 'append' )
        opened = .true.
      endif

      write(unit_p,'(*(es14.6))') time, p(ib0+1:ib0+nf)
      flush( unit_p )

      return

    endif

  enddo

end subroutine


subroutine mean_ke_dissipation
!
!  Purpose: 
!
!    This subroutine computes and writes to monitor the dissipation of mean resolved kinetic energy.
!
!  Licensing:
!
!    This code is distributed under the GNU GPL license. 
!
!  Modified:
!
!    16. August 2022
!
!  Author:
!
!    Nikola Mirkov/Email: largeddysimulation@gmail.com
!
!  Parameters:
!
!    -
!
 
  use fieldManipulation, only: volumeWeightedAverage

  implicit none

!
! Local variables
!
  real(dp) :: K,Ko,diss


  Ko = volumeWeightedAverage( uo*uo+vo*vo+wo*wo )  

  K = volumeWeightedAverage( u*u+v*v+w*w )

  diss = -0.5*(K-Ko) / timestep


  write(*,'(1a,es15.7)') '  Mean resolved kinetic energy =', K
  write(*,'(1a,es15.7)') '  Dissipation of the mean resolved kinetic energy =', diss

end subroutine


end module



