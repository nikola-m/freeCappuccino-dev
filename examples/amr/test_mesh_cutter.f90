program test_mesh_cutter
!
! Purpose:
!   Test of the mesh cutter of the adaptive mesh refinement (module mesh_cutter).
!
! Description:
!   Run it in a case directory that has the polyMesh directory (native format). It
!   1. reads the mesh with the 'geometry' module and with polymesh_read_native, and compares the geometry
!      that the module mesh_cutter computes with the one of the 'geometry' module,
!   2. bisects many cells by planes (axis aligned, normal to a face of the cell, random direction),
!      and checks the mesh after the cuts: closure of cells, positive volumes, orientation and order of faces,
!      conservation of the total volume,
!   3. writes the mesh, reads it back and checks it once more.
!   Usage:  test_mesh_cutter [number of cuts]
!
  use types
  use parameters, only: mesh_format
  use geometry
  use mesh_cutter

  implicit none

  type(polymesh_type) :: pmg,pmn,work,cur,back
  type(meshgeom_type) :: gg,gc,gb
  type(meshcheck_type) :: chk
  integer :: i,k,ncut,narg,c,mode,nok,nfail,newc,f
  real(dp) :: n(3),smin,smax,d,r(3),vtot0,dmax,vn,vp
  logical :: ok
  character(len=32) :: arg
  integer, dimension(:), allocatable :: seed
  integer, dimension(0:99) :: reasons

  ncut = 200
  narg = command_argument_count()
  if( narg >= 1 ) then
    call get_command_argument(1,arg)
    read(arg,*) ncut
  endif

  mesh_format = 'nativeMesh'
  call read_mesh

  call polymesh_from_geometry( pmg )
  call polymesh_read_native( pmn, 'polyMesh' )

  write(*,'(a)') ' '
  write(*,'(a)') ' Test 1: geometry of mesh_cutter vs the geometry module'
  call polymesh_geometry( pmg, gg )

  dmax = 0.0_dp
  dmax = max( dmax, maxval( abs( gg%vol - vol ) ) / maxval(vol) )
  dmax = max( dmax, maxval( abs( gg%xc - xc ) ) )
  dmax = max( dmax, maxval( abs( gg%yc - yc ) ) )
  dmax = max( dmax, maxval( abs( gg%zc - zc ) ) )
  dmax = max( dmax, maxval( abs( gg%arx - arx ) ) )
  dmax = max( dmax, maxval( abs( gg%ary - ary ) ) )
  dmax = max( dmax, maxval( abs( gg%arz - arz ) ) )
  dmax = max( dmax, maxval( abs( gg%xf - xf ) ) )
  dmax = max( dmax, maxval( abs( gg%facint - facint ) ) )
  write(*,'(a,es10.3)') '   max difference (volume, centres, areas, interpolation factor): ',dmax
  if( any( pmg%fown(1:pmg%nFaces) /= pmn%fown(1:pmn%nFaces) ) .or. any( pmg%fnbr(1:pmg%nFaces) /= pmn%fnbr(1:pmn%nFaces) ) &
      .or. any( pmg%fnode(:,1:pmg%nFaces) /= pmn%fnode(:,1:pmn%nFaces) ) ) then
    write(*,'(a)') '   polymesh_from_geometry and polymesh_read_native DIFFER'
    stop 1
  endif
  write(*,'(a)') '   topology from geometry module and from files is identical'

  call polymesh_check( pmg, gg, chk )
  vtot0 = chk%totalVol
  write(*,'(a,es10.3,a,es10.3,a,i0)') '   closure ',chk%maxClosure,'  total volume ',vtot0,'  bad orientation ',chk%nBadOrient

  write(*,'(a)') ' '
  write(*,'(a,i0,a)') ' Test 2: ',ncut,' bisections'

  call random_seed( size=k )
  allocate( seed(k) )
  seed = 12345
  call random_seed( put=seed )

  do mode=1,3

    call polymesh_copy( pmg, work, 4*ncut, 8*ncut, ncut )
    nok = 0
    nfail = 0
    reasons = 0

    do i=1,ncut

      call random_number( r(1) )
      c = 1 + int( r(1)*work%nCells )
      c = min( c, work%nCells )

      select case( mode )
      case(1)   ! axis aligned
        call random_number( r(1) )
        n = 0.0_dp
        n( 1 + min(2,int(3*r(1))) ) = 1.0_dp
      case(2)   ! normal to a face of the cell
        call random_number( r(1) )
        f = work%cface(c)%v( 1 + min( work%cface(c)%n-1, int( work%cface(c)%n * r(1) ) ) )
        call face_normal( work, f, n )
      case default   ! random direction
        call random_number( r )
        n = 2.0_dp*r - 1.0_dp
        n = n / sqrt( sum(n**2) )
      end select

      call polymesh_cell_extent( work, c, n(1), n(2), n(3), smin, smax )
      d = 0.5_dp*( smin + smax )

      call polymesh_cut_cell( work, c, n(1), n(2), n(3), d, ok, newc, vneg=vn, vpos=vp )

      if( ok ) then
        nok = nok + 1
      else
        nfail = nfail + 1
        reasons(cut_reason) = reasons(cut_reason) + 1
      endif

    enddo

    call polymesh_finalize( work, cur )
    call polymesh_geometry( cur, gc )
    call polymesh_check( cur, gc, chk )

    write(*,'(a,i0,a,i0,a,i0)') '   mode ',mode,': cuts done ',nok,', refused ',nfail
    do k=0,99
      if( reasons(k) > 0 ) write(*,'(a,i0,a,i0)') '     refused, reason code ',k,': ',reasons(k)
    enddo
    if( mode == 1 ) write(*,'(a)') '     (mode 1: axis aligned planes, 2: normal to a face of the cell, 3: random direction)'
    write(*,'(a,i0,a,i0,a,i0)') '     cells ',cur%nCells,'  faces ',cur%nFaces,'  inner faces ',cur%nInner
    write(*,'(a,es10.3,a,es10.3,a,es10.3)') '     closure ',chk%maxClosure,'  volume error ',abs(chk%totalVol-vtot0)/vtot0, &
                                              '  min volume ',chk%minVol
    write(*,'(a,i0,a,i0,a,i0,a,i0)') '     negative volumes ',chk%nNegVol,'  bad orientation ',chk%nBadOrient, &
                                     '  bad face order ',chk%nBadOrder,'  max points in a face ',chk%nMaxFacePts

    if( chk%nNegVol > 0 .or. chk%nBadOrient > 0 .or. chk%nBadOrder > 0 .or. chk%maxClosure > 1.0e-10_dp &
        .or. abs(chk%totalVol-vtot0) > 1.0e-10_dp*vtot0 ) then
      write(*,'(a)') '   FAILED'
      stop 1
    endif

  enddo

  write(*,'(a)') ' '
  write(*,'(a)') ' Test 3: write, read back, check'
  call polymesh_write_native( cur, 'amr_test_out' )
  call polymesh_write_vtk_templates( cur, 'amr_test_out' )
  call polymesh_read_native( back, 'amr_test_out/polyMesh' )
  call polymesh_geometry( back, gb )
  call polymesh_check( back, gb, chk )
  write(*,'(a,i0,a,es10.3,a,es10.3,a,i0,a,i0)') '   cells ',back%nCells,'  closure ',chk%maxClosure, &
        '  volume error ',abs(chk%totalVol-vtot0)/vtot0,'  bad orientation ',chk%nBadOrient,'  bad order ',chk%nBadOrder
  if( chk%nNegVol > 0 .or. chk%nBadOrient > 0 .or. chk%nBadOrder > 0 .or. chk%maxClosure > 1.0e-10_dp ) then
    write(*,'(a)') '   FAILED'
    stop 1
  endif

  write(*,'(a)') ' '
  write(*,'(a)') ' All tests passed.'

contains

  subroutine face_normal(pm,f,nn)
    type(polymesh_type), intent(in) :: pm
    integer, intent(in) :: f
    real(dp), intent(out) :: nn(3)
    integer :: q
    real(dp) :: a(3),b(3),s(3)
    s = 0.0_dp
    do q=2,pm%fnn(f)-1
      a = [ pm%px(pm%fnode(q,f))-pm%px(pm%fnode(1,f)), pm%py(pm%fnode(q,f))-pm%py(pm%fnode(1,f)), &
            pm%pz(pm%fnode(q,f))-pm%pz(pm%fnode(1,f)) ]
      b = [ pm%px(pm%fnode(q+1,f))-pm%px(pm%fnode(1,f)), pm%py(pm%fnode(q+1,f))-pm%py(pm%fnode(1,f)), &
            pm%pz(pm%fnode(q+1,f))-pm%pz(pm%fnode(1,f)) ]
      s = s + [ a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1) ]
    enddo
    nn = s / sqrt( sum(s**2) )
  end subroutine

end program
