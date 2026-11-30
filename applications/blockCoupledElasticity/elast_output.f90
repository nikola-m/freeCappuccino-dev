module elast_output
!
! Purpose:
!   Output of the elasticity solver:
!     - ParaView file vtk/elasticity.vtu written with the freeCappuccino 'output' module: displacement U as point data
!       (smooth contours), stress components and von Mises stress as cell data. It needs polyMesh/cells (VTK cell type and 0-based node list of every cell).
!     - plain-text cell data vtk/elasticity.dat (x y z ux uy uz sxx syy szz sxy syz sxz vonMises), full precision,
!     - monitor file monitor_elasticity (linear solver history of the run),
!     - boundary-face values of chosen patches, sample_<patch>.dat (xf yf zf ux uy uz).
!
use types
use geometry
use utils, only: get_unit
use output, only: vtu_write_XML_scalar_field, vtu_write_XML_vector_field_node, vtu_write_XML_meshdata
use elast_stencil, only: interpolate_to_nodes
use elast_parameters
use elast_fields

implicit none

private

public :: write_solution
public :: write_monitor
public :: write_samples

contains


subroutine write_monitor( niter, relres, converged, solver_time )
!
! Purpose:
!   One line of monitor_elasticity and a summary on the screen.
!
  implicit none
  integer,  intent(in) :: niter
  real(dp), intent(in) :: relres, solver_time
  logical,  intent(in) :: converged

  integer :: munit
  character(len=14) :: pcname

  pcname = preconditioner
  if ( trim(linear_solver) == 'amg' ) pcname = 'amg-'//trim(amg_smooth)

  call get_unit( munit )
  open( unit=munit, file='monitor_elasticity' )
  write( munit, '(a)' ) '# '//trim(title)
  write( munit, '(a)' ) '# unknowns  solver  precond  iterations  relative_residual  converged  solver_time_s'
  write( munit, '(i10,2(1x,a),i8,es16.7,1x,l1,f12.3)' ) numTotal, trim(linear_solver), trim(pcname), niter, &
                                                      relres, converged, solver_time
  close( munit )

  write(*,'(a)') ' '
  write(*,'(a,a,a,a,a,i0,a,es10.3,a,l1)') '  Linear solver ', trim(linear_solver), ' + ', trim(pcname), ': iterations = ', &
        niter, ', relative residual = ', relres, ', converged = ', converged
  write(*,'(a,f10.3,a)') '  Time spent in the linear solver = ', solver_time, ' s'

end subroutine


subroutine write_solution
!
! Purpose:
!   Writes vtk/elasticity.vtu (displacement: point data; stresses: cell data) and vtk/elasticity.dat (cell-centre values).
!
  implicit none

  integer :: ounit, ic
  character(len=20) :: nstr, cstr
  real(dp), dimension(:), allocatable :: ux, uy, uz, uN, vN, wN
  real(dp), dimension(:,:), allocatable :: un3

  call execute_command_line( 'mkdir -p vtk' )

  allocate( ux(numCells), uy(numCells), uz(numCells) )
  ux = u(1,1:numCells)
  uy = u(2,1:numCells)
  uz = u(3,1:numCells)

  open( newunit=ounit, file='vtk/elasticity.dat' )
  write( ounit, '(a)' ) '# x y z ux uy uz sxx syy szz sxy syz sxz vonMises'
  do ic = 1, numCells
    write( ounit, '(13es25.16e3)' ) xc(ic), yc(ic), zc(ic), ux(ic), uy(ic), uz(ic), sigma(:,ic), vonMises(ic)
  enddo
  close( ounit )

  if ( write_vtk ) then
    call get_unit( ounit )
    open( unit=ounit, file='vtk/elasticity.vtu' )

    ! Header, then the displacement as POINT data: nodal values (least squares interpolation from the cell and boundary-face
    ! unknowns, elast_stencil) give smooth contours in ParaView, cell data would be 'pixelated'.
    write( nstr, '(i0)' ) numNodes
    write( cstr, '(i0)' ) numCells
    write( ounit, '(a)' )    '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian" header_type="UInt64">'
    write( ounit, '(2x,a)' ) '<UnstructuredGrid>'
    write( ounit, '(4x,5a)' ) '<Piece NumberOfPoints="', trim(nstr), '" NumberOfCells="', trim(cstr), '">'
    write( ounit, '(6x,a)' ) '<PointData>'

    allocate( un3(3,numNodes), uN(numNodes), vN(numNodes), wN(numNodes) )
    call interpolate_to_nodes( u, un3 )
    uN = un3(1,:);  vN = un3(2,:);  wN = un3(3,:)
    call vtu_write_XML_vector_field_node( ounit, 'U', uN, vN, wN )
    deallocate( un3, uN, vN, wN )

    write( ounit, '(6x,a)' ) '</PointData>'
    write( ounit, '(6x,a)' ) '<CellData>'

    call vtu_write_XML_scalar_field( ounit, 'sigma_xx', sigma(1,1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'sigma_yy', sigma(2,1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'sigma_zz', sigma(3,1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'sigma_xy', sigma(4,1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'sigma_yz', sigma(5,1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'sigma_xz', sigma(6,1:numCells) )
    call vtu_write_XML_scalar_field( ounit, 'vonMises', vonMises )
    call vtu_write_XML_meshdata( ounit )
    close( ounit )
    write(*,'(a)') '  Solution written: vtk/elasticity.vtu, vtk/elasticity.dat'
  else
    write(*,'(a)') '  Solution written: vtk/elasticity.dat'
  endif

  deallocate( ux, uy, uz )

end subroutine


subroutine write_samples
!
! Purpose:
!   Boundary-face values of the patches listed in sample_patches: sample_<patch>.dat, lines 'xf yf zf ux uy uz'.
!
  implicit none

  integer :: k, ib, i, iface, ijb, sunit
  logical :: found

  do k = 1, size(sample_patches)

    if ( len_trim(sample_patches(k)) == 0 ) cycle

    found = .false.
    do ib = 1, numBoundaries
      if ( trim(bcname(ib)) /= trim(sample_patches(k)) ) cycle
      found = .true.
      open( newunit=sunit, file='sample_'//trim(bcname(ib))//'.dat' )
      write( sunit, '(a)' ) '# xf yf zf ux uy uz'
      do i = 1, nfaces(ib)
        iface = startFace(ib) + i
        ijb = numCells + iface - numInnerFaces
        write( sunit, '(6es25.16e3)' ) xf(iface), yf(iface), zf(iface), u(:,ijb)
      enddo
      close( sunit )
    enddo

    if ( .not. found ) write(*,'(a)') "  elasticity: sample patch '"//trim(sample_patches(k))//"' not found - ignored."

  enddo

end subroutine

end module elast_output
