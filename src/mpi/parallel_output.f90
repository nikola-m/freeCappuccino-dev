module parallel_output
!
! Purpose:
!   Output of a parallel run. Every process writes the VTK files of its subdomain into processor<N>/vtk (writefiles).
!   Here: (1) the templates of the VTK writer (the .vtu and .vtp files in vtk/mesh) of a subdomain, generated from its native mesh
!   if they are not there (the mesh decomposer does not write them); (2) a multiblock file of the whole case,
!   solution_fields_<itime>.vtm in the case directory, that collects the pieces of all subdomains, to open in ParaView.
!
  use types
  use mesh_cutter, only: polymesh_type, polymesh_read_native, polymesh_write_vtk_templates, polymesh_destroy
  use mpi_module, only: parallel, myid, nproc

  implicit none

  private
  public :: parallel_vtk_templates, parallel_write_index

contains

subroutine parallel_vtk_templates
  implicit none
  type(polymesh_type) :: pm
  logical :: have

  if ( .not. parallel ) return

  inquire( file='vtk/mesh/mesh_0_0.vtu', exist=have )
  if ( have ) return

  call polymesh_read_native( pm, 'polyMesh' )
  call polymesh_write_vtk_templates( pm, '.' )
  call polymesh_destroy( pm )

end subroutine


subroutine parallel_write_index( timechar, nb, bcname, bctype )
!
! Called by all processes after writing their files; the process 0 writes ../solution_fields_<timechar>.vtm.
! Patches between subdomains (type 'process') are not listed.
!
  implicit none
  character(len=*), intent(in) :: timechar
  integer, intent(in) :: nb
  character(len=*), intent(in) :: bcname(nb), bctype(nb)
  integer :: u, ip, ib, idx
  character(len=16) :: sp, si

  if ( .not. parallel .or. myid /= 0 ) return

  open( newunit=u, file='../solution_fields_'//trim(timechar)//'.vtm' )
  write(u,'(a)') '<?xml version="1.0"?>'
  write(u,'(a)') '<VTKFile type="vtkMultiBlockDataSet" version="1.0" byte_order="LittleEndian" header_type="UInt64">'
  write(u,'(a)') '  <vtkMultiBlockDataSet>'
  do ip = 0, nproc-1
    write(sp,'(i0)') ip
    write(u,'(a)') '    <Block index="'//trim(sp)//'" name="processor'//trim(sp)//'">'
    write(u,'(a)') '      <DataSet index="0" name="interior" file="processor'//trim(sp)//'/vtk/'//trim(timechar)// &
                   '/interior.vtu"/>'
    idx = 0
    do ib = 1, nb
      if ( trim(bctype(ib)) == 'process' ) cycle
      idx = idx + 1
      write(si,'(i0)') idx
      write(u,'(a)') '      <DataSet index="'//trim(si)//'" name="'//trim(bcname(ib))//'" file="processor'//trim(sp)// &
                     '/vtk/'//trim(timechar)//'/boundary/'//trim(bcname(ib))//'.vtp"/>'
    enddo
    write(u,'(a)') '    </Block>'
  enddo
  write(u,'(a)') '  </vtkMultiBlockDataSet>'
  write(u,'(a)') '</VTKFile>'
  close(u)

end subroutine

end module parallel_output
