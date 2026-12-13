subroutine exchange(phi)
!
!***********************************************************************
!
!   Exchanges field values between connected processes using NON-BLOCKING
!   communication (MPI_Irecv / MPI_Isend / MPI_Waitall).
!
!   phi(numTotal) is a field in the freeCappuccino layout: cell values in
!   1..numCells, boundary values after them. For the faces of every 'process'
!   boundary the value of the owner cell is sent to the neighbouring process,
!   and the value of the cell on the other side (halo cell) is received into
!   the boundary slot of the face, iBndValueStart(ib)+i.
!
!   The communication pattern (fine_halo in mpi_module) is set up by
!   setup_process_connectivity after the mesh is read. The faces of a process
!   patch are ordered identically on both sides (decomposeMesh), so one
!   message per neighbouring process suffices; separate send and receive
!   buffers are used. In a serial run (no 'process' boundaries, or built
!   without -DUSE_MPI) the routine does nothing.
!
!***********************************************************************
!
  use types
  use geometry, only: numTotal
  use mpi_module, only: fine_halo, halo_exchange

  implicit none

  real(dp), intent(inout) :: phi(numTotal)

  call halo_exchange( fine_halo, phi )

end subroutine exchange
