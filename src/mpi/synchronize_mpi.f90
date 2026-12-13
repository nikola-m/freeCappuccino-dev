!
!***********************************************************************
!
  subroutine synchronize
!
!***********************************************************************
!
!  Calls mpi_barrier and synchronizes all processes at the end of a task.
!  Serial: nothing.
!
!***********************************************************************
!
#ifdef USE_MPI
  use mpi
#endif

  implicit none

#ifdef USE_MPI
  integer :: ierr
  call MPI_Barrier( MPI_COMM_WORLD, ierr )
#endif

  end subroutine
