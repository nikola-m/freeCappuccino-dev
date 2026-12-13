!
!***********************************************************************
!
  subroutine abort_mission
!
!***********************************************************************
!
!   Finalize parallel communication and program execution.
!   (Normal end of a run; for an error stop use abort_run of mpi_module.)
!
!***********************************************************************
!
  use mpi_module, only: parallel_stop

  implicit none

  call parallel_stop
  stop

  end subroutine
