!
!***********************************************************************
!
  subroutine global_sum(phi)
!
!***********************************************************************
!
!   Global sum of phi over all processes (all processes get the result),
!   e.g. for dot products. Serial: phi unchanged.
!
!***********************************************************************
!
  use types
  use mpi_module, only: par_sum

  implicit none

  real(dp), intent(inout) :: phi

  phi = par_sum( phi )

  end subroutine global_sum
