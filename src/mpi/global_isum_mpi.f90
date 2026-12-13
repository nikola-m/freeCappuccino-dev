!
!***********************************************************************
!
  subroutine global_isum(i)
!
!***********************************************************************
!
!   Global sum of an integer over all processes. Serial: unchanged.
!
!***********************************************************************
!
  use mpi_module, only: par_sum

  implicit none

  integer, intent(inout) :: i

  i = par_sum( i )

  end subroutine global_isum
