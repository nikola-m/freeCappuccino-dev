!
!***********************************************************************
!
  subroutine global_max(phi)
!
!***********************************************************************
!
!   Global maximum of phi over all processes (all processes get the
!   result). Serial: phi unchanged.
!
!***********************************************************************
!
  use types
  use mpi_module, only: par_max

  implicit none

  real(dp), intent(inout) :: phi

  phi = par_max( phi )

  end subroutine global_max
