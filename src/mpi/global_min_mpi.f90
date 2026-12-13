!
!***********************************************************************
!
  subroutine global_min(phi)
!
!***********************************************************************
!
!   Global minimum of phi over all processes (all processes get the
!   result). Serial: phi unchanged.
!
!***********************************************************************
!
  use types
  use mpi_module, only: par_min

  implicit none

  real(dp), intent(inout) :: phi

  phi = par_min( phi )

  end subroutine global_min
