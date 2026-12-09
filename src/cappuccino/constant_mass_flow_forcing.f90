subroutine constant_mass_flow_forcing
! 
! Purpose:
!  Correct driving force for a constant mass flow rate.
!
! Remark:
!  Implementation is inspired by OpenFOAM implementation for the same problem.
! 
  use types
  use parameters, only: magUbar, gradPcmf, ltransient
  use velocity, only: urfU
  use variables, only: U
  use sparse_matrix, only: apu
  use geometry, only: numCells, numTotal, vol
  use fieldManipulation, only: volumeWeightedAverage

  implicit none

  ! integer :: inp
  real(dp):: magUbarStar, rUAw, gPplus, relax
  real(dp), dimension(numTotal) :: rUA   ! Velocity response to a unit body force per volume, vol/a_P

   ! Extract the velocity in the flow direction
   magUbarStar = volumeWeightedAverage(U)

   ! Calculate the pressure gradient increment needed to
   ! adjust the average flow-rate to the correct value (magUbar).
   ! 'apu' is 1/a_P and the momentum source is gradPcmf*vol, so a pressure gradient increment dG changes the
   ! velocity by vol*apu*dG. (Without 'vol' the controller gain was proportional to the cell volume: on a fine mesh
   ! gradPcmf practically did not move, on a mesh with large cells it overshoots.)
   rUA = 0.0_dp
   rUA(1:numCells) = apu(1:numCells)*vol(1:numCells)
   rUAw = volumeWeightedAverage(rUA)
   gPplus = ( magUbar - magUbarStar ) / rUAw

   ! Correction of velocity to satisfy mass flow
   U(1:numCells) =  U(1:numCells) + rUA(1:numCells) * gPplus 

   ! Pressure gradient that will drive the flow - we use it in calcuvw.
   ! In steady runs with implicit under-relaxation the response of the next momentum solution to a change of the
   ! pressure gradient is up to 1/(1-urfU) times larger than vol*apu (apu is the relaxed one, but the neighbours
   ! respond too), and the unrelaxed update of gradPcmf diverges for urfU above ~0.65. Its increment is therefore
   ! relaxed by (1-urfU). The converged solution (gPplus = 0) is not affected.
   relax = 1.0_dp
   if ( .not. ltransient ) relax = max( 1.0_dp - urfU(1), 0.05_dp )
   gradPcmf  = gradPcmf + relax*gPplus

   write(6,'(2(a,es13.6))') "  Uncorrected Ubar = ",magUbarStar," pressure gradient = ",gradPcmf

end subroutine