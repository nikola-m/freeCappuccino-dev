subroutine continuityErrors
!
! Purpose: 
!   Calculates and prints the continuity errors.
!
  use types
  use parameters, only: resor
  use geometry, only: numCells, numInnerFaces, owner, neighbour, numBoundaries, bctype, nfaces, startFace, startFaceTwin
  use sparse_matrix, only: su,apu
  use variables, only: flmass
  use fieldManipulation, only: volumeWeightedAverage
  use moving_mesh, only: DynamicMesh, mm_pressure_source
  use mpi_module, only: par_sum

  implicit none

  integer :: i, ijp, ijn, ib, iface, iPer
  real(dp) :: sumLocalContErr, globalContErr
  real(dp), save :: cumulativeContErr = 0.0_dp

  ! Initialize array with zero value.
  su = 0.0_dp

  ! Inner faces                                               
  do iface=1,numInnerFaces                                                    
    ijp = owner(iface)
    ijn = neighbour(iface)
    su(ijp) = su(ijp)-flmass(iface)
    su(ijn) = su(ijn)+flmass(iface)
  enddo  


  ! Boundary faces
  iPer = 0

  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' ) then

      ! Inlet boundaries (mass fluxes prescribed in routine 'bcin')
      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        su(ijp)=su(ijp)-flmass(iface)

      enddo

    elseif ( bctype(ib) == 'outlet' ) then

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        su(ijp)=su(ijp)-flmass(iface)

      enddo

    elseif ( bctype(ib) == 'periodic' ) then

      iPer = iPer + 1

      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        ijn = owner(startFaceTwin(iPer) + i)
        su(ijp)=su(ijp)-flmass(iface)
        su(ijn)=su(ijn)+flmass(iface)

      enddo

    elseif ( bctype(ib) == 'pressure' .or. bctype(ib) == 'process' ) then

      ! Pressure boundary, or process boundary (parallel run: flux leaving the subdomain, the neighbour counts it with the opposite sign)
      do i=1,nfaces(ib)

        iface = startFace(ib) + i
        ijp = owner(iface)
        su(ijp)=su(ijp)-flmass(iface)

      enddo

    endif

  enddo


  ! Moving mesh: fluxes are relative to the moving grid, add the volume change of the cells.
  if( DynamicMesh ) call mm_pressure_source( su )

  sumLocalContErr = volumeWeightedAverage( abs(su*apu(1:numCells)) )

  ! Global mass conservation
  globalContErr = par_sum( sum( su ) )

  cumulativeContErr = cumulativeContErr + globalContErr

  su = 0.0_dp

  ! For report of scaled residuals
  resor(4) = sumLocalContErr

  write(6,'(3(a,es10.3))') "  continuity errors : avg local = ", sumLocalContErr, &
 &                          ", global = ", globalContErr, &
 &                          ", cumulative = ", cumulativeContErr

end subroutine

