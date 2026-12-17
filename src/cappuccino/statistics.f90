module statistics
! Variables for collecting statistics
! these are ensamble averaged values over time steps
! used in urans-hybrid rans/les approach.
use types

integer :: n_sample = 0, istat, ifreq

real(dp), dimension(:), allocatable :: u_aver,v_aver,w_aver
real(dp), dimension(:), allocatable :: uu_aver,vv_aver,ww_aver, uv_aver,uw_aver,vw_aver
real(dp), dimension(:), allocatable :: te_aver
real(dp), dimension(:), allocatable :: vis_aver, tem_aver ! Time-averaged effective viscosity and modelled TKE
real(dp), dimension(:), allocatable :: t_aver
real(dp), dimension(:), allocatable :: ut_aver,vt_aver,wt_aver
real(dp), dimension(:), allocatable :: tt_aver


public

contains

!***********************************************************************
!
subroutine calc_statistics
!
!***********************************************************************
!
  use types
  use parameters
  use geometry, only: numCells
  use variables

  implicit none
!
!***********************************************************************
!
  integer :: inp
  real(dp) :: n_1n, nr


  ! Skip spin-up period
  if ( n_sample == 0 .and. itime - itimes + 1 <= stats_start ) return

  if ( .not. allocated(vis_aver) ) then
    allocate( vis_aver(numCells), tem_aver(numCells) )
    vis_aver = 0.0_dp
    tem_aver = 0.0_dp
  endif

  n_sample = n_sample+1

  n_1n = dble(n_sample-1)/ dble(n_sample)

  nr = 1.0_dp / dble(n_sample) 

  do inp = 1,numCells

    ! Velocity field
    u_aver(inp) = u_aver(inp) * n_1n  + u(inp) * nr 
    v_aver(inp) = v_aver(inp) * n_1n  + v(inp) * nr 
    w_aver(inp) = w_aver(inp) * n_1n  + w(inp) * nr  
    ! con_aver(inp) = con_aver(inp) * n_1n + con(inp) * nr 


    if(lturb) then

      ! Running means of effective viscosity and modelled TKE (for total-stress evaluation)
      vis_aver(inp) = vis_aver(inp) * n_1n + vis(inp) * nr
      tem_aver(inp) = tem_aver(inp) * n_1n + te(inp) * nr

      ! Reynolds stress components
      uu_aver(inp) = uu_aver(inp)+(u(inp)-u_aver(inp))**2
      vv_aver(inp) = vv_aver(inp)+(v(inp)-v_aver(inp))**2
      ww_aver(inp) = ww_aver(inp)+(w(inp)-w_aver(inp))**2

      te_aver(inp) = (uu_aver(inp)+vv_aver(inp)+ww_aver(inp)) / dble(2*n_sample)

      uv_aver(inp) = uv_aver(inp) + ((u(inp)-u_aver(inp))*(v(inp)-v_aver(inp)))
      uw_aver(inp) = uw_aver(inp) + ((u(inp)-u_aver(inp))*(w(inp)-w_aver(inp)))
      vw_aver(inp) = vw_aver(inp) + ((v(inp)-v_aver(inp))*(w(inp)-w_aver(inp)))

    endif

!  Other...
!    concon_aver(inp) = concon_aver(inp)+ &
!                 (con(inp)-con_nsample)**2 
!    ucon_aver(inp) = ucon_aver(inp)+ &
!                 ((u(inp)-u_aver(inp))*(con(inp)-con_nsample))
!    vcon_aver(inp) = vcon_aver(inp)+ &
!                 ((v(inp)-v_aver(inp))*(con(inp)-con_nsample))
!    wcon_aver(inp) = wcon_aver(inp)+ &
!                 ((w(inp)-w_aver(inp))*(con(inp)-con_nsample))
  
  end do    

end subroutine

                                             

!***********************************************************************
!
subroutine write_statistics
!
!***********************************************************************
!
!  Writes the running means and (co)variance sums of the time averaged statistics to the file 'statistics.restart'
!  (of the process: in a parallel run in its processor<N> directory, the arrays are cell based).
!
  use types
  use parameters, only: lturb, ltransient
  use geometry, only: numCells

  implicit none

  integer :: iu, hasturb, hasvis

  if( .not. ltransient .or. .not. allocated(u_aver) ) return

  hasturb = 0
  hasvis = 0
  if( lturb .and. allocated(uu_aver) ) hasturb = 1
  if( allocated(vis_aver) ) hasvis = 1

  open( newunit=iu, file='statistics.restart', form='unformatted', access='stream', status='replace' )
  write(iu) numCells, n_sample, hasturb, hasvis
  write(iu) u_aver(1:numCells), v_aver(1:numCells), w_aver(1:numCells)
  if( hasturb == 1 ) write(iu) uu_aver(1:numCells), vv_aver(1:numCells), ww_aver(1:numCells), &
                               uv_aver(1:numCells), uw_aver(1:numCells), vw_aver(1:numCells), te_aver(1:numCells)
  if( hasvis == 1 ) write(iu) vis_aver(1:numCells), tem_aver(1:numCells)
  close( iu )

end subroutine


!***********************************************************************
!
subroutine read_statistics
!
!***********************************************************************
!
!  Continues the time averaging of a restarted run from the file 'statistics.restart' (if it exists and was written for the
!  same mesh); otherwise the averaging starts from zero.
!
  use types
  use parameters, only: lturb, ltransient
  use geometry, only: numCells

  implicit none

  integer :: iu, nc, hasturb, hasvis
  logical :: ex

  if( .not. ltransient .or. .not. allocated(u_aver) ) return

  inquire( file='statistics.restart', exist=ex )
  if( .not. ex ) then
    write(6,'(a)') '  Time averaged statistics: no file statistics.restart, the averaging starts from zero.'
    return
  endif

  open( newunit=iu, file='statistics.restart', form='unformatted', access='stream', status='old' )
  read(iu) nc, n_sample, hasturb, hasvis
  if( nc /= numCells ) then
    write(6,'(a)') '  Time averaged statistics: statistics.restart is for another mesh, the averaging starts from zero.'
    n_sample = 0
    close( iu )
    return
  endif
  read(iu) u_aver(1:numCells), v_aver(1:numCells), w_aver(1:numCells)
  if( hasturb == 1 .and. lturb .and. allocated(uu_aver) ) then
    read(iu) uu_aver(1:numCells), vv_aver(1:numCells), ww_aver(1:numCells), &
             uv_aver(1:numCells), uw_aver(1:numCells), vw_aver(1:numCells), te_aver(1:numCells)
  elseif( hasturb == 1 ) then
    close( iu )
    return
  endif
  if( hasvis == 1 ) then
    if( .not. allocated(vis_aver) ) then
      allocate( vis_aver(numCells), tem_aver(numCells) )
    endif
    read(iu) vis_aver(1:numCells), tem_aver(1:numCells)
  endif
  close( iu )

  write(6,'(a,i0,a)') '  Time averaged statistics continue from ', n_sample, ' samples.'

end subroutine


end module statistics