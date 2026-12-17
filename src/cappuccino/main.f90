!
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%!
!
program cappuccino
!                               
! 
!   __                _____                                 _             
!  / _|              / ____|                               (_)            
! | |_ _ __ ___  ___| |     __ _ _ __  _ __  _   _  ___ ___ _ _ __   ___  
! |  _| '__/ _ \/ _ \ |    / _` | '_ \| '_ \| | | |/ __/ __| | '_ \ / _ \.
! | | | | |  __/  __/ |___| (_| | |_) | |_) | |_| | (_| (__| | | | | (_) |
! |_| |_|  \___|\___|\_____\__,_| .__/| .__/ \__,_|\___\___|_|_| |_|\___/ 
!                               | |   | |                                 
!                               |_|   |_|                                 
! '
!             MM          MMM
!            NMN.           MM
!           MMM..   OMM.    MMM.
!          .MMO.    MMM      MMM                            ...
!          MMM:     MMM      MMM                       .. .?DMD7..
!          MMM      MMM      MMM                      ..MMMMMMMMMMM~
!          MMM:     .M       MMM.                    .NMMMMMMMMMMMMMM
!          .MMM     .M.     .MMM.    ... .?MMMMM .. .MMMMMMMMMMMMMMMMM
!           MMM.    .M .    MMM. ....MMMMMMMMMMMM$..MMMMMM?     .7MMMMM.
!              MM.  M  M   MM  ..MMMMMMM~.. .MMMMM7MMMMMM.        7MMMMN
!                            =MMMMMM7..  ..MMM.MMMMMMMMM+         .MMMMM.
!                         DMMMMMD..  . . MMMM. .MMMMMMMM.        ..MMMMM.
!                    ..=MMMMMZ.     ...MMMM      MMMMMMMI.        .MMMM$.
!                    MMMMM8.   ..  .NMMMM..      :MMMMMMM         :MMMM.
!                 :MMMMM.......  ~MMMMN           MMMMMMMMO.      MMMM+
!             . ?MMMM:. ....  ,MMMMM              .MMMMMMMMM.    :MMMM.
!           ..IMMMM  .  .  =MMMMMI                ..MMMMMMMM.    MMMM=
!           .MMMM. .... DMMMMM?                     8MMMMM=     NMMMM
!          +MMM.   .~MMMMMM~                        .MMMM.     ,MMMM.
!         ~MM?.~MMMMMMM$                              MMMD    .MMMMM
!        .DMMMMMMM$                                   MMMM.  .MMMMM
!         .MMMM.                                      .MMMN..MMMMM,
!         ..MMMM.                                     .MMMM.MMMMMM
!           =MMMZ..   .=. ..         ..      =. ,:     .MMMMMMMMM
!           .MMMM~..  7  .MM.M   M   MM.    M.  ..  M  .MMMMMMMM+
!             MMMM....Z. .MM.M...M...MM..O:.  M . ~.M...ZMMMMMMM
!              MMMM,. ., :  ,:   :  :  :    .,  ,,  ,  . MMMMMMM
!               MMMM7. ..................................MMMMMM
!                MMMM8 ..................................MMMMMM
!                 NMMMM  ................................MMMMD
!                  7MMMM ............................... MMMM
!                    MMMMO............................. :MMM
!                     MMMMM..............................MMM
!                       MMMMM..........................MMMMM
!                        ZMMMMD.......................MMMMM
!                          MMMMMM.................. MMMMM
!                            MMMMMM. ............OMMMMMZ
!                              NMMMMM8.......=MMMMMMMI
!                                =MMMMMMMMMMMMMMMMM
!                                   NMMMMMMMMMM
!
! Description:
!  A 3D unstructured finite volume solver for Computational Fluid Dynamics.   
!
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!
  use types
  use parameters
  use geometry
  use ami, only: ami_setup, ami_changed, ami_map, ami_slide, ami_find_zone_par
  use variables
  use fieldManipulation
  use sparse_matrix
  use velocity
  use pressure
  use clsvof, only: twoPhase, clsvof_advance, clsvof_monitor
  use twophase_pressure, only: calcp_twophase
  use moving_mesh, only: DynamicMesh, mm_advance
  use temperature
  use phase_change, only: phaseChange, pc_time_shift, calc_phase_change, pc_monitor
  use porous_media, only: porous, por_time_advance, por_monitor
  use energy_equation, only: calc_energy, calcEn
  use concentration
  use mhd
  use rheology
  use statistics
  use monitors
  use coupled_pU, only: coupled, calc_coupled_pU
  use simple_allspeeds, only: asimple, calc_simple_allspeeds
  use timescale
  use utils, only: show_logo, say_goodbye
  use mpi_module, only: parallel_start, parallel_stop, parallel, myid, nproc, case_dir, setup_process_connectivity, abort_run
  use parallel_output, only: parallel_vtk_templates
  use hemodynamic_inflow, only: pulsatile, inflow_apply
  use wall_hemodynamics, only: hemo_accumulate
  
#ifdef LIS
  use LIS_linear_solvers, only: lis_destroy_solver
#endif


  implicit none

  integer :: iter
  real(dp):: source
  real :: start, finish
  character( len = 9) :: timechar
!                                                                       
!******************************************************************************
!

  ! Start MPI (does nothing in the serial build). In a parallel run each process works in its own
  ! directory processor<myid>/ of the case and reads the case-level files (input file) from case_dir = '../'.
  call parallel_start

!  Check command line arguments
  ! narg=command_argument_count()
  call get_command_argument(1,input_file)
  call get_command_argument(2,monitor_file)
  call get_command_argument(3,restart_file)

  ! Open simulation log file
  open(unit=6,file=monitor_file)
  rewind 6

  ! Print Cappuccino logo in the header of monitor file
  call show_logo


!-----------------------------------------------------------
!  Initialization, mesh definition, sparse matrix allocation
!-----------------------------------------------------------
  call read_input_file

  call read_mesh

  ! AMI interface (the supermesh faces are inserted in the mesh as inner faces; in a parallel run the whole interface is in one
  ! subdomain), then, in a parallel run, the connectivity with neighbouring processes (halo cells), halo cell centres and
  ! process-face geometry for the final numbering of the faces.
  call ami_setup

  if( allocated(ami_map) ) then
    call setup_process_connectivity( ami_map )
  else
    call setup_process_connectivity
  endif
  call parallel_vtk_templates

  ! Sliding AMI interface in a parallel run: the moving region needs the halo.
  if( ami_slide .and. parallel ) call ami_find_zone_par

  call create_CSR_matrix

  call create_fields

  call init

  !
  !===============================================
  ! Time loop: 
  !===============================================

  write(6,'(a)') ' '
  write(6,'(a)') '  Start iteration!'
  write(6,'(a)') ' '

  itimes = itime+1
  itimee = itime+numstep

  time_loop: do itime=itimes,itimee

    if (ltransient) then

      ! Update variables - shift in time: 
      call time_shift

      ! Phase change: liquid fraction of the previous time levels.
      if( phaseChange ) call pc_time_shift

      ! Porous zones: fouling state (blockage, deposit) advanced over the new time step, exact exponential update.
      if( porous ) call por_time_advance

      ! Automatic timescale for pseudotransient
      if ( autotime ) call set_timescale

      ! Courant number report:
      call CourantNo

      ! Pulsatile inflow: velocity and mass flux at inlets at the new time level.
      if( hemodynamics .and. pulsatile ) call inflow_apply( time )

      ! Moving mesh: new nodal coordinates (RBF), swept volumes and new cell volumes (GCL), geometry, mass fluxes relative to grid.
      if( DynamicMesh ) call mm_advance

      ! Sliding AMI interface: the supermesh faces connect other pairs of cells, new sparsity pattern of the system matrix.
      if( ami_changed ) call create_CSR_matrix( .true. )

      ! Two-phase flow: advance the interface to the new time level, set density, viscosity and forces.
      if( twoPhase ) call clsvof_advance

      ! call update_inlet_mapping
    
    endif 




    iteration_loop: do iter=1,maxit 

      write(*,'(2x,2(a,i0))') 'Timestep: ',itime,', Iteration: ',iter

      call cpu_time(start)

      !--- Sequential equation solution ------------------------------------------------------------

      if ( coupled ) then

        ! Block-coupled pressure-velocity solver: momentum and continuity solved simultaneously.
        call calc_coupled_pU

      elseif ( asimple ) then

        ! Alternative all-speeds SIMPLE (Przulj-Basara type): momentum predictor, pressure correction with AMG, corrections.
        call calc_simple_allspeeds

      else

        ! Calculate velocities.
        if(calcU) call calcuvw  

        ! Pressure-velocity coupling. Two options: SIMPLE and PISO
        if(calcP) then

          if( twoPhase ) then
            call calcp_twophase
          else
            if(SIMPLE)   call calcp_simple
            if(PISO)     call calcp_piso
          endif

        endif 

      endif

      ! Non-Newtonian fluid - modification of modify_viscosity
      if( calcVis ) call modifyViscosityNonNewtonianFluid

      ! Turbulence
      if( lturb )    call modify_viscosity_turbulence

      ! Temperature or Total energy/Internal energy/Enhtalpy as energy variables
      ! In the phase change case the temperature equation, with latent heat, is solved by the phase_change module.
      if( phaseChange ) then
        call calc_phase_change
      elseif( calcT ) then
        call calculate_temperature
      endif
      
      ! The all-speeds coupled solver always solves the energy equation (total enthalpy by default)
      if( calcEn .or. ( ( coupled .or. asimple ) .and. compressible ) ) call calc_energy
      
      ! Concentration of the passive scalar
      if( calcCon )  call calculate_concentration_field

      ! Electric potential field for mhd flows.
      if( calcEpot )  call calculate_electric_potential

      !--- END: Sequential equation solution -------------------------------------------------------

      ! !  Observe change in values during simulation
      ! call log_monitored_values

      call cpu_time(finish)
      write(timechar,'(f9.5)') finish-start
      write(6,'(3a)') '  ExecutionTime = ',adjustl(timechar),' s'
      write(6,*)

      !---------------------------------------------------------------
      !  Simulation management - residuals, loop control, output, etc.
      !---------------------------------------------------------------


      ! Check normalized residual and stop program if residuals diverge
      ! We check here only residual norms of u-mom, v-mom, w-mom 
      source = max( resor(1),resor(2),resor(3) ) 
      
      if( source.gt.slarge .or. source.ne.source ) then   ! also stop on NaN
        write(6,'(//,a)') " *** Program terminated -  iterations diverge! ***" 
        call abort_run( ' *** Program terminated -  iterations diverge! ***' )
      endif


      if (ltransient) then 

        ! Has converged within timestep or has reached maximum no. of SIMPLE iterations per timestep:
        if( source.lt.tolerance .or. iter.ge.maxit ) then 

          !  Observe change in values during simulation
          call log_monitored_values

          ! Time integrals of wall shear stress (TAWSS, OSI) for hemodynamics
          if ( hemodynamics ) call hemo_accumulate( timestep )

          if( twoPhase ) call clsvof_monitor

          if( phaseChange ) call pc_monitor

          if( porous ) call por_monitor( .true. )

          ! Write values at monitoring points
          ! call writehistory

          ! Recalculate time-average values for statistics:
          call calc_statistics 

          ! Write field values after nzapis iterations or at the end of time-dependent simulation:
          if( mod(itime,nzapis).eq.0  .or. (itime-itimes+1).eq.numstep ) then

            call write_restart_files
            call writefiles

          endif

          cycle time_loop
       
        endif


      else ! steady state
     
          !  Observe change in values during simulation
          call log_monitored_values

          if( porous ) call por_monitor( mod(itime,nzapis).eq.0 .or. (itime-itimes+1).eq.numstep .or. source.lt.tolerance )


          ! Write field values after nzapis iterations or at the end of false-time-stepping simulation:
          if( ( mod(itime,nzapis).eq.0 .or. (itime-itimes+1).eq.numstep ) ) then
           
            call write_restart_files
            call writefiles   
          
          endif


          ! If residuals fall below tolerance level - simulation is finished.
          if( source.lt.tolerance ) then
           
            call write_restart_files
            call writefiles
           
            write(6,'(//,a)') " *** Successful end -  iterations converged! ***" 
            exit time_loop
            
          end if


      end if 


    end do iteration_loop


    ! if(ltransient) call flush(6)

  end do time_loop

#ifdef LIS
  call lis_destroy_solver
#endif

  call say_goodbye

  call parallel_stop

end program