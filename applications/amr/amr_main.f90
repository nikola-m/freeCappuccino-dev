program amr_main
!
! Purpose:
!   Adaptive mesh refinement of a freeCappuccino case: reads the mesh and the restart file of the case, selects the
!   cells to refine and to coarsen from the Hessian of the chosen fields, generates the adapted mesh and maps the
!   restart file to it.
!
! Description:
!   Usage:  amr [input file]            (default input file: amr.nml, namelist 'amr_input')
!
!   Input of the case directory:  polyMesh/ (native mesh), restart (optional), amr/ (state of the previous adaptation,
!   optional: without it the mesh in polyMesh is the initial mesh of the refinement tree).
!   Output, in the directory out_dir:  polyMesh/ (the adapted mesh), restart (mapped), amr/ (initial mesh and
!   refinement tree, to continue the adaptation), amr/partition (process of every cell if nparts > 1).
!   The cells of the adapted mesh are those of the leaves of the tree, so the next adaptation must be done in out_dir.
!
!   The error estimate is the interpolation error of the Hessian, eta = n^T |H| n h_n^2 (see module candidates_hessian),
!   divided by the range of the field so that the thresholds are fractions of the range. For several fields the largest
!   value is taken. The field is taken from the restart file (u, v, w, p, te, ed, t, speed = |U|) or is an analytic function
!   (indicator = 'analytic': a smoothed step across a plane or a sphere), which is the way to try the module without
!   a solution.
!
! Licensing:
!   This code is distributed under the GNU GPL license.
!
  use types
  use parameters, only: mesh_format
  use geometry
  use refinement_tree
  use mesh_cutter
  use candidates_hessian
  use amr

  implicit none

  ! Input
  character(len=80) :: title
  character(len=16) :: indicator                     ! 'restart' or 'analytic'
  character(len=200) :: restart_file
  character(len=8), dimension(8) :: fields           ! u v w p te ed t speed
  character(len=8) :: mode                           ! 'faces' or 'hessian'
  real(dp) :: eta_refine, frac_refine, eta_coarsen
  integer :: max_level, max_cells
  real(dp) :: min_vol, grade_ratio
  character(len=16) :: analytic_kind                 ! 'plane' or 'sphere'
  real(dp), dimension(3) :: analytic_center, analytic_normal
  real(dp) :: analytic_radius, analytic_width
  character(len=200) :: out_dir, state_dir
  real(dp) :: density
  integer :: nparts
  logical :: write_vtk

  namelist /amr_input/ title, indicator, restart_file, fields, mode, eta_refine, frac_refine, eta_coarsen, &
                       max_level, max_cells, min_vol, grade_ratio, &
                       analytic_kind, analytic_center, analytic_normal, analytic_radius, analytic_width, &
                       out_dir, state_dir, density, nparts, write_vtk

  ! Locals
  integer :: i,k,iu,ios,nf,off
  character(len=200) :: input_file,msg
  logical :: ok,exr
  real(dp) :: t0,t1,rng,pmin,pmax,imb
  real(dp), dimension(:), allocatable :: phi,eta,eta1,u,v,w,unew
  real(dp), dimension(:,:), allocatable :: ndir,ndir1
  integer, dimension(:), allocatable :: part
  type(amr_type) :: a
  type(amr_map_type) :: map
  type(amr_stats_type) :: stats
  type(candidate_options_type) :: opt
  type(meshgeom_type) :: g
  type(meshcheck_type) :: chk
  integer :: nCell,nFlux,nOther,nBnd,nFall
  real(dp) :: sOld,sNew

  ! Defaults
  title = 'amr'
  indicator = 'restart'
  restart_file = 'restart'
  fields = ''
  fields(1) = 'speed'
  mode = 'faces'
  eta_refine = 1.0e-2_dp
  frac_refine = 0.0_dp
  eta_coarsen = -1.0_dp
  max_level = 4
  max_cells = 100000000
  min_vol = 0.0_dp
  grade_ratio = 0.0_dp
  analytic_kind = 'plane'
  analytic_center = 0.0_dp
  analytic_normal = [ 1.0_dp, 0.0_dp, 0.0_dp ]
  analytic_radius = 0.25_dp
  analytic_width = 0.05_dp
  out_dir = 'amr_out'
  state_dir = 'amr'
  density = 1.0_dp
  nparts = 1
  write_vtk = .true.

  input_file = 'amr.nml'
  if( command_argument_count() > 0 ) call get_command_argument( 1, input_file )

  open( newunit=iu, file=trim(input_file), status='old', action='read', iostat=ios )
  if( ios /= 0 ) then
    write(*,'(a)') ' amr: cannot open the input file '//trim(input_file)
    stop
  endif
  read( iu, nml=amr_input, iostat=ios, iomsg=msg )
  if( ios /= 0 ) then
    write(*,'(a)') ' amr: error reading the namelist amr_input: '//trim(msg)
    stop
  endif
  close( iu )

  select case( trim(indicator) )
    case( 'restart', 'analytic' )
    case default
      write(*,'(a)') " amr: indicator must be 'restart' or 'analytic'"
      stop
  end select

  select case( trim(mode) )
    case( 'faces', 'hessian' )
    case default
      write(*,'(a)') " amr: mode must be 'faces' or 'hessian'"
      stop
  end select

  write(*,'(a)') ' '
  write(*,'(a)') ' Adaptive mesh refinement (refinement tree, mesh cutter, Hessian candidates)'
  write(*,'(2a)') '  case: ',trim(title)

  ! Mesh
  mesh_format = 'nativeMesh'
  call cpu_time( t0 )
  call read_mesh
  call cpu_time( t1 )
  if( nPer > 0 ) then
    write(*,'(a)') ' amr: periodic boundaries are not supported'
    stop
  endif
  write(*,'(a,i0,a,i0,a,i0,a)') '  mesh: ',numCells,' cells, ',numFaces,' faces, ',numNodes,' points'

  ! State of the adaptation
  call amr_read_state( a, trim(state_dir), ok )
  if( ok ) then
    if( a%cur%nCells /= numCells ) then
      write(*,'(a,i0,a,i0,a)') '  The mesh in polyMesh has ',numCells,' cells, the tree of ',trim(state_dir), &
                               ' gives '//' a mesh of a different size: ',a%cur%nCells
      stop
    endif
    write(*,'(a,i0,a,i0,a,i0)') '  state of the adaptation read: step ',a%nAdapt,', tree nodes ',a%tree%nNodes, &
                                ', max level ',a%tree%maxLevel
  else
    call amr_init( a )
    write(*,'(a)') '  no state of a previous adaptation, the mesh is the initial mesh'
  endif

  ! Error estimate
  opt%mode = mode
  opt%etaRefine = eta_refine
  opt%fracRefine = frac_refine
  opt%etaCoarsen = eta_coarsen
  opt%maxLevel = max_level
  opt%minVol = min_vol
  opt%maxCells = max_cells
  opt%gradeRatio = grade_ratio

  allocate( phi(numTotal), eta(numCells), ndir(3,numCells), eta1(numCells), ndir1(3,numCells) )
  allocate( u(numTotal), v(numTotal), w(numTotal) )
  eta = 0.0_dp
  ndir = 0.0_dp
  ndir(1,:) = 1.0_dp

  if( trim(indicator) == 'analytic' ) then

    call analytic_field( phi )
    call add_indicator( 'analytic' )

  else

    inquire( file=trim(restart_file), exist=exr )
    if( .not. exr ) then
      write(*,'(a)') ' amr: restart file '//trim(restart_file)//' not found'
      stop
    endif

    nf = 0
    do k=1,size(fields)
      if( len_trim(fields(k)) == 0 ) cycle
      select case( trim(fields(k)) )
        case( 'u' );  off = 1
        case( 'v' );  off = 2
        case( 'w' );  off = 3
        case( 'p' );  off = 4
        case( 'te' ); off = 5
        case( 'ed' ); off = 6
        case( 't' );  off = 7
        case( 'speed' ); off = 0
        case default
          write(*,'(a)') ' amr: unknown field '//trim(fields(k))
          stop
      end select

      if( off > 0 ) then
        call amr_restart_field( trim(restart_file), numTotal, numFaces, 0, off, phi, ok )
        if( .not. ok ) then
          write(*,'(a)') ' amr: no record of the field '//trim(fields(k))//' in the restart file'
          stop
        endif
      else
        call amr_restart_field( trim(restart_file), numTotal, numFaces, 0, 1, u, ok )
        call amr_restart_field( trim(restart_file), numTotal, numFaces, 0, 2, v, ok )
        call amr_restart_field( trim(restart_file), numTotal, numFaces, 0, 3, w, ok )
        if( .not. ok ) then
          write(*,'(a)') ' amr: no velocity records in the restart file'
          stop
        endif
        phi = sqrt( u**2 + v**2 + w**2 )
      endif

      call add_indicator( trim(fields(k)) )
      nf = nf + 1
    enddo

    if( nf == 0 ) then
      write(*,'(a)') ' amr: no field given'
      stop
    endif

  endif

  ! Adaptation
  call amr_adapt( a, eta, ndir, opt, map, stats )

  write(*,'(a)') ' '
  write(*,'(a,es10.3)') '  threshold of the error estimate for refinement: ',stats%thrRefine
  write(*,'(a,i0,a,i0,a)') '  cells selected for refinement: ',stats%nRefineSelected,', done: ',stats%nRefineDone,' '
  write(*,'(a,i0,a,i0)') '  pairs selected for coarsening: ',stats%nCoarsenSelected,', done: ',stats%nCoarsenDone
  write(*,'(a,i0)') '  cuts refused by the cutter when the mesh was generated: ',stats%nPruned
  write(*,'(a,i0,a,i0,a,i0)') '  cells: ',stats%nCellsOld,' -> ',stats%nCellsNew,', max level of the tree: ',stats%maxLevel
  write(*,'(a,f8.3,a)') '  mesh generation time: ',stats%replayTime,' s'
  write(*,'(a,i0,a,i0,a,i0)') '  new cells: same as before ',map%nCopy,', parts of old cells ',map%nProlong, &
                              ', made of old cells ',map%nRestrict

  ! Check of the new mesh
  call polymesh_geometry( a%cur, g )
  call polymesh_check( a%cur, g, chk )
  write(*,'(a,es10.3,a,es10.3,a,i0,a,i0,a,i0)') '  new mesh: closure ',chk%maxClosure,', min volume ',chk%minVol, &
        ', negative volumes ',chk%nNegVol,', bad face orientation ',chk%nBadOrient,', max points of a face ',chk%nMaxFacePts
  write(*,'(a,es22.15,a,es22.15)') '  total volume: old ',sum(vol(1:numCells)),', new ',chk%totalVol
  write(*,'(a,i0,a,f8.2,a)') '  memory of the adaptation state: ',amr_memory(a),' bytes (', &
                             real(amr_memory(a),dp)/real(a%cur%nCells,dp),' per cell)'

  ! Output
  call execute_command_line( 'mkdir -p '//trim(out_dir) )
  call polymesh_write_native( a%cur, trim(out_dir) )
  if( write_vtk ) call polymesh_write_vtk_templates( a%cur, trim(out_dir) )
  call amr_write_state( a, trim(out_dir)//'/amr' )

  if( trim(indicator) == 'restart' ) then
    call amr_map_restart( map, a%cur, trim(restart_file), trim(out_dir)//'/restart', density, nCell, nFlux, nOther, nBnd, nFall )
    write(*,'(a,i0,a,i0,a,i0,a,i0,a)') '  restart file mapped: ',nCell,' fields, ',nFlux, &
                                      ' flux, ',nBnd,' wall fields, ',nOther,' records copied'
    write(*,'(a,i0,a,i0,a)') '  faces of the flux taken from the velocity: ', &
                                nFall,' of ',a%cur%nFaces,' '

    ! Conservation check of the mapped velocity component u, the integral over the domain
    call amr_restart_field( trim(restart_file), numTotal, numFaces, 0, 1, u, ok )
    if( ok ) then
      allocate( unew(map%nNew+map%nNewB) )
      call amr_map_field( map, u, unew )
      sOld = sum( vol(1:numCells)*u(1:numCells) )
      sNew = sum( g%vol(1:map%nNew)*unew(1:map%nNew) )
      deallocate( unew )
      write(*,'(a,es22.15,a,es22.15)') '  integral of u over the domain: old ',sOld,', new ',sNew
      write(*,'(a,es10.3)') '  relative change of the integral of u: ',abs(sNew-sOld)/max(abs(sOld),1.0e-300_dp)
    endif
  endif

  if( nparts > 1 ) then
    allocate( part(a%cur%nCells) )
    call amr_partition( a, nparts, part, imb )
    open( newunit=iu, file=trim(out_dir)//'/amr/partition', status='replace' )
    do i=1,a%cur%nCells
      write(iu,'(i0)') part(i)
    enddo
    close( iu )
    write(*,'(a,i0,a,f6.3)') '  partition into ',nparts,' parts by the refinement tree, imbalance ',imb
  endif

  write(*,'(2a)') '  adapted case written to ',trim(out_dir)

contains

  subroutine add_indicator(name)
    ! Normalised Hessian based error estimate of the field phi, combined with the previous ones by the maximum.
    character(len=*), intent(in) :: name
    integer :: c

    pmin = minval( phi(1:numCells) )
    pmax = maxval( phi(1:numCells) )
    rng = pmax - pmin
    write(*,'(3a,es10.3,a,es10.3)') '  field ',name,': range ',pmin,' ... ',pmax
    if( rng <= 1.0e-30_dp ) return

    call candidates_error( a%cur, phi, opt, eta1, ndir1 )
    eta1 = eta1 / rng

    do c=1,numCells
      if( eta1(c) > eta(c) ) then
        eta(c) = eta1(c)
        ndir(:,c) = ndir1(:,c)
      endif
    enddo
  end subroutine

  subroutine analytic_field(f)
    ! Smoothed step across a plane or a sphere at the cell centres and the boundary face centres
    real(dp), dimension(numTotal), intent(out) :: f
    integer :: c,j,fc

    do c=1,numCells
      f(c) = analytic_value( xc(c), yc(c), zc(c) )
    enddo
    do j=1,numBoundaryFaces
      fc = numInnerFaces + j
      f(numCells+j) = analytic_value( xf(fc), yf(fc), zf(fc) )
    enddo
  end subroutine

  real(dp) function analytic_value(x1,y1,z1)
    real(dp), intent(in) :: x1,y1,z1
    real(dp) :: d1,nn
    nn = sqrt( sum( analytic_normal**2 ) )
    select case( trim(analytic_kind) )
      case( 'sphere' )
        d1 = sqrt( (x1-analytic_center(1))**2 + (y1-analytic_center(2))**2 + (z1-analytic_center(3))**2 ) - analytic_radius
      case default
        d1 = ( analytic_normal(1)*(x1-analytic_center(1)) + analytic_normal(2)*(y1-analytic_center(2)) &
             + analytic_normal(3)*(z1-analytic_center(3)) ) / nn
    end select
    analytic_value = tanh( d1/analytic_width )
  end function

end program
