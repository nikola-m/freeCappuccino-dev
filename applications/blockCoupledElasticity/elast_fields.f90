module elast_fields
!
! Purpose:
!   Fields, matrix storage and boundary condition tables of the block-coupled elasticity solver.
!
! Description:
!   u(1:3,1:numTotal)     displacement [m]: positions 1..numCells hold cell-centre values, positions numCells+1..numTotal
!                         hold boundary-face-centre values (unknowns of the system, Eq. 24 of the paper).
!   mu_c, lam_c           Lame coefficients per cell [Pa].
!   grad_u(i,j,c)         displacement gradient d u_i / d x_j at cell centres.
!   sigma(1:6,c)          Cauchy stress at cell centres, VTK order [xx, yy, zz, xy, yz, xz].
!   Amat(3,3,nnz)         block matrix in the block CSR pattern of elast_stencil, Amat(i,j,k) is the (i,j) entry of block k.
!   rhs(3,numTotal)       right-hand side.
!   bckind, bcvalue,      boundary condition kind (bc_displacement, ...), value and linear-field flag of every patch of
!   bclinear              polyMesh/boundary; bcface(k) is the patch of the k-th boundary face (iface = numInnerFaces + k).
!
use types
use geometry
use elast_parameters
use elast_stencil, only: nnz

implicit none

real(dp), dimension(:,:),   allocatable :: u
real(dp), dimension(:),     allocatable :: mu_c, lam_c
real(dp), dimension(:,:,:), allocatable :: grad_u
real(dp), dimension(:,:),   allocatable :: sigma
real(dp), dimension(:),     allocatable :: vonMises

real(dp), dimension(:,:,:), allocatable :: Amat
real(dp), dimension(:,:),   allocatable :: rhs

integer,  dimension(:),   allocatable :: bckind
real(dp), dimension(:,:), allocatable :: bcvalue
logical,  dimension(:),   allocatable :: bclinear
integer,  dimension(:),   allocatable :: bcface

contains


subroutine allocate_elast_fields
!
! Purpose:
!   Allocates fields and the block matrix (the stencil, nnz, must exist) and sets the Lame coefficients.
!
  implicit none

  integer :: ic
  real(dp) :: mu, lam

  allocate( u(3,numTotal), source=0.0_dp )
  allocate( mu_c(numCells), lam_c(numCells) )
  allocate( grad_u(3,3,numCells), source=0.0_dp )
  allocate( sigma(6,numCells), source=0.0_dp )
  allocate( vonMises(numCells), source=0.0_dp )

  allocate( Amat(3,3,nnz), source=0.0_dp )
  allocate( rhs(3,numTotal), source=0.0_dp )

  call lame_coefficients( E_young, nu_poisson, mu, lam )
  do ic = 1, numCells
    mu_c(ic)  = mu
    lam_c(ic) = lam
  enddo

  write(*,'(a)') ' '
  write(*,'(a,es12.5,a,f7.4,a,l1)') '  Material: E = ', E_young, ' Pa, nu = ', nu_poisson, ', plane stress = ', plane_stress
  write(*,'(a,es12.5,a,es12.5,a)')  '            mu = ', mu, ' Pa, lambda = ', lam, ' Pa'

end subroutine


subroutine setup_boundary_conditions
!
! Purpose:
!   Matches the patches of the namelist (bc_patch) with those of polyMesh/boundary (bcname) and fills bckind, bcvalue,
!   bclinear and bcface. Unlisted patches of type 'empty' or 'symmetry' become 'symmetry' (2-D meshes), all others 'free'.
!
  implicit none

  integer :: ib, k, i, iface
  logical :: found(nbcmax)
  character(len=14) :: kindname

  allocate( bckind(numBoundaries), bcvalue(3,numBoundaries), bclinear(numBoundaries) )
  allocate( bcface(numBoundaryFaces) )

  bcvalue  = 0.0_dp
  bclinear = .false.
  found    = .false.

  do ib = 1, numBoundaries

    ! default
    if ( bctype(ib) == 'empty' .or. bctype(ib) == 'symmetry' ) then
      bckind(ib) = bc_symmetry
    elseif ( bctype(ib) == 'periodic' ) then
      write(*,'(a)') '  elasticity: periodic patches are not supported.'
      stop
    else
      bckind(ib) = bc_free
    endif

    ! the namelist
    do k = 1, nbcmax
      if ( len_trim(bc_patch(k)) == 0 ) cycle
      if ( trim(bc_patch(k)) /= trim(bcname(ib)) ) cycle
      found(k) = .true.
      select case ( trim(bc_type(k)) )
        case ( 'displacement' )
          bckind(ib) = bc_displacement
        case ( 'traction' )
          bckind(ib) = bc_traction
        case ( 'pressure' )
          bckind(ib) = bc_pressure
        case ( 'symmetry', 'empty' )
          bckind(ib) = bc_symmetry
        case ( 'free' )
          bckind(ib) = bc_free
        case default
          write(*,'(a)') "  elasticity: unknown bc_type '"//trim(bc_type(k))//"' for patch '"//trim(bc_patch(k))//"'"
          stop
      end select
      bcvalue(:,ib) = bc_value(:,k)
      bclinear(ib)  = bc_linear(k)
    enddo

    do i = 1, nfaces(ib)
      iface = startFace(ib) + i
      bcface(iface-numInnerFaces) = ib
    enddo

  enddo

  do k = 1, nbcmax
    if ( len_trim(bc_patch(k)) > 0 .and. .not. found(k) ) then
      write(*,'(a)') "  elasticity: patch '"//trim(bc_patch(k))//"' of the namelist is not in polyMesh/boundary."
      stop
    endif
  enddo

  write(*,'(a)') '  Boundary conditions (patch, kind, faces):'
  do ib = 1, numBoundaries
    select case ( bckind(ib) )
      case ( bc_displacement ); kindname = 'displacement'
      case ( bc_traction );     kindname = 'traction'
      case ( bc_pressure );     kindname = 'pressure'
      case ( bc_symmetry );     kindname = 'symmetry'
      case default;             kindname = 'free'
    end select
    if ( bclinear(ib) ) then
      write(*,'(4x,a30,1x,a14,i8,a)') bcname(ib), kindname, nfaces(ib), '   (linear field)'
    else
      write(*,'(4x,a30,1x,a14,i8)') bcname(ib), kindname, nfaces(ib)
    endif
  enddo
  write(*,'(a)') ' '

end subroutine

end module elast_fields
