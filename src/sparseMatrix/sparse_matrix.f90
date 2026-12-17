module sparse_matrix
!
! Module defining CSR (Compressed Sparse Row) sparse matrix data type.
!
  use types
  use geometry, only: numCells,numTotal,numInnerFaces,numBoundaryFaces,owner,neighbour,numPeriodic,numBoundaries,bctype, &
                      nfaces,startFace,startFaceTwin,iBndValueStart
  use utils, only: csr_to_k, find_index_position, find_main_diag_element_positions, i4vec2_sort_a, i4vec_print, i4vec_print2

  ! Matrix in sparse format CSR(ia,ja,a) and COO(iacoo,ja,a)
  integer :: nnz                                ! No. of nonzeros in sparse system matrix.
  integer, dimension(:), allocatable :: ia      ! Positions where is the start of the next row in matrix 'a'; size[1:ncell+1] CSR format.
  integer, dimension(:), allocatable :: iacoo   ! Rows - coordinate format [1:nnz].
  integer, dimension(:), allocatable :: ja      ! Columns [1:nnz].
  integer, dimension(:), allocatable :: diag    ! Position of diagonal elements [1:ncell].
  real(dp), dimension(:), allocatable :: a      ! Coefficient matrix [1:nnz].

  integer, dimension(:), allocatable :: icell_jcell_csr_index !(i,j) matrix element transfered to a position in an array of length (1:nnz)
  integer, dimension(:), allocatable :: jcell_icell_csr_index !(j,i) matrix element transfered to a position in an array of length (1:nnz)

  ! Parallel run (domain decomposition): the face of a 'process' patch couples the owner cell with the halo cell, which is
  ! column numCells+k of the matrix (the boundary slot of the face, i.e. the position of the halo value in field arrays of
  ! length numTotal). These matrix elements are the last in every row. kpro(iface-numInnerFaces) is the position of the
  ! element of a process face in the array 'a' (0 for the other boundary faces); numProcFaces is their number.
  ! Linear solvers exchange the halo values of the vector before multiplication with the matrix.
  integer :: numProcFaces = 0
  integer, dimension(:), allocatable :: kpro

  ! Coefficients resulting form fvm discretization:
  ! real(dp), dimension(:), allocatable :: res           ! Residual vector for linear solvers
  real(dp), dimension(:), allocatable :: spu,spv,sp    ! Source terms for the left hand side
  real(dp), dimension(:), allocatable :: su, sv, sw    ! Source terms for the left hand side of equation
  real(dp), dimension(:), allocatable :: apu, apv, apw ! Reciprocal values of diagonal coefficients

  real(dp), dimension(:), allocatable :: h,rU,rV,rW ! Arrays used in piso algorithm.
  
  !
  ! The CSR matrix derived type
  !
  type csrMatrix
    integer, dimension(:), allocatable :: ia
    integer, dimension(:), allocatable :: ja
    integer, dimension(:), allocatable :: diag   
    real(dp), dimension(:), allocatable :: a
  end type


public

contains

!
! > Create new CSR matrix object for given nnz, numCells, ia and ja data arrays.
!
function new_csrMatrix( ) result(csr)
  implicit none
  integer :: i
  type(csrMatrix) :: csr
  

  ! Option 1.

  allocate(csr%ia ( numCells+1 ))
  allocate(csr%ja ( nnz ))
  allocate(csr%diag ( numCells ))
  allocate(csr%a ( nnz ))

  do i=1,numCells+1
    csr % ia(i) = ia(i)
  enddo

  do i=1,numCells
    csr % diag(i) = diag(i)
  enddo
  
  do i=1,nnz
    csr % ja(i) = ja(i)
  enddo

  !
  ! Option 2. Instead of all this above - allocate on asignement
  !
  ! csr % ia = ia
  ! csr % diag = diag
  ! csr % ja = ja
  ! csr % a  = a
  

end function

!
! > Create new CSR matrix object for given mesh data.
!

subroutine create_CSR_matrix( quiet )
!
! Define sparsity pattern according to given mesh connectivity data,
! and allocate arays representing system matrix in CSR format.
!
! It can be called again when the connectivity of the cells changes (the faces of a sliding AMI interface): the arrays that depend
! on the pattern are then reallocated, the arrays of the sources and the inverse diagonal (numCells) are kept.
! quiet: no report in the monitor file.
!

  implicit none

  logical, intent(in), optional :: quiet
  logical :: talk
  
  integer :: i
  integer :: icell,ijp,ijn
  integer :: istart, iend
  integer :: k,ib,iPer,iface

  talk = .true.
  if( present(quiet) ) talk = .not. quiet

  ! Pattern of the previous call, if any.
  if( allocated(ja) ) deallocate( ja )
  if( allocated(diag) ) deallocate( diag )
  if( allocated(ia) ) deallocate( ia )
  if( allocated(a) ) deallocate( a )
  if( allocated(icell_jcell_csr_index) ) deallocate( icell_jcell_csr_index )
  if( allocated(jcell_icell_csr_index) ) deallocate( jcell_icell_csr_index )


  ! Number of non-zero elements in sparse matrix: nnz
  ! We brake it down like this:
  ! If we have cell P and cell N as its neighbour, we will have:
  ! In Pth row, matrix elements: PP, PN 
  ! In Nth row, matrix elements: NP, NN
  ! So finding one inner face (or periodic boundary face, since we treat them as inner faces)
  ! we will have two off-diagonal elements, therefore 2*numInnerFaces (2*numPeriodic).
  ! That was about off diagonal elements, we will also need elements on the main diagonal
  ! of the matrix, and we have numCells of them, since there is numCells linear equations
  ! in a system on numCells unknowns. Nikola
  nnz = 2*(numInnerFaces+numPeriodic) + numCells

  ! Faces of the 'process' patches: one element in the row of the owner cell, in the column of the halo cell.
  numProcFaces = 0
  do ib=1,numBoundaries
    if ( bctype(ib) == 'process' ) numProcFaces = numProcFaces + nfaces(ib)
  enddo
  nnz = nnz + numProcFaces

  if( talk ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a,i0)' ) '  Number of nonzero coefficients in sparse matrix, nnz = ', nnz
  endif

  allocate ( iacoo(nnz) ) 
  allocate ( ja(nnz) )

  if( talk ) then
    write ( *, '(a)' ) ' '
    write ( *, '(a,i0)' ) '  Creating CSR matrix sparsity pattern based on mesh data.'
  endif

!
!  > Populate sparsity arrays for CSR format
!

  ! This will be postions of diagonal elements, but later we'll sort ia,ja.
  do icell = 1,numCells
    iacoo(icell) = icell
       ja(icell) = icell
  enddo

  do i = 1,numInnerFaces
    iacoo(numCells+i) = owner(i)
       ja(numCells+i) = neighbour(i) 
  enddo

  do i = 1,numInnerFaces
    iacoo(numCells+numInnerFaces+i) = neighbour(i) 
       ja(numCells+numInnerFaces+i) = owner(i)
  enddo

  ! Matrix elements resulting from connecting cells of the periodic boundaries
  
  iPer = 0 ! counts every instance of finding periodic boundary
  k = numCells+2*numInnerFaces ! start counting from this number, see why few lines above, wehere ia,ja are populated.

  do ib=1,numBoundaries

    if (  bctype(ib) == 'periodic' ) then

      iPer = iPer + 1 ! found one pair of periodic boundaries, increase counter by one

      ! Loop trough faces
      do i=1,nfaces(ib)

        ijp = owner( startFace(ib) + i )
        ijn = owner( startFaceTwin(iPer) + i )

        k = k + 1 ! next
        iacoo(k) = ijp
           ja(k) = ijn

        k = k + 1
        iacoo(k) = ijn
           ja(k) = ijp


      enddo

    endif

  enddo
  ! Matrix elements resulting from faces on process boundaries: (owner cell, halo cell)

  do ib=1,numBoundaries
    if ( bctype(ib) == 'process' ) then
      do i=1,nfaces(ib)
        k = k + 1
        iacoo(k) = owner( startFace(ib) + i )
           ja(k) = iBndValueStart(ib) + i
      enddo
    endif
  enddo
!
!  > Lexically sort the ia, ja values.
!
  call i4vec2_sort_a ( nnz, iacoo, ja )

  ! call i4vec_print2 ( 10, iacoo, ja, '  First 10 lines of Sorted IA and JA arrays:' )


!
! > Find positions of diagonal elements in COO matrix format
!
 allocate ( diag(numCells) )

 call find_main_diag_element_positions ( iacoo, ja, nnz, diag, numCells )

 ! call i4vec_print ( 10, diag, '  First 20 lines of Diagonal adjacency vector:' )


!
! > Find positions of row starting matrix elements in COO format and put these positions in 'ia' array.
!
 allocate ( ia(numCells+1) )

 istart = 1
 iend = 1
 do icell = 1,numCells
   call find_index_position( icell, istart, iend, iacoo, nnz, ia(icell) )
   istart = ia(icell)+1
   iend = nnz
 enddo
 ia(numCells+1) = nnz+1 ! poslednji element

 ! call i4vec_print ( 10, ia, '  First 10 lines of ia vector:' )


!
! > We do not need row indices - information on rows is in ia (CSR format).
!
  deallocate ( iacoo )

!
! > Allocate array for sparse matrix element values (matrix is in CSR format).
!
  allocate( a(nnz) )
  a = 0.0_dp   ! Must not be left uninitialized: row sums with the diagonal subtracted are used in assembly.

  ! The arrays below do not depend on the pattern: they are allocated in the first call only.
  if( .not. allocated(su) ) then

!
! > Source vectors
!
  allocate( su(numCells) ) 
  allocate( sv(numCells) )  
  allocate( sw(numCells)) 

! > Sources moved to LHS, i.e. to main diagonal.
!
  allocate( spu(numCells) )  
  allocate( spv(numCells) ) 
  allocate( sp(numCells) ) 

!
! > Residual vector
! 
  ! allocate(res(numCells) ) 

!
! > The inverses of main diagonal elements for u,v and w momentum equations.
!
  allocate(apu(numTotal) )   ! numTotal: halo slots hold the values of the neighbouring cells across process boundaries
  allocate(apv(numTotal) ) 
  allocate(apw(numTotal) )

  endif

  ! The array of the piso algorithm that has the size of the matrix is reallocated.
  if( allocated(h) ) then
    deallocate( h )
    allocate( h(nnz) )
    h = 0.0_dp
  endif

!
! > Allocate array storing positions in the array for sparse matrix elements where specific cell pair coefs are stored.
!
  allocate( icell_jcell_csr_index( numInnerFaces+numPeriodic ) )
  allocate( jcell_icell_csr_index( numInnerFaces+numPeriodic ) )
  
!
! >Position arrays of matrix elements stored in CSR format
!
  do i=1,numInnerFaces                                                       
    ijp = owner(i)
    ijn = neighbour(i)

    ! Index of the (icell,jcell) matrix element:
    icell_jcell_csr_index(i) = csr_to_k( ijp, ijn, ia, ja ) 

    ! Index of the (jcell,icell) matrix element:
    jcell_icell_csr_index(i) = csr_to_k( ijn, ijp, ia, ja ) 
  enddo

  ! Positions of the elements of the process faces
  if( allocated(kpro) ) deallocate( kpro )
  allocate( kpro(numBoundaryFaces) )
  kpro = 0
  do ib=1,numBoundaries
    if ( bctype(ib) == 'process' ) then
      do i=1,nfaces(ib)
        iface = startFace(ib) + i
        kpro(iface-numInnerFaces) = csr_to_k( owner(iface), iBndValueStart(ib)+i, ia, ja )
      enddo
    endif
  enddo

  ! Matrix elements resulting from connecting cells of the periodic boundaries

  iPer = 0 ! counts every instance of finding periodic boundary

  k = numInnerFaces ! counter for arrays filled below

  do ib=1,numBoundaries

    if (  bctype(ib) == 'periodic' ) then

      iPer = iPer + 1

      ! Faces trough periodic boundaries
      do i=1,nfaces(ib)

        ijp = owner( startFace(ib) + i )
        ijn = owner( startFaceTwin(iPer) + i )

        k = k + 1 ! next

        ! Index of the (icell,jcell) matrix element:
        icell_jcell_csr_index(k) = csr_to_k( ijp, ijn, ia, ja ) 

        ! Index of the (jcell,icell) matrix element:
        jcell_icell_csr_index(k) = csr_to_k( ijn, ijp, ia, ja ) 


      enddo

    endif

  enddo


end subroutine


end module sparse_matrix