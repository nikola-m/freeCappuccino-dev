!***********************************************************************
!
subroutine create_fields
!
!***********************************************************************
!
  use parameters
  use geometry
  use variables
  use statistics
  use temperature, only: calct
  use energy_equation, only: calcen
  use concentration, only: calccon
  use sparse_matrix, only: nnz,h,rU,rV,rW
  use linear_solvers, only: res,reso,pk,zk,d,uk,vk 
  use mhd

  implicit none 
!
!***********************************************************************
!
  integer :: ierr 

  ! Velocity components
  allocate(u(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: u" 

  allocate(v(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: v" 

  allocate(w(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: w" 

  ! Past time level (n-1) velocity components
  allocate(uo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: uo"

  allocate(vo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: vo" 

  allocate(wo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: wo" 

  ! Level n-2 past time velocity components
  if( bdf2 .or. bdf3 ) then

  allocate(uoo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: uoo" 

  allocate(voo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: voo"

  allocate(woo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: woo" 

  endif
 
   ! Level n-3 past time velocity components for BDF3 time-stepping
  if( bdf3 ) then

    allocate(uooo(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: uooo" 

    allocate(vooo(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: vooo"

    allocate(wooo(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: wooo" 

  endif

  ! Gradient vectors for three velocity components
  allocate(dUdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dUdxi"

  allocate(dVdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dVdxi"

  allocate(dWdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dWdxi"

   
  ! Averaged fields of velocity components
  if (ltransient) then
    allocate(u_aver(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: u_aver" 

    allocate(v_aver(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: v_aver" 

    allocate(w_aver(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: w_aver" 
  endif



  ! Pressure and pressure correction
  allocate(p(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: p" 

  allocate(pp(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: pp"
 
  allocate(dPdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dPdxi"
  p = 0.0_dp; pp = 0.0_dp; dPdxi = 0.0_dp   ! boundary values are read before the first bpres
  
  if ( piso .or. CN ) then
    allocate(po(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: po" 
  endif

  ! if ( piso ) then
    
  !   if ( bdf2 .or. bdf3 ) then
  !   allocate(poo(numTotal),stat=ierr) 
  !   if(ierr /= 0)write(*,*)"allocation error: poo" 
  !   endif

  !   if (bdf3 ) then
  !     allocate(pooo(numTotal),stat=ierr) 
  !     if(ierr /= 0)write(*,*)"allocation error: poo" 
  !   endif

  ! endif 


  ! Turbulent K.E. and dissipation or any other turbulent scalar taking its place
  allocate(te(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: te" 

  allocate(ed(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: ed" 

  allocate(teo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: teo"

  allocate(edo(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: edo" 

  if( bdf2 ) then
    allocate(teoo(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: teoo" 

    allocate(edoo(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: edoo" 
  endif

  allocate(dTEdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dTEdxi"

  allocate(dEDdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dEDdxi"

  if (ltransient) then
    allocate(te_aver(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: te_aver" 
  endif

  ! Effective viscosity  
  allocate(vis(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: vis" 


  ! Temperature
  if( calcT .or. calcEn .or. compressible) then

    allocate(T(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: t"

    allocate(dTdxi(3,numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: dTdxi"

    allocate(To(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: to"

    if( bdf2 ) then
      allocate(Too(numTotal),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: too" 
    endif

    if (ltransient) then
      allocate(t_aver(numTotal),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: t_aver" 
    endif

  endif


  ! Energy
  if( calcEn ) then

    allocate(En(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: t"

    allocate(dEndxi(3,numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: dTdxi"

    allocate(Eno(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: to"

    if( bdf2 ) then
      allocate(Enoo(numTotal),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: too" 
    endif

    ! if (ltransient) then
    !   allocate(En_aver(numTotal),stat=ierr) 
    !     if(ierr /= 0)write(*,*)"allocation error: t_aver" 
    ! endif

  endif


  ! Concentration
  if( calcCon ) then

    allocate(con(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: con"

    allocate(cono(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: cono"

    if( bdf2 ) then
      allocate(conoo(numTotal),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: conoo" 
    endif

    allocate(dCondxi(3,numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: dCondxi"

  endif


  ! Turbulent heat fluxes

  if( lturb .and. (calcEn.or.calct) ) then

    allocate(utt(numTotal),stat=ierr)
      if(ierr /= 0)write(*,*)"allocation error: utt" 

    allocate(vtt(numTotal),stat=ierr)
      if(ierr /= 0)write(*,*)"allocation error: vtt" 

    allocate(wtt(numTotal),stat=ierr)
      if(ierr /= 0)write(*,*)"allocation error: wtt"

      if (ltransient) then

        allocate(ut_aver(numCells),stat=ierr) 
          if(ierr /= 0)write(*,*)"allocation error: ut_aver" 

        allocate(vt_aver(numCells),stat=ierr) 
          if(ierr /= 0)write(*,*)"allocation error: vt_aver" 

        allocate(wt_aver(numCells),stat=ierr) 
          if(ierr /= 0)write(*,*)"allocation error: wt_aver"

      endif

  endif

  ! Density
  allocate(den(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: den" 

  if (compressible) then
    allocate(deno(numTotal),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: den" 
  endif
    

  ! Mass flows trough cell faces
  allocate(flmass(numFaces),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: flmass" 
  flmass = 0.0_dp   ! periodic faces are read before their first assembly

  if (piso) then

    allocate(flmasso(numFaces),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: flmasso" 

    if ( bdf2 .or. bdf3 ) then      
    allocate(flmassoo(numFaces),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: flmassoo" 
    endif

    if ( bdf3 ) then
      allocate(flmassooo(numFaces),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: flmassooo"
    endif

  endif

  allocate( visw(nwal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: visw"
  allocate( ypl(nwal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: ypl"
  allocate( tau(nwal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: tau"

  ! Turbulence production
  allocate(gen(numCells),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: gen"  

  allocate(magStrain(numCells),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: magStrain" 

  allocate(Vorticity(numCells),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: Vorticity" 


  ! Reynolds stresses
  if(lturb) then

    allocate(uu(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: uu" 

    allocate(uv(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: uv" 

    allocate(uw(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: uw" 

    allocate(vv(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: vv" 

    allocate(vw(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: vw" 

    allocate(ww(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: ww" 

    if(ltransient) then

      allocate(uu_aver(numCells),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: uu_aver" 

      allocate(vv_aver(numCells),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: vv_aver"

      allocate(ww_aver(numCells),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: ww_aver" 

      allocate(uv_aver(numCells),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: uv_aver" 

      allocate(uw_aver(numCells),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: uw_aver" 

      allocate(vw_aver(numCells),stat=ierr) 
        if(ierr /= 0)write(*,*)"allocation error: vw_aver" 

      u_aver = 0.0_dp; v_aver = 0.0_dp; w_aver = 0.0_dp
      uu_aver = 0.0_dp; vv_aver = 0.0_dp; ww_aver = 0.0_dp
      uv_aver = 0.0_dp; uw_aver = 0.0_dp; vw_aver = 0.0_dp

    endif

    ! Reynolds stress anisotropy for EARSM models
    if (lasm) then
      allocate( aij(6,numCells), stat=ierr )
      if(ierr /= 0)write(*,*)"allocation error: aij" 
      aij = 0.0_dp
    endif

  endif 


  ! Coefficient arrays for PISO 
  if( piso ) then

    allocate(h(nnz),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: h" 
      
    allocate(rU(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: rU" 

    allocate(rV(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: rV" 

    allocate(rW(numCells),stat=ierr) 
      if(ierr /= 0)write(*,*)"allocation error: rW" 

  endif

  if ( calcEpot ) then

  allocate(BMAGX(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: bmagx" 
  allocate(BMAGY(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: bmagy"
  allocate(BMAGZ(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: bmagz"

  allocate(CURIX(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: curix"
  allocate(CURIY(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: curiy"
  allocate(CURIZ(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: curiz"

  allocate(FLORX(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: florx"
  allocate(FLORY(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: flory"
  allocate(FLORZ(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: florz"  

  allocate(EPOT(numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: epot"   
  allocate(dEpotdxi(3,numTotal),stat=ierr) 
    if(ierr /= 0)write(*,*)"allocation error: dEpotdxi"       

  endif 

  ! allocate( phimax( numCells ), stat=ierr) 
  !   if(ierr /= 0)write(*,*)"allocation error: phimax" 

  ! allocate( phimin( numCells ), stat=ierr) 
  !   if(ierr /= 0)write(*,*)"allocation error: phimin" 

  ! Allocating arrays for linear solvers
  ! pk, zk, uk, vk are multiplied by the matrix, which has halo columns in a parallel run: they have numTotal elements
  allocate( res(numCells), reso(numCells), pk(numTotal), uk(numTotal), zk(numTotal), vk(numTotal), d(numCells), stat=ierr)
    if(ierr /= 0)write(*,*)"allocation error: arrays for linear solvers" 

end subroutine
