module k_omega_earsm_wj
!
! Implementation of k-omega Shear Stress Transport (SST) two equation turbulence model.
!
! REFERENCES:
!     * https://turbmodels.larc.nasa.gov/easmko.html
!     * Hellsten, A., "New Advanced k-omega Turbulence Model for High-Lift Aerodynamics," 
!       AIAA Journal, Vol. 43, No. 9, 2005, pp. 1857-1869, https://doi.org/10.2514/1.13754.
!     * Wallin, S. and Johansson, A. V., "An Explicit Algebraic Reynolds Stress Model for 
!       Incompressible and Compressible Turbulent Flows," J. Fluid Mechanics, Vol. 403, 2000, pp. 89-132, 
!       https://doi.org/10.1017/S0022112099007004.
!     * V. Hamalainen, Implementing an Explicit Algebraic Reynolds Stress Model 
!       Into The Three-Dimensional FINFLO Flow Solver, Report B-52, Espoo, 2001, Finland.
!    
!
!======================================================================
!     Adopting:
!     A subroutine to calculate the extra anisotropy components and
!     the effective eddy-viscosity coefficient used with the EARSM.
!     Date:      Author:     Affiliation:
!     23.11.2001 Ville H. /  Laboratory of Aerodynamics, Espoo, Finland 
!     13.12.2011 Nikola M. / Laboratory for Thermal Engineering and Energy,
!                            Institute of Nuclear Sciences "Vinca", Belgrade, Serbia  
!
!     There are two versions here: the original Wallin-Johansson and Menter et. al 2009
!======================================================================
  use types
  use parameters
  use geometry
  use variables
  use gradients
  use TurbModelData, only: TurbModel
  use k_omega_SST, only: sstc, sst_blending, sst_solve
  use turb_wall, only: wall_update, WALL_AUTOMATIC

  implicit none

  logical :: LowRe = .false. ! Has to be set in calling routine or in main program.
  logical :: EARSM_WJ = .true.
  logical :: EARSM_M = .false.


! Often used numbers
  real(dp), parameter :: P3= 1.0_dp/3.0_dp   ! One third (was single precision 1./3.)
  real(dp), parameter :: P6= 0.5_dp*P3  ! One sixth
  real(dp), parameter :: TT= 2.0_dp*P3  ! Two thirds

! Model coefficient and its variants
  real(dp), parameter :: C1E = 1.8_dp
  real(dp), parameter :: C1P = 1.8_dp  ! 9.0*(C1E - 1.0)/4.0 ! C1_prime
  real(dp), parameter :: C1P3 = 0.6_dp ! C1P*P3
  real(dp), parameter :: C1PSQ = 3.24_dp ! C1P**2
  real(dp), parameter :: CT = 6.0_dp

  real(dp), parameter :: BETTAST=0.09_dp   
  real(dp), parameter :: A1=0.31_dp

  ! Turbulence coefficients (a bit different for EARSM_M and EARSM_WJ) are set in 'sstc' of k_omega_SST.

!  SST-1994 coefficients:
!  ALPHA1=(BETAI1/BETTAST)-CAPPA**2/(SQRT(BETTAST)*SIGMAOM1)
!  ALPHA2=(BETAI2/BETTAST)-CAPPA**2/(SQRT(BETTAST)*SIGMAOM2)
!
!  SST-2003 coefficients: The first is higher than the original constant
!  definition by approximately 0.43%, and the second is lower by less than 0.08%. 
!  ALPHA1=5./9.0_dp; ALPHA2=0.44_dp
!

  real(dp), parameter :: C3 = 1.44_dp

  ! Derived constants
  real(dp), parameter :: CMU25 = sqrt(sqrt(BETTAST))
  real(dp), parameter :: CMU75 = cmu25**3

  ! real(dp) :: TEIN ! Used on We would neeed to define it from the inlet boundary data for TKE.

  real(dp), dimension(:), allocatable :: cmueff ! Effective Cmu coefficient

  private 

  public :: EARSM_M, EARSM_WJ, LowRe
  public :: modify_viscosity_k_omega_earsm_wj
  public :: modify_viscosity_inlet_k_omega_earsm_wj

contains



subroutine modify_viscosity_k_omega_earsm_wj
!
! Main module routine to solve turbulence model equations and update effective viscosity.
! The k and omega equations are those of k_omega_SST with the coefficients below and the production with the algebraic stress.
!

  implicit none

  if(.not.allocated(cmueff)) then
    allocate( cmueff(numCells) )
    cmueff = 0.09_dp
    write(*,"(a)") "  **Allocated cmueff for k-omega-EARSM."
  endif

  ! Turbulence model constants
  IF (EARSM_M) THEN
      sstc%sigmk1  = 0.856_dp
      sstc%sigmk2  = 1.1_dp
      sstc%sigmom1 = 0.5_dp
      sstc%sigmom2 = 0.856_dp
      sstc%betai1  = 0.075_dp
      sstc%betai2  = 0.0828_dp
      sstc%alpha1  = (sstc%betai1/BETTAST)-CAPPA**2/(SQRT(BETTAST)*sstc%sigmom1)
      sstc%alpha2  = (sstc%betai2/BETTAST)-CAPPA**2/(SQRT(BETTAST)*sstc%sigmom2)
      sstc%wj_crossdiff = .false.
  ELSE ! EARSM_WJ
      sstc%sigmk1  = 1.1_dp
      sstc%sigmk2  = 1.1_dp
      sstc%sigmom1 = 0.53_dp
      sstc%sigmom2 = 1.0_dp
      sstc%betai1  = 0.0747_dp
      sstc%betai2  = 0.0828_dp
      sstc%alpha1  = 0.518_dp
      sstc%alpha2  = 0.44_dp
      sstc%wj_crossdiff = .true.
  END IF

  call sst_blending ! F1 first, then k and omega
  call earsm_production
  call sst_solve
  call modify_mu_eff

end subroutine


subroutine earsm_production
!
! Production P_k = T_ij dU_i/dx_j with the FULL modelled stress. The momentum equations get
!   T_ij = 2 mu_t S_ij - 2/3 rho k delta_ij - rho k a_ij^ex      (aij, see asm_stress_terms; lasm = .true.)
! hence P_k = mu_t*S^2 - rho k a_ij^ex S_ij  (a_ij^ex from the previous call of modify_mu_eff), limited by 10 beta* rho k omega.
! The eddy-viscosity part alone is not the production of this model; compare the contraction of the stresses and
! 'P = tau_ij du_i/dx_j' on the NASA TMR EARSM-ko page.
!
  implicit none
  integer :: inp
  real(dp) :: dudx,dudy,dudz,dvdx,dvdy,dvdz,dwdx,dwdy,dwdz

  do inp=1,numCells

    dudx = dudxi(1,inp)
    dudy = dudxi(2,inp)
    dudz = dudxi(3,inp)
    dvdx = dvdxi(1,inp)
    dvdy = dvdxi(2,inp)
    dvdz = dvdxi(3,inp)
    dwdx = dwdxi(1,inp)
    dwdy = dwdxi(2,inp)
    dwdz = dwdxi(3,inp)

    gen(inp) = abs(vis(inp)-viscos)*magStrain(inp)*magStrain(inp)                                 &
             - den(inp)*te(inp)*( aij(1,inp)*dudx + aij(4,inp)*dvdy + aij(6,inp)*dwdz            &
                                 + aij(2,inp)*(dudy+dvdx) + aij(3,inp)*(dudz+dwdx)               &
                                 + aij(5,inp)*(dvdz+dwdy) )

    ! Production limiter
    gen(inp) = min( gen(inp), 0.9_dp*den(inp)*te(inp)*ed(inp) )

  enddo

end subroutine



!***********************************************************************
!
subroutine modify_mu_eff
!
!***********************************************************************
!
! Update turbulent and effective viscosity.
!
!***********************************************************************
  use types
  use parameters
  use geometry
  use variables
  implicit none

  integer :: i,inp
  integer :: ib,iface,ijp,ijb,iwall
  real(dp) :: visold,urf
  real(dp) :: nxf,nyf,nzf,are
  real(dp) :: Vnp,Vtp,xtp,ytp,ztp
  real(dp) :: Utau,viscw
  real(dp) :: Utauvis,Utaulog,Upl
  ! real(dp) :: fimax,fimin

  REAL(DP) :: DUDX,DUDY,DUDZ,DVDX,DVDY,DVDZ,DWDX,DWDY,DWDZ
  REAL(DP) :: TSTUR,TSVIS,TTS,HTTS                     ! Turbulence timescale related
  REAL(DP) :: S11,S12,S13,S22,S23,S33,S21,S32,W12,W13,W23 ! Components of strain and vorticity tensors
  REAL(DP) :: S11SQ,S22SQ,S33SQ,S12SQ,S13SQ,S23SQ         ! Strain rate tensor components squared
  REAL(DP) :: W12SQ,W13SQ,W23SQ                           ! Vorticity tensor components squared
  REAL(DP) :: SII,WII,WIIP3,SWWIV,SWWIVTT,SSWWV
  REAL(DP) :: TERM3C11,TERM3C12,TERM3C13,TERM3C22,TERM3C23
  REAL(DP) :: TERM4C11,TERM4C12,TERM4C13,TERM4C22,TERM4C23
  REAL(DP) :: TERM6C11,TERM6C12,TERM6C13,TERM6C22,TERM6C23
  REAL(DP) :: TERM9C11,TERM9C12,TERM9C13,TERM9C22,TERM9C23
  REAL(DP) :: P1,P2,SQP2,PM,PMP,SQPM,FACOS,FNC,DE,FII1,FII2,FN,FNSQ,Q,PQ,PQ1,Q1
  REAL(DP) :: BETA1,BETA3,BETA4,BETA6,BETA9
  ! REAL(DP) :: TERMLR,TERMLR11,TERMLR12,TERMLR13,TERMLR22,TERMLR23
  ! REAL(DP) :: beta1eq


!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%% Start of legacy code for Explicit Algebraic Reynolds Stress model %%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

      DO INP=1,numCells

!=====Velocity Gradient Tensor Invariants Computation=============================

!     Turbulence Timescale
      TSTUR = 1./(BETTAST*ED(INP))                         
      TSVIS = CT*SQRT( VISCOS /( DEN(INP)*BETTAST*ED(INP)*TE(INP) )  )
      TTS = MAX(TSTUR,TSVIS) ! Limiter for turbulence time-scale

!     Half of the time scale
      HTTS = 0.5*TTS

!     Velocity Gradients:
      dudx = dudxi(1,inp)
      dudy = dudxi(2,inp)
      dudz = dudxi(3,inp)

      dvdx = dvdxi(1,inp)
      dvdy = dvdxi(2,inp)
      dvdz = dvdxi(3,inp)

      dwdx = dwdxi(1,inp)
      dwdy = dwdxi(2,inp)
      dwdz = dwdxi(3,inp)


!.....FIND SCALAR INVARIANT OF THE STRAIN RATE AND VORTICITY TENSOR

!     Strain-rate and vorticity tensor components
      S11=TTS*dUdx
      S22=TTS*dVdy
      S33=TTS*dWdz

      S12=HTTS*(dUdy + dVdx)
      S13=HTTS*(dUdz + dWdx)
      S23=HTTS*(dVdz + dWdy)
 
      S21=S12     
      S32=S23

      W12=HTTS*(dUdy - dVdx)
      W13=HTTS*(dUdz - dWdx)
      W23=HTTS*(dVdz - dWdy)

!     Squares of strain-rate and vorticity tensor components
      S11SQ = S11*S11
      S22SQ = S22*S22
      S33SQ = S33*S33

      S12SQ = S12*S12
      S13SQ = S13*S13
      S23SQ = S23*S23  

      W12SQ = W12*W12
      W13SQ = W13*W13
      W23SQ = W23*W23

!     Second invariants of the strain rate and vorticity tensors
      SII = S11SQ + S22SQ + S33SQ + 2.0*(S12SQ+S13SQ+S23SQ)
      WII =-2.0*(W12SQ + W13SQ + W23SQ)
      WIIP3 = P3*WII ! One third of the invariant

!     Third invanriant of the strain rate and vorticity tensors:
      SWWIV =-S11*(W12SQ + W13SQ) - S22*(W12SQ + W23SQ)     &
            - S33*(W13SQ + W23SQ)                           &
            + 2.0*(-S12*W13*W23 + S13*W12*W23 - S23*W12*W13)
      SWWIVTT= TT*SWWIV ! Two thirds of the invariant

!     Fourth invariant of the strain rate and vorticity tensors
      SSWWV = 2.0*(-(S12*S13 + S22*S23 + S23*S33)*W12*W13    &
                  +(S11*S13 + S12*S23 + S13*S33)*W12*W23     &
                  -(S11*S12 + S12*S22 + S13*S23)*W13*W23)    &
        - (S11SQ + S12SQ + S13SQ)*(W12SQ + W13SQ)            &
        - (S12SQ + S22SQ + S23SQ)*(W12SQ + W23SQ)            &
        - (S13SQ + S23SQ + S33SQ)*(W13SQ + W23SQ)

!     Tensor component terms for beta 3
      TERM3C11 = - W12SQ - W13SQ - WIIP3
      TERM3C22 = - W12SQ - W23SQ - WIIP3
      TERM3C12 = - W13*W23
      TERM3C13 =   W12*W23
      TERM3C23 = - W12*W13

!     Tensor component terms for beta 4
      TERM4C11 =-2.0*(S12*W12 + S13*W13)
      TERM4C22 = 2.0*(S12*W12 - S23*W23)
      TERM4C12 = (S11-S22)*W12       - S23*W13       - S13*W23
      TERM4C13 =     - S23*W12 + (S11-S33)*W13       + S12*W23
      TERM4C23 =       S13*W12       + S12*W13 + (S22-S33)*W23

!     tensor component terms for beta 6
      TERM6C11 = -2.0*((S12*W13 - S13*W12)*W23       &
                     + S11*(W12SQ + W13SQ)) - SWWIVTT- WII*S11
      TERM6C22 = -2.0*((S23*W12 + S12*W23)*W13       &
                     + S22*(W12SQ + W23SQ)) - SWWIVTT- WII*S22
      TERM6C12 = -S12*(2.0*W12SQ + W13SQ + W23SQ)    &
               - (S13*W13-S23*W23)*W12 - (S11+S22)*W13*W23- WII*S12
      TERM6C13 = -S13*(W12SQ + 2.0*W13SQ + W23SQ)    &
               - (S12*W12+S23*W23)*W13 + (S11+S33)*W12*W23- WII*S13
      TERM6C23 = -S23*(W12SQ + W13SQ + 2.0*W23SQ)    &
               + (S12*W12-S13*W13)*W23 - (S22+S33)*W12*W13- WII*S23

!     Tensor component terms for beta 9
      TERM9C11 =-2.0*(( S12*W12 + S13*W13 - S23*W23)*W12SQ  &
                     +( S12*W12 + S13*W13 + S23*W23)*W13SQ  &
                     +( S22-S33)*W12*W13*W23)
      TERM9C22 =-2.0*((-S12*W12 - S13*W13 + S23*W23)*W12SQ  &
                     +(-S12*W12 + S13*W13 + S23*W23)*W23SQ  &
                     +(-S11+S33)*W12*W13*W23)
      TERM9C12 = ((S11-S22)*W12 - 2.0*(S13*W23+S23*W13))*W12SQ  &
               + ((S11-S33)*W12 - 2.0* S13*W23)         *W13SQ  &
               + ((S33-S22)*W12 - 2.0* S23*W13)         *W23SQ
      TERM9C13 = ((S11-S22)*W13 + 2.0* S12*W23)         *W12SQ  &
               + ((S11-S33)*W13 + 2.0*(S12*W23-S23*W12))*W13SQ  &
               + ((S22-S33)*W13 - 2.0* S23*W12)         *W23SQ
      TERM9C23 = ((S22-S11)*W23 + 2.0* S12*W13)         *W12SQ  &
               + ((S11-S33)*W23 + 2.0* S13*W12)         *W13SQ  &
               + ((S22-S33)*W23 + 2.0*(S12*W13+S13*W12))*W23SQ

!     Solution of the third degree equation for N_c
!.....Correction to C1p (A3') appearing in Anti's thesis.......
!      beta1eq = -6./5.* (4.05/(16.4025 -2.*WII))              !
!      C1P = C1P + 9./4. * 2.2 * max(1+beta1eq*SII,0.)         !
!      C1PSQ = C1P**2                                          !
!      C1P3 = C1P*P3                                           !
!.............................................................!
      P1     = (C1PSQ/27.0_dp + 0.45_dp*SII - TT*WII)*C1P
      P2     = P1**2 - (C1PSQ*P3**2 + 0.9_dp*SII + TT*WII)**3
      IF (P2 .GE. 0.0) THEN
        SQP2 = SQRT(P2)
        PM = P1 - SQP2
        PMP = ABS(PM)**P3
        FNC = C1P3 + (P1+SQP2)**P3 + SIGN(PMP,PM)
      ELSE
        PM = P1**2 - P2
        SQPM = SQRT(PM)
        FACOS = P3*ACOS( max(-1.0_dp, min(1.0_dp, P1/SQPM)) )
        FNC = C1P3 + 2.0*(PM**P6)*COS(FACOS)
      END IF

!.....Improvement of the approximation of the N...........................
!     Nonlinear EARSMko2005 Model with better approximation for 3D Flows !
      DE = 20.0*(FNC**4)*(FNC - 0.5*C1P)     &
        - WII*(10.0*FNC + 15.0*C1P)*FNC**2  &
        + 10.0*C1P*WII**2
      FII1 = SWWIV**2
      FII2 = SSWWV - 0.5*SII*WII
      FN = FNC + 162.0*(FII1 + FII2*FNC**2)/DE
!........................................................................!

!     The denominator of the betas
      FNSQ = FN**2
      Q = 5.0*P6*(FNSQ - 2.0*WII)*(2.0*FNSQ - WII)     !%$ <<< Wallin&Johansson A.Hellsten

      IF (EARSM_M) THEN
        Q = (1.0_dp/1.245_dp)*(FNSQ - 2.0*WII)               !%$ <<< Menter 2009. 4% increase
        Q1=Q*P6*(2.0*FNSQ - WII)                      !
        PQ1=1.0/Q1                                    !
      ENDIF

      PQ = 1.0/Q


!     Coefficients (betas) (Menter 2009)
      IF (EARSM_M) THEN
        BETA1 = - PQ*FN
        BETA3 = - PQ1*2.0*SWWIV/FN
        BETA4 = - PQ
        BETA6 = - PQ1*FN  
        BETA9 =   PQ1  
      ELSE
!     Coefficients (betas) (WJ Original)
        BETA1 = - PQ*FN*(2.0*FNSQ - 7.0*WII)  !%$ <<< Wallin&Johansson A.Hellsten
        BETA3 = - PQ*12.0*SWWIV/FN            !%$ <<<
        BETA4 = - PQ*2.0*(FNSQ - 2.0*WII)     !%$ <<<
        BETA6 = - PQ*6.0*FN                   !%$ <<<
        BETA9 =   PQ*6.0                      !%$ <<<
      ENDIF

! !=====Low Re version===================================================
!       IF (LowRe) THEN
! !.....FIRST VECTOR-DISTANCE FROM GHOST CELL CENTER TO THIS CELL'S CENTER  
!       FAC= -1.                                                 
!       DXF=FAC*(XC(INB)-XC(INP))                                
!       DYF=FAC*(YC(INB)-YC(INP))    
!       DZF=FAC*(ZC(INB)-ZC(INP))
! !.....SECOND X THIRD DEFINE  ALWAYS CF AREA
!       ARE=DSQRT(AR1X(INB)**2+AR1Y(INB)**2+AR1Z(INB)**2)
! !.....COMPONENTS OF THE UNIT NORMAL VECTOR
!       ARER=1./ARE
!       ALF=AR1X(INB)*ARER
!       BET=AR1Y(INB)*ARER
!       GAM=AR1Z(INB)*ARER
! !.....NORMAL DISTANCE FROM SCALAR PRODUCT
!       DELN=(DXF*ALF+DYF*BET+DZF*GAM)

! !     Reynolds No. - Rey
!       REYLR = Densit*sqrt(TE(inp))*DELN/Viscos             

! !     factor for Low-Re(LR) correction - f1
!       FACLR = 1.-exp(-0.092*sqrt(REYLR) - 1.2e-4*REYLR**2) 

! !     405.*1.8**2/(216.*1.8-160.)
!       SIIEQ = 5.735139863                                  

! !     Additional term in anisotropy tensor expression 
!       TERMLR = (1.-FACLR**2)*1.4/max(SII,SIIEQ)
!       TERMLR11 = TERMLR * ((S11SQ+S12SQ+S13SQ)     - SII*P3)
!       TERMLR22 = TERMLR * ((S21*S12+S22SQ+S23*S32) - SII*P3)
!       TERMLR12 = TERMLR * (S11*S12+S12*S22+S13*S32)
!       TERMLR13 = TERMLR * (S11*S13+S12*S23+S13*S33)
!       TERMLR23 = TERMLR * (S21*S13+S22*S23+S23*S33)

! !     Extra anisotropy components.
!       AIJ(1,INP) = (TERMLR11                                         &           
!            + FACLR**2*BETA3*TERM3C11                                 & 
!            +(FACLR**2*BETA4-(1.-FACLR)*0.9/max(SII,SIIEQ))*TERM4C11  &
!            + FACLR*   BETA6*TERM6C11                                 &
!            + FACLR**2*BETA9*TERM9C11)
!       AIJ(2,INP) = (TERMLR12                                         &
!            + FACLR**2*BETA3*TERM3C12                                 &
!            +(FACLR**2*BETA4-(1.-FACLR)*0.9/max(SII,SIIEQ))*TERM4C12  &
!            + FACLR*   BETA6*TERM6C12                                 &
!            + FACLR**2*BETA9*TERM9C12)
!       AIJ(3,INP) = (TERMLR13                                         &
!            + FACLR**2*BETA3*TERM3C13                                 &
!            +(FACLR**2*BETA4-(1.-FACLR)*0.9/max(SII,SIIEQ))*TERM4C13  &
!            + FACLR*   BETA6*TERM6C13                                 &
!            + FACLR**2*BETA9*TERM9C13)
!       AIJ(4,INP) = (TERMLR22                                         &
!            + FACLR**2*BETA3*TERM3C22                                 &
!            +(FACLR**2*BETA4-(1.-FACLR)*0.9/max(SII,SIIEQ))*TERM4C22  &
!            + FACLR*   BETA6*TERM6C22                                 &
!            + FACLR**2*BETA9*TERM9C22)
!       AIJ(5,INP) = (TERMLR23                                         &
!            + FACLR**2*BETA3*TERM3C23                                 &
!            +(FACLR**2*BETA4-(1.-FACLR)*0.9/max(SII,SIIEQ))*TERM4C23  &
!            + FACLR*   BETA6*TERM6C23                                 &
!            + FACLR**2*BETA9*TERM9C23)
! !=====End Of Low Re Version============================================
!       ELSE

      ! High-Re form:
      ! Extra anisotropy components.
      AIJ(1,INP) = BETA3*TERM3C11 + BETA4*TERM4C11 + BETA6*TERM6C11 + BETA9*TERM9C11
      AIJ(2,INP) = BETA3*TERM3C12 + BETA4*TERM4C12 + BETA6*TERM6C12 + BETA9*TERM9C12
      AIJ(3,INP) = BETA3*TERM3C13 + BETA4*TERM4C13 + BETA6*TERM6C13 + BETA9*TERM9C13
      AIJ(4,INP) = BETA3*TERM3C22 + BETA4*TERM4C22 + BETA6*TERM6C22 + BETA9*TERM9C22
      AIJ(5,INP) = BETA3*TERM3C23 + BETA4*TERM4C23 + BETA6*TERM6C23 + BETA9*TERM9C23
      ! It seems that aij(3,3)= -aij(1,1)-aij(2,2), 
      ! see p. 41 in V.Hamalainen's report (see references in module header):
      AIJ(6,INP) = -aij(1,inp)-aij(4,inp)

!       ENDIF ! LowRe

!     Effective C_mu:
      CMUEFF(INP) = -0.5*(BETA1 + WII*BETA6) 

!     Low Re correction for Effective Cmu:
!       IF (LowRe) CMUEFF(INP) = CMUEFF(INP) * FACLR

!     Use Limiter that Tom Gatski & Chris Rumsey use:
!      CMUEFF(INP) = max(CMUEFF(INP), 0.0005)


      END DO ! CELL LOOP

!=====END OF Velocity Gradient Tensor Invariants computation===========



!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%% End of legacy code for Explicit Algebraic Reynolds Stress model %%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


  urf = TurbModel%urfVis


  ! Loop trough cells 
  do inp=1,numCells

    ! Store old value
    visold=vis(inp)

    ! Update effective viscosity:
    if(EARSM_M) then
      vis(inp)=viscos+den(inp)*te(inp)/(ed(inp)+small)
    else ! EARSM_WJ
      vis(inp)=viscos+den(inp)*(cmueff(inp)/BETTAST)*te(inp)/(ed(inp)+small)
    endif

    ! Underelaxation
    vis(inp)=visold + urf*(vis(inp)-visold)

  enddo

  !
  ! Boundary faces 
  !

  ! Update value at every bounary face type except 'wall', which is treated below.
  call updateBoundary( vis )

  ! Wall-face viscosity, y+ and wall shear stress of the automatic wall treatment
  call wall_update( WALL_AUTOMATIC, cmu25 )

end subroutine


subroutine modify_viscosity_inlet_k_omega_earsm_wj
!
! Update turbulent and effective viscosity at inlet.
!
  use types
  use parameters
  use geometry, only: numBoundaries,nfaces,iBndValueStart
  use variables

  implicit none

  integer :: i,ib,ijb

  !
  ! Boundary faces 
  !
  do ib=1,numBoundaries

    if ( bctype(ib) == 'inlet' ) then

      do i=1,nfaces(ib)

        ijb = iBndValueStart(ib) + i

        Vis(ijb) = viscos+den(ijb)*te(ijb)/(ed(ijb)+small)

      end do

    endif

  enddo 

end subroutine


end module