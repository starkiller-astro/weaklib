MODULE wlGeneralLeptonScatteringModuleThornadoInterface

  USE wlKindModule,         ONLY: dp
  USE wlEosConstantsModule, ONLY: &
    pi, Gw_MeV, hbarc, sin2W, me, mmu, cvel
  USE wlGeneralLeptonScatteringModule, ONLY: &
    SelectLambdaFromProcessIndex, &
    Compute_Is_Integrals, Compute_Is_Integrals_Pre, &
    Compute_Is_Integrals_Row, Compute_Is_Integrals_Pair_Row, Compute_Is_Integrals_IMD_Row, &
    Compute_LFE_LFC_Pair_Contract, Compute_IMD_Row_Contract, &
    Compute_Scat_Row_Contract, Compute_Single_Row_Contract, &
    Eval_f_gamma, LeptonBalanceSeriesThreshold, &
    FD, FDPair, &
    A1_f, B1_f, C1_f, C3_f,       &
    gauleg, LegendrePolynomial,   &
    gaulag, CalculateCollinearH0



  IMPLICIT NONE
  PRIVATE

  INTEGER , PARAMETER, PUBLIC :: iProcessMin_Default = 1
  INTEGER , PARAMETER, PUBLIC :: iProcessMax_Default = 34
  INTEGER                     :: iProcessMin
  INTEGER                     :: iProcessMax
  REAL(DP), PARAMETER         :: ElectronMass        = me
  REAL(DP), PARAMETER         :: MuonMass            = mmu
  REAL(DP), PARAMETER         :: E2_max_Default      = 100.0d0
  INTEGER , PARAMETER         :: nE2_Default         = 32
  INTEGER, PUBLIC, PROTECTED  :: nE2_Lepton=0

  REAL(DP), ALLOCATABLE    :: LambdaScatteringArray(:)
  ! Stride-1 angular layout (iTh first) for L1 cache locality on CPU and coalesced access on GPU:
  !   xa_Scat(nTheta, 4, nE1, nE3)      -- mass-pair adapted cos(theta) nodes (iMP = 1..4)
  !   wa_Scat(nTheta, 4, nE1, nE3)      -- mass-pair adapted quadrature weights (including Jacobian)
  !   A_Scat(nTheta, 2, 4, nE1, nE3)    -- (iTh, iOrd, iMP, iE1, iE3)
  !   B_Scat(nTheta, 2, 2, 2, nE1, nE3) -- (iTh, iOrd, iM2, iM4, iE1, iE3)
  !   C_Scat(nTheta, 3, 2, 2, nE1, nE3) -- (iTh, iOrd, iM2, iM4, iE1, iE3)
  REAL(DP), ALLOCATABLE    :: xa_Scat(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: wa_Scat(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: A_Scat(:, :, :, :, :)
  REAL(DP), ALLOCATABLE    :: B_Scat(:, :, :, :, :, :)
  REAL(DP), ALLOCATABLE    :: C_Scat(:, :, :, :, :, :)

  REAL(DP), ALLOCATABLE    :: A_IMD(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: B_IMD(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: C_IMD(:, :, :, :)

  ! Precomputed (T, Mu)-independent kinematic lower/upper bounds (Guo Eqs. 4-5, 16-17):
  !   Mass-pair index iMP: 1=(e,e), 2=(mu,mu), 3=(e,mu), 4=(mu,e).
  !   Negative E_minus marks kinematically inactive (iTh, iE1, iE3) nodes.
  REAL(DP), ALLOCATABLE    :: E_minus_Scat(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_Scat_Min(:, :, :)
  INTEGER,  ALLOCATABLE    :: Scat_ActiveCount(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_Scat_Pack(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: ABC_Scat_W(:, :, :, :, :)
  INTEGER,  ALLOCATABLE    :: Rev_ActiveCount(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_Rev_Pack(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: ABC_Rev_W(:, :, :, :, :)
  ! Contiguous stride-1 (iTh, 1:3, iE1, iE3) slices for fused LFE/LFC evaluation
  ! eliminating 49 KB transposed cache-stride misses on A_Scat/B_Scat/C_Scat(:,2,iE3,iE1).
  REAL(DP), ALLOCATABLE    :: ABC_LFE(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: ABC_LFC(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_LFC(:, :, :)
  INTEGER,  ALLOCATABLE    :: LFE_ActiveCount(:, :)
  REAL(DP), ALLOCATABLE    :: E_minus_LFE_Pack(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_LFC_Pack(:, :, :)
  REAL(DP), ALLOCATABLE    :: ABC_LFE_W(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: ABC_LFC_W(:, :, :, :)
  REAL(DP), ALLOCATABLE    :: xa_IMD(:, :, :)
  REAL(DP), ALLOCATABLE    :: wa_IMD(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_IMD(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_plus_IMD(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_IMD_Pack(:, :, :)
  REAL(DP), ALLOCATABLE    :: E_plus_IMD_Pack(:, :, :)
  REAL(DP), ALLOCATABLE    :: ABC_IMD_W(:, :, :, :, :)
  REAL(DP), ALLOCATABLE    :: E_minus_IMD_Min(:, :)
  INTEGER,  ALLOCATABLE    :: IMD_ActiveCount(:, :)
  REAL(DP), ALLOCATABLE    :: LegWeight_L01(:, :)

  ! IMD threshold (Guo Eq. 16): kernel vanishes for k < k0
  REAL(DP), PARAMETER      :: k0_IMD = (MuonMass + ElectronMass) / (MuonMass - ElectronMass)
  REAL(DP), PARAMETER      :: Direct_UnderflowCut = -745.0_DP
  REAL(DP), PARAMETER      :: Direct_SubnormalShift = 50.0_DP
  ! exp(-50.0_DP) to full binary64 precision for subnormal-safe Boltzmann scaling
  REAL(DP), PARAMETER      :: Direct_ExpNegShift    = 1.9287498479639178e-22_DP

  INTEGER, PUBLIC, PROTECTED :: nThetaScattering=0
  REAL(DP), ALLOCATABLE    :: xa_cos_theta(:), wa_cos_theta(:)
  REAL(DP), ALLOCATABLE    :: xa_GLeg_ref(:), wa_GLeg_ref(:)
  REAL(DP), ALLOCATABLE    :: xa_GLag(:), wa_GLag(:)

  INTEGER , PARAMETER      :: iABC_el = 1
  INTEGER , PARAMETER      :: iABC_mu = 2

  INTEGER , PARAMETER      :: nDistinctCasesMax = 10
  INTEGER                  :: nDistinctCases
  REAL(DP), DIMENSION(nDistinctCasesMax,2) :: MassPairDistinct
  INTEGER , PARAMETER      :: i_em_em = 1 ! particle 2 is e-  and particle 4 is e-
  INTEGER , PARAMETER      :: i_ep_ep = 2 ! particle 2 is e+  and particle 4 is e+
  INTEGER , PARAMETER      :: i_mm_mm = 3 ! particle 2 is mu- and particle 4 is mu-
  INTEGER , PARAMETER      :: i_mp_mp = 4 ! particle 2 is mu+ and particle 4 is mu+
  INTEGER , PARAMETER      :: i_em_mm = 5 ! particle 2 is e-  and particle 4 is mu-
  INTEGER , PARAMETER      :: i_mm_em = 6 ! particle 2 is mu- and particle 4 is e-
  INTEGER , PARAMETER      :: i_ep_mp = 7 ! particle 2 is e+  and particle 4 is mu+
  INTEGER , PARAMETER      :: i_mp_ep = 8 ! particle 2 is mu+ and particle 4 is e+
  INTEGER , PARAMETER      :: i_IMD_m = 9  ! e- -> mu- inverse-muon-decay bath
  INTEGER , PARAMETER      :: i_IMD_p = 10 ! e+ -> mu+ charge-conjugate bath

  INTEGER                             :: iDistinctMap(iProcessMax_Default)
  INTEGER , ALLOCATABLE, DIMENSION(:) :: ChosenToTrueCaseMap(:)
  REAL(DP), ALLOCATABLE, DIMENSION(:) :: lam1(:), lam2(:), lam3(:)

  REAL(DP), PARAMETER :: conv_fac = 1.0d0 / ( (2.0d0 * pi)**3 * hbarc )

#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET( iProcessMin, iProcessMax, nE2_Lepton, &
    !$OMP   xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, A_IMD, B_IMD, C_IMD, &
    !$OMP   Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W, &
    !$OMP   Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W, &
    !$OMP   ABC_LFE, ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$OMP   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W, &
    !$OMP   E_minus_Scat, E_minus_Scat_Min, xa_IMD, wa_IMD, &
    !$OMP   E_minus_IMD, E_plus_IMD, &
    !$OMP   E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$OMP   E_minus_IMD_Min, IMD_ActiveCount, LegWeight_L01, &
    !$OMP   nThetaScattering, xa_cos_theta, wa_cos_theta, &
    !$OMP   xa_GLeg_ref, wa_GLeg_ref, xa_GLag, wa_GLag, &
    !$OMP   nDistinctCases, MassPairDistinct, iDistinctMap, &
    !$OMP   ChosenToTrueCaseMap, lam1, lam2, lam3 )
#elif defined(WEAKLIB_OACC)
    !$ACC DECLARE CREATE( iProcessMin, iProcessMax, nE2_Lepton, &
    !$ACC   xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, A_IMD, B_IMD, C_IMD, &
    !$ACC   Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W, &
    !$ACC   Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W, &
    !$ACC   ABC_LFE, ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$ACC   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W, &
    !$ACC   E_minus_Scat, E_minus_Scat_Min, xa_IMD, wa_IMD, &
    !$ACC   E_minus_IMD, E_plus_IMD, &
    !$ACC   E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$ACC   E_minus_IMD_Min, IMD_ActiveCount, LegWeight_L01, &
    !$ACC   nThetaScattering, xa_cos_theta, wa_cos_theta, &
    !$ACC   xa_GLeg_ref, wa_GLeg_ref, xa_GLag, wa_GLag, &
    !$ACC   nDistinctCases, MassPairDistinct, iDistinctMap, &
    !$ACC   ChosenToTrueCaseMap, lam1, lam2, lam3 )
#endif

  PUBLIC :: InitGeneralScatteringKernels
  PUBLIC :: FinalizeGeneralScatteringKernels
  PUBLIC :: CalculateAllRout
  PUBLIC :: CalculateAllPhout
  PUBLIC :: CalculateGeneralLeptonKernels_L0
  PUBLIC :: CalculateGeneralLeptonKernelRow_L0
  PUBLIC :: CalculateGeneralLeptonKernelPair_L0
  PUBLIC :: CalculateGeneralLeptonScatIMDPair_L0
  PUBLIC :: CalculateGeneralLeptonLFELFCPair_L0
  PUBLIC :: CalculateReverseFlavorKernelPair_L0
  PUBLIC :: CalculateAllRoutIntegrated

CONTAINS

  SUBROUTINE InitGeneralScatteringKernels(E1_array, E3_array, nE1, nE3, nTheta, &
                                          iProcessMin_Option, iProcessMax_Option, &
                                          E2_max_Option, nE2_Option, Verbose_Option)

    REAL(DP), INTENT(IN)           :: E1_array(nE1), E3_array(nE3)
    INTEGER , INTENT(IN)           :: nE1, nE3, nTheta
    INTEGER , INTENT(IN), OPTIONAL :: iProcessMin_Option, iProcessMax_Option
    REAL(DP), INTENT(IN), OPTIONAL :: E2_max_Option
    INTEGER , INTENT(IN), OPTIONAL :: nE2_Option
    LOGICAL, INTENT(IN), OPTIONAL :: Verbose_Option

    REAL(DP) :: E1, E2, E3, costh, one_minus_mu, Delta, Delta5, Inv16PiDelta5, E2_max
    INTEGER  :: iE1, iE2, iE3, iTh, iProcess, iCase, iMP, nPack, iPart, iIdx

    REAL(DP) :: DeltaA, DeltaA5, Inv16PiDeltaA5, Q_mu_e, Q_e_mu
    REAL(DP) :: Q_mp(4), m2_mp(4), m4_mp(4), Denom, k_val, disc, Em, Ep, s_term, r_term
    REAL(DP) :: s_minus_IMD, s_plus_IMD, u_max_IMD, costh_imd, w_imd
    REAL(DP) :: uNodes(nTheta), wNodes(nTheta)
    INTEGER  :: iM2_mp(4), iM4_mp(4), iM2, iM4

    INTEGER, DIMENSION(nDistinctCasesMax) :: unique_cases
    INTEGER :: idx, current_val
    LOGICAL :: IncludeIMD

    nThetaScattering = nTheta

    IF ( PRESENT(nE2_Option) ) THEN
      nE2_Lepton = nE2_Option
    ELSE
      nE2_Lepton = nE2_Default
    ENDIF

    IF ( PRESENT(E2_max_Option) ) THEN
      E2_max = E2_max_Option
    ELSE
      E2_max = E2_max_Default
    ENDIF

    IF ( PRESENT(iProcessMin_Option) ) THEN
      iProcessMin = iProcessMin_Option
    ELSE
      iProcessMin = iProcessMin_Default
    ENDIF

    IF ( PRESENT(iProcessMax_Option) ) THEN
      iProcessMax = iProcessMax_Option
    ELSE
      iProcessMax = iProcessMax_Default
    ENDIF

    IncludeIMD = ( iProcessMax >= 33 )

    ALLOCATE( lam1(iProcessMax - iProcessMin + 1) )
    ALLOCATE( lam2(iProcessMax - iProcessMin + 1) )
    ALLOCATE( lam3(iProcessMax - iProcessMin + 1) )
    ALLOCATE( xa_Scat(nThetaScattering, 4, nE1, nE3) )
    ALLOCATE( wa_Scat(nThetaScattering, 4, nE1, nE3) )
    ALLOCATE( A_Scat(nThetaScattering, 2, 4, nE1, nE3) )
    ALLOCATE( B_Scat(nThetaScattering, 2, 2, 2, nE1, nE3) )
    ALLOCATE( C_Scat(nThetaScattering, 3, 2, 2, nE1, nE3) )
    ALLOCATE( E_minus_Scat(nThetaScattering, 4, nE1, nE3) )
    ALLOCATE( E_minus_Scat_Min(4, nE1, nE3) )
    ALLOCATE( Scat_ActiveCount(2, nE1, nE3) )
    ALLOCATE( E_minus_Scat_Pack(nThetaScattering, 2, nE1, nE3) )
    ALLOCATE( ABC_Scat_W(nThetaScattering, 7, 2, nE1, nE3) )
    ALLOCATE( Rev_ActiveCount(2, nE1, nE3) )
    ALLOCATE( E_minus_Rev_Pack(nThetaScattering, 2, nE1, nE3) )
    ALLOCATE( ABC_Rev_W(nThetaScattering, 3, 2, nE1, nE3) )
    ALLOCATE( ABC_LFE(nThetaScattering, 3, nE1, nE3) )
    IF ( nE1 == nE3 ) THEN
      ALLOCATE( ABC_LFC(nThetaScattering, 3, nE1, nE3) )
      ALLOCATE( E_minus_LFC(nThetaScattering, nE1, nE3) )
      ALLOCATE( LFE_ActiveCount(nE1, nE3) )
      ALLOCATE( E_minus_LFE_Pack(nThetaScattering, nE1, nE3) )
      ALLOCATE( E_minus_LFC_Pack(nThetaScattering, nE1, nE3) )
      ALLOCATE( ABC_LFE_W(nThetaScattering, 3, nE1, nE3) )
      ALLOCATE( ABC_LFC_W(nThetaScattering, 3, nE1, nE3) )
    END IF

    IF (IncludeIMD) THEN
      ! The two charge-conjugate baths share their kinematic coefficients.
      ! The second dimension contains the two neutrino-energy orderings.
      ALLOCATE( xa_IMD(nThetaScattering, nE1, nE3) )
      ALLOCATE( wa_IMD(nThetaScattering, nE1, nE3) )
      ALLOCATE( A_IMD(nThetaScattering, 2, nE1, nE3) )
      ALLOCATE( B_IMD(nThetaScattering, 2, nE1, nE3) )
      ALLOCATE( C_IMD(nThetaScattering, 2, nE1, nE3) )
      ALLOCATE( E_minus_IMD(nThetaScattering, nE1, nE3) )
      ALLOCATE( E_plus_IMD(nThetaScattering, nE1, nE3) )
      ALLOCATE( E_minus_IMD_Pack(nThetaScattering, nE1, nE3) )
      ALLOCATE( E_plus_IMD_Pack(nThetaScattering, nE1, nE3) )
      ALLOCATE( ABC_IMD_W(nThetaScattering, 3, 2, nE1, nE3) )
      ALLOCATE( E_minus_IMD_Min(nE1, nE3) )
      ALLOCATE( IMD_ActiveCount(nE1, nE3) )
    ENDIF

    ! Take care of angular quadrature and precomputed L=0,1 Legendre weights
    ALLOCATE( xa_cos_theta(nThetaScattering), wa_cos_theta(nThetaScattering) )
    ALLOCATE( LegWeight_L01(nThetaScattering, 2) )
    CALL gauleg( -1.0d0, 1.0d0, xa_cos_theta, wa_cos_theta, nThetaScattering )
    LegWeight_L01(:, 1) = wa_cos_theta(:)
    LegWeight_L01(:, 2) = xa_cos_theta(:) * wa_cos_theta(:)

    Q_mu_e      = 0.5d0 * (MuonMass**2 - ElectronMass**2)
    Q_e_mu      = - Q_mu_e
    Q_mp        = [ 0.0_DP, 0.0_DP, Q_mu_e, Q_e_mu ]
    m2_mp       = [ ElectronMass, MuonMass, ElectronMass, MuonMass ]
    m4_mp       = [ ElectronMass, MuonMass, MuonMass, ElectronMass ]
    iM2_mp      = [ iABC_el, iABC_mu, iABC_el, iABC_mu ]
    iM4_mp      = [ iABC_el, iABC_mu, iABC_mu, iABC_el ]
    s_minus_IMD = 0.5_DP * (MuonMass - ElectronMass)**2
    s_plus_IMD  = 0.5_DP * (MuonMass + ElectronMass)**2

    xa_Scat          = 0.0_DP
    wa_Scat          = 0.0_DP
    A_Scat           = 0.0_DP
    B_Scat           = 0.0_DP
    C_Scat           = 0.0_DP
    E_minus_Scat     = -1.0_DP
    E_minus_Scat_Min = HUGE(1.0_DP)
    IF (IncludeIMD) THEN
      xa_IMD          = 0.0_DP
      wa_IMD          = 0.0_DP
      E_minus_IMD     = -1.0_DP
      E_plus_IMD      = -1.0_DP
      E_minus_IMD_Min = HUGE(1.0_DP)
      IMD_ActiveCount = 0
    END IF

    ! Precompute (T, Mu)-independent adapted angular quadrature nodes and weights
    ! centered on each process's exact kinematic E_minus minimum u_* in (0, u_max].
    ! For iMP=3 at (iE1,iE3) and iMP=4 at (iE3,iE1), BuildAdaptedAngularGrid produces
    ! identical (xa_Scat, wa_Scat) nodes so fused LFE+LFC evaluation remains exact.
    DO iE3 = 1, nE3
      E3 = E3_array(iE3)
      DO iE1 = 1, nE1
        E1 = E1_array(iE1)
        DO iMP = 1, 4
          iM2 = iM2_mp(iMP)
          iM4 = iM4_mp(iMP)
          CALL BuildAdaptedAngularGrid( iMP, nThetaScattering, E1, E3, 2.0_DP, uNodes, wNodes )
          DO iTh = 1, nThetaScattering
            one_minus_mu = uNodes(iTh)
            costh        = 1.0_DP - one_minus_mu
            xa_Scat(iTh, iMP, iE1, iE3) = costh
            wa_Scat(iTh, iMP, iE1, iE3) = wNodes(iTh)

            Delta         = SQRT( (E1 - E3)**2 + 2.0_DP * E1 * E3 * one_minus_mu )
            Delta5        = Delta**5
            IF ( Delta >= 1.0e-10_DP .AND. one_minus_mu >= 1.0e-10_DP ) THEN
              Inv16PiDelta5 = 1.0_DP / (16.0_DP * pi * Delta5)

              A_Scat(iTh, 1, iMP, iE1, iE3)     = A1_f(  E1,  E3, costh ) * Inv16PiDelta5
              A_Scat(iTh, 2, iMP, iE1, iE3)     = A1_f( -E3, -E1, costh ) * Inv16PiDelta5
              B_Scat(iTh, 1, iM2, iM4, iE1, iE3) = B1_f(  E1,  E3, costh, Q_mp(iMP) ) * Inv16PiDelta5
              B_Scat(iTh, 2, iM2, iM4, iE1, iE3) = B1_f( -E3, -E1, costh, Q_mp(iMP) ) * Inv16PiDelta5
              C_Scat(iTh, 1, iM2, iM4, iE1, iE3) = C1_f(  E1,  E3, costh, Q_mp(iMP), m2_mp(iMP) ) * Inv16PiDelta5
              C_Scat(iTh, 2, iM2, iM4, iE1, iE3) = C1_f( -E3, -E1, costh, Q_mp(iMP), m2_mp(iMP) ) * Inv16PiDelta5
              C_Scat(iTh, 3, iM2, iM4, iE1, iE3) = C3_f(  E1,  E3, costh, m2_mp(iMP), m4_mp(iMP) ) * Inv16PiDelta5

              ! Guo Eqs. 4-5 lower kinematic energy bound E_minus using cancellation-free
              ! positive-sum rationalization when (E3 - E1)*(1 + k_val) < 0.
              Denom = E1 * E3 * one_minus_mu
              k_val = Q_mp(iMP) / Denom
              disc  = (1.0_DP + k_val)**2 + 2.0_DP * m2_mp(iMP)**2 / Denom
              IF ( disc >= 0.0_DP ) THEN
                s_term = (E3 - E1) * (1.0_DP + k_val)
                r_term = Delta * SQRT(disc)
                IF ( s_term >= 0.0_DP ) THEN
                  Em = 0.5_DP * ( s_term + r_term )
                ELSE
                  Em = ( Denom * (1.0_DP + k_val)**2 + (m2_mp(iMP)**2 / Denom) * (Delta * Delta) ) &
                       / ( r_term - s_term )
                END IF
                Em = MAX( Em, m2_mp(iMP) )
                E_minus_Scat(iTh, iMP, iE1, iE3) = Em
                E_minus_Scat_Min(iMP, iE1, iE3)  = MIN( E_minus_Scat_Min(iMP, iE1, iE3), Em )
              END IF
            END IF
          END DO
        END DO

        ! Exact kinematic sub-interval adapted quadrature for IMD:
        !   k(mu) >= k0_IMD and disc(mu) >= 0 holds iff 1 - mu in (0, u_max_IMD],
        !   where u_max_IMD = MIN(2, (m_mu - m_e)^2 / (2*E1*E3)).
        ! Removes the sqrt(u_max_IMD - u) endpoint singularity via u = u_max_IMD*(1 - s^2)
        ! and clusters smoothly around the exact kinematic E_minus minimum u_*.
        IF (IncludeIMD) THEN
          u_max_IMD = MIN( 2.0_DP, s_minus_IMD / (E1 * E3) )
          CALL BuildAdaptedAngularGrid( 5, nThetaScattering, E1, E3, u_max_IMD, uNodes, wNodes )
          DO iTh = 1, nThetaScattering
            one_minus_mu          = uNodes(iTh)
            costh_imd             = 1.0_DP - one_minus_mu
            w_imd                 = wNodes(iTh)
            xa_IMD(iTh, iE1, iE3) = costh_imd
            wa_IMD(iTh, iE1, iE3) = w_imd

            DeltaA         = SQRT( (E1 - E3)**2 + 2.0_DP * E1 * E3 * (2.0_DP - one_minus_mu) )
            DeltaA5        = DeltaA**5
            Inv16PiDeltaA5 = 1.0_DP / (16.0_DP * pi * DeltaA5)

            A_IMD(iTh, 1, iE1, iE3) = A1_f(  E1, -E3, costh_imd ) * Inv16PiDeltaA5
            A_IMD(iTh, 2, iE1, iE3) = A1_f(  E3, -E1, costh_imd ) * Inv16PiDeltaA5

            B_IMD(iTh, 1, iE1, iE3) = B1_f(  E1, -E3, costh_imd, Q_mu_e ) * Inv16PiDeltaA5
            B_IMD(iTh, 2, iE1, iE3) = B1_f(  E3, -E1, costh_imd, Q_mu_e ) * Inv16PiDeltaA5

            C_IMD(iTh, 1, iE1, iE3) = C1_f(  E1, -E3, costh_imd, Q_mu_e, ElectronMass ) * Inv16PiDeltaA5
            C_IMD(iTh, 2, iE1, iE3) = C1_f(  E3, -E1, costh_imd, Q_mu_e, ElectronMass ) * Inv16PiDeltaA5

            Denom = E1 * E3 * one_minus_mu
            IF ( Denom > 0.0_DP .AND. Denom < s_minus_IMD ) THEN
              k_val = Q_mu_e / Denom
              IF ( k_val >= k0_IMD ) THEN
                disc = ( (s_minus_IMD - Denom) * (s_plus_IMD - Denom) ) / (Denom * Denom)
                IF ( disc >= 0.0_DP ) THEN
                  s_term = (E3 + E1) * (k_val - 1.0_DP)
                  r_term = DeltaA * SQRT(disc)
                  Ep     = 0.5_DP * ( s_term + r_term )
                  Em     = ( Denom * (k_val - 1.0_DP)**2 + (ElectronMass**2 / Denom) * (DeltaA * DeltaA) ) &
                           / ( s_term + r_term )
                  Em     = MAX( Em, ElectronMass )
                  Ep     = MAX( Ep, ElectronMass )
                  IF ( Em < Ep ) THEN
                    E_minus_IMD(iTh, iE1, iE3) = Em
                    E_plus_IMD(iTh, iE1, iE3)  = Ep
                    E_minus_IMD_Min(iE1, iE3)  = MIN( E_minus_IMD_Min(iE1, iE3), Em )
                    IMD_ActiveCount(iE1, iE3)  = IMD_ActiveCount(iE1, iE3) + 1
                  END IF
                END IF
              END IF
            END IF
          END DO
        ENDIF
      ENDDO
    ENDDO

    Scat_ActiveCount  = 0
    E_minus_Scat_Pack = -1.0_DP
    ABC_Scat_W        = 0.0_DP
    Rev_ActiveCount   = 0
    E_minus_Rev_Pack  = -1.0_DP
    ABC_Rev_W         = 0.0_DP
    DO iE3 = 1, nE3
      DO iE1 = 1, nE1
        ABC_LFE(:, 1, iE1, iE3) = A_Scat(:, 1, 3, iE1, iE3)
        ABC_LFE(:, 2, iE1, iE3) = B_Scat(:, 1, iABC_el, iABC_mu, iE1, iE3)
        ABC_LFE(:, 3, iE1, iE3) = C_Scat(:, 1, iABC_el, iABC_mu, iE1, iE3)
        DO iPart = 1, 2
          iIdx  = MERGE( iABC_el, iABC_mu, iPart == 1 )
          nPack = 0
          DO iTh = 1, nThetaScattering
            IF ( E_minus_Scat(iTh, iPart, iE1, iE3) >= 0.0_DP ) THEN
              nPack = nPack + 1
              E_minus_Scat_Pack(nPack, iPart, iE1, iE3) = E_minus_Scat(iTh, iPart, iE1, iE3)
              ABC_Scat_W(nPack, 1, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * A_Scat(iTh, 1, iPart, iE1, iE3)
              ABC_Scat_W(nPack, 2, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)
              ABC_Scat_W(nPack, 3, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)
              ABC_Scat_W(nPack, 4, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * A_Scat(iTh, 2, iPart, iE1, iE3)
              ABC_Scat_W(nPack, 5, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)
              ABC_Scat_W(nPack, 6, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)
              ABC_Scat_W(nPack, 7, iPart, iE1, iE3)     = wa_Scat(iTh, iPart, iE1, iE3) * C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)
            END IF
          END DO
          Scat_ActiveCount(iPart, iE1, iE3) = nPack
        END DO
        ! Reverse LFE (iFlavor=1: iMP=4, iComp=1, mu->e)
        nPack = 0
        DO iTh = 1, nThetaScattering
          IF ( E_minus_Scat(iTh, 4, iE1, iE3) >= 0.0_DP ) THEN
            nPack = nPack + 1
            E_minus_Rev_Pack(nPack, 1, iE1, iE3) = E_minus_Scat(iTh, 4, iE1, iE3)
            ABC_Rev_W(nPack, 1, 1, iE1, iE3)     = wa_Scat(iTh, 4, iE1, iE3) * A_Scat(iTh, 1, 4, iE1, iE3)
            ABC_Rev_W(nPack, 2, 1, iE1, iE3)     = wa_Scat(iTh, 4, iE1, iE3) * B_Scat(iTh, 1, iABC_mu, iABC_el, iE1, iE3)
            ABC_Rev_W(nPack, 3, 1, iE1, iE3)     = wa_Scat(iTh, 4, iE1, iE3) * C_Scat(iTh, 1, iABC_mu, iABC_el, iE1, iE3)
          END IF
        END DO
        Rev_ActiveCount(1, iE1, iE3) = nPack
        ! Reverse LFC (iFlavor=2: iMP=3, iComp=2, e->mu)
        nPack = 0
        DO iTh = 1, nThetaScattering
          IF ( E_minus_Scat(iTh, 3, iE1, iE3) >= 0.0_DP ) THEN
            nPack = nPack + 1
            E_minus_Rev_Pack(nPack, 2, iE1, iE3) = E_minus_Scat(iTh, 3, iE1, iE3)
            ABC_Rev_W(nPack, 1, 2, iE1, iE3)     = wa_Scat(iTh, 3, iE1, iE3) * A_Scat(iTh, 2, 3, iE1, iE3)
            ABC_Rev_W(nPack, 2, 2, iE1, iE3)     = wa_Scat(iTh, 3, iE1, iE3) * B_Scat(iTh, 2, iABC_el, iABC_mu, iE1, iE3)
            ABC_Rev_W(nPack, 3, 2, iE1, iE3)     = wa_Scat(iTh, 3, iE1, iE3) * C_Scat(iTh, 2, iABC_el, iABC_mu, iE1, iE3)
          END IF
        END DO
        Rev_ActiveCount(2, iE1, iE3) = nPack
      END DO
    END DO
    IF ( nE1 == nE3 ) THEN
      LFE_ActiveCount  = 0
      E_minus_LFE_Pack = -1.0_DP
      E_minus_LFC_Pack = -1.0_DP
      ABC_LFE_W        = 0.0_DP
      ABC_LFC_W        = 0.0_DP
      DO iE3 = 1, nE3
        DO iE1 = 1, nE1
          ABC_LFC(:, 1, iE1, iE3)  = A_Scat(:, 2, 4, iE3, iE1)
          ABC_LFC(:, 2, iE1, iE3)  = B_Scat(:, 2, iABC_mu, iABC_el, iE3, iE1)
          ABC_LFC(:, 3, iE1, iE3)  = C_Scat(:, 2, iABC_mu, iABC_el, iE3, iE1)
          E_minus_LFC(:, iE1, iE3) = E_minus_Scat(:, 4, iE3, iE1)
          nPack = 0
          DO iTh = 1, nThetaScattering
            IF ( E_minus_Scat(iTh, 3, iE1, iE3) >= 0.0_DP .AND. E_minus_LFC(iTh, iE1, iE3) >= 0.0_DP ) THEN
              nPack = nPack + 1
              E_minus_LFE_Pack(nPack, iE1, iE3) = E_minus_Scat(iTh, 3, iE1, iE3)
              E_minus_LFC_Pack(nPack, iE1, iE3) = E_minus_LFC(iTh, iE1, iE3)
              ABC_LFE_W(nPack, 1:3, iE1, iE3)   = wa_Scat(iTh, 3, iE1, iE3) * ABC_LFE(iTh, 1:3, iE1, iE3)
              ABC_LFC_W(nPack, 1:3, iE1, iE3)   = wa_Scat(iTh, 4, iE3, iE1) * ABC_LFC(iTh, 1:3, iE1, iE3)
            END IF
          END DO
          LFE_ActiveCount(iE1, iE3) = nPack
        END DO
      END DO
    END IF
    IF ( IncludeIMD ) THEN
      E_minus_IMD_Pack = -1.0_DP
      E_plus_IMD_Pack  = -1.0_DP
      ABC_IMD_W        = 0.0_DP
      DO iE3 = 1, nE3
        DO iE1 = 1, nE1
          nPack = 0
          DO iTh = 1, nThetaScattering
            IF ( E_minus_IMD(iTh, iE1, iE3) >= 0.0_DP ) THEN
              nPack = nPack + 1
              E_minus_IMD_Pack(nPack, iE1, iE3) = E_minus_IMD(iTh, iE1, iE3)
              E_plus_IMD_Pack(nPack, iE1, iE3)  = E_plus_IMD(iTh, iE1, iE3)
              ABC_IMD_W(nPack, 1, 1, iE1, iE3)  = wa_IMD(iTh, iE1, iE3) * A_IMD(iTh, 1, iE1, iE3)
              ABC_IMD_W(nPack, 2, 1, iE1, iE3)  = wa_IMD(iTh, iE1, iE3) * B_IMD(iTh, 1, iE1, iE3)
              ABC_IMD_W(nPack, 3, 1, iE1, iE3)  = wa_IMD(iTh, iE1, iE3) * C_IMD(iTh, 1, iE1, iE3)
              ABC_IMD_W(nPack, 1, 2, iE1, iE3)  = wa_IMD(iTh, iE1, iE3) * A_IMD(iTh, 2, iE1, iE3)
              ABC_IMD_W(nPack, 2, 2, iE1, iE3)  = wa_IMD(iTh, iE1, iE3) * B_IMD(iTh, 2, iE1, iE3)
              ABC_IMD_W(nPack, 3, 2, iE1, iE3)  = wa_IMD(iTh, iE1, iE3) * C_IMD(iTh, 2, iE1, iE3)
            END IF
          END DO
        END DO
      END DO
    END IF

    ! --- Preallocate collinear grids (generated ONCE, reused every call) ---
    ALLOCATE( xa_GLeg_ref(nE2_Lepton), wa_GLeg_ref(nE2_Lepton) )
    ALLOCATE( xa_GLag(nE2_Lepton),     wa_GLag(nE2_Lepton) )

    ! Canonical GL panel on [-1,1]; affine-mapped to [0,E1] at use time.
    CALL gauleg( -1.0d0, 1.0d0, xa_GLeg_ref, wa_GLeg_ref, nE2_Lepton )

    ! Raw Gauss-Laguerre (alpha=0) nodes/weights for int_0^inf e^{-x} g(x) dx.
    CALL gaulag( xa_GLag, wa_GLag, nE2_Lepton, 0.0d0 )

    ! This is to compute Distinct Is
    MassPairDistinct(i_em_em,1) = ElectronMass
    MassPairDistinct(i_em_em,2) = ElectronMass

    MassPairDistinct(i_ep_ep,1) = ElectronMass
    MassPairDistinct(i_ep_ep,2) = ElectronMass

    MassPairDistinct(i_mm_mm,1) = MuonMass
    MassPairDistinct(i_mm_mm,2) = MuonMass

    MassPairDistinct(i_mp_mp,1) = MuonMass
    MassPairDistinct(i_mp_mp,2) = MuonMass

    MassPairDistinct(i_em_mm,1) = ElectronMass
    MassPairDistinct(i_em_mm,2) = MuonMass

    MassPairDistinct(i_mm_em,1) = MuonMass
    MassPairDistinct(i_mm_em,2) = ElectronMass

    MassPairDistinct(i_ep_mp,1) = ElectronMass
    MassPairDistinct(i_ep_mp,2) = MuonMass

    MassPairDistinct(i_mp_ep,1) = MuonMass
    MassPairDistinct(i_mp_ep,2) = ElectronMass

    MassPairDistinct(i_IMD_m,1) = ElectronMass
    MassPairDistinct(i_IMD_m,2) = MuonMass
    MassPairDistinct(i_IMD_p,1) = ElectronMass
    MassPairDistinct(i_IMD_p,2) = MuonMass

    ! Now initialize Lambdas and map each process to the correct I
    nDistinctCases  = 0
    unique_cases(:) = -1
    DO iProcess = iProcessMin, iProcessMax
       ! Storing your index expression in a temporary variable to keep things scannable
       idx = iProcess - iProcessMin + 1

       CALL SelectLambdaFromProcessIndex( iProcess, &
                  lam1(idx), &
                  lam2(idx), &
                  lam3(idx))

       ! Notice that iDistinctMap is always called with the "True" iProcess
       CALL SelectiDistinctFromProcessIndex( iProcess, &
                  iDistinctMap(iProcess))

       current_val = iDistinctMap(iProcess)

       ! 2. Check if current_val is NOT present in the populated portion of unique_cases
       ! This basically looks at whether we have encountered current_val already, and if
       ! we have not, then increases nDistinctCases by 1.
       IF (.NOT. ANY(unique_cases(1:nDistinctCases) == current_val)) THEN
          nDistinctCases = nDistinctCases + 1
          unique_cases(nDistinctCases) = current_val
       END IF
    ENDDO

    ALLOCATE( ChosenToTrueCaseMap(nDistinctCases) )
    ! This is needed because in principle you might be needing Cases
    ! 3,4,5 for example (not sure if this specific combination can actually happend since
    ! user does not have complete freedom in choosing reactions, but can only
    ! choose iProcessMin and iProcessMas, cannot choose chunks by skipping reactions
    ! in between for example). But this part will work regardless
    DO iCase=1, nDistinctCases
      ChosenToTrueCaseMap(iCase) = unique_cases(iCase)
    ENDDO

    IF( PRESENT(Verbose_Option) )THEN
      IF( Verbose_Option ) &
        WRITE(*,*) 'Working with', nDistinctCases, 'Distinct Scattering Cases'
    END IF

#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET ENTER DATA MAP( to: xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$OMP   Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W, &
    !$OMP   Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W, &
    !$OMP   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$OMP   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$OMP   xa_GLag, wa_GLag, ChosenToTrueCaseMap, lam1, lam2, lam3 )
    !$OMP TARGET UPDATE TO( MassPairDistinct, iDistinctMap, &
    !$OMP   iProcessMin, iProcessMax, nE2_Lepton, nThetaScattering, nDistinctCases )
    IF( nE1 == nE3 )THEN
    !$OMP TARGET ENTER DATA MAP( to: ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$OMP   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( IncludeIMD )THEN
    !$OMP TARGET ENTER DATA MAP( to: xa_IMD, wa_IMD, A_IMD, B_IMD, C_IMD, &
    !$OMP   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$OMP   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#elif defined(WEAKLIB_OACC)
    !$ACC ENTER DATA COPYIN( xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$ACC   Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W, &
    !$ACC   Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W, &
    !$ACC   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$ACC   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$ACC   xa_GLag, wa_GLag, ChosenToTrueCaseMap, lam1, lam2, lam3 )
    !$ACC UPDATE DEVICE( MassPairDistinct, iDistinctMap, &
    !$ACC   iProcessMin, iProcessMax, nE2_Lepton, nThetaScattering, nDistinctCases )
    IF( nE1 == nE3 )THEN
    !$ACC ENTER DATA COPYIN( ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$ACC   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( IncludeIMD )THEN
    !$ACC ENTER DATA COPYIN( xa_IMD, wa_IMD, A_IMD, B_IMD, C_IMD, &
    !$ACC   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$ACC   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#endif


  END SUBROUTINE InitGeneralScatteringKernels

  SUBROUTINE BuildAdaptedAngularGrid( iKind, nTh, E1, E3, uMax, uNodes, wNodes )
    ! Builds a (T, Mu)-independent nTh-point quadrature rule for u = 1 - cos(theta)
    ! on (0, uMax] centered on each process's exact kinematic E_minus minimum u_*:
    !   iKind = 1: NES (e-e, m2=m_e), smooth asinh/sinh map centered at u_* = m_e*|E1-E3|/(E1*E3)
    !   iKind = 2: NMS (mu-mu, m2=m_mu), exact u_*-split quadratic map around u_* = m_mu*|E1-E3|/(E1*E3)
    !   iKind = 3: LFE (e->mu at (E1,E3)), smooth asinh/sinh map centered at D_* = m_mu*(E3-E1) + Q_mu_e
    !   iKind = 4: LFC (mu->e at (E1,E3)), identical to iKind=3 with (E1,E3) swapped so LFE(E1,E3) and
    !              LFC(E3,E1) share bit-identical angular nodes for fused F012z evaluation
    !   iKind = 5: IMD on (0, uMax], removes sqrt(uMax-u) endpoint singularity via u=uMax*(1-s^2)
    !              when uMax < 2 and applies smooth asinh/sinh clustering around u_*
    INTEGER,  INTENT(IN)  :: iKind, nTh
    REAL(DP), INTENT(IN)  :: E1, E3, uMax
    REAL(DP), INTENT(OUT) :: uNodes(nTh), wNodes(nTh)

    REAL(DP), PARAMETER :: dE_Ref_Scat    = 1.0_DP    ! Reference thermal curvature scale [MeV] for NES/LFE/LFC
    REAL(DP), PARAMETER :: dE_Ref_IMD     = 8.0_DP    ! Reference curvature scale [MeV] for IMD (avoids over-clustering at high T)
    REAL(DP), PARAMETER :: MinSigS_IMD    = 0.10_DP   ! Minimum stretched-s width for IMD on [0,1]
    REAL(DP), PARAMETER :: EdgeSplitEps   = 1.0e-6_DP ! Fractional edge threshold for NMS split vs single-sided map

    REAL(DP) :: xg(nTh), wg(nTh), xh(nTh), wh(nTh)
    REAL(DP) :: E1E3, Q_mu_e, s_minus_IMD, Dstar, uStar, sigmaU, curv
    REAL(DP) :: tMin, tMax, tv, sv, sStar, sigS, E_a, E_b
    INTEGER  :: k, n1, n2
    LOGICAL  :: HasSqrtEdge

    E1E3        = E1 * E3
    Q_mu_e      = 0.5_DP * ( MuonMass**2 - ElectronMass**2 )
    s_minus_IMD = 0.5_DP * ( MuonMass - ElectronMass )**2

    SELECT CASE ( iKind )
    CASE ( 1 )
      ! NES (m2 = ElectronMass): exact E_minus minimum at D_* = ElectronMass * |E1 - E3|
      Dstar = ElectronMass * ABS( E1 - E3 )
      uStar = MIN( uMax, MAX( 0.0_DP, Dstar / E1E3 ) )
      IF ( Dstar <= 1.0e-12_DP ) THEN
        sigmaU = MIN( 0.2_DP, 4.0_DP * ElectronMass * dE_Ref_Scat / E1E3 )
      ELSE
        sigmaU = SQRT( 2.0_DP * dE_Ref_Scat * Dstar * ( ABS( E1 - E3 ) + 2.0_DP * ElectronMass ) ) / E1E3
      END IF
      sigmaU = MIN( 0.5_DP * uMax, MAX( 1.0e-3_DP, sigmaU ) )
      tMin   = ASINH( ( 0.0_DP - uStar ) / sigmaU )
      tMax   = ASINH( ( uMax   - uStar ) / sigmaU )
      CALL gauleg( tMin, tMax, xg, wg, nTh )
      DO k = 1, nTh
        tv        = xg(k)
        uNodes(k) = uStar + sigmaU * SINH( tv )
        wNodes(k) = sigmaU * COSH( tv ) * wg(k)
      END DO

    CASE ( 2 )
      ! NMS (m2 = MuonMass): exact u_*-split quadratic map around D_* = MuonMass * |E1 - E3|
      Dstar = MuonMass * ABS( E1 - E3 )
      uStar = MIN( uMax, MAX( 0.0_DP, Dstar / E1E3 ) )
      IF ( uStar <= EdgeSplitEps * uMax ) THEN
        CALL gauleg( 0.0_DP, 1.0_DP, xg, wg, nTh )
        DO k = 1, nTh
          uNodes(k) = uMax * xg(k) * xg(k)
          wNodes(k) = 2.0_DP * uMax * xg(k) * wg(k)
        END DO
      ELSE IF ( uStar >= ( 1.0_DP - EdgeSplitEps ) * uMax ) THEN
        CALL gauleg( 0.0_DP, 1.0_DP, xg, wg, nTh )
        DO k = 1, nTh
          uNodes(k) = uMax * ( 1.0_DP - xg(k) * xg(k) )
          wNodes(k) = 2.0_DP * uMax * xg(k) * wg(k)
        END DO
      ELSE
        n1 = nTh / 2
        n2 = nTh - n1
        CALL gauleg( 0.0_DP, 1.0_DP, xg(1:n1), wg(1:n1), n1 )
        DO k = 1, n1
          uNodes(k) = uStar * ( 1.0_DP - xg(k) * xg(k) )
          wNodes(k) = 2.0_DP * uStar * xg(k) * wg(k)
        END DO
        CALL gauleg( 0.0_DP, 1.0_DP, xh(1:n2), wh(1:n2), n2 )
        DO k = 1, n2
          uNodes(n1 + k) = uStar + ( uMax - uStar ) * xh(k) * xh(k)
          wNodes(n1 + k) = 2.0_DP * ( uMax - uStar ) * xh(k) * wh(k)
        END DO
      END IF

    CASE ( 3, 4 )
      ! LFE(E1,E3) [iKind=3] and LFC(E3,E1) [iKind=4]: shared exact minimum at D_* = MuonMass*(E_b - E_a) + Q_mu_e
      IF ( iKind == 3 ) THEN
        E_a = E1; E_b = E3
      ELSE
        E_a = E3; E_b = E1
      END IF
      Dstar = MuonMass * ( E_b - E_a ) + Q_mu_e
      uStar = MIN( uMax, MAX( 0.0_DP, Dstar / E1E3 ) )
      IF ( Dstar > 0.0_DP .AND. Dstar < uMax * E1E3 ) THEN
        curv   = SQRT( ( E_a - E_b )**2 + 2.0_DP * Dstar )
        sigmaU = curv * SQRT( 2.0_DP * MuonMass * dE_Ref_Scat ) / E1E3
      ELSE IF ( Dstar <= 0.0_DP ) THEN
        sigmaU = ( ABS( E_a - E_b ) + MuonMass ) * dE_Ref_Scat / E1E3
      ELSE
        sigmaU = SQRT( ( E_a - E_b )**2 + 2.0_DP * uMax * E1E3 ) * SQRT( 2.0_DP * MuonMass * dE_Ref_Scat ) / E1E3
      END IF
      sigmaU = MIN( 0.5_DP * uMax, MAX( 1.0e-5_DP * uMax, sigmaU ) )
      tMin   = ASINH( ( 0.0_DP - uStar ) / sigmaU )
      tMax   = ASINH( ( uMax   - uStar ) / sigmaU )
      CALL gauleg( tMin, tMax, xg, wg, nTh )
      DO k = 1, nTh
        tv        = xg(k)
        uNodes(k) = uStar + sigmaU * SINH( tv )
        wNodes(k) = sigmaU * COSH( tv ) * wg(k)
      END DO

    CASE ( 5 )
      ! IMD on (0, uMax]: exact E_minus minimum at D_* = Q_mu_e - ElectronMass*(E1 + E3)
      Dstar       = Q_mu_e - ElectronMass * ( E1 + E3 )
      uStar       = MIN( uMax, MAX( 0.0_DP, Dstar / E1E3 ) )
      HasSqrtEdge = ( ( s_minus_IMD / E1E3 ) < 2.0_DP )
      IF ( Dstar > 0.0_DP .AND. Dstar < uMax * E1E3 ) THEN
        curv   = SQRT( MAX( 1.0e-12_DP, ( E1 + E3 )**2 - 2.0_DP * Dstar ) )
        sigmaU = curv * SQRT( 2.0_DP * ElectronMass * dE_Ref_IMD ) / E1E3
      ELSE
        sigmaU = MAX( 1.0e-4_DP * uMax, ( E1 + E3 ) * dE_Ref_IMD / E1E3 )
      END IF
      sigmaU = MIN( 0.5_DP * uMax, MAX( 1.0e-4_DP * uMax, sigmaU ) )
      IF ( HasSqrtEdge ) THEN
        sStar = SQRT( MAX( 0.0_DP, 1.0_DP - uStar / uMax ) )
        IF ( sStar < 1.0e-3_DP ) THEN
          sigS = SQRT( MIN( 0.25_DP, MAX( MinSigS_IMD * MinSigS_IMD, sigmaU / uMax ) ) )
        ELSE
          sigS = MIN( 0.5_DP, MAX( MinSigS_IMD, sigmaU / ( 2.0_DP * uMax * sStar ) ) )
        END IF
        tMin = ASINH( ( 0.0_DP - sStar ) / sigS )
        tMax = ASINH( ( 1.0_DP - sStar ) / sigS )
        CALL gauleg( tMin, tMax, xg, wg, nTh )
        DO k = 1, nTh
          tv        = xg(k)
          sv        = MIN( 1.0_DP, MAX( 0.0_DP, sStar + sigS * SINH( tv ) ) )
          uNodes(k) = uMax * ( 1.0_DP - sv * sv )
          wNodes(k) = 2.0_DP * uMax * sv * sigS * COSH( tv ) * wg(k)
        END DO
      ELSE
        sigmaU = MAX( 0.5_DP * MinSigS_IMD * uMax, sigmaU )
        tMin   = ASINH( ( 0.0_DP - uStar ) / sigmaU )
        tMax   = ASINH( ( uMax   - uStar ) / sigmaU )
        CALL gauleg( tMin, tMax, xg, wg, nTh )
        DO k = 1, nTh
          tv        = xg(k)
          uNodes(k) = uStar + sigmaU * SINH( tv )
          wNodes(k) = sigmaU * COSH( tv ) * wg(k)
        END DO
      END IF
    END SELECT
  END SUBROUTINE BuildAdaptedAngularGrid

  SUBROUTINE FinalizeGeneralScatteringKernels()

#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( delete: xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$OMP   Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W, &
    !$OMP   Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W, &
    !$OMP   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$OMP   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$OMP   xa_GLag, wa_GLag, ChosenToTrueCaseMap, lam1, lam2, lam3 )
    IF( ALLOCATED(ABC_LFC) )THEN
    !$OMP TARGET EXIT DATA MAP( delete: ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$OMP   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( ALLOCATED(A_IMD) )THEN
    !$OMP TARGET EXIT DATA MAP( delete: xa_IMD, wa_IMD, A_IMD, B_IMD, C_IMD, &
    !$OMP   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$OMP   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#elif defined(WEAKLIB_OACC)
    !$ACC EXIT DATA DELETE( xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$ACC   Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W, &
    !$ACC   Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W, &
    !$ACC   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$ACC   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$ACC   xa_GLag, wa_GLag, ChosenToTrueCaseMap, lam1, lam2, lam3 )
    IF( ALLOCATED(ABC_LFC) )THEN
    !$ACC EXIT DATA DELETE( ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$ACC   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( ALLOCATED(A_IMD) )THEN
    !$ACC EXIT DATA DELETE( xa_IMD, wa_IMD, A_IMD, B_IMD, C_IMD, &
    !$ACC   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$ACC   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#endif

    DEALLOCATE( lam1, lam2, lam3, xa_Scat, wa_Scat, A_Scat, B_Scat, C_Scat, ABC_LFE )
    DEALLOCATE( Scat_ActiveCount, E_minus_Scat_Pack, ABC_Scat_W )
    DEALLOCATE( Rev_ActiveCount, E_minus_Rev_Pack, ABC_Rev_W )
    IF ( ALLOCATED(ABC_LFC) ) THEN
      DEALLOCATE( ABC_LFC, E_minus_LFC, LFE_ActiveCount, E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    DEALLOCATE( E_minus_Scat, E_minus_Scat_Min, LegWeight_L01 )
    DEALLOCATE( xa_cos_theta, wa_cos_theta )
    DEALLOCATE( xa_GLeg_ref, wa_GLeg_ref, xa_GLag, wa_GLag )
    DEALLOCATE( ChosenToTrueCaseMap )
    IF ( ALLOCATED(A_IMD) ) THEN
      DEALLOCATE( xa_IMD, wa_IMD, A_IMD, B_IMD, C_IMD )
      DEALLOCATE( E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W )
      DEALLOCATE( E_minus_IMD_Min, IMD_ActiveCount )
    END IF

  END SUBROUTINE FinalizeGeneralScatteringKernels


  SUBROUTINE SelectiDistinctFromProcessIndex(ProcessIndex, iDistinct)

    ! Same structure as SelectLambdaFromProcessIndex

    INTEGER, INTENT(IN)  :: ProcessIndex
    INTEGER, INTENT(OUT) :: iDistinct

    SELECT CASE(ProcessIndex)
    ! ============================================================
    ! ELASTIC NC SCATTERING ONLY (same in/out flavor): 1..24
    ! ============================================================

    ! 1) nu_e + e-
    CASE(1); iDistinct = i_em_em
    ! 2) nu_e + e+
    CASE(2); iDistinct = i_ep_ep
    ! 3) nu_bar_e + e-
    CASE(3); iDistinct = i_em_em
    ! 4) nu_bar_e + e+
    CASE(4); iDistinct = i_ep_ep

    ! 5) nu_mu + e-
    CASE(5); iDistinct = i_em_em
    ! 6) nu_mu + e+
    CASE(6); iDistinct = i_ep_ep
    ! 7) nu_bar_mu + e-
    CASE(7); iDistinct = i_em_em
    ! 8) nu_bar_mu + e+
    CASE(8); iDistinct = i_ep_ep

    ! 9) nu_tau + e-
    CASE(9); iDistinct = i_em_em
    ! 10) nu_tau + e+
    CASE(10); iDistinct = i_ep_ep
    ! 11) nu_bar_tau + e-
    CASE(11); iDistinct = i_em_em
    ! 12) nu_bar_tau + e+
    CASE(12); iDistinct = i_ep_ep

    ! 13) nu_e + mu-
    CASE(13); iDistinct = i_mm_mm
    ! 14) nu_e + mu+
    CASE(14); iDistinct = i_mp_mp
    ! 15) nu_bar_e + mu-
    CASE(15); iDistinct = i_mm_mm
    ! 16) nu_bar_e + mu+
    CASE(16); iDistinct = i_mp_mp

    ! 17) nu_mu + mu-
    CASE(17); iDistinct = i_mm_mm
    ! 18) nu_mu + mu+
    CASE(18); iDistinct = i_mp_mp
    ! 19) nu_bar_mu + mu-
    CASE(19); iDistinct = i_mm_mm
    ! 20) nu_bar_mu + mu+
    CASE(20); iDistinct = i_mp_mp

    ! 21) nu_tau + mu-
    CASE(21); iDistinct = i_mm_mm
    ! 22) nu_tau + mu+
    CASE(22); iDistinct = i_mp_mp
    ! 23) nu_bar_tau + mu-
    CASE(23); iDistinct = i_mm_mm
    ! 24) nu_bar_tau + mu+
    CASE(24); iDistinct = i_mp_mp

    ! ============================================================
    ! INELASTIC FLAVOR EXCHANGE (LFE) & CONVERSION (LFC): 25..32
    ! ============================================================

    ! LFE (t-channel W-exchange)
    ! 25) nu_mu + e- -> nu_e + mu-
    CASE(25); iDistinct = i_em_mm
    ! 26) nu_e + mu- -> nu_mu + e-
    CASE(26); iDistinct = i_mm_em
    ! 27) nu_bar_mu + e+ -> nu_bar_e + mu+
    CASE(27); iDistinct = i_ep_mp
    ! 28) nu_bar_e + mu+ -> nu_bar_mu + e+
    CASE(28); iDistinct = i_mp_ep

    ! LFC (s-channel W-exchange)
    ! 29) nu_mu + mu+ -> nu_e + e+
    CASE(29); iDistinct = i_mp_ep
    ! 30) nu_e + e+ -> nu_mu + mu+
    CASE(30); iDistinct = i_ep_mp
    ! 31) nu_bar_mu + mu- -> nu_bar_e + e-
    CASE(31); iDistinct = i_mm_em
    ! 32) nu_bar_e + e- -> nu_bar_mu + mu-
    CASE(32); iDistinct = i_em_mm

    CASE(33); iDistinct = i_IMD_m
    CASE(34); iDistinct = i_IMD_p

    CASE DEFAULT
      iDistinct = 0
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      BLOCK
        USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
        INTEGER :: AbortStatus
        WRITE(*,*) 'Error: Unrecognized ProcessIndex: ', ProcessIndex
        CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
      END BLOCK
#endif
    END SELECT

  END SUBROUTINE SelectiDistinctFromProcessIndex

  SUBROUTINE CalculateAllPhout( iE1, iE3, E1, E3, T, Mu_e, Mu_mu, Phout, nL, ProcessMask_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER , INTENT(IN)  :: iE1, iE3
    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu
    REAL(DP), INTENT(OUT) :: Phout(iProcessMax - iProcessMin + 1, nL)
    INTEGER , INTENT(IN)  :: nL
    LOGICAL, INTENT(IN), OPTIONAL :: ProcessMask_Option(iProcessMax - iProcessMin + 1)

    REAL(DP) :: InvT, T2, T3, xMu_l2, xMu_l4, eta, eta_prime, xi, fg, wTh, ScaleL
    REAL(DP) :: Em, Ep, I0v, I1v, I2v, I0m, I1m, I2m, I0p, I1p, I2p
    REAL(DP) :: R1v, R2v, R3v, sR1, sR2, sR3, Pl_mu, costh
    INTEGER  :: iTh, iL, iProcess, idx, iTrueCase, iCase, Index2, Index4, iMP
    LOGICAL  :: IsSmallXi

    ! Arrays to hold the integrated components for the distinct cases ONLY (fixed stack sizes for GPU offload)
    INTEGER, PARAMETER :: nLMax_Phout = 16
    REAL(DP) :: Int_R1(nDistinctCasesMax, nLMax_Phout)
    REAL(DP) :: Int_R2(nDistinctCasesMax, nLMax_Phout)
    REAL(DP) :: Int_R3(nDistinctCasesMax, nLMax_Phout)
    REAL(DP) :: ChemPotPairDistinct(nDistinctCasesMax, 2)
    LOGICAL  :: NeedCase(nDistinctCasesMax), Wanted(iProcessMax_Default)
    INTEGER  :: nProcLoc

    Phout    = 0.0_DP
    nProcLoc = iProcessMax - iProcessMin + 1
    IF( nL < 1 .OR. nL > nLMax_Phout .OR. nProcLoc < 1 .OR. nProcLoc > iProcessMax_Default ) RETURN
    Int_R1(:, 1:nL) = 0.0_DP
    Int_R2(:, 1:nL) = 0.0_DP
    Int_R3(:, 1:nL) = 0.0_DP
    NeedCase = .FALSE.
    Wanted(1:nProcLoc) = .TRUE.
    IF( PRESENT(ProcessMask_Option) ) Wanted(1:nProcLoc) = ProcessMask_Option(1:nProcLoc)
    IF( .NOT. ANY(Wanted(1:nProcLoc)) ) RETURN
    DO iProcess = iProcessMin, iProcessMax
      idx = iProcess - iProcessMin + 1
      IF( Wanted(idx) ) NeedCase(iDistinctMap(iProcess)) = .TRUE.
    END DO

    InvT = 1.0_DP / T
    T2   = T * T
    T3   = T2 * T
    CALL SetChemPotDistinctCases( Mu_e, Mu_mu, ChemPotPairDistinct )

    ! -------------------------------------------------------------------
    ! 1. Perform the angular integration over ACTIVE distinct cases ONLY
    !    with case invariants hoisted outside the stride-1 iTh loop.
    ! -------------------------------------------------------------------
    DO iCase = 1, nDistinctCases
      iTrueCase = ChosenToTrueCaseMap(iCase)
      IF( .NOT. NeedCase(iTrueCase) ) CYCLE

      xMu_l2 = ChemPotPairDistinct(iTrueCase, 1)
      xMu_l4 = ChemPotPairDistinct(iTrueCase, 2)

      IF( iTrueCase == i_IMD_m .OR. iTrueCase == i_IMD_p )THEN
        IF( IMD_ActiveCount(iE1, iE3) == 0 ) CYCLE
        eta       = xMu_l2 * InvT
        eta_prime = ( -E3 - E1 + xMu_l4 ) * InvT
        IF( MAX(eta, eta_prime) - E_minus_IMD_Min(iE1, iE3) * InvT < Direct_UnderflowCut ) CYCLE
        xi        = eta_prime - eta
        IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
        IF( IsSmallXi )THEN
          fg = 0.0_DP
        ELSE
          fg = Eval_f_gamma( xi )
          IF( fg == 0.0_DP ) CYCLE
        END IF

        IF( nL == 1 )THEN
          sR1 = 0.0_DP
          sR2 = 0.0_DP
          DO iTh = 1, nThetaScattering
            Em = E_minus_IMD(iTh, iE1, iE3)
            IF( Em < 0.0_DP ) CYCLE
            Ep = E_plus_IMD(iTh, iE1, iE3)
            CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, I0m, I1m, I2m )
            CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, I0p, I1p, I2p )
            wTh = wa_IMD(iTh, iE1, iE3)
            I0v = ( I0m - I0p ) * wTh
            I1v = ( I1m - I1p ) * wTh
            I2v = ( I2m - I2p ) * wTh
            sR1 = sR1 + A_IMD(iTh, 1, iE1, iE3)*I2v + B_IMD(iTh, 1, iE1, iE3)*I1v + C_IMD(iTh, 1, iE1, iE3)*I0v
            sR2 = sR2 + A_IMD(iTh, 2, iE1, iE3)*I2v + B_IMD(iTh, 2, iE1, iE3)*I1v + C_IMD(iTh, 2, iE1, iE3)*I0v
          END DO
          Int_R1(iTrueCase, 1) = sR1
          Int_R2(iTrueCase, 1) = sR2
        ELSE
          DO iTh = 1, nThetaScattering
            Em = E_minus_IMD(iTh, iE1, iE3)
            IF( Em < 0.0_DP ) CYCLE
            Ep = E_plus_IMD(iTh, iE1, iE3)
            CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, I0m, I1m, I2m )
            CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, I0p, I1p, I2p )
            I0v = I0m - I0p
            I1v = I1m - I1p
            I2v = I2m - I2p
            R1v = A_IMD(iTh, 1, iE1, iE3)*I2v + B_IMD(iTh, 1, iE1, iE3)*I1v + C_IMD(iTh, 1, iE1, iE3)*I0v
            R2v = A_IMD(iTh, 2, iE1, iE3)*I2v + B_IMD(iTh, 2, iE1, iE3)*I1v + C_IMD(iTh, 2, iE1, iE3)*I0v
            costh = xa_IMD(iTh, iE1, iE3)
            wTh   = wa_IMD(iTh, iE1, iE3)
            DO iL = 1, nL
              IF( iL == 1 )THEN
                Pl_mu = wTh
              ELSE IF( iL == 2 )THEN
                Pl_mu = costh * wTh
              ELSE
                Pl_mu = LegendrePolynomial(iL - 1, costh) * wTh
              END IF
              Int_R1(iTrueCase, iL) = Int_R1(iTrueCase, iL) + R1v * Pl_mu
              Int_R2(iTrueCase, iL) = Int_R2(iTrueCase, iL) + R2v * Pl_mu
            END DO
          END DO
        END IF

      ELSE

        SELECT CASE( iTrueCase )
        CASE( i_em_em, i_ep_ep )
          iMP = 1
          Index2 = iABC_el
          Index4 = iABC_el
        CASE( i_mm_mm, i_mp_mp )
          iMP = 2
          Index2 = iABC_mu
          Index4 = iABC_mu
        CASE( i_em_mm, i_ep_mp )
          iMP = 3
          Index2 = iABC_el
          Index4 = iABC_mu
        CASE( i_mm_em, i_mp_ep )
          iMP = 4
          Index2 = iABC_mu
          Index4 = iABC_el
        END SELECT

        eta       = xMu_l2 * InvT
        eta_prime = ( E3 - E1 + xMu_l4 ) * InvT
        IF( E_minus_Scat_Min(iMP, iE1, iE3) > 0.5_DP * HUGE(1.0_DP) ) CYCLE
        IF( MAX(eta, eta_prime) - E_minus_Scat_Min(iMP, iE1, iE3) * InvT < Direct_UnderflowCut ) CYCLE
        xi        = eta_prime - eta
        IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
        IF( IsSmallXi )THEN
          fg = 0.0_DP
        ELSE
          fg = Eval_f_gamma( xi )
          IF( fg == 0.0_DP ) CYCLE
        END IF

        IF( nL == 1 )THEN
          sR1 = 0.0_DP
          sR2 = 0.0_DP
          sR3 = 0.0_DP
          DO iTh = 1, nThetaScattering
            Em = E_minus_Scat(iTh, iMP, iE1, iE3)
            IF( Em < 0.0_DP ) CYCLE
            CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, I0v, I1v, I2v )
            wTh = wa_Scat(iTh, iMP, iE1, iE3)
            I0v = I0v * wTh
            I1v = I1v * wTh
            I2v = I2v * wTh
            sR1 = sR1 + A_Scat(iTh, 1, iMP, iE1, iE3)*I2v &
                      + B_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I1v &
                      + C_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I0v
            sR2 = sR2 + A_Scat(iTh, 2, iMP, iE1, iE3)*I2v &
                      + B_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I1v &
                      + C_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I0v
            sR3 = sR3 + C_Scat(iTh, 3, Index2, Index4, iE1, iE3)*I0v
          END DO
          Int_R1(iTrueCase, 1) = sR1
          Int_R2(iTrueCase, 1) = sR2
          Int_R3(iTrueCase, 1) = sR3
        ELSE
          DO iTh = 1, nThetaScattering
            Em = E_minus_Scat(iTh, iMP, iE1, iE3)
            IF( Em < 0.0_DP ) CYCLE
            CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, I0v, I1v, I2v )
            R1v = A_Scat(iTh, 1, iMP, iE1, iE3)*I2v &
                + B_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I1v &
                + C_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I0v
            R2v = A_Scat(iTh, 2, iMP, iE1, iE3)*I2v &
                + B_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I1v &
                + C_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I0v
            R3v = C_Scat(iTh, 3, Index2, Index4, iE1, iE3)*I0v
            costh = xa_Scat(iTh, iMP, iE1, iE3)
            wTh   = wa_Scat(iTh, iMP, iE1, iE3)
            DO iL = 1, nL
              IF( iL == 1 )THEN
                Pl_mu = wTh
              ELSE IF( iL == 2 )THEN
                Pl_mu = costh * wTh
              ELSE
                Pl_mu = LegendrePolynomial(iL - 1, costh) * wTh
              END IF
              Int_R1(iTrueCase, iL) = Int_R1(iTrueCase, iL) + R1v * Pl_mu
              Int_R2(iTrueCase, iL) = Int_R2(iTrueCase, iL) + R2v * Pl_mu
              Int_R3(iTrueCase, iL) = Int_R3(iTrueCase, iL) + R3v * Pl_mu
            END DO
          END DO
        END IF

      END IF
    END DO

    ! -------------------------------------------------------------------
    ! 2. Map the integrated distinct cases back to the full iProcess array
    ! -------------------------------------------------------------------
    DO iL = 1, nL
      ScaleL = conv_fac * ( REAL(iL - 1, DP) + 0.5_DP )
      DO iProcess = iProcessMin, iProcessMax
        idx = iProcess - iProcessMin + 1
        IF( .NOT. Wanted(idx) ) CYCLE
        iTrueCase = iDistinctMap(iProcess)
        Phout(idx, iL) = ( lam1(idx) * Int_R1(iTrueCase, iL) &
                         + lam2(idx) * Int_R2(iTrueCase, iL) &
                         + lam3(idx) * Int_R3(iTrueCase, iL) ) * ScaleL
        IF( iL == 1 ) Phout(idx, 1) = MAX( Phout(idx, 1), 0.0_DP )
      END DO
    END DO

  END SUBROUTINE CalculateAllPhout


  SUBROUTINE CalculateGeneralLeptonKernels_L0 &
    ( EnergyMeV, nE, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, Scattering, Flavor )
    ! Host-CPU evaluator for all enabled direct (on-the-fly) zeroth-moment general-lepton kernels
    ! over the full (nE, nE) energy grid at a single thermodynamic state (T, Mu_e, Mu_mu) [MeV]
    ! by looping over independent energy rows iE3 = 1..nE.
    ! GPU offload uses CalculateGeneralLeptonKernelPair_L0 instead.
    INTEGER,  INTENT(IN)    :: nE, nS
    REAL(DP), INTENT(IN)    :: EnergyMeV(nE), T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)    :: DirectEnabled(5)
    REAL(DP), INTENT(INOUT) :: Scattering(nE, nE, nS, 2)
    REAL(DP), INTENT(INOUT) :: Flavor(nE, nE, 2, 3)

    INTEGER :: iE3

    IF( .NOT. ANY(DirectEnabled) ) RETURN
    DO iE3 = 1, nE
      CALL CalculateGeneralLeptonKernelRow_L0 &
        ( iE3, EnergyMeV, nE, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, Scattering, Flavor )
    END DO
  END SUBROUTINE CalculateGeneralLeptonKernels_L0


  SUBROUTINE CalculateGeneralLeptonKernelRow_L0 &
    ( iE3, EnergyMeV, nE, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, Scattering, Flavor )
    ! Host-CPU evaluator for one energy row iE3 (1..nE) of all enabled direct (on-the-fly)
    ! zeroth-moment general-lepton kernels at a single thermodynamic state (T, Mu_e, Mu_mu) [MeV]:
    !   DirectEnabled(1): NES (e-, e+ upper triangle iE1 >= iE3 -> Scattering(iE3,iE1,1:nS,1))
    !   DirectEnabled(2): NMS (mu-, mu+ upper triangle iE1 >= iE3 -> Scattering(iE3,iE1,1:nS,2))
    !   DirectEnabled(3): LFE (processes 25, 27, R1-only -> Flavor(iE1,iE3,1:2,1))
    !   DirectEnabled(4): LFC (processes 29, 31, R2-only -> Flavor(iE3,iE1,1:2,2) if fused, else (iE1,iE3))
    !   DirectEnabled(5): IMD (processes 33, 34, disjoint unordered pairs with MIN(a,b)=iE3 -> Flavor(:,:,1:2,3))
    ! Every output element is uniquely owned by a single iE3, enabling race-free
    ! COLLAPSE(2) (iE3, iSub) execution on GPU while remaining bit-for-bit identical to CPU.
    INTEGER,  INTENT(IN)    :: iE3, nE, nS
    REAL(DP), INTENT(IN)    :: EnergyMeV(nE), T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)    :: DirectEnabled(5)
    REAL(DP), INTENT(INOUT) :: Scattering(nE, nE, nS, 2)
    REAL(DP), INTENT(INOUT) :: Flavor(nE, nE, 2, 3)

    INTEGER,  PARAMETER :: nThetaBufMax = 64
    REAL(DP), PARAMETER :: ConjBathUnderflowGap = 65.0_DP ! exp(-65) ~ 5.9e-29 << eps_mach
    REAL(DP) :: InvT, T2, T3, MuE_T, MuM_T, Scale0, dE_T, SumE_T
    REAL(DP) :: eta1, etap1, eta2, etap2, xi, fg, fg2, wTh, Em, Ep, zMaxA, zMaxB
    REAL(DP) :: I0v, I1v, I2v, I0m, I1m, I2m, I0p, I1p, I2p
    REAL(DP) :: I0w(nThetaBufMax), I1w(nThetaBufMax), I2w(nThetaBufMax)
    REAL(DP) :: I0w2(nThetaBufMax), I1w2(nThetaBufMax), I2w2(nThetaBufMax)
    REAL(DP) :: R1a, R2a, R3a, R1b, R2b, R3b, Val1, Val2, LamScale, LamScale2
    INTEGER  :: nTh, iE1, iTh, iS, iProcess, idx1, idx2, iPart, iMP, iIdx, iCh
    LOGICAL  :: IsSmallXi, ActiveA, ActiveB, UseRowBuf

    IF( .NOT. ANY(DirectEnabled) ) RETURN

    nTh       = nThetaScattering
    UseRowBuf = ( nTh <= nThetaBufMax )
    InvT      = 1.0_DP / T
    T2        = T * T
    T3        = T2 * T
    MuE_T     = Mu_e * InvT
    MuM_T     = Mu_mu * InvT
    Scale0    = 0.5_DP * conv_fac * NativeKernelScale

    ! -------------------------------------------------------------------
    ! 1 & 2. Elastic charged-lepton scattering: NES (iPart=1) and NMS (iPart=2)
    !        Only upper triangle iE1 >= iE3 is needed; l- and l+ share
    !        Boltzmann angular contractions and single-EXP Fukushima FD.
    ! -------------------------------------------------------------------
    DO iPart = 1, 2
      IF( .NOT. DirectEnabled(iPart) ) CYCLE
      DO iE1 = iE3, nE
        IF( Scat_ActiveCount(iPart, iE1, iE3) == 0 ) CYCLE
        dE_T = ( EnergyMeV(iE3) - EnergyMeV(iE1) ) * InvT
        Em   = E_minus_Scat_Min(iPart, iE1, iE3) * InvT
        CALL EvalDirectScat_FusedPair &
          ( iPart, iE1, iE3, nTh, nS, Em, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, Scale0, &
            Scattering(iE3, iE1, 1:nS, iPart) )
      END DO
    END DO

    ! -------------------------------------------------------------------
    ! 3 & 4. LFE (25, 27; R1-only) and LFC (29, 31; R2-only).
    !    When both are enabled and nTh <= nThetaBufMax, fuse conjugate pairs
    !    and both chiralities (sharing Boltzmann angular exponentials and
    !    weight-baked packed angular arrays).
    ! -------------------------------------------------------------------
    IF( DirectEnabled(3) .AND. DirectEnabled(4) .AND. UseRowBuf )THEN
      LamScale  = lam1(25 - iProcessMin + 1) * Scale0
      LamScale2 = lam2(29 - iProcessMin + 1) * Scale0
      DO iE1 = 1, nE
        IF( LFE_ActiveCount(iE1, iE3) == 0 ) CYCLE
        dE_T = ( EnergyMeV(iE3) - EnergyMeV(iE1) ) * InvT
        Em   = E_minus_Scat_Min(3, iE1, iE3) * InvT
        CALL EvalDirectLFELFC_FusedPair &
          ( iE1, iE3, nTh, Em, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, LamScale, LamScale2, &
            Flavor(iE1, iE3, 1, 1), Flavor(iE1, iE3, 2, 1), &
            Flavor(iE3, iE1, 1, 2), Flavor(iE3, iE1, 2, 2) )
      END DO
    ELSE
      IF( DirectEnabled(3) )THEN
        LamScale = lam1(25 - iProcessMin + 1) * Scale0
        DO iE1 = 1, nE
          IF( E_minus_Scat_Min(3, iE1, iE3) > 0.5_DP * HUGE(1.0_DP) ) CYCLE
          dE_T = ( EnergyMeV(iE3) - EnergyMeV(iE1) ) * InvT
          Em   = E_minus_Scat_Min(3, iE1, iE3) * InvT

          DO iCh = 1, 2
            IF( iCh == 1 )THEN
              eta1  =  MuE_T
              etap1 =  MuM_T + dE_T
            ELSE
              eta1  = -MuE_T
              etap1 = -MuM_T + dE_T
            END IF
            IF( MAX(eta1, etap1) - Em < Direct_UnderflowCut ) CYCLE
            xi        = etap1 - eta1
            IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
            IF( IsSmallXi )THEN
              fg = 0.0_DP
            ELSE
              fg = Eval_f_gamma( xi )
              IF( fg == 0.0_DP ) CYCLE
            END IF

            R1a = 0.0_DP
            IF( UseRowBuf )THEN
              CALL Compute_Is_Integrals_Row &
                ( nTh, E_minus_Scat(:, 3, iE1, iE3), wa_Scat(:, 3, iE1, iE3), InvT, T, T2, T3, &
                  eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
              DO iTh = 1, nTh
                R1a = R1a + A_Scat(iTh, 1, 3, iE1, iE3)*I2w(iTh) &
                          + B_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I1w(iTh) &
                          + C_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I0w(iTh)
              END DO
            ELSE
              DO iTh = 1, nTh
                Ep = E_minus_Scat(iTh, 3, iE1, iE3)
                IF( Ep < 0.0_DP ) CYCLE
                CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
                wTh = wa_Scat(iTh, 3, iE1, iE3)
                R1a = R1a + wTh * ( A_Scat(iTh, 1, 3, iE1, iE3)*I2v &
                                  + B_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I1v &
                                  + C_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I0v )
              END DO
            END IF
            Flavor(iE1, iE3, iCh, 1) = MAX( 0.0_DP, R1a * LamScale )
          END DO
        END DO
      END IF

      IF( DirectEnabled(4) )THEN
        LamScale = lam2(29 - iProcessMin + 1) * Scale0
        DO iE1 = 1, nE
          IF( E_minus_Scat_Min(4, iE1, iE3) > 0.5_DP * HUGE(1.0_DP) ) CYCLE
          dE_T = ( EnergyMeV(iE3) - EnergyMeV(iE1) ) * InvT
          Em   = E_minus_Scat_Min(4, iE1, iE3) * InvT

          DO iCh = 1, 2
            IF( iCh == 1 )THEN
              ! Process 29: nu_mu + mu+ -> nu_e + e+ (i_mp_ep)
              eta1  = -MuM_T
              etap1 = -MuE_T + dE_T
            ELSE
              ! Process 31: nu_bar_mu + mu- -> nu_bar_e + e- (i_mm_em)
              eta1  =  MuM_T
              etap1 =  MuE_T + dE_T
            END IF
            IF( MAX(eta1, etap1) - Em < Direct_UnderflowCut ) CYCLE
            xi        = etap1 - eta1
            IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
            IF( IsSmallXi )THEN
              fg = 0.0_DP
            ELSE
              fg = Eval_f_gamma( xi )
              IF( fg == 0.0_DP ) CYCLE
            END IF

            R2a = 0.0_DP
            IF( UseRowBuf )THEN
              CALL Compute_Is_Integrals_Row &
                ( nTh, E_minus_Scat(:, 4, iE1, iE3), wa_Scat(:, 4, iE1, iE3), InvT, T, T2, T3, &
                  eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
              DO iTh = 1, nTh
                R2a = R2a + A_Scat(iTh, 2, 4, iE1, iE3)*I2w(iTh) &
                          + B_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I1w(iTh) &
                          + C_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I0w(iTh)
              END DO
            ELSE
              DO iTh = 1, nTh
                Ep = E_minus_Scat(iTh, 4, iE1, iE3)
                IF( Ep < 0.0_DP ) CYCLE
                CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
                wTh = wa_Scat(iTh, 4, iE1, iE3)
                R2a = R2a + wTh * ( A_Scat(iTh, 2, 4, iE1, iE3)*I2v &
                                  + B_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I1v &
                                  + C_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I0v )
              END DO
            END IF
            Flavor(iE1, iE3, iCh, 2) = MAX( 0.0_DP, R2a * LamScale )
          END DO
        END DO
      END IF
    END IF

    ! -------------------------------------------------------------------
    ! 5. IMD (processes 33 -> i_IMD_m, 34 -> i_IMD_p; lam2 = lam2_LFC, lam1=lam3=0)
    !    Exact (iE1, iE3) <-> (iE3, iE1) symmetry: looping over iE1 >= iE3
    !    evaluates both (iE1,iE3) and (iE3,iE1) and is pairwise disjoint across iE3.
    ! -------------------------------------------------------------------
    IF( DirectEnabled(5) )THEN
      LamScale = lam2(33 - iProcessMin + 1) * Scale0
      DO iE1 = iE3, nE
        IF( IMD_ActiveCount(iE1, iE3) == 0 ) CYCLE
        SumE_T = ( EnergyMeV(iE1) + EnergyMeV(iE3) ) * InvT
        Em     = E_minus_IMD_Min(iE1, iE3) * InvT
        IF( UseRowBuf )THEN
          IF( iE1 == iE3 )THEN
            CALL EvalDirectIMD_FusedPair &
              ( iE1, iE3, nTh, .FALSE., Em, InvT, T, T2, T3, MuE_T, MuM_T, SumE_T, LamScale, &
                Flavor(iE1, iE1, 1, 3), Flavor(iE1, iE1, 2, 3), R1a, R2a )
          ELSE
            CALL EvalDirectIMD_FusedPair &
              ( iE1, iE3, nTh, .TRUE., Em, InvT, T, T2, T3, MuE_T, MuM_T, SumE_T, LamScale, &
                Flavor(iE1, iE3, 1, 3), Flavor(iE1, iE3, 2, 3), &
                Flavor(iE3, iE1, 1, 3), Flavor(iE3, iE1, 2, 3) )
          END IF
        ELSE
          DO iCh = 1, 2
            IF( iCh == 1 )THEN
              eta1  =  MuE_T
              etap1 =  MuM_T - SumE_T
            ELSE
              eta1  = -MuE_T
              etap1 = -MuM_T - SumE_T
            END IF
            IF( MAX(eta1, etap1) - Em < Direct_UnderflowCut ) CYCLE
            xi        = etap1 - eta1
            IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
            IF( IsSmallXi )THEN
              fg = 0.0_DP
            ELSE
              fg = Eval_f_gamma( xi )
              IF( fg == 0.0_DP ) CYCLE
            END IF
            R1a = 0.0_DP
            R2a = 0.0_DP
            DO iTh = 1, nTh
              Ep = E_minus_IMD(iTh, iE1, iE3)
              IF( Ep < 0.0_DP ) CYCLE
              CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0m, I1m, I2m )
              CALL Compute_Is_Integrals_Pre( E_plus_IMD(iTh, iE1, iE3) * InvT, &
                                             T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0p, I1p, I2p )
              wTh = wa_IMD(iTh, iE1, iE3)
              I0v = ( I0m - I0p ) * wTh
              I1v = ( I1m - I1p ) * wTh
              I2v = ( I2m - I2p ) * wTh
              IF( iE1 /= iE3 )THEN
                R1a = R1a + A_IMD(iTh, 1, iE1, iE3)*I2v + B_IMD(iTh, 1, iE1, iE3)*I1v + C_IMD(iTh, 1, iE1, iE3)*I0v
              END IF
              R2a = R2a + A_IMD(iTh, 2, iE1, iE3)*I2v + B_IMD(iTh, 2, iE1, iE3)*I1v + C_IMD(iTh, 2, iE1, iE3)*I0v
            END DO
            Flavor(iE1, iE3, iCh, 3) = MAX( 0.0_DP, R2a * LamScale )
            IF( iE1 /= iE3 ) Flavor(iE3, iE1, iCh, 3) = MAX( 0.0_DP, R1a * LamScale )
          END DO
        END IF
      END DO
    END IF

  END SUBROUTINE CalculateGeneralLeptonKernelRow_L0


  SUBROUTINE CalculateGeneralLeptonScatIMDPair_L0 &
    ( iE1, iE3, E1, E3, nS, T, Mu_e, Mu_mu, EnableNES, EnableNMS, EnableIMD, &
      NativeKernelScale, ScatPair, IMD_Pair, IMD_TransPair )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates enabled upper-triangle (iE1 >= iE3) direct zeroth-moment kernels
    ! for NES, NMS, and IMD at a single energy pair (iE1, iE3) and state (T, Mu_e, Mu_mu) [MeV].
    ! Designed for race-free packed upper-triangle GPU dispatch without idle lower-triangle lanes.
    INTEGER,  INTENT(IN)  :: iE1, iE3, nS
    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)  :: EnableNES, EnableNMS, EnableIMD
    REAL(DP), INTENT(OUT) :: ScatPair(6, 2)
    REAL(DP), INTENT(OUT) :: IMD_Pair(2), IMD_TransPair(2)

    INTEGER  :: nTh
    REAL(DP) :: InvT, T2, T3, MuE_T, MuM_T, Scale0, dE_T, SumE_T, Em, LamScale

    ScatPair      = 0.0_DP
    IMD_Pair      = 0.0_DP
    IMD_TransPair = 0.0_DP
    IF( iE1 < iE3 ) RETURN
    IF( .NOT. ( EnableNES .OR. EnableNMS .OR. EnableIMD ) ) RETURN

    nTh    = nThetaScattering
    InvT   = 1.0_DP / T
    T2     = T * T
    T3     = T2 * T
    MuE_T  = Mu_e * InvT
    MuM_T  = Mu_mu * InvT
    Scale0 = 0.5_DP * conv_fac * NativeKernelScale
    dE_T   = ( E3 - E1 ) * InvT

    IF( EnableNES .AND. Scat_ActiveCount(1, iE1, iE3) > 0 )THEN
      Em = E_minus_Scat_Min(1, iE1, iE3) * InvT
      CALL EvalDirectScat_FusedPair &
        ( 1, iE1, iE3, nTh, nS, Em, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, Scale0, ScatPair(1:nS, 1) )
    END IF

    IF( EnableNMS .AND. Scat_ActiveCount(2, iE1, iE3) > 0 )THEN
      Em = E_minus_Scat_Min(2, iE1, iE3) * InvT
      CALL EvalDirectScat_FusedPair &
        ( 2, iE1, iE3, nTh, nS, Em, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, Scale0, ScatPair(1:nS, 2) )
    END IF

    IF( EnableIMD .AND. IMD_ActiveCount(iE1, iE3) > 0 )THEN
      LamScale = lam2(33 - iProcessMin + 1) * Scale0
      SumE_T   = ( E1 + E3 ) * InvT
      Em       = E_minus_IMD_Min(iE1, iE3) * InvT
      CALL EvalDirectIMD_FusedPair &
        ( iE1, iE3, nTh, (iE1 /= iE3), Em, InvT, T, T2, T3, MuE_T, MuM_T, SumE_T, LamScale, &
          IMD_Pair(1), IMD_Pair(2), IMD_TransPair(1), IMD_TransPair(2) )
    END IF
  END SUBROUTINE CalculateGeneralLeptonScatIMDPair_L0


  SUBROUTINE CalculateGeneralLeptonLFELFCPair_L0 &
    ( iE1, iE3, E1, E3, T, Mu_e, Mu_mu, EnableLFE, EnableLFC, NativeKernelScale, &
      LFE_Pair, LFC_Pair, LFC_IsTransposed )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates enabled direct zeroth-moment LFE (25, 27) and LFC (29, 31) kernels
    ! for a single (iE1, iE3) energy pair at state (T, Mu_e, Mu_mu) [MeV].
    ! Race-free for COLLAPSE(3) (iE1, iE3, iX) GPU dispatch with reduced register pressure.
    INTEGER,  INTENT(IN)  :: iE1, iE3
    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)  :: EnableLFE, EnableLFC
    REAL(DP), INTENT(OUT) :: LFE_Pair(2), LFC_Pair(2)
    LOGICAL,  INTENT(OUT) :: LFC_IsTransposed

    INTEGER  :: nTh, nPack, iCh
    REAL(DP) :: InvT, T2, T3, MuE_T, MuM_T, Scale0, dE_T, Em
    REAL(DP) :: eta1, etap1, xi, ExNegAbsXi, fg, fgUnused, Rval, LamScale, LamScale2
    LOGICAL  :: IsSmallXi

    LFE_Pair         = 0.0_DP
    LFC_Pair         = 0.0_DP
    LFC_IsTransposed = .FALSE.
    IF( .NOT. ( EnableLFE .OR. EnableLFC ) ) RETURN

    nTh    = nThetaScattering
    InvT   = 1.0_DP / T
    T2     = T * T
    T3     = T2 * T
    MuE_T  = Mu_e * InvT
    MuM_T  = Mu_mu * InvT
    Scale0 = 0.5_DP * conv_fac * NativeKernelScale
    dE_T   = ( E3 - E1 ) * InvT

    IF( EnableLFE .AND. EnableLFC )THEN
      LFC_IsTransposed = .TRUE.
      IF( LFE_ActiveCount(iE1, iE3) > 0 )THEN
        LamScale  = lam1(25 - iProcessMin + 1) * Scale0
        LamScale2 = lam2(29 - iProcessMin + 1) * Scale0
        Em        = E_minus_Scat_Min(3, iE1, iE3) * InvT
        CALL EvalDirectLFELFC_FusedPair &
          ( iE1, iE3, nTh, Em, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, LamScale, LamScale2, &
            LFE_Pair(1), LFE_Pair(2), LFC_Pair(1), LFC_Pair(2) )
      END IF
    ELSE IF( EnableLFE )THEN
      nPack = LFE_ActiveCount(iE1, iE3)
      IF( nPack > 0 )THEN
        LamScale = lam1(25 - iProcessMin + 1) * Scale0
        Em       = E_minus_Scat_Min(3, iE1, iE3) * InvT
        DO iCh = 1, 2
          IF( iCh == 1 )THEN
            eta1 =  MuE_T;  etap1 =  MuM_T + dE_T
          ELSE
            eta1 = -MuE_T;  etap1 = -MuM_T + dE_T
          END IF
          IF( MAX(eta1, etap1) - Em < Direct_UnderflowCut ) CYCLE
          xi        = etap1 - eta1
          IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
          IF( IsSmallXi )THEN
            ExNegAbsXi = 1.0_DP
            fg         = 0.0_DP
          ELSE
            CALL EvalFGammaPairFromExp( xi, ExNegAbsXi, fg, fgUnused )
            IF( fg == 0.0_DP ) CYCLE
          END IF
          CALL Compute_Single_Row_Contract &
            ( nPack, nTh, E_minus_LFE_Pack(:, iE1, iE3), ABC_LFE_W(:, :, iE1, iE3), &
              Em, InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, ExNegAbsXi, Rval )
          LFE_Pair(iCh) = MAX( 0.0_DP, Rval * LamScale )
        END DO
      END IF
    ELSE IF( EnableLFC )THEN
      nPack = LFE_ActiveCount(iE3, iE1)
      IF( nPack > 0 )THEN
        LamScale = lam2(29 - iProcessMin + 1) * Scale0
        Em       = E_minus_Scat_Min(4, iE1, iE3) * InvT
        DO iCh = 1, 2
          IF( iCh == 1 )THEN
            eta1 = -MuM_T;  etap1 = -MuE_T + dE_T
          ELSE
            eta1 =  MuM_T;  etap1 =  MuE_T + dE_T
          END IF
          IF( MAX(eta1, etap1) - Em < Direct_UnderflowCut ) CYCLE
          xi        = etap1 - eta1
          IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
          IF( IsSmallXi )THEN
            ExNegAbsXi = 1.0_DP
            fg         = 0.0_DP
          ELSE
            CALL EvalFGammaPairFromExp( xi, ExNegAbsXi, fg, fgUnused )
            IF( fg == 0.0_DP ) CYCLE
          END IF
          CALL Compute_Single_Row_Contract &
            ( nPack, nTh, E_minus_LFC_Pack(:, iE3, iE1), ABC_LFC_W(:, :, iE3, iE1), &
              Em, InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, ExNegAbsXi, Rval )
          LFC_Pair(iCh) = MAX( 0.0_DP, Rval * LamScale )
        END DO
      END IF
    END IF
  END SUBROUTINE CalculateGeneralLeptonLFELFCPair_L0


  SUBROUTINE CalculateGeneralLeptonKernelPair_L0 &
    ( iE1, iE3, E1, E3, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, &
      ScatPair, LFE_Pair, LFC_Pair, LFC_IsTransposed, IMD_Pair, IMD_TransPair )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates all enabled direct (on-the-fly) zeroth-moment general-lepton kernels
    ! for a single (iE1, iE3) energy pair at thermodynamic state (T, Mu_e, Mu_mu) [MeV].
    ! Delegates to CalculateGeneralLeptonScatIMDPair_L0 and CalculateGeneralLeptonLFELFCPair_L0.
    INTEGER,  INTENT(IN)  :: iE1, iE3, nS
    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)  :: DirectEnabled(5)
    REAL(DP), INTENT(OUT) :: ScatPair(6, 2)
    REAL(DP), INTENT(OUT) :: LFE_Pair(2), LFC_Pair(2)
    LOGICAL,  INTENT(OUT) :: LFC_IsTransposed
    REAL(DP), INTENT(OUT) :: IMD_Pair(2), IMD_TransPair(2)

    CALL CalculateGeneralLeptonScatIMDPair_L0 &
      ( iE1, iE3, E1, E3, nS, T, Mu_e, Mu_mu, &
        DirectEnabled(1), DirectEnabled(2), DirectEnabled(5), &
        NativeKernelScale, ScatPair, IMD_Pair, IMD_TransPair )

    CALL CalculateGeneralLeptonLFELFCPair_L0 &
      ( iE1, iE3, E1, E3, T, Mu_e, Mu_mu, &
        DirectEnabled(3), DirectEnabled(4), NativeKernelScale, &
        LFE_Pair, LFC_Pair, LFC_IsTransposed )
  END SUBROUTINE CalculateGeneralLeptonKernelPair_L0


  SUBROUTINE CalculateReverseFlavorKernelPair_L0 &
    ( iE1, iE3, E1, E3, T, Mu_e, Mu_mu, iFlavor, iChiral, NativeKernelScale, KernelValue )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Direct zeroth-moment evaluation of a single reverse LFE (iFlavor=1:
    ! processes 26/28) or reverse LFC (iFlavor=2: processes 30/32) pair kernel
    ! for boundary rows where Dnu_0(iE1) == 0. Uses pre-packed weight-baked
    ! angular arrays, Boltzmann fast path, and single-EXP Fukushima FD.
    INTEGER,  INTENT(IN)  :: iE1, iE3, iFlavor, iChiral
    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu, NativeKernelScale
    REAL(DP), INTENT(OUT) :: KernelValue

    REAL(DP), PARAMETER :: RelUnderflowGap = 60.0_DP
    INTEGER  :: nTh, nPack, k, iMP, iProcIdx
    REAL(DP) :: InvT, T2, T3, xMu2, xMu4, eta, eta_prime, xi, ExNegAbsXi, fg, fgUnused, LamScale
    REAL(DP) :: yMin, y, dy, ex_dy, sR, sShift
    LOGICAL  :: IsSmallXi

    KernelValue = 0.0_DP
    nPack       = Rev_ActiveCount(iFlavor, iE1, iE3)
    IF( nPack <= 0 ) RETURN

    nTh  = nThetaScattering
    InvT = 1.0_DP / T
    T2   = T * T
    T3   = T2 * T

    IF( iFlavor == 1 )THEN
      ! Reverse LFE: process 26 (iChiral=1: mu- -> e-) or 28 (iChiral=2: mu+ -> e+)
      iMP      = 4
      iProcIdx = MERGE( 28, 26, iChiral == 2 ) - iProcessMin + 1
      xMu2     = MERGE( -Mu_mu, Mu_mu, iChiral == 2 )
      xMu4     = MERGE( -Mu_e,  Mu_e,  iChiral == 2 )
      LamScale = lam1(iProcIdx) * ( 0.5_DP * conv_fac * NativeKernelScale )
    ELSE
      ! Reverse LFC: process 30 (iChiral=1: e+ -> mu+) or 32 (iChiral=2: e- -> mu-)
      iMP      = 3
      iProcIdx = MERGE( 32, 30, iChiral == 2 ) - iProcessMin + 1
      xMu2     = MERGE( Mu_e,  -Mu_e,  iChiral == 2 )
      xMu4     = MERGE( Mu_mu, -Mu_mu, iChiral == 2 )
      LamScale = lam2(iProcIdx) * ( 0.5_DP * conv_fac * NativeKernelScale )
    END IF

    yMin      = E_minus_Scat_Min(iMP, iE1, iE3) * InvT
    eta       = xMu2 * InvT
    eta_prime = ( E3 - E1 + xMu4 ) * InvT
    IF( MAX( eta, eta_prime ) - yMin < Direct_UnderflowCut ) RETURN

    ! Exact-precision Maxwell-Boltzmann fast path (both z1 <= -40 and z2 <= -40)
    IF( MAX( eta, eta_prime ) - yMin <= -40.0_DP )THEN
      sShift = eta - yMin
      IF( sShift < Direct_UnderflowCut ) RETURN
      sR = 0.0_DP
      DO k = 1, nPack
        y  = E_minus_Rev_Pack(k, iFlavor, iE1, iE3) * InvT
        dy = yMin - y
        IF( dy < -RelUnderflowGap ) CYCLE
        ex_dy = EXP( dy )
        sR    = sR + ex_dy * ( ABC_Rev_W(k, 1, iFlavor, iE1, iE3) * ( T3 * ( 2.0_DP + y * ( 2.0_DP + y ) ) ) &
                             + ABC_Rev_W(k, 2, iFlavor, iE1, iE3) * ( T2 * ( 1.0_DP + y ) ) &
                             + ABC_Rev_W(k, 3, iFlavor, iE1, iE3) * T )
      END DO
      KernelValue = MAX( 0.0_DP, ScaleExpSubnormalSafe( MAX( 0.0_DP, sR * LamScale ), sShift ) )
      RETURN
    END IF

    xi        = eta_prime - eta
    IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
    IF( IsSmallXi )THEN
      ExNegAbsXi = 1.0_DP
      fg         = 0.0_DP
    ELSE
      CALL EvalFGammaPairFromExp( xi, ExNegAbsXi, fg, fgUnused )
      IF( fg == 0.0_DP ) RETURN
    END IF

    CALL Compute_Single_Row_Contract &
      ( nPack, nTh, E_minus_Rev_Pack(:, iFlavor, iE1, iE3), ABC_Rev_W(:, :, iFlavor, iE1, iE3), &
        yMin, InvT, T, T2, T3, eta, eta_prime, xi, IsSmallXi, fg, ExNegAbsXi, sR )

    KernelValue = MAX( 0.0_DP, sR * LamScale )
  END SUBROUTINE CalculateReverseFlavorKernelPair_L0


  PURE SUBROUTINE EvalFGammaPairFromExp( xi, ExNegAbsXi, fg1, fg2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates ExNegAbsXi = exp(-|xi|), Eval_f_gamma(xi), and Eval_f_gamma(-xi)
    ! from a single EXP call for |xi| > LeptonBalanceSeriesThreshold.
    REAL(DP), INTENT(IN)  :: xi
    REAL(DP), INTENT(OUT) :: ExNegAbsXi, fg1, fg2

    REAL(DP) :: AbsXi, InvDen

    AbsXi = ABS( xi )
    IF( AbsXi > 745.0_DP )THEN
      ExNegAbsXi = 0.0_DP
      IF( xi > 0.0_DP )THEN
        fg1 =  0.0_DP
        fg2 = -1.0_DP
      ELSE
        fg1 = -1.0_DP
        fg2 =  0.0_DP
      END IF
    ELSE IF( AbsXi > 100.0_DP )THEN
      ExNegAbsXi = EXP( -AbsXi )
      IF( xi > 0.0_DP )THEN
        fg1 =  ExNegAbsXi
        fg2 = -1.0_DP
      ELSE
        fg1 = -1.0_DP
        fg2 =  ExNegAbsXi
      END IF
    ELSE
      ExNegAbsXi = EXP( -AbsXi )
      InvDen     = 1.0_DP / ( 1.0_DP - ExNegAbsXi )
      IF( xi > 0.0_DP )THEN
        fg1 =  ExNegAbsXi * InvDen
        fg2 = -InvDen
      ELSE
        fg1 = -InvDen
        fg2 =  ExNegAbsXi * InvDen
      END IF
    END IF
  END SUBROUTINE EvalFGammaPairFromExp


  PURE REAL(DP) FUNCTION ScaleExpSubnormalSafe( Val, ShiftExp ) RESULT( OutVal )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Computes Val * EXP(ShiftExp) with ShiftExp <= 0 avoiding subnormal loss on [-745, -700].
    REAL(DP), INTENT(IN) :: Val, ShiftExp

    IF( ShiftExp < Direct_UnderflowCut .OR. Val <= 0.0_DP )THEN
      OutVal = 0.0_DP
    ELSE IF( ShiftExp >= -700.0_DP )THEN
      OutVal = Val * EXP( ShiftExp )
    ELSE
      OutVal = ( Val * EXP( ShiftExp + Direct_SubnormalShift ) ) * Direct_ExpNegShift
    END IF
  END FUNCTION ScaleExpSubnormalSafe


  SUBROUTINE EvalDirectScat_FusedPair &
    ( iPart, iE1, iE3, nStride, nS, yMin, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, Scale0, ScatOut )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates elastic charged-lepton scattering (iPart=1: NES on e-/e+, iPart=2: NMS on mu-/mu+)
    ! for a single upper-triangle energy pair (iE1 >= iE3) across all nS neutrino species.
    ! Shares a single Boltzmann angular contraction across l- and l+ baths when both are
    ! non-degenerate (zMax <= -40), and uses weight-baked packed Compute_Scat_Row_Contract otherwise.
    INTEGER,  INTENT(IN)  :: iPart, iE1, iE3, nStride, nS
    REAL(DP), INTENT(IN)  :: yMin, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, Scale0
    REAL(DP), INTENT(OUT) :: ScatOut(nS)

    REAL(DP), PARAMETER :: RelUnderflowGap      = 60.0_DP
    REAL(DP), PARAMETER :: ConjBathUnderflowGap = 65.0_DP
    INTEGER  :: nPack, k, iS, iProcess, idx1, idx2
    REAL(DP) :: eta1, etap1, eta2, etap2, xi, ExNegAbsXi, fg, fgUnused
    REAL(DP) :: zMaxA, zMaxB, sA, sB, y, dy, ex_dy, I0v, I1v, I2v
    REAL(DP) :: B_R1, B_R2, B_R3, R1a, R2a, R3a, R1b, R2b, R3b, Val1, Val2
    LOGICAL  :: ActiveA, ActiveB, BoltzA, BoltzB, IsSmallXi

    ScatOut = 0.0_DP
    nPack   = Scat_ActiveCount(iPart, iE1, iE3)
    IF( nPack <= 0 ) RETURN

    eta1    = MERGE( MuE_T, MuM_T, iPart == 1 )
    eta2    = -eta1
    etap1   = eta1 + dE_T
    etap2   = eta2 + dE_T
    zMaxA   = MAX( eta1, etap1 ) - yMin
    zMaxB   = MAX( eta2, etap2 ) - yMin
    ActiveA = ( zMaxA >= Direct_UnderflowCut )
    ActiveB = ( zMaxB >= Direct_UnderflowCut )
    IF( .NOT. ( ActiveA .OR. ActiveB ) ) RETURN

    ! Exact binary64 conjugate-bath pruning when one bath is < exp(-65) of the dominant bath.
    IF( ActiveA .AND. ActiveB )THEN
      IF( zMaxB < MIN( 0.0_DP, zMaxA ) - ConjBathUnderflowGap )THEN
        ActiveB = .FALSE.
      ELSE IF( zMaxA < MIN( 0.0_DP, zMaxB ) - ConjBathUnderflowGap )THEN
        ActiveA = .FALSE.
      END IF
    END IF

    BoltzA = ActiveA .AND. ( zMaxA <= -40.0_DP )
    BoltzB = ActiveB .AND. ( zMaxB <= -40.0_DP )
    sA     = eta1 - yMin
    sB     = eta2 - yMin
    IF( BoltzA .AND. sA < Direct_UnderflowCut )THEN
      ActiveA = .FALSE.
      BoltzA  = .FALSE.
    END IF
    IF( BoltzB .AND. sB < Direct_UnderflowCut )THEN
      ActiveB = .FALSE.
      BoltzB  = .FALSE.
    END IF
    IF( .NOT. ( ActiveA .OR. ActiveB ) ) RETURN

    B_R1 = 0.0_DP; B_R2 = 0.0_DP; B_R3 = 0.0_DP
    IF( BoltzA .OR. BoltzB )THEN
      DO k = 1, nPack
        y  = E_minus_Scat_Pack(k, iPart, iE1, iE3) * InvT
        dy = yMin - y
        IF( dy < -RelUnderflowGap ) CYCLE
        ex_dy = EXP( dy )
        I0v   = T  * ex_dy
        I1v   = T2 * ( 1.0_DP + y ) * ex_dy
        I2v   = T3 * ( 2.0_DP + y * ( 2.0_DP + y ) ) * ex_dy
        B_R1  = B_R1 + ABC_Scat_W(k, 1, iPart, iE1, iE3) * I2v &
                     + ABC_Scat_W(k, 2, iPart, iE1, iE3) * I1v &
                     + ABC_Scat_W(k, 3, iPart, iE1, iE3) * I0v
        B_R2  = B_R2 + ABC_Scat_W(k, 4, iPart, iE1, iE3) * I2v &
                     + ABC_Scat_W(k, 5, iPart, iE1, iE3) * I1v &
                     + ABC_Scat_W(k, 6, iPart, iE1, iE3) * I0v
        B_R3  = B_R3 + ABC_Scat_W(k, 7, iPart, iE1, iE3) * I0v
      END DO
    END IF

    R1a = 0.0_DP; R2a = 0.0_DP; R3a = 0.0_DP
    R1b = 0.0_DP; R2b = 0.0_DP; R3b = 0.0_DP
    IF( ( ActiveA .AND. .NOT. BoltzA ) .OR. ( ActiveB .AND. .NOT. BoltzB ) )THEN
      xi        = dE_T
      IsSmallXi = ( ABS( xi ) <= LeptonBalanceSeriesThreshold )
      IF( IsSmallXi )THEN
        ExNegAbsXi = 1.0_DP
        fg         = 0.0_DP
      ELSE
        CALL EvalFGammaPairFromExp( xi, ExNegAbsXi, fg, fgUnused )
        IF( fg == 0.0_DP )THEN
          IF( ActiveA .AND. .NOT. BoltzA ) ActiveA = .FALSE.
          IF( ActiveB .AND. .NOT. BoltzB ) ActiveB = .FALSE.
        END IF
      END IF
      IF( ActiveA .AND. .NOT. BoltzA )THEN
        CALL Compute_Scat_Row_Contract &
          ( nPack, nStride, E_minus_Scat_Pack(:, iPart, iE1, iE3), ABC_Scat_W(:, :, iPart, iE1, iE3), &
            yMin, InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, ExNegAbsXi, R1a, R2a, R3a )
      END IF
      IF( ActiveB .AND. .NOT. BoltzB )THEN
        CALL Compute_Scat_Row_Contract &
          ( nPack, nStride, E_minus_Scat_Pack(:, iPart, iE1, iE3), ABC_Scat_W(:, :, iPart, iE1, iE3), &
            yMin, InvT, T, T2, T3, eta2, etap2, xi, IsSmallXi, fg, ExNegAbsXi, R1b, R2b, R3b )
      END IF
    END IF

    DO iS = 1, nS
      iProcess = 1 + 12 * ( iPart - 1 ) + 2 * ( iS - 1 )
      idx1     = iProcess - iProcessMin + 1
      idx2     = idx1 + 1
      IF( BoltzA )THEN
        Val1 = ScaleExpSubnormalSafe( MAX( 0.0_DP, ( lam1(idx1)*B_R1 + lam2(idx1)*B_R2 + lam3(idx1)*B_R3 ) * Scale0 ), sA )
      ELSE IF( ActiveA )THEN
        Val1 = MAX( 0.0_DP, ( lam1(idx1)*R1a + lam2(idx1)*R2a + lam3(idx1)*R3a ) * Scale0 )
      ELSE
        Val1 = 0.0_DP
      END IF
      IF( BoltzB )THEN
        Val2 = ScaleExpSubnormalSafe( MAX( 0.0_DP, ( lam1(idx2)*B_R1 + lam2(idx2)*B_R2 + lam3(idx2)*B_R3 ) * Scale0 ), sB )
      ELSE IF( ActiveB )THEN
        Val2 = MAX( 0.0_DP, ( lam1(idx2)*R1b + lam2(idx2)*R2b + lam3(idx2)*R3b ) * Scale0 )
      ELSE
        Val2 = 0.0_DP
      END IF
      ScatOut(iS) = Val1 + Val2
    END DO
  END SUBROUTINE EvalDirectScat_FusedPair


  SUBROUTINE EvalDirectLFELFC_FusedPair &
    ( iE1, iE3, nStride, y1Min, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, LamScale, LamScale2, &
      LFE1, LFE2, LFC1, LFC2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Jointly evaluates LFE(iE1,iE3,1:2) and LFC(iE3,iE1,1:2) using weight-baked
    ! packed angular arrays, sharing a single Boltzmann angular contraction across
    ! both chiralities when MaxEta - y1Min <= -40, and single-EXP Fukushima FD otherwise.
    INTEGER,  INTENT(IN)  :: iE1, iE3, nStride
    REAL(DP), INTENT(IN)  :: y1Min, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, LamScale, LamScale2
    REAL(DP), INTENT(OUT) :: LFE1, LFE2, LFC1, LFC2

    REAL(DP), PARAMETER :: RelUnderflowGap = 60.0_DP
    INTEGER  :: nPack, k, iCh
    REAL(DP) :: eta1_1, etap1_1, eta1_2, etap1_2, sLFE1, sLFC2, sLFE2, sLFC1
    REAL(DP) :: B_LFE, B_LFC, y1, y2, dy, ex_dy, eta1, etap1, eta2, etap2
    REAL(DP) :: xi, ExNegAbsXi, fg1, fg2, R1a, R2a
    LOGICAL  :: Boltz1, Boltz2, NeedB_LFE1, NeedB_LFC2, NeedB_LFE2, NeedB_LFC1
    LOGICAL  :: NeedBLFE, NeedBLFC, IsSmallXi

    LFE1  = 0.0_DP; LFE2 = 0.0_DP
    LFC1  = 0.0_DP; LFC2 = 0.0_DP
    nPack = LFE_ActiveCount(iE1, iE3)
    IF( nPack <= 0 ) RETURN

    eta1_1  =  MuE_T;  etap1_1 =  MuM_T + dE_T
    eta1_2  = -MuE_T;  etap1_2 = -MuM_T + dE_T
    sLFE1   = eta1_1  - y1Min
    sLFC2   = etap1_1 - y1Min
    sLFE2   = eta1_2  - y1Min
    sLFC1   = etap1_2 - y1Min
    Boltz1  = ( MAX( sLFE1, sLFC2 ) <= -40.0_DP )
    Boltz2  = ( MAX( sLFE2, sLFC1 ) <= -40.0_DP )

    IF( Boltz1 .OR. Boltz2 )THEN
      NeedB_LFE1 = Boltz1 .AND. ( sLFE1 >= Direct_UnderflowCut )
      NeedB_LFC2 = Boltz1 .AND. ( sLFC2 >= Direct_UnderflowCut )
      NeedB_LFE2 = Boltz2 .AND. ( sLFE2 >= Direct_UnderflowCut )
      NeedB_LFC1 = Boltz2 .AND. ( sLFC1 >= Direct_UnderflowCut )
      NeedBLFE   = NeedB_LFE1 .OR. NeedB_LFE2
      NeedBLFC   = NeedB_LFC2 .OR. NeedB_LFC1
      IF( NeedBLFE .OR. NeedBLFC )THEN
        B_LFE = 0.0_DP
        B_LFC = 0.0_DP
        IF( NeedBLFE .AND. NeedBLFC )THEN
          DO k = 1, nPack
            y1 = E_minus_LFE_Pack(k, iE1, iE3) * InvT
            dy = y1Min - y1
            IF( dy < -RelUnderflowGap ) CYCLE
            ex_dy = EXP( dy )
            y2    = E_minus_LFC_Pack(k, iE1, iE3) * InvT
            B_LFE = B_LFE + ex_dy * ( ABC_LFE_W(k, 1, iE1, iE3) * ( T3 * ( 2.0_DP + y1 * ( 2.0_DP + y1 ) ) ) &
                                    + ABC_LFE_W(k, 2, iE1, iE3) * ( T2 * ( 1.0_DP + y1 ) ) &
                                    + ABC_LFE_W(k, 3, iE1, iE3) * T )
            B_LFC = B_LFC + ex_dy * ( ABC_LFC_W(k, 1, iE1, iE3) * ( T3 * ( 2.0_DP + y2 * ( 2.0_DP + y2 ) ) ) &
                                    + ABC_LFC_W(k, 2, iE1, iE3) * ( T2 * ( 1.0_DP + y2 ) ) &
                                    + ABC_LFC_W(k, 3, iE1, iE3) * T )
          END DO
        ELSE IF( NeedBLFE )THEN
          DO k = 1, nPack
            y1 = E_minus_LFE_Pack(k, iE1, iE3) * InvT
            dy = y1Min - y1
            IF( dy < -RelUnderflowGap ) CYCLE
            ex_dy = EXP( dy )
            B_LFE = B_LFE + ex_dy * ( ABC_LFE_W(k, 1, iE1, iE3) * ( T3 * ( 2.0_DP + y1 * ( 2.0_DP + y1 ) ) ) &
                                    + ABC_LFE_W(k, 2, iE1, iE3) * ( T2 * ( 1.0_DP + y1 ) ) &
                                    + ABC_LFE_W(k, 3, iE1, iE3) * T )
          END DO
        ELSE
          DO k = 1, nPack
            y1 = E_minus_LFE_Pack(k, iE1, iE3) * InvT
            dy = y1Min - y1
            IF( dy < -RelUnderflowGap ) CYCLE
            ex_dy = EXP( dy )
            y2    = E_minus_LFC_Pack(k, iE1, iE3) * InvT
            B_LFC = B_LFC + ex_dy * ( ABC_LFC_W(k, 1, iE1, iE3) * ( T3 * ( 2.0_DP + y2 * ( 2.0_DP + y2 ) ) ) &
                                    + ABC_LFC_W(k, 2, iE1, iE3) * ( T2 * ( 1.0_DP + y2 ) ) &
                                    + ABC_LFC_W(k, 3, iE1, iE3) * T )
          END DO
        END IF
        IF( NeedB_LFE1 ) LFE1 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B_LFE * LamScale,  sLFE1 ) )
        IF( NeedB_LFC2 ) LFC2 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B_LFC * LamScale2, sLFC2 ) )
        IF( NeedB_LFE2 ) LFE2 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B_LFE * LamScale,  sLFE2 ) )
        IF( NeedB_LFC1 ) LFC1 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B_LFC * LamScale2, sLFC1 ) )
      END IF
      IF( Boltz1 .AND. Boltz2 ) RETURN
    END IF

    DO iCh = 1, 2
      IF( iCh == 1 )THEN
        IF( Boltz1 ) CYCLE
        eta1 = eta1_1; etap1 = etap1_1; eta2 = MuM_T;  etap2 = MuE_T - dE_T
      ELSE
        IF( Boltz2 ) CYCLE
        eta1 = eta1_2; etap1 = etap1_2; eta2 = -MuM_T; etap2 = -MuE_T - dE_T
      END IF
      xi        = etap1 - eta1
      IsSmallXi = ( ABS( xi ) <= LeptonBalanceSeriesThreshold )
      IF( IsSmallXi )THEN
        ExNegAbsXi = 1.0_DP
        fg1        = 0.0_DP
        fg2        = 0.0_DP
      ELSE
        CALL EvalFGammaPairFromExp( xi, ExNegAbsXi, fg1, fg2 )
        IF( fg1 == 0.0_DP .AND. fg2 == 0.0_DP ) CYCLE
      END IF
      CALL Compute_LFE_LFC_Pair_Contract &
        ( nPack, nStride, E_minus_LFE_Pack(:, iE1, iE3), E_minus_LFC_Pack(:, iE1, iE3), &
          ABC_LFE_W(:, :, iE1, iE3), ABC_LFC_W(:, :, iE1, iE3), y1Min, &
          InvT, T, T2, T3, eta1, etap1, eta2, etap2, xi, IsSmallXi, fg1, fg2, ExNegAbsXi, R1a, R2a )
      IF( iCh == 1 )THEN
        IF( IsSmallXi .OR. fg1 /= 0.0_DP ) LFE1 = MAX( 0.0_DP, R1a * LamScale )
        IF( IsSmallXi .OR. fg2 /= 0.0_DP ) LFC2 = MAX( 0.0_DP, R2a * LamScale2 )
      ELSE
        IF( IsSmallXi .OR. fg1 /= 0.0_DP ) LFE2 = MAX( 0.0_DP, R1a * LamScale )
        IF( IsSmallXi .OR. fg2 /= 0.0_DP ) LFC1 = MAX( 0.0_DP, R2a * LamScale2 )
      END IF
    END DO
  END SUBROUTINE EvalDirectLFELFC_FusedPair


  SUBROUTINE EvalDirectIMD_FusedPair &
    ( iE1, iE3, nStride, NeedTrans, ymMin, InvT, T, T2, T3, MuE_T, MuM_T, SumE_T, LamScale, &
      IMD1, IMD2, IMDTrans1, IMDTrans2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Jointly evaluates IMD(iE1,iE3,1:2) and (when NeedTrans) IMD(iE3,iE1,1:2)
    ! using weight-baked packed active angles, sharing Boltzmann contractions
    ! across both chiralities and single-EXP Fukushima FD otherwise.
    INTEGER,  INTENT(IN)  :: iE1, iE3, nStride
    LOGICAL,  INTENT(IN)  :: NeedTrans
    REAL(DP), INTENT(IN)  :: ymMin, InvT, T, T2, T3, MuE_T, MuM_T, SumE_T, LamScale
    REAL(DP), INTENT(OUT) :: IMD1, IMD2, IMDTrans1, IMDTrans2

    REAL(DP), PARAMETER :: RelUnderflowGap = 60.0_DP
    INTEGER  :: nPack, k, iCh
    REAL(DP) :: eta1_1, etap1_1, eta1_2, etap1_2, s1, s2, B1, B2
    REAL(DP) :: ym, yp, dym, dyp, ex_m, ex_p, I0v, I1v, I2v
    REAL(DP) :: eta1, etap1, xi, ExNegAbsXi, fg1, fg2, R1a, R2a
    LOGICAL  :: Boltz1, Boltz2, NeedB1, NeedB2, IsSmallXi

    IMD1 = 0.0_DP; IMD2 = 0.0_DP
    IMDTrans1 = 0.0_DP; IMDTrans2 = 0.0_DP
    nPack = IMD_ActiveCount(iE1, iE3)
    IF( nPack <= 0 ) RETURN

    eta1_1 =  MuE_T;  etap1_1 =  MuM_T - SumE_T
    eta1_2 = -MuE_T;  etap1_2 = -MuM_T - SumE_T
    s1     = eta1_1 - ymMin
    s2     = eta1_2 - ymMin
    Boltz1 = ( MAX( eta1_1, etap1_1 ) - ymMin <= -40.0_DP )
    Boltz2 = ( MAX( eta1_2, etap1_2 ) - ymMin <= -40.0_DP )

    IF( Boltz1 .OR. Boltz2 )THEN
      NeedB1 = Boltz1 .AND. ( s1 >= Direct_UnderflowCut )
      NeedB2 = Boltz2 .AND. ( s2 >= Direct_UnderflowCut )
      IF( NeedB1 .OR. NeedB2 )THEN
        B1 = 0.0_DP
        B2 = 0.0_DP
        DO k = 1, nPack
          ym  = E_minus_IMD_Pack(k, iE1, iE3) * InvT
          dym = ymMin - ym
          IF( dym < -RelUnderflowGap ) CYCLE
          ex_m = EXP( dym )
          I0v  = T  * ex_m
          I1v  = T2 * ( 1.0_DP + ym ) * ex_m
          I2v  = T3 * ( 2.0_DP + ym * ( 2.0_DP + ym ) ) * ex_m
          yp   = E_plus_IMD_Pack(k, iE1, iE3) * InvT
          dyp  = ym - yp
          IF( dyp >= -RelUnderflowGap )THEN
            ex_p = ex_m * EXP( dyp )
            I0v  = I0v - T  * ex_p
            I1v  = I1v - T2 * ( 1.0_DP + yp ) * ex_p
            I2v  = I2v - T3 * ( 2.0_DP + yp * ( 2.0_DP + yp ) ) * ex_p
          END IF
          IF( NeedTrans )THEN
            B1 = B1 + ABC_IMD_W(k, 1, 1, iE1, iE3) * I2v &
                    + ABC_IMD_W(k, 2, 1, iE1, iE3) * I1v &
                    + ABC_IMD_W(k, 3, 1, iE1, iE3) * I0v
          END IF
          B2 = B2 + ABC_IMD_W(k, 1, 2, iE1, iE3) * I2v &
                  + ABC_IMD_W(k, 2, 2, iE1, iE3) * I1v &
                  + ABC_IMD_W(k, 3, 2, iE1, iE3) * I0v
        END DO
        IF( NeedB1 )THEN
          IMD1 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B2 * LamScale, s1 ) )
          IF( NeedTrans ) IMDTrans1 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B1 * LamScale, s1 ) )
        END IF
        IF( NeedB2 )THEN
          IMD2 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B2 * LamScale, s2 ) )
          IF( NeedTrans ) IMDTrans2 = MAX( 0.0_DP, ScaleExpSubnormalSafe( B1 * LamScale, s2 ) )
        END IF
      END IF
      IF( Boltz1 .AND. Boltz2 ) RETURN
    END IF

    DO iCh = 1, 2
      IF( iCh == 1 )THEN
        IF( Boltz1 ) CYCLE
        eta1 = eta1_1; etap1 = etap1_1
      ELSE
        IF( Boltz2 ) CYCLE
        eta1 = eta1_2; etap1 = etap1_2
      END IF
      xi        = etap1 - eta1
      IsSmallXi = ( ABS( xi ) <= LeptonBalanceSeriesThreshold )
      IF( IsSmallXi )THEN
        ExNegAbsXi = 1.0_DP
        fg1        = 0.0_DP
      ELSE
        CALL EvalFGammaPairFromExp( xi, ExNegAbsXi, fg1, fg2 )
        IF( fg1 == 0.0_DP ) CYCLE
      END IF
      CALL Compute_IMD_Row_Contract &
        ( nPack, nStride, E_minus_IMD_Pack(:, iE1, iE3), E_plus_IMD_Pack(:, iE1, iE3), &
          ABC_IMD_W(:, :, :, iE1, iE3), NeedTrans, ymMin, &
          InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg1, ExNegAbsXi, R1a, R2a )
      IF( iCh == 1 )THEN
        IMD1 = MAX( 0.0_DP, R2a * LamScale )
        IF( NeedTrans ) IMDTrans1 = MAX( 0.0_DP, R1a * LamScale )
      ELSE
        IMD2 = MAX( 0.0_DP, R2a * LamScale )
        IF( NeedTrans ) IMDTrans2 = MAX( 0.0_DP, R1a * LamScale )
      END IF
    END DO
  END SUBROUTINE EvalDirectIMD_FusedPair



  SUBROUTINE CalculateAllRout( E1, E3, costh, T, Mu_e, Mu_mu, iE1, iE3, iTh, Rout )

    REAL(DP), INTENT(IN)  :: E1, E3, costh, T, Mu_e, Mu_mu
    INTEGER , INTENT(IN)  :: iE1, iE3, iTh
    REAL(DP), INTENT(OUT) :: Rout(iProcessMax)

    ! Temporary arrays to hold the distinct R components for this theta
    REAL(DP) :: R1_th(nDistinctCasesMax)
    REAL(DP) :: R2_th(nDistinctCasesMax)
    REAL(DP) :: R3_th(nDistinctCasesMax)
    INTEGER  :: iProcess, idx, iTrueCase

    ! 1. Get the raw distinct R components for this specific angle/energy
    CALL CalculateAllR1R2R3( E1, E3, costh, T, Mu_e, Mu_mu, &
                             iE1, iE3, iTh, R1_th, R2_th, R3_th )

    ! 2. Safely initialize Rout
    Rout = 0.0d0

    ! 3. Map the distinct cases to the full iProcess array using Lambdas
    DO iProcess = iProcessMin, iProcessMax
      idx = iProcess - iProcessMin + 1

      ! Fetch the true underlying physics case ID for this process
      iTrueCase = iDistinctMap(iProcess)

      ! Combine them
      Rout(iProcess) = lam1(idx) * R1_th(iTrueCase) + &
                       lam2(idx) * R2_th(iTrueCase) + &
                       lam3(idx) * R3_th(iTrueCase)
    END DO

  END SUBROUTINE CalculateAllRout

  SUBROUTINE CalculateAllRoutIntegrated( iE1, iE3, E1, E3, T, Mu_e, Mu_mu, Rout )

    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu
    INTEGER , INTENT(IN)  :: iE1, iE3
    REAL(DP), INTENT(OUT) :: Rout(iProcessMax)

    ! Temporary arrays to hold the distinct R components for this theta
    REAL(DP) :: R1_th(nDistinctCasesMax)
    REAL(DP) :: R2_th(nDistinctCasesMax)
    REAL(DP) :: R3_th(nDistinctCasesMax)
    INTEGER  :: iProcess, idx, iTrueCase, iTh, iCase, iMP
    REAL(DP) :: costh, wTh

    ! Arrays to hold the integrated components for the distinct cases ONLY
    REAL(DP) :: Int_R1(nDistinctCasesMax)
    REAL(DP) :: Int_R2(nDistinctCasesMax)
    REAL(DP) :: Int_R3(nDistinctCasesMax)

    Int_R1(:) = 0.0d0
    Int_R2(:) = 0.0d0
    Int_R3(:) = 0.0d0
    DO iTh=1, nThetaScattering
      costh = xa_cos_theta(iTh)

      CALL CalculateAllR1R2R3( E1, E3, costh, T, Mu_e, Mu_mu, &
                               iE1, iE3, iTh, R1_th, R2_th, R3_th )

        ! Only integrate the unique cases we actually need
        DO iCase = 1, nDistinctCases
          iTrueCase = ChosenToTrueCaseMap(iCase)
          IF ( iTrueCase == i_IMD_m .OR. iTrueCase == i_IMD_p ) THEN
            wTh = wa_IMD(iTh, iE1, iE3)
          ELSE
            SELECT CASE( iTrueCase )
            CASE( i_em_em, i_ep_ep ); iMP = 1
            CASE( i_mm_mm, i_mp_mp ); iMP = 2
            CASE( i_em_mm, i_ep_mp ); iMP = 3
            CASE( i_mm_em, i_mp_ep ); iMP = 4
            END SELECT
            wTh = wa_Scat(iTh, iMP, iE1, iE3)
          END IF
          Int_R1(iTrueCase) = Int_R1(iTrueCase) + R1_th(iTrueCase) * wTh
          Int_R2(iTrueCase) = Int_R2(iTrueCase) + R2_th(iTrueCase) * wTh
          Int_R3(iTrueCase) = Int_R3(iTrueCase) + R3_th(iTrueCase) * wTh
        END DO

    ENDDO
    ! 2. Safely initialize Rout
    Rout = 0.0d0

    ! -------------------------------------------------------------------
    ! 2. Map the integrated distinct cases back to the full iProcess array
    ! -------------------------------------------------------------------
    DO iProcess = iProcessMin, iProcessMax
      idx = iProcess - iProcessMin + 1
      iTrueCase = iDistinctMap(iProcess)

      ! Apply the Lambdas to the integrated values once
      Rout(iProcess) = lam1(idx) * Int_R1(iTrueCase) + &
                       lam2(idx) * Int_R2(iTrueCase) + &
                       lam3(idx) * Int_R3(iTrueCase)

    END DO
    ! Clamp it to zero...
    Rout = MAX(Rout, 0.0d0)

  END SUBROUTINE CalculateAllRoutIntegrated

  SUBROUTINE CalculateAllR1R2R3( E1, E3, costh, T, Mu_e, Mu_mu, iE1, iE3, iTh, R1, R2, R3, NeedCase_Option )
    REAL(DP), INTENT(IN)  :: E1, E3, costh, T, Mu_e, Mu_mu
    INTEGER , INTENT(IN)  :: iE1, iE3, iTh
    REAL(DP), INTENT(OUT) :: R1(nDistinctCasesMax)
    REAL(DP), INTENT(OUT) :: R2(nDistinctCasesMax)
    REAL(DP), INTENT(OUT) :: R3(nDistinctCasesMax)
    LOGICAL, INTENT(IN), OPTIONAL :: NeedCase_Option(nDistinctCasesMax)

    REAL(DP) :: I0(nDistinctCasesMax), I1(nDistinctCasesMax), I2(nDistinctCasesMax)
    INTEGER  :: iCase, iTrueCase, Index2, Index4, iMP

    ! Ensure unused cases are safely zeroed out
    R1 = 0.0d0; R2 = 0.0d0; R3 = 0.0d0

    IF ( ALLOCATED(xa_IMD) ) THEN
      CALL CalculateDistinctI0I1I2( E1, E3, costh, T, Mu_e, Mu_mu, I0, I1, I2, NeedCase_Option, &
                                    costh_IMD_Option = xa_IMD(iTh, iE1, iE3), &
                                    costh_Scat_Option = xa_Scat(iTh, 1:4, iE1, iE3) )
    ELSE
      CALL CalculateDistinctI0I1I2( E1, E3, costh, T, Mu_e, Mu_mu, I0, I1, I2, NeedCase_Option, &
                                    costh_Scat_Option = xa_Scat(iTh, 1:4, iE1, iE3) )
    END IF

    DO iCase = 1, nDistinctCases
      iTrueCase = ChosenToTrueCaseMap(iCase)

      IF(PRESENT(NeedCase_Option))THEN
        IF(.NOT.NeedCase_Option(iTrueCase))CYCLE
      END IF

      IF (iTrueCase == i_IMD_m .OR. iTrueCase == i_IMD_p) THEN

        ! Both charges use the ordering (electron-flavor E1, muon-flavor E3)
        ! and the R2 contraction. Their chemical-potential signs select
        ! the e-/mu- or e+/mu+ bath; they are not energy-transposed reactions.
        R1(iTrueCase) = A_IMD(iTh, 1, iE1, iE3)*I2(iCase) &
                      + B_IMD(iTh, 1, iE1, iE3)*I1(iCase) &
                      + C_IMD(iTh, 1, iE1, iE3)*I0(iCase)
        R2(iTrueCase) = A_IMD(iTh, 2, iE1, iE3)*I2(iCase) &
                      + B_IMD(iTh, 2, iE1, iE3)*I1(iCase) &
                      + C_IMD(iTh, 2, iE1, iE3)*I0(iCase)
        R3(iTrueCase) = 0.0_DP

      ELSE

        SELECT CASE( iTrueCase )
        CASE( i_em_em, i_ep_ep )
          iMP    = 1
          Index2 = iABC_el
          Index4 = iABC_el
        CASE( i_mm_mm, i_mp_mp )
          iMP    = 2
          Index2 = iABC_mu
          Index4 = iABC_mu
        CASE( i_em_mm, i_ep_mp )
          iMP    = 3
          Index2 = iABC_el
          Index4 = iABC_mu
        CASE( i_mm_em, i_mp_ep )
          iMP    = 4
          Index2 = iABC_mu
          Index4 = iABC_el
        END SELECT

        R1(iTrueCase) = A_Scat(iTh, 1, iMP, iE1, iE3)*I2(iCase) &
                      + B_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I1(iCase) &
                      + C_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I0(iCase)
        R2(iTrueCase) = A_Scat(iTh, 2, iMP, iE1, iE3)*I2(iCase) &
                      + B_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I1(iCase) &
                      + C_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I0(iCase)
        R3(iTrueCase) = C_Scat(iTh, 3, Index2, Index4, iE1, iE3)*I0(iCase)
      ENDIF

    ENDDO

  END SUBROUTINE CalculateAllR1R2R3

  SUBROUTINE CalculateR1R2R3( E1, E3, costh, A, B, C, I0_val, I1_val, I2_val, R1, R2, R3 )

    REAL(DP), INTENT(IN)  :: E1, E3, costh, I0_val, I1_val, I2_val
    REAL(DP), INTENT(IN)  :: A(2), B(2), C(3) ! Notice that A3 and B3 are identically zero
    REAL(DP), INTENT(OUT) :: R1, R2, R3

    ! --- Delta (Guo Eq. 4) ---
    ! Delta = SQRT(MAX(E1**2 - 2.0d0*E1*E3*costh + E3**2, 0.0d0))   ! Guo Eq. 4
    ! --- Notice that 1.0d0 / (16.0d0 * pi * Delta5) is built into A, B, C ---
    ! In principle this function does not need costh as input but for clarity
    ! we leave it in

    R1 = A(1)*I2_val + B(1)*I1_val + C(1)*I0_val   ! Guo Eq. 3
    R2 = A(2)*I2_val + B(2)*I1_val + C(2)*I0_val   ! Guo Eq. 3
    R3 =                             C(3)*I0_val   ! Guo Eq. 3

  END SUBROUTINE CalculateR1R2R3

  SUBROUTINE SetChemPotDistinctCases(Mu_e, Mu_mu, ChemPotPair)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)  :: Mu_e, Mu_mu
    REAL(DP), INTENT(OUT) :: ChemPotPair(nDistinctCasesMax,2)

    ChemPotPair(i_em_em,1) = Mu_e
    ChemPotPair(i_em_em,2) = Mu_e

    ChemPotPair(i_ep_ep,1) = -Mu_e
    ChemPotPair(i_ep_ep,2) = -Mu_e

    ChemPotPair(i_mm_mm,1) = Mu_mu
    ChemPotPair(i_mm_mm,2) = Mu_mu

    ChemPotPair(i_mp_mp,1) = -Mu_mu
    ChemPotPair(i_mp_mp,2) = -Mu_mu

    ChemPotPair(i_em_mm,1) = Mu_e
    ChemPotPair(i_em_mm,2) = Mu_mu

    ChemPotPair(i_mm_em,1) = Mu_mu
    ChemPotPair(i_mm_em,2) = Mu_e

    ChemPotPair(i_ep_mp,1) = -Mu_e
    ChemPotPair(i_ep_mp,2) = -Mu_mu

    ChemPotPair(i_mp_ep,1) = -Mu_mu
    ChemPotPair(i_mp_ep,2) = -Mu_e

    ChemPotPair(i_IMD_m,1) =  Mu_e
    ChemPotPair(i_IMD_m,2) =  Mu_mu
    ChemPotPair(i_IMD_p,1) = -Mu_e
    ChemPotPair(i_IMD_p,2) = -Mu_mu

  END SUBROUTINE SetChemPotDistinctCases

  SUBROUTINE CalculateDistinctI0I1I2( E1, E3, costh, T, Mu_e, Mu_mu, I0, I1, I2, &
                                      NeedCase_Option, costh_IMD_Option, costh_Scat_Option )

    REAL(DP), INTENT(IN)  :: E1, E3, costh, T, Mu_e, Mu_mu
    REAL(DP), INTENT(OUT) :: I0(nDistinctCases), I1(nDistinctCases), I2(nDistinctCases)
    LOGICAL, INTENT(IN), OPTIONAL :: NeedCase_Option(nDistinctCasesMax)
    REAL(DP), INTENT(IN), OPTIONAL :: costh_IMD_Option
    REAL(DP), INTENT(IN), OPTIONAL :: costh_Scat_Option(4)

    REAL(DP) :: Delta, DeltaA, xMu_l2, xMu_l4, m2, m4, disc, k_val, E_minus, E_plus, Q
    REAL(DP) :: one_minus_mu, one_minus_mu_imd, one_minus_mu_case, Denom, s_term, r_term, s_minus_IMD, s_plus_IMD
    REAL(DP) :: I0m, I1m, I2m, I0p, I1p, I2p
    REAL(DP) :: ChemPotPairDistinct(nDistinctCasesMax,2)
    INTEGER  :: iCase, iTrueCase, iMP

    I0 = 0.0d0
    I1 = 0.0d0
    I2 = 0.0d0

    one_minus_mu     = 1.0_DP - costh
    one_minus_mu_imd = one_minus_mu
    IF ( PRESENT(costh_IMD_Option) ) one_minus_mu_imd = 1.0_DP - costh_IMD_Option
    s_minus_IMD      = 0.5_DP * (MuonMass - ElectronMass)**2
    s_plus_IMD       = 0.5_DP * (MuonMass + ElectronMass)**2

    ! There are nDistinctCases different cases:
    CALL SetChemPotDistinctCases(Mu_e, Mu_mu, ChemPotPairDistinct)

    DO iCase=1,nDistinctCases

      iTrueCase = ChosenToTrueCaseMap(iCase)
      IF(PRESENT(NeedCase_Option))THEN
        IF(.NOT.NeedCase_Option(iTrueCase))CYCLE
      END IF
      m2        = MassPairDistinct(iTrueCase,1)
      m4        = MassPairDistinct(iTrueCase,2)

      xMu_l2 = ChemPotPairDistinct(iTrueCase,1)
      xMu_l4 = ChemPotPairDistinct(iTrueCase,2)

      Q = 0.5d0 * (m4**2 - m2**2)

      IF (iTrueCase == i_IMD_m .OR. iTrueCase == i_IMD_p) THEN

        ! ==============================================================
        ! IMD kinematics (Guo Eqs. 16-19)
        ! ==============================================================
        Denom = E1 * E3 * one_minus_mu_imd
        k_val = Q / Denom ! Guo Eq. 5
        IF (Denom >= s_minus_IMD .OR. k_val < k0_IMD) CYCLE ! Theta function, Guo Eq. 16

        DeltaA = SQRT( (E1 - E3)**2 + 2.0_DP * E1 * E3 * (2.0_DP - one_minus_mu_imd) ) ! Guo Eq. 17
        disc   = ( (s_minus_IMD - Denom) * (s_plus_IMD - Denom) ) / (Denom * Denom) ! Guo Eq. 17
        IF (disc < 0.0d0) CYCLE

        s_term  = (E3 + E1) * (k_val - 1.0_DP)
        r_term  = DeltaA * SQRT(disc)
        E_plus  = 0.5_DP * ( s_term + r_term ) ! Guo Eq. 17
        E_minus = ( Denom * (k_val - 1.0_DP)**2 + (m2**2 / Denom) * (DeltaA * DeltaA) ) / ( s_term + r_term )
        E_minus = MAX(E_minus, m2)
        E_plus  = MAX(E_plus , m2)
        IF (E_minus >= E_plus) CYCLE

        ! I_s = I_s(E_minus) - I_s(E_plus), both evaluated at (E1, -E3) (Guo Eq. 18).
        ! The interval is symmetric in E1 and E3. The two charge-conjugate
        ! baths have separate chemical potentials and share this kinematics.
        CALL Compute_Is_Integrals( E1, -E3, E_minus, T, xMu_l2, xMu_l4, I0m, I1m, I2m )
        CALL Compute_Is_Integrals( E1, -E3, E_plus , T, xMu_l2, xMu_l4, I0p, I1p, I2p )

        I0(iCase) = I0m - I0p
        I1(iCase) = I1m - I1p
        I2(iCase) = I2m - I2p

      ELSE

        IF ( PRESENT(costh_Scat_Option) ) THEN
          SELECT CASE( iTrueCase )
          CASE( i_em_em, i_ep_ep ); iMP = 1
          CASE( i_mm_mm, i_mp_mp ); iMP = 2
          CASE( i_em_mm, i_ep_mp ); iMP = 3
          CASE( i_mm_em, i_mp_ep ); iMP = 4
          END SELECT
          one_minus_mu_case = 1.0_DP - costh_Scat_Option(iMP)
        ELSE
          one_minus_mu_case = one_minus_mu
        END IF
        Delta = SQRT( (E1 - E3)**2 + 2.0_DP * E1 * E3 * one_minus_mu_case ) ! Guo Eq. 4
        IF (Delta < 1.0d-10 .OR. one_minus_mu_case < 1.0d-10) CYCLE

        Denom = E1 * E3 * one_minus_mu_case
        k_val = Q / Denom ! Guo Eq. 5
        disc  = (1.0d0 + k_val)**2 + 2.0d0 * m2**2 / Denom ! Guo Eq. 4
        IF (disc < 0.0d0) CYCLE

        s_term = (E3 - E1) * (1.0_DP + k_val)
        r_term = Delta * SQRT(disc)
        IF (s_term >= 0.0_DP) THEN
          E_minus = 0.5_DP * ( s_term + r_term ) ! Guo Eq. 4
        ELSE
          E_minus = ( Denom * (1.0_DP + k_val)**2 + (m2**2 / Denom) * (Delta * Delta) ) / ( r_term - s_term )
        END IF
        E_minus = MAX(E_minus, m2)

        CALL Compute_Is_Integrals( E1, E3, E_minus, T, xMu_l2, xMu_l4, I0(iCase), I1(iCase), I2(iCase) )

      ENDIF

    ENDDO

  END SUBROUTINE CalculateDistinctI0I1I2


  SUBROUTINE CalculateAllPhi0_collinear( iE1, E1, xT, Mu_e, Mu_mu, Phi0 )

    INTEGER,  INTENT(IN)  :: iE1
    REAL(DP), INTENT(IN)  :: E1, xT, Mu_e, Mu_mu
    REAL(DP), INTENT(OUT) :: Phi0(iProcessMax - iProcessMin + 1)

    INTEGER  :: iE2, iProcess, iCase, iTrueCase, idx
    REAL(DP) :: E2, wE2, xMu_l2, xMu_l4, f2, vacancy4, occ, xnode
    REAL(DP) :: val_H0I, val_H0II
    REAL(DP) :: ChemPotPairDistinct(nDistinctCasesMax,2)
    REAL(DP) :: integrand0I(nDistinctCasesMax), integrand0II(nDistinctCasesMax)

    integrand0I  = 0.0d0
    integrand0II = 0.0d0
    CALL SetChemPotDistinctCases(Mu_e, Mu_mu, ChemPotPairDistinct)

    DO iCase = 1, nDistinctCases
      iTrueCase = ChosenToTrueCaseMap(iCase)

      xMu_l2 = ChemPotPairDistinct(iTrueCase,1)
      xMu_l4 = ChemPotPairDistinct(iTrueCase,2)

      ! ================================================================
      ! PANEL 1: [0, E1] -- finite, use Gauss-Legendre.
      ! Affine-map the preallocated canonical [-1,1] grid to [0,E1].
      ! E2 = (E1/2)*(x_ref + 1),  weight scaled by (E1/2).
      ! ================================================================
      DO iE2 = 1, nE2_Lepton
        E2  = 0.5d0 * E1 * ( xa_GLeg_ref(iE2) + 1.0d0 )
        wE2 = 0.5d0 * E1 * wa_GLeg_ref(iE2)

        CALL CalculateCollinearH0(E1, E2, val_H0I, val_H0II)

        CALL FDPair(E2, xMu_l2, xT, f2, vacancy4)
        ! Reuse the same exponential only for identical chemical potentials.
        IF( xMu_l2 /= xMu_l4 ) vacancy4 = FD(-E2, -xMu_l4, xT)
        occ = f2 * vacancy4

        integrand0I(iTrueCase)  = integrand0I(iTrueCase)  + wE2 * occ * val_H0I
        integrand0II(iTrueCase) = integrand0II(iTrueCase) + wE2 * occ * val_H0II
      ENDDO

      ! ================================================================
      ! PANEL 2: [E1, infinity) -- semi-infinite, use Gauss-Laguerre.
      ! Map raw GLag nodes (weight e^{-x}) via E2 = E1 + x*T.
      ! The built-in e^{-x} must be undone (multiply by e^{+x}) since the
      ! true integrand is f2*(1-f4)*H0, not a pure exponential; xT is the
      ! dE2 = xT dx Jacobian.
      ! ================================================================
      DO iE2 = 1, nE2_Lepton
        xnode = xa_GLag(iE2)
        E2    = E1 + xnode * xT
        wE2   = wa_GLag(iE2) * EXP(xnode) * xT

        CALL CalculateCollinearH0(E1, E2, val_H0I, val_H0II)

        CALL FDPair(E2, xMu_l2, xT, f2, vacancy4)
        IF( xMu_l2 /= xMu_l4 ) vacancy4 = FD(-E2, -xMu_l4, xT)
        occ = f2 * vacancy4

        integrand0I(iTrueCase)  = integrand0I(iTrueCase)  + wE2 * occ * val_H0I
        integrand0II(iTrueCase) = integrand0II(iTrueCase) + wE2 * occ * val_H0II
      ENDDO

    ENDDO

    DO iProcess = iProcessMin, iProcessMax
      idx = iProcess - iProcessMin + 1
      iTrueCase = iDistinctMap(iProcess)

      Phi0(idx) = lam1(idx) * integrand0I(iTrueCase) + &
                  lam2(idx) * integrand0II(iTrueCase)
    END DO

    Phi0(:) = Phi0(:) / E1**4 * 4066026.8989943061

  END SUBROUTINE CalculateAllPhi0_collinear

  SUBROUTINE CalculateAllPhoutGeneral_collinear( iE1, E1, xT, Mu_e, Mu_mu, Phout, nL )

    INTEGER , INTENT(IN)  :: iE1
    REAL(DP), INTENT(IN)  :: E1, xT, Mu_e, Mu_mu
    REAL(DP), INTENT(OUT) :: Phout(iProcessMax - iProcessMin + 1, nL)
    INTEGER , INTENT(IN)  :: nL

    REAL(DP) :: ChemPotPairDistinct(nDistinctCasesMax,2)
    REAL(DP) :: integrand0I(nDistinctCasesMax), integrand0II(nDistinctCasesMax)
    REAL(DP) :: Phi0(iProcessMax - iProcessMin + 1)
    INTEGER  :: iL

    CALL CalculateAllPhi0_collinear( iE1, E1, xT, Mu_e, Mu_mu, Phi0 )

    Phout(:,1) = Phi0(:) * 0.5d0
    DO iL = 2, nL
      ! Here you have to reconstruct the kernel using eq. 42 from Mezzacappa & Bruenn 1993,
      ! and then integrate over angle to get all other Phis. My guess is that from Phi0 you can
      ! directly calculate all Phis perhaps without having to do the Theta loop but maybe not.
      ! Don't have time now to implement this. Phi0 should be enough.
      Phout(:,iL) = 0.0d0
    ENDDO

  END SUBROUTINE CalculateAllPhoutGeneral_collinear

END MODULE wlGeneralLeptonScatteringModuleThornadoInterface
