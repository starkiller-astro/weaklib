MODULE wlGeneralLeptonScatteringModuleThornadoInterface

  USE wlKindModule,         ONLY: dp
  USE wlEosConstantsModule, ONLY: &
    pi, Gw_MeV, hbarc, sin2W, me, mmu, cvel
  USE wlGeneralLeptonScatteringModule, ONLY: &
    SelectLambdaFromProcessIndex, &
    Compute_Is_Integrals, Compute_Is_Integrals_Pre, &
    Compute_Is_Integrals_Row, Compute_Is_Integrals_Pair_Row, Compute_Is_Integrals_IMD_Row, &
    Compute_LFE_LFC_Pair_Contract, Compute_IMD_Row_Contract, &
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
  !   A_Scat(nTheta, 2, nE1, nE3)
  !   B_Scat(nTheta, 2, 2, 2, nE1, nE3)  -- (iTh, iOrd, iM2, iM4, iE1, iE3)
  !   C_Scat(nTheta, 3, 2, 2, nE1, nE3)  -- (iTh, iOrd, iM2, iM4, iE1, iE3)
  REAL(DP), ALLOCATABLE    :: A_Scat(:, :, :, :)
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
    !$OMP   A_Scat, B_Scat, C_Scat, A_IMD, B_IMD, C_IMD, &
    !$OMP   ABC_LFE, ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$OMP   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W, &
    !$OMP   E_minus_Scat, E_minus_Scat_Min, E_minus_IMD, E_plus_IMD, &
    !$OMP   E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$OMP   E_minus_IMD_Min, IMD_ActiveCount, LegWeight_L01, &
    !$OMP   nThetaScattering, xa_cos_theta, wa_cos_theta, &
    !$OMP   xa_GLeg_ref, wa_GLeg_ref, xa_GLag, wa_GLag, &
    !$OMP   nDistinctCases, MassPairDistinct, iDistinctMap, &
    !$OMP   ChosenToTrueCaseMap, lam1, lam2, lam3 )
#elif defined(WEAKLIB_OACC)
    !$ACC DECLARE CREATE( iProcessMin, iProcessMax, nE2_Lepton, &
    !$ACC   A_Scat, B_Scat, C_Scat, A_IMD, B_IMD, C_IMD, &
    !$ACC   ABC_LFE, ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$ACC   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W, &
    !$ACC   E_minus_Scat, E_minus_Scat_Min, E_minus_IMD, E_plus_IMD, &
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
  PUBLIC :: CalculateDirectLeptonGrid_L0
  PUBLIC :: CalculateDirectLeptonRow_L0
  PUBLIC :: CalculateDirectLeptonPair_L0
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

    REAL(DP) :: E1, E2, E3, costh, Delta, Delta5, Inv16PiDelta5, E2_max
    INTEGER  :: iE1, iE2, iE3, iTh, iProcess, iCase, iMP, nPack

    REAL(DP) :: DeltaA, DeltaA5, Inv16PiDeltaA5, Q_mu_e, Q_e_mu
    REAL(DP) :: Q_mp(4), m2_mp(4), Denom, k_val, disc, Em, Ep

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
    ALLOCATE( A_Scat(nThetaScattering, 2, nE1, nE3) )
    ALLOCATE( B_Scat(nThetaScattering, 2, 2, 2, nE1, nE3) )
    ALLOCATE( C_Scat(nThetaScattering, 3, 2, 2, nE1, nE3) )
    ALLOCATE( E_minus_Scat(nThetaScattering, 4, nE1, nE3) )
    ALLOCATE( E_minus_Scat_Min(4, nE1, nE3) )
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

    Q_mu_e = 0.5d0 * (MuonMass**2 - ElectronMass**2)
    Q_e_mu = - Q_mu_e
    Q_mp   = [ 0.0_DP, 0.0_DP, Q_mu_e, Q_e_mu ]
    m2_mp  = [ ElectronMass, MuonMass, ElectronMass, MuonMass ]

    E_minus_Scat     = -1.0_DP
    E_minus_Scat_Min = HUGE(1.0_DP)
    IF (IncludeIMD) THEN
      E_minus_IMD     = -1.0_DP
      E_plus_IMD      = -1.0_DP
      E_minus_IMD_Min = HUGE(1.0_DP)
      IMD_ActiveCount = 0
    END IF

    DO iE3 = 1, nE3
      E3 = E3_array(iE3)
      DO iE1 = 1, nE1
        E1 = E1_array(iE1)
        DO iTh = 1, nThetaScattering
          costh  = xa_cos_theta(iTh)
          Delta  = SQRT(MAX(E1**2 - 2.0d0*E1*E3*costh + E3**2, 0.0d0))
          Delta5 = Delta**5
          Inv16PiDelta5 = 1.0_DP / (16.0_DP * pi * Delta5)

          A_Scat(iTh, 1, iE1, iE3) = A1_f(  E1,  E3, costh ) * Inv16PiDelta5
          A_Scat(iTh, 2, iE1, iE3) = A1_f( -E3, -E1, costh ) * Inv16PiDelta5

          B_Scat(iTh, 1, iABC_el, iABC_el, iE1, iE3) = B1_f(  E1,  E3, costh, 0.0d0 ) * Inv16PiDelta5
          B_Scat(iTh, 2, iABC_el, iABC_el, iE1, iE3) = B1_f( -E3, -E1, costh, 0.0d0 ) * Inv16PiDelta5

          B_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3) = B1_f(  E1,  E3, costh, Q_mu_e ) * Inv16PiDelta5
          B_Scat(iTh, 2, iABC_el, iABC_mu, iE1, iE3) = B1_f( -E3, -E1, costh, Q_mu_e ) * Inv16PiDelta5

          B_Scat(iTh, 1, iABC_mu, iABC_el, iE1, iE3) = B1_f(  E1,  E3, costh, Q_e_mu ) * Inv16PiDelta5
          B_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3) = B1_f( -E3, -E1, costh, Q_e_mu ) * Inv16PiDelta5

          B_Scat(iTh, 1, iABC_mu, iABC_mu, iE1, iE3) = B1_f(  E1,  E3, costh, 0.0d0 ) * Inv16PiDelta5
          B_Scat(iTh, 2, iABC_mu, iABC_mu, iE1, iE3) = B1_f( -E3, -E1, costh, 0.0d0 ) * Inv16PiDelta5

          C_Scat(iTh, 1, iABC_el, iABC_el, iE1, iE3) = C1_f(  E1,  E3, costh, 0.0d0, ElectronMass ) * Inv16PiDelta5
          C_Scat(iTh, 2, iABC_el, iABC_el, iE1, iE3) = C1_f( -E3, -E1, costh, 0.0d0, ElectronMass ) * Inv16PiDelta5
          C_Scat(iTh, 3, iABC_el, iABC_el, iE1, iE3) = C3_f(  E1,  E3, costh, ElectronMass, ElectronMass ) * Inv16PiDelta5

          C_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3) = C1_f(  E1,  E3, costh, Q_mu_e, ElectronMass ) * Inv16PiDelta5
          C_Scat(iTh, 2, iABC_el, iABC_mu, iE1, iE3) = C1_f( -E3, -E1, costh, Q_mu_e, ElectronMass ) * Inv16PiDelta5
          C_Scat(iTh, 3, iABC_el, iABC_mu, iE1, iE3) = C3_f(  E1,  E3, costh, ElectronMass, MuonMass ) * Inv16PiDelta5

          C_Scat(iTh, 1, iABC_mu, iABC_el, iE1, iE3) = C1_f(  E1,  E3, costh, Q_e_mu, MuonMass ) * Inv16PiDelta5
          C_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3) = C1_f( -E3, -E1, costh, Q_e_mu, MuonMass ) * Inv16PiDelta5
          C_Scat(iTh, 3, iABC_mu, iABC_el, iE1, iE3) = C3_f(  E1,  E3, costh, MuonMass, ElectronMass ) * Inv16PiDelta5

          C_Scat(iTh, 1, iABC_mu, iABC_mu, iE1, iE3) = C1_f(  E1,  E3, costh, 0.0d0, MuonMass ) * Inv16PiDelta5
          C_Scat(iTh, 2, iABC_mu, iABC_mu, iE1, iE3) = C1_f( -E3, -E1, costh, 0.0d0, MuonMass ) * Inv16PiDelta5
          C_Scat(iTh, 3, iABC_mu, iABC_mu, iE1, iE3) = C3_f(  E1,  E3, costh, MuonMass, MuonMass ) * Inv16PiDelta5

          ! Precompute Guo Eqs. 4-5 lower kinematic energy bound E_minus for all 4 mass pairs
          IF ( Delta >= 1.0e-10_DP .AND. (1.0_DP - costh) >= 1.0e-10_DP ) THEN
            Denom = E1 * E3 * (1.0_DP - costh)
            DO iMP = 1, 4
              k_val = Q_mp(iMP) / Denom
              disc  = (1.0_DP + k_val)**2 + 2.0_DP * m2_mp(iMP)**2 / Denom
              IF ( disc >= 0.0_DP ) THEN
                Em = 0.5_DP * ( (E3 - E1) * (1.0_DP + k_val) + Delta * SQRT(disc) )
                Em = MAX( Em, m2_mp(iMP) )
                E_minus_Scat(iTh, iMP, iE1, iE3) = Em
                E_minus_Scat_Min(iMP, iE1, iE3)  = MIN( E_minus_Scat_Min(iMP, iE1, iE3), Em )
              END IF
            END DO
          END IF

          IF (IncludeIMD) THEN
            DeltaA  = SQRT(MAX(E1**2 + 2.0d0*E1*E3*costh + E3**2, 0.0d0))
            DeltaA5 = DeltaA**5
            Inv16PiDeltaA5 = 1.0_DP / (16.0_DP * pi * DeltaA5)

            A_IMD(iTh, 1, iE1, iE3) = A1_f(  E1, -E3, costh ) * Inv16PiDeltaA5
            A_IMD(iTh, 2, iE1, iE3) = A1_f(  E3, -E1, costh ) * Inv16PiDeltaA5

            B_IMD(iTh, 1, iE1, iE3) = B1_f(  E1, -E3, costh, Q_mu_e ) * Inv16PiDeltaA5
            B_IMD(iTh, 2, iE1, iE3) = B1_f(  E3, -E1, costh, Q_mu_e ) * Inv16PiDeltaA5

            C_IMD(iTh, 1, iE1, iE3) = C1_f(  E1, -E3, costh, Q_mu_e, ElectronMass ) * Inv16PiDeltaA5
            C_IMD(iTh, 2, iE1, iE3) = C1_f(  E3, -E1, costh, Q_mu_e, ElectronMass ) * Inv16PiDeltaA5

            ! Precompute Guo Eqs. 16-17 IMD kinematic window [E_minus, E_plus]
            Denom = E1 * E3 * (1.0_DP - costh)
            k_val = Q_mu_e / Denom
            IF ( k_val >= k0_IMD ) THEN
              disc = (1.0_DP - k_val)**2 - 2.0_DP * ElectronMass**2 / Denom
              IF ( disc >= 0.0_DP ) THEN
                Em = 0.5_DP * ( (E3 + E1) * (k_val - 1.0_DP) - DeltaA * SQRT(disc) )
                Ep = 0.5_DP * ( (E3 + E1) * (k_val - 1.0_DP) + DeltaA * SQRT(disc) )
                Em = MAX( Em, ElectronMass )
                Ep = MAX( Ep, ElectronMass )
                IF ( Em < Ep ) THEN
                  E_minus_IMD(iTh, iE1, iE3)  = Em
                  E_plus_IMD(iTh, iE1, iE3)   = Ep
                  E_minus_IMD_Min(iE1, iE3)   = MIN( E_minus_IMD_Min(iE1, iE3), Em )
                  IMD_ActiveCount(iE1, iE3)   = IMD_ActiveCount(iE1, iE3) + 1
                END IF
              END IF
            END IF
          ENDIF

        ENDDO
      ENDDO
    ENDDO

    DO iE3 = 1, nE3
      DO iE1 = 1, nE1
        ABC_LFE(:, 1, iE1, iE3) = A_Scat(:, 1, iE1, iE3)
        ABC_LFE(:, 2, iE1, iE3) = B_Scat(:, 1, iABC_el, iABC_mu, iE1, iE3)
        ABC_LFE(:, 3, iE1, iE3) = C_Scat(:, 1, iABC_el, iABC_mu, iE1, iE3)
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
          ABC_LFC(:, 1, iE1, iE3)  = A_Scat(:, 2, iE3, iE1)
          ABC_LFC(:, 2, iE1, iE3)  = B_Scat(:, 2, iABC_mu, iABC_el, iE3, iE1)
          ABC_LFC(:, 3, iE1, iE3)  = C_Scat(:, 2, iABC_mu, iABC_el, iE3, iE1)
          E_minus_LFC(:, iE1, iE3) = E_minus_Scat(:, 4, iE3, iE1)
          nPack = 0
          DO iTh = 1, nThetaScattering
            IF ( E_minus_Scat(iTh, 3, iE1, iE3) >= 0.0_DP .AND. E_minus_LFC(iTh, iE1, iE3) >= 0.0_DP ) THEN
              nPack = nPack + 1
              E_minus_LFE_Pack(nPack, iE1, iE3) = E_minus_Scat(iTh, 3, iE1, iE3)
              E_minus_LFC_Pack(nPack, iE1, iE3) = E_minus_LFC(iTh, iE1, iE3)
              ABC_LFE_W(nPack, 1:3, iE1, iE3)   = wa_cos_theta(iTh) * ABC_LFE(iTh, 1:3, iE1, iE3)
              ABC_LFC_W(nPack, 1:3, iE1, iE3)   = wa_cos_theta(iTh) * ABC_LFC(iTh, 1:3, iE1, iE3)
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
              ABC_IMD_W(nPack, 1, 1, iE1, iE3)  = wa_cos_theta(iTh) * A_IMD(iTh, 1, iE1, iE3)
              ABC_IMD_W(nPack, 2, 1, iE1, iE3)  = wa_cos_theta(iTh) * B_IMD(iTh, 1, iE1, iE3)
              ABC_IMD_W(nPack, 3, 1, iE1, iE3)  = wa_cos_theta(iTh) * C_IMD(iTh, 1, iE1, iE3)
              ABC_IMD_W(nPack, 1, 2, iE1, iE3)  = wa_cos_theta(iTh) * A_IMD(iTh, 2, iE1, iE3)
              ABC_IMD_W(nPack, 2, 2, iE1, iE3)  = wa_cos_theta(iTh) * B_IMD(iTh, 2, iE1, iE3)
              ABC_IMD_W(nPack, 3, 2, iE1, iE3)  = wa_cos_theta(iTh) * C_IMD(iTh, 2, iE1, iE3)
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
    !$OMP TARGET ENTER DATA MAP( to: A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$OMP   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$OMP   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$OMP   xa_GLag, wa_GLag, MassPairDistinct, iDistinctMap, &
    !$OMP   ChosenToTrueCaseMap, lam1, lam2, lam3, &
    !$OMP   iProcessMin, iProcessMax, nE2_Lepton, nThetaScattering, nDistinctCases )
    IF( nE1 == nE3 )THEN
    !$OMP TARGET ENTER DATA MAP( to: ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$OMP   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( IncludeIMD )THEN
    !$OMP TARGET ENTER DATA MAP( to: A_IMD, B_IMD, C_IMD, &
    !$OMP   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$OMP   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#elif defined(WEAKLIB_OACC)
    !$ACC UPDATE DEVICE( A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$ACC   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$ACC   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$ACC   xa_GLag, wa_GLag, MassPairDistinct, iDistinctMap, &
    !$ACC   ChosenToTrueCaseMap, lam1, lam2, lam3, &
    !$ACC   iProcessMin, iProcessMax, nE2_Lepton, nThetaScattering, nDistinctCases )
    IF( nE1 == nE3 )THEN
    !$ACC UPDATE DEVICE( ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$ACC   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( IncludeIMD )THEN
    !$ACC UPDATE DEVICE( A_IMD, B_IMD, C_IMD, &
    !$ACC   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$ACC   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#endif


  END SUBROUTINE InitGeneralScatteringKernels

  SUBROUTINE FinalizeGeneralScatteringKernels()

#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( delete: A_Scat, B_Scat, C_Scat, ABC_LFE, &
    !$OMP   E_minus_Scat, E_minus_Scat_Min, LegWeight_L01, &
    !$OMP   xa_cos_theta, wa_cos_theta, xa_GLeg_ref, wa_GLeg_ref, &
    !$OMP   xa_GLag, wa_GLag, MassPairDistinct, iDistinctMap, &
    !$OMP   ChosenToTrueCaseMap, lam1, lam2, lam3, &
    !$OMP   iProcessMin, iProcessMax, nE2_Lepton, nThetaScattering, nDistinctCases )
    IF( ALLOCATED(ABC_LFC) )THEN
    !$OMP TARGET EXIT DATA MAP( delete: ABC_LFC, E_minus_LFC, LFE_ActiveCount, &
    !$OMP   E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    IF( ALLOCATED(A_IMD) )THEN
    !$OMP TARGET EXIT DATA MAP( delete: A_IMD, B_IMD, C_IMD, &
    !$OMP   E_minus_IMD, E_plus_IMD, E_minus_IMD_Pack, E_plus_IMD_Pack, ABC_IMD_W, &
    !$OMP   E_minus_IMD_Min, IMD_ActiveCount )
    END IF
#endif

    DEALLOCATE( lam1, lam2, lam3, A_Scat, B_Scat, C_Scat, ABC_LFE )
    IF ( ALLOCATED(ABC_LFC) ) THEN
      DEALLOCATE( ABC_LFC, E_minus_LFC, LFE_ActiveCount, E_minus_LFE_Pack, E_minus_LFC_Pack, ABC_LFE_W, ABC_LFC_W )
    END IF
    DEALLOCATE( E_minus_Scat, E_minus_Scat_Min, LegWeight_L01 )
    DEALLOCATE( xa_cos_theta, wa_cos_theta )
    DEALLOCATE( xa_GLeg_ref, wa_GLeg_ref, xa_GLag, wa_GLag )
    DEALLOCATE( ChosenToTrueCaseMap )
    IF ( ALLOCATED(A_IMD) ) THEN
      DEALLOCATE( A_IMD, B_IMD, C_IMD )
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
            wTh = wa_cos_theta(iTh)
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
            costh = xa_cos_theta(iTh)
            DO iL = 1, nL
              IF( iL <= 2 )THEN
                Pl_mu = LegWeight_L01(iTh, iL)
              ELSE
                Pl_mu = LegendrePolynomial(iL - 1, costh) * wa_cos_theta(iTh)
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
            wTh = wa_cos_theta(iTh)
            I0v = I0v * wTh
            I1v = I1v * wTh
            I2v = I2v * wTh
            sR1 = sR1 + A_Scat(iTh, 1, iE1, iE3)*I2v &
                      + B_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I1v &
                      + C_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I0v
            sR2 = sR2 + A_Scat(iTh, 2, iE1, iE3)*I2v &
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
            R1v = A_Scat(iTh, 1, iE1, iE3)*I2v &
                + B_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I1v &
                + C_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I0v
            R2v = A_Scat(iTh, 2, iE1, iE3)*I2v &
                + B_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I1v &
                + C_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I0v
            R3v = C_Scat(iTh, 3, Index2, Index4, iE1, iE3)*I0v
            costh = xa_cos_theta(iTh)
            DO iL = 1, nL
              IF( iL <= 2 )THEN
                Pl_mu = LegWeight_L01(iTh, iL)
              ELSE
                Pl_mu = LegendrePolynomial(iL - 1, costh) * wa_cos_theta(iTh)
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


  SUBROUTINE CalculateDirectLeptonGrid_L0 &
    ( EnergyMeV, nE, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, Scattering, Flavor )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates all enabled direct (on-the-fly) zeroth-moment general-lepton kernels
    ! over the full (nE, nE) energy grid at a single thermodynamic state (T, Mu_e, Mu_mu) [MeV]
    ! by looping over independent energy rows iE3 = 1..nE (identical to GPU row kernel).
    INTEGER,  INTENT(IN)    :: nE, nS
    REAL(DP), INTENT(IN)    :: EnergyMeV(nE), T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)    :: DirectEnabled(5)
    REAL(DP), INTENT(INOUT) :: Scattering(nE, nE, nS, 2)
    REAL(DP), INTENT(INOUT) :: Flavor(nE, nE, 2, 3)

    INTEGER :: iE3

    IF( .NOT. ANY(DirectEnabled) ) RETURN
    DO iE3 = 1, nE
      CALL CalculateDirectLeptonRow_L0 &
        ( iE3, EnergyMeV, nE, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, Scattering, Flavor )
    END DO
  END SUBROUTINE CalculateDirectLeptonGrid_L0


  SUBROUTINE CalculateDirectLeptonRow_L0 &
    ( iE3, EnergyMeV, nE, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, Scattering, Flavor )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates one energy row iE3 (1..nE) of all enabled direct (on-the-fly)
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
    INTEGER  :: nTh, iE1, iTh, iS, RawProc, idx1, idx2, iPart, iMP, iIdx, iCh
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
    !        Only upper triangle iE1 >= iE3 is needed; l- and l+ share xi and fg.
    ! -------------------------------------------------------------------
    DO iPart = 1, 2
      IF( .NOT. DirectEnabled(iPart) ) CYCLE
      iMP  = iPart
      iIdx = MERGE( iABC_el, iABC_mu, iPart == 1 )
      eta1 = MERGE( MuE_T, MuM_T, iPart == 1 )
      eta2 = -eta1

      DO iE1 = iE3, nE
        IF( E_minus_Scat_Min(iMP, iE1, iE3) > 0.5_DP * HUGE(1.0_DP) ) CYCLE
        dE_T      = ( EnergyMeV(iE3) - EnergyMeV(iE1) ) * InvT
        etap1     = eta1 + dE_T
        etap2     = eta2 + dE_T
        xi        = dE_T
        IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
        IF( IsSmallXi )THEN
          fg = 0.0_DP
        ELSE
          fg = Eval_f_gamma( xi )
          IF( fg == 0.0_DP ) CYCLE
        END IF

        Em      = E_minus_Scat_Min(iMP, iE1, iE3) * InvT
        zMaxA   = MAX(eta1, etap1) - Em
        zMaxB   = MAX(eta2, etap2) - Em
        ActiveA = ( zMaxA >= Direct_UnderflowCut )
        ActiveB = ( zMaxB >= Direct_UnderflowCut )
        IF( .NOT. (ActiveA .OR. ActiveB) ) CYCLE

        ! Exact binary64 conjugate-bath pruning: Val1 + Val2 drops the suppressed
        ! conjugate bath when its occupation is < exp(-65) ~ 5.9e-29 of the dominant bath.
        IF( ActiveA .AND. ActiveB )THEN
          IF( zMaxB < MIN( 0.0_DP, zMaxA ) - ConjBathUnderflowGap )THEN
            ActiveB = .FALSE.
          ELSE IF( zMaxA < MIN( 0.0_DP, zMaxB ) - ConjBathUnderflowGap )THEN
            ActiveA = .FALSE.
          END IF
        END IF

        R1a = 0.0_DP
        R2a = 0.0_DP
        R3a = 0.0_DP
        R1b = 0.0_DP
        R2b = 0.0_DP
        R3b = 0.0_DP

        IF( UseRowBuf )THEN
          IF( ActiveA .AND. ActiveB )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta2, etap2, xi, IsSmallXi, fg, I0w2(1:nTh), I1w2(1:nTh), I2w2(1:nTh) )
            ! Fuse e-/mu- and e+/mu+ contractions to read A_Scat/B_Scat/C_Scat once.
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD REDUCTION(+:R1a,R2a,R3a,R1b,R2b,R3b)
#endif
            DO iTh = 1, nTh
              R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R3a = R3a + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R1b = R1b + A_Scat(iTh, 1, iE1, iE3)*I2w2(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w2(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w2(iTh)
              R2b = R2b + A_Scat(iTh, 2, iE1, iE3)*I2w2(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w2(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w2(iTh)
              R3b = R3b + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w2(iTh)
            END DO
          ELSE IF( ActiveA )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD REDUCTION(+:R1a,R2a,R3a)
#endif
            DO iTh = 1, nTh
              R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R3a = R3a + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w(iTh)
            END DO
          ELSE IF( ActiveB )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta2, etap2, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD REDUCTION(+:R1b,R2b,R3b)
#endif
            DO iTh = 1, nTh
              R1b = R1b + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R2b = R2b + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R3b = R3b + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w(iTh)
            END DO
          END IF
        ELSE
          DO iTh = 1, nTh
            Em = E_minus_Scat(iTh, iMP, iE1, iE3)
            IF( Em < 0.0_DP ) CYCLE
            wTh = wa_cos_theta(iTh)
            IF( ActiveA )THEN
              CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
              I0v = I0v * wTh
              I1v = I1v * wTh
              I2v = I2v * wTh
              R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2v &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0v
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2v &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0v
              R3a = R3a + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0v
            END IF
            IF( ActiveB )THEN
              CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta2, etap2, xi, IsSmallXi, fg, I0v, I1v, I2v )
              I0v = I0v * wTh
              I1v = I1v * wTh
              I2v = I2v * wTh
              R1b = R1b + A_Scat(iTh, 1, iE1, iE3)*I2v &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0v
              R2b = R2b + A_Scat(iTh, 2, iE1, iE3)*I2v &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0v
              R3b = R3b + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0v
            END IF
          END DO
        END IF

        DO iS = 1, nS
          RawProc = 1 + 12 * (iPart - 1) + 2 * (iS - 1)
          idx1 = RawProc - iProcessMin + 1
          idx2 = idx1 + 1
          Val1 = MAX( 0.0_DP, (lam1(idx1)*R1a + lam2(idx1)*R2a + lam3(idx1)*R3a) * Scale0 )
          Val2 = MAX( 0.0_DP, (lam1(idx2)*R1b + lam2(idx2)*R2b + lam3(idx2)*R3b) * Scale0 )
          Scattering(iE3, iE1, iS, iPart) = Val1 + Val2
        END DO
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
                ( nTh, E_minus_Scat(:, 3, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                  eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
              DO iTh = 1, nTh
                R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                          + B_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I1w(iTh) &
                          + C_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I0w(iTh)
              END DO
            ELSE
              DO iTh = 1, nTh
                Ep = E_minus_Scat(iTh, 3, iE1, iE3)
                IF( Ep < 0.0_DP ) CYCLE
                CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
                wTh = wa_cos_theta(iTh)
                R1a = R1a + wTh * ( A_Scat(iTh, 1, iE1, iE3)*I2v &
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
                ( nTh, E_minus_Scat(:, 4, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                  eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
              DO iTh = 1, nTh
                R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                          + B_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I1w(iTh) &
                          + C_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I0w(iTh)
              END DO
            ELSE
              DO iTh = 1, nTh
                Ep = E_minus_Scat(iTh, 4, iE1, iE3)
                IF( Ep < 0.0_DP ) CYCLE
                CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
                wTh = wa_cos_theta(iTh)
                R2a = R2a + wTh * ( A_Scat(iTh, 2, iE1, iE3)*I2v &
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
              wTh = wa_cos_theta(iTh)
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

  END SUBROUTINE CalculateDirectLeptonRow_L0


  SUBROUTINE CalculateDirectLeptonPair_L0 &
    ( iE1, iE3, E1, E3, nS, T, Mu_e, Mu_mu, DirectEnabled, NativeKernelScale, &
      ScatPair, LFE_Pair, LFC_Pair, LFC_IsTransposed, IMD_Pair, IMD_TransPair )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates all enabled direct (on-the-fly) zeroth-moment general-lepton kernels
    ! for a single (iE1, iE3) energy pair at thermodynamic state (T, Mu_e, Mu_mu) [MeV].
    ! Race-free for COLLAPSE(3) (iE1, iE3, iX) execution on GPU, with bit-for-bit
    ! identical quadrature and conjugate-bath algebra to CalculateDirectLeptonRow_L0.
    INTEGER,  INTENT(IN)  :: iE1, iE3, nS
    REAL(DP), INTENT(IN)  :: E1, E3, T, Mu_e, Mu_mu, NativeKernelScale
    LOGICAL,  INTENT(IN)  :: DirectEnabled(5)
    REAL(DP), INTENT(OUT) :: ScatPair(6, 2)
    REAL(DP), INTENT(OUT) :: LFE_Pair(2), LFC_Pair(2)
    LOGICAL,  INTENT(OUT) :: LFC_IsTransposed
    REAL(DP), INTENT(OUT) :: IMD_Pair(2), IMD_TransPair(2)

    INTEGER,  PARAMETER :: nThetaBufMax = 64
    REAL(DP), PARAMETER :: ConjBathUnderflowGap = 65.0_DP ! exp(-65) ~ 5.9e-29 << eps_mach
    REAL(DP) :: InvT, T2, T3, MuE_T, MuM_T, Scale0, dE_T, SumE_T
    REAL(DP) :: eta1, etap1, eta2, etap2, xi, fg, fg2, wTh, Em, Ep, zMaxA, zMaxB
    REAL(DP) :: I0v, I1v, I2v, I0m, I1m, I2m, I0p, I1p, I2p
    REAL(DP) :: I0w(nThetaBufMax), I1w(nThetaBufMax), I2w(nThetaBufMax)
    REAL(DP) :: I0w2(nThetaBufMax), I1w2(nThetaBufMax), I2w2(nThetaBufMax)
    REAL(DP) :: R1a, R2a, R3a, R1b, R2b, R3b, Val1, Val2, LamScale, LamScale2
    INTEGER  :: nTh, iTh, iS, RawProc, idx1, idx2, iPart, iMP, iIdx, iCh
    LOGICAL  :: IsSmallXi, ActiveA, ActiveB, UseRowBuf

    ScatPair         = 0.0_DP
    LFE_Pair         = 0.0_DP
    LFC_Pair         = 0.0_DP
    LFC_IsTransposed = .FALSE.
    IMD_Pair         = 0.0_DP
    IMD_TransPair    = 0.0_DP
    IF( .NOT. ANY(DirectEnabled) ) RETURN

    nTh       = nThetaScattering
    UseRowBuf = ( nTh <= nThetaBufMax )
    InvT      = 1.0_DP / T
    T2        = T * T
    T3        = T2 * T
    MuE_T     = Mu_e * InvT
    MuM_T     = Mu_mu * InvT
    Scale0    = 0.5_DP * conv_fac * NativeKernelScale
    dE_T      = ( E3 - E1 ) * InvT

    ! 1 & 2. NES (iPart=1) and NMS (iPart=2), upper triangle iE1 >= iE3 only.
    IF( iE1 >= iE3 )THEN
      DO iPart = 1, 2
        IF( .NOT. DirectEnabled(iPart) ) CYCLE
        iMP  = iPart
        IF( E_minus_Scat_Min(iMP, iE1, iE3) > 0.5_DP * HUGE(1.0_DP) ) CYCLE
        iIdx = MERGE( iABC_el, iABC_mu, iPart == 1 )
        eta1 = MERGE( MuE_T, MuM_T, iPart == 1 )
        eta2 = -eta1

        etap1     = eta1 + dE_T
        etap2     = eta2 + dE_T
        xi        = dE_T
        IsSmallXi = ( ABS(xi) <= LeptonBalanceSeriesThreshold )
        IF( IsSmallXi )THEN
          fg = 0.0_DP
        ELSE
          fg = Eval_f_gamma( xi )
          IF( fg == 0.0_DP ) CYCLE
        END IF

        Em      = E_minus_Scat_Min(iMP, iE1, iE3) * InvT
        zMaxA   = MAX(eta1, etap1) - Em
        zMaxB   = MAX(eta2, etap2) - Em
        ActiveA = ( zMaxA >= Direct_UnderflowCut )
        ActiveB = ( zMaxB >= Direct_UnderflowCut )
        IF( .NOT. (ActiveA .OR. ActiveB) ) CYCLE

        IF( ActiveA .AND. ActiveB )THEN
          IF( zMaxB < MIN( 0.0_DP, zMaxA ) - ConjBathUnderflowGap )THEN
            ActiveB = .FALSE.
          ELSE IF( zMaxA < MIN( 0.0_DP, zMaxB ) - ConjBathUnderflowGap )THEN
            ActiveA = .FALSE.
          END IF
        END IF

        R1a = 0.0_DP; R2a = 0.0_DP; R3a = 0.0_DP
        R1b = 0.0_DP; R2b = 0.0_DP; R3b = 0.0_DP

        IF( UseRowBuf )THEN
          IF( ActiveA .AND. ActiveB )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta2, etap2, xi, IsSmallXi, fg, I0w2(1:nTh), I1w2(1:nTh), I2w2(1:nTh) )
            DO iTh = 1, nTh
              R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R3a = R3a + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R1b = R1b + A_Scat(iTh, 1, iE1, iE3)*I2w2(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w2(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w2(iTh)
              R2b = R2b + A_Scat(iTh, 2, iE1, iE3)*I2w2(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w2(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w2(iTh)
              R3b = R3b + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w2(iTh)
            END DO
          ELSE IF( ActiveA )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
            DO iTh = 1, nTh
              R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R3a = R3a + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w(iTh)
            END DO
          ELSE IF( ActiveB )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, iMP, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta2, etap2, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
            DO iTh = 1, nTh
              R1b = R1b + A_Scat(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R2b = R2b + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0w(iTh)
              R3b = R3b + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0w(iTh)
            END DO
          END IF
        ELSE
          DO iTh = 1, nTh
            Em = E_minus_Scat(iTh, iMP, iE1, iE3)
            IF( Em < 0.0_DP ) CYCLE
            wTh = wa_cos_theta(iTh)
            IF( ActiveA )THEN
              CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
              I0v = I0v * wTh; I1v = I1v * wTh; I2v = I2v * wTh
              R1a = R1a + A_Scat(iTh, 1, iE1, iE3)*I2v &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0v
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2v &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0v
              R3a = R3a + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0v
            END IF
            IF( ActiveB )THEN
              CALL Compute_Is_Integrals_Pre( Em * InvT, T, T2, T3, eta2, etap2, xi, IsSmallXi, fg, I0v, I1v, I2v )
              I0v = I0v * wTh; I1v = I1v * wTh; I2v = I2v * wTh
              R1b = R1b + A_Scat(iTh, 1, iE1, iE3)*I2v &
                        + B_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 1, iIdx, iIdx, iE1, iE3)*I0v
              R2b = R2b + A_Scat(iTh, 2, iE1, iE3)*I2v &
                        + B_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I1v &
                        + C_Scat(iTh, 2, iIdx, iIdx, iE1, iE3)*I0v
              R3b = R3b + C_Scat(iTh, 3, iIdx, iIdx, iE1, iE3)*I0v
            END IF
          END DO
        END IF

        DO iS = 1, nS
          RawProc = 1 + 12 * (iPart - 1) + 2 * (iS - 1)
          idx1 = RawProc - iProcessMin + 1
          idx2 = idx1 + 1
          Val1 = MAX( 0.0_DP, (lam1(idx1)*R1a + lam2(idx1)*R2a + lam3(idx1)*R3a) * Scale0 )
          Val2 = MAX( 0.0_DP, (lam1(idx2)*R1b + lam2(idx2)*R2b + lam3(idx2)*R3b) * Scale0 )
          ScatPair(iS, iPart) = Val1 + Val2
        END DO
      END DO
    END IF

    ! 3 & 4. LFE (25, 27) and LFC (29, 31).
    IF( DirectEnabled(3) .AND. DirectEnabled(4) .AND. UseRowBuf )THEN
      LFC_IsTransposed = .TRUE.
      IF( LFE_ActiveCount(iE1, iE3) > 0 )THEN
        LamScale  = lam1(25 - iProcessMin + 1) * Scale0
        LamScale2 = lam2(29 - iProcessMin + 1) * Scale0
        Em        = E_minus_Scat_Min(3, iE1, iE3) * InvT
        CALL EvalDirectLFELFC_FusedPair &
          ( iE1, iE3, nTh, Em, InvT, T, T2, T3, MuE_T, MuM_T, dE_T, LamScale, LamScale2, &
            LFE_Pair(1), LFE_Pair(2), LFC_Pair(1), LFC_Pair(2) )
      END IF
    ELSE
      IF( DirectEnabled(3) .AND. E_minus_Scat_Min(3, iE1, iE3) <= 0.5_DP * HUGE(1.0_DP) )THEN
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
            fg = 0.0_DP
          ELSE
            fg = Eval_f_gamma( xi )
            IF( fg == 0.0_DP ) CYCLE
          END IF

          R1a = 0.0_DP
          IF( UseRowBuf )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, 3, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
            DO iTh = 1, nTh
              R1a = R1a + ABC_LFE(iTh, 1, iE1, iE3)*I2w(iTh) &
                        + ABC_LFE(iTh, 2, iE1, iE3)*I1w(iTh) &
                        + ABC_LFE(iTh, 3, iE1, iE3)*I0w(iTh)
            END DO
          ELSE
            DO iTh = 1, nTh
              Ep = E_minus_Scat(iTh, 3, iE1, iE3)
              IF( Ep < 0.0_DP ) CYCLE
              CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
              wTh = wa_cos_theta(iTh)
              R1a = R1a + wTh * ( A_Scat(iTh, 1, iE1, iE3)*I2v &
                                + B_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I1v &
                                + C_Scat(iTh, 1, iABC_el, iABC_mu, iE1, iE3)*I0v )
            END DO
          END IF
          LFE_Pair(iCh) = MAX( 0.0_DP, R1a * LamScale )
        END DO
      END IF

      IF( DirectEnabled(4) .AND. E_minus_Scat_Min(4, iE1, iE3) <= 0.5_DP * HUGE(1.0_DP) )THEN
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
            fg = 0.0_DP
          ELSE
            fg = Eval_f_gamma( xi )
            IF( fg == 0.0_DP ) CYCLE
          END IF

          R2a = 0.0_DP
          IF( UseRowBuf )THEN
            CALL Compute_Is_Integrals_Row &
              ( nTh, E_minus_Scat(:, 4, iE1, iE3), wa_cos_theta, InvT, T, T2, T3, &
                eta1, etap1, xi, IsSmallXi, fg, I0w(1:nTh), I1w(1:nTh), I2w(1:nTh) )
            DO iTh = 1, nTh
              R2a = R2a + A_Scat(iTh, 2, iE1, iE3)*I2w(iTh) &
                        + B_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I1w(iTh) &
                        + C_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I0w(iTh)
            END DO
          ELSE
            DO iTh = 1, nTh
              Ep = E_minus_Scat(iTh, 4, iE1, iE3)
              IF( Ep < 0.0_DP ) CYCLE
              CALL Compute_Is_Integrals_Pre( Ep * InvT, T, T2, T3, eta1, etap1, xi, IsSmallXi, fg, I0v, I1v, I2v )
              wTh = wa_cos_theta(iTh)
              R2a = R2a + wTh * ( A_Scat(iTh, 2, iE1, iE3)*I2v &
                                + B_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I1v &
                                + C_Scat(iTh, 2, iABC_mu, iABC_el, iE1, iE3)*I0v )
            END DO
          END IF
          LFC_Pair(iCh) = MAX( 0.0_DP, R2a * LamScale )
        END DO
      END IF
    END IF

    ! 5. IMD (processes 33, 34), upper triangle iE1 >= iE3 only.
    IF( DirectEnabled(5) .AND. iE1 >= iE3 )THEN
      IF( IMD_ActiveCount(iE1, iE3) > 0 )THEN
        LamScale = lam2(33 - iProcessMin + 1) * Scale0
        SumE_T   = ( E1 + E3 ) * InvT
        Em       = E_minus_IMD_Min(iE1, iE3) * InvT
        IF( UseRowBuf )THEN
          CALL EvalDirectIMD_FusedPair &
            ( iE1, iE3, nTh, (iE1 /= iE3), Em, InvT, T, T2, T3, MuE_T, MuM_T, SumE_T, LamScale, &
              IMD_Pair(1), IMD_Pair(2), IMD_TransPair(1), IMD_TransPair(2) )
        ELSE
          DO iCh = 1, 2
            IF( iCh == 1 )THEN
              eta1 =  MuE_T;  etap1 =  MuM_T - SumE_T
            ELSE
              eta1 = -MuE_T;  etap1 = -MuM_T - SumE_T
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
              wTh = wa_cos_theta(iTh)
              I0v = ( I0m - I0p ) * wTh
              I1v = ( I1m - I1p ) * wTh
              I2v = ( I2m - I2p ) * wTh
              IF( iE1 /= iE3 )THEN
                R1a = R1a + A_IMD(iTh, 1, iE1, iE3)*I2v + B_IMD(iTh, 1, iE1, iE3)*I1v + C_IMD(iTh, 1, iE1, iE3)*I0v
              END IF
              R2a = R2a + A_IMD(iTh, 2, iE1, iE3)*I2v + B_IMD(iTh, 2, iE1, iE3)*I1v + C_IMD(iTh, 2, iE1, iE3)*I0v
            END DO
            IMD_Pair(iCh) = MAX( 0.0_DP, R2a * LamScale )
            IF( iE1 /= iE3 ) IMD_TransPair(iCh) = MAX( 0.0_DP, R1a * LamScale )
          END DO
        END IF
      END IF
    END IF
  END SUBROUTINE CalculateDirectLeptonPair_L0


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
    INTEGER  :: iProcess, idx, iTrueCase, iTh, iCase
    REAL(DP) :: costh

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
          Int_R1(iTrueCase) = Int_R1(iTrueCase) + R1_th(iTrueCase) * wa_cos_theta(iTh)
          Int_R2(iTrueCase) = Int_R2(iTrueCase) + R2_th(iTrueCase) * wa_cos_theta(iTh)
          Int_R3(iTrueCase) = Int_R3(iTrueCase) + R3_th(iTrueCase) * wa_cos_theta(iTh)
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
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN)  :: E1, E3, costh, T, Mu_e, Mu_mu
    INTEGER , INTENT(IN)  :: iE1, iE3, iTh
    REAL(DP), INTENT(OUT) :: R1(nDistinctCasesMax)
    REAL(DP), INTENT(OUT) :: R2(nDistinctCasesMax)
    REAL(DP), INTENT(OUT) :: R3(nDistinctCasesMax)
    LOGICAL, INTENT(IN), OPTIONAL :: NeedCase_Option(nDistinctCasesMax)

    REAL(DP) :: I0(nDistinctCasesMax), I1(nDistinctCasesMax), I2(nDistinctCasesMax)
    INTEGER  :: iCase, iTrueCase, Index2, Index4

    ! Ensure unused cases are safely zeroed out
    R1 = 0.0d0; R2 = 0.0d0; R3 = 0.0d0

    CALL CalculateDistinctI0I1I2( E1, E3, costh, T, Mu_e, Mu_mu, I0, I1, I2, NeedCase_Option )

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
          Index2 = iABC_el
          Index4 = iABC_el
        CASE( i_mm_mm, i_mp_mp )
          Index2 = iABC_mu
          Index4 = iABC_mu
        CASE( i_em_mm, i_ep_mp )
          Index2 = iABC_el
          Index4 = iABC_mu
        CASE( i_mm_em, i_mp_ep )
          Index2 = iABC_mu
          Index4 = iABC_el
        END SELECT

        R1(iTrueCase) = A_Scat(iTh, 1, iE1, iE3)*I2(iCase) &
                      + B_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I1(iCase) &
                      + C_Scat(iTh, 1, Index2, Index4, iE1, iE3)*I0(iCase)
        R2(iTrueCase) = A_Scat(iTh, 2, iE1, iE3)*I2(iCase) &
                      + B_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I1(iCase) &
                      + C_Scat(iTh, 2, Index2, Index4, iE1, iE3)*I0(iCase)
        R3(iTrueCase) = C_Scat(iTh, 3, Index2, Index4, iE1, iE3)*I0(iCase)
      ENDIF

    ENDDO

  END SUBROUTINE CalculateAllR1R2R3

  SUBROUTINE CalculateR1R2R3( E1, E3, costh, A, B, C, I0_val, I1_val, I2_val, R1, R2, R3 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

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

  SUBROUTINE CalculateDistinctI0I1I2( E1, E3, costh, T, Mu_e, Mu_mu, I0, I1, I2, NeedCase_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)  :: E1, E3, costh, T, Mu_e, Mu_mu
    REAL(DP), INTENT(OUT) :: I0(nDistinctCases), I1(nDistinctCases), I2(nDistinctCases)
    LOGICAL, INTENT(IN), OPTIONAL :: NeedCase_Option(nDistinctCasesMax)

    REAL(DP) :: Delta, DeltaA, xMu_l2, xMu_l4, m2, m4, disc, k_val, E_minus, E_plus, Q
    REAL(DP) :: I0m, I1m, I2m, I0p, I1p, I2p
    REAL(DP) :: ChemPotPairDistinct(nDistinctCasesMax,2)
    INTEGER  :: iCase, iTrueCase

    I0 = 0.0d0
    I1 = 0.0d0
    I2 = 0.0d0

    Delta = SQRT(MAX(E1**2 - 2.0d0*E1*E3*costh + E3**2, 0.0d0))   ! Guo Eq. 4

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
        k_val = Q / (E1 * E3 * (1.0d0 - costh))   ! Guo Eq. 5
        IF (k_val < k0_IMD) CYCLE   ! Theta function, Guo Eq. 16

        DeltaA = SQRT(MAX(E1**2 + 2.0d0*E1*E3*costh + E3**2, 0.0d0))   ! Guo Eq. 17

        disc = (1.0d0 - k_val)**2 - 2.0d0 * m2**2 / (E1 * E3 * (1.0d0 - costh)) ! Guo Eq. 17
        IF (disc < 0.0d0) CYCLE

        E_minus = 0.5d0 * ( (E3 + E1)*(k_val - 1.0d0) - DeltaA*SQRT(disc) )   ! Guo Eq. 17
        E_plus  = 0.5d0 * ( (E3 + E1)*(k_val - 1.0d0) + DeltaA*SQRT(disc) )   ! Guo Eq. 17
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

        IF (Delta < 1.0d-10) RETURN   ! pathological collinear case
        ! --- k (Guo Eq. 5): diverges at forward scattering mu=1 ---
        IF (1.0d0 - costh < 1.0d-10) RETURN

        k_val = Q / (E1 * E3 * (1.0d0 - costh))   ! Guo Eq. 5
        disc = (1.0d0 + k_val)**2 + 2.0d0 * m2**2 / (E1 * E3 * (1.0d0 - costh)) ! Guo Eq. 4
        IF (disc < 0.0d0) CYCLE

        E_minus = 0.5d0 * ( (E3 - E1)*(1.0d0 + k_val) + Delta*SQRT(disc) )   ! Guo Eq. 4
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
