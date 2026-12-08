MODULE wlLeptonPhotonGasEOS

  USE wlKindModule, ONLY: dp
  USE wlLeptonEOSTableModule, ONLY: &
    HelmTableType, ComputeClassicalPairScales, nPairDensityTerms, &
    InterpolatePairScale, InterpolatePairScalesValues, PairDegeneracyFromScale, &
    psi0, dpsi0, ddpsi0, psi1, dpsi1, ddpsi1, psi2, dpsi2, ddpsi2
  USE wlHelmholtzEOS
  USE wlEosConstantsModule, ONLY: &
    pi, rmu, kerg, cvel, &
    kmev, ergmev, sigma_sb, asol

  IMPLICIT NONE
  PRIVATE

  ! A grand-pressure expansion through eta^14 supplies the regular Fermi
  ! pair limit. Join its Helmholtz free energy to the regularized table;
  ! all outputs, including mu and compressibility, use that same potential.
  ! These thresholds refer to asinh(n/A0), not to a floor on net density.
  REAL(DP), PARAMETER, PUBLIC :: PairSymmetricEtaMin = 0.5_DP
  REAL(DP), PARAMETER, PUBLIC :: PairSymmetricEtaMax = 1.0_DP

  ! Derivatives of one free-energy density F(T,n), n the signed net
  ! lepton number density. Store density derivatives in scaled form to
  ! avoid forming 1/n**2 near pair symmetry. Fn remains unscaled so that
  ! a representable chemical potential is not lost when n*Fn underflows.
  TYPE, PRIVATE :: LeptonFreeEnergyType
    REAL(DP) :: F, FT, FTT, Fn, nFTn, nnFnn
  END TYPE LeptonFreeEnergyType


  TYPE, PUBLIC :: LeptonGasType

    REAL(DP) :: T
    REAL(DP) :: rho
    REAL(DP) :: yL

    REAL(DP) :: p
    REAL(DP) :: dpdT
    REAL(DP) :: dpdr

    REAL(DP) :: e
    REAL(DP) :: dedT
    REAL(DP) :: dedr

    REAL(DP) :: s
    REAL(DP) :: dsdT
    REAL(DP) :: dsdr

    REAL(DP) :: mu

  END TYPE LeptonGasType

  TYPE, PUBLIC :: PhotonGasType

    REAL(DP) :: T
    REAL(DP) :: rho

    REAL(DP) :: p
    REAL(DP) :: dpdT
    REAL(DP) :: dpdr

    REAL(DP) :: e
    REAL(DP) :: dedT
    REAL(DP) :: dedr

    REAL(DP) :: s
    REAL(DP) :: dsdT
    REAL(DP) :: dsdr

  END TYPE PhotonGasType

  PUBLIC :: LeptonGasEOS, PhotonGasEOS, GetPhotonLeptonGasEOS
  PUBLIC :: EvaluateLeptonGasPES, EvaluateLeptonChemicalPotential
  PUBLIC :: ComputePairDegeneracy, ComputePairLeptonFraction

  INTERFACE GetPhotonLeptonGasEOS
    MODULE PROCEDURE GetPhotonLeptonGasEOS_Values
    MODULE PROCEDURE GetPhotonLeptonGasEOS_WithDerivatives
  END INTERFACE GetPhotonLeptonGasEOS

CONTAINS

  ! Values-only photon + electron + muon EOS (P, E, S) without second-derivative
  ! or chemical-response plumbing, keeping GPU register pressure low and avoiding
  ! unused derivative work on CPU EOS inversions and table lookups.
  SUBROUTINE GetPhotonLeptonGasEOS_Values &
    ( D, T, Ye, Ym, HelmTableElectrons, HelmTableMuons, P, E, S )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)  :: D, T, Ye, Ym
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons
    REAL(DP), INTENT(OUT) :: P, E, S

    REAL(DP) :: prad, erad, srad, Pl, El, Sl

    prad = asol / 3.0_dp * T * T * T * T
    erad = 3.0_dp * prad / D
    srad = ( prad / D + erad ) / T / ( kmev * ergmev / rmu )

    P = prad
    E = erad
    S = srad

    CALL EvaluateLeptonGasPES( HelmTableElectrons, T, D, Ye, Pl, El, Sl )
    P = P + Pl
    E = E + El
    S = S + Sl

    CALL EvaluateLeptonGasPES( HelmTableMuons, T, D, Ym, Pl, El, Sl )
    P = P + Pl
    E = E + El
    S = S + Sl

  END SUBROUTINE GetPhotonLeptonGasEOS_Values

  ! Wrapper to compute combined photon + electron + muon EOS state (P, E, S)
  ! and specific internal energy composition derivatives (dE/dYe, dE/dYm).
  SUBROUTINE GetPhotonLeptonGasEOS_WithDerivatives(D, T, Ye, Ym, &
    HelmTableElectrons, HelmTableMuons, P, E, S, EnergyCompositionDerivatives_Option, Error_Option)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)  :: D, T, Ye, Ym
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons
    REAL(DP), INTENT(OUT) :: P, E, S
    REAL(DP), INTENT(OUT) :: EnergyCompositionDerivatives_Option(2)
    INTEGER, INTENT(OUT), OPTIONAL :: Error_Option
    INTEGER :: ResponseError

    TYPE(PhotonGasType) :: PhotonGasState
    TYPE(LeptonGasType) :: LeptonGasState
    TYPE(LeptonFreeEnergyType) :: UnusedPotential
    REAL(DP) :: EnergyDeriv, UnusedDiluteWeight, UnusedPairF, UnusedDiluteF

    IF(PRESENT(Error_Option))Error_Option=0
    EnergyCompositionDerivatives_Option=0.0_DP
    P = 0.0_dp
    E = 0.0_dp
    S = 0.0_dp

    PhotonGasState % rho = D
    PhotonGasState % T   = T

    CALL PhotonGasEOS(PhotonGasState)

    P = P + PhotonGasState % p
    E = E + PhotonGasState % e
    S = S + PhotonGasState % s

    ! Electrons
    LeptonGasState % rho = D
    LeptonGasState % T   = T
    LeptonGasState % yL  = Ye

    CALL EvaluateLeptonGasEOS( HelmTableElectrons, LeptonGasState, &
      .TRUE., .TRUE., EnergyDeriv, &
      UnusedPotential, UnusedDiluteWeight, UnusedPairF, UnusedDiluteF, &
      .TRUE., ResponseError )
    EnergyCompositionDerivatives_Option(1) = EnergyDeriv
    IF( ResponseError /= 0 )THEN
      IF( PRESENT(Error_Option) ) Error_Option = ResponseError
      RETURN
    END IF

    P = P + LeptonGasState % p
    E = E + LeptonGasState % e
    S = S + LeptonGasState % s

    ! Muons
    LeptonGasState % rho = D
    LeptonGasState % T   = T
    LeptonGasState % yL  = Ym

    CALL EvaluateLeptonGasEOS( HelmTableMuons, LeptonGasState, &
      .TRUE., .TRUE., EnergyDeriv, &
      UnusedPotential, UnusedDiluteWeight, UnusedPairF, UnusedDiluteF, &
      .TRUE., ResponseError )
    EnergyCompositionDerivatives_Option(2) = EnergyDeriv
    IF( ResponseError /= 0 )THEN
      IF( PRESENT(Error_Option) ) Error_Option = ResponseError
      RETURN
    END IF

    P = P + LeptonGasState % p
    E = E + LeptonGasState % e
    S = S + LeptonGasState % s

  END SUBROUTINE GetPhotonLeptonGasEOS_WithDerivatives

  SUBROUTINE PhotonGasEOS(PhotonGasState)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(PhotonGasType), INTENT(INOUT) :: PhotonGasState

    REAL(DP) :: temp, den, tempi, deni
    REAL(DP) :: prad, erad, srad, &
                dpraddd, dpraddt, &
                deraddd, deraddt, &
                dsraddd, dsraddt

    temp = PhotonGasState % T
    den  = PhotonGasState % rho

    deni    = 1.0_dp/den
    tempi   = 1.0_dp/temp

    prad    = asol/3.0_dp * temp * temp * temp * temp
    dpraddd = 0.0_dp
    dpraddt = 4.0_dp * prad*tempi

    erad    = 3.0_dp * prad*deni
    deraddd = -erad*deni
    deraddt = 3.0_dp * dpraddt*deni

    srad    = (prad*deni + erad)*tempi
    dsraddd = (dpraddd*deni - prad*deni*deni + deraddd)*tempi
    dsraddt = (dpraddt*deni + deraddt - srad)*tempi

    PhotonGasState % p    = prad
    PhotonGasState % dpdT = dpraddt
    PhotonGasState % dpdr = dpraddd

    PhotonGasState % e    = erad
    PhotonGasState % dedT = deraddt
    PhotonGasState % dedr = deraddd

    PhotonGasState % s    = srad    / (kmev * ergmev / rmu)
    PhotonGasState % dsdT = dsraddt / (kmev * ergmev / rmu)
    PhotonGasState % dsdr = dsraddd / (kmev * ergmev / rmu)

  END SUBROUTINE PhotonGasEOS

  SUBROUTINE LeptonGasEOS(HelmTable, LeptonGasState, MuDerivatives_Option, Error_Option, EnergyCompositionDerivative_Option)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)    :: HelmTable
    TYPE(LeptonGasType), INTENT(INOUT) :: LeptonGasState
    ! Optional response of the SAME free-energy potential: dmu/dT [MeV/K]
    ! and dmu/dYL [MeV]. No extra EOS inversion or finite differences.
    REAL(DP), INTENT(OUT), OPTIONAL :: MuDerivatives_Option(2)
    INTEGER, INTENT(OUT), OPTIONAL :: Error_Option
    ! d(specific internal energy)/dYL [erg/g], at fixed rho,T, from
    ! the SAME free energy as the value. The even pair energy has zero
    ! derivative at YL=0; never recover this derivative via rho/YL*dedr.
    REAL(DP), INTENT(OUT), OPTIONAL :: EnergyCompositionDerivative_Option

    TYPE(LeptonFreeEnergyType) :: TableFreeEnergy
    REAL(DP) :: EnergyDeriv, DiluteWeightScalar, PairFreeEnergy, DiluteFreeEnergy
    REAL(DP) :: temp, den, SignedYL
    INTEGER  :: ResponseError
    LOGICAL  :: NeedEnergyDeriv, HasError

    IF( PRESENT(EnergyCompositionDerivative_Option) ) EnergyCompositionDerivative_Option = 0.0_DP
    IF( PRESENT(Error_Option) ) Error_Option = 0
    IF( PRESENT(MuDerivatives_Option) ) MuDerivatives_Option = 0.0_DP

    temp     = LeptonGasState % T
    den      = LeptonGasState % rho
    SignedYL = LeptonGasState % yL
    NeedEnergyDeriv = PRESENT(EnergyCompositionDerivative_Option)
    HasError        = PRESENT(Error_Option)

    CALL EvaluateLeptonGasEOS( HelmTable, LeptonGasState, &
      .TRUE., NeedEnergyDeriv, EnergyDeriv, &
      TableFreeEnergy, DiluteWeightScalar, PairFreeEnergy, DiluteFreeEnergy, &
      HasError, ResponseError )

    IF( NeedEnergyDeriv ) EnergyCompositionDerivative_Option = EnergyDeriv
    IF( HasError ) Error_Option = ResponseError
    IF( ResponseError /= 0 ) RETURN

    IF( temp < HelmTable % mintemp )THEN
      IF( PRESENT(MuDerivatives_Option) .AND. ABS(SignedYL) == 0.0_DP )THEN
        IF( HasError ) Error_Option = 4
      END IF
      RETURN
    END IF

    IF( PRESENT(MuDerivatives_Option) )THEN
      CALL ComputeLeptonChemicalResponse &
        ( HelmTable, temp, den, SignedYL, TableFreeEnergy, DiluteWeightScalar, &
          PairFreeEnergy, DiluteFreeEnergy, MuDerivatives_Option, ResponseError )
      IF( HasError ) Error_Option = ResponseError
    END IF

  END SUBROUTINE LeptonGasEOS

  ! Evaluate one lepton species EOS from a single consistent Helmholtz
  ! free-energy potential. Pair-scale lookups (A0, P0) are performed at most
  ! once per call; pair-symmetric, Fermi-pair, dilute-blend, and biquintic
  ! Hermite table evaluations each appear at a single call site.
  SUBROUTINE EvaluateLeptonGasEOS &
    ( HelmTable, LeptonGasState, ComputeSecondDerivatives, NeedEnergyDeriv, EnergyDeriv, &
      TableFreeEnergy, DiluteWeightOut, PairFreeEnergyOut, DiluteFreeEnergyOut, &
      HasError, ErrorCode )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType),        INTENT(IN)    :: HelmTable
    TYPE(LeptonGasType),        INTENT(INOUT) :: LeptonGasState
    LOGICAL,                    INTENT(IN)    :: ComputeSecondDerivatives, NeedEnergyDeriv, HasError
    REAL(DP),                   INTENT(OUT)   :: EnergyDeriv
    TYPE(LeptonFreeEnergyType), INTENT(OUT)   :: TableFreeEnergy
    REAL(DP),                   INTENT(OUT)   :: DiluteWeightOut, PairFreeEnergyOut, DiluteFreeEnergyOut
    INTEGER,                    INTENT(OUT)   :: ErrorCode

    REAL(DP) :: temp, den, yL, din, nNet, sign_yL, SignedYL
    REAL(DP) :: A0, LogA0, LA1, LA2, P0, LogP0, LP1, LP2
    REAL(DP) :: LogAClass, LA1Class, LA2Class
    REAL(DP) :: etaPair
    REAL(DP) :: DiluteWeight(6), PairWeight(6)
    REAL(DP) :: free, df_d, df_t, df_tt, df_dt, df_dd
    INTEGER  :: iat, jat, jT, ResponseError
    LOGICAL  :: InTable, NeedFermiPair, NeedPairSymRef, UseFermiPair
    TYPE(LeptonFreeEnergyType) :: DilutePotential, ReferenceFreeEnergy, AnalyticPotential

    EnergyDeriv         = 0.0_DP
    ErrorCode           = 0
    DiluteWeightOut     = 0.0_DP
    PairFreeEnergyOut   = 0.0_DP
    DiluteFreeEnergyOut = 0.0_DP
    TableFreeEnergy%F     = 0.0_DP
    TableFreeEnergy%FT    = 0.0_DP
    TableFreeEnergy%FTT   = 0.0_DP
    TableFreeEnergy%Fn    = 0.0_DP
    TableFreeEnergy%nFTn  = 0.0_DP
    TableFreeEnergy%nnFnn = 0.0_DP

    temp = LeptonGasState % T
    den  = LeptonGasState % rho
    yL   = LeptonGasState % yL

    sign_yL  = SIGN(1.0d0, yL)
    yL       = ABS(yL)
    SignedYL = sign_yL * yL
    din      = yL * den * HelmTable % DensityScale
    nNet     = den * SignedYL / rmu

    ! Below the temperature table, retain the cold dilute limit.
    IF ( temp < HelmTable % mintemp ) THEN

      LeptonGasState % p    = 0.0_dp
      LeptonGasState % dpdT = 0.0_dp
      LeptonGasState % dpdr = 0.0_dp

      LeptonGasState % e    = HelmTable % lepton_mass / rmu * ergmev * yL
      LeptonGasState % dedT = 0.0_dp
      LeptonGasState % dedr = 0.0_dp
      IF( NeedEnergyDeriv )THEN
        EnergyDeriv = sign_yL * HelmTable % lepton_mass / rmu * ergmev
        IF( yL == 0.0_DP )THEN
          EnergyDeriv = 0.0_DP
          ErrorCode   = 4
        END IF
      END IF

      LeptonGasState % s    = 0.0_dp
      LeptonGasState % dsdT = 0.0_dp
      LeptonGasState % dsdr = 0.0_dp

      IF( yL > 0.0_dp )THEN
        LeptonGasState % mu = sign_yL * HelmTable % lepton_mass
      ELSE
        LeptonGasState % mu = 0.0_dp
      END IF
      RETURN

    ENDIF

    IF ( din > HelmTable % maxdens .OR. temp > HelmTable % maxtemp ) THEN

      IF( HasError )THEN
        ErrorCode = 1
        RETURN
      END IF
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      BLOCK
        USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
        INTEGER :: AbortStatus
        WRITE(*,'(A)') 'LeptonGasEOS: density or temperature is too high for the table'
        CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
      END BLOCK
#endif
      RETURN

    ENDIF

    ! In the nondegenerate massive-gas regime the analytic relativistic gas is
    ! more accurate than interpolating a cancelling rest-mass term.
    CALL ComputeDilutePairWeight &
           ( HelmTable, temp, den, SignedYL, DiluteWeight, &
             LogAClass, LA1Class, LA2Class )
    IF( DiluteWeight(1) > 0.0_DP )THEN
      CALL EvaluateClassicalDiluteFreeEnergy &
             ( HelmTable, temp, nNet, LogAClass, LA1Class, LA2Class, &
               DilutePotential )
    END IF

    IF( DiluteWeight(1) >= 1.0_DP )THEN
      TableFreeEnergy     = DilutePotential
      DiluteWeightOut     = 1.0_DP
      PairFreeEnergyOut   = DilutePotential%F
      DiluteFreeEnergyOut = DilutePotential%F
      CALL SetLeptonStateFromFreeEnergy &
             ( temp, den, SignedYL, TableFreeEnergy, LeptonGasState )
    ELSE
      ! Interpolate pair temperature scales (A0, P0) once for all downstream
      ! pair-symmetric, Fermi-pair, and table-join evaluations.
      CALL InterpolatePairScale &
             ( HelmTable % PairTemperature, HelmTable % lepton_mass, &
               HelmTable % ThermalConstant, HelmTable % PairLogA0, &
               HelmTable % PairDLogA0dT, HelmTable % PairD2LogA0dT2, &
               temp, jT, A0, LogA0, LA1, LA2 )
      CALL InterpolatePairScale &
             ( HelmTable % PairTemperature, HelmTable % lepton_mass, &
               HelmTable % ThermalConstant, HelmTable % PairLogP0, &
               HelmTable % PairDLogP0dT, HelmTable % PairD2LogP0dT2, &
               temp, jT, P0, LogP0, LP1, LP2 )

      etaPair = PairDegeneracyFromScale( nNet, A0, LogA0 )
      InTable = ( din > HelmTable % mindens ) .AND. ( ABS(etaPair) > PairSymmetricEtaMin )

      NeedFermiPair = ( (.NOT. InTable) .AND. (ABS(etaPair) <= PairSymmetricEtaMax) ) &
                 .OR. ( InTable .AND. (ABS(etaPair) < PairSymmetricEtaMax .OR. din < HelmTable % d(2)) )
      UseFermiPair   = NeedFermiPair .AND. ( A0 > TINY(1.0_DP) )
      NeedPairSymRef = InTable &
                  .OR. ( (.NOT. InTable) .AND. (ABS(etaPair) > PairSymmetricEtaMax) ) &
                  .OR. ( NeedFermiPair .AND. (.NOT. UseFermiPair) )

      IF( NeedPairSymRef )THEN
        CALL EvaluatePairSymmetricFreeEnergy &
               ( HelmTable % ThermalConstant, temp, nNet, &
                 A0, LogA0, LA1, LA2, P0, LP1, LP2, ReferenceFreeEnergy )
      END IF

      IF( UseFermiPair )THEN
        CALL EvaluateFermiPairFreeEnergy &
               ( HelmTable, temp, nNet, A0, LA1, LA2, P0, LP1, LP2, &
                 ComputeSecondDerivatives, AnalyticPotential )
      ELSE IF( NeedFermiPair )THEN
        AnalyticPotential = ReferenceFreeEnergy
      END IF

      IF( .NOT. InTable )THEN
        IF( ABS(etaPair) <= PairSymmetricEtaMax )THEN
          TableFreeEnergy = AnalyticPotential
        ELSE
          TableFreeEnergy = ReferenceFreeEnergy
        END IF
        PairFreeEnergyOut   = TableFreeEnergy%F
        DiluteFreeEnergyOut = PairFreeEnergyOut
        IF( DiluteWeight(1) > 0.0_DP )THEN
          DiluteFreeEnergyOut = DilutePotential%F
          CALL BlendLeptonFreeEnergy &
                 ( nNet, DiluteWeight, DilutePotential, TableFreeEnergy )
        END IF
        DiluteWeightOut = DiluteWeight(1)
        CALL SetLeptonStateFromFreeEnergy &
               ( temp, den, SignedYL, TableFreeEnergy, LeptonGasState )
      ELSE
        CALL EvaluateDepartureHermite &
               ( HelmTable, temp, din, ComputeSecondDerivatives, &
                 iat, jat, free, df_d, df_t, df_tt, df_dt, df_dd )

        TableFreeEnergy % F   = din * free + ReferenceFreeEnergy % F
        TableFreeEnergy % FT  = din * df_t + ReferenceFreeEnergy % FT
        TableFreeEnergy % Fn  = sign_yL / HelmTable % NumberPerMass * (free + din * df_d) &
                                + ReferenceFreeEnergy % Fn
        IF( ComputeSecondDerivatives )THEN
          TableFreeEnergy % FTT   = din * df_tt + ReferenceFreeEnergy % FTT
          TableFreeEnergy % nFTn  = din * (df_t + din * df_dt) + ReferenceFreeEnergy % nFTn
          TableFreeEnergy % nnFnn = din * din * (2.0_DP * df_d + din * df_dd) &
                                    + ReferenceFreeEnergy % nnFnn
        ELSE
          TableFreeEnergy % FTT   = 0.0_DP
          TableFreeEnergy % nFTn  = 0.0_DP
          TableFreeEnergy % nnFnn = 0.0_DP
        END IF

        IF( NeedFermiPair )THEN
          CALL ComputePairJoinWeight &
                 ( HelmTable, din, nNet, A0, LA1, LA2, etaPair, PairWeight )
          IF( PairWeight(1) >= 0.0_DP )THEN
            ! Analytic + w * (Table - Analytic) uses the same blend identity as
            ! BlendLeptonFreeEnergy with Reference=TableFreeEnergy, Potential=AnalyticPotential.
            CALL BlendLeptonFreeEnergy &
                   ( nNet, PairWeight, TableFreeEnergy, AnalyticPotential )
            TableFreeEnergy = AnalyticPotential
          ELSE
            TableFreeEnergy = AnalyticPotential
          END IF
        END IF

        IF( DiluteWeight(1) > 0.0_DP )THEN
          CALL BlendLeptonFreeEnergy &
                 ( nNet, DiluteWeight, DilutePotential, TableFreeEnergy )
        END IF

        CALL SetLeptonStateFromFreeEnergy &
               ( temp, den, SignedYL, TableFreeEnergy, LeptonGasState )

        IF (LeptonGasState % p < 0.0_dp .OR. &
            LeptonGasState % e < 0.0_dp .OR. &
            LeptonGasState % s < 0.0_dp ) THEN

          IF( HasError )THEN
            ErrorCode = 2
            RETURN
          END IF
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          BLOCK
            USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
            TYPE(HelmholtzStateType) :: HelmState
            INTEGER :: AbortStatus
            WRITE(*,*) 'Something is negative, and it should not be'
            WRITE(*,*) LeptonGasState % rho, LeptonGasState % T, LeptonGasState % yL
            WRITE(*,*) den, temp, yL
            WRITE(*,*) LeptonGasState % p  , LeptonGasState % e, LeptonGasState % s

            HelmState % rho = LeptonGasState % rho
            HelmState % T   = LeptonGasState % T
            HelmState % ye  = LeptonGasState % yL
            CALL FullHelmEOS(1, HelmTable, HelmState)
            WRITE(*,*) HelmState % pele  , HelmState % eele, HelmState % sele
            WRITE(*,*) iat, jat, df_d, -df_t, yL
            WRITE(*,*) HelmTable % nPointsDen, HelmTable % nPointsTemp
            CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
          END BLOCK
#endif
          LeptonGasState % p    = 0.0_dp
          LeptonGasState % dpdT = 0.0_dp
          LeptonGasState % dpdr = 0.0_dp

          LeptonGasState % e    = 0.0_dp
          LeptonGasState % dedT = 0.0_dp
          LeptonGasState % dedr = 0.0_dp

          LeptonGasState % s    = 0.0_dp
          LeptonGasState % dsdT = 0.0_dp
          LeptonGasState % dsdr = 0.0_dp

          LeptonGasState % mu   = 0.0_dp

        ENDIF

        DiluteWeightOut     = DiluteWeight(1)
        PairFreeEnergyOut   = TableFreeEnergy%F
        DiluteFreeEnergyOut = TableFreeEnergy%F
      END IF
    END IF

    IF( NeedEnergyDeriv )THEN
      CALL ComputeLeptonEnergyCompositionResponse(temp,den,SignedYL,TableFreeEnergy, &
        EnergyDeriv,ResponseError)
      ErrorCode = ResponseError
    END IF

  END SUBROUTINE EvaluateLeptonGasEOS

  ! Direct 2x2 block-by-block biquintic Hermite contraction over the precomputed
  ! departure table HelmTable%FreeEnergyDeparture(1:9, iat:iat+1, jat:jat+1).
  ! Accumulates directly from table memory without materializing a 6x6 (36-double)
  ! register array, reducing per-thread GPU register pressure on AMD and NVIDIA.
  SUBROUTINE EvaluateDepartureHermite &
    ( HelmTable, temp, din, ComputeSecondDerivatives, &
      iat, jat, free, df_d, df_t, df_tt, df_dt, df_dd )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: temp, din
    LOGICAL,             INTENT(IN)  :: ComputeSecondDerivatives
    INTEGER,             INTENT(OUT) :: iat, jat
    REAL(DP),            INTENT(OUT) :: free, df_d, df_t, df_tt, df_dt, df_dd

    REAL(DP) :: smallt, smalld, hight, highd, tstp, dstp
    REAL(DP) :: xt, xd, mxt, mxd, dtj, dt2j, dtij, dt2ij, ddi, dd2i, ddii, dd2ii
    REAL(DP) :: wt0, wt1, dwt0, dwt1, ddwt0, ddwt1
    REAL(DP) :: wd(2,3), dwd(2,3), ddwd(2,3)
    REAL(DP) :: b00, b10, b01, b11, t0_0, t0_1, t1_0, t1_1, t2_0, t2_1
    INTEGER  :: kD, kT, iDeriv

    IF( HelmTable % Log10TempStep > 0.0_dp .AND. HelmTable % Log10DensStep > 0.0_dp )THEN
      jat = INT( (LOG10(temp) - HelmTable % Log10MinTemp) / HelmTable % Log10TempStep ) + 1
      iat = INT( (LOG10(din ) - HelmTable % Log10MinDens) / HelmTable % Log10DensStep ) + 1
    ELSE
      smallt = HelmTable % mintemp
      smalld = HelmTable % mindens
      hight  = HelmTable % maxtemp
      highd  = HelmTable % maxdens
      tstp = (LOG10(hight) - LOG10(smallt)) / REAL(HelmTable % nPointsTemp - 1, dp)
      dstp = (LOG10(highd) - LOG10(smalld)) / REAL(HelmTable % nPointsDen  - 1, dp)
      jat = INT( (LOG10(temp) - LOG10(smallt)) / tstp ) + 1
      iat = INT( (LOG10(din ) - LOG10(smalld)) / dstp ) + 1
    END IF
    jat = MAX( 1, MIN(jat, HelmTable % nPointsTemp - 1) )
    iat = MAX( 1, MIN(iat, HelmTable % nPointsDen  - 1) )

    dtj  = HelmTable % dt (jat)
    dt2j = HelmTable % dt2(jat)
    dtij = HelmTable % dti(jat)
    ddi  = HelmTable % dd (iat)
    dd2i = HelmTable % dd2(iat)
    ddii = HelmTable % ddi(iat)

    xt  = MAX( (temp - HelmTable % t(jat)) * dtij, 0.0_dp )
    xd  = MAX( (din  - HelmTable % d(iat)) * ddii, 0.0_dp )
    mxt = 1.0_dp - xt
    mxd = 1.0_dp - xd

    wd(1,1) =  psi0(xd)
    wd(2,1) =  psi0(mxd)
    wd(1,2) =  psi1(xd)  * ddi
    wd(2,2) = -psi1(mxd) * ddi
    wd(1,3) =  psi2(xd)  * dd2i
    wd(2,3) =  psi2(mxd) * dd2i

    dwd(1,1) =  dpsi0(xd)  * ddii
    dwd(2,1) = -dpsi0(mxd) * ddii
    dwd(1,2) =  dpsi1(xd)
    dwd(2,2) =  dpsi1(mxd)
    dwd(1,3) =  dpsi2(xd)  * ddi
    dwd(2,3) = -dpsi2(mxd) * ddi

    IF( ComputeSecondDerivatives )THEN
      dt2ij = HelmTable % dt2i(jat)
      dd2ii = HelmTable % dd2i(iat)

      ddwd(1,1) =  ddpsi0(xd)  * dd2ii
      ddwd(2,1) =  ddpsi0(mxd) * dd2ii
      ddwd(1,2) =  ddpsi1(xd)  * ddii
      ddwd(2,2) = -ddpsi1(mxd) * ddii
      ddwd(1,3) =  ddpsi2(xd)
      ddwd(2,3) =  ddpsi2(mxd)
    END IF

    free  = 0.0_dp
    df_d  = 0.0_dp
    df_t  = 0.0_dp
    df_tt = 0.0_dp
    df_dt = 0.0_dp
    df_dd = 0.0_dp

    DO kT = 1, 3
      IF( kT == 1 )THEN
        wt0  =  psi0(xt)
        wt1  =  psi0(mxt)
        dwt0 =  dpsi0(xt)  * dtij
        dwt1 = -dpsi0(mxt) * dtij
        IF( ComputeSecondDerivatives )THEN
          ddwt0 = ddpsi0(xt)  * dt2ij
          ddwt1 = ddpsi0(mxt) * dt2ij
        END IF
      ELSE IF( kT == 2 )THEN
        wt0  =  psi1(xt)  * dtj
        wt1  = -psi1(mxt) * dtj
        dwt0 =  dpsi1(xt)
        dwt1 =  dpsi1(mxt)
        IF( ComputeSecondDerivatives )THEN
          ddwt0 =  ddpsi1(xt)  * dtij
          ddwt1 = -ddpsi1(mxt) * dtij
        END IF
      ELSE
        wt0  =  psi2(xt)  * dt2j
        wt1  =  psi2(mxt) * dt2j
        dwt0 =  dpsi2(xt)  * dtj
        dwt1 = -dpsi2(mxt) * dtj
        IF( ComputeSecondDerivatives )THEN
          ddwt0 = ddpsi2(xt)
          ddwt1 = ddpsi2(mxt)
        END IF
      END IF

      DO kD = 1, 3
        ! Map (kD, kT) in {1,2,3}^2 to FreeEnergyDeparture index 1..9 without a
        ! static PARAMETER array (Cray CCE OpenMP offload rejects static arrays
        ! inside DECLARE TARGET): 1=f, 2=ft, 3=ftt, 4=fd, 5=fdd, 6=fdt, 7=fddt,
        ! 8=fdtt, 9=fddtt.
        IF( kD == 1 )THEN
          iDeriv = kT
        ELSE
          iDeriv = 2 + 2*kT + (kD - 2)
        END IF
        b00 = HelmTable % FreeEnergyDeparture(iDeriv, iat,   jat  )
        b10 = HelmTable % FreeEnergyDeparture(iDeriv, iat+1, jat  )
        b01 = HelmTable % FreeEnergyDeparture(iDeriv, iat,   jat+1)
        b11 = HelmTable % FreeEnergyDeparture(iDeriv, iat+1, jat+1)

        t0_0 = b00 * wt0  + b01 * wt1
        t0_1 = b10 * wt0  + b11 * wt1
        t1_0 = b00 * dwt0 + b01 * dwt1
        t1_1 = b10 * dwt0 + b11 * dwt1

        free = free + wd(1,kD)  * t0_0 + wd(2,kD)  * t0_1
        df_d = df_d + dwd(1,kD) * t0_0 + dwd(2,kD) * t0_1
        df_t = df_t + wd(1,kD)  * t1_0 + wd(2,kD)  * t1_1

        IF( ComputeSecondDerivatives )THEN
          t2_0  = b00 * ddwt0 + b01 * ddwt1
          t2_1  = b10 * ddwt0 + b11 * ddwt1
          df_tt = df_tt + wd(1,kD)   * t2_0 + wd(2,kD)   * t2_1
          df_dt = df_dt + dwd(1,kD)  * t1_0 + dwd(2,kD)  * t1_1
          df_dd = df_dd + ddwd(1,kD) * t0_0 + ddwd(2,kD) * t0_1
        END IF
      END DO
    END DO

  END SUBROUTINE EvaluateDepartureHermite

  ! Values-only single lepton species EOS returning (P, E, S) directly from the
  ! first-order free-energy potential (F, FT, Fn) without second-derivative
  ! arrays, unused state structs, or runtime derivative branches.
  SUBROUTINE EvaluateLeptonGasPES( HelmTable, temp, den, SignedYLIn, P_out, E_out, S_out )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: temp, den, SignedYLIn
    REAL(DP),            INTENT(OUT) :: P_out, E_out, S_out
    REAL(DP) :: Mu_unused

    CALL EvaluateLeptonGasValuesCore &
           ( HelmTable, temp, den, SignedYLIn, P_out, E_out, S_out, Mu_unused )

  END SUBROUTINE EvaluateLeptonGasPES

  ! Values-only single lepton species chemical potential mu [MeV] from the same
  ! first-order free-energy potential as LeptonGasEOS, bypassing second-derivative
  ! calculations and exploiting exact pair symmetry mu(YL=0) = 0.
  SUBROUTINE EvaluateLeptonChemicalPotential( HelmTable, temp, den, SignedYLIn, Mu_out )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: temp, den, SignedYLIn
    REAL(DP),            INTENT(OUT) :: Mu_out
    REAL(DP) :: P_unused, E_unused, S_unused

    IF( SignedYLIn == 0.0_dp .AND. temp <= HelmTable % maxtemp )THEN
      Mu_out = 0.0_dp
      RETURN
    END IF

    CALL EvaluateLeptonGasValuesCore &
           ( HelmTable, temp, den, SignedYLIn, P_unused, E_unused, S_unused, Mu_out )

  END SUBROUTINE EvaluateLeptonChemicalPotential

  SUBROUTINE EvaluateLeptonGasValuesCore &
    ( HelmTable, temp, den, SignedYLIn, P_out, E_out, S_out, Mu_out )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: temp, den, SignedYLIn
    REAL(DP),            INTENT(OUT) :: P_out, E_out, S_out, Mu_out

    REAL(DP) :: yL, din, nNet, sign_yL, SignedYL
    REAL(DP) :: wDil, wzDil, wtDil, LogAClass, LA1Class
    REAL(DP) :: A0, LogA0, LA1, P0, LogP0, LP1, etaPair
    REAL(DP) :: F_tot, FT_tot, Fn_tot, F_ref, FT_ref, Fn_ref
    REAL(DP) :: free, df_d, df_t, wJoin, wzJoin, wtJoin
    REAL(DP) :: EntropyUnit
    INTEGER  :: iat, jat, jT
    LOGICAL  :: InTable

    sign_yL  = SIGN( 1.0_dp, SignedYLIn )
    yL       = ABS( SignedYLIn )
    SignedYL = sign_yL * yL
    din      = yL * den * HelmTable % DensityScale
    nNet     = den * SignedYL / rmu

    ! Below the temperature table, retain the cold dilute limit.
    IF( temp < HelmTable % mintemp )THEN
      P_out = 0.0_dp
      E_out = HelmTable % lepton_mass / rmu * ergmev * yL
      S_out = 0.0_dp
      IF( yL > 0.0_dp )THEN
        Mu_out = sign_yL * HelmTable % lepton_mass
      ELSE
        Mu_out = 0.0_dp
      END IF
      RETURN
    END IF

    IF( din > HelmTable % maxdens .OR. temp > HelmTable % maxtemp )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      BLOCK
        USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
        INTEGER :: AbortStatus
        WRITE(*,'(A)') 'LeptonGasEOS: density or temperature is too high for the table'
        CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
      END BLOCK
#endif
      P_out  = 0.0_dp
      E_out  = 0.0_dp
      S_out  = 0.0_dp
      Mu_out = 0.0_dp
      RETURN
    END IF

    CALL ComputeDilutePairWeightValues &
           ( HelmTable, temp, den, SignedYL, wDil, wzDil, wtDil, LogAClass, LA1Class )

    IF( wDil >= 1.0_DP )THEN
      CALL EvaluateClassicalDiluteValues &
             ( HelmTable, temp, nNet, LogAClass, LA1Class, F_tot, FT_tot, Fn_tot )
      EntropyUnit = kmev * ergmev / rmu
      P_out  = nNet * Fn_tot - F_tot
      E_out  = ( F_tot - temp * FT_tot ) / den
      S_out  = -FT_tot / ( den * EntropyUnit )
      Mu_out = Fn_tot / ergmev
      RETURN
    END IF

    CALL InterpolatePairScalesValues &
           ( HelmTable, temp, jT, A0, LogA0, LA1, P0, LogP0, LP1 )

    etaPair = PairDegeneracyFromScale( nNet, A0, LogA0 )
    InTable = ( din > HelmTable % mindens ) .AND. ( ABS(etaPair) > PairSymmetricEtaMin )

    IF( .NOT. InTable )THEN
      IF( ABS(etaPair) <= PairSymmetricEtaMax .AND. A0 > TINY(1.0_DP) )THEN
        CALL EvaluateFermiPairValues &
               ( HelmTable, temp, nNet, A0, LA1, P0, LP1, F_tot, FT_tot, Fn_tot )
      ELSE
        CALL EvaluatePairSymmetricValues &
               ( HelmTable % ThermalConstant, temp, nNet, &
                 A0, LogA0, LA1, P0, LP1, F_tot, FT_tot, Fn_tot )
      END IF
      IF( wDil > 0.0_DP )THEN
        CALL EvaluateClassicalDiluteValues &
               ( HelmTable, temp, nNet, LogAClass, LA1Class, F_ref, FT_ref, Fn_ref )
        CALL BlendFreeEnergyValues &
               ( nNet, wDil, wzDil, wtDil, F_ref, FT_ref, Fn_ref, F_tot, FT_tot, Fn_tot )
      END IF
      EntropyUnit = kmev * ergmev / rmu
      P_out  = nNet * Fn_tot - F_tot
      E_out  = ( F_tot - temp * FT_tot ) / den
      S_out  = -FT_tot / ( den * EntropyUnit )
      Mu_out = Fn_tot / ergmev
    ELSE
      CALL EvaluatePairSymmetricValues &
             ( HelmTable % ThermalConstant, temp, nNet, &
               A0, LogA0, LA1, P0, LP1, F_ref, FT_ref, Fn_ref )
      CALL EvaluateDepartureHermiteValues &
             ( HelmTable, temp, din, iat, jat, free, df_d, df_t )

      F_tot  = din * free + F_ref
      FT_tot = din * df_t + FT_ref
      Fn_tot = sign_yL / HelmTable % NumberPerMass * ( free + din * df_d ) + Fn_ref

      IF( ABS(etaPair) < PairSymmetricEtaMax .OR. din < HelmTable % d(2) )THEN
        IF( A0 > TINY(1.0_DP) )THEN
          CALL EvaluateFermiPairValues &
                 ( HelmTable, temp, nNet, A0, LA1, P0, LP1, F_ref, FT_ref, Fn_ref )
        END IF
        CALL ComputePairJoinWeightValues &
               ( HelmTable, din, nNet, A0, LA1, etaPair, wJoin, wzJoin, wtJoin )
        IF( wJoin >= 0.0_DP )THEN
          CALL BlendFreeEnergyValues &
                 ( nNet, wJoin, wzJoin, wtJoin, F_tot, FT_tot, Fn_tot, F_ref, FT_ref, Fn_ref )
        END IF
        F_tot  = F_ref
        FT_tot = FT_ref
        Fn_tot = Fn_ref
      END IF

      IF( wDil > 0.0_DP )THEN
        CALL EvaluateClassicalDiluteValues &
               ( HelmTable, temp, nNet, LogAClass, LA1Class, F_ref, FT_ref, Fn_ref )
        CALL BlendFreeEnergyValues &
               ( nNet, wDil, wzDil, wtDil, F_ref, FT_ref, Fn_ref, F_tot, FT_tot, Fn_tot )
      END IF

      EntropyUnit = kmev * ergmev / rmu
      P_out  = nNet * Fn_tot - F_tot
      E_out  = ( F_tot - temp * FT_tot ) / den
      S_out  = -FT_tot / ( den * EntropyUnit )
      Mu_out = Fn_tot / ergmev

      IF( P_out < 0.0_dp .OR. E_out < 0.0_dp .OR. S_out < 0.0_dp )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        BLOCK
          USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
          TYPE(HelmholtzStateType) :: HelmState
          INTEGER :: AbortStatus
          WRITE(*,*) 'Something is negative, and it should not be'
          WRITE(*,*) den, temp, SignedYLIn
          WRITE(*,*) den, temp, yL
          WRITE(*,*) P_out, E_out, S_out

          HelmState % rho = den
          HelmState % T   = temp
          HelmState % ye  = SignedYLIn
          CALL FullHelmEOS(1, HelmTable, HelmState)
          WRITE(*,*) HelmState % pele, HelmState % eele, HelmState % sele
          WRITE(*,*) iat, jat, df_d, -df_t, yL
          WRITE(*,*) HelmTable % nPointsDen, HelmTable % nPointsTemp
          CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
        END BLOCK
#endif
        P_out  = 0.0_dp
        E_out  = 0.0_dp
        S_out  = 0.0_dp
        Mu_out = 0.0_dp
      END IF
    END IF

  END SUBROUTINE EvaluateLeptonGasValuesCore

  ! First-order biquintic Hermite contraction over FreeEnergyDeparture(1:9,i,j)
  ! computing only (free, df_d, df_t) with streamed temperature weights.
  SUBROUTINE EvaluateDepartureHermiteValues( HelmTable, temp, din, iat, jat, free, df_d, df_t )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: temp, din
    INTEGER,             INTENT(OUT) :: iat, jat
    REAL(DP),            INTENT(OUT) :: free, df_d, df_t

    REAL(DP) :: smallt, smalld, hight, highd, tstp, dstp
    REAL(DP) :: xt, xd, mxt, mxd, dtj, dt2j, dtij, ddi, dd2i, ddii
    REAL(DP) :: wt0, wt1, dwt0, dwt1, wd(2,3), dwd(2,3)
    REAL(DP) :: b00, b10, b01, b11, t0_0, t0_1, t1_0, t1_1
    INTEGER  :: kD, kT, iDeriv

    IF( HelmTable % Log10TempStep > 0.0_dp .AND. HelmTable % Log10DensStep > 0.0_dp )THEN
      jat = INT( (LOG10(temp) - HelmTable % Log10MinTemp) / HelmTable % Log10TempStep ) + 1
      iat = INT( (LOG10(din ) - HelmTable % Log10MinDens) / HelmTable % Log10DensStep ) + 1
    ELSE
      smallt = HelmTable % mintemp
      smalld = HelmTable % mindens
      hight  = HelmTable % maxtemp
      highd  = HelmTable % maxdens
      tstp = (LOG10(hight) - LOG10(smallt)) / REAL(HelmTable % nPointsTemp - 1, dp)
      dstp = (LOG10(highd) - LOG10(smalld)) / REAL(HelmTable % nPointsDen  - 1, dp)
      jat = INT( (LOG10(temp) - LOG10(smallt)) / tstp ) + 1
      iat = INT( (LOG10(din ) - LOG10(smalld)) / dstp ) + 1
    END IF
    jat = MAX( 1, MIN(jat, HelmTable % nPointsTemp - 1) )
    iat = MAX( 1, MIN(iat, HelmTable % nPointsDen  - 1) )

    dtj  = HelmTable % dt (jat)
    dt2j = HelmTable % dt2(jat)
    dtij = HelmTable % dti(jat)
    ddi  = HelmTable % dd (iat)
    dd2i = HelmTable % dd2(iat)
    ddii = HelmTable % ddi(iat)

    xt  = MAX( (temp - HelmTable % t(jat)) * dtij, 0.0_dp )
    xd  = MAX( (din  - HelmTable % d(iat)) * ddii, 0.0_dp )
    mxt = 1.0_dp - xt
    mxd = 1.0_dp - xd

    wd(1,1) =  psi0(xd)
    wd(2,1) =  psi0(mxd)
    wd(1,2) =  psi1(xd)  * ddi
    wd(2,2) = -psi1(mxd) * ddi
    wd(1,3) =  psi2(xd)  * dd2i
    wd(2,3) =  psi2(mxd) * dd2i

    dwd(1,1) =  dpsi0(xd)  * ddii
    dwd(2,1) = -dpsi0(mxd) * ddii
    dwd(1,2) =  dpsi1(xd)
    dwd(2,2) =  dpsi1(mxd)
    dwd(1,3) =  dpsi2(xd)  * ddi
    dwd(2,3) = -dpsi2(mxd) * ddi

    free = 0.0_dp
    df_d = 0.0_dp
    df_t = 0.0_dp

    DO kT = 1, 3
      IF( kT == 1 )THEN
        wt0  =  psi0(xt)
        wt1  =  psi0(mxt)
        dwt0 =  dpsi0(xt)  * dtij
        dwt1 = -dpsi0(mxt) * dtij
      ELSE IF( kT == 2 )THEN
        wt0  =  psi1(xt)  * dtj
        wt1  = -psi1(mxt) * dtj
        dwt0 =  dpsi1(xt)
        dwt1 =  dpsi1(mxt)
      ELSE
        wt0  =  psi2(xt)  * dt2j
        wt1  =  psi2(mxt) * dt2j
        dwt0 =  dpsi2(xt)  * dtj
        dwt1 = -dpsi2(mxt) * dtj
      END IF

      DO kD = 1, 3
        IF( kD == 1 )THEN
          iDeriv = kT
        ELSE
          iDeriv = 2 + 2*kT + (kD - 2)
        END IF
        b00 = HelmTable % FreeEnergyDeparture(iDeriv, iat,   jat  )
        b10 = HelmTable % FreeEnergyDeparture(iDeriv, iat+1, jat  )
        b01 = HelmTable % FreeEnergyDeparture(iDeriv, iat,   jat+1)
        b11 = HelmTable % FreeEnergyDeparture(iDeriv, iat+1, jat+1)

        t0_0 = b00 * wt0  + b01 * wt1
        t0_1 = b10 * wt0  + b11 * wt1
        t1_0 = b00 * dwt0 + b01 * dwt1
        t1_1 = b10 * dwt0 + b11 * dwt1

        free = free + wd(1,kD)  * t0_0 + wd(2,kD)  * t0_1
        df_d = df_d + dwd(1,kD) * t0_0 + dwd(2,kD) * t0_1
        df_t = df_t + wd(1,kD)  * t1_0 + wd(2,kD)  * t1_1
      END DO
    END DO

  END SUBROUTINE EvaluateDepartureHermiteValues

  SUBROUTINE EvaluatePairSymmetricValues &
    ( ThermalConstant, Temperature, nNet, A0, LogA0, dLogA0dT, P0, dLogP0dT, F, FT, Fn )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)  :: ThermalConstant, Temperature, nNet
    REAL(DP), INTENT(IN)  :: A0, LogA0, dLogA0dT, P0, dLogP0dT
    REAL(DP), INTENT(OUT) :: F, FT, Fn

    REAL(DP) :: AMinusR, eta, G, G_T, P0_T, R, theta

    theta = ThermalConstant * Temperature
    eta   = PairDegeneracyFromScale( nNet, A0, LogA0 )
    R     = HYPOT( A0, nNet )

    IF( R > 0.0_DP )THEN
      AMinusR = -nNet * ( nNet / ( A0 + R ) )
    ELSE
      AMinusR = 0.0_DP
    END IF

    G    = nNet * eta + AMinusR
    G_T  = dLogA0dT * AMinusR
    P0_T = P0 * dLogP0dT

    F  = -P0 + ergmev * theta * G
    FT = -P0_T + ergmev * ( ThermalConstant * G + theta * G_T )
    Fn = ergmev * theta * eta

  END SUBROUTINE EvaluatePairSymmetricValues

  SUBROUTINE EvaluateClassicalDiluteValues &
    ( HelmTable, Temperature, nNet, LogA0, dLogA0dT, F, FT, Fn )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: Temperature, nNet, LogA0, dLogA0dT
    REAL(DP),            INTENT(OUT) :: F, FT, Fn

    REAL(DP) :: A0, LogP0, P0, dLogP0dT, theta
    REAL(DP) :: LogZ2, LZ21, LZ22, LogD, LD1, LE1
    REAL(DP) :: CorrectionD, CorrectionE, CorrectionFn

    theta    = HelmTable % ThermalConstant * Temperature
    A0       = EXP( LogA0 )
    LogP0    = LogA0 + LOG( theta * ergmev )
    P0       = EXP( LogP0 )
    dLogP0dT = dLogA0dT + 1.0_DP / Temperature

    CALL EvaluatePairSymmetricValues &
           ( HelmTable % ThermalConstant, Temperature, nNet, &
             A0, LogA0, dLogA0dT, P0, dLogP0dT, F, FT, Fn )

    CALL ComputeClassicalPairScales &
           ( 0.5_DP * Temperature, HelmTable % lepton_mass, &
             HelmTable % ThermalConstant, HelmTable % HbarC, LogZ2, LZ21, LZ22 )
    LogD = LOG( ergmev * theta / 2.0_DP ) + LogZ2
    LD1  = 1.0_DP / Temperature + 0.5_DP * LZ21
    LE1  = LD1 - 2.0_DP * dLogA0dT
    CorrectionD  = EXP( LogD )
    CorrectionE  = 0.0_DP
    CorrectionFn = 0.0_DP
    IF( nNet /= 0.0_DP )THEN
      CorrectionE  = EXP( LogD + LOG(2.0_DP) + 2.0_DP * ( LOG(ABS(nNet)) - LogA0 ) )
      CorrectionFn = SIGN( EXP( LogD + LOG(4.0_DP) + LOG(ABS(nNet)) - 2.0_DP * LogA0 ), nNet )
    END IF

    F  = F  + CorrectionD + CorrectionE
    FT = FT + CorrectionD * LD1 + CorrectionE * LE1
    Fn = Fn + CorrectionFn

  END SUBROUTINE EvaluateClassicalDiluteValues

  SUBROUTINE EvaluateFermiPairValues &
    ( HelmTable, Temperature, nNet, A0, LA1, P0, LP1, F, FT, Fn )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: Temperature, nNet, A0, LA1, P0, LP1
    REAL(DP),            INTENT(OUT) :: F, FT, Fn

    REAL(DP) :: Series0(nPairDensityTerms)
    REAL(DP) :: h, x, y, f0, f1, m0, m1, q0, q1, s1
    REAL(DP) :: p0x, p0y, p1x, p1y, p2x, p2y
    REAL(DP) :: dp0x, dp0y, dp1x, dp1y, dp2x, dp2y
    REAL(DP) :: eta, eta2, ratio, value, slope, step, power, theta
    REAL(DP) :: pressure, pressureT, LX, c, ct
    INTEGER  :: jT, j, nTgrid, iteration

    nTgrid = SIZE(HelmTable%PairTemperature)
    jT = INT(LOG(Temperature/HelmTable%PairTemperature(1)) &
             /LOG(HelmTable%PairTemperature(nTgrid)/HelmTable%PairTemperature(1))*REAL(nTgrid-1,DP))+1
    jT = MAX(1,MIN(jT,nTgrid-1))
    h = LOG(HelmTable%PairTemperature(jT+1)/HelmTable%PairTemperature(jT))
    x = MAX(0.0_DP,MIN(LOG(Temperature/HelmTable%PairTemperature(jT))/h,1.0_DP))
    y = 1.0_DP-x

    p0x = psi0(x); p0y = psi0(y)
    p1x = h*psi1(x); p1y = h*psi1(y)
    p2x = h*h*psi2(x); p2y = h*h*psi2(y)

    Series0(1) = 1.0_DP
    DO j = 2, nPairDensityTerms
      f0 = HelmTable%PairDensitySeries(1,j-1,jT)
      f1 = HelmTable%PairDensitySeries(1,j-1,jT+1)
      m0 = HelmTable%PairDensitySeries(2,j-1,jT)
      m1 = HelmTable%PairDensitySeries(2,j-1,jT+1)
      q0 = HelmTable%PairDensitySeries(3,j-1,jT)
      q1 = HelmTable%PairDensitySeries(3,j-1,jT+1)
      Series0(j) = p0x*f0+p0y*f1+(p1x*m0-p1y*m1)+(p2x*q0+p2y*q1)
    END DO

    ratio = nNet/A0
    eta = ASINH(ratio)
    DO iteration = 1, 12
      eta2 = eta*eta
      value = Series0(nPairDensityTerms)
      slope = REAL(2*nPairDensityTerms-1,DP)*value
      DO j = nPairDensityTerms-1, 1, -1
        value = value*eta2+Series0(j)
        slope = slope*eta2+REAL(2*j-1,DP)*Series0(j)
      END DO
      value = value*eta
      step = (value-ratio)/slope
      eta = eta-step
      IF( ABS(step) <= 8.0_DP*EPSILON(eta)*MAX(ABS(eta),TINY(eta)) ) EXIT
    END DO

    dp0x = dpsi0(x)/h; dp0y = dpsi0(y)/h
    dp1x = dpsi1(x);   dp1y = dpsi1(y)
    dp2x = h*dpsi2(x); dp2y = h*dpsi2(y)

    theta = HelmTable%ThermalConstant*Temperature
    LX = Temperature*LA1
    pressure = P0
    pressureT = P0*LP1
    power = eta
    DO j = 1, nPairDensityTerms
      IF( j == 1 )THEN
        s1 = 0.0_DP
      ELSE
        f0 = HelmTable%PairDensitySeries(1,j-1,jT)
        f1 = HelmTable%PairDensitySeries(1,j-1,jT+1)
        m0 = HelmTable%PairDensitySeries(2,j-1,jT)
        m1 = HelmTable%PairDensitySeries(2,j-1,jT+1)
        q0 = HelmTable%PairDensitySeries(3,j-1,jT)
        q1 = HelmTable%PairDensitySeries(3,j-1,jT+1)
        s1 = (dp0x*f0-dp0y*f1)+(dp1x*m0+dp1y*m1)+(dp2x*q0-dp2y*q1)
      END IF
      c = ergmev*theta*A0/REAL(2*j,DP)
      ct = c*((1.0_DP+LX)*Series0(j)+s1)/Temperature
      pressure = pressure+c*Series0(j)*power*eta
      pressureT = pressureT+ct*power*eta
      power = power*eta*eta
    END DO

    F  = nNet*ergmev*theta*eta-pressure
    FT = nNet*ergmev*HelmTable%ThermalConstant*eta-pressureT
    Fn = ergmev*theta*eta

  END SUBROUTINE EvaluateFermiPairValues

  SUBROUTINE ComputeDilutePairWeightValues &
    ( HelmTable, Temperature, Density, SignedYL, w, wz, wt, LogAClass, LA1Class )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: Temperature, Density, SignedYL
    REAL(DP),            INTENT(OUT) :: w, wz, wt, LogAClass, LA1Class

    REAL(DP) :: a, A0, LA2Class, nNet, R, eta, rN, h, u1, aT, bZ, bT
    REAL(DP) :: wa, wa1, wa2, wb, wb1, wb2

    w = 0.0_DP; wz = 0.0_DP; wt = 0.0_DP
    LogAClass = 0.0_DP; LA1Class = 0.0_DP
    a = HelmTable%lepton_mass/(HelmTable%ThermalConstant*Temperature)
    IF( a <= 12.0_DP ) RETURN
    CALL ComputeClassicalPairScales &
           ( Temperature, HelmTable%lepton_mass, HelmTable%ThermalConstant, HelmTable%HbarC, &
             LogAClass, LA1Class, LA2Class )
    A0 = EXP(LogAClass)
    nNet = Density*SignedYL/rmu
    eta = ABS(PairDegeneracyFromScale(nNet,A0,LogAClass))
    h = HYPOT(1.0_DP,eta)
    IF( a-h <= 12.0_DP ) RETURN

    CALL SmoothTransition(a-12.0_DP,4.0_DP,wa,wa1,wa2)
    CALL SmoothTransition(a-h-12.0_DP,4.0_DP,wb,wb1,wb2)
    R = HYPOT(A0,nNet)
    rN = 0.0_DP
    IF( R > 0.0_DP ) rN = ABS(nNet)/R
    aT = -a/Temperature
    u1 = eta/h
    bZ = -u1*rN
    bT = u1*rN*LA1Class-a/Temperature
    w  = wa*wb
    wz = wa*wb1*bZ
    wt = wa1*aT*wb+wa*wb1*bT

  END SUBROUTINE ComputeDilutePairWeightValues

  SUBROUTINE ComputePairJoinWeightValues( HelmTable, din, nNet, A0, LA1, Eta, w, wz, wt )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: din, nNet, A0, LA1, Eta
    REAL(DP),            INTENT(OUT) :: w, wz, wt

    REAL(DP) :: R, rN, wa, wa1, wa2, wd, wd1, wd2, waZ, waT

    R = HYPOT( A0, nNet )
    IF( R <= 0.0_DP .OR. nNet == 0.0_DP )THEN
      w  = -1.0_DP
      wz = 0.0_DP
      wt = 0.0_DP
      RETURN
    END IF

    rN = ABS(nNet) / R
    CALL SmoothTransition( ABS(Eta) - PairSymmetricEtaMin, &
      PairSymmetricEtaMax - PairSymmetricEtaMin, wa, wa1, wa2 )
    waZ = wa1 * rN
    waT = -wa1 * rN * LA1
    CALL SmoothTransition( LOG(din / HelmTable % d(1)), &
      LOG(HelmTable % d(2) / HelmTable % d(1)), wd, wd1, wd2 )
    w  = wa * wd
    wz = waZ * wd + wa * wd1
    wt = waT * wd

  END SUBROUTINE ComputePairJoinWeightValues

  SUBROUTINE BlendFreeEnergyValues( nNet, w, wz, wt, RefF, RefFT, RefFn, F, FT, Fn )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)    :: nNet, w, wz, wt, RefF, RefFT, RefFn
    REAL(DP), INTENT(INOUT) :: F, FT, Fn

    REAL(DP) :: DiffF, DiffFT, DiffFn

    DiffF  = RefF  - F
    DiffFT = RefFT - FT
    DiffFn = RefFn - Fn
    F  = F  + w * DiffF
    FT = FT + w * DiffFT + wt * DiffF
    Fn = Fn + w * DiffFn
    IF( nNet /= 0.0_DP ) Fn = Fn + ( wz / nNet ) * DiffF

  END SUBROUTINE BlendFreeEnergyValues

  SUBROUTINE ComputeLeptonEnergyCompositionResponse &
    (Temperature,Density,SignedYL,Potential,EnergyDerivative,Error)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! epsilon=(F-T F_T)/rho, n=rho*YL/rmu gives
    ! epsilon_YL=(F_n-T F_Tn)/rmu. Pair symmetry makes it exactly zero
    ! at n=0. The stored potential carries n*F_Tn; divide only for n/=0.
    REAL(DP),INTENT(in)::Temperature,Density,SignedYL
    TYPE(LeptonFreeEnergyType),INTENT(in)::Potential
    REAL(DP),INTENT(out)::EnergyDerivative
    INTEGER,INTENT(out)::Error
    REAL(DP)::NetNumber
    Error = 0
    EnergyDerivative = 0.0_DP
    IF(SignedYL==0.0_DP)RETURN
    NetNumber=(Density/rmu)*SignedYL
    IF(NetNumber==0.0_DP)THEN
      Error=4
      RETURN
    END IF
    EnergyDerivative=(Potential%Fn-Temperature*(Potential%nFTn/NetNumber))/rmu
  END SUBROUTINE ComputeLeptonEnergyCompositionResponse

  SUBROUTINE ComputeLeptonChemicalResponse &
    (HelmTable,Temperature,Density,SignedYL,Potential,DiluteWeight, &
     PairFreeEnergy,DiluteFreeEnergy,MuDerivatives,Error)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! F_n=mu*ergmev. The stored second derivatives are n F_Tn and
    ! n^2 F_nn. At pair symmetry use the analytic susceptibility, rather
    ! than divide their identically zero scaled representations by n.
    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    TYPE(LeptonFreeEnergyType), INTENT(IN) :: Potential
    REAL(DP), INTENT(IN) :: Temperature,Density,SignedYL,DiluteWeight,PairFreeEnergy,DiluteFreeEnergy
    REAL(DP), INTENT(OUT) :: MuDerivatives(2)
    INTEGER, INTENT(OUT) :: Error
    REAL(DP) :: nNet,NumberScale,Theta,A0,LogA,LA1,LA2,LogZ2,LZ1,LZ2
    REAL(DP) :: PairSusceptibility,DiluteSusceptibility,LogResponse,LogCorrection
    REAL(DP) :: a,wa,wa1,wa2,wb,wb1,wb2,WeightNN
    INTEGER :: iT

    Error = 0
    MuDerivatives = 0.0_DP
    NumberScale = Density/rmu
    nNet = NumberScale*SignedYL
    IF( SignedYL /= 0.0_DP )THEN
      IF( nNet == 0.0_DP .OR. Potential%nnFnn == 0.0_DP )THEN
        Error = 4
        RETURN
      END IF
      MuDerivatives(1) = (Potential%nFTn/nNet)/ergmev
      LogResponse = LOG(ABS(Potential%nnFnn))-LOG(ABS(nNet))-LOG(ABS(SignedYL))-LOG(ergmev)
      IF( LogResponse > LOG(HUGE(1.0_DP)) )THEN
        Error = 4
        RETURN
      END IF
      MuDerivatives(2) = (Potential%nnFnn/nNet)/SignedYL/ergmev
      RETURN
    END IF

    Theta = HelmTable%ThermalConstant*Temperature
    PairSusceptibility = 0.0_DP
    IF( DiluteWeight < 1.0_DP )THEN
      CALL InterpolatePairScale &
        (HelmTable%PairTemperature,HelmTable%lepton_mass,HelmTable%ThermalConstant,HelmTable%PairLogA0, &
         HelmTable%PairDLogA0dT,HelmTable%PairD2LogA0dT2,Temperature,iT,A0,LogA,LA1,LA2)
      LogResponse = LOG(Theta)+LOG(NumberScale)-LogA
      IF( LogResponse > LOG(HUGE(1.0_DP)) )THEN
        Error = 4
        RETURN
      END IF
      PairSusceptibility = EXP(LogResponse)
    END IF
    DiluteSusceptibility = 0.0_DP
    WeightNN = 0.0_DP
    IF( DiluteWeight > 0.0_DP )THEN
      CALL ComputeClassicalPairScales &
        (Temperature,HelmTable%lepton_mass,HelmTable%ThermalConstant,HelmTable%HbarC,LogA,LA1,LA2)
      LogResponse = LOG(Theta)+LOG(NumberScale)-LogA
      CALL ComputeClassicalPairScales &
        (0.5_DP*Temperature,HelmTable%lepton_mass,HelmTable%ThermalConstant,HelmTable%HbarC,LogZ2,LZ1,LZ2)
      LogCorrection = LOG(Theta/2.0_DP)+LogZ2+LOG(4.0_DP)+LOG(NumberScale)-2.0_DP*LogA
      IF( MAX(LogResponse,LogCorrection) > LOG(HUGE(1.0_DP))-LOG(2.0_DP) )THEN
        Error = 4
        RETURN
      END IF
      DiluteSusceptibility = EXP(LogResponse)+EXP(LogCorrection)
      IF( DiluteWeight < 1.0_DP )THEN
        a = HelmTable%lepton_mass/Theta
        CALL SmoothTransition(a-12.0_DP,4.0_DP,wa,wa1,wa2)
        CALL SmoothTransition(a-13.0_DP,4.0_DP,wb,wb1,wb2)
        WeightNN = -wa*wb1*EXP(-2.0_DP*LogA)
      END IF
    END IF
    MuDerivatives(2) = (1.0_DP-DiluteWeight)*PairSusceptibility+DiluteWeight*DiluteSusceptibility &
      + (NumberScale/ergmev)*WeightNN*(DiluteFreeEnergy-PairFreeEnergy)
  END SUBROUTINE ComputeLeptonChemicalResponse


  SUBROUTINE ComputePairDegeneracy &
    ( HelmTable, Temperature, Density, SignedYL, Eta, PairFraction_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN)  :: Temperature, Density, SignedYL
    REAL(DP), INTENT(OUT) :: Eta
    REAL(DP), INTENT(OUT), OPTIONAL :: PairFraction_Option

    INTEGER :: jT
    REAL(DP) :: A0, dLogA0dT, d2LogA0dT2, LogA0, nNet

    CALL InterpolatePairScale &
           ( HelmTable % PairTemperature, HelmTable%lepton_mass, HelmTable%ThermalConstant, HelmTable % PairLogA0, &
             HelmTable % PairDLogA0dT, HelmTable % PairD2LogA0dT2, Temperature, jT, &
             A0, LogA0, dLogA0dT, d2LogA0dT2 )

    nNet = Density * SignedYL / rmu
    Eta = PairDegeneracyFromScale(nNet,A0,LogA0)
    IF( PRESENT(PairFraction_Option) ) PairFraction_Option = rmu*A0/Density

  END SUBROUTINE ComputePairDegeneracy


  SUBROUTINE ComputePairLeptonFraction &
    ( HelmTable, Temperature, Density, Eta, SignedYL, dYLdEta )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN)  :: Temperature, Density, Eta
    REAL(DP), INTENT(OUT) :: SignedYL, dYLdEta

    INTEGER :: jT
    REAL(DP) :: A0, dLogA0dT, d2LogA0dT2, LogA0, MagnitudeScale
    REAL(DP) :: Series(3,nPairDensityTerms), value, slope
    INTEGER :: j

    CALL InterpolatePairScale &
           ( HelmTable % PairTemperature, HelmTable%lepton_mass, HelmTable%ThermalConstant, HelmTable % PairLogA0, &
             HelmTable % PairDLogA0dT, HelmTable % PairD2LogA0dT2, Temperature, jT, &
             A0, LogA0, dLogA0dT, d2LogA0dT2 )

    IF( Density <= 0.0_DP .OR. A0 <= 0.0_DP )THEN
      SignedYL = 0.0_DP
      dYLdEta  = 0.0_DP
      RETURN
    END IF

    MagnitudeScale = rmu * A0 / Density
    IF( ABS(Eta) <= 1.0_DP )THEN
      CALL InterpolatePairDensitySeries(HelmTable,Temperature,Series)
      value = Series(1,nPairDensityTerms)
      slope = REAL(2*nPairDensityTerms-1,DP)*value
      DO j = nPairDensityTerms-1, 1, -1
        value = value*Eta*Eta+Series(1,j)
        slope = slope*Eta*Eta+REAL(2*j-1,DP)*Series(1,j)
      END DO
      SignedYL = MagnitudeScale*value*Eta
      dYLdEta = MagnitudeScale*slope
    ELSE
      SignedYL = MagnitudeScale*SINH(Eta)
      dYLdEta = MagnitudeScale*COSH(Eta)
    END IF

  END SUBROUTINE ComputePairLeptonFraction

  ! Pure pair-symmetric free-energy density and derivatives from pre-evaluated
  ! temperature scales (A0, LogA0, dLogA0dT, d2LogA0dT2, P0, dLogP0dT, d2LogP0dT2).
  SUBROUTINE EvaluatePairSymmetricFreeEnergy &
    ( ThermalConstant, Temperature, nNet, &
      A0, LogA0, dLogA0dT, d2LogA0dT2, P0, dLogP0dT, d2LogP0dT2, Potential )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(IN)  :: ThermalConstant, Temperature, nNet
    REAL(DP), INTENT(IN)  :: A0, LogA0, dLogA0dT, d2LogA0dT2, P0, dLogP0dT, d2LogP0dT2
    TYPE(LeptonFreeEnergyType), INTENT(OUT) :: Potential

    REAL(DP) :: AMinusR, eta, G, G_T, G_TT, P0_T, P0_TT, R, theta, F_Tn

    theta = ThermalConstant * Temperature
    eta   = PairDegeneracyFromScale( nNet, A0, LogA0 )
    R     = HYPOT( A0, nNet )

    IF( R > 0.0_DP )THEN
      AMinusR = -nNet * ( nNet / ( A0 + R ) )
    ELSE
      AMinusR = 0.0_DP
    END IF

    G   = nNet * eta + AMinusR
    G_T = dLogA0dT * AMinusR
    IF( R > 0.0_DP )THEN
      G_TT = d2LogA0dT2 * AMinusR - dLogA0dT * dLogA0dT * A0 * ( AMinusR / R )
    ELSE
      G_TT = 0.0_DP
    END IF

    P0_T  = P0 * dLogP0dT
    P0_TT = P0 * ( d2LogP0dT2 + dLogP0dT * dLogP0dT )

    Potential % F    = -P0 + ergmev * theta * G
    Potential % FT   = -P0_T + ergmev * ( ThermalConstant * G + theta * G_T )
    Potential % FTT  = -P0_TT + ergmev * ( 2.0_DP * ThermalConstant * G_T + theta * G_TT )
    Potential % Fn   = ergmev * theta * eta
    IF( R > 0.0_DP )THEN
      F_Tn = ergmev * ( ThermalConstant * eta - theta * ( nNet / R ) * dLogA0dT )
      Potential % nFTn  = nNet * F_Tn
      Potential % nnFnn = ergmev * theta * nNet * ( nNet / R )
    ELSE
      Potential % nFTn  = 0.0_DP
      Potential % nnFnn = 0.0_DP
    END IF

  END SUBROUTINE EvaluatePairSymmetricFreeEnergy

  ! Classical relativistic dilute free energy with first Fermi-Dirac correction.
  ! Reuses (LogA0, dLogA0dT, d2LogA0dT2) already computed in ComputeDilutePairWeight.
  SUBROUTINE EvaluateClassicalDiluteFreeEnergy &
    ( HelmTable, Temperature, nNet, LogA0, dLogA0dT, d2LogA0dT2, Potential )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN) :: Temperature, nNet, LogA0, dLogA0dT, d2LogA0dT2
    TYPE(LeptonFreeEnergyType), INTENT(OUT) :: Potential

    REAL(DP) :: A0, LogP0, P0, dLogP0dT, d2LogP0dT2, theta
    REAL(DP) :: LogZ2, LZ21, LZ22, LogD, LD1, LD2, LE1, LE2
    REAL(DP) :: CorrectionD, CorrectionE, CorrectionFn

    theta      = HelmTable % ThermalConstant * Temperature
    A0         = EXP( LogA0 )
    LogP0      = LogA0 + LOG( theta * ergmev )
    P0         = EXP( LogP0 )
    dLogP0dT   = dLogA0dT + 1.0_DP / Temperature
    d2LogP0dT2 = d2LogA0dT2 - 1.0_DP / ( Temperature * Temperature )

    CALL EvaluatePairSymmetricFreeEnergy &
           ( HelmTable % ThermalConstant, Temperature, nNet, &
             A0, LogA0, dLogA0dT, d2LogA0dT2, P0, dLogP0dT, d2LogP0dT2, Potential )

    ! First Fermi correction to the Legendre-transformed dilute gas:
    ! F_FD = F_MB + D + 2*D*(n/A0)^2 + O(f_max^2), D = theta * Z_2 / 4, Z_2 = 2*Z_1(T/2).
    CALL ComputeClassicalPairScales &
           ( 0.5_DP * Temperature, HelmTable % lepton_mass, &
             HelmTable % ThermalConstant, HelmTable % HbarC, LogZ2, LZ21, LZ22 )
    LogD = LOG( ergmev * theta / 2.0_DP ) + LogZ2
    LD1  = 1.0_DP / Temperature + 0.5_DP * LZ21
    LD2  = -1.0_DP / ( Temperature * Temperature ) + 0.25_DP * LZ22
    LE1  = LD1 - 2.0_DP * dLogA0dT
    LE2  = LD2 - 2.0_DP * d2LogA0dT2
    CorrectionD  = EXP( LogD )
    CorrectionE  = 0.0_DP
    CorrectionFn = 0.0_DP
    IF( nNet /= 0.0_DP )THEN
      CorrectionE  = EXP( LogD + LOG(2.0_DP) + 2.0_DP * ( LOG(ABS(nNet)) - LogA0 ) )
      CorrectionFn = SIGN( EXP( LogD + LOG(4.0_DP) + LOG(ABS(nNet)) - 2.0_DP * LogA0 ), nNet )
    END IF

    Potential % F     = Potential % F     + CorrectionD + CorrectionE
    Potential % FT    = Potential % FT    + CorrectionD * LD1 + CorrectionE * LE1
    Potential % FTT   = Potential % FTT   + CorrectionD * (LD1*LD1 + LD2) + CorrectionE * (LE1*LE1 + LE2)
    Potential % Fn    = Potential % Fn    + CorrectionFn
    Potential % nFTn  = Potential % nFTn  + nNet * ( CorrectionFn * LE1 )
    Potential % nnFnn = Potential % nnFnn + 2.0_DP * CorrectionE

  END SUBROUTINE EvaluateClassicalDiluteFreeEnergy

  SUBROUTINE InterpolatePairDensitySeries &
    ( HelmTable, Temperature, Series )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN) :: Temperature
    REAL(DP), INTENT(OUT) :: Series(3,nPairDensityTerms)
    REAL(DP) :: h, x, y, f0, f1, m0, m1, q0, q1
    INTEGER :: jT, j, nT

    nT = SIZE(HelmTable%PairTemperature)
    jT = INT(LOG(Temperature/HelmTable%PairTemperature(1)) &
             /LOG(HelmTable%PairTemperature(nT)/HelmTable%PairTemperature(1))*REAL(nT-1,DP))+1
    jT = MAX(1,MIN(jT,nT-1))
    h = LOG(HelmTable%PairTemperature(jT+1)/HelmTable%PairTemperature(jT))
    x = MAX(0.0_DP,MIN(LOG(Temperature/HelmTable%PairTemperature(jT))/h,1.0_DP))
    y = 1.0_DP-x
    Series(:,1) = [1.0_DP,0.0_DP,0.0_DP]
    DO j = 2, nPairDensityTerms
      f0 = HelmTable%PairDensitySeries(1,j-1,jT)
      f1 = HelmTable%PairDensitySeries(1,j-1,jT+1)
      m0 = HelmTable%PairDensitySeries(2,j-1,jT)
      m1 = HelmTable%PairDensitySeries(2,j-1,jT+1)
      q0 = HelmTable%PairDensitySeries(3,j-1,jT)
      q1 = HelmTable%PairDensitySeries(3,j-1,jT+1)
      Series(1,j) = psi0(x)*f0+psi0(y)*f1+h*(psi1(x)*m0-psi1(y)*m1) &
                      +h*h*(psi2(x)*q0+psi2(y)*q1)
      Series(2,j) = (dpsi0(x)*f0-dpsi0(y)*f1)/h+dpsi1(x)*m0+dpsi1(y)*m1 &
                      +h*(dpsi2(x)*q0-dpsi2(y)*q1)
      Series(3,j) = (ddpsi0(x)*f0+ddpsi0(y)*f1)/(h*h) &
                      +(ddpsi1(x)*m0-ddpsi1(y)*m1)/h+ddpsi2(x)*q0+ddpsi2(y)*q1
    END DO

  END SUBROUTINE InterpolatePairDensitySeries

  ! Regular Fermi pair free-energy expansion using pre-interpolated (A0, P0) scales.
  ! Keeps only the 7 zeroth-order series values live across the scalar Newton loop,
  ! evaluating temperature derivatives on the fly to reduce GPU register pressure.
  ! Caller guarantees A0 > TINY(1.0_DP).
  SUBROUTINE EvaluateFermiPairFreeEnergy &
    ( HelmTable, Temperature, nNet, A0, LA1, LA2, P0, LP1, LP2, &
      ComputeSecondDerivatives, Potential )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN) :: Temperature, nNet, A0, LA1, LA2, P0, LP1, LP2
    LOGICAL,  INTENT(IN) :: ComputeSecondDerivatives
    TYPE(LeptonFreeEnergyType), INTENT(OUT) :: Potential

    REAL(DP) :: Series0(nPairDensityTerms)
    REAL(DP) :: h, x, y, f0, f1, m0, m1, q0, q1, s1, s2
    REAL(DP) :: p0x, p0y, p1x, p1y, p2x, p2y
    REAL(DP) :: dp0x, dp0y, dp1x, dp1y, dp2x, dp2y
    REAL(DP) :: ddp0x, ddp0y, ddp1x, ddp1y, ddp2x, ddp2y
    REAL(DP) :: eta, eta2, ratio, value, slope, step, power, theta, etaT
    REAL(DP) :: pressure, pressureT, pressureTT, nT, LX, LXX, c, ct, ctt
    INTEGER  :: jT, j, nTgrid, iteration

    nTgrid = SIZE(HelmTable%PairTemperature)
    jT = INT(LOG(Temperature/HelmTable%PairTemperature(1)) &
             /LOG(HelmTable%PairTemperature(nTgrid)/HelmTable%PairTemperature(1))*REAL(nTgrid-1,DP))+1
    jT = MAX(1,MIN(jT,nTgrid-1))
    h = LOG(HelmTable%PairTemperature(jT+1)/HelmTable%PairTemperature(jT))
    x = MAX(0.0_DP,MIN(LOG(Temperature/HelmTable%PairTemperature(jT))/h,1.0_DP))
    y = 1.0_DP-x

    p0x = psi0(x); p0y = psi0(y)
    p1x = h*psi1(x); p1y = h*psi1(y)
    p2x = h*h*psi2(x); p2y = h*h*psi2(y)

    Series0(1) = 1.0_DP
    DO j = 2, nPairDensityTerms
      f0 = HelmTable%PairDensitySeries(1,j-1,jT)
      f1 = HelmTable%PairDensitySeries(1,j-1,jT+1)
      m0 = HelmTable%PairDensitySeries(2,j-1,jT)
      m1 = HelmTable%PairDensitySeries(2,j-1,jT+1)
      q0 = HelmTable%PairDensitySeries(3,j-1,jT)
      q1 = HelmTable%PairDensitySeries(3,j-1,jT+1)
      Series0(j) = p0x*f0+p0y*f1+(p1x*m0-p1y*m1)+(p2x*q0+p2y*q1)
    END DO

    ratio = nNet/A0
    eta = ASINH(ratio)
    DO iteration = 1, 12
      eta2 = eta*eta
      value = Series0(nPairDensityTerms)
      slope = REAL(2*nPairDensityTerms-1,DP)*value
      DO j = nPairDensityTerms-1, 1, -1
        value = value*eta2+Series0(j)
        slope = slope*eta2+REAL(2*j-1,DP)*Series0(j)
      END DO
      value = value*eta
      step = (value-ratio)/slope
      eta = eta-step
      IF( ABS(step) <= 8.0_DP*EPSILON(eta)*MAX(ABS(eta),TINY(eta)) ) EXIT
    END DO

    dp0x = dpsi0(x)/h; dp0y = dpsi0(y)/h
    dp1x = dpsi1(x);   dp1y = dpsi1(y)
    dp2x = h*dpsi2(x); dp2y = h*dpsi2(y)
    IF( ComputeSecondDerivatives )THEN
      ddp0x = ddpsi0(x)/(h*h); ddp0y = ddpsi0(y)/(h*h)
      ddp1x = ddpsi1(x)/h;     ddp1y = ddpsi1(y)/h
      ddp2x = ddpsi2(x);       ddp2y = ddpsi2(y)
    ELSE
      ddp0x = 0.0_DP; ddp0y = 0.0_DP
      ddp1x = 0.0_DP; ddp1y = 0.0_DP
      ddp2x = 0.0_DP; ddp2y = 0.0_DP
    END IF

    theta = HelmTable%ThermalConstant*Temperature
    LX = Temperature*LA1
    LXX = Temperature*Temperature*LA2+LX
    pressure = P0
    pressureT = P0*LP1
    pressureTT = P0*(LP1*LP1+LP2)
    nT = 0.0_DP
    power = eta
    DO j = 1, nPairDensityTerms
      IF( j == 1 )THEN
        s1 = 0.0_DP
        s2 = 0.0_DP
      ELSE
        f0 = HelmTable%PairDensitySeries(1,j-1,jT)
        f1 = HelmTable%PairDensitySeries(1,j-1,jT+1)
        m0 = HelmTable%PairDensitySeries(2,j-1,jT)
        m1 = HelmTable%PairDensitySeries(2,j-1,jT+1)
        q0 = HelmTable%PairDensitySeries(3,j-1,jT)
        q1 = HelmTable%PairDensitySeries(3,j-1,jT+1)
        s1 = (dp0x*f0-dp0y*f1)+(dp1x*m0+dp1y*m1)+(dp2x*q0-dp2y*q1)
        IF( ComputeSecondDerivatives )THEN
          s2 = (ddp0x*f0+ddp0y*f1)+(ddp1x*m0-ddp1y*m1)+(ddp2x*q0+ddp2y*q1)
        ELSE
          s2 = 0.0_DP
        END IF
      END IF
      c = ergmev*theta*A0/REAL(2*j,DP)
      ct = c*((1.0_DP+LX)*Series0(j)+s1)/Temperature
      pressure = pressure+c*Series0(j)*power*eta
      pressureT = pressureT+ct*power*eta
      IF( ComputeSecondDerivatives )THEN
        ctt = c*((LX*LX+LX+LXX)*Series0(j) &
                   +(1.0_DP+2.0_DP*LX)*s1+s2)/(Temperature*Temperature)
        pressureTT = pressureTT+ctt*power*eta
        nT = nT+(LX*Series0(j)+s1)*power
      END IF
      power = power*eta*eta
    END DO

    Potential%F  = nNet*ergmev*theta*eta-pressure
    Potential%FT = nNet*ergmev*HelmTable%ThermalConstant*eta-pressureT
    Potential%Fn = ergmev*theta*eta
    IF( ComputeSecondDerivatives )THEN
      etaT = -nT/(Temperature*slope)
      Potential%FTT   = -pressureTT+ergmev*theta*A0*slope*etaT*etaT
      Potential%nFTn  = nNet*ergmev*HelmTable%ThermalConstant*(eta+Temperature*etaT)
      Potential%nnFnn = ergmev*theta*nNet*(ratio/slope)
    ELSE
      Potential%FTT   = 0.0_DP
      Potential%nFTn  = 0.0_DP
      Potential%nnFnn = 0.0_DP
    END IF

  END SUBROUTINE EvaluateFermiPairFreeEnergy

  SUBROUTINE SetLeptonStateFromFreeEnergy &
    (Temperature,Density,SignedYL,Potential,State)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: Temperature,Density,SignedYL
    TYPE(LeptonFreeEnergyType), INTENT(IN) :: Potential
    TYPE(LeptonGasType), INTENT(INOUT) :: State
    REAL(DP) :: nNet,EntropyUnit,InternalEnergy
    nNet = Density*SignedYL/rmu
    EntropyUnit = kmev*ergmev/rmu
    InternalEnergy = Potential%F-Temperature*Potential%FT
    State%T = Temperature
    State%rho = Density
    State%yL = SignedYL
    State%mu = Potential%Fn/ergmev
    State%p = nNet*Potential%Fn-Potential%F
    State%dpdT = Potential%nFTn-Potential%FT
    State%dpdr = Potential%nnFnn/Density
    State%e = InternalEnergy/Density
    State%dedT = -Temperature*Potential%FTT/Density
    State%dedr = (nNet*Potential%Fn-Temperature*Potential%nFTn &
      -InternalEnergy)/(Density*Density)
    State%s = -Potential%FT/(Density*EntropyUnit)
    State%dsdT = -Potential%FTT/(Density*EntropyUnit)
    State%dsdr = (Potential%FT-Potential%nFTn)/(Density*Density*EntropyUnit)
  END SUBROUTINE SetLeptonStateFromFreeEnergy


  SUBROUTINE ComputeDilutePairWeight &
    ( HelmTable, Temperature, Density, SignedYL, Weight, &
      LogAClass, LA1Class, LA2Class )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN) :: Temperature, Density, SignedYL
    REAL(DP), INTENT(OUT) :: Weight(6)
    REAL(DP), INTENT(OUT) :: LogAClass, LA1Class, LA2Class
    REAL(DP) :: a, A0, nNet, R, eta, rN, rZ
    REAL(DP) :: wa, wa1, wa2, wb, wb1, wb2, aT, aTT
    REAL(DP) :: bT, bTT, bZ, bZZ, bTZ, h, u1, u2

    Weight    = 0.0_DP
    LogAClass = 0.0_DP
    LA1Class  = 0.0_DP
    LA2Class  = 0.0_DP
    a = HelmTable%lepton_mass/(HelmTable%ThermalConstant*Temperature)
    IF( a <= 12.0_DP ) RETURN
    CALL ComputeClassicalPairScales &
           ( Temperature, HelmTable%lepton_mass, HelmTable%ThermalConstant, HelmTable%HbarC, &
             LogAClass, LA1Class, LA2Class )
    A0 = EXP(LogAClass)
    nNet = Density*SignedYL/rmu
    eta = ABS(PairDegeneracyFromScale(nNet,A0,LogAClass))
    h = HYPOT(1.0_DP,eta)
    IF( a-h <= 12.0_DP ) RETURN

    CALL SmoothTransition(a-12.0_DP,4.0_DP,wa,wa1,wa2)
    CALL SmoothTransition(a-h-12.0_DP,4.0_DP,wb,wb1,wb2)
    R = HYPOT(A0,nNet)
    rN = 0.0_DP
    rZ = 0.0_DP
    IF( R > 0.0_DP )THEN
      rN = ABS(nNet)/R
      rZ = rN*(A0/R)**2
    END IF
    aT = -a/Temperature
    aTT = 2.0_DP*a/(Temperature*Temperature)
    u1 = eta/h
    u2 = 1.0_DP/(h*h*h)
    bZ = -u1*rN
    bZZ = -u2*rN*rN-u1*rZ
    bT = u1*rN*LA1Class-a/Temperature
    bTT = aTT-(u2*rN*rN+u1*rZ)*LA1Class*LA1Class+u1*rN*LA2Class
    bTZ = (u2*rN*rN+u1*rZ)*LA1Class
    Weight(1) = wa*wb
    Weight(2) = wa*wb1*bZ
    Weight(3) = wa*(wb2*bZ*bZ+wb1*bZZ)
    Weight(4) = wa1*aT*wb+wa*wb1*bT
    Weight(5) = (wa2*aT*aT+wa1*aTT)*wb &
                  +2.0_DP*wa1*aT*wb1*bT+wa*(wb2*bT*bT+wb1*bTT)
    Weight(6) = wa1*aT*wb1*bZ+wa*(wb2*bT*bZ+wb1*bTZ)

  END SUBROUTINE ComputeDilutePairWeight

  SUBROUTINE ComputePairJoinWeight &
    ( HelmTable, din, nNet, A0, LA1, LA2, Eta, Weight )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN)  :: din, nNet, A0, LA1, LA2, Eta
    REAL(DP), INTENT(OUT) :: Weight(6)
    REAL(DP) :: R, rN, rZ
    REAL(DP) :: wa, wa1, wa2, wd, wd1, wd2
    REAL(DP) :: waZ, waZZ, waT, waTT, waTZ

    R = HYPOT( A0, nNet )
    IF( R <= 0.0_DP .OR. nNet == 0.0_DP )THEN
      Weight    = 0.0_DP
      Weight(1) = -1.0_DP
      RETURN
    END IF

    rN = ABS(nNet) / R
    rZ = rN * (A0 / R)**2
    CALL SmoothTransition( ABS(Eta) - PairSymmetricEtaMin, &
      PairSymmetricEtaMax - PairSymmetricEtaMin, wa, wa1, wa2 )
    waZ  = wa1 * rN
    waZZ = wa2 * rN * rN + wa1 * rZ
    waT  = -wa1 * rN * LA1
    waTT = wa2 * (rN * LA1)**2 + wa1 * (rZ * LA1 * LA1 - rN * LA2)
    waTZ = -(wa2 * rN * rN + wa1 * rZ) * LA1
    CALL SmoothTransition( LOG(din / HelmTable % d(1)), &
      LOG(HelmTable % d(2) / HelmTable % d(1)), wd, wd1, wd2 )
    Weight(1) = wa * wd
    Weight(2) = waZ * wd + wa * wd1
    Weight(3) = waZZ * wd + 2.0_DP * waZ * wd1 + wa * wd2
    Weight(4) = waT * wd
    Weight(5) = waTT * wd
    Weight(6) = waTZ * wd + waT * wd1

  END SUBROUTINE ComputePairJoinWeight

  SUBROUTINE BlendLeptonFreeEnergy &
    ( nNet, Weight, Reference, Potential )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: nNet, Weight(6)
    TYPE(LeptonFreeEnergyType), INTENT(IN) :: Reference
    TYPE(LeptonFreeEnergyType), INTENT(INOUT) :: Potential
    TYPE(LeptonFreeEnergyType) :: Difference
    REAL(DP) :: w, wz, wzz, wt, wtt, wtz

    w = Weight(1)
    wz = Weight(2)
    wzz = Weight(3)
    wt = Weight(4)
    wtt = Weight(5)
    wtz = Weight(6)
    Difference%F = Reference%F-Potential%F
    Difference%FT = Reference%FT-Potential%FT
    Difference%FTT = Reference%FTT-Potential%FTT
    Difference%Fn = Reference%Fn-Potential%Fn
    Difference%nFTn = Reference%nFTn-Potential%nFTn
    Difference%nnFnn = Reference%nnFnn-Potential%nnFnn
    Potential%F = Potential%F+w*Difference%F
    Potential%FT = Potential%FT+w*Difference%FT+wt*Difference%F
    Potential%FTT = Potential%FTT+w*Difference%FTT &
                     +2.0_DP*wt*Difference%FT+wtt*Difference%F
    Potential%Fn = Potential%Fn+w*Difference%Fn
    IF( nNet /= 0.0_DP ) Potential%Fn = Potential%Fn+(wz/nNet)*Difference%F
    Potential%nFTn = Potential%nFTn+w*Difference%nFTn &
                      +wz*Difference%FT+wt*(nNet*Difference%Fn)+wtz*Difference%F
    Potential%nnFnn = Potential%nnFnn+w*Difference%nnFnn &
                      +2.0_DP*wz*(nNet*Difference%Fn)+(wzz-wz)*Difference%F

  END SUBROUTINE BlendLeptonFreeEnergy

  SUBROUTINE SmoothTransition(Value,Width,W,W1,W2)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: Value,Width
    REAL(DP), INTENT(OUT) :: W,W1,W2
    REAL(DP) :: u
    u = MAX(0.0_DP,MIN(Value/Width,1.0_DP))
    W = u**3*(10.0_DP+u*(-15.0_DP+6.0_DP*u))
    W1 = 30.0_DP*u*u*(1.0_DP-u)**2/Width
    W2 = 60.0_DP*u*(1.0_DP-u)*(1.0_DP-2.0_DP*u)/(Width*Width)
  END SUBROUTINE SmoothTransition

END MODULE wlLeptonPhotonGasEOS
