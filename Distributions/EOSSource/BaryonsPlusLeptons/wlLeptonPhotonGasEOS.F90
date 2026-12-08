MODULE wlLeptonPhotonGasEOS

  USE wlKindModule, ONLY: dp
  USE wlLeptonEOSTableModule, ONLY: &
    HelmTableType, ComputeClassicalPairScales, nPairDensityTerms, &
    InterpolatePairScale, PairDegeneracyFromScale, &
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
  PUBLIC :: ComputePairDegeneracy, ComputePairLeptonFraction

CONTAINS

  ! Wrapper to compute combined photon + electron + muon EOS state (P, E, S)
  ! and optional specific internal energy composition derivatives (dE/dYe, dE/dYm).
  SUBROUTINE GetPhotonLeptonGasEOS(D, T, Ye, Ym, &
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
    REAL(DP), INTENT(OUT), OPTIONAL :: EnergyCompositionDerivatives_Option(2)
    INTEGER, INTENT(OUT), OPTIONAL :: Error_Option
    INTEGER :: ResponseError

    TYPE(PhotonGasType) :: PhotonGasState
    TYPE(LeptonGasType) :: LeptonGasState
    TYPE(LeptonFreeEnergyType) :: UnusedPotential
    REAL(DP) :: EnergyDeriv, UnusedDiluteWeight, UnusedPairF, UnusedDiluteF
    LOGICAL  :: NeedEnergyDerivatives

    IF(PRESENT(Error_Option))Error_Option=0
    IF(PRESENT(EnergyCompositionDerivatives_Option))EnergyCompositionDerivatives_Option=0.0_DP
    NeedEnergyDerivatives = PRESENT(EnergyCompositionDerivatives_Option)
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
      NeedEnergyDerivatives, NeedEnergyDerivatives, EnergyDeriv, &
      UnusedPotential, UnusedDiluteWeight, UnusedPairF, UnusedDiluteF, &
      NeedEnergyDerivatives, ResponseError )
    IF( NeedEnergyDerivatives )THEN
      EnergyCompositionDerivatives_Option(1) = EnergyDeriv
      IF( ResponseError /= 0 )THEN
        IF( PRESENT(Error_Option) ) Error_Option = ResponseError
        RETURN
      END IF
    END IF

    P = P + LeptonGasState % p
    E = E + LeptonGasState % e
    S = S + LeptonGasState % s

    ! Muons
    LeptonGasState % rho = D
    LeptonGasState % T   = T
    LeptonGasState % yL  = Ym

    CALL EvaluateLeptonGasEOS( HelmTableMuons, LeptonGasState, &
      NeedEnergyDerivatives, NeedEnergyDerivatives, EnergyDeriv, &
      UnusedPotential, UnusedDiluteWeight, UnusedPairF, UnusedDiluteF, &
      NeedEnergyDerivatives, ResponseError )
    IF( NeedEnergyDerivatives )THEN
      EnergyCompositionDerivatives_Option(2) = EnergyDeriv
      IF( ResponseError /= 0 )THEN
        IF( PRESENT(Error_Option) ) Error_Option = ResponseError
        RETURN
      END IF
    END IF

    P = P + LeptonGasState % p
    E = E + LeptonGasState % e
    S = S + LeptonGasState % s

  END SUBROUTINE GetPhotonLeptonGasEOS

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
    TYPE(HelmholtzStateType)   :: HelmState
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
               ( HelmTable, temp, nNet, A0, LA1, LA2, P0, LP1, LP2, AnalyticPotential )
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
          BLOCK
            USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
            INTEGER :: AbortStatus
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

  ! Factored 6x6 biquintic Hermite contraction over the precomputed departure
  ! table HelmTable%FreeEnergyDeparture(1:9, iat:iat+1, jat:jat+1).
  ! Contracts the temperature basis first (c0, c1, and optionally c2), then
  ! contracts density weights (wd, dwd, and optionally ddwd).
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
    REAL(DP) :: wt(6), dwt(6), ddwt(6), wd(6), dwd(6), ddwd(6)
    REAL(DP) :: C(6,6), c0(6), c1(6), c2(6)
    INTEGER  :: a

    smallt = HelmTable % mintemp
    smalld = HelmTable % mindens
    hight  = HelmTable % maxtemp
    highd  = HelmTable % maxdens

    tstp = (LOG10(hight) - LOG10(smallt)) / REAL(HelmTable % nPointsTemp - 1, dp)
    dstp = (LOG10(highd) - LOG10(smalld)) / REAL(HelmTable % nPointsDen  - 1, dp)

    jat = INT( (LOG10(temp) - LOG10(smallt)) / tstp ) + 1
    jat = MAX( 1, MIN(jat, HelmTable % nPointsTemp - 1) )
    iat = INT( (LOG10(din ) - LOG10(smalld)) / dstp ) + 1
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

    ! Basis vectors ordered as (0, 0m, 1, 1m, 2, 2m) matching C(row=d, col=t).
    wt(1)  =  psi0(xt)
    wt(2)  =  psi0(mxt)
    wt(3)  =  psi1(xt)  * dtj
    wt(4)  = -psi1(mxt) * dtj
    wt(5)  =  psi2(xt)  * dt2j
    wt(6)  =  psi2(mxt) * dt2j

    wd(1)  =  psi0(xd)
    wd(2)  =  psi0(mxd)
    wd(3)  =  psi1(xd)  * ddi
    wd(4)  = -psi1(mxd) * ddi
    wd(5)  =  psi2(xd)  * dd2i
    wd(6)  =  psi2(mxd) * dd2i

    dwt(1) =  dpsi0(xt)  * dtij
    dwt(2) = -dpsi0(mxt) * dtij
    dwt(3) =  dpsi1(xt)
    dwt(4) =  dpsi1(mxt)
    dwt(5) =  dpsi2(xt)  * dtj
    dwt(6) = -dpsi2(mxt) * dtj

    dwd(1) =  dpsi0(xd)  * ddii
    dwd(2) = -dpsi0(mxd) * ddii
    dwd(3) =  dpsi1(xd)
    dwd(4) =  dpsi1(mxd)
    dwd(5) =  dpsi2(xd)  * ddi
    dwd(6) = -dpsi2(mxd) * ddi

    ! Pack FreeEnergyDeparture(1:9, iat:iat+1, jat:jat+1) into C(1:6, 1:6):
    ! iDerivative ordering: 1=f, 2=ft, 3=ftt, 4=fd, 5=fdd, 6=fdt, 7=fddt, 8=fdtt, 9=fddtt.
    C(1:2, 1:2) = HelmTable % FreeEnergyDeparture(1, iat:iat+1, jat:jat+1)
    C(1:2, 3:4) = HelmTable % FreeEnergyDeparture(2, iat:iat+1, jat:jat+1)
    C(1:2, 5:6) = HelmTable % FreeEnergyDeparture(3, iat:iat+1, jat:jat+1)
    C(3:4, 1:2) = HelmTable % FreeEnergyDeparture(4, iat:iat+1, jat:jat+1)
    C(5:6, 1:2) = HelmTable % FreeEnergyDeparture(5, iat:iat+1, jat:jat+1)
    C(3:4, 3:4) = HelmTable % FreeEnergyDeparture(6, iat:iat+1, jat:jat+1)
    C(5:6, 3:4) = HelmTable % FreeEnergyDeparture(7, iat:iat+1, jat:jat+1)
    C(3:4, 5:6) = HelmTable % FreeEnergyDeparture(8, iat:iat+1, jat:jat+1)
    C(5:6, 5:6) = HelmTable % FreeEnergyDeparture(9, iat:iat+1, jat:jat+1)

    DO a = 1, 6
      c0(a) = C(a,1)*wt(1)  + C(a,2)*wt(2)  + C(a,3)*wt(3)  &
            + C(a,4)*wt(4)  + C(a,5)*wt(5)  + C(a,6)*wt(6)
      c1(a) = C(a,1)*dwt(1) + C(a,2)*dwt(2) + C(a,3)*dwt(3) &
            + C(a,4)*dwt(4) + C(a,5)*dwt(5) + C(a,6)*dwt(6)
    END DO

    free = wd(1)*c0(1)  + wd(2)*c0(2)  + wd(3)*c0(3)  + wd(4)*c0(4)  + wd(5)*c0(5)  + wd(6)*c0(6)
    df_d = dwd(1)*c0(1) + dwd(2)*c0(2) + dwd(3)*c0(3) + dwd(4)*c0(4) + dwd(5)*c0(5) + dwd(6)*c0(6)
    df_t = wd(1)*c1(1)  + wd(2)*c1(2)  + wd(3)*c1(3)  + wd(4)*c1(4)  + wd(5)*c1(5)  + wd(6)*c1(6)

    IF( ComputeSecondDerivatives )THEN
      dt2ij = HelmTable % dt2i(jat)
      dd2ii = HelmTable % dd2i(iat)

      ddwt(1) =  ddpsi0(xt)  * dt2ij
      ddwt(2) =  ddpsi0(mxt) * dt2ij
      ddwt(3) =  ddpsi1(xt)  * dtij
      ddwt(4) = -ddpsi1(mxt) * dtij
      ddwt(5) =  ddpsi2(xt)
      ddwt(6) =  ddpsi2(mxt)

      ddwd(1) =  ddpsi0(xd)  * dd2ii
      ddwd(2) =  ddpsi0(mxd) * dd2ii
      ddwd(3) =  ddpsi1(xd)  * ddii
      ddwd(4) = -ddpsi1(mxd) * ddii
      ddwd(5) =  ddpsi2(xd)
      ddwd(6) =  ddpsi2(mxd)

      DO a = 1, 6
        c2(a) = C(a,1)*ddwt(1) + C(a,2)*ddwt(2) + C(a,3)*ddwt(3) &
              + C(a,4)*ddwt(4) + C(a,5)*ddwt(5) + C(a,6)*ddwt(6)
      END DO

      df_tt = wd(1)*c2(1)   + wd(2)*c2(2)   + wd(3)*c2(3)   + wd(4)*c2(4)   + wd(5)*c2(5)   + wd(6)*c2(6)
      df_dt = dwd(1)*c1(1)  + dwd(2)*c1(2)  + dwd(3)*c1(3)  + dwd(4)*c1(4)  + dwd(5)*c1(5)  + dwd(6)*c1(6)
      df_dd = ddwd(1)*c0(1) + ddwd(2)*c0(2) + ddwd(3)*c0(3) + ddwd(4)*c0(4) + ddwd(5)*c0(5) + ddwd(6)*c0(6)
    ELSE
      df_tt = 0.0_dp
      df_dt = 0.0_dp
      df_dd = 0.0_dp
    END IF

  END SUBROUTINE EvaluateDepartureHermite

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
  ! Caller guarantees A0 > TINY(1.0_DP).
  SUBROUTINE EvaluateFermiPairFreeEnergy &
    ( HelmTable, Temperature, nNet, A0, LA1, LA2, P0, LP1, LP2, Potential )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN) :: HelmTable
    REAL(DP), INTENT(IN) :: Temperature, nNet, A0, LA1, LA2, P0, LP1, LP2
    TYPE(LeptonFreeEnergyType), INTENT(OUT) :: Potential
    REAL(DP) :: Series(3,nPairDensityTerms)
    REAL(DP) :: eta, eta2, ratio, value, slope, step, power, theta, etaT
    REAL(DP) :: pressure, pressureT, pressureTT, nT, LX, LXX, c, ct, ctt
    INTEGER :: j, iteration

    CALL InterpolatePairDensitySeries(HelmTable,Temperature,Series)
    ratio = nNet/A0
    eta = ASINH(ratio)
    DO iteration = 1, 12
      eta2 = eta*eta
      value = Series(1,nPairDensityTerms)
      slope = REAL(2*nPairDensityTerms-1,DP)*value
      DO j = nPairDensityTerms-1, 1, -1
        value = value*eta2+Series(1,j)
        slope = slope*eta2+REAL(2*j-1,DP)*Series(1,j)
      END DO
      value = value*eta
      step = (value-ratio)/slope
      eta = eta-step
      IF( ABS(step) <= 8.0_DP*EPSILON(eta)*MAX(ABS(eta),TINY(eta)) ) EXIT
    END DO
    theta = HelmTable%ThermalConstant*Temperature
    LX = Temperature*LA1
    LXX = Temperature*Temperature*LA2+LX
    pressure = P0
    pressureT = P0*LP1
    pressureTT = P0*(LP1*LP1+LP2)
    nT = 0.0_DP
    power = eta
    DO j = 1, nPairDensityTerms
      c = ergmev*theta*A0/REAL(2*j,DP)
      ct = c*((1.0_DP+LX)*Series(1,j)+Series(2,j))/Temperature
      ctt = c*((LX*LX+LX+LXX)*Series(1,j) &
                 +(1.0_DP+2.0_DP*LX)*Series(2,j)+Series(3,j))/(Temperature*Temperature)
      pressure = pressure+c*Series(1,j)*power*eta
      pressureT = pressureT+ct*power*eta
      pressureTT = pressureTT+ctt*power*eta
      nT = nT+(LX*Series(1,j)+Series(2,j))*power
      power = power*eta*eta
    END DO
    etaT = -nT/(Temperature*slope)
    Potential%F = nNet*ergmev*theta*eta-pressure
    Potential%FT = nNet*ergmev*HelmTable%ThermalConstant*eta-pressureT
    Potential%FTT = -pressureTT+ergmev*theta*A0*slope*etaT*etaT
    Potential%Fn = ergmev*theta*eta
    Potential%nFTn = nNet*ergmev*HelmTable%ThermalConstant*(eta+Temperature*etaT)
    Potential%nnFnn = ergmev*theta*nNet*(ratio/slope)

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
