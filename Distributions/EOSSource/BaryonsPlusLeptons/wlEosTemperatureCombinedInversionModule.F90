MODULE wlEosTemperatureCombinedInversionModule

  USE wlKindModule, ONLY: &
    dp
  USE wlInterpolationModule, ONLY: &
    LogInterpolateSingleVariable
  USE wlInterpolationUtilitiesModule, ONLY: &
    Index1D_Lin, &
    Index1D_Log
  USE wlLeptonEOSTableModule, ONLY: &
    HelmTableType
  USE wlEOSComponentsThermodynamicsModule, ONLY: &
    EvaluatePhotonLeptonEOSPlane, StoreCombinedEOSPlanes, CombinedEOSPlaneCacheType

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: InvertTemperatureWith_DEYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DEYpYl_NoGuess
  PUBLIC :: InvertTemperatureWith_DPYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DPYpYl_NoGuess
  PUBLIC :: InvertTemperatureWith_DSYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DSYpYl_NoGuess

  ! Thermodynamic component indices in Plane(1:2, 1:2, 1:3) returned by
  ! EvaluatePhotonLeptonEOSPlane: 1 = E, 2 = P, 3 = S.
  INTEGER, PARAMETER :: iPlaneE = 1
  INTEGER, PARAMETER :: iPlaneP = 2
  INTEGER, PARAMETER :: iPlaneS = 3

  ! Stages of the single-call-site bracket/bisection/scan state machine in
  ! InvertTemperatureCombined.
  INTEGER, PARAMETER :: StageGuessLow    = 1
  INTEGER, PARAMETER :: StageGuessHigh   = 2
  INTEGER, PARAMETER :: StageBracketLow  = 3
  INTEGER, PARAMETER :: StageBracketHigh = 4
  INTEGER, PARAMETER :: StageBisect      = 5
  INTEGER, PARAMETER :: StageScan        = 6

CONTAINS

  REAL(dp) FUNCTION InverseLogInterp( x_a, x_b, y_a, y_b, y, OS )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(dp), INTENT(in) :: x_a, x_b, y_a, y_b, y, OS

    InverseLogInterp &
      = 10.0_dp**( LOG10( x_a ) + LOG10( x_b/x_a ) &
                 * LOG10( (y+OS)/(y_a+OS) ) / LOG10( (y_b+OS)/(y_a+OS) ) )

    RETURN
  END FUNCTION InverseLogInterp


  ! Unified combined baryon+lepton+photon temperature inversion with a single
  ! EvaluatePhotonLeptonEOSPlane call site. Preserves exact evaluation order
  ! for E (iVar=iPlaneE, log baryon table), P (iVar=iPlaneP, linear baryon
  ! table), and S (iVar=iPlaneS, log baryon table), with or without T_Guess.
  SUBROUTINE InvertTemperatureCombined &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, UseGuess, T_Guess, iVar, &
      Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    LOGICAL,  INTENT(in)  :: UseGuess
    REAL(dp), INTENT(in)  :: T_Guess
    INTEGER,  INTENT(in)  :: iVar
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    REAL(dp) :: Yp, Ye_over_Yp, Ym_over_Yp
    INTEGER  :: iD, iT, iYp
    INTEGER  :: SizeDs, SizeTs, SizeYps
    INTEGER  :: d_c, d_i
    INTEGER  :: i_a, i_b, i_c, iEval, Stage
    REAL(dp) :: T_a, T_b, T_c, T_eval
    REAL(dp) :: X_a, X_b, X_c, X_eval
    REAL(dp) :: f_a, f_b, f_c, f_eval
    REAL(dp) :: LogD
    REAL(dp) :: LogDs_i(2), Yps_i(2), YeNodes(2), YmNodes(2)
    REAL(dp) :: Xs_eval(2,2)
    REAL(dp) :: Plane_a(2,2,3), Plane_b(2,2,3), Plane_c(2,2,3), Plane_eval(2,2,3)
    LOGICAL  :: IsLinearBaryon, SavePlaneCache

    Yp = Ye + Ym
    Ye_over_Yp = Ye / Yp
    Ym_over_Yp = Ym / Yp

    T = 0.0_dp
    Error = 0
    SavePlaneCache = PRESENT(PlaneCache_Option)
    IF( SavePlaneCache ) PlaneCache_Option%Valid = .FALSE.

    LogD = LOG10( D )

    SizeDs  = SIZE( Ds )
    SizeTs  = SIZE( Ts )
    SizeYps = SIZE( Yps )

    iD  = Index1D_Log( D , Ds  )
    iYp = Index1D_Lin( Yp, Yps )
    iD  = MIN( MAX( 1, iD  ), SizeDs  - 1 )
    iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

    LogDs_i = LOG10( Ds(iD:iD+1) )
    Yps_i   = Yps(iYp:iYp+1)
    YeNodes = Yps_i * Ye_over_Yp
    YmNodes = Yps_i * Ym_over_Yp

    IsLinearBaryon = ( iVar == iPlaneP )

    i_a = 1
    i_b = SizeTs
    i_c = 1
    d_i = SizeTs
    T_a = 0.0_dp; T_b = 0.0_dp; T_c = 0.0_dp
    X_a = 0.0_dp; X_b = 0.0_dp; X_c = 0.0_dp
    f_a = 0.0_dp; f_b = 0.0_dp; f_c = 0.0_dp

    IF( UseGuess )THEN
      iT    = Index1D_Log( T_Guess, Ts )
      iT    = MIN( MAX( 1, iT ), SizeTs - 1 )
      Stage = StageGuessLow
      iEval = iT
    ELSE
      iT    = 1
      Stage = StageBracketLow
      iEval = 1
    END IF

    DO
      T_eval = Ts(iEval)
      IF( IsLinearBaryon )THEN
        Xs_eval = Xs(iD:iD+1, iEval, iYp:iYp+1) - OS
      ELSE
        Xs_eval = 10.0_dp**Xs(iD:iD+1, iEval, iYp:iYp+1) - OS
      END IF

      CALL EvaluatePhotonLeptonEOSPlane &
             ( Ds(iD:iD+1), T_eval, YeNodes, YmNodes, &
               HelmTableElectrons, HelmTableMuons, Plane_eval )
      Xs_eval = Xs_eval + Plane_eval(:,:,iVar)
      Xs_eval = LOG10( Xs_eval + OS )

      CALL LogInterpolateSingleVariable &
             ( LogD, Yp, LogDs_i, Yps_i, OS, Xs_eval, X_eval )

      f_eval = X - X_eval

      SELECT CASE ( Stage )

      CASE ( StageGuessLow )
        i_a     = iEval
        T_a     = T_eval
        X_a     = X_eval
        f_a     = f_eval
        IF( SavePlaneCache ) Plane_a = Plane_eval
        Stage   = StageGuessHigh
        iEval   = i_a + 1

      CASE ( StageGuessHigh )
        i_b     = iEval
        T_b     = T_eval
        X_b     = X_eval
        f_b     = f_eval
        IF( SavePlaneCache ) Plane_b = Plane_eval
        IF( f_a * f_b <= 0.0_dp ) EXIT
        Stage = StageBracketLow
        iEval = 1

      CASE ( StageBracketLow )
        i_a     = iEval
        T_a     = T_eval
        X_a     = X_eval
        f_a     = f_eval
        IF( SavePlaneCache ) Plane_a = Plane_eval
        Stage   = StageBracketHigh
        iEval   = SizeTs

      CASE ( StageBracketHigh )
        i_b     = iEval
        T_b     = T_eval
        X_b     = X_eval
        f_b     = f_eval
        IF( SavePlaneCache ) Plane_b = Plane_eval
        IF( f_a * f_b <= 0.0_dp )THEN
          IF( i_b <= i_a + 1 ) EXIT
          IF( UseGuess )THEN
            i_c = MIN( MAX( i_a + 1, iT ), i_b - 1 )
          ELSE
            i_c = MAX( i_a + 1, ( i_a + i_b ) / 2 )
          END IF
          Stage = StageBisect
          iEval = i_c
        ELSE
          IF( UseGuess )THEN
            ! Pick root nearest initial guess.
            d_i     = SizeTs
            i_c     = MIN( MAX( 1, iT ), SizeTs - 1 )
            T_c     = T_a
            X_c     = X_a
            IF( SavePlaneCache ) Plane_c = Plane_a
            IF( SizeTs - 1 < 2 )THEN
              Error = 13
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
              WRITE(*,*) X, X_a, X_b, i_a, i_b
#endif
              EXIT
            END IF
            Stage = StageScan
            iEval = 2
          ELSE
            ! Pick highest temperature root.
            IF( SizeTs - 1 < 2 )THEN
              f_a = X - X_a
              f_b = X - X_b
              IF( f_a * f_b > 0.0_dp ) Error = 13
              EXIT
            END IF
            Stage = StageScan
            iEval = SizeTs - 1
          END IF
        END IF

      CASE ( StageBisect )
        IF( f_a * f_eval <= 0.0_dp )THEN
          i_b     = iEval
          T_b     = T_eval
          X_b     = X_eval
          f_b     = f_eval
          IF( SavePlaneCache ) Plane_b = Plane_eval
        ELSE
          i_a     = iEval
          T_a     = T_eval
          X_a     = X_eval
          f_a     = f_eval
          IF( SavePlaneCache ) Plane_a = Plane_eval
        END IF
        IF( i_b <= i_a + 1 ) EXIT
        i_c   = MAX( i_a + 1, ( i_a + i_b ) / 2 )
        iEval = i_c

      CASE ( StageScan )
        IF( UseGuess )THEN
          f_c = X - X_c
          f_b = f_eval
          d_c = ABS( iEval - i_c )
          IF( f_c * f_b <= 0.0_dp .AND. d_c < d_i )THEN
            d_i     = d_c
            i_a     = iEval - 1
            T_a     = T_c
            X_a     = X_c
            IF( SavePlaneCache ) Plane_a = Plane_c
            i_b     = iEval
            T_b     = T_eval
            X_b     = X_eval
            IF( SavePlaneCache ) Plane_b = Plane_eval
          ELSE
            T_c     = T_eval
            X_c     = X_eval
            IF( SavePlaneCache ) Plane_c = Plane_eval
          END IF
          IF( iEval >= SizeTs - 1 )THEN
            IF( d_i >= SizeTs )THEN
              Error = 13
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
              WRITE(*,*) X, X_a, X_b, i_a, i_b
#endif
            END IF
            EXIT
          END IF
          iEval = iEval + 1
        ELSE
          f_a = f_eval
          f_b = X - X_b
          IF( f_a * f_b <= 0.0_dp )THEN
            i_a     = iEval
            T_a     = T_eval
            X_a     = X_eval
            IF( SavePlaneCache ) Plane_a = Plane_eval
            EXIT
          ELSE
            i_b     = iEval
            T_b     = T_eval
            X_b     = X_eval
            IF( SavePlaneCache ) Plane_b = Plane_eval
          END IF
          IF( iEval <= 2 )THEN
            f_a = X - X_a
            f_b = X - X_b
            IF( f_a * f_b > 0.0_dp ) Error = 13
            EXIT
          END IF
          iEval = iEval - 1
        END IF

      END SELECT
    END DO

    IF( Error /= 0 )THEN
      T = 0.0_dp
    ELSE
      T = InverseLogInterp( T_a, T_b, X_a, X_b, X, OS )
      IF( PRESENT(PlaneCache_Option) ) &
        CALL StoreCombinedEOSPlanes &
               ( D, Ye, Ym, Ds, Ts, Yps, iD, i_a, i_b, iYp, Plane_a, Plane_b, PlaneCache_Option )
    END IF

  END SUBROUTINE InvertTemperatureCombined


  SUBROUTINE InvertTemperatureWith_DEYpYl_Guess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, Error, HelmTableElectrons, HelmTableMuons, &
      PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    REAL(dp), INTENT(in)  :: T_Guess
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .TRUE., T_Guess, iPlaneE, &
             Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
  END SUBROUTINE InvertTemperatureWith_DEYpYl_Guess


  SUBROUTINE InvertTemperatureWith_DEYpYl_NoGuess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, Error, HelmTableElectrons, HelmTableMuons, &
      PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .FALSE., 0.0_dp, iPlaneE, &
             Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
  END SUBROUTINE InvertTemperatureWith_DEYpYl_NoGuess


  SUBROUTINE InvertTemperatureWith_DPYpYl_Guess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, Error, HelmTableElectrons, HelmTableMuons, &
      PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    REAL(dp), INTENT(in)  :: T_Guess
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .TRUE., T_Guess, iPlaneP, &
             Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
  END SUBROUTINE InvertTemperatureWith_DPYpYl_Guess


  SUBROUTINE InvertTemperatureWith_DPYpYl_NoGuess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, Error, HelmTableElectrons, HelmTableMuons, &
      PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .FALSE., 0.0_dp, iPlaneP, &
             Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
  END SUBROUTINE InvertTemperatureWith_DPYpYl_NoGuess


  SUBROUTINE InvertTemperatureWith_DSYpYl_Guess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, Error, HelmTableElectrons, HelmTableMuons, &
      PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    REAL(dp), INTENT(in)  :: T_Guess
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .TRUE., T_Guess, iPlaneS, &
             Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
  END SUBROUTINE InvertTemperatureWith_DSYpYl_Guess


  SUBROUTINE InvertTemperatureWith_DSYpYl_NoGuess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, Error, HelmTableElectrons, HelmTableMuons, &
      PlaneCache_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons
    TYPE(CombinedEOSPlaneCacheType), INTENT(out), OPTIONAL :: PlaneCache_Option

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .FALSE., 0.0_dp, iPlaneS, &
             Error, HelmTableElectrons, HelmTableMuons, PlaneCache_Option )
  END SUBROUTINE InvertTemperatureWith_DSYpYl_NoGuess

END MODULE wlEosTemperatureCombinedInversionModule
