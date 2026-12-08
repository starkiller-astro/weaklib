MODULE wlEosTemperatureSeparateInversionModule

  USE wlKindModule, ONLY: &
    dp
  USE wlInterpolationModule, ONLY: &
    LogInterpolateSingleVariable
  USE wlInterpolationUtilitiesModule, ONLY: &
    Index1D_Lin, &
    Index1D_Log
  USE wlLeptonEOSTableModule, ONLY: &
    HelmTableType
  USE wlLeptonPhotonGasEOS, ONLY: &
    GetPhotonLeptonGasEOS

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: InvertTemperatureWith_DEYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DEYpYl_NoGuess
  PUBLIC :: InvertTemperatureWith_DPYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DPYpYl_NoGuess
  PUBLIC :: InvertTemperatureWith_DSYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DSYpYl_NoGuess

  ! Thermodynamic component indices for separate baryon + photon/lepton inversion:
  ! 1 = E, 2 = P, 3 = S.
  INTEGER, PARAMETER :: iComponentE = 1
  INTEGER, PARAMETER :: iComponentP = 2
  INTEGER, PARAMETER :: iComponentS = 3

  ! Stages of the single-call-site bracket/bisection/scan state machine in
  ! InvertTemperatureSeparate.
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


  ! Unified separate baryon + lepton/photon temperature inversion with a single
  ! GetPhotonLeptonGasEOS call site. Preserves exact evaluation order, local
  ! pressure offset handling, and bracketing/bisection/scan semantics for
  ! E, P, and S with or without an initial guess.
  SUBROUTINE InvertTemperatureSeparate &
    ( ComponentIndex, UseGuess, D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, &
      Error, HelmTableElectrons, HelmTableMuons )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in)  :: ComponentIndex
    LOGICAL,  INTENT(in)  :: UseGuess
    REAL(dp), INTENT(in)  :: D     , X     , Ye, Ym
    REAL(dp), INTENT(in)  :: Ds(1:), Ts(1:), Yps(1:)
    REAL(dp), INTENT(in)  :: Xs(1:,1:,1:)
    REAL(dp), INTENT(in)  :: OS
    REAL(dp), INTENT(out) :: T
    REAL(dp), INTENT(in)  :: T_Guess
    INTEGER,  INTENT(out) :: Error
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    REAL(dp) :: Yp, LogD, OS_local
    INTEGER  :: iD, iT, iYp
    INTEGER  :: SizeDs, SizeTs, SizeYps
    INTEGER  :: d_c, d_i
    INTEGER  :: i_a, i_b, i_c, i, iEval, Stage
    REAL(dp) :: T_a, T_b, T_c, T_eval
    REAL(dp) :: X_a, X_b, X_c, X_eval, Xb_eval
    REAL(dp) :: f_a, f_b, f_c, f_eval
    REAL(dp) :: LogDs_i(2), Yps_i(2)
    REAL(dp) :: Xbs_eval(2,2)
    REAL(dp) :: P_LeptPhot, E_LeptPhot, S_LeptPhot, LeptPhot_eval
    LOGICAL  :: Done

    Yp = Ye + Ym

    T     = 0.0_dp
    Error = 0

    LogD = LOG10( D )

    SizeDs  = SIZE( Ds )
    SizeTs  = SIZE( Ts )
    SizeYps = SIZE( Yps )

    iD  = Index1D_Log( D,  Ds )
    iYp = Index1D_Lin( Yp, Yps )
    iD  = MIN( MAX( 1, iD  ), SizeDs  - 1 )
    iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

    IF( UseGuess )THEN
      iT = Index1D_Log( T_Guess, Ts )
      iT = MIN( MAX( 1, iT ), SizeTs - 1 )
    ELSE
      iT = 1
    END IF

    LogDs_i = LOG10( Ds(iD:iD+1) )
    Yps_i   = Yps(iYp:iYp+1)

    i_a = 1
    i_b = SizeTs
    i_c = 1
    i   = 1
    d_i = SizeTs
    T_a = 0.0_dp
    T_b = 0.0_dp
    T_c = 0.0_dp
    X_a = 0.0_dp
    X_b = 0.0_dp
    X_c = 0.0_dp
    f_a = 0.0_dp
    f_b = 0.0_dp
    f_c = 0.0_dp

    IF( UseGuess )THEN
      Stage = StageGuessLow
      iEval = iT
    ELSE
      Stage = StageBracketLow
      iEval = 1
    END IF

    Done = .FALSE.
    DO WHILE( .NOT. Done )

      T_eval = Ts(iEval)
      IF( ComponentIndex == iComponentP )THEN
        OS_local = MINVAL( Xs(iD:iD+1,iEval,iYp:iYp+1) )
        IF( OS_local < 0.0_dp )THEN
          OS_local = -1.1_dp * OS_local
        ELSE
          OS_local = 0.0_dp
        END IF
        Xbs_eval = LOG10( Xs(iD:iD+1,iEval,iYp:iYp+1) + OS_local )
        CALL LogInterpolateSingleVariable &
               ( LogD, Yp, LogDs_i, Yps_i, OS_local, Xbs_eval, Xb_eval )
      ELSE
        Xbs_eval = Xs(iD:iD+1,iEval,iYp:iYp+1)
        CALL LogInterpolateSingleVariable &
               ( LogD, Yp, LogDs_i, Yps_i, OS, Xbs_eval, Xb_eval )
      END IF

      CALL GetPhotonLeptonGasEOS( &
        D, T_eval, Ye, Ym, &
        HelmTableElectrons, HelmTableMuons, &
        P_LeptPhot, E_LeptPhot, S_LeptPhot )

      IF( ComponentIndex == iComponentE )THEN
        LeptPhot_eval = E_LeptPhot
      ELSE IF( ComponentIndex == iComponentP )THEN
        LeptPhot_eval = P_LeptPhot
      ELSE
        LeptPhot_eval = S_LeptPhot
      END IF

      X_eval = Xb_eval + LeptPhot_eval
      f_eval = X - X_eval

      SELECT CASE( Stage )

      CASE( StageGuessLow )
        i_a   = iEval
        T_a   = T_eval
        X_a   = X_eval
        f_a   = f_eval
        Stage = StageGuessHigh
        iEval = i_a + 1

      CASE( StageGuessHigh )
        i_b = iEval
        T_b = T_eval
        X_b = X_eval
        f_b = f_eval
        IF( f_a * f_b <= 0.0_dp )THEN
          Done = .TRUE.
        ELSE
          Stage = StageBracketLow
          iEval = 1
        END IF

      CASE( StageBracketLow )
        i_a   = iEval
        T_a   = T_eval
        X_a   = X_eval
        f_a   = f_eval
        Stage = StageBracketHigh
        iEval = SizeTs

      CASE( StageBracketHigh )
        i_b = iEval
        T_b = T_eval
        X_b = X_eval
        f_b = f_eval
        IF( f_a * f_b <= 0.0_dp )THEN
          IF( i_b > i_a + 1 )THEN
            IF( UseGuess )THEN
              i_c = MIN( MAX( i_a + 1, iT ), i_b - 1 )
            ELSE
              i_c = MAX( i_a + 1, ( i_a + i_b ) / 2 )
            END IF
            Stage = StageBisect
            iEval = i_c
          ELSE
            Done = .TRUE.
          END IF
        ELSE
          IF( UseGuess )THEN
            d_i = SizeTs
            i_c = MIN( MAX( 1, iT ), SizeTs - 1 )
            T_c = T_a
            X_c = X_a
            i   = 2
            IF( i <= SizeTs - 1 )THEN
              Stage = StageScan
              iEval = i
            ELSE
              Error = 13
              Done  = .TRUE.
            END IF
          ELSE
            i = SizeTs - 1
            IF( i >= 2 )THEN
              Stage = StageScan
              iEval = i
            ELSE
              IF( f_a * f_b > 0.0_dp ) Error = 13
              Done = .TRUE.
            END IF
          END IF
        END IF

      CASE( StageBisect )
        IF( f_a * f_eval <= 0.0_dp )THEN
          i_b = i_c
          T_b = T_eval
          X_b = X_eval
          f_b = f_eval
        ELSE
          i_a = i_c
          T_a = T_eval
          X_a = X_eval
          f_a = f_eval
        END IF

        IF( i_b > i_a + 1 )THEN
          i_c   = MAX( i_a + 1, ( i_a + i_b ) / 2 )
          iEval = i_c
        ELSE
          Done = .TRUE.
        END IF

      CASE( StageScan )
        IF( UseGuess )THEN
          f_c = X - X_c
          f_b = f_eval
          d_c = ABS( i - i_c )
          IF( f_c * f_b <= 0.0_dp .AND. d_c < d_i )THEN
            d_i = d_c
            i_a = i - 1
            T_a = T_c
            X_a = X_c
            i_b = i
            T_b = T_eval
            X_b = X_eval
          ELSE
            T_c = T_eval
            X_c = X_eval
          END IF
          i = i + 1
          IF( i <= SizeTs - 1 )THEN
            iEval = i
          ELSE
            IF( d_i >= SizeTs ) Error = 13
            Done = .TRUE.
          END IF
        ELSE
          f_a = f_eval
          f_b = X - X_b
          IF( f_a * f_b <= 0.0_dp )THEN
            i_a  = i
            T_a  = T_eval
            X_a  = X_eval
            Done = .TRUE.
          ELSE
            i_b = i
            T_b = T_eval
            X_b = X_eval
            i   = i - 1
            IF( i >= 2 )THEN
              iEval = i
            ELSE
              f_a = X - X_a
              f_b = X - X_b
              IF( f_a * f_b > 0.0_dp ) Error = 13
              Done = .TRUE.
            END IF
          END IF
        END IF

      END SELECT

    END DO

    IF( Error /= 0 )THEN
      T = 0.0_dp
    ELSE
      T = InverseLogInterp( T_a, T_b, X_a, X_b, X, OS )
    END IF

  END SUBROUTINE InvertTemperatureSeparate


  SUBROUTINE InvertTemperatureWith_DEYpYl_Guess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, Error, HelmTableElectrons, HelmTableMuons )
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
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    CALL InvertTemperatureSeparate &
           ( iComponentE, .TRUE., D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DEYpYl_Guess


  SUBROUTINE InvertTemperatureWith_DEYpYl_NoGuess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, Error, HelmTableElectrons, HelmTableMuons )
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
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    CALL InvertTemperatureSeparate &
           ( iComponentE, .FALSE., D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, 0.0_dp, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DEYpYl_NoGuess


  SUBROUTINE InvertTemperatureWith_DPYpYl_Guess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, Error, HelmTableElectrons, HelmTableMuons )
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
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    CALL InvertTemperatureSeparate &
           ( iComponentP, .TRUE., D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DPYpYl_Guess


  SUBROUTINE InvertTemperatureWith_DPYpYl_NoGuess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, Error, HelmTableElectrons, HelmTableMuons )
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
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    CALL InvertTemperatureSeparate &
           ( iComponentP, .FALSE., D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, 0.0_dp, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DPYpYl_NoGuess


  SUBROUTINE InvertTemperatureWith_DSYpYl_Guess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, Error, HelmTableElectrons, HelmTableMuons )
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
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    CALL InvertTemperatureSeparate &
           ( iComponentS, .TRUE., D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, T_Guess, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DSYpYl_Guess


  SUBROUTINE InvertTemperatureWith_DSYpYl_NoGuess &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, Error, HelmTableElectrons, HelmTableMuons )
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
    TYPE(HelmTableType), INTENT(IN) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(IN) :: HelmTableMuons

    CALL InvertTemperatureSeparate &
           ( iComponentS, .FALSE., D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, 0.0_dp, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DSYpYl_NoGuess

END MODULE wlEosTemperatureSeparateInversionModule
