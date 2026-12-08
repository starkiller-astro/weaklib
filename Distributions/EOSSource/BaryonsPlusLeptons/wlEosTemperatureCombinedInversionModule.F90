MODULE wlEosTemperatureCombinedInversionModule

  USE wlKindModule, ONLY: &
    dp
  USE wlEosConstantsModule, ONLY: &
    asol, kmev, ergmev, rmu
  USE wlInterpolationUtilitiesModule, ONLY: &
    Index1D_Lin, &
    Index1D_Log
  USE wlLeptonEOSTableModule, ONLY: &
    HelmTableType
  USE wlLeptonPhotonGasEOS, ONLY: &
    EvaluateLeptonGasPES

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: InvertTemperatureWith_DEYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DEYpYl_NoGuess
  PUBLIC :: InvertTemperatureWith_DPYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DPYpYl_NoGuess
  PUBLIC :: InvertTemperatureWith_DSYpYl_Guess
  PUBLIC :: InvertTemperatureWith_DSYpYl_NoGuess

  ! Thermodynamic component selector for InvertTemperatureCombined:
  ! 1 = E (log baryon table), 2 = P (linear baryon table), 3 = S (log baryon table).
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
  ! GetPhotonLeptonGasEOS corner-evaluation loop. Preserves exact evaluation order
  ! for E (iVar=iPlaneE, log baryon table), P (iVar=iPlaneP, linear baryon
  ! table), and S (iVar=iPlaneS, log baryon table), with or without T_Guess.
  SUBROUTINE InvertTemperatureCombined &
    ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, UseGuess, T_Guess, iVar, &
      Error, HelmTableElectrons, HelmTableMuons )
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

    REAL(dp) :: Yp, Ye_over_Yp, Ym_over_Yp
    INTEGER  :: iD, iT, iYp, iD_l, iY_l
    INTEGER  :: SizeDs, SizeTs, SizeYps
    INTEGER  :: d_c, d_i
    INTEGER  :: i_a, i_b, i_c, iEval, Stage
    REAL(dp) :: T_a, T_b, T_c, T_eval
    REAL(dp) :: X_a, X_b, X_c, X_eval
    REAL(dp) :: f_a, f_b, f_c, f_eval
    REAL(dp) :: LogD, D_node, prad, erad, srad
    REAL(dp) :: P_el, E_el, S_el, P_mu, E_mu, S_mu, P_lp, E_lp, S_lp
    REAL(dp) :: dD_loc, dYp_loc, p00, p01
    REAL(dp) :: LogDs_i(2), Yps_i(2), YeNodes(2), YmNodes(2)
    REAL(dp) :: Xs_eval(2,2)
    LOGICAL  :: IsLinearBaryon, ZeroMuon

    Yp = Ye + Ym
    Ye_over_Yp = Ye / Yp
    Ym_over_Yp = Ym / Yp

    T = 0.0_dp
    Error = 0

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
    dD_loc  = ( LogD - LogDs_i(1) ) / ( LogDs_i(2) - LogDs_i(1) )
    dYp_loc = ( Yp   - Yps_i(1)   ) / ( Yps_i(2)   - Yps_i(1)   )

    IsLinearBaryon = ( iVar == iPlaneP )
    ZeroMuon       = ( Ym == 0.0_dp )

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
      prad   = asol / 3.0_dp * T_eval * T_eval * T_eval * T_eval
      DO iD_l = 1, 2
        D_node = Ds(iD+iD_l-1)
        erad   = 3.0_dp * prad / D_node
        srad   = ( prad / D_node + erad ) / T_eval / ( kmev * ergmev / rmu )
        IF( ZeroMuon )THEN
          CALL EvaluateLeptonGasPES( HelmTableMuons, T_eval, D_node, 0.0_dp, P_mu, E_mu, S_mu )
        END IF
        DO iY_l = 1, 2
          CALL EvaluateLeptonGasPES( HelmTableElectrons, T_eval, D_node, YeNodes(iY_l), P_el, E_el, S_el )
          IF( .NOT. ZeroMuon )THEN
            CALL EvaluateLeptonGasPES( HelmTableMuons, T_eval, D_node, YmNodes(iY_l), P_mu, E_mu, S_mu )
          END IF
          IF( IsLinearBaryon )THEN
            P_lp = ( prad + P_el ) + P_mu
            Xs_eval(iD_l, iY_l) = LOG10( ( ( Xs(iD+iD_l-1, iEval, iYp+iY_l-1) - OS ) + P_lp ) + OS )
          ELSE IF( iVar == iPlaneE )THEN
            E_lp = ( erad + E_el ) + E_mu
            Xs_eval(iD_l, iY_l) = LOG10( ( ( 10.0_dp**Xs(iD+iD_l-1, iEval, iYp+iY_l-1) - OS ) + E_lp ) + OS )
          ELSE
            S_lp = ( srad + S_el ) + S_mu
            Xs_eval(iD_l, iY_l) = LOG10( ( ( 10.0_dp**Xs(iD+iD_l-1, iEval, iYp+iY_l-1) - OS ) + S_lp ) + OS )
          END IF
        END DO
      END DO

      ! Exact symmetric 2D log-linear interpolation matching LogInterpolateSingleVariable_2D_Custom_Point
      ! using precomputed loop-invariant cell fractions (dD_loc, dYp_loc).
      IF( dD_loc <= 0.5_dp )THEN
        p00 = Xs_eval(1,1) + dD_loc * ( Xs_eval(2,1) - Xs_eval(1,1) )
        p01 = Xs_eval(1,2) + dD_loc * ( Xs_eval(2,2) - Xs_eval(1,2) )
      ELSE
        p00 = Xs_eval(2,1) + ( 1.0_dp - dD_loc ) * ( Xs_eval(1,1) - Xs_eval(2,1) )
        p01 = Xs_eval(2,2) + ( 1.0_dp - dD_loc ) * ( Xs_eval(1,2) - Xs_eval(2,2) )
      END IF
      IF( dYp_loc <= 0.5_dp )THEN
        p00 = p00 + dYp_loc * ( p01 - p00 )
      ELSE
        p00 = p01 + ( 1.0_dp - dYp_loc ) * ( p00 - p01 )
      END IF
      X_eval = 10.0_dp ** p00 - OS

      f_eval = X - X_eval

      SELECT CASE ( Stage )

      CASE ( StageGuessLow )
        i_a     = iEval
        T_a     = T_eval
        X_a     = X_eval
        f_a     = f_eval
        Stage   = StageGuessHigh
        iEval   = i_a + 1

      CASE ( StageGuessHigh )
        i_b     = iEval
        T_b     = T_eval
        X_b     = X_eval
        f_b     = f_eval
        IF( f_a * f_b <= 0.0_dp ) EXIT
        Stage = StageBracketLow
        iEval = 1

      CASE ( StageBracketLow )
        i_a     = iEval
        T_a     = T_eval
        X_a     = X_eval
        f_a     = f_eval
        Stage   = StageBracketHigh
        iEval   = SizeTs

      CASE ( StageBracketHigh )
        i_b     = iEval
        T_b     = T_eval
        X_b     = X_eval
        f_b     = f_eval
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
        ELSE
          i_a     = iEval
          T_a     = T_eval
          X_a     = X_eval
          f_a     = f_eval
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
            i_b     = iEval
            T_b     = T_eval
            X_b     = X_eval
          ELSE
            T_c     = T_eval
            X_c     = X_eval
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
            EXIT
          ELSE
            i_b     = iEval
            T_b     = T_eval
            X_b     = X_eval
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
    END IF

  END SUBROUTINE InvertTemperatureCombined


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
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .TRUE., T_Guess, iPlaneE, &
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
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .FALSE., 0.0_dp, iPlaneE, &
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
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .TRUE., T_Guess, iPlaneP, &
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
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .FALSE., 0.0_dp, iPlaneP, &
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
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .TRUE., T_Guess, iPlaneS, &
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
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons
    TYPE(HelmTableType), INTENT(in) :: HelmTableMuons

    CALL InvertTemperatureCombined &
           ( D, X, Ye, Ym, Ds, Ts, Yps, Xs, OS, T, .FALSE., 0.0_dp, iPlaneS, &
             Error, HelmTableElectrons, HelmTableMuons )
  END SUBROUTINE InvertTemperatureWith_DSYpYl_NoGuess

END MODULE wlEosTemperatureCombinedInversionModule
