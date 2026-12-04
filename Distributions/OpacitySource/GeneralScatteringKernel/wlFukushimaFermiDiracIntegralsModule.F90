MODULE wlFukushimaFermiDiracIntegralsModule

  USE wlKindModule, ONLY: DP


  IMPLICIT NONE
  PRIVATE

  PUBLIC :: F0z_Fukushima, F1z_Fukushima, F2z_Fukushima
  PUBLIC :: F012z_Fukushima, F01z_Fukushima, F012z_Pair_Fukushima
  PUBLIC :: F012z_Row_Fukushima, F012z_Pair_Row_Fukushima

  REAL(DP), PARAMETER :: EXP_TWO_FD      = 7.38905609893065023_DP
  REAL(DP), PARAMETER :: PI_SQ_OVER_6_FD = 1.64493406684822644_DP
  REAL(DP), PARAMETER :: PI_SQ_OVER_3_FD = 3.28986813369645287_DP
  REAL(DP), PARAMETER :: ONE_THIRD_FD    = 1.0_DP / 3.0_DP
  ! For y <= -38, exp(y) < 3.2e-17 so the O(exp(y)) correction to F_k(y) is
  ! below 0.5 ULP in IEEE DP. For y < -745, exp(y) underflows to 0.0_DP.
  ! For y >= 46, exp(-y) < 1.06e-20 so even after dividing by xi >= 1e-3 the
  ! omitted non-degenerate reflection F_k(-y) is below IEEE DP roundoff.
  REAL(DP), PARAMETER :: FD_UnderflowCut  = -745.0_DP
  REAL(DP), PARAMETER :: FD_BoltzmannCut  = -38.0_DP
  REAL(DP), PARAMETER :: FD_DegenerateCut =  46.0_DP

  REAL(DP), PARAMETER :: F0LowNumerator(5) = [ &
    22696.212613236665_DP, 5222.066792356513_DP, 357.62332642535455_DP, &
    6.916779287994814_DP, 0.002000960648278158_DP]
  REAL(DP), PARAMETER :: F0MiddleNumerator(9) = [ &
    159.601717762461_DP, 23.71939423382787_DP, 0.37778326873061435_DP, &
    10.518167770957751_DP, 3.781813261422716_DP, -0.4419986766149336_DP, &
    -0.45007295911392825_DP, -0.07347987770567235_DP, 0.0009154545700098942_DP]
  REAL(DP), PARAMETER :: F0LowDenominator(5) = [ &
    45392.42522647333_DP, 14539.59806792738_DP, 1611.3647669310967_DP, &
    71.0721785627268_DP, 1.0_DP]
  REAL(DP), PARAMETER :: F0MiddleDenominator(8) = [ &
    284.2603212774597_DP, 315.2592651624449_DP, 310.2713981221035_DP, &
    206.21640678892183_DP, 96.77898293084927_DP, 35.45659148908117_DP, &
    8.176231544273897_DP, 1.0_DP]
  REAL(DP), PARAMETER :: F1LowNumerator(5) = [ &
    22189.107080794507_DP, 4915.927009087468_DP, 322.90138616888134_DP, &
    5.989744296580454_DP, 0.003976411737743751_DP]
  REAL(DP), PARAMETER :: F1MiddleNumerator(9) = [ &
    145.4881671823301_DP, 251.39282447157692_DP, 56.653714191278304_DP, &
    17.99189853635097_DP, 20.13691155580998_DP, 7.096593902285561_DP, &
    0.19970118019791264_DP, -0.40317313292588625_DP, -0.07929667014982227_DP]
  REAL(DP), PARAMETER :: F1LowDenominator(5) = [ &
    88756.42832317803_DP, 25002.319754655382_DP, 2389.0627723730663_DP, &
    88.37621455369276_DP, 1.0_DP]
  REAL(DP), PARAMETER :: F1MiddleDenominator(9) = [ &
    606.075770771604_DP, 374.1806357435014_DP, 252.1367051536344_DP, &
    27.2746245830016_DP, -61.57766112137513_DP, -53.72117554363975_DP, &
    -25.67845487869295_DP, -7.199581952015472_DP, -1.0_DP]
  REAL(DP), PARAMETER :: F2LowNumerator(4) = [ &
    1914.0674818493574_DP, 273.0857567009814_DP, 8.58616102178501_DP, &
    0.01618902437637414_DP]
  REAL(DP), PARAMETER :: F2MiddleNumerator(9) = [ &
    2711.4967825912886_DP, 1299.8546091488415_DP, 222.60613419789505_DP, &
    172.88185521558293_DP, 112.95103804068205_DP, 24.037648212889863_DP, &
    -2.683935493338787_DP, -2.1407742141171995_DP, -0.32618829977139724_DP]
  REAL(DP), PARAMETER :: F2LowDenominator(4) = [ &
    7656.269927397446_DP, 1399.3544221090663_DP, 72.9291529154754_DP, &
    1.0_DP]
  REAL(DP), PARAMETER :: F2MiddleDenominator(9) = [ &
    2517.172665991705_DP, 3038.7689794575776_DP, 2541.782351237263_DP, &
    1428.0589853413435_DP, 531.6237803599613_DP, 122.54595216479181_DP, &
    8.39576865511505_DP, -3.914270209691908_DP, -1.0_DP]

CONTAINS


  PURE FUNCTION HornerPolynomial( Argument, Coefficients ) RESULT( Value )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Argument, Coefficients(:)
    REAL(DP) :: Value
    INTEGER :: iCoefficient
    Value = Coefficients(SIZE(Coefficients))
    DO iCoefficient = SIZE(Coefficients)-1, 1, -1
      Value = Coefficients(iCoefficient)+Argument*Value
    END DO
  END FUNCTION HornerPolynomial



  PURE ELEMENTAL FUNCTION F0z_Fukushima(y) RESULT(fd)
    USE wlKindModule, ONLY: DP
    IMPLICIT NONE

#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    !=============================================================================
    ! Computes the Fermi-Dirac integral of order k=0 (F_0) using a minimax
    ! rational approximation.
    !
    ! Reference: Fukushima, T. (2014, App. Math. Comp.)
    !=============================================================================

    REAL(DP), INTENT(IN) :: y
    REAL(DP)             :: fd

    REAL(DP) :: x, ex, t, s
    REAL(DP) :: num, den

    ! 7.389056... is exactly exp(2.0)
    REAL(DP), PARAMETER :: EXP_TWO = 7.38905609893065023_DP

    x = -ABS(y)

    IF (x < -2.0_DP) THEN
      ! =======================================================================
      ! Regime 1: Strongly to moderately non-degenerate (x < -2)
      ! =======================================================================
      ex = EXP(x)
      t  = ex * EXP_TWO

      ! Evaluate numerator polynomial using Horner's method
      num = HornerPolynomial(t,F0LowNumerator)

      ! Evaluate denominator polynomial using Horner's method
      den = HornerPolynomial(t,F0LowDenominator)

      fd = ex * (1.0_DP - ex * (num / den))

    ELSE
      ! =======================================================================
      ! Regime 2: Transition / moderately degenerate (-2 <= x <= 0)
      ! =======================================================================
      s = -0.5_DP * x
      t = 1.0_DP - s

      ! Evaluate numerator polynomial
      num = HornerPolynomial(t,F0MiddleNumerator)

      ! Evaluate denominator polynomial
      den = HornerPolynomial(s,F0MiddleDenominator)

      fd = num / den
    END IF

    ! =========================================================================
    ! Regime 3: Strongly degenerate mapping (y > 0)
    ! Invokes the analytical inversion: F_0(y) = y + F_0(-y)
    ! =========================================================================
    IF (y > 0.0_DP) THEN
      fd = fd + y
    END IF

  END FUNCTION F0z_Fukushima

  PURE ELEMENTAL FUNCTION F1z_Fukushima(y) RESULT(fd)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    !=============================================================================
    ! Computes the Fermi-Dirac integral of order k=1 using a minimax rational
    ! approximation.
    !
    ! Reference: Fukushima, T. (2014, App. Math. Comp.)
    ! Original Author: Toshio Fukushima <Toshio.Fukushima@nao.ac.jp>
    !=============================================================================

    REAL(DP), INTENT(IN) :: y
    REAL(DP)             :: fd

    REAL(DP) :: x, ex, t, s
    REAL(DP) :: num, den

    ! --- Mathematical Constants ---
    ! 1.6449340... is exactly pi^2 / 6 (the asymptotic limit of F_1 for large y)
    REAL(DP), PARAMETER :: PI_SQ_OVER_6 = 1.64493406684822644_DP
    ! 7.389056... is exactly exp(2.0)
    REAL(DP), PARAMETER :: EXP_TWO      = 7.38905609893065023_DP

    x = -ABS(y)

    IF (x < -2.0_DP) THEN
      ! =======================================================================
      ! Regime 1: Strongly to moderately non-degenerate (x < -2)
      ! =======================================================================
      ex = EXP(x)
      t  = ex * EXP_TWO

      ! Evaluate numerator polynomial using Horner's method
      num = HornerPolynomial(t,F1LowNumerator)

      ! Evaluate denominator polynomial using Horner's method
      den = HornerPolynomial(t,F1LowDenominator)

      fd = ex * (1.0_DP - ex * (num / den))

    ELSE
      ! =======================================================================
      ! Regime 2: Transition / moderately degenerate (-2 <= x <= 0)
      ! =======================================================================
      s = -0.5_DP * x
      t = 1.0_DP - s

      ! Evaluate numerator polynomial
      num = HornerPolynomial(t,F1MiddleNumerator)

      ! Evaluate denominator polynomial
      den = HornerPolynomial(s,F1MiddleDenominator)

      fd = num / den
    END IF

    ! =========================================================================
    ! Regime 3: Strongly degenerate mapping (y > 0)
    ! Invokes the analytical inversion: F_1(y) = y^2/2 + pi^2/6 - F_1(-y)
    ! =========================================================================
    IF (y > 0.0_DP) THEN
      fd = -fd + PI_SQ_OVER_6 + 0.5_DP * y * y
    END IF

  END FUNCTION F1z_Fukushima

  PURE ELEMENTAL FUNCTION F2z_Fukushima(y) RESULT(fd)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    !=============================================================================
    ! Computes the Fermi-Dirac integral of order k=2 (F_2) using a minimax
    ! rational approximation.
    ! Note: Fukushima denotes this as 'F2z_Fukushima' due to half-integer indexing schemes.
    !
    ! Reference: Fukushima, T. (2014, App. Math. Comp.)
    !=============================================================================

    REAL(DP), INTENT(IN) :: y
    REAL(DP)             :: fd

    REAL(DP) :: x, ex, t, s
    REAL(DP) :: num, den

    ! --- Mathematical Constants ---
    REAL(DP), PARAMETER :: EXP_TWO      = 7.38905609893065023_DP
    ! 3.289868... is exactly pi^2 / 3
    REAL(DP), PARAMETER :: PI_SQ_OVER_3 = 3.28986813369645287_DP
    REAL(DP), PARAMETER :: ONE_THIRD    = 1.0_DP / 3.0_DP

    x = -ABS(y)

    IF (x < -2.0_DP) THEN
      ! =======================================================================
      ! Regime 1: Strongly to moderately non-degenerate (x < -2)
      ! =======================================================================
      ex = EXP(x)
      t  = ex * EXP_TWO

      ! Evaluate numerator polynomial using Horner's method
      num = HornerPolynomial(t,F2LowNumerator)

      ! Evaluate denominator polynomial using Horner's method
      den = HornerPolynomial(t,F2LowDenominator)

      fd = ex * (2.0_DP - ex * (num / den))

    ELSE
      ! =======================================================================
      ! Regime 2: Transition / moderately degenerate (-2 <= x <= 0)
      ! =======================================================================
      s = -0.5_DP * x
      t = 1.0_DP - s

      ! Evaluate numerator polynomial
      num = HornerPolynomial(t,F2MiddleNumerator)

      ! Evaluate denominator polynomial
      den = HornerPolynomial(s,F2MiddleDenominator)

      fd = num / den
    END IF

    ! =========================================================================
    ! Regime 3: Strongly degenerate mapping (y > 0)
    ! Invokes the analytical inversion: F_2(y) = y^3/3 + y*(pi^2/3) + F_2(-y)
    ! =========================================================================
    IF (y > 0.0_DP) THEN
      fd = fd + y * (PI_SQ_OVER_3 + ONE_THIRD * y * y)
    END IF

  END FUNCTION F2z_Fukushima


  PURE ELEMENTAL SUBROUTINE F012z_Fukushima( y, F0, F1, F2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Jointly evaluates the complete Fermi-Dirac integrals F_0(y), F_1(y), F_2(y)
    ! using Fukushima (2014) minimax rational approximations with shared EXP(-|y|),
    ! unrolled Horner evaluations, and machine-precision asymptotic fast paths.
    REAL(DP), INTENT(IN)  :: y
    REAL(DP), INTENT(OUT) :: F0, F1, F2

    REAL(DP) :: x, ex, t, s, y2
    REAL(DP) :: n0, d0, n1, d1, n2, d2, d01, inv_d

    IF( y < FD_UnderflowCut )THEN
      F0 = 0.0_DP
      F1 = 0.0_DP
      F2 = 0.0_DP
      RETURN
    END IF

    IF( y <= FD_BoltzmannCut )THEN
      ex = EXP( y )
      F0 = ex
      F1 = ex
      F2 = 2.0_DP * ex
      RETURN
    END IF

    IF( y >= FD_DegenerateCut )THEN
      y2 = y * y
      F0 = y
      F1 = PI_SQ_OVER_6_FD + 0.5_DP * y2
      F2 = y * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 )
      RETURN
    END IF

    x = -ABS( y )

    IF( x < -2.0_DP )THEN
      ex = EXP( x )
      t  = ex * EXP_TWO_FD

      n0 = F0LowNumerator(1) + t * ( F0LowNumerator(2) + t * ( F0LowNumerator(3) &
           + t * ( F0LowNumerator(4) + t * F0LowNumerator(5) ) ) )
      d0 = F0LowDenominator(1) + t * ( F0LowDenominator(2) + t * ( F0LowDenominator(3) &
           + t * ( F0LowDenominator(4) + t * F0LowDenominator(5) ) ) )

      n1 = F1LowNumerator(1) + t * ( F1LowNumerator(2) + t * ( F1LowNumerator(3) &
           + t * ( F1LowNumerator(4) + t * F1LowNumerator(5) ) ) )
      d1 = F1LowDenominator(1) + t * ( F1LowDenominator(2) + t * ( F1LowDenominator(3) &
           + t * ( F1LowDenominator(4) + t * F1LowDenominator(5) ) ) )

      n2 = F2LowNumerator(1) + t * ( F2LowNumerator(2) + t * ( F2LowNumerator(3) &
           + t * F2LowNumerator(4) ) )
      d2 = F2LowDenominator(1) + t * ( F2LowDenominator(2) + t * ( F2LowDenominator(3) &
           + t * F2LowDenominator(4) ) )

      ! Combine the three strictly positive, bounded O(1e4-1e5) denominators into one division.
      d01   = d0 * d1
      inv_d = 1.0_DP / ( d01 * d2 )
      F0 = ex * ( 1.0_DP - ex * ( n0 * ( d1 * d2 ) * inv_d ) )
      F1 = ex * ( 1.0_DP - ex * ( n1 * ( d0 * d2 ) * inv_d ) )
      F2 = ex * ( 2.0_DP - ex * ( n2 * d01 * inv_d ) )
    ELSE
      s = -0.5_DP * x
      t = 1.0_DP - s

      n0 = F0MiddleNumerator(1) + t * ( F0MiddleNumerator(2) + t * ( F0MiddleNumerator(3) &
           + t * ( F0MiddleNumerator(4) + t * ( F0MiddleNumerator(5) + t * ( F0MiddleNumerator(6) &
           + t * ( F0MiddleNumerator(7) + t * ( F0MiddleNumerator(8) + t * F0MiddleNumerator(9) ) ) ) ) ) ) )
      d0 = F0MiddleDenominator(1) + s * ( F0MiddleDenominator(2) + s * ( F0MiddleDenominator(3) &
           + s * ( F0MiddleDenominator(4) + s * ( F0MiddleDenominator(5) + s * ( F0MiddleDenominator(6) &
           + s * ( F0MiddleDenominator(7) + s * F0MiddleDenominator(8) ) ) ) ) ) )

      n1 = F1MiddleNumerator(1) + t * ( F1MiddleNumerator(2) + t * ( F1MiddleNumerator(3) &
           + t * ( F1MiddleNumerator(4) + t * ( F1MiddleNumerator(5) + t * ( F1MiddleNumerator(6) &
           + t * ( F1MiddleNumerator(7) + t * ( F1MiddleNumerator(8) + t * F1MiddleNumerator(9) ) ) ) ) ) ) )
      d1 = F1MiddleDenominator(1) + s * ( F1MiddleDenominator(2) + s * ( F1MiddleDenominator(3) &
           + s * ( F1MiddleDenominator(4) + s * ( F1MiddleDenominator(5) + s * ( F1MiddleDenominator(6) &
           + s * ( F1MiddleDenominator(7) + s * ( F1MiddleDenominator(8) + s * F1MiddleDenominator(9) ) ) ) ) ) ) )

      n2 = F2MiddleNumerator(1) + t * ( F2MiddleNumerator(2) + t * ( F2MiddleNumerator(3) &
           + t * ( F2MiddleNumerator(4) + t * ( F2MiddleNumerator(5) + t * ( F2MiddleNumerator(6) &
           + t * ( F2MiddleNumerator(7) + t * ( F2MiddleNumerator(8) + t * F2MiddleNumerator(9) ) ) ) ) ) ) )
      d2 = F2MiddleDenominator(1) + s * ( F2MiddleDenominator(2) + s * ( F2MiddleDenominator(3) &
           + s * ( F2MiddleDenominator(4) + s * ( F2MiddleDenominator(5) + s * ( F2MiddleDenominator(6) &
           + s * ( F2MiddleDenominator(7) + s * ( F2MiddleDenominator(8) + s * F2MiddleDenominator(9) ) ) ) ) ) ) )

      ! Combine the three strictly positive, bounded O(1e3-1e4) denominators into one division.
      d01   = d0 * d1
      inv_d = 1.0_DP / ( d01 * d2 )
      F0 = n0 * ( d1 * d2 ) * inv_d
      F1 = n1 * ( d0 * d2 ) * inv_d
      F2 = n2 * d01 * inv_d
    END IF

    IF( y > 0.0_DP )THEN
      y2 = y * y
      F0 = F0 + y
      F1 = -F1 + PI_SQ_OVER_6_FD + 0.5_DP * y2
      F2 = F2 + y * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 )
    END IF

  END SUBROUTINE F012z_Fukushima


  PURE ELEMENTAL SUBROUTINE F01z_Fukushima( y, F0, F1 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Jointly evaluates F_0(y) and F_1(y) for the small-xi series branch
    ! where F_2(y) is not needed.
    REAL(DP), INTENT(IN)  :: y
    REAL(DP), INTENT(OUT) :: F0, F1

    REAL(DP) :: x, ex, t, s
    REAL(DP) :: n0, d0, n1, d1, inv_d

    IF( y < FD_UnderflowCut )THEN
      F0 = 0.0_DP
      F1 = 0.0_DP
      RETURN
    END IF

    IF( y <= FD_BoltzmannCut )THEN
      ex = EXP( y )
      F0 = ex
      F1 = ex
      RETURN
    END IF

    IF( y >= FD_DegenerateCut )THEN
      F0 = y
      F1 = PI_SQ_OVER_6_FD + 0.5_DP * y * y
      RETURN
    END IF

    x = -ABS( y )

    IF( x < -2.0_DP )THEN
      ex = EXP( x )
      t  = ex * EXP_TWO_FD

      n0 = F0LowNumerator(1) + t * ( F0LowNumerator(2) + t * ( F0LowNumerator(3) &
           + t * ( F0LowNumerator(4) + t * F0LowNumerator(5) ) ) )
      d0 = F0LowDenominator(1) + t * ( F0LowDenominator(2) + t * ( F0LowDenominator(3) &
           + t * ( F0LowDenominator(4) + t * F0LowDenominator(5) ) ) )

      n1 = F1LowNumerator(1) + t * ( F1LowNumerator(2) + t * ( F1LowNumerator(3) &
           + t * ( F1LowNumerator(4) + t * F1LowNumerator(5) ) ) )
      d1 = F1LowDenominator(1) + t * ( F1LowDenominator(2) + t * ( F1LowDenominator(3) &
           + t * ( F1LowDenominator(4) + t * F1LowDenominator(5) ) ) )

      inv_d = 1.0_DP / ( d0 * d1 )
      F0 = ex * ( 1.0_DP - ex * ( n0 * d1 * inv_d ) )
      F1 = ex * ( 1.0_DP - ex * ( n1 * d0 * inv_d ) )
    ELSE
      s = -0.5_DP * x
      t = 1.0_DP - s

      n0 = F0MiddleNumerator(1) + t * ( F0MiddleNumerator(2) + t * ( F0MiddleNumerator(3) &
           + t * ( F0MiddleNumerator(4) + t * ( F0MiddleNumerator(5) + t * ( F0MiddleNumerator(6) &
           + t * ( F0MiddleNumerator(7) + t * ( F0MiddleNumerator(8) + t * F0MiddleNumerator(9) ) ) ) ) ) ) )
      d0 = F0MiddleDenominator(1) + s * ( F0MiddleDenominator(2) + s * ( F0MiddleDenominator(3) &
           + s * ( F0MiddleDenominator(4) + s * ( F0MiddleDenominator(5) + s * ( F0MiddleDenominator(6) &
           + s * ( F0MiddleDenominator(7) + s * F0MiddleDenominator(8) ) ) ) ) ) )

      n1 = F1MiddleNumerator(1) + t * ( F1MiddleNumerator(2) + t * ( F1MiddleNumerator(3) &
           + t * ( F1MiddleNumerator(4) + t * ( F1MiddleNumerator(5) + t * ( F1MiddleNumerator(6) &
           + t * ( F1MiddleNumerator(7) + t * ( F1MiddleNumerator(8) + t * F1MiddleNumerator(9) ) ) ) ) ) ) )
      d1 = F1MiddleDenominator(1) + s * ( F1MiddleDenominator(2) + s * ( F1MiddleDenominator(3) &
           + s * ( F1MiddleDenominator(4) + s * ( F1MiddleDenominator(5) + s * ( F1MiddleDenominator(6) &
           + s * ( F1MiddleDenominator(7) + s * ( F1MiddleDenominator(8) + s * F1MiddleDenominator(9) ) ) ) ) ) ) )

      inv_d = 1.0_DP / ( d0 * d1 )
      F0 = n0 * d1 * inv_d
      F1 = n1 * d0 * inv_d
    END IF

    IF( y > 0.0_DP )THEN
      F0 = F0 + y
      F1 = -F1 + PI_SQ_OVER_6_FD + 0.5_DP * y * y
    END IF

  END SUBROUTINE F01z_Fukushima


  PURE ELEMENTAL SUBROUTINE F012z_Pair_Fukushima( y1, y2, dF0, dF1, dF2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates F_k(y2) - F_k(y1) for k = 0, 1, 2 in a single call so both
    ! Fukushima evaluations inline inside wlFukushimaFermiDiracIntegralsModule.
    REAL(DP), INTENT(IN)  :: y1, y2
    REAL(DP), INTENT(OUT) :: dF0, dF1, dF2

    REAL(DP) :: F0_1, F1_1, F2_1, F0_2, F1_2, F2_2

    CALL F012z_Fukushima( y1, F0_1, F1_1, F2_1 )
    CALL F012z_Fukushima( y2, F0_2, F1_2, F2_2 )
    dF0 = F0_2 - F0_1
    dF1 = F1_2 - F1_1
    dF2 = F2_2 - F2_1

  END SUBROUTINE F012z_Pair_Fukushima


  PURE SUBROUTINE F012z_Row_Fukushima( n, y, F0, F1, F2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates F_0(y(i)), F_1(y(i)), F_2(y(i)) across i = 1..n using row-level
    ! regime classification so homogeneous rows run branchless SIMD loops and
    ! mixed rows inline F012z_Fukushima within this module (zero cross-module call overhead).
    INTEGER,  INTENT(IN)  :: n
    REAL(DP), INTENT(IN)  :: y(n)
    REAL(DP), INTENT(OUT) :: F0(n), F1(n), F2(n)

    INTEGER  :: i
    REAL(DP) :: yMin, yMax, yi, ex, t, s, y2
    REAL(DP) :: n0, d0, n1, d1, n2, d2, d01, inv_d

    IF( n <= 0 ) RETURN

    yMin = y(1)
    yMax = y(1)
    DO i = 2, n
      IF( y(i) < yMin ) yMin = y(i)
      IF( y(i) > yMax ) yMax = y(i)
    END DO

    ! Regime A: Entire row underflows to exact zero.
    IF( yMax < FD_UnderflowCut )THEN
      DO i = 1, n
        F0(i) = 0.0_DP
        F1(i) = 0.0_DP
        F2(i) = 0.0_DP
      END DO
      RETURN
    END IF

    ! Regime B: Entire row in exact-precision Boltzmann tail (y <= -38).
    IF( yMax <= FD_BoltzmannCut )THEN
      IF( yMin >= FD_UnderflowCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD PRIVATE(ex)
#endif
        DO i = 1, n
          ex    = EXP( y(i) )
          F0(i) = ex
          F1(i) = ex
          F2(i) = 2.0_DP * ex
        END DO
      ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD PRIVATE(yi, ex)
#endif
        DO i = 1, n
          yi    = y(i)
          ex    = MERGE( EXP( MAX( yi, FD_UnderflowCut ) ), 0.0_DP, yi >= FD_UnderflowCut )
          F0(i) = ex
          F1(i) = ex
          F2(i) = 2.0_DP * ex
        END DO
      END IF
      RETURN
    END IF

    ! Regime C: Entire row in exact-precision Sommerfeld degenerate limit (y >= 46).
    IF( yMin >= FD_DegenerateCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(yi, y2)
#endif
      DO i = 1, n
        yi    = y(i)
        y2    = yi * yi
        F0(i) = yi
        F1(i) = PI_SQ_OVER_6_FD + 0.5_DP * y2
        F2(i) = yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 )
      END DO
      RETURN
    END IF

    ! Regime D: Entire row in negative Regime 1 (-38 < y < -2): branchless SIMD, no reflection.
    IF( yMin > FD_BoltzmannCut .AND. yMax < -2.0_DP )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(ex, t, n0, d0, n1, d1, n2, d2, d01, inv_d)
#endif
      DO i = 1, n
        ex = EXP( y(i) )
        t  = ex * EXP_TWO_FD

        n0 = F0LowNumerator(1) + t * ( F0LowNumerator(2) + t * ( F0LowNumerator(3) &
             + t * ( F0LowNumerator(4) + t * F0LowNumerator(5) ) ) )
        d0 = F0LowDenominator(1) + t * ( F0LowDenominator(2) + t * ( F0LowDenominator(3) &
             + t * ( F0LowDenominator(4) + t * F0LowDenominator(5) ) ) )

        n1 = F1LowNumerator(1) + t * ( F1LowNumerator(2) + t * ( F1LowNumerator(3) &
             + t * ( F1LowNumerator(4) + t * F1LowNumerator(5) ) ) )
        d1 = F1LowDenominator(1) + t * ( F1LowDenominator(2) + t * ( F1LowDenominator(3) &
             + t * ( F1LowDenominator(4) + t * F1LowDenominator(5) ) ) )

        n2 = F2LowNumerator(1) + t * ( F2LowNumerator(2) + t * ( F2LowNumerator(3) &
             + t * F2LowNumerator(4) ) )
        d2 = F2LowDenominator(1) + t * ( F2LowDenominator(2) + t * ( F2LowDenominator(3) &
             + t * F2LowDenominator(4) ) )

        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        F0(i) = ex * ( 1.0_DP - ex * ( n0 * ( d1 * d2 ) * inv_d ) )
        F1(i) = ex * ( 1.0_DP - ex * ( n1 * ( d0 * d2 ) * inv_d ) )
        F2(i) = ex * ( 2.0_DP - ex * ( n2 * d01 * inv_d ) )
      END DO
      RETURN
    END IF

    ! Regime E: Entire row in positive Regime 1 (2 < y < 46): branchless SIMD + reflection.
    IF( yMin > 2.0_DP .AND. yMax < FD_DegenerateCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(yi, y2, ex, t, n0, d0, n1, d1, n2, d2, d01, inv_d)
#endif
      DO i = 1, n
        yi = y(i)
        y2 = yi * yi
        ex = EXP( -yi )
        t  = ex * EXP_TWO_FD

        n0 = F0LowNumerator(1) + t * ( F0LowNumerator(2) + t * ( F0LowNumerator(3) &
             + t * ( F0LowNumerator(4) + t * F0LowNumerator(5) ) ) )
        d0 = F0LowDenominator(1) + t * ( F0LowDenominator(2) + t * ( F0LowDenominator(3) &
             + t * ( F0LowDenominator(4) + t * F0LowDenominator(5) ) ) )

        n1 = F1LowNumerator(1) + t * ( F1LowNumerator(2) + t * ( F1LowNumerator(3) &
             + t * ( F1LowNumerator(4) + t * F1LowNumerator(5) ) ) )
        d1 = F1LowDenominator(1) + t * ( F1LowDenominator(2) + t * ( F1LowDenominator(3) &
             + t * ( F1LowDenominator(4) + t * F1LowDenominator(5) ) ) )

        n2 = F2LowNumerator(1) + t * ( F2LowNumerator(2) + t * ( F2LowNumerator(3) &
             + t * F2LowNumerator(4) ) )
        d2 = F2LowDenominator(1) + t * ( F2LowDenominator(2) + t * ( F2LowDenominator(3) &
             + t * F2LowDenominator(4) ) )

        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        F0(i) = ex * ( 1.0_DP - ex * ( n0 * ( d1 * d2 ) * inv_d ) ) + yi
        F1(i) = -ex * ( 1.0_DP - ex * ( n1 * ( d0 * d2 ) * inv_d ) ) + PI_SQ_OVER_6_FD + 0.5_DP * y2
        F2(i) = ex * ( 2.0_DP - ex * ( n2 * d01 * inv_d ) ) + yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 )
      END DO
      RETURN
    END IF

    ! Regime F: Entire row in transition Regime 2 (-2 <= y <= 2): zero EXP, branchless SIMD.
    IF( yMin >= -2.0_DP .AND. yMax <= 2.0_DP )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(yi, y2, s, t, n0, d0, n1, d1, n2, d2, d01, inv_d)
#endif
      DO i = 1, n
        yi = y(i)
        s  = 0.5_DP * ABS( yi )
        t  = 1.0_DP - s

        n0 = F0MiddleNumerator(1) + t * ( F0MiddleNumerator(2) + t * ( F0MiddleNumerator(3) &
             + t * ( F0MiddleNumerator(4) + t * ( F0MiddleNumerator(5) + t * ( F0MiddleNumerator(6) &
             + t * ( F0MiddleNumerator(7) + t * ( F0MiddleNumerator(8) + t * F0MiddleNumerator(9) ) ) ) ) ) ) )
        d0 = F0MiddleDenominator(1) + s * ( F0MiddleDenominator(2) + s * ( F0MiddleDenominator(3) &
             + s * ( F0MiddleDenominator(4) + s * ( F0MiddleDenominator(5) + s * ( F0MiddleDenominator(6) &
             + s * ( F0MiddleDenominator(7) + s * F0MiddleDenominator(8) ) ) ) ) ) )

        n1 = F1MiddleNumerator(1) + t * ( F1MiddleNumerator(2) + t * ( F1MiddleNumerator(3) &
             + t * ( F1MiddleNumerator(4) + t * ( F1MiddleNumerator(5) + t * ( F1MiddleNumerator(6) &
             + t * ( F1MiddleNumerator(7) + t * ( F1MiddleNumerator(8) + t * F1MiddleNumerator(9) ) ) ) ) ) ) )
        d1 = F1MiddleDenominator(1) + s * ( F1MiddleDenominator(2) + s * ( F1MiddleDenominator(3) &
             + s * ( F1MiddleDenominator(4) + s * ( F1MiddleDenominator(5) + s * ( F1MiddleDenominator(6) &
             + s * ( F1MiddleDenominator(7) + s * ( F1MiddleDenominator(8) + s * F1MiddleDenominator(9) ) ) ) ) ) ) )

        n2 = F2MiddleNumerator(1) + t * ( F2MiddleNumerator(2) + t * ( F2MiddleNumerator(3) &
             + t * ( F2MiddleNumerator(4) + t * ( F2MiddleNumerator(5) + t * ( F2MiddleNumerator(6) &
             + t * ( F2MiddleNumerator(7) + t * ( F2MiddleNumerator(8) + t * F2MiddleNumerator(9) ) ) ) ) ) ) )
        d2 = F2MiddleDenominator(1) + s * ( F2MiddleDenominator(2) + s * ( F2MiddleDenominator(3) &
             + s * ( F2MiddleDenominator(4) + s * ( F2MiddleDenominator(5) + s * ( F2MiddleDenominator(6) &
             + s * ( F2MiddleDenominator(7) + s * ( F2MiddleDenominator(8) + s * F2MiddleDenominator(9) ) ) ) ) ) ) )

        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        n0    = n0 * ( d1 * d2 ) * inv_d
        n1    = n1 * ( d0 * d2 ) * inv_d
        n2    = n2 * d01 * inv_d
        y2    = yi * yi
        F0(i) = MERGE( n0 + yi, n0, yi > 0.0_DP )
        F1(i) = MERGE( -n1 + PI_SQ_OVER_6_FD + 0.5_DP * y2, n1, yi > 0.0_DP )
        F2(i) = MERGE( n2 + yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 ), n2, yi > 0.0_DP )
      END DO
      RETURN
    END IF

    ! Mixed row straddling regime boundaries: inline F012z_Fukushima locally.
    DO i = 1, n
      CALL F012z_Fukushima( y(i), F0(i), F1(i), F2(i) )
    END DO

  END SUBROUTINE F012z_Row_Fukushima


  PURE SUBROUTINE F012z_Pair_Row_Fukushima( n, y1, y2, xi, dF0, dF1, dF2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates dF_k(i) = F_k(y2(i)) - F_k(y1(i)) for i = 1..n in one batched call,
    ! sharing a single EXP per angular node via exp(-|xi|) <= 1 whenever y1(i) and
    ! y2(i) share sign with |y| > 2 (zero overflow risk for all xi = y2 - y1).
    INTEGER,  INTENT(IN)  :: n
    REAL(DP), INTENT(IN)  :: y1(n), y2(n), xi
    REAL(DP), INTENT(OUT) :: dF0(n), dF1(n), dF2(n)

    REAL(DP) :: y1Min, y1Max, y2Min, y2Max, ex_mabsxi, ex1, ex2, t1, t2
    REAL(DP) :: n0, d0, n1, d1, n2, d2, d01, inv_d, f0a, f1a, f2a, f0b, f1b, f2b
    REAL(DP) :: y1i, y2i, y1sq, y2sq
    INTEGER  :: i

    IF( n <= 0 ) RETURN

    y1Min = y1(1)
    y1Max = y1(1)
    y2Min = y2(1)
    y2Max = y2(1)
    DO i = 2, n
      IF( y1(i) < y1Min ) y1Min = y1(i)
      IF( y1(i) > y1Max ) y1Max = y1(i)
      IF( y2(i) < y2Min ) y2Min = y2(i)
      IF( y2(i) > y2Max ) y2Max = y2(i)
    END DO

    ! Fast path 0: Entire row underflows for both y1 and y2.
    IF( y1Max < FD_UnderflowCut .AND. y2Max < FD_UnderflowCut )THEN
      DO i = 1, n
        dF0(i) = 0.0_DP
        dF1(i) = 0.0_DP
        dF2(i) = 0.0_DP
      END DO
      RETURN
    END IF

    ex_mabsxi = MERGE( EXP( -ABS( xi ) ), 0.0_DP, ABS( xi ) <= 745.0_DP )

    ! Fast path 1: Both y1 and y2 strictly in negative Regime 1/Boltzmann (< -2).
    ! Shares one EXP(MAX(y1,y2)) per node and derives the smaller via * exp(-|xi|).
    IF( y1Max < -2.0_DP .AND. y2Max < -2.0_DP )THEN
      IF( xi >= 0.0_DP )THEN
        ! y2(i) >= y1(i): compute ex2 = EXP(y2), ex1 = ex2 * exp(-xi)
        IF( y2Min > FD_BoltzmannCut .AND. y1Min > FD_BoltzmannCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1,ex2,t1,t2,n0,d0,n1,d1,n2,d2,d01,inv_d,f0a,f1a,f2a,f0b,f1b,f2b)
#endif
          DO i = 1, n
            ex2 = EXP( y2(i) )
            ex1 = ex2 * ex_mabsxi
            t2  = ex2 * EXP_TWO_FD
            t1  = ex1 * EXP_TWO_FD

            n0 = F0LowNumerator(1) + t2 * ( F0LowNumerator(2) + t2 * ( F0LowNumerator(3) &
                 + t2 * ( F0LowNumerator(4) + t2 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t2 * ( F0LowDenominator(2) + t2 * ( F0LowDenominator(3) &
                 + t2 * ( F0LowDenominator(4) + t2 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t2 * ( F1LowNumerator(2) + t2 * ( F1LowNumerator(3) &
                 + t2 * ( F1LowNumerator(4) + t2 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t2 * ( F1LowDenominator(2) + t2 * ( F1LowDenominator(3) &
                 + t2 * ( F1LowDenominator(4) + t2 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t2 * ( F2LowNumerator(2) + t2 * ( F2LowNumerator(3) &
                 + t2 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t2 * ( F2LowDenominator(2) + t2 * ( F2LowDenominator(3) &
                 + t2 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            f0b = ex2 * ( 1.0_DP - ex2 * ( n0 * ( d1 * d2 ) * inv_d ) )
            f1b = ex2 * ( 1.0_DP - ex2 * ( n1 * ( d0 * d2 ) * inv_d ) )
            f2b = ex2 * ( 2.0_DP - ex2 * ( n2 * d01 * inv_d ) )

            n0 = F0LowNumerator(1) + t1 * ( F0LowNumerator(2) + t1 * ( F0LowNumerator(3) &
                 + t1 * ( F0LowNumerator(4) + t1 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t1 * ( F0LowDenominator(2) + t1 * ( F0LowDenominator(3) &
                 + t1 * ( F0LowDenominator(4) + t1 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t1 * ( F1LowNumerator(2) + t1 * ( F1LowNumerator(3) &
                 + t1 * ( F1LowNumerator(4) + t1 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t1 * ( F1LowDenominator(2) + t1 * ( F1LowDenominator(3) &
                 + t1 * ( F1LowDenominator(4) + t1 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t1 * ( F2LowNumerator(2) + t1 * ( F2LowNumerator(3) &
                 + t1 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t1 * ( F2LowDenominator(2) + t1 * ( F2LowDenominator(3) &
                 + t1 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            f0a = ex1 * ( 1.0_DP - ex1 * ( n0 * ( d1 * d2 ) * inv_d ) )
            f1a = ex1 * ( 1.0_DP - ex1 * ( n1 * ( d0 * d2 ) * inv_d ) )
            f2a = ex1 * ( 2.0_DP - ex1 * ( n2 * d01 * inv_d ) )

            dF0(i) = f0b - f0a
            dF1(i) = f1b - f1a
            dF2(i) = f2b - f2a
          END DO
          RETURN
        ELSE IF( y2Min > FD_BoltzmannCut .AND. y1Max <= FD_BoltzmannCut )THEN
          ! y2 in (-38, -2), y1 in Boltzmann (<= -38): 1 EXP, 1 polynomial!
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1,ex2,t2,n0,d0,n1,d1,n2,d2,d01,inv_d)
#endif
          DO i = 1, n
            ex2 = EXP( y2(i) )
            ex1 = ex2 * ex_mabsxi
            t2  = ex2 * EXP_TWO_FD
            n0 = F0LowNumerator(1) + t2 * ( F0LowNumerator(2) + t2 * ( F0LowNumerator(3) &
                 + t2 * ( F0LowNumerator(4) + t2 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t2 * ( F0LowDenominator(2) + t2 * ( F0LowDenominator(3) &
                 + t2 * ( F0LowDenominator(4) + t2 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t2 * ( F1LowNumerator(2) + t2 * ( F1LowNumerator(3) &
                 + t2 * ( F1LowNumerator(4) + t2 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t2 * ( F1LowDenominator(2) + t2 * ( F1LowDenominator(3) &
                 + t2 * ( F1LowDenominator(4) + t2 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t2 * ( F2LowNumerator(2) + t2 * ( F2LowNumerator(3) &
                 + t2 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t2 * ( F2LowDenominator(2) + t2 * ( F2LowDenominator(3) &
                 + t2 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            dF0(i) = ex2 * ( 1.0_DP - ex2 * ( n0 * ( d1 * d2 ) * inv_d ) ) - ex1
            dF1(i) = ex2 * ( 1.0_DP - ex2 * ( n1 * ( d0 * d2 ) * inv_d ) ) - ex1
            dF2(i) = ex2 * ( 2.0_DP - ex2 * ( n2 * d01 * inv_d ) ) - 2.0_DP * ex1
          END DO
          RETURN
        END IF
      ELSE
        ! y1(i) > y2(i): compute ex1 = EXP(y1), ex2 = ex1 * exp(-|xi|)
        IF( y1Min > FD_BoltzmannCut .AND. y2Min > FD_BoltzmannCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1,ex2,t1,t2,n0,d0,n1,d1,n2,d2,d01,inv_d,f0a,f1a,f2a,f0b,f1b,f2b)
#endif
          DO i = 1, n
            ex1 = EXP( y1(i) )
            ex2 = ex1 * ex_mabsxi
            t1  = ex1 * EXP_TWO_FD
            t2  = ex2 * EXP_TWO_FD

            n0 = F0LowNumerator(1) + t1 * ( F0LowNumerator(2) + t1 * ( F0LowNumerator(3) &
                 + t1 * ( F0LowNumerator(4) + t1 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t1 * ( F0LowDenominator(2) + t1 * ( F0LowDenominator(3) &
                 + t1 * ( F0LowDenominator(4) + t1 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t1 * ( F1LowNumerator(2) + t1 * ( F1LowNumerator(3) &
                 + t1 * ( F1LowNumerator(4) + t1 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t1 * ( F1LowDenominator(2) + t1 * ( F1LowDenominator(3) &
                 + t1 * ( F1LowDenominator(4) + t1 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t1 * ( F2LowNumerator(2) + t1 * ( F2LowNumerator(3) &
                 + t1 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t1 * ( F2LowDenominator(2) + t1 * ( F2LowDenominator(3) &
                 + t1 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            f0a = ex1 * ( 1.0_DP - ex1 * ( n0 * ( d1 * d2 ) * inv_d ) )
            f1a = ex1 * ( 1.0_DP - ex1 * ( n1 * ( d0 * d2 ) * inv_d ) )
            f2a = ex1 * ( 2.0_DP - ex1 * ( n2 * d01 * inv_d ) )

            n0 = F0LowNumerator(1) + t2 * ( F0LowNumerator(2) + t2 * ( F0LowNumerator(3) &
                 + t2 * ( F0LowNumerator(4) + t2 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t2 * ( F0LowDenominator(2) + t2 * ( F0LowDenominator(3) &
                 + t2 * ( F0LowDenominator(4) + t2 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t2 * ( F1LowNumerator(2) + t2 * ( F1LowNumerator(3) &
                 + t2 * ( F1LowNumerator(4) + t2 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t2 * ( F1LowDenominator(2) + t2 * ( F1LowDenominator(3) &
                 + t2 * ( F1LowDenominator(4) + t2 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t2 * ( F2LowNumerator(2) + t2 * ( F2LowNumerator(3) &
                 + t2 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t2 * ( F2LowDenominator(2) + t2 * ( F2LowDenominator(3) &
                 + t2 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            f0b = ex2 * ( 1.0_DP - ex2 * ( n0 * ( d1 * d2 ) * inv_d ) )
            f1b = ex2 * ( 1.0_DP - ex2 * ( n1 * ( d0 * d2 ) * inv_d ) )
            f2b = ex2 * ( 2.0_DP - ex2 * ( n2 * d01 * inv_d ) )

            dF0(i) = f0b - f0a
            dF1(i) = f1b - f1a
            dF2(i) = f2b - f2a
          END DO
          RETURN
        ELSE IF( y1Min > FD_BoltzmannCut .AND. y2Max <= FD_BoltzmannCut )THEN
          ! y1 in (-38, -2), y2 in Boltzmann (<= -38): 1 EXP, 1 polynomial!
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1,ex2,t1,n0,d0,n1,d1,n2,d2,d01,inv_d)
#endif
          DO i = 1, n
            ex1 = EXP( y1(i) )
            ex2 = ex1 * ex_mabsxi
            t1  = ex1 * EXP_TWO_FD
            n0 = F0LowNumerator(1) + t1 * ( F0LowNumerator(2) + t1 * ( F0LowNumerator(3) &
                 + t1 * ( F0LowNumerator(4) + t1 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t1 * ( F0LowDenominator(2) + t1 * ( F0LowDenominator(3) &
                 + t1 * ( F0LowDenominator(4) + t1 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t1 * ( F1LowNumerator(2) + t1 * ( F1LowNumerator(3) &
                 + t1 * ( F1LowNumerator(4) + t1 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t1 * ( F1LowDenominator(2) + t1 * ( F1LowDenominator(3) &
                 + t1 * ( F1LowDenominator(4) + t1 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t1 * ( F2LowNumerator(2) + t1 * ( F2LowNumerator(3) &
                 + t1 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t1 * ( F2LowDenominator(2) + t1 * ( F2LowDenominator(3) &
                 + t1 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            dF0(i) = ex2 - ex1 * ( 1.0_DP - ex1 * ( n0 * ( d1 * d2 ) * inv_d ) )
            dF1(i) = ex2 - ex1 * ( 1.0_DP - ex1 * ( n1 * ( d0 * d2 ) * inv_d ) )
            dF2(i) = 2.0_DP * ex2 - ex1 * ( 2.0_DP - ex1 * ( n2 * d01 * inv_d ) )
          END DO
          RETURN
        END IF
      END IF
    END IF

    ! Fast path 2: Both y1 and y2 strictly in positive Regime 1 (2 < y < 46).
    IF( y1Min > 2.0_DP .AND. y2Min > 2.0_DP .AND. y1Max < FD_DegenerateCut .AND. y2Max < FD_DegenerateCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(y1i,y2i,y1sq,y2sq,ex1,ex2,t1,t2,n0,d0,n1,d1,n2,d2,d01,inv_d,f0a,f1a,f2a,f0b,f1b,f2b)
#endif
      DO i = 1, n
        y1i = y1(i)
        y2i = y2(i)
        IF( xi >= 0.0_DP )THEN
          ex1 = EXP( -y1i )
          ex2 = ex1 * ex_mabsxi
        ELSE
          ex2 = EXP( -y2i )
          ex1 = ex2 * ex_mabsxi
        END IF
        t1 = ex1 * EXP_TWO_FD
        t2 = ex2 * EXP_TWO_FD

        n0 = F0LowNumerator(1) + t1 * ( F0LowNumerator(2) + t1 * ( F0LowNumerator(3) &
             + t1 * ( F0LowNumerator(4) + t1 * F0LowNumerator(5) ) ) )
        d0 = F0LowDenominator(1) + t1 * ( F0LowDenominator(2) + t1 * ( F0LowDenominator(3) &
             + t1 * ( F0LowDenominator(4) + t1 * F0LowDenominator(5) ) ) )
        n1 = F1LowNumerator(1) + t1 * ( F1LowNumerator(2) + t1 * ( F1LowNumerator(3) &
             + t1 * ( F1LowNumerator(4) + t1 * F1LowNumerator(5) ) ) )
        d1 = F1LowDenominator(1) + t1 * ( F1LowDenominator(2) + t1 * ( F1LowDenominator(3) &
             + t1 * ( F1LowDenominator(4) + t1 * F1LowDenominator(5) ) ) )
        n2 = F2LowNumerator(1) + t1 * ( F2LowNumerator(2) + t1 * ( F2LowNumerator(3) &
             + t1 * F2LowNumerator(4) ) )
        d2 = F2LowDenominator(1) + t1 * ( F2LowDenominator(2) + t1 * ( F2LowDenominator(3) &
             + t1 * F2LowDenominator(4) ) )
        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        f0a = ex1 * ( 1.0_DP - ex1 * ( n0 * ( d1 * d2 ) * inv_d ) )
        f1a = ex1 * ( 1.0_DP - ex1 * ( n1 * ( d0 * d2 ) * inv_d ) )
        f2a = ex1 * ( 2.0_DP - ex1 * ( n2 * d01 * inv_d ) )

        n0 = F0LowNumerator(1) + t2 * ( F0LowNumerator(2) + t2 * ( F0LowNumerator(3) &
             + t2 * ( F0LowNumerator(4) + t2 * F0LowNumerator(5) ) ) )
        d0 = F0LowDenominator(1) + t2 * ( F0LowDenominator(2) + t2 * ( F0LowDenominator(3) &
             + t2 * ( F0LowDenominator(4) + t2 * F0LowDenominator(5) ) ) )
        n1 = F1LowNumerator(1) + t2 * ( F1LowNumerator(2) + t2 * ( F1LowNumerator(3) &
             + t2 * ( F1LowNumerator(4) + t2 * F1LowNumerator(5) ) ) )
        d1 = F1LowDenominator(1) + t2 * ( F1LowDenominator(2) + t2 * ( F1LowDenominator(3) &
             + t2 * ( F1LowDenominator(4) + t2 * F1LowDenominator(5) ) ) )
        n2 = F2LowNumerator(1) + t2 * ( F2LowNumerator(2) + t2 * ( F2LowNumerator(3) &
             + t2 * F2LowNumerator(4) ) )
        d2 = F2LowDenominator(1) + t2 * ( F2LowDenominator(2) + t2 * ( F2LowDenominator(3) &
             + t2 * F2LowDenominator(4) ) )
        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        f0b = ex2 * ( 1.0_DP - ex2 * ( n0 * ( d1 * d2 ) * inv_d ) )
        f1b = ex2 * ( 1.0_DP - ex2 * ( n1 * ( d0 * d2 ) * inv_d ) )
        f2b = ex2 * ( 2.0_DP - ex2 * ( n2 * d01 * inv_d ) )

        y1sq = y1i * y1i
        y2sq = y2i * y2i
        dF0(i) = ( f0b + y2i ) - ( f0a + y1i )
        dF1(i) = ( -f1b + PI_SQ_OVER_6_FD + 0.5_DP * y2sq ) - ( -f1a + PI_SQ_OVER_6_FD + 0.5_DP * y1sq )
        dF2(i) = ( f2b + y2i * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2sq ) ) &
               - ( f2a + y1i * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y1sq ) )
      END DO
      RETURN
    END IF

    ! General/mixed row path: still shares a single EXP via ex_mabsxi on every
    ! individual node where y1(i) and y2(i) share sign with |y| > 2.
    DO i = 1, n
      y1i = y1(i)
      y2i = y2(i)
      IF( y1i < -2.0_DP .AND. y2i < -2.0_DP )THEN
        IF( MAX( y1i, y2i ) < FD_UnderflowCut )THEN
          dF0(i) = 0.0_DP
          dF1(i) = 0.0_DP
          dF2(i) = 0.0_DP
        ELSE
          IF( xi >= 0.0_DP )THEN
            ex2 = EXP( y2i )
            ex1 = ex2 * ex_mabsxi
          ELSE
            ex1 = EXP( y1i )
            ex2 = ex1 * ex_mabsxi
          END IF
          IF( y1i <= FD_BoltzmannCut )THEN
            f0a = ex1
            f1a = ex1
            f2a = 2.0_DP * ex1
          ELSE
            t1 = ex1 * EXP_TWO_FD
            n0 = F0LowNumerator(1) + t1 * ( F0LowNumerator(2) + t1 * ( F0LowNumerator(3) &
                 + t1 * ( F0LowNumerator(4) + t1 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t1 * ( F0LowDenominator(2) + t1 * ( F0LowDenominator(3) &
                 + t1 * ( F0LowDenominator(4) + t1 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t1 * ( F1LowNumerator(2) + t1 * ( F1LowNumerator(3) &
                 + t1 * ( F1LowNumerator(4) + t1 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t1 * ( F1LowDenominator(2) + t1 * ( F1LowDenominator(3) &
                 + t1 * ( F1LowDenominator(4) + t1 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t1 * ( F2LowNumerator(2) + t1 * ( F2LowNumerator(3) &
                 + t1 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t1 * ( F2LowDenominator(2) + t1 * ( F2LowDenominator(3) &
                 + t1 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            f0a = ex1 * ( 1.0_DP - ex1 * ( n0 * ( d1 * d2 ) * inv_d ) )
            f1a = ex1 * ( 1.0_DP - ex1 * ( n1 * ( d0 * d2 ) * inv_d ) )
            f2a = ex1 * ( 2.0_DP - ex1 * ( n2 * d01 * inv_d ) )
          END IF
          IF( y2i <= FD_BoltzmannCut )THEN
            f0b = ex2
            f1b = ex2
            f2b = 2.0_DP * ex2
          ELSE
            t2 = ex2 * EXP_TWO_FD
            n0 = F0LowNumerator(1) + t2 * ( F0LowNumerator(2) + t2 * ( F0LowNumerator(3) &
                 + t2 * ( F0LowNumerator(4) + t2 * F0LowNumerator(5) ) ) )
            d0 = F0LowDenominator(1) + t2 * ( F0LowDenominator(2) + t2 * ( F0LowDenominator(3) &
                 + t2 * ( F0LowDenominator(4) + t2 * F0LowDenominator(5) ) ) )
            n1 = F1LowNumerator(1) + t2 * ( F1LowNumerator(2) + t2 * ( F1LowNumerator(3) &
                 + t2 * ( F1LowNumerator(4) + t2 * F1LowNumerator(5) ) ) )
            d1 = F1LowDenominator(1) + t2 * ( F1LowDenominator(2) + t2 * ( F1LowDenominator(3) &
                 + t2 * ( F1LowDenominator(4) + t2 * F1LowDenominator(5) ) ) )
            n2 = F2LowNumerator(1) + t2 * ( F2LowNumerator(2) + t2 * ( F2LowNumerator(3) &
                 + t2 * F2LowNumerator(4) ) )
            d2 = F2LowDenominator(1) + t2 * ( F2LowDenominator(2) + t2 * ( F2LowDenominator(3) &
                 + t2 * F2LowDenominator(4) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            f0b = ex2 * ( 1.0_DP - ex2 * ( n0 * ( d1 * d2 ) * inv_d ) )
            f1b = ex2 * ( 1.0_DP - ex2 * ( n1 * ( d0 * d2 ) * inv_d ) )
            f2b = ex2 * ( 2.0_DP - ex2 * ( n2 * d01 * inv_d ) )
          END IF
          dF0(i) = f0b - f0a
          dF1(i) = f1b - f1a
          dF2(i) = f2b - f2a
        END IF
      ELSE IF( y1i > 2.0_DP .AND. y2i > 2.0_DP .AND. y1i < FD_DegenerateCut .AND. y2i < FD_DegenerateCut )THEN
        IF( xi >= 0.0_DP )THEN
          ex1 = EXP( -y1i )
          ex2 = ex1 * ex_mabsxi
        ELSE
          ex2 = EXP( -y2i )
          ex1 = ex2 * ex_mabsxi
        END IF
        t1 = ex1 * EXP_TWO_FD
        n0 = F0LowNumerator(1) + t1 * ( F0LowNumerator(2) + t1 * ( F0LowNumerator(3) &
             + t1 * ( F0LowNumerator(4) + t1 * F0LowNumerator(5) ) ) )
        d0 = F0LowDenominator(1) + t1 * ( F0LowDenominator(2) + t1 * ( F0LowDenominator(3) &
             + t1 * ( F0LowDenominator(4) + t1 * F0LowDenominator(5) ) ) )
        n1 = F1LowNumerator(1) + t1 * ( F1LowNumerator(2) + t1 * ( F1LowNumerator(3) &
             + t1 * ( F1LowNumerator(4) + t1 * F1LowNumerator(5) ) ) )
        d1 = F1LowDenominator(1) + t1 * ( F1LowDenominator(2) + t1 * ( F1LowDenominator(3) &
             + t1 * ( F1LowDenominator(4) + t1 * F1LowDenominator(5) ) ) )
        n2 = F2LowNumerator(1) + t1 * ( F2LowNumerator(2) + t1 * ( F2LowNumerator(3) &
             + t1 * F2LowNumerator(4) ) )
        d2 = F2LowDenominator(1) + t1 * ( F2LowDenominator(2) + t1 * ( F2LowDenominator(3) &
             + t1 * F2LowDenominator(4) ) )
        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        f0a = ex1 * ( 1.0_DP - ex1 * ( n0 * ( d1 * d2 ) * inv_d ) )
        f1a = ex1 * ( 1.0_DP - ex1 * ( n1 * ( d0 * d2 ) * inv_d ) )
        f2a = ex1 * ( 2.0_DP - ex1 * ( n2 * d01 * inv_d ) )

        t2 = ex2 * EXP_TWO_FD
        n0 = F0LowNumerator(1) + t2 * ( F0LowNumerator(2) + t2 * ( F0LowNumerator(3) &
             + t2 * ( F0LowNumerator(4) + t2 * F0LowNumerator(5) ) ) )
        d0 = F0LowDenominator(1) + t2 * ( F0LowDenominator(2) + t2 * ( F0LowDenominator(3) &
             + t2 * ( F0LowDenominator(4) + t2 * F0LowDenominator(5) ) ) )
        n1 = F1LowNumerator(1) + t2 * ( F1LowNumerator(2) + t2 * ( F1LowNumerator(3) &
             + t2 * ( F1LowNumerator(4) + t2 * F1LowNumerator(5) ) ) )
        d1 = F1LowDenominator(1) + t2 * ( F1LowDenominator(2) + t2 * ( F1LowDenominator(3) &
             + t2 * ( F1LowDenominator(4) + t2 * F1LowDenominator(5) ) ) )
        n2 = F2LowNumerator(1) + t2 * ( F2LowNumerator(2) + t2 * ( F2LowNumerator(3) &
             + t2 * F2LowNumerator(4) ) )
        d2 = F2LowDenominator(1) + t2 * ( F2LowDenominator(2) + t2 * ( F2LowDenominator(3) &
             + t2 * F2LowDenominator(4) ) )
        d01   = d0 * d1
        inv_d = 1.0_DP / ( d01 * d2 )
        f0b = ex2 * ( 1.0_DP - ex2 * ( n0 * ( d1 * d2 ) * inv_d ) )
        f1b = ex2 * ( 1.0_DP - ex2 * ( n1 * ( d0 * d2 ) * inv_d ) )
        f2b = ex2 * ( 2.0_DP - ex2 * ( n2 * d01 * inv_d ) )

        y1sq = y1i * y1i
        y2sq = y2i * y2i
        dF0(i) = ( f0b + y2i ) - ( f0a + y1i )
        dF1(i) = ( -f1b + PI_SQ_OVER_6_FD + 0.5_DP * y2sq ) - ( -f1a + PI_SQ_OVER_6_FD + 0.5_DP * y1sq )
        dF2(i) = ( f2b + y2i * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2sq ) ) &
               - ( f2a + y1i * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y1sq ) )
      ELSE
        CALL F012z_Fukushima( y1i, f0a, f1a, f2a )
        CALL F012z_Fukushima( y2i, f0b, f1b, f2b )
        dF0(i) = f0b - f0a
        dF1(i) = f1b - f1a
        dF2(i) = f2b - f2a
      END IF
    END DO

  END SUBROUTINE F012z_Pair_Row_Fukushima


END MODULE wlFukushimaFermiDiracIntegralsModule
