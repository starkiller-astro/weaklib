MODULE wlFukushimaFermiDiracIntegralsModule

  USE wlKindModule, ONLY: DP


  IMPLICIT NONE
  PRIVATE

  PUBLIC :: F0z_Fukushima, F1z_Fukushima, F2z_Fukushima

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


END MODULE wlFukushimaFermiDiracIntegralsModule
