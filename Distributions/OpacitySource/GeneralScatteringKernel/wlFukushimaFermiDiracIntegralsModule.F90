MODULE wlFukushimaFermiDiracIntegralsModule

  USE wlKindModule, ONLY: DP


  IMPLICIT NONE
  PRIVATE

  PUBLIC :: F0z_Fukushima, F1z_Fukushima, F2z_Fukushima
  PUBLIC :: F012z_Fukushima, F01z_Fukushima, F012z_Pair_Fukushima, F012z_Pair_Fast
  PUBLIC :: F012z_Row_Fukushima, F012z_Pair_Row_Fukushima

  REAL(DP), PARAMETER :: EXP_TWO_FD      = 7.38905609893065023_DP
  REAL(DP), PARAMETER :: PI_SQ_OVER_6_FD = 1.64493406684822644_DP
  REAL(DP), PARAMETER :: PI_SQ_OVER_3_FD = 3.28986813369645287_DP
  REAL(DP), PARAMETER :: ONE_THIRD_FD    = 1.0_DP / 3.0_DP
  ! For y <= -38, exp(y) < 3.2e-17 so the O(exp(y)) correction to F_k(y) is
  ! below 0.5 ULP in IEEE DP. For y < -745, exp(y) underflows to 0.0_DP.
  ! For |y| >= 12, exp(-|y|) <= 6.15e-6 so the 4-term Dirichlet series
  ! sum_{m=1}^4 (-1)^{m-1} exp(-m|y|) / m^{k+1} omits O(exp(-4|y|)/5) <= 2.9e-22
  ! relative to exp(-|y|) (< 0.002 ULP even after dividing by xi >= 1e-3),
  ! replacing six rational polynomials and a division with three FMAs per order.
  ! For y >= 46, exp(-y) < 1.06e-20 so even after dividing by xi >= 1e-3 the
  ! omitted non-degenerate reflection F_k(-y) is below IEEE DP roundoff.
  REAL(DP), PARAMETER :: FD_UnderflowCut  = -745.0_DP
  REAL(DP), PARAMETER :: FD_BoltzmannCut  = -38.0_DP
  REAL(DP), PARAMETER :: FD_Series4Cut    = -12.0_DP
  REAL(DP), PARAMETER :: FD_Series6Cut    =  -6.0_DP
  REAL(DP), PARAMETER :: FD_DegenerateCut =  46.0_DP
  REAL(DP), PARAMETER :: FD_LargeXiCut    =  40.0_DP
  REAL(DP), PARAMETER :: FD_C0_2 = -0.5_DP,        FD_C0_3 = 1.0_DP / 3.0_DP,  FD_C0_4 = -0.25_DP
  REAL(DP), PARAMETER :: FD_C0_5 =  0.2_DP,        FD_C0_6 = -1.0_DP / 6.0_DP
  REAL(DP), PARAMETER :: FD_C1_2 = -0.25_DP,       FD_C1_3 = 1.0_DP / 9.0_DP,  FD_C1_4 = -0.0625_DP
  REAL(DP), PARAMETER :: FD_C1_5 =  0.04_DP,       FD_C1_6 = -1.0_DP / 36.0_DP
  REAL(DP), PARAMETER :: FD_C2_2 = -0.25_DP,       FD_C2_3 = 2.0_DP / 27.0_DP, FD_C2_4 = -0.03125_DP
  REAL(DP), PARAMETER :: FD_C2_5 =  0.016_DP,      FD_C2_6 = -1.0_DP / 108.0_DP

  ! Division-free Chebyshev minimax polynomials for P_k(u) = F_k(ln u) / u on
  ! u = exp(-|y|) in [0, exp(-2)] (all |y| > 2). Generated to 60-digit precision
  ! with exact u -> 0 constant terms (1, 1, 2); max relative error <= 0.53 ULP.
  REAL(DP), PARAMETER :: FD_P0_1  = -4.99999999999989730e-01_DP
  REAL(DP), PARAMETER :: FD_P0_2  = +3.33333333330282644e-01_DP
  REAL(DP), PARAMETER :: FD_P0_3  = -2.49999999646636856e-01_DP
  REAL(DP), PARAMETER :: FD_P0_4  = +1.99999978952730750e-01_DP
  REAL(DP), PARAMETER :: FD_P0_5  = -1.66665932759087893e-01_DP
  REAL(DP), PARAMETER :: FD_P0_6  = +1.42841108301275499e-01_DP
  REAL(DP), PARAMETER :: FD_P0_7  = -1.24773232380033183e-01_DP
  REAL(DP), PARAMETER :: FD_P0_8  = +1.09022559282280510e-01_DP
  REAL(DP), PARAMETER :: FD_P0_9  = -8.77281033430798579e-02_DP
  REAL(DP), PARAMETER :: FD_P0_10 = +4.74115583510555660e-02_DP
  REAL(DP), PARAMETER :: FD_P1_1  = -2.49999999999999112e-01_DP
  REAL(DP), PARAMETER :: FD_P1_2  = +1.11111111110844055e-01_DP
  REAL(DP), PARAMETER :: FD_P1_3  = -6.24999999690779295e-02_DP
  REAL(DP), PARAMETER :: FD_P1_4  = +3.99999981593156737e-02_DP
  REAL(DP), PARAMETER :: FD_P1_5  = -2.77777136515269217e-02_DP
  REAL(DP), PARAMETER :: FD_P1_6  = +2.04067640570865030e-02_DP
  REAL(DP), PARAMETER :: FD_P1_7  = -1.56052505187045994e-02_DP
  REAL(DP), PARAMETER :: FD_P1_8  = +1.21643435583171696e-02_DP
  REAL(DP), PARAMETER :: FD_P1_9  = -8.94011018484690452e-03_DP
  REAL(DP), PARAMETER :: FD_P1_10 = +4.54639635274658570e-03_DP
  REAL(DP), PARAMETER :: FD_P2_1  = -2.49999999999994699e-01_DP
  REAL(DP), PARAMETER :: FD_P2_2  = +7.40740740727776764e-02_DP
  REAL(DP), PARAMETER :: FD_P2_3  = -3.12499998767815437e-02_DP
  REAL(DP), PARAMETER :: FD_P2_4  = +1.59999940354859857e-02_DP
  REAL(DP), PARAMETER :: FD_P2_5  = -9.25909276685141051e-03_DP
  REAL(DP), PARAMETER :: FD_P2_6  = +5.82805722581091704e-03_DP
  REAL(DP), PARAMETER :: FD_P2_7  = -3.87581241875547058e-03_DP
  REAL(DP), PARAMETER :: FD_P2_8  = +2.54271790109434834e-03_DP
  REAL(DP), PARAMETER :: FD_P2_9  = -1.22925182664156076e-03_DP

  ! Scalar minimax rational coefficients (Fukushima 2014). Stored as scalar
  ! PARAMETERs rather than module PARAMETER arrays so GPU offload compilers
  ! (notably Cray Fortran) fold them into immediate constants without
  ! materializing undeclared static global arrays inside DECLARE TARGET routines.
  REAL(DP), PARAMETER :: F0LowNum_1 = 22696.212613236665_DP
  REAL(DP), PARAMETER :: F0LowNum_2 = 5222.066792356513_DP
  REAL(DP), PARAMETER :: F0LowNum_3 = 357.62332642535455_DP
  REAL(DP), PARAMETER :: F0LowNum_4 = 6.916779287994814_DP
  REAL(DP), PARAMETER :: F0LowNum_5 = 0.002000960648278158_DP
  REAL(DP), PARAMETER :: F0MidNum_1 = 159.601717762461_DP
  REAL(DP), PARAMETER :: F0MidNum_2 = 23.71939423382787_DP
  REAL(DP), PARAMETER :: F0MidNum_3 = 0.37778326873061435_DP
  REAL(DP), PARAMETER :: F0MidNum_4 = 10.518167770957751_DP
  REAL(DP), PARAMETER :: F0MidNum_5 = 3.781813261422716_DP
  REAL(DP), PARAMETER :: F0MidNum_6 = -0.4419986766149336_DP
  REAL(DP), PARAMETER :: F0MidNum_7 = -0.45007295911392825_DP
  REAL(DP), PARAMETER :: F0MidNum_8 = -0.07347987770567235_DP
  REAL(DP), PARAMETER :: F0MidNum_9 = 0.0009154545700098942_DP
  REAL(DP), PARAMETER :: F0LowDen_1 = 45392.42522647333_DP
  REAL(DP), PARAMETER :: F0LowDen_2 = 14539.59806792738_DP
  REAL(DP), PARAMETER :: F0LowDen_3 = 1611.3647669310967_DP
  REAL(DP), PARAMETER :: F0LowDen_4 = 71.0721785627268_DP
  REAL(DP), PARAMETER :: F0LowDen_5 = 1.0_DP
  REAL(DP), PARAMETER :: F0MidDen_1 = 284.2603212774597_DP
  REAL(DP), PARAMETER :: F0MidDen_2 = 315.2592651624449_DP
  REAL(DP), PARAMETER :: F0MidDen_3 = 310.2713981221035_DP
  REAL(DP), PARAMETER :: F0MidDen_4 = 206.21640678892183_DP
  REAL(DP), PARAMETER :: F0MidDen_5 = 96.77898293084927_DP
  REAL(DP), PARAMETER :: F0MidDen_6 = 35.45659148908117_DP
  REAL(DP), PARAMETER :: F0MidDen_7 = 8.176231544273897_DP
  REAL(DP), PARAMETER :: F0MidDen_8 = 1.0_DP
  REAL(DP), PARAMETER :: F1LowNum_1 = 22189.107080794507_DP
  REAL(DP), PARAMETER :: F1LowNum_2 = 4915.927009087468_DP
  REAL(DP), PARAMETER :: F1LowNum_3 = 322.90138616888134_DP
  REAL(DP), PARAMETER :: F1LowNum_4 = 5.989744296580454_DP
  REAL(DP), PARAMETER :: F1LowNum_5 = 0.003976411737743751_DP
  REAL(DP), PARAMETER :: F1MidNum_1 = 145.4881671823301_DP
  REAL(DP), PARAMETER :: F1MidNum_2 = 251.39282447157692_DP
  REAL(DP), PARAMETER :: F1MidNum_3 = 56.653714191278304_DP
  REAL(DP), PARAMETER :: F1MidNum_4 = 17.99189853635097_DP
  REAL(DP), PARAMETER :: F1MidNum_5 = 20.13691155580998_DP
  REAL(DP), PARAMETER :: F1MidNum_6 = 7.096593902285561_DP
  REAL(DP), PARAMETER :: F1MidNum_7 = 0.19970118019791264_DP
  REAL(DP), PARAMETER :: F1MidNum_8 = -0.40317313292588625_DP
  REAL(DP), PARAMETER :: F1MidNum_9 = -0.07929667014982227_DP
  REAL(DP), PARAMETER :: F1LowDen_1 = 88756.42832317803_DP
  REAL(DP), PARAMETER :: F1LowDen_2 = 25002.319754655382_DP
  REAL(DP), PARAMETER :: F1LowDen_3 = 2389.0627723730663_DP
  REAL(DP), PARAMETER :: F1LowDen_4 = 88.37621455369276_DP
  REAL(DP), PARAMETER :: F1LowDen_5 = 1.0_DP
  REAL(DP), PARAMETER :: F1MidDen_1 = 606.075770771604_DP
  REAL(DP), PARAMETER :: F1MidDen_2 = 374.1806357435014_DP
  REAL(DP), PARAMETER :: F1MidDen_3 = 252.1367051536344_DP
  REAL(DP), PARAMETER :: F1MidDen_4 = 27.2746245830016_DP
  REAL(DP), PARAMETER :: F1MidDen_5 = -61.57766112137513_DP
  REAL(DP), PARAMETER :: F1MidDen_6 = -53.72117554363975_DP
  REAL(DP), PARAMETER :: F1MidDen_7 = -25.67845487869295_DP
  REAL(DP), PARAMETER :: F1MidDen_8 = -7.199581952015472_DP
  REAL(DP), PARAMETER :: F1MidDen_9 = -1.0_DP
  REAL(DP), PARAMETER :: F2LowNum_1 = 1914.0674818493574_DP
  REAL(DP), PARAMETER :: F2LowNum_2 = 273.0857567009814_DP
  REAL(DP), PARAMETER :: F2LowNum_3 = 8.58616102178501_DP
  REAL(DP), PARAMETER :: F2LowNum_4 = 0.01618902437637414_DP
  REAL(DP), PARAMETER :: F2MidNum_1 = 2711.4967825912886_DP
  REAL(DP), PARAMETER :: F2MidNum_2 = 1299.8546091488415_DP
  REAL(DP), PARAMETER :: F2MidNum_3 = 222.60613419789505_DP
  REAL(DP), PARAMETER :: F2MidNum_4 = 172.88185521558293_DP
  REAL(DP), PARAMETER :: F2MidNum_5 = 112.95103804068205_DP
  REAL(DP), PARAMETER :: F2MidNum_6 = 24.037648212889863_DP
  REAL(DP), PARAMETER :: F2MidNum_7 = -2.683935493338787_DP
  REAL(DP), PARAMETER :: F2MidNum_8 = -2.1407742141171995_DP
  REAL(DP), PARAMETER :: F2MidNum_9 = -0.32618829977139724_DP
  REAL(DP), PARAMETER :: F2LowDen_1 = 7656.269927397446_DP
  REAL(DP), PARAMETER :: F2LowDen_2 = 1399.3544221090663_DP
  REAL(DP), PARAMETER :: F2LowDen_3 = 72.9291529154754_DP
  REAL(DP), PARAMETER :: F2LowDen_4 = 1.0_DP
  REAL(DP), PARAMETER :: F2MidDen_1 = 2517.172665991705_DP
  REAL(DP), PARAMETER :: F2MidDen_2 = 3038.7689794575776_DP
  REAL(DP), PARAMETER :: F2MidDen_3 = 2541.782351237263_DP
  REAL(DP), PARAMETER :: F2MidDen_4 = 1428.0589853413435_DP
  REAL(DP), PARAMETER :: F2MidDen_5 = 531.6237803599613_DP
  REAL(DP), PARAMETER :: F2MidDen_6 = 122.54595216479181_DP
  REAL(DP), PARAMETER :: F2MidDen_7 = 8.39576865511505_DP
  REAL(DP), PARAMETER :: F2MidDen_8 = -3.914270209691908_DP
  REAL(DP), PARAMETER :: F2MidDen_9 = -1.0_DP

CONTAINS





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
      num = F0LowNum_1 + t * ( F0LowNum_2 + t * ( F0LowNum_3 &
           + t * ( F0LowNum_4 + t * F0LowNum_5 ) ) )

      ! Evaluate denominator polynomial using Horner's method
      den = F0LowDen_1 + t * ( F0LowDen_2 + t * ( F0LowDen_3 &
           + t * ( F0LowDen_4 + t * F0LowDen_5 ) ) )

      fd = ex * (1.0_DP - ex * (num / den))

    ELSE
      ! =======================================================================
      ! Regime 2: Transition / moderately degenerate (-2 <= x <= 0)
      ! =======================================================================
      s = -0.5_DP * x
      t = 1.0_DP - s

      ! Evaluate numerator polynomial
      num = F0MidNum_1 + t * ( F0MidNum_2 + t * ( F0MidNum_3 &
           + t * ( F0MidNum_4 + t * ( F0MidNum_5 + t * ( F0MidNum_6 &
           + t * ( F0MidNum_7 + t * ( F0MidNum_8 + t * F0MidNum_9 ) ) ) ) ) ) )

      ! Evaluate denominator polynomial
      den = F0MidDen_1 + s * ( F0MidDen_2 + s * ( F0MidDen_3 &
           + s * ( F0MidDen_4 + s * ( F0MidDen_5 + s * ( F0MidDen_6 &
           + s * ( F0MidDen_7 + s * F0MidDen_8 ) ) ) ) ) )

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
      num = F1LowNum_1 + t * ( F1LowNum_2 + t * ( F1LowNum_3 &
           + t * ( F1LowNum_4 + t * F1LowNum_5 ) ) )

      ! Evaluate denominator polynomial using Horner's method
      den = F1LowDen_1 + t * ( F1LowDen_2 + t * ( F1LowDen_3 &
           + t * ( F1LowDen_4 + t * F1LowDen_5 ) ) )

      fd = ex * (1.0_DP - ex * (num / den))

    ELSE
      ! =======================================================================
      ! Regime 2: Transition / moderately degenerate (-2 <= x <= 0)
      ! =======================================================================
      s = -0.5_DP * x
      t = 1.0_DP - s

      ! Evaluate numerator polynomial
      num = F1MidNum_1 + t * ( F1MidNum_2 + t * ( F1MidNum_3 &
           + t * ( F1MidNum_4 + t * ( F1MidNum_5 + t * ( F1MidNum_6 &
           + t * ( F1MidNum_7 + t * ( F1MidNum_8 + t * F1MidNum_9 ) ) ) ) ) ) )

      ! Evaluate denominator polynomial
      den = F1MidDen_1 + s * ( F1MidDen_2 + s * ( F1MidDen_3 &
           + s * ( F1MidDen_4 + s * ( F1MidDen_5 + s * ( F1MidDen_6 &
           + s * ( F1MidDen_7 + s * ( F1MidDen_8 + s * F1MidDen_9 ) ) ) ) ) ) )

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
      num = F2LowNum_1 + t * ( F2LowNum_2 + t * ( F2LowNum_3 &
           + t * F2LowNum_4 ) )

      ! Evaluate denominator polynomial using Horner's method
      den = F2LowDen_1 + t * ( F2LowDen_2 + t * ( F2LowDen_3 &
           + t * F2LowDen_4 ) )

      fd = ex * (2.0_DP - ex * (num / den))

    ELSE
      ! =======================================================================
      ! Regime 2: Transition / moderately degenerate (-2 <= x <= 0)
      ! =======================================================================
      s = -0.5_DP * x
      t = 1.0_DP - s

      ! Evaluate numerator polynomial
      num = F2MidNum_1 + t * ( F2MidNum_2 + t * ( F2MidNum_3 &
           + t * ( F2MidNum_4 + t * ( F2MidNum_5 + t * ( F2MidNum_6 &
           + t * ( F2MidNum_7 + t * ( F2MidNum_8 + t * F2MidNum_9 ) ) ) ) ) ) )

      ! Evaluate denominator polynomial
      den = F2MidDen_1 + s * ( F2MidDen_2 + s * ( F2MidDen_3 &
           + s * ( F2MidDen_4 + s * ( F2MidDen_5 + s * ( F2MidDen_6 &
           + s * ( F2MidDen_7 + s * ( F2MidDen_8 + s * F2MidDen_9 ) ) ) ) ) ) )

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

    IF( x <= FD_Series4Cut )THEN
      ex = EXP( x )
      F0 = ex * ( 1.0_DP + ex * ( FD_C0_2 + ex * ( FD_C0_3 + ex * FD_C0_4 ) ) )
      F1 = ex * ( 1.0_DP + ex * ( FD_C1_2 + ex * ( FD_C1_3 + ex * FD_C1_4 ) ) )
      F2 = ex * ( 2.0_DP + ex * ( FD_C2_2 + ex * ( FD_C2_3 + ex * FD_C2_4 ) ) )
    ELSE IF( x < -2.0_DP )THEN
      ex = EXP( x )
      F0 = ex * ( 1.0_DP + ex * ( FD_P0_1 + ex * ( FD_P0_2 + ex * ( FD_P0_3 &
           + ex * ( FD_P0_4 + ex * ( FD_P0_5 + ex * ( FD_P0_6 + ex * ( FD_P0_7 &
           + ex * ( FD_P0_8 + ex * ( FD_P0_9 + ex * FD_P0_10 ) ) ) ) ) ) ) ) ) )
      F1 = ex * ( 1.0_DP + ex * ( FD_P1_1 + ex * ( FD_P1_2 + ex * ( FD_P1_3 &
           + ex * ( FD_P1_4 + ex * ( FD_P1_5 + ex * ( FD_P1_6 + ex * ( FD_P1_7 &
           + ex * ( FD_P1_8 + ex * ( FD_P1_9 + ex * FD_P1_10 ) ) ) ) ) ) ) ) ) )
      F2 = ex * ( 2.0_DP + ex * ( FD_P2_1 + ex * ( FD_P2_2 + ex * ( FD_P2_3 &
           + ex * ( FD_P2_4 + ex * ( FD_P2_5 + ex * ( FD_P2_6 + ex * ( FD_P2_7 &
           + ex * ( FD_P2_8 + ex * FD_P2_9 ) ) ) ) ) ) ) ) )
    ELSE
      s = -0.5_DP * x
      t = 1.0_DP - s

      n0 = F0MidNum_1 + t * ( F0MidNum_2 + t * ( F0MidNum_3 &
           + t * ( F0MidNum_4 + t * ( F0MidNum_5 + t * ( F0MidNum_6 &
           + t * ( F0MidNum_7 + t * ( F0MidNum_8 + t * F0MidNum_9 ) ) ) ) ) ) )
      d0 = F0MidDen_1 + s * ( F0MidDen_2 + s * ( F0MidDen_3 &
           + s * ( F0MidDen_4 + s * ( F0MidDen_5 + s * ( F0MidDen_6 &
           + s * ( F0MidDen_7 + s * F0MidDen_8 ) ) ) ) ) )

      n1 = F1MidNum_1 + t * ( F1MidNum_2 + t * ( F1MidNum_3 &
           + t * ( F1MidNum_4 + t * ( F1MidNum_5 + t * ( F1MidNum_6 &
           + t * ( F1MidNum_7 + t * ( F1MidNum_8 + t * F1MidNum_9 ) ) ) ) ) ) )
      d1 = F1MidDen_1 + s * ( F1MidDen_2 + s * ( F1MidDen_3 &
           + s * ( F1MidDen_4 + s * ( F1MidDen_5 + s * ( F1MidDen_6 &
           + s * ( F1MidDen_7 + s * ( F1MidDen_8 + s * F1MidDen_9 ) ) ) ) ) ) )

      n2 = F2MidNum_1 + t * ( F2MidNum_2 + t * ( F2MidNum_3 &
           + t * ( F2MidNum_4 + t * ( F2MidNum_5 + t * ( F2MidNum_6 &
           + t * ( F2MidNum_7 + t * ( F2MidNum_8 + t * F2MidNum_9 ) ) ) ) ) ) )
      d2 = F2MidDen_1 + s * ( F2MidDen_2 + s * ( F2MidDen_3 &
           + s * ( F2MidDen_4 + s * ( F2MidDen_5 + s * ( F2MidDen_6 &
           + s * ( F2MidDen_7 + s * ( F2MidDen_8 + s * F2MidDen_9 ) ) ) ) ) ) )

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

    IF( x <= FD_Series4Cut )THEN
      ex = EXP( x )
      F0 = ex * ( 1.0_DP + ex * ( FD_C0_2 + ex * ( FD_C0_3 + ex * FD_C0_4 ) ) )
      F1 = ex * ( 1.0_DP + ex * ( FD_C1_2 + ex * ( FD_C1_3 + ex * FD_C1_4 ) ) )
    ELSE IF( x < -2.0_DP )THEN
      ex = EXP( x )
      F0 = ex * ( 1.0_DP + ex * ( FD_P0_1 + ex * ( FD_P0_2 + ex * ( FD_P0_3 &
           + ex * ( FD_P0_4 + ex * ( FD_P0_5 + ex * ( FD_P0_6 + ex * ( FD_P0_7 &
           + ex * ( FD_P0_8 + ex * ( FD_P0_9 + ex * FD_P0_10 ) ) ) ) ) ) ) ) ) )
      F1 = ex * ( 1.0_DP + ex * ( FD_P1_1 + ex * ( FD_P1_2 + ex * ( FD_P1_3 &
           + ex * ( FD_P1_4 + ex * ( FD_P1_5 + ex * ( FD_P1_6 + ex * ( FD_P1_7 &
           + ex * ( FD_P1_8 + ex * ( FD_P1_9 + ex * FD_P1_10 ) ) ) ) ) ) ) ) ) )
    ELSE
      s = -0.5_DP * x
      t = 1.0_DP - s

      n0 = F0MidNum_1 + t * ( F0MidNum_2 + t * ( F0MidNum_3 &
           + t * ( F0MidNum_4 + t * ( F0MidNum_5 + t * ( F0MidNum_6 &
           + t * ( F0MidNum_7 + t * ( F0MidNum_8 + t * F0MidNum_9 ) ) ) ) ) ) )
      d0 = F0MidDen_1 + s * ( F0MidDen_2 + s * ( F0MidDen_3 &
           + s * ( F0MidDen_4 + s * ( F0MidDen_5 + s * ( F0MidDen_6 &
           + s * ( F0MidDen_7 + s * F0MidDen_8 ) ) ) ) ) )

      n1 = F1MidNum_1 + t * ( F1MidNum_2 + t * ( F1MidNum_3 &
           + t * ( F1MidNum_4 + t * ( F1MidNum_5 + t * ( F1MidNum_6 &
           + t * ( F1MidNum_7 + t * ( F1MidNum_8 + t * F1MidNum_9 ) ) ) ) ) ) )
      d1 = F1MidDen_1 + s * ( F1MidDen_2 + s * ( F1MidDen_3 &
           + s * ( F1MidDen_4 + s * ( F1MidDen_5 + s * ( F1MidDen_6 &
           + s * ( F1MidDen_7 + s * ( F1MidDen_8 + s * F1MidDen_9 ) ) ) ) ) ) )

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


  PURE SUBROUTINE F012z_Pair_Fast( y1, y2, xi, ExNegAbsXi, dF0, dF1, dF2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Register-only (zero stack-array) evaluator of dF_k = F_k(y2) - F_k(y1) for k=0,1,2
    ! reusing caller-computed xi = y2 - y1 and ExNegAbsXi = exp(-|xi|). Gives GPU device
    ! threads and scalar paths the same single-EXP sharing, single-side dominance bypass,
    ! and degree-4/6 Dirichlet fast paths as F012z_Pair_Row_Fukushima.
    REAL(DP), INTENT(IN)  :: y1, y2, xi, ExNegAbsXi
    REAL(DP), INTENT(OUT) :: dF0, dF1, dF2

    REAL(DP), PARAMETER :: SingleSideDominanceGap = 42.0_DP
    REAL(DP) :: ex1, ex2, f0a, f1a, f2a, f0b, f1b, f2b

    IF( y1 < FD_UnderflowCut .AND. y2 < FD_UnderflowCut )THEN
      dF0 = 0.0_DP
      dF1 = 0.0_DP
      dF2 = 0.0_DP
      RETURN
    END IF

    IF( y1 <= FD_BoltzmannCut .AND. y2 <= FD_BoltzmannCut )THEN
      IF( xi >= 0.0_DP )THEN
        ex2 = MERGE( EXP( MAX( y2, FD_UnderflowCut ) ), 0.0_DP, y2 >= FD_UnderflowCut )
        ex1 = ex2 * ( 1.0_DP - ExNegAbsXi )
        dF0 = ex1
        dF1 = ex1
        dF2 = 2.0_DP * ex1
      ELSE
        ex1 = MERGE( EXP( MAX( y1, FD_UnderflowCut ) ), 0.0_DP, y1 >= FD_UnderflowCut )
        ex2 = ex1 * ( ExNegAbsXi - 1.0_DP )
        dF0 = ex2
        dF1 = ex2
        dF2 = 2.0_DP * ex2
      END IF
      RETURN
    END IF

    IF( y1 >= FD_DegenerateCut .AND. y2 >= FD_DegenerateCut )THEN
      dF0 = xi
      dF1 = 0.5_DP * xi * ( y1 + y2 )
      dF2 = xi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * ( y1 * y1 + y1 * y2 + y2 * y2 ) )
      RETURN
    END IF

    IF( y1 < -2.0_DP .AND. y2 < -2.0_DP )THEN
      IF( xi >= 0.0_DP )THEN
        ex2 = MERGE( EXP( MAX( y2, FD_UnderflowCut ) ), 0.0_DP, y2 >= FD_UnderflowCut )
        IF( y2 <= FD_Series4Cut )THEN
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) )
        ELSE IF( y2 <= FD_Series6Cut )THEN
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * ( FD_C0_4 + ex2 * ( FD_C0_5 + ex2 * FD_C0_6 ) ) ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * ( FD_C1_4 + ex2 * ( FD_C1_5 + ex2 * FD_C1_6 ) ) ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * ( FD_C2_4 + ex2 * ( FD_C2_5 + ex2 * FD_C2_6 ) ) ) ) )
        ELSE
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
              + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
              + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
              + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
        END IF
        IF( xi >= FD_LargeXiCut )THEN
          dF0 = f0b; dF1 = f1b; dF2 = f2b
          RETURN
        END IF
        ex1 = ex2 * ExNegAbsXi
        IF( y1 <= FD_BoltzmannCut )THEN
          f0a = ex1; f1a = ex1; f2a = 2.0_DP * ex1
        ELSE IF( y1 <= FD_Series4Cut )THEN
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
        ELSE IF( y1 <= FD_Series6Cut )THEN
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * ( FD_C0_4 + ex1 * ( FD_C0_5 + ex1 * FD_C0_6 ) ) ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * ( FD_C1_4 + ex1 * ( FD_C1_5 + ex1 * FD_C1_6 ) ) ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * ( FD_C2_4 + ex1 * ( FD_C2_5 + ex1 * FD_C2_6 ) ) ) ) )
        ELSE
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
              + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
              + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
              + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
        END IF
        dF0 = f0b - f0a
        dF1 = f1b - f1a
        dF2 = f2b - f2a
      ELSE
        ex1 = MERGE( EXP( MAX( y1, FD_UnderflowCut ) ), 0.0_DP, y1 >= FD_UnderflowCut )
        IF( y1 <= FD_Series4Cut )THEN
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
        ELSE IF( y1 <= FD_Series6Cut )THEN
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * ( FD_C0_4 + ex1 * ( FD_C0_5 + ex1 * FD_C0_6 ) ) ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * ( FD_C1_4 + ex1 * ( FD_C1_5 + ex1 * FD_C1_6 ) ) ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * ( FD_C2_4 + ex1 * ( FD_C2_5 + ex1 * FD_C2_6 ) ) ) ) )
        ELSE
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
              + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
              + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
              + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
        END IF
        IF( -xi >= FD_LargeXiCut )THEN
          dF0 = -f0a; dF1 = -f1a; dF2 = -f2a
          RETURN
        END IF
        ex2 = ex1 * ExNegAbsXi
        IF( y2 <= FD_BoltzmannCut )THEN
          f0b = ex2; f1b = ex2; f2b = 2.0_DP * ex2
        ELSE IF( y2 <= FD_Series4Cut )THEN
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) )
        ELSE IF( y2 <= FD_Series6Cut )THEN
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * ( FD_C0_4 + ex2 * ( FD_C0_5 + ex2 * FD_C0_6 ) ) ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * ( FD_C1_4 + ex2 * ( FD_C1_5 + ex2 * FD_C1_6 ) ) ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * ( FD_C2_4 + ex2 * ( FD_C2_5 + ex2 * FD_C2_6 ) ) ) ) )
        ELSE
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
              + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
              + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
              + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
        END IF
        dF0 = f0b - f0a
        dF1 = f1b - f1a
        dF2 = f2b - f2a
      END IF
      RETURN
    END IF

    IF( y1 > 2.0_DP .AND. y2 > 2.0_DP )THEN
      IF( xi >= 0.0_DP )THEN
        ex1 = MERGE( EXP( -y1 ), 0.0_DP, y1 < FD_DegenerateCut )
        ex2 = ex1 * ExNegAbsXi
      ELSE
        ex2 = MERGE( EXP( -y2 ), 0.0_DP, y2 < FD_DegenerateCut )
        ex1 = ex2 * ExNegAbsXi
      END IF
      IF( y1 >= -FD_Series4Cut .AND. y2 >= -FD_Series4Cut )THEN
        f0a = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
        f1a = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
        f2a = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
        f0b = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) )
        f1b = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) )
        f2b = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) )
      ELSE
        f0a = ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
            + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
        f1a = ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
            + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
        f2a = ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
            + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
        f0b = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
            + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
        f1b = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
            + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
        f2b = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
            + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
      END IF
      dF0 = xi + ( f0b - f0a )
      dF1 = 0.5_DP * xi * ( y1 + y2 ) - ( f1b - f1a )
      dF2 = xi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * ( y1 * y1 + y1 * y2 + y2 * y2 ) ) + ( f2b - f2a )
      RETURN
    END IF

    IF( y1 < FD_UnderflowCut .OR. y1 <= MIN( 0.0_DP, y2 ) - SingleSideDominanceGap )THEN
      CALL F012z_Fukushima( y2, dF0, dF1, dF2 )
    ELSE IF( y2 < FD_UnderflowCut .OR. y2 <= MIN( 0.0_DP, y1 ) - SingleSideDominanceGap )THEN
      CALL F012z_Fukushima( y1, f0a, f1a, f2a )
      dF0 = -f0a
      dF1 = -f1a
      dF2 = -f2a
    ELSE
      CALL F012z_Fukushima( y1, f0a, f1a, f2a )
      CALL F012z_Fukushima( y2, f0b, f1b, f2b )
      dF0 = f0b - f0a
      dF1 = f1b - f1a
      dF2 = f2b - f2a
    END IF
  END SUBROUTINE F012z_Pair_Fast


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

    INTEGER, PARAMETER :: nRowBufMax = 64
    INTEGER  :: i
    REAL(DP) :: yMin, yMax, yi, ex, t, s, y2, ex_v(nRowBufMax)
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

    ! Regime D0: Entire row in negative 4-term Dirichlet series (-38 < y <= -12):
    ! precompute EXP into ex_v so the Horner pass vectorizes cleanly without libm calls.
    IF( yMax <= FD_Series4Cut .AND. n <= nRowBufMax )THEN
      IF( yMin >= FD_UnderflowCut )THEN
        DO i = 1, n
          ex_v(i) = EXP( y(i) )
        END DO
      ELSE
        DO i = 1, n
          yi      = y(i)
          ex_v(i) = MERGE( EXP( MAX( yi, FD_UnderflowCut ) ), 0.0_DP, yi >= FD_UnderflowCut )
        END DO
      END IF
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(ex)
#endif
      DO i = 1, n
        ex    = ex_v(i)
        F0(i) = ex * ( 1.0_DP + ex * ( FD_C0_2 + ex * ( FD_C0_3 + ex * FD_C0_4 ) ) )
        F1(i) = ex * ( 1.0_DP + ex * ( FD_C1_2 + ex * ( FD_C1_3 + ex * FD_C1_4 ) ) )
        F2(i) = ex * ( 2.0_DP + ex * ( FD_C2_2 + ex * ( FD_C2_3 + ex * FD_C2_4 ) ) )
      END DO
      RETURN
    END IF

    ! Regime D1: Entire row in negative 6-term Dirichlet series (-12 < y <= -6):
    ! exp(-6)^6 / 7 <= 3.4e-17 (< 0.31 ULP), halving polynomial FMAs vs degree-10.
    IF( yMax <= FD_Series6Cut .AND. n <= nRowBufMax )THEN
      IF( yMin >= FD_UnderflowCut )THEN
        DO i = 1, n
          ex_v(i) = EXP( y(i) )
        END DO
      ELSE
        DO i = 1, n
          yi      = y(i)
          ex_v(i) = MERGE( EXP( MAX( yi, FD_UnderflowCut ) ), 0.0_DP, yi >= FD_UnderflowCut )
        END DO
      END IF
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(ex)
#endif
      DO i = 1, n
        ex    = ex_v(i)
        F0(i) = ex * ( 1.0_DP + ex * ( FD_C0_2 + ex * ( FD_C0_3 + ex * ( FD_C0_4 + ex * ( FD_C0_5 + ex * FD_C0_6 ) ) ) ) )
        F1(i) = ex * ( 1.0_DP + ex * ( FD_C1_2 + ex * ( FD_C1_3 + ex * ( FD_C1_4 + ex * ( FD_C1_5 + ex * FD_C1_6 ) ) ) ) )
        F2(i) = ex * ( 2.0_DP + ex * ( FD_C2_2 + ex * ( FD_C2_3 + ex * ( FD_C2_4 + ex * ( FD_C2_5 + ex * FD_C2_6 ) ) ) ) )
      END DO
      RETURN
    END IF

    ! Regime E0: Entire row in positive 4-term Dirichlet series (12 <= y < 46):
    ! split EXP out so the Horner + Sommerfeld reflection pass vectorizes cleanly.
    IF( yMin >= -FD_Series4Cut .AND. yMax < FD_DegenerateCut .AND. n <= nRowBufMax )THEN
      DO i = 1, n
        ex_v(i) = EXP( -y(i) )
      END DO
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(yi, y2, ex)
#endif
      DO i = 1, n
        yi    = y(i)
        y2    = yi * yi
        ex    = ex_v(i)
        F0(i) = ex * ( 1.0_DP + ex * ( FD_C0_2 + ex * ( FD_C0_3 + ex * FD_C0_4 ) ) ) + yi
        F1(i) = -ex * ( 1.0_DP + ex * ( FD_C1_2 + ex * ( FD_C1_3 + ex * FD_C1_4 ) ) ) + PI_SQ_OVER_6_FD + 0.5_DP * y2
        F2(i) = ex * ( 2.0_DP + ex * ( FD_C2_2 + ex * ( FD_C2_3 + ex * FD_C2_4 ) ) ) &
                + yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 )
      END DO
      RETURN
    END IF

    ! Regime D: Entire row in negative Regime 1 (y < -2): split EXP + SIMD Horner.
    IF( yMax < -2.0_DP .AND. n <= nRowBufMax )THEN
      IF( yMin >= FD_UnderflowCut )THEN
        DO i = 1, n
          ex_v(i) = EXP( y(i) )
        END DO
      ELSE
        DO i = 1, n
          yi      = y(i)
          ex_v(i) = MERGE( EXP( MAX( yi, FD_UnderflowCut ) ), 0.0_DP, yi >= FD_UnderflowCut )
        END DO
      END IF
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(ex)
#endif
      DO i = 1, n
        ex    = ex_v(i)
        F0(i) = ex * ( 1.0_DP + ex * ( FD_P0_1 + ex * ( FD_P0_2 + ex * ( FD_P0_3 + ex * ( FD_P0_4 &
              + ex * ( FD_P0_5 + ex * ( FD_P0_6 + ex * ( FD_P0_7 + ex * ( FD_P0_8 + ex * ( FD_P0_9 + ex * FD_P0_10 ) ) ) ) ) ) ) ) ) )
        F1(i) = ex * ( 1.0_DP + ex * ( FD_P1_1 + ex * ( FD_P1_2 + ex * ( FD_P1_3 + ex * ( FD_P1_4 &
              + ex * ( FD_P1_5 + ex * ( FD_P1_6 + ex * ( FD_P1_7 + ex * ( FD_P1_8 + ex * ( FD_P1_9 + ex * FD_P1_10 ) ) ) ) ) ) ) ) ) )
        F2(i) = ex * ( 2.0_DP + ex * ( FD_P2_1 + ex * ( FD_P2_2 + ex * ( FD_P2_3 + ex * ( FD_P2_4 &
              + ex * ( FD_P2_5 + ex * ( FD_P2_6 + ex * ( FD_P2_7 + ex * ( FD_P2_8 + ex * FD_P2_9 ) ) ) ) ) ) ) ) )
      END DO
      RETURN
    END IF

    ! Regime E: Entire row in positive Regime 1 (y > 2): split EXP + SIMD Horner.
    IF( yMin > 2.0_DP .AND. n <= nRowBufMax )THEN
      DO i = 1, n
        yi = y(i)
        IF( yi < FD_DegenerateCut )THEN
          ex_v(i) = EXP( -yi )
        ELSE
          ex_v(i) = 0.0_DP
        END IF
      END DO
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(yi, y2, ex)
#endif
      DO i = 1, n
        yi    = y(i)
        y2    = yi * yi
        ex    = ex_v(i)
        F0(i) = ex * ( 1.0_DP + ex * ( FD_P0_1 + ex * ( FD_P0_2 + ex * ( FD_P0_3 + ex * ( FD_P0_4 &
              + ex * ( FD_P0_5 + ex * ( FD_P0_6 + ex * ( FD_P0_7 + ex * ( FD_P0_8 + ex * ( FD_P0_9 + ex * FD_P0_10 ) ) ) ) ) ) ) ) ) ) + yi
        F1(i) = -ex * ( 1.0_DP + ex * ( FD_P1_1 + ex * ( FD_P1_2 + ex * ( FD_P1_3 + ex * ( FD_P1_4 &
              + ex * ( FD_P1_5 + ex * ( FD_P1_6 + ex * ( FD_P1_7 + ex * ( FD_P1_8 + ex * ( FD_P1_9 + ex * FD_P1_10 ) ) ) ) ) ) ) ) ) ) &
              + PI_SQ_OVER_6_FD + 0.5_DP * y2
        F2(i) = ex * ( 2.0_DP + ex * ( FD_P2_1 + ex * ( FD_P2_2 + ex * ( FD_P2_3 + ex * ( FD_P2_4 &
              + ex * ( FD_P2_5 + ex * ( FD_P2_6 + ex * ( FD_P2_7 + ex * ( FD_P2_8 + ex * FD_P2_9 ) ) ) ) ) ) ) ) ) &
              + yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 )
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

        n0 = F0MidNum_1 + t * ( F0MidNum_2 + t * ( F0MidNum_3 &
             + t * ( F0MidNum_4 + t * ( F0MidNum_5 + t * ( F0MidNum_6 &
             + t * ( F0MidNum_7 + t * ( F0MidNum_8 + t * F0MidNum_9 ) ) ) ) ) ) )
        d0 = F0MidDen_1 + s * ( F0MidDen_2 + s * ( F0MidDen_3 &
             + s * ( F0MidDen_4 + s * ( F0MidDen_5 + s * ( F0MidDen_6 &
             + s * ( F0MidDen_7 + s * F0MidDen_8 ) ) ) ) ) )

        n1 = F1MidNum_1 + t * ( F1MidNum_2 + t * ( F1MidNum_3 &
             + t * ( F1MidNum_4 + t * ( F1MidNum_5 + t * ( F1MidNum_6 &
             + t * ( F1MidNum_7 + t * ( F1MidNum_8 + t * F1MidNum_9 ) ) ) ) ) ) )
        d1 = F1MidDen_1 + s * ( F1MidDen_2 + s * ( F1MidDen_3 &
             + s * ( F1MidDen_4 + s * ( F1MidDen_5 + s * ( F1MidDen_6 &
             + s * ( F1MidDen_7 + s * ( F1MidDen_8 + s * F1MidDen_9 ) ) ) ) ) ) )

        n2 = F2MidNum_1 + t * ( F2MidNum_2 + t * ( F2MidNum_3 &
             + t * ( F2MidNum_4 + t * ( F2MidNum_5 + t * ( F2MidNum_6 &
             + t * ( F2MidNum_7 + t * ( F2MidNum_8 + t * F2MidNum_9 ) ) ) ) ) ) )
        d2 = F2MidDen_1 + s * ( F2MidDen_2 + s * ( F2MidDen_3 &
             + s * ( F2MidDen_4 + s * ( F2MidDen_5 + s * ( F2MidDen_6 &
             + s * ( F2MidDen_7 + s * ( F2MidDen_8 + s * F2MidDen_9 ) ) ) ) ) ) )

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

    ! Regime G: Mixed-sign / straddling row. First compute EXP only for nodes that
    ! actually need it (|y| > 2, y >= -745, y < 46), then run one branchless SIMD
    ! Horner pass over all n nodes, and patch |y| <= 2 only if any node lies in [-2, 2].
    IF( n <= nRowBufMax )THEN
      DO i = 1, n
        yi = y(i)
        IF( yi < -2.0_DP .AND. yi >= FD_UnderflowCut )THEN
          ex_v(i) = EXP( yi )
        ELSE IF( yi > 2.0_DP .AND. yi < FD_DegenerateCut )THEN
          ex_v(i) = EXP( -yi )
        ELSE
          ex_v(i) = 0.0_DP
        END IF
      END DO
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(yi, y2, ex, n0, n1, n2)
#endif
      DO i = 1, n
        yi = y(i)
        ex = ex_v(i)
        n0 = ex * ( 1.0_DP + ex * ( FD_P0_1 + ex * ( FD_P0_2 + ex * ( FD_P0_3 + ex * ( FD_P0_4 &
           + ex * ( FD_P0_5 + ex * ( FD_P0_6 + ex * ( FD_P0_7 + ex * ( FD_P0_8 + ex * ( FD_P0_9 + ex * FD_P0_10 ) ) ) ) ) ) ) ) ) )
        n1 = ex * ( 1.0_DP + ex * ( FD_P1_1 + ex * ( FD_P1_2 + ex * ( FD_P1_3 + ex * ( FD_P1_4 &
           + ex * ( FD_P1_5 + ex * ( FD_P1_6 + ex * ( FD_P1_7 + ex * ( FD_P1_8 + ex * ( FD_P1_9 + ex * FD_P1_10 ) ) ) ) ) ) ) ) ) )
        n2 = ex * ( 2.0_DP + ex * ( FD_P2_1 + ex * ( FD_P2_2 + ex * ( FD_P2_3 + ex * ( FD_P2_4 &
           + ex * ( FD_P2_5 + ex * ( FD_P2_6 + ex * ( FD_P2_7 + ex * ( FD_P2_8 + ex * FD_P2_9 ) ) ) ) ) ) ) ) )
        y2 = yi * yi
        F0(i) = MERGE( n0 + yi, n0, yi > 0.0_DP )
        F1(i) = MERGE( -n1 + PI_SQ_OVER_6_FD + 0.5_DP * y2, n1, yi > 0.0_DP )
        F2(i) = MERGE( n2 + yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 ), n2, yi > 0.0_DP )
      END DO
      IF( yMin <= 2.0_DP .AND. yMax >= -2.0_DP )THEN
        DO i = 1, n
          yi = y(i)
          IF( ABS( yi ) <= 2.0_DP )THEN
            s = 0.5_DP * ABS( yi )
            t = 1.0_DP - s
            n0 = F0MidNum_1 + t * ( F0MidNum_2 + t * ( F0MidNum_3 &
                 + t * ( F0MidNum_4 + t * ( F0MidNum_5 + t * ( F0MidNum_6 &
                 + t * ( F0MidNum_7 + t * ( F0MidNum_8 + t * F0MidNum_9 ) ) ) ) ) ) )
            d0 = F0MidDen_1 + s * ( F0MidDen_2 + s * ( F0MidDen_3 &
                 + s * ( F0MidDen_4 + s * ( F0MidDen_5 + s * ( F0MidDen_6 &
                 + s * ( F0MidDen_7 + s * F0MidDen_8 ) ) ) ) ) )
            n1 = F1MidNum_1 + t * ( F1MidNum_2 + t * ( F1MidNum_3 &
                 + t * ( F1MidNum_4 + t * ( F1MidNum_5 + t * ( F1MidNum_6 &
                 + t * ( F1MidNum_7 + t * ( F1MidNum_8 + t * F1MidNum_9 ) ) ) ) ) ) )
            d1 = F1MidDen_1 + s * ( F1MidDen_2 + s * ( F1MidDen_3 &
                 + s * ( F1MidDen_4 + s * ( F1MidDen_5 + s * ( F1MidDen_6 &
                 + s * ( F1MidDen_7 + s * ( F1MidDen_8 + s * F1MidDen_9 ) ) ) ) ) ) )
            n2 = F2MidNum_1 + t * ( F2MidNum_2 + t * ( F2MidNum_3 &
                 + t * ( F2MidNum_4 + t * ( F2MidNum_5 + t * ( F2MidNum_6 &
                 + t * ( F2MidNum_7 + t * ( F2MidNum_8 + t * F2MidNum_9 ) ) ) ) ) ) )
            d2 = F2MidDen_1 + s * ( F2MidDen_2 + s * ( F2MidDen_3 &
                 + s * ( F2MidDen_4 + s * ( F2MidDen_5 + s * ( F2MidDen_6 &
                 + s * ( F2MidDen_7 + s * ( F2MidDen_8 + s * F2MidDen_9 ) ) ) ) ) ) )
            d01   = d0 * d1
            inv_d = 1.0_DP / ( d01 * d2 )
            n0    = n0 * ( d1 * d2 ) * inv_d
            n1    = n1 * ( d0 * d2 ) * inv_d
            n2    = n2 * d01 * inv_d
            y2    = yi * yi
            F0(i) = MERGE( n0 + yi, n0, yi > 0.0_DP )
            F1(i) = MERGE( -n1 + PI_SQ_OVER_6_FD + 0.5_DP * y2, n1, yi > 0.0_DP )
            F2(i) = MERGE( n2 + yi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * y2 ), n2, yi > 0.0_DP )
          END IF
        END DO
      END IF
    ELSE
      DO i = 1, n
        CALL F012z_Fukushima( y(i), F0(i), F1(i), F2(i) )
      END DO
    END IF

  END SUBROUTINE F012z_Row_Fukushima


  PURE SUBROUTINE F012z_Pair_Row_Fukushima( n, y1, y2, xi, dF0, dF1, dF2, ExNegAbsXi_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluates dF_k(i) = F_k(y2(i)) - F_k(y1(i)) for i = 1..n in one batched call,
    ! sharing a single EXP per angular node via exp(-|xi|) <= 1 whenever y1(i) and
    ! y2(i) share sign with |y| > 2 (zero overflow risk for all xi = y2 - y1).
    ! When ExNegAbsXi_Option is supplied by the caller, reuses exp(-|xi|) directly.
    INTEGER,  INTENT(IN)  :: n
    REAL(DP), INTENT(IN)  :: y1(n), y2(n), xi
    REAL(DP), INTENT(OUT) :: dF0(n), dF1(n), dF2(n)
    REAL(DP), INTENT(IN), OPTIONAL :: ExNegAbsXi_Option

    INTEGER,  PARAMETER :: nPairBufMax = 64
    REAL(DP), PARAMETER :: SingleSideDominanceGap = 42.0_DP ! 2*exp(-42) ~ 1.15e-18 < 0.01 ULP of F_k(0) >= ln(2)
    REAL(DP) :: y1Min, y1Max, y2Min, y2Max, ex_mabsxi, ex1, ex2, t1, t2
    REAL(DP) :: n0, d0, n1, d1, n2, d2, d01, inv_d, f0a, f1a, f2a, f0b, f1b, f2b
    REAL(DP) :: y1i, y2i, y1sq, y2sq
    REAL(DP) :: f0a_v(nPairBufMax), f1a_v(nPairBufMax), f2a_v(nPairBufMax)
    REAL(DP) :: f0b_v(nPairBufMax), f1b_v(nPairBufMax), f2b_v(nPairBufMax)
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

    ! Fast path 0b: Both y1 and y2 strictly in pure Boltzmann tail (<= -38):
    ! F_0(y) = F_1(y) = exp(y), F_2(y) = 2*exp(y) to < 0.5 ULP; zero polynomials.
    IF( y1Max <= FD_BoltzmannCut .AND. y2Max <= FD_BoltzmannCut )THEN
      IF( PRESENT( ExNegAbsXi_Option ) )THEN
        ex_mabsxi = ExNegAbsXi_Option
      ELSE
        ex_mabsxi = MERGE( EXP( -ABS( xi ) ), 0.0_DP, ABS( xi ) <= 745.0_DP )
      END IF
      IF( xi >= 0.0_DP )THEN
        DO i = 1, n
          y2i    = y2(i)
          ex2    = MERGE( EXP( MAX( y2i, FD_UnderflowCut ) ), 0.0_DP, y2i >= FD_UnderflowCut )
          ex1    = ex2 * ( 1.0_DP - ex_mabsxi )
          dF0(i) = ex1
          dF1(i) = ex1
          dF2(i) = 2.0_DP * ex1
        END DO
      ELSE
        DO i = 1, n
          y1i    = y1(i)
          ex1    = MERGE( EXP( MAX( y1i, FD_UnderflowCut ) ), 0.0_DP, y1i >= FD_UnderflowCut )
          ex2    = ex1 * ( ex_mabsxi - 1.0_DP )
          dF0(i) = ex2
          dF1(i) = ex2
          dF2(i) = 2.0_DP * ex2
        END DO
      END IF
      RETURN
    END IF

    ! Fast path 1: Both y1 and y2 strictly negative (< -2) with n <= nPairBufMax.
    ! Precomputes the single dominant EXP per node into f0a_v(1:n) so all subsequent
    ! Horner loops vectorize cleanly, uses single-side bypass when |xi| >= 40
    ! (exp(-40) = 4.25e-18 < 0.04 ULP of dominant side), and selects exact
    ! degree-4 (<= -12), degree-6 (<= -6), or degree-10 (< -2) polynomials.
    IF( y1Max < -2.0_DP .AND. y2Max < -2.0_DP .AND. n <= nPairBufMax )THEN
      IF( ABS( xi ) < FD_LargeXiCut )THEN
        IF( PRESENT( ExNegAbsXi_Option ) )THEN
          ex_mabsxi = ExNegAbsXi_Option
        ELSE
          ex_mabsxi = EXP( -ABS( xi ) )
        END IF
      ELSE
        ex_mabsxi = 0.0_DP
      END IF
      IF( xi >= 0.0_DP )THEN
        IF( y2Min >= FD_UnderflowCut )THEN
          DO i = 1, n
            f0a_v(i) = EXP( y2(i) )
          END DO
        ELSE
          DO i = 1, n
            y2i      = y2(i)
            f0a_v(i) = MERGE( EXP( MAX( y2i, FD_UnderflowCut ) ), 0.0_DP, y2i >= FD_UnderflowCut )
          END DO
        END IF
        IF( xi >= FD_LargeXiCut )THEN
          ! Smaller side F_k(y1) <= exp(-40) * F_k(y2) < 0.04 ULP: single-side only.
          IF( y2Max <= FD_Series4Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD PRIVATE(ex2)
#endif
            DO i = 1, n
              ex2    = f0a_v(i)
              dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) )
              dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) )
              dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) )
            END DO
          ELSE IF( y2Max <= FD_Series6Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD PRIVATE(ex2)
#endif
            DO i = 1, n
              ex2    = f0a_v(i)
              dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * ( FD_C0_4 + ex2 * ( FD_C0_5 + ex2 * FD_C0_6 ) ) ) ) )
              dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * ( FD_C1_4 + ex2 * ( FD_C1_5 + ex2 * FD_C1_6 ) ) ) ) )
              dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * ( FD_C2_4 + ex2 * ( FD_C2_5 + ex2 * FD_C2_6 ) ) ) ) )
            END DO
          ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD PRIVATE(ex2)
#endif
            DO i = 1, n
              ex2    = f0a_v(i)
              dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
                     + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
              dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
                     + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
              dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
                     + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
            END DO
          END IF
        ELSE IF( y2Max <= FD_Series4Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex2    = f0a_v(i)
            ex1    = ex2 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) ) &
                   - ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
          END DO
        ELSE IF( y2Max <= FD_Series6Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex2    = f0a_v(i)
            ex1    = ex2 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * ( FD_C0_4 + ex2 * ( FD_C0_5 + ex2 * FD_C0_6 ) ) ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * ( FD_C0_4 + ex1 * ( FD_C0_5 + ex1 * FD_C0_6 ) ) ) ) )
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * ( FD_C1_4 + ex2 * ( FD_C1_5 + ex2 * FD_C1_6 ) ) ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * ( FD_C1_4 + ex1 * ( FD_C1_5 + ex1 * FD_C1_6 ) ) ) ) )
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * ( FD_C2_4 + ex2 * ( FD_C2_5 + ex2 * FD_C2_6 ) ) ) ) ) &
                   - ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * ( FD_C2_4 + ex1 * ( FD_C2_5 + ex1 * FD_C2_6 ) ) ) ) )
          END DO
        ELSE IF( y1Max <= FD_BoltzmannCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex2    = f0a_v(i)
            ex1    = ex2 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
                   + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) ) - ex1
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
                   + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) ) - ex1
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
                   + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) ) - 2.0_DP * ex1
          END DO
        ELSE IF( y1Max <= FD_Series4Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex2    = f0a_v(i)
            ex1    = ex2 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
                   + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
                   + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
                   + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) ) &
                   - ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
          END DO
        ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2, f0a, f1a, f2a, f0b, f1b, f2b)
#endif
          DO i = 1, n
            ex2 = f0a_v(i)
            ex1 = ex2 * ex_mabsxi
            f0b = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
                + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
            f1b = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
                + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
            f2b = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
                + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
            f0a = ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
                + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
            f1a = ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
                + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
            f2a = ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
                + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
            dF0(i) = f0b - f0a
            dF1(i) = f1b - f1a
            dF2(i) = f2b - f2a
          END DO
        END IF
      ELSE
        IF( y1Min >= FD_UnderflowCut )THEN
          DO i = 1, n
            f0a_v(i) = EXP( y1(i) )
          END DO
        ELSE
          DO i = 1, n
            y1i      = y1(i)
            f0a_v(i) = MERGE( EXP( MAX( y1i, FD_UnderflowCut ) ), 0.0_DP, y1i >= FD_UnderflowCut )
          END DO
        END IF
        IF( -xi >= FD_LargeXiCut )THEN
          ! Smaller side F_k(y2) <= exp(-40) * F_k(y1) < 0.04 ULP: single-side only.
          IF( y1Max <= FD_Series4Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD PRIVATE(ex1)
#endif
            DO i = 1, n
              ex1    = f0a_v(i)
              dF0(i) = -ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
              dF1(i) = -ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
              dF2(i) = -ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
            END DO
          ELSE IF( y1Max <= FD_Series6Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD PRIVATE(ex1)
#endif
            DO i = 1, n
              ex1    = f0a_v(i)
              dF0(i) = -ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * ( FD_C0_4 + ex1 * ( FD_C0_5 + ex1 * FD_C0_6 ) ) ) ) )
              dF1(i) = -ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * ( FD_C1_4 + ex1 * ( FD_C1_5 + ex1 * FD_C1_6 ) ) ) ) )
              dF2(i) = -ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * ( FD_C2_4 + ex1 * ( FD_C2_5 + ex1 * FD_C2_6 ) ) ) ) )
            END DO
          ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
            !$OMP SIMD PRIVATE(ex1)
#endif
            DO i = 1, n
              ex1    = f0a_v(i)
              dF0(i) = -ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
                     + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
              dF1(i) = -ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
                     + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
              dF2(i) = -ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
                     + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
            END DO
          END IF
        ELSE IF( y1Max <= FD_Series4Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex1    = f0a_v(i)
            ex2    = ex1 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) ) &
                   - ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
          END DO
        ELSE IF( y1Max <= FD_Series6Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex1    = f0a_v(i)
            ex2    = ex1 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * ( FD_C0_4 + ex2 * ( FD_C0_5 + ex2 * FD_C0_6 ) ) ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * ( FD_C0_4 + ex1 * ( FD_C0_5 + ex1 * FD_C0_6 ) ) ) ) )
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * ( FD_C1_4 + ex2 * ( FD_C1_5 + ex2 * FD_C1_6 ) ) ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * ( FD_C1_4 + ex1 * ( FD_C1_5 + ex1 * FD_C1_6 ) ) ) ) )
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * ( FD_C2_4 + ex2 * ( FD_C2_5 + ex2 * FD_C2_6 ) ) ) ) ) &
                   - ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * ( FD_C2_4 + ex1 * ( FD_C2_5 + ex1 * FD_C2_6 ) ) ) ) )
          END DO
        ELSE IF( y2Max <= FD_BoltzmannCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex1    = f0a_v(i)
            ex2    = ex1 * ex_mabsxi
            dF0(i) = ex2 - ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
                   + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
            dF1(i) = ex2 - ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
                   + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
            dF2(i) = 2.0_DP * ex2 - ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
                   + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
          END DO
        ELSE IF( y2Max <= FD_Series4Cut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2)
#endif
          DO i = 1, n
            ex1    = f0a_v(i)
            ex2    = ex1 * ex_mabsxi
            dF0(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
                   + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
            dF1(i) = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) ) &
                   - ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
                   + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
            dF2(i) = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) ) &
                   - ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
                   + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
          END DO
        ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
          !$OMP SIMD PRIVATE(ex1, ex2, f0a, f1a, f2a, f0b, f1b, f2b)
#endif
          DO i = 1, n
            ex1 = f0a_v(i)
            ex2 = ex1 * ex_mabsxi
            f0a = ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
                + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
            f1a = ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
                + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
            f2a = ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
                + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
            f0b = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
                + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
            f1b = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
                + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
            f2b = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
                + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
            dF0(i) = f0b - f0a
            dF1(i) = f1b - f1a
            dF2(i) = f2b - f2a
          END DO
        END IF
      END IF
      RETURN
    END IF

    ! Fast path 2s: Both y1 and y2 in Sommerfeld degenerate limit (>= 46):
    ! zero EXP calls and cancellation-free polynomial differences.
    IF( y1Min >= FD_DegenerateCut .AND. y2Min >= FD_DegenerateCut )THEN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(y1i, y2i)
#endif
      DO i = 1, n
        y1i    = y1(i)
        y2i    = y2(i)
        dF0(i) = xi
        dF1(i) = 0.5_DP * xi * ( y1i + y2i )
        dF2(i) = xi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * ( y1i * y1i + y1i * y2i + y2i * y2i ) )
      END DO
      RETURN
    END IF

    ! Fast path 2a: Both y1 and y2 strictly in positive 4-term Dirichlet series (12 <= y < 46).
    IF( y1Min >= -FD_Series4Cut .AND. y2Min >= -FD_Series4Cut &
        .AND. y1Max < FD_DegenerateCut .AND. y2Max < FD_DegenerateCut )THEN
      IF( PRESENT( ExNegAbsXi_Option ) )THEN
        ex_mabsxi = ExNegAbsXi_Option
      ELSE
        ex_mabsxi = MERGE( EXP( -ABS( xi ) ), 0.0_DP, ABS( xi ) <= 745.0_DP )
      END IF
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE(y1i, y2i, y1sq, y2sq, ex1, ex2, f0a, f1a, f2a, f0b, f1b, f2b)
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
        f0a    = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
        f1a    = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
        f2a    = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
        f0b    = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) )
        f1b    = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) )
        f2b    = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) )
        dF0(i) = xi + ( f0b - f0a )
        dF1(i) = 0.5_DP * xi * ( y1i + y2i ) - ( f1b - f1a )
        dF2(i) = xi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * ( y1i * y1i + y1i * y2i + y2i * y2i ) ) + ( f2b - f2a )
      END DO
      RETURN
    END IF

    ! Fast path 2: Both y1 and y2 strictly positive (> 2): shared EXP + division-free polynomials.
    IF( y1Min > 2.0_DP .AND. y2Min > 2.0_DP )THEN
      IF( PRESENT( ExNegAbsXi_Option ) )THEN
        ex_mabsxi = ExNegAbsXi_Option
      ELSE
        ex_mabsxi = MERGE( EXP( -ABS( xi ) ), 0.0_DP, ABS( xi ) <= 745.0_DP )
      END IF
      DO i = 1, n
        y1i = y1(i)
        y2i = y2(i)
        IF( y1i >= FD_DegenerateCut .AND. y2i >= FD_DegenerateCut )THEN
          dF0(i) = xi
          dF1(i) = 0.5_DP * xi * ( y1i + y2i )
          dF2(i) = xi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * ( y1i * y1i + y1i * y2i + y2i * y2i ) )
          CYCLE
        END IF
        IF( xi >= 0.0_DP )THEN
          ex1 = EXP( -y1i )
          ex2 = ex1 * ex_mabsxi
        ELSE
          ex2 = EXP( -y2i )
          ex1 = ex2 * ex_mabsxi
        END IF
        IF( y1i >= -FD_Series4Cut .AND. y2i >= -FD_Series4Cut )THEN
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_C0_2 + ex1 * ( FD_C0_3 + ex1 * FD_C0_4 ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_C1_2 + ex1 * ( FD_C1_3 + ex1 * FD_C1_4 ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_C2_2 + ex1 * ( FD_C2_3 + ex1 * FD_C2_4 ) ) )
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_C0_2 + ex2 * ( FD_C0_3 + ex2 * FD_C0_4 ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_C1_2 + ex2 * ( FD_C1_3 + ex2 * FD_C1_4 ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_C2_2 + ex2 * ( FD_C2_3 + ex2 * FD_C2_4 ) ) )
        ELSE
          f0a = ex1 * ( 1.0_DP + ex1 * ( FD_P0_1 + ex1 * ( FD_P0_2 + ex1 * ( FD_P0_3 + ex1 * ( FD_P0_4 &
              + ex1 * ( FD_P0_5 + ex1 * ( FD_P0_6 + ex1 * ( FD_P0_7 + ex1 * ( FD_P0_8 + ex1 * ( FD_P0_9 + ex1 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
          f1a = ex1 * ( 1.0_DP + ex1 * ( FD_P1_1 + ex1 * ( FD_P1_2 + ex1 * ( FD_P1_3 + ex1 * ( FD_P1_4 &
              + ex1 * ( FD_P1_5 + ex1 * ( FD_P1_6 + ex1 * ( FD_P1_7 + ex1 * ( FD_P1_8 + ex1 * ( FD_P1_9 + ex1 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
          f2a = ex1 * ( 2.0_DP + ex1 * ( FD_P2_1 + ex1 * ( FD_P2_2 + ex1 * ( FD_P2_3 + ex1 * ( FD_P2_4 &
              + ex1 * ( FD_P2_5 + ex1 * ( FD_P2_6 + ex1 * ( FD_P2_7 + ex1 * ( FD_P2_8 + ex1 * FD_P2_9 ) ) ) ) ) ) ) ) )
          f0b = ex2 * ( 1.0_DP + ex2 * ( FD_P0_1 + ex2 * ( FD_P0_2 + ex2 * ( FD_P0_3 + ex2 * ( FD_P0_4 &
              + ex2 * ( FD_P0_5 + ex2 * ( FD_P0_6 + ex2 * ( FD_P0_7 + ex2 * ( FD_P0_8 + ex2 * ( FD_P0_9 + ex2 * FD_P0_10 ) ) ) ) ) ) ) ) ) )
          f1b = ex2 * ( 1.0_DP + ex2 * ( FD_P1_1 + ex2 * ( FD_P1_2 + ex2 * ( FD_P1_3 + ex2 * ( FD_P1_4 &
              + ex2 * ( FD_P1_5 + ex2 * ( FD_P1_6 + ex2 * ( FD_P1_7 + ex2 * ( FD_P1_8 + ex2 * ( FD_P1_9 + ex2 * FD_P1_10 ) ) ) ) ) ) ) ) ) )
          f2b = ex2 * ( 2.0_DP + ex2 * ( FD_P2_1 + ex2 * ( FD_P2_2 + ex2 * ( FD_P2_3 + ex2 * ( FD_P2_4 &
              + ex2 * ( FD_P2_5 + ex2 * ( FD_P2_6 + ex2 * ( FD_P2_7 + ex2 * ( FD_P2_8 + ex2 * FD_P2_9 ) ) ) ) ) ) ) ) )
        END IF
        dF0(i) = xi + ( f0b - f0a )
        dF1(i) = 0.5_DP * xi * ( y1i + y2i ) - ( f1b - f1a )
        dF2(i) = xi * ( PI_SQ_OVER_3_FD + ONE_THIRD_FD * ( y1i * y1i + y1i * y2i + y2i * y2i ) ) + ( f2b - f2a )
      END DO
      RETURN
    END IF

    ! Fast path 3: Any remaining row (mixed signs or straddling [-2, 2]):
    ! skip F012z_Row_Fukushima on any side that either underflows (< -745) or sits
    ! at least SingleSideDominanceGap (42) below MIN(0, y_other_min), where
    ! F_k(y_small) <= 2*exp(-42)*F_k(y_dom) < 0.01 ULP of F_k(y_dom).
    IF( n <= nPairBufMax )THEN
      IF( y1Max < FD_UnderflowCut .OR. y1Max <= MIN( 0.0_DP, y2Min ) - SingleSideDominanceGap )THEN
        CALL F012z_Row_Fukushima( n, y2, dF0, dF1, dF2 )
      ELSE IF( y2Max < FD_UnderflowCut .OR. y2Max <= MIN( 0.0_DP, y1Min ) - SingleSideDominanceGap )THEN
        CALL F012z_Row_Fukushima( n, y1, f0a_v(1:n), f1a_v(1:n), f2a_v(1:n) )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD
#endif
        DO i = 1, n
          dF0(i) = -f0a_v(i)
          dF1(i) = -f1a_v(i)
          dF2(i) = -f2a_v(i)
        END DO
      ELSE
        CALL F012z_Row_Fukushima( n, y1, f0a_v(1:n), f1a_v(1:n), f2a_v(1:n) )
        CALL F012z_Row_Fukushima( n, y2, f0b_v(1:n), f1b_v(1:n), f2b_v(1:n) )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD
#endif
        DO i = 1, n
          dF0(i) = f0b_v(i) - f0a_v(i)
          dF1(i) = f1b_v(i) - f1a_v(i)
          dF2(i) = f2b_v(i) - f2a_v(i)
        END DO
      END IF
      RETURN
    END IF

    DO i = 1, n
      CALL F012z_Fukushima( y1(i), f0a, f1a, f2a )
      CALL F012z_Fukushima( y2(i), f0b, f1b, f2b )
      dF0(i) = f0b - f0a
      dF1(i) = f1b - f1a
      dF2(i) = f2b - f2a
    END DO

  END SUBROUTINE F012z_Pair_Row_Fukushima


END MODULE wlFukushimaFermiDiracIntegralsModule
