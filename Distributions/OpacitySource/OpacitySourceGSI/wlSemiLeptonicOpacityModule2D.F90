!!! modified date: June 17, 2020
!!! Authors: Codes wirtten by Gang Guo, based on the formalism by
!!! Andreas Lohs & Gang Guo
!!! neutrino CC opacity is given by 2D integrals
!!! processes to be considered in this routine
!!! ReactionIndex=1: v + n -> e- + p  (opacity in 1/cm)
!!! ReactionIndex=2: vb + p -> e+ + n (opacity in 1/cm)
!!! ReactionIndex=3: vb + p + e- -> n (opacity in 1/cm)
!!! ReactionIndex=4: n -> vb + e- + p [emissivity in v/(s cm^3 MeV)]

!!! nE defined in module: the No. of grids used in gaussian
!!! quadrature for each dimention
!!! seems nE needs be >~30 to reach an accuracy of 5%

MODULE wlSemiLeptonicOpacityModule2D

  USE wlKindModule, ONLY: dp
  USE wlEosConstantsModule, ONLY: pi, Gw_MeV, Vud, hbarc, hbar
  USE wlSemiLeptonicPhysicsModule2D, ONLY: &
    AmpCoeffsType, Calc_AmpCoeffs, Calc_Ampsq, &
    Integrate_E3_Row_2D, Integrate_E3_Row_2D_D, &
    Range_pn, Range_pn_D, Ebounds, Ebounds_D, FD, FD_InvT, FDPair, gauleg, &
    nQuadMax, opacity_unit_factor

  IMPLICIT NONE
  PRIVATE

  REAL(DP), PARAMETER :: CC2D_OpacityScale = &
    (Gw_MeV * Vud)**2 / (16.0_DP * pi**5 * hbarc) * opacity_unit_factor
  REAL(DP), PARAMETER :: CC2D_DecayScale = &
    (Gw_MeV * Vud)**2 / (32.0_DP * pi**7 * hbarc**3 * hbar)

  PUBLIC :: Opacity_CC_2D, Opacity_CC_2D_PrecomputedNodes
  PUBLIC :: AmpCoeffsType, Calc_AmpCoeffs, Calc_Ampsq
  PUBLIC :: Range_pn, Range_pn_D, Ebounds, Ebounds_D, FD, FDPair, gauleg
  PUBLIC :: opacity_unit_factor
  PUBLIC :: OpacityCC2D, OpacityCC2D_Spectrum, OpacityCC2D_Reactions, OpacityCC2D_SingleReaction

CONTAINS

  SUBROUTINE OpacityCC2D &
    ( IncludeCorrections, ReactionIndex, Enu, T, MuL, MuN, MuP, &
      MassL, MassN, MassP, UN, UP, nE, Nodes, Weights, Opacity, Error )

    ! Evaluate the existing method-2 absorption integrals with the caller's
    ! three correction flags and precomputed Gauss nodes. This interface
    ! preserves non-prefix correction selections, unlike WhichCorrection.
    ! All scalar physical inputs are MeV; Nodes and Weights are the nE-point
    ! Gauss rule on [0,1]. Opacity is cm^-1, before neutrino detailed balance.
    ! IncludeCorrections selects weak magnetism, pseudoscalar and form-factor
    ! terms in the order defined by Calc_AmpCoeffs and Calc_Ampsq.
    ! ReactionIndex 1: nu+n -> l-+p; 2: nubar+p -> l++n;
    ! 3: nubar+p+l- -> n. Reaction 4 is a separate spectral emissivity API.
    ! Error=1 reports invalid input; Error=0 reports an evaluated quadrature.
    ! This values-only procedure has no derivative or uncertainty workspace.
    ! Arrays do not alias outputs. Thornado's muon EmAb owner is the caller.
    INTEGER, INTENT(in) :: IncludeCorrections(3), ReactionIndex, nE
    REAL(DP), INTENT(in) :: Enu, T, MuL, MuN, MuP
    REAL(DP), INTENT(in) :: MassL, MassN, MassP, UN, UP
    REAL(DP), INTENT(in) :: Nodes(nE), Weights(nE)
    REAL(DP), INTENT(out) :: Opacity
    INTEGER, INTENT(out) :: Error

    Opacity = 0.0_DP
    Error = 1
    IF( nE < 1 .OR. nE > nQuadMax .OR. Enu <= 0.0_DP .OR. T <= 0.0_DP ) RETURN
    IF( MIN(MassN,MassP) <= 0.0_DP .OR. MassL < 0.0_DP ) RETURN
    IF( ANY(IncludeCorrections < 0) .OR. ANY(IncludeCorrections > 1) ) RETURN
    IF( ReactionIndex < 1 .OR. ReactionIndex > 3 ) RETURN
    IF( ANY(Nodes < 0.0_DP) .OR. ANY(Nodes > 1.0_DP) .OR. ANY(Weights < 0.0_DP) ) RETURN

    SELECT CASE( ReactionIndex )
    CASE( 1 )
      CALL Integral_2D &
        ( Enu, T, MassN, MassL, MassP, UN, UP, MuN, MuL, MuP, &
          1.0_DP, 1, IncludeCorrections, nE, Nodes, Weights, Opacity )
    CASE( 2 )
      CALL Integral_2D &
        ( Enu, T, MassP, MassL, MassN, UP, UN, MuP, -MuL, MuN, &
          -1.0_DP, 2, IncludeCorrections, nE, Nodes, Weights, Opacity )
    CASE( 3 )
      CALL Integral_2D_D &
        ( Enu, T, MassP, MassL, MassN, UP, UN, MuP, MuL, MuN, &
          -1.0_DP, 3, IncludeCorrections, nE, Nodes, Weights, Opacity )
    END SELECT
    Error = 0

  END SUBROUTINE OpacityCC2D




  SUBROUTINE OpacityCC2D_Reactions &
    ( IncludeCorrections, Enu, T, InvT, MuL, MuN, MuP, &
      MassL, MassN, MassP, UN, UP, Coeffs1, Coeffs23, nQuad, Nodes, Weights, Absorption, Error )

    ! Evaluate all three method-2 absorption reactions at one neutrino energy Enu
    ! using caller-precomputed InvT = 1/T and AmpCoeffsType (Coeffs1 for Reaction 1,
    ! Coeffs23 shared by Reactions 2 and 3). Zero automatic arrays (GPU-safe).
    INTEGER,             INTENT(in)  :: IncludeCorrections(3), nQuad
    REAL(DP),            INTENT(in)  :: Enu, T, InvT, MuL, MuN, MuP
    REAL(DP),            INTENT(in)  :: MassL, MassN, MassP, UN, UP
    TYPE(AmpCoeffsType), INTENT(in)  :: Coeffs1, Coeffs23
    REAL(DP),            INTENT(in)  :: Nodes(nQuad), Weights(nQuad)
    REAL(DP),            INTENT(out) :: Absorption(3)
    INTEGER,             INTENT(out) :: Error
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    Absorption = 0.0_DP
    Error = 1
    IF( Enu <= 0.0_DP ) RETURN

    CALL Integral_2D_Core &
      ( Enu, T, InvT, MassN, MassL, MassP, UN, UP, MuN, MuL, MuP, &
        1, IncludeCorrections, Coeffs1, nQuad, Nodes, Weights, Absorption(1) )
    IF( Absorption(1) < 0.0_DP ) RETURN

    CALL Integral_2D_Core &
      ( Enu, T, InvT, MassP, MassL, MassN, UP, UN, MuP, -MuL, MuN, &
        2, IncludeCorrections, Coeffs23, nQuad, Nodes, Weights, Absorption(2) )
    IF( Absorption(2) < 0.0_DP ) RETURN

    CALL Integral_2D_D_Core &
      ( Enu, T, InvT, MassP, MassL, MassN, UP, UN, MuP, MuL, MuN, &
        3, IncludeCorrections, Coeffs23, nQuad, Nodes, Weights, Absorption(3) )
    IF( Absorption(3) < 0.0_DP ) RETURN

    Error = 0
  END SUBROUTINE OpacityCC2D_Reactions


  SUBROUTINE OpacityCC2D_SingleReaction &
    ( IncludeCorrections, ReactionIndex, Enu, T, InvT, MuL, MuN, MuP, &
      MassL, MassN, MassP, UN, UP, Coeffs, nQuad, Nodes, Weights, Absorption, Error )

    ! Evaluate a single method-2 absorption reaction (ReactionIndex = 1, 2, or 3)
    ! at one neutrino energy Enu using caller-precomputed InvT = 1/T and Coeffs
    ! (Coeffs1 for Reaction 1, Coeffs23 for Reactions 2 and 3). Enables 3x finer
    ! GPU COLLAPSE(3) dispatch over (iX, iN_E, iReaction) without R1/R2/R3
    ! intra-thread serialization or R3 wavefront stalls.
    INTEGER,             INTENT(in)  :: IncludeCorrections(3), ReactionIndex, nQuad
    REAL(DP),            INTENT(in)  :: Enu, T, InvT, MuL, MuN, MuP
    REAL(DP),            INTENT(in)  :: MassL, MassN, MassP, UN, UP
    TYPE(AmpCoeffsType), INTENT(in)  :: Coeffs
    REAL(DP),            INTENT(in)  :: Nodes(nQuad), Weights(nQuad)
    REAL(DP),            INTENT(out) :: Absorption
    INTEGER,             INTENT(out) :: Error
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    Absorption = 0.0_DP
    Error = 1
    IF( Enu <= 0.0_DP ) RETURN

    SELECT CASE( ReactionIndex )
    CASE( 1 )
      CALL Integral_2D_Core &
        ( Enu, T, InvT, MassN, MassL, MassP, UN, UP, MuN, MuL, MuP, &
          1, IncludeCorrections, Coeffs, nQuad, Nodes, Weights, Absorption )
    CASE( 2 )
      CALL Integral_2D_Core &
        ( Enu, T, InvT, MassP, MassL, MassN, UP, UN, MuP, -MuL, MuN, &
          2, IncludeCorrections, Coeffs, nQuad, Nodes, Weights, Absorption )
    CASE( 3 )
      CALL Integral_2D_D_Core &
        ( Enu, T, InvT, MassP, MassL, MassN, UP, UN, MuP, MuL, MuN, &
          3, IncludeCorrections, Coeffs, nQuad, Nodes, Weights, Absorption )
    CASE DEFAULT
      RETURN
    END SELECT

    IF( Absorption < 0.0_DP ) RETURN
    Error = 0
  END SUBROUTINE OpacityCC2D_SingleReaction


  SUBROUTINE OpacityCC2D_Spectrum &
    ( IncludeCorrections, nEnu, Enu, T, MuL, MuN, MuP, &
      MassL, MassN, MassP, UN, UP, nQuad, Nodes, Weights, Absorption, Error )

    ! Evaluate all three method-2 absorption reactions across the full neutrino
    ! energy spectrum Enu(1:nEnu) at a fixed thermodynamic state.
    ! Validates inputs once, computes InvT = 1/T once, and evaluates
    ! Calc_AmpCoeffs only twice (Reaction 1; shared Reactions 2 and 3).
    ! All scalar energies/masses/potentials are in MeV; Absorption(1:3,1:nEnu)
    ! is in cm^-1 before neutrino detailed balance.
    INTEGER,  INTENT(in)  :: IncludeCorrections(3), nEnu, nQuad
    REAL(DP), INTENT(in)  :: Enu(nEnu), T, MuL, MuN, MuP
    REAL(DP), INTENT(in)  :: MassL, MassN, MassP, UN, UP
    REAL(DP), INTENT(in)  :: Nodes(nQuad), Weights(nQuad)
    REAL(DP), INTENT(out) :: Absorption(3, nEnu)
    INTEGER,  INTENT(out) :: Error

    TYPE(AmpCoeffsType) :: Coeffs1, Coeffs23
    REAL(DP) :: InvT
    INTEGER  :: iE

    Absorption = 0.0_DP
    Error = 1
    IF( nEnu < 1 .OR. nQuad < 1 .OR. nQuad > nQuadMax .OR. T <= 0.0_DP ) RETURN
    IF( MIN(MassN, MassP) <= 0.0_DP .OR. MassL < 0.0_DP ) RETURN
    IF( ANY(IncludeCorrections < 0) .OR. ANY(IncludeCorrections > 1) ) RETURN
    IF( ANY(Nodes < 0.0_DP) .OR. ANY(Nodes > 1.0_DP) .OR. ANY(Weights < 0.0_DP) ) RETURN
    IF( ANY(Enu <= 0.0_DP) ) RETURN

    InvT = 1.0_DP / T
    CALL Calc_AmpCoeffs( MassN, MassP, UN, UP,  1.0_DP, IncludeCorrections, Coeffs1  )
    CALL Calc_AmpCoeffs( MassP, MassN, UP, UN, -1.0_DP, IncludeCorrections, Coeffs23 )

    DO iE = 1, nEnu
      CALL Integral_2D_Core &
        ( Enu(iE), T, InvT, MassN, MassL, MassP, UN, UP, MuN, MuL, MuP, &
          1, IncludeCorrections, Coeffs1, nQuad, Nodes, Weights, Absorption(1, iE) )
      IF( Absorption(1, iE) < 0.0_DP ) RETURN

      CALL Integral_2D_Core &
        ( Enu(iE), T, InvT, MassP, MassL, MassN, UP, UN, MuP, -MuL, MuN, &
          2, IncludeCorrections, Coeffs23, nQuad, Nodes, Weights, Absorption(2, iE) )
      IF( Absorption(2, iE) < 0.0_DP ) RETURN

      CALL Integral_2D_D_Core &
        ( Enu(iE), T, InvT, MassP, MassL, MassN, UP, UN, MuP, MuL, MuN, &
          3, IncludeCorrections, Coeffs23, nQuad, Nodes, Weights, Absorption(3, iE) )
      IF( Absorption(3, iE) < 0.0_DP ) RETURN
    END DO
    Error = 0

  END SUBROUTINE OpacityCC2D_Spectrum


SUBROUTINE Opacity_CC_2D(WhichCorrection, ReactionIndex, Enu, OpaA, xT, xMul, xMun, xMup, &
     xml, xmn, xmp, xUn, xUp, nE)

  ! Back-compatible entry point: computes the [0,1] Gauss-Legendre nodes
  ! locally. In performance-critical (GPU / in-flight) code precompute the
  ! nodes once with gauleg and call Opacity_CC_2D_PrecomputedNodes instead.
  INTEGER , INTENT(IN)  :: ReactionIndex, WhichCorrection, nE
  REAL(DP), INTENT(IN)  :: Enu,xT,xMul,xMun,xMup,xml,xmn,xmp,xUn,xUp
  REAL(DP), INTENT(OUT) :: OpaA

  REAL(DP) :: xa(nQuadMax), wxa(nQuadMax)
  INTEGER  :: nEuse

  OpaA = 0.0d0
  IF( nE < 1 ) RETURN
  nEuse = MIN(nE, nQuadMax)
  CALL gauleg(0.d0, 1.d0, xa, wxa, nEuse)
  CALL Opacity_CC_2D_PrecomputedNodes(WhichCorrection, ReactionIndex, Enu, OpaA, xT, xMul, xMun, xMup, &
       xml, xmn, xmp, xUn, xUp, nEuse, xa, wxa)

END SUBROUTINE Opacity_CC_2D

SUBROUTINE Opacity_CC_2D_PrecomputedNodes(WhichCorrection, ReactionIndex, Enu, OpaA, xT, xMul, xMun, xMup, &
     xml, xmn, xmp, xUn, xUp, nE, xa, wxa)

  ! Same physics as Opacity_CC_2D, but takes precomputed Gauss-Legendre
  ! nodes/weights on [0,1] (from CALL gauleg(0.d0, 1.d0, xa, wxa, nE)).
  INTEGER , INTENT(IN)  :: ReactionIndex, WhichCorrection, nE
  REAL(DP), INTENT(IN)  :: Enu,xT,xMul,xMun,xMup,xml,xmn,xmp,xUn,xUp
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)
  REAL(DP), INTENT(OUT) :: OpaA

  REAL(DP) :: anti
  INTEGER  :: IncludeCorrections(3)

  OpaA = 0.0d0
  IF( nE < 1 .OR. nE > nQuadMax ) RETURN
  IF( Enu <= 0.0d0 .OR. xT <= 0.0d0 ) RETURN

  SELECT CASE(WhichCorrection)
  CASE (0)
     IncludeCorrections = (/ 0, 0, 0 /)
  CASE (1)
     IncludeCorrections = (/ 1, 0, 0 /)
  CASE (2)
     IncludeCorrections = (/ 1, 1, 0 /)
  CASE (3)
     IncludeCorrections = (/ 1, 1, 1 /)
  CASE DEFAULT
     ! Invalid input: no I/O or STOP in device-callable code; return zero
     RETURN
  END SELECT

  SELECT CASE(ReactionIndex)
  CASE (1)
    anti = 1.0d0
    CALL Integral_2D(Enu, xT, xmn, xml, xmp, xUn, xUp, xMun, xMul, xMup, anti, 1, IncludeCorrections, nE, xa, wxa, OpaA)
  CASE (2)
    anti = -1.0d0
    CALL Integral_2D(Enu, xT, xmp, xml, xmn, xUp, xUn, xMup, -xMul, xMun, anti, 2, IncludeCorrections, nE, xa, wxa, OpaA)
  CASE (3)
    anti = -1.0d0
    CALL Integral_2D_D(Enu, xT, xmp, xml, xmn, xUp, xUn, xMup, xMul, xMun, anti, 3, IncludeCorrections, nE, xa, wxa, OpaA)
  CASE (4)
    anti = -1.0d0
    CALL Integral_2D_D(Enu, xT, xmp, xml, xmn, xUp, xUn, xMup, xMul, xMun, anti, 4, IncludeCorrections, nE, xa, wxa, OpaA)
  CASE DEFAULT
    OpaA = 0.0d0
  END SELECT

END SUBROUTINE Opacity_CC_2D_PrecomputedNodes

SUBROUTINE Integral_2D &
  ( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, anti, &
    ReactionIndex, IncludeCorrections, nE, xa, wxa, res )

  REAL(DP), INTENT(IN)  :: Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, anti
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)   ! Gauss-Legendre nodes/weights on [0,1]
  REAL(DP), INTENT(OUT) :: res

  TYPE(AmpCoeffsType) :: Coeffs

  CALL Calc_AmpCoeffs( Mass2, Mass4, U2, U4, anti, IncludeCorrections, Coeffs )
  CALL Integral_2D_Core &
    ( Enu, T, 1.0_DP / T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, &
      ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, res )

END SUBROUTINE Integral_2D


SUBROUTINE Integral_2D_Core &
  ( Enu, T, InvT, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, &
    ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, res )

  REAL(DP), INTENT(IN)  :: Enu, T, InvT, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)   ! Gauss-Legendre nodes/weights on [0,1]
  REAL(DP), INTENT(OUT) :: res
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: E2f, P2, P2sq, xq0_min, xq0_max, E3_min, E3_max, E2_min, E2_max, dE2, dE3
  REAL(DP) :: InvEnuSq, wE2Scaled, InnerSum, C_fd, x3_lo, x3_hi, x3_opt, OccRowMax, RowOccWeight, MaxRowOccWeight
  INTEGER  :: i
  REAL(DP) :: E2, xf2
  REAL(DP) :: p2min, p2max
  LOGICAL  :: RowValid
  ! Relative occupancy underflow cut for positive-term E2 quadrature rows:
  ! 1e-26 * (max amplitude ratio <= 1e8) = 1e-18 << eps_mach.
  REAL(DP), PARAMETER :: RowRelUnderflowCut = 1.0e-26_DP

  res = 0.0_DP
  CALL Range_pn( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, p2min, p2max )
  IF( p2min > p2max ) RETURN
  E2_min = SQRT( p2min * p2min + Coeffs%Mass2Sq ) + U2
  IF( ( E2_min - Mu2 ) * InvT > 745.0_DP ) RETURN
  E2_max = SQRT( p2max * p2max + Coeffs%Mass2Sq ) + U2
  dE2    = E2_max - E2_min
  IF( dE2 <= 0.0_DP ) RETURN

  InvEnuSq        = 1.0_DP / ( Enu * Enu )
  MaxRowOccWeight = 0.0_DP

  ! Loop over incoming particle (i.e. particle 2)
  DO i = 1, nE
    E2  = xa(i) * dE2 + E2_min
    xf2 = FD_InvT( E2, Mu2, InvT )
    IF( xf2 == 0.0_DP ) CYCLE
    E2f  = E2 - U2
    P2sq = MAX( 0.0_DP, E2f * E2f - Coeffs%Mass2Sq )
    P2   = SQRT( P2sq )
    CALL Ebounds( E2, Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, xq0_min, xq0_max )
    E3_min = Enu - xq0_max
    E3_max = Enu - xq0_min
    dE3    = E3_max - E3_min
    IF( dE3 <= 0.0_DP ) CYCLE   ! empty kinematic window at this E2
    ! Exact analytical maximum of (1-f3)*(1-f4) over E3 in [E3_min, E3_max]:
    ! since x3 + x4 = C_fd is constant, (1+e^-x3)*(1+e^(x3-C_fd)) is strictly convex
    ! with unique minimum at x3_opt = clamp(0.5*C_fd, x3_lo, x3_hi).
    C_fd   = ( ( E2 - Mu4 ) + ( Enu - Mu3 ) ) * InvT
    x3_lo  = ( E3_min - Mu3 ) * InvT
    x3_hi  = ( E3_max - Mu3 ) * InvT
    x3_opt = MIN( x3_hi, MAX( x3_lo, 0.5_DP * C_fd ) )
    OccRowMax = FD_InvT( -x3_opt, 0.0_DP, 1.0_DP ) * FD_InvT( -( C_fd - x3_opt ), 0.0_DP, 1.0_DP )
    IF( OccRowMax == 0.0_DP ) CYCLE
    RowOccWeight = xf2 * wxa(i) * dE3 * OccRowMax
    IF( RowOccWeight < RowRelUnderflowCut * MaxRowOccWeight ) CYCLE
    wE2Scaled = xf2 * ( wxa(i) * dE2 ) * dE3 * InvEnuSq
    CALL Integrate_E3_Row_2D &
      ( Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT, &
        ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, InnerSum, RowValid )
    IF( .NOT. RowValid )THEN
      res = -1.0_DP
      RETURN
    END IF
    IF( InnerSum > 0.0_DP .AND. RowOccWeight > MaxRowOccWeight ) MaxRowOccWeight = RowOccWeight
    res = res + wE2Scaled * InnerSum
  END DO

  ! Output in cm^-1
  res = MAX( 0.0_DP, res * CC2D_OpacityScale )

END SUBROUTINE Integral_2D_Core


SUBROUTINE Integral_2D_D &
  ( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, anti, &
    ReactionIndex, IncludeCorrections, nE, xa, wxa, res )

  REAL(DP), INTENT(IN)  :: Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, anti
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)   ! Gauss-Legendre nodes/weights on [0,1]
  REAL(DP), INTENT(OUT) :: res

  TYPE(AmpCoeffsType) :: Coeffs

  CALL Calc_AmpCoeffs( Mass2, Mass4, U2, U4, anti, IncludeCorrections, Coeffs )
  CALL Integral_2D_D_Core &
    ( Enu, T, 1.0_DP / T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, &
      ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, res )

END SUBROUTINE Integral_2D_D


SUBROUTINE Integral_2D_D_Core &
  ( Enu, T, InvT, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, &
    ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, res )

  REAL(DP), INTENT(IN)  :: Enu, T, InvT, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)   ! Gauss-Legendre nodes/weights on [0,1]
  REAL(DP), INTENT(OUT) :: res
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: E2f, P2, P2sq, xq0_min, xq0_max, E3_min, E3_max, E2_min, E2_max, dE2, dE3
  REAL(DP) :: InvEnuSq, wE2Scaled, InnerSum, Occ2
  REAL(DP) :: C_fd, x3_lo, x3_hi, x3_opt, OccRowMax, RowOccWeight, MaxRowOccWeight
  INTEGER  :: i
  REAL(DP) :: E2
  REAL(DP) :: p2min, p2max, p4max
  LOGICAL  :: RowValid
  ! Relative occupancy underflow cut for positive-term Reaction 3 E2 quadrature rows:
  ! 1e-26 * (max amplitude ratio <= 1e8) = 1e-18 << eps_mach.
  REAL(DP), PARAMETER :: RowRelUnderflowCut = 1.0e-26_DP

  res = 0.0_DP
  ! For Reaction 3 (inverse decay), E3 >= Mass3 always; if FD(Mass3, Mu3, T) underflows to 0
  ! then every quadrature node has zero weight.
  IF( ReactionIndex == 3 .AND. ( Mass3 - Mu3 ) * InvT > 745.0_DP ) RETURN
  CALL Range_pn_D( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu4, ReactionIndex, p2min, p2max, p4max )
  IF( p2min > p2max ) RETURN
  E2_min = SQRT( p2min * p2min + Coeffs%Mass2Sq ) + U2
  IF( ReactionIndex == 3 .AND. ( E2_min - Mu2 ) * InvT > 745.0_DP ) RETURN
  E2_max = SQRT( p2max * p2max + Coeffs%Mass2Sq ) + U2
  dE2    = E2_max - E2_min
  IF( dE2 <= 0.0_DP ) RETURN

  InvEnuSq        = 1.0_DP / ( Enu * Enu )
  MaxRowOccWeight = 0.0_DP

  ! Loop over incoming particle (i.e. particle 2)
  DO i = 1, nE
    E2 = xa(i) * dE2 + E2_min
    IF( ReactionIndex == 3 )THEN
      Occ2 = FD_InvT( E2, Mu2, InvT )
    ELSE
      Occ2 = FD_InvT( -E2, -Mu2, InvT )
    END IF
    IF( Occ2 == 0.0_DP ) CYCLE
    E2f  = E2 - U2
    P2sq = MAX( 0.0_DP, E2f * E2f - Coeffs%Mass2Sq )
    P2   = SQRT( P2sq )
    CALL Ebounds_D( E2, Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, Mu3, p4max, ReactionIndex, xq0_min, xq0_max )
    E3_min = xq0_min - Enu
    E3_max = xq0_max - Enu
    dE3    = E3_max - E3_min
    IF( dE3 <= 0.0_DP ) CYCLE   ! empty kinematic window at this E2
    IF( ReactionIndex == 3 )THEN
      IF( ( E3_min - Mu3 ) * InvT > 745.0_DP ) CYCLE
      ! Exact analytical maximum of f3*(1-f4) over E3 in [E3_min, E3_max]:
      ! with x4 = x3 + C_fd, (1+e^x3)*(1+e^(-x3-C_fd)) is strictly convex with
      ! unique minimum at x3_opt = clamp(-0.5*C_fd, x3_lo, x3_hi).
      C_fd   = ( ( E2 - Mu4 ) + ( Enu + Mu3 ) ) * InvT
      x3_lo  = ( E3_min - Mu3 ) * InvT
      x3_hi  = ( E3_max - Mu3 ) * InvT
      x3_opt = MIN( x3_hi, MAX( x3_lo, -0.5_DP * C_fd ) )
      OccRowMax = FD_InvT( x3_opt, 0.0_DP, 1.0_DP ) * FD_InvT( -( x3_opt + C_fd ), 0.0_DP, 1.0_DP )
      IF( OccRowMax == 0.0_DP ) CYCLE
      RowOccWeight = Occ2 * wxa(i) * dE3 * OccRowMax
      IF( RowOccWeight < RowRelUnderflowCut * MaxRowOccWeight ) CYCLE
    END IF
    wE2Scaled = Occ2 * ( wxa(i) * dE2 ) * dE3 * InvEnuSq
    CALL Integrate_E3_Row_2D_D &
      ( Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT, &
        ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, InnerSum, RowValid )
    IF( .NOT. RowValid )THEN
      res = -1.0_DP
      RETURN
    END IF
    IF( ReactionIndex == 3 .AND. InnerSum > 0.0_DP .AND. RowOccWeight > MaxRowOccWeight )THEN
      MaxRowOccWeight = RowOccWeight
    END IF
    res = res + wE2Scaled * InnerSum
  END DO

  IF( ReactionIndex == 3 )THEN
    res = MAX( 0.0_DP, res * CC2D_OpacityScale )
  ELSE IF( ReactionIndex == 4 )THEN
    res = res * CC2D_DecayScale * ( Enu * Enu )
  END IF

END SUBROUTINE Integral_2D_D_Core

END MODULE wlSemiLeptonicOpacityModule2D
