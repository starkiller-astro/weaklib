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
    Range_pn, Range_pn_D, Ebounds, Ebounds_D, FD, FDPair, gauleg, &
    nQuadMax, opacity_unit_factor


  IMPLICIT NONE
  PRIVATE

  PUBLIC :: Opacity_CC_2D, Opacity_CC_2D_PrecomputedNodes
  PUBLIC :: AmpCoeffsType, Calc_AmpCoeffs, Calc_Ampsq
  PUBLIC :: Range_pn, Range_pn_D, Ebounds, Ebounds_D, FD, FDPair, gauleg
  PUBLIC :: opacity_unit_factor
  PUBLIC :: OpacityCC2D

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
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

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




SUBROUTINE Opacity_CC_2D(WhichCorrection, ReactionIndex, Enu, OpaA, xT, xMul, xMun, xMup, &
     xml, xmn, xmp, xUn, xUp, nE)

  ! Back-compatible entry point: computes the [0,1] Gauss-Legendre nodes
  ! locally. In performance-critical (GPU / in-flight) code precompute the
  ! nodes once with gauleg and call Opacity_CC_2D_PrecomputedNodes instead.
  INTEGER , INTENT(IN)  :: ReactionIndex, WhichCorrection, nE
  REAL(DP), INTENT(IN)  :: Enu,xT,xMul,xMun,xMup,xml,xmn,xmp,xUn,xUp
  REAL(DP), INTENT(OUT) :: OpaA
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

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
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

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
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: P2,xq0_min,xq0_max,E3_min,E3_max,E2_min,E2_max,dE2,dE3
  REAL(DP) :: InvEnuSq, wE2Scaled, InnerSum
  INTEGER  :: i, j
  REAL(DP) :: xamp, E2, E3, E4
  REAL(DP) :: xf2,xf3,xf4
  REAL(DP) :: p2min, p2max
  TYPE(AmpCoeffsType) :: Coeffs

  res = 0.0d0
  CALL Range_pn(Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, p2min, p2max)
  IF( p2min > p2max ) RETURN
  E2_min = SQRT(p2min**2 + Mass2**2) + U2
  E2_max = SQRT(p2max**2 + Mass2**2) + U2
  dE2    = E2_max - E2_min
  IF( dE2 <= 0.0d0 ) RETURN

  CALL Calc_AmpCoeffs( Mass2, Mass4, U2, U4, anti, IncludeCorrections, Coeffs )
  InvEnuSq = 1.0_DP / Enu**2

  ! Loop over incoming particle (i.e. particle 2)
  DO i=1, nE
    E2 = xa(i)*dE2 + E2_min
    P2 = SQRT( MAX( 0.0d0, (E2 - U2)**2 - Mass2**2 ) )
    CALL Ebounds( E2, Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, xq0_min, xq0_max )
    E3_min = Enu - xq0_max
    E3_max = Enu - xq0_min
    dE3    = E3_max - E3_min
    IF( dE3 <= 0.0d0 ) CYCLE   ! empty kinematic window at this E2
    xf2 = FD(E2, Mu2, T)
    IF( xf2 == 0.0_DP ) CYCLE
    wE2Scaled = xf2 * (wxa(i) * dE2) * dE3 * InvEnuSq
    InnerSum  = 0.0_DP
  ! Loop over outgoing particle (i.e. particle 3)
    DO j=1,nE
      E3 = xa(j)*dE3 + E3_min
      E4 = Enu + E2 - E3
      CALL Calc_ampsq( Enu, E2, E3, Mass2, Mass3, Mass4, U2, U4, ReactionIndex, IncludeCorrections, Coeffs, xamp)
      IF( xamp < 0.0_DP )THEN
        res = -1.0_DP
        RETURN
      END IF
      ! FD(-E,-mu,T) is the vacancy, without subtracting from one.
      xf3 = FD(-E3, -Mu3, T)
      xf4 = FD(-E4, -Mu4, T)
      InnerSum = InnerSum + (xf3 * xf4 * xamp * wxa(j))
    END DO
    res = res + wE2Scaled * InnerSum
  END DO

  ! This is in 1/cm
  res = res*(Gw_MeV*Vud)**2/16.0d0/(pi**5)/hbarc
  res = MAX( 0.0d0, res*opacity_unit_factor )

END SUBROUTINE Integral_2D

SUBROUTINE Integral_2D_D &
  ( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, anti, &
    ReactionIndex, IncludeCorrections, nE, xa, wxa, res )

  REAL(DP), INTENT(IN)  :: Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu3, Mu4, anti
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)   ! Gauss-Legendre nodes/weights on [0,1]
  REAL(DP), INTENT(OUT) :: res
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: P2,xq0_min,xq0_max,E3_min,E3_max,E2_min,E2_max,dE2,dE3
  REAL(DP) :: InvEnuSq, wE2Scaled, InnerSum, Occ2
  INTEGER :: i,j
  REAL(DP) :: xamp
  REAL(DP) :: E2, E3, E4
  REAL(DP) :: xf2,xf3,xf4, xb2,xb3,xb4
  REAL(DP) :: p2min, p2max, p4max
  TYPE(AmpCoeffsType) :: Coeffs

  res = 0.0d0
  CALL Range_pn_D(Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu4, ReactionIndex, p2min, p2max, p4max)
  IF( p2min > p2max ) RETURN
  E2_min = SQRT(p2min**2 + Mass2**2) + U2
  E2_max = SQRT(p2max**2 + Mass2**2) + U2
  dE2    = E2_max - E2_min
  IF( dE2 <= 0.0d0 ) RETURN

  CALL Calc_AmpCoeffs( Mass2, Mass4, U2, U4, anti, IncludeCorrections, Coeffs )
  InvEnuSq = 1.0_DP / Enu**2

  ! Loop over incoming particle (i.e. particle 2)
  DO i=1, nE
    E2 = xa(i)*dE2 + E2_min
    P2 = SQRT( MAX( 0.0d0, (E2-U2)**2 - Mass2**2 ) )
    CALL Ebounds_D( E2, Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, Mu3, p4max, ReactionIndex, xq0_min, xq0_max )
    E3_min = xq0_min - Enu
    E3_max = xq0_max - Enu
    dE3    = E3_max - E3_min
    IF( dE3 <= 0.0d0 ) CYCLE   ! empty kinematic window at this E2
    CALL FDPair(E2, Mu2, T, xf2, xb2)
    Occ2 = MERGE(xf2, xb2, ReactionIndex == 3)
    IF( Occ2 == 0.0_DP ) CYCLE
    wE2Scaled = Occ2 * (wxa(i) * dE2) * dE3 * InvEnuSq
    InnerSum  = 0.0_DP
  ! Loop over outgoing particle (i.e. particle 3)
    DO j=1,nE
      E3 = xa(j)*dE3 + E3_min
      E4 = Enu + E3 + E2
      CALL Calc_ampsq(Enu, E2, -E3, Mass2, Mass3, Mass4, U2, U4, ReactionIndex, IncludeCorrections, Coeffs, xamp)
      IF( xamp < 0.0_DP )THEN
        res = -1.0_DP
        RETURN
      END IF
      CALL FDPair(E3, Mu3, T, xf3, xb3)
      CALL FDPair(E4, Mu4, T, xf4, xb4)
      IF(ReactionIndex.eq.3) THEN ! inverse decay
        InnerSum = InnerSum + (xf3 * xb4 * xamp * wxa(j))
      ELSE IF(ReactionIndex.eq.4) THEN ! n decay, *blocking of neutrinos is not added*
        InnerSum = InnerSum + (xb3 * xf4 * xamp * wxa(j))
      END IF
    END DO
    res = res + wE2Scaled * InnerSum
  END DO

  IF(ReactionIndex.eq.3) THEN
  ! This is in 1/cm
    res = res*(Gw_MeV*Vud)**2/16.0d0/(pi**5)/hbarc
    res = MAX( 0.0d0, res*opacity_unit_factor )
  ELSE IF(ReactionIndex.eq.4) THEN
    res = res*(Gw_MeV*Vud)**2/32.0d0/(pi**7)*Enu**2/hbarc**3/hbar
  END IF

END SUBROUTINE Integral_2D_D

END MODULE wlSemiLeptonicOpacityModule2D
