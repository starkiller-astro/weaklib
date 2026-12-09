!!! modified date: June 17, 2020
!!! Authors: Codes wirtten by Gang Guo, based on the formalism by
!!! Andreas Lohs & Gang Guo
!!! neutrino CC opacity is given by 2D integrals
!!! processes to be considered in this routine
!!! ReactionIndex=1: v + n -> e- + p  (opacity in 1/cm)
!!! ReactionIndex=2: vb + p -> e+ + n (opacity in 1/cm)
!!! ReactionIndex=3: vb + p + e- -> n (opacity in 1/cm)
!!! ReactionIndex=4: n -> vb + e- + p [emissivity in v/(s cm^3 MeV)]

!=======================================================================
!  wlSemiLeptonicPhysicsModule2D
!
!  Physics shared by all 2D integration methods of the semi-leptonic CC
!  rates (Guo et al. 2020): constants and form-factor parameters, the
!  angle-integrated amplitude (Calc_AmpCoeffs, Calc_Ampsq), kinematic
!  windows and thermal cutoffs (Range_pn(_D), Threshold_Cut, Ebounds(_D),
!  Q0_Window_Envelope, Collinear_Roots), Fermi-Dirac factors (FD) and the
!  Gauss-Legendre rule (gauleg). No quadrature layout lives here: see
!  IntegrationMethods/ and the front end wlSemiLeptonicOpacityModule2D.
!=======================================================================
MODULE wlSemiLeptonicPhysicsModule2D

  USE wlKindModule, ONLY: dp
  USE wlEosConstantsModule, ONLY: &
   pi, Gw_MeV, ga, gv, mpi, Vud, mn, mp, &
   massA, massV, gamma_p, gamma_n


  IMPLICIT NONE
  PRIVATE

  !===========================================================================
  !  Semi-leptonic charged-current (CC) neutrino rates via 2D integration
  !
  !  ReactionIndex:
  !    1 : nu capture on neutron
  !    2 : anti-nu capture on proton
  !    3 : inverse neutron decay
  !    4 : neutron decay emissivity
  !
  !  WhichCorrection:
  !    0 : LO only
  !    1 : LO + weak magnetism (WM)
  !    2 : LO + WM + pseudoscalar (PS)
  !    3 : LO + WM + PS + form-factor dependence
  !
  !  Notes:
  !   - For ReactionIndex=4, final-state neutrino blocking is not included.
  !===========================================================================

  ! If you want to reproduce exactly the GSI numbers you need:
  ! REAL(DP),  PARAMETER :: Gw_MeV=1.166d-11,Vud=0.97427d0, F2wm0 = 3.706d0, &
  !      ga =1.2723d0,gv=1.d0, Mpi=139.57d0, Mnp=938.919d0, &
  !      Dnp=1.293d0, massA=1.0d3,massV=840.d0 , GfVud2 = (Gw_MeV*Vud)**2
  REAL(DP), PARAMETER :: F2wm0 = gamma_p - gamma_n - 1.0d0
  REAL(DP), PARAMETER :: Tfac  = 30.0d0           ! thermal cutoff, relative to threshold (Threshold_Cut)
  REAL(DP), PARAMETER :: TfacMin = 30.0d0         ! min. cutoff above rest mass (dilute matter)
  REAL(DP), PARAMETER :: FD_MaxExponent = 700.0d0  ! EXP overflow guard in FD
  REAL(DP), PARAMETER :: gasq  = ga**2
  REAL(DP), PARAMETER :: gvsq  = gv**2
  REAL(DP), PARAMETER :: gva   = gv*ga

  ! Internal tolerances/constants used in bounds logic
  REAL(DP), PARAMETER :: ROOT_REL_TOL      = 1.0d-8   ! root matching in Ebounds (capture)
  REAL(DP), PARAMETER :: Q0_FALLBACK_TFAC  = 50.0d0   ! thermal cap factor for open q0 windows in Ebounds_D

  ! Max Gauss-Legendre points per dimension. Fixed-size locals keep the
  ! integrators free of automatic arrays (which GPU offload compilers handle
  ! poorly); nE inputs are clamped to this value.
  INTEGER, PARAMETER :: nQuadMax = 256

  ! Per-run constants for Calc_Ampsq (hoisted out of the per-node hot path).
  ! MassNuc is the average bare nucleon mass entering the WM/PS/FF hadronic
  ! currents (Guo Eq. 26); the *massSq combinations are the mass parameters
  ! of the leading-order form-factor block.
  REAL(DP), PARAMETER :: MassNuc  = 0.5d0*( mn + mp )
  REAL(DP), PARAMETER :: AmassSq  = massA**2
  REAL(DP), PARAMETER :: VmassSq  = 1.0d0/(1.0d0/massV**2-F2wm0/MassNuc**2/8.0d0)
  REAL(DP), PARAMETER :: AVmassSq = 1.0d0/(0.5d0/massA**2+0.5d0/massV**2-F2wm0/MassNuc**2/16.0d0)
  REAL(DP), PARAMETER :: AFmassSq = 1.0d0/(0.5d0/massA**2+0.5d0/massV**2+1.0d0/MassNuc**2/16.0d0)
  REAL(DP), PARAMETER :: VFmassSq = 1.0d0/(1.0d0/massV**2-(F2wm0-1.0d0)/16.0d0/MassNuc**2)
  REAL(DP), PARAMETER :: FmassSq  = 1.0d0/(1.0d0/massV**2+1.0d0/8.0d0/MassNuc**2)
  REAL(DP), PARAMETER :: MassMy   = 0.25d0*AmassSq+mpi**2
  REAL(DP), PARAMETER :: PiSq       = pi * pi
  REAL(DP), PARAMETER :: PiSqOver15 = PiSq / 15.0_DP
  REAL(DP), PARAMETER :: FourPiSq   = 4.0_DP * PiSq
  REAL(DP), PARAMETER :: InvAmassSq = 1.0_DP / AmassSq
  REAL(DP), PARAMETER :: Inv3       = 1.0_DP / 3.0_DP
  REAL(DP), PARAMETER :: Inv5       = 1.0_DP / 5.0_DP
  REAL(DP), PARAMETER :: Inv7       = 1.0_DP / 7.0_DP
  REAL(DP), PARAMETER :: Inv9       = 1.0_DP / 9.0_DP

  ! Per-call amplitude coefficients (depend on reaction/thermo state only,
  ! not on the quadrature node); filled once per call by Calc_AmpCoeffs.
  TYPE :: AmpCoeffsType
    REAL(DP) :: dU2, dmf, Qmass
    REAL(DP) :: gvf, gaf, f2sq
    REAL(DP) :: cplA, cplB, cplC, cplD
    REAL(DP) :: cplA2, cplB2, cplC2, cplD2
    ! Precomputed reaction/EOS invariants hoisted out of Calc_Ampsq
    REAL(DP) :: Mass2Sq, Mass4Sq, M2M4, dU2Sq, dU2Cu, dU2Qu, QmassSq, DmfSq
    REAL(DP) :: F2OverMN2, HalfF2OverMN2, F2OverFmassMN2, HalfF2OverFmassMN2
    REAL(DP) :: GvfM2OverMN, GvfDmfOverMN, GvfM2OverVFMN, GvfDmfOverVFMN, DmfOverM2
    REAL(DP) :: GaMinusGvM2M4, GaAmMinusGvVmM2M4, TwoMNGaSq, TwoMN2GaSq
  END TYPE AmpCoeffsType


  ! Hidden output-unit control for opacity channels.
  ! Output is in cm^-1 (hbarc in MeV cm); output_in_km_inverse = .false.
  ! makes opacity_unit_factor exactly 1. NOTE: the km switch is unused and
  ! would be wrong if enabled (1/cm -> 1/km needs a factor 1e5, cm_to_km is
  ! a length conversion), and only the Energy scheme applies it.
  LOGICAL,  PARAMETER :: output_in_km_inverse = .false.
  REAL(DP), PARAMETER :: cm_to_km             = 1.0d-5
  REAL(DP), PARAMETER :: opacity_unit_factor  = MERGE(cm_to_km, 1.0d0, output_in_km_inverse)

  PUBLIC :: AmpCoeffsType, Calc_AmpCoeffs, Calc_Ampsq, Calc_Ampsq_PreP2
  PUBLIC :: Integrate_E3_Row_2D, Integrate_E3_Row_2D_D
  PUBLIC :: Range_pn, Range_pn_D, Threshold_Cut
  PUBLIC :: Ebounds, Ebounds_D, Q0_Window_Envelope, Collinear_Roots
  PUBLIC :: Calc_PseudoscalarMoments
  PUBLIC :: FD, FD_InvT, gauleg
  PUBLIC :: FDPair
  PUBLIC :: nQuadMax, Tfac, TfacMin, Q0_FALLBACK_TFAC
  PUBLIC :: opacity_unit_factor

CONTAINS










!=======================================================================
!  Calc_AmpCoeffs: per-call amplitude coefficients (node-independent)
!=======================================================================
SUBROUTINE Calc_AmpCoeffs( Mass2, Mass4, U2, U4, anti, IncludeCorrections, C )

  REAL(DP), INTENT(IN)  :: Mass2, Mass4, U2, U4, anti
  INTEGER , INTENT(IN)  :: IncludeCorrections(3)
  TYPE(AmpCoeffsType), INTENT(OUT) :: C
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: InvMassNuc, InvMassNucSq, InvFmassSq, InvVFmassSq, RecoilFactor

  C%dU2     = U2 - U4
  C%dmf     = Mass2 - Mass4
  C%Mass2Sq = Mass2 * Mass2
  C%Mass4Sq = Mass4 * Mass4
  C%M2M4    = Mass2 * Mass4
  C%Qmass   = 0.5_DP * ( C%Mass2Sq - C%Mass4Sq )
  C%dU2Sq   = C%dU2 * C%dU2
  C%dU2Cu   = C%dU2Sq * C%dU2
  C%dU2Qu   = C%dU2Sq * C%dU2Sq
  C%QmassSq = C%Qmass * C%Qmass
  C%DmfSq   = C%dmf * C%dmf

  IF(IncludeCorrections(1) == 1) THEN
     C%gvf  = gv * F2wm0
     C%gaf  = ga * F2wm0
     C%f2sq = F2wm0 * F2wm0
  ELSE
     C%gvf  = 0.0_DP
     C%gaf  = 0.0_DP
     C%f2sq = 0.0_DP
  END IF

  InvMassNuc           = 1.0_DP / MassNuc
  InvMassNucSq         = InvMassNuc * InvMassNuc
  InvFmassSq           = 1.0_DP / FmassSq
  InvVFmassSq          = 1.0_DP / VFmassSq
  C%DmfOverM2          = C%dmf / Mass2
  RecoilFactor         = Mass2 * InvMassNuc * ( 1.0_DP - 0.5_DP * C%DmfOverM2 )

  C%F2OverMN2          = C%f2sq * InvMassNucSq
  C%HalfF2OverMN2      = 0.5_DP * C%F2OverMN2
  C%F2OverFmassMN2     = C%F2OverMN2 * InvFmassSq
  C%HalfF2OverFmassMN2 = 0.5_DP * C%F2OverFmassMN2

  C%GvfM2OverMN        = C%gvf * ( Mass2 * InvMassNuc )
  C%GvfDmfOverMN       = C%gvf * ( C%dmf * InvMassNuc )
  C%GvfM2OverVFMN      = C%GvfM2OverMN * InvVFmassSq
  C%GvfDmfOverVFMN     = C%GvfDmfOverMN * InvVFmassSq

  C%GaMinusGvM2M4      = ( gasq - gvsq ) * C%M2M4
  C%GaAmMinusGvVmM2M4  = ( gasq / AmassSq - gvsq / VmassSq ) * C%M2M4
  C%TwoMNGaSq          = 2.0_DP * MassNuc * gasq
  C%TwoMN2GaSq         = 2.0_DP * MassNuc * MassNuc * gasq

  C%cplA = (gvsq + 2.0_DP*anti*gva + gasq) + anti*2.0_DP*C%gaf*RecoilFactor
  C%cplB = (gvsq - 2.0_DP*anti*gva + gasq) - anti*2.0_DP*C%gaf*RecoilFactor
  C%cplC = C%F2OverMN2
  C%cplD = -C%F2OverMN2

  C%cplA2 = gvsq/VmassSq + gasq*InvAmassSq + 2.0_DP*anti*gva/AVmassSq + anti*2.0_DP*C%gaf/AFmassSq*RecoilFactor
  C%cplB2 = gvsq/VmassSq + gasq*InvAmassSq - 2.0_DP*anti*gva/AVmassSq - anti*2.0_DP*C%gaf/AFmassSq*RecoilFactor
  C%cplC2 = C%F2OverFmassMN2
  C%cplD2 = -C%F2OverFmassMN2

END SUBROUTINE Calc_AmpCoeffs

!!! calculate the amplitudes, keep the following unchanged

SUBROUTINE Calc_Ampsq( Enu, E2, E3, Mass2, Mass3, Mass4, U2, U4, ReactionIndex, IncludeCorrections, Coeffs, Ampsq )

  REAL(DP), INTENT(IN)  :: Enu, E2, E3, Mass2, Mass3, Mass4, U2, U4
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3)
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(OUT) :: Ampsq
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: E2f, P2sq, P2

  Ampsq = 0.0_DP
  E2f   = E2 - U2
  IF( E2f < Mass2 ) RETURN
  P2sq = E2f * E2f - Mass2 * Mass2
  IF( P2sq < 0.0_DP ) RETURN
  P2 = SQRT( P2sq )
  CALL Calc_Ampsq_PreP2( Enu, E2, E2f, P2, P2sq, E3, Mass2, Mass3, Mass4, U2, U4, &
                         ReactionIndex, IncludeCorrections, Coeffs, Ampsq )

END SUBROUTINE Calc_Ampsq


SUBROUTINE Calc_Ampsq_PreP2 &
  ( Enu, E2, E2f, P2, P2sq, E3, Mass2, Mass3, Mass4, U2, U4, ReactionIndex, IncludeCorrections, Coeffs, Ampsq )

  ! Evaluates the angle-integrated squared matrix element |M|^2 (Guo et al. 2020)
  ! reusing caller-computed incoming nucleon kinematics (E2f, P2, P2sq) and
  ! precomputed reaction/EOS invariants in Coeffs.
  REAL(DP), INTENT(IN)  :: Enu, E2, E2f, P2, P2sq, E3, Mass2, Mass3, Mass4, U2, U4
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3)
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(OUT) :: Ampsq
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: P1, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3
  REAL(DP) :: P1sq, P3sq, P4sq, Mass3Sq, Mass3Qu
  REAL(DP) :: Ia, Ib, Ic, Id, Ie, Ig, Ih, Ij, Ik, Il, A, B, Ct, D, E
  REAL(DP) :: del0, del1, alp0, alp1, eps0, bet0
  REAL(DP) :: cplE, cplG, cplH, cplJ, cplK, cplL, JFF, KFF, LFF
  REAL(DP) :: PaD1, PaD3, PaD5, PaD7, PaD9, PaDm1, PaDm3
  REAL(DP) :: PbD1, PbD3, PbD5, PbD7, PbDm1
  REAL(DP) :: PcD1, PcD3, PcD5, PcD7, PcD9, PcDm1
  REAL(DP) :: E4f, E1, Qmass, dmf, dU2, E4
  REAL(DP) :: Iam, Iap, Ibm, Ibp, Icm, Icp, Idp, Iem, Iep, Igp
  REAL(DP) :: tm3sq, tbet0, raw_ampsq
  REAL(DP) :: txi1, Ia2, tgam0, Ib2, txi3, Ic2, Id2, Ie2, Ig2, Ih2, Ij2, Ik2, Il2
  REAL(DP) :: cplE2, cplG2, cplH2, cplJ2, cplK2, cplL2
  REAL(DP) :: ZAP, Moments(7), IlAP, IlPP, IkAP, tIkAP, IkPP, tIkPP
  LOGICAL  :: ValidPseudoscalar, DoFF
  REAL(DP) :: IjAP, tIjAP, IGPP, tIgPP, cplLAP, cplKAP, cplJAP, cplLPP, cplKPP, cplGPP
  REAL(DP) :: ampsq_ff0, ampsq_pseudo
  REAL(DP) :: vb1, vc1, vb3, vc3, vg2, vg1, vg0, vgm1, vgm2, vh0, vh1, vh2
  REAL(DP) :: deltaP, S2, S3, S4, S5, S6, S7, S8, S9, pm2, pm3, pm4, pm5, pm6, pm7, pm8
  REAL(DP) :: InvPmaxPmin, InvPmaxPmin3, InvAmassFactor

  Ampsq = 0.0_DP

  E1  = Enu
  E4  = E1 + E2 - E3
  E4f = E4 - U4
  IF( E2f < Mass2 .OR. E4f < Mass4 ) RETURN
  Mass3Sq = Mass3 * Mass3
  P3sq    = E3 * E3 - Mass3Sq
  P4sq    = E4f * E4f - Coeffs%Mass4Sq
  IF( P3sq < 0.0_DP .OR. P2sq < 0.0_DP .OR. P4sq < 0.0_DP ) RETURN

  P1   = E1
  P1sq = E1 * E1
  P3   = SQRT( P3sq )
  P4   = SQRT( P4sq )

  Pmax = MIN( P1 + P2, P3 + P4 )
  Pmin = MAX( ABS(P1 - P2), ABS(P3 - P4) )
  IF( Pmax <= Pmin .OR. Pmin <= 0.0_DP ) RETURN

  Pmax2 = MIN( P1 + P4, P3 + P2 )
  Pmin2 = MAX( ABS(P1 - P4), ABS(P3 - P2) )
  IF( Pmax2 <= Pmin2 .OR. Pmin2 <= 0.0_DP ) RETURN

  Pmax3 = MIN( P1 + P3, P2 + P4 )
  Pmin3 = MAX( ABS(P1 - P3), ABS(P2 - P4) )
  IF( Pmax3 <= Pmin3 .OR. Pmin3 <= 0.0_DP ) RETURN

  DoFF  = ( IncludeCorrections(3) == 1 )
  dU2   = Coeffs%dU2
  dmf   = Coeffs%dmf
  Qmass = Coeffs%Qmass

  ! b^n - a^n = (b-a)*S_n with S_n = b*S_{n-1} + a^(n-1) (all terms positive)
  deltaP = Pmax - Pmin
  pm2    = Pmin * Pmin
  pm3    = pm2 * Pmin
  pm4    = pm2 * pm2
  pm5    = pm4 * Pmin
  pm6    = pm4 * pm2
  S2     = Pmax + Pmin
  S3     = Pmax * S2 + pm2
  S4     = Pmax * S3 + pm3
  S5     = Pmax * S4 + pm4
  S6     = Pmax * S5 + pm5
  S7     = Pmax * S6 + pm6
  PaD1   = deltaP
  PaD3   = deltaP * S3
  PaD5   = deltaP * S5
  PaD7   = deltaP * S7
  InvPmaxPmin = 1.0_DP / ( Pmax * Pmin )
  PaDm1  = -deltaP * InvPmaxPmin
  IF( DoFF )THEN
    pm7   = pm6 * Pmin
    pm8   = pm4 * pm4
    S8    = Pmax * S7 + pm7
    S9    = Pmax * S8 + pm8
    PaD9  = deltaP * S9
    PaDm3 = -PaD3 * ( InvPmaxPmin * InvPmaxPmin * InvPmaxPmin )
  END IF

  A  = E1 * E2f + 0.5_DP * ( P1sq + P2sq )
  B  = E3 * E4f + 0.5_DP * ( P3sq + P4sq )
  Ia = PiSqOver15 * ( 3.0_DP*PaD5 - 10.0_DP*(A + B)*PaD3 + 60.0_DP*A*B*PaD1 )

  deltaP = Pmax2 - Pmin2
  pm2    = Pmin2 * Pmin2
  pm3    = pm2 * Pmin2
  pm4    = pm2 * pm2
  S2     = Pmax2 + Pmin2
  S3     = Pmax2 * S2 + pm2
  S4     = Pmax2 * S3 + pm3
  S5     = Pmax2 * S4 + pm4
  PbD1   = deltaP
  PbD3   = deltaP * S3
  PbD5   = deltaP * S5
  IF( DoFF )THEN
    pm5   = pm4 * Pmin2
    pm6   = pm4 * pm2
    S6    = Pmax2 * S5 + pm5
    S7    = Pmax2 * S6 + pm6
    PbD7  = deltaP * S7
    PbDm1 = -deltaP / ( Pmax2 * Pmin2 )
  END IF

  Ct = E1 * E4f - 0.5_DP * ( P1sq + P4sq )
  D  = E2f * E3 - 0.5_DP * ( P2sq + P3sq )
  Ib = PiSqOver15 * ( 3.0_DP*PbD5 + 10.0_DP*(Ct + D)*PbD3 + 60.0_DP*Ct*D*PbD1 )

  del0 = -0.25_DP * ( P1sq - P2sq ) * ( P3sq - P4sq )
  del1 = E1 * E3 + 0.25_DP * ( -P1sq + P2sq - P3sq + P4sq )
  eps0 = A
  ! del2 = -0.25, eps1 = -0.5 -> del2*eps1^2 = -0.0625, 2*del2*eps1 = +0.25, eps1^2 = 0.25
  Ic = FourPiSq * ( -0.0625_DP * Inv7 * PaD7 &
       + ( 0.25_DP * eps0 + 0.25_DP * del1 ) * Inv5 * PaD5 &
       + ( -0.25_DP * eps0 * eps0 - del1 * eps0 + 0.25_DP * del0 ) * Inv3 * PaD3 &
       + ( del1 * eps0 * eps0 - del0 * eps0 ) * PaD1 &
       - del0 * eps0 * eps0 * PaDm1 )

  deltaP = Pmax3 - Pmin3
  pm2    = Pmin3 * Pmin3
  pm3    = pm2 * Pmin3
  pm4    = pm2 * pm2
  pm5    = pm4 * Pmin3
  pm6    = pm4 * pm2
  S2     = Pmax3 + Pmin3
  S3     = Pmax3 * S2 + pm2
  S4     = Pmax3 * S3 + pm3
  S5     = Pmax3 * S4 + pm4
  S6     = Pmax3 * S5 + pm5
  S7     = Pmax3 * S6 + pm6
  PcD1   = deltaP
  PcD3   = deltaP * S3
  PcD5   = deltaP * S5
  PcD7   = deltaP * S7
  InvPmaxPmin3 = 1.0_DP / ( Pmax3 * Pmin3 )
  PcDm1  = -deltaP * InvPmaxPmin3
  IF( DoFF )THEN
    pm7  = pm6 * Pmin3
    pm8  = pm4 * pm4
    S8   = Pmax3 * S7 + pm7
    S9   = Pmax3 * S8 + pm8
    PcD9 = deltaP * S9
  END IF

  alp0 = 0.25_DP * ( P1sq - P3sq ) * ( P2sq - P4sq )
  alp1 = E1 * E2f + 0.25_DP * ( P1sq + P2sq - P3sq - P4sq )
  E    = E1 * E3 - 0.5_DP * ( P1sq + P3sq )
  bet0 = E
  ! alp2 = 0.25, bet1 = 0.5 -> alp2*bet1^2 = 0.0625, 2*alp2*bet1 = 0.25, bet1^2 = 0.25
  Id = FourPiSq * ( 0.0625_DP * Inv7 * PcD7 &
       + ( 0.25_DP * bet0 + 0.25_DP * alp1 ) * Inv5 * PcD5 &
       + ( 0.25_DP * bet0 * bet0 + alp1 * bet0 + 0.25_DP * alp0 ) * Inv3 * PcD3 &
       + ( alp1 * bet0 * bet0 + alp0 * bet0 ) * PcD1 &
       - alp0 * bet0 * bet0 * PcDm1 )

  Ie = PiSqOver15 * ( 3.0_DP*PaD5 - 20.0_DP*A*PaD3 + 60.0_DP*A*A*PaD1 )
  Ig = PiSqOver15 * ( 3.0_DP*PcD5 + 20.0_DP*E*PcD3 + 60.0_DP*E*E*PcD1 )
  Ih = FourPiSq * ( 0.125_DP * Inv5 * PcD5 + ( 0.25_DP*bet0 + 0.5_DP*alp1 ) * Inv3 * PcD3 &
       + ( alp1*bet0 + 0.5_DP*alp0 ) * PcD1 - alp0*bet0*PcDm1 )
  Ij = PiSqOver15 * ( -10.0_DP*PaD3 + 60.0_DP*A*PaD1 )
  Ik = PiSqOver15 * (  10.0_DP*PcD3 + 60.0_DP*E*PcD1 )
  Il = FourPiSq * PaD1

  Mass3Qu = Mass3Sq * Mass3Sq

  cplE = Coeffs%F2OverMN2 * ( -0.5_DP*Mass3Sq + dU2*(E3 - E1) - 0.5_DP*Coeffs%dU2Sq )
  cplG = Coeffs%GvfM2OverMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
       + Coeffs%HalfF2OverMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq - dU2*(E1 + E2f) - 0.25_DP*Coeffs%dU2Sq )
  cplH = Coeffs%HalfF2OverMN2 * ( 2.0_DP*Qmass + Mass3Sq + dU2*(3.0_DP*E1 - E3 + 2.0_DP*E4f) )

  JFF  = ( -Mass3Sq*(E1 + 0.5_DP*E2f + 0.5_DP*E4f) + Qmass*(E3 - 3.0_DP*E1) &
         + 0.5_DP*dU2*(E4f*(3.0_DP*E3 - 5.0_DP*E1) + E2f*(E3 + E1) + E3*E3 - P1sq - 2.0_DP*Qmass) &
         + Coeffs%dU2Sq*(E1 - E3 - E4f) + 0.5_DP*Coeffs%dU2Cu ) * dU2
  cplJ = Coeffs%GvfDmfOverMN * 0.5_DP * ( Mass3Sq - dU2*(E1 + E3) ) + Coeffs%HalfF2OverMN2 * JFF

  KFF  = -(Mass2 + 3.0_DP*Mass4)*Mass2*0.25_DP*Mass3Sq + Coeffs%QmassSq + Qmass*0.25_DP*Mass3Sq - 0.125_DP*Mass3Qu &
       + dU2*( 0.5_DP*Qmass*(3.0_DP*E1 - E2f + E3 + 3.0_DP*E4f) &
               + 0.25_DP*Mass3Sq*(2.0_DP*E2f + E3 + E1) + Coeffs%M2M4*(E3 - E1) ) &
       + Coeffs%dU2Sq*( 0.25_DP*(Coeffs%Mass2Sq - Coeffs%M2M4 - 3.0_DP*Qmass) &
               + E4f*0.5_DP*(2.0_DP*E1 - E2f + E3 + E4f) + E2f*(0.5_DP*E1 - E3) + 0.5_DP*P1sq ) &
       + Coeffs%dU2Cu*0.25_DP*( -E1 + 2.0_DP*E2f - E3 - 2.0_DP*E4f ) + 0.125_DP*Coeffs%dU2Qu
  cplK = Coeffs%GaMinusGvM2M4 &
       + Coeffs%GvfM2OverMN*0.5_DP*( -3.0_DP*Mass3Sq + 4.0_DP*dU2*(E3 - E1) - Coeffs%dU2Sq &
               + Coeffs%DmfOverM2*(2.0_DP*Qmass + Mass3Sq + dU2*(E4f + 2.0_DP*E1 - E3)) ) &
       + Coeffs%HalfF2OverMN2 * KFF

  LFF  = ( Mass3Sq*(Mass2 + Mass4)**2 - 4.0_DP*Coeffs%QmassSq &
         + dU2*( -Mass3Sq*(E2f + E4f + E1) - 2.0_DP*E3*(Coeffs%Mass2Sq + Coeffs%M2M4) &
                 + 2.0_DP*Qmass*(E2f - 3.0_DP*E4f - E1) ) &
         + 2.0_DP*Coeffs%dU2Sq*( E2f*E3 + E4f*(E2f - E4f - E1) + Qmass ) &
         + Coeffs%dU2Cu*( -E2f + E4f + E1 ) ) * ( 0.25_DP * dU2 * E1 )
  cplL = Coeffs%GvfM2OverMN * dU2 * E1 * ( Mass3Sq - dU2*E3 &
         - 0.5_DP*Coeffs%DmfOverM2*(Qmass + 0.5_DP*Mass3Sq + dU2*E4f - 0.5_DP*Coeffs%dU2Sq) ) &
       + Coeffs%HalfF2OverMN2 * LFF

  raw_ampsq = Coeffs%cplA*Ia + Coeffs%cplB*Ib + Coeffs%cplC*Ic + Coeffs%cplD*Id + cplE*Ie + cplG*Ig + cplH*Ih &
            + cplJ*Ij + cplK*Ik + cplL*Il

  ampsq_ff0    = 0.0_DP
  ampsq_pseudo = 0.0_DP
  IF (ReactionIndex == 3 .OR. ReactionIndex == 4) THEN
     Ampsq = MAX(0.0_DP, -raw_ampsq)
  ELSE
     Ampsq = MAX(0.0_DP, raw_ampsq)
  END IF

  !!! adding form-factor dependences
  tm3sq = Mass3Sq + 2.0_DP*dU2*(E1 - E3) + Coeffs%dU2Sq
  IF( DoFF ) THEN
    tbet0 = 0.25_DP * ( P1sq - P2sq ) * ( P4sq - P3sq )
    txi1  = 0.5_DP * tm3sq - E1 * E3 + 0.25_DP * ( P1sq - P2sq + P3sq - P4sq )

    Iap = PiSqOver15 * ( (15.0_DP*Inv7)*PaD7 - 6.0_DP*(A + B)*PaD5 + 20.0_DP*A*B*PaD3 )
    Iam = PiSqOver15 * ( 5.0_DP*PaD3 - 30.0_DP*(A + B)*PaD1 - 60.0_DP*A*B*PaDm1 )
    Ia2 = 4.0_DP * ( 0.5_DP*Iap + 2.0_DP*txi1*Ia - 2.0_DP*tbet0*Iam )

    tgam0 = 0.25_DP * ( P1sq - P4sq ) * ( P2sq - P3sq )
    Ibp = PiSqOver15 * ( (15.0_DP*Inv7)*PbD7 + 6.0_DP*(Ct + D)*PbD5 + 20.0_DP*Ct*D*PbD3 )
    Ibm = PiSqOver15 * ( 5.0_DP*PbD3 + 30.0_DP*(Ct + D)*PbD1 - 60.0_DP*Ct*D*PbDm1 )
    Ib2 = 4.0_DP * ( 0.5_DP*Ibp + 2.0_DP*txi1*Ib - 2.0_DP*tgam0*Ibm )

    Icp = FourPiSq * ( -0.0625_DP * Inv9 * PaD9 &
          + ( 0.25_DP*eps0 + 0.25_DP*del1 ) * Inv7 * PaD7 &
          + ( -0.25_DP*eps0*eps0 - del1*eps0 + 0.25_DP*del0 ) * Inv5 * PaD5 &
          + ( del1*eps0*eps0 - del0*eps0 ) * Inv3 * PaD3 &
          + del0*eps0*eps0*PaD1 )
    Icm = FourPiSq * ( -0.0625_DP * Inv5 * PaD5 &
          + ( 0.25_DP*eps0 + 0.25_DP*del1 ) * Inv3 * PaD3 &
          + ( -0.25_DP*eps0*eps0 - del1*eps0 + 0.25_DP*del0 ) * PaD1 &
          - ( del1*eps0*eps0 - del0*eps0 ) * PaDm1 &
          - Inv3 * del0 * eps0 * eps0 * PaDm3 )

    Ic2 = 4.0_DP * ( 0.5_DP*Icp + 2.0_DP*txi1*Ic - 2.0_DP*tbet0*Icm )
    vb1  = 2.0_DP * ( P1sq + P2sq )
    vc1  = ( P1sq - P2sq )**2
    vb3  = 2.0_DP * ( P3sq + P4sq )
    vc3  = ( P3sq - P4sq )**2
    vg2  = 1.0_DP
    vg1  = -( vb1 + vb3 )
    vg0  = vb1 * vb3 + vc1 + vc3
    vgm1 = -( vb1 * vc3 + vb3 * vc1 )
    vgm2 = vc1 * vc3
    vh0  = A * A
    vh1  = -A
    vh2  = 0.25_DP
    Ic2  = Ic2 - PiSq * ( (vh2*vg2)                   * (PaD9 * Inv9) &
                        + (vh2*vg1 + vh1*vg2)         * (PaD7 * Inv7) &
                        + (vh2*vg0 + vh1*vg1 + vh0*vg2) * (PaD5 * Inv5) &
                        + (vh2*vgm1 + vh1*vg0 + vh0*vg1) * (PaD3 * Inv3) &
                        + (vh2*vgm2 + vh1*vgm1 + vh0*vg0) * PaD1        &
                        - (vh1*vgm2 + vh0*vgm1)       * PaDm1           &
                        - (vh0*vgm2)                  * (PaDm3 * Inv3) )

    txi3 = 0.5_DP*tm3sq - E1*E3 + 0.5_DP*(P1sq + P3sq)
    Idp  = FourPiSq * ( 0.0625_DP * Inv9 * PcD9 &
          + ( 0.25_DP*bet0 + 0.25_DP*alp1 ) * Inv7 * PcD7 &
          + ( 0.25_DP*bet0*bet0 + alp1*bet0 + 0.25_DP*alp0 ) * Inv5 * PcD5 &
          + ( alp1*bet0*bet0 + alp0*bet0 ) * Inv3 * PcD3 &
          + alp0*bet0*bet0*PcD1 )
    Id2  = 4.0_DP * ( -Idp + 2.0_DP*txi3*Id )

    Iep = PiSqOver15 * ( (15.0_DP*Inv7)*PaD7 - 12.0_DP*A*PaD5 + 20.0_DP*A*A*PaD3 )
    Iem = PiSqOver15 * ( 5.0_DP*PaD3 - 60.0_DP*A*PaD1 - 60.0_DP*A*A*PaDm1 )
    Ie2 = 4.0_DP * ( 0.5_DP*Iep + 2.0_DP*txi1*Ie - 2.0_DP*tbet0*Iem )

    Igp = PiSqOver15 * ( (15.0_DP*Inv7)*PcD7 + 12.0_DP*E*PcD5 + 20.0_DP*E*E*PcD3 )
    Ig2 = 4.0_DP * ( -Igp + 2.0_DP*txi3*Ig )

    Ih2 = 4.0_DP * ( tm3sq*Ih - 2.0_DP*Id )
    Ij2 = 4.0_DP * ( tm3sq*Ij - 2.0_DP*Ih )
    Ik2 = 4.0_DP * ( tm3sq*Ik - 2.0_DP*Ig )
    Il2 = 4.0_DP * ( tm3sq*Il - 2.0_DP*Ik )

    cplE2 = Coeffs%F2OverFmassMN2 * ( -0.5_DP*Mass3Sq + dU2*(E3 - E1) - 0.5_DP*Coeffs%dU2Sq )
    cplG2 = Coeffs%GvfM2OverVFMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
          + Coeffs%HalfF2OverFmassMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq - dU2*(E1 + E2f) - 0.25_DP*Coeffs%dU2Sq )
    cplH2 = Coeffs%HalfF2OverFmassMN2 * ( 2.0_DP*Qmass + Mass3Sq + dU2*(3.0_DP*E1 - E3 + 2.0_DP*E4f) )
    cplJ2 = Coeffs%GvfDmfOverVFMN * 0.5_DP * ( Mass3Sq - dU2*(E1 + E3) ) + Coeffs%HalfF2OverFmassMN2 * JFF
    cplK2 = Coeffs%GaAmMinusGvVmM2M4 &
          + Coeffs%GvfM2OverVFMN*0.5_DP*( -3.0_DP*Mass3Sq + 4.0_DP*dU2*(E3 - E1) - Coeffs%dU2Sq &
                  + Coeffs%DmfOverM2*(2.0_DP*Qmass + Mass3Sq + dU2*(E4f + 2.0_DP*E1 - E3)) ) &
          + Coeffs%HalfF2OverFmassMN2 * KFF
    cplL2 = Coeffs%GvfM2OverVFMN * dU2 * E1 * ( Mass3Sq - dU2*E3 &
            - 0.5_DP*Coeffs%DmfOverM2*(Qmass + 0.5_DP*Mass3Sq + dU2*E4f - 0.5_DP*Coeffs%dU2Sq) ) &
          + Coeffs%HalfF2OverFmassMN2 * LFF

    ampsq_ff0 = Coeffs%cplA2*Ia2 + Coeffs%cplB2*Ib2 + Coeffs%cplC2*Ic2 + Coeffs%cplD2*Id2 &
              + cplE2*Ie2 + cplG2*Ig2 + cplH2*Ih2 + cplJ2*Ij2 + cplK2*Ik2 + cplL2*Il2
    IF( Ampsq + ampsq_ff0 >= 0.0_DP ) Ampsq = Ampsq + ampsq_ff0
  END IF

  !!! adding pseudoscalar terms w/o form factor dependence
  IF( IncludeCorrections(2) == 1 ) THEN

    ZAP = mpi*mpi - tm3sq + 2.0_DP*E1*E3 - P1sq - P3sq

    CALL Calc_PseudoscalarMoments( Pmin3, Pmax3, ZAP, Moments, ValidPseudoscalar, &
                                   InvAB_Option=InvPmaxPmin3, NeedMoment3_Option=DoFF )
    IF( .NOT. ValidPseudoscalar )THEN
      ! A negative amplitude reports an invalid denominator to the caller.
      Ampsq = -1.0_DP
      RETURN
    END IF

    IF( .NOT. DoFF )THEN
      IlAP  = FourPiSq * Moments(1)
      IlPP  = FourPiSq * Moments(5)
      tIkAP = 2.0_DP * PiSq * Moments(2)
      tIkPP = 2.0_DP * PiSq * Moments(6)
      tIjAP = FourPiSq * alp0 * Moments(4)
      tIgPP = PiSq * Moments(7)
    ELSE
      InvAmassFactor = FourPiSq * InvAmassSq
      IlAP  = 4.0_DP * InvAmassFactor * ( MassMy*Moments(1) - PcD1 )
      IlPP  = 4.0_DP * InvAmassFactor * ( MassMy*Moments(5) - Moments(1) )
      tIkAP = 2.0_DP * InvAmassFactor * ( MassMy*Moments(2) - PcD3*Inv3 )
      tIkPP = 2.0_DP * InvAmassFactor * ( MassMy*Moments(6) - Moments(2) )
      tIjAP = 4.0_DP * InvAmassFactor * alp0 * ( MassMy*Moments(4) + PcDm1 )
      tIgPP = InvAmassFactor * ( MassMy*Moments(7) - Moments(3) )
    END IF

    IkAP = E * IlAP + tIkAP
    IkPP = E * IlPP + tIkPP
    IjAP = alp1 * IlAP + 0.5_DP * tIkAP + tIjAP
    IgPP = E * E * IlPP + 2.0_DP * E * tIkPP + tIgPP

    cplLAP = Coeffs%TwoMNGaSq * dU2 * E1 * ( 2.0_DP*Mass2*Mass3Sq - dmf*(Qmass + 0.5_DP*Mass3Sq) &
           - dU2*(2.0_DP*E3*Mass2 + E4f*dmf) + 0.5_DP*Coeffs%dU2Sq*dmf )
    cplKAP = Coeffs%TwoMNGaSq * ( Mass2*(Coeffs%dU2Sq - Mass3Sq) + dmf*dU2*(E2f + E1) )
    cplJAP = Coeffs%TwoMNGaSq * dmf * ( Mass3Sq - dU2*(E1 + E3) )

    cplLPP = Coeffs%TwoMN2GaSq * dU2 * E1 * ( Mass3Qu - Mass3Sq*Coeffs%DmfSq &
           + dU2*( -Mass3Sq*(3.0_DP*E3 - 2.0_DP*E1) + Coeffs%DmfSq*E3 ) &
           + Coeffs%dU2Sq*( Mass3Sq + 2.0_DP*E3*(E3 - E1) ) - Coeffs%dU2Cu*E3 )
    cplKPP = Coeffs%TwoMN2GaSq * ( -0.5_DP*Mass3Qu + 0.5_DP*Coeffs%DmfSq*Mass3Sq &
           + dU2*Mass3Sq*(E3 - 3.0_DP*E1) + Coeffs%dU2Sq*(2.0_DP*E1*E3 - 0.5_DP*Coeffs%DmfSq) &
           + Coeffs%dU2Cu*(E4f - E2f) - 0.5_DP*Coeffs%dU2Qu )
    cplGPP = Coeffs%TwoMN2GaSq * ( Mass3Sq - Coeffs%dU2Sq )

    ampsq_pseudo = cplLAP*IlAP + cplKAP*IkAP + cplJAP*IjAP + cplLPP*IlPP + cplKPP*IkPP + cplGPP*IgPP
    IF( Ampsq + ampsq_pseudo >= 0.0_DP ) Ampsq = Ampsq + ampsq_pseudo
  END IF

  ! Crossing (Guo Eq. 39): for the 3-body channels EVERY term of |M|^2 (LO, WM, FF, PS)
  ! changes sign. Apply the sign to the full sum once, then clip once.
  IF (ReactionIndex == 3 .OR. ReactionIndex == 4) THEN
    Ampsq = MAX(0.0_DP, -(raw_ampsq + ampsq_ff0 + ampsq_pseudo))
  END IF

END SUBROUTINE Calc_Ampsq_PreP2


SUBROUTINE Integrate_E3_Row_2D &
  ( Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT, &
    ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, RowSum, Valid )
  ! Evaluates the inner Gauss-Legendre quadrature over E3 for one E2 node in
  ! Integral_2D inside wlSemiLeptonicPhysicsModule2D. Reuses exp(-(E3-Mu3)/T)
  ! to form both Fermi-Dirac factors with a single EXP per node, hoists all
  ! E2-row invariants, and evaluates the DoFF=.FALSE. LO+WM amplitude in a
  ! branchless SIMD loop over j = 1..nE (CPU & GPU compatible; zero heap/auto).
  REAL(DP), INTENT(IN)  :: Enu, E2, E2f, P2, P2sq, E3_min, dE3
  REAL(DP), INTENT(IN)  :: Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)
  REAL(DP), INTENT(OUT) :: RowSum
  LOGICAL , INTENT(OUT) :: Valid
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP), PARAMETER :: FDCutHigh = 40.0_DP
  INTEGER  :: j
  LOGICAL  :: UseSharedExp
  REAL(DP) :: E3, E4, xf3, xf4, Occ34, xamp, C_fd, ExpNegC, x3, x4, u3
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
  INTEGER,  PARAMETER :: nRowMax = 64
  INTEGER  :: k, nAct
  LOGICAL  :: UseFastRow, AllValidKin
  REAL(DP) :: x3_lo, x3_hi, x4_lo, x4_hi, OccConst
  REAL(DP) :: E1, E4f_base, Mass3Sq, Mass4Sq, MinKin
  REAL(DP) :: E3_v(nRowMax), E4f_v(nRowMax), W_v(nRowMax), P3sq_v(nRowMax), P4sq_v(nRowMax)
#endif

  RowSum = 0.0_DP
  Valid  = .TRUE.

  ! Sterbenz-safe nucleon difference (E2 - Mu4) before adding (Enu - Mu3)
  C_fd         = ( ( E2 - Mu4 ) + ( Enu - Mu3 ) ) * InvT
  UseSharedExp = ( ABS( C_fd ) <= 2.0_DP * FDCutHigh )
  ExpNegC      = 0.0_DP
  IF( UseSharedExp ) ExpNegC = EXP( -C_fd )

#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
  UseFastRow = ( nE <= nRowMax .AND. IncludeCorrections(3) == 0 .AND. E2f >= Mass2 .AND. P2sq >= 0.0_DP )
  IF( .NOT. UseFastRow )THEN
#else
  IF( IncludeCorrections(3) == 0 .AND. E2f >= Mass2 .AND. P2sq >= 0.0_DP )THEN
    CALL Eval_Row_Ampsq_Device &
      ( .FALSE., Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, &
        Mu3, Mu4, InvT, C_fd, UseSharedExp, ExpNegC, ReactionIndex, IncludeCorrections, &
        Coeffs, nE, xa, wxa, RowSum, Valid )
    RETURN
  END IF
#endif
    DO j = 1, nE
      E3 = xa(j) * dE3 + E3_min
      E4 = Enu + E2 - E3
      x3 = ( E3 - Mu3 ) * InvT
      x4 = ( E4 - Mu4 ) * InvT
      IF( x3 > FDCutHigh )THEN
        xf3 = 1.0_DP
        xf4 = FD_InvT( -E4, -Mu4, InvT )
      ELSE IF( UseSharedExp .AND. ABS( x3 ) <= FDCutHigh .AND. ABS( x4 ) <= FDCutHigh )THEN
        u3    = EXP( -x3 )
        Occ34 = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
      ELSE
        xf3 = FD_InvT( -E3, -Mu3, InvT )
        IF( xf3 == 0.0_DP ) CYCLE
        xf4   = FD_InvT( -E4, -Mu4, InvT )
        Occ34 = xf3 * xf4
      END IF
      IF( x3 > FDCutHigh ) Occ34 = xf3 * xf4
      IF( Occ34 == 0.0_DP ) CYCLE
      CALL Calc_Ampsq_PreP2( Enu, E2, E2f, P2, P2sq, E3, Mass2, Mass3, Mass4, U2, U4, &
                             ReactionIndex, IncludeCorrections, Coeffs, xamp )
      IF( xamp < 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      RowSum = RowSum + ( Occ34 * xamp * wxa(j) )
    END DO
    RETURN
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
  END IF

  ! --- Fast vectorized E3-row path for reactions 1 & 2 with DoFF = .FALSE. ---
  E1       = Enu
  E4f_base = E1 + E2 - U4
  Mass3Sq  = Mass3 * Mass3
  Mass4Sq  = Coeffs%Mass4Sq

  ! Pass 1: row-level monotonic FD classification (E3 in [E3_min, E3_min+dE3])
  ! unlocks branchless SIMD loops with 0 or 1 division per node.
  x3_lo  = ( E3_min - Mu3 ) * InvT
  x3_hi  = ( E3_min + dE3 - Mu3 ) * InvT
  x4_lo  = ( E1 + E2 - ( E3_min + dE3 ) - Mu4 ) * InvT
  x4_hi  = ( E1 + E2 - E3_min - Mu4 ) * InvT
  MinKin = HUGE( 1.0_DP )

  IF( x3_lo > FDCutHigh .AND. x4_lo > FDCutHigh )THEN
    ! Entire row unblocked: Occ34 == 1.0_DP (zero EXP, zero divisions).
    nAct = nE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
    !$OMP SIMD PRIVATE(E3, E4) REDUCTION(MIN:MinKin)
#endif
    DO j = 1, nE
      E3        = xa(j) * dE3 + E3_min
      E4        = E4f_base - E3
      E3_v(j)   = E3
      E4f_v(j)  = E4
      W_v(j)    = wxa(j)
      P3sq_v(j) = E3 * E3 - Mass3Sq
      P4sq_v(j) = E4 * E4 - Mass4Sq
      MinKin    = MIN( MinKin, E4 - Mass4, P3sq_v(j), P4sq_v(j) )
    END DO
    AllValidKin = ( MinKin >= 0.0_DP )
  ELSE IF( x3_hi <= -FDCutHigh .AND. x4_hi <= -FDCutHigh )THEN
    ! Entire row in Boltzmann tail for both particles: Occ34 = exp(C_fd) is constant across E3.
    IF( C_fd < -745.0_DP ) RETURN
    OccConst = EXP( C_fd )
    IF( OccConst == 0.0_DP ) RETURN
    nAct = nE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
    !$OMP SIMD PRIVATE(E3, E4) REDUCTION(MIN:MinKin)
#endif
    DO j = 1, nE
      E3        = xa(j) * dE3 + E3_min
      E4        = E4f_base - E3
      E3_v(j)   = E3
      E4f_v(j)  = E4
      W_v(j)    = OccConst * wxa(j)
      P3sq_v(j) = E3 * E3 - Mass3Sq
      P4sq_v(j) = E4 * E4 - Mass4Sq
      MinKin    = MIN( MinKin, E4 - Mass4, P3sq_v(j), P4sq_v(j) )
    END DO
    AllValidKin = ( MinKin >= 0.0_DP )
  ELSE IF( UseSharedExp .AND. x3_lo >= -FDCutHigh .AND. x3_hi <= FDCutHigh &
           .AND. x4_lo >= -FDCutHigh .AND. x4_hi <= FDCutHigh )THEN
    ! Entire row in single-EXP shared window: 1 division per node instead of 3.
    nAct = nE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
    !$OMP SIMD PRIVATE(E3, E4, x3, u3, Occ34) REDUCTION(MIN:MinKin)
#endif
    DO j = 1, nE
      E3        = xa(j) * dE3 + E3_min
      E4        = E4f_base - E3
      x3        = ( E3 - Mu3 ) * InvT
      u3        = EXP( -x3 )
      Occ34     = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
      E3_v(j)   = E3
      E4f_v(j)  = E4
      W_v(j)    = Occ34 * wxa(j)
      P3sq_v(j) = E3 * E3 - Mass3Sq
      P4sq_v(j) = E4 * E4 - Mass4Sq
      MinKin    = MIN( MinKin, E4 - Mass4, P3sq_v(j), P4sq_v(j) )
    END DO
    AllValidKin = ( MinKin >= 0.0_DP )
  ELSE IF( x3_lo > FDCutHigh .AND. x4_lo >= -FD_MaxExponent )THEN
    ! Entire row has unblocked lepton (xf3 == 1.0) and non-overflowing nucleon exponent:
    ! Occ34 = 1 / (1 + exp(-x4)) in a single branchless SIMD loop (covers ~66% of muon rows).
    nAct = nE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
    !$OMP SIMD PRIVATE(E3, E4, x4, Occ34) REDUCTION(MIN:MinKin)
#endif
    DO j = 1, nE
      E3        = xa(j) * dE3 + E3_min
      E4        = E4f_base - E3
      x4        = ( E1 + E2 - E3 - Mu4 ) * InvT
      Occ34     = MERGE( 1.0_DP, 1.0_DP / ( 1.0_DP + EXP( MIN( -x4, FD_MaxExponent ) ) ), x4 > FDCutHigh )
      E3_v(j)   = E3
      E4f_v(j)  = E4
      W_v(j)    = Occ34 * wxa(j)
      P3sq_v(j) = E3 * E3 - Mass3Sq
      P4sq_v(j) = E4 * E4 - Mass4Sq
      MinKin    = MIN( MinKin, E4 - Mass4, P3sq_v(j), P4sq_v(j) )
    END DO
    AllValidKin = ( MinKin >= 0.0_DP )
  ELSE IF( x4_lo > FDCutHigh .AND. x3_lo >= -FD_MaxExponent )THEN
    ! Entire row has unblocked nucleon (xf4 == 1.0) and non-overflowing lepton exponent.
    nAct = nE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
    !$OMP SIMD PRIVATE(E3, E4, x3, Occ34) REDUCTION(MIN:MinKin)
#endif
    DO j = 1, nE
      E3        = xa(j) * dE3 + E3_min
      E4        = E4f_base - E3
      x3        = ( E3 - Mu3 ) * InvT
      Occ34     = MERGE( 1.0_DP, 1.0_DP / ( 1.0_DP + EXP( MIN( -x3, FD_MaxExponent ) ) ), x3 > FDCutHigh )
      E3_v(j)   = E3
      E4f_v(j)  = E4
      W_v(j)    = Occ34 * wxa(j)
      P3sq_v(j) = E3 * E3 - Mass3Sq
      P4sq_v(j) = E4 * E4 - Mass4Sq
      MinKin    = MIN( MinKin, E4 - Mass4, P3sq_v(j), P4sq_v(j) )
    END DO
    AllValidKin = ( MinKin >= 0.0_DP )
  ELSE
    nAct        = 0
    AllValidKin = .TRUE.
    DO j = 1, nE
      E3 = xa(j) * dE3 + E3_min
      E4 = E1 + E2 - E3
      x3 = ( E3 - Mu3 ) * InvT
      x4 = ( E4 - Mu4 ) * InvT
      IF( x3 > FDCutHigh )THEN
        IF( x4 > FDCutHigh )THEN
          Occ34 = 1.0_DP
        ELSE
          Occ34 = FD_InvT( -E4, -Mu4, InvT )
        END IF
      ELSE IF( UseSharedExp .AND. ABS( x3 ) <= FDCutHigh .AND. ABS( x4 ) <= FDCutHigh )THEN
        u3    = EXP( -x3 )
        Occ34 = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
      ELSE
        xf3 = FD_InvT( -E3, -Mu3, InvT )
        IF( xf3 == 0.0_DP ) CYCLE
        Occ34 = xf3 * FD_InvT( -E4, -Mu4, InvT )
      END IF
      IF( Occ34 == 0.0_DP ) CYCLE
      nAct         = nAct + 1
      E3_v(nAct)   = E3
      E4f_v(nAct)  = E4f_base - E3
      W_v(nAct)    = Occ34 * wxa(j)
      P3sq_v(nAct) = E3 * E3 - Mass3Sq
      P4sq_v(nAct) = E4f_v(nAct) * E4f_v(nAct) - Mass4Sq
      IF( E4f_v(nAct) < Mass4 .OR. P3sq_v(nAct) < 0.0_DP .OR. P4sq_v(nAct) < 0.0_DP ) AllValidKin = .FALSE.
    END DO
  END IF
  IF( nAct == 0 ) RETURN

  CALL Eval_Row_Ampsq_Fast &
    ( nAct, AllValidKin, .FALSE., Enu, E2, E2f, P2, P2sq, Mass2, Mass3, Mass4, U2, U4, &
      ReactionIndex, IncludeCorrections, Coeffs, E3_v(1:nAct), E4f_v(1:nAct), &
      P3sq_v(1:nAct), P4sq_v(1:nAct), W_v(1:nAct), RowSum, Valid )
#endif
END SUBROUTINE Integrate_E3_Row_2D


#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
SUBROUTINE Eval_Row_Ampsq_Fast &
  ( nAct, AllValidKinIn, Crossing, Enu, E2, E2f, P2, P2sq, Mass2, Mass3, Mass4, U2, U4, &
    ReactionIndex, IncludeCorrections, Coeffs, E3_v, E4f_v, P3sq_v, P4sq_v, W_v, RowSum, Valid )
  ! Shared CPU-SIMD LO+WM+PS amplitude evaluator for DoFF=.FALSE. rows in both
  ! Integrate_E3_Row_2D (Reactions 1 & 2, Crossing=.FALSE.) and
  ! Integrate_E3_Row_2D_D (Reaction 3, Crossing=.TRUE. with E3_v = -E3).
  ! Excluded from GPU offload builds to avoid 64-element per-thread stack arrays
  ! and excessive VGPR pressure; GPU builds use the scalar Calc_Ampsq_PreP2 loop.
  INTEGER,  INTENT(IN) :: nAct, ReactionIndex, IncludeCorrections(3)
  LOGICAL,  INTENT(IN) :: AllValidKinIn, Crossing
  REAL(DP), INTENT(IN) :: Enu, E2, E2f, P2, P2sq, Mass2, Mass3, Mass4, U2, U4
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(IN) :: E3_v(nAct), E4f_v(nAct), P3sq_v(nAct), P4sq_v(nAct), W_v(nAct)
  REAL(DP), INTENT(OUT) :: RowSum
  LOGICAL,  INTENT(OUT) :: Valid

  INTEGER, PARAMETER :: nRowMax = 64
  INTEGER  :: k
  LOGICAL  :: AllValidKin, ValidPS, DoWM, DoPS, AllFastPosZAP
  REAL(DP) :: E1, P1, P1sq, E4f_base, Mass3Sq, Mass3Qu, P1pP2, AbsP1mP2, P1mP2sq, P1pP2sq
  REAL(DP) :: dU2, dmf, Qmass, A_row, A_row2, cplG_row, cplKAP_row, cplGPP_row
  REAL(DP) :: cplE0, cplE1, cplH0, cplH1, cplJ0, cplJ1, cplJ2, cplK0, cplK1, cplL0, cplL1, cplL2
  REAL(DP) :: Amp_v(nRowMax)
  REAL(DP) :: Pmin3_v(nRowMax), Pmax3_v(nRowMax), InvP3_v(nRowMax)
  REAL(DP) :: E_v(nRowMax), alp0_v(nRowMax), alp1_v(nRowMax)
  REAL(DP) :: ZAP_v(nRowMax), SqrtZAP_v(nRowMax), Atan_v(nRowMax)
  REAL(DP) :: E3, xamp, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, deltaP, uSq, vSq, uvP, uQu, vQu
  REAL(DP) :: S2, S3, S4, S5, S6, S7
  REAL(DP) :: InvPP, InvPP3, PP, PP3, InvAll, MinMargin, pm2
  REAL(DP) :: B, Ct, D, del0, del1, alp0, alp1, Ev
  REAL(DP) :: cplE, cplH, cplJ, cplK, cplL, raw_ampsq, amp_out
  REAL(DP) :: tm3sq, ZAP, Moments(7), IlAP, IlPP, tIkAP, tIkPP, tIjAP, tIgPP
  REAL(DP) :: IkAP, IkPP, IjAP, IgPP, cplLAP, cplJAP, cplLPP, cplKPP, ampsq_ps
  REAL(DP) :: cplLAP0, cplLAP1, cplJAP0, cplJAP1, cplLPP0, cplLPP1, cplLPP2, cplKPP0, cplKPP1
  REAL(DP) :: m1, m2, m4, m5, m6, m7, InvS3S4
  REAL(DP) :: P3, P4, E4fk, P3sqk, P4sqk, SafeProd, TwoThirds, FourThirds, OneFifth
  REAL(DP) :: SumA, SumB, SumC

  RowSum      = 0.0_DP
  Valid       = .TRUE.
  AllValidKin = AllValidKinIn .AND. ( nAct <= nRowMax )

  E1         = Enu
  P1         = E1
  P1sq       = E1 * E1
  E4f_base   = E1 + E2 - U4
  Mass3Sq    = Mass3 * Mass3
  Mass3Qu    = Mass3Sq * Mass3Sq
  P1pP2      = P1 + P2
  AbsP1mP2   = ABS( P1 - P2 )
  dU2        = Coeffs%dU2
  dmf        = Coeffs%dmf
  Qmass      = Coeffs%Qmass
  DoWM       = ( IncludeCorrections(1) == 1 )
  DoPS       = ( IncludeCorrections(2) == 1 )
  A_row      = E1 * E2f + 0.5_DP * ( P1sq + P2sq )
  A_row2     = A_row * A_row
  P1mP2sq    = P1sq - P2sq
  P1pP2sq    = P1sq + P2sq
  OneFifth   = 0.2_DP
  TwoThirds  = 2.0_DP * Inv3
  FourThirds = 4.0_DP * Inv3

  ! Single-pass fused zero-intermediate-array SIMD fast path for LO and LO+WM
  ! (Crossing=.FALSE., DoPS=.FALSE.): eliminates stack arrays, factors PiSq and
  ! deltaP out of Ia..Il, and specializes dU2 == 0.0_DP (U2 == U4 where cplL == 0).
  ! Falls back cleanly to scalar Calc_Ampsq_PreP2 if MinMargin <= 1e-70.
  IF( AllValidKin .AND. ( .NOT. Crossing ) .AND. ( .NOT. DoPS ) )THEN
    MinMargin = HUGE( 1.0_DP )

    IF( DoWM )THEN
      IF( dU2 == 0.0_DP )THEN
        ! Specialize U2 == U4: all couplings are E3-independent constants and cplL == 0.
        cplG_row = Coeffs%GvfM2OverMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
                 + Coeffs%HalfF2OverMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq )
        cplE0 = Coeffs%F2OverMN2 * ( -0.5_DP*Mass3Sq )
        cplH0 = Coeffs%HalfF2OverMN2 * ( 2.0_DP*Qmass + Mass3Sq )
        cplJ0 = Coeffs%GvfDmfOverMN * ( 0.5_DP*Mass3Sq )
        cplK0 = Coeffs%GaMinusGvM2M4 &
              + Coeffs%GvfM2OverMN * 0.5_DP * ( -3.0_DP*Mass3Sq + Coeffs%DmfOverM2*( 2.0_DP*Qmass + Mass3Sq ) ) &
              + Coeffs%HalfF2OverMN2 * ( -(Mass2 + 3.0_DP*Mass4)*Mass2*0.25_DP*Mass3Sq + Coeffs%QmassSq &
                + Qmass*0.25_DP*Mass3Sq - 0.125_DP*Mass3Qu )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD PRIVATE( E3, E4fk, P3sqk, P4sqk, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, &
        !$OMP               PP, PP3, SafeProd, InvAll, InvPP, InvPP3, deltaP, uSq, vSq, uQu, vQu, uvP, &
        !$OMP               S3, S5, S7, B, Ct, D, del0, del1, alp0, alp1, Ev, SumA, SumB, SumC, raw_ampsq ) &
        !$OMP      REDUCTION(+:RowSum) REDUCTION(MIN:MinMargin)
#endif
        DO k = 1, nAct
          E3     = E3_v(k)
          E4fk   = E4f_v(k)
          P3sqk  = P3sq_v(k)
          P4sqk  = P4sq_v(k)
          P3     = SQRT( P3sqk )
          P4     = SQRT( P4sqk )
          Pmax   = MIN( P1pP2, P3 + P4 )
          Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
          Pmax2  = MIN( P1 + P4, P3 + P2 )
          Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
          Pmax3  = MIN( P1 + P3, P2 + P4 )
          Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
          MinMargin = MIN( MinMargin, Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )

          PP       = Pmax  * Pmin
          PP3      = Pmax3 * Pmin3
          SafeProd = MAX( PP * PP3, TINY( 1.0_DP ) )
          InvAll   = 1.0_DP / SafeProd
          InvPP    = PP3 * InvAll
          InvPP3   = PP  * InvAll

          deltaP = Pmax - Pmin
          uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP
          S5     = ( uQu + vQu ) + PP * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP * S5
          B      = E3 * E4fk + 0.5_DP * ( P3sqk + P4sqk )
          del0   = -0.25_DP * P1mP2sq * ( P3sqk - P4sqk )
          del1   = E1 * E3 + 0.25_DP * ( -P1mP2sq - P3sqk + P4sqk )
          SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) &
                 + Coeffs%cplC * ( -0.25_DP * Inv7 * S7 + ( A_row + del1 ) * Inv5 * S5 &
                                   + ( -A_row2 - 4.0_DP * del1 * A_row + del0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( del1 * A_row2 - del0 * A_row + del0 * A_row2 * InvPP ) ) &
                 + cplE0 * ( OneFifth * S5 - FourThirds * A_row * S3 + 4.0_DP * A_row2 ) &
                 + cplJ0 * ( -TwoThirds * S3 + 4.0_DP * A_row )
          SumA   = SumA * deltaP

          deltaP = Pmax2 - Pmin2
          uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
          S3     = ( uSq + vSq ) + uvP
          S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
          Ct     = E1 * E4fk - 0.5_DP * ( P1sq + P4sqk )
          D      = E2f * E3 - 0.5_DP * ( P2sq + P3sqk )
          SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

          deltaP = Pmax3 - Pmin3
          uSq    = Pmax3 * Pmax3; vSq = Pmin3 * Pmin3; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP3
          S5     = ( uQu + vQu ) + PP3 * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP3 * S5
          alp0   = 0.25_DP * ( P1sq - P3sqk ) * ( P2sq - P4sqk )
          alp1   = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sqk - P4sqk )
          Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sqk )
          SumC   = Coeffs%cplD * ( 0.25_DP * Inv7 * S7 + ( Ev + alp1 ) * Inv5 * S5 &
                                   + ( Ev * Ev + 4.0_DP * alp1 * Ev + alp0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( alp1 * Ev * Ev + alp0 * Ev + alp0 * Ev * Ev * InvPP3 ) ) &
                 + cplG_row * ( OneFifth * S5 + FourThirds * Ev * S3 + 4.0_DP * Ev * Ev ) &
                 + cplH0 * ( 0.5_DP * Inv5 * S5 + ( Ev + 2.0_DP * alp1 ) * Inv3 * S3 &
                             + 2.0_DP * ( 2.0_DP * alp1 * Ev + alp0 + 2.0_DP * alp0 * Ev * InvPP3 ) ) &
                 + cplK0 * ( TwoThirds * S3 + 4.0_DP * Ev )
          SumC   = SumC * deltaP

          raw_ampsq = SumA + SumB + SumC
          RowSum    = RowSum + W_v(k) * MAX( 0.0_DP, raw_ampsq )
        END DO
      ELSE
        cplG_row = Coeffs%GvfM2OverMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
                 + Coeffs%HalfF2OverMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq &
                                            - dU2*(E1 + E2f) - 0.25_DP*Coeffs%dU2Sq )
        cplE0 = Coeffs%F2OverMN2 * ( -0.5_DP*Mass3Sq - dU2*E1 - 0.5_DP*Coeffs%dU2Sq )
        cplE1 = Coeffs%F2OverMN2 * dU2
        cplH0 = Coeffs%HalfF2OverMN2 * ( 2.0_DP*Qmass + Mass3Sq + dU2*(3.0_DP*E1 + 2.0_DP*E4f_base) )
        cplH1 = Coeffs%HalfF2OverMN2 * ( -3.0_DP*dU2 )
        cplJ0 = Coeffs%GvfDmfOverMN * 0.5_DP * ( Mass3Sq - dU2*E1 ) &
              + Coeffs%HalfF2OverMN2 * dU2 * ( -Mass3Sq*(E1 + 0.5_DP*E2f + 0.5_DP*E4f_base) - 3.0_DP*Qmass*E1 &
                + 0.5_DP*dU2*( -5.0_DP*E1*E4f_base + E2f*E1 - P1sq - 2.0_DP*Qmass ) &
                + Coeffs%dU2Sq*( E1 - E4f_base ) + 0.5_DP*Coeffs%dU2Cu )
        cplJ1 = Coeffs%GvfDmfOverMN * ( -0.5_DP*dU2 ) &
              + Coeffs%HalfF2OverMN2 * dU2 * ( 0.5_DP*Mass3Sq + Qmass + 0.5_DP*dU2*(3.0_DP*E4f_base + 5.0_DP*E1 + E2f) )
        cplJ2 = Coeffs%HalfF2OverMN2 * ( -Coeffs%dU2Sq )
        cplK0 = Coeffs%GaMinusGvM2M4 &
              + Coeffs%GvfM2OverMN * 0.5_DP * ( -3.0_DP*Mass3Sq - 4.0_DP*dU2*E1 - Coeffs%dU2Sq &
                + Coeffs%DmfOverM2*( 2.0_DP*Qmass + Mass3Sq + dU2*(E4f_base + 2.0_DP*E1) ) ) &
              + Coeffs%HalfF2OverMN2 * ( -(Mass2 + 3.0_DP*Mass4)*Mass2*0.25_DP*Mass3Sq + Coeffs%QmassSq &
                + Qmass*0.25_DP*Mass3Sq - 0.125_DP*Mass3Qu &
                + dU2*( 0.5_DP*Qmass*(3.0_DP*E1 - E2f + 3.0_DP*E4f_base) &
                        + 0.25_DP*Mass3Sq*(2.0_DP*E2f + E1) - Coeffs%M2M4*E1 ) &
                + Coeffs%dU2Sq*( 0.25_DP*(Coeffs%Mass2Sq - Coeffs%M2M4 - 3.0_DP*Qmass) &
                        + E4f_base*0.5_DP*(2.0_DP*E1 - E2f + E4f_base) + 0.5_DP*E2f*E1 + 0.5_DP*P1sq ) &
                + Coeffs%dU2Cu*0.25_DP*( -E1 + 2.0_DP*E2f - 2.0_DP*E4f_base ) + 0.125_DP*Coeffs%dU2Qu )
        cplK1 = Coeffs%GvfM2OverMN * dU2 * ( 2.0_DP - Coeffs%DmfOverM2 ) &
              + Coeffs%HalfF2OverMN2 * ( dU2*( -Qmass + 0.25_DP*Mass3Sq + Coeffs%M2M4 ) &
                + Coeffs%dU2Sq*( -0.5_DP*(2.0_DP*E1 + E2f + E4f_base) ) + 0.25_DP*Coeffs%dU2Cu )
        cplL0 = Coeffs%GvfM2OverMN * dU2 * E1 * ( Mass3Sq &
                - 0.5_DP*Coeffs%DmfOverM2*(Qmass + 0.5_DP*Mass3Sq + dU2*E4f_base - 0.5_DP*Coeffs%dU2Sq) ) &
              + Coeffs%HalfF2OverMN2 * ( 0.25_DP * dU2 * E1 ) * ( Mass3Sq*(Mass2 + Mass4)**2 - 4.0_DP*Coeffs%QmassSq &
                + dU2*( -Mass3Sq*(E2f + E4f_base + E1) + 2.0_DP*Qmass*(E2f - 3.0_DP*E4f_base - E1) ) &
                + 2.0_DP*Coeffs%dU2Sq*( E4f_base*(E2f - E4f_base - E1) + Qmass ) &
                + Coeffs%dU2Cu*( -E2f + E4f_base + E1 ) )
        cplL1 = Coeffs%GvfM2OverMN * ( dU2 * E1 ) * dU2 * ( -1.0_DP + 0.5_DP*Coeffs%DmfOverM2 ) &
              + Coeffs%HalfF2OverMN2 * ( 0.25_DP * dU2 * E1 ) * ( &
                dU2*( Mass3Sq - 2.0_DP*(Coeffs%Mass2Sq + Coeffs%M2M4) + 6.0_DP*Qmass ) &
                + 2.0_DP*Coeffs%dU2Sq*( 2.0_DP*E4f_base + E1 ) - Coeffs%dU2Cu )
        cplL2 = Coeffs%HalfF2OverMN2 * ( -0.5_DP * Coeffs%dU2Cu * E1 )

#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD PRIVATE( E3, E4fk, P3sqk, P4sqk, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, &
        !$OMP               PP, PP3, SafeProd, InvAll, InvPP, InvPP3, deltaP, uSq, vSq, uQu, vQu, uvP, &
        !$OMP               S3, S5, S7, B, Ct, D, del0, del1, alp0, alp1, Ev, &
        !$OMP               cplE, cplH, cplJ, cplK, cplL, SumA, SumB, SumC, raw_ampsq ) &
        !$OMP      REDUCTION(+:RowSum) REDUCTION(MIN:MinMargin)
#endif
        DO k = 1, nAct
          E3     = E3_v(k)
          E4fk   = E4f_v(k)
          P3sqk  = P3sq_v(k)
          P4sqk  = P4sq_v(k)
          P3     = SQRT( P3sqk )
          P4     = SQRT( P4sqk )
          Pmax   = MIN( P1pP2, P3 + P4 )
          Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
          Pmax2  = MIN( P1 + P4, P3 + P2 )
          Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
          Pmax3  = MIN( P1 + P3, P2 + P4 )
          Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
          MinMargin = MIN( MinMargin, Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )

          PP       = Pmax  * Pmin
          PP3      = Pmax3 * Pmin3
          SafeProd = MAX( PP * PP3, TINY( 1.0_DP ) )
          InvAll   = 1.0_DP / SafeProd
          InvPP    = PP3 * InvAll
          InvPP3   = PP  * InvAll

          cplE = cplE0 + cplE1 * E3
          cplH = cplH0 + cplH1 * E3
          cplJ = cplJ0 + E3 * ( cplJ1 + cplJ2 * E3 )
          cplK = cplK0 + cplK1 * E3
          cplL = cplL0 + E3 * ( cplL1 + cplL2 * E3 )

          deltaP = Pmax - Pmin
          uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP
          S5     = ( uQu + vQu ) + PP * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP * S5
          B      = E3 * E4fk + 0.5_DP * ( P3sqk + P4sqk )
          del0   = -0.25_DP * P1mP2sq * ( P3sqk - P4sqk )
          del1   = E1 * E3 + 0.25_DP * ( -P1mP2sq - P3sqk + P4sqk )
          SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) &
                 + Coeffs%cplC * ( -0.25_DP * Inv7 * S7 + ( A_row + del1 ) * Inv5 * S5 &
                                   + ( -A_row2 - 4.0_DP * del1 * A_row + del0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( del1 * A_row2 - del0 * A_row + del0 * A_row2 * InvPP ) ) &
                 + cplE * ( OneFifth * S5 - FourThirds * A_row * S3 + 4.0_DP * A_row2 ) &
                 + cplJ * ( -TwoThirds * S3 + 4.0_DP * A_row ) &
                 + 4.0_DP * cplL
          SumA   = SumA * deltaP

          deltaP = Pmax2 - Pmin2
          uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
          S3     = ( uSq + vSq ) + uvP
          S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
          Ct     = E1 * E4fk - 0.5_DP * ( P1sq + P4sqk )
          D      = E2f * E3 - 0.5_DP * ( P2sq + P3sqk )
          SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

          deltaP = Pmax3 - Pmin3
          uSq    = Pmax3 * Pmax3; vSq = Pmin3 * Pmin3; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP3
          S5     = ( uQu + vQu ) + PP3 * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP3 * S5
          alp0   = 0.25_DP * ( P1sq - P3sqk ) * ( P2sq - P4sqk )
          alp1   = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sqk - P4sqk )
          Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sqk )
          SumC   = Coeffs%cplD * ( 0.25_DP * Inv7 * S7 + ( Ev + alp1 ) * Inv5 * S5 &
                                   + ( Ev * Ev + 4.0_DP * alp1 * Ev + alp0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( alp1 * Ev * Ev + alp0 * Ev + alp0 * Ev * Ev * InvPP3 ) ) &
                 + cplG_row * ( OneFifth * S5 + FourThirds * Ev * S3 + 4.0_DP * Ev * Ev ) &
                 + cplH * ( 0.5_DP * Inv5 * S5 + ( Ev + 2.0_DP * alp1 ) * Inv3 * S3 &
                            + 2.0_DP * ( 2.0_DP * alp1 * Ev + alp0 + 2.0_DP * alp0 * Ev * InvPP3 ) ) &
                 + cplK * ( TwoThirds * S3 + 4.0_DP * Ev )
          SumC   = SumC * deltaP

          raw_ampsq = SumA + SumB + SumC
          RowSum    = RowSum + W_v(k) * MAX( 0.0_DP, raw_ampsq )
        END DO
      END IF
    ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE( E3, E4fk, P3sqk, P4sqk, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, &
      !$OMP               deltaP, uSq, vSq, uvP, S3, S5, B, Ct, D, Ev, SumA, SumB, SumC, raw_ampsq ) &
      !$OMP      REDUCTION(+:RowSum) REDUCTION(MIN:MinMargin)
#endif
      DO k = 1, nAct
        E3     = E3_v(k)
        E4fk   = E4f_v(k)
        P3sqk  = P3sq_v(k)
        P4sqk  = P4sq_v(k)
        P3     = SQRT( P3sqk )
        P4     = SQRT( P4sqk )
        Pmax   = MIN( P1pP2, P3 + P4 )
        Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
        Pmax2  = MIN( P1 + P4, P3 + P2 )
        Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
        Pmax3  = MIN( P1 + P3, P2 + P4 )
        Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
        MinMargin = MIN( MinMargin, Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )

        deltaP = Pmax - Pmin
        uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uvP = Pmax * Pmin
        S3     = ( uSq + vSq ) + uvP
        S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
        B      = E3 * E4fk + 0.5_DP * ( P3sqk + P4sqk )
        SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) * deltaP

        deltaP = Pmax2 - Pmin2
        uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
        S3     = ( uSq + vSq ) + uvP
        S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
        Ct     = E1 * E4fk - 0.5_DP * ( P1sq + P4sqk )
        D      = E2f * E3 - 0.5_DP * ( P2sq + P3sqk )
        SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

        deltaP = Pmax3 - Pmin3
        S3     = Pmax3 * Pmax3 + Pmin3 * Pmin3 + Pmax3 * Pmin3
        Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sqk )
        SumC   = Coeffs%GaMinusGvM2M4 * ( TwoThirds * S3 + 4.0_DP * Ev ) * deltaP

        raw_ampsq = SumA + SumB + SumC
        RowSum    = RowSum + W_v(k) * MAX( 0.0_DP, raw_ampsq )
      END DO
    END IF

    IF( MinMargin > 1.0e-70_DP )THEN
      RowSum = RowSum * PiSq
      RETURN
    END IF
    RowSum      = 0.0_DP
    AllValidKin = .FALSE.
  END IF

  ! Fused LO / LO+WM SIMD pass for DoPS=.TRUE. or Crossing=.TRUE. (PiSq factored out;
  ! Pmax..Pmin2 computed on the fly so only the compact PS/Crossing arrays are stored).
  IF( AllValidKin )THEN
    MinMargin = HUGE( 1.0_DP )
    IF( DoWM )THEN
      IF( dU2 == 0.0_DP )THEN
        cplG_row = Coeffs%GvfM2OverMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
                 + Coeffs%HalfF2OverMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq )
        cplE0 = Coeffs%F2OverMN2 * ( -0.5_DP*Mass3Sq )
        cplH0 = Coeffs%HalfF2OverMN2 * ( 2.0_DP*Qmass + Mass3Sq )
        cplJ0 = Coeffs%GvfDmfOverMN * ( 0.5_DP*Mass3Sq )
        cplK0 = Coeffs%GaMinusGvM2M4 &
              + Coeffs%GvfM2OverMN * 0.5_DP * ( -3.0_DP*Mass3Sq + Coeffs%DmfOverM2*( 2.0_DP*Qmass + Mass3Sq ) ) &
              + Coeffs%HalfF2OverMN2 * ( -(Mass2 + 3.0_DP*Mass4)*Mass2*0.25_DP*Mass3Sq + Coeffs%QmassSq &
                + Qmass*0.25_DP*Mass3Sq - 0.125_DP*Mass3Qu )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD PRIVATE( E3, E4fk, P3sqk, P4sqk, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, &
        !$OMP               PP, PP3, SafeProd, InvAll, InvPP, InvPP3, deltaP, uSq, vSq, uQu, vQu, uvP, &
        !$OMP               S3, S5, S7, B, Ct, D, del0, del1, alp0, alp1, Ev, SumA, SumB, SumC, raw_ampsq ) &
        !$OMP      REDUCTION(MIN:MinMargin)
#endif
        DO k = 1, nAct
          E3     = E3_v(k)
          E4fk   = E4f_v(k)
          P3sqk  = P3sq_v(k)
          P4sqk  = P4sq_v(k)
          P3     = SQRT( P3sqk )
          P4     = SQRT( P4sqk )
          Pmax   = MIN( P1pP2, P3 + P4 )
          Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
          Pmax2  = MIN( P1 + P4, P3 + P2 )
          Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
          Pmax3  = MIN( P1 + P3, P2 + P4 )
          Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
          MinMargin = MIN( MinMargin, Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )

          PP       = Pmax  * Pmin
          PP3      = Pmax3 * Pmin3
          SafeProd = MAX( PP * PP3, TINY( 1.0_DP ) )
          InvAll   = 1.0_DP / SafeProd
          InvPP    = PP3 * InvAll
          InvPP3   = PP  * InvAll

          deltaP = Pmax - Pmin
          uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP
          S5     = ( uQu + vQu ) + PP * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP * S5
          B      = E3 * E4fk + 0.5_DP * ( P3sqk + P4sqk )
          del0   = -0.25_DP * P1mP2sq * ( P3sqk - P4sqk )
          del1   = E1 * E3 + 0.25_DP * ( -P1mP2sq - P3sqk + P4sqk )
          SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) &
                 + Coeffs%cplC * ( -0.25_DP * Inv7 * S7 + ( A_row + del1 ) * Inv5 * S5 &
                                   + ( -A_row2 - 4.0_DP * del1 * A_row + del0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( del1 * A_row2 - del0 * A_row + del0 * A_row2 * InvPP ) ) &
                 + cplE0 * ( OneFifth * S5 - FourThirds * A_row * S3 + 4.0_DP * A_row2 ) &
                 + cplJ0 * ( -TwoThirds * S3 + 4.0_DP * A_row )
          SumA   = SumA * deltaP

          deltaP = Pmax2 - Pmin2
          uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
          S3     = ( uSq + vSq ) + uvP
          S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
          Ct     = E1 * E4fk - 0.5_DP * ( P1sq + P4sqk )
          D      = E2f * E3 - 0.5_DP * ( P2sq + P3sqk )
          SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

          deltaP = Pmax3 - Pmin3
          uSq    = Pmax3 * Pmax3; vSq = Pmin3 * Pmin3; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP3
          S5     = ( uQu + vQu ) + PP3 * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP3 * S5
          alp0   = 0.25_DP * ( P1sq - P3sqk ) * ( P2sq - P4sqk )
          alp1   = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sqk - P4sqk )
          Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sqk )
          IF( DoPS )THEN
            Pmax3_v(k) = Pmax3
            Pmin3_v(k) = Pmin3
            InvP3_v(k) = InvPP3
            alp0_v(k)  = alp0
            alp1_v(k)  = alp1
            E_v(k)     = Ev
          END IF
          SumC   = Coeffs%cplD * ( 0.25_DP * Inv7 * S7 + ( Ev + alp1 ) * Inv5 * S5 &
                                   + ( Ev * Ev + 4.0_DP * alp1 * Ev + alp0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( alp1 * Ev * Ev + alp0 * Ev + alp0 * Ev * Ev * InvPP3 ) ) &
                 + cplG_row * ( OneFifth * S5 + FourThirds * Ev * S3 + 4.0_DP * Ev * Ev ) &
                 + cplH0 * ( 0.5_DP * Inv5 * S5 + ( Ev + 2.0_DP * alp1 ) * Inv3 * S3 &
                             + 2.0_DP * ( 2.0_DP * alp1 * Ev + alp0 + 2.0_DP * alp0 * Ev * InvPP3 ) ) &
                 + cplK0 * ( TwoThirds * S3 + 4.0_DP * Ev )
          SumC   = SumC * deltaP

          raw_ampsq = SumA + SumB + SumC
          Amp_v(k)  = MERGE( raw_ampsq, MAX( 0.0_DP, raw_ampsq ), Crossing )
        END DO
      ELSE
        cplG_row = Coeffs%GvfM2OverMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
                 + Coeffs%HalfF2OverMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq &
                                            - dU2*(E1 + E2f) - 0.25_DP*Coeffs%dU2Sq )
        cplE0 = Coeffs%F2OverMN2 * ( -0.5_DP*Mass3Sq - dU2*E1 - 0.5_DP*Coeffs%dU2Sq )
        cplE1 = Coeffs%F2OverMN2 * dU2
        cplH0 = Coeffs%HalfF2OverMN2 * ( 2.0_DP*Qmass + Mass3Sq + dU2*(3.0_DP*E1 + 2.0_DP*E4f_base) )
        cplH1 = Coeffs%HalfF2OverMN2 * ( -3.0_DP*dU2 )
        cplJ0 = Coeffs%GvfDmfOverMN * 0.5_DP * ( Mass3Sq - dU2*E1 ) &
              + Coeffs%HalfF2OverMN2 * dU2 * ( -Mass3Sq*(E1 + 0.5_DP*E2f + 0.5_DP*E4f_base) - 3.0_DP*Qmass*E1 &
                + 0.5_DP*dU2*( -5.0_DP*E1*E4f_base + E2f*E1 - P1sq - 2.0_DP*Qmass ) &
                + Coeffs%dU2Sq*( E1 - E4f_base ) + 0.5_DP*Coeffs%dU2Cu )
        cplJ1 = Coeffs%GvfDmfOverMN * ( -0.5_DP*dU2 ) &
              + Coeffs%HalfF2OverMN2 * dU2 * ( 0.5_DP*Mass3Sq + Qmass + 0.5_DP*dU2*(3.0_DP*E4f_base + 5.0_DP*E1 + E2f) )
        cplJ2 = Coeffs%HalfF2OverMN2 * ( -Coeffs%dU2Sq )
        cplK0 = Coeffs%GaMinusGvM2M4 &
              + Coeffs%GvfM2OverMN * 0.5_DP * ( -3.0_DP*Mass3Sq - 4.0_DP*dU2*E1 - Coeffs%dU2Sq &
                + Coeffs%DmfOverM2*( 2.0_DP*Qmass + Mass3Sq + dU2*(E4f_base + 2.0_DP*E1) ) ) &
              + Coeffs%HalfF2OverMN2 * ( -(Mass2 + 3.0_DP*Mass4)*Mass2*0.25_DP*Mass3Sq + Coeffs%QmassSq &
                + Qmass*0.25_DP*Mass3Sq - 0.125_DP*Mass3Qu &
                + dU2*( 0.5_DP*Qmass*(3.0_DP*E1 - E2f + 3.0_DP*E4f_base) &
                        + 0.25_DP*Mass3Sq*(2.0_DP*E2f + E1) - Coeffs%M2M4*E1 ) &
                + Coeffs%dU2Sq*( 0.25_DP*(Coeffs%Mass2Sq - Coeffs%M2M4 - 3.0_DP*Qmass) &
                        + E4f_base*0.5_DP*(2.0_DP*E1 - E2f + E4f_base) + 0.5_DP*E2f*E1 + 0.5_DP*P1sq ) &
                + Coeffs%dU2Cu*0.25_DP*( -E1 + 2.0_DP*E2f - 2.0_DP*E4f_base ) + 0.125_DP*Coeffs%dU2Qu )
        cplK1 = Coeffs%GvfM2OverMN * dU2 * ( 2.0_DP - Coeffs%DmfOverM2 ) &
              + Coeffs%HalfF2OverMN2 * ( dU2*( -Qmass + 0.25_DP*Mass3Sq + Coeffs%M2M4 ) &
                + Coeffs%dU2Sq*( -0.5_DP*(2.0_DP*E1 + E2f + E4f_base) ) + 0.25_DP*Coeffs%dU2Cu )
        cplL0 = Coeffs%GvfM2OverMN * dU2 * E1 * ( Mass3Sq &
                - 0.5_DP*Coeffs%DmfOverM2*(Qmass + 0.5_DP*Mass3Sq + dU2*E4f_base - 0.5_DP*Coeffs%dU2Sq) ) &
              + Coeffs%HalfF2OverMN2 * ( 0.25_DP * dU2 * E1 ) * ( Mass3Sq*(Mass2 + Mass4)**2 - 4.0_DP*Coeffs%QmassSq &
                + dU2*( -Mass3Sq*(E2f + E4f_base + E1) + 2.0_DP*Qmass*(E2f - 3.0_DP*E4f_base - E1) ) &
                + 2.0_DP*Coeffs%dU2Sq*( E4f_base*(E2f - E4f_base - E1) + Qmass ) &
                + Coeffs%dU2Cu*( -E2f + E4f_base + E1 ) )
        cplL1 = Coeffs%GvfM2OverMN * ( dU2 * E1 ) * dU2 * ( -1.0_DP + 0.5_DP*Coeffs%DmfOverM2 ) &
              + Coeffs%HalfF2OverMN2 * ( 0.25_DP * dU2 * E1 ) * ( &
                dU2*( Mass3Sq - 2.0_DP*(Coeffs%Mass2Sq + Coeffs%M2M4) + 6.0_DP*Qmass ) &
                + 2.0_DP*Coeffs%dU2Sq*( 2.0_DP*E4f_base + E1 ) - Coeffs%dU2Cu )
        cplL2 = Coeffs%HalfF2OverMN2 * ( -0.5_DP * Coeffs%dU2Cu * E1 )

#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
        !$OMP SIMD PRIVATE( E3, E4fk, P3sqk, P4sqk, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, &
        !$OMP               PP, PP3, SafeProd, InvAll, InvPP, InvPP3, deltaP, uSq, vSq, uQu, vQu, uvP, &
        !$OMP               S3, S5, S7, B, Ct, D, del0, del1, alp0, alp1, Ev, &
        !$OMP               cplE, cplH, cplJ, cplK, cplL, SumA, SumB, SumC, raw_ampsq ) &
        !$OMP      REDUCTION(MIN:MinMargin)
#endif
        DO k = 1, nAct
          E3     = E3_v(k)
          E4fk   = E4f_v(k)
          P3sqk  = P3sq_v(k)
          P4sqk  = P4sq_v(k)
          P3     = SQRT( P3sqk )
          P4     = SQRT( P4sqk )
          Pmax   = MIN( P1pP2, P3 + P4 )
          Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
          Pmax2  = MIN( P1 + P4, P3 + P2 )
          Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
          Pmax3  = MIN( P1 + P3, P2 + P4 )
          Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
          MinMargin = MIN( MinMargin, Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )

          PP       = Pmax  * Pmin
          PP3      = Pmax3 * Pmin3
          SafeProd = MAX( PP * PP3, TINY( 1.0_DP ) )
          InvAll   = 1.0_DP / SafeProd
          InvPP    = PP3 * InvAll
          InvPP3   = PP  * InvAll

          cplE = cplE0 + cplE1 * E3
          cplH = cplH0 + cplH1 * E3
          cplJ = cplJ0 + E3 * ( cplJ1 + cplJ2 * E3 )
          cplK = cplK0 + cplK1 * E3
          cplL = cplL0 + E3 * ( cplL1 + cplL2 * E3 )

          deltaP = Pmax - Pmin
          uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP
          S5     = ( uQu + vQu ) + PP * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP * S5
          B      = E3 * E4fk + 0.5_DP * ( P3sqk + P4sqk )
          del0   = -0.25_DP * P1mP2sq * ( P3sqk - P4sqk )
          del1   = E1 * E3 + 0.25_DP * ( -P1mP2sq - P3sqk + P4sqk )
          SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) &
                 + Coeffs%cplC * ( -0.25_DP * Inv7 * S7 + ( A_row + del1 ) * Inv5 * S5 &
                                   + ( -A_row2 - 4.0_DP * del1 * A_row + del0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( del1 * A_row2 - del0 * A_row + del0 * A_row2 * InvPP ) ) &
                 + cplE * ( OneFifth * S5 - FourThirds * A_row * S3 + 4.0_DP * A_row2 ) &
                 + cplJ * ( -TwoThirds * S3 + 4.0_DP * A_row ) &
                 + 4.0_DP * cplL
          SumA   = SumA * deltaP

          deltaP = Pmax2 - Pmin2
          uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
          S3     = ( uSq + vSq ) + uvP
          S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
          Ct     = E1 * E4fk - 0.5_DP * ( P1sq + P4sqk )
          D      = E2f * E3 - 0.5_DP * ( P2sq + P3sqk )
          SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

          deltaP = Pmax3 - Pmin3
          uSq    = Pmax3 * Pmax3; vSq = Pmin3 * Pmin3; uQu = uSq * uSq; vQu = vSq * vSq
          S3     = ( uSq + vSq ) + PP3
          S5     = ( uQu + vQu ) + PP3 * S3
          S7     = ( uQu * uSq + vQu * vSq ) + PP3 * S5
          alp0   = 0.25_DP * ( P1sq - P3sqk ) * ( P2sq - P4sqk )
          alp1   = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sqk - P4sqk )
          Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sqk )
          IF( DoPS )THEN
            Pmax3_v(k) = Pmax3
            Pmin3_v(k) = Pmin3
            InvP3_v(k) = InvPP3
            alp0_v(k)  = alp0
            alp1_v(k)  = alp1
            E_v(k)     = Ev
          END IF
          SumC   = Coeffs%cplD * ( 0.25_DP * Inv7 * S7 + ( Ev + alp1 ) * Inv5 * S5 &
                                   + ( Ev * Ev + 4.0_DP * alp1 * Ev + alp0 ) * Inv3 * S3 &
                                   + 4.0_DP * ( alp1 * Ev * Ev + alp0 * Ev + alp0 * Ev * Ev * InvPP3 ) ) &
                 + cplG_row * ( OneFifth * S5 + FourThirds * Ev * S3 + 4.0_DP * Ev * Ev ) &
                 + cplH * ( 0.5_DP * Inv5 * S5 + ( Ev + 2.0_DP * alp1 ) * Inv3 * S3 &
                            + 2.0_DP * ( 2.0_DP * alp1 * Ev + alp0 + 2.0_DP * alp0 * Ev * InvPP3 ) ) &
                 + cplK * ( TwoThirds * S3 + 4.0_DP * Ev )
          SumC   = SumC * deltaP

          raw_ampsq = SumA + SumB + SumC
          Amp_v(k)  = MERGE( raw_ampsq, MAX( 0.0_DP, raw_ampsq ), Crossing )
        END DO
      END IF
    ELSE
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE( E3, E4fk, P3sqk, P4sqk, P3, P4, Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, &
      !$OMP               deltaP, uSq, vSq, uvP, S3, S5, B, Ct, D, Ev, SumA, SumB, SumC, raw_ampsq ) &
      !$OMP      REDUCTION(MIN:MinMargin)
#endif
      DO k = 1, nAct
        E3     = E3_v(k)
        E4fk   = E4f_v(k)
        P3sqk  = P3sq_v(k)
        P4sqk  = P4sq_v(k)
        P3     = SQRT( P3sqk )
        P4     = SQRT( P4sqk )
        Pmax   = MIN( P1pP2, P3 + P4 )
        Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
        Pmax2  = MIN( P1 + P4, P3 + P2 )
        Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
        Pmax3  = MIN( P1 + P3, P2 + P4 )
        Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
        MinMargin = MIN( MinMargin, Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )

        deltaP = Pmax - Pmin
        uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uvP = Pmax * Pmin
        S3     = ( uSq + vSq ) + uvP
        S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
        B      = E3 * E4fk + 0.5_DP * ( P3sqk + P4sqk )
        SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) * deltaP

        deltaP = Pmax2 - Pmin2
        uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
        S3     = ( uSq + vSq ) + uvP
        S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
        Ct     = E1 * E4fk - 0.5_DP * ( P1sq + P4sqk )
        D      = E2f * E3 - 0.5_DP * ( P2sq + P3sqk )
        SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

        deltaP = Pmax3 - Pmin3
        S3     = Pmax3 * Pmax3 + Pmin3 * Pmin3 + Pmax3 * Pmin3
        Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sqk )
        IF( DoPS )THEN
          Pmax3_v(k) = Pmax3
          Pmin3_v(k) = Pmin3
          InvP3_v(k) = 1.0_DP / MAX( Pmax3 * Pmin3, TINY( 1.0_DP ) )
          alp0_v(k)  = 0.25_DP * ( P1sq - P3sqk ) * ( P2sq - P4sqk )
          alp1_v(k)  = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sqk - P4sqk )
          E_v(k)     = Ev
        END IF
        SumC   = Coeffs%GaMinusGvM2M4 * ( TwoThirds * S3 + 4.0_DP * Ev ) * deltaP

        raw_ampsq = SumA + SumB + SumC
        Amp_v(k)  = MERGE( raw_ampsq, MAX( 0.0_DP, raw_ampsq ), Crossing )
      END DO
    END IF
    IF( MinMargin <= 1.0e-70_DP ) AllValidKin = .FALSE.
  END IF

  IF( .NOT. AllValidKin )THEN
    DO k = 1, nAct
      CALL Calc_Ampsq_PreP2( Enu, E2, E2f, P2, P2sq, E3_v(k), Mass2, Mass3, Mass4, U2, U4, &
                             ReactionIndex, IncludeCorrections, Coeffs, xamp )
      IF( xamp < 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      RowSum = RowSum + ( W_v(k) * xamp )
    END DO
    RETURN
  END IF

  ! Pass 3: pseudoscalar correction (PiSq factored out, hoisted E3-polynomials + SIMD ZAP>0 fast path)
  IF( DoPS )THEN
    IF( dU2 == 0.0_DP )THEN
      cplKAP_row = Coeffs%TwoMNGaSq * ( -Mass2 * Mass3Sq )
      cplGPP_row = Coeffs%TwoMN2GaSq * Mass3Sq
      cplLAP0    = 0.0_DP
      cplLAP1    = 0.0_DP
      cplJAP0    = Coeffs%TwoMNGaSq * dmf * Mass3Sq
      cplJAP1    = 0.0_DP
      cplLPP0    = 0.0_DP
      cplLPP1    = 0.0_DP
      cplLPP2    = 0.0_DP
      cplKPP0    = Coeffs%TwoMN2GaSq * ( -0.5_DP*Mass3Qu + 0.5_DP*Coeffs%DmfSq*Mass3Sq )
      cplKPP1    = 0.0_DP
    ELSE
      cplKAP_row = Coeffs%TwoMNGaSq * ( Mass2*(Coeffs%dU2Sq - Mass3Sq) + dmf*dU2*(E2f + E1) )
      cplGPP_row = Coeffs%TwoMN2GaSq * ( Mass3Sq - Coeffs%dU2Sq )
      cplLAP0    = Coeffs%TwoMNGaSq * dU2 * E1 * ( 2.0_DP*Mass2*Mass3Sq - dmf*(Qmass + 0.5_DP*Mass3Sq) &
                   - dU2*E4f_base*dmf + 0.5_DP*Coeffs%dU2Sq*dmf )
      cplLAP1    = Coeffs%TwoMNGaSq * dU2 * E1 * ( -dU2 * ( 2.0_DP*Mass2 - dmf ) )
      cplJAP0    = Coeffs%TwoMNGaSq * dmf * ( Mass3Sq - dU2*E1 )
      cplJAP1    = Coeffs%TwoMNGaSq * dmf * ( -dU2 )
      cplLPP0    = Coeffs%TwoMN2GaSq * dU2 * E1 * ( Mass3Qu - Mass3Sq*Coeffs%DmfSq &
                   + 2.0_DP*dU2*Mass3Sq*E1 + Coeffs%dU2Sq*Mass3Sq )
      cplLPP1    = Coeffs%TwoMN2GaSq * dU2 * E1 * ( dU2*(-3.0_DP*Mass3Sq + Coeffs%DmfSq) &
                   - 2.0_DP*Coeffs%dU2Sq*E1 - Coeffs%dU2Cu )
      cplLPP2    = Coeffs%TwoMN2GaSq * dU2 * E1 * ( 2.0_DP * Coeffs%dU2Sq )
      cplKPP0    = Coeffs%TwoMN2GaSq * ( -0.5_DP*Mass3Qu + 0.5_DP*Coeffs%DmfSq*Mass3Sq &
                   - 3.0_DP*dU2*Mass3Sq*E1 - 0.5_DP*Coeffs%dU2Sq*Coeffs%DmfSq &
                   + Coeffs%dU2Cu*(E4f_base - E2f) - 0.5_DP*Coeffs%dU2Qu )
      cplKPP1    = Coeffs%TwoMN2GaSq * ( dU2*Mass3Sq + 2.0_DP*Coeffs%dU2Sq*E1 - Coeffs%dU2Cu )
    END IF

    AllFastPosZAP = .TRUE.
    DO k = 1, nAct
      E3       = E3_v(k)
      tm3sq    = Mass3Sq + 2.0_DP*dU2*(E1 - E3) + Coeffs%dU2Sq
      ZAP      = mpi*mpi - tm3sq + 2.0_DP*E1*E3 - P1sq - P3sq_v(k)
      ZAP_v(k) = ZAP
      pm2      = Pmin3_v(k) * Pmin3_v(k)
      S2       = Pmax3_v(k) * Pmax3_v(k)
      IF( pm2 + ZAP <= 0.0_DP .OR. S2 + ZAP <= 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      IF( .NOT. ( ZAP > 0.125_DP * pm2 .AND. S2 > 0.125_DP * ZAP ) ) AllFastPosZAP = .FALSE.
    END DO

    IF( AllFastPosZAP )THEN
      DO k = 1, nAct
        S6           = SQRT( ZAP_v(k) )
        SqrtZAP_v(k) = S6
        Atan_v(k)    = ATAN( ( S6 * ( Pmax3_v(k) - Pmin3_v(k) ) ) / ( ZAP_v(k) + Pmin3_v(k) * Pmax3_v(k) ) )
      END DO
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
      !$OMP SIMD PRIVATE( E3, ZAP, Pmin3, Pmax3, deltaP, S3, S4, S5, InvPP, InvPP3, InvS3S4, &
      !$OMP               m1, m2, m4, m5, m6, m7, Ev, IlAP, IlPP, tIkAP, tIkPP, tIjAP, tIgPP, &
      !$OMP               IkAP, IkPP, IjAP, IgPP, cplLAP, cplJAP, cplLPP, cplKPP, ampsq_ps, amp_out ) &
      !$OMP      REDUCTION(+:RowSum)
#endif
      DO k = 1, nAct
        E3      = E3_v(k)
        ZAP     = ZAP_v(k)
        Pmin3   = Pmin3_v(k)
        Pmax3   = Pmax3_v(k)
        deltaP  = Pmax3 - Pmin3
        S3      = Pmin3 * Pmin3 + ZAP
        S4      = Pmax3 * Pmax3 + ZAP
        S5      = deltaP * InvP3_v(k)
        InvPP   = 1.0_DP / SqrtZAP_v(k)
        InvPP3  = InvPP * InvPP
        InvS3S4 = 1.0_DP / ( S3 * S4 )
        m1      = Atan_v(k) * InvPP
        m2      = deltaP - ZAP * m1
        m4      = ( S5 - m1 ) * InvPP3
        m5      = 0.5_DP * ( m1 + deltaP * ( ZAP - Pmin3 * Pmax3 ) * InvS3S4 ) * InvPP3
        m6      = m1 - ZAP * m5
        m7      = m2 - ZAP * m6
        Ev      = E_v(k)
        IlAP    = 4.0_DP * m1
        IlPP    = 4.0_DP * m5
        tIkAP   = 2.0_DP * m2
        tIkPP   = 2.0_DP * m6
        tIjAP   = 4.0_DP * alp0_v(k) * m4
        tIgPP   = m7
        IkAP    = Ev * IlAP + tIkAP
        IkPP    = Ev * IlPP + tIkPP
        IjAP    = alp1_v(k) * IlAP + 0.5_DP * tIkAP + tIjAP
        IgPP    = Ev * Ev * IlPP + 2.0_DP * Ev * tIkPP + tIgPP
        cplLAP  = cplLAP0 + cplLAP1 * E3
        cplJAP  = cplJAP0 + cplJAP1 * E3
        cplLPP  = cplLPP0 + E3 * ( cplLPP1 + cplLPP2 * E3 )
        cplKPP  = cplKPP0 + cplKPP1 * E3
        ampsq_ps = cplLAP*IlAP + cplKAP_row*IkAP + cplJAP*IjAP &
                 + cplLPP*IlPP + cplKPP*IkPP + cplGPP_row*IgPP
        IF( Crossing )THEN
          amp_out = MAX( 0.0_DP, -( Amp_v(k) + ampsq_ps ) )
        ELSE
          amp_out = MERGE( Amp_v(k) + ampsq_ps, Amp_v(k), Amp_v(k) + ampsq_ps >= 0.0_DP )
        END IF
        RowSum = RowSum + W_v(k) * amp_out
      END DO
    ELSE
      DO k = 1, nAct
        E3    = E3_v(k)
        ZAP   = ZAP_v(k)
        Pmin3 = Pmin3_v(k)
        Pmax3 = Pmax3_v(k)
        pm2   = Pmin3 * Pmin3
        S2    = Pmax3 * Pmax3
        S3    = pm2 + ZAP
        S4    = S2  + ZAP
        IF( ABS(ZAP) > 0.125_DP * pm2 .AND. .NOT. ( ZAP > 0.0_DP .AND. S2 <= 0.125_DP * ZAP ) )THEN
          deltaP = Pmax3 - Pmin3
          S5     = deltaP * InvP3_v(k)
          IF( ZAP > 0.0_DP )THEN
            S6         = SQRT( ZAP )
            InvPP      = 1.0_DP / S6
            InvPP3     = InvPP * InvPP
            Moments(1) = ATAN( ( S6 * deltaP ) / ( ZAP + Pmin3 * Pmax3 ) ) * InvPP
          ELSE
            S6         = SQRT( -ZAP )
            InvPP      = 1.0_DP / S6
            InvPP3     = -( InvPP * InvPP )
            S7         = 2.0_DP * S6 * deltaP / ( ( Pmin3 - S6 ) * ( Pmax3 + S6 ) )
            B          = 1.0_DP + S7
            IF( B == 1.0_DP )THEN
              Moments(1) = 0.5_DP * S7 * InvPP
            ELSE
              Moments(1) = 0.5_DP * LOG( B ) * ( S7 / ( B - 1.0_DP ) ) * InvPP
            END IF
          END IF
          Moments(2) = deltaP - ZAP * Moments(1)
          Moments(4) = ( S5 - Moments(1) ) * InvPP3
          Moments(5) = 0.5_DP * ( Moments(1) + deltaP * ( ZAP - Pmin3 * Pmax3 ) / ( S3 * S4 ) ) * InvPP3
          Moments(6) = Moments(1) - ZAP * Moments(5)
          Moments(7) = Moments(2) - ZAP * Moments(6)
        ELSE
          CALL Calc_PseudoscalarMoments( Pmin3, Pmax3, ZAP, Moments, ValidPS, &
                                         InvAB_Option=InvP3_v(k), NeedMoment3_Option=.FALSE. )
          IF( .NOT. ValidPS )THEN
            Valid = .FALSE.
            RETURN
          END IF
        END IF
        Ev     = E_v(k)
        IlAP   = 4.0_DP * Moments(1)
        IlPP   = 4.0_DP * Moments(5)
        tIkAP  = 2.0_DP * Moments(2)
        tIkPP  = 2.0_DP * Moments(6)
        tIjAP  = 4.0_DP * alp0_v(k) * Moments(4)
        tIgPP  = Moments(7)
        IkAP   = Ev * IlAP + tIkAP
        IkPP   = Ev * IlPP + tIkPP
        IjAP   = alp1_v(k) * IlAP + 0.5_DP * tIkAP + tIjAP
        IgPP   = Ev * Ev * IlPP + 2.0_DP * Ev * tIkPP + tIgPP
        cplLAP = cplLAP0 + cplLAP1 * E3
        cplJAP = cplJAP0 + cplJAP1 * E3
        cplLPP = cplLPP0 + E3 * ( cplLPP1 + cplLPP2 * E3 )
        cplKPP = cplKPP0 + cplKPP1 * E3
        ampsq_ps = cplLAP*IlAP + cplKAP_row*IkAP + cplJAP*IjAP &
                 + cplLPP*IlPP + cplKPP*IkPP + cplGPP_row*IgPP
        IF( Crossing )THEN
          amp_out = MAX( 0.0_DP, -( Amp_v(k) + ampsq_ps ) )
        ELSE
          amp_out = MERGE( Amp_v(k) + ampsq_ps, Amp_v(k), Amp_v(k) + ampsq_ps >= 0.0_DP )
        END IF
        RowSum = RowSum + ( W_v(k) * amp_out )
      END DO
    END IF
    RowSum = RowSum * PiSq
  ELSE
    IF( Crossing )THEN
      DO k = 1, nAct
        RowSum = RowSum + ( W_v(k) * MAX( 0.0_DP, -Amp_v(k) ) )
      END DO
    ELSE
      DO k = 1, nAct
        RowSum = RowSum + ( W_v(k) * Amp_v(k) )
      END DO
    END IF
    RowSum = RowSum * PiSq
  END IF
END SUBROUTINE Eval_Row_Ampsq_Fast
#else
SUBROUTINE Eval_Row_Ampsq_Device &
  ( Crossing, Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, &
    Mu3, Mu4, InvT, C_fd, UseSharedExp, ExpNegC, ReactionIndex, IncludeCorrections, &
    Coeffs, nE, xa, wxa, RowSum, Valid )
  ! Lean zero-stack-array GPU device evaluator for DoFF = .FALSE. rows in
  ! Integrate_E3_Row_2D (Crossing=.FALSE., R1/R2) and Integrate_E3_Row_2D_D
  ! (Crossing=.TRUE., R3). Hoists all E2-row coupling polynomials once outside
  ! the E3 loop and avoids pulling Calc_Ampsq_PreP2's DoFF branch into the hot loop.
  LOGICAL,  INTENT(IN)  :: Crossing, UseSharedExp
  REAL(DP), INTENT(IN)  :: Enu, E2, E2f, P2, P2sq, E3_min, dE3
  REAL(DP), INTENT(IN)  :: Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT, C_fd, ExpNegC
  INTEGER,  INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)
  REAL(DP), INTENT(OUT) :: RowSum
  LOGICAL,  INTENT(OUT) :: Valid
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP), PARAMETER :: FDCutHigh = 40.0_DP
  INTEGER  :: j
  LOGICAL  :: DoWM, DoPS, ValidPS
  REAL(DP) :: E1, P1, P1sq, E4f_base, Mass3Sq, Mass3Qu, Mass4Sq, P1pP2, AbsP1mP2, P1mP2sq, P1pP2sq
  REAL(DP) :: dU2, dmf, Qmass, A_row, A_row2, cplG_row, OneFifth, TwoThirds, FourThirds
  REAL(DP) :: cplE0, cplE1, cplH0, cplH1, cplJ0, cplJ1, cplJ2, cplK0, cplK1, cplL0, cplL1, cplL2
  REAL(DP) :: cplKAP_row, cplGPP_row, cplLAP0, cplLAP1, cplJAP0, cplJAP1
  REAL(DP) :: cplLPP0, cplLPP1, cplLPP2, cplKPP0, cplKPP1
  REAL(DP) :: E3_phys, E3, E4, E4f, x3, x4, u3, xf3, Occ34, P3sq, P4sq, P3, P4
  REAL(DP) :: Pmax, Pmin, Pmax2, Pmin2, Pmax3, Pmin3, Margin
  REAL(DP) :: PP, PP3, InvAll, InvPP, InvPP3, deltaP, uSq, vSq, uQu, vQu, uvP, S3, S4, S5, S6, S7
  REAL(DP) :: B, Ct, D, del0, del1, alp0, alp1, Ev, cplE, cplH, cplJ, cplK, cplL
  REAL(DP) :: SumA, SumB, SumC, raw_ampsq, amp_lo, amp_tot, xamp
  REAL(DP) :: tm3sq, ZAP, pm2, pmx2, InvS6, InvZ, m1, m2, m4, m5, m6, m7, Moments(7)
  REAL(DP) :: IlAP, IlPP, tIkAP, tIkPP, tIjAP, tIgPP, IkAP, IkPP, IjAP, IgPP
  REAL(DP) :: cplLAP, cplJAP, cplLPP, cplKPP, ampsq_ps

  RowSum     = 0.0_DP
  Valid      = .TRUE.
  E1         = Enu
  P1         = E1
  P1sq       = E1 * E1
  E4f_base   = E1 + E2 - U4
  Mass3Sq    = Mass3 * Mass3
  Mass3Qu    = Mass3Sq * Mass3Sq
  Mass4Sq    = Coeffs%Mass4Sq
  P1pP2      = P1 + P2
  AbsP1mP2   = ABS( P1 - P2 )
  P1mP2sq    = P1sq - P2sq
  P1pP2sq    = P1sq + P2sq
  dU2        = Coeffs%dU2
  dmf        = Coeffs%dmf
  Qmass      = Coeffs%Qmass
  A_row      = E1 * E2f + 0.5_DP * ( P1sq + P2sq )
  A_row2     = A_row * A_row
  OneFifth   = 0.2_DP
  TwoThirds  = 2.0_DP * Inv3
  FourThirds = 4.0_DP * Inv3
  DoWM       = ( IncludeCorrections(1) == 1 )
  DoPS       = ( IncludeCorrections(2) == 1 )

  IF( DoWM )THEN
    cplG_row = Coeffs%GvfM2OverMN * ( 2.0_DP - Coeffs%DmfOverM2 ) &
             + Coeffs%HalfF2OverMN2 * ( Coeffs%M2M4 - Qmass + 0.25_DP*Mass3Sq &
                                        - dU2*(E1 + E2f) - 0.25_DP*Coeffs%dU2Sq )
    cplE0 = Coeffs%F2OverMN2 * ( -0.5_DP*Mass3Sq - dU2*E1 - 0.5_DP*Coeffs%dU2Sq )
    cplE1 = Coeffs%F2OverMN2 * dU2
    cplH0 = Coeffs%HalfF2OverMN2 * ( 2.0_DP*Qmass + Mass3Sq + dU2*(3.0_DP*E1 + 2.0_DP*E4f_base) )
    cplH1 = Coeffs%HalfF2OverMN2 * ( -3.0_DP*dU2 )
    cplJ0 = Coeffs%GvfDmfOverMN * 0.5_DP * ( Mass3Sq - dU2*E1 ) &
          + Coeffs%HalfF2OverMN2 * dU2 * ( -Mass3Sq*(E1 + 0.5_DP*E2f + 0.5_DP*E4f_base) - 3.0_DP*Qmass*E1 &
            + 0.5_DP*dU2*( -5.0_DP*E1*E4f_base + E2f*E1 - P1sq - 2.0_DP*Qmass ) &
            + Coeffs%dU2Sq*( E1 - E4f_base ) + 0.5_DP*Coeffs%dU2Cu )
    cplJ1 = Coeffs%GvfDmfOverMN * ( -0.5_DP*dU2 ) &
          + Coeffs%HalfF2OverMN2 * dU2 * ( 0.5_DP*Mass3Sq + Qmass + 0.5_DP*dU2*(3.0_DP*E4f_base + 5.0_DP*E1 + E2f) )
    cplJ2 = Coeffs%HalfF2OverMN2 * ( -Coeffs%dU2Sq )
    cplK0 = Coeffs%GaMinusGvM2M4 &
          + Coeffs%GvfM2OverMN * 0.5_DP * ( -3.0_DP*Mass3Sq - 4.0_DP*dU2*E1 - Coeffs%dU2Sq &
            + Coeffs%DmfOverM2*( 2.0_DP*Qmass + Mass3Sq + dU2*(E4f_base + 2.0_DP*E1) ) ) &
          + Coeffs%HalfF2OverMN2 * ( -(Mass2 + 3.0_DP*Mass4)*Mass2*0.25_DP*Mass3Sq + Coeffs%QmassSq &
            + Qmass*0.25_DP*Mass3Sq - 0.125_DP*Mass3Qu &
            + dU2*( 0.5_DP*Qmass*(3.0_DP*E1 - E2f + 3.0_DP*E4f_base) &
                    + 0.25_DP*Mass3Sq*(2.0_DP*E2f + E1) - Coeffs%M2M4*E1 ) &
            + Coeffs%dU2Sq*( 0.25_DP*(Coeffs%Mass2Sq - Coeffs%M2M4 - 3.0_DP*Qmass) &
                    + E4f_base*0.5_DP*(2.0_DP*E1 - E2f + E4f_base) + 0.5_DP*E2f*E1 + 0.5_DP*P1sq ) &
            + Coeffs%dU2Cu*0.25_DP*( -E1 + 2.0_DP*E2f - 2.0_DP*E4f_base ) + 0.125_DP*Coeffs%dU2Qu )
    cplK1 = Coeffs%GvfM2OverMN * dU2 * ( 2.0_DP - Coeffs%DmfOverM2 ) &
          + Coeffs%HalfF2OverMN2 * ( dU2*( -Qmass + 0.25_DP*Mass3Sq + Coeffs%M2M4 ) &
            + Coeffs%dU2Sq*( -0.5_DP*(2.0_DP*E1 + E2f + E4f_base) ) + 0.25_DP*Coeffs%dU2Cu )
    cplL0 = Coeffs%GvfM2OverMN * dU2 * E1 * ( Mass3Sq &
            - 0.5_DP*Coeffs%DmfOverM2*(Qmass + 0.5_DP*Mass3Sq + dU2*E4f_base - 0.5_DP*Coeffs%dU2Sq) ) &
          + Coeffs%HalfF2OverMN2 * ( 0.25_DP * dU2 * E1 ) * ( Mass3Sq*(Mass2 + Mass4)**2 - 4.0_DP*Coeffs%QmassSq &
            + dU2*( -Mass3Sq*(E2f + E4f_base + E1) + 2.0_DP*Qmass*(E2f - 3.0_DP*E4f_base - E1) ) &
            + 2.0_DP*Coeffs%dU2Sq*( E4f_base*(E2f - E4f_base - E1) + Qmass ) &
            + Coeffs%dU2Cu*( -E2f + E4f_base + E1 ) )
    cplL1 = Coeffs%GvfM2OverMN * ( dU2 * E1 ) * dU2 * ( -1.0_DP + 0.5_DP*Coeffs%DmfOverM2 ) &
          + Coeffs%HalfF2OverMN2 * ( 0.25_DP * dU2 * E1 ) * ( &
            dU2*( Mass3Sq - 2.0_DP*(Coeffs%Mass2Sq + Coeffs%M2M4) + 6.0_DP*Qmass ) &
            + 2.0_DP*Coeffs%dU2Sq*( 2.0_DP*E4f_base + E1 ) - Coeffs%dU2Cu )
    cplL2 = Coeffs%HalfF2OverMN2 * ( -0.5_DP * Coeffs%dU2Cu * E1 )
  END IF

  IF( DoPS )THEN
    cplKAP_row = Coeffs%TwoMNGaSq * ( Mass2*(Coeffs%dU2Sq - Mass3Sq) + dmf*dU2*(E2f + E1) )
    cplGPP_row = Coeffs%TwoMN2GaSq * ( Mass3Sq - Coeffs%dU2Sq )
    cplLAP0    = Coeffs%TwoMNGaSq * dU2 * E1 * ( 2.0_DP*Mass2*Mass3Sq - dmf*(Qmass + 0.5_DP*Mass3Sq) &
                 - dU2*E4f_base*dmf + 0.5_DP*Coeffs%dU2Sq*dmf )
    cplLAP1    = Coeffs%TwoMNGaSq * dU2 * E1 * ( -dU2 * ( 2.0_DP*Mass2 - dmf ) )
    cplJAP0    = Coeffs%TwoMNGaSq * dmf * ( Mass3Sq - dU2*E1 )
    cplJAP1    = Coeffs%TwoMNGaSq * dmf * ( -dU2 )
    cplLPP0    = Coeffs%TwoMN2GaSq * dU2 * E1 * ( Mass3Qu - Mass3Sq*Coeffs%DmfSq &
                 + 2.0_DP*dU2*Mass3Sq*E1 + Coeffs%dU2Sq*Mass3Sq )
    cplLPP1    = Coeffs%TwoMN2GaSq * dU2 * E1 * ( dU2*(-3.0_DP*Mass3Sq + Coeffs%DmfSq) &
                 - 2.0_DP*Coeffs%dU2Sq*E1 - Coeffs%dU2Cu )
    cplLPP2    = Coeffs%TwoMN2GaSq * dU2 * E1 * ( 2.0_DP * Coeffs%dU2Sq )
    cplKPP0    = Coeffs%TwoMN2GaSq * ( -0.5_DP*Mass3Qu + 0.5_DP*Coeffs%DmfSq*Mass3Sq &
                 - 3.0_DP*dU2*Mass3Sq*E1 - 0.5_DP*Coeffs%dU2Sq*Coeffs%DmfSq &
                 + Coeffs%dU2Cu*(E4f_base - E2f) - 0.5_DP*Coeffs%dU2Qu )
    cplKPP1    = Coeffs%TwoMN2GaSq * ( dU2*Mass3Sq + 2.0_DP*Coeffs%dU2Sq*E1 - Coeffs%dU2Cu )
  END IF

  DO j = 1, nE
    E3_phys = xa(j) * dE3 + E3_min
    IF( Crossing )THEN
      E4 = E1 + E2 + E3_phys
      x3 = ( E3_phys - Mu3 ) * InvT
      x4 = ( E4 - Mu4 ) * InvT
      IF( UseSharedExp .AND. ABS( x3 ) <= FDCutHigh .AND. ABS( x4 ) <= FDCutHigh )THEN
        u3    = EXP( x3 )
        Occ34 = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
      ELSE
        xf3 = FD_InvT( E3_phys, Mu3, InvT )
        IF( xf3 == 0.0_DP ) CYCLE
        Occ34 = xf3 * FD_InvT( -E4, -Mu4, InvT )
      END IF
      E3  = -E3_phys
      E4f = E4f_base + E3_phys
    ELSE
      E4 = E1 + E2 - E3_phys
      x3 = ( E3_phys - Mu3 ) * InvT
      x4 = ( E4 - Mu4 ) * InvT
      IF( x3 > FDCutHigh )THEN
        IF( x4 > FDCutHigh )THEN
          Occ34 = 1.0_DP
        ELSE
          Occ34 = FD_InvT( -E4, -Mu4, InvT )
        END IF
      ELSE IF( UseSharedExp .AND. ABS( x3 ) <= FDCutHigh .AND. ABS( x4 ) <= FDCutHigh )THEN
        u3    = EXP( -x3 )
        Occ34 = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
      ELSE
        xf3 = FD_InvT( -E3_phys, -Mu3, InvT )
        IF( xf3 == 0.0_DP ) CYCLE
        Occ34 = xf3 * FD_InvT( -E4, -Mu4, InvT )
      END IF
      E3  = E3_phys
      E4f = E4f_base - E3_phys
    END IF
    IF( Occ34 == 0.0_DP ) CYCLE

    P3sq = E3_phys * E3_phys - Mass3Sq
    P4sq = E4f * E4f - Mass4Sq
    IF( E4f < Mass4 .OR. P3sq < 0.0_DP .OR. P4sq < 0.0_DP ) CYCLE

    P3     = SQRT( P3sq )
    P4     = SQRT( P4sq )
    Pmax   = MIN( P1pP2, P3 + P4 )
    Pmin   = MAX( AbsP1mP2, ABS( P3 - P4 ) )
    Pmax2  = MIN( P1 + P4, P3 + P2 )
    Pmin2  = MAX( ABS( P1 - P4 ), ABS( P3 - P2 ) )
    Pmax3  = MIN( P1 + P3, P2 + P4 )
    Pmin3  = MAX( ABS( P1 - P3 ), ABS( P2 - P4 ) )
    Margin = MIN( Pmax - Pmin, Pmin, Pmax2 - Pmin2, Pmin2, Pmax3 - Pmin3, Pmin3 )
    IF( Margin <= 1.0e-70_DP )THEN
      CALL Calc_Ampsq_PreP2( Enu, E2, E2f, P2, P2sq, E3, Mass2, Mass3, Mass4, U2, U4, &
                             ReactionIndex, IncludeCorrections, Coeffs, xamp )
      IF( xamp < 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      RowSum = RowSum + ( Occ34 * ( xamp / PiSq ) * wxa(j) )
      CYCLE
    END IF

    PP  = Pmax  * Pmin
    PP3 = Pmax3 * Pmin3
    IF( DoWM )THEN
      InvAll = 1.0_DP / ( PP * PP3 )
      InvPP  = PP3 * InvAll
      InvPP3 = PP  * InvAll
      cplE = cplE0 + cplE1 * E3
      cplH = cplH0 + cplH1 * E3
      cplJ = cplJ0 + E3 * ( cplJ1 + cplJ2 * E3 )
      cplK = cplK0 + cplK1 * E3
      cplL = cplL0 + E3 * ( cplL1 + cplL2 * E3 )

      deltaP = Pmax - Pmin
      uSq    = Pmax * Pmax; vSq = Pmin * Pmin; uQu = uSq * uSq; vQu = vSq * vSq
      S3     = ( uSq + vSq ) + PP
      S5     = ( uQu + vQu ) + PP * S3
      S7     = ( uQu * uSq + vQu * vSq ) + PP * S5
      B      = E3 * E4f + 0.5_DP * ( P3sq + P4sq )
      del0   = -0.25_DP * P1mP2sq * ( P3sq - P4sq )
      del1   = E1 * E3 + 0.25_DP * ( -P1mP2sq - P3sq + P4sq )
      SumA   = ( Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) &
               + Coeffs%cplC * ( -0.25_DP * Inv7 * S7 + ( A_row + del1 ) * Inv5 * S5 &
                                 + ( -A_row2 - 4.0_DP * del1 * A_row + del0 ) * Inv3 * S3 &
                                 + 4.0_DP * ( del1 * A_row2 - del0 * A_row + del0 * A_row2 * InvPP ) ) &
               + cplE * ( OneFifth * S5 - FourThirds * A_row * S3 + 4.0_DP * A_row2 ) &
               + cplJ * ( -TwoThirds * S3 + 4.0_DP * A_row ) &
               + 4.0_DP * cplL ) * deltaP

      deltaP = Pmax2 - Pmin2
      uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
      S3     = ( uSq + vSq ) + uvP
      S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
      Ct     = E1 * E4f - 0.5_DP * ( P1sq + P4sq )
      D      = E2f * E3 - 0.5_DP * ( P2sq + P3sq )
      SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

      deltaP = Pmax3 - Pmin3
      pmx2   = Pmax3 * Pmax3; pm2 = Pmin3 * Pmin3; uQu = pmx2 * pmx2; vQu = pm2 * pm2
      S3     = ( pmx2 + pm2 ) + PP3
      S5     = ( uQu + vQu ) + PP3 * S3
      S7     = ( uQu * pmx2 + vQu * pm2 ) + PP3 * S5
      alp0   = 0.25_DP * ( P1sq - P3sq ) * ( P2sq - P4sq )
      alp1   = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sq - P4sq )
      Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sq )
      SumC   = ( Coeffs%cplD * ( 0.25_DP * Inv7 * S7 + ( Ev + alp1 ) * Inv5 * S5 &
                                 + ( Ev * Ev + 4.0_DP * alp1 * Ev + alp0 ) * Inv3 * S3 &
                                 + 4.0_DP * ( alp1 * Ev * Ev + alp0 * Ev + alp0 * Ev * Ev * InvPP3 ) ) &
               + cplG_row * ( OneFifth * S5 + FourThirds * Ev * S3 + 4.0_DP * Ev * Ev ) &
               + cplH * ( 0.5_DP * Inv5 * S5 + ( Ev + 2.0_DP * alp1 ) * Inv3 * S3 &
                          + 2.0_DP * ( 2.0_DP * alp1 * Ev + alp0 + 2.0_DP * alp0 * Ev * InvPP3 ) ) &
               + cplK * ( TwoThirds * S3 + 4.0_DP * Ev ) ) * deltaP
    ELSE
      deltaP = Pmax - Pmin
      uSq    = Pmax * Pmax; vSq = Pmin * Pmin
      S3     = ( uSq + vSq ) + PP
      S5     = ( uSq * uSq + vSq * vSq ) + PP * S3
      B      = E3 * E4f + 0.5_DP * ( P3sq + P4sq )
      SumA   = Coeffs%cplA * ( OneFifth * S5 - TwoThirds * ( A_row + B ) * S3 + 4.0_DP * A_row * B ) * deltaP

      deltaP = Pmax2 - Pmin2
      uSq    = Pmax2 * Pmax2; vSq = Pmin2 * Pmin2; uvP = Pmax2 * Pmin2
      S3     = ( uSq + vSq ) + uvP
      S5     = ( uSq * uSq + vSq * vSq ) + uvP * S3
      Ct     = E1 * E4f - 0.5_DP * ( P1sq + P4sq )
      D      = E2f * E3 - 0.5_DP * ( P2sq + P3sq )
      SumB   = Coeffs%cplB * ( OneFifth * S5 + TwoThirds * ( Ct + D ) * S3 + 4.0_DP * Ct * D ) * deltaP

      deltaP = Pmax3 - Pmin3
      pmx2   = Pmax3 * Pmax3; pm2 = Pmin3 * Pmin3
      S3     = ( pmx2 + pm2 ) + PP3
      Ev     = E1 * E3 - 0.5_DP * ( P1sq + P3sq )
      SumC   = Coeffs%GaMinusGvM2M4 * ( TwoThirds * S3 + 4.0_DP * Ev ) * deltaP
      IF( DoPS )THEN
        InvPP3 = 1.0_DP / PP3
        alp0   = 0.25_DP * ( P1sq - P3sq ) * ( P2sq - P4sq )
        alp1   = E1 * E2f + 0.25_DP * ( P1pP2sq - P3sq - P4sq )
      END IF
    END IF

    raw_ampsq = SumA + SumB + SumC
    IF( DoPS )THEN
      tm3sq = Mass3Sq + 2.0_DP * dU2 * ( E1 - E3 ) + Coeffs%dU2Sq
      ZAP   = mpi * mpi - tm3sq + 2.0_DP * E1 * E3 - P1sq - P3sq
      IF( pm2 + ZAP <= 0.0_DP .OR. pmx2 + ZAP <= 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      IF( ZAP > 0.125_DP * pm2 .AND. pmx2 > 0.125_DP * ZAP )THEN
        S3    = pm2  + ZAP
        S4    = pmx2 + ZAP
        S6    = SQRT( ZAP )
        InvS6 = 1.0_DP / S6
        InvZ  = InvS6 * InvS6
        m1    = ATAN( ( S6 * deltaP ) / ( ZAP + PP3 ) ) * InvS6
        m2    = deltaP - ZAP * m1
        m4    = ( deltaP * InvPP3 - m1 ) * InvZ
        m5    = 0.5_DP * ( m1 + deltaP * ( ZAP - PP3 ) / ( S3 * S4 ) ) * InvZ
        m6    = m1 - ZAP * m5
        m7    = m2 - ZAP * m6
      ELSE
        CALL Calc_PseudoscalarMoments( Pmin3, Pmax3, ZAP, Moments, ValidPS, &
                                       InvAB_Option=InvPP3, NeedMoment3_Option=.FALSE. )
        IF( .NOT. ValidPS )THEN
          Valid = .FALSE.
          RETURN
        END IF
        m1 = Moments(1); m2 = Moments(2); m4 = Moments(4)
        m5 = Moments(5); m6 = Moments(6); m7 = Moments(7)
      END IF
      IlAP     = 4.0_DP * m1
      IlPP     = 4.0_DP * m5
      tIkAP    = 2.0_DP * m2
      tIkPP    = 2.0_DP * m6
      tIjAP    = 4.0_DP * alp0 * m4
      tIgPP    = m7
      IkAP     = Ev * IlAP + tIkAP
      IkPP     = Ev * IlPP + tIkPP
      IjAP     = alp1 * IlAP + 0.5_DP * tIkAP + tIjAP
      IgPP     = Ev * Ev * IlPP + 2.0_DP * Ev * tIkPP + tIgPP
      cplLAP   = cplLAP0 + cplLAP1 * E3
      cplJAP   = cplJAP0 + cplJAP1 * E3
      cplLPP   = cplLPP0 + E3 * ( cplLPP1 + cplLPP2 * E3 )
      cplKPP   = cplKPP0 + cplKPP1 * E3
      ampsq_ps = cplLAP * IlAP + cplKAP_row * IkAP + cplJAP * IjAP &
               + cplLPP * IlPP + cplKPP * IkPP + cplGPP_row * IgPP
      IF( Crossing )THEN
        amp_tot = MAX( 0.0_DP, -( raw_ampsq + ampsq_ps ) )
      ELSE
        amp_lo  = MAX( 0.0_DP, raw_ampsq )
        amp_tot = amp_lo + ampsq_ps
        amp_tot = MERGE( amp_tot, amp_lo, amp_tot >= 0.0_DP )
      END IF
    ELSE
      IF( Crossing )THEN
        amp_tot = MAX( 0.0_DP, -raw_ampsq )
      ELSE
        amp_tot = MAX( 0.0_DP, raw_ampsq )
      END IF
    END IF
    RowSum = RowSum + ( Occ34 * amp_tot * wxa(j) )
  END DO
  RowSum = RowSum * PiSq
END SUBROUTINE Eval_Row_Ampsq_Device
#endif


SUBROUTINE Integrate_E3_Row_2D_D &
  ( Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT, &
    ReactionIndex, IncludeCorrections, Coeffs, nE, xa, wxa, RowSum, Valid )
  ! Evaluates the inner Gauss-Legendre quadrature over E3 for one E2 node in
  ! Integral_2D_D (reactions 3 and 4) inside wlSemiLeptonicPhysicsModule2D.
  ! Reaction 3 with DoFF=.FALSE. routes through the shared CPU-SIMD Eval_Row_Ampsq_Fast.
  REAL(DP), INTENT(IN)  :: Enu, E2, E2f, P2, P2sq, E3_min, dE3
  REAL(DP), INTENT(IN)  :: Mass2, Mass3, Mass4, U2, U4, Mu3, Mu4, InvT
  INTEGER , INTENT(IN)  :: ReactionIndex, IncludeCorrections(3), nE
  TYPE(AmpCoeffsType), INTENT(IN) :: Coeffs
  REAL(DP), INTENT(IN)  :: xa(nE), wxa(nE)
  REAL(DP), INTENT(OUT) :: RowSum
  LOGICAL , INTENT(OUT) :: Valid
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP), PARAMETER :: FDCutHigh = 40.0_DP
  INTEGER  :: j
  LOGICAL  :: UseSharedExp
  REAL(DP) :: E3, E4, f3, f4, Occ34, xamp, C_fd, ExpNegC, x3, x4, u3
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
  INTEGER,  PARAMETER :: nRowMax = 64
  INTEGER  :: nAct
  LOGICAL  :: UseFastRow, AllValidKin
  REAL(DP) :: E4f, E4f_base, Mass3Sq, Mass4Sq
  REAL(DP) :: E3_v(nRowMax), E4f_v(nRowMax), W_v(nRowMax), P3sq_v(nRowMax), P4sq_v(nRowMax)
#endif

  RowSum = 0.0_DP
  Valid  = .TRUE.
  IF( ReactionIndex == 3 )THEN
    ! x4 = (Enu + E2 + E3 - Mu4)*InvT = x3 + C_fd so f3 and f4 share one EXP when bounded.
    C_fd         = ( ( E2 - Mu4 ) + ( Enu + Mu3 ) ) * InvT
    UseSharedExp = ( ABS( C_fd ) <= 2.0_DP * FDCutHigh )
    ExpNegC      = 0.0_DP
    IF( UseSharedExp ) ExpNegC = EXP( -C_fd )
#if !defined(WEAKLIB_OMP_OL) && !defined(WEAKLIB_OACC)
    UseFastRow = ( nE <= nRowMax .AND. IncludeCorrections(3) == 0 .AND. E2f >= Mass2 .AND. P2sq >= 0.0_DP )
    IF( UseFastRow )THEN
      E4f_base    = Enu + E2 - U4
      Mass3Sq     = Mass3 * Mass3
      Mass4Sq     = Coeffs%Mass4Sq
      nAct        = 0
      AllValidKin = .TRUE.
      DO j = 1, nE
        E3 = xa(j) * dE3 + E3_min
        E4 = Enu + E3 + E2
        x3 = ( E3 - Mu3 ) * InvT
        x4 = ( E4 - Mu4 ) * InvT
        IF( UseSharedExp .AND. ABS( x3 ) <= FDCutHigh .AND. ABS( x4 ) <= FDCutHigh )THEN
          u3    = EXP( x3 )
          Occ34 = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
        ELSE
          f3 = FD_InvT( E3, Mu3, InvT )
          IF( f3 == 0.0_DP ) CYCLE
          Occ34 = f3 * FD_InvT( -E4, -Mu4, InvT )
        END IF
        IF( Occ34 == 0.0_DP ) CYCLE
        nAct         = nAct + 1
        E3_v(nAct)   = -E3
        E4f          = E4f_base + E3
        E4f_v(nAct)  = E4f
        W_v(nAct)    = Occ34 * wxa(j)
        P3sq_v(nAct) = E3 * E3 - Mass3Sq
        P4sq_v(nAct) = E4f * E4f - Mass4Sq
        IF( E4f < Mass4 .OR. P3sq_v(nAct) < 0.0_DP .OR. P4sq_v(nAct) < 0.0_DP ) AllValidKin = .FALSE.
      END DO
      IF( nAct == 0 ) RETURN
      CALL Eval_Row_Ampsq_Fast &
        ( nAct, AllValidKin, .TRUE., Enu, E2, E2f, P2, P2sq, Mass2, Mass3, Mass4, U2, U4, &
          ReactionIndex, IncludeCorrections, Coeffs, E3_v(1:nAct), E4f_v(1:nAct), &
          P3sq_v(1:nAct), P4sq_v(1:nAct), W_v(1:nAct), RowSum, Valid )
      RETURN
    END IF
#else
    IF( IncludeCorrections(3) == 0 .AND. E2f >= Mass2 .AND. P2sq >= 0.0_DP )THEN
      CALL Eval_Row_Ampsq_Device &
        ( .TRUE., Enu, E2, E2f, P2, P2sq, E3_min, dE3, Mass2, Mass3, Mass4, U2, U4, &
          Mu3, Mu4, InvT, C_fd, UseSharedExp, ExpNegC, ReactionIndex, IncludeCorrections, &
          Coeffs, nE, xa, wxa, RowSum, Valid )
      RETURN
    END IF
#endif
    DO j = 1, nE
      E3 = xa(j) * dE3 + E3_min
      E4 = Enu + E3 + E2
      x3 = ( E3 - Mu3 ) * InvT
      x4 = ( E4 - Mu4 ) * InvT
      IF( UseSharedExp .AND. ABS( x3 ) <= FDCutHigh .AND. ABS( x4 ) <= FDCutHigh )THEN
        u3    = EXP( x3 )
        Occ34 = u3 / ( ( 1.0_DP + u3 ) * ( u3 + ExpNegC ) )
      ELSE
        f3 = FD_InvT( E3, Mu3, InvT )
        IF( f3 == 0.0_DP ) CYCLE
        Occ34 = f3 * FD_InvT( -E4, -Mu4, InvT )
      END IF
      IF( Occ34 == 0.0_DP ) CYCLE
      CALL Calc_Ampsq_PreP2( Enu, E2, E2f, P2, P2sq, -E3, Mass2, Mass3, Mass4, U2, U4, &
                             ReactionIndex, IncludeCorrections, Coeffs, xamp )
      IF( xamp < 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      RowSum = RowSum + ( Occ34 * xamp * wxa(j) )
    END DO
  ELSE IF( ReactionIndex == 4 )THEN
    DO j = 1, nE
      E3 = xa(j) * dE3 + E3_min
      f3 = FD_InvT( -E3, -Mu3, InvT )
      IF( f3 == 0.0_DP ) CYCLE
      E4    = Enu + E3 + E2
      f4    = FD_InvT( E4, Mu4, InvT )
      Occ34 = f3 * f4
      IF( Occ34 == 0.0_DP ) CYCLE
      CALL Calc_Ampsq_PreP2( Enu, E2, E2f, P2, P2sq, -E3, Mass2, Mass3, Mass4, U2, U4, &
                             ReactionIndex, IncludeCorrections, Coeffs, xamp )
      IF( xamp < 0.0_DP )THEN
        Valid = .FALSE.
        RETURN
      END IF
      RowSum = RowSum + ( Occ34 * xamp * wxa(j) )
    END DO
  END IF
END SUBROUTINE Integrate_E3_Row_2D_D


PURE SUBROUTINE Calc_PseudoscalarMoments( A, B, Z, Moments, Valid, InvAB_Option, NeedMoment3_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
  REAL(DP), INTENT(IN)  :: A, B, Z
  REAL(DP), INTENT(OUT) :: Moments(7)
  LOGICAL,  INTENT(OUT) :: Valid
  REAL(DP), INTENT(IN), OPTIONAL :: InvAB_Option
  LOGICAL,  INTENT(IN), OPTIONAL :: NeedMoment3_Option
  REAL(DP) :: Width, A2, B2, DA, DB, H2, HPos2, R, R2, Delta, DeltaOnePlusR
  REAL(DP) :: InvA, InvA2, InvA3, InvB, InvZ, InvZ2, InvRoot
  REAL(DP) :: C1, C3, C5, P3, P5, Power, Ratio, V1, V3, V5, KPlus1
  REAL(DP) :: S1, S3, S5, T1, T3, T5, Root, Argument, Y
  INTEGER  :: K
  LOGICAL  :: NeedM3

  ! Moments are integrals of Q**n/(Q**2+Z)**r over [A,B]:
  ! (n,r) = (0,1),(2,1),(4,1),(-2,1),(0,2),(2,2),(4,2).
  Moments = 0.0_DP
  Valid = .FALSE.
  IF( A <= 0.0_DP .OR. B < A ) RETURN
  A2 = A * A
  B2 = B * B
  DA = A2 + Z
  DB = B2 + Z
  IF( DA <= 0.0_DP .OR. DB <= 0.0_DP ) RETURN
  Valid = .TRUE.
  Width = B - A
  IF( Width == 0.0_DP ) RETURN

  NeedM3 = .TRUE.
  IF( PRESENT(NeedMoment3_Option) ) NeedM3 = NeedMoment3_Option

  IF( Z == 0.0_DP )THEN
    InvA  = 1.0_DP / A
    InvB  = 1.0_DP / B
    R     = A * InvB
    Delta = Width * InvB
    C3    = Delta * ( 1.0_DP + R + R * R )
    H2    = Delta * InvA
    HPos2 = Width * ( A2 + A * B + B2 ) * Inv3
    InvA3 = InvA / A2
    Moments = [ H2, Width, HPos2, C3 * Inv3 * InvA3, &
                C3 * Inv3 * InvA3, H2, Width ]
    RETURN
  END IF

  IF( ABS(Z) <= 0.125_DP * A2 )THEN
    ! Geometric series in -Z/A**2; the omitted term is below roundoff.
    InvA  = 1.0_DP / A
    InvB  = 1.0_DP / B
    R     = A * InvB
    R2    = R * R
    Delta = Width * InvB
    C1    = Delta
    C3    = Delta * ( 1.0_DP + R + R2 )
    S1    = 0.0_DP
    S3    = 0.0_DP
    T1    = 0.0_DP
    T3    = 0.0_DP
    P3    = R * R2
    DeltaOnePlusR = Delta * ( 1.0_DP + R )
    Power = 1.0_DP
    InvA2 = InvA * InvA
    Ratio = -Z * InvA2
    DO K = 0, 20
      KPlus1 = REAL(K + 1, DP)
      V1 = Power * C1 / REAL(2 * K + 1, DP)
      V3 = Power * C3 / REAL(2 * K + 3, DP)
      S1 = S1 + V1
      S3 = S3 + V3
      T1 = T1 + KPlus1 * V1
      T3 = T3 + KPlus1 * V3
      C1 = C3
      C3 = C3 + P3 * DeltaOnePlusR
      P3 = P3 * R2
      Power = Power * Ratio
      IF( ABS(Power) * (KPlus1 + 1.0_DP) <= EPSILON(1.0_DP) / 64.0_DP ) EXIT
    END DO
    InvA3      = InvA * InvA2
    Moments(1) = S1 * InvA
    Moments(4) = S3 * InvA3
    Moments(5) = T3 * InvA3
    Moments(6) = T1 * InvA
    Moments(2) = Width - Z * Moments(1)
    IF( NeedM3 ) Moments(3) = Width * ( A2 + A * B + B2 ) * Inv3 - Z * Moments(2)
    Moments(7) = Moments(2) - Z * Moments(6)
  ELSE IF( Z > 0.0_DP .AND. B2 <= 0.125_DP * Z )THEN
    ! The complementary series avoids cancellation for large positive Z.
    InvB  = 1.0_DP / B
    R     = A * InvB
    R2    = R * R
    Delta = Width * InvB
    C1    = Delta
    C3    = Delta * ( 1.0_DP + R + R2 )
    IF( PRESENT(InvAB_Option) )THEN
      H2 = Width * InvAB_Option
    ELSE
      H2 = Delta / A
    END IF
    S1 = 0.0_DP
    S3 = 0.0_DP
    S5 = 0.0_DP
    T1 = 0.0_DP
    T3 = 0.0_DP
    T5 = 0.0_DP
    DeltaOnePlusR = Delta * ( 1.0_DP + R )
    P5 = R * R2 * R2
    C5 = C3 + R * R2 * DeltaOnePlusR
    Power = 1.0_DP
    InvZ  = 1.0_DP / Z
    Ratio = -B2 * InvZ
    DO K = 0, 20
      KPlus1 = REAL(K + 1, DP)
      V1 = Power * C1 / REAL(2 * K + 1, DP)
      V3 = Power * C3 / REAL(2 * K + 3, DP)
      V5 = Power * C5 / REAL(2 * K + 5, DP)
      S1 = S1 + V1
      S3 = S3 + V3
      IF( NeedM3 ) S5 = S5 + V5
      T1 = T1 + KPlus1 * V1
      T3 = T3 + KPlus1 * V3
      T5 = T5 + KPlus1 * V5
      C1 = C3
      C3 = C5
      C5 = C5 + P5 * DeltaOnePlusR
      P5 = P5 * R2
      Power = Power * Ratio
      IF( ABS(Power) * (KPlus1 + 1.0_DP) <= EPSILON(1.0_DP) / 64.0_DP ) EXIT
    END DO
    InvZ2      = InvZ * InvZ
    Moments(1) = B * InvZ * S1
    Moments(2) = B * B2 * InvZ * S3
    IF( NeedM3 ) Moments(3) = B * B2 * B2 * InvZ * S5
    Moments(4) = ( H2 - Moments(1) ) * InvZ
    Moments(5) = B * InvZ2 * T1
    Moments(6) = B * B2 * InvZ2 * T3
    Moments(7) = B * B2 * B2 * InvZ2 * T5
  ELSE
    IF( PRESENT(InvAB_Option) )THEN
      H2 = Width * InvAB_Option
    ELSE
      H2 = Width / ( A * B )
    END IF
    IF( Z > 0.0_DP )THEN
      Root    = SQRT(Z)
      InvRoot = 1.0_DP / Root
      InvZ    = InvRoot * InvRoot
      Moments(1) = ATAN( (Root * Width) / (Z + A * B) ) * InvRoot
    ELSE
      Root    = SQRT(-Z)
      InvRoot = 1.0_DP / Root
      InvZ    = -( InvRoot * InvRoot )
      ! log(1+x) with the rounding of 1+x compensated for small x.
      Argument = 2.0_DP * Root * Width / ( (A - Root) * (B + Root) )
      Y = 1.0_DP + Argument
      IF( Y == 1.0_DP )THEN
        Moments(1) = 0.5_DP * Argument * InvRoot
      ELSE
        Moments(1) = 0.5_DP * LOG(Y) * ( Argument / (Y - 1.0_DP) ) * InvRoot
      END IF
    END IF
    Moments(2) = Width - Z * Moments(1)
    IF( NeedM3 ) Moments(3) = Width * ( A2 + A * B + B2 ) * Inv3 - Z * Moments(2)
    Moments(4) = ( H2 - Moments(1) ) * InvZ
    Moments(5) = 0.5_DP * ( Moments(1) + Width * (Z - A * B) / (DA * DB) ) * InvZ
    Moments(6) = Moments(1) - Z * Moments(5)
    Moments(7) = Moments(2) - Z * Moments(6)
  END IF
END SUBROUTINE Calc_PseudoscalarMoments


SUBROUTINE Ebounds( E2, Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, xq0_min, xq0_max )

  ! Allowed q0 = Enu - E3 range for captures at fixed E2 (Guo Eq. C1),
  ! evaluated in closed form by Q0_Window_Envelope (s3 = -1).
  ! On an empty window a zero-width interval is returned (the E3
  ! integration in Integral_2D then skips this E2 node).

  REAL(DP), INTENT(IN)  :: E2   ! on-shell: E2 = SQRT(P2**2+Mass2**2)+U2 (set by caller)
  REAL(DP), INTENT(IN)  :: Enu, T, P2, Mass2, Mass3, Mass4, U2, U4
  REAL(DP), INTENT(OUT) :: xq0_min, xq0_max
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  LOGICAL  :: found

  ! Captures: q0 <= Enu - Mass3 always, so that is the (never-active) cap
  CALL Q0_Window_Envelope( -1.0d0, Enu, P2, Mass3, Mass4, U4-E2, Enu-Mass3, &
                           xq0_min, xq0_max, found )
  IF( .NOT. found ) THEN
    xq0_min = Enu - Mass3   ! zero-width window: E3 collapses to Mass3
    xq0_max = xq0_min
  END IF

END SUBROUTINE Ebounds

SUBROUTINE Range_pn( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, p2min, p2max )

  REAL(DP), INTENT(IN)  :: Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2
  REAL(DP), INTENT(OUT) :: p2min, p2max
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: tmp,mpt,Epr,Esq,Equ,p2a,p2b,p20,F0,Finf,Fmax,Fmin

  ! Thermal cutoff mu-U+Tfac*T, but at least TfacMin*T above the rest
  ! mass: mu-U+Tfac*T alone drops below Mass2 in dilute matter (SQRT of a
  ! negative number). Unchanged wherever mu-U >= Mass2-(Tfac-TfacMin)*T.
  p2min = 0.0d0
  p2max = SQRT( MAX(Mu2 - U2 + Tfac*T, Mass2 + TfacMin*T)**2 - Mass2**2 )

  mpt = Mass4 + Mass3
  F0 = SQRT(Enu**2 + mpt**2) + U4 - Mass2 - U2
  Finf = -Enu + U4 - U2
  IF(mpt < Mass2) THEN
    tmp = (1.d0+mpt/Mass2)/(1.d0-mpt**2/Mass2**2)*Enu
    Fmin = SQRT( (tmp-Enu)**2+mpt**2 )+U4-SQRT(tmp**2+Mass2**2)-U2
    Fmax = max( F0, Finf )
  ELSE
    Fmin = Finf
    Fmax = F0
  END IF

  IF( Fmax <= Enu) THEN
    CALL Threshold_Cut( p2min, Mass2, Tfac*T, p2max )
    RETURN
  END IF
  IF( Fmin >= Enu) THEN
    p2max = -1000.0d0
    RETURN
  END IF

  Epr = Enu - U4 + U2
  Esq = Enu**2 + mpt**2 - Mass2**2 - Epr**2
  Equ = Esq**2 + 4.d0*Mass2**2*( Enu**2-Epr**2 )
  IF(Equ>0.0d0 .and. Enu**2 .ne. Epr**2) THEN
    p2a = ( Enu*Esq - ABS(Epr)*SQRT(Equ) )*0.5d0/(Enu**2-Epr**2)
    p2b = ( Enu*Esq + ABS(Epr)*SQRT(Equ) )*0.5d0/(Enu**2-Epr**2)
    IF(Epr<0.d0 .and. p2b>0.d0) THEN
      p2min=p2b
    ELSE IF(Epr>=0.d0 .and. p2a>0.d0) THEN
      p2min=p2a
    END IF

  ELSE IF(Enu**2 .eq. Epr**2 .AND. Esq /= 0.0d0) THEN
    p20 = -(4.0d0*Epr**2*Mass2**2-Esq**2)/(4.0d0*Esq*Enu)
    IF(p20>0.d0) p2min=p20
  END IF

  CALL Threshold_Cut( p2min, Mass2, Tfac*T, p2max )

END SUBROUTINE Range_pn

!=======================================================================
!  Threshold_Cut: make the thermal cutoff relative to the kinematic
!  threshold. pmax is raised (never lowered) so that the integration
!  covers at least dE above the threshold energy SQRT(pmin**2+Mass**2).
!  The mu-relative cutoff alone truncates rates whose threshold lies far
!  above mu (e.g. muonic inverse decay / decay), where the whole
!  integrand sits above mu - U + Tfac*T.
!=======================================================================
SUBROUTINE Threshold_Cut( pmin, Mass, dE, pmax )

  REAL(DP), INTENT(IN)    :: pmin, Mass, dE
  REAL(DP), INTENT(INOUT) :: pmax
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: Ecut

  Ecut = SQRT( pmin**2 + Mass**2 ) + dE
  pmax = MAX( pmax, SQRT( Ecut**2 - Mass**2 ) )

END SUBROUTINE Threshold_Cut

SUBROUTINE Ebounds_D( E2, Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, Mu3, p4max, ReactionIndex, xq0_min, xq0_max )

  REAL(DP), INTENT(IN)  :: E2   ! on-shell: E2 = SQRT(P2**2+Mass2**2)+U2 (set by caller)
  REAL(DP), INTENT(IN)  :: Enu, T, P2, Mass2, Mass3, Mass4, U2, U4, Mu3, p4max
  INTEGER,  INTENT(IN)  :: ReactionIndex
  REAL(DP), INTENT(OUT) :: xq0_min, xq0_max
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  ! Allowed q0 = Enu + E3 range for inverse decay / decay at fixed E2
  ! (Guo Eq. C16), evaluated in closed form by Q0_Window_Envelope (s3 = +1).
  ! If the window never closes as |q| -> infinity (the paper's "no upper
  ! bound" case), q0 is capped thermally via q0_cap. On an empty window a
  ! zero-width interval is returned.

  REAL(DP) :: q0_cap
  LOGICAL  :: found

  ! Thermal cap on q0 for the open-window case:
  !  reaction 3: q0 = Enu + E3, absorbed lepton cut off by its occupation.
  !              Measured from MAX(Mu3, Mass3): with Mu3 < Mass3 (e.g. no
  !              muons) a cap from Mu3 or 0 can fall below E3 = Mass3 and
  !              truncate the window (breaks detailed balance with reaction 4).
  !  reaction 4: q0 = E4 - E2, emitting nucleon capped consistently with p4max
  IF( ReactionIndex == 3 ) THEN
    q0_cap = Enu + MAX(Mu3, Mass3) + Q0_FALLBACK_TFAC*T
  ELSE
    q0_cap = SQRT(p4max**2 + Mass4**2) + U4 - E2
  END IF

  CALL Q0_Window_Envelope( +1.0d0, Enu, P2, Mass3, Mass4, U4-E2, q0_cap, &
                           xq0_min, xq0_max, found )
  IF( .NOT. found ) THEN
    xq0_min = Enu + Mass3   ! zero-width window: E3 collapses to Mass3
    xq0_max = xq0_min
  END IF

END SUBROUTINE Ebounds_D

!=======================================================================
!  Q0_Window_Envelope: allowed q0 range over momentum transfer |q|,
!  computed in closed form.
!
!  With y = E4 = q0 - U4mE2 and W = Enu - U4mE2 (so E3 = s3*(y - W);
!  s3 = -1: capture, q0 = Enu - E3;  s3 = +1: decay, q0 = Enu + E3),
!  the lepton and nucleon constraints at fixed |q| read
!    p3 in [ |Enu - q|, Enu + q ]   and   p4 in [ |P2 - q|, P2 + q ].
!  At fixed y both p3 and p4 are fixed, and some |q| satisfies both iff
!  the lengths (Enu, P2, p3, p4) close a quadrilateral, i.e.
!    p3 + p4 >= |Enu - P2|   and   |p3 - p4| <= Enu + P2.
!  The allowed y set is therefore closed and its extrema can only sit at
!    E4 = Mass4,  E3 = Mass3,  or a collinear boundary |p3 +/- p4| = P,
!  P in { |Enu - P2|, Enu + P2 }. Each collinear boundary is a two-body
!  configuration with E4 - s3*E3 = W and invariant s = W**2 - P**2,
!  solved exactly. Any real collinear root with E3 > 0 is a genuine
!  allowed configuration (|p3 +/- p4| = D or S implies the quadrilateral
!  condition, and y**2 >= Mass4**2 follows from the quadratic), so the
!  roots only need the sign test on E3 (squaring admits E3 < 0); allowed
!  non-boundary roots lie inside the hull and do not move the extrema.
!  The full momentum test is needed only for the at-rest candidates: on a
!  collinear root next to p4 = 0 or p3 = 0 it would amplify the round-off
!  in y through SQRT(y**2 - Mass**2) and reject the true bound.
!  For decays the window stays open as y -> infinity
!  (p3 - p4 -> -W) iff |W| < Enu + P2; q0 is then capped by the
!  caller-supplied thermal cap q0_cap.
!=======================================================================
SUBROUTINE Q0_Window_Envelope( s3, Enu, P2, Mass3, Mass4, U4mE2, q0_cap, &
                               xq0_min, xq0_max, found )

  REAL(DP), INTENT(IN)  :: s3, Enu, P2, Mass3, Mass4, U4mE2, q0_cap
  REAL(DP), INTENT(OUT) :: xq0_min, xq0_max
  LOGICAL , INTENT(OUT) :: found
  REAL(DP) :: MomentumDifference, MomentumSum, StableInvariant(2)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: W, D, S, tol, y(2)
  INTEGER  :: iP, ir, nRoot

  ! Same invariants (Enu-shift)^2-(Enu-/+P2)^2, with the common
  ! Enu cancelled BEFORE rounding the two large energy/momentum terms.
  ! This is a numerical evaluation repair, not a new kinematic window.
  MomentumDifference=P2-U4mE2
  MomentumSum=-P2-U4mE2
  StableInvariant(1)=MomentumDifference*(2.0_DP*Enu+MomentumSum)
  StableInvariant(2)=MomentumSum*(2.0_DP*Enu+MomentumDifference)
  W   = Enu - U4mE2
  D   = ABS( Enu - P2 )
  S   = Enu + P2
  tol = 1.0d-12*( ABS(W) + S + Mass3 + Mass4 + 1.0d0 )

  found   = .FALSE.
  xq0_min =  HUGE(1.0d0)
  xq0_max = -HUGE(1.0d0)

  ! Candidates for the extrema of y: a particle at rest (full test) ...
  IF( Allowed( Mass4 ) )          CALL Accept( Mass4 )
  IF( Allowed( W + s3*Mass3 ) )   CALL Accept( W + s3*Mass3 )

  ! ... or the collinear configurations (both roots, cancellation-free)
  DO iP = 1, 2
    CALL Collinear_Roots(W,MERGE(D,S,iP==1),Mass3,Mass4,nRoot,y,Invariant_Option=StableInvariant(iP))
    DO ir = 1, nRoot
      CALL AcceptRoot( y(ir) )
    END DO
  END DO

  IF( .NOT. found ) RETURN

  xq0_min = xq0_min + U4mE2
  xq0_max = xq0_max + U4mE2

  ! Window open as q0 -> infinity (decay only) -> apply thermal cap
  IF( s3 > 0.0d0 .AND. ABS(W) < S ) xq0_max = q0_cap
  xq0_max = MIN( xq0_max, q0_cap )
  IF( xq0_max < xq0_min ) xq0_max = xq0_min   ! cap below window: zero width

CONTAINS

  SUBROUTINE Accept( y )
    REAL(DP), INTENT(IN) :: y
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    found   = .TRUE.
    xq0_min = MIN( xq0_min, y )
    xq0_max = MAX( xq0_max, y )
  END SUBROUTINE Accept

  SUBROUTINE AcceptRoot( y )
    ! collinear root: genuine iff E4 > 0 and E3 = s3*(y - W) > 0
    REAL(DP), INTENT(IN) :: y
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    IF( y > 0.0d0 .AND. s3*( y - W ) > 0.0d0 ) CALL Accept( y )
  END SUBROUTINE AcceptRoot

  LOGICAL FUNCTION Allowed( y )
    REAL(DP), INTENT(IN) :: y
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP) :: E3, p3, p4
    E3 = s3*( y - W )
    Allowed = ( E3 >= Mass3 - tol .AND. y >= Mass4 - tol )
    IF( .NOT. Allowed ) RETURN
    p3 = SQRT( MAX( E3**2 - Mass3**2, 0.0d0 ) )
    p4 = SQRT( MAX( y**2  - Mass4**2, 0.0d0 ) )
    Allowed = ( p3 + p4 >= D - tol .AND. ABS(p3 - p4) <= S + tol )
  END FUNCTION Allowed

END SUBROUTINE Q0_Window_Envelope

!=======================================================================
!  Collinear_Roots: two-body configurations with E4 - s3*E3 = W and
!  |p3 +/- p4| = P (invariant s = W**2 - P**2), returned as y = E4 - U4.
!  Both roots of the quadratic, cancellation-free. sInv and the Kallen
!  function lam are factored so that lam = 0 exactly at the two-body
!  threshold (no spurious lam < 0 from round-off). Squaring admits
!  E3 < 0: callers apply their own sign test.
!=======================================================================
SUBROUTINE Collinear_Roots( W, P, Mass3, Mass4, nRoot, y &
                          , Invariant_Option &
                          )

  REAL(DP), INTENT(IN)  :: W, P, Mass3, Mass4
  INTEGER , INTENT(OUT) :: nRoot
  REAL(DP), INTENT(OUT) :: y(2)
  REAL(DP),INTENT(in),OPTIONAL::Invariant_Option
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: sInv, a, lam, t, K

  nRoot = 0
  y     = 0.0d0
  sInv = ( W - P )*( W + P )
  IF(PRESENT(Invariant_Option))sInv=Invariant_Option
  a    = sInv + Mass4**2 - Mass3**2
  lam  = ( sInv - (Mass4 + Mass3)**2 )*( sInv - (Mass4 - Mass3)**2 )
  IF( lam < 0.0d0 ) RETURN
  t = W*a + SIGN( P*SQRT(lam), W*a )
  K = 0.25d0*( a**2 + 4.0d0*(P*Mass4)**2 )
  IF( sInv /= 0.0d0 ) THEN
    nRoot = nRoot + 1
    y(nRoot) = 0.5d0*t/sInv
  END IF
  IF( t /= 0.0d0 ) THEN
    nRoot = nRoot + 1
    y(nRoot) = 2.0d0*K/t
  END IF

END SUBROUTINE Collinear_Roots

SUBROUTINE Range_pn_D( Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu4, ReactionIndex, p2min, p2max, p4max )

  REAL(DP), INTENT(IN)  :: Enu, T, Mass2, Mass3, Mass4, U2, U4, Mu2, Mu4
  INTEGER , INTENT(IN)  :: ReactionIndex
  REAL(DP), INTENT(OUT) :: p2min, p2max, p4max
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  REAL(DP) :: tmp,mpt,Epr,Esq,Equ,p2a,p2b,p20
  REAL(DP) :: F0, Fmax, E4cut

  p2min = 0.0d0
  ! Thermal cutoffs as in Range_pn
  p4max = SQRT( MAX(Mu4 - U4 + Tfac*T, Mass4 + TfacMin*T)**2 - Mass4**2 )
  SELECT CASE(ReactionIndex)
  CASE (3)
    p2max = SQRT( MAX(Mu2 - U2 + Tfac*T, Mass2 + TfacMin*T)**2 - Mass2**2 )
  CASE (4)
    ! MAX(...,0): with FMA contraction x**2 - Mass2**2 can round to -eps
    ! when x = Mass2, and the SQRT would return NaN.
    p2min = SQRT( MAX( (max(Mass2,Mu2-Tfac*T-U2))**2 - Mass2**2, 0.0d0 ) )
    p2max = SQRT( MAX( (SQRT(p4max**2+Mass4**2)+U4-U2)**2-Mass2**2, 0.0d0 ) )
  CASE DEFAULT
    ! Invalid input: no I/O or STOP in device-callable code; empty range
    p2min = 0.0d0
    p2max = -1000.0d0
    RETURN
  END SELECT

  mpt = Mass4 - Mass3
  IF( mpt > Mass2) THEN
    tmp = Mass2/(mpt-Mass2)*Enu
  ELSE
    ! F increases with p2 here: test the p2 -> infinity limit, since the
    ! thermal p2max is extended past the threshold below
    tmp = MAX( p2max, 1.0d6 )
  END IF
  Fmax = SQRT( (tmp+Enu)**2+mpt**2 )+U4-SQRT(tmp**2+Mass2**2)-U2

  IF(Enu>=Fmax) THEN
    p2max = -1000.0d0
    RETURN
  END IF

  F0 = SQRT(Enu**2 + mpt**2)+U4-Mass2-U2
  IF( .NOT. ( F0 >= Enu .and. U4 >= U2 ) ) THEN
    Epr = Enu - U4 + U2
    Esq = Enu**2 + mpt**2 - Mass2**2 - Epr**2
    Equ = Esq**2 + 4.d0*( (Mass2*Enu)**2 - (Epr*Mass2)**2 )
    IF(Equ>0.0d0.and. Enu**2 .ne. Epr**2) THEN
      p2a = -( Enu*Esq - ABS(Epr)*SQRT(Equ) )*0.5d0/(Enu**2-Epr**2)
      p2b = -( Enu*Esq + ABS(Epr)*SQRT(Equ) )*0.5d0/(Enu**2-Epr**2)
      IF(Epr<0.d0 .and. p2b>0.d0) THEN
        p2min=p2b
      ELSE IF(Epr>=0.0d0 .and. p2a>0.d0) THEN
        p2min=p2a
      END IF

    ELSE IF(Enu**2 .eq. Epr**2 .AND. Esq /= 0.0d0) THEN
      p20 = (4.0d0*Epr**2*Mass2**2-Esq**2)/(4.0d0*Esq*Enu)
      IF(p20>0.d0) p2min=p20
    END IF
  END IF

  ! Thermal cutoff relative to the kinematic threshold (see Threshold_Cut).
  ! Reaction 4: E4 >= E2(p2min) + Enu + Mass3; cut on E4, and on E2 <= E4.
  IF( ReactionIndex == 3 ) THEN
    CALL Threshold_Cut( p2min, Mass2, Tfac*T, p2max )
  ELSE
    E4cut = SQRT( p2min**2 + Mass2**2 ) + U2 + Enu + Mass3 + Tfac*T
    IF( E4cut - U4 > SQRT( p4max**2 + Mass4**2 ) ) THEN
      p4max = SQRT( (E4cut - U4)**2 - Mass4**2 )
      p2max = MAX( p2max, SQRT( (E4cut - U2)**2 - Mass2**2 ) )
    END IF
  END IF

END SUBROUTINE Range_pn_D

!=======================================================================
!
!     NUMERICAL RECIPES: Gauss-Legendre integration
!
!=======================================================================
SUBROUTINE gauleg(x1, x2, x, w, n)

  INTEGER, INTENT(IN) :: n
  REAL(DP), INTENT(IN) :: x1, x2
  REAL(DP), INTENT(OUT), dimension(n) :: x, w
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
  !-----------------------------------------------------------------------
  !
  !	input:
  !	x1   lower integration boundary
  !	x2   upper integration boundary
  !	n    discretization
  !
  !	output:
  !	x   position of integrand evaluation
  !	w   weight
  !
  !-----------------------------------------------------------------------
  INTEGER :: i,j,m
  REAL(DP), PARAMETER :: eps=3.d-14
  REAL(DP) :: p1,p2,p3,pp,xl,xm,z,z1

  m = (n+1)/2
  xm = 0.5d0*(x2 + x1)
  xl = 0.5d0*(x2 - x1)

  DO i=1,m
    z = COS(pi*(i - 0.25d0)/(n + 0.5d0))
    DO
      p1 = 1.d0
      p2 = 0.d0
      DO j=1,n
        p3 = p2
        p2 = p1
        p1 = ((2.d0*j - 1.d0)*z*p2 - (j - 1.d0)*p3)/j
      END DO
      pp = n * (z * p1 - p2) / (z*z - 1.d0)
      z1 = z
      z = z1 - p1/pp
      IF (ABS(z - z1) <= eps) EXIT
    END DO
    x(i)        = xm - xl*z
    x(n + 1 - i)= xm + xl*z
    w(i)        = 2.d0 * xl / ((1.d0 - z*z) * pp * pp)
    w(n + 1 - i)= w(i)
  END DO

END SUBROUTINE gauleg

PURE ELEMENTAL FUNCTION FD_InvT( E, mu, InvT ) RESULT( f )
  ! Fermi-Dirac distribution using caller-precomputed reciprocal temperature InvT = 1/T.
  ! For |x| >= 38, exp(-|x|) < 3.2e-17 < eps_mach/2 so 1/(1 + exp(-|x|)) == 1 in IEEE DP;
  ! for x > 745, exp(-x) underflows to 0.0_DP in IEEE DP.
  REAL(DP), INTENT(IN) :: E, mu, InvT
  REAL(DP) :: f, x, z
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  x = ( E - mu ) * InvT
  IF( x <= -38.0_DP )THEN
    f = 1.0_DP
  ELSE IF( x > 745.0_DP )THEN
    f = 0.0_DP
  ELSE IF( x >= 38.0_DP )THEN
    f = EXP( -x )
  ELSE
    z = EXP( -ABS(x) )
    f = MERGE( z, 1.0_DP, x >= 0.0_DP ) / ( 1.0_DP + z )
  END IF
END FUNCTION FD_InvT

PURE ELEMENTAL FUNCTION FD(E, mu, T)
  REAL(DP), INTENT(IN) :: E, mu, T
  REAL(DP) :: FD, x, z
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  IF( T <= 0.0d0 )THEN
    FD = MERGE( 1.0d0, 0.0d0, E < mu )
    RETURN
  END IF

  x = ( E - mu ) / T
  z = EXP( -ABS(x) )
  FD = MERGE( z, 1.0d0, x >= 0.0d0 ) * ( 1.0d0 / ( 1.0d0 + z ) )
END FUNCTION

PURE ELEMENTAL SUBROUTINE FDPair(E, mu, T, f, vacancy)
  REAL(DP), INTENT(IN)  :: E, mu, T
  REAL(DP), INTENT(OUT) :: f, vacancy
  REAL(DP) :: x, z, inverse
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

  IF( T <= 0.0d0 )THEN
    f = MERGE( 1.0d0, 0.0d0, E < mu )
    vacancy = 1.0d0-f
    RETURN
  END IF
  x = ( E-mu ) / T
  z = EXP( -ABS(x) )
  inverse = 1.0d0 / ( 1.0d0+z )
  f       = MERGE( z, 1.0d0, x >= 0.0d0 ) * inverse
  vacancy = MERGE( 1.0d0, z, x >= 0.0d0 ) * inverse
END SUBROUTINE FDPair


END MODULE wlSemiLeptonicPhysicsModule2D
