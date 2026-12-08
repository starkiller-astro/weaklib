MODULE wlEOSComponentsThermodynamicsModule

  USE wlKindModule, ONLY: dp
  USE wlEosConstantsModule, ONLY: asol, kmev, ergmev, rmu
  USE wlLeptonEOSTableModule, ONLY: HelmTableType
  USE wlLeptonPhotonGasEOS, ONLY: EvaluateLeptonGasPES
  USE wlInterpolationUtilitiesModule, ONLY: &
    GetIndexAndDelta_Log, GetIndexAndDelta_Lin, &
    LinearInterp3D_3DArray_Point, LinearInterpDeriv_Array_Point


  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputeTotalEPS_CS


CONTAINS


  ! Combined EOS on the baryon grid: E [erg/g], P [dyn/cm^2], S [k_B/baryon],
  ! Gamma [dimensionless], Cs [cm/s]. D/T derivatives keep Ye and Ym fixed.
  SUBROUTINE ComputeTotalEPS_CS &
    ( D, T, Ye, Ym, Ds, Ts, Yps, Es, Ps, Ss, OS_E, OS_P, OS_S, &
      HelmTableElectrons, HelmTableMuons, E, P, S, &
      Gamma_Option, Cs_Option, dPdD_Option, dPdT_Option, &
      dEdD_Option, dEdT_Option )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(dp), INTENT(in) :: D, T, Ye, Ym, Ds(:), Ts(:), Yps(:)
    REAL(dp), INTENT(in) :: Es(:,:,:), Ps(:,:,:), Ss(:,:,:), OS_E, OS_P, OS_S
    TYPE(HelmTableType), INTENT(in) :: HelmTableElectrons, HelmTableMuons
    REAL(dp), INTENT(out) :: E, P, S
    REAL(dp), INTENT(out), OPTIONAL :: Gamma_Option, Cs_Option
    REAL(dp), INTENT(out), OPTIONAL :: dPdD_Option, dPdT_Option
    REAL(dp), INTENT(out), OPTIONAL :: dEdD_Option, dEdT_Option

    REAL(dp) :: Yp, YeNodes(2), YmNodes(2), dD, dT, dYp, aD, aT, aYp
    REAL(dp) :: D_node, T_node, prad, erad, srad
    REAL(dp) :: P_el, E_el, S_el, P_mu, E_mu, S_mu, P_lp, E_lp, S_lp
    REAL(dp) :: LeptonEPS(2,2,2,3)
    REAL(dp) :: dPdD, dPdT, dEdD, dEdT, AdiabaticIndex
    INTEGER :: iD, iT, iYp, iPlane, iD_l, iY_l
    LOGICAL :: NeedDerivatives, ZeroMuon

    Yp = Ye+Ym
    CALL GetIndexAndDelta_Log( D, Ds, iD, dD )
    CALL GetIndexAndDelta_Log( T, Ts, iT, dT )
    CALL GetIndexAndDelta_Lin( Yp, Yps, iYp, dYp )

    YeNodes = Yps(iYp:iYp+1)*(Ye/Yp)
    YmNodes = Yps(iYp:iYp+1)*(Ym/Yp)
    ZeroMuon = ( Ym == 0.0_dp )

    ! E and S are stored as logarithms of shifted baryon quantities;
    ! pressure is stored linearly. Form Log10(Total) directly in LeptonEPS.
    ! Photon gas is independent of (Ye, Ym) and zero-Ym muon gas is independent
    ! of iY_l; hoist both out of the iY_l loop while keeping exact addition order.
    DO iPlane = 1, 2
      T_node = Ts(iT+iPlane-1)
      prad   = asol / 3.0_dp * T_node * T_node * T_node * T_node
      DO iD_l = 1, 2
        D_node = Ds(iD+iD_l-1)
        erad   = 3.0_dp * prad / D_node
        srad   = ( prad / D_node + erad ) / T_node / ( kmev * ergmev / rmu )
        IF( ZeroMuon )THEN
          CALL EvaluateLeptonGasPES( HelmTableMuons, T_node, D_node, 0.0_dp, P_mu, E_mu, S_mu )
        END IF
        DO iY_l = 1, 2
          CALL EvaluateLeptonGasPES( HelmTableElectrons, T_node, D_node, YeNodes(iY_l), P_el, E_el, S_el )
          IF( .NOT. ZeroMuon )THEN
            CALL EvaluateLeptonGasPES( HelmTableMuons, T_node, D_node, YmNodes(iY_l), P_mu, E_mu, S_mu )
          END IF
          P_lp = ( prad + P_el ) + P_mu
          E_lp = ( erad + E_el ) + E_mu
          S_lp = ( srad + S_el ) + S_mu
          LeptonEPS(iD_l, iPlane, iY_l, 1) = LOG10( 10.0_dp**Es(iD+iD_l-1, iT+iPlane-1, iYp+iY_l-1) + E_lp )
          LeptonEPS(iD_l, iPlane, iY_l, 2) = LOG10( Ps(iD+iD_l-1, iT+iPlane-1, iYp+iY_l-1) + P_lp )
          LeptonEPS(iD_l, iPlane, iY_l, 3) = LOG10( 10.0_dp**Ss(iD+iD_l-1, iT+iPlane-1, iYp+iY_l-1) + S_lp )
        END DO
      END DO
    END DO

    NeedDerivatives = PRESENT(Gamma_Option) .OR. PRESENT(Cs_Option) &
      .OR. PRESENT(dPdD_Option) .OR. PRESENT(dPdT_Option) &
      .OR. PRESENT(dEdD_Option) .OR. PRESENT(dEdT_Option)

    IF( NeedDerivatives )THEN
      aD = 1.0_dp/(D*LOG10(Ds(iD+1)/Ds(iD)))
      aT = 1.0_dp/(T*LOG10(Ts(iT+1)/Ts(iT)))
      aYp = LOG(10.0_dp)/(Yps(iYp+1)-Yps(iYp))
      CALL LinearInterpDeriv_Array_Point &
             ( 1, 1, 1, dD, dT, dYp, aD, aT, aYp, OS_P, LeptonEPS(:,:,:,2), P, dPdD, dPdT )
      CALL LinearInterpDeriv_Array_Point &
             ( 1, 1, 1, dD, dT, dYp, aD, aT, aYp, OS_E, LeptonEPS(:,:,:,1), E, dEdD, dEdT )
      IF( PRESENT(dPdD_Option) ) dPdD_Option = dPdD
      IF( PRESENT(dPdT_Option) ) dPdT_Option = dPdT
      IF( PRESENT(dEdD_Option) ) dEdD_Option = dEdD
      IF( PRESENT(dEdT_Option) ) dEdT_Option = dEdT
      IF( PRESENT(Gamma_Option) .OR. PRESENT(Cs_Option) )THEN
        AdiabaticIndex = (D*dPdD+T*dPdT**2.0_dp/(D*dEdT))/P
        IF( PRESENT(Gamma_Option) ) Gamma_Option = AdiabaticIndex
        IF( PRESENT(Cs_Option) ) Cs_Option = SQRT(AdiabaticIndex*P/D)
      END IF
    ELSE
      CALL LinearInterp3D_3DArray_Point &
             ( 1, 1, 1, dD, dT, dYp, OS_E, LeptonEPS(:,:,:,1), E )
      CALL LinearInterp3D_3DArray_Point &
             ( 1, 1, 1, dD, dT, dYp, OS_P, LeptonEPS(:,:,:,2), P )
    END IF
    CALL LinearInterp3D_3DArray_Point &
           ( 1, 1, 1, dD, dT, dYp, OS_S, LeptonEPS(:,:,:,3), S )

  END SUBROUTINE ComputeTotalEPS_CS

END MODULE wlEOSComponentsThermodynamicsModule
