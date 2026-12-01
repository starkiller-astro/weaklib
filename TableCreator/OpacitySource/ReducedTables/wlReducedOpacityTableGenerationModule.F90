MODULE wlReducedOpacityTableGenerationModule
  USE wlKindModule, ONLY: DP
  USE wlEOSConstantsModule, ONLY: pi,Gw_MeV,Vud,hbarc,me,mmu
  USE wlLeptonicOpacityTableModule, ONLY: MinimumLeptonEnergy
  USE wlSemiLeptonicPhysicsModule2D, ONLY: AmpCoeffsType,Calc_AmpCoeffs,Calc_Ampsq, &
    Range_pn,Range_pn_D,Ebounds,Ebounds_D,gauleg,opacity_unit_factor
  USE wlGeneralLeptonScatteringModule, ONLY: SelectLambdaFromProcessIndex,A1_f,B1_f,C1_f,C3_f
  USE wlFukushimaFermiDiracIntegralsModule, ONLY: F0z_Fukushima,F1z_Fukushima,F2z_Fukushima
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: CreateEmAbFugacityCoefficients,CreateLeptonTablePoint,CreateNeutralLeptonTablePoint
CONTAINS
  REAL(DP) FUNCTION LogOccupation(E,Mu,T)
    REAL(DP), INTENT(IN) :: E,Mu,T
    REAL(DP) :: Z
    Z=(E-Mu)/T
    LogOccupation=-MAX(Z,0.0_DP)-LOG(1.0_DP+EXP(-ABS(Z)))
  END FUNCTION LogOccupation

  REAL(DP) FUNCTION LogAdd(A,B)
    REAL(DP), INTENT(IN) :: A,B
    LogAdd=MAX(A,B)+LOG(1.0_DP+EXP(-ABS(A-B)))
  END FUNCTION LogAdd

  ! The producer uses the same physical amplitude and integration domain
  ! as the selected ENERGY implementation. Raising NQuad resolves those
  ! integrals offline; it does not add query-time quadrature.
  SUBROUTINE CreateEmAbFugacityCoefficients(Reaction,Corrections,E,T,Baryons,NQuad,NTerms,LogC,Status)
    INTEGER, INTENT(IN) :: Reaction,Corrections(3),NQuad,NTerms
    REAL(DP), INTENT(IN) :: E,T,Baryons(6)
    REAL(DP), INTENT(OUT) :: LogC(NTerms)
    INTEGER, INTENT(OUT) :: Status
    REAL(DP) :: Mu2,Mu4,M2,M4,U2,U4,Anti,Lo,Hi,P4Max,EMin,EMax,E2,E3,E4,P2
    REAL(DP) :: QLo,QHi,L,H,Amp,Term,Weight,X(NQuad),W(NQuad),Tail
    REAL(DP) :: Factor
    TYPE(AmpCoeffsType) :: Coefficients
    INTEGER :: I,J,K,Start
    LogC=-HUGE(1.0_DP);Status=1
    IF(MIN(E,T)<=0.0_DP .OR. NQuad<1 .OR. NTerms<1)RETURN
    Mu2=Baryons(1);Mu4=Baryons(2);M2=Baryons(3);M4=Baryons(4)
    U2=Baryons(5);U4=Baryons(6);Anti=1.0_DP
    IF(Reaction>=2)THEN
      Mu2=Baryons(2);Mu4=Baryons(1);M2=Baryons(4);M4=Baryons(3)
      U2=Baryons(6);U4=Baryons(5);Anti=-1.0_DP
    END IF
    CALL Calc_AmpCoeffs(M2,M4,U2,U4,Anti,Corrections,Coefficients)
    IF(Reaction<=2)THEN
      CALL Range_pn(E,T,M2,mmu,M4,U2,U4,Mu2,Lo,Hi)
    ELSE
      CALL Range_pn_D(E,T,M2,mmu,M4,U2,U4,Mu2,Mu4,Reaction,Lo,Hi,P4Max)
    END IF
    IF(Lo>Hi)THEN
      Status=0;RETURN
    END IF
    EMin=SQRT(Lo*Lo+M2*M2)+U2;EMax=SQRT(Hi*Hi+M2*M2)+U2
    CALL gauleg(0.0_DP,1.0_DP,X,W,NQuad)
    Start=0
    IF(Reaction==3)Start=1
    DO I=1,NQuad
      E2=EMin+X(I)*(EMax-EMin)
      P2=SQRT(MAX(0.0_DP,(E2-U2)**2-M2*M2))
      IF(Reaction<=2)THEN
        CALL Ebounds(E2,E,T,P2,M2,mmu,M4,U2,U4,QLo,QHi)
        L=E-QHi;H=E-QLo
      ELSE
        CALL Ebounds_D(E2,E,T,P2,M2,mmu,M4,U2,U4,mmu,P4Max,Reaction,QLo,QHi)
        L=QLo-E;H=QHi-E
      END IF
      IF(H<=L)CYCLE
      DO J=1,NQuad
        E3=L+X(J)*(H-L);E4=E+E2-E3
        IF(Reaction==3)E4=E+E2+E3
        CALL Calc_Ampsq(E,E2,MERGE(-E3,E3,Reaction==3),M2,mmu,M4,U2,U4, &
          Reaction,Corrections,Coefficients,Amp)
        IF(Amp<0.0_DP)THEN
          Status=2;RETURN
        END IF
        IF(Amp==0.0_DP)CYCLE
        Weight=W(I)*W(J)*(EMax-EMin)*(H-L)
        IF(Weight<=0.0_DP)CYCLE
        Term=LogOccupation(E2,Mu2,T)+LogOccupation(-E4,-Mu4,T)+LOG(Amp)+LOG(Weight)
        Tail=-(E3-mmu)/T
        DO K=1,NTerms
          LogC(K)=LogAdd(LogC(K),Term+REAL(K-1+Start,DP)*Tail)
        END DO
      END DO
    END DO
    Factor=(Gw_MeV*Vud)**2/(16.0_DP*pi**5*hbarc)*opacity_unit_factor/E**2
    IF(ALL(LogC==-HUGE(1.0_DP)))THEN
      Status=0;RETURN
    END IF
    IF(ANY(LogC==-HUGE(1.0_DP)))RETURN
    LogC=LogC+LOG(Factor);Status=0
  END SUBROUTINE CreateEmAbFugacityCoefficients

  SUBROUTINE SingleOccupationMoments(L,T,Eta,MagnitudeScale,Jet)
    REAL(DP), INTENT(IN) :: L,T,Eta,MagnitudeScale
    REAL(DP), INTENT(OUT) :: Jet(0:2,7)
    REAL(DP) :: Y,Z,F0,F1,F2,F,H,R,Q
    Y=L/T;Z=Eta-Y
    IF(Z<-20.0_DP)THEN
      R=EXP(Z);Q=EXP(Z-MagnitudeScale)
      F0=Q*(1.0_DP-R*(0.5_DP-R*(1.0_DP/3.0_DP-R/4.0_DP)))
      F1=Q*(1.0_DP-R*(0.25_DP-R*(1.0_DP/9.0_DP-R/16.0_DP)))
      F2=2.0_DP*Q*(1.0_DP-R*(0.125_DP-R*(1.0_DP/27.0_DP-R/64.0_DP)))
      F=Q/(1.0_DP+R);H=1.0_DP/(1.0_DP+R)
    ELSE
      Q=EXP(-MagnitudeScale)
      F0=Q*F0z_Fukushima(Z);F1=Q*F1z_Fukushima(Z);F2=Q*F2z_Fukushima(Z)
      R=EXP(-ABS(Z));H=MERGE(1.0_DP,R,Z<=0.0_DP)/(1.0_DP+R)
      F=Q*MERGE(R,1.0_DP,Z<=0.0_DP)/(1.0_DP+R)
    END IF
    Jet(0,1)=T*F0
    Jet(1,1)=T*T*(F1+Y*F0)
    Jet(2,1)=T**3*(F2+2.0_DP*Y*F1+Y*Y*F0)
    Jet(0,3)=T*F
    Jet(1,3)=T*T*(F0+Y*F)
    Jet(2,3)=T**3*(2.0_DP*F1+2.0_DP*Y*F0+Y*Y*F)
    Jet(:,2)=[Jet(0,1)+L*F,2.0_DP*Jet(1,1)+L*L*F,3.0_DP*Jet(2,1)+L**3*F]
    Jet(:,4)=[Jet(0,3)+L*F*H,2.0_DP*Jet(1,3)+L*L*F*H,3.0_DP*Jet(2,3)+L**3*F*H]
    Jet(0,5)=T*F*H
    Jet(1,5)=T*T*(F+Y*F*H)
    Jet(2,5)=T**3*(2.0_DP*F0+2.0_DP*Y*F+Y*Y*F*H)
    Jet(:,6)=[Jet(0,5)+L*F*H*(2.0_DP*H-1.0_DP), &
      2.0_DP*Jet(1,5)+L*L*F*H*(2.0_DP*H-1.0_DP), &
      3.0_DP*Jet(2,5)+L**3*F*H*(2.0_DP*H-1.0_DP)]
    Jet(:,7)=[T*F*H*(2.0_DP*H-1.0_DP), &
      T*T*(F*H+Y*F*H*(2.0_DP*H-1.0_DP)), &
      T**3*(2.0_DP*F+2.0_DP*Y*F*H+Y*Y*F*H*(2.0_DP*H-1.0_DP))]
  END SUBROUTINE SingleOccupationMoments

  SUBROUTINE FiniteOccupationMoments(L,H,T,Eta,MagnitudeScale,Jet)
    REAL(DP), INTENT(IN) :: L,H,T,Eta,MagnitudeScale
    REAL(DP), INTENT(OUT) :: Jet(0:2,7)
    REAL(DP) :: X(32),W(32),Cuts(12),V,Temp,E,F,Vac,Weight,Z,R
    REAL(DP) :: LowerJet(0:2,7),UpperJet(0:2,7)
    INTEGER :: N,I,J,K
    IF(H-L>0.1_DP*T)THEN
      CALL SingleOccupationMoments(L,T,Eta,MagnitudeScale,LowerJet)
      CALL SingleOccupationMoments(H,T,Eta,MagnitudeScale,UpperJet)
      Jet=LowerJet-UpperJet
      RETURN
    END IF
    Cuts(1)=L;Cuts(2)=H;N=2
    DO I=-3,3
      V=T*(Eta+REAL(6*I,DP))
      IF(V>L .AND. V<H)THEN
        N=N+1;Cuts(N)=V
      END IF
    END DO
    DO I=2,N
      Temp=Cuts(I);J=I-1
      DO WHILE(J>=1)
        IF(Cuts(J)<=Temp)EXIT
        Cuts(J+1)=Cuts(J);J=J-1
      END DO
      Cuts(J+1)=Temp
    END DO
    CALL gauleg(0.0_DP,1.0_DP,X,W,32);Jet=0.0_DP
    DO I=1,N-1
    DO J=1,32
      E=Cuts(I)+X(J)*(Cuts(I+1)-Cuts(I));Z=E/T-Eta
      R=EXP(-ABS(Z));Vac=MERGE(1.0_DP,R,Z>=0.0_DP)/(1.0_DP+R)
      F=EXP(-MAX(Z,0.0_DP)-LOG(1.0_DP+R)-MagnitudeScale)
      Weight=W(J)*(Cuts(I+1)-Cuts(I))*F
      DO K=0,2
        V=Weight*E**K
        Jet(K,1)=Jet(K,1)+V
        Jet(K,2)=Jet(K,2)+V*Vac*E/T
        Jet(K,3)=Jet(K,3)+V*Vac
        Jet(K,4)=Jet(K,4)+V*Vac*E/T*(2.0_DP*Vac-1.0_DP)
        Jet(K,5)=Jet(K,5)+V*Vac*(2.0_DP*Vac-1.0_DP)
        Jet(K,6)=Jet(K,6)+V*Vac*E/T*(1.0_DP-6.0_DP*Vac+6.0_DP*Vac*Vac)
        Jet(K,7)=Jet(K,7)+V*Vac*(1.0_DP-6.0_DP*Vac+6.0_DP*Vac*Vac)
      END DO
    END DO
    END DO
  END SUBROUTINE FiniteOccupationMoments

  ! Positive angular combinations Phi_0 +/- Phi_1/3. The four fields are
  ! log value, d/dlnT, d/deta, mixed derivative of that same log value.
  ! For NES/NMS the returned primitive is subsequently blocked by calling
  ! this routine at the two chemical arguments in the table producer.
  SUBROUTINE CenteredOccupationMoments(L,H,Finite,T,Eta,MagnitudeScale,Jet)
    REAL(DP), INTENT(IN) :: L,H,T,Eta,MagnitudeScale
    LOGICAL, INTENT(IN) :: Finite
    REAL(DP), INTENT(OUT) :: Jet(0:2,7)
    REAL(DP) :: G(0:2,7),Tail(0:2,7),Reflected(0:2,7),D,A,X(32),W(32),E,Z,R,Vac,F,V
    INTEGER :: I,K
    IF(.NOT.Finite)THEN
      CALL SingleOccupationMoments(0.0_DP,T,Eta-L/T,MagnitudeScale,G)
    ELSE
      D=H-L
      IF(D<=0.0_DP)THEN
        Jet=0.0_DP;RETURN
      END IF
      IF(D<T)THEN
        CALL gauleg(0.0_DP,D,X,W,32);Jet=0.0_DP
        DO I=1,32
          E=L+X(I);Z=E/T-Eta;R=EXP(-ABS(Z))
          Vac=MERGE(1.0_DP,R,Z>=0.0_DP)/(1.0_DP+R)
          F=EXP(-MAX(Z,0.0_DP)-LOG(1.0_DP+R)-MagnitudeScale)
          DO K=0,2
            V=W(I)*X(I)**K*F
            Jet(K,:)=Jet(K,:)+V*[1.0_DP,Vac*E/T,Vac,Vac*E/T*(2.0_DP*Vac-1.0_DP), &
              Vac*(2.0_DP*Vac-1.0_DP),Vac*E/T*(1.0_DP-6.0_DP*Vac+6.0_DP*Vac*Vac), &
              Vac*(1.0_DP-6.0_DP*Vac+6.0_DP*Vac*Vac)]
          END DO
        END DO
        RETURN
      END IF
      A=Eta-L/T
      IF(A>D/(2.0_DP*T))THEN
        CALL SingleOccupationMoments(0.0_DP,T,H/T-Eta,0.0_DP,G)
        CALL SingleOccupationMoments(D,T,H/T-Eta,0.0_DP,Tail)
        G=G-Tail
        Reflected(0,:)=G(0,:)
        Reflected(1,:)=D*G(0,:)-G(1,:)
        Reflected(2,:)=D*D*G(0,:)-2.0_DP*D*G(1,:)+G(2,:)
        Jet(:,1)=[D,D*D/2.0_DP,D**3/3.0_DP]-Reflected(:,1)
        Jet(:,2)=-Reflected(:,2)+(H/T)*Reflected(:,3)
        Jet(:,3)=Reflected(:,3)
        Jet(:,4)=Reflected(:,4)-(H/T)*Reflected(:,5)
        Jet(:,5)=-Reflected(:,5)
        Jet(:,6)=-Reflected(:,6)+(H/T)*Reflected(:,7)
        Jet(:,7)=Reflected(:,7)
        RETURN
      END IF
      CALL SingleOccupationMoments(0.0_DP,T,A,MagnitudeScale,G)
      CALL SingleOccupationMoments(D,T,A,MagnitudeScale,Tail)
      G=G-Tail
    END IF
    Jet=G
    Jet(:,2)=G(:,2)+(L/T)*G(:,3)
    Jet(:,4)=G(:,4)+(L/T)*G(:,5)
    Jet(:,6)=G(:,6)+(L/T)*G(:,7)
  END SUBROUTINE CenteredOccupationMoments

  SUBROUTINE CenteredTrace(E1,E3,Delta,M2,M4,Lambda,IMD,Lower,PC)
    REAL(DP), INTENT(IN) :: E1,E3,Delta,M2,M4,Lambda(3),Lower
    LOGICAL, INTENT(IN) :: IMD
    REAL(DP), INTENT(OUT) :: PC(0:2)
    INTEGER, PARAMETER :: QP=SELECTED_REAL_KIND(30,4000)
    REAL(QP) :: X,Y,C,Q,Mass2,Mass4,D,L,AA(2),BB(2),CC(3),V(0:2),Lam(3)
    X=REAL(E1,QP);Y=REAL(E3,QP);D=REAL(Delta,QP);L=REAL(Lower,QP)
    Mass2=REAL(M2,QP);Mass4=REAL(M4,QP);Lam=REAL(Lambda,QP)
    Q=(Mass4*Mass4-Mass2*Mass2)/2
    IF(IMD)THEN
      C=(D*D-X*X-Y*Y)/(2*X*Y)
      AA=[A1(X,-Y,C),A1(Y,-X,C)]
      BB=[B1(X,-Y,C,Q),B1(Y,-X,C,Q)]
      CC=[C1(X,-Y,C,Q,Mass2),C1(Y,-X,C,Q,Mass2),0.0_QP]
    ELSE
      C=1-(D*D-(X-Y)**2)/(2*X*Y)
      AA=[A1(X,Y,C),A1(-Y,-X,C)]
      BB=[B1(X,Y,C,Q),B1(-Y,-X,C,Q)]
      CC=[C1(X,Y,C,Q,Mass2),C1(-Y,-X,C,Q,Mass2),(1-C)*(X*X-2*X*Y*C+Y*Y)**2*Mass2*Mass4]
    END IF
    V=[DOT_PRODUCT(Lam,CC),DOT_PRODUCT(Lam(1:2),BB),DOT_PRODUCT(Lam(1:2),AA)] &
      /(16*REAL(pi,QP)*D**5)
    PC=REAL([(V(2)*L+V(1))*L+V(0),V(1)+2*V(2)*L,V(2)],DP)
  CONTAINS
    PURE FUNCTION A1(X,Y,C) RESULT(V)
      REAL(QP), INTENT(IN) :: X,Y,C
      REAL(QP) :: V
      V=X*Y*(1-C)**2*(X*X+X*Y*(3+C)+Y*Y)
    END FUNCTION
    PURE FUNCTION B1(X,Y,C,Q) RESULT(V)
      REAL(QP), INTENT(IN) :: X,Y,C,Q
      REAL(QP) :: V
      V=X*X*Y*(1-C)**2*(2*X*X+X*Y*(3-C)-Y*Y*(1+3*C)) &
        +Q*(1-C)*(X**3+X*X*Y*(2+C)-X*Y*Y*(2+C)-Y**3)
    END FUNCTION
    PURE FUNCTION C1(X,Y,C,Q,M) RESULT(V)
      REAL(QP), INTENT(IN) :: X,Y,C,Q,M
      REAL(QP) :: V
      V=X**3*Y*(1-C)**2*(X*X-2*X*Y*C+Y*Y*(-0.5_QP+1.5_QP*C*C)) &
        +Q*X*(1-C)*(X**3-X*X*Y*C+X*Y*Y*(-2+C*C)+Y**3*C) &
        +Q*Q*(X*X*C-X*Y*(1.5_QP+0.5_QP*C*C)+Y*Y*C) &
        -0.5_QP*X*Y*(1-C*C)*(X*X-2*X*Y*C+Y*Y)*M*M
    END FUNCTION
  END SUBROUTINE CenteredTrace

  SUBROUTINE LeptonAngles(E1,E3,T,Eta,M2,M4,IMD,Order,Segmented,C,W,DeltaNodes)
    REAL(DP), INTENT(IN) :: E1,E3,T,Eta,M2,M4
    INTEGER, INTENT(IN) :: Order
    LOGICAL, INTENT(IN) :: IMD,Segmented
    REAL(DP), ALLOCATABLE, INTENT(OUT) :: C(:),W(:),DeltaNodes(:)
    REAL(DP) :: Cuts(40),Levels(14),X(Order),WX(Order),Omega,Lo,Hi,U,P2,P4,V,A,B,Q,Temp
    REAL(DP), PARAMETER :: ThermalOffsets(9)=[-32.0_DP,-12.0_DP,-4.0_DP,-1.0_DP, &
      0.0_DP,1.0_DP,4.0_DP,12.0_DP,32.0_DP]
    INTEGER :: N,I,J,K,NN
    IF(.NOT.Segmented)THEN
      ALLOCATE(C(Order),W(Order),DeltaNodes(Order))
      CALL gauleg(-1.0_DP,1.0_DP,C,W,Order)
      DeltaNodes=0.0_DP;RETURN
    END IF
    Omega=E1-E3
    IF(IMD)Omega=E1+E3
    Lo=ABS(E1-E3);Hi=E1+E3
    IF(IMD)Lo=MAX(Lo,SQRT(MAX(0.0_DP,Omega*Omega-(M4-M2)**2)))
    Levels(1:5)=MinimumLeptonEnergy(E1,E3,M2,M4,IMD)+T*[0.25_DP,1.0_DP,4.0_DP,12.0_DP,32.0_DP]
    Levels(6:14)=T*(Eta+ThermalOffsets)
    Cuts(1)=Lo;Cuts(2)=Hi;N=2
    DO I=1,SIZE(Levels)
      U=Levels(I)
      IF(U<M2 .OR. U+Omega<M4)CYCLE
      P2=SQRT(MAX(0.0_DP,(U-M2)*(U+M2)))
      P4=SQRT(MAX(0.0_DP,(U+Omega-M4)*(U+Omega+M4)))
      IF(P2+P4<=0.0_DP)CYCLE
      DO J=1,2
        V=ABS((2.0_DP*U*Omega+Omega*Omega-(M4*M4-M2*M2))/(P4+P2))
        IF(J==2)V=P4+P2
        IF(V>Lo .AND. V<Hi)THEN
          N=N+1;Cuts(N)=V
        END IF
      END DO
    END DO
    DO I=2,N
      Temp=Cuts(I);J=I-1
      DO WHILE(J>=1)
        IF(Cuts(J)<=Temp)EXIT
        Cuts(J+1)=Cuts(J);J=J-1
      END DO
      Cuts(J+1)=Temp
    END DO
    NN=1
    DO I=2,N
      IF(Cuts(I)-Cuts(NN)>16.0_DP*EPSILON(1.0_DP)*MAX(1.0_DP,ABS(Cuts(I))))THEN
        NN=NN+1;Cuts(NN)=Cuts(I)
      END IF
    END DO
    N=NN;ALLOCATE(C((N-1)*Order),W((N-1)*Order),DeltaNodes((N-1)*Order))
    CALL gauleg(0.0_DP,1.0_DP,X,WX,Order);K=0
    DO I=1,N-1
      A=Cuts(I);B=Cuts(I+1)
      DO J=1,Order
        K=K+1;Q=A+X(J)*(B-A);DeltaNodes(K)=Q
        IF(IMD)THEN
          C(K)=(Q*Q-E1*E1-E3*E3)/(2.0_DP*E1*E3)
        ELSE
          C(K)=1.0_DP-(Q*Q-Omega*Omega)/(2.0_DP*E1*E3)
        END IF
        C(K)=MAX(-1.0_DP,MIN(1.0_DP,C(K)))
        W(K)=WX(J)*(B-A)*Q/(E1*E3)
      END DO
    END DO
  END SUBROUTINE LeptonAngles

  SUBROUTINE CreateLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,LogJet,Status,Extra_Option,Segmented_Option,ThirdEta_Option,Couplings_Option)
    INTEGER, INTENT(IN) :: Process,NTheta
    REAL(DP), INTENT(IN) :: E1,E3,T,Eta
    REAL(DP), INTENT(OUT) :: LogJet(4,2)
    INTEGER, INTENT(OUT) :: Status
    REAL(DP), INTENT(OUT), OPTIONAL :: Extra_Option(2,2),ThirdEta_Option(2)
    REAL(DP), INTENT(IN), OPTIONAL :: Couplings_Option(3)
    LOGICAL, INTENT(IN), OPTIONAL :: Segmented_Option
    LOGICAL :: Segmented
    REAL(DP), ALLOCATABLE :: C(:),W(:),DeltaNodes(:),Lower(:),Upper(:),Trace(:,:)
    INTEGER :: NAngle
    REAL(DP) :: M2,M4,Delta,Q,K,Disc,Lambda(3),MagnitudeScale,Inv,AA(2),BB(2),CC(3)
    REAL(DP) :: Omega,Invariant,RootA,RootR,RootDen,Origin
    REAL(DP) :: Jet(0:2,7),R(7),SumJet(7,2),Angle,Prefactor,MinEnergy,PC(0:2),LL
    INTEGER :: I,J
    LOGICAL :: IMD
    Status=1;LogJet=0.0_DP
    IF(PRESENT(Extra_Option))Extra_Option=0.0_DP
    IF(MIN(E1,E3,T)<=0.0_DP .OR. NTheta<2)RETURN
    IMD=Process>=33
    M2=me;M4=mmu
    IF(Process<=12)M4=me
    IF(Process>=13 .AND. Process<=24)THEN
      M2=mmu;M4=mmu
    END IF
    CALL SelectLambdaFromProcessIndex(Process,Lambda(1),Lambda(2),Lambda(3))
    IF(PRESENT(Couplings_Option))Lambda=Couplings_Option
    Q=0.5_DP*(M4*M4-M2*M2)
    Omega=E1-E3
    IF(IMD)Omega=E1+E3
    Origin=MinimumLeptonEnergy(E1,E3,M2,M4,IMD)
    Segmented=.FALSE.
    IF(PRESENT(Segmented_Option))Segmented=Segmented_Option
    CALL LeptonAngles(E1,E3,T,Eta,M2,M4,IMD,NTheta,Segmented,C,W,DeltaNodes)
    NAngle=SIZE(C);ALLOCATE(Lower(NAngle),Upper(NAngle),Trace(0:2,NAngle))
    Lower=0.0_DP;Upper=0.0_DP;Trace=0.0_DP;MinEnergy=HUGE(1.0_DP)
    DO I=1,NAngle
      Angle=C(I)
      IF(Segmented)THEN
        IF(IMD)THEN
          Inv=2.0_DP/((E1+E3)**2-DeltaNodes(I)**2)
        ELSE
          Inv=2.0_DP/(DeltaNodes(I)**2-(E1-E3)**2)
        END IF
      ELSE
        Inv=1.0_DP/(E1*E3*(1.0_DP-Angle))
      END IF
      K=Q*Inv
      IF(IMD)THEN
        IF(K<(mmu+me)/(mmu-me))CYCLE
        Disc=(1.0_DP-K)**2-2.0_DP*M2*M2*Inv
        IF(Disc<0.0_DP)CYCLE
        Delta=SQRT(MAX(0.0_DP,E1*E1+E3*E3+2.0_DP*E1*E3*Angle))
        Lower(I)=MAX(M2,0.5_DP*((E1+E3)*(K-1.0_DP)-Delta*SQRT(Disc)))
        Upper(I)=MAX(M2,0.5_DP*((E1+E3)*(K-1.0_DP)+Delta*SQRT(Disc)))
        IF(Upper(I)<=Lower(I))CYCLE
        AA(1)=A1_f(E1,-E3,Angle);AA(2)=A1_f(E3,-E1,Angle)
        BB(1)=B1_f(E1,-E3,Angle,Q);BB(2)=B1_f(E3,-E1,Angle,Q)
        CC(1)=C1_f(E1,-E3,Angle,Q,M2);CC(2)=C1_f(E3,-E1,Angle,Q,M2);CC(3)=0.0_DP
      ELSE
        Delta=SQRT(MAX(0.0_DP,E1*E1+E3*E3-2.0_DP*E1*E3*Angle))
        Disc=(1.0_DP+K)**2+2.0_DP*M2*M2*Inv
        Lower(I)=MAX(M2,M4-E1+E3,0.5_DP*((E3-E1)*(1.0_DP+K)+Delta*SQRT(Disc)))
        AA=[A1_f(E1,E3,Angle),A1_f(-E3,-E1,Angle)]
        BB=[B1_f(E1,E3,Angle,Q),B1_f(-E3,-E1,Angle,Q)]
        CC=[C1_f(E1,E3,Angle,Q,M2),C1_f(-E3,-E1,Angle,Q,M2),C3_f(E1,E3,Angle,M2,M4)]
      END IF
      IF(Segmented)Delta=DeltaNodes(I)
      Invariant=MERGE(2.0_DP/Inv,-2.0_DP/Inv,IMD)
      RootA=Q-0.5_DP*Invariant
      RootR=SQRT(MAX(0.0_DP,RootA*RootA-Invariant*M2*M2))
      RootDen=RootA*Omega+Delta*RootR
      IF(Omega>0.0_DP .AND. RootA>0.0_DP) &
        Lower(I)=MAX(M2,M4-Omega,(RootA*RootA+Delta*Delta*M2*M2)/RootDen)
      IF(IMD)Upper(I)=RootDen/Invariant
      Lower(I)=MAX(Lower(I),Origin)
      IF(Delta<=0.0_DP)CYCLE
      DeltaNodes(I)=Delta
      Trace(:,I)=[DOT_PRODUCT(Lambda,CC),DOT_PRODUCT(Lambda(1:2),BB),DOT_PRODUCT(Lambda(1:2),AA)] &
        /(16.0_DP*pi*Delta**5)
      MinEnergy=MIN(MinEnergy,Lower(I))
    END DO
    IF(MinEnergy==HUGE(1.0_DP))RETURN
    MagnitudeScale=MIN(0.0_DP,Eta-MinEnergy/T);SumJet=0.0_DP
    DO I=1,NAngle
      IF(ALL(Trace(:,I)==0.0_DP))CYCLE
      CALL CenteredOccupationMoments(Lower(I),Upper(I),IMD,T,Eta,MagnitudeScale,Jet)
      LL=Lower(I)
      PC=[(Trace(2,I)*LL+Trace(1,I))*LL+Trace(0,I),Trace(1,I)+2.0_DP*Trace(2,I)*LL,Trace(2,I)]
      IF(DeltaNodes(I)**2<1.0e-5_DP*(E1*E1+E3*E3) .OR. &
        ABS(PC(0))<1.0e-7_DP*SUM(ABS(Trace(:,I)*[1.0_DP,LL,LL*LL]))) &
        CALL CenteredTrace(E1,E3,DeltaNodes(I),M2,M4,Lambda,IMD,LL,PC)
      DO J=1,7
        R(J)=DOT_PRODUCT(PC,Jet(:,J))
      END DO
      IF(R(1)<-1.0e-10_DP*SUM(ABS(PC*Jet(:,1))))THEN
        Status=2;RETURN
      END IF
      IF(R(1)<=0.0_DP)CYCLE
      SumJet(:,1)=SumJet(:,1)+W(I)*(1.0_DP+C(I))*R
      SumJet(:,2)=SumJet(:,2)+W(I)*(1.0_DP-C(I))*R
    END DO
    Prefactor=0.5_DP/((2.0_DP*pi)**3*hbarc)
    DO I=1,2
      IF(SumJet(1,I)<=0.0_DP)RETURN
      LogJet(1,I)=LOG(Prefactor*SumJet(1,I))+MagnitudeScale
      LogJet(2:3,I)=SumJet(2:3,I)/SumJet(1,I)
      LogJet(4,I)=SumJet(4,I)/SumJet(1,I)-LogJet(2,I)*LogJet(3,I)
      IF(PRESENT(Extra_Option))Extra_Option(:,I)=SumJet(5:6,I)/SumJet(1,I)
      IF(PRESENT(ThirdEta_Option))ThirdEta_Option(I)=SumJet(7,I)/SumJet(1,I)
    END DO
    Status=0
  END SUBROUTINE CreateLeptonTablePoint

  SUBROUTINE CreateNeutralLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,LogJet,Status,Segmented_Option,EtaSecond_Option,Couplings_Option)
    INTEGER, INTENT(IN) :: Process,NTheta
    REAL(DP), INTENT(IN) :: E1,E3,T,Eta
    REAL(DP), INTENT(OUT) :: LogJet(4,2)
    INTEGER, INTENT(OUT) :: Status
    LOGICAL, INTENT(IN), OPTIONAL :: Segmented_Option
    REAL(DP), INTENT(OUT), OPTIONAL :: EtaSecond_Option(2)
    REAL(DP), INTENT(IN), OPTIONAL :: Couplings_Option(3)
    REAL(DP) :: A(4,2),B(4,2),EA(2,2),EB(2,2),E3A(2),D,MagnitudeScale,X,Y,F,FE,FT,FTE,Denom,Z
    INTEGER :: I
    CALL CreateLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,A,Status,EA,Segmented_Option,E3A,Couplings_Option)
    IF(Status/=0)RETURN
    D=(E1-E3)/T
    IF(D==0.0_DP)THEN
      DO I=1,2
        IF(A(3,I)<=0.0_DP)THEN
          Status=3;RETURN
        END IF
        LogJet(1,I)=A(1,I)+LOG(A(3,I))
        LogJet(2,I)=(A(4,I)+A(2,I)*A(3,I))/A(3,I)
        LogJet(3,I)=EA(1,I)/A(3,I)
        LogJet(4,I)=EA(2,I)/A(3,I)-LogJet(2,I)*LogJet(3,I)
        IF(PRESENT(EtaSecond_Option))EtaSecond_Option(I)=E3A(I)/A(3,I)-LogJet(3,I)**2
      END DO
      RETURN
    END IF
    CALL CreateLeptonTablePoint(Process,E1,E3,T,Eta-D,NTheta,B,Status,EB,Segmented_Option,Couplings_Option=Couplings_Option)
    IF(Status/=0)RETURN
    DO I=1,2
      MagnitudeScale=MAX(A(1,I),B(1,I));X=EXP(A(1,I)-MagnitudeScale);Y=EXP(B(1,I)-MagnitudeScale)
      F=X-Y
      IF(F==0.0_DP)THEN
        Status=3;RETURN
      END IF
      FE=X*A(3,I)-Y*B(3,I)
      FT=X*A(2,I)-Y*(B(2,I)+D*B(3,I))
      FTE=X*(A(4,I)+A(2,I)*A(3,I))-Y*(B(4,I)+B(2,I)*B(3,I)+D*EB(1,I))
      Z=EXP(-ABS(D));Denom=1.0_DP-Z
      IF(ABS(D)<1.0e-3_DP)Denom=ABS(D)*(1.0_DP-ABS(D)*(0.5_DP-ABS(D)*(1.0_DP/6.0_DP-ABS(D)/24.0_DP)))
      LogJet(1,I)=MagnitudeScale+LOG(ABS(F))-LOG(Denom)+MIN(D,0.0_DP)
      LogJet(2,I)=FT/F+MERGE(D*Z/Denom,-D/Denom,D>0.0_DP)
      LogJet(3,I)=FE/F
      LogJet(4,I)=FTE/F-(FT/F)*(FE/F)
      IF(PRESENT(EtaSecond_Option))EtaSecond_Option(I)=(X*EA(1,I)-Y*EB(1,I))/F-(FE/F)**2
    END DO
  END SUBROUTINE CreateNeutralLeptonTablePoint
END MODULE wlReducedOpacityTableGenerationModule
