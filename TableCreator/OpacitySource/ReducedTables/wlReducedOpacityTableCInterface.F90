MODULE wlReducedOpacityTableCInterface
  USE ISO_C_BINDING
    !$ USE OMP_LIB, ONLY: OMP_SET_NUM_THREADS,OMP_GET_MAX_THREADS
  USE wlKindModule, ONLY: DP
  USE wlEOSConstantsModule, ONLY: me,mmu,hbarc,Gw_MeV,Vud,sin2W,kmev, &
    gv,ga,mp,mn,mpi,massA,massV,gamma_p,gamma_n,ergmev,cvel,rmu,pi
  USE wlInterpolationModule, ONLY: LogInterpolateSingleVariable_3D_Custom_Point
  USE wlReducedOpacityTableGenerationModule
  USE wlGeneralLeptonScatteringModule, ONLY: SelectLambdaFromProcessIndex
  USE wlLeptonicOpacityTableModule, ONLY: MinimumLeptonEnergy
  USE wlSemiLeptonicOpacityIntegrationModule2D, ONLY: &
    gauleg,NuAbsorptionOnNeutrons,NuBarAbsorptionOnProtons,InverseNeutronDecay, &
    CC2D_CallData,CC2D_PrepareCall
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    InitGeneralScatteringKernels,FinalizeGeneralScatteringKernels,CalculateAllPhout
  IMPLICIT NONE
  REAL(DP) :: ReferenceE1=-1.0_DP,ReferenceE3=-1.0_DP
  INTEGER :: ReferenceN=0
CONTAINS
  SUBROUTINE rt_couplings(Process,Values) BIND(C)
    INTEGER(C_INT), VALUE :: Process
    REAL(C_DOUBLE), INTENT(OUT) :: Values(3)
    CALL SelectLambdaFromProcessIndex(Process,Values(1),Values(2),Values(3))
    Values=Values/(16.0_DP*Gw_MeV**2)
  END SUBROUTINE rt_couplings
  SUBROUTINE rt_physics_constants(V) BIND(C)
    REAL(C_DOUBLE), INTENT(OUT) :: V(20)
    V=[me,mmu,hbarc,Gw_MeV,Vud,sin2W,gv,ga,mp,mn,mpi,massA,massV, &
       gamma_p,gamma_n,kmev,ergmev,cvel,rmu,pi]
  END SUBROUTINE rt_physics_constants
  SUBROUTINE rt_generate_emab(Reaction,NE,E,ND,NT,NY,Temps,Baryons,NQuad,NTerms,Corrections, &
    Values,Status,Failed) BIND(C)
    INTEGER(C_INT), VALUE :: Reaction,NE,ND,NT,NY,NQuad,NTerms
    REAL(C_DOUBLE), INTENT(IN) :: E(NE),Temps(NT),Baryons(6,ND,NT,NY)
    INTEGER(C_INT), INTENT(IN) :: Corrections(3)
    REAL(C_DOUBLE), INTENT(OUT) :: Values(NTerms,NE,ND,NT,NY)
    INTEGER(C_INT), INTENT(OUT) :: Status,Failed(4)
    INTEGER :: ID,IT,IY,IE,LocalStatus,StopGeneration,StopLocal
    Status=0;Failed=0;StopGeneration=0
    !$OMP PARALLEL DO COLLAPSE(3) SCHEDULE(DYNAMIC,1) &
    !$OMP PRIVATE(IE,LocalStatus,StopLocal)
    DO IY=1,NY
    DO IT=1,NT
    DO ID=1,ND
    !$OMP ATOMIC READ
      StopLocal=StopGeneration
      IF(StopLocal/=0)CYCLE
      DO IE=1,NE
        CALL CreateEmAbFugacityCoefficients(Reaction,Corrections,E(IE),Temps(IT),Baryons(:,ID,IT,IY), &
          NQuad,NTerms,Values(:,IE,ID,IT,IY),LocalStatus)
        IF(LocalStatus/=0)THEN
    !$OMP CRITICAL(reduced_emab_failure)
          IF(Status==0)THEN
            Status=LocalStatus;Failed=[IE,ID,IT,IY]
          END IF
    !$OMP END CRITICAL(reduced_emab_failure)
    !$OMP ATOMIC WRITE
          StopGeneration=1
          EXIT
        END IF
      END DO
    END DO
    END DO
    END DO
    !$OMP END PARALLEL DO
  END SUBROUTINE rt_generate_emab
  SUBROUTINE rt_set_threads(N) BIND(C)
    INTEGER(C_INT), VALUE :: N
    !$  CALL OMP_SET_NUM_THREADS(MAX(1,N))
  END SUBROUTINE
  INTEGER(C_INT) FUNCTION rt_max_threads() BIND(C)
    rt_max_threads=1
    !$  rt_max_threads=OMP_GET_MAX_THREADS()
  END FUNCTION
  SUBROUTINE rt_generate_shifted(Slot,NE,E,NT,Ts,NX,Xis,NTheta,NFields,Data,Status,Failed) BIND(C)
    INTEGER(C_INT), VALUE :: Slot,NE,NT,NX,NTheta,NFields
    REAL(C_DOUBLE), INTENT(IN) :: E(NE),Ts(NT),Xis(NX)
    REAL(C_DOUBLE), INTENT(OUT) :: Data(NFields,NE,NE,NT,NX)
    INTEGER(C_INT), INTENT(OUT) :: Status,Failed(4)
    INTEGER :: IX,IT,I,J,LocalStatus,Completed,Done,Every,StopGeneration,StopLocal
    REAL(DP) :: Point(4,2),Origin,Basis(6)
    Status=0;Failed=0;Completed=0;StopGeneration=0;Every=MAX(1,NT*NX/20)
    IF((Slot==4 .OR. Slot==8) .AND. NFields/=6)THEN
      Status=1;RETURN
    END IF
    IF(Slot>=12 .AND. NFields/=2)THEN
      Status=1;RETURN
    END IF
    !$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(DYNAMIC,1) &
    !$OMP PRIVATE(I,J,LocalStatus,Point,Origin,Done,StopLocal,Basis)
    DO IX=1,NX
    DO IT=1,NT
    !$OMP ATOMIC READ
      StopLocal=StopGeneration
      IF(StopLocal/=0)CYCLE
      DO J=1,NE
      DO I=1,NE
        IF(Slot<=11 .AND. I<J)CYCLE
        IF(Slot==4 .OR. Slot==8)THEN
          CALL rt_neutral_basis(Slot,E(I),E(J),Ts(IT),Xis(IX),NTheta,Basis,Origin,LocalStatus)
        ELSE
          CALL rt_shifted_point(Slot,E(I),E(J),Ts(IT),Xis(IX),NTheta,Point,Origin,LocalStatus)
        END IF
        IF(LocalStatus/=0)THEN
    !$OMP CRITICAL(reduced_table_failure)
          IF(Status==0)THEN
            Status=LocalStatus;Failed=[I,J,IT,IX]
          END IF
    !$OMP END CRITICAL(reduced_table_failure)
    !$OMP ATOMIC WRITE
          StopGeneration=1
        END IF
        IF(NFields==6)THEN
          Data(:,I,J,IT,IX)=Basis
        ELSE
          Data(:,I,J,IT,IX)=Point(1,:)
        END IF
        IF(Slot<=11)Data(:,J,I,IT,IX)=Data(:,I,J,IT,IX)
      END DO
      END DO
    !$OMP ATOMIC CAPTURE
      Completed=Completed+1
      Done=Completed
    !$OMP END ATOMIC
      IF(MOD(Done,Every)==0)THEN
    !$OMP CRITICAL(reduced_table_progress)
        WRITE(*,'(A,3I10)') 'generated planes: slot,completed,total ',Slot,Done,NT*NX
        FLUSH(6)
    !$OMP END CRITICAL(reduced_table_progress)
      END IF
    END DO
    END DO
    !$OMP END PARALLEL DO
  END SUBROUTINE
  SUBROUTINE rt_neutral_basis(Slot,E1,E3,T,Xi,NTheta,V,Origin,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Slot,NTheta
    REAL(C_DOUBLE), VALUE :: E1,E3,T,Xi
    REAL(C_DOUBLE), INTENT(OUT) :: V(6),Origin
    INTEGER(C_INT), INTENT(OUT) :: Status
    INTEGER :: P,J
    REAL(DP) :: Mass,U,W,A,Couplings(3),Jet(4,2)
    Status=1;V=0.0_DP;Origin=0.0_DP
    IF(Slot/=4 .AND. Slot/=8)RETURN
    Mass=MERGE(me,mmu,Slot==4);P=MERGE(1,17,Slot==4)
    U=MAX(E1,E3);W=MIN(E1,E3)
    Origin=MinimumLeptonEnergy(U,W,Mass,Mass,.FALSE.);A=Xi+Origin/T
    DO J=1,3
      Couplings=0.0_DP;Couplings(J)=16.0_DP*Gw_MeV**2
      CALL CreateNeutralLeptonTablePoint(P,U,W,T,A,NTheta,Jet,Status, &
        Segmented_Option=.TRUE.,Couplings_Option=Couplings)
      IF(Status/=0)RETURN
      V(J)=Jet(1,1);V(J+3)=Jet(1,2)
    END DO
  END SUBROUTINE rt_neutral_basis
  SUBROUTINE rt_shifted_point(Slot,E1,E3,T,Xi,NTheta,V,Origin,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Slot,NTheta
    REAL(C_DOUBLE), VALUE :: E1,E3,T,Xi
    REAL(C_DOUBLE), INTENT(OUT) :: V(4,2),Origin
    INTEGER(C_INT), INTENT(OUT) :: Status
    INTEGER, PARAMETER :: Processes(4:14)=[1,3,5,7,17,19,13,15,25,32,33]
    REAL(DP) :: M2,M4,U,W,A,Second(2),Extra(2,2)
    Status=1
    IF(Slot<4 .OR. Slot>14)RETURN
    M2=me;M4=mmu;U=E1;W=E3
    IF(Slot<8)M4=me
    IF(Slot>=8 .AND. Slot<=11)M2=mmu
    IF(Slot<=11)THEN
      U=MAX(E1,E3);W=MIN(E1,E3)
    END IF
    Origin=MinimumLeptonEnergy(U,W,M2,M4,Slot==14)
    A=Xi+Origin/T
    IF(Slot<=11)THEN
      CALL CreateNeutralLeptonTablePoint(Processes(Slot),U,W,T,A,NTheta,V,Status, &
        Segmented_Option=.TRUE.,EtaSecond_Option=Second)
    ELSE
      CALL CreateLeptonTablePoint(Processes(Slot),U,W,T,A,NTheta,V,Status,Extra,Segmented_Option=.TRUE.)
      Second=Extra(1,:)-V(3,:)**2
    END IF
    IF(Status/=0)RETURN
    V(2,:)=V(2,:)-(Origin/T)*V(3,:)
    V(4,:)=V(4,:)-(Origin/T)*Second
  END SUBROUTINE
  SUBROUTINE rt_emab_phase(Reaction,E,T,Mu,Baryons,IsPresent) BIND(C)
    INTEGER(C_INT), VALUE :: Reaction
    REAL(C_DOUBLE), VALUE :: E,T,Mu
    REAL(C_DOUBLE), INTENT(IN) :: Baryons(6)
    INTEGER(C_INT), INTENT(OUT) :: IsPresent
    TYPE(CC2D_CallData) :: Data
    CALL CC2D_PrepareCall(Reaction,E,T,Mu,Baryons(1),Baryons(2),mmu,Baryons(3),Baryons(4), &
      Baryons(5),Baryons(6),[1,1,0],Data)
    IsPresent=MERGE(1,0,Data%HasPhaseSpace)
  END SUBROUTINE
  SUBROUTINE rt_emab_reference(Reaction,Corrections,E,T,Mu,Baryons,NQuad,V) BIND(C)
    INTEGER(C_INT), VALUE :: Reaction,NQuad
    INTEGER(C_INT), INTENT(IN) :: Corrections(3)
    REAL(C_DOUBLE), VALUE :: E,T,Mu
    REAL(C_DOUBLE), INTENT(IN) :: Baryons(6)
    REAL(C_DOUBLE), INTENT(OUT) :: V
    REAL(DP) :: X(NQuad),W(NQuad)
    CALL gauleg(0.0_DP,1.0_DP,X,W,NQuad)
    SELECT CASE(Reaction)
    CASE(1)
      CALL NuAbsorptionOnNeutrons(E,T,Mu,Baryons(1),Baryons(2),mmu,Baryons(3),Baryons(4), &
        Baryons(5),Baryons(6),Corrections,NQuad,X,W,X,W,V)
    CASE(2)
      CALL NuBarAbsorptionOnProtons(E,T,Mu,Baryons(1),Baryons(2),mmu,Baryons(3),Baryons(4), &
        Baryons(5),Baryons(6),Corrections,NQuad,X,W,X,W,V)
    CASE(3)
      CALL InverseNeutronDecay(E,T,Mu,Baryons(1),Baryons(2),mmu,Baryons(3),Baryons(4), &
        Baryons(5),Baryons(6),Corrections,NQuad,X,W,X,W,V)
    END SELECT
  END SUBROUTINE
  FUNCTION rt_kmev() RESULT(V) BIND(C)
    REAL(C_DOUBLE) :: V
    V=kmev
  END FUNCTION
  SUBROUTINE rt_constants(V) BIND(C)
    REAL(C_DOUBLE), INTENT(OUT) :: V(6)
    V=[me,mmu,hbarc,Gw_MeV,Vud,sin2W]
  END SUBROUTINE
  SUBROUTINE rt_baryons(Rho,T,Yp,ND,NT,NY,Rs,Ts,Ys,Fields,Offsets,V) BIND(C)
    REAL(C_DOUBLE), VALUE :: Rho,T,Yp
    INTEGER(C_INT), VALUE :: ND,NT,NY
    REAL(C_DOUBLE), INTENT(IN) :: Rs(ND),Ts(NT),Ys(NY),Fields(ND,NT,NY,6),Offsets(6)
    REAL(C_DOUBLE), INTENT(OUT) :: V(6)
    INTEGER :: J
    DO J=1,6
      CALL LogInterpolateSingleVariable_3D_Custom_Point(Rho,T/kmev,Yp,Rs,Ts,Ys,Offsets(J),Fields(:,:,:,J),V(J))
    END DO
  END SUBROUTINE
  SUBROUTINE rt_coeff(Reaction,Corrections,E,T,Baryons,NQuad,NTerms,V,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Reaction,NQuad,NTerms
    INTEGER(C_INT), INTENT(IN) :: Corrections(3)
    REAL(C_DOUBLE), VALUE :: E,T
    REAL(C_DOUBLE), INTENT(IN) :: Baryons(6)
    REAL(C_DOUBLE), INTENT(OUT) :: V(NTerms)
    INTEGER(C_INT), INTENT(OUT) :: Status
    CALL CreateEmAbFugacityCoefficients(Reaction,Corrections,E,T,Baryons,NQuad,NTerms,V,Status)
  END SUBROUTINE
  SUBROUTINE rt_primitive(Process,E1,E3,T,Eta,NTheta,V,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Process,NTheta
    REAL(C_DOUBLE), VALUE :: E1,E3,T,Eta
    REAL(C_DOUBLE), INTENT(OUT) :: V(4,2)
    INTEGER(C_INT), INTENT(OUT) :: Status
    CALL CreateLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,V,Status)
  END SUBROUTINE
  SUBROUTINE rt_primitive_segmented(Process,E1,E3,T,Eta,NTheta,V,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Process,NTheta
    REAL(C_DOUBLE), VALUE :: E1,E3,T,Eta
    REAL(C_DOUBLE), INTENT(OUT) :: V(4,2)
    INTEGER(C_INT), INTENT(OUT) :: Status
    CALL CreateLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,V,Status,Segmented_Option=.TRUE.)
  END SUBROUTINE
  SUBROUTINE rt_neutral(Process,E1,E3,T,Eta,NTheta,V,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Process,NTheta
    REAL(C_DOUBLE), VALUE :: E1,E3,T,Eta
    REAL(C_DOUBLE), INTENT(OUT) :: V(4,2)
    INTEGER(C_INT), INTENT(OUT) :: Status
    CALL CreateNeutralLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,V,Status)
  END SUBROUTINE
  SUBROUTINE rt_neutral_segmented(Process,E1,E3,T,Eta,NTheta,V,Status) BIND(C)
    INTEGER(C_INT), VALUE :: Process,NTheta
    REAL(C_DOUBLE), VALUE :: E1,E3,T,Eta
    REAL(C_DOUBLE), INTENT(OUT) :: V(4,2)
    INTEGER(C_INT), INTENT(OUT) :: Status
    CALL CreateNeutralLeptonTablePoint(Process,E1,E3,T,Eta,NTheta,V,Status,Segmented_Option=.TRUE.)
  END SUBROUTINE
  SUBROUTINE rt_reference(E1,E3,T,MuE,MuM,NTheta,V) BIND(C)
    REAL(C_DOUBLE), VALUE :: E1,E3,T,MuE,MuM
    INTEGER(C_INT), VALUE :: NTheta
    REAL(C_DOUBLE), INTENT(OUT) :: V(34,2)
    IF(ReferenceE1/=E1 .OR. ReferenceE3/=E3 .OR. ReferenceN/=NTheta)THEN
      IF(ReferenceN/=0)CALL FinalizeGeneralScatteringKernels()
      CALL InitGeneralScatteringKernels([E1],[E3],1,1,NTheta,1,34,nE2_Option=64)
      ReferenceE1=E1;ReferenceE3=E3;ReferenceN=NTheta
    END IF
    CALL CalculateAllPhout(1,1,E1,E3,T,MuE,MuM,V,2)
  END SUBROUTINE
END MODULE wlReducedOpacityTableCInterface
