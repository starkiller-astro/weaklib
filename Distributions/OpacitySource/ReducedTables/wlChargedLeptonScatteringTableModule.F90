MODULE wlChargedLeptonScatteringTableModule

  USE wlKindModule, ONLY: DP
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE wlLeptonicTableSourceModule, ONLY: SourceFields,SourceShape,SourceAxisOffset,SourceOffset,SourceAxes,SourceValues
  USE wlLeptonicOpacityTableModule, ONLY: MinimumLeptonEnergy,OccupationScale
  USE wlEOSConstantsModule, ONLY: me,mmu,Gw_MeV
  USE wlGeneralLeptonScatteringModule, ONLY: SelectLambdaFromProcessIndex
  USE wlInterpolationUtilitiesModule, ONLY: Index1D,Linear,BiLinear, &
    LinearInterp2D_4DArray_2DAligned_Point
  IMPLICIT NONE
  PRIVATE
  INTEGER :: ScatteringSlot(2)=0
  LOGICAL, PUBLIC :: ElectronScatteringTableReady=.FALSE.,MuonScatteringTableReady=.FALSE.
  REAL(DP), ALLOCATABLE :: ScatLogTemperature(:),ScatChemicalCoordinate(:)
  REAL(DP), ALLOCATABLE :: LogNumberKernel(:,:,:,:,:,:),AngularRatio(:,:,:,:,:,:),ScatEnergyOrigin(:,:,:)
  REAL(DP) :: FourthCurrentRatio(2)=0.0_DP
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET(ElectronScatteringTableReady,MuonScatteringTableReady,ScatLogTemperature,ScatChemicalCoordinate, &
    !$OMP   LogNumberKernel,AngularRatio,ScatEnergyOrigin,FourthCurrentRatio,ScatteringSlot)
#elif defined(WEAKLIB_OACC)
    !$ACC DECLARE CREATE(ElectronScatteringTableReady,MuonScatteringTableReady,ScatLogTemperature,ScatChemicalCoordinate, &
    !$ACC   LogNumberKernel,AngularRatio,ScatEnergyOrigin,FourthCurrentRatio,ScatteringSlot)
#endif
  PUBLIC :: PrepareChargedLeptonScatteringTables,FinalizeChargedLeptonScatteringTables
  PUBLIC :: InterpolateElectronScatteringTable,InterpolateMuonScatteringTable
  PUBLIC :: InterpolateElectronScatteringTable_Point,InterpolateMuonScatteringTable_Point
  PUBLIC :: LocateChargedLeptonScatteringCell_Point,InterpolateChargedLeptonScatteringTable_Pair
CONTAINS
  SUBROUTINE FinalizeChargedLeptonScatteringTables
    ScatteringSlot=0
    ElectronScatteringTableReady=.FALSE.;MuonScatteringTableReady=.FALSE.
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET UPDATE TO(ScatteringSlot,ElectronScatteringTableReady,MuonScatteringTableReady)
#elif defined(WEAKLIB_OACC)
    !$ACC UPDATE DEVICE(ScatteringSlot,ElectronScatteringTableReady,MuonScatteringTableReady)
#endif
    IF(.NOT.ALLOCATED(LogNumberKernel))RETURN
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET EXIT DATA MAP(delete:ScatLogTemperature,ScatChemicalCoordinate,LogNumberKernel,AngularRatio,ScatEnergyOrigin)
#elif defined(WEAKLIB_OACC)
    !$ACC EXIT DATA DELETE(ScatLogTemperature,ScatChemicalCoordinate,LogNumberKernel,AngularRatio,ScatEnergyOrigin)
#endif
    DEALLOCATE(ScatLogTemperature,ScatChemicalCoordinate,LogNumberKernel,AngularRatio,ScatEnergyOrigin)
    ElectronScatteringTableReady=.FALSE.;MuonScatteringTableReady=.FALSE.
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET UPDATE TO(ElectronScatteringTableReady,MuonScatteringTableReady)
#elif defined(WEAKLIB_OACC)
    !$ACC UPDATE DEVICE(ElectronScatteringTableReady,MuonScatteringTableReady)
#endif
  END SUBROUTINE FinalizeChargedLeptonScatteringTables

  SUBROUTINE PrepareChargedLeptonScatteringTables(Error_Option)
    USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
    INTEGER, INTENT(OUT), OPTIONAL :: Error_Option
    INTEGER :: NE,NT,NXi,NH,I,J,K,H,Q,L,F,O,IP,IM,EtaCount,Family,ID,FourthProcess,NF,First,SF
    INTEGER(INT64) :: Address,StrideT,StrideXi
    REAL(DP) :: Eta(152),Ratio,T,Origin,Xp,Xm,Up,Um,Sp,Sm,DPScale,Base,WP,WM,Mass
    REAL(DP),ALLOCATABLE :: Work(:,:),Xi(:)
    REAL(DP) :: Lambda(3,3)
    REAL(DP) :: P(6),M(6),Value(4),Moment(4),Raw(6),Coupling(3),MagnitudeScale
    INTEGER :: Probes(3)
    IF(PRESENT(Error_Option))Error_Option=0
    CALL FinalizeChargedLeptonScatteringTables
    NF=COUNT(SourceFields([4,8])>0)
    IF(NF==0)RETURN
    First=4*FINDLOC(SourceFields([4,8])>0,.TRUE.,DIM=1)
    NE=SourceShape(1,First);NT=SourceShape(3,First);NXi=SourceShape(4,First)
    ALLOCATE(Work(6,NXi),Xi(NXi))
    ! The legacy 120-node eta grid, with its zero limit and the existing upper extent.
    Eta(1)=0.0_DP
    DO H=1,120
      Eta(H+1)=EXP(LOG(1.0e-3_DP)+REAL(H-1,DP)*LOG(2.5e6_DP)/119.0_DP)
    END DO
    EtaCount=121;Ratio=Eta(121)/Eta(120)
    DO WHILE(Eta(EtaCount)<8192.0_DP)
      EtaCount=EtaCount+1;Eta(EtaCount)=MIN(8192.0_DP,Eta(EtaCount-1)*Ratio)
    END DO
    NH=EtaCount
    ALLOCATE(ScatLogTemperature(NT),ScatChemicalCoordinate(NH))
    ALLOCATE(LogNumberKernel(NE,NE,NT,NH,3,NF),AngularRatio(NE,NE,NT,NH,4,NF),ScatEnergyOrigin(NE,NE,NF))
    O=SourceAxisOffset(3,First);ScatLogTemperature=SourceAxes(O:O+NT-1)
    O=SourceAxisOffset(4,First);Xi=SourceAxes(O:O+NXi-1)
    ScatChemicalCoordinate=LOG(1.0_DP+Eta(1:NH))
    LogNumberKernel=0.0_DP;AngularRatio=0.0_DP;ScatEnergyOrigin=0.0_DP
    SF=0
    DO Family=1,2
    ID=4*Family
    IF(SourceFields(ID)/=6)CYCLE
    SF=SF+1;ScatteringSlot(Family)=SF
    IF(ANY(SourceShape(:,ID)/=SourceShape(:,First)))THEN
          IF(PRESENT(Error_Option))THEN
            Error_Option=1
            CALL FinalizeChargedLeptonScatteringTables
            RETURN
          END IF
          BLOCK
            INTEGER :: AbortStatus
            WRITE(*,'(A)') 'Neutral table axes do not match.'
            ! This existing fatal branch must terminate all MPI ranks.
            CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
          END BLOCK
        END IF
    O=SourceAxisOffset(3,ID)
    IF(ANY(SourceAxes(O:O+NT-1)/=ScatLogTemperature))THEN
          IF(PRESENT(Error_Option))THEN
            Error_Option=1
            CALL FinalizeChargedLeptonScatteringTables
            RETURN
          END IF
          BLOCK
            INTEGER :: AbortStatus
            WRITE(*,'(A)') 'Neutral temperature axes do not match.'
            ! This existing fatal branch must terminate all MPI ranks.
            CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
          END BLOCK
        END IF
    O=SourceAxisOffset(4,ID);Xi=SourceAxes(O:O+NXi-1)
    Probes=[1,3,5];FourthProcess=7;Mass=me
    IF(Family==2)THEN
      Probes=[17,19,13];FourthProcess=15;Mass=mmu
    END IF
    DO Q=1,3
      CALL SelectLambdaFromProcessIndex(Probes(Q),Lambda(1,Q),Lambda(2,Q),Lambda(3,Q))
    END DO
    Lambda=Lambda/(16.0_DP*Gw_MeV**2)
    CALL SelectLambdaFromProcessIndex(FourthProcess,Coupling(1),Coupling(2),Coupling(3))
    Coupling=Coupling/(16.0_DP*Gw_MeV**2)
    FourthCurrentRatio(Family)=(Coupling(1)-Lambda(1,3))/(Lambda(1,2)-Lambda(1,1))
    StrideT=6_INT64*NE*NE;StrideXi=StrideT*NT
    DO K=1,NT
    DO J=1,NE
    DO I=1,J
      T=EXP(ScatLogTemperature(K))
      IF(K==1)THEN
        ScatEnergyOrigin(I,J,SF)=MinimumLeptonEnergy(EXP(SourceAxes(SourceAxisOffset(1,ID)+J-1)), &
          EXP(SourceAxes(SourceAxisOffset(2,ID)+I-1)),Mass,Mass,.FALSE.)
        ScatEnergyOrigin(J,I,SF)=ScatEnergyOrigin(I,J,SF)
      END IF
      Origin=ScatEnergyOrigin(I,J,SF)/T
      Address=SourceOffset(ID)+6_INT64*(J-1+NE*(I-1))+StrideT*(K-1)
      DO H=1,NXi
        Work(:,H)=SourceValues(Address+StrideXi*(H-1):Address+StrideXi*(H-1)+5)
        CALL OccupationScale(Xi(H),MagnitudeScale)
        Raw=EXP(Work(:,H)-MagnitudeScale)
        DO Q=1,3
          P(Q)=DOT_PRODUCT(Lambda(:,Q),Raw(1:3))
          M(Q)=DOT_PRODUCT(Lambda(:,Q),Raw(4:6))
        END DO
        Work(1:3,H)=0.5_DP*(P(1:3)+M(1:3))
        Work(4:6,H)=1.5_DP*(P(1:3)-M(1:3))
      END DO
      DO H=1,NH
        Xp=Eta(H)-Origin;Xm=-Eta(H)-Origin
        IP=MAX(1,Index1D(MAX(Xp,Xi(1)),Xi,NXi));IM=MAX(1,Index1D(MAX(Xm,Xi(1)),Xi,NXi))
        Up=(MAX(Xp,Xi(1))-Xi(IP))/(Xi(IP+1)-Xi(IP))
        Um=(MAX(Xm,Xi(1))-Xi(IM))/(Xi(IM+1)-Xi(IM))
        CALL OccupationScale(MAX(Xp,Xi(1)),Sp)
        CALL OccupationScale(MAX(Xm,Xi(1)),Sm)
        IF(Xp<Xi(1))Sp=Sp+Xp-Xi(1)
        IF(Xm<Xi(1))Sm=Sm+Xm-Xi(1)
        Base=MAX(Sp,Sm);WP=EXP(Sp-Base);WM=EXP(Sm-Base)
        DO Q=1,6
          P(Q)=Linear(Work(Q,IP),Work(Q,IP+1),Up)
          M(Q)=Linear(Work(Q,IM),Work(Q,IM+1),Um)
        END DO
        Value(1)=WP*P(1)+WM*M(2)
        Value(2)=WP*P(2)+WM*M(1)
        Value(3)=WP*P(3)+WM*(M(3)+FourthCurrentRatio(Family)*(M(2)-M(1)))
        Value(4)=Value(3)+FourthCurrentRatio(Family)*(Value(2)-Value(1))
        Moment(1)=WP*P(4)+WM*M(5)
        Moment(2)=WP*P(5)+WM*M(4)
        Moment(3)=WP*P(6)+WM*(M(6)+FourthCurrentRatio(Family)*(M(5)-M(4)))
        Moment(4)=Moment(3)+FourthCurrentRatio(Family)*(Moment(2)-Moment(1))
        IF(ANY(Value<=0.0_DP))THEN
          IF(PRESENT(Error_Option))THEN
            Error_Option=1
            CALL FinalizeChargedLeptonScatteringTables
            RETURN
          END IF
          BLOCK
            INTEGER :: AbortStatus
            WRITE(*,'(A)') 'Nonpositive prepared electron scattering kernel.'
            ! This existing fatal branch must terminate all MPI ranks.
            CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
          END BLOCK
        END IF
        LogNumberKernel(I,J,K,H,:,SF)=(Base+LOG(Value(1:3)))/LOG(10.0_DP)
        IF(Family==2)LogNumberKernel(I,J,K,H,:,SF)=LOG(Value(1:3)/(WP+WM))/LOG(10.0_DP)
        AngularRatio(I,J,K,H,:,SF)=Moment/Value
        LogNumberKernel(J,I,K,H,:,SF)=LogNumberKernel(I,J,K,H,:,SF)
        AngularRatio(J,I,K,H,:,SF)=AngularRatio(I,J,K,H,:,SF)
      END DO
    END DO
    END DO
    END DO
    IF(Family==1)ElectronScatteringTableReady=.TRUE.
    IF(Family==2)MuonScatteringTableReady=.TRUE.
    END DO
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET ENTER DATA MAP(to:ScatLogTemperature,ScatChemicalCoordinate,LogNumberKernel,AngularRatio,ScatEnergyOrigin)
    !$OMP TARGET UPDATE TO(ElectronScatteringTableReady,MuonScatteringTableReady,FourthCurrentRatio,ScatteringSlot)
#elif defined(WEAKLIB_OACC)
    !$ACC ENTER DATA COPYIN(ScatLogTemperature,ScatChemicalCoordinate,LogNumberKernel,AngularRatio,ScatEnergyOrigin)
    !$ACC UPDATE DEVICE(ElectronScatteringTableReady,MuonScatteringTableReady,FourthCurrentRatio,ScatteringSlot)
#endif
  END SUBROUTINE PrepareChargedLeptonScatteringTables



  SUBROUTINE InterpolateElectronScatteringTable(T,Mu,Active,NPoints,Indices,Phi,FailureCode)
    REAL(DP), INTENT(IN) :: T(:),Mu(:)
    LOGICAL, INTENT(IN) :: Active(:)
    INTEGER, INTENT(IN) :: NPoints
    INTEGER, INTENT(IN), OPTIONAL :: Indices(:)
    REAL(DP), INTENT(INOUT) :: Phi(:,:,:,:,:)
    INTEGER(INT64), INTENT(OUT) :: FailureCode
    INTEGER :: IT(SIZE(T)),IH(SIZE(T)),Swap(SIZE(T)),PointIdx(NPoints),A,X,I,J,C,S,NE,NT,NH,NC,NL
    REAL(DP) :: UT(SIZE(T)),UH(SIZE(T)),L,H,V(4),F,Q
    NE=SIZE(Phi,1);NC=SIZE(Phi,3);NL=SIZE(Phi,5)
    NT=SIZE(ScatLogTemperature);NH=SIZE(ScatChemicalCoordinate);FailureCode=0_INT64
    IT=0;IH=0;Swap=0;UT=0.0_DP;UH=0.0_DP
    IF(PRESENT(Indices))THEN
      PointIdx(1:NPoints)=Indices(1:NPoints)
    ELSE
      DO A=1,NPoints
        PointIdx(A)=A
      END DO
    END IF
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE(X,L,H) &
    !$OMP MAP(to:T,Mu,Active,PointIdx) MAP(tofrom:IT,IH,UT,UH,Swap)
#elif defined(WEAKLIB_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE(X,L,H) COPYIN(T,Mu,Active,PointIdx) COPY(IT,IH,UT,UH,Swap)
#elif defined(WEAKLIB_OMP)
    !$OMP PARALLEL DO PRIVATE(X,L,H)
#endif
    DO A=1,NPoints
      X=PointIdx(A)
      IF(.NOT.Active(X))CYCLE
      IF(T(X)<=0.0_DP)CYCLE
      L=LOG(T(X));H=LOG(1.0_DP+ABS(Mu(X))/T(X))
      IF(L<ScatLogTemperature(1) .OR. L>ScatLogTemperature(NT))CYCLE
      IF(H>ScatChemicalCoordinate(NH))CYCLE
      IT(X)=MAX(1,Index1D(L,ScatLogTemperature,NT));IH(X)=MAX(1,Index1D(H,ScatChemicalCoordinate,NH))
      UT(X)=(L-ScatLogTemperature(IT(X)))/(ScatLogTemperature(IT(X)+1)-ScatLogTemperature(IT(X)))
      UH(X)=(H-ScatChemicalCoordinate(IH(X)))/(ScatChemicalCoordinate(IH(X)+1)-ScatChemicalCoordinate(IH(X)))
      IF(Mu(X)<0.0_DP)Swap(X)=1
    END DO
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE(X,C,S,V,F,Q) &
    !$OMP MAP(to:IT,IH,UT,UH,Swap,Active,PointIdx) MAP(tofrom:Phi,FailureCode)
#elif defined(WEAKLIB_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE(X,C,S,V,F,Q) &
    !$ACC COPYIN(IT,IH,UT,UH,Swap,Active,PointIdx) COPY(Phi,FailureCode)
#elif defined(WEAKLIB_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) PRIVATE(X,C,S,V,F,Q)
#endif
    DO A=1,NPoints
    DO J=1,NE
    DO I=1,NE
      IF(I>J)CYCLE
      X=PointIdx(A)
      Phi(I,J,:,X,:)=0.0_DP
      IF(.NOT.Active(X))CYCLE
      IF(IT(X)==0)THEN
#if defined(WEAKLIB_OMP_OL) || defined(WEAKLIB_OMP)
    !$OMP ATOMIC WRITE
#elif defined(WEAKLIB_OACC)
    !$ACC ATOMIC WRITE
#endif
        FailureCode=(INT(X-1,INT64)*NE+J-1)*NE+I
        CYCLE
      END IF
      V=0.0_DP
      DO C=1,MIN(3,NC)
        CALL LinearInterp2D_4DArray_2DAligned_Point(I,J,IT(X),IH(X),UT(X),UH(X), &
          0.0_DP,LogNumberKernel(:,:,:,:,C,ScatteringSlot(1)),V(C))
      END DO
      IF(NC==4)V(4)=V(3)+FourthCurrentRatio(1)*(V(2)-V(1))
      DO C=1,NC
        S=C
        IF(Swap(X)==1)S=MERGE(C+1,C-1,MOD(C,2)==1)
        Phi(I,J,C,X,1)=V(S)
        IF(NL<2)CYCLE
        Q=BiLinear(AngularRatio(I,J,IT(X),IH(X),S,ScatteringSlot(1)),AngularRatio(I,J,IT(X)+1,IH(X),S,ScatteringSlot(1)), &
          AngularRatio(I,J,IT(X),IH(X)+1,S,ScatteringSlot(1)),AngularRatio(I,J,IT(X)+1,IH(X)+1,S,ScatteringSlot(1)),UT(X),UH(X))
        Phi(I,J,C,X,2)=Q*V(S)
      END DO
    END DO
    END DO
    END DO
  END SUBROUTINE InterpolateElectronScatteringTable
  SUBROUTINE InterpolateMuonScatteringTable(T,Mu,Active,NPoints,Indices,Phi,FailureCode,MagnitudeScale)
    REAL(DP), INTENT(IN) :: T(:),Mu(:)
    LOGICAL, INTENT(IN) :: Active(:)
    INTEGER, INTENT(IN) :: NPoints
    INTEGER, INTENT(IN), OPTIONAL :: Indices(:)
    REAL(DP), INTENT(INOUT) :: Phi(:,:,:,:)
    REAL(DP),INTENT(IN) :: MagnitudeScale
    INTEGER(INT64), INTENT(OUT) :: FailureCode
    INTEGER :: IT(SIZE(T)),IH(SIZE(T)),Swap(SIZE(T)),PointIdx(NPoints),A,X,I,J,C,S,NE,NT,NH,NC,NL
    REAL(DP) :: UT(SIZE(T)),UH(SIZE(T)),L,H,V(4),F,Q,Eta,Xp,Xm,OccP,OccM,Z,Native,LogScale
    NE=SIZE(Phi,1);NC=4;NL=1
    NT=SIZE(ScatLogTemperature);NH=SIZE(ScatChemicalCoordinate);FailureCode=0_INT64
    IT=0;IH=0;Swap=0;UT=0.0_DP;UH=0.0_DP
    IF(PRESENT(Indices))THEN
      PointIdx(1:NPoints)=Indices(1:NPoints)
    ELSE
      DO A=1,NPoints
        PointIdx(A)=A
      END DO
    END IF
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE(X,L,H) &
    !$OMP MAP(to:T,Mu,Active,PointIdx) MAP(tofrom:IT,IH,UT,UH,Swap)
#elif defined(WEAKLIB_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE(X,L,H) COPYIN(T,Mu,Active,PointIdx) COPY(IT,IH,UT,UH,Swap)
#elif defined(WEAKLIB_OMP)
    !$OMP PARALLEL DO PRIVATE(X,L,H)
#endif
    DO A=1,NPoints
      X=PointIdx(A)
      IF(.NOT.Active(X))CYCLE
      IF(T(X)<=0.0_DP)CYCLE
      L=LOG(T(X));H=LOG(1.0_DP+ABS(Mu(X))/T(X))
      IF(L<ScatLogTemperature(1) .OR. L>ScatLogTemperature(NT))CYCLE
      IF(H>ScatChemicalCoordinate(NH))CYCLE
      IT(X)=MAX(1,Index1D(L,ScatLogTemperature,NT));IH(X)=MAX(1,Index1D(H,ScatChemicalCoordinate,NH))
      UT(X)=(L-ScatLogTemperature(IT(X)))/(ScatLogTemperature(IT(X)+1)-ScatLogTemperature(IT(X)))
      UH(X)=(H-ScatChemicalCoordinate(IH(X)))/(ScatChemicalCoordinate(IH(X)+1)-ScatChemicalCoordinate(IH(X)))
      IF(Mu(X)<0.0_DP)Swap(X)=1
    END DO
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE(X,C,S,V,F,Q,Eta,Xp,Xm,OccP,OccM,Z,Native,LogScale) &
    !$OMP MAP(to:T,Mu,IT,IH,UT,UH,Swap,Active,PointIdx) MAP(tofrom:Phi,FailureCode)
#elif defined(WEAKLIB_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE(X,C,S,V,F,Q,Eta,Xp,Xm,OccP,OccM,Z,Native,LogScale) &
    !$ACC COPYIN(T,Mu,IT,IH,UT,UH,Swap,Active,PointIdx) COPY(Phi,FailureCode)
#elif defined(WEAKLIB_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) PRIVATE(X,C,S,V,F,Q,Eta,Xp,Xm,OccP,OccM,Z,Native,LogScale)
#endif
    DO A=1,NPoints
    DO J=1,NE
    DO I=1,NE
      IF(I>J)CYCLE
      X=PointIdx(A)
      Phi(I,J,:,X)=0.0_DP
      IF(.NOT.Active(X))CYCLE
      IF(IT(X)==0)THEN
#if defined(WEAKLIB_OMP_OL) || defined(WEAKLIB_OMP)
    !$OMP ATOMIC WRITE
#elif defined(WEAKLIB_OACC)
    !$ACC ATOMIC WRITE
#endif
        FailureCode=(INT(X-1,INT64)*NE+J-1)*NE+I
        CYCLE
      END IF
      V=0.0_DP
      DO C=1,MIN(3,NC)
        CALL LinearInterp2D_4DArray_2DAligned_Point(I,J,IT(X),IH(X),UT(X),UH(X), &
          0.0_DP,LogNumberKernel(:,:,:,:,C,ScatteringSlot(2)),V(C))
      END DO
      IF(NC==4)V(4)=V(3)+FourthCurrentRatio(2)*(V(2)-V(1))
      Eta=ABS(Mu(X))/T(X)
      Xp=Eta-ScatEnergyOrigin(I,J,ScatteringSlot(2))/T(X);Xm=-Eta-ScatEnergyOrigin(I,J,ScatteringSlot(2))/T(X)
      Z=EXP(-ABS(Xp));OccP=MERGE(1.0_DP,Z,Xp>=0.0_DP)/(1.0_DP+Z)
      Z=EXP(-ABS(Xm));OccM=MERGE(1.0_DP,Z,Xm>=0.0_DP)/(1.0_DP+Z)
      F=OccP+OccM
      IF(MAX(Xp,Xm)< -600.0_DP)LogScale=MAX(Xp,Xm)+LOG(1.0_DP+EXP(-ABS(Xp-Xm)))
      DO S=1,SIZE(Phi,3)
        C=MERGE(3,4,MOD(S,2)==1)
        IF(S==3)C=1
        IF(S==4)C=2
        IF(Swap(X)==1)C=MERGE(C+1,C-1,MOD(C,2)==1)
        Native=F*V(C)
        IF(MAX(Xp,Xm)< -600.0_DP .AND. V(C)>0.0_DP)Native=EXP(LOG(V(C))+LogScale)
        Phi(I,J,S,X)=MagnitudeScale*Native
      END DO
    END DO
    END DO
    END DO
  END SUBROUTINE InterpolateMuonScatteringTable


  SUBROUTINE InterpolateElectronScatteringTable_Point( T, Mu, Phi, FailureCode, MagnitudeScale_Option )
    ! Single-point, device-callable and thread-safe electron scattering table
    ! lookup over the upper triangle (I <= J) of the energy grid.
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),       INTENT(in)           :: T, Mu
    REAL(DP),       INTENT(out)          :: Phi(:,:,:)
    INTEGER(INT64), INTENT(out)          :: FailureCode
    REAL(DP),       INTENT(in), OPTIONAL :: MagnitudeScale_Option

    INTEGER  :: IT, IH, Swap, I, J, C, S, NE, NT, NH, NC, Slot
    REAL(DP) :: UT, UH, OmT, OmH, w00, w10, w01, w11, L, H, V(4), ScaleVal
    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )

    Phi         = 0.0_DP
    FailureCode = 0_INT64
    NE = SIZE( Phi, 1 )
    NC = SIZE( Phi, 3 )
    NT = SIZE( ScatLogTemperature )
    NH = SIZE( ScatChemicalCoordinate )
    Slot = ScatteringSlot(1)

    ScaleVal = 1.0_DP
    IF ( PRESENT( MagnitudeScale_Option ) ) ScaleVal = MagnitudeScale_Option

    IF ( T <= 0.0_DP .OR. Slot == 0 ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF
    L = LOG( T )
    H = LOG( 1.0_DP + ABS( Mu ) / T )
    IF ( L < ScatLogTemperature(1) .OR. L > ScatLogTemperature(NT) .OR. H > ScatChemicalCoordinate(NH) ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF

    IT   = MAX( 1, Index1D( L, ScatLogTemperature, NT ) )
    IH   = MAX( 1, Index1D( H, ScatChemicalCoordinate, NH ) )
    UT   = ( L - ScatLogTemperature(IT) ) / ( ScatLogTemperature(IT+1) - ScatLogTemperature(IT) )
    UH   = ( H - ScatChemicalCoordinate(IH) ) / ( ScatChemicalCoordinate(IH+1) - ScatChemicalCoordinate(IH) )
    OmT  = 1.0_DP - UT
    OmH  = 1.0_DP - UH
    w00  = OmT * OmH * Ln10
    w10  = UT  * OmH * Ln10
    w01  = OmT * UH  * Ln10
    w11  = UT  * UH  * Ln10
    Swap = MERGE( 1, 0, Mu < 0.0_DP )

    DO J = 1, NE
      DO I = 1, J
        V = 0.0_DP
        DO C = 1, MIN( 3, NC )
          V(C) = EXP( w00 * LogNumberKernel(I,J,IT,  IH,  C,Slot) &
                    + w10 * LogNumberKernel(I,J,IT+1,IH,  C,Slot) &
                    + w01 * LogNumberKernel(I,J,IT,  IH+1,C,Slot) &
                    + w11 * LogNumberKernel(I,J,IT+1,IH+1,C,Slot) )
        END DO
        IF ( NC == 4 ) V(4) = V(3) + FourthCurrentRatio(1) * ( V(2) - V(1) )
        DO C = 1, NC
          S = C
          IF ( Swap == 1 ) S = MERGE( C + 1, C - 1, MOD( C, 2 ) == 1 )
          Phi(I,J,C) = ScaleVal * V(S)
        END DO
      END DO
    END DO
  END SUBROUTINE InterpolateElectronScatteringTable_Point


  SUBROUTINE InterpolateMuonScatteringTable_Point( T, Mu, Phi, FailureCode, MagnitudeScale )
    ! Single-point, device-callable and thread-safe muon scattering table
    ! lookup over the upper triangle (I <= J) of the energy grid.
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),       INTENT(in)  :: T, Mu, MagnitudeScale
    REAL(DP),       INTENT(out) :: Phi(:,:,:)
    INTEGER(INT64), INTENT(out) :: FailureCode

    INTEGER  :: IT, IH, Swap, I, J, C, S, NE, NT, NH, NS, Slot
    REAL(DP) :: UT, UH, OmT, OmH, w00, w10, w01, w11, L, H, V(4), F, Eta, InvT, Xp, Xm, OccP, OccM, Z, Native, LogScale
    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )

    Phi         = 0.0_DP
    FailureCode = 0_INT64
    NE = SIZE( Phi, 1 )
    NS = SIZE( Phi, 3 )
    NT = SIZE( ScatLogTemperature )
    NH = SIZE( ScatChemicalCoordinate )
    Slot = ScatteringSlot(2)

    IF ( T <= 0.0_DP .OR. Slot == 0 ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF
    L = LOG( T )
    H = LOG( 1.0_DP + ABS( Mu ) / T )
    IF ( L < ScatLogTemperature(1) .OR. L > ScatLogTemperature(NT) .OR. H > ScatChemicalCoordinate(NH) ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF

    IT   = MAX( 1, Index1D( L, ScatLogTemperature, NT ) )
    IH   = MAX( 1, Index1D( H, ScatChemicalCoordinate, NH ) )
    UT   = ( L - ScatLogTemperature(IT) ) / ( ScatLogTemperature(IT+1) - ScatLogTemperature(IT) )
    UH   = ( H - ScatChemicalCoordinate(IH) ) / ( ScatChemicalCoordinate(IH+1) - ScatChemicalCoordinate(IH) )
    OmT  = 1.0_DP - UT
    OmH  = 1.0_DP - UH
    w00  = OmT * OmH * Ln10
    w10  = UT  * OmH * Ln10
    w01  = OmT * UH  * Ln10
    w11  = UT  * UH  * Ln10
    Swap = MERGE( 1, 0, Mu < 0.0_DP )
    InvT = 1.0_DP / T
    Eta  = ABS( Mu ) * InvT

    DO J = 1, NE
      DO I = 1, J
        V = 0.0_DP
        DO C = 1, 3
          V(C) = EXP( w00 * LogNumberKernel(I,J,IT,  IH,  C,Slot) &
                    + w10 * LogNumberKernel(I,J,IT+1,IH,  C,Slot) &
                    + w01 * LogNumberKernel(I,J,IT,  IH+1,C,Slot) &
                    + w11 * LogNumberKernel(I,J,IT+1,IH+1,C,Slot) )
        END DO
        V(4) = V(3) + FourthCurrentRatio(2) * ( V(2) - V(1) )

        Xp   =  Eta - ScatEnergyOrigin(I,J,Slot) * InvT
        Xm   = -Eta - ScatEnergyOrigin(I,J,Slot) * InvT
        Z    = EXP( -ABS( Xp ) )
        OccP = MERGE( 1.0_DP, Z, Xp >= 0.0_DP ) / ( 1.0_DP + Z )
        Z    = EXP( -ABS( Xm ) )
        OccM = MERGE( 1.0_DP, Z, Xm >= 0.0_DP ) / ( 1.0_DP + Z )
        F    = OccP + OccM
        IF ( MAX( Xp, Xm ) < -600.0_DP ) THEN
          LogScale = MAX( Xp, Xm ) + LOG( 1.0_DP + EXP( -ABS( Xp - Xm ) ) )
        ELSE
          LogScale = 0.0_DP
        END IF

        DO S = 1, NS
          C = MERGE( 3, 4, MOD( S, 2 ) == 1 )
          IF ( S == 3 ) C = 1
          IF ( S == 4 ) C = 2
          IF ( Swap == 1 ) C = MERGE( C + 1, C - 1, MOD( C, 2 ) == 1 )
          Native = F * V(C)
          IF ( MAX( Xp, Xm ) < -600.0_DP .AND. V(C) > 0.0_DP ) Native = EXP( LOG( V(C) ) + LogScale )
          Phi(I,J,S) = MagnitudeScale * Native
        END DO
      END DO
    END DO
  END SUBROUTINE InterpolateMuonScatteringTable_Point


  SUBROUTINE LocateChargedLeptonScatteringCell_Point &
    ( iChannel, T, Mu, IT, IH, Swap, w00, w10, w01, w11, InvT, Eta, FailureCode )
    ! Single-point, device-callable cell locator for the electron (iChannel=1) or
    ! muon (iChannel=2) scattering table. Computes bilinear log-T / eta weights
    ! once per spatial point for parallel per-(I,J) pair interpolation.
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,        INTENT(in)  :: iChannel
    REAL(DP),       INTENT(in)  :: T, Mu
    INTEGER,        INTENT(out) :: IT, IH, Swap
    REAL(DP),       INTENT(out) :: w00, w10, w01, w11, InvT, Eta
    INTEGER(INT64), INTENT(out) :: FailureCode

    INTEGER  :: NT, NH, Slot
    REAL(DP) :: UT, UH, OmT, OmH, L, H
    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )

    IT          = 1
    IH          = 1
    Swap        = 0
    w00         = 0.0_DP
    w10         = 0.0_DP
    w01         = 0.0_DP
    w11         = 0.0_DP
    InvT        = 0.0_DP
    Eta         = 0.0_DP
    FailureCode = 0_INT64

    IF ( iChannel < 1 .OR. iChannel > 2 ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF
    NT   = SIZE( ScatLogTemperature )
    NH   = SIZE( ScatChemicalCoordinate )
    Slot = ScatteringSlot(iChannel)
    IF ( T <= 0.0_DP .OR. Slot == 0 ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF
    L = LOG( T )
    H = LOG( 1.0_DP + ABS( Mu ) / T )
    IF ( L < ScatLogTemperature(1) .OR. L > ScatLogTemperature(NT) &
         .OR. H > ScatChemicalCoordinate(NH) ) THEN
      FailureCode = 1_INT64
      RETURN
    END IF

    IT   = MAX( 1, Index1D( L, ScatLogTemperature, NT ) )
    IH   = MAX( 1, Index1D( H, ScatChemicalCoordinate, NH ) )
    UT   = ( L - ScatLogTemperature(IT) ) / ( ScatLogTemperature(IT+1) - ScatLogTemperature(IT) )
    UH   = ( H - ScatChemicalCoordinate(IH) ) / ( ScatChemicalCoordinate(IH+1) - ScatChemicalCoordinate(IH) )
    OmT  = 1.0_DP - UT
    OmH  = 1.0_DP - UH
    w00  = OmT * OmH * Ln10
    w10  = UT  * OmH * Ln10
    w01  = OmT * UH  * Ln10
    w11  = UT  * UH  * Ln10
    Swap = MERGE( 1, 0, Mu < 0.0_DP )
    InvT = 1.0_DP / T
    Eta  = ABS( Mu ) * InvT
  END SUBROUTINE LocateChargedLeptonScatteringCell_Point


  SUBROUTINE InterpolateChargedLeptonScatteringTable_Pair &
    ( iChannel, I, J, NS, IT, IH, Swap, w00, w10, w01, w11, InvT, Eta, MagnitudeScale, PhiPair )
    ! Single-(I,J) pair, device-callable interpolation from the electron (iChannel=1)
    ! or muon (iChannel=2) scattering table using precomputed cell weights from
    ! LocateChargedLeptonScatteringCell_Point. Requires 1 <= I <= J <= NE.
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iChannel, I, J, NS, IT, IH, Swap
    REAL(DP), INTENT(in)  :: w00, w10, w01, w11, InvT, Eta, MagnitudeScale
    REAL(DP), INTENT(out) :: PhiPair(NS)

    INTEGER  :: C, S, Slot
    REAL(DP) :: V(4), F, Xp, Xm, OccP, OccM, Z, Native, LogScale

    PhiPair = 0.0_DP
    Slot    = ScatteringSlot(iChannel)
    V       = 0.0_DP

    IF ( iChannel == 1 ) THEN
      DO C = 1, MIN( 3, NS )
        V(C) = EXP( w00 * LogNumberKernel(I,J,IT,  IH,  C,Slot) &
                  + w10 * LogNumberKernel(I,J,IT+1,IH,  C,Slot) &
                  + w01 * LogNumberKernel(I,J,IT,  IH+1,C,Slot) &
                  + w11 * LogNumberKernel(I,J,IT+1,IH+1,C,Slot) )
      END DO
      IF ( NS == 4 ) V(4) = V(3) + FourthCurrentRatio(1) * ( V(2) - V(1) )
      DO C = 1, NS
        S = C
        IF ( Swap == 1 ) S = MERGE( C + 1, C - 1, MOD( C, 2 ) == 1 )
        PhiPair(C) = MagnitudeScale * V(S)
      END DO
    ELSE
      DO C = 1, 3
        V(C) = EXP( w00 * LogNumberKernel(I,J,IT,  IH,  C,Slot) &
                  + w10 * LogNumberKernel(I,J,IT+1,IH,  C,Slot) &
                  + w01 * LogNumberKernel(I,J,IT,  IH+1,C,Slot) &
                  + w11 * LogNumberKernel(I,J,IT+1,IH+1,C,Slot) )
      END DO
      V(4) = V(3) + FourthCurrentRatio(2) * ( V(2) - V(1) )

      Xp   =  Eta - ScatEnergyOrigin(I,J,Slot) * InvT
      Xm   = -Eta - ScatEnergyOrigin(I,J,Slot) * InvT
      Z    = EXP( -ABS( Xp ) )
      OccP = MERGE( 1.0_DP, Z, Xp >= 0.0_DP ) / ( 1.0_DP + Z )
      Z    = EXP( -ABS( Xm ) )
      OccM = MERGE( 1.0_DP, Z, Xm >= 0.0_DP ) / ( 1.0_DP + Z )
      F    = OccP + OccM
      IF ( MAX( Xp, Xm ) < -600.0_DP ) THEN
        LogScale = MAX( Xp, Xm ) + LOG( 1.0_DP + EXP( -ABS( Xp - Xm ) ) )
      ELSE
        LogScale = 0.0_DP
      END IF

      DO S = 1, NS
        C = MERGE( 3, 4, MOD( S, 2 ) == 1 )
        IF ( S == 3 ) C = 1
        IF ( S == 4 ) C = 2
        IF ( Swap == 1 ) C = MERGE( C + 1, C - 1, MOD( C, 2 ) == 1 )
        Native = F * V(C)
        IF ( MAX( Xp, Xm ) < -600.0_DP .AND. V(C) > 0.0_DP ) Native = EXP( LOG( V(C) ) + LogScale )
        PhiPair(S) = MagnitudeScale * Native
      END DO
    END IF
  END SUBROUTINE InterpolateChargedLeptonScatteringTable_Pair
END MODULE wlChargedLeptonScatteringTableModule
