MODULE wlLeptonicOpacityTableIOModule
  USE wlKindModule, ONLY: DP
  USE wlInterpolationUtilitiesModule, ONLY: Index1D,BiLinear
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE wlEOSConstantsModule, ONLY: me,mmu,hbarc,Gw_MeV,Vud,sin2W
  USE wlLeptonicTableSourceModule
  USE wlLeptonicOpacityTableModule, ONLY: PrepareMixedLeptonTables,FinalizeMixedLeptonTables
  USE wlChargedLeptonScatteringTableModule, ONLY: PrepareChargedLeptonScatteringTables,FinalizeChargedLeptonScatteringTables
  USE HDF5
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: ReadLeptonicOpacityTables,FinalizeLeptonicOpacityTables,GetLoadedLeptonicTables
  ! Family order used by table selection and readiness. Charge/direction
  ! channels remain owned by the corresponding physical kernel mapping.
  INTEGER, PARAMETER, PUBLIC :: nLeptonicTableProcesses = 5
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_NES = 1
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_NMS = 2
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_LFE = 3
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_LFC = 4
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_IMD = 5
CONTAINS
  SUBROUTINE GetLoadedLeptonicTables(Loaded,EnergyCount)
    LOGICAL,INTENT(OUT) :: Loaded(nLeptonicTableProcesses)
    INTEGER,INTENT(OUT) :: EnergyCount
    Loaded=LeptonicTablesReady .AND. SourceFields([4,8,12,13,14])>0
    EnergyCount=0
    IF(ANY(Loaded))EnergyCount=MAXVAL(SourceShape(1,:),MASK=SourceFields>0)
  END SUBROUTINE GetLoadedLeptonicTables

  SUBROUTINE FinalizeLeptonicOpacityTables
    CALL FinalizeChargedLeptonScatteringTables
    CALL FinalizeMixedLeptonTables
    CALL FinalizeLeptonicTableSource
  END SUBROUTINE FinalizeLeptonicOpacityTables
  SUBROUTINE ReadLeptonicOpacityTables(FileNames,Status,EnergyNodes_Option,Wanted_Option)
    LOGICAL, INTENT(IN), OPTIONAL :: Wanted_Option(5)
    CHARACTER(*), INTENT(IN) :: FileNames(3)
    INTEGER, INTENT(OUT) :: Status
    REAL(DP), INTENT(IN), OPTIONAL :: EnergyNodes_Option(:)
    INTEGER(HID_T) :: FileID,ValueSet,FileIDs(3),SlotFileIDs(SourceSlotCount)
    INTEGER(HSIZE_T) :: ValueDims(1)
    INTEGER,PARAMETER :: Slots(5)=[4,8,12,13,14],FileGroup(5)=[1,1,2,2,3]
    CHARACTER(3),PARAMETER :: Processes(5)=[CHARACTER(3)::'NES','NMS','LFE','LFC','IMD']
    INTEGER :: Error,J,K,O,N,Version,First,G,FileVersion
    LOGICAL :: Wanted(5)
    INTEGER(INT64) :: Expected,DataOffset
    INTEGER, ALLOCATABLE :: IV(:)
    INTEGER(INT64), ALLOCATABLE :: IV8(:)
    REAL(DP), ALLOCATABLE :: RV(:)
    REAL(DP) :: Constants(6)

    Status=1
    FileIDs=-1;SlotFileIDs=-1;Version=0
    Wanted=.TRUE.
    IF(PRESENT(Wanted_Option))Wanted=Wanted_Option
    CALL FinalizeLeptonicOpacityTables
    IF(.NOT.ANY(Wanted))THEN
      CALL MarkLeptonicTablesReady
      Status=0
      RETURN
    END IF
    CALL h5open_f(Error)
    IF(Error/=0)RETURN
    DO G=1,3
      IF(.NOT.ANY(Wanted .AND. FileGroup==G))CYCLE
      IF(LEN_TRIM(FileNames(G))==0)GOTO 900
      CALL h5fopen_f(TRIM(FileNames(G)),H5F_ACC_RDONLY_F,FileIDs(G),Error)
      IF(Error/=0)GOTO 900
      FileID=FileIDs(G)
      CALL ReadIntegers('Version',IV)
      IF(Error/=0)GOTO 900
      IF(SIZE(IV)/=1)GOTO 900
      FileVersion=IV(1)
      IF(FileVersion/=2 .AND. FileVersion/=3)GOTO 900
      IF(Version/=0 .AND. FileVersion/=Version)GOTO 900
      Version=FileVersion
      CALL ReadReals('Constants',RV)
      IF(Error/=0)GOTO 900
      IF(SIZE(RV)/=6)GOTO 900
      Constants=[me,mmu,hbarc,Gw_MeV,Vud,sin2W]
      IF(ANY(ABS(RV-Constants)>32.0_DP*EPSILON(1.0_DP)*ABS(Constants)))GOTO 900
    END DO
    First=FINDLOC(Wanted,.TRUE.,DIM=1)
    FileID=FileIDs(FileGroup(First))
    DO J=1,5
      SlotFileIDs(Slots(J))=FileIDs(FileGroup(J))
      IF(Version==2 .AND. Wanted(J))THEN
        IF(TRIM(FileNames(FileGroup(J)))/=TRIM(FileNames(FileGroup(First))))GOTO 900
      END IF
    END DO
    IF(Version==3)THEN
      CALL ReadSeparatedHeader
      IF(Error/=0)GOTO 900
    ELSE
    CALL ReadIntegers('Shape',IV)
    IF(Error/=0)GOTO 900
    IF(SIZE(IV)/=4*SourceSlotCount)GOTO 900
    SourceShape=RESHAPE(IV,SHAPE(SourceShape))
    CALL ReadIntegers('Fields',IV)
    IF(Error/=0)GOTO 900
    IF(SIZE(IV)/=SourceSlotCount)GOTO 900
    SourceFields=IV
    CALL ReadIntegers('Mode',IV)
    IF(Error/=0)GOTO 900
    IF(SIZE(IV)/=SourceSlotCount)GOTO 900
    SourceMode=IV
    CALL ReadIntegers('ExactAxes',IV)
    IF(Error/=0)GOTO 900
    IF(SIZE(IV)/=SourceSlotCount)GOTO 900
    SourceExactAxes=IV
    CALL ReadIntegers('AxisOffset',IV)
    IF(Error/=0)GOTO 900
    IF(SIZE(IV)/=4*SourceSlotCount)GOTO 900
    SourceAxisOffset=RESHAPE(IV,SHAPE(SourceAxisOffset))
    CALL ReadOffsets('DataOffset',IV8)
    IF(Error/=0)GOTO 900
    IF(SIZE(IV8)/=SourceSlotCount)GOTO 900
    SourceOffset=IV8
    END IF
    IF(Version==2)THEN
    CALL ReadReals('Axes',SourceAxes)
    IF(Error/=0)GOTO 900
    IF(ANY(.NOT.IEEE_IS_FINITE(SourceAxes)))GOTO 900
    CALL Dataset('Values',ValueSet,ValueDims)
    IF(Error/=0)GOTO 900
    CALL h5dclose_f(ValueSet,Error)
    IF(Error/=0)GOTO 900
    END IF
    IF(ANY(.NOT.IEEE_IS_FINITE(SourceAxes)))GOTO 900
    DO J=1,5
      IF(.NOT.Wanted(J))SourceFields(Slots(J))=0
    END DO
    DO J=1,SourceSlotCount
      IF(SourceFields(J)==0)CYCLE
      IF(ANY(SourceShape(:,J)<2))GOTO 900
      IF(SourceMode(J)<SourceLinear .OR. SourceMode(J)>SourceNeutralKernel)GOTO 900
      IF(J==4 .OR. J==8)THEN
        IF(SourceFields(J)/=6 .OR. SourceMode(J)/=SourceNeutralKernel)GOTO 900
      ELSE
        IF(J<12 .OR. J>14 .OR. SourceFields(J)/=2 .OR. SourceMode(J)/=SourceLogPrimitive)GOTO 900
      END IF
      Expected=SourceFields(J)
      DO K=1,4
        ! Guard integer multiplication before computing packed addresses.
        IF(SourceShape(K,J)>HUGE(Expected)/Expected)GOTO 900
        Expected=Expected*SourceShape(K,J)
        O=SourceAxisOffset(K,J);N=SourceShape(K,J)
        IF(O<1 .OR. O>SIZE(SourceAxes)-N+1)GOTO 900
        IF(ANY(SourceAxes(O+1:O+N-1)<=SourceAxes(O:O+N-2)))GOTO 900
      END DO
      DataOffset=SourceOffset(J)
      IF(Version==2)THEN
        IF(DataOffset<1 .OR. DataOffset>INT(ValueDims(1),INT64)-Expected+1)GOTO 900
      END IF
    END DO
    IF(PRESENT(Wanted_Option))THEN
      IF(ANY(Wanted .AND. SourceFields(Slots)==0))GOTO 900
    END IF
    IF(ALL(SourceFields==0))GOTO 900
    IF(PRESENT(EnergyNodes_Option))THEN
      CALL ReadAlignedValues(SlotFileIDs,EnergyNodes_Option,Error)
    ELSE IF(Version==3)THEN
      First=FINDLOC(SourceFields>0,.TRUE.,DIM=1)
      O=SourceAxisOffset(1,First);N=SourceShape(1,First)
      RV=EXP(SourceAxes(O:O+N-1))
      CALL ReadAlignedValues(SlotFileIDs,RV,Error)
    ELSE
      First=FINDLOC(SourceFields>0,.TRUE.,DIM=1)
      O=SourceAxisOffset(1,First);N=SourceShape(1,First)
      RV=EXP(SourceAxes(O:O+N-1))
      CALL ReadAlignedValues(SlotFileIDs,RV,Error)
    END IF
    IF(Error/=0)GOTO 900
    IF(ANY(.NOT.IEEE_IS_FINITE(SourceValues)))GOTO 900
    CALL CloseFiles
    IF(Error/=0)GOTO 910
    CALL PrepareMixedLeptonTables(Error)
    IF(Error/=0)GOTO 910
    CALL PrepareChargedLeptonScatteringTables(Error)
    IF(Error/=0)GOTO 910
    CALL MarkLeptonicTablesReady
    CALL ReleaseLeptonicSourceData
    Status=0
    RETURN
900 CONTINUE
    CALL CloseFiles
910 CONTINUE
    CALL FinalizeLeptonicOpacityTables
  CONTAINS
    SUBROUTINE CloseFiles
      INTEGER :: I,CloseError
      DO I=1,3
        IF(FileIDs(I)<0)CYCLE
        CALL h5fclose_f(FileIDs(I),CloseError)
        IF(CloseError/=0)Error=CloseError
        FileIDs(I)=-1
      END DO
    END SUBROUTINE CloseFiles
    SUBROUTINE ReadSeparatedHeader
      INTEGER :: I,J,K,N,A,ProcessRank,CloseError
      INTEGER(HID_T) :: DS,SP
      INTEGER(HSIZE_T) :: Dims(5),MaxDims(5)
      REAL(DP),ALLOCATABLE :: Axis(:)
      CHARACTER(18),PARAMETER :: Axes(4)=[CHARACTER(18)::'LogEnergy1','LogEnergy2','LogTemperature','ShiftedDegeneracy']
      LOGICAL :: Exists
      SourceFields=0;SourceShape=0;SourceMode=0;SourceAxisOffset=0;SourceOffset=0
      ALLOCATE(SourceAxes(0))
      A=0;DataOffset=1
      DO I=1,5
        IF(.NOT.Wanted(I))CYCLE
        FileID=FileIDs(FileGroup(I))
        CALL h5lexists_f(FileID,'Tables/'//TRIM(Processes(I)),Exists,Error)
        IF(Error/=0)RETURN
        IF(.NOT.Exists)THEN
          IF(PRESENT(Wanted_Option))THEN
            Error=1;RETURN
          END IF
          CYCLE
        END IF
        J=Slots(I)
        CALL h5dopen_f(FileID,'Tables/'//TRIM(Processes(I))//'/Values',DS,Error)
        IF(Error/=0)RETURN
        CALL h5dget_space_f(DS,SP,Error)
        IF(Error/=0)RETURN
        CALL h5sget_simple_extent_ndims_f(SP,ProcessRank,Error)
        IF(Error/=0)RETURN
        IF(ProcessRank/=5)THEN
          Error=1;RETURN
        END IF
        CALL h5sget_simple_extent_dims_f(SP,Dims,MaxDims,Error)
        CALL h5sclose_f(SP,CloseError);CALL h5dclose_f(DS,CloseError)
        IF(Error<0)RETURN
        Error=0
        SourceFields(J)=INT(Dims(1));SourceShape(:,J)=INT(Dims(2:5))
        CALL ReadIntegers('Tables/'//TRIM(Processes(I))//'/Mode',IV)
        IF(Error/=0)RETURN
        IF(SIZE(IV)/=1)THEN
          Error=1;RETURN
        END IF
        SourceMode(J)=IV(1)
        DO K=1,4
          CALL ReadReals('Tables/'//TRIM(Processes(I))//'/'//TRIM(Axes(K)),Axis)
          IF(Error/=0)RETURN
          N=SIZE(Axis)
          IF(N/=SourceShape(K,J))THEN
            Error=1;RETURN
          END IF
          SourceAxisOffset(K,J)=A+1;A=A+N
          SourceAxes=[SourceAxes,Axis]
        END DO
        SourceOffset(J)=DataOffset
        Expected=INT(SourceFields(J),INT64)*PRODUCT(INT(SourceShape(:,J),INT64))
        IF(Expected>HUGE(DataOffset)-DataOffset)THEN
          Error=1;RETURN
        END IF
        DataOffset=DataOffset+Expected
      END DO
      Error=0
    END SUBROUTINE ReadSeparatedHeader
    SUBROUTINE Dataset(Name,Dset,Dims)
      CHARACTER(*), INTENT(IN) :: Name
      INTEGER(HID_T), INTENT(OUT) :: Dset
      INTEGER(HSIZE_T), INTENT(OUT) :: Dims(1)
      INTEGER(HID_T) :: Space
      INTEGER(HSIZE_T) :: MaxDims(1)
      INTEGER :: ProcessRank,CloseError
      CALL h5dopen_f(FileID,Name,Dset,Error)
      IF(Error/=0)RETURN
      CALL h5dget_space_f(Dset,Space,Error)
      IF(Error/=0)RETURN
      CALL h5sget_simple_extent_ndims_f(Space,ProcessRank,Error)
      IF(Error==0 .AND. ProcessRank==1)THEN
        CALL h5sget_simple_extent_dims_f(Space,Dims,MaxDims,Error)
        IF(Error>=0)Error=0
      ELSE
        Error=-1
      END IF
      CALL h5sclose_f(Space,CloseError)
    END SUBROUTINE Dataset
    SUBROUTINE ReadIntegers(Name,V)
      CHARACTER(*), INTENT(IN) :: Name
      INTEGER, ALLOCATABLE, INTENT(OUT) :: V(:)
      INTEGER(HID_T) :: Dset
      INTEGER(HSIZE_T) :: Dims(1)
      INTEGER :: CloseError
      CALL Dataset(Name,Dset,Dims)
      IF(Error/=0)RETURN
      ALLOCATE(V(Dims(1)))
      CALL h5dread_f(Dset,H5T_NATIVE_INTEGER,V,Dims,Error)
      CALL h5dclose_f(Dset,CloseError)
    END SUBROUTINE ReadIntegers
    SUBROUTINE ReadOffsets(Name,V)
      CHARACTER(*), INTENT(IN) :: Name
      INTEGER(INT64), ALLOCATABLE, INTENT(OUT) :: V(:)
      INTEGER(HID_T) :: Dset,MemoryType
      INTEGER(HSIZE_T) :: Dims(1)
      INTEGER :: CloseError
      CALL Dataset(Name,Dset,Dims)
      IF(Error/=0)RETURN
      ALLOCATE(V(Dims(1)))
      MemoryType=h5kind_to_type(INT64,H5_INTEGER_KIND)
      CALL h5dread_f(Dset,MemoryType,V,Dims,Error)
      CALL h5dclose_f(Dset,CloseError)
    END SUBROUTINE ReadOffsets
    SUBROUTINE ReadReals(Name,V)
      CHARACTER(*), INTENT(IN) :: Name
      REAL(DP), ALLOCATABLE, INTENT(OUT) :: V(:)
      INTEGER(HID_T) :: Dset
      INTEGER(HSIZE_T) :: Dims(1)
      INTEGER :: CloseError
      CALL Dataset(Name,Dset,Dims)
      IF(Error/=0)RETURN
      ALLOCATE(V(Dims(1)))
      CALL h5dread_f(Dset,H5T_NATIVE_DOUBLE,V,Dims,Error)
      CALL h5dclose_f(Dset,CloseError)
    END SUBROUTINE ReadReals
  END SUBROUTINE ReadLeptonicOpacityTables

  ! Read bounded chunks of source energy planes and retain only the
  ! simulation energy grid. The unaligned full table is never uploaded.
  SUBROUTINE ReadAlignedValues(FileIDs,Energies,Status)
    INTEGER(HID_T), INTENT(IN) :: FileIDs(SourceSlotCount)
    REAL(DP), INTENT(IN) :: Energies(:)
    INTEGER, INTENT(OUT) :: Status
    INTEGER :: InputShape(4,SourceSlotCount),InputAxes(4,SourceSlotCount)
    INTEGER(INT64) :: InputOffset(SourceSlotCount),Total,Plane,First,NPlanes,Base,Dest
    REAL(DP), ALLOCATABLE :: OldAxes(:),NewAxes(:),LogEnergy(:),Chunk(:),U1(:),U2(:)
    INTEGER, ALLOCATABLE :: I1(:),I2(:)
    INTEGER(HID_T) :: Dset,Space,Memory,FileID
    INTEGER(HSIZE_T) :: Start(1),EntryCount(1),Start5(5),Count5(5)
    LOGICAL :: Packed
    CHARACTER(3) :: Process
    INTEGER :: J,K,O,N,NE,NA,MaxChunk,ThisChunk,C,IE1,IE2,A,B,F,II,JJ,CloseError
    REAL(DP) :: W1,W2,Value,SumValue,LMax,Corner(2,2)
    LOGICAL :: ActiveCorner(2,2)
    LOGICAL :: Closed
    Status=1;NE=SIZE(Energies)
    IF(NE<2 .OR. ANY(.NOT.IEEE_IS_FINITE(Energies)))RETURN
    IF(ANY(Energies<=0.0_DP))RETURN
    IF(ANY(Energies(2:)<=Energies(:NE-1)))RETURN
    ALLOCATE( LogEnergy(SIZE(Energies)) )
    LogEnergy=LOG(Energies)
    InputShape=SourceShape;InputAxes=SourceAxisOffset;InputOffset=SourceOffset
    OldAxes=SourceAxes
    Total=0_INT64;NA=0
    DO J=1,SourceSlotCount
      IF(SourceFields(J)==0)CYCLE
      DO K=1,4
        N=InputShape(K,J)
        IF(K==1 .OR. (J>=4 .AND. K==2))N=NE
        SourceShape(K,J)=N
        SourceAxisOffset(K,J)=NA+1;NA=NA+N
      END DO
      SourceOffset(J)=Total+1
      Plane=INT(SourceFields(J),INT64)
      DO K=1,4
        IF(SourceShape(K,J)>HUGE(Plane)/Plane)RETURN
        Plane=Plane*SourceShape(K,J)
      END DO
      IF(Plane>HUGE(Total)-Total)RETURN
      Total=Total+Plane
    END DO
    ALLOCATE(NewAxes(NA))
    DO J=1,SourceSlotCount
      IF(SourceFields(J)==0)CYCLE
      DO K=1,4
        O=SourceAxisOffset(K,J);N=SourceShape(K,J)
        IF(K==1 .OR. (J>=4 .AND. K==2))THEN
          NewAxes(O:O+N-1)=LogEnergy
        ELSE
          NewAxes(O:O+N-1)=OldAxes(InputAxes(K,J):InputAxes(K,J)+N-1)
        END IF
      END DO
    END DO
    CALL MOVE_ALLOC(NewAxes,SourceAxes)
    ALLOCATE(SourceValues(Total))
    DO J=1,SourceSlotCount
      IF(SourceFields(J)==0)CYCLE
      FileID=FileIDs(J)
      CALL h5lexists_f(FileID,'Values',Packed,Status)
      IF(Status/=0)RETURN
      IF(Packed)THEN
        CALL h5dopen_f(FileID,'Values',Dset,Status)
      ELSE
        SELECT CASE(J)
        CASE(4);Process='NES'
        CASE(8);Process='NMS'
        CASE(12);Process='LFE'
        CASE(13);Process='LFC'
        CASE(14);Process='IMD'
        CASE DEFAULT
          Status=1;RETURN
        END SELECT
        CALL h5dopen_f(FileID,'Tables/'//Process//'/Values',Dset,Status)
      END IF
      IF(Status/=0)RETURN
      CALL h5dget_space_f(Dset,Space,Status)
      IF(Status/=0)THEN
        CALL h5dclose_f(Dset,CloseError);RETURN
      END IF
      ALLOCATE(I1(NE),U1(NE),I2(SourceShape(2,J)),U2(SourceShape(2,J)))
      O=InputAxes(1,J);N=InputShape(1,J)
      CALL EnergyMap(OldAxes(O:O+N-1),LogEnergy,I1,U1,Status)
      IF(Status/=0)EXIT
      IF(J>=4)THEN
        O=InputAxes(2,J);N=InputShape(2,J)
        CALL EnergyMap(OldAxes(O:O+N-1),LogEnergy,I2,U2,Status)
        IF(Status/=0)EXIT
      ELSE
        DO K=1,SIZE(I2)
          I2(K)=K
        END DO
        U2=0.0_DP
      END IF
      Plane=INT(SourceFields(J),INT64)*InputShape(1,J)*InputShape(2,J)
      NPlanes=INT(InputShape(3,J),INT64)*InputShape(4,J)
      MaxChunk=INT(MAX(1_INT64,MIN(NPlanes,2097152_INT64/Plane)))
      ALLOCATE(Chunk(Plane*MaxChunk))
      First=0_INT64
      DO WHILE(First<NPlanes)
        ThisChunk=INT(MIN(INT(MaxChunk,INT64),NPlanes-First))
        IF(Packed)THEN
          Start(1)=InputOffset(J)-1+First*Plane;EntryCount(1)=Plane*ThisChunk
          CALL h5sselect_hyperslab_f(Space,H5S_SELECT_SET_F,Start,EntryCount,Status)
        ELSE
          ThisChunk=MIN(ThisChunk,InputShape(3,J)-INT(MOD(First,INT(InputShape(3,J),INT64))))
          Start5=[0_HSIZE_T,0_HSIZE_T,0_HSIZE_T,MOD(First,INT(InputShape(3,J),HSIZE_T)),First/InputShape(3,J)]
          Count5=[INT(SourceFields(J),HSIZE_T),INT(InputShape(1,J),HSIZE_T),INT(InputShape(2,J),HSIZE_T),INT(ThisChunk,HSIZE_T),1_HSIZE_T]
          EntryCount(1)=Plane*ThisChunk
          CALL h5sselect_hyperslab_f(Space,H5S_SELECT_SET_F,Start5,Count5,Status)
        END IF
        IF(Status/=0)EXIT
        CALL h5screate_simple_f(1,EntryCount,Memory,Status)
        IF(Status/=0)EXIT
        CALL h5dread_f(Dset,H5T_NATIVE_DOUBLE,Chunk,EntryCount,Status, &
          mem_space_id=Memory,file_space_id=Space)
        CALL h5sclose_f(Memory,CloseError)
        IF(Status/=0)EXIT
        IF(ANY(.NOT.IEEE_IS_FINITE(Chunk(:EntryCount(1)))))THEN
          Status=1;EXIT
        END IF
        DO C=1,ThisChunk
        DO IE2=1,SourceShape(2,J)
        DO IE1=1,NE
          Dest=SourceOffset(J)+INT(SourceFields(J),INT64) &
            *((IE1-1)+INT(NE,INT64)*((IE2-1)+INT(SourceShape(2,J),INT64)*(First+C-1)))
          DO F=1,SourceFields(J)
            Corner=0.0_DP;ActiveCorner=.FALSE.;Closed=.FALSE.
            DO B=0,1
              W2=MERGE(U2(IE2),1.0_DP-U2(IE2),B==1)
              IF(W2==0.0_DP)CYCLE
              JJ=I2(IE2)+B
              DO A=0,1
                W1=MERGE(U1(IE1),1.0_DP-U1(IE1),A==1)
                IF(W1==0.0_DP)CYCLE
                II=I1(IE1)+A
                Base=F+INT(SourceFields(J),INT64) &
                  *((II-1)+INT(InputShape(1,J),INT64)*(JJ-1))+INT(C-1,INT64)*Plane
                Value=Chunk(Base)
                IF(Value<=-0.5_DP*HUGE(1.0_DP))THEN
                  Closed=.TRUE.
                ELSE
                  Corner(A+1,B+1)=Value
                  ActiveCorner(A+1,B+1)=.TRUE.
                END IF
              END DO
            END DO
            SumValue=-HUGE(1.0_DP)
            IF(.NOT.Closed)THEN
              IF(SourceMode(J)==SourceNeutralKernel)THEN
                LMax=MAXVAL(Corner,MASK=ActiveCorner)
                DO B=1,2
                DO A=1,2
                  IF(ActiveCorner(A,B))Corner(A,B)=EXP(Corner(A,B)-LMax)
                END DO
                END DO
              END IF
              SumValue=BiLinear(Corner(1,1),Corner(2,1),Corner(1,2),Corner(2,2),U1(IE1),U2(IE2))
              IF(SourceMode(J)==SourceNeutralKernel)SumValue=LMax+LOG(SumValue)
            END IF
            SourceValues(Dest+F-1)=MERGE(-HUGE(1.0_DP),SumValue,Closed)
          END DO
        END DO
        END DO
        END DO
        First=First+ThisChunk
      END DO
      DEALLOCATE(Chunk,I1,U1,I2,U2)
      CALL h5sclose_f(Space,CloseError)
      CALL h5dclose_f(Dset,CloseError)
      IF(Status/=0)EXIT
    END DO
  END SUBROUTINE ReadAlignedValues

  SUBROUTINE EnergyMap(Axis,X,TableIndex,Weight,Status)
    REAL(DP), INTENT(IN) :: Axis(:),X(:)
    INTEGER, INTENT(OUT) :: TableIndex(:),Status
    REAL(DP), INTENT(OUT) :: Weight(:)
    INTEGER :: J,L
    REAL(DP) :: V,Tol
    Status=1
    DO J=1,SIZE(X)
      Tol=32.0_DP*EPSILON(1.0_DP)*MAX(1.0_DP,ABS(X(J)))
      IF(X(J)<Axis(1)-Tol .OR. X(J)>Axis(SIZE(Axis))+Tol)RETURN
      V=MIN(MAX(X(J),Axis(1)),Axis(SIZE(Axis)))
      L=MAX(1,Index1D(V,Axis,SIZE(Axis)))
      TableIndex(J)=L;Weight(J)=(V-Axis(L))/(Axis(L+1)-Axis(L))
    END DO
    Status=0
  END SUBROUTINE EnergyMap
END MODULE wlLeptonicOpacityTableIOModule
