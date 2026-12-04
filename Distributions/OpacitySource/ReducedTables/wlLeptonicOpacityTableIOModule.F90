MODULE wlLeptonicOpacityTableIOModule

  USE wlKindModule, ONLY: &
    DP
  USE wlInterpolationUtilitiesModule, ONLY: &
    Index1D, &
    BiLinear
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: &
    IEEE_IS_FINITE
  USE wlEOSConstantsModule, ONLY: &
    me, &
    mmu, &
    hbarc, &
    Gw_MeV, &
    Vud, &
    sin2W
  USE wlLeptonicTableSourceModule
  USE wlLeptonicOpacityTableModule, ONLY: &
    PrepareMixedLeptonTables, &
    FinalizeMixedLeptonTables
  USE wlChargedLeptonScatteringTableModule, ONLY: &
    PrepareChargedLeptonScatteringTables, &
    FinalizeChargedLeptonScatteringTables
  USE HDF5

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ReadLeptonicOpacityTables
  PUBLIC :: FinalizeLeptonicOpacityTables
  PUBLIC :: GetLoadedLeptonicTables

  ! Family order used by table selection and readiness. Charge/direction
  ! channels remain owned by the corresponding physical kernel mapping.
  INTEGER, PARAMETER, PUBLIC :: nLeptonicTableProcesses = 5
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_NES = 1
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_NMS = 2
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_LFE = 3
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_LFC = 4
  INTEGER, PARAMETER, PUBLIC :: iLeptonicTable_IMD = 5

CONTAINS


  LOGICAL FUNCTION AllFinite1D( Values )

    ! Scalar finiteness check avoiding large stack temporaries from
    ! elemental IEEE_IS_FINITE on multi-hundred-MB table buffers.
    REAL(DP), INTENT(in) :: Values(:)
    INTEGER(INT64) :: i

    AllFinite1D = .TRUE.
    DO i = 1_INT64, SIZE( Values, KIND = INT64 )
      IF ( .NOT. IEEE_IS_FINITE( Values(i) ) ) THEN
        AllFinite1D = .FALSE.
        RETURN
      END IF
    END DO

  END FUNCTION AllFinite1D


  SUBROUTINE GetLoadedLeptonicTables( Loaded, EnergyCount )

    LOGICAL, INTENT(out) :: Loaded(nLeptonicTableProcesses)
    INTEGER, INTENT(out) :: EnergyCount

    Loaded = LeptonicTablesReady .AND. ( SourceFields([4, 8, 12, 13, 14]) > 0 )
    EnergyCount = 0
    IF ( ANY( Loaded ) ) &
      EnergyCount = MAXVAL( SourceShape(1,:), MASK = ( SourceFields > 0 ) )

  END SUBROUTINE GetLoadedLeptonicTables


  SUBROUTINE FinalizeLeptonicOpacityTables

    CALL FinalizeChargedLeptonScatteringTables
    CALL FinalizeMixedLeptonTables
    CALL FinalizeLeptonicTableSource

  END SUBROUTINE FinalizeLeptonicOpacityTables


  SUBROUTINE ReadLeptonicOpacityTables &
    ( FileNames, Status, EnergyNodes_Option, Wanted_Option )

    CHARACTER(*), INTENT(in)           :: FileNames(3)
    INTEGER,      INTENT(out)          :: Status
    REAL(DP),     INTENT(in), OPTIONAL :: EnergyNodes_Option(:)
    LOGICAL,      INTENT(in), OPTIONAL :: Wanted_Option(5)

    INTEGER,      PARAMETER :: Slots(5)     = [ 4, 8, 12, 13, 14 ]
    INTEGER,      PARAMETER :: FileGroup(5) = [ 1, 1, 2, 2, 3 ]
    CHARACTER(3), PARAMETER :: Processes(5) = [ CHARACTER(3) :: 'NES', 'NMS', 'LFE', 'LFC', 'IMD' ]

    INTEGER(HID_T)   :: FileID, ValueSet, FileIDs(3), SlotFileIDs(SourceSlotCount)
    INTEGER(HSIZE_T) :: ValueDims(1)
    INTEGER          :: Error, iSlot, iAxis, iGroup, AxisOffset, AxisSize
    INTEGER          :: Version, FileVersion, FirstSlot
    LOGICAL          :: Wanted(5)
    INTEGER(INT64)   :: Expected, DataOffset
    INTEGER,        ALLOCATABLE :: IV(:)
    INTEGER(INT64), ALLOCATABLE :: IV8(:)
    REAL(DP),       ALLOCATABLE :: RV(:)
    REAL(DP)         :: Constants(6)

    Status      = 1
    FileIDs     = -1
    SlotFileIDs = -1
    Version     = 0
    Wanted      = .TRUE.
    IF ( PRESENT( Wanted_Option ) ) Wanted = Wanted_Option

    CALL FinalizeLeptonicOpacityTables
    IF ( .NOT. ANY( Wanted ) ) THEN
      CALL MarkLeptonicTablesReady
      Status = 0
      RETURN
    END IF

    CALL h5open_f( Error )
    IF ( Error /= 0 ) RETURN

    CALL LoadLeptonicTables( Error )
    IF ( Error /= 0 ) THEN
      CALL CloseFiles
      CALL FinalizeLeptonicOpacityTables
      RETURN
    END IF

    CALL CloseFiles
    IF ( Error /= 0 ) THEN
      CALL FinalizeLeptonicOpacityTables
      RETURN
    END IF

    CALL PrepareMixedLeptonTables( Error )
    IF ( Error /= 0 ) THEN
      CALL FinalizeLeptonicOpacityTables
      RETURN
    END IF

    CALL PrepareChargedLeptonScatteringTables( Error )
    IF ( Error /= 0 ) THEN
      CALL FinalizeLeptonicOpacityTables
      RETURN
    END IF

    CALL MarkLeptonicTablesReady
    CALL ReleaseLeptonicSourceData
    Status = 0

  CONTAINS


    SUBROUTINE LoadLeptonicTables( LoadError )

      ! Structured HDF5 table loader (zero GOTOs). Returns LoadError = 0
      ! only when all requested v2/v3 headers, axes, and aligned values pass.
      INTEGER, INTENT(out) :: LoadError

      LoadError = 1
      DO iGroup = 1, 3
        IF ( .NOT. ANY( Wanted .AND. ( FileGroup == iGroup ) ) ) CYCLE
        IF ( LEN_TRIM( FileNames(iGroup) ) == 0 ) RETURN
        CALL h5fopen_f( TRIM( FileNames(iGroup) ), H5F_ACC_RDONLY_F, FileIDs(iGroup), Error )
        IF ( Error /= 0 ) RETURN
        FileID = FileIDs(iGroup)

        CALL ReadIntegers( 'Version', IV )
        IF ( Error /= 0 ) RETURN
        IF ( SIZE( IV ) /= 1 ) RETURN
        FileVersion = IV(1)
        IF ( FileVersion /= 2 .AND. FileVersion /= 3 ) RETURN
        IF ( Version /= 0 .AND. FileVersion /= Version ) RETURN
        Version = FileVersion

        CALL ReadReals( 'Constants', RV )
        IF ( Error /= 0 ) RETURN
        IF ( SIZE( RV ) /= 6 ) RETURN
        Constants = [ me, mmu, hbarc, Gw_MeV, Vud, sin2W ]
        IF ( ANY( ABS( RV - Constants ) > 32.0_DP * EPSILON( 1.0_DP ) * ABS( Constants ) ) ) RETURN
      END DO

      FirstSlot = FINDLOC( Wanted, .TRUE., DIM = 1 )
      FileID    = FileIDs(FileGroup(FirstSlot))
      DO iSlot = 1, 5
        SlotFileIDs(Slots(iSlot)) = FileIDs(FileGroup(iSlot))
        IF ( Version == 2 .AND. Wanted(iSlot) ) THEN
          IF ( TRIM( FileNames(FileGroup(iSlot)) ) /= TRIM( FileNames(FileGroup(FirstSlot)) ) ) RETURN
        END IF
      END DO

      IF ( Version == 3 ) THEN
        CALL ReadSeparatedHeader
        IF ( Error /= 0 ) RETURN
      ELSE
        CALL ReadIntegers( 'Shape', IV )
        IF ( Error /= 0 .OR. SIZE( IV ) /= 4 * SourceSlotCount ) RETURN
        SourceShape = RESHAPE( IV, SHAPE( SourceShape ) )

        CALL ReadIntegers( 'Fields', IV )
        IF ( Error /= 0 .OR. SIZE( IV ) /= SourceSlotCount ) RETURN
        SourceFields = IV

        CALL ReadIntegers( 'Mode', IV )
        IF ( Error /= 0 .OR. SIZE( IV ) /= SourceSlotCount ) RETURN
        SourceMode = IV

        CALL ReadIntegers( 'ExactAxes', IV )
        IF ( Error /= 0 .OR. SIZE( IV ) /= SourceSlotCount ) RETURN
        SourceExactAxes = IV

        CALL ReadIntegers( 'AxisOffset', IV )
        IF ( Error /= 0 .OR. SIZE( IV ) /= 4 * SourceSlotCount ) RETURN
        SourceAxisOffset = RESHAPE( IV, SHAPE( SourceAxisOffset ) )

        CALL ReadOffsets( 'DataOffset', IV8 )
        IF ( Error /= 0 .OR. SIZE( IV8 ) /= SourceSlotCount ) RETURN
        SourceOffset = IV8

        CALL ReadReals( 'Axes', SourceAxes )
        IF ( Error /= 0 .OR. .NOT. AllFinite1D( SourceAxes ) ) RETURN

        CALL Dataset( 'Values', ValueSet, ValueDims )
        IF ( Error /= 0 ) RETURN
        CALL h5dclose_f( ValueSet, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( .NOT. AllFinite1D( SourceAxes ) ) RETURN

      DO iSlot = 1, 5
        IF ( .NOT. Wanted(iSlot) ) SourceFields(Slots(iSlot)) = 0
      END DO

      DO iSlot = 1, SourceSlotCount
        IF ( SourceFields(iSlot) == 0 ) CYCLE
        IF ( ANY( SourceShape(:,iSlot) < 2 ) ) RETURN
        IF ( SourceMode(iSlot) < SourceLinear .OR. SourceMode(iSlot) > SourceNeutralKernel ) RETURN
        IF ( iSlot == 4 .OR. iSlot == 8 ) THEN
          IF ( SourceFields(iSlot) /= 6 .OR. SourceMode(iSlot) /= SourceNeutralKernel ) RETURN
        ELSE
          IF ( iSlot < 12 .OR. iSlot > 14 .OR. SourceFields(iSlot) /= 2 &
               .OR. SourceMode(iSlot) /= SourceLogPrimitive ) RETURN
        END IF
        Expected = INT( SourceFields(iSlot), INT64 )
        DO iAxis = 1, 4
          IF ( SourceShape(iAxis,iSlot) > HUGE( Expected ) / Expected ) RETURN
          Expected   = Expected * INT( SourceShape(iAxis,iSlot), INT64 )
          AxisOffset = SourceAxisOffset(iAxis,iSlot)
          AxisSize   = SourceShape(iAxis,iSlot)
          IF ( AxisOffset < 1 .OR. AxisOffset > SIZE( SourceAxes ) - AxisSize + 1 ) RETURN
          IF ( ANY( SourceAxes(AxisOffset+1:AxisOffset+AxisSize-1) &
                    <= SourceAxes(AxisOffset:AxisOffset+AxisSize-2) ) ) RETURN
        END DO
        DataOffset = SourceOffset(iSlot)
        IF ( Version == 2 ) THEN
          IF ( DataOffset < 1_INT64 .OR. DataOffset > INT( ValueDims(1), INT64 ) - Expected + 1_INT64 ) RETURN
        END IF
      END DO

      IF ( PRESENT( Wanted_Option ) ) THEN
        IF ( ANY( Wanted .AND. ( SourceFields(Slots) == 0 ) ) ) RETURN
      END IF
      IF ( ALL( SourceFields == 0 ) ) RETURN

      IF ( PRESENT( EnergyNodes_Option ) ) THEN
        CALL ReadAlignedValues( SlotFileIDs, EnergyNodes_Option, Error )
      ELSE
        FirstSlot  = FINDLOC( SourceFields > 0, .TRUE., DIM = 1 )
        AxisOffset = SourceAxisOffset(1,FirstSlot)
        AxisSize   = SourceShape(1,FirstSlot)
        IF ( ALLOCATED( RV ) ) DEALLOCATE( RV )
        ALLOCATE( RV(AxisSize) )
        RV = EXP( SourceAxes(AxisOffset:AxisOffset+AxisSize-1) )
        CALL ReadAlignedValues( SlotFileIDs, RV, Error )
      END IF
      IF ( Error /= 0 ) RETURN
      IF ( .NOT. AllFinite1D( SourceValues ) ) RETURN

      LoadError = 0

    END SUBROUTINE LoadLeptonicTables


    SUBROUTINE CloseFiles

      INTEGER :: iFile, CloseError

      DO iFile = 1, 3
        IF ( FileIDs(iFile) < 0 ) CYCLE
        CALL h5fclose_f( FileIDs(iFile), CloseError )
        IF ( CloseError /= 0 ) Error = CloseError
        FileIDs(iFile) = -1
      END DO

    END SUBROUTINE CloseFiles


    SUBROUTINE ReadSeparatedHeader

      CHARACTER(18), PARAMETER :: Axes(4) = &
        [ CHARACTER(18) :: 'LogEnergy1', 'LogEnergy2', 'LogTemperature', 'ShiftedDegeneracy' ]

      INTEGER          :: iProc, iTarget, iDim, AxisLen, TotalAxes, OffsetAxes
      INTEGER          :: DatasetRank, CloseError
      INTEGER(HID_T)   :: DsetID, SpaceID
      INTEGER(HSIZE_T) :: Dims(5), MaxDims(5)
      REAL(DP), ALLOCATABLE :: Axis(:)
      LOGICAL          :: Exists

      SourceFields     = 0
      SourceShape      = 0
      SourceMode       = 0
      SourceAxisOffset = 0
      SourceOffset     = 0
      TotalAxes        = 0
      DataOffset       = 1_INT64

      ! Pass 1: read dataset extents and modes to size SourceAxes once.
      DO iProc = 1, 5
        IF ( .NOT. Wanted(iProc) ) CYCLE
        FileID = FileIDs(FileGroup(iProc))
        CALL h5lexists_f( FileID, 'Tables/' // TRIM( Processes(iProc) ), Exists, Error )
        IF ( Error /= 0 ) RETURN
        IF ( .NOT. Exists ) THEN
          IF ( PRESENT( Wanted_Option ) ) THEN
            Error = 1
            RETURN
          END IF
          CYCLE
        END IF

        iTarget = Slots(iProc)
        CALL h5dopen_f( FileID, 'Tables/' // TRIM( Processes(iProc) ) // '/Values', DsetID, Error )
        IF ( Error /= 0 ) RETURN
        CALL h5dget_space_f( DsetID, SpaceID, Error )
        IF ( Error /= 0 ) THEN
          CALL h5dclose_f( DsetID, CloseError )
          RETURN
        END IF
        CALL h5sget_simple_extent_ndims_f( SpaceID, DatasetRank, Error )
        IF ( Error /= 0 .OR. DatasetRank /= 5 ) THEN
          CALL h5sclose_f( SpaceID, CloseError )
          CALL h5dclose_f( DsetID, CloseError )
          Error = 1
          RETURN
        END IF
        CALL h5sget_simple_extent_dims_f( SpaceID, Dims, MaxDims, Error )
        CALL h5sclose_f( SpaceID, CloseError )
        CALL h5dclose_f( DsetID, CloseError )
        IF ( Error < 0 ) RETURN
        Error = 0

        SourceFields(iTarget)  = INT( Dims(1) )
        SourceShape(:,iTarget) = INT( Dims(2:5) )

        CALL ReadIntegers( 'Tables/' // TRIM( Processes(iProc) ) // '/Mode', IV )
        IF ( Error /= 0 ) RETURN
        IF ( SIZE( IV ) /= 1 ) THEN
          Error = 1
          RETURN
        END IF
        SourceMode(iTarget) = IV(1)

        DO iDim = 1, 4
          IF ( SourceShape(iDim,iTarget) < 1 ) THEN
            Error = 1
            RETURN
          END IF
          TotalAxes = TotalAxes + SourceShape(iDim,iTarget)
        END DO

        SourceOffset(iTarget) = DataOffset
        Expected = INT( SourceFields(iTarget), INT64 )
        DO iDim = 1, 4
          IF ( SourceShape(iDim,iTarget) > HUGE( Expected ) / Expected ) THEN
            Error = 1
            RETURN
          END IF
          Expected = Expected * INT( SourceShape(iDim,iTarget), INT64 )
        END DO
        IF ( Expected > HUGE( DataOffset ) - DataOffset ) THEN
          Error = 1
          RETURN
        END IF
        DataOffset = DataOffset + Expected
      END DO

      ! Pass 2: allocate SourceAxes once and populate every axis explicitly.
      IF ( ALLOCATED( SourceAxes ) ) DEALLOCATE( SourceAxes )
      ALLOCATE( SourceAxes(TotalAxes) )
      OffsetAxes = 0
      DO iProc = 1, 5
        iTarget = Slots(iProc)
        IF ( SourceFields(iTarget) == 0 ) CYCLE
        FileID = FileIDs(FileGroup(iProc))
        DO iDim = 1, 4
          CALL ReadReals( 'Tables/' // TRIM( Processes(iProc) ) // '/' // TRIM( Axes(iDim) ), Axis )
          IF ( Error /= 0 ) RETURN
          AxisLen = SIZE( Axis )
          IF ( AxisLen /= SourceShape(iDim,iTarget) ) THEN
            Error = 1
            RETURN
          END IF
          SourceAxisOffset(iDim,iTarget) = OffsetAxes + 1
          SourceAxes(OffsetAxes+1:OffsetAxes+AxisLen) = Axis
          OffsetAxes = OffsetAxes + AxisLen
        END DO
      END DO
      Error = 0

    END SUBROUTINE ReadSeparatedHeader


    SUBROUTINE Dataset( Name, Dset, Dims )

      CHARACTER(*),     INTENT(in)  :: Name
      INTEGER(HID_T),   INTENT(out) :: Dset
      INTEGER(HSIZE_T), INTENT(out) :: Dims(1)

      INTEGER(HID_T)   :: Space
      INTEGER(HSIZE_T) :: MaxDims(1)
      INTEGER          :: DatasetRank, CloseError

      CALL h5dopen_f( FileID, Name, Dset, Error )
      IF ( Error /= 0 ) RETURN
      CALL h5dget_space_f( Dset, Space, Error )
      IF ( Error /= 0 ) RETURN
      CALL h5sget_simple_extent_ndims_f( Space, DatasetRank, Error )
      IF ( Error == 0 .AND. DatasetRank == 1 ) THEN
        CALL h5sget_simple_extent_dims_f( Space, Dims, MaxDims, Error )
        IF ( Error >= 0 ) Error = 0
      ELSE
        Error = -1
      END IF
      CALL h5sclose_f( Space, CloseError )

    END SUBROUTINE Dataset


    SUBROUTINE ReadIntegers( Name, V )

      CHARACTER(*),         INTENT(in)  :: Name
      INTEGER, ALLOCATABLE, INTENT(out) :: V(:)

      INTEGER(HID_T)   :: Dset
      INTEGER(HSIZE_T) :: Dims(1)
      INTEGER          :: CloseError

      CALL Dataset( Name, Dset, Dims )
      IF ( Error /= 0 ) RETURN
      ALLOCATE( V(Dims(1)) )
      CALL h5dread_f( Dset, H5T_NATIVE_INTEGER, V, Dims, Error )
      CALL h5dclose_f( Dset, CloseError )

    END SUBROUTINE ReadIntegers


    SUBROUTINE ReadOffsets( Name, V )

      CHARACTER(*),                INTENT(in)  :: Name
      INTEGER(INT64), ALLOCATABLE, INTENT(out) :: V(:)

      INTEGER(HID_T)   :: Dset, MemoryType
      INTEGER(HSIZE_T) :: Dims(1)
      INTEGER          :: CloseError

      CALL Dataset( Name, Dset, Dims )
      IF ( Error /= 0 ) RETURN
      ALLOCATE( V(Dims(1)) )
      MemoryType = h5kind_to_type( INT64, H5_INTEGER_KIND )
      CALL h5dread_f( Dset, MemoryType, V, Dims, Error )
      CALL h5dclose_f( Dset, CloseError )

    END SUBROUTINE ReadOffsets


    SUBROUTINE ReadReals( Name, V )

      CHARACTER(*),          INTENT(in)  :: Name
      REAL(DP), ALLOCATABLE, INTENT(out) :: V(:)

      INTEGER(HID_T)   :: Dset
      INTEGER(HSIZE_T) :: Dims(1)
      INTEGER          :: CloseError

      CALL Dataset( Name, Dset, Dims )
      IF ( Error /= 0 ) RETURN
      ALLOCATE( V(Dims(1)) )
      CALL h5dread_f( Dset, H5T_NATIVE_DOUBLE, V, Dims, Error )
      CALL h5dclose_f( Dset, CloseError )

    END SUBROUTINE ReadReals


  END SUBROUTINE ReadLeptonicOpacityTables


  ! Read bounded chunks of source energy planes and retain only the
  ! simulation energy grid. The unaligned full table is never uploaded.
  SUBROUTINE ReadAlignedValues( FileIDs, Energies, Status )

    INTEGER(HID_T), INTENT(in)  :: FileIDs(SourceSlotCount)
    REAL(DP),       INTENT(in)  :: Energies(:)
    INTEGER,        INTENT(out) :: Status

    INTEGER          :: InputShape(4,SourceSlotCount)
    INTEGER          :: InputAxes(4,SourceSlotCount)
    INTEGER(INT64)   :: InputOffset(SourceSlotCount)
    INTEGER(INT64)   :: Total, Plane, First, NPlanes, Base, Dest
    REAL(DP), ALLOCATABLE :: OldAxes(:), NewAxes(:), LogEnergy(:), Chunk(:), U1(:), U2(:)
    INTEGER,  ALLOCATABLE :: I1(:), I2(:)
    INTEGER(HID_T)   :: Dset, Space, Memory, FileID
    INTEGER(HSIZE_T) :: Start(1), EntryCount(1), Start5(5), Count5(5)
    LOGICAL          :: Packed, Closed, ActiveCorner(2,2)
    CHARACTER(3)     :: Process
    INTEGER          :: J, K, O, N, NE, NA, MaxChunk, ThisChunk, C, IE1, IE2, A, B, F, II, JJ, CloseError
    REAL(DP)         :: W1, W2, Value, SumValue, LMax, Corner(2,2)

    Status = 1
    NE     = SIZE( Energies )
    IF ( NE < 2 .OR. .NOT. AllFinite1D( Energies ) ) RETURN
    IF ( ANY( Energies <= 0.0_DP ) ) RETURN
    IF ( ANY( Energies(2:) <= Energies(:NE-1) ) ) RETURN

    ALLOCATE( LogEnergy(NE) )
    LogEnergy = LOG( Energies )

    InputShape  = SourceShape
    InputAxes   = SourceAxisOffset
    InputOffset = SourceOffset

    ALLOCATE( OldAxes(SIZE( SourceAxes )) )
    OldAxes = SourceAxes

    Total = 0_INT64
    NA    = 0
    DO J = 1, SourceSlotCount
      IF ( SourceFields(J) == 0 ) CYCLE
      DO K = 1, 4
        N = InputShape(K,J)
        IF ( K == 1 .OR. ( J >= 4 .AND. K == 2 ) ) N = NE
        SourceShape(K,J)      = N
        SourceAxisOffset(K,J) = NA + 1
        NA = NA + N
      END DO
      SourceOffset(J) = Total + 1_INT64
      Plane = INT( SourceFields(J), INT64 )
      DO K = 1, 4
        IF ( SourceShape(K,J) > HUGE( Plane ) / Plane ) RETURN
        Plane = Plane * INT( SourceShape(K,J), INT64 )
      END DO
      IF ( Plane > HUGE( Total ) - Total ) RETURN
      Total = Total + Plane
    END DO

    ALLOCATE( NewAxes(NA) )
    DO J = 1, SourceSlotCount
      IF ( SourceFields(J) == 0 ) CYCLE
      DO K = 1, 4
        O = SourceAxisOffset(K,J)
        N = SourceShape(K,J)
        IF ( K == 1 .OR. ( J >= 4 .AND. K == 2 ) ) THEN
          NewAxes(O:O+N-1) = LogEnergy
        ELSE
          NewAxes(O:O+N-1) = OldAxes(InputAxes(K,J):InputAxes(K,J)+N-1)
        END IF
      END DO
    END DO
    CALL MOVE_ALLOC( NewAxes, SourceAxes )

    ALLOCATE( SourceValues(Total) )
    DO J = 1, SourceSlotCount
      IF ( SourceFields(J) == 0 ) CYCLE
      FileID = FileIDs(J)
      CALL h5lexists_f( FileID, 'Values', Packed, Status )
      IF ( Status /= 0 ) RETURN
      IF ( Packed ) THEN
        CALL h5dopen_f( FileID, 'Values', Dset, Status )
      ELSE
        SELECT CASE ( J )
        CASE ( 4 )
          Process = 'NES'
        CASE ( 8 )
          Process = 'NMS'
        CASE ( 12 )
          Process = 'LFE'
        CASE ( 13 )
          Process = 'LFC'
        CASE ( 14 )
          Process = 'IMD'
        CASE DEFAULT
          Status = 1
          RETURN
        END SELECT
        CALL h5dopen_f( FileID, 'Tables/' // Process // '/Values', Dset, Status )
      END IF
      IF ( Status /= 0 ) RETURN
      CALL h5dget_space_f( Dset, Space, Status )
      IF ( Status /= 0 ) THEN
        CALL h5dclose_f( Dset, CloseError )
        RETURN
      END IF

      ALLOCATE( I1(NE), U1(NE), I2(SourceShape(2,J)), U2(SourceShape(2,J)) )
      O = InputAxes(1,J)
      N = InputShape(1,J)
      CALL EnergyMap( OldAxes(O:O+N-1), LogEnergy, I1, U1, Status )
      IF ( Status == 0 ) THEN
        IF ( J >= 4 ) THEN
          O = InputAxes(2,J)
          N = InputShape(2,J)
          CALL EnergyMap( OldAxes(O:O+N-1), LogEnergy, I2, U2, Status )
        ELSE
          DO K = 1, SIZE( I2 )
            I2(K) = K
          END DO
          U2 = 0.0_DP
        END IF
      END IF

      IF ( Status == 0 ) THEN
        Plane    = INT( SourceFields(J), INT64 ) * INT( InputShape(1,J), INT64 ) * INT( InputShape(2,J), INT64 )
        NPlanes  = INT( InputShape(3,J), INT64 ) * INT( InputShape(4,J), INT64 )
        MaxChunk = INT( MAX( 1_INT64, MIN( NPlanes, 2097152_INT64 / Plane ) ) )
        ALLOCATE( Chunk(Plane * INT( MaxChunk, INT64 )) )

        First = 0_INT64
        DO WHILE ( First < NPlanes )
          ThisChunk = INT( MIN( INT( MaxChunk, INT64 ), NPlanes - First ) )
          IF ( Packed ) THEN
            Start(1)      = InputOffset(J) - 1_INT64 + First * Plane
            EntryCount(1) = Plane * INT( ThisChunk, INT64 )
            CALL h5sselect_hyperslab_f( Space, H5S_SELECT_SET_F, Start, EntryCount, Status )
          ELSE
            ThisChunk = MIN( ThisChunk, InputShape(3,J) - INT( MOD( First, INT( InputShape(3,J), INT64 ) ) ) )
            Start5 = [ 0_HSIZE_T, 0_HSIZE_T, 0_HSIZE_T, &
                       MOD( First, INT( InputShape(3,J), HSIZE_T ) ), &
                       First / INT( InputShape(3,J), HSIZE_T ) ]
            Count5 = [ INT( SourceFields(J), HSIZE_T ), INT( InputShape(1,J), HSIZE_T ), &
                       INT( InputShape(2,J), HSIZE_T ), INT( ThisChunk, HSIZE_T ), 1_HSIZE_T ]
            EntryCount(1) = Plane * INT( ThisChunk, INT64 )
            CALL h5sselect_hyperslab_f( Space, H5S_SELECT_SET_F, Start5, Count5, Status )
          END IF
          IF ( Status /= 0 ) EXIT

          CALL h5screate_simple_f( 1, EntryCount, Memory, Status )
          IF ( Status /= 0 ) EXIT
          CALL h5dread_f( Dset, H5T_NATIVE_DOUBLE, Chunk, EntryCount, Status, &
                          mem_space_id = Memory, file_space_id = Space )
          CALL h5sclose_f( Memory, CloseError )
          IF ( Status /= 0 ) EXIT
          IF ( .NOT. AllFinite1D( Chunk(1:EntryCount(1)) ) ) THEN
            Status = 1
            EXIT
          END IF

          DO C = 1, ThisChunk
            DO IE2 = 1, SourceShape(2,J)
              DO IE1 = 1, NE
                Dest = SourceOffset(J) + INT( SourceFields(J), INT64 ) &
                  * ( INT( IE1 - 1, INT64 ) + INT( NE, INT64 ) &
                      * ( INT( IE2 - 1, INT64 ) + INT( SourceShape(2,J), INT64 ) * ( First + INT( C - 1, INT64 ) ) ) )
                DO F = 1, SourceFields(J)
                  Corner       = 0.0_DP
                  ActiveCorner = .FALSE.
                  Closed       = .FALSE.
                  DO B = 0, 1
                    W2 = MERGE( U2(IE2), 1.0_DP - U2(IE2), B == 1 )
                    IF ( W2 == 0.0_DP ) CYCLE
                    JJ = I2(IE2) + B
                    DO A = 0, 1
                      W1 = MERGE( U1(IE1), 1.0_DP - U1(IE1), A == 1 )
                      IF ( W1 == 0.0_DP ) CYCLE
                      II = I1(IE1) + A
                      Base = INT( F, INT64 ) + INT( SourceFields(J), INT64 ) &
                        * ( INT( II - 1, INT64 ) + INT( InputShape(1,J), INT64 ) * INT( JJ - 1, INT64 ) ) &
                        + INT( C - 1, INT64 ) * Plane
                      Value = Chunk(Base)
                      IF ( Value <= -0.5_DP * HUGE( 1.0_DP ) ) THEN
                        Closed = .TRUE.
                      ELSE
                        Corner(A+1,B+1)       = Value
                        ActiveCorner(A+1,B+1) = .TRUE.
                      END IF
                    END DO
                  END DO
                  SumValue = -HUGE( 1.0_DP )
                  IF ( .NOT. Closed ) THEN
                    IF ( SourceMode(J) == SourceNeutralKernel ) THEN
                      LMax = MAXVAL( Corner, MASK = ActiveCorner )
                      DO B = 1, 2
                        DO A = 1, 2
                          IF ( ActiveCorner(A,B) ) Corner(A,B) = EXP( Corner(A,B) - LMax )
                        END DO
                      END DO
                    END IF
                    SumValue = BiLinear( Corner(1,1), Corner(2,1), Corner(1,2), Corner(2,2), U1(IE1), U2(IE2) )
                    IF ( SourceMode(J) == SourceNeutralKernel ) SumValue = LMax + LOG( SumValue )
                  END IF
                  SourceValues(Dest+INT(F-1,INT64)) = MERGE( -HUGE( 1.0_DP ), SumValue, Closed )
                END DO
              END DO
            END DO
          END DO

          First = First + INT( ThisChunk, INT64 )
        END DO
      END IF

      IF ( ALLOCATED( Chunk ) ) DEALLOCATE( Chunk )
      IF ( ALLOCATED( I1 ) )    DEALLOCATE( I1, U1, I2, U2 )
      CALL h5sclose_f( Space, CloseError )
      CALL h5dclose_f( Dset, CloseError )
      IF ( Status /= 0 ) EXIT
    END DO

  END SUBROUTINE ReadAlignedValues


  SUBROUTINE EnergyMap( Axis, X, TableIndex, Weight, Status )

    REAL(DP), INTENT(in)  :: Axis(:), X(:)
    INTEGER,  INTENT(out) :: TableIndex(:), Status
    REAL(DP), INTENT(out) :: Weight(:)

    INTEGER  :: J, L
    REAL(DP) :: V, Tol

    Status = 1
    DO J = 1, SIZE( X )
      Tol = 32.0_DP * EPSILON( 1.0_DP ) * MAX( 1.0_DP, ABS( X(J) ) )
      IF ( X(J) < Axis(1) - Tol .OR. X(J) > Axis(SIZE( Axis )) + Tol ) RETURN
      V = MIN( MAX( X(J), Axis(1) ), Axis(SIZE( Axis )) )
      L = MAX( 1, Index1D( V, Axis, SIZE( Axis ) ) )
      TableIndex(J) = L
      Weight(J)     = ( V - Axis(L) ) / ( Axis(L+1) - Axis(L) )
    END DO
    Status = 0

  END SUBROUTINE EnergyMap


END MODULE wlLeptonicOpacityTableIOModule
