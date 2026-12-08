MODULE wlEOSIOModuleHDF

  USE wlKindModule, ONLY: dp
  USE wlThermoStateModule
  USE wlDependentVariablesModule
  USE wlEquationOfStateTableModule
  USE wlIOModuleHDF
  USE wlLeptonEOSTableModule, ONLY: &
    AllocateHelmholtzTable, &
    HelmTableType

  USE HDF5

  IMPLICIT NONE
  PRIVATE

  INTEGER :: hdferr

  PUBLIC WriteEquationOfStateTableHDF
  PUBLIC ReadEquationOfStateTableHDF
  PUBLIC DescribeEquationOfStateTable
  PUBLIC BroadcastEquationOfStateTableParallel
  PUBLIC MatchTableStructure

  PUBLIC BroadcastHelmTableParallel
  ! Uncomment BroadcastMuonTableParallel if you want to use
  ! The old Tobias stuff
  ! PUBLIC BroadcastMuonTableParallel

  PUBLIC TransferDependentVariables
  PUBLIC EOSVertexQuery
  PUBLIC ReadEOSMetadataHDF
  PUBLIC WriteEOSMetadataHDF

  INTERFACE WriteEquationOfStateTableHDF
    MODULE PROCEDURE WriteEquationOfState3DTableHDF
    MODULE PROCEDURE WriteEquationOfState4DTableHDF
    MODULE PROCEDURE WriteEquationOfStateCompOSETableHDF
  END INTERFACE WriteEquationOfStateTableHDF

  INTERFACE ReadEquationOfStateTableHDF
    MODULE PROCEDURE ReadEquationOfState3DTableHDF
    MODULE PROCEDURE ReadEquationOfState4DTableHDF
    MODULE PROCEDURE ReadEquationOfStateCompOSETableHDF
  END INTERFACE ReadEquationOfStateTableHDF

  INTERFACE DescribeEquationOfStateTable
    MODULE PROCEDURE DescribeEquationOfState3DTable
    MODULE PROCEDURE DescribeEquationOfState4DTable
    MODULE PROCEDURE DescribeEquationOfStateCompOSETable
  END INTERFACE DescribeEquationOfStateTable

  INTERFACE BroadcastEquationOfStateTableParallel
    MODULE PROCEDURE BroadcastEquationOfState3DTableParallel
    MODULE PROCEDURE BroadcastEquationOfState4DTableParallel
    MODULE PROCEDURE BroadcastEquationOfStateCompOSETableParallel
  END INTERFACE BroadcastEquationOfStateTableParallel

  INTERFACE MatchTableStructure
    MODULE PROCEDURE Match3DTableStructure
    MODULE PROCEDURE Match4DTableStructure
    MODULE PROCEDURE MatchCompOSETableStructure
  END INTERFACE MatchTableStructure

CONTAINS

  SUBROUTINE WriteEquationOfState3DTableHDF( EOSTable, EOSTableName_Option )

    TYPE(EquationOfStateTableType), INTENT(inout)        :: EOSTable
    CHARACTER(len=*),               INTENT(in), OPTIONAL :: EOSTableName_Option

    INTEGER(HID_T) :: file_id
    INTEGER(HID_T) :: group_id
    CHARACTER(256) :: EOSTableName

    IF( PRESENT( EOSTableName_Option ) )THEN
       EOSTableName = TRIM( EOSTableName_Option )
    ELSE
       EOSTableName = 'EquationOfStateTable.h5'
    END IF

    CALL OpenFileHDF( EOSTableName, .true., file_id )

    CALL OpenGroupHDF( "ThermoState", .true., file_id, group_id )
    CALL WriteThermoStateHDF( EOSTable % TS, group_id )
    CALL CloseGroupHDF( group_id )

    CALL OpenGroupHDF( "DependentVariables", .true., file_id, group_id )
    CALL WriteDependentVariablesHDF( EOSTable % DV, group_id )
    CALL CloseGroupHDF( group_id )

    CALL OpenGroupHDF( "Metadata", .true., file_id, group_id )
    CALL WriteEOSMetadataHDF( EOSTable % MD, group_id )
    CALL CloseGroupHDF( group_id )

    CALL CloseFileHDF( file_id )

  END SUBROUTINE WriteEquationOfState3DTableHDF


  SUBROUTINE DescribeEquationOfState3DTable( EOSTable )

    TYPE(EquationOfStateTableType), INTENT(inout) :: EOSTable

    INTEGER :: i

    ASSOCIATE( TS => EOSTable % TS )

    WRITE(*,*)
    WRITE(*,'(A2,A)') ' ', 'DescribeEquationOfState3DTable'
    DO i = 1, 3

      WRITE(*,*)
      WRITE(*,'(A5,A21,I1.1,A3,A32)') &
        '', 'Independent Variable ', i, ' = ', TRIM( TS % Names(i) )
      WRITE(*,'(A7,A7,A20)') &
        '', 'Units: ', TRIM( TS % Units(i) )
      WRITE(*,'(A7,A12,ES12.4E2)') &
        '', 'Min Value = ', TS % minValues(i)
      WRITE(*,'(A7,A12,ES12.4E2)') &
        '', 'Max Value = ', TS % maxValues(i)
      WRITE(*,'(A7,A12,I4.4)') &
        '', 'nPoints   = ', TS % nPoints(i)

      IF ( TS % LogInterp(i) == 1 ) THEN
        WRITE (*,'(A7,A27)') &
          '', 'Grid Logarithmically Spaced'
      ELSE
        WRITE (*,'(A7,A20)') &
          '', 'Grid Linearly Spaced'
      END IF

    END DO

    END ASSOCIATE ! TS

    ASSOCIATE( DV => EOSTable % DV )

    WRITE(*,*)
    DO i = 1, EOSTable % nVariables

      WRITE (*,'(A5,A19,I3.3,A3,A32,A9,A20)') &
        '', 'Dependent Variable ', i, ' = ', TRIM( DV % Names(i) ), &
        '  Units: ', TRIM( DV % Units(i) )
    END DO
    WRITE(*,*)

    END ASSOCIATE ! DV

  END SUBROUTINE DescribeEquationOfState3DTable

  SUBROUTINE ReadEOSMetadataHDF( MD, file_id )

    TYPE(MetadataType), INTENT(inout)           :: MD
    INTEGER(HID_T), INTENT(in)                  :: file_id

    INTEGER(HID_T)                              :: group_id
    INTEGER(HSIZE_T), DIMENSION(1)              :: datasize1d

    CALL OpenGroupHDF( "Metadata", .false., file_id, group_id )

    datasize1d = 1
    CALL ReadHDF( "IDTag", MD % IDTag(:), &
                              group_id, datasize1d )

    CALL ReadHDF( "TableResolution", MD % TableResolution(:), &
                              group_id, datasize1d )

    CALL ReadHDF( "NucEOSLink", MD % NucEOSLink(:), &
                              group_id, datasize1d )

    CALL ReadHDF( "LeptonEOSLink", MD % LeptonEOSLink(:), &
                              group_id, datasize1d )

    CALL ReadHDF( "SourceLink", MD % SourceLink(:), &
                              group_id, datasize1d )

    CALL ReadHDF( "WLRevision", MD % WLRevision(:), &
                              group_id, datasize1d )

    CALL ReadHDF( "TableLink", MD % TableLink(:), &
                              group_id, datasize1d )

    CALL CloseGroupHDF( group_id )

  END SUBROUTINE ReadEOSMetadataHDF

  SUBROUTINE WriteEOSMetadataHDF( MD, group_id )

    TYPE(MetadataType), INTENT(inout)           :: MD
    INTEGER(HID_T), INTENT(in)                  :: group_id
    INTEGER(HSIZE_T), DIMENSION(1)              :: datasize1d

    datasize1d = 1
    CALL WriteHDF( "IDTag", MD % IDTag(:), &
                              group_id, datasize1d )

    CALL WriteHDF( "TableResolution", MD % TableResolution(:), &
                              group_id, datasize1d )

    CALL WriteHDF( "NucEOSLink", MD % NucEOSLink(:), &
                              group_id, datasize1d )

    CALL WriteHDF( "LeptonEOSLink", MD % LeptonEOSLink(:), &
                              group_id, datasize1d )

    CALL WriteHDF( "SourceLink", MD % SourceLink(:), &
                              group_id, datasize1d )

    CALL WriteHDF( "WLRevision", MD % WLRevision(:), &
                              group_id, datasize1d )

    CALL WriteHDF( "TableLink", MD % TableLink(:), &
                              group_id, datasize1d )

    !CALL CloseGroupHDF( group_id )

  END SUBROUTINE WriteEOSMetadataHDF

  SUBROUTINE ReadEquationOfState3DTableHDF( EOSTable, FileName )

    TYPE(EquationOfStateTableType), INTENT(inout) :: EOSTable
    CHARACTER(len=*), INTENT(in)                  :: FileName

    INTEGER, DIMENSION(3)                         :: nPoints
    INTEGER                                       :: nVariables
    INTEGER(HID_T)                                :: file_id
    INTEGER(HID_T)                                :: group_id

    CALL OpenFileHDF( FileName, .false., file_id )

    CALL OpenGroupHDF( "DependentVariables", .false., file_id, group_id )

    CALL ReadDimensionsHDF( nPoints, group_id )
    CALL ReadNumberVariablesHDF( nVariables, group_id )
    CALL CloseGroupHDF( group_id )

    CALL AllocateEquationOfStateTable( EOSTable, nPoints , nVariables )

    CALL ReadThermoStateHDF( EOSTable % TS, file_id )

    CALL ReadDependentVariablesHDF( EOSTable % DV, file_id )

    CALL ReadEOSMetadataHDF( EOSTable % MD, file_id )

    CALL DescribeEquationOfState3DTable( EOSTable )

    CALL CloseFileHDF( file_id )

  END SUBROUTINE ReadEquationOfState3DTableHDF

  SUBROUTINE BroadcastEquationOfState3DTableParallel &
               ( EOSTable, rootproc, myid, ierr,  COMMUNICATOR )

    USE MPI

    implicit none

    INTEGER, INTENT(in)                           :: rootproc
    INTEGER, INTENT(in)                           :: COMMUNICATOR
    INTEGER, INTENT(out)                          :: ierr !initialization variable for MPI
    INTEGER, INTENT(in)                           :: myid ! rank of each processor (MPI)
    TYPE(EquationOfStateTableType), INTENT(inout) :: EOSTable
    INTEGER, DIMENSION(3)                         :: nPoints
    INTEGER, DIMENSION(22)                        :: buffer
    INTEGER                                       :: nStates, nVariables, i
    INTEGER                                       :: i_count
    INTEGER                                       :: charlen
    CHARACTER(LEN=120), DIMENSION(7)              :: sendstring

    IF ( myid == rootproc ) THEN

      buffer( 1) = EOSTable % nPoints(1)
      buffer( 2) = EOSTable % nPoints(2)
      buffer( 3) = EOSTable % nPoints(3)
      buffer( 4) = EOSTable % nVariables
      buffer( 5) = EOSTable % DV % Indices % iPressure
      buffer( 6) = EOSTable % DV % Indices % iEntropyPerBaryon
      buffer( 7) = EOSTable % DV % Indices % iInternalEnergyDensity
      buffer( 8) = EOSTable % DV % Indices % iElectronChemicalPotential
      buffer( 9) = EOSTable % DV % Indices % iProtonChemicalPotential
      buffer(10) = EOSTable % DV % Indices % iNeutronChemicalPotential
      buffer(11) = EOSTable % DV % Indices % iProtonMassFraction
      buffer(12) = EOSTable % DV % Indices % iNeutronMassFraction
      buffer(13) = EOSTable % DV % Indices % iAlphaMassFraction
      buffer(14) = EOSTable % DV % Indices % iHeavyMassFraction
      buffer(15) = EOSTable % DV % Indices % iHeavyChargeNumber
      buffer(16) = EOSTable % DV % Indices % iHeavyMassNumber
      buffer(17) = EOSTable % DV % Indices % iHeavyBindingEnergy
      buffer(18) = EOSTable % DV % Indices % iThermalEnergy
      buffer(19) = EOSTable % DV % Indices % iGamma1
      buffer(20) = EOSTable % TS % Indices % iRho
      buffer(21) = EOSTable % TS % Indices % iT
      buffer(22) = EOSTable % TS % Indices % iYe

    END IF

    i_count = SIZE(buffer)

    CALL MPI_BCAST( buffer, i_count, MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

    IF ( myid /= rootproc ) THEN

      nPoints(1) = buffer(1)
      nPoints(2) = buffer(2)
      nPoints(3) = buffer(3)
      nVariables = buffer(4)

      CALL AllocateEquationOfStateTable( EOSTable, nPoints , nVariables )

      EOSTable % DV % Indices % iPressure                  = buffer( 5)
      EOSTable % DV % Indices % iEntropyPerBaryon          = buffer( 6)
      EOSTable % DV % Indices % iInternalEnergyDensity     = buffer( 7)
      EOSTable % DV % Indices % iElectronChemicalPotential = buffer( 8)
      EOSTable % DV % Indices % iProtonChemicalPotential   = buffer( 9)
      EOSTable % DV % Indices % iNeutronChemicalPotential  = buffer(10)
      EOSTable % DV % Indices % iProtonMassFraction        = buffer(11)
      EOSTable % DV % Indices % iNeutronMassFraction       = buffer(12)
      EOSTable % DV % Indices % iAlphaMassFraction         = buffer(13)
      EOSTable % DV % Indices % iHeavyMassFraction         = buffer(14)
      EOSTable % DV % Indices % iHeavyChargeNumber         = buffer(15)
      EOSTable % DV % Indices % iHeavyMassNumber           = buffer(16)
      EOSTable % DV % Indices % iHeavyBindingEnergy        = buffer(17)
      EOSTable % DV % Indices % iThermalEnergy             = buffer(18)
      EOSTable % DV % Indices % iGamma1                    = buffer(19)
      EOSTable % TS % Indices % iRho                       = buffer(20)
      EOSTable % TS % Indices % iT                         = buffer(21)
      EOSTable % TS % Indices % iYe                        = buffer(22)

    END IF

    i_count = PRODUCT(EOSTable % nPoints)

    nStates = 3

    DO i= 1, nStates
      CALL MPI_BCAST(EOSTable % TS % States(i) % Values(:), EOSTable % nPoints(i), &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    END DO

    CALL MPI_BCAST(EOSTable % TS % Names(:), nStates*32,                       &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % Units(:), nStates*32,                       &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % minValues(:), nStates,                      &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % maxValues(:), nStates,                      &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % LogInterp(:), nStates,                      &
                     MPI_INTEGER, rootproc, COMMUNICATOR, ierr )


    DO i= 1, EOSTable % nVariables
      CALL MPI_BCAST(EOSTable % DV % Variables(i) % Values(:,:,:), i_count,    &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    END DO

    CALL MPI_BCAST(EOSTable % DV % Names(:), EOSTable % nVariables*32,         &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Units(:), EOSTable % nVariables*32,         &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Offsets(:), EOSTable % nVariables,          &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % minValues(:), EOSTable % nVariables,        &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % maxValues(:), EOSTable % nVariables,        &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Repaired(:,:,:), i_count,                   &
                   MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

    sendstring(1) = EOSTable % MD % IDTag(1)
    sendstring(2) = EOSTable % MD % TableResolution(1)
    sendstring(3) = EOSTable % MD % NucEOSLink(1)
    sendstring(4) = EOSTable % MD % LeptonEOSLink(1)
    sendstring(5) = EOSTable % MD % SourceLink(1)
    sendstring(6) = EOSTable % MD % WLRevision(1)
    sendstring(7) = EOSTable % MD % TableLink(1)
    charlen       = 7 * 120

    CALL MPI_BCAST( sendstring, charlen, &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )

    EOSTable % MD % IDTag(1)           = sendstring(1)
    EOSTable % MD % TableResolution(1) = sendstring(2)
    EOSTable % MD % NucEOSLink(1)      = sendstring(3)
    EOSTable % MD % LeptonEOSLink(1)   = sendstring(4)
    EOSTable % MD % SourceLink(1)      = sendstring(5)
    EOSTable % MD % WLRevision(1)      = sendstring(6)
    EOSTable % MD % TableLink(1)       = sendstring(7)

  END SUBROUTINE BroadcastEquationOfState3DTableParallel


  SUBROUTINE TransferDependentVariables( OldDV, NewDV, NewLocation, OldLocation )

    TYPE(DependentVariablesType), INTENT(in)     :: OldDV
    TYPE(DependentVariablesType), INTENT(inout)  :: NewDV
    INTEGER, INTENT(in)                          :: OldLocation
    INTEGER, INTENT(in)                          :: NewLocation

     IF ( NewLocation == 0 ) THEN
       WRITE (*,*) "Dependent Variable  ", OldDV % Names( OldLocation ), &
                   "omitted"
       RETURN
     END IF

     NewDV % Variables( NewLocation ) % Values(:,:,:) &
               = OldDV % Variables( OldLocation ) % Values(:,:,:)
     NewDV % Names( NewLocation ) = OldDV % Names( OldLocation )
     NewDV % Units( NewLocation ) = OldDV % Units( OldLocation )
     NewDV % Offsets( NewLocation ) = OldDV % OffSets( OldLocation )

  END SUBROUTINE TransferDependentVariables


  SUBROUTINE Match3DTableStructure( EOSTableIn, EOSTableOut, NewDVID, NewnVariables )

    TYPE(EquationOfStateTableType), INTENT(in)    :: EOSTableIn
    TYPE(EquationOfStateTableType), INTENT(out)   :: EOSTableOut
    TYPE(DVIDType), INTENT(in)                    :: NewDVID
    INTEGER, INTENT(in)                           :: NewnVariables

    CALL AllocateEquationOfStateTable( EOSTableOut, EOSTableIn % nPoints, &
                                     NewnVariables )

    EOSTableOut % DV % Indices = NewDVID
    EOSTableOut % DV % Repaired(:,:,:) = EOSTableIn % DV % Repaired(:,:,:)

    EOSTableOut % TS = EOSTableIn % TS
    EOSTableOut % MD = EOSTableIn % MD

    ASSOCIATE( &

    NewiPressure => NewDVID % iPressure, &
    NewiEntropy => NewDVID % iEntropyPerBaryon, &
    NewiIntEnergy => NewDVID % iInternalEnergyDensity, &
    NewiEChemPot => NewDVID % iElectronChemicalPotential, &
    NewiPChemPot => NewDVID % iProtonChemicalPotential, &
    NewiNChemPot => NewDVID % iNeutronChemicalPotential, &
    NewiPMassFrac => NewDVID % iProtonMassFraction, &
    NewiNMassFrac => NewDVID % iNeutronMassFraction, &
    NewiAMassFrac => NewDVID % iAlphaMassFraction, &
    NewiHMassFrac => NewDVID % iHeavyMassFraction, &
    NewiHCharNum => NewDVID % iHeavyChargeNumber, &
    NewiHMassNum => NewDVID % iHeavyMassNumber, &
    NewiHeavyBE => NewDVID % iHeavyBindingEnergy, &
    NewiThermEnergy => NewDVID % iThermalEnergy, &
    NewiGamma1 => NewDVID % iGamma1, &

    OldiPressure => EOSTableIn % DV % Indices % iPressure , &
    OldiEntropy => EOSTableIn % DV % Indices % iEntropyPerBaryon, &
    OldiIntEnergy => EOSTableIn % DV % Indices % iInternalEnergyDensity, &
    OldiEChemPot => EOSTableIn % DV % Indices % iElectronChemicalPotential, &
    OldiPChemPot => EOSTableIn % DV % Indices % iProtonChemicalPotential, &
    OldiNChemPot => EOSTableIn % DV % Indices % iNeutronChemicalPotential, &
    OldiPMassFrac => EOSTableIn % DV % Indices % iProtonMassFraction, &
    OldiNMassFrac => EOSTableIn % DV % Indices % iNeutronMassFraction, &
    OldiAMassFrac => EOSTableIn % DV % Indices % iAlphaMassFraction, &
    OldiHMassFrac => EOSTableIn % DV % Indices % iHeavyMassFraction, &
    OldiHCharNum => EOSTableIn % DV % Indices % iHeavyChargeNumber, &
    OldiHMassNum => EOSTableIn % DV % Indices % iHeavyMassNumber, &
    OldiHeavyBE => EOSTableIn % DV % Indices % iHeavyBindingEnergy, &
    OldiThermEnergy => EOSTableIn % DV % Indices % iThermalEnergy, &
    OldiGamma1 => EOSTableIn % DV % Indices % iGamma1 )

    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPressure, OldiPressure )
    EOSTableOut % DV % Indices % iPressure = NewiPressure
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiEntropy, OldiEntropy )
    EOSTableOut % DV % Indices % iEntropyPerBaryon = NewiEntropy
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiIntEnergy, OldiIntEnergy )
    EOSTableOut % DV % Indices % iInternalEnergyDensity = NewiIntEnergy
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiEChemPot, OldiEChemPot )
    EOSTableOut % DV % Indices % iElectronChemicalPotential = NewiEChemPot
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPChemPot, OldiPChemPot )
    EOSTableOut % DV % Indices % iProtonChemicalPotential = NewiPChemPot
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNChemPot, OldiNChemPot )
    EOSTableOut % DV % Indices % iNeutronChemicalPotential = NewiNChemPot
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPMassFrac, OldiPMassFrac )
    EOSTableOut % DV % Indices % iProtonMassFraction = NewiPMassFrac
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNMassFrac, OldiNMassFrac )
    EOSTableOut % DV % Indices % iNeutronMassFraction = NewiNMassFrac
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiAMassFrac, OldiAMassFrac )
    EOSTableOut % DV % Indices % iAlphaMassFraction = NewiAMassFrac
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHMassFrac, OldiHMassFrac )
    EOSTableOut % DV % Indices % iHeavyMassFraction = NewiHMassFrac
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHCharNum, OldiHCharNum )
    EOSTableOut % DV % Indices % iHeavyChargeNumber = NewiHCharNum
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHMassNum, OldiHMassNum )
    EOSTableOut % DV % Indices % iHeavyMassNumber = NewiHMassNum
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHeavyBE, OldiHeavyBE )
    EOSTableOut % DV % Indices % iHeavyBindingEnergy = NewiHeavyBE
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiThermEnergy, OldiThermEnergy )
    EOSTableOut % DV % Indices % iThermalEnergy = NewiThermEnergy
    CALL TransferDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiGamma1, OldiGamma1 )
    EOSTableOut % DV % Indices % iGamma1 = NewiGamma1

    END ASSOCIATE

  END SUBROUTINE Match3DTableStructure

  SUBROUTINE EOSVertexQuery( irho, iT, iYe, EOSTable, Values )

    INTEGER                                    :: i, j
    INTEGER, DIMENSION(:), INTENT(in)          :: irho
    INTEGER, DIMENSION(:), INTENT(in)          :: iT
    INTEGER, DIMENSION(:), INTENT(in)          :: iYe
    TYPE(EquationOfStateTableType), INTENT(in) :: EOSTable
    REAL(dp), DIMENSION(:,:), INTENT(out)      :: Values

    DO i = 1, SIZE(irho)
      DO j = 1, EOSTable % DV % nVariables
        Values(i,j) &
          = 10.d0**( EOSTable % DV % Variables(j) % Values&
          ( irho(i), iT(i), iYe(i) ) ) -               &
          EOSTable % DV % Offsets(j)
      END DO
    END DO

  END SUBROUTINE EOSVertexQuery


  ! ---------------------------------------------------------------------- !
  ! ------------------------------ CompOSE SECTION ----------------------- !
  ! ---------------------------------------------------------------------- !
  SUBROUTINE WriteEquationOfStateCompOSETableHDF( EOSTable, EOSTableName_Option )

    TYPE(EquationOfStateComPOSETableType), INTENT(inout)        :: EOSTable
    CHARACTER(len=*),               INTENT(in), OPTIONAL :: EOSTableName_Option

    INTEGER(HID_T) :: file_id
    INTEGER(HID_T) :: group_id
    CHARACTER(256) :: EOSTableName

    IF( PRESENT( EOSTableName_Option ) )THEN
       EOSTableName = TRIM( EOSTableName_Option )
    ELSE
       EOSTableName = 'EquationOfStateTable.h5'
    END IF

    CALL OpenFileHDF( EOSTableName, .true., file_id )

    CALL OpenGroupHDF( "ThermoState", .true., file_id, group_id )
    CALL WriteThermoStateHDF( EOSTable % TS, group_id )
    CALL CloseGroupHDF( group_id )

    CALL OpenGroupHDF( "DependentVariables", .true., file_id, group_id )
    CALL WriteDependentVariablesHDF( EOSTable % DV, group_id )
    CALL CloseGroupHDF( group_id )

    CALL OpenGroupHDF( "Metadata", .true., file_id, group_id )
    CALL WriteEOSMetadataHDF( EOSTable % MD, group_id )
    CALL CloseGroupHDF( group_id )

    CALL CloseFileHDF( file_id )

  END SUBROUTINE WriteEquationOfStateCompOSETableHDF


  SUBROUTINE DescribeEquationOfStateCompOSETable( EOSTable )

    TYPE(EquationOfStateCompOSETableType), INTENT(inout) :: EOSTable

    INTEGER :: i

    ASSOCIATE( TS => EOSTable % TS )

    WRITE(*,*)
    WRITE(*,'(A2,A)') ' ', 'DescribeEquationOfStateCompOSETable'
    DO i = 1, 3

      WRITE(*,*)
      WRITE(*,'(A5,A21,I1.1,A3,A32)') &
        '', 'Independent Variable ', i, ' = ', TRIM( TS % Names(i) )
      WRITE(*,'(A7,A7,A20)') &
        '', 'Units: ', TRIM( TS % Units(i) )
      WRITE(*,'(A7,A12,ES12.4E2)') &
        '', 'Min Value = ', TS % minValues(i)
      WRITE(*,'(A7,A12,ES12.4E2)') &
        '', 'Max Value = ', TS % maxValues(i)
      WRITE(*,'(A7,A12,I4.4)') &
        '', 'nPoints   = ', TS % nPoints(i)

      IF ( TS % LogInterp(i) == 1 ) THEN
        WRITE (*,'(A7,A27)') &
          '', 'Grid Logarithmically Spaced'
      ELSE
        WRITE (*,'(A7,A20)') &
          '', 'Grid Linearly Spaced'
      END IF

    END DO

    END ASSOCIATE ! TS

    ASSOCIATE( DV => EOSTable % DV )

    WRITE(*,*)
    DO i = 1, EOSTable % nVariables

      WRITE (*,'(A5,A19,I3.3,A3,A32,A9,A20)') &
        '', 'Dependent Variable ', i, ' = ', TRIM( DV % Names(i) ), &
        '  Units: ', TRIM( DV % Units(i) )
    END DO
    WRITE(*,*)

    END ASSOCIATE ! DV

  END SUBROUTINE DescribeEquationOfStateCompOSETable

  SUBROUTINE ReadEquationOfStateComPOSETableHDF( EOSTable, FileName )

    USE MPI, ONLY: MPI_INITIALIZED, MPI_COMM_RANK, MPI_COMM_WORLD, MPI_SUCCESS

    TYPE(EquationOfStateCompOSETableType), INTENT(inout) :: EOSTable
    CHARACTER(len=*), INTENT(in)                  :: FileName

    LOGICAL                                       :: Describe, MPIIsInitialized
    INTEGER                                       :: MPIRank, MPIError
    INTEGER, DIMENSION(3)                         :: nPoints
    INTEGER                                       :: nVariables
    INTEGER(HID_T)                                :: file_id
    INTEGER(HID_T)                                :: group_id

    CALL OpenFileHDF( FileName, .false., file_id )

    CALL OpenGroupHDF( "DependentVariables", .false., file_id, group_id )

    CALL ReadDimensionsHDF( nPoints, group_id )
    CALL ReadNumberVariablesHDF( nVariables, group_id )
    CALL CloseGroupHDF( group_id )

    CALL AllocateEquationOfStateTable( EOSTable, nPoints , nVariables )

    CALL ReadThermoStateHDF( EOSTable % TS, file_id )

    CALL ReadDependentVariablesHDF( EOSTable % DV, file_id )

    CALL ReadEOSMetadataHDF( EOSTable % MD, file_id )

    Describe = .TRUE.
    CALL MPI_INITIALIZED( MPIIsInitialized, MPIError )
    IF( MPIError == MPI_SUCCESS .AND. MPIIsInitialized )THEN
      CALL MPI_COMM_RANK( MPI_COMM_WORLD, MPIRank, MPIError )
      IF( MPIError == MPI_SUCCESS ) Describe = Describe .AND. MPIRank == 0
    END IF
    IF( Describe ) CALL DescribeEquationOfStateCompOSETable( EOSTable )

    CALL CloseFileHDF( file_id )

  END SUBROUTINE ReadEquationOfStateComPOSETableHDF

  SUBROUTINE BroadcastEquationOfStateCompOSETableParallel &
               ( EOSTable, rootproc, myid, ierr,  COMMUNICATOR )

    USE MPI

    implicit none

    INTEGER, INTENT(in)                           :: rootproc
    INTEGER, INTENT(in)                           :: COMMUNICATOR
    INTEGER, INTENT(out)                          :: ierr !initialization variable for MPI
    INTEGER, INTENT(in)                           :: myid ! rank of each processor (MPI)
    TYPE(EquationOfStateCompOSETableType), INTENT(inout) :: EOSTable
    INTEGER, DIMENSION(3)                         :: nPoints
    INTEGER, DIMENSION(26)                        :: buffer
    INTEGER                                       :: nStates, nVariables, i
    INTEGER                                       :: i_count
    INTEGER                                       :: charlen
    CHARACTER(LEN=120), DIMENSION(7)              :: sendstring

    IF ( myid == rootproc ) THEN

      buffer( 1) = EOSTable % nPoints(1)
      buffer( 2) = EOSTable % nPoints(2)
      buffer( 3) = EOSTable % nPoints(3)
      buffer( 4) = EOSTable % nVariables
      buffer( 5) = EOSTable % DV % Indices % iPressure
      buffer( 6) = EOSTable % DV % Indices % iEntropyPerBaryon
      buffer( 7) = EOSTable % DV % Indices % iInternalEnergyDensity
      buffer( 8) = EOSTable % DV % Indices % iElectronChemicalPotential
      buffer( 9) = EOSTable % DV % Indices % iProtonChemicalPotential
      buffer(10) = EOSTable % DV % Indices % iNeutronChemicalPotential
      buffer(11) = EOSTable % DV % Indices % iProtonMassFraction
      buffer(12) = EOSTable % DV % Indices % iNeutronMassFraction
      buffer(13) = EOSTable % DV % Indices % iAlphaMassFraction
      buffer(14) = EOSTable % DV % Indices % iHeavyMassFraction
      buffer(15) = EOSTable % DV % Indices % iHeavyChargeNumber
      buffer(16) = EOSTable % DV % Indices % iHeavyMassNumber
      buffer(17) = EOSTable % DV % Indices % iHeavyBindingEnergy
      buffer(18) = EOSTable % DV % Indices % iThermalEnergy
      buffer(19) = EOSTable % DV % Indices % iGamma1
      buffer(20) = EOSTable % DV % Indices % iProtonEffMass
      buffer(21) = EOSTable % DV % Indices % iNeutronEffMass
      buffer(22) = EOSTable % DV % Indices % iProtonSelfEnergy
      buffer(23) = EOSTable % DV % Indices % iNeutronSelfEnergy
      buffer(24) = EOSTable % TS % Indices % iRho
      buffer(25) = EOSTable % TS % Indices % iT
      buffer(26) = EOSTable % TS % Indices % iYe

    END IF

    i_count = SIZE(buffer)

    CALL MPI_BCAST( buffer, i_count, MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

    IF ( myid /= rootproc ) THEN

      nPoints(1) = buffer(1)
      nPoints(2) = buffer(2)
      nPoints(3) = buffer(3)
      nVariables = buffer(4)

      CALL AllocateEquationOfStateTable( EOSTable, nPoints , nVariables )

      EOSTable % DV % Indices % iPressure                  = buffer( 5)
      EOSTable % DV % Indices % iEntropyPerBaryon          = buffer( 6)
      EOSTable % DV % Indices % iInternalEnergyDensity     = buffer( 7)
      EOSTable % DV % Indices % iElectronChemicalPotential = buffer( 8)
      EOSTable % DV % Indices % iProtonChemicalPotential   = buffer( 9)
      EOSTable % DV % Indices % iNeutronChemicalPotential  = buffer(10)
      EOSTable % DV % Indices % iProtonMassFraction        = buffer(11)
      EOSTable % DV % Indices % iNeutronMassFraction       = buffer(12)
      EOSTable % DV % Indices % iAlphaMassFraction         = buffer(13)
      EOSTable % DV % Indices % iHeavyMassFraction         = buffer(14)
      EOSTable % DV % Indices % iHeavyChargeNumber         = buffer(15)
      EOSTable % DV % Indices % iHeavyMassNumber           = buffer(16)
      EOSTable % DV % Indices % iHeavyBindingEnergy        = buffer(17)
      EOSTable % DV % Indices % iThermalEnergy             = buffer(18)
      EOSTable % DV % Indices % iGamma1                    = buffer(19)
      EOSTable % DV % Indices % iProtonEffMass             = buffer(20)
      EOSTable % DV % Indices % iNeutronEffMass            = buffer(21)
      EOSTable % DV % Indices % iProtonSelfEnergy          = buffer(22)
      EOSTable % DV % Indices % iNeutronSelfEnergy         = buffer(23)
      EOSTable % TS % Indices % iRho                       = buffer(24)
      EOSTable % TS % Indices % iT                         = buffer(25)
      EOSTable % TS % Indices % iYe                        = buffer(26)

    END IF

    i_count = PRODUCT(EOSTable % nPoints)

    nStates = 3

    DO i= 1, nStates
      CALL MPI_BCAST(EOSTable % TS % States(i) % Values(:), EOSTable % nPoints(i), &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    END DO

    CALL MPI_BCAST(EOSTable % TS % Names(:), nStates*32,                       &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % Units(:), nStates*32,                       &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % minValues(:), nStates,                      &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % maxValues(:), nStates,                      &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % LogInterp(:), nStates,                      &
                     MPI_INTEGER, rootproc, COMMUNICATOR, ierr )


    DO i= 1, EOSTable % nVariables
      CALL MPI_BCAST(EOSTable % DV % Variables(i) % Values(:,:,:), i_count,    &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    END DO

    CALL MPI_BCAST(EOSTable % DV % Names(:), EOSTable % nVariables*32,         &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Units(:), EOSTable % nVariables*32,         &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Offsets(:), EOSTable % nVariables,          &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % minValues(:), EOSTable % nVariables,        &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % maxValues(:), EOSTable % nVariables,        &
                     MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Repaired(:,:,:), i_count,                   &
                   MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

    sendstring(1) = EOSTable % MD % IDTag(1)
    sendstring(2) = EOSTable % MD % TableResolution(1)
    sendstring(3) = EOSTable % MD % NucEOSLink(1)
    sendstring(4) = EOSTable % MD % LeptonEOSLink(1)
    sendstring(5) = EOSTable % MD % SourceLink(1)
    sendstring(6) = EOSTable % MD % WLRevision(1)
    sendstring(7) = EOSTable % MD % TableLink(1)
    charlen       = 7 * 120

    CALL MPI_BCAST( sendstring, charlen, &
                     MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )

    EOSTable % MD % IDTag(1)           = sendstring(1)
    EOSTable % MD % TableResolution(1) = sendstring(2)
    EOSTable % MD % NucEOSLink(1)      = sendstring(3)
    EOSTable % MD % LeptonEOSLink(1)   = sendstring(4)
    EOSTable % MD % SourceLink(1)      = sendstring(5)
    EOSTable % MD % WLRevision(1)      = sendstring(6)
    EOSTable % MD % TableLink(1)       = sendstring(7)

  END SUBROUTINE BroadcastEquationOfStateCompOSETableParallel

  SUBROUTINE BroadcastHelmTableParallel( HelmTable, rootproc, myid, ierr, COMMUNICATOR )

    USE MPI

    implicit none

    INTEGER, INTENT(in) :: rootproc
    INTEGER, INTENT(in) :: COMMUNICATOR
    INTEGER, INTENT(out) :: ierr
    INTEGER, INTENT(in) :: myid

    TYPE(HelmTableType), INTENT(inout) :: HelmTable

    INTEGER, DIMENSION(2) :: helm_dims
    REAL(dp), DIMENSION(4) :: min_max_helm
    INTEGER :: i_count, nStates

    IF ( myid == rootproc ) THEN
        helm_dims(1) = HelmTable % nPointsDen
        helm_dims(2) = HelmTable % nPointsTemp
        min_max_helm(1) = HelmTable % mintemp
        min_max_helm(2) = HelmTable % maxtemp
        min_max_helm(3) = HelmTable % mindens
        min_max_helm(4) = HelmTable % maxdens
    END IF

    CALL MPI_BCAST( helm_dims, 2, MPI_INTEGER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( min_max_helm, 4, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    CALL MPI_BCAST( HelmTable % lepton_mass, 1, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % ThermalConstant, 1, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % HbarC, 1, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % NumberPerMass, 1, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % DensityScale, 1, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    IF ( myid /= rootproc ) THEN
        HelmTable % nPointsDen = helm_dims(1)
        HelmTable % nPointsTemp = helm_dims(2)
        HelmTable % mintemp = min_max_helm(1)
        HelmTable % maxtemp = min_max_helm(2)
        HelmTable % mindens = min_max_helm(3)
        HelmTable % maxdens = min_max_helm(4)
        HelmTable % Log10MinTemp = LOG10( HelmTable % mintemp )
        HelmTable % Log10TempStep = ( LOG10( HelmTable % maxtemp ) - HelmTable % Log10MinTemp ) &
                                    / REAL( HelmTable % nPointsTemp - 1, dp )
        HelmTable % Log10MinDens = LOG10( HelmTable % mindens )
        HelmTable % Log10DensStep = ( LOG10( HelmTable % maxdens ) - HelmTable % Log10MinDens ) &
                                    / REAL( HelmTable % nPointsDen - 1, dp )
        CALL AllocateHelmholtzTable(HelmTable, helm_dims)
    END IF

    ! 1D arrays in density
    i_count = HelmTable % nPointsDen
    CALL MPI_BCAST( HelmTable % d, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dd, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dd2, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % ddi, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dd2i, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    ! 1D arrays in temperature
    i_count = HelmTable % nPointsTemp
    CALL MPI_BCAST( HelmTable % t, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dt, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dt2, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dti, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dt2i, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    i_count = SIZE( HelmTable % PairTemperature )
    CALL MPI_BCAST( HelmTable % PairTemperature, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    IF ( myid /= rootproc ) THEN
        HelmTable % Log10PairTempMin  = LOG10( HelmTable % PairTemperature(1) )
        HelmTable % Log10PairTempSpan = LOG10( HelmTable % PairTemperature(i_count) ) &
                                        - HelmTable % Log10PairTempMin
    END IF
    CALL MPI_BCAST( HelmTable % PairLogP0, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % PairDLogP0dT, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % PairD2LogP0dT2, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % PairLogA0, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % PairDLogA0dT, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % PairD2LogA0dT2, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    i_count = SIZE(HelmTable%PairDensitySeries)
    CALL MPI_BCAST( HelmTable % PairDensitySeries, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    i_count = SIZE(HelmTable%FreeEnergyDeparture)
    CALL MPI_BCAST( HelmTable % FreeEnergyDeparture, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    i_count = HelmTable % nPointsDen * HelmTable % nPointsTemp
    CALL MPI_BCAST( HelmTable % f,     i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % fd,    i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % ft,    i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % fdd,   i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % ftt,   i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % fdt,   i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % fddt,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % fdtt,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % fddtt, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    CALL MPI_BCAST( HelmTable % dpdf,   i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dpdfd,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dpdft,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % dpdfdt, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    CALL MPI_BCAST( HelmTable % ef,   i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % efd,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % eft,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % efdt, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

    CALL MPI_BCAST( HelmTable % xf,   i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % xfd,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % xft,  i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST( HelmTable % xfdt, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

  END SUBROUTINE BroadcastHelmTableParallel

  ! SUBROUTINE BroadcastMuonTableParallel( MuonTable, rootproc, myid, ierr, COMMUNICATOR )

  !   USE MPI

  !   implicit none

  !   INTEGER, INTENT(in)  :: rootproc
  !   INTEGER, INTENT(in)  :: COMMUNICATOR
  !   INTEGER, INTENT(out) :: ierr
  !   INTEGER, INTENT(in)  :: myid

  !   TYPE(MuonTableType), INTENT(inout) :: MuonTable

  !   INTEGER, DIMENSION(2) :: muon_dims
  !   INTEGER :: i_count

  !   ! Broadcast dimensions first
  !   IF ( myid == rootproc ) THEN
  !       muon_dims(1) = MuonTable % nPointsTemp
  !       muon_dims(2) = MuonTable % nPointsDen
  !   END IF

  !   CALL MPI_BCAST( muon_dims, 2, MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

  !   CALL MPI_BCAST( MuonTable % eos_MinD, 1, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

  !   ! Allocate arrays on receiving processes
  !   IF ( myid /= rootproc ) THEN
  !       MuonTable % nPointsTemp = muon_dims(1)
  !       MuonTable % nPointsDen = muon_dims(2)
  !       CALL AllocateMuonTable(MuonTable, muon_dims)
  !   END IF

  !   ! Broadcast 1D arrays
  !   CALL MPI_BCAST( MuonTable % t, muon_dims(1), MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

  !   ! Broadcast 2D arrays
  !   i_count = MuonTable % nPointsDen * MuonTable % nPointsTemp
  !   CALL MPI_BCAST( MuonTable % rhoym, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   CALL MPI_BCAST( MuonTable % p, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   CALL MPI_BCAST( MuonTable % e, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   CALL MPI_BCAST( MuonTable % s, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   CALL MPI_BCAST( MuonTable % mu, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   ! These are not actually read/written/used
  !   ! CALL MPI_BCAST( MuonTable % dlnPdlnrho, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   ! CALL MPI_BCAST( MuonTable % dlnPdlnT, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   ! CALL MPI_BCAST( MuonTable % dlnsdlnrho, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   ! CALL MPI_BCAST( MuonTable % dlnsdlnT, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   ! CALL MPI_BCAST( MuonTable % dlnedlnrho, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
  !   ! CALL MPI_BCAST( MuonTable % dlnedlnT, i_count, MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )

  ! END SUBROUTINE BroadcastMuonTableParallel

  SUBROUTINE TransferCompOSEDependentVariables( OldDV, NewDV, NewLocation, OldLocation )

    TYPE(DependentVariablesCompOSEType), INTENT(in)     :: OldDV
    TYPE(DependentVariablesCompOSEType), INTENT(inout)  :: NewDV
    INTEGER, INTENT(in)                          :: OldLocation
    INTEGER, INTENT(in)                          :: NewLocation

     IF ( NewLocation == 0 ) THEN
       WRITE (*,*) "Dependent Variable  ", OldDV % Names( OldLocation ), &
                   "omitted"
       RETURN
     END IF

     NewDV % Variables( NewLocation ) % Values(:,:,:) &
               = OldDV % Variables( OldLocation ) % Values(:,:,:)
     NewDV % Names( NewLocation ) = OldDV % Names( OldLocation )
     NewDV % Units( NewLocation ) = OldDV % Units( OldLocation )
     NewDV % Offsets( NewLocation ) = OldDV % OffSets( OldLocation )

  END SUBROUTINE TransferCompOSEDependentVariables

  SUBROUTINE MatchCompOSETableStructure( EOSTableIn, EOSTableOut, NewDVID, NewnVariables )

    TYPE(EquationOfStateCompOSETableType), INTENT(in)    :: EOSTableIn
    TYPE(EquationOfStateCompOSETableType), INTENT(out)   :: EOSTableOut
    TYPE(DVIDCompOSEType), INTENT(in)                    :: NewDVID
    INTEGER, INTENT(in)                                  :: NewnVariables

    CALL AllocateEquationOfStateTable( EOSTableOut, EOSTableIn % nPoints, &
                                     NewnVariables )

    EOSTableOut % DV % Indices = NewDVID
    EOSTableOut % DV % Repaired(:,:,:) = EOSTableIn % DV % Repaired(:,:,:)

    EOSTableOut % TS = EOSTableIn % TS
    EOSTableOut % MD = EOSTableIn % MD

    ASSOCIATE( &

    NewiPressure => NewDVID % iPressure, &
    NewiEntropy => NewDVID % iEntropyPerBaryon, &
    NewiIntEnergy => NewDVID % iInternalEnergyDensity, &
    NewiEChemPot => NewDVID % iElectronChemicalPotential, &
    NewiPChemPot => NewDVID % iProtonChemicalPotential, &
    NewiNChemPot => NewDVID % iNeutronChemicalPotential, &
    NewiPMassFrac => NewDVID % iProtonMassFraction, &
    NewiNMassFrac => NewDVID % iNeutronMassFraction, &
    NewiAMassFrac => NewDVID % iAlphaMassFraction, &
    NewiHMassFrac => NewDVID % iHeavyMassFraction, &
    NewiHCharNum => NewDVID % iHeavyChargeNumber, &
    NewiHMassNum => NewDVID % iHeavyMassNumber, &
    NewiHeavyBE => NewDVID % iHeavyBindingEnergy, &
    NewiThermEnergy => NewDVID % iThermalEnergy, &
    NewiGamma1 => NewDVID % iGamma1, &
    NewiProtonEffMass => NewDVID % iProtonEffMass, &
    NewiNeutronEffMass => NewDVID % iNeutronEffMass, &
    NewiProtonSelfEnergy => NewDVID % iProtonSelfEnergy, &
    NewiNeutronSelfEnergy => NewDVID % iNeutronSelfEnergy, &

    OldiPressure => EOSTableIn % DV % Indices % iPressure , &
    OldiEntropy => EOSTableIn % DV % Indices % iEntropyPerBaryon, &
    OldiIntEnergy => EOSTableIn % DV % Indices % iInternalEnergyDensity, &
    OldiEChemPot => EOSTableIn % DV % Indices % iElectronChemicalPotential, &
    OldiPChemPot => EOSTableIn % DV % Indices % iProtonChemicalPotential, &
    OldiNChemPot => EOSTableIn % DV % Indices % iNeutronChemicalPotential, &
    OldiPMassFrac => EOSTableIn % DV % Indices % iProtonMassFraction, &
    OldiNMassFrac => EOSTableIn % DV % Indices % iNeutronMassFraction, &
    OldiAMassFrac => EOSTableIn % DV % Indices % iAlphaMassFraction, &
    OldiHMassFrac => EOSTableIn % DV % Indices % iHeavyMassFraction, &
    OldiHCharNum => EOSTableIn % DV % Indices % iHeavyChargeNumber, &
    OldiHMassNum => EOSTableIn % DV % Indices % iHeavyMassNumber, &
    OldiHeavyBE => EOSTableIn % DV % Indices % iHeavyBindingEnergy, &
    OldiThermEnergy => EOSTableIn % DV % Indices % iThermalEnergy, &
    OldiGamma1 => EOSTableIn % DV % Indices % iGamma1, &
    OldiProtonEffMass => EOSTableIn % DV % Indices % iProtonEffMass, &
    OldiNeutronEffMass => EOSTableIn % DV % Indices % iNeutronEffMass, &
    OldiProtonSelfEnergy => EOSTableIn % DV % Indices % iProtonSelfEnergy, &
    OldiNeutronSelfEnergy => EOSTableIn % DV % Indices % iNeutronSelfEnergy)

    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPressure, OldiPressure )
    EOSTableOut % DV % Indices % iPressure = NewiPressure
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiEntropy, OldiEntropy )
    EOSTableOut % DV % Indices % iEntropyPerBaryon = NewiEntropy
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiIntEnergy, OldiIntEnergy )
    EOSTableOut % DV % Indices % iInternalEnergyDensity = NewiIntEnergy
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiEChemPot, OldiEChemPot )
    EOSTableOut % DV % Indices % iElectronChemicalPotential = NewiEChemPot
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPChemPot, OldiPChemPot )
    EOSTableOut % DV % Indices % iProtonChemicalPotential = NewiPChemPot
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNChemPot, OldiNChemPot )
    EOSTableOut % DV % Indices % iNeutronChemicalPotential = NewiNChemPot
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPMassFrac, OldiPMassFrac )
    EOSTableOut % DV % Indices % iProtonMassFraction = NewiPMassFrac
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNMassFrac, OldiNMassFrac )
    EOSTableOut % DV % Indices % iNeutronMassFraction = NewiNMassFrac
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiAMassFrac, OldiAMassFrac )
    EOSTableOut % DV % Indices % iAlphaMassFraction = NewiAMassFrac
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHMassFrac, OldiHMassFrac )
    EOSTableOut % DV % Indices % iHeavyMassFraction = NewiHMassFrac
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHCharNum, OldiHCharNum )
    EOSTableOut % DV % Indices % iHeavyChargeNumber = NewiHCharNum
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHMassNum, OldiHMassNum )
    EOSTableOut % DV % Indices % iHeavyMassNumber = NewiHMassNum
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHeavyBE, OldiHeavyBE )
    EOSTableOut % DV % Indices % iHeavyBindingEnergy = NewiHeavyBE
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiThermEnergy, OldiThermEnergy )
    EOSTableOut % DV % Indices % iThermalEnergy = NewiThermEnergy
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiGamma1, OldiGamma1 )
    EOSTableOut % DV % Indices % iGamma1 = NewiGamma1
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiProtonEffMass, OldiProtonEffMass )
    EOSTableOut % DV % Indices % iProtonEffMass = NewiProtonEffMass
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                    NewiNeutronEffMass, OldiNeutronEffMass )
    EOSTableOut % DV % Indices % iNeutronEffMass = NewiNeutronEffMass
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                    NewiProtonSelfEnergy, OldiProtonSelfEnergy )
    EOSTableOut % DV % Indices % iProtonSelfEnergy = NewiProtonSelfEnergy
    CALL TransferCompOSEDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                    NewiNeutronSelfEnergy, OldiNeutronSelfEnergy )
    EOSTableOut % DV % Indices % iNeutronSelfEnergy = NewiNeutronSelfEnergy

    END ASSOCIATE

  END SUBROUTINE MatchCompOSETableStructure


  ! ---------------------------------------------------------------------- !
  ! --------------------------------- 4D SECTION ------------------------- !
  ! ---------------------------------------------------------------------- !

  SUBROUTINE DescribeEquationOfState4DTable( EOSTable )

    TYPE(EquationOfState4DTableType), INTENT(inout) :: EOSTable

    INTEGER :: i

    ASSOCIATE( TS => EOSTable % TS )

    WRITE(*,*)
    WRITE(*,'(A2,A)') ' ', 'DescribeEquationOfState4DTable'
    DO i = 1, 4

      WRITE(*,*)
      WRITE(*,'(A5,A21,I1.1,A3,A32)') &
        '', 'Independent Variable ', i, ' = ', TRIM( TS % Names(i) )
      WRITE(*,'(A7,A7,A20)') &
        '', 'Units: ', TRIM( TS % Units(i) )
      WRITE(*,'(A7,A12,ES12.4E2)') &
        '', 'Min Value = ', TS % minValues(i)
      WRITE(*,'(A7,A12,ES12.4E2)') &
        '', 'Max Value = ', TS % maxValues(i)
      WRITE(*,'(A7,A12,I4.4)') &
        '', 'nPoints   = ', TS % nPoints(i)

      IF ( TS % LogInterp(i) == 1 ) THEN
        WRITE (*,'(A7,A27)') &
          '', 'Grid Logarithmically Spaced'
      ELSE
        WRITE (*,'(A7,A20)') &
          '', 'Grid Linearly Spaced'
      END IF

    END DO

    END ASSOCIATE ! TS

    ASSOCIATE( DV => EOSTable % DV )

    WRITE(*,*)
    DO i = 1, EOSTable % nVariables

      WRITE (*,'(A5,A19,I3.3,A3,A32,A9,A20)') &
        '', 'Dependent Variable ', i, ' = ', TRIM( DV % Names(i) ), &
        '  Units: ', TRIM( DV % Units(i) )
    END DO
    WRITE(*,*)

    END ASSOCIATE ! DV

  END SUBROUTINE DescribeEquationOfState4DTable


  SUBROUTINE WriteEquationOfState4DTableHDF( EOSTable, EOSTableName_Option )

    TYPE(EquationOfState4DTableType), INTENT(inout)        :: EOSTable
    CHARACTER(len=*),                 INTENT(in), OPTIONAL :: EOSTableName_Option

    INTEGER(HID_T) :: file_id
    INTEGER(HID_T) :: group_id
    CHARACTER(256) :: EOSTableName

    IF( PRESENT( EOSTableName_Option ) )THEN
       EOSTableName = TRIM( EOSTableName_Option )
    ELSE
       EOSTableName = 'EquationOfStateTable.h5'
    END IF

    CALL OpenFileHDF( EOSTableName, .true., file_id )

    CALL OpenGroupHDF( "ThermoState", .true., file_id, group_id )
    CALL WriteThermoStateHDF( EOSTable % TS, group_id )
    CALL CloseGroupHDF( group_id )

    CALL OpenGroupHDF( "DependentVariables", .true., file_id, group_id )
    CALL WriteDependentVariablesHDF( EOSTable % DV, group_id )
    CALL CloseGroupHDF( group_id )

    CALL OpenGroupHDF( "Metadata", .true., file_id, group_id )
    CALL WriteEOSMetadataHDF( EOSTable % MD, group_id )
    CALL CloseGroupHDF( group_id )

    CALL CloseFileHDF( file_id )

  END SUBROUTINE WriteEquationOfState4DTableHDF

  SUBROUTINE ReadEquationOfState4DTableHDF( EOSTable, FileName )

    TYPE(EquationOfState4DTableType), INTENT(inout) :: EOSTable
    CHARACTER(len=*), INTENT(in)                    :: FileName

    INTEGER, DIMENSION(4)                           :: nPoints
    INTEGER                                         :: nVariables
    INTEGER(HID_T)                                  :: file_id
    INTEGER(HID_T)                                  :: group_id

    CALL OpenFileHDF( FileName, .false., file_id )

    CALL OpenGroupHDF( "DependentVariables", .false., file_id, group_id )

    CALL ReadDimensionsHDF( nPoints, group_id )
    CALL ReadNumberVariablesHDF( nVariables, group_id )
    CALL CloseGroupHDF( group_id )

    CALL AllocateEquationOfStateTable( EOSTable, nPoints , nVariables )

    CALL ReadThermoStateHDF( EOSTable % TS, file_id )

    CALL ReadDependentVariablesHDF( EOSTable % DV, file_id )

    CALL ReadEOSMetadataHDF( EOSTable % MD, file_id )

    CALL DescribeEquationOfStateTable( EOSTable )

    CALL CloseFileHDF( file_id )

  END SUBROUTINE ReadEquationOfState4DTableHDF

  SUBROUTINE Match4DTableStructure( EOSTableIn, EOSTableOut, NewDVID, NewnVariables )

    TYPE(EquationOfState4DTableType), INTENT(in)    :: EOSTableIn
    TYPE(EquationOfState4DTableType), INTENT(out)   :: EOSTableOut
    TYPE(DVID4DType), INTENT(in)                    :: NewDVID
    INTEGER, INTENT(in)                             :: NewnVariables

    CALL AllocateEquationOfStateTable( EOSTableOut, EOSTableIn % nPoints, &
                                     NewnVariables )

    EOSTableOut % DV % Indices = NewDVID
    EOSTableOut % DV % Repaired(:,:,:,:) = EOSTableIn % DV % Repaired(:,:,:,:)

    EOSTableOut % TS = EOSTableIn % TS
    EOSTableOut % MD = EOSTableIn % MD

    ASSOCIATE( &

    NewiPressure => NewDVID % iPressure, &
    NewiEntropy => NewDVID % iEntropyPerBaryon, &
    NewiIntEnergy => NewDVID % iInternalEnergyDensity, &
    NewiEChemPot => NewDVID % iElectronChemicalPotential, &
    NewiPChemPot => NewDVID % iProtonChemicalPotential, &
    NewiNChemPot => NewDVID % iNeutronChemicalPotential, &
    NewiPMassFrac => NewDVID % iProtonMassFraction, &
    NewiNMassFrac => NewDVID % iNeutronMassFraction, &
    NewiAMassFrac => NewDVID % iAlphaMassFraction, &
    NewiHMassFrac => NewDVID % iHeavyMassFraction, &
    NewiHCharNum => NewDVID % iHeavyChargeNumber, &
    NewiHMassNum => NewDVID % iHeavyMassNumber, &
    NewiHeavyBE => NewDVID % iHeavyBindingEnergy, &
    NewiThermEnergy => NewDVID % iThermalEnergy, &
    NewiGamma1 => NewDVID % iGamma1, &
    NewiProtonSelfEnergy => NewDVID % iProtonSelfEnergy, &
    NewiNeutronSelfEnergy => NewDVID % iNeutronSelfEnergy, &
    NewiProtonEffMass => NewDVID % iProtonEffMass, &
    NewiNeutronEffMass => NewDVID % iNeutronEffMass, &

    OldiPressure => EOSTableIn % DV % Indices % iPressure , &
    OldiEntropy => EOSTableIn % DV % Indices % iEntropyPerBaryon, &
    OldiIntEnergy => EOSTableIn % DV % Indices % iInternalEnergyDensity, &
    OldiEChemPot => EOSTableIn % DV % Indices % iElectronChemicalPotential, &
    OldiPChemPot => EOSTableIn % DV % Indices % iProtonChemicalPotential, &
    OldiNChemPot => EOSTableIn % DV % Indices % iNeutronChemicalPotential, &
    OldiPMassFrac => EOSTableIn % DV % Indices % iProtonMassFraction, &
    OldiNMassFrac => EOSTableIn % DV % Indices % iNeutronMassFraction, &
    OldiAMassFrac => EOSTableIn % DV % Indices % iAlphaMassFraction, &
    OldiHMassFrac => EOSTableIn % DV % Indices % iHeavyMassFraction, &
    OldiHCharNum => EOSTableIn % DV % Indices % iHeavyChargeNumber, &
    OldiHMassNum => EOSTableIn % DV % Indices % iHeavyMassNumber, &
    OldiHeavyBE => EOSTableIn % DV % Indices % iHeavyBindingEnergy, &
    OldiThermEnergy => EOSTableIn % DV % Indices % iThermalEnergy, &
    OldiGamma1 => EOSTableIn % DV % Indices % iGamma1, &
    OldiProtonSelfEnergy => EOSTableIn % DV % Indices % iProtonSelfEnergy, &
    OldiNeutronSelfEnergy => EOSTableIn % DV % Indices % iNeutronSelfEnergy, &
    OldiProtonEffMass => EOSTableIn % DV % Indices % iProtonEffMass, &
    OldiNeutronEffMass => EOSTableIn % DV % Indices % iNeutronEffMass )

    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPressure, OldiPressure )
    EOSTableOut % DV % Indices % iPressure = NewiPressure
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiEntropy, OldiEntropy )
    EOSTableOut % DV % Indices % iEntropyPerBaryon = NewiEntropy
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiIntEnergy, OldiIntEnergy )
    EOSTableOut % DV % Indices % iInternalEnergyDensity = NewiIntEnergy
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiEChemPot, OldiEChemPot )
    EOSTableOut % DV % Indices % iElectronChemicalPotential = NewiEChemPot
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPChemPot, OldiPChemPot )
    EOSTableOut % DV % Indices % iProtonChemicalPotential = NewiPChemPot
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNChemPot, OldiNChemPot )
    EOSTableOut % DV % Indices % iNeutronChemicalPotential = NewiNChemPot
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiPMassFrac, OldiPMassFrac )
    EOSTableOut % DV % Indices % iProtonMassFraction = NewiPMassFrac
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNMassFrac, OldiNMassFrac )
    EOSTableOut % DV % Indices % iNeutronMassFraction = NewiNMassFrac
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiAMassFrac, OldiAMassFrac )
    EOSTableOut % DV % Indices % iAlphaMassFraction = NewiAMassFrac
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHMassFrac, OldiHMassFrac )
    EOSTableOut % DV % Indices % iHeavyMassFraction = NewiHMassFrac
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHCharNum, OldiHCharNum )
    EOSTableOut % DV % Indices % iHeavyChargeNumber = NewiHCharNum
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHMassNum, OldiHMassNum )
    EOSTableOut % DV % Indices % iHeavyMassNumber = NewiHMassNum
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiHeavyBE, OldiHeavyBE )
    EOSTableOut % DV % Indices % iHeavyBindingEnergy = NewiHeavyBE
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiThermEnergy, OldiThermEnergy )
    EOSTableOut % DV % Indices % iThermalEnergy = NewiThermEnergy
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiGamma1, OldiGamma1 )
    EOSTableOut % DV % Indices % iGamma1 = NewiGamma1
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiProtonSelfEnergy, OldiProtonSelfEnergy )
    EOSTableOut % DV % Indices % iProtonSelfEnergy = NewiProtonSelfEnergy
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNeutronSelfEnergy, OldiNeutronSelfEnergy )
    EOSTableOut % DV % Indices % iNeutronSelfEnergy = NewiNeutronSelfEnergy
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiProtonEffMass, OldiProtonEffMass )
    EOSTableOut % DV % Indices % iProtonEffMass = NewiProtonEffMass
    CALL Transfer4DDependentVariables( EOSTableIn % DV, EOSTableOut % DV, &
                                     NewiNeutronEffMass, OldiNeutronEffMass )
    EOSTableOut % DV % Indices % iNeutronEffMass = NewiNeutronEffMass

    END ASSOCIATE

  END SUBROUTINE Match4DTableStructure

  SUBROUTINE Transfer4DDependentVariables( OldDV, NewDV, NewLocation, OldLocation )

    TYPE(DependentVariables4DType), INTENT(in)     :: OldDV
    TYPE(DependentVariables4DType), INTENT(inout)  :: NewDV
    INTEGER, INTENT(in)                            :: OldLocation
    INTEGER, INTENT(in)                            :: NewLocation

     IF ( NewLocation == 0 ) THEN
       WRITE (*,*) "Dependent Variable  ", OldDV % Names( OldLocation ), &
                   "omitted"
       RETURN
     END IF

     NewDV % Variables( NewLocation ) % Values(:,:,:,:) &
               = OldDV % Variables( OldLocation ) % Values(:,:,:,:)
     NewDV % Names( NewLocation ) = OldDV % Names( OldLocation )
     NewDV % Units( NewLocation ) = OldDV % Units( OldLocation )
     NewDV % Offsets( NewLocation ) = OldDV % OffSets( OldLocation )

  END SUBROUTINE Transfer4DDependentVariables


  SUBROUTINE BroadcastEquationOfState4DTableParallel &
    ( EOSTable, rootproc, myid, ierr,  COMMUNICATOR )

    USE MPI

    implicit none

    INTEGER, INTENT(in)                             :: rootproc
    INTEGER, INTENT(in)                             :: COMMUNICATOR
    INTEGER, INTENT(out)                            :: ierr !initialization variable for MPI
    INTEGER, INTENT(in)                             :: myid ! rank of each processor (MPI)
    TYPE(EquationOfState4DTableType), INTENT(inout) :: EOSTable
    INTEGER, DIMENSION(4)                           :: nPoints
    INTEGER, DIMENSION(29)                          :: buffer
    INTEGER                                         :: nStates, nVariables, i
    INTEGER                                         :: i_count
    INTEGER                                         :: charlen
    CHARACTER(LEN=120), DIMENSION(7)                :: sendstring

    IF ( myid == rootproc ) THEN

    buffer( 1) = EOSTable % nPoints(1)
    buffer( 2) = EOSTable % nPoints(2)
    buffer( 3) = EOSTable % nPoints(3)
    buffer( 4) = EOSTable % nPoints(4)
    buffer( 5) = EOSTable % nVariables
    buffer( 6) = EOSTable % DV % Indices % iPressure
    buffer( 7) = EOSTable % DV % Indices % iEntropyPerBaryon
    buffer( 8) = EOSTable % DV % Indices % iInternalEnergyDensity
    buffer( 9) = EOSTable % DV % Indices % iElectronChemicalPotential
    buffer(10) = EOSTable % DV % Indices % iProtonChemicalPotential
    buffer(11) = EOSTable % DV % Indices % iNeutronChemicalPotential
    buffer(12) = EOSTable % DV % Indices % iProtonMassFraction
    buffer(13) = EOSTable % DV % Indices % iNeutronMassFraction
    buffer(14) = EOSTable % DV % Indices % iAlphaMassFraction
    buffer(15) = EOSTable % DV % Indices % iHeavyMassFraction
    buffer(16) = EOSTable % DV % Indices % iHeavyChargeNumber
    buffer(17) = EOSTable % DV % Indices % iHeavyMassNumber
    buffer(18) = EOSTable % DV % Indices % iHeavyBindingEnergy
    buffer(19) = EOSTable % DV % Indices % iThermalEnergy
    buffer(20) = EOSTable % DV % Indices % iGamma1
    buffer(21) = EOSTable % DV % Indices % iProtonSelfEnergy
    buffer(22) = EOSTable % DV % Indices % iNeutronSelfEnergy
    buffer(23) = EOSTable % TS % Indices % iRho
    buffer(24) = EOSTable % TS % Indices % iT
    buffer(25) = EOSTable % TS % Indices % iYe
    buffer(26) = EOSTable % TS % Indices % iYm
    buffer(27) = EOSTable % DV % Indices % iMuonChemicalPotential
    buffer(28) = EOSTable % DV % Indices % iProtonEffMass
    buffer(29) = EOSTable % DV % Indices % iNeutronEffMass

    END IF

    i_count = SIZE(buffer)

    CALL MPI_BCAST( buffer, i_count, MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

    IF ( myid /= rootproc ) THEN

    nPoints(1) = buffer(1)
    nPoints(2) = buffer(2)
    nPoints(3) = buffer(3)
    nPoints(4) = buffer(4)
    nVariables = buffer(5)

    CALL AllocateEquationOfStateTable( EOSTable, nPoints , nVariables )

    EOSTable % DV % Indices % iPressure                  = buffer( 6)
    EOSTable % DV % Indices % iEntropyPerBaryon          = buffer( 7)
    EOSTable % DV % Indices % iInternalEnergyDensity     = buffer( 8)
    EOSTable % DV % Indices % iElectronChemicalPotential = buffer( 9)
    EOSTable % DV % Indices % iProtonChemicalPotential   = buffer(10)
    EOSTable % DV % Indices % iNeutronChemicalPotential  = buffer(11)
    EOSTable % DV % Indices % iProtonMassFraction        = buffer(12)
    EOSTable % DV % Indices % iNeutronMassFraction       = buffer(13)
    EOSTable % DV % Indices % iAlphaMassFraction         = buffer(14)
    EOSTable % DV % Indices % iHeavyMassFraction         = buffer(15)
    EOSTable % DV % Indices % iHeavyChargeNumber         = buffer(16)
    EOSTable % DV % Indices % iHeavyMassNumber           = buffer(17)
    EOSTable % DV % Indices % iHeavyBindingEnergy        = buffer(18)
    EOSTable % DV % Indices % iThermalEnergy             = buffer(19)
    EOSTable % DV % Indices % iGamma1                    = buffer(20)
    EOSTable % DV % Indices % iProtonSelfEnergy          = buffer(21)
    EOSTable % DV % Indices % iNeutronSelfEnergy         = buffer(22)
    EOSTable % TS % Indices % iRho                       = buffer(23)
    EOSTable % TS % Indices % iT                         = buffer(24)
    EOSTable % TS % Indices % iYe                        = buffer(25)
    EOSTable % TS % Indices % iYm                        = buffer(26)
    EOSTable % DV % Indices % iMuonChemicalPotential     = buffer(27)
    EOSTable % DV % Indices % iProtonEffMass             = buffer(28)
    EOSTable % DV % Indices % iNeutronEffMass            = buffer(29)

    END IF

    i_count = PRODUCT(EOSTable % nPoints)

    nStates = 4

    DO i= 1, nStates
    CALL MPI_BCAST(EOSTable % TS % States(i) % Values(:), EOSTable % nPoints(i), &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    END DO

    CALL MPI_BCAST(EOSTable % TS % Names(:), nStates*32,                       &
              MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % Units(:), nStates*32,                       &
              MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % minValues(:), nStates,                      &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % maxValues(:), nStates,                      &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % TS % LogInterp(:), nStates,                      &
              MPI_INTEGER, rootproc, COMMUNICATOR, ierr )


    DO i= 1, EOSTable % nVariables
    CALL MPI_BCAST(EOSTable % DV % Variables(i) % Values(:,:,:,:), i_count,    &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    END DO

    CALL MPI_BCAST(EOSTable % DV % Names(:), EOSTable % nVariables*32,         &
              MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Units(:), EOSTable % nVariables*32,         &
              MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Offsets(:), EOSTable % nVariables,          &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % minValues(:), EOSTable % nVariables,        &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % maxValues(:), EOSTable % nVariables,        &
              MPI_DOUBLE_PRECISION, rootproc, COMMUNICATOR, ierr )
    CALL MPI_BCAST(EOSTable % DV % Repaired(:,:,:,:), i_count,                   &
            MPI_INTEGER, rootproc, COMMUNICATOR, ierr )

    sendstring(1) = EOSTable % MD % IDTag(1)
    sendstring(2) = EOSTable % MD % TableResolution(1)
    sendstring(3) = EOSTable % MD % NucEOSLink(1)
    sendstring(4) = EOSTable % MD % LeptonEOSLink(1)
    sendstring(5) = EOSTable % MD % SourceLink(1)
    sendstring(6) = EOSTable % MD % WLRevision(1)
    sendstring(7) = EOSTable % MD % TableLink(1)
    charlen       = 7 * 120

    CALL MPI_BCAST( sendstring, charlen, &
              MPI_CHARACTER, rootproc, COMMUNICATOR, ierr )

    EOSTable % MD % IDTag(1)           = sendstring(1)
    EOSTable % MD % TableResolution(1) = sendstring(2)
    EOSTable % MD % NucEOSLink(1)      = sendstring(3)
    EOSTable % MD % LeptonEOSLink(1)   = sendstring(4)
    EOSTable % MD % SourceLink(1)      = sendstring(5)
    EOSTable % MD % WLRevision(1)      = sendstring(6)
    EOSTable % MD % TableLink(1)       = sendstring(7)

  END SUBROUTINE BroadcastEquationOfState4DTableParallel

END MODULE wlEOSIOModuleHDF
