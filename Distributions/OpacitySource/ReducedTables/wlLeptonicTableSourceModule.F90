MODULE wlLeptonicTableSourceModule
  USE wlKindModule, ONLY: DP
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  IMPLICIT NONE
  PRIVATE
  ! Positions in the existing version-2 file; these arrays are load-time data.
  INTEGER,PARAMETER,PUBLIC :: SourceSlotCount=16
  INTEGER,PARAMETER,PUBLIC :: SourceLinear=1,SourceValuesMode=2,SourceLogPrimitive=3,SourceNeutralKernel=4
  INTEGER,PUBLIC :: SourceShape(4,SourceSlotCount)=0,SourceFields(SourceSlotCount)=0
  INTEGER,PUBLIC :: SourceMode(SourceSlotCount)=0,SourceExactAxes(SourceSlotCount)=0
  INTEGER,PUBLIC :: SourceAxisOffset(4,SourceSlotCount)=0
  INTEGER(INT64),PUBLIC :: SourceOffset(SourceSlotCount)=0
  REAL(DP),ALLOCATABLE,PUBLIC :: SourceAxes(:),SourceValues(:)
  LOGICAL,PUBLIC :: LeptonicTablesReady=.FALSE.
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET(LeptonicTablesReady)
#elif defined(WEAKLIB_OACC)
    !$ACC DECLARE CREATE(LeptonicTablesReady)
#endif
  PUBLIC :: MarkLeptonicTablesReady,FinalizeLeptonicTableSource,ReleaseLeptonicSourceData
CONTAINS
  SUBROUTINE MarkLeptonicTablesReady
    LeptonicTablesReady=.TRUE.
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET UPDATE TO(LeptonicTablesReady)
#elif defined(WEAKLIB_OACC)
    !$ACC UPDATE DEVICE(LeptonicTablesReady)
#endif
  END SUBROUTINE MarkLeptonicTablesReady

  SUBROUTINE ReleaseLeptonicSourceData
    IF(ALLOCATED(SourceValues))DEALLOCATE(SourceValues)
    IF(ALLOCATED(SourceAxes))DEALLOCATE(SourceAxes)
  END SUBROUTINE ReleaseLeptonicSourceData

  SUBROUTINE FinalizeLeptonicTableSource
    CALL ReleaseLeptonicSourceData
    SourceShape=0;SourceFields=0;SourceMode=0;SourceAxisOffset=0;SourceOffset=0
    LeptonicTablesReady=.FALSE.
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET UPDATE TO(LeptonicTablesReady)
#elif defined(WEAKLIB_OACC)
    !$ACC UPDATE DEVICE(LeptonicTablesReady)
#endif
  END SUBROUTINE FinalizeLeptonicTableSource
END MODULE wlLeptonicTableSourceModule
