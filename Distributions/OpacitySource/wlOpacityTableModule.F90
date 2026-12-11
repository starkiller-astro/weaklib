MODULE wlOpacityTableModule
!-----------------------------------------------------------------------
!
!    File:         wlOpacityTableModule.f90
!    Module:       wlOpacityTableModule
!    Type:         Module w/ Subroutines
!    Author:       R. Chu, Dept. Phys. & Astronomy
!                  U. Tennesee, Knoxville
!
!    Created:      2/22/16
!
!    WeakLib ver:  
!                  08/02/21     Added Scat_Brem		Vassilios Mewes
!
!    Purpose:
!      Allocate/DeAllocate table for opacity considered EoS table.
!
!-----------------------------------------------------------------------
!                         Four Opacity Types
!
! OpacityType EmAb for  ABEM( rho, T, Ye, E )
!
!                e- + p/A <--> v_e + n/A*
!
! OpacityType Scat for  ISO( e, l, rho, T, Ye )
!                        
!                v_i/anti(v_i) + A --> v_i/anti(v_i) + A 
!                v_i/anti(v_i) + e+/e-/n/p  <-->  v_i/anti(v_i) + e+/e-/n/p
!
!                  and  NES ( ep, e, l, T, eta )
!                       Pair( ep, e, l, T, eta )
!                       Brem( ep, e, l, rho, T )       nu nubar + N N <--> N N
!
!-----------------------------------------------------------------------
 
  USE wlKindModule, ONLY: &
    dp
  USE wlGridModule, ONLY: &
    GridType,             &
    AllocateGrid,         &
    DeallocateGrid,       &
    DescribeGrid
  USE wlOpacityFieldsModule, ONLY: &
    OpacityTypeEmAb,    &
    OpacityTypeScat,    &
    OpacityTypeScatIso, &
    OpacityTypeScatNNS, &
    OpacityTypeScatNES, &
    AllocateOpacity,    &
    DeallocateOpacity,  &
    DescribeOpacity
  USE wlIOModuleHDF, ONLY: &
    InitializeHDF, &
    FinalizeHDF
  USE wlEOSIOModuleHDF, ONLY: &
    ReadEquationOfStateTableHDF
  USE wlEquationOfStateTableModule, ONLY: &
    EquationOfStateTableType, &
    EquationOfState4DTableType, &
    EquationOfStateCompOSETableType, &
    DeAllocateEquationOfStateTable, &
    AllocateEquationOfStateTable
  USE wlThermoStateModule, ONLY: &
    ThermoStateType, &
    ThermoState4DType, &
    AllocateThermoState, &
    DeAllocateThermoState, &
    CopyThermoState 

  IMPLICIT NONE
  PRIVATE

!=======================================
! OpacityTableType
!=======================================

  TYPE, PUBLIC :: OpacityTableType
    INTEGER        :: nOpacities_EmAb
    INTEGER        :: nOpacities_Iso,  nMoments_Iso
    INTEGER        :: nOpacities_NNS,  nMoments_NNS
    INTEGER        :: nOpacities_NES,  nMoments_NES
    INTEGER        :: nOpacities_Pair, nMoments_Pair
    INTEGER        :: nOpacities_Brem, nMoments_Brem
    INTEGER        :: nPointsE
    INTEGER        :: nPointsEta
    INTEGER        :: nPointsMuB
#ifdef EOSMODE_4D
    INTEGER        :: nPointsTS(4)
#else
    INTEGER        :: nPointsTS(3)
#endif
    TYPE(GridType) :: EnergyGrid
    TYPE(GridType) :: EnergyGrid_EmAb
    TYPE(GridType) :: EnergyGrid_Iso
    TYPE(GridType) :: EnergyGrid_NNS
    TYPE(GridType) :: EnergyGrid_NES
    TYPE(GridType) :: EnergyGrid_Pair
    TYPE(GridType) :: EnergyGrid_Brem
    TYPE(GridType) :: EtaGrid ! -- eletron chemical potential / kT
    TYPE(GridType) :: MuBGrid ! -- baryon chemical potential

#ifdef EOSMODE_3D
    TYPE(EquationOfStateTableType)        :: EOSTable
#elif defined(EOSMODE_4D)
    TYPE(EquationOfState4DTableType)      :: EOSTable
#elif defined(EOSMODE_COMPOSE)
    TYPE(EquationOfStateCompOSETableType) :: EOSTable
#endif
    TYPE(ThermoStateType)          :: TS
    TYPE(OpacityTypeEmAb)          :: &
      EmAb       ! -- Corrected Absorption Opacity
    TYPE(OpacityTypeScatIso)       :: &
      Scat_Iso   ! -- Isoenergenic Scattering
    TYPE(OpacityTypeScatNNS)       :: &
      Scat_NNS   ! -- Inelastic Neutrino-Nucleon Scattering
    TYPE(OpacityTypeScatNES)       :: &
      Scat_NES   ! -- Inelastic Neutrino-Electron Scattering
    TYPE(OpacityTypeScat)          :: &
      Scat_Pair  ! -- Pair Production
    TYPE(OpacityTypeScat)          :: &
      Scat_Brem  ! -- Neutrino–Antineutrino Pair Annihilation and Production from Nucleon–Nucleon Bremsstrahlung
  END TYPE OpacityTableType

  PUBLIC :: AllocateOpacityTable
  PUBLIC :: DeAllocateOpacityTable
  PUBLIC :: DescribeOpacityTable

CONTAINS

  SUBROUTINE AllocateOpacityTable &
    ( OpTab, nOpac_EmAb, nOpac_Iso, nMom_Iso, nOpac_NNS, nMom_NNS, &
      nOpac_NES, nMom_NES, nOpac_Pair, nMom_Pair, nOpac_Brem, nMom_Brem, &
      nPointsE, nPointsEta, nPointsMuB, &
      EquationOfStateTableName_Option, OpacityThermoState_Option, &
      Verbose_Option, &
      nPointsE_EmAb_Option, nPointsE_Iso_Option, nPointsE_NNS_Option, &
      nPointsE_NES_Option, nPointsE_Pair_Option, nPointsE_Brem_Option )

    TYPE(OpacityTableType), INTENT(inout)        :: OpTab
    INTEGER,                INTENT(in)           :: nOpac_EmAb
    INTEGER,                INTENT(in)           :: nOpac_Iso, nMom_Iso
    INTEGER,                INTENT(in)           :: nOpac_NNS, nMom_NNS
    INTEGER,                INTENT(in)           :: nOpac_NES, nMom_NES
    INTEGER,                INTENT(in)           :: nOpac_Pair, nMom_Pair
    INTEGER,                INTENT(in)           :: nOpac_Brem, nMom_Brem
    INTEGER,                INTENT(in)           :: nPointsE
    INTEGER,                INTENT(in)           :: nPointsEta
    INTEGER,                INTENT(in)           :: nPointsMuB
    CHARACTER(LEN=*),       INTENT(in), OPTIONAL :: EquationOfStateTableName_Option
#ifdef EOSMODE_4D
    TYPE(ThermoState4DType),INTENT(in), OPTIONAL :: OpacityThermoState_Option
#else
    TYPE(ThermoStateType),  INTENT(in), OPTIONAL :: OpacityThermoState_Option
#endif
    LOGICAL,                INTENT(in), OPTIONAL :: Verbose_Option
    INTEGER,                INTENT(in), OPTIONAL :: nPointsE_EmAb_Option
    INTEGER,                INTENT(in), OPTIONAL :: nPointsE_Iso_Option
    INTEGER,                INTENT(in), OPTIONAL :: nPointsE_NNS_Option
    INTEGER,                INTENT(in), OPTIONAL :: nPointsE_NES_Option
    INTEGER,                INTENT(in), OPTIONAL :: nPointsE_Pair_Option
    INTEGER,                INTENT(in), OPTIONAL :: nPointsE_Brem_Option

    LOGICAL               :: Verbose
    CHARACTER(256)        :: EquationOfStateTableName
    INTEGER               :: nPointsTemp(5)
    INTEGER               :: nPointsE_EmAb, nPointsE_Iso, nPointsE_NNS
    INTEGER               :: nPointsE_NES,  nPointsE_Pair, nPointsE_Brem

    IF( PRESENT( EquationOfStateTableName_Option ) )THEN
       EquationOfStateTableName = TRIM( EquationOfStateTableName_Option )
    ELSE
       EquationOfStateTableName = 'EquationOfStateTable.h5'
    END IF

    IF( PRESENT( Verbose_Option ) )THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .FALSE.
    END IF

    IF( Verbose )THEN
      WRITE(*,*)
      WRITE(*,'(A4,A)') '', 'AllocateOpacityTable'
      WRITE(*,*)
      WRITE(*,'(A6,A9,A)') &
        '', 'Reading: ', TRIM( EquationOfStateTableName )
    END IF

    CALL ReadEquationOfStateTableHDF &
           ( OpTab % EOSTable, TRIM( EquationOfStateTableName ) )

    OpTab % nOpacities_EmAb = nOpac_EmAb
    OpTab % nOpacities_Iso  = nOpac_Iso
    OpTab % nMoments_Iso    = nMom_Iso
    OpTab % nOpacities_NNS  = nOpac_NNS
    OpTab % nMoments_NNS    = nMom_NNS
    OpTab % nOpacities_NES  = nOpac_NES
    OpTab % nMoments_NES    = nMom_NES
    OpTab % nOpacities_Pair = nOpac_Pair
    OpTab % nMoments_Pair   = nMom_Pair
    OpTab % nOpacities_Brem = nOpac_Brem
    OpTab % nMoments_Brem   = nMom_Brem
    OpTab % nPointsE        = nPointsE
    OpTab % nPointsEta      = nPointsEta
    OpTab % nPointsMuB      = nPointsMuB

    nPointsE_EmAb = nPointsE
    IF( PRESENT( nPointsE_EmAb_Option ) ) nPointsE_EmAb = nPointsE_EmAb_Option
    nPointsE_Iso  = nPointsE
    IF( PRESENT( nPointsE_Iso_Option  ) ) nPointsE_Iso  = nPointsE_Iso_Option
    nPointsE_NNS  = nPointsE
    IF( PRESENT( nPointsE_NNS_Option  ) ) nPointsE_NNS  = nPointsE_NNS_Option
    nPointsE_NES  = nPointsE
    IF( PRESENT( nPointsE_NES_Option  ) ) nPointsE_NES  = nPointsE_NES_Option
    nPointsE_Pair = nPointsE
    IF( PRESENT( nPointsE_Pair_Option ) ) nPointsE_Pair = nPointsE_Pair_Option
    nPointsE_Brem = nPointsE
    IF( PRESENT( nPointsE_Brem_Option ) ) nPointsE_Brem = nPointsE_Brem_Option

    CALL AllocateGrid( OpTab % EnergyGrid,      OpTab % nPointsE )
    CALL AllocateGrid( OpTab % EnergyGrid_EmAb, nPointsE_EmAb    )
    CALL AllocateGrid( OpTab % EnergyGrid_Iso,  nPointsE_Iso     )
    CALL AllocateGrid( OpTab % EnergyGrid_NNS,  nPointsE_NNS     )
    CALL AllocateGrid( OpTab % EnergyGrid_NES,  nPointsE_NES     )
    CALL AllocateGrid( OpTab % EnergyGrid_Pair, nPointsE_Pair    )
    CALL AllocateGrid( OpTab % EnergyGrid_Brem, nPointsE_Brem    )
    CALL AllocateGrid( OpTab % EtaGrid,         OpTab % nPointsEta )
    CALL AllocateGrid( OpTab % MuBGrid,         OpTab % nPointsMuB )

    IF( PRESENT( OpacityThermoState_Option ) )THEN
      OpTab % nPointsTS       = OpacityThermoState_Option % nPoints
      CALL AllocateThermoState( OpTab % TS, OpacityThermoState_Option % nPoints )
      CALL CopyThermoState( OpTab % TS, OpacityThermoState_Option )
    ELSE
      OpTab % nPointsTS       = OpTab % EOSTable % TS % nPoints
      CALL AllocateThermoState( OpTab % TS, OpTab % EOSTable % TS % nPoints )
      CALL CopyThermoState( OpTab % TS, OpTab % EOSTable % TS )
    END IF

    ASSOCIATE( nPoints => OpTab % TS % nPoints, &
               iRho    => OpTab % TS % Indices % iRho , &
               iT      => OpTab % TS % Indices % iT)

    nPointsTemp(1:4) = [ nPointsE_EmAb, nPoints ]
    CALL AllocateOpacity &
           ( OpTab % EmAb, nPointsTemp(1:4), nOpacities = nOpac_EmAb )

    nPointsTemp(1:5) = [ nPointsE_Iso, nMom_Iso, nPoints ]
    CALL AllocateOpacity &
           ( OpTab % Scat_Iso % OpacityTypeScat, nPointsTemp(1:5), &
             nMoments = nMom_Iso, nOpacities = nOpac_Iso )
  
    nPointsTemp(1:5) = &
           [ nPointsE_NNS, nPointsE_NNS, nMom_NNS, nPoints(iT), OpTab % nPointsMuB ]
    CALL AllocateOpacity &
           ( OpTab % Scat_NNS, nPointsTemp(1:5), &
             nMoments = nMom_NNS, nOpacities = nOpac_NNS )

    nPointsTemp(1:5) = &
           [ nPointsE_NES, nPointsE_NES, nMom_NES, nPoints(iT), nPointsEta]
    CALL AllocateOpacity &
           ( OpTab % Scat_NES % OpacityTypeScat, nPointsTemp(1:5), &
             nMoments = nMom_NES, nOpacities = nOpac_NES )

    nPointsTemp(1:5) = &
           [ nPointsE_Pair, nPointsE_Pair, nMom_Pair, nPoints(iT), nPointsEta]
    CALL AllocateOpacity &
           ( OpTab % Scat_Pair, nPointsTemp(1:5), &
             nMoments = nMom_Pair, nOpacities = nOpac_Pair )

    nPointsTemp(1:5) = [ nPointsE_Brem, nPointsE_Brem, nMom_Brem, nPoints(iRho), nPoints(iT) ]
    CALL AllocateOpacity &
           ( OpTab % Scat_Brem, nPointsTemp(1:5), &
             nMoments = nMom_Brem, nOpacities = nOpac_Brem )

    END ASSOCIATE ! nPoints

  END SUBROUTINE AllocateOpacityTable


  SUBROUTINE DeAllocateOpacityTable( OpTab, Verbose_Option )

    TYPE(OpacityTableType) :: OpTab
    LOGICAL, OPTIONAL      :: Verbose_Option

    LOGICAL :: Verbose
    
    IF( PRESENT( Verbose_Option ) )THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .FALSE.
    END IF

    IF( Verbose )THEN
      WRITE(*,*)
      WRITE(*,'(A4,A)') '', 'Deallocating Opacity Table'
    END IF

    CALL DeAllocateOpacity( OpTab % EmAb ) 
    CALL DeAllocateOpacity( OpTab % Scat_Iso % OpacityTypeScat )
    CALL DeAllocateOpacity( OpTab % Scat_NNS % OpacityTypeScat )
    CALL DeAllocateOpacity( OpTab % Scat_NES % OpacityTypeScat )
    CALL DeAllocateOpacity( OpTab % Scat_Pair )
    CALL DeAllocateOpacity( OpTab % Scat_Brem )

    CALL DeAllocateThermoState( OpTab % TS )

    CALL DeAllocateGrid( OpTab % EnergyGrid ) 
    CALL DeAllocateGrid( OpTab % EnergyGrid_EmAb )
    CALL DeAllocateGrid( OpTab % EnergyGrid_Iso  )
    CALL DeAllocateGrid( OpTab % EnergyGrid_NNS  )
    CALL DeAllocateGrid( OpTab % EnergyGrid_NES  )
    CALL DeAllocateGrid( OpTab % EnergyGrid_Pair )
    CALL DeAllocateGrid( OpTab % EnergyGrid_Brem )
    CALL DeAllocateGrid( OpTab % EtaGrid ) 
    IF( ALLOCATED( OpTab % MuBGrid % Values ) ) &
      CALL DeAllocateGrid( OpTab % MuBGrid )

    CALL DeAllocateEquationOfStateTable( OpTab % EOSTable )
 
  END SUBROUTINE DeAllocateOpacityTable


  SUBROUTINE DescribeOpacityTable( OpTab )

    TYPE(OpacityTableType) :: OpTab
    INTEGER :: i

    WRITE(*,*)
    WRITE(*,'(A2,A)') ' ', 'DescribeOpacityTable'

    ASSOCIATE( TS => OpTab % TS )

    WRITE(*,*)
    WRITE(*,'(A2,A)') ' ', 'DescribeThermoState'
    DO i = 1, 3

      WRITE(*,*)
      WRITE(*,'(A5,A21,I1.1,A3,A32)') &
        '', 'Independent Variable ', i, ' = ', TRIM( TS % Names(i) )
      WRITE(*,'(A7,A7,A20)') &
        '', 'Units: ', TRIM( TS % Units(i) )
      WRITE(*,'(A7,A12,ES12.6E2)') &
        '', 'Min Value = ', TS % minValues(i)
      WRITE(*,'(A7,A12,ES12.6E2)') &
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

    CALL DescribeGrid( OpTab % EnergyGrid )

    IF( OpTab % Scat_NNS % nOpacities > 0 .AND. &
        OpTab % EnergyGrid_NNS % nPoints > 0 .AND. &
        OpTab % EnergyGrid_NNS % maxValue > 0.0_dp ) THEN
      WRITE(*,'(A4,A)') '', 'NNS Energy Grid:'
      CALL DescribeGrid( OpTab % EnergyGrid_NNS )
    END IF

    if(OpTab % Scat_NES % nOpacities .gt. 0 .or. &
       OpTab % Scat_Pair % nOpacities .gt. 0) then
      CALL DescribeGrid( OpTab % EtaGrid )
    end if

    if(OpTab % Scat_NNS % nOpacities .gt. 0) then
      CALL DescribeGrid( OpTab % MuBGrid )
    end if

    if(OpTab % EmAb % nOpacities .gt. 0) then
      CALL DescribeOpacity( OpTab % EmAb )
    end if

    if(OpTab % Scat_Iso % nOpacities .gt. 0) then
      CALL DescribeOpacity( OpTab % Scat_Iso )
    end if

    if(OpTab % Scat_NNS % nOpacities .gt. 0) then
      CALL DescribeOpacity( OpTab % Scat_NNS )
    end if

    if(OpTab % Scat_NES % nOpacities .gt. 0) then
      CALL DescribeOpacity( OpTab % Scat_NES )
    end if

    if(OpTab % Scat_Pair % nOpacities .gt. 0) then
      CALL DescribeOpacity( OpTab % Scat_Pair )
    end if

    if(OpTab % Scat_Brem % nOpacities .gt. 0) then
    CALL DescribeOpacity( OpTab % Scat_Brem )
    end if

  END SUBROUTINE DescribeOpacityTable

END MODULE wlOpacityTableModule
