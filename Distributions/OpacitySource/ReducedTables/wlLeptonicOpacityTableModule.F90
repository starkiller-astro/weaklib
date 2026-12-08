MODULE wlLeptonicOpacityTableModule

  USE wlKindModule, ONLY: DP
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE wlInterpolationUtilitiesModule, ONLY: Index1D,Linear
  USE wlLeptonicTableSourceModule, ONLY: &
    LeptonicTablesReady, SourceFields, SourceShape, &
    SourceAxisOffset, SourceOffset, SourceAxes, SourceValues
  IMPLICIT NONE
  PRIVATE
  INTEGER :: MixedSlot(3)=0
  REAL(DP),ALLOCATABLE :: LogTemperature(:),ChemicalCoordinate(:),MixedPrimitive(:,:,:,:,:,:),EnergyOrigin(:,:,:)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET(LogTemperature,ChemicalCoordinate,MixedPrimitive,EnergyOrigin,MixedSlot)
#elif defined(WEAKLIB_OACC)
    !$ACC DECLARE CREATE(LogTemperature,ChemicalCoordinate,MixedPrimitive,EnergyOrigin,MixedSlot)
#endif
  PUBLIC :: &
    PrepareMixedLeptonTables, FinalizeMixedLeptonTables, &
    LookupMixedLeptonKernels, LookupMixedLeptonKernelGrid, &
    MinimumLeptonEnergy, OccupationScale
CONTAINS

  PURE ELEMENTAL LOGICAL FUNCTION IsFiniteDP( X )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! IEEE-754 binary64 finiteness test using integer bit inspection: finite iff
    ! the 11 exponent bits are not all 1s. Avoids IEEE_ARITHMETIC module globals
    ! (which Cray Fortran rejects in DECLARE TARGET), avoids FPE traps on NaN,
    ! and remains valid under -ffast-math.
    REAL(DP), INTENT(in) :: X
    INTEGER(INT64), PARAMETER :: ExponentMask = ISHFT( 2047_INT64, 52 )

    IsFiniteDP = ( IAND( TRANSFER( X, 0_INT64 ), ExponentMask ) /= ExponentMask )
  END FUNCTION IsFiniteDP
  SUBROUTINE FinalizeMixedLeptonTables
    MixedSlot=0
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET UPDATE TO(MixedSlot)
#elif defined(WEAKLIB_OACC)
    !$ACC UPDATE DEVICE(MixedSlot)
#endif
    IF(.NOT.ALLOCATED(MixedPrimitive))RETURN
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET EXIT DATA MAP(delete:MixedPrimitive,EnergyOrigin,LogTemperature,ChemicalCoordinate)
#elif defined(WEAKLIB_OACC)
    !$ACC EXIT DATA DELETE(MixedPrimitive,EnergyOrigin,LogTemperature,ChemicalCoordinate)
#endif
    DEALLOCATE(MixedPrimitive,EnergyOrigin,LogTemperature,ChemicalCoordinate)
  END SUBROUTINE FinalizeMixedLeptonTables

  SUBROUTINE PrepareMixedLeptonTables(Error_Option)
    USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
    USE wlEOSConstantsModule, ONLY: me,mmu
    INTEGER, INTENT(OUT), OPTIONAL :: Error_Option
    INTEGER :: NE,NT,NH,ID,F,I,J,K,H,O,NF,First,SF
    INTEGER(INT64) :: Address
    REAL(DP) :: A,B,Base,LogScale,S,V,E1,E3
    IF(PRESENT(Error_Option))Error_Option=0
    CALL FinalizeMixedLeptonTables
    NF=COUNT(SourceFields(12:14)>0)
    IF(NF==0)RETURN
    First=FINDLOC(SourceFields(12:14)>0,.TRUE.,DIM=1)+11
    NE=SourceShape(1,First);NT=SourceShape(3,First);NH=SourceShape(4,First)
    IF(NE<2 .OR. NT<2 .OR. NH<2)THEN
        IF(PRESENT(Error_Option))THEN
          Error_Option=1
          CALL FinalizeMixedLeptonTables
          RETURN
        END IF
        BLOCK
          INTEGER :: AbortStatus
          WRITE(*,'(A)') 'Missing mixed lepton tables.'
          ! This existing fatal branch must terminate all MPI ranks.
          CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
        END BLOCK
      END IF
    ALLOCATE(MixedPrimitive(NE,NE,NT,NH,2,NF),EnergyOrigin(NE,NE,NF),LogTemperature(NT),ChemicalCoordinate(NH))
    O=SourceAxisOffset(3,First);LogTemperature=SourceAxes(O:O+NT-1)
    O=SourceAxisOffset(4,First);ChemicalCoordinate=SourceAxes(O:O+NH-1)
    SF=0
    DO F=1,3
      ID=F+11
      IF(SourceFields(ID)==0)CYCLE
      SF=SF+1;MixedSlot(F)=SF
      IF(SourceFields(ID)/=2 .OR. ANY(SourceShape(:,ID)/=[NE,NE,NT,NH]))THEN
        IF(PRESENT(Error_Option))THEN
          Error_Option=1
          CALL FinalizeMixedLeptonTables
          RETURN
        END IF
        BLOCK
          INTEGER :: AbortStatus
          WRITE(*,'(A)') 'Inconsistent mixed lepton table shape.'
          ! This existing fatal branch must terminate all MPI ranks.
          CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
        END BLOCK
      END IF
      O=SourceAxisOffset(3,ID)
      IF(ANY(SourceAxes(O:O+NT-1)/=LogTemperature))THEN
        IF(PRESENT(Error_Option))THEN
          Error_Option=1
          CALL FinalizeMixedLeptonTables
          RETURN
        END IF
        BLOCK
          INTEGER :: AbortStatus
          WRITE(*,'(A)') 'Inconsistent mixed lepton temperature grid.'
          ! This existing fatal branch must terminate all MPI ranks.
          CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
        END BLOCK
      END IF
      O=SourceAxisOffset(4,ID)
      IF(ANY(SourceAxes(O:O+NH-1)/=ChemicalCoordinate))THEN
        IF(PRESENT(Error_Option))THEN
          Error_Option=1
          CALL FinalizeMixedLeptonTables
          RETURN
        END IF
        BLOCK
          INTEGER :: AbortStatus
          WRITE(*,'(A)') 'Inconsistent mixed lepton chemical grid.'
          ! This existing fatal branch must terminate all MPI ranks.
          CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
        END BLOCK
      END IF
      DO H=1,NH
        CALL OccupationScale(ChemicalCoordinate(H),LogScale)
        DO K=1,NT
        DO J=1,NE
        DO I=1,NE
          Address=SourceOffset(ID)+2_INT64*(I-1+NE*(J-1+NE*(K-1+NT*(H-1))))
          A=SourceValues(Address);B=SourceValues(Address+1);Base=MAX(A,B)
          MixedPrimitive(I,J,K,H,1,SF)=EXP(Base-LogScale)*(0.5_DP+0.5_DP*EXP(MIN(A,B)-Base))
          MixedPrimitive(I,J,K,H,2,SF)=EXP(B-LogScale)
        END DO
        END DO
        END DO
      END DO
      DO J=1,NE
      DO I=1,NE
        E1=EXP(SourceAxes(SourceAxisOffset(1,ID)+I-1))
        E3=EXP(SourceAxes(SourceAxisOffset(2,ID)+J-1))
        EnergyOrigin(I,J,SF)=MinimumLeptonEnergy(E1,E3,me,mmu,F==3)
      END DO
      END DO
    END DO
#if defined(WEAKLIB_OMP_OL)
    !$OMP TARGET ENTER DATA MAP(to:MixedPrimitive,EnergyOrigin,LogTemperature,ChemicalCoordinate)
    !$OMP TARGET UPDATE TO(MixedSlot)
#elif defined(WEAKLIB_OACC)
    !$ACC ENTER DATA COPYIN(MixedPrimitive,EnergyOrigin,LogTemperature,ChemicalCoordinate)
    !$ACC UPDATE DEVICE(MixedSlot)
#endif
  END SUBROUTINE PrepareMixedLeptonTables

  SUBROUTINE LookupMixedLeptonKernels(First,Last,I1,I3,E1,E3,T,MuE,MuM,Wanted,Phi,Used,NumberMoments,MagnitudeScale_Option)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,INTENT(in) :: First,Last,I1,I3,NumberMoments
    REAL(DP),INTENT(in) :: E1,E3,T,MuE,MuM
    REAL(DP),INTENT(in),OPTIONAL :: MagnitudeScale_Option
    LOGICAL,INTENT(in) :: Wanted(Last-First+1)
    REAL(DP),INTENT(out) :: Phi(Last-First+1,2)
    LOGICAL,INTENT(out) :: Used(Last-First+1)
    INTEGER :: P,J,F,Nodes(2),IT,M,NT,NE
    REAL(DP) :: LT,UT,U,V,Charge,Reverse,Omega,A,B,D,Shift,K(2)
    LOGICAL :: Swap,OK
    Phi=0.0_DP; Used=.NOT.Wanted
    IF(.NOT.LeptonicTablesReady .OR. T<=0.0_DP .OR. NumberMoments<1 .OR. NumberMoments>2)RETURN
    IF(ALL(MixedSlot==0))RETURN
    NT=SIZE(LogTemperature); NE=SIZE(MixedPrimitive,1)
    IF(MIN(I1,I3)<1 .OR. MAX(I1,I3)>NE)RETURN
    LT=LOG(T)
    IF(LT<LogTemperature(1) .OR. LT>LogTemperature(NT))RETURN
    IT=MAX(1,Index1D(LT,LogTemperature,NT))
    UT=(LT-LogTemperature(IT))/(LogTemperature(IT+1)-LogTemperature(IT))
    DO P=First,Last
      J=P-First+1
      IF(.NOT.Wanted(J))CYCLE
      Charge=1.0_DP; Swap=.FALSE.; Reverse=0.0_DP
      SELECT CASE(P)
      CASE(25:28)
        F=1; Swap=P==26 .OR. P==28
        IF(P>=27)Charge=-1.0_DP
      CASE(29:32)
        F=2; Swap=P==29 .OR. P==31
        IF(P<=30)Charge=-1.0_DP
      CASE(33:34)
        F=3
        IF(P==34)Charge=-1.0_DP
      CASE DEFAULT
        CYCLE
      END SELECT
      IF(MixedSlot(F)==0)CYCLE
      Nodes=[I1,I3]; U=E1; V=E3
      IF(Swap)THEN
        Nodes=[I3,I1]; U=E3; V=E1; Reverse=1.0_DP
      END IF
      Omega=U-V
      IF(F==3)Omega=U+V
      A=Charge*MuE/T; B=(Charge*MuM-Omega)/T; D=A-B
      Shift=EnergyOrigin(Nodes(1),Nodes(2),MixedSlot(F))/T
      K=0.0_DP
      DO M=1,NumberMoments
        CALL BlockedKernelValue(F,M,Nodes,IT,UT,A-Shift,B-Shift,D,Reverse,K(M),OK,MagnitudeScale_Option=MagnitudeScale_Option)
        IF(.NOT.OK)EXIT
      END DO
      IF(.NOT.OK)CYCLE
      Phi(J,1)=K(1)
      IF(NumberMoments==2)Phi(J,2)=3.0_DP*(K(1)-K(2))
      Used(J)=ALL(IsFiniteDP(Phi(J,:)))
    END DO
  END SUBROUTINE LookupMixedLeptonKernels

  SUBROUTINE LookupMixedLeptonKernelGrid &
    ( nE, EnergyMeV, T, MuE, MuM, Enabled, Kernel, OK, MagnitudeScale_Option, &
      Dnu0_Elec_Option, ReverseKernel_Option )
    ! Evaluate the zeroth-moment LFE, LFC and IMD forward kernels over the full
    ! (nE, nE) energy grid at a single thermodynamic state (T, MuE, MuM) in MeV.
    ! Hoists temperature-cell lookup, MuE/T, MuM/T and LOG(MagnitudeScale) once
    ! per grid evaluation and traverses MixedPrimitive in stride-1 order.
    ! When Dnu0_Elec_Option(2*nE) (electron nu/nubar equilibrium occupation) is
    ! supplied, evaluates the reverse LFE/LFC kernel for boundary bins (Dnu_0 == 0)
    ! from the identical PrimitiveCell lookup with flipped Reverse flag (zero extra
    ! table searches and zero automatic local arrays on GPU).
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE
    REAL(DP), INTENT(in)    :: EnergyMeV(nE), T, MuE, MuM
    LOGICAL,  INTENT(in)    :: Enabled(3)
    REAL(DP), INTENT(inout) :: Kernel(nE,nE,2,3)
    LOGICAL,  INTENT(out)   :: OK
    REAL(DP), INTENT(in),    OPTIONAL :: MagnitudeScale_Option
    REAL(DP), INTENT(in),    OPTIONAL :: Dnu0_Elec_Option(2*nE)
    REAL(DP), INTENT(inout), OPTIONAL :: ReverseKernel_Option(nE,nE,2,2)

    INTEGER  :: NE_Tab, NT, IT, F, SF, I1, I2, iCh, Nodes(2)
    REAL(DP) :: LT, UT, InvT, MuE_T, MuM_T, LogMagScale, Omega_T, Shift, Charge, Reverse, A, B, D, Val, RevVal
    LOGICAL  :: HaveScale, ZeroScale, PointOK, HaveRev, WantRev

    DO F = 1, 3
      IF ( Enabled(F) ) Kernel(:,:,:,F) = 0.0_DP
    END DO
    HaveRev = PRESENT( Dnu0_Elec_Option ) .AND. PRESENT( ReverseKernel_Option )
    IF ( HaveRev ) THEN
      IF ( Enabled(1) ) ReverseKernel_Option(:,:,:,1) = 0.0_DP
      IF ( Enabled(2) ) ReverseKernel_Option(:,:,:,2) = 0.0_DP
    END IF
    OK = .FALSE.
    IF ( .NOT. ANY( Enabled ) ) THEN
      OK = .TRUE.
      RETURN
    END IF
    IF ( .NOT. LeptonicTablesReady .OR. T <= 0.0_DP ) RETURN
    NT = SIZE( LogTemperature )
    NE_Tab = SIZE( MixedPrimitive, 1 )
    IF ( nE /= NE_Tab ) RETURN
    LT = LOG( T )
    IF ( LT < LogTemperature(1) .OR. LT > LogTemperature(NT) ) RETURN
    HaveScale   = PRESENT( MagnitudeScale_Option )
    ZeroScale   = .FALSE.
    LogMagScale = 0.0_DP
    IF ( HaveScale ) THEN
      IF ( MagnitudeScale_Option < 0.0_DP ) RETURN
      IF ( MagnitudeScale_Option == 0.0_DP ) THEN
        ZeroScale = .TRUE.
      ELSE
        LogMagScale = LOG( MagnitudeScale_Option )
      END IF
    END IF
    IT    = MAX( 1, Index1D( LT, LogTemperature, NT ) )
    UT    = ( LT - LogTemperature(IT) ) / ( LogTemperature(IT+1) - LogTemperature(IT) )
    InvT  = 1.0_DP / T
    MuE_T = MuE * InvT
    MuM_T = MuM * InvT

    DO F = 1, 3
      IF ( .NOT. Enabled(F) ) CYCLE
      SF = MixedSlot(F)
      IF ( SF == 0 ) RETURN
      IF ( ZeroScale ) CYCLE
      Reverse = MERGE( 1.0_DP, 0.0_DP, F == 2 )
      DO I2 = 1, nE
        DO I1 = 1, nE
          Nodes = [ I1, I2 ]
          IF ( F == 3 ) THEN
            Omega_T = ( EnergyMeV(I1) + EnergyMeV(I2) ) * InvT
          ELSE
            Omega_T = ( EnergyMeV(I1) - EnergyMeV(I2) ) * InvT
          END IF
          Shift = EnergyOrigin(I1,I2,SF) * InvT
          DO iCh = 1, 2
            IF ( F == 2 ) THEN
              Charge = MERGE( -1.0_DP, 1.0_DP, iCh == 1 )
            ELSE
              Charge = MERGE( 1.0_DP, -1.0_DP, iCh == 1 )
            END IF
            A = Charge * MuE_T
            B = Charge * MuM_T - Omega_T
            D = A - B
            WantRev = .FALSE.
            IF ( HaveRev .AND. F <= 2 ) THEN
              IF ( F == 1 ) THEN
                WantRev = ( Dnu0_Elec_Option((iCh - 1) * nE + I2) == 0.0_DP )
              ELSE
                WantRev = ( Dnu0_Elec_Option((iCh - 1) * nE + I1) == 0.0_DP )
              END IF
            END IF
            IF ( WantRev ) THEN
              IF ( HaveScale ) THEN
                CALL BlockedKernelValue( F, 1, Nodes, IT, UT, A-Shift, B-Shift, D, Reverse, Val, PointOK, &
                  MagnitudeScale_Option=MagnitudeScale_Option, LogMagnitudeScale_Option=LogMagScale, &
                  ReverseValue_Option=RevVal )
              ELSE
                CALL BlockedKernelValue( F, 1, Nodes, IT, UT, A-Shift, B-Shift, D, Reverse, Val, PointOK, &
                  ReverseValue_Option=RevVal )
              END IF
              IF ( .NOT. PointOK .OR. .NOT. IsFiniteDP( Val ) .OR. .NOT. IsFiniteDP( RevVal ) .OR. RevVal < 0.0_DP ) RETURN
              IF ( F == 1 ) THEN
                Kernel(I1,I2,iCh,1)               = Val
                ReverseKernel_Option(I2,I1,iCh,1) = RevVal
              ELSE
                Kernel(I2,I1,iCh,2)               = Val
                ReverseKernel_Option(I1,I2,iCh,2) = RevVal
              END IF
            ELSE
              IF ( HaveScale ) THEN
                CALL BlockedKernelValue( F, 1, Nodes, IT, UT, A-Shift, B-Shift, D, Reverse, Val, PointOK, &
                  MagnitudeScale_Option=MagnitudeScale_Option, LogMagnitudeScale_Option=LogMagScale )
              ELSE
                CALL BlockedKernelValue( F, 1, Nodes, IT, UT, A-Shift, B-Shift, D, Reverse, Val, PointOK )
              END IF
              IF ( .NOT. PointOK .OR. .NOT. IsFiniteDP( Val ) ) RETURN
              IF ( F == 2 ) THEN
                Kernel(I2,I1,iCh,F) = Val
              ELSE
                Kernel(I1,I2,iCh,F) = Val
              END IF
            END IF
          END DO
        END DO
      END DO
    END DO
    OK = .TRUE.
  END SUBROUTINE LookupMixedLeptonKernelGrid



  SUBROUTINE PrimitiveCell(F,M,Nodes,IT,UT,X,Value,Secant,IX,OK)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,INTENT(in) :: F,M,Nodes(2),IT
    REAL(DP),INTENT(in) :: UT,X
    REAL(DP),INTENT(out) :: Value,Secant
    INTEGER,INTENT(out) :: IX
    LOGICAL,INTENT(out) :: OK
    INTEGER :: N,SF,I1,I2
    REAL(DP) :: H,U,L,R,XMin
    N=SIZE(ChemicalCoordinate)
    Value=0.0_DP
    Secant=0.0_DP
    IX=0
    OK=.FALSE.
    IF(X>ChemicalCoordinate(N))RETURN
    SF=MixedSlot(F)
    I1=Nodes(1)
    I2=Nodes(2)
    XMin=ChemicalCoordinate(1)
    IF(X<XMin)THEN
      Value=Linear(MixedPrimitive(I1,I2,IT,1,M,SF),MixedPrimitive(I1,I2,IT+1,1,M,SF),UT)
      OK=IsFiniteDP(Value)
      RETURN
    END IF
    IX=MAX(1,Index1D(X,ChemicalCoordinate,N))
    H=ChemicalCoordinate(IX+1)-ChemicalCoordinate(IX)
    U=(X-ChemicalCoordinate(IX))/H
    L=Linear(MixedPrimitive(I1,I2,IT,IX,M,SF),MixedPrimitive(I1,I2,IT+1,IX,M,SF),UT)
    R=Linear(MixedPrimitive(I1,I2,IT,IX+1,M,SF),MixedPrimitive(I1,I2,IT+1,IX+1,M,SF),UT)
    Value=Linear(L,R,U)
    ! By linearity of Linear(..., UT), Linear(P(IT,IX+1)-P(IT,IX), P(IT+1,IX+1)-P(IT+1,IX), UT) == R - L.
    Secant=(R-L)/H
    OK=IsFiniteDP(Value) .AND. IsFiniteDP(Secant)
  END SUBROUTINE PrimitiveCell

  SUBROUTINE BlockedKernelValue(F,M,Nodes,IT,UT,XA,XB,Affinity,Reverse,Value,OK, &
      MagnitudeScale_Option,LogMagnitudeScale_Option,ReverseValue_Option)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,INTENT(in) :: F,M,Nodes(2),IT
    REAL(DP),INTENT(in) :: UT,XA,XB,Affinity,Reverse
    ! Optional existing native kernel unit factor (or its precomputed log).
    ! Applying it in the same logarithmic product as charged-lepton blocking
    ! preserves representable native rates when the unconverted kernel underflows.
    ! Optional ReverseValue_Option computes the companion reversed-direction rate
    ! (Reverse -> 1 - Reverse) from the exact same PrimitiveCell lookup.
    ! PrimitiveCell secants are part of the rate VALUE, not material derivatives.
    REAL(DP),INTENT(in),OPTIONAL :: MagnitudeScale_Option,LogMagnitudeScale_Option
    REAL(DP),INTENT(out) :: Value
    REAL(DP),INTENT(out),OPTIONAL :: ReverseValue_Option
    LOGICAL,INTENT(out) :: OK
    INTEGER :: IA,IB
    REAL(DP) :: A,B,D,LA,LB,MA,MB,SA,VA,SB,VB,MeanSlope,R,Boundary,Term1,Term2,LogFactor
    REAL(DP) :: LogSA,LogSB,LogVB,BaseSupp,Suppression,LogScale,ZA,ZB,LogDenA,LogDenB,InvDenA,InvDenB
    REAL(DP) :: BaseSuppRev,SuppressionRev,BaseComb,RevVal,LogR
    LOGICAL  :: WantRev,FwdDone,RevDone
    Value=0.0_DP
    WantRev=PRESENT(ReverseValue_Option)
    IF(WantRev)ReverseValue_Option=0.0_DP
    A=MAX(XA,XB)
    B=MIN(XA,XB)
    D=ABS(Affinity)
    CALL PrimitiveCell(F,M,Nodes,IT,UT,A,LA,MA,IA,OK)
    IF(.NOT.OK)RETURN
    CALL PrimitiveCell(F,M,Nodes,IT,UT,B,LB,MB,IB,OK)
    IF(.NOT.OK)RETURN
    IF(IA==IB)THEN
      MeanSlope=MA
    ELSE IF(IA==IB+1 .AND. D>0.0_DP)THEN
      Boundary=ChemicalCoordinate(IA)
      MeanSlope=MA*((A-Boundary)/D)+MB*((Boundary-B)/D)
    ELSE
      MeanSlope=(LA-LB)/D
    END IF
    IF(LA==0.0_DP .AND. MeanSlope==0.0_DP)THEN
      OK=.TRUE.
      RETURN
    END IF
    R=1.0_DP
    IF(D>0.0_DP)R=D/OneMinusExpMinus(D)
    IF(PRESENT(LogMagnitudeScale_Option) .OR. PRESENT(MagnitudeScale_Option))THEN
      IF(PRESENT(LogMagnitudeScale_Option))THEN
        LogScale=LogMagnitudeScale_Option
      ELSE
        OK=.FALSE.
        IF(MagnitudeScale_Option<0.0_DP)RETURN
        IF(MagnitudeScale_Option==0.0_DP)THEN
          OK=.TRUE.
          RETURN
        END IF
        LogScale=LOG(MagnitudeScale_Option)
      END IF
      BaseSupp=MIN(Affinity,0.0_DP)-Reverse*Affinity
      Suppression=BaseSupp+LogScale
      BaseSuppRev=MIN(Affinity,0.0_DP)-(1.0_DP-Reverse)*Affinity
      SuppressionRev=BaseSuppRev+LogScale
      FwdDone=.FALSE.
      RevDone=.NOT.WantRev
      ! Fast linear-range path: avoids LOG(1+Z), LOG(R), and duplicate EXP calls
      ! when all factors stay well inside IEEE DP normal range (|arg| < 200)
      ! and the result is safely above subnormal underflow (> 1e-200); otherwise
      ! falls through to the exact log-space formula below.
      IF(ABS(A)<200.0_DP .AND. ABS(B)<200.0_DP .AND. &
         (ABS(Suppression)<200.0_DP .OR. (WantRev .AND. ABS(SuppressionRev)<200.0_DP)))THEN
        IF(ABS(A)>=38.0_DP)THEN
          SA=MERGE(1.0_DP,EXP(A),A>=0.0_DP)
        ELSE
          ZA=EXP(-ABS(A))
          InvDenA=1.0_DP/(1.0_DP+ZA)
          SA=MERGE(1.0_DP,ZA,A>=0.0_DP)*InvDenA
        END IF
        IF(ABS(B)>=38.0_DP)THEN
          IF(B>=0.0_DP)THEN
            SB=1.0_DP
            VB=EXP(-B)
          ELSE
            SB=EXP(B)
            VB=1.0_DP
          END IF
        ELSE
          ZB=EXP(-ABS(B))
          InvDenB=1.0_DP/(1.0_DP+ZB)
          SB=MERGE(1.0_DP,ZB,B>=0.0_DP)*InvDenB
          VB=MERGE(ZB,1.0_DP,B>=0.0_DP)*InvDenB
        END IF
        BaseComb=LA*SA*VB+(MeanSlope*R)*SB
        IF(ABS(Suppression)<200.0_DP)THEN
          IF(BaseSupp==0.0_DP .AND. PRESENT(MagnitudeScale_Option))THEN
            Value=BaseComb*MagnitudeScale_Option
          ELSE
            Value=BaseComb*EXP(Suppression)
          END IF
          IF(Value>1.0e-200_DP .AND. IsFiniteDP(Value))THEN
            FwdDone=.TRUE.
          ELSE
            Value=0.0_DP
          END IF
        END IF
        IF(WantRev .AND. ABS(SuppressionRev)<200.0_DP)THEN
          IF(BaseSuppRev==0.0_DP .AND. PRESENT(MagnitudeScale_Option))THEN
            RevVal=BaseComb*MagnitudeScale_Option
          ELSE
            RevVal=BaseComb*EXP(SuppressionRev)
          END IF
          IF(RevVal>1.0e-200_DP .AND. IsFiniteDP(RevVal))THEN
            ReverseValue_Option=RevVal
            RevDone=.TRUE.
          END IF
        END IF
        IF(FwdDone .AND. RevDone)THEN
          OK=.TRUE.
          RETURN
        END IF
      END IF
      ZA=EXP(-ABS(A))
      LogDenA=LOG(1.0_DP+ZA)
      LogSA=MIN(A,0.0_DP)-LogDenA
      ZB=EXP(-ABS(B))
      LogDenB=LOG(1.0_DP+ZB)
      LogSB=MIN(B,0.0_DP)-LogDenB
      LogVB=-MAX(B,0.0_DP)-LogDenB
      LogR=LOG(R)
      IF(.NOT.FwdDone)THEN
        Term1=ScaledValue(LA,LogSA+LogVB+Suppression)
        Term2=ScaledValue(MeanSlope,LogSB+LogR+Suppression)
        Value=Term1+Term2
      END IF
      OK=Value>=0.0_DP .AND. IsFiniteDP(Value)
      IF(WantRev .AND. .NOT.RevDone)THEN
        Term1=ScaledValue(LA,LogSA+LogVB+SuppressionRev)
        Term2=ScaledValue(MeanSlope,LogSB+LogR+SuppressionRev)
        RevVal=Term1+Term2
        ReverseValue_Option=RevVal
        OK=OK .AND. RevVal>=0.0_DP .AND. IsFiniteDP(RevVal)
      END IF
      RETURN
    END IF
    CALL LogisticPair(A,SA,VA)
    CALL LogisticPair(B,SB,VB)
    Term1=LA*SA*VB
    IF(A< -600.0_DP .OR. B>600.0_DP)THEN
      CALL OccupationScale(A,LogFactor)
      IF(B>600.0_DP)THEN
        LogFactor=LogFactor-B
      ELSE
        LogFactor=LogFactor+LOG(VB)
      END IF
      Term1=ScaledValue(LA,LogFactor)
    END IF
    Term2=SB*(MeanSlope*R)
    IF(B< -600.0_DP)Term2=ScaledValue(MeanSlope*R,B)
    Value=ScaledValue(Term1+Term2,MIN(Affinity,0.0_DP)-Reverse*Affinity)
    OK=Value>=0.0_DP .AND. IsFiniteDP(Value)
  END SUBROUTINE BlockedKernelValue

  SUBROUTINE LogisticPair(X,S,V,LogOccupation_Option,LogVacancy_Option)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),INTENT(in) :: X
    REAL(DP),INTENT(out) :: S,V
    REAL(DP),INTENT(out),OPTIONAL :: LogOccupation_Option,LogVacancy_Option
    REAL(DP) :: Z,LogDenominator
    Z=EXP(-ABS(X))
    IF(X>=0.0_DP)THEN
      S=1.0_DP/(1.0_DP+Z);V=Z/(1.0_DP+Z)
    ELSE
      S=Z/(1.0_DP+Z);V=1.0_DP/(1.0_DP+Z)
    END IF
    ! Optional logs reuse the SAME exponential; do not reevaluate the
    ! Fermi factors during joint coefficient value/action construction.
    IF(PRESENT(LogOccupation_Option).OR.PRESENT(LogVacancy_Option))THEN
      LogDenominator=LOG(1.0_DP+Z)
      IF(PRESENT(LogOccupation_Option))LogOccupation_Option=MIN(X,0.0_DP)-LogDenominator
      IF(PRESENT(LogVacancy_Option))LogVacancy_Option=-MAX(X,0.0_DP)-LogDenominator
    END IF
  END SUBROUTINE LogisticPair

  SUBROUTINE OccupationScale(X,L)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),INTENT(in) :: X
    REAL(DP),INTENT(out) :: L
    REAL(DP) :: Z
    Z=EXP(-ABS(X));L=-LOG(1.0_DP+Z)
    IF(X<0.0_DP)L=L+X
  END SUBROUTINE OccupationScale

  REAL(DP) FUNCTION ScaledValue(V,L)RESULT(X)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),INTENT(in) :: V,L
    X=0.0_DP
    IF(V==0.0_DP)RETURN
    IF(ABS(L)<600.0_DP)THEN
      X=EXP(L)*V
    ELSE
      X=SIGN(EXP(LOG(ABS(V))+L),V)
    END IF
  END FUNCTION ScaledValue

  REAL(DP) FUNCTION OneMinusExpMinus(X)RESULT(V)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),INTENT(in) :: X
    IF(X>=38.0_DP)THEN
      V=1.0_DP
    ELSE IF(X<1.0e-3_DP)THEN
      V=X*(1.0_DP-X*(0.5_DP-X*(1.0_DP/6.0_DP-X*(1.0_DP/24.0_DP-X*(1.0_DP/120.0_DP-X/720.0_DP)))))
    ELSE
      V=1.0_DP-EXP(-X)
    END IF
  END FUNCTION OneMinusExpMinus

  REAL(DP) FUNCTION MinimumLeptonEnergy(E1,E3,M2,M4,IMD)RESULT(V)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),INTENT(in) :: E1,E3,M2,M4
    LOGICAL,INTENT(in) :: IMD
    REAL(DP) :: Omega,Lo,Hi,U,P2,P4,Q,S,A,R,Root
    INTEGER :: I
    Omega=E1-E3
    IF(IMD)Omega=E1+E3
    Lo=ABS(E1-E3);Hi=E1+E3
    IF(IMD)Lo=MAX(Lo,SQRT(MAX(0.0_DP,Omega*Omega-(M4-M2)**2)))
    U=MAX(M2,M4-Omega)
    P2=SQRT(MAX(0.0_DP,(U-M2)*(U+M2)))
    P4=SQRT(MAX(0.0_DP,(U+Omega-M4)*(U+Omega+M4)))
    IF(P2+P4>=Lo .AND. P2+P4<=Hi)THEN
      V=U;RETURN
    END IF
    V=HUGE(1.0_DP)
    DO I=1,2
      Q=MERGE(Lo,Hi,I==1);S=Omega*Omega-Q*Q
      A=0.5_DP*(M4*M4-M2*M2-S);Root=HUGE(1.0_DP)
      IF(S==0.0_DP)THEN
        IF(A>0.0_DP .AND. Omega>0.0_DP)Root=A/(2.0_DP*Omega)+Omega*M2*M2/(2.0_DP*A)
      ELSE
        R=SQRT(MAX(0.0_DP,A*A-S*M2*M2))
        IF(Omega>0.0_DP .AND. A>0.0_DP)THEN
          Root=(A*A+Q*Q*M2*M2)/(A*Omega+Q*R)
        ELSE
          Root=(A*Omega-Q*R)/S
        END IF
      END IF
      V=MIN(V,MAX(U,Root))
    END DO
  END FUNCTION MinimumLeptonEnergy
END MODULE wlLeptonicOpacityTableModule
