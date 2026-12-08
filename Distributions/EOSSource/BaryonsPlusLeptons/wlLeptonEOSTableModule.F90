MODULE wlLeptonEOSTableModule

  USE wlKindModule, ONLY: dp
  USE wlEosConstantsModule, ONLY: &
    ergmev, cm3fm3, kmev, kmev_inv, rmu, pi, hbarc_Default => hbarc

  IMPLICIT NONE
  PRIVATE

  ! nPoints for classic HelmTable
  INTEGER, PARAMETER, PUBLIC :: iTempMax=201, iDenMax=541
  INTEGER, PARAMETER, PUBLIC :: nPairExtensionPoints=1025
  INTEGER, PARAMETER :: nPairQuadraturePoints=128
  INTEGER, PARAMETER :: nClassicalPairTerms=16
  INTEGER, PARAMETER, PUBLIC :: nPairDensityTerms=7
  ! Explicit preset for the supplied muon Helm tables. These CGS inputs
  ! belong to this table model, not to the global weak-interaction constants.
  ! Order: rest energy, Boltzmann constant, hbar*c, number per mass.
  REAL(DP), PARAMETER, PUBLIC :: MuonHelmGeneratorConstants(4) = &
    [ 1.8835371982e-25_DP * 29979245800.0_DP**2, &
      1.3806490000000002e-16_DP, &
      1.0545718176461563e-27_DP * 29979245800.0_DP, &
      6.02214076e23_DP ]


  TYPE, PUBLIC :: HelmTableType

    INTEGER :: nPointsDen  !imax
    INTEGER :: nPointsTemp !jmax

    REAL(DP), DIMENSION(:), ALLOCATABLE :: t
    REAL(DP), DIMENSION(:), ALLOCATABLE :: d

    ! Free Energy Table
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: f
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: fd
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: ft
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: fdd
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: ftt
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: fdt
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: fddt
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: fdtt
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: fddtt

    !  pressure derivative with density table
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: dpdf
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: dpdfd
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: dpdft
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: dpdfdt

    !  electron chemical potential table
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: ef
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: efd
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: eft
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: efdt

    !  number density table
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: xf
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: xfd
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: xft
    REAL(DP), DIMENSION(:,:), ALLOCATABLE :: xfdt

    !  deltas needed for interpolation
    REAL(DP), DIMENSION(:), ALLOCATABLE :: dt
    REAL(DP), DIMENSION(:), ALLOCATABLE :: dt2
    REAL(DP), DIMENSION(:), ALLOCATABLE :: dti
    REAL(DP), DIMENSION(:), ALLOCATABLE :: dt2i

    REAL(DP), DIMENSION(:), ALLOCATABLE :: dd
    REAL(DP), DIMENSION(:), ALLOCATABLE :: dd2
    REAL(DP), DIMENSION(:), ALLOCATABLE :: ddi
    REAL(DP), DIMENSION(:), ALLOCATABLE :: dd2i

    ! Pair-symmetric thermodynamics.  These one-dimensional arrays regularize
    ! the logarithmic net-density table throughout the low-degeneracy regime,
    ! including rho*|Y_L|=0.
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairTemperature
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairLogP0
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairDLogP0dT
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairD2LogP0dT2
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairLogA0
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairDLogA0dT
    REAL(DP), DIMENSION(:), ALLOCATABLE :: PairD2LogA0dT2
    ! Normalized odd-density Taylor coefficients Q_j/A0 and their first
    ! two log-temperature derivatives, j=2..7. Q_1=A0 is stored above.
    REAL(DP), DIMENSION(:,:,:), ALLOCATABLE :: PairDensitySeries

    ! Precomputed departure of the tabulated Helmholtz free energy and its
    ! derivatives from the pair-symmetric analytic reference at each table node
    ! (iDen, iT). Packed in h5 order:
    ! (f, ft, ftt, fd, fdd, fdt, fddt, fdtt, fddtt).
    REAL(DP), DIMENSION(:,:,:), ALLOCATABLE :: FreeEnergyDeparture

    ! miniDenm and maxiDenm possible densities
    REAL(DP) :: mintemp
    REAL(DP) :: maxtemp
    REAL(DP) :: mindens
    REAL(DP) :: maxdens

    ! Precomputed log10 grid bounds and uniform log10 spacings for table lookup
    REAL(DP) :: Log10MinTemp = 0.0_DP
    REAL(DP) :: Log10TempStep = 0.0_DP
    REAL(DP) :: Log10MinDens = 0.0_DP
    REAL(DP) :: Log10DensStep = 0.0_DP
    REAL(DP) :: Log10PairTempMin = 0.0_DP
    REAL(DP) :: Log10PairTempSpan = 0.0_DP

    REAL(DP) :: lepton_mass ! To distinguish electrons and muons
    ! Internal energy quantities use the existing runtime MeV-to-erg
    ! conversion, keeping API units unchanged. The gas itself uses the
    ! generator's physical constants. Defaults preserve legacy tables.
    REAL(DP) :: ThermalConstant = kmev
    REAL(DP) :: HbarC = hbarc_Default
    REAL(DP) :: NumberPerMass = 1.0_DP/rmu
    REAL(DP) :: DensityScale = 1.0_DP

  END TYPE HelmTableType

  PUBLIC AllocateHelmholtzTable
  PUBLIC DeallocateHelmholtzTable
  PUBLIC ReadHelmEOSdat
  PUBLIC InitializePairSymmetricExtension
  PUBLIC ComputeClassicalPairScales
  PUBLIC InterpolatePairScale
  PUBLIC InterpolatePairScalesValues
  PUBLIC PairDegeneracyFromScale
  PUBLIC psi0, dpsi0, ddpsi0
  PUBLIC psi1, dpsi1, ddpsi1
  PUBLIC psi2, dpsi2, ddpsi2

CONTAINS

  SUBROUTINE ComputeClassicalPairScales &
    ( Temperature, LeptonMass, ThermalConstant, HbarC, LogA0, LA1, LA2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Relativistic Maxwell--Boltzmann gas, including both charges. Only
    ! used for a=m/(kT)>=12. The 16-term K_2 asymptotic expansion is checked
    ! against the Bessel integral in the regression test. Logarithms retain
    ! the pair scale even when the physical pair density underflows.
    REAL(DP), INTENT(IN) :: Temperature, LeptonMass, ThermalConstant, HbarC
    REAL(DP), INTENT(OUT) :: LogA0, LA1, LA2
    INTEGER :: j
    REAL(DP) :: a, theta, term, series, series1, series2, q1, q2

    theta = ThermalConstant * Temperature
    a = LeptonMass / theta
    series = 1.0_DP
    series1 = 0.0_DP
    series2 = 0.0_DP
    term = 1.0_DP
    DO j = 1, nClassicalPairTerms
      term = term * ( 16.0_DP - REAL((2*j-1)**2,DP) ) &
                  / ( 8.0_DP * REAL(j,DP) * a )
      series = series + term
      series1 = series1 + REAL(j,DP) * term
      series2 = series2 + REAL(j*j,DP) * term
    END DO
    q1 = series1 / series
    q2 = series2 / series - q1*q1
    LogA0 = LOG(2.0_DP/(pi*pi)) + 2.0_DP*LOG(LeptonMass) &
              + LOG(theta) - 3.0_DP*LOG(HbarC) &
              + 0.5_DP*LOG(pi/(2.0_DP*a)) - a + LOG(series)
    LA1 = ( 1.5_DP + a + q1 ) / Temperature
    LA2 = ( -1.5_DP - 2.0_DP*a + q2 - q1 ) &
            / ( Temperature * Temperature )

  END SUBROUTINE ComputeClassicalPairScales


  SUBROUTINE AllocateHelmholtzTable( HelmTable, nPoints )

    TYPE(HelmTableType), INTENT(INOUT) :: HelmTable
    INTEGER, DIMENSION(2), INTENT(IN)  :: nPoints

    HelmTable % nPointsDen   = nPoints(1)
    HelmTable % nPointsTemp  = nPoints(2)

    ALLOCATE( HelmTable % d( nPoints(1) ) )
    ALLOCATE( HelmTable % t( nPoints(2) ) )

    ALLOCATE( HelmTable % f    ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % fd   ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % ft   ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % fdd  ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % ftt  ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % fdt  ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % fddt ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % fdtt ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % fddtt( nPoints(1), nPoints(2) ) )

    ALLOCATE( HelmTable % dpdf  ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % dpdfd ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % dpdft ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % dpdfdt( nPoints(1), nPoints(2) ) )

    ALLOCATE( HelmTable % ef  ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % efd ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % eft ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % efdt( nPoints(1), nPoints(2) ) )

    ALLOCATE( HelmTable % xf  ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % xfd ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % xft ( nPoints(1), nPoints(2) ) )
    ALLOCATE( HelmTable % xfdt( nPoints(1), nPoints(2) ) )

    ALLOCATE( HelmTable % dt  ( nPoints(2) ) )
    ALLOCATE( HelmTable % dt2 ( nPoints(2) ) )
    ALLOCATE( HelmTable % dti ( nPoints(2) ) )
    ALLOCATE( HelmTable % dt2i( nPoints(2) ) )

    ALLOCATE( HelmTable % dd  ( nPoints(1) ) )
    ALLOCATE( HelmTable % dd2 ( nPoints(1) ) )
    ALLOCATE( HelmTable % ddi ( nPoints(1) ) )
    ALLOCATE( HelmTable % dd2i( nPoints(1) ) )

    ALLOCATE( HelmTable % PairTemperature( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairLogP0      ( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairDLogP0dT   ( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairD2LogP0dT2 ( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairLogA0      ( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairDLogA0dT   ( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairD2LogA0dT2 ( nPairExtensionPoints ) )
    ALLOCATE( HelmTable % PairDensitySeries(3,nPairDensityTerms-1,nPairExtensionPoints) )
    ALLOCATE( HelmTable % FreeEnergyDeparture( 9, nPoints(1), nPoints(2) ) )

  END SUBROUTINE AllocateHelmholtzTable

  SUBROUTINE DeallocateHelmholtzTable( HelmTable )

    TYPE(HelmTableType)      :: HelmTable

    DEALLOCATE( HelmTable % t )
    DEALLOCATE( HelmTable % d )

    DEALLOCATE( HelmTable % f )
    DEALLOCATE( HelmTable % fd )
    DEALLOCATE( HelmTable % ft )
    DEALLOCATE( HelmTable % fdd )
    DEALLOCATE( HelmTable % ftt )
    DEALLOCATE( HelmTable % fdt )
    DEALLOCATE( HelmTable % fddt )
    DEALLOCATE( HelmTable % fdtt )
    DEALLOCATE( HelmTable % fddtt )

    DEALLOCATE( HelmTable % dpdf )
    DEALLOCATE( HelmTable % dpdfd )
    DEALLOCATE( HelmTable % dpdft )
    DEALLOCATE( HelmTable % dpdfdt )

    DEALLOCATE( HelmTable % ef )
    DEALLOCATE( HelmTable % efd )
    DEALLOCATE( HelmTable % eft )
    DEALLOCATE( HelmTable % efdt )

    DEALLOCATE( HelmTable % xf )
    DEALLOCATE( HelmTable % xfd )
    DEALLOCATE( HelmTable % xft )
    DEALLOCATE( HelmTable % xfdt )

    DEALLOCATE( HelmTable % dt )
    DEALLOCATE( HelmTable % dt2 )
    DEALLOCATE( HelmTable % dti )
    DEALLOCATE( HelmTable % dt2i )

    DEALLOCATE( HelmTable % dd )
    DEALLOCATE( HelmTable % dd2 )
    DEALLOCATE( HelmTable % ddi )
    DEALLOCATE( HelmTable % dd2i )

    DEALLOCATE( HelmTable % PairTemperature )
    DEALLOCATE( HelmTable % PairLogP0 )
    DEALLOCATE( HelmTable % PairDLogP0dT )
    DEALLOCATE( HelmTable % PairD2LogP0dT2 )
    DEALLOCATE( HelmTable % PairLogA0 )
    DEALLOCATE( HelmTable % PairDLogA0dT )
    DEALLOCATE( HelmTable % PairD2LogA0dT2 )
    DEALLOCATE( HelmTable % PairDensitySeries )
    DEALLOCATE( HelmTable % FreeEnergyDeparture )

  END SUBROUTINE DeallocateHelmholtzTable

  SUBROUTINE ReadHelmEOSdat(HelmDatFilePath, HelmTable, lepton_mass, &
      t_low, t_high, d_low, d_high)

    CHARACTER(len=128) , INTENT(IN)    :: HelmDatFilePath
    TYPE(HelmTableType), INTENT(INOUT) :: HelmTable
    REAL(DP), INTENT(IN) :: lepton_mass

    REAL(DP), INTENT(IN), OPTIONAL :: t_low, t_high, d_low, d_high
    ! Local variables
    REAL(DP) :: tlo, thi, dlo, dhi
    REAL(DP) :: tstp, tstpi, dstp, dstpi, tsav, dsav
    INTEGER  :: istat = 0
    INTEGER  :: iDen, iT

    HelmTable % lepton_mass = lepton_mass

    IF (PRESENT(t_low)) THEN
        tlo = t_low
    ELSE
        tlo = 3.0_dp ! Default value for tlo of standard Helmholtz table for electrons
    END IF

    IF (PRESENT(t_high)) THEN
        thi = t_high
    ELSE
        thi = 13.0_dp ! Default value for thi of standard Helmholtz table for electrons
    END IF

    IF (PRESENT(d_low)) THEN
        dlo = d_low
    ELSE
        dlo = -12.0_dp ! Default value for dlo of standard Helmholtz table for electrons
    END IF

    IF (PRESENT(d_high)) THEN
        dhi = d_high
    ELSE
        dhi = 15.0_dp ! Default value for dhi of standard Helmholtz table for electrons
    END IF

    !..   read the helmholtz free energy table
    tstp  = (thi - tlo) / REAL(HelmTable % nPointsTemp-1, DP)
    tstpi = 1.0_dp/tstp

    dstp  = (dhi - dlo) / REAL(HelmTable % nPointsDen -1, DP)
    dstpi = 1.0_dp/dstp

    DO iT=1,HelmTable % nPointsTemp
      tsav = tlo + REAL(iT-1, DP)*tstp
      HelmTable % t(iT) = 10.0_dp**(tsav)
    END DO
    DO iDen=1,HelmTable % nPointsDen
      dsav = dlo + REAL(iDen-1, DP)*dstp
      HelmTable % d(iDen) = 10.0_dp**(dsav)
    END DO

    OPEN(UNIT=1234,FILE=TRIM(ADJUSTL(HelmDatFilePath)), STATUS='old', IOSTAT=istat)

    IF (istat .ne. 0) THEN
      WRITE(*,*) 'Cannot open HelmTable % table.dat!'
      BLOCK
        USE MPI, ONLY: MPI_Abort, MPI_COMM_WORLD
        INTEGER :: AbortStatus
        CALL MPI_Abort( MPI_COMM_WORLD, 1, AbortStatus )
      END BLOCK
    ENDIF

    !..read the helmholtz free energy table
    DO iT=1, HelmTable % nPointsTemp
      DO iDen=1, HelmTable % nPointsDen
        read(1234,*) HelmTable % f(iDen,iT), HelmTable % fd(iDen,iT), HelmTable % ft(iDen,iT),&
        HelmTable % fdd(iDen,iT) , HelmTable % ftt(iDen,iT) , HelmTable % fdt(iDen,iT), &
        HelmTable % fddt(iDen,iT), HelmTable % fdtt(iDen,iT), HelmTable % fddtt(iDen,iT)
      END DO
    END DO

    !..read the pressure derivative with density table
    DO iT=1, HelmTable % nPointsTemp
      DO iDen=1, HelmTable % nPointsDen
        read(1234,*) HelmTable % dpdf(iDen,iT), HelmTable % dpdfd(iDen,iT),&
        HelmTable % dpdft(iDen,iT), HelmTable % dpdfdt(iDen,iT)
      ENDDO
    ENDDO

    !..read the electron chemical potential table
    DO iT=1, HelmTable % nPointsTemp
      DO iDen=1, HelmTable % nPointsDen
        READ(1234,*) HelmTable % ef(iDen,iT), HelmTable % efd(iDen,iT),&
        HelmTable % eft(iDen,iT), HelmTable % efdt(iDen,iT)
      ENDDO
    ENDDO

    !..read the number density table
    DO iT=1, HelmTable % nPointsTemp
      DO iDen=1, HelmTable % nPointsDen
        READ(1234,*) HelmTable % xf(iDen,iT), HelmTable % xfd(iDen,iT),&
        HelmTable % xft(iDen,iT), HelmTable % xfdt(iDen,iT)
      ENDDO
    ENDDO

    CLOSE(1234)

    !..   construct the temperature and density deltas and their inverses
    DO iT = 1, HelmTable % nPointsTemp-1
      HelmTable % dt(iT)   = HelmTable % t(iT+1) - HelmTable % t(iT)
      HelmTable % dt2(iT)  = HelmTable % dt(iT) * HelmTable % dt(iT)
      HelmTable % dti(iT)  = 1.0_dp/HelmTable % dt(iT)
      HelmTable % dt2i(iT) = 1.0_dp/HelmTable % dt2(iT)
    END DO

    DO iDen = 1, HelmTable % nPointsDen-1
      HelmTable % dd(iDen)   = HelmTable % d(iDen+1) - HelmTable % d(iDen)
      HelmTable % dd2(iDen)  = HelmTable % dd(iDen) * HelmTable % dd(iDen)
      HelmTable % ddi(iDen)  = 1.0_dp/HelmTable % dd(iDen)
      HelmTable % dd2i(iDen) = 1.0_dp/HelmTable % dd2(iDen)
    END DO

    ! Set up the miniDenm and maxiDenm possible densities.
    HelmTable % mintemp = 10.0_dp**tlo
    HelmTable % maxtemp = 10.0_dp**thi
    HelmTable % mindens = 10.0_dp**dlo
    HelmTable % maxdens = 10.0_dp**dhi

    CALL InitializePairSymmetricExtension( HelmTable )

  END  SUBROUTINE ReadHelmEOSdat

  SUBROUTINE InitializePairSymmetricExtension( HelmTable )

    TYPE(HelmTableType), INTENT(INOUT) :: HelmTable

    INTEGER :: iT
    REAL(DP) :: LogTMin, dLogT
    REAL(DP) :: Nodes(nPairQuadraturePoints)
    REAL(DP) :: Weights(nPairQuadraturePoints)

    LogTMin = LOG10( HelmTable % mintemp )
    dLogT = ( LOG10(HelmTable % maxtemp) - LogTMin ) &
            / REAL( nPairExtensionPoints - 1, DP )

    HelmTable % Log10MinTemp  = LogTMin
    HelmTable % Log10TempStep = ( LOG10( HelmTable % maxtemp ) - LogTMin ) &
                                / REAL( HelmTable % nPointsTemp - 1, DP )
    HelmTable % Log10MinDens  = LOG10( HelmTable % mindens )
    HelmTable % Log10DensStep = ( LOG10( HelmTable % maxdens ) - HelmTable % Log10MinDens ) &
                                / REAL( HelmTable % nPointsDen - 1, DP )

    CALL ComputeGaussLegendreRule &
           ( nPairQuadraturePoints, Nodes, Weights )

    DO iT = 1, nPairExtensionPoints
      HelmTable % PairTemperature(iT) &
        = 10.0_DP**( LogTMin + REAL(iT-1,DP) * dLogT )
      CALL ComputePairSymmetricScales &
             ( HelmTable % PairTemperature(iT), HelmTable % lepton_mass, &
               HelmTable%ThermalConstant, HelmTable%HbarC, Nodes, Weights, &
               HelmTable % PairLogP0(iT), HelmTable % PairLogA0(iT), &
               HelmTable % PairDLogP0dT(iT), HelmTable % PairD2LogP0dT2(iT), &
               HelmTable % PairDLogA0dT(iT), HelmTable % PairD2LogA0dT2(iT) )
      CALL ComputePairDensitySeries &
             ( HelmTable%PairTemperature(iT), HelmTable%lepton_mass, HelmTable%ThermalConstant, Nodes, Weights, &
               HelmTable%PairDensitySeries(:,:,iT) )
    END DO

    HelmTable % Log10PairTempMin  = LOG10( HelmTable % PairTemperature(1) )
    HelmTable % Log10PairTempSpan = LOG10( HelmTable % PairTemperature(nPairExtensionPoints) ) &
                                    - HelmTable % Log10PairTempMin

    CALL InitializeFreeEnergyDepartureTable( HelmTable )

  END SUBROUTINE InitializePairSymmetricExtension

  ! Precompute HelmTable%FreeEnergyDeparture(1:9, iDen, iT) on the CPU once
  ! after reading the Helmholtz table and building the pair-symmetric 1D tables.
  ! Each node stores (f, ft, ftt, fd, fdd, fdt, fddt, fdtt, fddtt) minus the
  ! analytic pair-symmetric reference at (t(iT), d(iDen)/DensityScale, yL=1).
  SUBROUTINE InitializeFreeEnergyDepartureTable( HelmTable )

    TYPE(HelmTableType), INTENT(INOUT) :: HelmTable

    INTEGER  :: iDen, iT, jT
    REAL(DP) :: Temperature, Density, theta, nNet, eta, R, AMinusR
    REAL(DP) :: P0, LogP0, dLogP0dT, d2LogP0dT2, P0_T, P0_TT
    REAL(DP) :: A0, LogA0, dLogA0dT, d2LogA0dT2
    REAL(DP) :: G, G_T, G_TT, F, F_T, F_TT, F_Tn, p, dpdT
    REAL(DP) :: d, ratioA, ratioN, delta, deltaT, deltaTT, pTT
    REAL(DP) :: K0, K, KT, KTT
    REAL(DP) :: ReferenceDerivatives(9)

    DO iT = 1, HelmTable % nPointsTemp
      Temperature = HelmTable % t(iT)
      CALL InterpolatePairScale &
             ( HelmTable % PairTemperature, HelmTable % lepton_mass, &
               HelmTable % ThermalConstant, HelmTable % PairLogP0, &
               HelmTable % PairDLogP0dT, HelmTable % PairD2LogP0dT2, &
               Temperature, jT, P0, LogP0, dLogP0dT, d2LogP0dT2 )
      CALL InterpolatePairScale &
             ( HelmTable % PairTemperature, HelmTable % lepton_mass, &
               HelmTable % ThermalConstant, HelmTable % PairLogA0, &
               HelmTable % PairDLogA0dT, HelmTable % PairD2LogA0dT2, &
               Temperature, jT, A0, LogA0, dLogA0dT, d2LogA0dT2 )

      theta = HelmTable % ThermalConstant * Temperature
      P0_T  = P0 * dLogP0dT
      P0_TT = P0 * ( d2LogP0dT2 + dLogP0dT * dLogP0dT )

      DO iDen = 1, HelmTable % nPointsDen
        Density = HelmTable % d(iDen) / HelmTable % DensityScale
        nNet    = Density * 1.0_DP / rmu
        eta     = PairDegeneracyFromScale( nNet, A0, LogA0 )
        R       = HYPOT( A0, nNet )

        IF( R > 0.0_DP )THEN
          AMinusR = -nNet * ( nNet / ( A0 + R ) )
        ELSE
          AMinusR = 0.0_DP
        END IF

        G   = nNet * eta + AMinusR
        G_T = dLogA0dT * AMinusR
        IF( R > 0.0_DP )THEN
          G_TT = d2LogA0dT2 * AMinusR &
                 - dLogA0dT * dLogA0dT * A0 * ( AMinusR / R )
        ELSE
          G_TT = 0.0_DP
        END IF

        F    = -P0 + ergmev * theta * G
        F_T  = -P0_T + ergmev * ( HelmTable % ThermalConstant * G + theta * G_T )
        F_TT = -P0_TT + ergmev * ( 2.0_DP * HelmTable % ThermalConstant * G_T &
                                   + theta * G_TT )
        IF( R > 0.0_DP )THEN
          F_Tn = ergmev * ( HelmTable % ThermalConstant * eta &
                            - theta * ( nNet / R ) * dLogA0dT )
        ELSE
          F_Tn = 0.0_DP
        END IF

        p    = P0 - ergmev * theta * AMinusR
        dpdT = nNet * F_Tn - F_T

        d       = Density * 1.0_DP * HelmTable % DensityScale
        ratioA  = A0 / R
        ratioN  = nNet / R
        delta   = -AMinusR
        deltaT  = -dLogA0dT * ratioA * delta
        deltaTT = delta * ( -d2LogA0dT2 * ratioA &
                            + dLogA0dT**2 * ratioA * ( ratioA - ratioN**2 ) )
        pTT     = P0_TT + ergmev * ( 2.0_DP * HelmTable % ThermalConstant * deltaT &
                                     + theta * deltaTT )
        K0  = nNet * ratioN
        K   = ergmev * theta * K0
        KT  = ergmev * K0 * ( HelmTable % ThermalConstant - theta * dLogA0dT * ratioA**2 )
        KTT = ergmev * K0 * ( -2.0_DP * HelmTable % ThermalConstant * dLogA0dT * ratioA**2 &
                              + theta * ( -d2LogA0dT2 * ratioA**2 &
                                          + dLogA0dT**2 * ( ratioA**4 - 2.0_DP * ratioA**2 * ratioN**2 ) ) )

        ! Match h5 packing: f, ft, ftt, fd, fdd, fdt, fddt, fdtt, fddtt.
        ReferenceDerivatives(1) = F / d - HelmTable % lepton_mass * HelmTable % NumberPerMass * ergmev
        ReferenceDerivatives(2) = F_T / d
        ReferenceDerivatives(3) = F_TT / d
        ReferenceDerivatives(4) = p / ( d * d )
        ReferenceDerivatives(5) = ( K - 2.0_DP * p ) / ( d * d * d )
        ReferenceDerivatives(6) = dpdT / ( d * d )
        ReferenceDerivatives(7) = ( KT - 2.0_DP * dpdT ) / ( d * d * d )
        ReferenceDerivatives(8) = pTT / ( d * d )
        ReferenceDerivatives(9) = ( KTT - 2.0_DP * pTT ) / ( d * d * d )

        HelmTable % FreeEnergyDeparture(1, iDen, iT) = HelmTable % f    (iDen, iT) - ReferenceDerivatives(1)
        HelmTable % FreeEnergyDeparture(2, iDen, iT) = HelmTable % ft   (iDen, iT) - ReferenceDerivatives(2)
        HelmTable % FreeEnergyDeparture(3, iDen, iT) = HelmTable % ftt  (iDen, iT) - ReferenceDerivatives(3)
        HelmTable % FreeEnergyDeparture(4, iDen, iT) = HelmTable % fd   (iDen, iT) - ReferenceDerivatives(4)
        HelmTable % FreeEnergyDeparture(5, iDen, iT) = HelmTable % fdd  (iDen, iT) - ReferenceDerivatives(5)
        HelmTable % FreeEnergyDeparture(6, iDen, iT) = HelmTable % fdt  (iDen, iT) - ReferenceDerivatives(6)
        HelmTable % FreeEnergyDeparture(7, iDen, iT) = HelmTable % fddt (iDen, iT) - ReferenceDerivatives(7)
        HelmTable % FreeEnergyDeparture(8, iDen, iT) = HelmTable % fdtt (iDen, iT) - ReferenceDerivatives(8)
        HelmTable % FreeEnergyDeparture(9, iDen, iT) = HelmTable % fddtt(iDen, iT) - ReferenceDerivatives(9)
      END DO
    END DO

  END SUBROUTINE InitializeFreeEnergyDepartureTable

  REAL(DP) FUNCTION PairDegeneracyFromScale( nNet, A0, LogA0 ) RESULT( Eta )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: nNet, A0, LogA0
    IF( nNet == 0.0_DP )THEN
      Eta = 0.0_DP
    ELSE IF( ABS(nNet) <= A0 )THEN
      Eta = ASINH( nNet / A0 )
    ELSE
      ! asinh(n/A) without overflowing n/A, even if A is subnormal.
      Eta = SIGN( LOG(ABS(nNet)) - LogA0 + LOG(1.0_DP + HYPOT(1.0_DP, A0 / nNet)), nNet )
    END IF
  END FUNCTION PairDegeneracyFromScale

  SUBROUTINE InterpolatePairScale &
    ( TemperatureGrid, LeptonMass, ThermalConstant, LogScale, dLogScaledT, d2LogScaledT2, &
      Temperature, jT_Option, MagnitudeScale, LogScaleValue, dLogdT, d2LogdT2 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: TemperatureGrid(:), LogScale(:), dLogScaledT(:), d2LogScaledT2(:)
    REAL(DP), INTENT(IN) :: Temperature, LeptonMass, ThermalConstant
    INTEGER,  INTENT(OUT) :: jT_Option
    REAL(DP), INTENT(OUT) :: MagnitudeScale, LogScaleValue, dLogdT, d2LogdT2
    INTEGER  :: jT, nT
    REAL(DP) :: dT, x, y, f0, f1, m0, m1, q0, q1, value, a, a0, a1, hx, hxx

    nT = SIZE( TemperatureGrid )
    jT = INT( ( LOG10(Temperature) - LOG10(TemperatureGrid(1)) ) &
              / ( LOG10(TemperatureGrid(nT)) - LOG10(TemperatureGrid(1)) ) * REAL(nT - 1, DP) ) + 1
    jT = MAX( 1, MIN( jT, nT - 1 ) )
    ! Interpolate in log T after removing the known Boltzmann exponent.
    ! In particular, do not interpolate -m/(kT) or differentiate it by
    ! differences: at the cold edge that destroyed entropy and heat capacity.
    dT = LOG( TemperatureGrid(jT+1) / TemperatureGrid(jT) )
    x  = MAX( 0.0_DP, MIN( LOG(Temperature / TemperatureGrid(jT)) / dT, 1.0_DP ) )
    y  = 1.0_DP - x
    a  = LeptonMass / ( ThermalConstant * Temperature )
    a0 = LeptonMass / ( ThermalConstant * TemperatureGrid(jT) )
    a1 = LeptonMass / ( ThermalConstant * TemperatureGrid(jT+1) )
    f0 = LogScale(jT) + a0
    f1 = LogScale(jT+1) + a1
    m0 = TemperatureGrid(jT) * dLogScaledT(jT) - a0
    m1 = TemperatureGrid(jT+1) * dLogScaledT(jT+1) - a1
    q0 = TemperatureGrid(jT)**2 * d2LogScaledT2(jT) &
         + TemperatureGrid(jT) * dLogScaledT(jT) + a0
    q1 = TemperatureGrid(jT+1)**2 * d2LogScaledT2(jT+1) &
         + TemperatureGrid(jT+1) * dLogScaledT(jT+1) + a1
    value = psi0(x) * f0 + psi0(y) * f1 + dT * ( psi1(x) * m0 - psi1(y) * m1 ) &
            + dT * dT * ( psi2(x) * q0 + psi2(y) * q1 )
    hx    = ( dpsi0(x) * f0 - dpsi0(y) * f1 ) / dT + dpsi1(x) * m0 + dpsi1(y) * m1 &
            + dT * ( dpsi2(x) * q0 - dpsi2(y) * q1 )
    hxx   = ( ddpsi0(x) * f0 + ddpsi0(y) * f1 ) / ( dT * dT ) &
            + ( ddpsi1(x) * m0 - ddpsi1(y) * m1 ) / dT + ddpsi2(x) * q0 + ddpsi2(y) * q1
    dLogdT        = ( hx + a ) / Temperature
    d2LogdT2      = ( hxx - hx - 2.0_DP * a ) / ( Temperature * Temperature )
    LogScaleValue = value - a
    MagnitudeScale = EXP( LogScaleValue )
    jT_Option = jT
  END SUBROUTINE InterpolatePairScale

  ! Fused first-order pair-scale interpolation returning (A0, LogA0, LA1) and
  ! (P0, LogP0, LP1) in one pass, sharing grid lookup, log(T) ratios, Boltzmann
  ! factors, and Hermite basis evaluations while omitting unused 2nd derivatives.
  SUBROUTINE InterpolatePairScalesValues &
    ( HelmTable, Temperature, jT_Out, A0, LogA0, LA1, P0, LogP0, LP1 )
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(HelmTableType), INTENT(IN)  :: HelmTable
    REAL(DP),            INTENT(IN)  :: Temperature
    INTEGER,             INTENT(OUT) :: jT_Out
    REAL(DP),            INTENT(OUT) :: A0, LogA0, LA1, P0, LogP0, LP1

    INTEGER  :: jT, nT
    REAL(DP) :: dT, dT2, x, y, a, a0_n, a1_n, T0, T1, T0sq, T1sq
    REAL(DP) :: p0x, p0y, p1x, p1y, p2x, p2y
    REAL(DP) :: dp0x, dp0y, dp1x, dp1y, dp2x, dp2y
    REAL(DP) :: f0, f1, m0, m1, q0, q1, val, hx

    nT = SIZE( HelmTable % PairTemperature )
    IF( HelmTable % Log10PairTempSpan > 0.0_DP )THEN
      jT = INT( ( LOG10(Temperature) - HelmTable % Log10PairTempMin ) &
                / HelmTable % Log10PairTempSpan * REAL(nT - 1, DP) ) + 1
    ELSE
      jT = INT( ( LOG10(Temperature) - LOG10(HelmTable % PairTemperature(1)) ) &
                / ( LOG10(HelmTable % PairTemperature(nT)) - LOG10(HelmTable % PairTemperature(1)) ) &
                * REAL(nT - 1, DP) ) + 1
    END IF
    jT = MAX( 1, MIN( jT, nT - 1 ) )

    T0   = HelmTable % PairTemperature(jT)
    T1   = HelmTable % PairTemperature(jT+1)
    T0sq = T0 * T0
    T1sq = T1 * T1
    dT   = LOG( T1 / T0 )
    dT2  = dT * dT
    x    = MAX( 0.0_DP, MIN( LOG(Temperature / T0) / dT, 1.0_DP ) )
    y    = 1.0_DP - x

    a    = HelmTable % lepton_mass / ( HelmTable % ThermalConstant * Temperature )
    a0_n = HelmTable % lepton_mass / ( HelmTable % ThermalConstant * T0 )
    a1_n = HelmTable % lepton_mass / ( HelmTable % ThermalConstant * T1 )

    p0x  = psi0(x);  p0y  = psi0(y)
    p1x  = dT  * psi1(x);  p1y  = dT  * psi1(y)
    p2x  = dT2 * psi2(x);  p2y  = dT2 * psi2(y)
    dp0x = dpsi0(x) / dT;  dp0y = dpsi0(y) / dT
    dp1x = dpsi1(x);       dp1y = dpsi1(y)
    dp2x = dT  * dpsi2(x); dp2y = dT  * dpsi2(y)

    ! PairLogA0
    f0 = HelmTable % PairLogA0(jT)   + a0_n
    f1 = HelmTable % PairLogA0(jT+1) + a1_n
    m0 = T0 * HelmTable % PairDLogA0dT(jT)   - a0_n
    m1 = T1 * HelmTable % PairDLogA0dT(jT+1) - a1_n
    q0 = T0sq * HelmTable % PairD2LogA0dT2(jT)   + T0 * HelmTable % PairDLogA0dT(jT)   + a0_n
    q1 = T1sq * HelmTable % PairD2LogA0dT2(jT+1) + T1 * HelmTable % PairDLogA0dT(jT+1) + a1_n
    val   = p0x * f0 + p0y * f1 + ( p1x * m0 - p1y * m1 ) + ( p2x * q0 + p2y * q1 )
    hx    = ( dp0x * f0 - dp0y * f1 ) + ( dp1x * m0 + dp1y * m1 ) + ( dp2x * q0 - dp2y * q1 )
    LA1   = ( hx + a ) / Temperature
    LogA0 = val - a
    A0    = EXP( LogA0 )

    ! PairLogP0
    f0 = HelmTable % PairLogP0(jT)   + a0_n
    f1 = HelmTable % PairLogP0(jT+1) + a1_n
    m0 = T0 * HelmTable % PairDLogP0dT(jT)   - a0_n
    m1 = T1 * HelmTable % PairDLogP0dT(jT+1) - a1_n
    q0 = T0sq * HelmTable % PairD2LogP0dT2(jT)   + T0 * HelmTable % PairDLogP0dT(jT)   + a0_n
    q1 = T1sq * HelmTable % PairD2LogP0dT2(jT+1) + T1 * HelmTable % PairDLogP0dT(jT+1) + a1_n
    val   = p0x * f0 + p0y * f1 + ( p1x * m0 - p1y * m1 ) + ( p2x * q0 + p2y * q1 )
    hx    = ( dp0x * f0 - dp0y * f1 ) + ( dp1x * m0 + dp1y * m1 ) + ( dp2x * q0 - dp2y * q1 )
    LP1   = ( hx + a ) / Temperature
    LogP0 = val - a
    P0    = EXP( LogP0 )

    jT_Out = jT
  END SUBROUTINE InterpolatePairScalesValues

  ! Quintic Hermite polynomial basis functions and derivatives (Timmes).
  REAL(DP) FUNCTION psi0(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    psi0 = z**3 * ( z * (-6.0_dp*z + 15.0_dp) - 10.0_dp ) + 1.0_dp
  END FUNCTION psi0

  REAL(DP) FUNCTION dpsi0(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    dpsi0 = z**2 * ( z * (-30.0_dp*z + 60.0_dp) - 30.0_dp )
  END FUNCTION dpsi0

  REAL(DP) FUNCTION ddpsi0(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    ddpsi0 = z * ( z * (-120.0_dp*z + 180.0_dp) - 60.0_dp )
  END FUNCTION ddpsi0

  REAL(DP) FUNCTION psi1(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    psi1 = z * ( z**2 * ( z * (-3.0_dp*z + 8.0_dp) - 6.0_dp ) + 1.0_dp )
  END FUNCTION psi1

  REAL(DP) FUNCTION dpsi1(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    dpsi1 = z*z * ( z * (-15.0_dp*z + 32.0_dp) - 18.0_dp ) + 1.0_dp
  END FUNCTION dpsi1

  REAL(DP) FUNCTION ddpsi1(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    ddpsi1 = z * ( z * (-60.0_dp*z + 96.0_dp) - 36.0_dp )
  END FUNCTION ddpsi1

  REAL(DP) FUNCTION psi2(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    psi2 = 0.5_dp * z*z * ( z * ( z * (-z + 3.0_dp) - 3.0_dp ) + 1.0_dp )
  END FUNCTION psi2

  REAL(DP) FUNCTION dpsi2(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    dpsi2 = 0.5_dp * z * ( z * ( z * (-5.0_dp*z + 12.0_dp) - 9.0_dp ) + 2.0_dp )
  END FUNCTION dpsi2

  REAL(DP) FUNCTION ddpsi2(z)
#if defined(WEAKLIB_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(WEAKLIB_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(IN) :: z
    ddpsi2 = 0.5_dp * ( z * ( z * (-20.0_dp*z + 36.0_dp) - 18.0_dp ) + 2.0_dp )
  END FUNCTION ddpsi2

  SUBROUTINE ComputePairDensitySeries &
    ( Temperature, LeptonMass, ThermalConstant, Nodes, Weights, Series )

    REAL(DP), INTENT(IN) :: Temperature, LeptonMass, ThermalConstant
    REAL(DP), INTENT(IN) :: Nodes(nPairQuadraturePoints), Weights(nPairQuadraturePoints)
    REAL(DP), INTENT(OUT) :: Series(3,nPairDensityTerms-1)
    REAL(DP) :: c(0:2*nPairDensityTerms+1), sums(3,nPairDensityTerms)
    REAL(DP) :: a, z, x, E, f, weight, convolution, fact, r, rx
    INTEGER :: iQ, i, j, k, order

    a = LeptonMass/(ThermalConstant*Temperature)
    IF( a > 50.0_DP )THEN
      fact = 1.0_DP
      Series = 0.0_DP
      DO j = 2, nPairDensityTerms
        fact = fact*REAL((2*j-2)*(2*j-1),DP)
        Series(1,j-1) = 1.0_DP/fact
      END DO
      RETURN
    END IF
    sums = 0.0_DP
    DO iQ = 1, nPairQuadraturePoints
      z = 0.5_DP*(Nodes(iQ)+1.0_DP)
      x = z/(1.0_DP-z)
      E = SQRT(x*x+a*a)
      f = EXP(-E)/(1.0_DP+EXP(-E))
      c(0) = f
      ! Normalized Taylor coefficients, not large factorial derivatives.
      ! f'(eta)=f-f^2 supplies a stable power-series recurrence.
      DO i = 1, 2*nPairDensityTerms+1
        convolution = 0.0_DP
        DO k = 0, i-1
          convolution = convolution+c(k)*c(i-1-k)
        END DO
        c(i) = (c(i-1)-convolution)/REAL(i,DP)
      END DO
      weight = 0.5_DP*Weights(iQ)*x*x/(1.0_DP-z)**2
      DO j = 1, nPairDensityTerms
        order = 2*j-1
        sums(1,j) = sums(1,j)+weight*c(order)
        sums(2,j) = sums(2,j)+weight*E*REAL(order+1,DP)*c(order+1)
        sums(3,j) = sums(3,j)+weight*(E*E*REAL((order+1)*(order+2),DP)*c(order+2) &
                                      -E*REAL(order+1,DP)*c(order+1))
      END DO
    END DO
    DO j = 2, nPairDensityTerms
      r = sums(1,j)/sums(1,1)
      rx = (sums(2,j)-r*sums(2,1))/sums(1,1)
      Series(1,j-1) = r
      Series(2,j-1) = rx
      Series(3,j-1) = (sums(3,j)-r*sums(3,1)-2.0_DP*rx*sums(2,1))/sums(1,1)
    END DO

  END SUBROUTINE ComputePairDensitySeries

  SUBROUTINE ComputePairSymmetricScales &
    ( Temperature, LeptonMass, ThermalConstant, HbarC, Nodes, Weights, LogP0, LogA0, LP1, LP2, LA1, LA2 )

    REAL(DP), INTENT(IN)  :: Temperature, LeptonMass, ThermalConstant, HbarC
    REAL(DP), INTENT(IN)  :: Nodes(nPairQuadraturePoints)
    REAL(DP), INTENT(IN)  :: Weights(nPairQuadraturePoints)
    REAL(DP), INTENT(OUT) :: LogP0, LogA0
    REAL(DP), INTENT(OUT) :: LP1,LP2,LA1,LA2

    REAL(DP), PARAMETER :: LogTwo = LOG( 2.0_DP )
    REAL(DP), PARAMETER :: LogThree = LOG( 3.0_DP )
    REAL(DP), PARAMETER :: LogPi = LOG( pi )

    INTEGER :: iQ,j
    REAL(DP) :: a, E, f, IntP, IntA, theta, x, z
    REAL(DP) :: LogK2, LogCommon
    REAL(DP) :: IntU,IntUT,IntA1,IntA2,Weight,ff,Term,Series,Series1,Series2,q1,q2

    theta = ThermalConstant * Temperature
    a     = LeptonMass / theta

    IF( a > 50.0_DP )THEN

      ! Maxwell--Boltzmann limit.  Work in logarithms because the symmetric
      ! muon-pair background is exponentially small at low temperature.
      Series=1.0_DP
      Series1=0.0_DP
      Series2=0.0_DP
      Term=1.0_DP
      DO j=1,8
        Term=Term*(16.0_DP-REAL((2*j-1)**2,DP))/(8.0_DP*REAL(j,DP)*a)
        Series=Series+Term
        Series1=Series1+REAL(j,DP)*Term
        Series2=Series2+REAL(j*j,DP)*Term
      END DO
      q1=Series1/Series
      q2=Series2/Series-q1*q1
      LogK2 = 0.5_DP * LOG( pi / ( 2.0_DP * a ) ) - a + LOG(Series)
      LogCommon = LOG( 2.0_DP / ( pi * pi ) ) &
                  + 2.0_DP * LOG( LeptonMass ) + LOG( theta ) &
                  - 3.0_DP * LOG( hbarc ) + LogK2
      LogP0 = LogCommon + LOG( theta ) + LOG( ergmev )
      LogA0 = LogCommon
      LA1=(1.5_DP+a+q1)/Temperature
      LA2=(-1.5_DP-2.0_DP*a+q2-q1)/(Temperature*Temperature)
      LP1=LA1+1.0_DP/Temperature
      LP2=LA2-1.0_DP/(Temperature*Temperature)

    ELSE

      IntP = 0.0_DP
      IntA = 0.0_DP
      IntU = 0.0_DP
      IntUT = 0.0_DP
      IntA1 = 0.0_DP
      IntA2 = 0.0_DP
      DO iQ = 1, nPairQuadraturePoints
        z = 0.5_DP * ( Nodes(iQ) + 1.0_DP )
        x = z / ( 1.0_DP - z )
        E = SQRT( x * x + a * a )
        IF( E < 40.0_DP )THEN
          f = 1.0_DP / ( EXP(E) + 1.0_DP )
        ELSE
          f = EXP( -E )
        END IF
        IntP = IntP + 0.5_DP * Weights(iQ) &
                      * x**4 / E * f / ( 1.0_DP - z )**2
        IntA = IntA + 0.5_DP * Weights(iQ) &
                      * x*x * f * ( 1.0_DP - f ) / ( 1.0_DP - z )**2
        Weight=0.5_DP*Weights(iQ)*x*x/(1.0_DP-z)**2
        ff=f*(1.0_DP-f)
        IntU=IntU+Weight*E*f
        IntUT=IntUT+Weight*E*E*ff
        IntA1=IntA1+Weight*E*ff*(1.0_DP-2.0_DP*f)
        IntA2=IntA2+Weight*ff*(E*E*(1.0_DP-6.0_DP*f+6.0_DP*f*f) &
                    -2.0_DP*E*(1.0_DP-2.0_DP*f))
      END DO

      LogP0 = LogTwo - LogThree - 2.0_DP * LogPi &
              + 4.0_DP * LOG(theta) - 3.0_DP * LOG(HbarC) &
              + LOG(IntP) + LOG(ergmev)
      LogA0 = LogTwo - 2.0_DP * LogPi &
              + 3.0_DP * LOG(theta) - 3.0_DP * LOG(HbarC) &
              + LOG(IntA)
      LP1=(1.0_DP+3.0_DP*IntU/IntP)/Temperature
      LP2=(3.0_DP*IntUT/IntP)/(Temperature*Temperature)-LP1*LP1
      LA1=(IntA1/IntA)/Temperature
      LA2=(IntA2/IntA)/(Temperature*Temperature)-LA1*LA1

    END IF

  END SUBROUTINE ComputePairSymmetricScales

  SUBROUTINE ComputeGaussLegendreRule( n, Nodes, Weights )

    INTEGER, INTENT(IN) :: n
    REAL(DP), DIMENSION(n), INTENT(OUT) :: Nodes, Weights

    INTEGER :: i, j, m
    REAL(DP) :: p1, p2, p3, pp, z, zOld

    m = ( n + 1 ) / 2
    DO i = 1, m
      z = COS( pi * ( REAL(i,DP) - 0.25_DP ) &
               / ( REAL(n,DP) + 0.5_DP ) )
      DO
        p1 = 1.0_DP
        p2 = 0.0_DP
        DO j = 1, n
          p3 = p2
          p2 = p1
          p1 = ( ( 2.0_DP * REAL(j,DP) - 1.0_DP ) * z * p2 &
                 - ( REAL(j,DP) - 1.0_DP ) * p3 ) / REAL(j,DP)
        END DO
        pp   = REAL(n,DP) * ( z * p1 - p2 ) / ( z*z - 1.0_DP )
        zOld = z
        z    = zOld - p1 / pp
        IF( ABS( z - zOld ) <= 8.0_DP * EPSILON(z) ) EXIT
      END DO

      ! Re-evaluate the derivative at the converged root.
      p1 = 1.0_DP
      p2 = 0.0_DP
      DO j = 1, n
        p3 = p2
        p2 = p1
        p1 = ( ( 2.0_DP * REAL(j,DP) - 1.0_DP ) * z * p2 &
               - ( REAL(j,DP) - 1.0_DP ) * p3 ) / REAL(j,DP)
      END DO
      pp = REAL(n,DP) * ( z * p1 - p2 ) / ( z*z - 1.0_DP )

      Nodes(i)       = -z
      Nodes(n+1-i)   =  z
      Weights(i)     = 2.0_DP / ( ( 1.0_DP - z*z ) * pp*pp )
      Weights(n+1-i) = Weights(i)
    END DO

  END SUBROUTINE ComputeGaussLegendreRule


END MODULE wlLeptonEOSTableModule
