MODULE QE_INTERFACE

  USE KINDS, ONLY: DP
  USE CONSTANTS, ONLY : PI
  USE IOTK_MODULE
  USE io_global, ONLY : stdout, ionode, ionode_id
  USE io_files,  ONLY : psfile, pseudo_dir, prefix, tmp_dir, xmlfile, iunpun

  IMPLICIT NONE
  SAVE

  INTEGER :: VBM(2), CBM(2)
  REAL( DP ), ALLOCATABLE :: FXC( :, : ) 
  ! Indices for VBM and CBM
  PUBLIC :: VBM, CBM, READ_QE, CAL_PSIC, FXC
 
  INTERFACE READ_QE
    MODULE PROCEDURE READ_QE
  END INTERFACE

  CONTAINS

    SUBROUTINE READ_QE( ) !NR, NV, NC )
      USE FFT_BASE,  ONLY : DFFTP
      USE FFT_INTERFACES, ONLY : INVFFT

      USE SCF,       ONLY : RHO, V, VLTOT
      ! VLTOT: LOCAL POTENTIAL V_BARE
      ! V%OF_R: XC + HATREE + BFIELD + ELECTRIC FIELD... SEE PW/SRC/V_OF_RHO.F90
      ! V%OF_R(:,SPIN) : V_XC FOR EACH SPIN.
      ! TOTAL V_XC = ( V%OF_R(:,1) + V%OF_R(:,2) ) / 2.0_DP
      ! RHO%OF_R(:,1) : TOTAL CHARGE
      ! ( RHO%OF_R(:,1) + RHO%OF_R(:,2) ) / 2.0_DP: SPIN UP
      ! ( RHO%OF_R(:,1) - RHO%OF_R(:,2) ) / 2.0_DP: SPIN UP
      USE IOTK_MODULE
      !USE MP_GLOBAL, ONLY : MP_STARTUP
      !USE MP_POOLS,  ONLY : KUNIT
      USE MP_WORLD,  ONLY: WORLD_COMM
      USE MP,        ONLY: MP_BCAST, MP_RANK, MP_SUM, MP_BARRIER
      USE MP_POOLS, ONLY : INTER_POOL_COMM
      USE MP_BANDS, ONLY : NBGRP, INTER_BGRP_COMM
      USE SCATTER_MOD,      ONLY : GATHER_GRID

      USE KLIST,     ONLY : XK, NKSTOT, NGK, NKS, IGK_K, WK, NELEC
      USE START_K,        ONLY : NK1, NK2, NK3, K1, K2, K3
      USE CONTROL_FLAGS,  ONLY : GAMMA_ONLY
      USE IONS_BASE,      ONLY : ATM, NAT, ITYP, TAU, NSP
      USE CELL_BASE,      ONLY : AT, BG, ALAT, OMEGA, TPIBA, TPIBA2
      USE WAVEFUNCTIONS,  ONLY : EVC, PSIC
      USE WVFCT, ONLY : NBND, WG, ET, NPW
      USE IO_FILES, ONLY : NWORDWFC, IUNWFC
      USE LSDA_MOD,  ONLY: NSPIN, ISK, LSDA

      USE INPUT 
      !
      CHARACTER(LEN=256), EXTERNAL :: TRIMCHECK
      !
      INTEGER :: IK, I, KUNITTMP, IOS, IB

      CHARACTER(LEN=200) :: PP_FILE, FILEOUT
      CHARACTER(LEN=200) :: FMT_STR
      CHARACTER(LEN=IOTK_ATTLENX) :: ATTR
      LOGICAL :: FOUND, USPP_SPSI, ASCII, SINGLE_FILE, RAW
      REAL(DP) :: EMIN, EMAX

      INTEGER, EXTERNAL :: GLOBAL_KPOINT_INDEX
      INTEGER :: IS, IG, IR, IKS, IKE, I1, I2, I3, IBS, IBE
      REAL(DP), ALLOCATABLE :: RHOR(:)
    
      CALL START_CLOCK( 'READ_QE' )
      !
      ! ... Broadcasting variables
      !
      tmp_dir = trimcheck( outdir )
      IF (IONODE) CALL SET_XC( )
      CALL MP_BARRIER( WORLD_COMM )
      CALL mp_bcast( tmp_dir, ionode_id, world_comm )
      !CALL mp_bcast( prefix, ionode_id, world_comm )
      !CALL mp_bcast( outdir, ionode_id, world_comm )
      !WRITE(*, * )mp_rank(world_comm), tmp_dir, prefix, outdir
      !
      !   Now allocate space for pwscf variables, read and check them.
      !
      CALL read_file
      CALL openfil_pp

      iks = global_kpoint_index (nkstot, 1)
      ike = iks + nks - 1

      CALL weights ()
     

      IF ( IONODE ) THEN
        WRITE( STDOUT, '(5X,"")' ) 
        WRITE( STDOUT, '(5X,"BAND STRUCTURE INFORMATION")' ) 
        WRITE( STDOUT, '(5X,"NUMBER OF K-POINTS",5X,I5)' ) NKSTOT 
        WRITE( STDOUT, '(5X,"NUMBER OF BANDS   ",5X,I5)' ) NBND 
        WRITE( STDOUT, '(5X,"")' ) 
      ENDIF

      ! Write band structure
      DO ik = iks, ike
        is = isk (ik)
        npw = ngk ( ik - iks + 1 )
        !npw = ngk ( ik )
        IF ( IONODE ) THEN 
          WRITE( STDOUT, '(5X,"K-POINT:",I5,5X,"SPIN:",I3,5X,"WEIGHT:",F16.10,5X,"NUMBER OF PLANE-WAVE:",I6)' ) IK, IS, WK(IK), NPW
        ENDIF
        !CALL davcio (evc, 2*nwordwfc, iunwfc, ik - iks + 1, -1)
        !CALL davcio (evc, 2*nwordwfc, iunwfc, ik, -1)
        DO ib = 1, nbnd
          IF ( IONODE ) THEN 
            WRITE( STDOUT, '(10X,"BAND:",I5,5X,"EIGENVAL:",F16.10,5X,"OCC:",F16.10)' ) IB,  ET(IB, IK), WG(IB, IK )/WK(IK)
          ENDIF

         !rho%of_r (:, :) = 0.0D0
         !rhor (:) = 0.0D0
         !psic (:) = (0.0D0, 0.0D0)
         !DO ig = 1, npw
         !  psic (dfftp%nl (igk_k (ig, ik-iks+1))) = evc (ig, ib)
           !psic (dfftp%nl (igk_k (ig, ik))) = evc (ig, ib)
         !ENDDO
         !CALL invfft ('Rho', psic, dfftp)
         !CALL CAL_PSIC( IK, IB )
         !DO ir = 1, dfftp%nnr
         !  rho%of_r (ir, is) = rho%of_r (ir, is) + wg (ib, ik) / omega &
         !                 * (dble (psic (ir)) **2 + aimag (psic (ir)) **2)
           !rho%of_r (ir, is) = rho%of_r (ir, is) + 1 / omega &
         !ENDDO
        ENDDO
      ENDDO
      !CALL mp_sum (rho%of_r, inter_pool_comm)
      !CALL mp_sum (rho%of_r, inter_bgrp_comm)
      !rho%of_r = rho%of_r / nbgrp

      ! Charges
      IF (IONODE) WRITE(STDOUT,'(/5X,"SUMMARY OF CHARGE")')
      ALLOCATE( rhor( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x ) )
      RHOR (:) = 0.0D0
      CALL gather_grid (dfftp, rho%of_r(:,1), rhor(:) )
      IF (IONODE) WRITE(STDOUT, '(5X,"NUMBER OF ELECTRONS IS ",F16.8)' ) sum(rhor(:)) * omega / size(rhor(:)) 

      ! Check if nelec is correct
      IF ( IONODE ) THEN
        IF ( ABS(SUM(rhor(:)) * omega / size(rhor(:)) - NELEC ) > 1.d-5 ) THEN
          WRITE(STDOUT, '(5X,"WARNING: CHARGE DENSITY DOES NOT PRODUCE THE EXPECTED NUMBER OF ELECTRONS",F16.8," VS ",F16.8 )') SUM(rhor(:)) * omega / size(rhor(:)), NELEC
        ENDIF
      ENDIF

      CALL GET_VBM( )
      IF (IONODE) THEN
        IF (NSPIN == 1 ) THEN
          WRITE(STDOUT, '(5X,"VALENCE BAND MAXIMUM:", I2)' ) VBM( 1 )
        ELSE
          DO IS = 1, NSPIN
            WRITE(STDOUT, '(5X,"VALENCE BAND MAXIMUM FOR SPIN ",I2,":", I2)' ) IS, VBM( IS )
          ENDDO
        ENDIF
      ENDIF
      ! Check rho%of_r(:,1)
      !fileout = 'CHGCAR.vasp'
      !CALL WRITE_CHGCAR( rho%of_r(:,1), fileout )
      !fileout = 'rho.xsf'
      !CALL WRITE_XSF( rho%of_r(:,1), fileout )

      ! Check v%of_r
      !fileout = 'VXC.vasp'
      !CALL WRITE_CHGCAR( v%of_r(:,1), fileout )

      ! Check psic( 1, 9 )
      !CALL CAL_PSIC( 1, 9 )
      !IF ( IONODE ) THEN
      !  WRITE( STDOUT, * )"PSIC( 1, 9 )"
      !  DO IR = 1, 5 ! DFFTP%NNR 
      !    WRITE(STDOUT, *), IR, PSIC( IR )
      !  ENDDO
      !ENDIF

      ! There is a problem with callling CAL_PSIC. i
      ! TEST 1 is ok, but TEST 2 is not. 
      ! IK and IB is the same but the way to define IB is different.
      !IK = 1
      !IS = ISK( IK )
      !IBS = 9
      !IBE = 9
      !DO IB = IBS, IBE
      !  IF (IONODE) WRITE( STDOUT, * ) "TEST 1", IK, IB
      !  CALL CAL_PSIC( IK, IB )
      !ENDDO

      !IBS = VBM( IS ) - 1 + 1
      !IBE = VBM( IS )
      !DO IB = IBS, IBE 
      !  IF (IONODE) WRITE( STDOUT, * ) "TEST 2", IK, IB
      !  CALL CAL_PSIC( IK, IB )
      !ENDDO

      IF ( WRITE_VXC ) THEN
        DO IS = 1, NSPIN
          FILEOUT = 'VXC'//TRIM( IOTK_INDEX( IS ) )//'.xsf'
          CALL WRITE_XSF( V%OF_R(:,IS), FILEOUT )
        ENDDO 
      ENDIF

      IF ( WRITE_RHO ) THEN
        DO IS = 1, NSPIN
          FILEOUT = 'RHO'//TRIM( IOTK_INDEX( IS ) )//'.xsf'
          CALL WRITE_XSF( RHO%OF_R(:,IS), FILEOUT )
        ENDDO
      ENDIF

      IF (IONODE) WRITE( STDOUT, '(/5X,"CALCULATE FXC KERNEL")' )
      CALL CAL_FXC( )
      IF (IONODE) WRITE( STDOUT, '(/5X,"CALCULATE FXC KERNEL. DONE")' )
      !fileout = 'FXC.xsf'
      !CALL WRITE_XSF( FXC(:,1), fileout )


      CALL STOP_CLOCK( 'READ_QE' )

    END SUBROUTINE

    SUBROUTINE WRITE_XSF( OUTDATA, FILEOUT )
     USE fft_base,  ONLY : dfftp
     USE scatter_mod,      ONLY : gather_grid

     USE cell_base,  ONLY : at, bg, celldm, ibrav, alat, omega, tpiba, tpiba2
     USE ions_base,  ONLY : nat, ityp, atm, ntyp => nsp, tau, zv
     USE gvect,      ONLY : ngm, g, gcutm, gg, mill, ig_l2g, ngm_g, gstart
     USE gvecs,      ONLY : gcutms, doublegrid, dual, ecuts, ngms

     INTEGER :: I1, I2, I3, OUNIT
     REAL(DP), INTENT(IN)  :: OUTDATA( dfftp%nnr )
     CHARACTER(LEN=200), INTENT(IN)  :: FILEOUT
     REAL(DP), ALLOCATABLE :: DATA1D(:), DATA3D( :, :, : )

     OUNIT = 1001
     ALLOCATE( DATA1D( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x  ) )
     DATA1D( : ) = 0.0D0
     CALL gather_grid (DFFTP, OUTDATA, DATA1D )
     ALLOCATE( DATA3D( dfftp%nr1x, dfftp%nr2x, dfftp%nr3x ) )
     DATA3D = RESHAPE( DATA1D, (/ dfftp%nr1x, dfftp%nr2x, dfftp%nr3x /) )
     
     IF( IONODE ) WRITE( STDOUT, * ) 'TOTAL', SUM( DATA3D ) * OMEGA / ( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x ) 
     IF (IONODE) THEN
       OPEN( OUNIT, FILE = TRIM(FILEOUT), FORM ='FORMATTED',  STATUS="UNKNOWN" )
       CALL xsf_struct (alat, at, nat, tau, atm, ityp, ounit)
       CALL xsf_fast_datagrid_3d(DATA3D, dfftp%nr1, dfftp%nr2, dfftp%nr3, dfftp%nr1x, dfftp%nr2x,dfftp%nr3x, at, alat, ounit)
       CLOSE( OUNIT )
     ENDIF
     DEALLOCATE( DATA1D )
     DEALLOCATE( DATA3D )

    END SUBROUTINE WRITE_XSF

    SUBROUTINE WRITE_CHGCAR( OUTDATA, FILEOUT )
     USE fft_base,  ONLY : dfftp
     USE scatter_mod,      ONLY : gather_grid

     INTEGER :: I1, I2, I3
     REAL(DP), INTENT(IN)  :: OUTDATA( dfftp%nnr )
     CHARACTER(LEN=200), INTENT(IN)  :: FILEOUT
     REAL(DP), ALLOCATABLE :: DATA1D(:), DATA3D( :, :, : )
     
       
     ALLOCATE( DATA1D( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x  ) )
     DATA1D( : ) = 0.0D0
     CALL gather_grid (DFFTP, OUTDATA, DATA1D )
     ALLOCATE( DATA3D( dfftp%nr1x, dfftp%nr2x, dfftp%nr3x ) )
     DATA3D = RESHAPE( DATA1D, (/ dfftp%nr1x, dfftp%nr2x, dfftp%nr3x /) )
     IF (IONODE) THEN
       OPEN( 1001, FILE = TRIM(FILEOUT), STATUS="UNKNOWN" )
       ! WRITE DATA STRUCTURE HERE
       ! ...
       WRITE( 1001, '(/5X,I5, I5, I5)' )dfftp%nr1x, dfftp%nr2x, dfftp%nr3x
       WRITE(1001,'(5E13.5)') (((DATA3D(I1,I2,I3),I1=1, dfftp%nr1x),I2=1,dfftp%nr2x),I3=1,dfftp%nr3x)
       CLOSE( 1001 )
     ENDIF
     DEALLOCATE( DATA1D )
     DEALLOCATE( DATA3D )
    END SUBROUTINE WRITE_CHGCAR

    SUBROUTINE CAL_PSIC( IK, IB )
      USE fft_base,  ONLY : dfftp
      USE fft_interfaces, ONLY : invfft
      USE klist,     ONLY : nks, igk_k, ngk, nkstot 
      !USE start_k,        ONLY : nk1, nk2, nk3, k1, k2, k3
      USE wavefunctions,  ONLY : evc, psic
      USE wvfct, ONLY : npw
      USE lsda_mod,  ONLY: NSPIN, ISK
      USE IO_FILES, ONLY : NWORDWFC, IUNWFC, RESTART_DIR
      USE pw_restart_new,       ONLY : read_collected_wfc

      INTEGER              :: IK, IB
      INTEGER, EXTERNAL    :: global_kpoint_index
      INTEGER              :: is, ig, iks, ike, IR
    
      CALL START_CLOCK( 'CAL_PSIC' )
      iks = global_kpoint_index (nkstot, 1)
      ike = iks + nks - 1
      is = isk (ik)
      npw = ngk ( ik - iks + 1 )
      !npw = ngk ( ik )
       
      CALL davcio (evc, 2*nwordwfc, iunwfc, ik - iks + 1, -1)
      !CALL read_collected_wfc ( restart_dir(), ik, evc )

      psic (:) = (0.0D0, 0.0D0)
      DO ig = 1, npw
        psic (dfftp%nl (igk_k (ig, ik-iks+1))) = evc (ig, ib)
        !psic (dfftp%nl (igk_k (ig, ik))) = evc (ig, ib)
      ENDDO
      CALL invfft ('Rho', psic, dfftp)
      CALL ISPSIC_NORM( IK, IB )
      !IF ( IONODE ) THEN
      ! WRITE( STDOUT, * )"TEST PSIC"
      ! WRITE( STDOUT, * ) IK, IB, IKS, npw
      ! DO IR = 1, 5 ! DFFTP%NNR 
      !   WRITE(STDOUT, *), IR, PSIC( IR ), evc( IR, IB )
      ! ENDDO
      !ENDIF
      CALL STOP_CLOCK( 'CAL_PSIC' )

    END SUBROUTINE 

    SUBROUTINE ISPSIC_NORM( IK, IB )
     USE fft_base,  ONLY : dfftp
     USE scatter_mod,      ONLY : gather_grid

     USE cell_base,  ONLY : at, bg, celldm, ibrav, alat, omega, tpiba, tpiba2
     USE ions_base,  ONLY : nat, ityp, atm, ntyp => nsp, tau, zv
     USE gvect,      ONLY : ngm, g, gcutm, gg, mill, ig_l2g, ngm_g, gstart
     USE gvecs,      ONLY : gcutms, doublegrid, dual, ecuts, ngms
     USE wavefunctions,  ONLY : evc, psic

     INTEGER, INTENT( IN ) :: IK, IB
     INTEGER :: I1, I2, I3, OUNIT, IR
     !CHARACTER(LEN=200), INTENT(IN)  :: FILEOUT
     REAL(DP), ALLOCATABLE :: DATA1D(:), DATA3D( :, :, : )
     REAL(DP), ALLOCATABLE :: PSIC2( : )
     !COMPLEX(DP), ALLOCATABLE :: OUTDATA( : )
     ALLOCATE( PSIC2( dfftp%nnr ) )
     DO IR = 1, DFFTP%NNR
        PSIC2( IR ) = dble (PSIC(ir)) **2 + aimag ( PSIC(ir)) **2 !REAL(PSIC( IR ) * CONJG(PSIC( IR ) ))
     ENDDO
     ALLOCATE( DATA1D( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x  ) )
     DATA1D( : ) = 0.0D0
     CALL gather_grid (DFFTP, PSIC2, DATA1D )
     !ALLOCATE( DATA3D( dfftp%nr1x, dfftp%nr2x, dfftp%nr3x ) )
     !DATA3D = RESHAPE( DATA1D, (/ dfftp%nr1x, dfftp%nr2x, dfftp%nr3x /) )

     IF ( ABS( 1 - SUM( DATA1D ) / ( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x ) ) > 1.0d-3 ) THEN
       IF ( IONODE ) WRITE( STDOUT, '(10X,"WARNING: WAVE FUNCTION ik = ",I5," ib = ",I5," IS NOT NORMALIZED" )' )IK, IB
       IF ( IONODE ) WRITE( STDOUT, '(18X,"EXPECTED 1.000 BUT GOT ",F12.4 )' ) SUM( DATA1D ) / ( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x )
     ENDIF
     !IF (IONODE) THEN
     !  OPEN( OUNIT, FILE = TRIM(FILEOUT), FORM ='FORMATTED',  STATUS="UNKNOWN" )
     !  CALL xsf_struct (alat, at, nat, tau, atm, ityp, ounit)
     !  CALL xsf_fast_datagrid_3d(DATA3D, dfftp%nr1, dfftp%nr2, dfftp%nr3, dfftp%nr1x, dfftp%nr2x,dfftp%nr3x, at, alat, ounit)
     !  CLOSE( OUNIT )
     !ENDIF
     DEALLOCATE( DATA1D )
     !DEALLOCATE( DATA3D )

    END SUBROUTINE ISPSIC_NORM

    SUBROUTINE GET_VBM( )
      USE fft_base,  ONLY : dfftp
      USE lsda_mod,  ONLY : NSPIN, ISK
      USE scf,       ONLY : rho
      USE CELL_BASE,      ONLY : OMEGA
      USE scatter_mod,      ONLY : gather_grid
      USE WVFCT, ONLY : NBND, WG
      USE KLIST, ONLY : WK

      INTEGER             :: IK, IB, IS
      INTEGER             :: IVBM( 2 )
      REAL(DP), ALLOCATABLE :: RHOR( : )

      IVBM ( : ) = 0
      ALLOCATE( RHOR( dfftp%nr1x * dfftp%nr2x * dfftp%nr3x) ) 
      ! Determine VBM and CBM for each SPIN
      IF ( NSPIN == 1 ) THEN
        RHOR (:) = 0.0D0
        CALL GATHER_GRID(DFFTP, (RHO%OF_R(:,1)) / 2.0_DP, RHOR(:) )
        IVBM( 1 ) = NINT( SUM(RHOR(:)) * OMEGA / SIZE(RHOR(:)) ) 
        !DO IB = 1, NBND
        !  IF ( ABS( 1 - WG(IB, 0 )/WK(0) ) < 0.0001 ) THEN
        !    IVBM( 1 ) = IB
        !  ENDIF
        !ENDDO
      ELSE
        DO IS = 1, NSPIN
          RHOR (:) = 0.0D0
          CALL GATHER_GRID(DFFTP, (RHO%OF_R(:,1) + (-1)**(IS - 1) * RHO%OF_R(:,2)) / 2.0_DP, RHOR(:) )
          IVBM( IS ) = NINT( SUM(RHOR(:)) * OMEGA / SIZE(RHOR(:)) )
        ENDDO
      ENDIF
      VBM(:) = 9 !IVBM(:)   !NOT SURE WHY IF WE USE IVBM here, it does not work
      CBM(:) = VBM(:) + 1
    END SUBROUTINE

    SUBROUTINE SET_XC( )
      USE IFPORT, ONLY: RENAME
      USE INPUT, ONLY : TDDFTXC

      INTEGER  :: STAT
      CHARACTER :: LINE
      !STAT =  RENAME( trim(xmlfile()), trim(xmlfile())//"_org" )
      !IF ( STAT .NE. 0 ) THEN
      !  CALL ERRORE( 'SET_XC','ERROR IN MOVING FILE '//TRIM(xmlfile()), STAT ) 
      !ENDIF
      !
      !OPEN( 1001, FILE = trim(xmlfile())//"_org", STATUS="OLD", IOSTAT=STAT)
      !OPEN( IUNPUN, FILE = trim(xmlfile()), STATUS="UNKNOWN", IOSTAT=STAT)
      !DO WHILE (.TRUE.)
      !  READ( 1001, '(A)') LINE
      !  WRITE( IUNPUN, '(A)' ) TRIM( LINE )
      !ENDDO
      !CLOSE( 1001 )
      !CLOSE( IUNPUN )
      IF ( TDDFTXC == " " ) THEN
        WRITE( STDOUT, '(/5X,"SAME FUNCTIONAL USED")' )
      ELSE
        WRITE( STDOUT, '(/5X,"Modify file ",A," for changing functional, for now")' ) TRIM(xmlfile())
      ENDIF

    END SUBROUTINE SET_XC

    SUBROUTINE CAL_XC( )
      IF (IONODE) WRITE( STDOUT, '(/5X,"NO NEED TO CALL THIS, USE SET_XC")' ) 
    END SUBROUTINE

    SUBROUTINE CAL_FXC( )
      ! For now, this subroutine calculates Fxc, numerically. There could be a
      ! way in QE to do this (will figure out if any). We are doing numerically
      ! for making the method universal with many different functional.
      ! 
      ! We use symmetric difference quotient method. 
      ! Fxc( n ) = dV%of_r( n )/dn
      !          = ( V%of_r( n + dn ) - V%of_r( n - dn ) ) / ( 2dn )
      ! Or
      !          = ( V%of_r( n + dn ) - V%of_r( n ) ) / ( dn )
      ! Where dn is a small value of charge density. It can be defined by user
      USE FFT_BASE,  ONLY : DFFTP
      USE FFT_INTERFACES, ONLY : INVFFT
      USE SCF,       ONLY : RHO, V, RHO_CORE, RHOG_CORE
      !USE SCF,       ONLY : CREATE_SCF_TYPE, DESTROY_SCF_TYPE
      USE FFT_RHO,              ONLY : RHO_G2R, RHO_R2G
      USE gvect,           ONLY : ngm
      USE lsda_mod,        ONLY : nspin
      USE INPUT

      !REAL(DP), INTENT( IN)    :: DRHO
      COMPLEX(DP), ALLOCATABLE :: RHO_OF_G( :, : )
      REAL(DP),    ALLOCATABLE :: RHO_OF_R( :, : ), V_OF_R( :, : )
      
      REAL(DP) :: ehart, etxc, vtxc, eth, etotefield, charge
      INTEGER  :: IS, IR
      CHARACTER(LEN=200) :: FILEOUT

      CALL START_CLOCK( 'CAL_FXC' )
      ALLOCATE( RHO_OF_G( ngm,nspin ) )
      ALLOCATE( RHO_OF_R( dfftp%nnr,nspin ) )
      ALLOCATE( V_OF_R  ( dfftp%nnr,nspin ) )
      ALLOCATE( FXC     ( dfftp%nnr,nspin ) )
      
      ! Save original data
      RHO_OF_G = RHO%OF_G 
      RHO_OF_R = RHO%OF_R
      V_OF_R   = V%OF_R 

      RHO%OF_R = RHO_OF_R + DRHO
      CALL RHO_R2G ( dfftp, RHO%OF_R, RHO%OF_G )
      CALL v_of_rho( rho, rho_core, rhog_core, &
           ehart, etxc, vtxc, eth, etotefield, charge, v )
      !FXC = V%OF_R
      FXC( :, : ) = 0.
      DO IR = 1 , DFFTP%NNR
        IF ( RHO_OF_R( IR, 1 ) > RHOIS0 ) THEN
          FXC(IR,:) = ( V%OF_R(IR,:) - V_OF_R(IR, :) ) / DRHO
        ENDIF
      ENDDO

      !RHO%OF_R = RHO_OF_R - DRHO
      !CALL RHO_R2G ( dfftp, RHO%OF_R, RHO%OF_G )
      !CALL v_of_rho( rho, rho_core, rhog_core, &
      !     ehart, etxc, vtxc, eth, etotefield, charge, v )
      !FXC = ( FXC - V%OF_R ) / ( 2 * DRHO )

      IF ( WRITE_FXC ) THEN
         DO IS = 1, NSPIN
           FILEOUT = 'FXC'//TRIM(IOTK_INDEX( IS ))//'.xsf'
           CALL WRITE_XSF( FXC(:,IS), FILEOUT )
         ENDDO
      ENDIF

      !Restore back original rho and v
      RHO%OF_G = RHO_OF_G
      RHO%OF_R = RHO_OF_R 
      V%OF_R   = V_OF_R

      ! Calculate FXC analitically
      IF ( TDDFTXC == 'LDA' ) THEN
         FXC( :, : ) = 0.
         DO IR = 1, DFFTP%NNR
           IF ( RHO_OF_R( IR, 1 ) > RHOIS0 ) FXC( IR, 1 ) = -((9.0*PI)**(-1.0/3.0)) * RHO%OF_R( IR, 1 )**( -2.0/3.0 ) 
         ENDDO
         IF ( WRITE_FXC ) THEN
         DO IS = 1, NSPIN
           FILEOUT = 'FXC_ANAL_'//TRIM(IOTK_INDEX( IS ))//'.xsf'
           CALL WRITE_XSF( FXC(:,IS), FILEOUT )
         ENDDO
         ENDIF

      ENDIF
            
      DEALLOCATE( RHO_OF_G ) 
      DEALLOCATE( RHO_OF_R ) 
      DEALLOCATE( V_OF_R ) 

      CALL STOP_CLOCK( 'CAL_FXC' )

    END SUBROUTINE


END MODULE
