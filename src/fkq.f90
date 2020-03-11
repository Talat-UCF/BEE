MODULE FKQ

  USE KINDS, ONLY: DP
  USE io_global, ONLY : stdout, ionode, ionode_id
  USE io_files,  ONLY : psfile, pseudo_dir, prefix, tmp_dir, xmlfile, iunpun
  USE IOTK_MODULE

  IMPLICIT NONE
  SAVE

  INTERFACE FKQ_LOCAL
    MODULE PROCEDURE FKQ_LOCAL
  END INTERFACE

  CONTAINS

    SUBROUTINE FKQ_LOCAL( ) 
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
      !USE IOTK_MODULE
      !USE MP_GLOBAL, ONLY : MP_STARTUP
      !USE MP_POOLS,  ONLY : KUNIT
      USE MP_WORLD,  ONLY: WORLD_COMM
      USE MP,        ONLY: MP_BCAST, MP_RANK, MP_SUM, MP_BARRIER
      USE MP_POOLS, ONLY : INTER_POOL_COMM
      USE MP_BANDS, ONLY : NBGRP, INTER_BGRP_COMM
      USE SCATTER_MOD,      ONLY : GATHER_GRID

      USE KLIST,          ONLY : XK, NKSTOT, NGK, NKS, IGK_K, WK, NELEC
      USE START_K,        ONLY : NK1, NK2, NK3, K1, K2, K3
      USE IONS_BASE,      ONLY : ATM, NAT, ITYP, TAU, NSP
      USE CELL_BASE,      ONLY : AT, BG, ALAT, OMEGA, TPIBA, TPIBA2
      USE WAVEFUNCTIONS,  ONLY : EVC, PSIC
      USE WVFCT, ONLY : NBND, WG, ET, NPW
      USE LSDA_MOD,  ONLY: NSPIN, ISK, LSDA
      USE IO_FILES, ONLY : NWORDWFC, IUNWFC
      USE QE_INTERFACE,  ONLY : CAL_PSIC, VBM, CBM, FXC, WRITE_XSF 
      USE INPUT

      !INTEGER, INTENT(IN)            :: NVB, NCB 
      ! NVB: number of valence bands included
      ! NCB: number of conduction bands included

      INTEGER, EXTERNAL :: GLOBAL_KPOINT_INDEX
      INTEGER :: IK, IB, IS, IG, IR, IKS, IKE, IK1, IK2, IS1, IS2, IVB, ICB, IVBS(2), IVBE(2), ICBS(2), ICBE(2)
      COMPLEX(DP), ALLOCATABLE :: FKQ(:,:,:,:), PSIC_K1V( : ), PSIC_K1C( : ), PSIC_K2V( : ), PSIC_K2C( : ), VBWFN_R( :, :, : ), CBWFN_R( :, :, : )
      COMPLEX(DP) :: FKQ_
      ! FKQ: k1, k2, vb, cb. This would allow multibands calculation. Also for
      ! spin polarized case, 1/2 k-point is spin up the others are spin donw
      CHARACTER( len=200) :: FILEOUT

      CALL START_CLOCK( 'FKQ' )

      !fileout = 'FXC2.xsf'
      !CALL WRITE_XSF( FXC(:,1), fileout )

  
      IF (IONODE) THEN
        WRITE( STDOUT, '(/5X,"CALCULATING FKQ" )' )
        WRITE( STDOUT, '(10X,"NUMBER OF VALENCE    BAND :",I5)' ) NVB 
        WRITE( STDOUT, '(10X,"NUMBER OF CONDUCTION BAND :",I5)' ) NCB
      ENDIF

      ! Index for band start from 1 to NVB and 1 to NCB to avoild probelm when
      ALLOCATE( FKQ( NKSTOT, NKSTOT, NVB, NCB ) )

      ! index for start and end kpoints
      IKS = global_kpoint_index (NKSTOT, 1)
      IKE = IKS + NKS - 1

      DO IS = 1, NSPIN
        IVBS( IS ) = VBM( IS ) - NVB + 1
        IVBE( IS ) = VBM( IS )
        ICBS( IS ) = CBM( IS )
        ICBE( IS ) = CBM( IS ) + NCB - 1
      ENDDO
      IF (IONODE) WRITE( STDOUT, * ) IVBS, IVBE, ICBS, ICBE
      ! Calculate realspace wfc needed. For all kpoints, and ib = VBM - NVB + 1
      ! to VBM, and CBM to CBM + NCB - 1
      ! Index for band start from 1 to NVB and 1 to NCB to avoild probelm when
      ! VBM is not the same for spin = 1 or 2
      IF (IONODE) WRITE(STDOUT, '(/10X,"CALCULATE REALSPACE WFN NEED")' )
      ALLOCATE( VBWFN_R( NKSTOT, NVB, DFFTP%NNR ) )
      ALLOCATE( CBWFN_R( NKSTOT, NCB, DFFTP%NNR ) )
      DO IK = IKS, IKE
        IS = ISK( IK )
        DO IB = IVBS( IS ), IVBE( IS )
          CALL CAL_PSIC( IK, IB )    
          VBWFN_R( IK, IB - ( VBM( IS ) - NVB ), : ) = PSIC( : ) / SQRT( OMEGA )
        ENDDO

        DO IB = ICBS( IS ), ICBE( IS )
          CALL CAL_PSIC( IK, IB )
          CBWFN_R( IK, IB - CBM( IS ) + 1, : ) = PSIC( : ) / SQRT( OMEGA )
        ENDDO
      ENDDO
      IF (IONODE) WRITE(STDOUT, '(10X,"CALCULATE REALSPACE WFN NEED: DONE")' )
      ! Check psic( 1, 9 )
     !CALL CAL_PSIC( 1, 9 )
     !IF ( IONODE ) THEN
     !  WRITE( STDOUT, * )"PSIC( 1, 9 ) IN FKQ"
     !  DO IR = 1, 5 !DFFTP%NNR
     !    WRITE(STDOUT, *), IR, PSIC( IR )
     !  ENDDO
     !ENDIF
     
      
      ALLOCATE( PSIC_K1V( DFFTP%NNR ) )
      ALLOCATE( PSIC_K1C( DFFTP%NNR ) )
      ALLOCATE( PSIC_K2V( DFFTP%NNR ) )
      ALLOCATE( PSIC_K2C( DFFTP%NNR ) )

      IF (IONODE) WRITE(STDOUT, '(/10X, "PROGRESS FKQ")' ) 
      IF (IONODE) WRITE(STDOUT, '(10X, 6A4)' ) 'K1', 'K2', 'VB', 'iVB', 'CB', 'iCB'
    
      DO IK1 = IKS, IKE
        IS1 = ISK ( IK1 )
        DO IK2 = IKS, IKE
          !IF (IONODE) WRITE(STDOUT, '(5X,"CALCULATING ", I4, I4)' ) IK1, IK2
          IS2 = ISK( IK2 )
          IF ( IS1 == IS2 ) THEN
            DO IVB = IVBS( IS1 ), IVBE( IS1 ) !VBM( IS1 ) - NVB + 1, VBM( IS1 )
              DO ICB = ICBS( IS2 ), ICBE( IS2 ) !CBM( IS2 ), CBM( IS2 ) + NVB - 1

                IF (IONODE) WRITE(STDOUT, '(10X, 6I4)' ) IK1, IK2, IVB, IVB - ( VBM( IS1 ) - NVB ), ICB, ICB - CBM( IS2 ) + 1 

                !CALL CAL_PSIC( IK1, IVB )
                !PSIC_K1V = PSIC
                PSIC_K1V( : ) = VBWFN_R( IK1, IVB - ( VBM( IS1 ) - NVB ), : ) 
                !WRITE( STDOUT, * )"PSIC( IK1, IVB ) IN LOOP FKQ"
                !IF (IONODE) THEN
                !  WRITE( STDOUT, *) 'PSIC( IK1, IVB) ', IK1, IVB
                !  DO IR = 1, 5 !DFFTP%NNR
                !   WRITE(STDOUT, *), IR, PSIC_K1V( IR )
                !  ENDDO
                !ENDIF
                !CALL CAL_PSIC( IK1, ICB )
                !PSIC_K1C = PSIC
                PSIC_K1C( : ) = CBWFN_R( IK1, ICB - CBM( IS1 ) + 1, : ) 
                
                !IF (IONODE) THEN
                !  WRITE( STDOUT, *) 'PSIC( IK1, ICB) ', IK1, ICB
                !  DO IR = 1, 5 !DFFTP%NNR
                !   WRITE(STDOUT, *), IR, PSIC_K1C( IR )
                !  ENDDO
                !ENDIF

                !CALL CAL_PSIC( IK2, IVB )
                !PSIC_K2V = PSIC
                PSIC_K2V( : ) = VBWFN_R( IK2, IVB - ( VBM( IS2 ) - NVB ), : )


                !CALL CAL_PSIC( IK2, ICB )
                !PSIC_K2C = PSIC
                PSIC_K2C( : ) = CBWFN_R( IK2, ICB - CBM( IS2 ) + 1, : )       

                !IF (IONODE) WRITE(STDOUT, * ) 'IR', 'PSIC_K1V', 'PSIC_K2V', 'PSIC_K1C', 'PSIC_K2C', 'V%OF_R'
 
                !IF (IONODE) THEN
                !DO IR = 1, DFFTP%NNR
                !   WRITE( STDOUT, * )IR, PSIC_K1V( IR ), PSIC_K2V( IR ), PSIC_K1C( IR ), PSIC_K2C( IR ), FXC(IR, IS1)
                !ENDDO
                !ENDIF
                FKQ_ =  (0._DP,0._DP)
                !IF (IONODE) WRITE(STDOUT, '(5X, 6I4)' ) IK1, IK2, IVB, IVB - ( VBM( IS1 ) - NVB ), ICB, ICB - CBM( IS2 ) + 1 
                DO IR = 1, DFFTP%NNR
                  FKQ_ = FKQ_ + CONJG( PSIC_K1C(IR) ) * PSIC_K1V(IR) * FXC(IR, IS1) * PSIC_K2C( IR ) * CONJG( PSIC_K2V(IR) )
                ENDDO
                FKQ( IK1, IK2, IVB - ( VBM( IS1 ) - NVB ), ICB - CBM( IS2 ) + 1 ) = FKQ_
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDDO
      IF (IONODE) WRITE( STDOUT, '(10X,"DEALLOCATE REAL SPACE WFNs")' )
      DEALLOCATE( PSIC_K1V )
      DEALLOCATE( PSIC_K1C )
      DEALLOCATE( PSIC_K2V )
      DEALLOCATE( PSIC_K2C )
      DEALLOCATE( VBWFN_R )
      DEALLOCATE( CBWFN_R )

      FKQ = FKQ * OMEGA / ( DFFTP%NR1X * DFFTP%NR2X * DFFTP%NR3X )

      IF (IONODE) WRITE( STDOUT, '(10X,"MPI_SUM FKQ")' )
      CALL MP_SUM( FKQ, WORLD_COMM )
      IF (IONODE) WRITE(STDOUT, '(5X,"FKQ DONE")' ) 
      !IF (IONODE) WRITE(STDOUT, '(/5X,"FKQ:")' ) 
      !IF (IONODE) WRITE(STDOUT, * ) FKQ
      IF ( WRITE_FKQ ) THEN
        IF (IONODE) WRITE(STDOUT, '(5X,"WRITING FKQ TO FKQ_REAL/IMAG.VB.CB.DAT FILES")' ) 
        DO IVB = IVBS( IS1 ), IVBE( IS1 ) !VBM( IS1 ) - NVB + 1, VBM( IS1 )
        DO ICB = ICBS( IS2 ), ICBE( IS2 ) !CBM( IS2 ), CBM( IDO IS = 1, NSPIN
          FILEOUT = 'FKQ_REAL'//TRIM( IOTK_INDEX( IVB ) )//TRIM( IOTK_INDEX( ICB ) )//'.DAT'
          IF (IONODE) THEN
            OPEN( 1001, FILE = FILEOUT, STATUS = "UNKNOWN" )
            WRITE( 1001, * ) ( REAL( FKQ( IR, IS, IVB - ( VBM( IS1 ) - NVB ), ICB - CBM( IS2 ) + 1 ) ), IR = 1, NKSTOT * NKSTOT ) 
            CLOSE( 1001 )
          ENDIF
          FILEOUT = 'FKQ_IMAG'//TRIM( IOTK_INDEX( IVB  ) )//TRIM( IOTK_INDEX( ICB ) )//'.DAT'
          IF (IONODE) THEN
            OPEN( 1001, FILE = FILEOUT, STATUS = "UNKNOWN" )
            WRITE( 1001, * ) ( AIMAG( FKQ( IR, IS, IVB - ( VBM( IS1 ) - NVB ), ICB - CBM( IS2 ) + 1 ) ), IR = 1, NKSTOT * NKSTOT )
            CLOSE( 1001 )
          ENDIF
        ENDDO
        ENDDO
      ENDIF

      CALL STOP_CLOCK( 'FKQ' )

    END SUBROUTINE

END MODULE
