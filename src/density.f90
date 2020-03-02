MODULE DENSITY 

  USE KINDS, ONLY: DP
  USE CONSTANTS, ONLY: PI, RYTOEV, BOHR_RADIUS_ANGS
  USE SCF, ONLY: RHO 
  USE FFT_BASE,   ONLY : DFFTP
  USE fft_interfaces, ONLY : FWFFT, INVFFT
  USE fft_types,  ONLY : FFT_TYPE_ALLOCATE
  USE mp_bands,   ONLY : intra_bgrp_comm, nyfft

  IMPLICIT NONE
  SAVE

  INTERFACE CAL_DENSITIES
    MODULE PROCEDURE CAL_DENSITIES
  END INTERFACE


  CONTAINS

    SUBROUTINE CAL_DENSITIES( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, ALAT, NG, NGK, GGRID, CG, NR, N, NP, NPP, ECUTRHO )
      ! Calculate charge density N, its prime and double prime NP NPP
      INTEGER, INTENT(IN)            :: ISPIN, NKPTS, NBANDS, NG
      INTEGER, INTENT(IN)            :: GGRID(:,:,:), NGK(:)
      REAL(DP), INTENT(IN)           :: KPTS(:,:), EBANDS(:,:), OCC(:,:), A(3,3), B(3,3), ALAT, ECUTRHO
      COMPLEX(DP), INTENT(IN)        :: CG(:,:,:)

      INTEGER, INTENT(IN)            :: NR(3)
      COMPLEX(DP), INTENT(OUT)       :: N(:,:,:), NP(:,:,:), NPP(:,:,:)
      !Local 
      INTEGER                        :: IK, IB
      REAL(DP)                       :: AT(3,3), BG(3,3), TPIBA, TPIBA2, OMEGA, GCUTM

      AT(:,:) = A(:,:) / ALAT
      TPIBA   = 2 * PI / ALAT
      TPIBA2  = TPIBA * TPIBA
      BG(:,:) = B(:,:)/TPIBA
      OMEGA   = ( AT(1,1) * ( AT(2,2)*AT(3,3)-AT(3,2)*AT(2,3) ) - &
                  AT(2,1) * ( AT(1,2)*AT(3,3)-AT(3,2)*AT(1,3) ) + &
                  AT(3,1) * ( AT(1,2)*AT(2,3)-AT(2,2)*AT(1,3) ) ) * ALAT ** 3
      GCUTM   = ECUTRHO / TPIBA2 
      CALL fft_type_allocate ( dfftp, at, bg, gcutm, intra_bgrp_comm, nyfft=nyfft ) 
      CALL invfft( 'Rho', CG( IK, IB, 1:NGK(IK) ), dfftp )
      WRITE( *, * )rho%of_r

    END SUBROUTINE

END MODULE
