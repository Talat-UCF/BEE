MODULE EXCITON 

  USE KINDS, ONLY: DP

  IMPLICIT NONE
  SAVE

  INTERFACE CAL_BINDINGENERGY
    MODULE PROCEDURE CAL_BINDINGENERGY
  END INTERFACE


  CONTAINS

    SUBROUTINE CAL_BINDINGENERGY( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, &
                      NG, GGRID, CG, NX, NY, NZ, N, NP, NPP, F_KQ, FUNC, NV, NC, EIGENS  )
      ! Calculate interaction
      INTEGER, INTENT(IN)            :: ISPIN, NKPTS, NBANDS, NG
      INTEGER, INTENT(IN)            :: GGRID(:,:)
      REAL(DP), INTENT(IN)           :: KPTS(:,:), EBANDS(:,:), OCC(:,:), A(:,:), B(:,:)
      COMPLEX(DP), INTENT(IN)        :: CG(:,:,:)

      INTEGER, INTENT(IN)            :: NX, NY, NZ, NV, NC
      COMPLEX(DP), INTENT(IN)        :: F_KQ(:,:)
      CHARACTER(len=20)              :: FUNC
      COMPLEX(DP), INTENT(IN)        :: N(:,:,:), NP(:,:,:), NPP(:,:,:)
      COMPLEX(DP), INTENT(OUT)       :: EIGENS(:)

      ! Use IF to calculate each FUNC.
 
    END SUBROUTINE

END MODULE
