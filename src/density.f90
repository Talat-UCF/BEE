MODULE DENSITY 

  USE KINDS, ONLY: DP

  IMPLICIT NONE
  SAVE

  INTERFACE CAL_DENSITIES
    MODULE PROCEDURE CAL_DENSITIES
  END INTERFACE


  CONTAINS

    SUBROUTINE CAL_DENSITIES( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, NG, GGRID, CG, NX, NY, NZ, N, NP, NPP )
      ! Calculate charge density N, its prime and double prime NP NPP
      INTEGER, INTENT(IN)            :: ISPIN, NKPTS, NBANDS, NG
      INTEGER, INTENT(IN)            :: GGRID(:,:,:)
      REAL(DP), INTENT(IN)           :: KPTS(:,:), EBANDS(:,:), OCC(:,:), A(:,:), B(:,:)
      COMPLEX(DP), INTENT(IN)        :: CG(:,:,:)

      INTEGER, INTENT(IN)            :: NX, NY, NZ
      COMPLEX(DP), INTENT(OUT)       :: N(:,:,:), NP(:,:,:), NPP(:,:,:)

    END SUBROUTINE

END MODULE
