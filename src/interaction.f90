MODULE INTERACTION 

  USE KINDS, ONLY: DP_R, DP_I

  IMPLICIT NONE
  SAVE

  INTERFACE CAL_INTERACTION
    MODULE PROCEDURE CAL_INTERACTION
  END INTERFACE


  CONTAINS

    SUBROUTINE CAL_INTERACTION( GGRID, CG, N, NP, NPP, FUNC, NV, NC, F_KQ )

      ! Calculate interaction
      INTEGER(DP_I), INTENT(IN)            	:: GGRID(:,:,:)
      COMPLEX(DP_R), INTENT(IN)        		:: CG(:,:,:)

      INTEGER(DP_I), INTENT(IN)            	:: NV, NC
      CHARACTER(len=20), INTENT(IN)  		:: FUNC
      COMPLEX(DP_R), INTENT(IN)        		:: N(:,:,:), NP(:,:,:), NPP(:,:,:)

      COMPLEX(DP_R), INTENT(OUT)       		:: F_KQ(:,:)

      ! Use IF to calculate each FUNC.
 
    END SUBROUTINE

END MODULE
