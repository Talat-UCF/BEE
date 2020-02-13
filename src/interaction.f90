MODULE INTERACTION 

  USE KINDS, 	ONLY: DP
  USE MP,	 	ONLY: MP_DIVIDE_SEQ, RANK, NPROC, 

  IMPLICIT NONE
  SAVE

  INTERFACE CAL_INTERACTION
    MODULE PROCEDURE CAL_INTERACTION
  END INTERFACE


  CONTAINS

    SUBROUTINE CAL_INTERACTION( GGRID, CG, N, NP, NPP, FUNC, NV, NC, F_KQ )

      ! Calculate interaction
      INTEGER, INTENT(IN)            	:: GGRID(:,:,:)
      COMPLEX(DP), INTENT(IN)        		:: CG(:,:,:)

      INTEGER, INTENT(IN)            	:: NV, NC
      CHARACTER(len=20), INTENT(IN)  		:: FUNC
      COMPLEX(DP), INTENT(IN)        		:: N(:,:,:), NP(:,:,:), NPP(:,:,:)

      COMPLEX(DP), INTENT(OUT)       		:: F_KQ(:,:)

      ! Use IF to calculate each FUNC.
 
    END SUBROUTINE

END MODULE
