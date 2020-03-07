MODULE INTERACTION 

  USE KINDS,      ONLY: DP
  USE MP,		      ONLY: MP_DIVIDE_SEQ, MP_FKQ_SUM, RANK, NPROC, IONODE, MP_BCAST_1DARRAY_COMPLEX16
  USE CONSTANTS,  ONLY: PI, N_MIN, II

  IMPLICIT NONE
  SAVE
  
  INTERFACE CAL_INTERACTION
    MODULE PROCEDURE CAL_INTERACTION
  END INTERFACE


  CONTAINS

  SUBROUTINE CAL_INTERACTION( GGRID, CG, PSI_C, PSI_C_CONJG, PSI_V, PSI_V_CONJG, N, NP, NPP, FUNC, NV, NC, &
    & NX, NY, NZ, VOLUME, NKPTS, F_KQ )
    
    ! Calculate interaction
    INTEGER, INTENT(IN)                   :: GGRID(:,:,:)
    COMPLEX(DP), INTENT(IN)               :: CG(:,:,:), PSI_C(:), PSI_C_CONJG(:), PSI_V(:), PSI_V_CONJG(:)

    INTEGER, INTENT(IN)                   :: NV, NC, NKPTS, NX, NY, NZ
    REAL(DP), INTENT(IN)                  :: VOLUME
    CHARACTER(len=20), INTENT(IN)         :: FUNC
    REAL(DP), INTENT(IN)                  :: N(:), NP(:), NPP(:)
    COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: F_KQ(:,:)
	  
	  ! Dummy
	  INTEGER						        :: KI, KJ, PART_INDEXI, PART_INDEXJ, INDEXI, INDEXJ
	  INTEGER						        :: NLOOPSIZE, NSTART, NEND, NI
    INTEGER                   :: NUM_ELEMENTS
    REAL(DP)                  :: FXC
	  REAL(DP)				          :: NVAL, NPVAL, NPPVAL
	  COMPLEX(DP), ALLOCATABLE  :: F_KQ_TASK(:,:)
    
    IF (IONODE) THEN
      WRITE(*,*) "Calculating Interactions..."
      F_KQ = (0.0_DP,0.0_DP)
    END IF
    
    ALLOCATE( F_KQ_TASK(NKPTS,NKPTS) )
    ALLOCATE( F_KQ(NKPTS,NKPTS) )

    NUM_ELEMENTS = NKPTS*NKPTS
	  F_KQ_TASK = (0.0_DP,0.0_DP)
    NLOOPSIZE = NX*NY*NZ
	   
	  ! Parallelize n loop
	  CALL MP_DIVIDE_SEQ( NLOOPSIZE, NSTART, NEND )
    
	  ! F_KQ LDA Routine
	  IF (FUNC == "LDA") THEN
	  
      DO KI = 1, NKPTS, 1
        PART_INDEXI = ((KI-1)*NLOOPSIZE)
        DO KJ = 1, NKPTS, 1
          PART_INDEXJ = ((KJ-1)*NLOOPSIZE)
          DO NI = NSTART, NEND, 1
            INDEXI = PART_INDEXI + NI
            INDEXJ = PART_INDEXJ + NI
            NVAL = N(NI)
            CALL CAL_LDA( NVAL, N_MIN, FXC )
            F_KQ_TASK(KI,KJ) = F_KQ_TASK(KI,KJ) + &
              & PSI_C_CONJG(INDEXI) * PSI_V(INDEXI) * FXC * PSI_C(INDEXJ) * PSI_V_CONJG(INDEXJ)
          END DO
        END DO
      END DO
      
      F_KQ_TASK = F_KQ_TASK * (VOLUME/(NX*NY*NZ))

    END IF
    
    CALL MP_FKQ_SUM( F_KQ_TASK, F_KQ, NUM_ELEMENTS )
    
    IF (IONODE) THEN
      WRITE(*,*) "Calculations complete!"
      WRITE(*,*)
    END IF
    
  END SUBROUTINE

	SUBROUTINE CAL_LDA( N, N_MIN, LDA )
	  
	  ! Calculate LDA Factor
	  IMPLICIT NONE

    REAL(DP), INTENT(IN)	:: N, N_MIN
	  REAL(DP), INTENT(OUT)	:: LDA
	  
	  LDA = 0.0_DP                                                    
    IF ( N > N_MIN ) THEN
      LDA = -((9.0_DP*PI)**(-1.0_DP/3.0_DP))*(N**(-2.0_DP/3.0_DP))
    END IF

	END SUBROUTINE

END MODULE
