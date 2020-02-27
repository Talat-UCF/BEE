MODULE MP
  ! Everything about MPI should be here
  ! Try to use the same name for subroutine, but with MP prefix.
  ! In each subroutine, message can be written out in case of error

  USE KINDS, ONLY: DP
  USE MPI  

  IMPLICIT NONE
  SAVE

  PUBLIC :: RANK, NPROC, IONODE

  INTEGER :: RANK, NPROC, IERR, NAMELEN
  CHARACTER(LEN=MPI_MAX_PROCESSOR_NAME) :: NODENAME
  LOGICAL :: IONODE


  !INTERFACE INITIATE_MPI
  !  MODULE PROCEDURE INITIATE_MPI 
  !END INTERFACE

  CONTAINS

    SUBROUTINE MP_INIT( )
    ! Everything for initiating MPI
      INTEGER	:: I
	  
      CALL MPI_INIT( IERR )
      CALL MPI_COMM_SIZE( MPI_COMM_WORLD, NPROC, IERR )
      CALL MPI_COMM_RANK( MPI_COMM_WORLD, RANK, IERR )
      CALL MPI_GET_PROCESSOR_NAME( NODENAME, NAMELEN, IERR )
   
      IF ( RANK == 0 ) IONODE = .TRUE.

      IF (IONODE) THEN
        WRITE(*,*) "IO Node is on node, ", TRIM(NAME)
      END IF
	  
      DO I = 0, NPROC-1, 1
        IF ( I==RANK ) THEN
          WRITE(*,*) "MPI Task ", RANK+1, " of ", NPROC, "on node ", TRIM(NODENAME), "initialized."
        END IF
        CALL MP_BARRIER( )
      END DO

    END SUBROUTINE

    SUBROUTINE MP_BCAST_INT( VAR )
	
      ! Broadcast a single integer value
      INTEGER, INTENT(IN)	:: VAR, NUM
	  
      CALL MPI_BCAST( VAR, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, IERR )
	  
    END SUBROUTINE

    SUBROUTINE MP_BCAST_REAL8( VAR )
    
      ! Broadcast a single real8 value
      REAL(DP), INTENT(IN)	:: VAR
      
      CALL MPI_BCAST( VAR, 1, MPI_REAL8, 0, MPI_COMM_WORLD, IERR )
      
    END SUBROUTINE
	
    SUBROUTINE MP_BCAST_CHAR( VAR )
    
      ! Broadcast character value
      CHARACTER(len=*), INTENT(IN)	:: VAR
      
      CALL MPI_BCAST( VAR, LEN(VAR), MPI_CHARACTER, 0, MPI_COMM_WORLD, IERR )
      
    END SUBROUTINE

    SUBROUTINE MP_FINALIZE( )
      CALL MPI_FINALIZE( IERR )
    END SUBROUTINE

    SUBROUTINE MP_BARRIER( )
      CALL MPI_BARRIER( MPI_COMM_WORLD, IERR )
    END SUBROUTINE
	
    SUBROUTINE MP_DIVIDE_SEQ( N, LOOP_START, LOOP_END )
      
      ! Divide up integer loop variable amongst number of ranks
      ! in a sequential manner
      INTEGER, INTENT(IN)	:: N
      INTEGER, INTENT(OUT)	:: LOOP_START, LOOP_END
      INTEGER				:: SPLIT
      
      SPLIT = N/NPROC
      IF ( SPLIT*NPROC /= N ) THEN
        SPLIT = SPLIT + 1
      END IF
      LOOP_START = SPLIT * RANK + 1
      LOOP_END = LOOP_START + SPLIT - 1
      IF ( RANK==NPROC-1 ) THEN
        LOOP_END = N
      END IF
      
    END SUBROUTINE

    SUBROUTINE MP_FKQ_SUM( TASK_ARRAY, GLOBAL_ARRAY, NUM_ELEMENTS )
      
      COMPLEX(DP), INTENT(IN)     :: TASK_ARRAY(:,:) 
      COMPLEX(DP), INTENT(INOUT)  :: GLOBAL_ARRAY(:,:)
      INTEGER, INTENT(IN)         :: NUM_ELEMENTS
      
      CALL MPI_REDUCE( TASK_ARRAY, GLOBAL_ARRAY, NUM_ELEMENTS, MPI_COMPLEX16, MPI_SUM, 0, MPI_COMM_WORLD, IERR )
      
    END SUBROUTINE
END MODULE
