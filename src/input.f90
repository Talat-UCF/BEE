MODULE INPUT

  USE KINDS, ONLY: DP
  USE MATHLIB, ONLY: CROSS_PRODUCT
  USE CONSTANTS, ONLY: PI

  IMPLICIT NONE
  SAVE

  INTERFACE LOAD_DEFAULT
    MODULE PROCEDURE DEFAULT_VALUES
  END INTERFACE

  PUBLIC  :: LOAD_WF_AND_D_FILE
  
  CONTAINS

    SUBROUTINE DEFAULT_VALUES( NX, NY, NZ, NV, NC, TDDFTXC, WFC_PATH, QE, OUTDIR, PREFIX )
    ! This subroutine set default value   
    ! NX, NY, NZ: number of grid points
    ! NV, NC: number of valence and conduction bands  
    ! FUNC: Kernel: PBE, LDA...

      INTEGER, INTENT(OUT)            :: NX, NY, NZ, NV, NC
      CHARACTER(len=250), INTENT(OUT)  :: TDDFTXC
      CHARACTER(len=250), INTENT(OUT) :: WFC_PATH, OUTDIR, PREFIX
      LOGICAL                         :: QE
      INTEGER :: IOS   

      INTEGER   :: IOS
      
      ALLOCATE( A(3,3) )
      ALLOCATE( B(3,3) )
      
      A(:,1) = (/6.0103_DP, 0.0_DP, 0.0_DP/)
      A(:,2) = (/-3.00515_DP, 5.205072484365981_DP, 0.0_DP/)
      A(:,3) = (/0.0_DP, 0.0_DP, 34.358456938800003_DP/)
          
      ! Note: We could also use det(A) = det(A^T)
      VOLUME = DOT_PRODUCT( A(:,1), CROSS_PRODUCT( A(:,2), A(:,3) ) )
      
      B(:,1) = (2.0_DP*PI/VOLUME) * CROSS_PRODUCT( A(:,2), A(:,3) )
      B(:,2) = (2.0_DP*PI/VOLUME) * CROSS_PRODUCT( A(:,3), A(:,1) )
      B(:,3) = (2.0_DP*PI/VOLUME) * CROSS_PRODUCT( A(:,1), A(:,2) )    
      
      NKPTS = 217
      NBANDS = 21
      NX = 10
      NY = 10
      NZ = 50
      TDDFTXC = 'LDA'
      NV = 1
      NC = 1
      WFC_PATH='./tmp/pwscf.qe2bee'
      QE  = .True.
      OUTDIR = './'
      PREFIX = 'pwscf'
    END SUBROUTINE
	
    SUBROUTINE LOAD_WF_AND_D_FILE( NKPTS, NBANDS, NX, NY, NZ, NC, NV, PSI_C, PSI_C_CONJG, PSI_V, PSI_V_CONJG, N, NP, NPP )
    ! This subroutine loads a wavefunction file and density file 
    ! for debugging.
    ! We will depreciate this once we've come up with a better method.
    
      IMPLICIT NONE
      
      INTEGER, INTENT(IN)                   :: NKPTS, NBANDS, NC, NV
      INTEGER, INTENT(IN)                   :: NX, NY, NZ
      COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: PSI_C(:), PSI_C_CONJG(:), PSI_V(:), PSI_V_CONJG(:)
      REAL(DP), ALLOCATABLE, INTENT(OUT)    :: N(:), NP(:), NPP(:)
      
      COMPLEX(DP), ALLOCATABLE              :: PSI(:,:,:,:,:)
      CHARACTER(:), ALLOCATABLE             :: WF_PATH, D_PATH
	    INTEGER							                  :: I, J, I1, I2, I3
      INTEGER                               :: ARG1LEN, ARG2LEN, ARGSTAT
      
      WRITE(*,*) "Beginning read of input file(s)..."
      
      ! Get arguments
      CALL GET_COMMAND_ARGUMENT( NUMBER=1, LENGTH=ARG1LEN )
      ALLOCATE( CHARACTER(ARG1LEN) :: WF_PATH )
      CALL GET_COMMAND_ARGUMENT( NUMBER=1, VALUE=WF_PATH, STATUS=ARGSTAT )
      
      CALL GET_COMMAND_ARGUMENT( NUMBER=2, LENGTH=ARG2LEN )
      ALLOCATE( CHARACTER(ARG2LEN) :: D_PATH )
      CALL GET_COMMAND_ARGUMENT( NUMBER=2, VALUE=D_PATH, STATUS=ARGSTAT )
      
      ! Allocate psi and density arrays
      ALLOCATE( PSI(NKPTS,NC,NX,NY,NZ) )
      ALLOCATE( PSI_C(NKPTS*NX*NY*NZ) )
      ALLOCATE( PSI_C_CONJG(NKPTS*NX*NY*NZ) )
      ALLOCATE( PSI_V(NKPTS*NX*NY*NZ) )
      ALLOCATE( PSI_V_CONJG(NKPTS*NX*NY*NZ) )
      ALLOCATE( N(NX*NY*NZ) )
      ALLOCATE( NP(NX*NY*NZ) )
      ALLOCATE( NPP(NX*NY*NZ) )
      
      ! Read wave function array
      OPEN(UNIT=200,FILE=WF_PATH,STATUS="old",ACTION="read")
      DO I = 1, NKPTS, 1
        DO J = 1, NC, 1
          DO I1 = 1, NX, 1
            DO I2 = 1, NY, 1
              DO I3 = 1, NZ, 1
                READ(200,*) PSI(I,J,I1,I2,I3)
              END DO
            END DO
          END DO
        END DO
      END DO
      CLOSE(UNIT=200)
      
      ! Read density arrays
      ! Note: The density file is in the format N(X,Y,Z) so the first YZ entries start with X=1, etc.
      OPEN(UNIT=200,FILE=D_PATH,STATUS="old",ACTION="read")
      DO I = 1, NX*NY*NZ, 1
        READ(200,*) N(I), NP(I), NPP(I)
      END DO
      CLOSE(UNIT=200)
      
      ! Now copy over 1d arrays we need from psi. Note: we avoid RESHAPE and other
      ! easy array assignments due to the possibility of a temp copy created by
      ! the compiler. Instead, we explicity copy over elements.
      J = 1
      DO I = 1, NKPTS, 1
        DO I1 = 1, NX, 1
          DO I2 = 1, NY, 1
            DO I3 = 1, NZ, 1
              PSI_C(J) = PSI(I,NC,I1,I2,I3)
              PSI_V(J) = PSI(I,NV,I1,I2,I3)
              J = J + 1
            END DO
          END DO
        END DO
      END DO
      PSI_C_CONJG = CONJG(PSI_C)
      PSI_V_CONJG = CONJG(PSI_V)
          
      ! Deallocate dummy arrays
      DEALLOCATE(PSI, WF_PATH, D_PATH)
      
      WRITE(*,*) "Read complete!"
      WRITE(*,*)
      
    END SUBROUTINE
	
END MODULE
