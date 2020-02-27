PROGRAM bee
! Here we list all used module
  USE KINDS,        ONLY: DP
  USE MPI
  USE MP,           ONLY: MP_INIT, MP_BCAST_INT, MP_FINALIZE, IONODE, RANK
  USE INFO,         ONLY: BEE_INFO
  USE INPUT,        ONLY: LOAD_DEFAULT
  USE IO,           ONLY: READ_INFO, READ_WFC, STDIN, STDOUT
  USE DENSITY,      ONLY: CAL_DENSITIES 
  USE INTERACTION,  ONLY: CAL_INTERACTION
  USE EXCITON,      ONLY: CAL_BINDINGENERGY

  IMPLICIT NONE
  SAVE

  INTEGER                  	:: ISPIN, NKPTS, NBANDS, NG
  INTEGER,     ALLOCATABLE 	:: GGRID(:,:,:), NGK(:)
  REAL(DP),    ALLOCATABLE 	:: KPTS(:,:), EBANDS(:,:), OCC(:,:), A(:,:), B(:,:), EIGENS(:)
  COMPLEX(DP), ALLOCATABLE 	:: CG(:,:,:), F_KQ(:,:)
  
  INTEGER                  	:: NX, NY, NZ, NV, NC
  CHARACTER(len=20)        	:: FUNC

  COMPLEX(DP), ALLOCATABLE 	:: N(:,:,:), NP(:,:,:), NPP(:,:,:)

  CHARACTER(len=250)       	:: WFC_PATH 

  !local
  INTEGER                  	:: IK, IB, IG
 
  INTEGER                  	:: IERR 

  NAMELIST / inputbee / NX, NY, NZ, FUNC, NV, NC, WFC_PATH


  CALL MP_INIT( )

  CALL BEE_INFO( )

  ! Input
  CALL LOAD_DEFAULT( NX, NY, NZ, NV, NC, FUNC, WFC_PATH )
  IF (IONODE) THEN
    CALL INPUT_FROM_FILE( )
    READ(STDIN,inputbee)
  ENDIF
  
  !WRITE( *,*) RANK, NX, NY, NZ, NV, NC, FUNC, WFC_PATH  
  ! Send NX, NY, NZ, NV, NC, FUNC, WFC_PATH to als nodes
  CALL MP_BCAST_INT( NX ) 
  CALL MP_BCAST_INT( NY ) 
  CALL MP_BCAST_INT( NZ ) 
  CALL MP_BCAST_INT( NV ) 
  CALL MP_BCAST_INT( NC )   
  CALL MP_BCAST_CHAR( FUNC )
  CALL MP_BCAST_CHAR( WFC_PATH ) 
  !

  ALLOCATE( A(3,3) )
  ALLOCATE( B(3,3) )

  CALL READ_INFO( WFC_PATH, ISPIN, NKPTS, NBANDS, A, B, NG )
  CALL MP_BCAST_INT( NKPTS )
  !
  ALLOCATE( KPTS  ( 4, NKPTS          ) )
  ALLOCATE( EBANDS( NKPTS, NBANDS     ) )
  ALLOCATE( OCC   ( NKPTS, NBANDS     ) )
  ALLOCATE( NGK   ( NKPTS             ) )
  ALLOCATE( GGRID ( NKPTS,      3, NG ) )
  ALLOCATE( CG    ( NKPTS, NBANDS, NG ) )
  CG = (0.0_DP,0.0_DP)

  CALL READ_WFC( WFC_PATH, ISPIN, NKPTS, NBANDS, NG, KPTS, EBANDS, OCC, A, B, GGRID, CG, NGK )
  
  IK = 5
  IB = 3
  DO IG = 1, 3 !NG !K(IK)
    WRITE(*,*) RANK, CG(IK, IB, IG )
    !WRITE(*,"(3I5)")GGRID(IK, 1, IG) , GGRID(IK, 2, IG), GGRID(IK, 3, IG)
  ENDDO

  ALLOCATE( N( NX, NY, NZ ) )
  ALLOCATE( NP( NX, NY, NZ ) )
  ALLOCATE( NPP( NX, NY, NZ ) )
  CALL CAL_DENSITIES( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, NG, GGRID, CG, NX, NY, NZ, N, NP, NPP )
  ! Allocate memory for nessary for F_KQ
  ALLOCATE( F_KQ  ( NKPTS, NKPTS ) )
  ! Here we calculate F_KQ for one functional, which is determined by input
  CALL CAL_INTERACTION( GGRID, CG, N, NP, NPP, FUNC, NV, NC, F_KQ )
  !
  ALLOCATE( EIGENS( NBANDS + 10 ) )
  CALL CAL_BINDINGENERGY( F_KQ, EIGENS  )

  CALL MP_FINALIZE( )

! 
END PROGRAM
