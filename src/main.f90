PROGRAM bee
! Here we list all used module
  USE KINDS,        ONLY: DP
  USE MP,           ONLY: INITIATE_MPI
  USE INFO,         ONLY: BEE_INFO
  USE INPUT,        ONLY: READ_INPUT
  USE IO,           ONLY: READ_INFO, READ_WFC
  USE DENSITY,      ONLY: CAL_DENSITIES 
  USE INTERACTION,  ONLY: CAL_INTERACTION
  USE EXCITON,      ONLY: CAL_BINDINGENERGY

  IMPLICIT NONE
  SAVE

  INTEGER                  :: ISPIN, NKPTS, NBANDS, NG
  INTEGER,     ALLOCATABLE :: GGRID(:,:)
  REAL(DP),    ALLOCATABLE :: KPTS(:,:), EBANDS(:,:), OCC(:,:), A(:,:), B(:,:), EIGENS(:)
  COMPLEX(DP), ALLOCATABLE :: CG(:,:,:), F_KQ(:,:)
  
  INTEGER                  :: NX, NY, NZ, NV, NC
  CHARACTER(len=20)        :: FUNC

  COMPLEX(DP), ALLOCATABLE :: N(:,:,:), NP(:,:,:), NPP(:,:,:)

  
  CALL BEE_INFO( )

  CALL INITIATE_MPI( )

  CALL READ_INPUT( NX, NY, NZ, NV, NC, FUNC )
  
  ALLOCATE( A(3,3) )
  ALLOCATE( B(3,3) )

  CALL READ_INFO( ISPIN, NKPTS, KPTS, NBANDS, A, B, NG )

  ALLOCATE( KPTS  ( NKPTS, 4          ) )
  ALLOCATE( EBANDS( NKPTS, NBANDS     ) )
  ALLOCATE( OCC   ( NKPTS, NBANDS     ) )
  ALLOCATE( GGRID ( NG, 3             ) )
  ALLOCATE( CG    ( NKPTS, NBANDS, NG ) )

  CALL READ_WFC( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, NG, GGRID, CG )

  ALLOCATE( N( NX, NY, NZ ) )
  ALLOCATE( NP( NX, NY, NZ ) )
  ALLOCATE( NPP( NX, NY, NZ ) )
  CALL CAL_DENSITIES( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, NG, GGRID, CG, NX, NY, NZ, N, NP, NPP )
  ! Allocate memory for nessary for F_KQ
  ALLOCATE( F_KQ  ( NKPTS, NKPTS ) )
  ! Here we calculate F_KQ for one functional, which is determined by input
  CALL CAL_INTERACTION( GGRID, CG, N, NP, NPP, FUNC, NV, NC, F_KQ )  !Figure correct arg later
  !
  ALLOCATE( EIGENS( NBANDS + 10 ) )
  CALL CAL_BINDINGENERGY( F_KQ, EIGENS  )

! 
END PROGRAM
