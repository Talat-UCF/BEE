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
  INTEGER,     ALLOCATABLE :: GGRID(:,:,:), NGK(:)
  REAL(DP),    ALLOCATABLE :: KPTS(:,:), EBANDS(:,:), OCC(:,:), A(:,:), B(:,:), EIGENS(:)
  COMPLEX(DP), ALLOCATABLE :: CG(:,:,:), F_KQ(:,:)
  
  INTEGER                  :: NX, NY, NZ, NV, NC
  CHARACTER(len=20)        :: FUNC

  COMPLEX(DP), ALLOCATABLE :: N(:,:,:), NP(:,:,:), NPP(:,:,:)

  CHARACTER(len=250)       :: WFC_PATH 

  !local
  INTEGER                  :: IK, IB, IG
  
  CALL BEE_INFO( )

  CALL INITIATE_MPI( )

  CALL READ_INPUT( NX, NY, NZ, NV, NC, FUNC )
  !WFC_PATH='/home/duy/data2/Code/bee/MoS2/tmp/pwscf.qe2bee_single'
  WFC_PATH='/home/duy/data2/Code/bee/MoS2/tmp/pwscf.qe2bee_sep'
  
  ALLOCATE( A(3,3) )
  ALLOCATE( B(3,3) )

  CALL READ_INFO( WFC_PATH, ISPIN, NKPTS, NBANDS, A, B, NG )

  ALLOCATE( KPTS  ( 4, NKPTS          ) )
  ALLOCATE( EBANDS( NKPTS, NBANDS     ) )
  ALLOCATE( OCC   ( NKPTS, NBANDS     ) )
  ALLOCATE( NGK   ( NKPTS             ) )
  ALLOCATE( GGRID ( NKPTS,      3, NG ) )
  ALLOCATE( CG    ( NKPTS, NBANDS, NG ) )
  CG = CMPLX(0.,0.)
  CALL READ_WFC( WFC_PATH, ISPIN, NKPTS, NBANDS, NG, KPTS, EBANDS, OCC, A, B, GGRID, CG, NGK )
 
  !IK = 5
  !IB = 3
  !DO IG = 1, NG !K(IK)
  !  WRITE(*,*)CG(IK, IB, IG )
  !  !WRITE(*,"(3I5)")GGRID(IK, 1, IG) , GGRID(IK, 2, IG), GGRID(IK, 3, IG)
  !ENDDO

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
