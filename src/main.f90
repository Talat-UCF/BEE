PROGRAM bee
! Here we list all used module
  USE KINDS,        ONLY: DP
  !USE MPI
  !USE MP_INTERFACES,   ONLY: MP_INIT, MP_FINALIZE, IONODE, RANK, IONODE_ID
  USE mp_global, ONLY : mp_startup,  mp_global_end 
  USE mp_pools,  ONLY : kunit
  USE mp_world,  ONLY: world_comm
  USE mp,        ONLY: mp_bcast, mp_rank
  USE io_global, ONLY : STDIN, stdout, ionode, ionode_id
  USE environment,   ONLY : environment_start, environment_end
  USE INFO,         ONLY: BEE_INFO
  USE INPUT,        ONLY: LOAD_DEFAULT
  USE IO,           ONLY: READ_INFO, READ_WFC !, STDIN !, STDOUT
  USE DENSITY,      ONLY: CAL_DENSITIES 
  USE INTERACTION,  ONLY: CAL_INTERACTION
  USE EXCITON,      ONLY: CAL_BINDINGENERGY

  IMPLICIT NONE
  SAVE

  INTEGER                  :: ISPIN, NKPTS, NBANDS, NG
  INTEGER,     ALLOCATABLE :: GGRID(:,:,:), NGK(:)
  REAL(DP),    ALLOCATABLE :: KPTS(:,:), EBANDS(:,:), OCC(:,:), EIGENS(:)
  REAL(DP)                 :: ALAT, ECUTWFC, ECUTRHO, A(3,3), B(3,3), NELECT
  COMPLEX(DP), ALLOCATABLE :: CG(:,:,:), F_KQ(:,:)
  
  INTEGER                  :: NR1, NR2, NR3, NR(3), NV, NC
  CHARACTER(len=20)        :: FUNC

  COMPLEX(DP), ALLOCATABLE :: N(:,:,:), NP(:,:,:), NPP(:,:,:)

  CHARACTER(len=250)       :: WFC_PATH 
  LOGICAL                  :: QE
  !local
  INTEGER                  :: IK, IB, IG
 
  INTEGER                  :: IERR 

  NAMELIST / inputbee / NR1, NR2, NR3, FUNC, NV, NC, WFC_PATH, QE 



  !CALL MP_INIT( )
  CALL mp_startup( )
  CALL BEE_INFO( )

  ! Input
  CALL LOAD_DEFAULT( NR1, NR2, NR3, NV, NC, FUNC, WFC_PATH, QE )
  IF (IONODE) THEN
    CALL INPUT_FROM_FILE( )
    READ(STDIN,inputbee)
    NR(1) = NR1
    NR(2) = NR2
    NR(3) = NR3

  ENDIF
 
  !WRITE( *,*) NR, NV, NC, FUNC, WFC_PATH  
  ! Send NX, NY, NZ, NV, NC, FUNC, WFC_PATH to als nodes
  CALL MP_BCAST( NR, IONODE_ID, WORLD_COMM ) 
  CALL MP_BCAST( NV, IONODE_ID, WORLD_COMM ) 
  CALL MP_BCAST( NC, IONODE_ID, WORLD_COMM ) 
  CALL MP_BCAST( WFC_PATH, IONODE_ID, WORLD_COMM ) 
  CALL MP_BCAST( QE, IONODE_ID, WORLD_COMM ) 
  WRITE( *,*) mp_rank(world_comm), NR, NV, NC, FUNC, WFC_PATH  
  !
 
  CALL READ_INFO( WFC_PATH, ISPIN, NKPTS, NBANDS, A, B, ALAT, NG, ECUTWFC, ECUTRHO, NR, NELECT )
  WRITE( *,*) mp_rank(world_comm), ISPIN, NKPTS, NBANDS, A, B, ALAT, NG, ECUTWFC, ECUTRHO, NR, NELECT 

  !
  ALLOCATE( KPTS  ( 4, NKPTS          ) )
  ALLOCATE( EBANDS( NKPTS, NBANDS     ) )
  ALLOCATE( OCC   ( NKPTS, NBANDS     ) )
  ALLOCATE( NGK   ( NKPTS             ) )
  ALLOCATE( GGRID ( NKPTS,      3, NG ) )
  ALLOCATE( CG    ( NKPTS, NBANDS, NG ) )
  CG = CMPLX(0.,0.)

  CALL READ_WFC( WFC_PATH, ISPIN, NKPTS, NBANDS, NG, KPTS, EBANDS, OCC, A, B, GGRID, CG, NGK )
  
  IK = 5
  IB = 3
  DO IG = 1, 3 !NG !K(IK)
    WRITE(*,*) CG(IK, IB, IG )
    !WRITE(*,"(3I5)")GGRID(IK, 1, IG) , GGRID(IK, 2, IG), GGRID(IK, 3, IG)
  ENDDO

  ALLOCATE( N( NR(1), NR(2), NR(3) ) )
  ALLOCATE( NP( NR(1), NR(2), NR(3) ) )
  ALLOCATE( NPP( NR(1), NR(2), NR(3) ) )
  CALL CAL_DENSITIES( ISPIN, NKPTS, KPTS, NBANDS, EBANDS, OCC, A, B, ALAT, NG, NGK, GGRID, CG, NR, N, NP, NPP, ECUTRHO )
  ! Allocate memory for nessary for F_KQ
  ALLOCATE( F_KQ  ( NKPTS, NKPTS ) )
  ! Here we calculate F_KQ for one functional, which is determined by input
  CALL CAL_INTERACTION( GGRID, CG, N, NP, NPP, FUNC, NV, NC, F_KQ )  !Figure correct arg later
  !
  ALLOCATE( EIGENS( NBANDS + 10 ) )
  CALL CAL_BINDINGENERGY( F_KQ, EIGENS  )
  
  CALL  environment_end( 'BEE' )
  CALL mp_global_end( )

! 
END PROGRAM
