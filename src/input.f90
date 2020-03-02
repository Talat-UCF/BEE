MODULE INPUT

  USE KINDS, ONLY: DP

  IMPLICIT NONE
  SAVE

  INTERFACE LOAD_DEFAULT
    MODULE PROCEDURE DEFAULT_VALUES
  END INTERFACE

  CONTAINS

    SUBROUTINE DEFAULT_VALUES( NX, NY, NZ, NV, NC, FUNC, WFC_PATH, QE )
    ! This subroutine set default value   
    ! NX, NY, NZ: number of grid points
    ! NV, NC: number of valence and conduction bands  
    ! FUNC: Kernel: PBE, LDA...

      INTEGER, INTENT(OUT)            :: NX, NY, NZ, NV, NC
      CHARACTER(len=20), INTENT(OUT)  :: FUNC
      CHARACTER(len=250), INTENT(OUT) :: WFC_PATH
      LOGICAL                         :: QE
      INTEGER :: IOS   

      NX = 10
      NY = 10
      NZ = 50
      FUNC = 'LDA'
      NV = 1
      NC = 1
      WFC_PATH='./tmp/pwscf.qe2bee'
      QE  = .True.
    END SUBROUTINE

END MODULE
