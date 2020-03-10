MODULE INPUT

  USE KINDS, ONLY: DP

  IMPLICIT NONE
  SAVE

  INTERFACE LOAD_DEFAULT
    MODULE PROCEDURE DEFAULT_VALUES
  END INTERFACE

  CONTAINS

    SUBROUTINE DEFAULT_VALUES( TDDFTXC, NVB, NCB, WFC_PATH, QE, OUTDIR, PREFIX, DRHO )
    ! This subroutine set default value   
    ! NVB, NCB: number of valence and conduction bands  
    ! TDDFTXC: Kernel: PBE, LDA...

      INTEGER, INTENT(OUT)            :: NVB, NCB
      CHARACTER(len=250), INTENT(OUT) :: TDDFTXC
      CHARACTER(len=250), INTENT(OUT) :: WFC_PATH, OUTDIR, PREFIX
      LOGICAL                         :: QE
      REAL( DP )                      :: DRHO
      INTEGER :: IOS   

      TDDFTXC = 'LDA'
      NVB = 1
      NCB = 1
      DRHO = 0.00001
      WFC_PATH='./tmp/pwscf.qe2bee'
      QE  = .True.
      OUTDIR = './'
      PREFIX = 'pwscf'
    END SUBROUTINE

END MODULE
