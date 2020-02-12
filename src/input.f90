MODULE INPUT

  USE KINDS, ONLY: DP

  IMPLICIT NONE
  SAVE

  INTERFACE READ_INPUT
    MODULE PROCEDURE READ_INPUT
  END INTERFACE

  CONTAINS

    SUBROUTINE READ_INPUT( NX, NY, NZ, NV, NC, FUNC )
    ! This subroutine read from user input  
    ! It reads the following
    ! NX, NY, NZ: number of grid points
    ! NV, NC: number of valence and conduction bands  
    ! FUNC: Kernel: PBE, LDA...

      INTEGER, INTENT(OUT)           :: NX, NY, NZ, NV, NC
      CHARACTER(len=20), INTENT(OUT) :: FUNC

      NX = 10
      NY = 10
      NZ = 50
      FUNC = 'LDA'
      NV = 1
      NC = 1

    END SUBROUTINE

END MODULE
