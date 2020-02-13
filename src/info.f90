MODULE INFO
  ! Everything about information of the code, greeting... 

  USE KINDS, ONLY: DP_R, DP_I

  IMPLICIT NONE
  SAVE

  INTERFACE BEE_INFO
    MODULE PROCEDURE BEE_INFO
  END INTERFACE

  CONTAINS

    SUBROUTINE BEE_INFO(  )
    ! General information about bee

    END SUBROUTINE

END MODULE
