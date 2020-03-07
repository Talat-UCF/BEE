MODULE CONSTANTS
  ! EDS Note: There is some discussion amongst developer's in 
  ! https://groups.google.com/forum/#!forum/comp.lang.fortran
  ! regarding the parameter type of constants like pi and e. 
  ! I will follow the convention that the architecture/compiler
  ! will truncate as needed. 
  !
  ! DL: FOR PI, RYTOEV, BOHR_RADIUS_ANGS, USE THE SAME AS DEFINED IN QE 

  USE KINDS, ONLY: DP
 
  IMPLICIT NONE
  SAVE
  REAL( DP ), PARAMETER :: PI               = 3.141592653589793
  REAL( DP ), PARAMETER :: RYTOEV           = 1.360569193024239E+001
  REAL( DP ), PARAMETER :: BOHR_RADIUS_ANGS = 5.291772085899999E-001
  REAL( DP ), PARAMETER :: E = 2.71828182845904523536028747135266250_DP ! What is this for?
  REAL( DP ), PARAMETER :: N_MIN = 1E-12_DP
  COMPLEX(DP), PARAMETER:: II = (0.0_DP,1.0_DP)
  PRIVATE
  PUBLIC :: PI, RYTOEV, BOHR_RADIUS_ANGS, N_MIN, II

END MODULE
