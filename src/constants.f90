MODULE CONSTANTS

  USE KINDS, 		ONLY: DP
  IMPLICIT NONE
  SAVE
  ! EDS Note: There is some discussion amongst developer's in 
  ! https://groups.google.com/forum/#!forum/comp.lang.fortran
  ! regarding the parameter type of constants like pi and e. 
  ! I will follow the convention that the architecture/compiler
  ! will truncate as needed.  
  REAL(DP), PARAMETER		:: PI	 = 3.14159265358979323846264338327950288_DP
  REAL(DP), PARAMETER		:: E	 = 2.71828182845904523536028747135266250_DP
  REAL(DP), PARAMETER		:: N_MIN = 1E-12_DP
  COMPLEX(DP), PARAMETER 	:: II	 = (0.0_DP,1.0_DP)
  PRIVATE
  PUBLIC	:: PI, E, N_MIN, II
  
END MODULE