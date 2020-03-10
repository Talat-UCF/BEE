! EDS: Copied from https://github.com/QEF/q-e/blob/master/Modules/kind.f90
! so that our code will interface better with QE.
!
! Copyright (C) 2002-2004 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!------------------------------------------------------------------------------!
    MODULE KINDS
!------------------------------------------------------------------------------!
      IMPLICIT NONE
      SAVE
! ... kind definitions
      INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(14,200)
      INTEGER, PARAMETER :: SGL = SELECTED_REAL_KIND(6,30)
      INTEGER, PARAMETER :: I4B = SELECTED_INT_KIND(9)
      PRIVATE
      PUBLIC :: I4B, SGL, DP, PRINT_KIND_INFO
!
!------------------------------------------------------------------------------!
!
    CONTAINS
!
!------------------------------------------------------------------------------!
!
!!   Print information about the used data types.
!
      SUBROUTINE PRINT_KIND_INFO (STDOUT)
!
!------------------------------------------------------------------------------!
!
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: STDOUT
!
        WRITE( STDOUT,'(/,T2,A)') 'DATA TYPE INFORMATION:'
!
        WRITE( STDOUT,'(/,T2,A,T78,A,2(/,T2,A,T75,I6),3(/,T2,A,T67,E14.8))') &
          'REAL: Data type name:', 'DP', '      Kind value:', KIND(0.0_DP), &
          '      Precision:', PRECISION(0.0_DP), &
          '      Smallest nonnegligible quantity relative to 1:', &
          epsilon(0.0_DP), '      Smallest positive number:', tiny(0.0_DP), &
          '      Largest representable number:', huge(0.0_DP)
        WRITE( stdout,'(/,T2,A,T78,A,2(/,T2,A,T75,I6),3(/,T2,A,T67,E14.8))') &
          '      Data type name:', 'sgl', '      Kind value:', kind(0.0_sgl), &
          '      Precision:', precision(0.0_sgl), &
          '      Smallest nonnegligible quantity relative to 1:', &
          epsilon(0.0_sgl), '      Smallest positive number:', tiny(0.0_sgl), &
          '      Largest representable number:', huge(0.0_sgl)
        WRITE( stdout,'(/,T2,A,T72,A,4(/,T2,A,T61,I20))') &
          'INTEGER: Data type name:', '(default)', '         Kind value:', &
          kind(0), '         Bit size:', bit_size(0), &
          '         Largest representable number:', huge(0)
        WRITE( stdout,'(/,T2,A,T72,A,/,T2,A,T75,I6,/)') 'LOGICAL: Data type name:', &
          '(default)', '         Kind value:', KIND(.TRUE.)
        WRITE( STDOUT,'(/,T2,A,T72,A,/,T2,A,T75,I6,/)') &
          'CHARACTER: Data type name:', '(default)', '           Kind value:', &
          kind('C')
!
      END SUBROUTINE PRINT_KIND_INFO
!
!------------------------------------------------------------------------------!
    END MODULE KINDS
!------------------------------------------------------------------------------!