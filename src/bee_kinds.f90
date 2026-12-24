!> Kind parameters and physical constants used everywhere in BEE.
module bee_kinds
   use, intrinsic :: iso_fortran_env, only: real32, real64, int32, int64, &
                                            output_unit, error_unit
   implicit none
   private

   integer, parameter, public :: sp = real32     !< large tables only (bee_trion)
   integer, parameter, public :: dp = real64     !< double precision real/complex
   integer, parameter, public :: i4 = int32      !< 32-bit integer (file headers)
   integer, parameter, public :: i8 = int64      !< 64-bit integer (large counters)

   integer, parameter, public :: stdout = output_unit
   integer, parameter, public :: stderr = error_unit

   real(dp), parameter, public :: pi = 3.14159265358979323846264338327950288_dp
   complex(dp), parameter, public :: zi   = (0.0_dp, 1.0_dp)  !< imaginary unit
   complex(dp), parameter, public :: zero = (0.0_dp, 0.0_dp)

   !> Rydberg and Hartree in eV. The value of Ry is the one used by the
   !> original BEE codes, kept so that old results are reproduced exactly.
   real(dp), parameter, public :: ry_ev      = 13.605698_dp
   real(dp), parameter, public :: hartree_ev = 2.0_dp*ry_ev
   real(dp), parameter, public :: bohr_ang   = 0.52917_dp

   character(len=*), parameter, public :: bee_version = '1.0.0'
end module bee_kinds
