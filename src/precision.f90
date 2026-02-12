!> Precision parameters and mathematical constants for rhf-lib.
!>
!> All modules use dp for double precision reals and the constants
!> defined here. Using iso_fortran_env for portability.
module precision
  use iso_fortran_env, only: real64, int32
  use iso_c_binding,   only: c_double, c_int
  implicit none

  !> Working precision: 64-bit IEEE double
  integer, parameter :: dp = real64
  integer, parameter :: ip = int32

  !> Mathematical constants
  real(dp), parameter :: pi      = 3.14159265358979323846264338327950288_dp
  real(dp), parameter :: sqrt_pi = 1.77245385090551602729816748334114518_dp
  real(dp), parameter :: two_pi  = 6.28318530717958647692528676655900577_dp

  !> Convergence thresholds
  real(dp), parameter :: integral_threshold = 1.0e-15_dp
  real(dp), parameter :: schwarz_threshold  = 1.0e-10_dp

  !> Maximum supported angular momentum (g-functions)
  integer, parameter :: max_L = 4

  !> Maximum number of Cartesian components for max_L: (L+1)(L+2)/2
  integer, parameter :: max_cart = 15

end module precision
