!-------------------------------------------------------------------------------
! DCCA: Shared precision kind and mathematical constants.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_kinds
  implicit none
  private
  public :: dp, pi

  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: pi = acos(-1.0_dp)
end module dcca_kinds
