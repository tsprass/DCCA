!-------------------------------------------------------------------------------
! DCCA: Iterative radix-2 Fast Fourier Transform (FFT) for fast convolution.
!
! Used internally by arfimaSimRep_mod when the truncation length and sample
! size exceed the direct-convolution threshold.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_fft
  use dcca_kinds, only: dp, pi
  implicit none
  private
  public :: fft_radix2

contains

  !-----------------------------------------------------------------------------
  ! fft_radix2: in-place iterative Cooley-Tukey radix-2 FFT of length n (power
  ! of 2).
  !   Input : n      - transform length (must be a power of 2)
  !           z      - complex(dp) vector of length n (0:n-1)
  !           invert - .false. for forward DFT, .true. for inverse DFT (1/n)
  !   Output: z      - transformed complex(dp) vector in place
  !-----------------------------------------------------------------------------
  subroutine fft_radix2(n, z, invert)
    integer, intent(in) :: n
    complex(dp), intent(inout) :: z(0:n-1)
    logical, intent(in) :: invert
    integer :: i, j, bit, len, half
    real(dp) :: ang, sign_dir
    complex(dp) :: tmp, u, v, w
    complex(dp), allocatable :: tw(:)

    ! (1) Bit-reversal permutation
    j = 0
    do i = 1, n - 1
      bit = n / 2
      do while (j >= bit)
        j = j - bit
        bit = bit / 2
      end do
      j = j + bit
      if (i < j) then
        tmp = z(i)
        z(i) = z(j)
        z(j) = tmp
      end if
    end do

    ! (2) Iterative Cooley-Tukey butterfly stages with twiddle factors
    sign_dir = merge(1.0_dp, -1.0_dp, invert)
    len = 2
    do while (len <= n)
      half = len / 2
      ang = sign_dir * 2.0_dp * pi / dble(len)
      allocate(tw(0:half-1))
      do j = 0, half - 1
        tw(j) = cmplx(cos(dble(j) * ang), sin(dble(j) * ang), kind = dp)
      end do
      do i = 0, n - 1, len
        do j = 0, half - 1
          w = tw(j)
          u = z(i + j)
          v = z(i + j + half) * w
          z(i + j) = u + v
          z(i + j + half) = u - v
        end do
      end do
      deallocate(tw)
      len = len * 2
    end do

    ! (3) Normalize inverse transform by 1/n
    if (invert) z = z / dble(n)
    return
  end subroutine fft_radix2

end module dcca_fft
