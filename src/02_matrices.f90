!-------------------------------------------------------------------------------
! DCCA: Matrix utilities for detrended fluctuation and cross-covariance analysis.
!
! Constructs the cumulative-sum matrix J_n, polynomial projection matrices
! P_{m+1} and Q_{m+1}, fluctuation kernel K_{m+1} = J'_{m+1} Q_{m+1} J_{m+1},
! and the Paper 1 Kronecker kernel K* preserved for backward compatibility.
!
! References:
!   Prass, T.S. and Pumi, G. (2021). On the behavior of the DFA and DCCA in
!   trend-stationary processes. Journal of Multivariate Analysis, 182, 104703.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_matrices
  use dcca_kinds, only: dp
  implicit none
  private
  public :: cumsum, jmatrix_mod, ortho_poly_basis, Pmatrix_mod, Qm_mod, &
            Qmatrix_mod, Km_mod, Kmatrix_mod, Kkronm_mod, Kkronmatrix_mod

contains

  !-----------------------------------------------------------------------------
  ! cumsum: computes the column-wise cumulative sums (integrated series R_t).
  !   Input : x(nrow, ncol) - observed time series columns
  !           nrow, ncol    - matrix dimensions
  !   Output: r(nrow, ncol) - integrated series R_{t,k} = sum_{i=1}^t X_{i,k}
  !-----------------------------------------------------------------------------
  subroutine cumsum(x, r, nrow, ncol)
    integer, intent(in) :: nrow, ncol
    real(dp), intent(in) :: x(nrow, ncol)
    real(dp), intent(out) :: r(nrow, ncol)
    integer :: i

    r(1, :) = x(1, :)
    do i = 2, nrow
      r(i, :) = r(i - 1, :) + x(i, :)
    end do
    return
  end subroutine cumsum

  !-----------------------------------------------------------------------------
  ! jmatrix_mod: builds the lower triangular matrix J_n with ones on and below
  ! the main diagonal.
  !   Input : n       - dimension of J_n
  !   Output: J(n, n) - lower triangular cumulative-sum operator
  !-----------------------------------------------------------------------------
  subroutine jmatrix_mod(n, J)
    integer, intent(in) :: n
    real(dp), intent(out) :: J(n, n)
    integer :: s

    J = 0.0_dp
    do s = 1, n
      J(s:n, s) = 1.0_dp
    end do
    return
  end subroutine jmatrix_mod

  !-----------------------------------------------------------------------------
  ! Pmatrix1: closed-form projection matrix P_{m+1} for linear detrending
  ! (v = 0), exploiting centrosymmetry to avoid redundant arithmetic and
  ! Vandermonde overflow.
  !   Input : m          - window scale parameter (block length m + 1)
  !   Output: P(m+1,m+1) - orthogonal projection matrix onto span{1, t}
  !-----------------------------------------------------------------------------
  subroutine Pmatrix1(m, P)
    integer, intent(in) :: m
    real(dp), intent(out) :: P(m+1, m+1)
    integer :: r, s

    do r = 1, ceiling((m + 1.0_dp) / 2.0_dp)
      do s = r, m + 2 - r
        P(r, s) = (4.0_dp - 6.0_dp * dble(r + s - 1) / dble(m) + &
                   12.0_dp * dble(r) * dble(s) / (dble(m) * (dble(m) + 2.0_dp))) / dble(m + 1)
        P(s, r) = P(r, s)
        P(m + 2 - r, m + 2 - s) = P(r, s)
        P(m + 2 - s, m + 2 - r) = P(r, s)
      end do
    end do
    return
  end subroutine Pmatrix1

  !-----------------------------------------------------------------------------
  ! ortho_poly_basis: constructs an orthonormal discrete polynomial basis U of
  ! size (m+1) x (v+2) on t = 1, ..., m+1 via two-pass Modified Gram-Schmidt
  ! on the rescaled grid [-1, 1], preventing Vandermonde ill-conditioning at
  ! large m or high detrending order v.
  !   Input : m          - window scale parameter (block length m + 1)
  !           v          - detrending polynomial degree (v >= 0)
  !   Output: U(m+1,v+2) - orthonormal columns spanning polynomials of degree <= v+1
  !-----------------------------------------------------------------------------
  subroutine ortho_poly_basis(m, v, U)
    integer, intent(in) :: m, v
    real(dp), intent(out) :: U(m+1, v+2)
    real(dp) :: x(m+1), w(m+1), nrm
    integer :: i, j, k, pass

    ! (1) Map t = 1..m+1 onto [-1, 1] for bounded polynomial powers
    do i = 1, m + 1
      x(i) = (2.0_dp * dble(i) - dble(m + 2)) / dble(m + 1)
    end do

    ! (2) Degree-0 unit constant vector and two-pass Modified Gram-Schmidt
    U(:, 1) = 1.0_dp / sqrt(dble(m + 1))

    do k = 1, v + 1
      w = x * U(:, k)
      do pass = 1, 2
        do j = 1, k
          w = w - dot_product(U(:, j), w) * U(:, j)
        end do
      end do
      nrm = sqrt(dot_product(w, w))
      U(:, k + 1) = w / nrm
    end do
    return
  end subroutine ortho_poly_basis

  !-----------------------------------------------------------------------------
  ! Pmatrix_mod: projection matrix P_{m+1} for detrending order v >= 0.
  ! Uses the closed form for v = 0 and P_{m+1} = U U^T for v > 0.
  !   Input : m          - window scale parameter
  !           v          - detrending polynomial degree (v >= 0)
  !   Output: P(m+1,m+1) - projection matrix P_{m+1}
  !-----------------------------------------------------------------------------
  subroutine Pmatrix_mod(m, v, P)
    integer, intent(in) :: m, v
    real(dp), intent(out) :: P(m+1, m+1)
    real(dp) :: U(m+1, v+2)

    if (v == 0) then
      call Pmatrix1(m, P)
      return
    end if
    call ortho_poly_basis(m, v, U)
    P = matmul(U, transpose(U))
    return
  end subroutine Pmatrix_mod

  !-----------------------------------------------------------------------------
  ! Qm_mod: computes Q_{m+1} = I_{m+1} - P_{m+1} given P_{m+1}.
  !   Input : m, P(m+1, m+1)
  !   Output: Q(m+1, m+1)
  !-----------------------------------------------------------------------------
  subroutine Qm_mod(m, P, Q)
    integer, intent(in) :: m
    real(dp), intent(in) :: P(m+1, m+1)
    real(dp), intent(out) :: Q(m+1, m+1)
    integer :: r

    Q = -P
    do r = 1, m + 1
      Q(r, r) = 1.0_dp - P(r, r)
    end do
    return
  end subroutine Qm_mod

  !-----------------------------------------------------------------------------
  ! Qmatrix_mod: computes Q_{m+1} = I_{m+1} - P_{m+1} for given m and v.
  !   Input : m, v
  !   Output: Q(m+1, m+1)
  !-----------------------------------------------------------------------------
  subroutine Qmatrix_mod(m, v, Q)
    integer, intent(in) :: m, v
    real(dp), intent(out) :: Q(m+1, m+1)
    real(dp) :: P(m+1, m+1)

    call Pmatrix_mod(m, v, P)
    call Qm_mod(m, P, Q)
    return
  end subroutine Qmatrix_mod

  !-----------------------------------------------------------------------------
  ! Km_mod: computes K_{m+1} = J'_{m+1} Q_{m+1} J_{m+1} given J and Q.
  ! First row and column vanish because constants lie in ker(Q_{m+1}).
  !   Input : m, J(m+1, m+1), Q(m+1, m+1)
  !   Output: K(m+1, m+1)
  !-----------------------------------------------------------------------------
  subroutine Km_mod(m, J, Q, K)
    integer, intent(in) :: m
    real(dp), intent(in) :: J(m+1, m+1), Q(m+1, m+1)
    real(dp), intent(out) :: K(m+1, m+1)

    K = matmul(matmul(transpose(J), Q), J)
    K(1, :) = 0.0_dp
    K(:, 1) = 0.0_dp
    return
  end subroutine Km_mod

  !-----------------------------------------------------------------------------
  ! Kmatrix_mod: computes K_{m+1} = J'_{m+1} Q_{m+1} J_{m+1} in O(m^2) via
  ! reverse cumulative sums across columns and rows, without allocating J_{m+1}.
  !   Input : m          - window scale parameter
  !           v          - detrending polynomial degree (v >= 0)
  !   Output: K(m+1,m+1) - fluctuation kernel matrix
  !-----------------------------------------------------------------------------
  subroutine Kmatrix_mod(m, v, K)
    integer, intent(in) :: m, v
    real(dp), intent(out) :: K(m+1, m+1)
    real(dp) :: Q(m+1, m+1)
    integer :: a, b

    ! (1) Build orthogonal complement projection Q_{m+1}
    call Qmatrix_mod(m, v, Q)

    ! (2) Reverse cumulative sums implement Q*J and then J'*(Q*J) in O(m^2)
    K(:, m+1) = Q(:, m+1)
    do b = m, 1, -1
      K(:, b) = K(:, b + 1) + Q(:, b)
    end do

    do a = m, 1, -1
      K(a, :) = K(a + 1, :) + K(a, :)
    end do

    ! (3) Enforce exact zeros on first row/column (orthogonal to constant vector)
    K(1, :) = 0.0_dp
    K(:, 1) = 0.0_dp
    return
  end subroutine Kmatrix_mod

  !-----------------------------------------------------------------------------
  ! Kkronm_mod: computes the Paper 1 Kronecker fluctuation matrix
  ! K* = (J_m x J)' (Q x Q) (J_m x J) from K_{m+1}; preserved for backward
  ! compatibility with exported R routine Kkronm().
  !   Input : m, h, overlap (1 = overlapping, 0 = disjoint), K(m+1, m+1)
  !   Output: Kkron
  !-----------------------------------------------------------------------------
  subroutine Kkronm_mod(m, h, overlap, K, Kkron)
    integer, intent(in) :: m, h, overlap
    real(dp), intent(in) :: K(m+1, m+1)
    real(dp), intent(out) :: Kkron(((m+1)*(h+1) - m*h*overlap)*(m+1), &
                                    ((m+1)*(h+1) - m*h*overlap)*(m+1))
    integer :: nkh, nzeroKh, r, s

    Kkron = 0.0_dp
    nkh = (m + 1) * (h + 1) - m * h * overlap
    nzeroKh = nkh - m

    do r = 2, m + 1
      do s = 2, m + 1
        Kkron((r-1)*nkh + 1 + nzeroKh : r*nkh, (s-1)*nkh + 1 + nzeroKh : s*nkh) = &
          K(r, s) * K(2:m+1, 2:m+1)
      end do
    end do
    return
  end subroutine Kkronm_mod

  !-----------------------------------------------------------------------------
  ! Kkronmatrix_mod: builds K* = (J_m x J)' (Q x Q) (J_m x J) given m, h, v,
  ! and overlap. Preserved for backward compatibility with Kkronmatrix().
  !   Input : m, h, v, overlap
  !   Output: Kkron
  !-----------------------------------------------------------------------------
  subroutine Kkronmatrix_mod(m, h, v, overlap, Kkron)
    integer, intent(in) :: m, h, v, overlap
    real(dp), intent(out) :: Kkron(((m+1)*(h+1) - m*h*overlap)*(m+1), &
                                    ((m+1)*(h+1) - m*h*overlap)*(m+1))
    real(dp) :: K(m+1, m+1)

    call Kmatrix_mod(m, v, K)
    call Kkronm_mod(m, h, overlap, K, Kkron)
    return
  end subroutine Kkronmatrix_mod

end module dcca_matrices
