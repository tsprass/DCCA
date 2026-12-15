!-------------------------------------------------------------------------------
! DCCA: Empirical DFA, DCCA, and rho_DCCA fluctuation estimators.
!
! References:
!   Prass, T.S. and Pumi, G. (2021). On the behavior of the DFA and DCCA in
!   trend-stationary processes. Journal of Multivariate Analysis, 182, 104703.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_dfadcca
  use dcca_kinds, only: dp
  use dcca_matrices, only: cumsum, ortho_poly_basis
  implicit none
  private
  public :: dfadcca_mod

contains

  !-----------------------------------------------------------------------------
  ! Fm: computes F^2_DFA(m), F_DCCA(m), and rho_DCCA(m) for a single window
  ! size m in O(n * m * (v + 2)) operations.
  !   Input : m       - window scale parameter (block length m + 1)
  !           n       - series length
  !           nseries - number of series
  !           npairs  - number of distinct series pairs nseries*(nseries-1)/2
  !           v       - detrending polynomial degree (v >= 0)
  !           overlap - .true. for overlapping windows, .false. for disjoint
  !           R       - integrated series matrix (n x nseries)
  !           id      - logical flags [compute_dfa, compute_dcca, compute_rho]
  !   Output: fd1m    - F^2_DFA(m) for each series (when id(1) or id(3))
  !           fd12m   - F_DCCA(m) for each pair (when id(2) or id(3))
  !           rhom    - rho_DCCA(m) for each pair (when id(3))
  !   Details: Projects each window directly onto the orthogonal complement
  !     Q = I - U U^T using the orthonormal basis U from ortho_poly_basis,
  !     accumulating inner products on the fly without forming Q or storing
  !     all window residuals.
  !-----------------------------------------------------------------------------
  subroutine Fm(m, n, nseries, npairs, v, overlap, R, id, fd1m, fd12m, rhom)
    integer, intent(in) :: m, n, nseries, npairs, v
    logical, intent(in) :: overlap, id(3)
    real(dp), intent(in) :: R(n, nseries)
    real(dp), intent(out) :: fd1m(nseries), fd12m(npairs), rhom(npairs)
    real(dp) :: U(m+1, v+2), Ei(m+1, nseries), c_rk, scale_fac
    integer :: nw, i, j, k, l, idx, q_idx
    logical :: compute1, compute2

    ! (1) Number of windows and orthonormal polynomial basis U on t = 1..m+1
    if (overlap) then
      nw = n - m
    else
      nw = n / (m + 1)
    end if

    call ortho_poly_basis(m, v, U)

    compute1 = id(1) .or. id(3)
    compute2 = id(2) .or. id(3)

    if (compute1) fd1m = 0.0_dp
    if (compute2) fd12m = 0.0_dp

    ! (2) Loop over windows, detrend via (I - U U^T) R_window, and accumulate sums
    do j = 1, nw
      if (overlap) then
        i = j
      else
        i = (j - 1) * (m + 1) + 1
      end if

      do k = 1, nseries
        Ei(:, k) = R(i:i+m, k)
        do q_idx = 1, v + 2
          c_rk = dot_product(U(:, q_idx), Ei(:, k))
          Ei(:, k) = Ei(:, k) - c_rk * U(:, q_idx)
        end do
      end do

      if (compute1) then
        do k = 1, nseries
          fd1m(k) = fd1m(k) + dot_product(Ei(:, k), Ei(:, k))
        end do
      end if
      if (compute2) then
        idx = 0
        do k = 1, nseries - 1
          do l = k + 1, nseries
            idx = idx + 1
            fd12m(idx) = fd12m(idx) + dot_product(Ei(:, k), Ei(:, l))
          end do
        end do
      end if
    end do

    ! (3) Normalize by m * nw and compute rho_DCCA(m) if requested
    scale_fac = 1.0_dp / (dble(m) * dble(nw))
    if (compute1) fd1m = fd1m * scale_fac
    if (compute2) fd12m = fd12m * scale_fac

    if (id(3)) then
      idx = 0
      do k = 1, nseries - 1
        do l = k + 1, nseries
          idx = idx + 1
          rhom(idx) = fd12m(idx) / sqrt(fd1m(k) * fd1m(l))
        end do
      end do
    end if
    return
  end subroutine Fm

  !-----------------------------------------------------------------------------
  ! dfadcca_mod: computes F^2_DFA, F_DCCA, and rho_DCCA over a vector of
  ! window sizes m(1:lm).
  !   Input : lm, m, v, overlap (1 = overlapping, 0 = disjoint),
  !           n, nseries, npairs, X(n, nseries), nf(3), idf(3)
  !   Output: fd1m, fd12m, rhom
  !-----------------------------------------------------------------------------
  subroutine dfadcca_mod(lm, m, v, overlap, n, nseries, npairs, X, nf, idf, fd1m, fd12m, rhom)
    integer, intent(in) :: lm, overlap, n, nseries, npairs, nf(3), idf(3), v
    integer, intent(in) :: m(lm)
    real(dp), intent(in) :: X(n, nseries)
    real(dp), intent(out) :: fd1m(nf(1), nseries), fd12m(nf(2), npairs), rhom(nf(3), npairs)
    real(dp), allocatable :: R(:,:)
    logical :: dfa1, dcca, rho
    integer :: im, im1, im12, imr

    ! (1) Compute cumulative sums (integrated series R) once for all scales
    allocate(R(n, nseries))
    call cumsum(X, R, n, nseries)

    dfa1 = (idf(1) == 1)
    dcca = (idf(2) == 1)
    rho = (idf(3) == 1)

    rhom = 0.0_dp
    fd1m = 0.0_dp
    fd12m = 0.0_dp

    ! (2) Evaluate fluctuations at each window scale m(im)
    do im = 1, lm
      im1 = merge(im, 1, mask = dfa1)
      im12 = merge(im, 1, mask = dcca)
      imr = merge(im, 1, mask = rho)
      call Fm(m(im), n, nseries, npairs, v, overlap == 1, R, [dfa1, dcca, rho], &
              fd1m(im1, :), fd12m(im12, :), rhom(imr, :))
    end do
    deallocate(R)
    return
  end subroutine dfadcca_mod

end module dcca_dfadcca
