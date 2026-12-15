!-------------------------------------------------------------------------------
! DCCA: Exact expectations and autocovariances of DFA and DCCA statistics.
!
! Implements O(m^2) direct trace expectations, an O(m) Toeplitz fast path
! for linear detrending (v = 0), and O((m+1)^4) lag-h autocovariances via
! direct contraction with K_{m+1} (avoiding Kronecker products).
!
! References:
!   Prass, T.S. and Pumi, G. (2021). On the behavior of the DFA and DCCA in
!   trend-stationary processes. Journal of Multivariate Analysis, 182, 104703.
!   Paper 2: Eq. (eq:Epsbox), Lemma lemma:varianceX(i), Lemma prop:properties3(iii).
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_expectation
  use dcca_kinds, only: dp
  use dcca_matrices, only: Kmatrix_mod
  implicit none
  private
  public :: Em_mod, Expectms_mod, CovFms_mod

contains

  !-----------------------------------------------------------------------------
  ! Em_mod: computes E(F) = tr(K G) / m in O(m^2) without forming K * G.
  !   Input : m, K(m+1, m+1), G(m+1, m+1)
  !   Output: E
  !-----------------------------------------------------------------------------
  subroutine Em_mod(m, K, G, E)
    integer, intent(in) :: m
    real(dp), intent(in) :: K(m+1, m+1), G(m+1, m+1)
    real(dp), intent(out) :: E
    integer :: i, j

    E = 0.0_dp
    do j = 1, m + 1
      do i = 1, m + 1
        E = E + K(i, j) * G(j, i)
      end do
    end do
    E = E / dble(m)
    return
  end subroutine Em_mod

  !-----------------------------------------------------------------------------
  ! is_toeplitz_mat: checks whether an n x n covariance matrix G is Toeplitz
  ! within relative machine tolerance (1e-12 * max(1, |G(1,1)|)).
  !   Input : n, G(n, n)
  !   Output: flag (.true. if Toeplitz)
  !-----------------------------------------------------------------------------
  subroutine is_toeplitz_mat(n, G, flag)
    integer, intent(in) :: n
    real(dp), intent(in) :: G(n, n)
    logical, intent(out) :: flag
    real(dp) :: tol
    integer :: i, j

    flag = .true.
    if (n <= 1) return
    tol = 1.0e-12_dp * max(1.0_dp, abs(G(1, 1)))
    do j = 2, n
      do i = 2, n
        if (abs(G(i, j) - G(i - 1, j - 1)) > tol) then
          flag = .false.
          return
        end if
      end do
    end do
    return
  end subroutine is_toeplitz_mat

  !-----------------------------------------------------------------------------
  ! expect_toeplitz_nu0: computes E(F^{(0)}_m(k, l)) in O(m) operations for a
  ! stationary (Toeplitz) covariance matrix when v = 0, using Lemma
  ! prop:properties3(iii) of Paper 2.
  !   Input : m     - window scale parameter
  !           g0    - lag-0 covariance gamma_{kl}(0)
  !           g_sym - symmetrized lag covariances gamma_{kl}(h) + gamma_{kl}(-h)
  !                   for h = 1, ..., m - 1
  !   Output: E     - expected value E(F^{(0)}_m(k, l))
  !-----------------------------------------------------------------------------
  subroutine expect_toeplitz_nu0(m, g0, g_sym, E)
    integer, intent(in) :: m
    real(dp), intent(in) :: g0, g_sym(*)
    real(dp), intent(out) :: E
    real(dp) :: a0, dm, dmp1, dmp2, dh, bh, acc
    integer :: h

    dm = dble(m)
    dmp1 = dm + 1.0_dp
    dmp2 = dm + 2.0_dp
    a0 = (dm * dm + 2.0_dp * dm - 3.0_dp) / 15.0_dp
    acc = g0
    do h = 1, m - 1
      dh = dble(h)
      bh = (1.0_dp - dh / dm) * (1.0_dp - dh / dmp1) * (1.0_dp - dh / dmp2) * &
           (1.0_dp - (dh * dh + 3.0_dp * dh * dmp1) / (10.0_dp * a0))
      acc = acc + bh * g_sym(h)
    end do
    E = (a0 / dm) * acc
    return
  end subroutine expect_toeplitz_nu0

  !-----------------------------------------------------------------------------
  ! Expectms_mod: computes exact expectations E1, E2, E12 and theoretical
  ! correlation rhos = E12 / sqrt(E1 * E2) across window sizes m(1:lm).
  !   Input : lm, m(lm), v, idE(3), nG(3), G1, G2, G12, nE(4)
  !   Output: E1, E2, E12, rhos
  !   Details: Uses the O(m) Toeplitz fast path whenever v = 0 and the
  !     corresponding covariance matrix is Toeplitz; falls back to O(m^2)
  !     direct trace Em_mod otherwise.
  !-----------------------------------------------------------------------------
  subroutine Expectms_mod(lm, m, v, idE, nG, G1, G2, G12, nE, E1, E2, E12, rhos)
    integer, intent(in) :: lm, m(lm), nG(3), nE(4), idE(3), v
    real(dp), intent(in) :: G1(nG(1), nG(1)), G2(nG(2), nG(2)), G12(nG(3), nG(3))
    real(dp), intent(out) :: E1(nE(1)), E2(nE(2)), E12(nE(3)), rhos(nE(4))
    real(dp), allocatable :: K(:,:), gsym1(:), gsym2(:), gsym12(:)
    integer :: i, h, mmax
    logical :: dfa1, dfa2, dcca, toep1, toep2, toep12, need_K

    E1 = 0.0_dp
    E2 = 0.0_dp
    E12 = 0.0_dp

    dfa1 = (idE(1) == 1)
    dfa2 = (idE(2) == 1)
    dcca = (idE(3) == 1)

    toep1 = .false.
    toep2 = .false.
    toep12 = .false.
    mmax = maxval(m)

    ! (1) O(m) Toeplitz fast path for linear detrending (v = 0)
    if (v == 0) then
      if (dfa1) then
        call is_toeplitz_mat(nG(1), G1, toep1)
        if (toep1) then
          allocate(gsym1(max(1, mmax - 1)))
          do h = 1, nG(1) - 1
            if (h <= mmax - 1) gsym1(h) = G1(h + 1, 1) + G1(1, h + 1)
          end do
          do i = 1, lm
            call expect_toeplitz_nu0(m(i), G1(1, 1), gsym1, E1(i))
          end do
          deallocate(gsym1)
        end if
      end if
      if (dfa2) then
        call is_toeplitz_mat(nG(2), G2, toep2)
        if (toep2) then
          allocate(gsym2(max(1, mmax - 1)))
          do h = 1, nG(2) - 1
            if (h <= mmax - 1) gsym2(h) = G2(h + 1, 1) + G2(1, h + 1)
          end do
          do i = 1, lm
            call expect_toeplitz_nu0(m(i), G2(1, 1), gsym2, E2(i))
          end do
          deallocate(gsym2)
        end if
      end if
      if (dcca) then
        call is_toeplitz_mat(nG(3), G12, toep12)
        if (toep12) then
          allocate(gsym12(max(1, mmax - 1)))
          do h = 1, nG(3) - 1
            if (h <= mmax - 1) gsym12(h) = G12(h + 1, 1) + G12(1, h + 1)
          end do
          do i = 1, lm
            call expect_toeplitz_nu0(m(i), G12(1, 1), gsym12, E12(i))
          end do
          deallocate(gsym12)
        end if
      end if
    end if

    ! (2) General O(m^2) trace fallback for v > 0 or non-Toeplitz G
    need_K = (dfa1 .and. .not. toep1) .or. (dfa2 .and. .not. toep2) .or. (dcca .and. .not. toep12)
    if (need_K) then
      do i = 1, lm
        allocate(K(m(i) + 1, m(i) + 1))
        call Kmatrix_mod(m(i), v, K)
        if (dfa1 .and. .not. toep1) call Em_mod(m(i), K, G1(1:m(i)+1, 1:m(i)+1), E1(i))
        if (dfa2 .and. .not. toep2) call Em_mod(m(i), K, G2(1:m(i)+1, 1:m(i)+1), E2(i))
        if (dcca .and. .not. toep12) call Em_mod(m(i), K, G12(1:m(i)+1, 1:m(i)+1), E12(i))
        deallocate(K)
      end do
    end if

    ! (3) Theoretical correlation rho_E(m)
    rhos = 0.0_dp
    if (dfa1 .and. dfa2 .and. dcca) rhos = E12 / sqrt(E1 * E2)
    return
  end subroutine Expectms_mod

  !-----------------------------------------------------------------------------
  ! Covamh: computes lag-h autocovariance of F^2_DFA(m) or F_DCCA(m) without
  ! constructing Kkron, contracting directly with the fixed (m+1) x (m+1)
  ! kernel K_{m+1} via Eq. (eq:Epsbox) and Lemma lemma:varianceX(i) of Paper 2.
  !   Input : m       - window scale parameter
  !           mm      - total span length (m+1)*(h+1) - m*h*overlap
  !           K       - fluctuation kernel K_{m+1}
  !           G1, G2  - cross-block covariance submatrices of size (m+1) x (m+1)
  !           nr12    - 0 for DFA (uses p3 = p2), or mm for DCCA
  !           G12     - full cross-covariance matrix (mm x mm) when nr12 > 0
  !           has_cum - .true. if 4th-order cumulant array Cum is supplied
  !           nrc     - dimension of Cum (mm*mm when has_cum)
  !           Cum     - 4th-order cumulant matrix
  !   Output: cova    - Cov(F_m(0), F_m(h))
  !-----------------------------------------------------------------------------
  subroutine Covamh(m, mm, K, G1, G2, nr12, G12, has_cum, nrc, Cum, cova)
    integer, intent(in) :: m, mm, nrc, nr12
    logical, intent(in) :: has_cum
    real(dp), intent(in) :: K(m+1, m+1), G1(m+1, m+1), G2(m+1, m+1)
    real(dp), intent(in) :: G12(max(1, nr12), max(1, nr12))
    real(dp), intent(in) :: Cum(max(nrc, 1), max(nrc, 1))
    real(dp), intent(out) :: cova
    real(dp) :: p1, p2, p3, inner
    real(dp) :: KG1(m+1, m+1), KG2(m+1, m+1)
    real(dp) :: KG12a(m+1, m+1), KG12b(m+1, m+1)
    integer :: i, j, r, s, u, v, offset, ir_base, is_base

    ! (1) Fourth-order cumulant contraction p1 = sum K_{rs} K_{uv} cum(...)
    p1 = 0.0_dp
    if (has_cum) then
      offset = mm - (m + 1)
      do r = 2, m + 1
        ir_base = (r - 1) * mm + offset
        do s = 2, m + 1
          is_base = (s - 1) * mm + offset
          inner = 0.0_dp
          do v = 2, m + 1
            do u = 2, m + 1
              inner = inner + K(u, v) * Cum(is_base + v, ir_base + u)
            end do
          end do
          p1 = p1 + K(r, s) * inner
        end do
      end do
    end if

    ! (2) Second-order trace term p2 = tr((K G1) (K G2))
    p2 = 0.0_dp
    KG1 = matmul(K, G1)
    KG2 = matmul(K, G2)
    do j = 1, m + 1
      do i = 1, m + 1
        p2 = p2 + KG1(i, j) * KG2(j, i)
      end do
    end do

    ! (3) Cross-covariance trace term p3 (equals p2 for univariate DFA)
    if (nr12 > 0) then
      KG12a = matmul(K, G12(1:m+1, nr12-m:nr12))
      KG12b = matmul(K, G12(nr12-m:nr12, 1:m+1))
      p3 = 0.0_dp
      do j = 1, m + 1
        do i = 1, m + 1
          p3 = p3 + KG12a(i, j) * KG12b(j, i)
        end do
      end do
    else
      p3 = p2
    end if

    cova = (p1 + p2 + p3) / (dble(m) * dble(m))
    return
  end subroutine Covamh

  !-----------------------------------------------------------------------------
  ! CovFms_mod: computes lag-h autocovariance matrices of F^2_DFA(m) and
  ! F_DCCA(m) over vectors of window scales m(1:lm) and lags h(1:lh).
  !   Input : lm, m, v, lh, h, overlap, nrG, ncG, G1, G2, G12, nrC, idC,
  !           Cum1, Cum2, Cum12, nrCov, ncCov, idCov
  !   Output: covdfa1, covdfa2, covdcca
  !-----------------------------------------------------------------------------
  subroutine CovFms_mod(lm, m, v, lh, h, overlap, nrG, ncG, G1, G2, G12, nrC, idC, &
                        Cum1, Cum2, Cum12, nrCov, ncCov, idCov, covdfa1, covdfa2, covdcca)
    integer, intent(in) :: lm, lh, v, overlap, m(lm), h(lh), idC(3), idCov(3)
    integer, intent(in) :: nrG(3), ncG(3), nrC(3), nrCov(3), ncCov(3)
    real(dp), intent(in) :: G1(nrG(1), ncG(1)), G2(nrG(2), ncG(2)), G12(nrG(3), ncG(3))
    real(dp), intent(in) :: Cum1(nrC(1), nrC(1)), Cum2(nrC(2), nrC(2)), Cum12(nrC(3), nrC(3))
    real(dp), intent(out) :: covdfa1(nrCov(1), ncCov(1)), covdfa2(nrCov(2), ncCov(2))
    real(dp), intent(out) :: covdcca(nrCov(3), ncCov(3))
    real(dp), allocatable :: K(:,:)
    integer :: mm, im, ih, mi, hi
    logical :: has_cum(3), dfa1, dfa2, dcca

    covdfa1 = 0.0_dp
    covdfa2 = 0.0_dp
    covdcca = 0.0_dp
    dfa1 = (idCov(1) == 1)
    dfa2 = (idCov(2) == 1)
    dcca = (idCov(3) == 1)

    has_cum(1) = (idC(1) == 1) .and. dfa1
    has_cum(2) = (idC(2) == 1) .and. dfa2
    has_cum(3) = (idC(3) == 1) .and. dcca

    do im = 1, lm
      mi = m(im)
      allocate(K(mi+1, mi+1))
      call Kmatrix_mod(mi, v, K)

      do ih = 1, lh
        hi = h(ih)
        mm = (mi + 1) * (hi + 1) - mi * hi * overlap

        if (dfa1) then
          call Covamh(mi, mm, K, G1(1:mi+1, mm-mi:mm), &
            transpose(G1(1:mi+1, mm-mi:mm)), 0, G1(1:1, 1:1), has_cum(1), nrC(1), Cum1, covdfa1(im, ih))
        end if
        if (dfa2) then
          call Covamh(mi, mm, K, G2(1:mi+1, mm-mi:mm), &
            transpose(G2(1:mi+1, mm-mi:mm)), 0, G2(1:1, 1:1), has_cum(2), nrC(2), Cum2, covdfa2(im, ih))
        end if
        if (dcca) then
          call Covamh(mi, mm, K, G1(1:mi+1, mm-mi:mm), &
            transpose(G2(1:mi+1, mm-mi:mm)), mm, G12(1:mm, 1:mm), has_cum(3), nrC(3), Cum12, covdcca(im, ih))
        end if
      end do

      deallocate(K)
    end do
    return
  end subroutine CovFms_mod

end module dcca_expectation
