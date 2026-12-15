!-------------------------------------------------------------------------------
! DCCA: ARFIMA(p, d, q) series expansions, simulation, and cross-covariances.
!
! Provides MA(infinity) representations, exact Pi(l1, l2) coefficients for
! d1, d2 in (-1, 1/2), fast FFT/direct simulation, and closed-form or truncated
! cross-covariance functions for stationary bivariate ARFIMA processes.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_arfima
  use dcca_kinds, only: dp
  use dcca_fft, only: fft_radix2
  implicit none
  private
  public :: coeffspsik_mod, PiValues_mod, arfimaSimRep_mod, arfimaSim_mod, &
            arfimaccf_mod

contains

  !-----------------------------------------------------------------------------
  ! coeffspik: computes coefficients pi_j of (1 - z)^{-d} = sum_{j>=0} pi_j z^j.
  !   Input : d, trunc
  !   Output: pik(0:trunc)
  !-----------------------------------------------------------------------------
  subroutine coeffspik(d, trunc, pik)
    integer, intent(in) :: trunc
    real(dp), intent(in) :: d
    real(dp), intent(out) :: pik(0:trunc)
    integer :: j

    pik = 0.0_dp
    pik(0) = 1.0_dp
    if (abs(d) > tiny(1.0_dp)) then
      do j = 1, trunc
        pik(j) = pik(j - 1) * (dble(j) - 1.0_dp + d) / dble(j)
      end do
    end if
    return
  end subroutine coeffspik

  !-----------------------------------------------------------------------------
  ! coeffspsik_mod: computes Wold MA(infinity) coefficients psi_j of
  ! psi(z) = [theta(z) / phi(z)] * (1 - z)^{-d} up to lag trunc.
  !   Input : trunc, d, p, phi(0:p), q, theta(0:q)
  !   Output: psik(0:trunc)
  !-----------------------------------------------------------------------------
  subroutine coeffspsik_mod(trunc, d, p, phi, q, theta, psik)
    integer, intent(in) :: trunc, p, q
    real(dp), intent(in) :: d
    real(dp), intent(in) :: phi(0:p), theta(0:q)
    real(dp), intent(out) :: psik(0:trunc)
    real(dp) :: pik(0:trunc)
    integer :: i, j

    psik = 0.0_dp
    psik(0) = 1.0_dp

    if (p == 0 .and. q == 0 .and. abs(d) <= tiny(1.0_dp)) return

    if (p == 0 .and. q == 0) then
      call coeffspik(d, trunc, psik)
      return
    end if

    if (abs(d) <= tiny(1.0_dp)) then
      psik(0:q) = theta
    else
      call coeffspik(d, trunc, pik)
      psik = pik
      do j = 1, q
        do i = 1, j
          psik(j) = psik(j) + theta(i) * pik(j - i)
        end do
      end do
      do j = q + 1, trunc
        do i = 1, q
          psik(j) = psik(j) + theta(i) * pik(j - i)
        end do
      end do
    end if

    if (p == 0) return

    do j = 1, p
      do i = 1, j
        psik(j) = psik(j) - phi(i) * psik(j - i)
      end do
    end do
    do j = p + 1, trunc
      do i = 1, p
        psik(j) = psik(j) - phi(i) * psik(j - i)
      end do
    end do
    return
  end subroutine coeffspsik_mod

  !-----------------------------------------------------------------------------
  ! PiValues_mod: recursively computes Pi(l1, 0) (column 1) and Pi(0, l2)
  ! (column 2) for stationary fractional orders d1, d2 in (-1, 1/2).
  !   Input : d1, d2, ell1, ell2
  !   Output: Pi_ik(0:max(ell1, ell2), 2)
  !-----------------------------------------------------------------------------
  subroutine PiValues_mod(d1, d2, ell1, ell2, Pi_ik)
    real(dp), intent(in) :: d1, d2
    integer, intent(in) :: ell1, ell2
    real(dp), intent(out) :: Pi_ik(0:max(ell1, ell2), 2)
    integer :: i, l1, l2
    logical :: dequal

    Pi_ik = 0.0_dp

    if (abs(d1) <= tiny(1.0_dp) .and. abs(d2) <= tiny(1.0_dp)) then
      Pi_ik(0, 1:2) = 1.0_dp
      return
    else
      Pi_ik(0, 1:2) = gamma(1.0_dp - d1 - d2) / (gamma(1.0_dp - d1) * gamma(1.0_dp - d2))
    end if

    dequal = (abs(d1 - d2) <= tiny(1.0_dp))
    if (dequal) then
      l1 = max(ell1, ell2)
      l2 = 0
    else
      l1 = ell1
      l2 = ell2
    end if

    if (abs(d1) > tiny(1.0_dp)) then
      do i = 1, l1
        Pi_ik(i, 1) = Pi_ik(i - 1, 1) * (dble(i) - 1.0_dp + d1) / (dble(i) - d2)
      end do
    end if

    if (dequal) then
      Pi_ik(:, 2) = Pi_ik(:, 1)
      return
    end if

    if (abs(d2) > tiny(1.0_dp)) then
      do i = 1, l2
        Pi_ik(i, 2) = Pi_ik(i - 1, 2) * (dble(i) - 1.0_dp + d2) / (dble(i) - d1)
      end do
    end if
    return
  end subroutine PiValues_mod

  !-----------------------------------------------------------------------------
  ! arfimaSimRep_mod: simulates an ARFIMA(p,d,q) series given innovations eps
  ! and Wold coefficients psi. Uses direct O(n * trunc) convolution for small
  ! inputs and radix-2 FFT linear convolution otherwise.
  !   Input : n, trunc, eps(-trunc:n), psi(0:trunc)
  !   Output: x(n)
  !-----------------------------------------------------------------------------
  subroutine arfimaSimRep_mod(n, x, trunc, eps, psi)
    integer, intent(in) :: n, trunc
    real(dp), intent(in) :: eps(-trunc:n), psi(0:trunc)
    real(dp), intent(out) :: x(n)
    integer :: t, j, nfft
    complex(dp), allocatable :: za(:), zb(:)

    ! (1) Direct convolution when trunc is small or n * (trunc + 1) <= 8192
    if (trunc <= 64 .or. dble(n) * dble(trunc + 1) <= 8192.0_dp) then
      do t = 1, n
        x(t) = 0.0_dp
        do j = 0, trunc
          x(t) = x(t) + psi(j) * eps(t - j)
        end do
      end do
      return
    end if

    ! (2) Zero-padded radix-2 FFT linear convolution:
    !     za(0:n+trunc-1) <- eps(1-trunc:n), zb(0:trunc) <- psi(0:trunc),
    !     so x(t) = sum_{j=0}^{trunc} psi(j)*eps(t-j) = Re(za(trunc+t-1)).
    nfft = 1
    do while (nfft < n + trunc)
      nfft = nfft * 2
    end do

    allocate(za(0:nfft-1), zb(0:nfft-1))
    za = cmplx(0.0_dp, 0.0_dp, kind = dp)
    zb = cmplx(0.0_dp, 0.0_dp, kind = dp)
    za(0:n+trunc-1) = cmplx(eps(1-trunc:n), 0.0_dp, kind = dp)
    zb(0:trunc) = cmplx(psi(0:trunc), 0.0_dp, kind = dp)

    call fft_radix2(nfft, za, .false.)
    call fft_radix2(nfft, zb, .false.)
    za = za * zb
    call fft_radix2(nfft, za, .true.)

    x(1:n) = real(za(trunc:trunc+n-1), kind = dp)
    deallocate(za, zb)
    return
  end subroutine arfimaSimRep_mod

  !-----------------------------------------------------------------------------
  ! arfimaSim_mod: simulates an ARFIMA(p,d,q) series given d, phi, theta, and
  ! innovations eps.
  !   Input : n, d, p, phi(0:p), q, theta(0:q), trunc, eps(-trunc:n)
  !   Output: x(n)
  !-----------------------------------------------------------------------------
  subroutine arfimaSim_mod(n, x, d, p, phi, q, theta, trunc, eps)
    integer, intent(in) :: n, p, q, trunc
    real(dp), intent(in) :: d, phi(0:p), theta(0:q), eps(-trunc:n)
    real(dp), intent(out) :: x(n)
    real(dp) :: psi(0:trunc)

    call coeffspsik_mod(trunc, d, p, phi, q, theta, psi)
    call arfimaSimRep_mod(n, x, trunc, eps, psi)
    return
  end subroutine arfimaSim_mod

  !-----------------------------------------------------------------------------
  ! arfimaccf_arma_max11: closed-form cross-covariance function for two ARMA
  ! processes of order at most (1, 1).
  !   Input : hmax, p1, phi1, q1, theta1, p2, phi2, q2, theta2, tau12, uni
  !   Output: ccf(-hmax:hmax) where ccf(h) = E(X_{1,t} X_{2,t+h})
  !   Details: Uses polynomial convention phi_k(z) = 1 + phi_k(1)*z, so
  !     phi_k(1) = -phi_{k,1} in standard Box-Jenkins notation.
  !-----------------------------------------------------------------------------
  subroutine arfimaccf_arma_max11(hmax, p1, phi1, q1, theta1, p2, phi2, q2, theta2, tau12, uni, ccf)
    integer, intent(in) :: hmax, p1, q1, p2, q2
    real(dp), intent(in) :: phi1(0:p1), theta1(0:q1), phi2(0:p2), theta2(0:q2), tau12
    logical, intent(in) :: uni
    real(dp), intent(out) :: ccf(-hmax:hmax)
    integer :: h
    real(dp) :: num, deno
    logical :: p1_gt0, p2_gt0, q1_gt0, q2_gt0

    ccf = 0.0_dp
    if (abs(tau12) <= tiny(1.0_dp)) return

    p1_gt0 = (p1 > 0)
    p2_gt0 = (p2 > 0)
    q1_gt0 = (q1 > 0)
    q2_gt0 = (q2 > 0)

    ! (1) Lag-0 covariance E(X_{1,t} X_{2,t})
    num = 1.0_dp
    deno = 1.0_dp
    if (p1_gt0 .and. q2_gt0) num = num - phi1(1) * theta2(1)
    if (p2_gt0 .and. q1_gt0) num = num - phi2(1) * theta1(1)
    if (q1_gt0 .and. q2_gt0) num = num + theta1(1) * theta2(1)
    if (p1_gt0 .and. p2_gt0) deno = deno - phi1(1) * phi2(1)

    ccf(0) = tau12 * num / deno
    if (hmax == 0) return

    ! (2) Positive lags h >= 1 follow the Yule-Walker recursion in phi2(1)
    if (q2_gt0) ccf(1) = ccf(1) + theta2(1) * tau12
    if (p2_gt0) then
      ccf(1) = ccf(1) - phi2(1) * ccf(0)
      do h = 2, hmax
        ccf(h) = -ccf(h - 1) * phi2(1)
      end do
    end if

    if (uni) then
      do h = 1, hmax
        ccf(-h) = ccf(h)
      end do
      return
    end if

    ! (3) Negative lags h <= -1 follow the Yule-Walker recursion in phi1(1)
    if (q1_gt0) ccf(-1) = ccf(-1) + theta1(1) * tau12
    if (p1_gt0) then
      ccf(-1) = ccf(-1) - phi1(1) * ccf(0)
      do h = 2, hmax
        ccf(-h) = -ccf(-h + 1) * phi1(1)
      end do
    end if
    return
  end subroutine arfimaccf_arma_max11

  !-----------------------------------------------------------------------------
  ! arfimaccf_p0: closed-form cross-covariance function for two
  ! ARFIMA(0, d_k, q_k) processes.
  !   Input : hmax, d1, q1, theta1, d2, q2, theta2, tau12, uni
  !   Output: ccf(-hmax:hmax) where ccf(h) = E(X_{1,t} X_{2,t+h})
  !-----------------------------------------------------------------------------
  subroutine arfimaccf_p0(hmax, d1, q1, theta1, d2, q2, theta2, tau12, uni, ccf)
    integer, intent(in) :: hmax, q1, q2
    real(dp), intent(in) :: d1, d2, tau12, theta1(0:q1), theta2(0:q2)
    logical, intent(in) :: uni
    real(dp), intent(out) :: ccf(-hmax:hmax)
    real(dp), allocatable :: Piik(:,:)
    integer :: h, h_end, j, ell1, ell2, offset, idx_end
    real(dp) :: term
    logical :: d1_zero, d2_zero

    d1_zero = abs(d1) <= tiny(1.0_dp)
    d2_zero = abs(d2) <= tiny(1.0_dp)

    ! (1) Fast path for pure MA processes (d1 = d2 = 0)
    if (d1_zero .and. d2_zero) then
      ccf = 0.0_dp
      j = min(q1, q2)
      ccf(0) = sum(theta1(0:j) * theta2(0:j))
      if (hmax == 0) then
        ccf(0) = tau12 * ccf(0)
        return
      end if

      h_end = min(q2, hmax)
      do h = 1, h_end
        idx_end = min(q1, q2 - h)
        do ell1 = 0, idx_end
          ccf(h) = ccf(h) + theta1(ell1) * theta2(ell1 + h)
        end do
      end do

      if (uni) then
        do h = 1, h_end
          ccf(-h) = ccf(h)
        end do
        ccf = tau12 * ccf
        return
      end if

      h_end = min(q1, hmax)
      do h = 1, h_end
        idx_end = min(q2, q1 - h)
        do ell2 = 0, idx_end
          ccf(-h) = ccf(-h) + theta1(ell2 + h) * theta2(ell2)
        end do
      end do
      ccf = tau12 * ccf
      return
    end if

    ! (2) General ARFIMA(0, d_k, q_k): compute Pi(l1, 0) and Pi(0, l2)
    ell1 = hmax + q2
    ell2 = hmax + q1
    allocate(Piik(0:max(ell1, ell2), 2))
    call PiValues_mod(d1, d2, ell1, ell2, Piik)

    ! (3) Accumulate positive lags h >= 0 by offset = ell1 - ell2:
    !     (a) offset > 0, (b) offset == 0, (c) offset < 0
    ccf = 0.0_dp
    do ell1 = 0, q1
      do ell2 = 0, q2
        term = theta1(ell1) * theta2(ell2)
        offset = ell1 - ell2
        if (offset > 0) then
          ! Case (a): ell1 > ell2
          if (d2_zero) cycle
          do h = 0, hmax
            ccf(h) = ccf(h) + term * Piik(h + offset, 2)
          end do
        else if (offset == 0) then
          ! Case (b): ell1 == ell2
          ccf(0) = ccf(0) + term * Piik(0, 1)
          if (d2_zero) cycle
          do h = 1, hmax
            ccf(h) = ccf(h) + term * Piik(h, 2)
          end do
        else
          ! Case (c): ell1 < ell2
          if (.not. d1_zero) then
            h_end = min(hmax, -offset - 1)
            do h = 0, h_end
              ccf(h) = ccf(h) + term * Piik(-offset - h, 1)
            end do
          end if
          if (-offset <= hmax) ccf(-offset) = ccf(-offset) + term * Piik(0, 1)
          if (.not. d2_zero) then
            do h = -offset + 1, hmax
              ccf(h) = ccf(h) + term * Piik(h + offset, 2)
            end do
          end if
        end if
      end do
    end do

    if (uni) then
      do h = 1, hmax
        ccf(-h) = ccf(h)
      end do
      ccf = tau12 * ccf
      return
    end if

    ! (4) Accumulate negative lags h <= -1 by offset = ell1 - ell2:
    !     (a) offset <= 0, (b) offset > 0
    do ell1 = 0, q1
      do ell2 = 0, q2
        term = theta1(ell1) * theta2(ell2)
        offset = ell1 - ell2
        if (offset <= 0) then
          ! Case (a): ell1 <= ell2
          if (d1_zero) cycle
          do h = 1, hmax
            ccf(-h) = ccf(-h) + term * Piik(h - offset, 1)
          end do
        else
          ! Case (b): ell1 > ell2
          if (.not. d2_zero) then
            h_end = min(hmax, offset - 1)
            do h = 1, h_end
              ccf(-h) = ccf(-h) + term * Piik(offset - h, 2)
            end do
          end if
          if (offset <= hmax) ccf(-offset) = ccf(-offset) + term * Piik(0, 1)
          if ((.not. d1_zero) .and. hmax > offset) then
            do h = offset + 1, hmax
              ccf(-h) = ccf(-h) + term * Piik(h - offset, 1)
            end do
          end if
        end if
      end do
    end do
    ccf = tau12 * ccf
    return
  end subroutine arfimaccf_p0

  !-----------------------------------------------------------------------------
  ! arfimaccf_mod: computes the cross-covariance function between two stationary
  ! ARFIMA processes, dispatching closed forms for p1=p2=0 or ARMA(<=1, <=1)
  ! and truncated Wold sums otherwise.
  !   Input : hmax, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2,
  !           tau12, trunc, uni (1 = univariate/symmetric, 0 = bivariate)
  !   Output: ccf(-hmax:hmax)
  !-----------------------------------------------------------------------------
  subroutine arfimaccf_mod(hmax, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                           tau12, trunc, uni, ccf)
    integer, intent(in) :: hmax, p1, q1, p2, q2, trunc, uni
    real(dp), intent(in) :: d1, d2, tau12
    real(dp), intent(in) :: phi1(0:p1), theta1(0:q1), phi2(0:p2), theta2(0:q2)
    real(dp), intent(out) :: ccf(-hmax:hmax)
    real(dp), allocatable :: psik1(:), psik2(:)
    integer :: h, j

    if (p1 == 0 .and. p2 == 0) then
      call arfimaccf_p0(hmax, d1, q1, theta1, d2, q2, theta2, tau12, uni == 1, ccf)
      return
    end if

    if (max(abs(d1), abs(d2)) <= tiny(1.0_dp) .and. max(p1, p2) < 2 .and. max(q1, q2) < 2) then
      call arfimaccf_arma_max11(hmax, p1, phi1, q1, theta1, p2, phi2, q2, theta2, tau12, uni == 1, ccf)
      return
    end if

    allocate(psik1(0:trunc), psik2(0:trunc))
    call coeffspsik_mod(trunc, d1, p1, phi1, q1, theta1, psik1)
    call coeffspsik_mod(trunc, d2, p2, phi2, q2, theta2, psik2)

    ccf = 0.0_dp
    do h = 0, hmax
      do j = 0, trunc - h
        ccf(h) = ccf(h) + psik1(j) * psik2(j + h)
      end do
    end do

    if (uni == 1) then
      do h = 1, hmax
        ccf(-h) = ccf(h)
      end do
      ccf = tau12 * ccf
      return
    end if

    do h = 1, hmax
      do j = 0, trunc - h
        ccf(-h) = ccf(-h) + psik1(j + h) * psik2(j)
      end do
    end do
    ccf = ccf * tau12
    return
  end subroutine arfimaccf_mod

end module dcca_arfima
