!-------------------------------------------------------------------------------
! DCCA: Asymptotic limits of F^2_DFA(m), F_DCCA(m), and rho_DCCA(m).
!
! Implements:
!   - Exact cancellation-free C_nu(d1, d2) for detrending order nu >= 0 and
!     d1 + d2 > -1 via shifted Legendre expansion of the kernel Phi_nu(u).
!   - Analytical tail-corrected constants for the antipersistent regime
!     d1 + d2 < -1 and logarithmic scaling at the boundary d1 + d2 = -1.
!   - Full asymptotic limits across all d1, d2 in (-1, 1/2).
!
! References:
!   Prass, T.S. and Pumi, G. (2021). On the behavior of the DFA and DCCA in
!   trend-stationary processes. Journal of Multivariate Analysis, 182, 104703.
!   Paper 2: Theorem 1 / Eq. (C_nu) and antipersistent regime analysis.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------
module dcca_asymptotics
  use dcca_kinds, only: dp, pi
  use dcca_arfima, only: arfimaccf_mod
  implicit none
  private
  public :: cfuncnu_mod, fdlim_mod

contains

  !-----------------------------------------------------------------------------
  ! gl_nodes_weights: computes the n-point Gauss-Legendre quadrature nodes and
  ! weights on [-1, 1] via Newton iteration on P_n(z) = 0.
  !   Input : n    - number of quadrature points
  !   Output: x(n) - symmetric quadrature nodes in [-1, 1]
  !           w(n) - corresponding quadrature weights
  !-----------------------------------------------------------------------------
  subroutine gl_nodes_weights(n, x, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), w(n)
    integer :: i, j, m, iter
    real(dp) :: z, z1, p1, p2, p3, pp

    m = (n + 1) / 2
    do i = 1, m
      z = cos(pi * (dble(i) - 0.25_dp) / (dble(n) + 0.5_dp))
      do iter = 1, 100
        p1 = 1.0_dp
        p2 = 0.0_dp
        do j = 1, n
          p3 = p2
          p2 = p1
          p1 = ((2.0_dp * dble(j) - 1.0_dp) * z * p2 - (dble(j) - 1.0_dp) * p3) / dble(j)
        end do
        pp = dble(n) * (z * p1 - p2) / (z * z - 1.0_dp)
        z1 = z
        z = z1 - p1 / pp
        if (abs(z - z1) <= 1.0e-15_dp) exit
      end do
      x(i) = -z
      x(n + 1 - i) = z
      w(i) = 2.0_dp / ((1.0_dp - z * z) * pp * pp)
      w(n + 1 - i) = w(i)
    end do
    return
  end subroutine gl_nodes_weights

  !-----------------------------------------------------------------------------
  ! eval_shifted_legendre: evaluates orthonormal shifted Legendre polynomials
  ! \tilde{L}_0(x), ..., \tilde{L}_{deg}(x) on [0, 1].
  !   Input : deg          - maximum polynomial degree
  !           x            - evaluation point in [0, 1]
  !   Output: vals(0:deg)  - values \tilde{L}_k(x) for k = 0, ..., deg
  !-----------------------------------------------------------------------------
  subroutine eval_shifted_legendre(deg, x, vals)
    integer, intent(in) :: deg
    real(dp), intent(in) :: x
    real(dp), intent(out) :: vals(0:deg)
    real(dp) :: t
    integer :: k

    t = 2.0_dp * x - 1.0_dp
    vals(0) = 1.0_dp
    if (deg >= 1) vals(1) = t
    do k = 1, deg - 1
      vals(k + 1) = ((2.0_dp * dble(k) + 1.0_dp) * t * vals(k) - dble(k) * vals(k - 1)) / dble(k + 1)
    end do
    do k = 0, deg
      vals(k) = sqrt(2.0_dp * dble(k) + 1.0_dp) * vals(k)
    end do
    return
  end subroutine eval_shifted_legendre

  !-----------------------------------------------------------------------------
  ! phi_nu_legendre_coeffs: computes the exact shifted Legendre expansion
  ! coefficients alpha_0, ..., alpha_{2*nu+3} of the detrending kernel
  ! Phi_nu(u) on [0, 1] using exact Gauss-Legendre quadrature.
  !   Input : nu                 - detrending polynomial degree (nu >= 0)
  !   Output: alpha(0:2*nu+3)    - shifted Legendre coefficients of Phi_nu(u)
  !-----------------------------------------------------------------------------
  subroutine phi_nu_legendre_coeffs(nu, alpha)
    integer, intent(in) :: nu
    real(dp), intent(out) :: alpha(0:2*nu+3)
    integer :: deg, nq_out, nq_in, q, j, k, r
    real(dp), allocatable :: xq(:), wq(:), tj(:), wtj(:)
    real(dp), allocatable :: kx(:), kxu(:), lu(:)
    real(dp) :: u_q, w_q, x_j, w_j, phi_val, inner_sum

    deg = 2 * nu + 3
    nq_out = 2 * nu + 4
    nq_in = nu + 2

    allocate(xq(nq_out), wq(nq_out), tj(nq_in), wtj(nq_in))
    allocate(kx(0:nu+1), kxu(0:nu+1), lu(0:deg))

    call gl_nodes_weights(nq_out, xq, wq)
    call gl_nodes_weights(nq_in, tj, wtj)

    alpha = 0.0_dp
    do q = 1, nq_out
      u_q = 0.5_dp * (1.0_dp + xq(q))
      w_q = 0.5_dp * wq(q)

      phi_val = 0.0_dp
      do j = 1, nq_in
        x_j = 0.5_dp * (1.0_dp - u_q) * (1.0_dp + tj(j))
        w_j = 0.5_dp * (1.0_dp - u_q) * wtj(j)
        call eval_shifted_legendre(nu + 1, x_j, kx)
        call eval_shifted_legendre(nu + 1, x_j + u_q, kxu)
        inner_sum = 0.0_dp
        do k = 0, nu + 1
          inner_sum = inner_sum + kx(k) * kxu(k)
        end do
        phi_val = phi_val + w_j * inner_sum
      end do

      call eval_shifted_legendre(deg, u_q, lu)
      do r = 0, deg
        alpha(r) = alpha(r) + w_q * phi_val * lu(r)
      end do
    end do

    deallocate(xq, wq, tj, wtj, kx, kxu, lu)
    return
  end subroutine phi_nu_legendre_coeffs

  !-----------------------------------------------------------------------------
  ! eval_cfunc_nu: evaluates the cancellation-free asymptotic constant
  ! C_nu(d1, d2) for detrending order nu >= 0 and d1 + d2 > -1.
  !   Input : nu, d1, d2
  !   Output: cval - C_nu(d1, d2)
  !   Details: Uses the closed form for nu = 0; for nu > 0, evaluates the
  !     integral int_0^1 u^{1+d1+d2} Phi_nu(u) du termwise via the closed-form
  !     moments I_r(s) of shifted Legendre polynomials and removes the removable
  !     singularity at d1 + d2 = 0 with a smooth sinc expansion.
  !-----------------------------------------------------------------------------
  subroutine eval_cfunc_nu(nu, d1, d2, cval)
    integer, intent(in) :: nu
    real(dp), intent(in) :: d1, d2
    real(dp), intent(out) :: cval
    real(dp), parameter :: inv15 = 1.0_dp / 15.0_dp
    real(dp) :: z, diff_d, s, ir, inu, sinc_val
    real(dp), allocatable :: alpha(:)
    integer :: deg, r

    z = d1 + d2
    diff_d = d1 - d2

    ! (1) Closed-form expression for linear detrending (nu = 0)
    if (nu == 0) then
      if (abs(z) <= 1.0e-12_dp) then
        cval = inv15 * cos(pi * diff_d / 2.0_dp)
      else
        cval = 2.0_dp * (4.0_dp + z) * (1.0_dp - z) / &
          (gamma(6.0_dp + z) * cos(pi * z / 2.0_dp)) * cos(pi * diff_d / 2.0_dp)
      end if
      return
    end if

    ! (2) Exact shifted Legendre moment recursion for nu >= 1
    s = 1.0_dp + z
    deg = 2 * nu + 3
    allocate(alpha(0:deg))
    call phi_nu_legendre_coeffs(nu, alpha)

    ir = 1.0_dp / (s + 1.0_dp)
    inu = alpha(0) * ir
    do r = 1, deg
      ir = ir * (s - dble(r) + 1.0_dp) / (s + dble(r) + 1.0_dp)
      inu = inu + alpha(r) * sqrt(2.0_dp * dble(r) + 1.0_dp) * ir
    end do
    deallocate(alpha)

    ! (3) Smooth evaluation of sin(pi*z/2) / (pi*z/2) near z = 0
    if (abs(z) <= 1.0e-8_dp) then
      sinc_val = 1.0_dp - (pi * z / 2.0_dp)**2 / 6.0_dp
    else
      sinc_val = sin(pi * z / 2.0_dp) / (pi * z / 2.0_dp)
    end if

    cval = (inu / s) * sinc_val * gamma(1.0_dp - z) * cos(pi * diff_d / 2.0_dp)
    return
  end subroutine eval_cfunc_nu

  !-----------------------------------------------------------------------------
  ! cfuncnu_mod: vectorized wrapper around eval_cfunc_nu.
  !   Input : nu, n, d1(n), d2(n)
  !   Output: out(n)
  !-----------------------------------------------------------------------------
  subroutine cfuncnu_mod(nu, n, d1, d2, out)
    integer, intent(in) :: nu, n
    real(dp), intent(in) :: d1(n), d2(n)
    real(dp), intent(out) :: out(n)
    integer :: i

    do i = 1, n
      call eval_cfunc_nu(nu, d1(i), d2(i), out(i))
    end do
    return
  end subroutine cfuncnu_mod

  !-----------------------------------------------------------------------------
  ! eval_neg_regime_const: evaluates the constant asymptotic limit
  !   -0.5 * sum_{h=1}^infty h * [gamma_{12}(-h) + gamma_{12}(h)]
  ! for the strongly antipersistent regime d1 + d2 < -1, combining exact/truncated
  ! CCF terms up to hmax = 2000 with an analytical asymptotic power-law tail
  ! correction beyond hmax + 0.5.
  !   Input : d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, tau12, uni
  !   Output: cval - asymptotic constant limit (independent of m and nu)
  !-----------------------------------------------------------------------------
  subroutine eval_neg_regime_const(d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                                   tau12, uni, cval)
    integer, intent(in) :: p1, q1, p2, q2
    logical, intent(in) :: uni
    real(dp), intent(in) :: d1, d2, tau12
    real(dp), intent(in) :: phi1(0:p1), theta1(0:q1), phi2(0:p2), theta2(0:q2)
    real(dp), intent(out) :: cval
    integer, parameter :: hmax = 2000, trunc = 10000
    real(dp), allocatable :: ccf(:)
    real(dp) :: psum, psi_kl, s_eps, c_kl, s, tail
    integer :: h, uni_int

    if (abs(tau12) <= tiny(1.0_dp)) then
      cval = 0.0_dp
      return
    end if

    allocate(ccf(-hmax:hmax))
    uni_int = merge(1, 0, uni)
    call arfimaccf_mod(hmax, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                       tau12, trunc, uni_int, ccf)

    psum = 0.0_dp
    do h = 1, hmax
      psum = psum + dble(h) * (ccf(-h) + ccf(h))
    end do
    psum = -0.5_dp * psum
    deallocate(ccf)

    psi_kl = sum(theta1) * sum(theta2) / (sum(phi1) * sum(phi2))
    s_eps = tau12 * psi_kl
    c_kl = ((sin(pi * d1) + sin(pi * d2)) / pi) * gamma(1.0_dp - d1 - d2) * s_eps
    s = d1 + d2 + 1.0_dp
    tail = (c_kl / (2.0_dp * s)) * (dble(hmax) + 0.5_dp)**s
    cval = psum + tail
    return
  end subroutine eval_neg_regime_const

  !-----------------------------------------------------------------------------
  ! fdconstants: computes the asymptotic constant C_nu(d1, d2) (or -sin(pi*d1)/pi
  ! at the boundary d1 + d2 = -1), Psi_ik, and updates m in-place with m^{d1+d2+1}
  ! or log(m) when d1 + d2 >= -1.
  !   Input : lm, m(lm), nu, update, d1..theta1, d2..theta2
  !   Output: m(lm) (updated scaling when update=.true.), cik, Psi_ik
  !-----------------------------------------------------------------------------
  subroutine fdconstants(lm, m, nu, update, d1, p1, phi1, q1, theta1, &
                         d2, p2, phi2, q2, theta2, cik, Psi_ik)
    integer, intent(in) :: lm, nu, p1, p2, q1, q2
    real(dp), intent(inout) :: m(lm)
    logical, intent(in) :: update
    real(dp), intent(in) :: d1, d2, phi1(0:p1), phi2(0:p2), theta1(0:q1), theta2(0:q2)
    real(dp), intent(out) :: cik, Psi_ik
    real(dp) :: sum_d, s

    Psi_ik = sum(theta1) * sum(theta2) / (sum(phi1) * sum(phi2))
    sum_d = d1 + d2
    s = sum_d + 1.0_dp

    if (s > 1.0e-12_dp) then
      call eval_cfunc_nu(nu, d1, d2, cik)
      if (update .and. abs(sum_d) > tiny(1.0_dp)) m = m**s
    else if (abs(s) <= 1.0e-12_dp) then
      cik = -sin(pi * d1) / pi
      if (update) m = log(m)
    else
      cik = 0.0_dp
      if (update) m = 1.0_dp
    end if
    return
  end subroutine fdconstants

  !-----------------------------------------------------------------------------
  ! fdlim_mod: computes asymptotic limits of F^2_DFA(m), F_DCCA(m), and
  ! rho_DCCA(m) across all stationary regimes d1, d2 in (-1, 1/2):
  !   (a) d_k + d_l > -1: power-law scaling m^{d_k + d_l + 1} with C_nu(d_k, d_l)
  !   (b) d_k + d_l = -1: logarithmic scaling log(m) with -sin(pi * d_k) / pi
  !   (c) d_k + d_l < -1: finite constant limit via eval_neg_regime_const
  ! In rho_DCCA, returns 0 whenever sign(d1 + 1/2) /= sign(d2 + 1/2).
  !   Input : taus(3), d1..theta1, d2..theta2, nm, m(nm), nu, nlim(3), idlim(4)
  !   Output: lim1, lim2, lim12, rholim
  !-----------------------------------------------------------------------------
  subroutine fdlim_mod(taus, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                       nm, m, nu, nlim, idlim, lim1, lim2, lim12, rholim)
    integer, intent(in) :: nm, nu, p1, p2, q1, q2, m(nm), idlim(4), nlim(3)
    real(dp), intent(in) :: taus(3), d1, d2, phi1(0:p1), phi2(0:p2), theta1(0:q1), theta2(0:q2)
    real(dp), intent(out) :: lim1(nlim(1)), lim2(nlim(2)), lim12(nlim(3)), rholim
    real(dp) :: Cik(3), Psi_ik(3), Cval(3), rho_eps, h1, h2
    integer :: sgn1, sgn2
    logical :: dfa1, dfa2, dcca, rho

    dfa1 = (idlim(1) == 1)
    dfa2 = (idlim(2) == 1)
    dcca = (idlim(3) == 1)
    rho = (idlim(4) == 1)

    if (dfa1) lim1 = dble(m)
    if (dfa1 .or. rho) then
      if (2.0_dp * d1 + 1.0_dp < -1.0e-12_dp) then
        Psi_ik(1) = (sum(theta1) / sum(phi1))**2
        call eval_neg_regime_const(d1, p1, phi1, q1, theta1, d1, p1, phi1, q1, theta1, &
                                   taus(1), .true., Cval(1))
        if (dfa1) lim1 = Cval(1)
      else
        call fdconstants(nlim(1), lim1, nu, dfa1, d1, p1, phi1, q1, theta1, &
                         d1, p1, phi1, q1, theta1, Cik(1), Psi_ik(1))
        Cval(1) = Cik(1) * Psi_ik(1) * taus(1)
        if (dfa1) lim1 = Cval(1) * lim1
      end if
    end if

    if (dfa2) lim2 = dble(m)
    if (dfa2 .or. rho) then
      if (2.0_dp * d2 + 1.0_dp < -1.0e-12_dp) then
        Psi_ik(2) = (sum(theta2) / sum(phi2))**2
        call eval_neg_regime_const(d2, p2, phi2, q2, theta2, d2, p2, phi2, q2, theta2, &
                                   taus(2), .true., Cval(2))
        if (dfa2) lim2 = Cval(2)
      else
        call fdconstants(nlim(2), lim2, nu, dfa2, d2, p2, phi2, q2, theta2, &
                         d2, p2, phi2, q2, theta2, Cik(2), Psi_ik(2))
        Cval(2) = Cik(2) * Psi_ik(2) * taus(2)
        if (dfa2) lim2 = Cval(2) * lim2
      end if
    end if

    if (abs(taus(3)) <= tiny(1.0_dp)) then
      lim12 = 0.0_dp
      rholim = 0.0_dp
      return
    end if

    if (dcca) lim12 = dble(m)
    if (dcca .or. rho) then
      if (d1 + d2 + 1.0_dp < -1.0e-12_dp) then
        Psi_ik(3) = sum(theta1) * sum(theta2) / (sum(phi1) * sum(phi2))
        call eval_neg_regime_const(d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                                   taus(3), .false., Cval(3))
        if (dcca) lim12 = Cval(3)
      else
        call fdconstants(nlim(3), lim12, nu, dcca, d1, p1, phi1, q1, theta1, &
                         d2, p2, phi2, q2, theta2, Cik(3), Psi_ik(3))
        Cval(3) = Cik(3) * Psi_ik(3) * taus(3)
        if (dcca) lim12 = Cval(3) * lim12
      end if
    end if

    if (.not. rho) return

    if (abs(Psi_ik(3)) <= tiny(1.0_dp)) then
      rholim = 0.0_dp
      return
    end if

    h1 = d1 + 0.5_dp
    h2 = d2 + 0.5_dp
    sgn1 = merge(0, merge(1, -1, h1 > 0.0_dp), abs(h1) <= 1.0e-12_dp)
    sgn2 = merge(0, merge(1, -1, h2 > 0.0_dp), abs(h2) <= 1.0e-12_dp)

    if (sgn1 /= sgn2) then
      rholim = 0.0_dp
      return
    end if

    rho_eps = taus(3) / sqrt(taus(1) * taus(2))
    if (sgn1 == 1) then
      rholim = (Cik(3) / sqrt(Cik(1) * Cik(2))) * sign(1.0_dp, Psi_ik(3)) * rho_eps
    else if (sgn1 == 0) then
      rholim = sign(1.0_dp, Psi_ik(3)) * rho_eps
    else
      rholim = Cval(3) / sqrt(Cval(1) * Cval(2))
    end if
    return
  end subroutine fdlim_mod

end module dcca_asymptotics
