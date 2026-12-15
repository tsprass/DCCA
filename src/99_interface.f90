!-------------------------------------------------------------------------------
! DCCA: External Fortran entry points registered in src/DCCA_init.c.
!
! Each routine here is a thin non-module wrapper callable from R via .Fortran(),
! delegating directly to the corresponding module subroutine.
!
! Author:       Taiane Schaedler Prass
! Last updated: December 2026
!-------------------------------------------------------------------------------

subroutine jmatrix(n, J)
  use dcca_kinds, only: dp
  use dcca_matrices, only: jmatrix_mod
  implicit none
  integer, intent(in) :: n
  real(dp), intent(out) :: J(n, n)
  call jmatrix_mod(n, J)
end subroutine jmatrix

subroutine pmatrix(m, v, P)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Pmatrix_mod
  implicit none
  integer, intent(in) :: m, v
  real(dp), intent(out) :: P(m+1, m+1)
  call Pmatrix_mod(m, v, P)
end subroutine pmatrix

subroutine qm(m, P, Q)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Qm_mod
  implicit none
  integer, intent(in) :: m
  real(dp), intent(in) :: P(m+1, m+1)
  real(dp), intent(out) :: Q(m+1, m+1)
  call Qm_mod(m, P, Q)
end subroutine qm

subroutine qmatrix(m, v, Q)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Qmatrix_mod
  implicit none
  integer, intent(in) :: m, v
  real(dp), intent(out) :: Q(m+1, m+1)
  call Qmatrix_mod(m, v, Q)
end subroutine qmatrix

subroutine km(m, J, Q, K)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Km_mod
  implicit none
  integer, intent(in) :: m
  real(dp), intent(in) :: J(m+1, m+1), Q(m+1, m+1)
  real(dp), intent(out) :: K(m+1, m+1)
  call Km_mod(m, J, Q, K)
end subroutine km

subroutine kmatrix(m, v, K)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Kmatrix_mod
  implicit none
  integer, intent(in) :: m, v
  real(dp), intent(out) :: K(m+1, m+1)
  call Kmatrix_mod(m, v, K)
end subroutine kmatrix

subroutine kkronm(m, h, overlap, K, Kkron)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Kkronm_mod
  implicit none
  integer, intent(in) :: m, h, overlap
  real(dp), intent(in) :: K(m+1, m+1)
  real(dp), intent(out) :: Kkron(((m+1)*(h+1) - m*h*overlap)*(m+1), &
                                  ((m+1)*(h+1) - m*h*overlap)*(m+1))
  call Kkronm_mod(m, h, overlap, K, Kkron)
end subroutine kkronm

subroutine kkronmatrix(m, h, v, overlap, Kkron)
  use dcca_kinds, only: dp
  use dcca_matrices, only: Kkronmatrix_mod
  implicit none
  integer, intent(in) :: m, h, v, overlap
  real(dp), intent(out) :: Kkron(((m+1)*(h+1) - m*h*overlap)*(m+1), &
                                  ((m+1)*(h+1) - m*h*overlap)*(m+1))
  call Kkronmatrix_mod(m, h, v, overlap, Kkron)
end subroutine kkronmatrix

subroutine dfadcca(lm, m, v, overlap, n, nseries, npairs, X, nf, idf, fd1m, fd12m, rhom)
  use dcca_kinds, only: dp
  use dcca_dfadcca, only: dfadcca_mod
  implicit none
  integer, intent(in) :: lm, overlap, n, nseries, npairs, nf(3), idf(3), v, m(lm)
  real(dp), intent(in) :: X(n, nseries)
  real(dp), intent(out) :: fd1m(nf(1), nseries), fd12m(nf(2), npairs), rhom(nf(3), npairs)
  call dfadcca_mod(lm, m, v, overlap, n, nseries, npairs, X, nf, idf, fd1m, fd12m, rhom)
end subroutine dfadcca

subroutine em(m, K, G, E)
  use dcca_kinds, only: dp
  use dcca_expectation, only: Em_mod
  implicit none
  integer, intent(in) :: m
  real(dp), intent(in) :: K(m+1, m+1), G(m+1, m+1)
  real(dp), intent(out) :: E
  call Em_mod(m, K, G, E)
end subroutine em

subroutine expectms(lm, m, v, idE, nG, G1, G2, G12, nE, E1, E2, E12, rhos)
  use dcca_kinds, only: dp
  use dcca_expectation, only: Expectms_mod
  implicit none
  integer, intent(in) :: lm, m(lm), nG(3), nE(4), idE(3), v
  real(dp), intent(in) :: G1(nG(1), nG(1)), G2(nG(2), nG(2)), G12(nG(3), nG(3))
  real(dp), intent(out) :: E1(nE(1)), E2(nE(2)), E12(nE(3)), rhos(nE(4))
  call Expectms_mod(lm, m, v, idE, nG, G1, G2, G12, nE, E1, E2, E12, rhos)
end subroutine expectms

subroutine covfms(lm, m, v, lh, h, overlap, nrG, ncG, G1, G2, G12, nrC, idC, &
                  Cum1, Cum2, Cum12, nrCov, ncCov, idCov, covdfa1, covdfa2, covdcca)
  use dcca_kinds, only: dp
  use dcca_expectation, only: CovFms_mod
  implicit none
  integer, intent(in) :: lm, lh, v, overlap, m(lm), h(lh), idC(3), idCov(3)
  integer, intent(in) :: nrG(3), ncG(3), nrC(3), nrCov(3), ncCov(3)
  real(dp), intent(in) :: G1(nrG(1), ncG(1)), G2(nrG(2), ncG(2)), G12(nrG(3), ncG(3))
  real(dp), intent(in) :: Cum1(nrC(1), nrC(1)), Cum2(nrC(2), nrC(2)), Cum12(nrC(3), nrC(3))
  real(dp), intent(out) :: covdfa1(nrCov(1), ncCov(1)), covdfa2(nrCov(2), ncCov(2))
  real(dp), intent(out) :: covdcca(nrCov(3), ncCov(3))
  call CovFms_mod(lm, m, v, lh, h, overlap, nrG, ncG, G1, G2, G12, nrC, idC, &
                  Cum1, Cum2, Cum12, nrCov, ncCov, idCov, covdfa1, covdfa2, covdcca)
end subroutine covfms

subroutine fdlim(taus, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                 nm, m, nu, nlim, idlim, lim1, lim2, lim12, rholim)
  use dcca_kinds, only: dp
  use dcca_asymptotics, only: fdlim_mod
  implicit none
  integer, intent(in) :: nm, nu, p1, p2, q1, q2, m(nm), idlim(4), nlim(3)
  real(dp), intent(in) :: taus(3), d1, d2, phi1(0:p1), phi2(0:p2), theta1(0:q1), theta2(0:q2)
  real(dp), intent(out) :: lim1(nlim(1)), lim2(nlim(2)), lim12(nlim(3)), rholim
  call fdlim_mod(taus, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                 nm, m, nu, nlim, idlim, lim1, lim2, lim12, rholim)
end subroutine fdlim

subroutine cfuncnu(nu, n, d1, d2, out)
  use dcca_kinds, only: dp
  use dcca_asymptotics, only: cfuncnu_mod
  implicit none
  integer, intent(in) :: nu, n
  real(dp), intent(in) :: d1(n), d2(n)
  real(dp), intent(out) :: out(n)
  call cfuncnu_mod(nu, n, d1, d2, out)
end subroutine cfuncnu

subroutine coeffspsik(trunc, d, p, phi, q, theta, psik)
  use dcca_kinds, only: dp
  use dcca_arfima, only: coeffspsik_mod
  implicit none
  integer, intent(in) :: trunc, p, q
  real(dp), intent(in) :: d, phi(0:p), theta(0:q)
  real(dp), intent(out) :: psik(0:trunc)
  call coeffspsik_mod(trunc, d, p, phi, q, theta, psik)
end subroutine coeffspsik

subroutine pivalues(d1, d2, ell1, ell2, Pi_ik)
  use dcca_kinds, only: dp
  use dcca_arfima, only: PiValues_mod
  implicit none
  real(dp), intent(in) :: d1, d2
  integer, intent(in) :: ell1, ell2
  real(dp), intent(out) :: Pi_ik(0:max(ell1, ell2), 2)
  call PiValues_mod(d1, d2, ell1, ell2, Pi_ik)
end subroutine pivalues

subroutine arfimasimrep(n, x, trunc, eps, psi)
  use dcca_kinds, only: dp
  use dcca_arfima, only: arfimaSimRep_mod
  implicit none
  integer, intent(in) :: n, trunc
  real(dp), intent(in) :: eps(-trunc:n), psi(0:trunc)
  real(dp), intent(out) :: x(n)
  call arfimaSimRep_mod(n, x, trunc, eps, psi)
end subroutine arfimasimrep

subroutine arfimasim(n, x, d, p, phi, q, theta, trunc, eps)
  use dcca_kinds, only: dp
  use dcca_arfima, only: arfimaSim_mod
  implicit none
  integer, intent(in) :: n, p, q, trunc
  real(dp), intent(in) :: d, phi(0:p), theta(0:q), eps(-trunc:n)
  real(dp), intent(out) :: x(n)
  call arfimaSim_mod(n, x, d, p, phi, q, theta, trunc, eps)
end subroutine arfimasim

subroutine arfimaccf(hmax, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                     tau12, trunc, uni, ccf)
  use dcca_kinds, only: dp
  use dcca_arfima, only: arfimaccf_mod
  implicit none
  integer, intent(in) :: hmax, p1, q1, p2, q2, trunc, uni
  real(dp), intent(in) :: d1, d2, tau12, phi1(0:p1), theta1(0:q1), phi2(0:p2), theta2(0:q2)
  real(dp), intent(out) :: ccf(-hmax:hmax)
  call arfimaccf_mod(hmax, d1, p1, phi1, q1, theta1, d2, p2, phi2, q2, theta2, &
                     tau12, trunc, uni, ccf)
end subroutine arfimaccf
