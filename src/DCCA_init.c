#include <R.h>
#include <stdlib.h>         // for NULL
#include <R_ext/Rdynload.h> // registering .Fortran

/* Matrices */
extern void F77_NAME(jmatrix)(int * n, double * j);
extern void F77_NAME(pmatrix)(int * m, int * v, double * p);
extern void F77_NAME(qm)(int * m, double * p, double * q);
extern void F77_NAME(qmatrix)(int * m, int * v, double * q);
extern void F77_NAME(km)(int * m, double * j, double * q, double * k);
extern void F77_NAME(kmatrix)(int * m, int * v, double * k);
extern void F77_NAME(kkronm)(int * m, int * h , int * overlap, double * k, double * kkron);
extern void F77_NAME(kkronmatrix)(int * m, int * h, int * v, int * overlap, double * kkron);

/* detrended */
extern void F77_NAME(dfadcca)(int * lm, int * m, int * v, int * overlap, int * n, int * nseries, int* npairs, double * X, int * nf,  int * idf, double * fd1m, double * fd12m, double * rhom);

/* Expectations */
extern void F77_NAME(em)(int * m, double * k, double * g, double * e);
extern void F77_NAME(expectms)(int * lm, int * m, int * v, int * ng, int * ide, double * g1, double * g2, double * g12, int * ne, double * e1, double * e2, double * e12, double * rhos);
extern void F77_NAME(covfms)(int * lm, int * m, int * v, int * lh, int * h, int * overlap, int * nrG, int * ncG, double * g1, double * g2, double * g12, int * nc,  int * idc, double * cum1, double * cum2, double * cum12, int * nrcov, int * nccov, int * idcov, double * covdfa1, double * covdfa2, double * covdcca);
extern void F77_NAME(fdlim)(double * taus, double * d1, int * p1, double * phi1, int * q1, double * theta1, double * d2, int * p2, double * phi2, int * q2, double * theta2, int * nm, int * m, int * nu, int * nlim, int * idlim, double * lim1, double * lim2, double * lim12, double * rholim);
extern void F77_NAME(cfuncnu)(int * nu, int * n, double * d1, double * d2, double * out);

/* ARFIMA */
extern void F77_NAME(coeffspsik)(int * trunc, double * d, int * p, double * phi, int * q, double * theta, double * psik);
extern void F77_NAME(pivalues)(double * d1, double * d2, int * ell1, int * ell2, double * Pi_ik);
extern void F77_NAME(arfimasimrep)(int * n, double * x, int * trunc, double * eps, double * psi);
extern void F77_NAME(arfimasim)(int * n, double * x, double * d, int * p, double * phi, int * q, double * theta, int * trunc,  double * eps);
extern void F77_NAME(arfimaccf)(int * hmax, double * d1, int * p1, double * phi1, int * q1, double * theta1, double * d2, int * p2, double * phi2, int * q2, double * theta2, double * tau12, int * trunc, int * uni, double * ccf);



static const R_FortranMethodDef FortranEntries[] = {
    {"jmatrix",      (DL_FUNC) &F77_NAME(jmatrix),       2},
    {"pmatrix",      (DL_FUNC) &F77_NAME(pmatrix),       3},
    {"qm",           (DL_FUNC) &F77_NAME(qm),            3},
    {"qmatrix",      (DL_FUNC) &F77_NAME(qmatrix),       3},
    {"km",           (DL_FUNC) &F77_NAME(km),            4},
    {"kmatrix",      (DL_FUNC) &F77_NAME(kmatrix),       3},
    {"kkronm",       (DL_FUNC) &F77_NAME(kkronm),        5},
    {"kkronmatrix",  (DL_FUNC) &F77_NAME(kkronmatrix),   5},
    {"dfadcca",      (DL_FUNC) &F77_NAME(dfadcca),      13},
    {"em",           (DL_FUNC) &F77_NAME(em),            4},
    {"expectms",     (DL_FUNC) &F77_NAME(expectms),     13},
    {"covfms",       (DL_FUNC) &F77_NAME(covfms),       22},
    {"fdlim",        (DL_FUNC) &F77_NAME(fdlim),       20},
    {"cfuncnu",      (DL_FUNC) &F77_NAME(cfuncnu),      5},
    {"coeffspsik",   (DL_FUNC) &F77_NAME(coeffspsik),    7},
    {"pivalues",     (DL_FUNC) &F77_NAME(pivalues),      5},
    {"arfimasim",    (DL_FUNC) &F77_NAME(arfimasim),     9},
    {"arfimasimrep", (DL_FUNC) &F77_NAME(arfimasimrep),  5},
    {"arfimaccf",    (DL_FUNC) &F77_NAME(arfimaccf),    15},
    {NULL, NULL, 0}
};

void R_init_DCCA(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, NULL, FortranEntries, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
