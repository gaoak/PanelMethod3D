#include "mkl.hpp"

#include <mkl.h>
#include <mkl_lapacke.h>

namespace panel {

void factorizeMatrix(int n, Real* a, int lda, int* ipiv, int& info) {
#ifdef PANEL_SINGLE_PRECISION
    info = static_cast<int>(LAPACKE_sgetrf(LAPACK_COL_MAJOR, n, n, a, lda, ipiv));
#else
    info = static_cast<int>(LAPACKE_dgetrf(LAPACK_COL_MAJOR, n, n, a, lda, ipiv));
#endif
}

Real reciprocalConditionEstimate(int n, const Real* a, int lda, Real anorm, int& info) {
    Real rcond = 0;
#ifdef PANEL_SINGLE_PRECISION
    info = static_cast<int>(LAPACKE_sgecon(LAPACK_COL_MAJOR, '1', n, a, lda, anorm, &rcond));
#else
    info = static_cast<int>(LAPACKE_dgecon(LAPACK_COL_MAJOR, '1', n, a, lda, anorm, &rcond));
#endif
    return rcond;
}

void solveFactoredSystem(int n, int nrhs, const Real* a, int lda, int* ipiv, Real* b, int ldb,
                         int& info) {
#ifdef PANEL_SINGLE_PRECISION
    info = static_cast<int>(LAPACKE_sgetrs(LAPACK_COL_MAJOR, 'N', n, nrhs, a, lda, ipiv, b, ldb));
#else
    info = static_cast<int>(LAPACKE_dgetrs(LAPACK_COL_MAJOR, 'N', n, nrhs, a, lda, ipiv, b, ldb));
#endif
}

int symmetricEigenvalues(int n, double* matrix, double* eigenvalues) {
    return LAPACKE_dsyev(LAPACK_COL_MAJOR, 'N', 'U', n, matrix, n, eigenvalues);
}

} // namespace panel
