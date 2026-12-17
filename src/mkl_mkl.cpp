#include "mkl.hpp"

#include <mkl.h>
#include <mkl_cblas.h>
#include <mkl_lapacke.h>

namespace apame {

void solveLinearSystem(int n, int nrhs, Real* a, int lda, int* ipiv, Real* b,
                       int ldb, int& info) {
#ifdef APAME_SINGLE_PRECISION
    info = static_cast<int>(
        LAPACKE_sgesv(LAPACK_COL_MAJOR, n, nrhs, a, lda, ipiv, b, ldb));
#else
    info = static_cast<int>(
        LAPACKE_dgesv(LAPACK_COL_MAJOR, n, nrhs, a, lda, ipiv, b, ldb));
#endif
}

void matrixMultiply(char transA, char transB, int m, int n, int k, Real alpha,
                    const Real* a, int lda, const Real* b, int ldb, Real beta,
                    Real* c, int ldc) {
    const CBLAS_TRANSPOSE ta = (transA == 'N') ? CblasNoTrans : CblasTrans;
    const CBLAS_TRANSPOSE tb = (transB == 'N') ? CblasNoTrans : CblasTrans;
#ifdef APAME_SINGLE_PRECISION
    cblas_sgemm(CblasColMajor, ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c,
                ldc);
#else
    cblas_dgemm(CblasColMajor, ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c,
                ldc);
#endif
}

}  // namespace apame
