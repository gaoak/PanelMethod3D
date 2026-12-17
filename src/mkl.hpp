#pragma once

#include "types.hpp"

namespace apame {

// Column-major LAPACK/BLAS entry points, matching the original module_mkl
// interfaces.  The MKL implementation lives in mkl_mkl.cpp.
void solveLinearSystem(int n, int nrhs, Real* a, int lda, int* ipiv, Real* b,
                       int ldb, int& info);

void matrixMultiply(char transA, char transB, int m, int n, int k, Real alpha,
                    const Real* a, int lda, const Real* b, int ldb, Real beta,
                    Real* c, int ldc);

}  // namespace apame
