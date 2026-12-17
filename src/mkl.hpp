#pragma once

#include "types.hpp"

namespace panel {

// Column-major LAPACK entry points used by the linear solver.  The MKL
// implementation lives in mkl.cpp.
void factorizeMatrix(int n, Real* a, int lda, int* ipiv, int& info);

Real reciprocalConditionEstimate(int n, const Real* a, int lda, Real anorm, int& info);

void solveFactoredSystem(int n, int nrhs, const Real* a, int lda, int* ipiv, Real* b, int ldb,
                         int& info);

// Overwrites the symmetric input matrix and returns ascending eigenvalues.
int symmetricEigenvalues(int n, double* matrix, double* eigenvalues);

} // namespace panel
