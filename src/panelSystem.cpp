#include "panelSystem.hpp"

#include <cmath>
#include <limits>
#include <new>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "logger.hpp"
#include "mkl.hpp"

namespace panel {

namespace {

int maximumThreadCount() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

int currentThreadIndex() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

} // namespace

PanelSystem::PanelSystem(const Mesh& meshData, Logger& loggerData)
    : mesh(meshData), logger(loggerData) {}

bool PanelSystem::prepareSourceStrengths(const std::vector<Real>& sourceStrengthsData,
                                         int columnCountData) {
    const int panelCount = mesh.panelCount();
    if (columnCountData <= 0 || columnCountData > dofCount ||
        sourceStrengthsData.size() !=
            static_cast<std::size_t>(panelCount) * static_cast<std::size_t>(columnCountData)) {
        logger.message("ERROR: Invalid boundary source strengths");
        return false;
    }
    try {
        sourceStrengths = sourceStrengthsData;
        rhs.assign(static_cast<std::size_t>(panelCount) * static_cast<std::size_t>(columnCountData),
                   Real(0));
        columnCount = columnCountData;
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }
    return true;
}

bool PanelSystem::buildInfluence() {
    const int panelCount = mesh.panelCount();
    if (columnCount <= 0) {
        logger.message("ERROR: Boundary conditions are not prepared");
        return false;
    }
    const std::size_t matrixSize = static_cast<std::size_t>(panelCount) * panelCount;
    const std::size_t rhsSize =
        static_cast<std::size_t>(panelCount) * static_cast<std::size_t>(columnCount);
    if (sourceStrengths.size() != rhsSize || rhs.size() != rhsSize) {
        logger.message("ERROR: Boundary conditions are not prepared");
        return false;
    }

    try {
        doubletMatrix.assign(matrixSize, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate doublet influence matrix");
        return false;
    }

    const int threadCount = maximumThreadCount();
    std::vector<Real> localRhs;
    try {
        localRhs.assign(static_cast<std::size_t>(threadCount) * rhsSize, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }

#pragma omp parallel
    {
        const int threadIndex = currentThreadIndex();
        Real* local = localRhs.data() + static_cast<std::size_t>(threadIndex) * rhsSize;
#pragma omp for schedule(static, 10)
        for (int j = 0; j < panelCount; ++j) {
            Real sigmaJ[dofCount] = {};
            for (int column = 0; column < columnCount; ++column) {
                sigmaJ[column] = sourceStrengths[static_cast<std::size_t>(column) * panelCount + j];
            }
            for (int i = 0; i < panelCount; ++i) {
                Real doublet = 0;
                Real source = 0;
                mesh.influence(j, mesh.collocationPoint(i), doublet, source);
                const std::size_t index = static_cast<std::size_t>(j) * panelCount + i;
                doubletMatrix[index] = (i == j) ? Real(-0.5) : doublet;
                for (int column = 0; column < columnCount; ++column) {
                    local[static_cast<std::size_t>(column) * panelCount + i] +=
                        source * sigmaJ[column];
                }
            }
        }
    }

    for (int thread = 0; thread < threadCount; ++thread) {
        const Real* local = localRhs.data() + static_cast<std::size_t>(thread) * rhsSize;
        for (std::size_t index = 0; index < rhsSize; ++index) {
            rhs[index] += local[index];
        }
    }

    return true;
}

bool PanelSystem::solve() {
    const int panelCount = mesh.panelCount();
    if (columnCount <= 0) {
        logger.message("ERROR: Boundary conditions are not prepared");
        return false;
    }
    int info = 0;
    try {
        std::vector<int> ipiv(panelCount);
        potentialValues.assign(
            static_cast<std::size_t>(panelCount) * static_cast<std::size_t>(columnCount), Real(0));

        Real normOne = 0;
#pragma omp parallel for reduction(max : normOne) schedule(static)
        for (int j = 0; j < panelCount; ++j) {
            Real columnSum = 0;
            const std::size_t offset = static_cast<std::size_t>(j) * panelCount;
            for (int i = 0; i < panelCount; ++i) {
                columnSum += std::abs(doubletMatrix[offset + i]);
            }
            if (columnSum > normOne) {
                normOne = columnSum;
            }
        }

        factorizeMatrix(panelCount, doubletMatrix.data(), panelCount, ipiv.data(), info);
        if (info < 0) {
            logger.message("ERROR: Illegal argument passed to GETRF");
            return false;
        }
        if (info > 0) {
            logger.message("ERROR: Singular influence matrix");
            return false;
        }

        int conditionInfo = 0;
        const Real reciprocalCondition = reciprocalConditionEstimate(
            panelCount, doubletMatrix.data(), panelCount, normOne, conditionInfo);
        if (conditionInfo == 0) {
            const Real threshold = std::sqrt(std::numeric_limits<Real>::epsilon());
            if (!(reciprocalCondition > threshold)) {
                std::ostringstream message;
                message << "WARNING: Influence matrix is ill-conditioned (reciprocal condition "
                           "number "
                        << reciprocalCondition << ")";
                logger.message(message.str());
            }
        }

        solveFactoredSystem(panelCount, columnCount, doubletMatrix.data(), panelCount, ipiv.data(),
                            rhs.data(), panelCount, info);
        if (info < 0) {
            logger.message("ERROR: Illegal argument passed to GETRS");
            return false;
        }
        if (info > 0) {
            logger.message("ERROR: Singular influence matrix");
            return false;
        }
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate linear-solver arrays");
        return false;
    }

    // The doublet unknown has the opposite sign to the physical potential.
    for (std::size_t index = 0; index < rhs.size(); ++index) {
        potentialValues[index] = -rhs[index];
        if (!std::isfinite(potentialValues[index])) {
            logger.message("ERROR: Non-finite potential solution detected");
            return false;
        }
    }
    std::vector<Real>().swap(doubletMatrix);
    std::vector<Real>().swap(rhs);
    return true;
}

} // namespace panel
