#include "panelSolver.hpp"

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

PanelSolver::PanelSolver(const Mesh& meshData, Logger& loggerData)
    : mesh(meshData), logger(loggerData) {}

std::vector<Real> PanelSolver::computeSourceStrengths(const Mesh& mesh) {
    const int panelCount = mesh.panelCount();
    std::vector<Real> sigma(static_cast<std::size_t>(panelCount) * dofCount);
    for (int panel = 0; panel < panelCount; ++panel) {
        const Vec3& normal = mesh.panel(panel).normal();
        const Vec3& center = mesh.panel(panel).center();
        sigma[static_cast<std::size_t>(0) * panelCount + panel] = -normal.x;
        sigma[static_cast<std::size_t>(1) * panelCount + panel] = -normal.y;
        sigma[static_cast<std::size_t>(2) * panelCount + panel] = -normal.z;
        sigma[static_cast<std::size_t>(3) * panelCount + panel] =
            -(center.y * normal.z - center.z * normal.y);
        sigma[static_cast<std::size_t>(4) * panelCount + panel] =
            -(center.z * normal.x - center.x * normal.z);
        sigma[static_cast<std::size_t>(5) * panelCount + panel] =
            -(center.x * normal.y - center.y * normal.x);
    }
    return sigma;
}

bool PanelSolver::prepareBoundaryConditions() {
    const int panelCount = mesh.panelCount();
    try {
        sourceStrengths = computeSourceStrengths(mesh);
        rhs.assign(static_cast<std::size_t>(panelCount) * dofCount, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }
    return true;
}

bool PanelSolver::buildInfluence() {
    const int panelCount = mesh.panelCount();
    const std::size_t matrixSize = static_cast<std::size_t>(panelCount) * panelCount;

    if (sourceStrengths.size() != static_cast<std::size_t>(panelCount) * dofCount ||
        rhs.size() != static_cast<std::size_t>(panelCount) * dofCount) {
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
        localRhs.assign(static_cast<std::size_t>(threadCount) * panelCount * dofCount, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }

#pragma omp parallel
    {
        const int threadIndex = currentThreadIndex();
        Real* local =
            localRhs.data() + static_cast<std::size_t>(threadIndex) * panelCount * dofCount;
#pragma omp for schedule(static, 10)
        for (int j = 0; j < panelCount; ++j) {
            Real sigmaJ[dofCount];
            for (int dof = 0; dof < dofCount; ++dof) {
                sigmaJ[dof] = sourceStrengths[static_cast<std::size_t>(dof) * panelCount + j];
            }
            for (int i = 0; i < panelCount; ++i) {
                Real doublet = 0;
                Real source = 0;
                mesh.influence(j, mesh.collocationPoint(i), doublet, source);
                const std::size_t index = static_cast<std::size_t>(j) * panelCount + i;
                doubletMatrix[index] = (i == j) ? Real(-0.5) : doublet;
                for (int dof = 0; dof < dofCount; ++dof) {
                    local[static_cast<std::size_t>(dof) * panelCount + i] += source * sigmaJ[dof];
                }
            }
        }
    }

    const std::size_t rhsSize = static_cast<std::size_t>(panelCount) * dofCount;
    for (int thread = 0; thread < threadCount; ++thread) {
        const Real* local =
            localRhs.data() + static_cast<std::size_t>(thread) * panelCount * dofCount;
        for (std::size_t index = 0; index < rhsSize; ++index) {
            rhs[index] += local[index];
        }
    }

    return true;
}

bool PanelSolver::solve() {
    const int panelCount = mesh.panelCount();
    int info = 0;
    try {
        std::vector<int> ipiv(panelCount);
        potentialValues.assign(static_cast<std::size_t>(panelCount) * dofCount, Real(0));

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

        solveFactoredSystem(panelCount, dofCount, doubletMatrix.data(), panelCount, ipiv.data(),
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

void PanelSolver::computeAddedMass() {
    const int panelCount = mesh.panelCount();
    std::vector<std::array<Real, dofCount>> rigidNormal(panelCount);
    for (int panel = 0; panel < panelCount; ++panel) {
        const Vec3& normal = mesh.panel(panel).normal();
        const Vec3& center = mesh.panel(panel).center();
        rigidNormal[panel][0] = normal.x;
        rigidNormal[panel][1] = normal.y;
        rigidNormal[panel][2] = normal.z;
        rigidNormal[panel][3] = center.y * normal.z - center.z * normal.y;
        rigidNormal[panel][4] = center.z * normal.x - center.x * normal.z;
        rigidNormal[panel][5] = center.x * normal.y - center.y * normal.x;
    }

    addedMassMatrix = {};
    for (int i = 0; i < dofCount; ++i) {
        for (int j = 0; j <= i; ++j) {
            Real value = 0;
            for (int panel = 0; panel < panelCount; ++panel) {
                value =
                    value - mesh.panel(panel).area() *
                                potentialValues[static_cast<std::size_t>(i) * panelCount + panel] *
                                rigidNormal[panel][j];
            }
            addedMassMatrix[i][j] = value;
            addedMassMatrix[j][i] = value;
        }
    }
}

} // namespace panel
