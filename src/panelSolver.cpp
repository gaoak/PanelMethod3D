#include "panelSolver.hpp"

#include <new>

#include "logger.hpp"
#include "mkl.hpp"

namespace apame {

PanelSolver::PanelSolver(const Mesh& meshData, Logger& loggerData)
    : mesh(meshData), logger(loggerData) {}

std::vector<Real> PanelSolver::computeSourceStrengths(const Mesh& mesh) {
    const int panelCount = mesh.panelCount();
    std::vector<Real> sigma(
        static_cast<std::size_t>(panelCount) * dofCount);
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

bool PanelSolver::buildInfluence() {
    const int panelCount = mesh.panelCount();
    const std::size_t matrixSize =
        static_cast<std::size_t>(panelCount) * panelCount;

    try {
        doubletMatrix.assign(matrixSize, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate doublet influence matrix");
        return false;
    }
    try {
        sourceMatrix.assign(matrixSize, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate source influence matrix");
        doubletMatrix.clear();
        return false;
    }

#pragma omp parallel for schedule(static, 10)
    for (int j = 0; j < panelCount; ++j) {
        const Panel& sourcePanel = mesh.panel(j);
        for (int i = 0; i < panelCount; ++i) {
            Real doublet = 0;
            Real source = 0;
            sourcePanel.influence(mesh.panel(i).collocationPoint(), doublet,
                                  source);
            const std::size_t index =
                static_cast<std::size_t>(j) * panelCount + i;
            doubletMatrix[index] = (i == j) ? Real(-0.5) : doublet;
            sourceMatrix[index] = source;
        }
    }
    return true;
}

bool PanelSolver::buildRightHandSide() {
    const int panelCount = mesh.panelCount();
    try {
        sourceStrengths = computeSourceStrengths(mesh);
        rhs.assign(static_cast<std::size_t>(panelCount) * dofCount, Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }

    matrixMultiply('N', 'N', panelCount, dofCount, panelCount, Real(1),
                   sourceMatrix.data(), panelCount, sourceStrengths.data(), panelCount,
                   Real(0), rhs.data(), panelCount);

    // The original driver deallocates the source influence matrix before the
    // linear solve.
    std::vector<Real>().swap(sourceMatrix);
    return true;
}

bool PanelSolver::solve() {
    const int panelCount = mesh.panelCount();
    int info = 0;
    try {
        std::vector<int> ipiv(panelCount);
        potentialValues.assign(static_cast<std::size_t>(panelCount) * dofCount,
                          Real(0));
        solveLinearSystem(panelCount, dofCount, doubletMatrix.data(),
                          panelCount, ipiv.data(), rhs.data(), panelCount,
                          info);
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate linear-solver arrays");
        return false;
    }

    if (info < 0) {
        logger.message("ERROR: Illegal argument passed to GESV");
        return false;
    }
    if (info > 0) {
        logger.message("ERROR: Singular influence matrix");
        return false;
    }

    // APAME's doublet unknown has the opposite sign to the physical potential.
    for (std::size_t index = 0; index < rhs.size(); ++index) {
        potentialValues[index] = -rhs[index];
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
                value = value -
                        mesh.panel(panel).area() *
                            potentialValues[static_cast<std::size_t>(i) * panelCount +
                                       panel] *
                            rigidNormal[panel][j];
            }
            addedMassMatrix[i][j] = value;
            addedMassMatrix[j][i] = value;
        }
    }
}

}  // namespace apame
