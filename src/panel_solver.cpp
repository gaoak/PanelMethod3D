#include "panel_solver.hpp"

#include <new>

#include "logger.hpp"
#include "mkl.hpp"

namespace apame {

PanelSolver::PanelSolver(const Mesh& mesh, Logger& logger)
    : mesh_(mesh), logger_(logger) {}

std::vector<Real> PanelSolver::computeSourceStrengths(const Mesh& mesh) {
    const int panelCount = mesh.panelCount();
    std::vector<Real> sigma(
        static_cast<std::size_t>(panelCount) * kDofCount);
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
    const int panelCount = mesh_.panelCount();
    const std::size_t matrixSize =
        static_cast<std::size_t>(panelCount) * panelCount;

    try {
        doubletMatrix_.assign(matrixSize, Real(0));
    } catch (const std::bad_alloc&) {
        logger_.message("ERROR: Cannot allocate doublet influence matrix");
        return false;
    }
    try {
        sourceMatrix_.assign(matrixSize, Real(0));
    } catch (const std::bad_alloc&) {
        logger_.message("ERROR: Cannot allocate source influence matrix");
        doubletMatrix_.clear();
        return false;
    }

#pragma omp parallel for schedule(static, 10)
    for (int j = 0; j < panelCount; ++j) {
        const Panel& sourcePanel = mesh_.panel(j);
        for (int i = 0; i < panelCount; ++i) {
            Real doublet = 0;
            Real source = 0;
            sourcePanel.influence(mesh_.panel(i).collocationPoint(), doublet,
                                  source);
            const std::size_t index =
                static_cast<std::size_t>(j) * panelCount + i;
            doubletMatrix_[index] = (i == j) ? Real(-0.5) : doublet;
            sourceMatrix_[index] = source;
        }
    }
    return true;
}

bool PanelSolver::buildRightHandSide() {
    const int panelCount = mesh_.panelCount();
    try {
        sigma_ = computeSourceStrengths(mesh_);
        rhs_.assign(static_cast<std::size_t>(panelCount) * kDofCount, Real(0));
    } catch (const std::bad_alloc&) {
        logger_.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }

    matrixMultiply('N', 'N', panelCount, kDofCount, panelCount, Real(1),
                   sourceMatrix_.data(), panelCount, sigma_.data(), panelCount,
                   Real(0), rhs_.data(), panelCount);

    // The original driver deallocates the source influence matrix before the
    // linear solve.
    std::vector<Real>().swap(sourceMatrix_);
    return true;
}

bool PanelSolver::solve() {
    const int panelCount = mesh_.panelCount();
    int info = 0;
    try {
        std::vector<int> ipiv(panelCount);
        potential_.assign(static_cast<std::size_t>(panelCount) * kDofCount,
                          Real(0));
        solveLinearSystem(panelCount, kDofCount, doubletMatrix_.data(),
                          panelCount, ipiv.data(), rhs_.data(), panelCount,
                          info);
    } catch (const std::bad_alloc&) {
        logger_.message("ERROR: Cannot allocate linear-solver arrays");
        return false;
    }

    if (info < 0) {
        logger_.message("ERROR: Illegal argument passed to GESV");
        return false;
    }
    if (info > 0) {
        logger_.message("ERROR: Singular influence matrix");
        return false;
    }

    // APAME's doublet unknown has the opposite sign to the physical potential.
    for (std::size_t index = 0; index < rhs_.size(); ++index) {
        potential_[index] = -rhs_[index];
    }
    std::vector<Real>().swap(doubletMatrix_);
    std::vector<Real>().swap(rhs_);
    return true;
}

void PanelSolver::computeAddedMass() {
    const int panelCount = mesh_.panelCount();
    std::vector<std::array<Real, kDofCount>> rigidNormal(panelCount);
    for (int panel = 0; panel < panelCount; ++panel) {
        const Vec3& normal = mesh_.panel(panel).normal();
        const Vec3& center = mesh_.panel(panel).center();
        rigidNormal[panel][0] = normal.x;
        rigidNormal[panel][1] = normal.y;
        rigidNormal[panel][2] = normal.z;
        rigidNormal[panel][3] = center.y * normal.z - center.z * normal.y;
        rigidNormal[panel][4] = center.z * normal.x - center.x * normal.z;
        rigidNormal[panel][5] = center.x * normal.y - center.y * normal.x;
    }

    addedMass_ = {};
    for (int i = 0; i < kDofCount; ++i) {
        for (int j = 0; j <= i; ++j) {
            Real value = 0;
            for (int panel = 0; panel < panelCount; ++panel) {
                value = value -
                        mesh_.panel(panel).area() *
                            potential_[static_cast<std::size_t>(i) * panelCount +
                                       panel] *
                            rigidNormal[panel][j];
            }
            addedMass_[i][j] = value;
            addedMass_[j][i] = value;
        }
    }
}

}  // namespace apame
