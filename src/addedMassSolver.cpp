#include "addedMassSolver.hpp"

#include <cmath>
#include <new>
#include <sstream>

#include "logger.hpp"
#include "mkl.hpp"

namespace panel {

AddedMassSolver::AddedMassSolver(const Mesh& meshData, Logger& loggerData)
    : mesh(meshData), logger(loggerData), system(meshData, loggerData), addedMassMatrix{} {}

std::vector<Real> AddedMassSolver::computeRigidSourceStrengths(const Mesh& mesh) {
    const int panelCount = mesh.panelCount();
    std::vector<Real> sigma(static_cast<std::size_t>(panelCount) * dofCount);
    for (int panel = 0; panel < panelCount; ++panel) {
        const Vec3& normal = mesh.panel(panel).normal();
        const Vec3& rotation = mesh.panel(panel).rotationalNormal();
        sigma[static_cast<std::size_t>(0) * panelCount + panel] = -normal.x;
        sigma[static_cast<std::size_t>(1) * panelCount + panel] = -normal.y;
        sigma[static_cast<std::size_t>(2) * panelCount + panel] = -normal.z;
        sigma[static_cast<std::size_t>(3) * panelCount + panel] = -rotation.x;
        sigma[static_cast<std::size_t>(4) * panelCount + panel] = -rotation.y;
        sigma[static_cast<std::size_t>(5) * panelCount + panel] = -rotation.z;
    }
    return sigma;
}

bool AddedMassSolver::prepareBoundaryConditions() {
    try {
        const std::vector<Real> sigma = computeRigidSourceStrengths(mesh);
        return system.prepareSourceStrengths(sigma, dofCount);
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }
}

bool AddedMassSolver::buildInfluence() { return system.buildInfluence(); }

bool AddedMassSolver::solvePotential() { return system.solve(); }

void AddedMassSolver::computeAddedMass() {
    const int panelCount = mesh.panelCount();
    const std::vector<Real>& potentialValues = system.potential();
    const auto& sigma = boundarySourceStrengths();
    double raw[dofCount][dofCount] = {};
    for (int i = 0; i < dofCount; ++i) {
        for (int j = 0; j < dofCount; ++j) {
            for (int k = 0; k < panelCount; ++k) {
                raw[i][j] += static_cast<double>(mesh.panel(k).area()) *
                             potentialValues[static_cast<std::size_t>(i) * panelCount + k] *
                             sigma[static_cast<std::size_t>(j) * panelCount + k];
            }
        }
    }
    double symmetric[dofCount * dofCount];
    double maxDefect = 0;
    for (int i = 0; i < dofCount; ++i) {
        for (int j = 0; j < dofCount; ++j) {
            maxDefect = std::max(maxDefect, std::abs(raw[i][j] - raw[j][i]));
            addedMassMatrix[i][j] = static_cast<Real>(0.5 * (raw[i][j] + raw[j][i]));
            symmetric[j * dofCount + i] = addedMassMatrix[i][j];
        }
    }
    std::ostringstream message;
    message << "Added-mass reciprocity before averaging: max |Mij-Mji| = " << maxDefect;
    logger.message(message.str());

    double eigenvalues[dofCount];
    if (symmetricEigenvalues(dofCount, symmetric, eigenvalues) != 0) {
        logger.message("WARNING: Added-mass eigenvalue check failed");
        return;
    }
    const double scale = std::max(std::abs(eigenvalues[0]), std::abs(eigenvalues[dofCount - 1]));
    std::ostringstream diagnostic;
    if (eigenvalues[0] < -64 * std::numeric_limits<Real>::epsilon() * scale) {
        diagnostic << "WARNING: Added-mass matrix is not positive semidefinite. ";
    }
    diagnostic << "Minimum added-mass eigenvalue = " << eigenvalues[0];
    logger.message(diagnostic.str());
}

} // namespace panel
