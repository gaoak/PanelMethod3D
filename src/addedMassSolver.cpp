#include "addedMassSolver.hpp"

#include <new>

#include "logger.hpp"

namespace panel {

AddedMassSolver::AddedMassSolver(const Mesh& meshData, Logger& loggerData)
    : mesh(meshData), logger(loggerData), system(meshData, loggerData), addedMassMatrix{} {}

std::vector<Real> AddedMassSolver::computeRigidSourceStrengths(const Mesh& mesh) {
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
