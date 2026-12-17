#pragma once

#include <array>
#include <vector>

#include "mesh.hpp"
#include "panelSystem.hpp"
#include "types.hpp"

namespace panel {

class Logger;

using AddedMassMatrix = std::array<std::array<Real, dofCount>, dofCount>;

// Six-degree-of-freedom potential and added-mass solver.  The six boundary
// conditions correspond to unit translation and rotation of the body.
class AddedMassSolver {
public:
    AddedMassSolver(const Mesh& meshData, Logger& loggerData);

    // Computes the six rigid-body boundary source strengths.
    bool prepareBoundaryConditions();

    bool buildInfluence();
    bool solvePotential();
    void computeAddedMass();

    // Column-major, dofCount columns: index = dof * panelCount + panel.
    const std::vector<Real>& potential() const { return system.potential(); }
    const std::vector<Real>& boundarySourceStrengths() const {
        return system.boundarySourceStrengths();
    }
    const AddedMassMatrix& addedMass() const { return addedMassMatrix; }

private:
    static std::vector<Real> computeRigidSourceStrengths(const Mesh& mesh);

    const Mesh& mesh;
    Logger& logger;
    PanelSystem system;
    AddedMassMatrix addedMassMatrix{};
};

} // namespace panel
