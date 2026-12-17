#pragma once

#include <functional>
#include <vector>

#include "mesh.hpp"
#include "panelSystem.hpp"
#include "types.hpp"

namespace panel {

class Logger;

// Returns the prescribed d(phi)/dn on the body surface for a panel equivalent
// point and its unit outward normal.
using NeumannBoundaryFunction = std::function<Real(const Vec3&, const Vec3&)>;

// Solves the exterior Laplace problem with a user-supplied Neumann boundary
// condition on the solid surface.
class LaplaceSolver {
public:
    LaplaceSolver(const Mesh& meshData, Logger& loggerData);

    // Evaluates the Neumann boundary condition at every panel equivalent point
    // and prepares the single right-hand side.
    bool prepareBoundaryConditions(const NeumannBoundaryFunction& boundaryValue);

    bool buildInfluence();
    bool solvePotential();

    // Single potential column: index = panel.
    const std::vector<Real>& potential() const { return system.potential(); }
    const std::vector<Real>& boundarySourceStrengths() const {
        return system.boundarySourceStrengths();
    }

private:
    const Mesh& mesh;
    Logger& logger;
    PanelSystem system;
};

} // namespace panel
