#include "laplaceSolver.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <vector>

#include "logger.hpp"

namespace panel {

LaplaceSolver::LaplaceSolver(const Mesh& meshData, Logger& loggerData)
    : mesh(meshData), logger(loggerData), system(meshData, loggerData) {}

bool LaplaceSolver::prepareBoundaryConditions(const NeumannBoundaryFunction& boundaryValue) {
    if (!boundaryValue) {
        logger.message("ERROR: Boundary condition function is not set");
        return false;
    }
    const int panelCount = mesh.panelCount();
    std::vector<Real> sigma;
    try {
        sigma.resize(static_cast<std::size_t>(panelCount));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate RHS arrays");
        return false;
    }

    double netFlux = 0;
    double totalAbsFlux = 0;
    for (int panel = 0; panel < panelCount; ++panel) {
        const Vec3& point = mesh.panel(panel).center();
        const Vec3& normal = mesh.panel(panel).normal();
        const Real value = boundaryValue(point, normal);
        sigma[static_cast<std::size_t>(panel)] = -value;
        const double flux = static_cast<double>(value) * mesh.panel(panel).area();
        netFlux += flux;
        totalAbsFlux += std::abs(flux);
    }
    if (std::abs(netFlux) > std::max(1.0e-8, double(geometryTolerance)) * totalAbsFlux) {
        logger.message("NOTE: Neumann boundary condition has a non-zero net flux; the far-field "
                       "potential includes a 1/r monopole term");
    }
    return system.prepareSourceStrengths(sigma, 1);
}

bool LaplaceSolver::buildInfluence() { return system.buildInfluence(); }

bool LaplaceSolver::solvePotential() { return system.solve(); }

} // namespace panel
