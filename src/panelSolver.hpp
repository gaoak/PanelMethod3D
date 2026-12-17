#pragma once

#include <array>
#include <vector>

#include "mesh.hpp"
#include "types.hpp"

namespace apame {

class Logger;

// Assembles the source/doublet influence matrices, solves the six unit
// rigid-body potential systems and integrates the added-mass matrix.
class PanelSolver {
public:
    PanelSolver(const Mesh& meshData, Logger& loggerData);

    bool buildInfluence();
    bool buildRightHandSide();
    bool solve();
    void computeAddedMass();

    // Column-major, dofCount columns: index = dof * panelCount + panel.
    const std::vector<Real>& potential() const { return potentialValues; }
    const std::vector<Real>& boundarySourceStrengths() const { return sourceStrengths; }
    const std::array<std::array<Real, dofCount>, dofCount>& addedMass() const {
        return addedMassMatrix;
    }

private:
    static std::vector<Real> computeSourceStrengths(const Mesh& mesh);

    const Mesh& mesh;
    Logger& logger;
    std::vector<Real> doubletMatrix;
    std::vector<Real> sourceMatrix;
    std::vector<Real> sourceStrengths;
    std::vector<Real> rhs;
    std::vector<Real> potentialValues;
    std::array<std::array<Real, dofCount>, dofCount> addedMassMatrix{};
};

}  // namespace apame
