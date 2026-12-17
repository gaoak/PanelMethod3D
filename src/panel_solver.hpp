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
    PanelSolver(const Mesh& mesh, Logger& logger);

    bool buildInfluence();
    bool buildRightHandSide();
    bool solve();
    void computeAddedMass();

    // Column-major, kDofCount columns: index = dof * panelCount + panel.
    const std::vector<Real>& potential() const { return potential_; }
    const std::vector<Real>& boundarySourceStrengths() const { return sigma_; }
    const std::array<std::array<Real, kDofCount>, kDofCount>& addedMass() const {
        return addedMass_;
    }

private:
    static std::vector<Real> computeSourceStrengths(const Mesh& mesh);

    const Mesh& mesh_;
    Logger& logger_;
    std::vector<Real> doubletMatrix_;
    std::vector<Real> sourceMatrix_;
    std::vector<Real> sigma_;
    std::vector<Real> rhs_;
    std::vector<Real> potential_;
    std::array<std::array<Real, kDofCount>, kDofCount> addedMass_{};
};

}  // namespace apame
