#pragma once

#include <vector>

#include "mesh.hpp"
#include "types.hpp"

namespace panel {

class Logger;

// Solves the dense constant-strength source/doublet panel system
//   A x = B sigma,  potential = -x
// for one or more source-strength columns.  A is the doublet influence matrix
// and B is the source influence matrix; B is not stored, its right-hand sides
// are accumulated while A is assembled.
class PanelSystem {
public:
    PanelSystem(const Mesh& meshData, Logger& loggerData);

    // Stores column-major source strengths (columnCount columns) and prepares
    // the right-hand side buffers.  At most dofCount columns are supported.
    bool prepareSourceStrengths(const std::vector<Real>& sourceStrengthsData, int columnCount);

    bool buildInfluence();
    bool solve();

    int rhsCount() const { return columnCount; }
    const std::vector<Real>& potential() const { return potentialValues; }
    const std::vector<Real>& boundarySourceStrengths() const { return sourceStrengths; }

private:
    const Mesh& mesh;
    Logger& logger;
    std::vector<Real> doubletMatrix;
    std::vector<Real> sourceStrengths;
    std::vector<Real> rhs;
    std::vector<Real> potentialValues;
    int columnCount = 0;
};

} // namespace panel
