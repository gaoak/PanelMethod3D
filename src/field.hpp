#pragma once

#include <string>
#include <vector>

#include "types.hpp"

namespace panel {

class Logger;
class Mesh;

// Computes velocity potentials on one Cartesian block and writes the Tecplot
// binary file.  potential and sourceStrengths are column-major with
// potentialCount columns.
class FieldPotential {
public:
    static bool computeAndWrite(const std::string& outputName, const Mesh& mesh,
                                const std::vector<Real>& potential,
                                const std::vector<Real>& sourceStrengths, int potentialCount,
                                const std::vector<std::string>& variableNames,
                                const FieldBlock& block, Logger& logger);
};

} // namespace panel
