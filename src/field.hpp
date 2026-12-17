#pragma once

#include <string>

#include "types.hpp"

namespace panel {

class Logger;
class Mesh;
class PanelSolver;

// Computes the six velocity potentials on one Cartesian block and writes the
// Tecplot binary file.
class FieldPotential {
public:
    static bool computeAndWrite(const std::string& outputName, const Mesh& mesh,
                                const PanelSolver& solver,
                                const FieldBlock& block, Logger& logger);
};

}  // namespace panel
