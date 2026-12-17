#pragma once

#include <string>
#include <vector>

#include "types.hpp"

namespace apame {

class Logger;
class Mesh;
class PanelSolver;

// ASCII Tecplot FE file with the six boundary potentials (potential.dat).
class TecplotPotentialWriter {
public:
    static bool write(const std::string& outputName, const Mesh& mesh,
                      const PanelSolver& solver, Logger& logger);
};

// Binary Tecplot TDV112 ordered-zone file for one field block.
class TecplotFieldWriter {
public:
    static bool write(const std::string& outputName,
                      const std::vector<Real>& fieldPhi, int xCount,
                      int yCount, int zCount, const FieldBlock& block,
                      Logger& logger);
};

}  // namespace apame
