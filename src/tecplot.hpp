#pragma once

#include <array>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

#include "types.hpp"

namespace panel {

class Logger;
class Mesh;
class PanelSolver;

// ASCII Tecplot FE file with the six boundary potentials (potential.dat).
class TecplotPotentialWriter {
public:
    static bool write(const std::string& outputName, const Mesh& mesh, const PanelSolver& solver,
                      Logger& logger);
};

// Streaming binary Tecplot TDV112 ordered-zone writer for one field block.
// The header and coordinate arrays are written by begin(), potential planes
// are written by writePlane(), and the variable ranges are filled in by
// finish().
class TecplotFieldWriter {
public:
    TecplotFieldWriter(const std::string& outputNameData, int xCountData, int yCountData,
                       int zCountData, const FieldBlock& blockData, Logger& loggerData);

    bool begin();
    bool writePlane(int zIndex, const std::vector<Real>& planePhi);
    bool finish();

private:
    std::string outputName;
    Logger& logger;
    int xCount;
    int yCount;
    int zCount;
    FieldBlock block;
    std::int64_t planeCount;
    std::int64_t pointCount;
    std::ofstream out;
    std::streamoff rangeOffset = 0;
    std::int64_t potentialDataStart = 0;
    std::array<Real, dofCount> minimums{};
    std::array<Real, dofCount> maximums{};
    bool begun = false;
    bool failed = false;
};

} // namespace panel
