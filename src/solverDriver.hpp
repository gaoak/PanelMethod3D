#pragma once

#include <string>
#include <vector>

#include "types.hpp"

namespace panel {

class Logger;
class Mesh;

struct SolverArguments {
    std::string meshStem;
    std::vector<FieldBlock> fieldBlocks;
};

void printPrecision();

bool parseSolverArguments(int argc, char** argv, const std::string& executableName,
                          SolverArguments& arguments);

// Logs the mesh-loading messages and builds the panel geometry.
bool loadMesh(const std::string& meshStem, Logger& logger, Mesh& mesh);

// Computes and writes all requested field blocks.
bool computeFieldBlocks(const Mesh& mesh, const std::vector<Real>& potential,
                        const std::vector<Real>& sourceStrengths, int potentialCount,
                        const std::vector<std::string>& variableNames,
                        const std::vector<FieldBlock>& fieldBlocks, Logger& logger);

} // namespace panel
