#include "solverDriver.hpp"

#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "field.hpp"
#include "logger.hpp"
#include "mesh.hpp"

namespace panel {

namespace {

bool parseRealArgument(const std::string& text, Real& value) {
    std::string normalized = text;
    for (char& character : normalized) {
        if (character == 'D' || character == 'd') {
            character = 'E';
        }
    }
    std::istringstream stream(normalized);
    Real parsed = 0;
    stream >> parsed;
    if (stream.fail()) {
        return false;
    }
    stream >> std::ws;
    if (!stream.eof()) {
        return false;
    }
    value = parsed;
    return true;
}

} // namespace

void printPrecision() {
    std::cout << "Floating-point precision: " << (sizeof(Real) * 8) << "-bit ("
              << std::numeric_limits<Real>::digits10 << " decimal digits)\n";
}

bool parseSolverArguments(int argc, char** argv, const std::string& executableName,
                          SolverArguments& arguments) {
    arguments.meshStem.clear();
    arguments.fieldBlocks.clear();

    const int argumentCount = argc - 1;
    const std::string meshStem = (argc >= 2) ? std::string(argv[1]) : "";
    if (meshStem.empty() || argumentCount < 1 || ((argumentCount - 1) % 9) != 0) {
        std::cout << "Usage: " << executableName
                  << " <mesh-name-without-.msh> [xmin dx xmax ymin dy ymax zmin dz zmax]...\n";
        return false;
    }

    arguments.meshStem = meshStem;
    const int fieldBlockCount = (argumentCount - 1) / 9;
    arguments.fieldBlocks.resize(static_cast<std::size_t>(fieldBlockCount));
    for (int block = 0; block < fieldBlockCount; ++block) {
        Real parameters[9];
        for (int parameter = 0; parameter < 9; ++parameter) {
            const std::string argument = argv[2 + 9 * block + parameter];
            if (!parseRealArgument(argument, parameters[parameter])) {
                std::cout << "ERROR: Invalid field-grid block " << block << " parameter "
                          << (parameter + 1) << ".\n";
                return false;
            }
        }
        arguments.fieldBlocks[static_cast<std::size_t>(block)] =
            FieldBlock{parameters[0], parameters[1], parameters[2], parameters[3], parameters[4],
                       parameters[5], parameters[6], parameters[7], parameters[8]};
    }
    return true;
}

bool loadMesh(const std::string& meshStem, Logger& logger, Mesh& mesh) {
    logger.message("Reading Gmsh surface mesh...");
    if (!mesh.readMsh(meshStem, logger)) {
        return false;
    }
    logger.message("Calculating panel geometry...");
    if (!mesh.orientOutward(logger) || !mesh.buildGeometry(logger)) {
        return false;
    }
    return true;
}

bool computeFieldBlocks(const Mesh& mesh, const std::vector<Real>& potential,
                        const std::vector<Real>& sourceStrengths, int potentialCount,
                        const std::vector<std::string>& variableNames,
                        const std::vector<FieldBlock>& fieldBlocks, Logger& logger) {
    for (std::size_t block = 0; block < fieldBlocks.size(); ++block) {
        std::ostringstream message;
        message << "Calculating field potential block " << block << " (" << (block + 1) << "/"
                << fieldBlocks.size() << ")...";
        logger.message(message.str());

        std::ostringstream outputName;
        outputName << "field_potential" << block << ".plt";
        if (!FieldPotential::computeAndWrite(outputName.str(), mesh, potential, sourceStrengths,
                                             potentialCount, variableNames, fieldBlocks[block],
                                             logger)) {
            return false;
        }
    }
    return true;
}

} // namespace panel
