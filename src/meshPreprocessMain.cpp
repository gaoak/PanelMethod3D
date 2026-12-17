#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "meshPreprocess.hpp"
#include "types.hpp"

using namespace panel;

namespace {

bool fileExists(const std::string& path) {
    std::ifstream input(path);
    return input.good();
}

bool parseReal(const std::string& text, Real& value) {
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

void printUsage() {
    std::cout
        << "Usage: MeshPreprocess <mesh-file> <x> <y> <z> [--warp-tol <ratio>] [-o "
           "<output-mesh-file>]\n"
        << "\n"
        << "Splits quads exceeding the relative warp tolerance (default 0.01).\n"
        << "Reads a closed Gmsh MSH 2.2 surface mesh, makes the panel winding consistent and\n"
        << "orients every closed component outward, then rewrites the mesh file.\n"
        << "<x> <y> <z> must be a point strictly outside the object(s).\n"
        << "Without -o the input mesh file is replaced in place; use -o to write a separate "
           "file.\n";
}

} // namespace

int main(int argc, char** argv) {
    std::vector<std::string> positional;
    std::string outputPath;
    Real warpTolerance = 0.01;
    for (int index = 1; index < argc; ++index) {
        const std::string argument = argv[index];
        if (argument == "-h" || argument == "--help") {
            printUsage();
            return 0;
        }
        if (argument == "--warp-tol") {
            if (++index >= argc || !parseReal(argv[index], warpTolerance) ||
                !std::isfinite(warpTolerance) || warpTolerance < 0) {
                std::cerr << "ERROR: --warp-tol requires a finite non-negative ratio\n";
                return 2;
            }
            continue;
        }
        if (argument == "-o" || argument == "--output") {
            if (index + 1 >= argc) {
                std::cerr << "ERROR: Missing output file after " << argument << "\n";
                return 2;
            }
            outputPath = argv[++index];
            continue;
        }
        positional.push_back(argument);
    }
    if (positional.size() != 4) {
        printUsage();
        return 2;
    }

    std::string inputPath = positional[0];
    if (!fileExists(inputPath)) {
        const bool hasMshSuffix =
            inputPath.size() >= 4 && inputPath.compare(inputPath.size() - 4, 4, ".msh") == 0;
        if (!hasMshSuffix && fileExists(inputPath + ".msh")) {
            inputPath += ".msh";
        }
    }

    Vec3 exteriorPoint{};
    if (!parseReal(positional[1], exteriorPoint.x) || !parseReal(positional[2], exteriorPoint.y) ||
        !parseReal(positional[3], exteriorPoint.z)) {
        std::cerr << "ERROR: Invalid exterior point coordinates\n";
        return 2;
    }
    if (outputPath.empty()) {
        outputPath = inputPath;
    }

    MeshPreprocessor preprocessor;
    std::string error;
    if (!preprocessor.read(inputPath, error)) {
        std::cerr << "ERROR: " << error << "\n";
        return 1;
    }
    std::cout << "Mesh: " << inputPath << "\n"
              << "Nodes: " << preprocessor.nodeCount()
              << ", surface panels: " << preprocessor.panelCount() << "\n";

    if (!preprocessor.splitWarpedQuads(warpTolerance, error)) {
        std::cerr << "ERROR: " << error << "\n";
        return 1;
    }
    std::cout << "Maximum relative quad warp: " << preprocessor.maximumWarp() << " (tolerance "
              << warpTolerance << ")\n"
              << "Quads split: " << preprocessor.splitCount()
              << ", final surface panels: " << preprocessor.panelCount() << "\n";
    if (!preprocessor.repairOrientation(exteriorPoint, error)) {
        std::cerr << "ERROR: " << error << "\n";
        return 1;
    }
    std::cout << "Connected components: " << preprocessor.componentCount() << "\n"
              << "Panels whose orientation changed: " << preprocessor.flippedPanelCount() << "\n";

    if (outputPath == inputPath && !preprocessor.changed()) {
        std::cout << "No mesh changes needed; input file was not modified.\n";
        return 0;
    }
    if (!preprocessor.write(outputPath, error)) {
        std::cerr << "ERROR: " << error << "\n";
        return 1;
    }
    std::cout << "Repaired mesh written to " << outputPath << "\n";
    return 0;
}
