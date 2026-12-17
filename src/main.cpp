#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "field.hpp"
#include "logger.hpp"
#include "mesh.hpp"
#include "panelSolver.hpp"
#include "tecplot.hpp"
#include "types.hpp"

using namespace panel;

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

bool writeAddedMass(const std::string& outputName,
                    const std::array<std::array<Real, dofCount>, dofCount>& matrix) {
    std::ofstream out(outputName, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        return false;
    }
    out << "# Rows/columns: Tx Ty Tz Rx Ry Rz\n";
    out << std::scientific << std::setprecision(15);
    for (int row = 0; row < dofCount; ++row) {
        for (int column = 0; column < dofCount; ++column) {
            out << ' ' << std::setw(24) << matrix[row][column];
        }
        out << '\n';
    }
    out.flush();
    return out.good();
}

void printMatrix(const std::array<std::array<Real, dofCount>, dofCount>& matrix) {
    std::cout << std::scientific << std::setprecision(5);
    for (int row = 0; row < dofCount; ++row) {
        for (int column = 0; column < dofCount; ++column) {
            std::cout << ' ' << std::setw(13) << matrix[row][column];
        }
        std::cout << '\n';
    }
}

} // namespace

int main(int argc, char** argv) {
    std::cout << "Floating-point precision: " << (sizeof(Real) * 8) << "-bit ("
              << std::numeric_limits<Real>::digits10 << " decimal digits)\n";

    const int argumentCount = argc - 1;
    const std::string meshStem = (argc >= 2) ? std::string(argv[1]) : "";
    if (meshStem.empty() || argumentCount < 1 || ((argumentCount - 1) % 9) != 0) {
        std::cout << "Usage: PanelMethod3D <mesh-name-without-.msh> "
                     "[xmin dx xmax ymin dy ymax zmin dz zmax]...\n";
        return 1;
    }

    const int fieldBlockCount = (argumentCount - 1) / 9;
    std::vector<FieldBlock> fieldBlocks(fieldBlockCount);
    for (int block = 0; block < fieldBlockCount; ++block) {
        Real parameters[9];
        for (int parameter = 0; parameter < 9; ++parameter) {
            const std::string argument = argv[2 + 9 * block + parameter];
            if (!parseRealArgument(argument, parameters[parameter])) {
                std::cout << "ERROR: Invalid field-grid block " << block << " parameter "
                          << (parameter + 1) << ".\n";
                return 1;
            }
        }
        fieldBlocks[block] =
            FieldBlock{parameters[0], parameters[1], parameters[2], parameters[3], parameters[4],
                       parameters[5], parameters[6], parameters[7], parameters[8]};
    }

    Logger logger(meshStem + ".log");
    if (!logger.isOpen()) {
        std::cout << "ERROR: Cannot open " << meshStem << ".log\n";
        return 1;
    }

    Mesh mesh;
    PanelSolver solver(mesh, logger);

    logger.message("Reading Gmsh surface mesh...");
    if (!mesh.readMsh(meshStem, logger)) {
        return 1;
    }

    logger.message("Calculating panel geometry...");
    if (!mesh.orientOutward(logger) || !mesh.buildGeometry(logger)) {
        return 1;
    }

    logger.message("Building six rigid-body boundary conditions...");
    if (!solver.prepareBoundaryConditions()) {
        return 1;
    }

    logger.message("Calculating source and doublet influences...");
    if (!solver.buildInfluence()) {
        return 1;
    }

    logger.message("Solving the six potential systems...");
    if (!solver.solve()) {
        return 1;
    }

    solver.computeAddedMass();

    if (!TecplotPotentialWriter::write("potential.dat", mesh, solver, logger)) {
        return 1;
    }

    for (int block = 0; block < fieldBlockCount; ++block) {
        std::ostringstream message;
        message << "Calculating field potential block " << block << " (" << (block + 1) << "/"
                << fieldBlockCount << ")...";
        logger.message(message.str());

        std::ostringstream outputName;
        outputName << "field_potential" << block << ".plt";
        if (!FieldPotential::computeAndWrite(outputName.str(), mesh, solver, fieldBlocks[block],
                                             logger)) {
            return 1;
        }
    }

    if (!writeAddedMass("added_mass.dat", solver.addedMass())) {
        logger.message("ERROR: Cannot write added_mass.dat");
        return 1;
    }

    std::cout << "\nAdded-mass matrix:\n";
    printMatrix(solver.addedMass());
    std::cout << "\nPotential functions written to potential.dat\n";
    if (fieldBlockCount > 0) {
        std::cout << "Field potential written to " << fieldBlockCount
                  << " field_potential<N>.plt file(s)\n";
    }
    std::cout << "Added-mass matrix written to added_mass.dat\n";
    logger.logLine("Job complete");
    return 0;
}
