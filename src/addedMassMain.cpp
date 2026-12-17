#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "addedMassSolver.hpp"
#include "logger.hpp"
#include "mesh.hpp"
#include "solverDriver.hpp"
#include "tecplot.hpp"
#include "types.hpp"

using namespace panel;

namespace {

bool writeAddedMass(const std::string& outputName, const AddedMassMatrix& matrix) {
    std::ofstream out(outputName, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        return false;
    }
    out << "# Rows/columns: Tx Ty Tz Rx Ry Rz\n";
    out << std::scientific << std::setprecision(15);
    for (int row = 0; row < dofCount; ++row) {
        for (int column = 0; column < dofCount; ++column) {
            out << ' ' << std::setw(24)
                << matrix[static_cast<std::size_t>(row)][static_cast<std::size_t>(column)];
        }
        out << '\n';
    }
    out.flush();
    return out.good();
}

void printMatrix(const AddedMassMatrix& matrix) {
    std::cout << std::scientific << std::setprecision(5);
    for (int row = 0; row < dofCount; ++row) {
        for (int column = 0; column < dofCount; ++column) {
            std::cout << ' ' << std::setw(13)
                      << matrix[static_cast<std::size_t>(row)][static_cast<std::size_t>(column)];
        }
        std::cout << '\n';
    }
}

} // namespace

int main(int argc, char** argv) {
    printPrecision();

    SolverArguments arguments;
    if (!parseSolverArguments(argc, argv, "AddedMassSolver", arguments)) {
        return 1;
    }

    Logger logger(arguments.meshStem + ".log");
    if (!logger.isOpen()) {
        std::cout << "ERROR: Cannot open " << arguments.meshStem << ".log\n";
        return 1;
    }

    Mesh mesh;
    if (!loadMesh(arguments.meshStem, logger, mesh)) {
        return 1;
    }

    AddedMassSolver solver(mesh, logger);

    logger.message("Building six rigid-body boundary conditions...");
    if (!solver.prepareBoundaryConditions()) {
        return 1;
    }

    logger.message("Calculating source and doublet influences...");
    if (!solver.buildInfluence()) {
        return 1;
    }

    logger.message("Solving the six potential systems...");
    if (!solver.solvePotential()) {
        return 1;
    }

    solver.computeAddedMass();

    const std::vector<std::string> potentialNames = {"Phi_Tx", "Phi_Ty", "Phi_Tz",
                                                     "Phi_Rx", "Phi_Ry", "Phi_Rz"};
    if (!TecplotPotentialWriter::write("potential.dat", mesh, solver.potential(), dofCount,
                                       potentialNames, logger)) {
        return 1;
    }
    if (!computeFieldBlocks(mesh, solver.potential(), solver.boundarySourceStrengths(), dofCount,
                            potentialNames, arguments.fieldBlocks, logger)) {
        return 1;
    }

    if (!writeAddedMass("added_mass.dat", solver.addedMass())) {
        logger.message("ERROR: Cannot write added_mass.dat");
        return 1;
    }

    std::cout << "\nAdded-mass matrix:\n";
    printMatrix(solver.addedMass());
    std::cout << "\nPotential functions written to potential.dat\n";
    if (!arguments.fieldBlocks.empty()) {
        std::cout << "Field potential written to " << arguments.fieldBlocks.size()
                  << " field_potential<N>.plt file(s)\n";
    }
    std::cout << "Added-mass matrix written to added_mass.dat\n";
    logger.logLine("Job complete");
    return 0;
}
