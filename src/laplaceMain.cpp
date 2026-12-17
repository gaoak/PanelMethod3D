#include <iostream>
#include <string>
#include <vector>

#include "laplaceBoundaryCondition.hpp"
#include "laplaceSolver.hpp"
#include "logger.hpp"
#include "mesh.hpp"
#include "solverDriver.hpp"
#include "tecplot.hpp"
#include "types.hpp"

using namespace panel;

int main(int argc, char** argv) {
    printPrecision();

    SolverArguments arguments;
    if (!parseSolverArguments(argc, argv, "LaplaceSolver", arguments)) {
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

    LaplaceSolver solver(mesh, logger);

    logger.message("Applying Neumann boundary condition...");
    if (!solver.prepareBoundaryConditions(laplaceBoundaryNeumannValue)) {
        return 1;
    }

    logger.message("Calculating source and doublet influences...");
    if (!solver.buildInfluence()) {
        return 1;
    }

    logger.message("Solving the potential system...");
    if (!solver.solvePotential()) {
        return 1;
    }

    const std::vector<std::string> potentialNames = {"Phi"};
    if (!TecplotPotentialWriter::write("potential.dat", mesh, solver.potential(), 1, potentialNames,
                                       logger)) {
        return 1;
    }
    if (!computeFieldBlocks(mesh, solver.potential(), solver.boundarySourceStrengths(), 1,
                            potentialNames, arguments.fieldBlocks, logger)) {
        return 1;
    }

    std::cout << "\nBoundary potential written to potential.dat\n";
    if (!arguments.fieldBlocks.empty()) {
        std::cout << "Field potential written to " << arguments.fieldBlocks.size()
                  << " field_potential<N>.plt file(s)\n";
    }
    logger.logLine("Job complete");
    return 0;
}
