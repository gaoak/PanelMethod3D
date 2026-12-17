#include "tecplot.hpp"

#include <fstream>
#include <iomanip>
#include <vector>

#include "logger.hpp"
#include "mesh.hpp"
#include "panelSolver.hpp"

namespace panel {

namespace {

void writeRealBlock(std::ostream& out, const std::vector<Real>& values) {
    out << std::scientific << std::setprecision(15);
    for (std::size_t index = 0; index < values.size(); ++index) {
        out << ' ' << std::setw(24) << values[index];
        if ((index + 1) % 5 == 0 || index + 1 == values.size()) {
            out << '\n';
        }
    }
}

}  // namespace

bool TecplotPotentialWriter::write(const std::string& outputName,
                                   const Mesh& mesh, const PanelSolver& solver,
                                   Logger& logger) {
    std::ofstream out(outputName, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        logger.message("ERROR: Cannot open " + outputName);
        return false;
    }

    out << "TITLE = \"PanelMethod3D boundary potential\"\n";
    out << "VARIABLES = \"X\", \"Y\", \"Z\", \"Phi_Tx\", \"Phi_Ty\", "
           "\"Phi_Tz\", \"Phi_Rx\", \"Phi_Ry\", \"Phi_Rz\", \"Normal_X\", "
           "\"Normal_Y\", \"Normal_Z\"\n";
    out << "ZONE T=\"Boundary\", N=" << mesh.nodeCount()
        << ", E=" << mesh.panelCount()
        << ", DATAPACKING=BLOCK, ZONETYPE=FEQUADRILATERAL, "
           "VARLOCATION=([4-12]=CELLCENTERED)\n";

    const int nodeCount = mesh.nodeCount();
    const int panelCount = mesh.panelCount();
    std::vector<Real> values;

    values.resize(nodeCount);
    for (int index = 0; index < nodeCount; ++index) {
        values[index] = mesh.nodes()[index].x;
    }
    writeRealBlock(out, values);
    for (int index = 0; index < nodeCount; ++index) {
        values[index] = mesh.nodes()[index].y;
    }
    writeRealBlock(out, values);
    for (int index = 0; index < nodeCount; ++index) {
        values[index] = mesh.nodes()[index].z;
    }
    writeRealBlock(out, values);

    values.resize(panelCount);
    const std::vector<Real>& potential = solver.potential();
    for (int dof = 0; dof < dofCount; ++dof) {
        for (int panel = 0; panel < panelCount; ++panel) {
            values[panel] =
                potential[static_cast<std::size_t>(dof) * panelCount + panel];
        }
        writeRealBlock(out, values);
    }

    for (int axis = 0; axis < 3; ++axis) {
        for (int panel = 0; panel < panelCount; ++panel) {
            const Vec3& normal = mesh.panel(panel).normal();
            values[panel] = (axis == 0) ? normal.x
                                        : ((axis == 1) ? normal.y : normal.z);
        }
        writeRealBlock(out, values);
    }

    for (int panel = 0; panel < panelCount; ++panel) {
        const Panel& current = mesh.panel(panel);
        out << ' ' << std::setw(10) << current.nodeId(0);
        out << ' ' << std::setw(10) << current.nodeId(1);
        out << ' ' << std::setw(10) << current.nodeId(2);
        out << ' ' << std::setw(10)
            << (current.nodeCount() == 4 ? current.nodeId(3) : current.nodeId(2));
        out << '\n';
    }

    out.flush();
    if (out.fail()) {
        logger.message("ERROR: Cannot write " + outputName);
        return false;
    }
    return true;
}

}  // namespace panel
