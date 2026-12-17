#include "tecplot.hpp"

#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#include "logger.hpp"
#include "mesh.hpp"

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

} // namespace

bool TecplotPotentialWriter::write(const std::string& outputName, const Mesh& mesh,
                                   const std::vector<Real>& potential, int potentialCount,
                                   const std::vector<std::string>& variableNames, Logger& logger) {
    const int nodeCount = mesh.nodeCount();
    const int panelCount = mesh.panelCount();
    if (potentialCount <= 0 || variableNames.size() != static_cast<std::size_t>(potentialCount) ||
        potential.size() !=
            static_cast<std::size_t>(panelCount) * static_cast<std::size_t>(potentialCount)) {
        logger.message("ERROR: Invalid boundary potential data");
        return false;
    }

    std::ofstream out(outputName, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        logger.message("ERROR: Cannot open " + outputName);
        return false;
    }

    out << "TITLE = \"Boundary potential\"\n";
    out << "VARIABLES = \"X\", \"Y\", \"Z\"";
    for (const std::string& name : variableNames) {
        out << ", \"" << name << "\"";
    }
    out << ", \"Normal_X\", \"Normal_Y\", \"Normal_Z\"\n";
    out << "ZONE T=\"Boundary\", N=" << nodeCount << ", E=" << panelCount
        << ", DATAPACKING=BLOCK, ZONETYPE=FEQUADRILATERAL, "
           "VARLOCATION=([4-"
        << (potentialCount + 6) << "]=CELLCENTERED)\n";

    std::vector<Real> values;

    values.resize(static_cast<std::size_t>(nodeCount));
    for (int index = 0; index < nodeCount; ++index) {
        values[static_cast<std::size_t>(index)] = mesh.nodes()[index].x;
    }
    writeRealBlock(out, values);
    for (int index = 0; index < nodeCount; ++index) {
        values[static_cast<std::size_t>(index)] = mesh.nodes()[index].y;
    }
    writeRealBlock(out, values);
    for (int index = 0; index < nodeCount; ++index) {
        values[static_cast<std::size_t>(index)] = mesh.nodes()[index].z;
    }
    writeRealBlock(out, values);

    values.resize(static_cast<std::size_t>(panelCount));
    for (int column = 0; column < potentialCount; ++column) {
        for (int panel = 0; panel < panelCount; ++panel) {
            values[static_cast<std::size_t>(panel)] =
                potential[static_cast<std::size_t>(column) * panelCount + panel];
        }
        writeRealBlock(out, values);
    }

    for (int axis = 0; axis < 3; ++axis) {
        for (int panel = 0; panel < panelCount; ++panel) {
            const Vec3& normal = mesh.panel(panel).normal();
            values[static_cast<std::size_t>(panel)] =
                (axis == 0) ? normal.x : ((axis == 1) ? normal.y : normal.z);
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

} // namespace panel
