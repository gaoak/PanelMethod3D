#include "field.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <new>
#include <vector>

#include "logger.hpp"
#include "mesh.hpp"
#include "panelSolver.hpp"
#include "tecplot.hpp"

namespace apame {

namespace {

bool gridAxisSize(Real axisMin, Real axisStep, Real axisMax, int& pointCount) {
    pointCount = 0;
    if (axisStep <= Real(0) || axisMax < axisMin) {
        return false;
    }
    const Real intervalCount = (axisMax - axisMin) / axisStep;
    const Real maximum = static_cast<Real>(std::numeric_limits<int>::max() - 1);
    if (intervalCount > maximum) {
        return false;
    }
    pointCount = static_cast<int>(std::llround(intervalCount)) + 1;
    const Real endpoint =
        axisMin + static_cast<Real>(pointCount - 1) * axisStep;
    const Real tolerance =
        Real(100) * std::numeric_limits<Real>::epsilon() *
        std::max({Real(1), std::abs(axisMin), std::abs(axisMax)});
    if (std::abs(endpoint - axisMax) > tolerance) {
        return false;
    }
    return true;
}

}  // namespace

bool FieldPotential::computeAndWrite(const std::string& outputName,
                                     const Mesh& mesh,
                                     const PanelSolver& solver,
                                     const FieldBlock& block, Logger& logger) {
    int xCount = 0;
    int yCount = 0;
    int zCount = 0;
    if (!gridAxisSize(block.xMin, block.dx, block.xMax, xCount)) {
        logger.message("ERROR: Invalid x grid [xmin,dx,xmax]");
        return false;
    }
    if (!gridAxisSize(block.yMin, block.dy, block.yMax, yCount)) {
        logger.message("ERROR: Invalid y grid [ymin,dy,ymax]");
        return false;
    }
    if (!gridAxisSize(block.zMin, block.dz, block.zMax, zCount)) {
        logger.message("ERROR: Invalid z grid [zmin,dz,zmax]");
        return false;
    }

    const std::int64_t planeCount =
        static_cast<std::int64_t>(xCount) * static_cast<std::int64_t>(yCount);
    const std::int64_t pointCount =
        planeCount * static_cast<std::int64_t>(zCount);

    std::vector<Real> fieldPhi;
    try {
        fieldPhi.assign(static_cast<std::size_t>(pointCount) * dofCount,
                        Real(0));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate field-potential arrays");
        return false;
    }

    const int panelCount = mesh.panelCount();
    const std::vector<Real>& sigma = solver.boundarySourceStrengths();
    const std::vector<Real>& potential = solver.potential();

#pragma omp parallel for schedule(static)
    for (std::int64_t pointIndex = 0; pointIndex < pointCount; ++pointIndex) {
        const std::int64_t zIndex = pointIndex / planeCount;
        const std::int64_t remainder = pointIndex % planeCount;
        const std::int64_t yIndex = remainder / xCount;
        const std::int64_t xIndex = remainder % xCount;
        const Real fieldX = block.xMin + static_cast<Real>(xIndex) * block.dx;
        const Real fieldY = block.yMin + static_cast<Real>(yIndex) * block.dy;
        const Real fieldZ = block.zMin + static_cast<Real>(zIndex) * block.dz;
        const Vec3 point{fieldX, fieldY, fieldZ};

        Real values[dofCount] = {};
        for (int panel = 0; panel < panelCount; ++panel) {
            Real doublet = 0;
            Real source = 0;
            mesh.panel(panel).influence(point, doublet, source);
            for (int dof = 0; dof < dofCount; ++dof) {
                const std::size_t index =
                    static_cast<std::size_t>(dof) * panelCount + panel;
                values[dof] = values[dof] + doublet * potential[index];
                values[dof] = values[dof] + source * sigma[index];
            }
        }
        for (int dof = 0; dof < dofCount; ++dof) {
            const std::size_t index =
                static_cast<std::size_t>(dof) *
                    static_cast<std::size_t>(pointCount) +
                static_cast<std::size_t>(pointIndex);
            fieldPhi[index] = values[dof];
        }
    }

    return TecplotFieldWriter::write(outputName, fieldPhi, xCount, yCount,
                                     zCount, block, logger);
}

}  // namespace apame
