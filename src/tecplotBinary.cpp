#include "tecplot.hpp"

#include <array>
#include <cstdint>
#include <fstream>
#include <limits>
#include <new>
#include <string>
#include <vector>

#include "logger.hpp"

namespace panel {

namespace {

void writeInt32(std::ofstream& out, std::int32_t value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

void writeFloat32(std::ofstream& out, float value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

void writeFloat64(std::ofstream& out, double value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

void writeBinaryString(std::ofstream& out, const std::string& text) {
    for (char character : text) {
        writeInt32(out, static_cast<std::int32_t>(static_cast<unsigned char>(character)));
    }
    writeInt32(out, 0);
}

} // namespace

TecplotFieldWriter::TecplotFieldWriter(const std::string& outputNameData, int xCountData,
                                       int yCountData, int zCountData, const FieldBlock& blockData,
                                       Logger& loggerData)
    : outputName(outputNameData), logger(loggerData), xCount(xCountData), yCount(yCountData),
      zCount(zCountData), block(blockData),
      planeCount(static_cast<std::int64_t>(xCountData) * static_cast<std::int64_t>(yCountData)),
      pointCount(planeCount * static_cast<std::int64_t>(zCountData)) {
    minimums.fill(std::numeric_limits<Real>::infinity());
    maximums.fill(-std::numeric_limits<Real>::infinity());
}

bool TecplotFieldWriter::begin() {
    const std::int64_t planeBytes = planeCount * static_cast<std::int64_t>(sizeof(Real));
    std::vector<Real> coordinatePlane;
    try {
        coordinatePlane.resize(static_cast<std::size_t>(planeCount));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate Tecplot output buffer");
        return false;
    }

    out.open(outputName, std::ios::out | std::ios::binary | std::ios::trunc);
    if (!out.is_open()) {
        logger.message("ERROR: Cannot open " + outputName);
        return false;
    }

    const std::array<const char*, 9> variableNames = {
        "X", "Y", "Z", "Phi_Tx", "Phi_Ty", "Phi_Tz", "Phi_Rx", "Phi_Ry", "Phi_Rz"};

    out.write("#!TDV112", 8);
    writeInt32(out, 1);
    writeInt32(out, 0);
    writeBinaryString(out, "");
    writeInt32(out, 9);
    for (const char* name : variableNames) {
        writeBinaryString(out, name);
    }

    writeFloat32(out, 299.0f);
    writeBinaryString(out, "ZONE 0");
    writeInt32(out, -1);
    writeInt32(out, -1);
    writeFloat64(out, 0.0);
    writeInt32(out, -1);
    writeInt32(out, 0);
    writeInt32(out, 0);
    writeInt32(out, 0);
    writeInt32(out, 0);
    writeInt32(out, static_cast<std::int32_t>(xCount));
    writeInt32(out, static_cast<std::int32_t>(yCount));
    writeInt32(out, static_cast<std::int32_t>(zCount));
    writeInt32(out, 0);

    writeFloat32(out, 357.0f);
    writeFloat32(out, 299.0f);
    const std::int32_t dataType = (sizeof(Real) == 8) ? 2 : 1;
    for (int index = 0; index < 9; ++index) {
        writeInt32(out, dataType);
    }
    writeInt32(out, 0);
    writeInt32(out, 0);
    writeInt32(out, -1);

    rangeOffset = static_cast<std::streamoff>(out.tellp());
    for (int index = 0; index < 18; ++index) {
        writeFloat64(out, 0.0);
    }
    const std::int64_t dataStart =
        static_cast<std::int64_t>(rangeOffset) + 18 * static_cast<std::int64_t>(sizeof(double));
    potentialDataStart = dataStart + 3 * pointCount * static_cast<std::int64_t>(sizeof(Real));

    for (int variable = 0; variable < 3; ++variable) {
        for (int zIndex = 0; zIndex < zCount; ++zIndex) {
            for (std::int64_t yIndex = 0; yIndex < yCount; ++yIndex) {
                for (std::int64_t xIndex = 0; xIndex < xCount; ++xIndex) {
                    const std::int64_t planeIndex = yIndex * xCount + xIndex;
                    if (variable == 0) {
                        coordinatePlane[static_cast<std::size_t>(planeIndex)] =
                            block.xMin + static_cast<Real>(xIndex) * block.dx;
                    } else if (variable == 1) {
                        coordinatePlane[static_cast<std::size_t>(planeIndex)] =
                            block.yMin + static_cast<Real>(yIndex) * block.dy;
                    } else {
                        coordinatePlane[static_cast<std::size_t>(planeIndex)] =
                            block.zMin + static_cast<Real>(zIndex) * block.dz;
                    }
                }
            }
            out.write(reinterpret_cast<const char*>(coordinatePlane.data()),
                      static_cast<std::streamsize>(planeBytes));
        }
    }

    if (!out.good()) {
        logger.message("ERROR: Cannot write " + outputName);
        failed = true;
        return false;
    }
    begun = true;
    return true;
}

bool TecplotFieldWriter::writePlane(int zIndex, const std::vector<Real>& planePhi) {
    if (!begun || failed || zIndex < 0 || zIndex >= zCount ||
        planePhi.size() !=
            static_cast<std::size_t>(dofCount) * static_cast<std::size_t>(planeCount)) {
        logger.message("ERROR: Invalid field plane write request");
        failed = true;
        return false;
    }

    const std::int64_t planeBytes = planeCount * static_cast<std::int64_t>(sizeof(Real));
    for (int dof = 0; dof < dofCount; ++dof) {
        const std::size_t offset =
            static_cast<std::size_t>(dof) * static_cast<std::size_t>(planeCount);
        for (std::int64_t point = 0; point < planeCount; ++point) {
            const Real value = planePhi[offset + static_cast<std::size_t>(point)];
            if (value < minimums[dof]) {
                minimums[dof] = value;
            }
            if (value > maximums[dof]) {
                maximums[dof] = value;
            }
        }
    }

    for (int dof = 0; dof < dofCount; ++dof) {
        const std::int64_t offset =
            potentialDataStart +
            static_cast<std::int64_t>(dof) * pointCount * static_cast<std::int64_t>(sizeof(Real)) +
            static_cast<std::int64_t>(zIndex) * planeBytes;
        out.seekp(static_cast<std::streamoff>(offset));
        const Real* values =
            planePhi.data() + static_cast<std::size_t>(dof) * static_cast<std::size_t>(planeCount);
        out.write(reinterpret_cast<const char*>(values), static_cast<std::streamsize>(planeBytes));
    }

    if (!out.good()) {
        logger.message("ERROR: Cannot write " + outputName);
        failed = true;
        return false;
    }
    return true;
}

bool TecplotFieldWriter::finish() {
    if (!begun || failed) {
        return false;
    }
    out.seekp(rangeOffset);
    writeFloat64(out, static_cast<double>(block.xMin));
    writeFloat64(out, static_cast<double>(block.xMin + static_cast<Real>(xCount - 1) * block.dx));
    writeFloat64(out, static_cast<double>(block.yMin));
    writeFloat64(out, static_cast<double>(block.yMin + static_cast<Real>(yCount - 1) * block.dy));
    writeFloat64(out, static_cast<double>(block.zMin));
    writeFloat64(out, static_cast<double>(block.zMin + static_cast<Real>(zCount - 1) * block.dz));
    for (int dof = 0; dof < dofCount; ++dof) {
        writeFloat64(out, static_cast<double>(minimums[dof]));
        writeFloat64(out, static_cast<double>(maximums[dof]));
    }

    if (!out.good()) {
        logger.message("ERROR: Cannot finish " + outputName);
        failed = true;
        return false;
    }
    out.close();
    if (out.fail()) {
        logger.message("ERROR: Cannot finish " + outputName);
        failed = true;
        return false;
    }
    return true;
}

} // namespace panel
