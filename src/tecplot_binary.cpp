#include "tecplot.hpp"

#include <array>
#include <cstdint>
#include <fstream>
#include <new>
#include <string>
#include <vector>

#include "logger.hpp"

namespace apame {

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
        writeInt32(out, static_cast<std::int32_t>(
                            static_cast<unsigned char>(character)));
    }
    writeInt32(out, 0);
}

}  // namespace

bool TecplotFieldWriter::write(const std::string& outputName,
                               const std::vector<Real>& fieldPhi, int xCount,
                               int yCount, int zCount,
                               const FieldBlock& block, Logger& logger) {
    const std::int64_t planeCount =
        static_cast<std::int64_t>(xCount) * static_cast<std::int64_t>(yCount);
    const std::int64_t pointCount =
        planeCount * static_cast<std::int64_t>(zCount);

    std::vector<Real> outputValues;
    try {
        outputValues.resize(static_cast<std::size_t>(pointCount));
    } catch (const std::bad_alloc&) {
        logger.message("ERROR: Cannot allocate Tecplot output buffer");
        return false;
    }

    std::ofstream out(outputName,
                      std::ios::out | std::ios::binary | std::ios::trunc);
    if (!out.is_open()) {
        logger.message("ERROR: Cannot open " + outputName);
        return false;
    }

    const std::array<const char*, 9> variableNames = {
        "X", "Y", "Z", "Phi_Tx", "Phi_Ty", "Phi_Tz", "Phi_Rx", "Phi_Ry",
        "Phi_Rz"};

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

    writeFloat64(out, static_cast<double>(block.xmin));
    writeFloat64(out, static_cast<double>(
                         block.xmin + static_cast<Real>(xCount - 1) * block.dx));
    writeFloat64(out, static_cast<double>(block.ymin));
    writeFloat64(out, static_cast<double>(
                         block.ymin + static_cast<Real>(yCount - 1) * block.dy));
    writeFloat64(out, static_cast<double>(block.zmin));
    writeFloat64(out, static_cast<double>(
                         block.zmin + static_cast<Real>(zCount - 1) * block.dz));

    for (int dof = 0; dof < kDofCount; ++dof) {
        const std::size_t offset =
            static_cast<std::size_t>(dof) * static_cast<std::size_t>(pointCount);
        Real minimum = fieldPhi[offset];
        Real maximum = fieldPhi[offset];
        for (std::int64_t point = 1; point < pointCount; ++point) {
            const Real value = fieldPhi[offset + static_cast<std::size_t>(point)];
            if (value < minimum) {
                minimum = value;
            }
            if (value > maximum) {
                maximum = value;
            }
        }
        writeFloat64(out, static_cast<double>(minimum));
        writeFloat64(out, static_cast<double>(maximum));
    }

    for (int variable = 0; variable < 3; ++variable) {
        for (std::int64_t pointIndex = 0; pointIndex < pointCount;
             ++pointIndex) {
            const std::int64_t kIndex = pointIndex / planeCount;
            const std::int64_t remainder = pointIndex % planeCount;
            const std::int64_t jIndex = remainder / xCount;
            const std::int64_t iIndex = remainder % xCount;
            if (variable == 0) {
                outputValues[static_cast<std::size_t>(pointIndex)] =
                    block.xmin + static_cast<Real>(iIndex) * block.dx;
            } else if (variable == 1) {
                outputValues[static_cast<std::size_t>(pointIndex)] =
                    block.ymin + static_cast<Real>(jIndex) * block.dy;
            } else {
                outputValues[static_cast<std::size_t>(pointIndex)] =
                    block.zmin + static_cast<Real>(kIndex) * block.dz;
            }
        }
        out.write(reinterpret_cast<const char*>(outputValues.data()),
                  static_cast<std::streamsize>(
                      static_cast<std::size_t>(pointCount) * sizeof(Real)));
    }

    for (int dof = 0; dof < kDofCount; ++dof) {
        const Real* pointer =
            fieldPhi.data() +
            static_cast<std::size_t>(dof) * static_cast<std::size_t>(pointCount);
        out.write(reinterpret_cast<const char*>(pointer),
                  static_cast<std::streamsize>(
                      static_cast<std::size_t>(pointCount) * sizeof(Real)));
    }

    out.close();
    if (out.fail()) {
        logger.message("ERROR: Cannot finish " + outputName);
        return false;
    }
    return true;
}

}  // namespace apame
