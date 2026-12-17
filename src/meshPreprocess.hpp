#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "types.hpp"

namespace panel {

// Repairs the local winding and global outward orientation of a closed
// surface mesh read from a Gmsh MSH 2.2 ASCII file.  The caller supplies a
// point that is known to lie outside the object; it is used to decide which
// side of the surface is the exterior.
class MeshPreprocessor {
public:
    bool read(const std::string& inputPath, std::string& error);
    bool splitWarpedQuads(Real tolerance, std::string& error);
    bool repairOrientation(const Vec3& exteriorPoint, std::string& error);
    bool write(const std::string& outputPath, std::string& error) const;

    int nodeCount() const { return static_cast<int>(nodePositions.size()); }
    int panelCount() const { return static_cast<int>(surfaceElements.size()); }
    int componentCount() const { return componentCountValue; }
    int flippedPanelCount() const { return flippedPanelCountValue; }
    int splitCount() const { return splitCountValue; }
    Real maximumWarp() const { return maximumWarpValue; }
    bool changed() const { return flippedPanelCountValue > 0 || splitCountValue > 0; }

private:
    struct SurfaceElement {
        std::size_t lineIndex = 0;
        int elementId = 0;
        int elementType = 0;
        std::vector<int> tags;
        std::vector<int> nodeIds;
    };

    // Returns the cyclic node order of a panel, optionally reversed.  The
    // reversal keeps the first node and reverses the remaining nodes, which
    // flips the panel normal (same convention as the solver).
    int orientedNodes(int panelIndex, bool flipped, int out[4]) const;

    std::vector<std::string> lines;
    std::vector<Vec3> nodePositions;
    std::vector<SurfaceElement> surfaceElements;
    std::vector<char> flipFlags;
    std::size_t countLine = 0;
    int elementCount = 0;
    int maxElementId = 0;
    int splitCountValue = 0;
    Real maximumWarpValue = 0;
    int componentCountValue = 0;
    int flippedPanelCountValue = 0;
};

} // namespace panel
