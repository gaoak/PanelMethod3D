#pragma once

#include <string>
#include <vector>

#include "panel.hpp"
#include "types.hpp"

namespace panel {

class Logger;

// Surface mesh read from a Gmsh MSH 2.2 ASCII file.
class Mesh {
public:
    bool readMsh(const std::string& fileStem, Logger& logger);
    bool orientOutward(Logger& logger);
    bool buildGeometry(Logger& logger);

    int nodeCount() const { return static_cast<int>(nodePositions.size()); }
    int panelCount() const { return static_cast<int>(panelOrder.size()); }
    const std::vector<Vec3>& nodes() const { return nodePositions; }

    const Panel& panel(int index) const;
    Panel& panel(int index);
    const Vec3& collocationPoint(int index) const;

    // Computes the constant source/doublet influence of one panel at a point
    // without virtual dispatch.
    void influence(int panelIndex, const Vec3& point, Real& doublet, Real& source) const;

private:
    struct PanelRef {
        bool isQuad = false;
        int index = 0;
    };

    std::vector<Vec3> nodePositions;
    std::vector<TrianglePanel> trianglePanels;
    std::vector<QuadPanel> quadPanels;
    std::vector<PanelRef> panelOrder;
};

} // namespace panel
