#pragma once

#include <memory>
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
    int panelCount() const { return static_cast<int>(panelList.size()); }
    const std::vector<Vec3>& nodes() const { return nodePositions; }
    const Panel& panel(int index) const { return *panelList[index]; }

private:
    std::vector<Vec3> nodePositions;
    std::vector<std::unique_ptr<Panel>> panelList;
};

}  // namespace panel
