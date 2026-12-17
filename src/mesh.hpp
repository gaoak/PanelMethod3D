#pragma once

#include <memory>
#include <string>
#include <vector>

#include "panel.hpp"
#include "types.hpp"

namespace apame {

class Logger;

// Surface mesh read from a Gmsh MSH 2.2 ASCII file.
class Mesh {
public:
    bool readMsh(const std::string& fileStem, Logger& logger);
    bool orientOutward(Logger& logger);
    bool buildGeometry(Logger& logger);

    int nodeCount() const { return static_cast<int>(nodes_.size()); }
    int panelCount() const { return static_cast<int>(panels_.size()); }
    const std::vector<Vec3>& nodes() const { return nodes_; }
    const Panel& panel(int index) const { return *panels_[index]; }

private:
    std::vector<Vec3> nodes_;
    std::vector<std::unique_ptr<Panel>> panels_;
};

}  // namespace apame
