#include "mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <unordered_map>

#include "logger.hpp"

namespace panel {

namespace {

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return std::string();
    }
    const auto last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

int findRoot(std::vector<int>& parent, int index) {
    int root = index;
    while (parent[root] != root) {
        root = parent[root];
    }
    while (parent[index] != index) {
        const int next = parent[index];
        parent[index] = root;
        index = next;
    }
    return root;
}

void unite(std::vector<int>& parent, std::vector<int>& sizes, int first, int second) {
    int firstRoot = findRoot(parent, first);
    int secondRoot = findRoot(parent, second);
    if (firstRoot == secondRoot) {
        return;
    }
    if (sizes[firstRoot] < sizes[secondRoot]) {
        std::swap(firstRoot, secondRoot);
    }
    parent[secondRoot] = firstRoot;
    sizes[firstRoot] += sizes[secondRoot];
}

struct EdgeRecord {
    int count = 0;
    int balance = 0;
    int firstPanel = -1;
    int secondPanel = -1;
};

} // namespace

const Panel& Mesh::panel(int index) const {
    const PanelRef& reference = panelOrder[index];
    return reference.isQuad ? static_cast<const Panel&>(quadPanels[reference.index])
                            : static_cast<const Panel&>(trianglePanels[reference.index]);
}

Panel& Mesh::panel(int index) {
    const PanelRef& reference = panelOrder[index];
    return reference.isQuad ? static_cast<Panel&>(quadPanels[reference.index])
                            : static_cast<Panel&>(trianglePanels[reference.index]);
}

const Vec3& Mesh::collocationPoint(int index) const {
    const PanelRef& reference = panelOrder[index];
    return reference.isQuad ? quadPanels[reference.index].collocationPoint()
                            : trianglePanels[reference.index].collocationPoint();
}

void Mesh::influence(int panelIndex, const Vec3& point, Real& doublet, Real& source) const {
    const PanelRef& reference = panelOrder[panelIndex];
    if (reference.isQuad) {
        quadPanels[reference.index].influence(point, doublet, source);
    } else {
        trianglePanels[reference.index].influence(point, doublet, source);
    }
}

bool Mesh::readMsh(const std::string& fileStem, Logger& logger) {
    nodePositions.clear();
    trianglePanels.clear();
    quadPanels.clear();
    panelOrder.clear();

    std::ifstream input(fileStem + ".msh");
    if (!input.is_open()) {
        logger.message("ERROR: Cannot open " + fileStem + ".msh");
        return false;
    }

    bool nodesFound = false;
    bool elementsFound = false;
    std::string line;

    while (std::getline(input, line)) {
        const std::string marker = trimmed(line);

        if (marker == "$Nodes") {
            int nodeCount = 0;
            if (!std::getline(input, line)) {
                logger.message("ERROR: Invalid $Nodes section");
                return false;
            }
            {
                std::istringstream countStream(line);
                if (!(countStream >> nodeCount) || nodeCount <= 0) {
                    logger.message("ERROR: Invalid $Nodes section");
                    return false;
                }
            }
            for (int index = 1; index <= nodeCount; ++index) {
                if (!std::getline(input, line)) {
                    logger.message("ERROR: Node IDs must be contiguous and ordered from 1");
                    return false;
                }
                std::istringstream nodeStream(line);
                int nodeId = 0;
                Real x = 0;
                Real y = 0;
                Real z = 0;
                if (!(nodeStream >> nodeId >> x >> y >> z) || nodeId != index) {
                    logger.message("ERROR: Node IDs must be contiguous and ordered from 1");
                    return false;
                }
                nodePositions.push_back(Vec3{x, y, z});
            }
            nodesFound = true;
        } else if (marker == "$Elements") {
            int elementTotal = 0;
            if (!std::getline(input, line)) {
                logger.message("ERROR: Invalid $Elements section");
                return false;
            }
            {
                std::istringstream countStream(line);
                if (!(countStream >> elementTotal) || elementTotal <= 0) {
                    logger.message("ERROR: Invalid $Elements section");
                    return false;
                }
            }
            for (int index = 1; index <= elementTotal; ++index) {
                if (!std::getline(input, line)) {
                    logger.message("ERROR: Incomplete $Elements section");
                    return false;
                }
                std::istringstream elementStream(line);
                int elementId = 0;
                int elementType = 0;
                int numTags = 0;
                if (!(elementStream >> elementId >> elementType >> numTags) || numTags < 0) {
                    logger.message("ERROR: Invalid element record");
                    return false;
                }
                if (elementType != 2 && elementType != 3) {
                    continue;
                }
                for (int tag = 0; tag < numTags; ++tag) {
                    int ignoredTag = 0;
                    if (!(elementStream >> ignoredTag)) {
                        logger.message("ERROR: Invalid surface element");
                        return false;
                    }
                }
                if (elementType == 2) {
                    int node1 = 0;
                    int node2 = 0;
                    int node3 = 0;
                    if (!(elementStream >> node1 >> node2 >> node3)) {
                        logger.message("ERROR: Invalid surface element");
                        return false;
                    }
                    trianglePanels.emplace_back(node1, node2, node3);
                    panelOrder.push_back(
                        PanelRef{false, static_cast<int>(trianglePanels.size()) - 1});
                } else {
                    int node1 = 0;
                    int node2 = 0;
                    int node3 = 0;
                    int node4 = 0;
                    if (!(elementStream >> node1 >> node2 >> node3 >> node4)) {
                        logger.message("ERROR: Invalid surface element");
                        return false;
                    }
                    quadPanels.emplace_back(node1, node2, node3, node4);
                    panelOrder.push_back(PanelRef{true, static_cast<int>(quadPanels.size()) - 1});
                }
            }
            elementsFound = true;
        }
    }

    if (!nodesFound || !elementsFound || panelOrder.empty()) {
        logger.message("ERROR: Mesh contains no surface panel mesh");
        return false;
    }

    const int nodeCount = static_cast<int>(nodePositions.size());
    for (int index = 0; index < panelCount(); ++index) {
        const Panel& currentPanel = panel(index);
        const int n1 = currentPanel.nodeId(0);
        const int n2 = currentPanel.nodeId(1);
        const int n3 = currentPanel.nodeId(2);
        const int n4 = currentPanel.nodeId(3);
        if (std::min({n1, n2, n3}) <= 0 || std::max({n1, n2, n3, n4}) > nodeCount) {
            logger.message("ERROR: Surface panel references an invalid node");
            return false;
        }
        if (currentPanel.nodeCount() == 4 && n4 <= 0) {
            logger.message("ERROR: Quadrilateral has an invalid fourth node");
            return false;
        }
    }

    return true;
}

bool Mesh::orientOutward(Logger& logger) {
    const int panelCountValue = panelCount();
    if (panelCountValue == 0) {
        logger.message(
            "ERROR: Surface orientation cannot be determined; the body mesh must be closed");
        return false;
    }

    std::vector<int> parent(panelCountValue);
    std::vector<int> sizes(panelCountValue, 1);
    for (int index = 0; index < panelCountValue; ++index) {
        parent[index] = index;
    }

    std::unordered_map<std::uint64_t, EdgeRecord> edges;
    edges.reserve(static_cast<std::size_t>(panelCountValue) * 4);

    for (int panelIndex = 0; panelIndex < panelCountValue; ++panelIndex) {
        const Panel& currentPanel = panel(panelIndex);
        const int nodeCountOfPanel = currentPanel.nodeCount();
        for (int corner = 0; corner < nodeCountOfPanel; ++corner) {
            const int firstNode = currentPanel.nodeId(corner);
            const int secondNode = currentPanel.nodeId((corner + 1) % nodeCountOfPanel);
            const int low = std::min(firstNode, secondNode);
            const int high = std::max(firstNode, secondNode);
            const std::uint64_t key =
                (static_cast<std::uint64_t>(static_cast<std::uint32_t>(low)) << 32) |
                static_cast<std::uint32_t>(high);
            EdgeRecord& record = edges[key];
            if (record.count == 0) {
                record.firstPanel = panelIndex;
            } else if (record.count == 1) {
                record.secondPanel = panelIndex;
                unite(parent, sizes, record.firstPanel, panelIndex);
            }
            record.count += 1;
            record.balance += (firstNode < secondNode) ? 1 : -1;
        }
    }

    int inconsistentEdges = 0;
    for (const auto& entry : edges) {
        const EdgeRecord& record = entry.second;
        if (record.count != 2) {
            logger.message("ERROR: Mesh surface is not watertight: every edge must be shared by "
                           "exactly two panels");
            return false;
        }
        if (record.balance != 0) {
            inconsistentEdges += 1;
        }
    }
    if (inconsistentEdges > 0) {
        std::ostringstream message;
        message << "ERROR: Mesh panels do not have consistent orientation across shared edges ("
                << inconsistentEdges << " edges); run MeshPreprocess before solving";
        logger.message(message.str());
        return false;
    }

    std::vector<Real> minX(panelCountValue);
    std::vector<Real> maxX(panelCountValue);
    std::vector<Real> minY(panelCountValue);
    std::vector<Real> maxY(panelCountValue);
    std::vector<Real> minZ(panelCountValue);
    std::vector<Real> maxZ(panelCountValue);
    std::vector<char> hasBounds(panelCountValue, 0);
    for (int panelIndex = 0; panelIndex < panelCountValue; ++panelIndex) {
        const int root = findRoot(parent, panelIndex);
        const Panel& currentPanel = panel(panelIndex);
        for (int corner = 0; corner < currentPanel.nodeCount(); ++corner) {
            const Vec3& position =
                nodePositions[static_cast<std::size_t>(currentPanel.nodeId(corner) - 1)];
            if (!hasBounds[root]) {
                minX[root] = maxX[root] = position.x;
                minY[root] = maxY[root] = position.y;
                minZ[root] = maxZ[root] = position.z;
                hasBounds[root] = 1;
            } else {
                minX[root] = std::min(minX[root], position.x);
                maxX[root] = std::max(maxX[root], position.x);
                minY[root] = std::min(minY[root], position.y);
                maxY[root] = std::max(maxY[root], position.y);
                minZ[root] = std::min(minZ[root], position.z);
                maxZ[root] = std::max(maxZ[root], position.z);
            }
        }
    }

    std::vector<Vec3> referencePoints(panelCountValue);
    std::vector<Real> componentScales(panelCountValue, Real(0));
    for (int root = 0; root < panelCountValue; ++root) {
        if (!hasBounds[root]) {
            continue;
        }
        referencePoints[root] = Vec3{
            Real(0.5) * (minX[root] + maxX[root]),
            Real(0.5) * (minY[root] + maxY[root]),
            Real(0.5) * (minZ[root] + maxZ[root]),
        };
        componentScales[root] =
            std::max({maxX[root] - minX[root], maxY[root] - minY[root], maxZ[root] - minZ[root]});
    }

    std::vector<Real> signedVolumes(panelCountValue, Real(0));
    std::vector<char> componentUsed(panelCountValue, 0);
    for (int panelIndex = 0; panelIndex < panelCountValue; ++panelIndex) {
        const int root = findRoot(parent, panelIndex);
        componentUsed[root] = 1;
        signedVolumes[root] = signedVolumes[root] +
                              panel(panelIndex).signedVolume(nodePositions, referencePoints[root]);
    }

    std::vector<char> flip(panelCountValue, 0);
    bool anyFlip = false;
    for (int root = 0; root < panelCountValue; ++root) {
        if (!componentUsed[root]) {
            continue;
        }
        const Real scale = componentScales[root];
        const Real tolerance =
            Real(100) * std::numeric_limits<Real>::epsilon() * (scale * scale * scale);
        if (std::abs(signedVolumes[root]) <= tolerance) {
            logger.message(
                "ERROR: Surface orientation cannot be determined; the body mesh must be closed");
            return false;
        }
        if (signedVolumes[root] < Real(0)) {
            flip[root] = 1;
            anyFlip = true;
        }
    }

    if (anyFlip) {
        logger.message("Inward surface orientation detected; reversing panels in memory...");
        for (int panelIndex = 0; panelIndex < panelCountValue; ++panelIndex) {
            if (flip[findRoot(parent, panelIndex)]) {
                panel(panelIndex).reverseOrientation();
            }
        }
    }

    return true;
}

bool Mesh::buildGeometry(Logger& logger) {
    std::string errorMessage;
    for (int panelIndex = 0; panelIndex < panelCount(); ++panelIndex) {
        if (!panel(panelIndex).buildGeometry(nodePositions, errorMessage)) {
            logger.message(errorMessage);
            return false;
        }
    }
    return true;
}

} // namespace panel
