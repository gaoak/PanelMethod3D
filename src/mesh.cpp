#include "mesh.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>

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

}  // namespace

bool Mesh::readMsh(const std::string& fileStem, Logger& logger) {
    nodePositions.clear();
    panelList.clear();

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
                    logger.message(
                        "ERROR: Node IDs must be contiguous and ordered from 1");
                    return false;
                }
                std::istringstream nodeStream(line);
                int nodeId = 0;
                Real x = 0;
                Real y = 0;
                Real z = 0;
                if (!(nodeStream >> nodeId >> x >> y >> z) || nodeId != index) {
                    logger.message(
                        "ERROR: Node IDs must be contiguous and ordered from 1");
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
                if (!(elementStream >> elementId >> elementType >> numTags) ||
                    numTags < 0) {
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
                    panelList.push_back(
                        std::make_unique<TrianglePanel>(node1, node2, node3));
                } else {
                    int node1 = 0;
                    int node2 = 0;
                    int node3 = 0;
                    int node4 = 0;
                    if (!(elementStream >> node1 >> node2 >> node3 >> node4)) {
                        logger.message("ERROR: Invalid surface element");
                        return false;
                    }
                    panelList.push_back(std::make_unique<QuadPanel>(
                        node1, node2, node3, node4));
                }
            }
            elementsFound = true;
        }
    }

    if (!nodesFound || !elementsFound || panelList.empty()) {
        logger.message("ERROR: Mesh contains no surface panel mesh");
        return false;
    }

    const int nodeCount = static_cast<int>(nodePositions.size());
    for (const auto& panel : panelList) {
        const int n1 = panel->nodeId(0);
        const int n2 = panel->nodeId(1);
        const int n3 = panel->nodeId(2);
        const int n4 = panel->nodeId(3);
        if (std::min({n1, n2, n3}) <= 0 ||
            std::max({n1, n2, n3, n4}) > nodeCount) {
            logger.message("ERROR: Surface panel references an invalid node");
            return false;
        }
        if (panel->nodeCount() == 4 && n4 <= 0) {
            logger.message("ERROR: Quadrilateral has an invalid fourth node");
            return false;
        }
    }

    return true;
}

bool Mesh::orientOutward(Logger& logger) {
    if (nodePositions.empty()) {
        logger.message(
            "ERROR: Surface orientation cannot be determined; the body mesh must be closed");
        return false;
    }

    Real minX = nodePositions[0].x;
    Real maxX = nodePositions[0].x;
    Real minY = nodePositions[0].y;
    Real maxY = nodePositions[0].y;
    Real minZ = nodePositions[0].z;
    Real maxZ = nodePositions[0].z;
    for (const Vec3& node : nodePositions) {
        minX = std::min(minX, node.x);
        maxX = std::max(maxX, node.x);
        minY = std::min(minY, node.y);
        maxY = std::max(maxY, node.y);
        minZ = std::min(minZ, node.z);
        maxZ = std::max(maxZ, node.z);
    }
    const Vec3 reference{
        Real(0.5) * (minX + maxX),
        Real(0.5) * (minY + maxY),
        Real(0.5) * (minZ + maxZ),
    };
    const Real meshScale = std::max({maxX - minX, maxY - minY, maxZ - minZ});
    const Real orientationTolerance =
        Real(100) * std::numeric_limits<Real>::epsilon() *
        (meshScale * meshScale * meshScale);

    Real signedVolume = 0;
    for (const auto& panel : panelList) {
        signedVolume = signedVolume + panel->signedVolume(nodePositions, reference);
    }

    if (std::abs(signedVolume) <= orientationTolerance) {
        logger.message(
            "ERROR: Surface orientation cannot be determined; the body mesh must be closed");
        return false;
    }

    if (signedVolume < 0) {
        logger.message(
            "Inward surface orientation detected; reversing panels in memory...");
        for (auto& panel : panelList) {
            panel->reverseOrientation();
        }
    }

    return true;
}

bool Mesh::buildGeometry(Logger& logger) {
    std::string errorMessage;
    for (auto& panel : panelList) {
        if (!panel->buildGeometry(nodePositions, errorMessage)) {
            logger.message(errorMessage);
            return false;
        }
    }
    return true;
}

}  // namespace panel
