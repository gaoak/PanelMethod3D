#include "meshPreprocess.hpp"

#include <array>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>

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

// Evaluate both diagonals in 3D. Reject triangles that are degenerate or
// reversed in projection, then maximize the smaller of the six angles.
Real triangleQuality(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& normal) {
    const Vec3 ab = b - a, ac = c - a, bc = c - b;
    const Vec3 area = cross(ab, ac);
    const Real longest = std::max({dot(ab, ab), dot(ac, ac), dot(bc, bc)});
    if (!(dot(area, normal) > geometryTolerance * longest))
        return 0;
    return std::atan2(norm(area), std::max({dot(ab, ac), -dot(ab, bc), dot(ac, bc)}));
}

} // namespace

int MeshPreprocessor::orientedNodes(int panelIndex, bool flipped, int out[4]) const {
    const SurfaceElement& element = surfaceElements[panelIndex];
    const int count = static_cast<int>(element.nodeIds.size());
    if (!flipped) {
        for (int index = 0; index < count; ++index) {
            out[index] = element.nodeIds[index];
        }
    } else {
        out[0] = element.nodeIds[0];
        for (int index = 1; index < count; ++index) {
            out[index] = element.nodeIds[count - index];
        }
    }
    return count;
}

bool MeshPreprocessor::read(const std::string& inputPath, std::string& error) {
    lines.clear();
    splitCountValue = maxElementId = elementCount = 0;
    maximumWarpValue = 0;
    nodePositions.clear();
    surfaceElements.clear();
    flipFlags.clear();
    componentCountValue = 0;
    flippedPanelCountValue = 0;

    std::ifstream input(inputPath);
    if (!input.is_open()) {
        error = "Cannot open " + inputPath;
        return false;
    }

    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        lines.push_back(line);
    }

    bool nodesFound = false;
    bool elementsFound = false;
    std::size_t index = 0;
    while (index < lines.size()) {
        const std::string marker = trimmed(lines[index]);
        if (marker == "$Nodes") {
            if (index + 1 >= lines.size()) {
                error = "Invalid $Nodes section";
                return false;
            }
            int count = 0;
            {
                std::istringstream stream(lines[index + 1]);
                if (!(stream >> count) || count <= 0) {
                    error = "Invalid $Nodes section";
                    return false;
                }
            }
            nodePositions.assign(static_cast<std::size_t>(count), Vec3{});
            for (int nodeIndex = 0; nodeIndex < count; ++nodeIndex) {
                const std::size_t lineIndex = index + 2 + static_cast<std::size_t>(nodeIndex);
                if (lineIndex >= lines.size()) {
                    error = "Incomplete $Nodes section";
                    return false;
                }
                std::istringstream stream(lines[lineIndex]);
                int nodeId = 0;
                Vec3 position{};
                if (!(stream >> nodeId >> position.x >> position.y >> position.z) ||
                    nodeId != nodeIndex + 1) {
                    error = "Node IDs must be contiguous and ordered from 1";
                    return false;
                }
                nodePositions[static_cast<std::size_t>(nodeIndex)] = position;
            }
            nodesFound = true;
            index += static_cast<std::size_t>(count) + 2;
            continue;
        }
        if (marker == "$Elements") {
            if (index + 1 >= lines.size()) {
                error = "Invalid $Elements section";
                return false;
            }
            int count = 0;
            {
                std::istringstream stream(lines[index + 1]);
                if (!(stream >> count) || count <= 0) {
                    error = "Invalid $Elements section";
                    return false;
                }
            }
            countLine = index + 1;
            elementCount = count;
            for (int elementIndex = 0; elementIndex < count; ++elementIndex) {
                const std::size_t lineIndex = index + 2 + static_cast<std::size_t>(elementIndex);
                if (lineIndex >= lines.size()) {
                    error = "Incomplete $Elements section";
                    return false;
                }
                std::istringstream stream(lines[lineIndex]);
                int elementId = 0;
                int elementType = 0;
                int numTags = 0;
                if (!(stream >> elementId >> elementType >> numTags) || numTags < 0) {
                    error = "Invalid element record";
                    return false;
                }
                maxElementId = std::max(maxElementId, elementId);
                if (elementType != 2 && elementType != 3) {
                    continue;
                }
                std::vector<int> tags(static_cast<std::size_t>(numTags));
                for (int tagIndex = 0; tagIndex < numTags; ++tagIndex) {
                    if (!(stream >> tags[static_cast<std::size_t>(tagIndex)])) {
                        error = "Invalid element record";
                        return false;
                    }
                }
                SurfaceElement element;
                element.lineIndex = lineIndex;
                element.elementId = elementId;
                element.elementType = elementType;
                element.tags = tags;
                const int nodeCountOfElement = (elementType == 2) ? 3 : 4;
                element.nodeIds.resize(static_cast<std::size_t>(nodeCountOfElement));
                for (int nodeIndex = 0; nodeIndex < nodeCountOfElement; ++nodeIndex) {
                    if (!(stream >> element.nodeIds[static_cast<std::size_t>(nodeIndex)])) {
                        error = "Invalid surface element";
                        return false;
                    }
                }
                surfaceElements.push_back(element);
            }
            elementsFound = true;
            index += static_cast<std::size_t>(count) + 2;
            continue;
        }
        ++index;
    }

    if (!nodesFound || !elementsFound) {
        error = "Mesh must contain $Nodes and $Elements sections";
        return false;
    }
    if (surfaceElements.empty()) {
        error = "Mesh contains no surface panels";
        return false;
    }
    const int numberOfNodes = nodeCount();
    for (const SurfaceElement& element : surfaceElements) {
        for (int nodeId : element.nodeIds) {
            if (nodeId <= 0 || nodeId > numberOfNodes) {
                error = "Surface panel references an invalid node";
                return false;
            }
        }
    }
    return true;
}

bool MeshPreprocessor::splitWarpedQuads(Real tolerance, std::string& error) {
    const std::size_t originalCount = surfaceElements.size();
    const std::size_t endElements = countLine + 1 + elementCount;
    for (std::size_t k = 0; k < originalCount; ++k) {
        SurfaceElement& quad = surfaceElements[k];
        if (quad.elementType != 3)
            continue;
        std::array<Vec3, 4> v{};
        const Vec3 origin = nodePositions[quad.nodeIds[0] - 1];
        Real span = 0;
        for (int i = 1; i < 4; ++i) {
            v[i] = nodePositions[quad.nodeIds[i] - 1] - origin;
            for (int j = 0; j < i; ++j)
                span = std::max(span, norm(v[i] - v[j]));
        }
        const Vec3 area = cross(v[2], v[3] - v[1]);
        const Real magnitude = norm(area);
        if (!(magnitude > geometryTolerance * span * span)) {
            error = "Degenerate quadrilateral " + std::to_string(quad.elementId);
            return false;
        }
        const Vec3 normal = area / magnitude;
        const Vec3 mean = (v[1] + v[2] + v[3]) / Real(4);
        Real warp = 0;
        for (const Vec3& vertex : v)
            warp = std::max(warp, std::abs(dot(vertex - mean, normal)) / span);
        maximumWarpValue = std::max(maximumWarpValue, warp);
        if (warp <= tolerance)
            continue;

        const Real first = std::min(triangleQuality(v[0], v[1], v[2], normal),
                                    triangleQuality(v[0], v[2], v[3], normal));
        const Real second = std::min(triangleQuality(v[1], v[2], v[3], normal),
                                     triangleQuality(v[1], v[3], v[0], normal));
        if (!(std::max(first, second) > 0)) {
            error = "No valid diagonal for quadrilateral " + std::to_string(quad.elementId);
            return false;
        }
        if (maxElementId == std::numeric_limits<int>::max() ||
            elementCount == std::numeric_limits<int>::max()) {
            error = "Cannot add a triangle: Gmsh element ID or count overflow";
            return false;
        }
        if (second > first)
            std::rotate(quad.nodeIds.begin(), quad.nodeIds.begin() + 1, quad.nodeIds.end());
        quad.elementType = 2;
        SurfaceElement extra = quad;
        extra.nodeIds.erase(extra.nodeIds.begin() + 1);
        quad.nodeIds.pop_back();
        // Keep the original ID and slot for one child; append the other before
        // $EndElements. Empty slots are serialized after orientation repair.
        lines[quad.lineIndex].clear();
        extra.elementId = ++maxElementId;
        extra.lineIndex = endElements + (surfaceElements.size() - originalCount);
        ++elementCount;
        surfaceElements.push_back(std::move(extra));
    }
    const int added = static_cast<int>(surfaceElements.size() - originalCount);
    if (added > 0) {
        lines.insert(lines.begin() + endElements, added, std::string{});
        lines[countLine] = std::to_string(elementCount);
        splitCountValue += added;
        flipFlags.clear();
    }
    return true;
}

bool MeshPreprocessor::write(const std::string& outputPath, std::string& error) const {
    if (flipFlags.size() != surfaceElements.size()) {
        error = "Orientation has not been repaired";
        return false;
    }

    std::vector<std::string> outputLines = lines;
    for (std::size_t panelIndex = 0; panelIndex < surfaceElements.size(); ++panelIndex) {
        const SurfaceElement& element = surfaceElements[panelIndex];
        if (!flipFlags[panelIndex] && !outputLines[element.lineIndex].empty()) {
            continue;
        }
        int nodes[4] = {};
        const int count = orientedNodes(static_cast<int>(panelIndex), flipFlags[panelIndex], nodes);
        std::ostringstream line;
        line << element.elementId << ' ' << element.elementType << ' ' << element.tags.size();
        for (int tag : element.tags) {
            line << ' ' << tag;
        }
        for (int nodeIndex = 0; nodeIndex < count; ++nodeIndex) {
            line << ' ' << nodes[nodeIndex];
        }
        outputLines[element.lineIndex] = line.str();
    }

    const std::string temporaryPath = outputPath + ".tmp";
    std::ofstream output(temporaryPath, std::ios::out | std::ios::trunc);
    if (!output.is_open()) {
        error = "Cannot open " + temporaryPath;
        return false;
    }
    for (const std::string& outputLine : outputLines) {
        output << outputLine << '\n';
    }
    output.close();
    if (output.fail()) {
        error = "Cannot write " + temporaryPath;
        std::remove(temporaryPath.c_str());
        return false;
    }
    if (std::rename(temporaryPath.c_str(), outputPath.c_str()) != 0) {
        error = "Cannot replace " + outputPath;
        std::remove(temporaryPath.c_str());
        return false;
    }
    return true;
}

} // namespace panel
