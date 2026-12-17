#include "meshPreprocess.hpp"

#include <cstdio>
#include <fstream>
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

bool MeshPreprocessor::write(const std::string& outputPath, std::string& error) const {
    if (flipFlags.size() != surfaceElements.size()) {
        error = "Orientation has not been repaired";
        return false;
    }

    std::vector<std::string> outputLines = lines;
    for (std::size_t panelIndex = 0; panelIndex < surfaceElements.size(); ++panelIndex) {
        if (!flipFlags[panelIndex]) {
            continue;
        }
        const SurfaceElement& element = surfaceElements[panelIndex];
        int nodes[4] = {};
        const int count = orientedNodes(static_cast<int>(panelIndex), true, nodes);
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
