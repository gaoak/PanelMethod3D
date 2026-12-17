#include "panel.hpp"

#include <algorithm>

namespace panel {

namespace {

Vec3 nodePosition(const std::vector<Vec3>& nodes, int oneBasedIndex) {
    return nodes[static_cast<std::size_t>(oneBasedIndex - 1)];
}

Real signedTetraVolume(const Vec3& first, const Vec3& second, const Vec3& third,
                       const Vec3& reference) {
    const Vec3 a = first - reference;
    const Vec3 b = second - reference;
    const Vec3 c = third - reference;
    return dot(a, cross(b, c)) / Real(6);
}

} // namespace

Panel::Panel(int node1, int node2, int node3, int node4) : nodeIds{node1, node2, node3, node4} {}

// ---------------------------------------------------------------------------
// Triangle
// ---------------------------------------------------------------------------

void TrianglePanel::reverseOrientation() { std::swap(nodeIds[1], nodeIds[2]); }

Real TrianglePanel::signedVolume(const std::vector<Vec3>& nodes, const Vec3& reference) const {
    return signedTetraVolume(nodePosition(nodes, nodeIds[0]), nodePosition(nodes, nodeIds[1]),
                             nodePosition(nodes, nodeIds[2]), reference);
}

bool TrianglePanel::buildGeometry(const std::vector<Vec3>& nodes, std::string& errorMessage) {
    return buildPolygon(nodes, errorMessage);
}

void QuadPanel::reverseOrientation() { std::swap(nodeIds[1], nodeIds[3]); }

Real QuadPanel::signedVolume(const std::vector<Vec3>& nodes, const Vec3& reference) const {
    Real volume =
        signedTetraVolume(nodePosition(nodes, nodeIds[0]), nodePosition(nodes, nodeIds[1]),
                          nodePosition(nodes, nodeIds[2]), reference);
    volume =
        volume + signedTetraVolume(nodePosition(nodes, nodeIds[0]), nodePosition(nodes, nodeIds[2]),
                                   nodePosition(nodes, nodeIds[3]), reference);
    return volume;
}

bool QuadPanel::buildGeometry(const std::vector<Vec3>& nodes, std::string& errorMessage) {
    return buildPolygon(nodes, errorMessage);
}

bool Panel::buildPolygon(const std::vector<Vec3>& nodes, std::string& errorMessage) {
    const int count = nodeCount();
    const Vec3 origin = nodePosition(nodes, nodeIds[0]);
    Vec3 v[4] = {};
    Vec3 mean{};
    Real length = 0;
    for (int i = 0; i < count; ++i) {
        v[i] = nodePosition(nodes, nodeIds[i]) - origin;
        mean = mean + v[i];
        for (int j = 0; j < i; ++j)
            length = std::max(length, norm(v[i] - v[j]));
    }
    mean = mean / Real(count);
    farField = farFieldFactor * length;
    const Vec3 areaVector =
        count == 3 ? cross(v[1], v[2]) / Real(2) : cross(v[2], v[3] - v[1]) / Real(2);
    panelArea = norm(areaVector);
    if (!(panelArea > geometryTolerance * length * length)) {
        errorMessage = "ERROR: Degenerate panel area";
        return false;
    }
    panelNormal = areaVector / panelArea;
    const Real edgeLength = norm(v[1]);
    if (!(edgeLength > geometryTolerance * length)) {
        errorMessage = "ERROR: Degenerate panel edge";
        return false;
    }
    panelPerpendicular = cross(panelNormal, v[1] / edgeLength);
    const Real transverse = norm(panelPerpendicular);
    if (!(transverse > geometryTolerance)) {
        errorMessage = "ERROR: Degenerate projected panel edge";
        return false;
    }
    panelPerpendicular = panelPerpendicular / transverse;
    panelTangent = cross(panelPerpendicular, panelNormal);

    // Integrate first moments over a fan about the vertex mean. For warped
    // quads use projected areas for the centroid, vector areas for rotation.
    Vec3 centroid = mean;
    Vec3 moment{};
    if (count == 4) {
        for (int i = 0; i < count; ++i) {
            const Vec3 a = v[i] - mean, b = v[(i + 1) % count] - mean;
            const Vec3 weight = cross(a, b) / (Real(2) * panelArea);
            const Vec3 offset = (a + b) / Real(3);
            centroid = centroid + dot(weight, panelNormal) * offset;
            moment = moment + cross(offset, weight);
        }
    }
    panelCenter = origin + centroid;
    rotationNormal = cross(origin + mean, panelNormal) + moment;
    for (int i = 0; i < count; ++i) {
        localX[i] = dot(v[i] - centroid, panelTangent);
        localY[i] = dot(v[i] - centroid, panelPerpendicular);
    }
    for (int i = 0; i < count; ++i) {
        const int j = (i + 1) % count;
        sideLength[i] = std::hypot(localX[j] - localX[i], localY[j] - localY[i]);
        if (!(sideLength[i] > geometryTolerance * length)) {
            errorMessage = "ERROR: Degenerate projected panel edge";
            return false;
        }
    }
    return true;
}

} // namespace panel
