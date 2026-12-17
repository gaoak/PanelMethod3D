#include "panel.hpp"

#include <algorithm>

namespace panel {

namespace {

Vec3 nodePosition(const std::vector<Vec3>& nodes, int oneBasedIndex) {
    return nodes[static_cast<std::size_t>(oneBasedIndex - 1)];
}

Real signedTetraVolume(const Vec3& first, const Vec3& second,
                       const Vec3& third, const Vec3& reference) {
    const Vec3 a = first - reference;
    const Vec3 b = second - reference;
    const Vec3 c = third - reference;
    return dot(a, cross(b, c)) / Real(6);
}

}  // namespace

Panel::Panel(int node1, int node2, int node3, int node4)
    : nodeIds{node1, node2, node3, node4} {}

// ---------------------------------------------------------------------------
// Triangle
// ---------------------------------------------------------------------------

void TrianglePanel::reverseOrientation() {
    std::swap(nodeIds[1], nodeIds[2]);
}

Real TrianglePanel::signedVolume(const std::vector<Vec3>& nodes,
                                 const Vec3& reference) const {
    return signedTetraVolume(nodePosition(nodes, nodeIds[0]),
                             nodePosition(nodes, nodeIds[1]),
                             nodePosition(nodes, nodeIds[2]), reference);
}

bool TrianglePanel::buildGeometry(const std::vector<Vec3>& nodes,
                                  std::string& errorMessage) {
    const Vec3 v1 = nodePosition(nodes, nodeIds[0]);
    const Vec3 v2 = nodePosition(nodes, nodeIds[1]);
    const Vec3 v3 = nodePosition(nodes, nodeIds[2]);

    const Vec3 A = v3 - v1;
    const Vec3 B = v3 - v2;
    const Real aMod = norm(A);
    const Real bMod = norm(B);
    farField = farFieldFactor * std::max(aMod, bMod);

    const Vec3 C = cross(A, B);
    const Real cMod = norm(C);
    panelArea = cMod / Real(2);
    if (cMod < errorTolerance) {
        errorMessage = "ERROR: Panel with zero surface detected";
        return false;
    }
    panelNormal = C / cMod;

    const Real lx = v3.x - (v1.x + v2.x) / Real(2);
    const Real ly = v3.y - (v1.y + v2.y) / Real(2);
    const Real lz = v3.z - (v1.z + v2.z) / Real(2);
    const Vec3 lengthwise{lx, ly, lz};
    const Real lMod = norm(lengthwise);
    if (lMod < errorTolerance) {
        errorMessage = "ERROR: Zero length lengthwise unit vector detected";
        return false;
    }
    panelTangent = lengthwise / lMod;
    panelPerpendicular = cross(panelNormal, panelTangent);

    sideLength[0] = norm(v2 - v1);
    sideLength[1] = norm(v3 - v2);
    sideLength[2] = norm(v1 - v3);
    const Real dsum = sideLength[0] + sideLength[1] + sideLength[2];
    if (dsum < errorTolerance) {
        errorMessage = "ERROR: Zero sum of panel sides detected";
        return false;
    }

    const Vec3 c1 = (v1 + v2) / Real(2);
    const Vec3 c2 = (v2 + v3) / Real(2);
    const Vec3 c3 = (v3 + v1) / Real(2);
    panelCenter = (c1 * sideLength[0] + c2 * sideLength[1] + c3 * sideLength[2]) / dsum;

    const Vec3* vertices[3] = {&v1, &v2, &v3};
    for (int index = 0; index < 3; ++index) {
        const Vec3 local = *vertices[index] - panelCenter;
        localX[index] = dot(local, panelTangent);
        localY[index] = dot(local, panelPerpendicular);
    }

    collocation = panelCenter - collocationOffset * panelNormal;
    return true;
}

// ---------------------------------------------------------------------------
// Quadrilateral
// ---------------------------------------------------------------------------

void QuadPanel::reverseOrientation() {
    std::swap(nodeIds[1], nodeIds[3]);
}

Real QuadPanel::signedVolume(const std::vector<Vec3>& nodes,
                             const Vec3& reference) const {
    Real volume = signedTetraVolume(nodePosition(nodes, nodeIds[0]),
                                    nodePosition(nodes, nodeIds[1]),
                                    nodePosition(nodes, nodeIds[2]), reference);
    volume = volume + signedTetraVolume(nodePosition(nodes, nodeIds[0]),
                                        nodePosition(nodes, nodeIds[2]),
                                        nodePosition(nodes, nodeIds[3]),
                                        reference);
    return volume;
}

bool QuadPanel::buildGeometry(const std::vector<Vec3>& nodes,
                              std::string& errorMessage) {
    const Vec3 v1 = nodePosition(nodes, nodeIds[0]);
    const Vec3 v2 = nodePosition(nodes, nodeIds[1]);
    const Vec3 v3 = nodePosition(nodes, nodeIds[2]);
    const Vec3 v4 = nodePosition(nodes, nodeIds[3]);

    const Vec3 A = v3 - v1;
    const Vec3 B = v4 - v2;
    const Real aMod = norm(A);
    const Real bMod = norm(B);
    farField = farFieldFactor * std::max(aMod, bMod);

    const Vec3 C = cross(A, B);
    const Real cMod = norm(C);
    panelArea = cMod / Real(2);
    if (cMod < errorTolerance) {
        errorMessage = "ERROR: Panel with zero or negative surface detected";
        return false;
    }
    panelNormal = C / cMod;

    const Real lx = ((v4.x + v3.x) - (v1.x + v2.x)) / Real(2);
    const Real ly = ((v4.y + v3.y) - (v1.y + v2.y)) / Real(2);
    const Real lz = ((v4.z + v3.z) - (v1.z + v2.z)) / Real(2);
    const Vec3 lengthwise{lx, ly, lz};
    const Real lMod = norm(lengthwise);
    if (lMod < errorTolerance) {
        errorMessage = "ERROR: Zero length lengthwise unit vector detected";
        return false;
    }
    panelTangent = lengthwise / lMod;
    panelPerpendicular = cross(panelNormal, panelTangent);

    sideLength[0] = norm(v2 - v1);
    sideLength[1] = norm(v3 - v2);
    sideLength[2] = norm(v4 - v3);
    sideLength[3] = norm(v1 - v4);
    const Real dsum = sideLength[0] + sideLength[1] + sideLength[2] + sideLength[3];
    if (dsum < errorTolerance) {
        errorMessage = "ERROR: Zero sum of panel sides detected";
        return false;
    }

    const Vec3 c1 = (v1 + v2) / Real(2);
    const Vec3 c2 = (v2 + v3) / Real(2);
    const Vec3 c3 = (v3 + v4) / Real(2);
    const Vec3 c4 = (v4 + v1) / Real(2);
    panelCenter =
        (c1 * sideLength[0] + c2 * sideLength[1] + c3 * sideLength[2] + c4 * sideLength[3]) / dsum;

    const Vec3* vertices[4] = {&v1, &v2, &v3, &v4};
    for (int index = 0; index < 4; ++index) {
        const Vec3 local = *vertices[index] - panelCenter;
        localX[index] = dot(local, panelTangent);
        localY[index] = dot(local, panelPerpendicular);
    }

    collocation = panelCenter - collocationOffset * panelNormal;
    return true;
}

}  // namespace panel
