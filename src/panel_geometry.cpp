#include "panel.hpp"

#include <algorithm>

namespace apame {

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
    : node_{node1, node2, node3, node4} {}

// ---------------------------------------------------------------------------
// Triangle
// ---------------------------------------------------------------------------

void TrianglePanel::reverseOrientation() {
    std::swap(node_[1], node_[2]);
}

Real TrianglePanel::signedVolume(const std::vector<Vec3>& nodes,
                                 const Vec3& reference) const {
    return signedTetraVolume(nodePosition(nodes, node_[0]),
                             nodePosition(nodes, node_[1]),
                             nodePosition(nodes, node_[2]), reference);
}

bool TrianglePanel::buildGeometry(const std::vector<Vec3>& nodes,
                                  std::string& errorMessage) {
    const Vec3 v1 = nodePosition(nodes, node_[0]);
    const Vec3 v2 = nodePosition(nodes, node_[1]);
    const Vec3 v3 = nodePosition(nodes, node_[2]);

    const Vec3 A = v3 - v1;
    const Vec3 B = v3 - v2;
    const Real aMod = norm(A);
    const Real bMod = norm(B);
    farField_ = kFarFieldFactor * std::max(aMod, bMod);

    const Vec3 C = cross(A, B);
    const Real cMod = norm(C);
    area_ = cMod / Real(2);
    if (cMod < kError) {
        errorMessage = "ERROR: Panel with zero surface detected";
        return false;
    }
    normal_ = C / cMod;

    const Real lx = v3.x - (v1.x + v2.x) / Real(2);
    const Real ly = v3.y - (v1.y + v2.y) / Real(2);
    const Real lz = v3.z - (v1.z + v2.z) / Real(2);
    const Vec3 lengthwise{lx, ly, lz};
    const Real lMod = norm(lengthwise);
    if (lMod < kError) {
        errorMessage = "ERROR: Zero length lengthwise unit vector detected";
        return false;
    }
    tangent_ = lengthwise / lMod;
    perpendicular_ = cross(normal_, tangent_);

    side_[0] = norm(v2 - v1);
    side_[1] = norm(v3 - v2);
    side_[2] = norm(v1 - v3);
    const Real dsum = side_[0] + side_[1] + side_[2];
    if (dsum < kError) {
        errorMessage = "ERROR: Zero sum of panel sides detected";
        return false;
    }

    const Vec3 c1 = (v1 + v2) / Real(2);
    const Vec3 c2 = (v2 + v3) / Real(2);
    const Vec3 c3 = (v3 + v1) / Real(2);
    center_ = (c1 * side_[0] + c2 * side_[1] + c3 * side_[2]) / dsum;

    const Vec3* vertices[3] = {&v1, &v2, &v3};
    for (int index = 0; index < 3; ++index) {
        const Vec3 local = *vertices[index] - center_;
        x_[index] = dot(local, tangent_);
        y_[index] = dot(local, perpendicular_);
    }

    collocation_ = center_ - kCollocationOffset * normal_;
    return true;
}

// ---------------------------------------------------------------------------
// Quadrilateral
// ---------------------------------------------------------------------------

void QuadPanel::reverseOrientation() {
    std::swap(node_[1], node_[3]);
}

Real QuadPanel::signedVolume(const std::vector<Vec3>& nodes,
                             const Vec3& reference) const {
    Real volume = signedTetraVolume(nodePosition(nodes, node_[0]),
                                    nodePosition(nodes, node_[1]),
                                    nodePosition(nodes, node_[2]), reference);
    volume = volume + signedTetraVolume(nodePosition(nodes, node_[0]),
                                        nodePosition(nodes, node_[2]),
                                        nodePosition(nodes, node_[3]),
                                        reference);
    return volume;
}

bool QuadPanel::buildGeometry(const std::vector<Vec3>& nodes,
                              std::string& errorMessage) {
    const Vec3 v1 = nodePosition(nodes, node_[0]);
    const Vec3 v2 = nodePosition(nodes, node_[1]);
    const Vec3 v3 = nodePosition(nodes, node_[2]);
    const Vec3 v4 = nodePosition(nodes, node_[3]);

    const Vec3 A = v3 - v1;
    const Vec3 B = v4 - v2;
    const Real aMod = norm(A);
    const Real bMod = norm(B);
    farField_ = kFarFieldFactor * std::max(aMod, bMod);

    const Vec3 C = cross(A, B);
    const Real cMod = norm(C);
    area_ = cMod / Real(2);
    if (cMod < kError) {
        errorMessage = "ERROR: Panel with zero or negative surface detected";
        return false;
    }
    normal_ = C / cMod;

    const Real lx = ((v4.x + v3.x) - (v1.x + v2.x)) / Real(2);
    const Real ly = ((v4.y + v3.y) - (v1.y + v2.y)) / Real(2);
    const Real lz = ((v4.z + v3.z) - (v1.z + v2.z)) / Real(2);
    const Vec3 lengthwise{lx, ly, lz};
    const Real lMod = norm(lengthwise);
    if (lMod < kError) {
        errorMessage = "ERROR: Zero length lengthwise unit vector detected";
        return false;
    }
    tangent_ = lengthwise / lMod;
    perpendicular_ = cross(normal_, tangent_);

    side_[0] = norm(v2 - v1);
    side_[1] = norm(v3 - v2);
    side_[2] = norm(v4 - v3);
    side_[3] = norm(v1 - v4);
    const Real dsum = side_[0] + side_[1] + side_[2] + side_[3];
    if (dsum < kError) {
        errorMessage = "ERROR: Zero sum of panel sides detected";
        return false;
    }

    const Vec3 c1 = (v1 + v2) / Real(2);
    const Vec3 c2 = (v2 + v3) / Real(2);
    const Vec3 c3 = (v3 + v4) / Real(2);
    const Vec3 c4 = (v4 + v1) / Real(2);
    center_ =
        (c1 * side_[0] + c2 * side_[1] + c3 * side_[2] + c4 * side_[3]) / dsum;

    const Vec3* vertices[4] = {&v1, &v2, &v3, &v4};
    for (int index = 0; index < 4; ++index) {
        const Vec3 local = *vertices[index] - center_;
        x_[index] = dot(local, tangent_);
        y_[index] = dot(local, perpendicular_);
    }

    collocation_ = center_ - kCollocationOffset * normal_;
    return true;
}

}  // namespace apame
