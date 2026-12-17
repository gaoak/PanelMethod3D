#pragma once

#include <string>
#include <vector>

#include "types.hpp"

namespace apame {

// Geometric and potential-flow description of one constant-strength panel.
// Node indices are 1-based, as in the input MSH mesh.
class Panel {
public:
    Panel(int node1, int node2, int node3, int node4);
    virtual ~Panel() = default;

    virtual void reverseOrientation() = 0;
    virtual int nodeCount() const = 0;
    virtual bool buildGeometry(const std::vector<Vec3>& nodes,
                               std::string& errorMessage) = 0;
    virtual Real signedVolume(const std::vector<Vec3>& nodes,
                              const Vec3& reference) const = 0;

    // Constant source/doublet influence coefficients of this panel at a point.
    virtual void influence(const Vec3& evaluationPoint, Real& doublet,
                           Real& source) const = 0;

    int nodeId(int index) const { return nodeIds[index]; }
    Real area() const { return panelArea; }
    Real farFieldDistance() const { return farField; }
    const Vec3& center() const { return panelCenter; }
    const Vec3& collocationPoint() const { return collocation; }
    const Vec3& normal() const { return panelNormal; }
    const Vec3& tangent() const { return panelTangent; }
    const Vec3& perpendicular() const { return panelPerpendicular; }

protected:
    int nodeIds[4];
    Real panelArea = 0;
    Real farField = 0;
    Vec3 panelNormal{};
    Vec3 panelTangent{};
    Vec3 panelPerpendicular{};
    Vec3 panelCenter{};
    Vec3 collocation{};
};

class TrianglePanel : public Panel {
public:
    TrianglePanel(int node1, int node2, int node3)
        : Panel(node1, node2, node3, 0) {}

    void reverseOrientation() override;
    int nodeCount() const override { return 3; }
    bool buildGeometry(const std::vector<Vec3>& nodes,
                       std::string& errorMessage) override;
    Real signedVolume(const std::vector<Vec3>& nodes,
                      const Vec3& reference) const override;
    void influence(const Vec3& evaluationPoint, Real& doublet,
                   Real& source) const override;

private:
    Real localX[3] = {};
    Real localY[3] = {};
    Real sideLength[3] = {};
};

class QuadPanel : public Panel {
public:
    QuadPanel(int node1, int node2, int node3, int node4)
        : Panel(node1, node2, node3, node4) {}

    void reverseOrientation() override;
    int nodeCount() const override { return 4; }
    bool buildGeometry(const std::vector<Vec3>& nodes,
                       std::string& errorMessage) override;
    Real signedVolume(const std::vector<Vec3>& nodes,
                      const Vec3& reference) const override;
    void influence(const Vec3& evaluationPoint, Real& doublet,
                   Real& source) const override;

private:
    Real localX[4] = {};
    Real localY[4] = {};
    Real sideLength[4] = {};
};

}  // namespace apame
