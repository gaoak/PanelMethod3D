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
    virtual void influence(const Vec3& collocation, Real& doublet,
                           Real& source) const = 0;

    int node(int index) const { return node_[index]; }
    Real area() const { return area_; }
    Real farFieldDistance() const { return farField_; }
    const Vec3& center() const { return center_; }
    const Vec3& collocationPoint() const { return collocation_; }
    const Vec3& normal() const { return normal_; }
    const Vec3& tangent() const { return tangent_; }
    const Vec3& perpendicular() const { return perpendicular_; }

protected:
    int node_[4];
    Real area_ = 0;
    Real farField_ = 0;
    Vec3 normal_{};
    Vec3 tangent_{};
    Vec3 perpendicular_{};
    Vec3 center_{};
    Vec3 collocation_{};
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
    void influence(const Vec3& collocation, Real& doublet,
                   Real& source) const override;

private:
    Real x_[3] = {};
    Real y_[3] = {};
    Real side_[3] = {};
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
    void influence(const Vec3& collocation, Real& doublet,
                   Real& source) const override;

private:
    Real x_[4] = {};
    Real y_[4] = {};
    Real side_[4] = {};
};

}  // namespace apame
