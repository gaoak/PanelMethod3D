#include "panel.hpp"

#include <cmath>

namespace panel {

void Panel::influence(const Vec3& point, Real& doublet, Real& source) const {
    const Vec3 dist = point - panelCenter;
    const Real z = dot(dist, panelNormal);
    const Real radiusSquared = dot(dist, dist);
    if (radiusSquared > farField * farField) {
        const Real inverseRadius = Real(1) / std::sqrt(radiusSquared);
        source = fourPi * panelArea * inverseRadius;
        doublet = source * z / radiusSquared;
        return;
    }

    // Split the solid angle into triangles with a common vertex at the
    // projection of the field point. Keep both one-sided limits for z != 0.
    // The matrix assembly supplies the diagonal jump for self collocation.
    const double x = dot(dist, panelTangent), y = dot(dist, panelPerpendicular);
    const double height = std::abs(z);
    double angle = 0, integral = 0;
    const int count = nodeCount();
    for (int i = 0; i < count; ++i) {
        const int j = (i + 1) % count;
        const double ax = localX[i] - x, ay = localY[i] - y;
        const double bx = localX[j] - x, by = localY[j] - y;
        const double length = sideLength[i];
        const double det = ax * by - ay * bx;
        const double distance = det / length;
        const double ra = std::sqrt(ax * ax + ay * ay + height * height);
        const double rb = std::sqrt(bx * bx + by * by + height * height);
        if (height > 0) {
            const double ab = ax * bx + ay * by;
            // Rationalize ra*rb + ab when the projected rays oppose each other.
            const double sum = ab >= 0
                                   ? ra * rb + ab
                                   : (det * det + height * height * (ra * ra + bx * bx + by * by)) /
                                         (ra * rb - ab);
            angle += 2 * std::atan2(det, sum + height * (ra + rb + height));
        }
        if (distance != 0) {
            // Near an edge, ra + rb - length loses all significant digits.
            const double gap = ra + rb - length;
            if (gap > 0.01 * length) {
                integral += distance * std::log1p(2 * length / gap);
            } else {
                const double along = (ax * (bx - ax) + ay * (by - ay)) / length;
                const double radial = std::hypot(distance, height);
                integral +=
                    distance * (std::asinh((along + length) / radial) - std::asinh(along / radial));
            }
        }
    }
    doublet = static_cast<Real>(fourPi * (z < 0 ? -angle : angle));
    source = static_cast<Real>(fourPi * (integral - height * angle));
}

} // namespace panel
