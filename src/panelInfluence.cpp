#include "panel.hpp"

#include <cmath>

namespace apame {

namespace {

// One edge contribution to the source influence (Hess-Smith formula).
Real edgeSourceTerm(Real cpxA, Real cpyA, Real xAB, Real yAB, Real rA,
                    Real rB, Real side) {
    return (cpxA * yAB - cpyA * xAB) / side *
           std::log((rA + rB + side) / (rA + rB - side));
}

}  // namespace

void TrianglePanel::influence(const Vec3& evaluationPoint, Real& doublet,
                              Real& source) const {
    const Real ffSquared = farField * farField;
    const Vec3 dist = evaluationPoint - panelCenter;
    const Real cpx = dot(dist, panelTangent);
    const Real cpy = dot(dist, panelPerpendicular);
    const Real cpz = dot(dist, panelNormal);
    const Real rad = cpx * cpx + cpy * cpy + cpz * cpz;

    if (rad > ffSquared) {
        doublet = fourPi * panelArea * cpz * std::pow(rad, Real(-1.5));
        source = fourPi * panelArea / std::sqrt(rad);
        return;
    }

    const Real cpx1 = cpx - localX[0];
    const Real cpx2 = cpx - localX[1];
    const Real cpx3 = cpx - localX[2];
    const Real cpy1 = cpy - localY[0];
    const Real cpy2 = cpy - localY[1];
    const Real cpy3 = cpy - localY[2];
    const Real e1 = cpx1 * cpx1 + cpz * cpz;
    const Real e2 = cpx2 * cpx2 + cpz * cpz;
    const Real e3 = cpx3 * cpx3 + cpz * cpz;
    const Real r1 = std::sqrt(e1 + cpy1 * cpy1);
    const Real r2 = std::sqrt(e2 + cpy2 * cpy2);
    const Real r3 = std::sqrt(e3 + cpy3 * cpy3);
    const Real x21 = localX[1] - localX[0];
    const Real x32 = localX[2] - localX[1];
    const Real x13 = localX[0] - localX[2];
    const Real y21 = localY[1] - localY[0];
    const Real y32 = localY[2] - localY[1];
    const Real y13 = localY[0] - localY[2];

    if (std::abs(cpz) < errorTolerance) {
        Real b1 = 0;
        Real b2 = 0;
        Real b3 = 0;
        if (!(sideLength[0] < errorTolerance)) {
            b1 = edgeSourceTerm(cpx1, cpy1, x21, y21, r1, r2, sideLength[0]);
        }
        if (!(sideLength[1] < errorTolerance)) {
            b2 = edgeSourceTerm(cpx2, cpy2, x32, y32, r2, r3, sideLength[1]);
        }
        if (!(sideLength[2] < errorTolerance)) {
            b3 = edgeSourceTerm(cpx3, cpy3, x13, y13, r3, r1, sideLength[2]);
        }
        doublet = 0;
        source = -(b1 + b2 + b3) * fourPi;
        return;
    }

    Real a1 = 0;
    Real b1 = 0;
    if (!(sideLength[0] < errorTolerance)) {
        const Real h1 = cpx1 * cpy1;
        const Real h2 = cpx2 * cpy2;
        const Real F = y21 * e1 - x21 * h1;
        const Real G = y21 * e2 - x21 * h2;
        a1 = std::atan2(cpz * x21 * (F * r2 - G * r1),
                        cpz * cpz * x21 * x21 * r1 * r2 + F * G);
        b1 = edgeSourceTerm(cpx1, cpy1, x21, y21, r1, r2, sideLength[0]);
    }
    Real a2 = 0;
    Real b2 = 0;
    if (!(sideLength[1] < errorTolerance)) {
        const Real h2 = cpx2 * cpy2;
        const Real h3 = cpx3 * cpy3;
        const Real F = y32 * e2 - x32 * h2;
        const Real G = y32 * e3 - x32 * h3;
        a2 = std::atan2(cpz * x32 * (F * r3 - G * r2),
                        cpz * cpz * x32 * x32 * r2 * r3 + F * G);
        b2 = edgeSourceTerm(cpx2, cpy2, x32, y32, r2, r3, sideLength[1]);
    }
    Real a3 = 0;
    Real b3 = 0;
    if (!(sideLength[2] < errorTolerance)) {
        const Real h3 = cpx3 * cpy3;
        const Real h1 = cpx1 * cpy1;
        const Real F = y13 * e3 - x13 * h3;
        const Real G = y13 * e1 - x13 * h1;
        a3 = std::atan2(cpz * x13 * (F * r1 - G * r3),
                        cpz * cpz * x13 * x13 * r3 * r1 + F * G);
        b3 = edgeSourceTerm(cpx3, cpy3, x13, y13, r3, r1, sideLength[2]);
    }
    doublet = -(a1 + a2 + a3) * fourPi;
    source = -(b1 + b2 + b3) * fourPi - cpz * doublet;
}

void QuadPanel::influence(const Vec3& evaluationPoint, Real& doublet,
                          Real& source) const {
    const Real ffSquared = farField * farField;
    const Vec3 dist = evaluationPoint - panelCenter;
    const Real cpx = dot(dist, panelTangent);
    const Real cpy = dot(dist, panelPerpendicular);
    const Real cpz = dot(dist, panelNormal);
    const Real rad = cpx * cpx + cpy * cpy + cpz * cpz;

    if (rad > ffSquared) {
        doublet = fourPi * panelArea * cpz * std::pow(rad, Real(-1.5));
        source = fourPi * panelArea / std::sqrt(rad);
        return;
    }

    const Real cpx1 = cpx - localX[0];
    const Real cpx2 = cpx - localX[1];
    const Real cpx3 = cpx - localX[2];
    const Real cpx4 = cpx - localX[3];
    const Real cpy1 = cpy - localY[0];
    const Real cpy2 = cpy - localY[1];
    const Real cpy3 = cpy - localY[2];
    const Real cpy4 = cpy - localY[3];
    const Real e1 = cpx1 * cpx1 + cpz * cpz;
    const Real e2 = cpx2 * cpx2 + cpz * cpz;
    const Real e3 = cpx3 * cpx3 + cpz * cpz;
    const Real e4 = cpx4 * cpx4 + cpz * cpz;
    const Real r1 = std::sqrt(e1 + cpy1 * cpy1);
    const Real r2 = std::sqrt(e2 + cpy2 * cpy2);
    const Real r3 = std::sqrt(e3 + cpy3 * cpy3);
    const Real r4 = std::sqrt(e4 + cpy4 * cpy4);
    const Real x21 = localX[1] - localX[0];
    const Real x32 = localX[2] - localX[1];
    const Real x43 = localX[3] - localX[2];
    const Real x14 = localX[0] - localX[3];
    const Real y21 = localY[1] - localY[0];
    const Real y32 = localY[2] - localY[1];
    const Real y43 = localY[3] - localY[2];
    const Real y14 = localY[0] - localY[3];

    if (std::abs(cpz) < errorTolerance) {
        Real b1 = 0;
        Real b2 = 0;
        Real b3 = 0;
        Real b4 = 0;
        if (!(sideLength[0] < errorTolerance)) {
            b1 = edgeSourceTerm(cpx1, cpy1, x21, y21, r1, r2, sideLength[0]);
        }
        if (!(sideLength[1] < errorTolerance)) {
            b2 = edgeSourceTerm(cpx2, cpy2, x32, y32, r2, r3, sideLength[1]);
        }
        if (!(sideLength[2] < errorTolerance)) {
            b3 = edgeSourceTerm(cpx3, cpy3, x43, y43, r3, r4, sideLength[2]);
        }
        if (!(sideLength[3] < errorTolerance)) {
            b4 = edgeSourceTerm(cpx4, cpy4, x14, y14, r4, r1, sideLength[3]);
        }
        doublet = 0;
        source = -(b1 + b2 + b3 + b4) * fourPi;
        return;
    }

    Real a1 = 0;
    Real b1 = 0;
    if (!(sideLength[0] < errorTolerance)) {
        const Real h1 = cpx1 * cpy1;
        const Real h2 = cpx2 * cpy2;
        const Real F = y21 * e1 - x21 * h1;
        const Real G = y21 * e2 - x21 * h2;
        a1 = std::atan2(cpz * x21 * (F * r2 - G * r1),
                        cpz * cpz * x21 * x21 * r1 * r2 + F * G);
        b1 = edgeSourceTerm(cpx1, cpy1, x21, y21, r1, r2, sideLength[0]);
    }
    Real a2 = 0;
    Real b2 = 0;
    if (!(sideLength[1] < errorTolerance)) {
        const Real h2 = cpx2 * cpy2;
        const Real h3 = cpx3 * cpy3;
        const Real F = y32 * e2 - x32 * h2;
        const Real G = y32 * e3 - x32 * h3;
        a2 = std::atan2(cpz * x32 * (F * r3 - G * r2),
                        cpz * cpz * x32 * x32 * r2 * r3 + F * G);
        b2 = edgeSourceTerm(cpx2, cpy2, x32, y32, r2, r3, sideLength[1]);
    }
    Real a3 = 0;
    Real b3 = 0;
    if (!(sideLength[2] < errorTolerance)) {
        const Real h3 = cpx3 * cpy3;
        const Real h4 = cpx4 * cpy4;
        const Real F = y43 * e3 - x43 * h3;
        const Real G = y43 * e4 - x43 * h4;
        a3 = std::atan2(cpz * x43 * (F * r4 - G * r3),
                        cpz * cpz * x43 * x43 * r3 * r4 + F * G);
        b3 = edgeSourceTerm(cpx3, cpy3, x43, y43, r3, r4, sideLength[2]);
    }
    Real a4 = 0;
    Real b4 = 0;
    if (!(sideLength[3] < errorTolerance)) {
        const Real h4 = cpx4 * cpy4;
        const Real h1 = cpx1 * cpy1;
        const Real F = y14 * e4 - x14 * h4;
        const Real G = y14 * e1 - x14 * h1;
        a4 = std::atan2(cpz * x14 * (F * r1 - G * r4),
                        cpz * cpz * x14 * x14 * r4 * r1 + F * G);
        b4 = edgeSourceTerm(cpx4, cpy4, x14, y14, r4, r1, sideLength[3]);
    }
    doublet = -(a1 + a2 + a3 + a4) * fourPi;
    source = -(b1 + b2 + b3 + b4) * fourPi - cpz * doublet;
}

}  // namespace apame
