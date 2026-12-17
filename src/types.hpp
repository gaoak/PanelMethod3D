#pragma once

#if __cplusplus < 201703L
#error "PanelMethod3D requires C++17 or later"
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

#ifdef PANEL_SINGLE_PRECISION
using Real = float;
#else
using Real = double;
#endif

namespace panel {

constexpr int dofCount = 6;

// Numerical parameters fixed in the solver (formerly module_mesh globals).
constexpr Real errorTolerance = static_cast<Real>(1.0e-7);
constexpr Real collocationOffset = static_cast<Real>(1.0e-7);
constexpr Real farFieldFactor = static_cast<Real>(5.0);
constexpr Real fourPi = static_cast<Real>(0.079577471545948);

struct Vec3 {
    Real x = 0;
    Real y = 0;
    Real z = 0;
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) {
    return Vec3{a.x + b.x, a.y + b.y, a.z + b.z};
}

inline Vec3 operator-(const Vec3& a, const Vec3& b) {
    return Vec3{a.x - b.x, a.y - b.y, a.z - b.z};
}

inline Vec3 operator*(Real scalar, const Vec3& vector) {
    return Vec3{scalar * vector.x, scalar * vector.y, scalar * vector.z};
}

inline Vec3 operator*(const Vec3& vector, Real scalar) {
    return Vec3{scalar * vector.x, scalar * vector.y, scalar * vector.z};
}

inline Vec3 operator/(const Vec3& vector, Real scalar) {
    return Vec3{vector.x / scalar, vector.y / scalar, vector.z / scalar};
}

inline Real dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return Vec3{
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

inline Real norm(const Vec3& vector) {
    return std::sqrt(vector.x * vector.x + vector.y * vector.y +
                     vector.z * vector.z);
}

// A Cartesian field-grid block (nine values from the command line).
struct FieldBlock {
    Real xMin = 0;
    Real dx = 0;
    Real xMax = 0;
    Real yMin = 0;
    Real dy = 0;
    Real yMax = 0;
    Real zMin = 0;
    Real dz = 0;
    Real zMax = 0;
};

}  // namespace panel
