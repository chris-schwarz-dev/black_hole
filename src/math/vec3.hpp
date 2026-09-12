#pragma once

#include "common.hpp"
#include <cmath>

namespace bh {

// Plain Euclidean 3-vector. Used for camera axes and background-sampling
// directions -- NOT for anything in curved-spacetime coordinates, where a
// naive Euclidean dot product would be physically meaningless. That code
// (metric/, integrator/) works directly with plain Real components instead.
struct Vec3 {
    Real x = 0, y = 0, z = 0;

    BH_HOST_DEVICE Vec3() = default;
    BH_HOST_DEVICE Vec3(Real x_, Real y_, Real z_) : x(x_), y(y_), z(z_) {}

    BH_HOST_DEVICE Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    BH_HOST_DEVICE Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    BH_HOST_DEVICE Vec3 operator-() const { return {-x, -y, -z}; }
    BH_HOST_DEVICE Vec3 operator*(Real s) const { return {x * s, y * s, z * s}; }

    BH_HOST_DEVICE Real dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    BH_HOST_DEVICE Vec3 cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    BH_HOST_DEVICE Real length() const { return std::sqrt(dot(*this)); }
    BH_HOST_DEVICE Vec3 normalized() const {
        const Real len = length();
        return len > 0.0 ? (*this) * (1.0 / len) : Vec3(0, 0, 0);
    }
};

BH_HOST_DEVICE inline Vec3 operator*(Real s, const Vec3& v) { return v * s; }

} // namespace bh
