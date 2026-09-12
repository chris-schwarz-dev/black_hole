#pragma once

// Cheap procedural background for a ray that escapes to infinity: a faint
// longitude/latitude grid (makes the lensing distortion, and hopefully an
// Einstein ring right at the shadow edge, easy to see) plus a hash-based
// starfield. No textures, no external assets -- device-only, included from
// the render kernel translation unit.

#include "math/vec3.hpp"

namespace bh {

namespace detail {

__device__ inline Real hash13(Real x, Real y, Real z) {
    // Not cryptographic, just decorrelated enough for star placement.
    const Real p = x * 127.1 + y * 311.7 + z * 74.7;
    const Real s = sin(p) * 43758.5453;
    return s - floor(s);
}

} // namespace detail

__device__ inline Vec3 sampleBackground(const Vec3& dirIn) {
    constexpr Real kPi = 3.14159265358979323846;
    const Vec3 dir = dirIn.normalized();
    const Real theta = acos(dir.y);       // [0, pi]
    const Real phi = atan2(dir.z, dir.x); // [-pi, pi]

    // Faint grid, one line every 15 degrees -- a clear visual target for
    // "does light bending actually work": grid lines should curve sharply
    // near the shadow and a compressed ring of them should appear right at
    // its edge.
    const Real gridStep = 15.0 * kPi / 180.0;
    const Real gridWidth = 0.02;
    const Real thetaMod = fmod(theta, gridStep);
    const Real phiMod = fmod(phi + kPi, gridStep);
    const bool onGrid = (thetaMod < gridWidth || thetaMod > gridStep - gridWidth) ||
                         (phiMod < gridWidth || phiMod > gridStep - gridWidth);

    // Stars: bin the sphere into (theta,phi) cells, one star candidate per
    // cell with a small probability, brightness from the same hash.
    const int thetaBins = 180;
    const int phiBins = 360;
    const int ti = static_cast<int>(theta / kPi * thetaBins);
    const int pi = static_cast<int>((phi + kPi) / (2.0 * kPi) * phiBins);
    const Real starRoll = detail::hash13(static_cast<Real>(ti), static_cast<Real>(pi), 0.0);

    Vec3 color(0.01, 0.01, 0.02); // faint ambient sky glow so grid/shadow read against near-black
    if (starRoll > 0.9985) {
        const Real brightness = (starRoll - 0.9985) / 0.0015; // 0..1
        color = color + Vec3(1.0, 1.0, 0.95) * brightness;
    }
    if (onGrid) {
        color = color + Vec3(0.08, 0.10, 0.15);
    }
    return color;
}

} // namespace bh
