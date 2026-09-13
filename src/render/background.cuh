#pragma once

// Background for a ray that escapes to infinity: real stars from the HYG
// star database (github.com/astronexus/HYG-Database -- see the license
// note in star_catalog_data.cuh, CC BY-SA 4.0), positioned by actual right
// ascension/declination and colored via each star's real B-V color index
// through the same blackbody code the accretion disk uses. A uniform grid
// over the sky (built once, offline, by tools/gen_stars.py) keeps the
// per-pixel lookup to a handful of candidate stars instead of scanning the
// whole catalog. Device-only -- included from the render kernel
// translation unit.

#include "math/vec3.hpp"
#include "render/blackbody.cuh"
#include "render/star_catalog_data.cuh"

namespace bh {

namespace detail {

constexpr Real kPi = 3.14159265358979323846;

// Squared chord distance between two unit directions given as (theta,phi) --
// cheaper than converting to full Cartesian and taking a dot product, and
// avoids arccos. Small enough test angles that this is an adequate stand-in
// for true angular separation.
__device__ inline Real angularDist2(Real theta1, Real phi1, Real theta2, Real phi2) {
    // Convert both to Cartesian (unit sphere) and take the squared distance --
    // robust near the poles and across the phi=0/2pi seam, unlike a naive
    // difference of (theta,phi) would be.
    const Real st1 = sin(theta1), st2 = sin(theta2);
    const Real x1 = st1 * cos(phi1), y1 = st1 * sin(phi1), z1 = cos(theta1);
    const Real x2 = st2 * cos(phi2), y2 = st2 * sin(phi2), z2 = cos(theta2);
    const Real dx = x1 - x2, dy = y1 - y2, dz = z1 - z2;
    return dx * dx + dy * dy + dz * dz;
}

} // namespace detail

__device__ inline Vec3 sampleBackground(const Vec3& dirIn) {
    const Vec3 dir = dirIn.normalized();
    const Real theta = acos(dir.y);       // [0, pi], colatitude from +Y
    const Real phi = atan2(dir.z, dir.x); // [-pi, pi]
    const Real phiPositive = phi < 0.0 ? phi + 2.0 * detail::kPi : phi;

    Vec3 color(0.01, 0.01, 0.02); // faint ambient sky glow so pure black isn't totally flat

    // Point-source test radius: real stars are unresolved points, but
    // without supersampling a too-small test radius drops stars between
    // pixel samples. Tuned for a ~50-degree-vertical-FOV window, not
    // physically meaningful beyond "big enough to reliably hit, small
    // enough to stay point-like".
    constexpr Real kTestRadius = 0.0028;
    constexpr Real kTestRadius2 = kTestRadius * kTestRadius;

    const int ti = static_cast<int>(theta / detail::kPi * kStarThetaBins);
    const int piBase = static_cast<int>(phiPositive / (2.0 * detail::kPi) * kStarPhiBins);

    Real bestDist2 = kTestRadius2;
    Real bestMag = 0.0, bestCi = 0.0;
    bool hit = false;

    for (int dti = -1; dti <= 1; ++dti) {
        const int tii = ti + dti;
        if (tii < 0 || tii >= kStarThetaBins) continue;
        for (int dpi = -1; dpi <= 1; ++dpi) {
            int pii = piBase + dpi;
            if (pii < 0) pii += kStarPhiBins;
            if (pii >= kStarPhiBins) pii -= kStarPhiBins;

            const StarGridCell cell = kStarGrid[tii * kStarPhiBins + pii];
            for (int i = 0; i < cell.count; ++i) {
                const StarEntry& star = kStars[cell.start + i];
                const Real d2 = detail::angularDist2(theta, phiPositive, star.theta, star.phi);
                if (d2 < bestDist2) {
                    bestDist2 = d2;
                    bestMag = star.mag;
                    bestCi = star.ci;
                    hit = true;
                }
            }
        }
    }

    if (hit) {
        // Flux ratio from magnitude: 10^(-0.4*mag), scaled so a bright
        // naked-eye star (mag ~0-1) reads as a clearly bright point and the
        // faintest included (mag 6) is a dim but visible speck.
        const Real brightness = 6.0 * pow(10.0, -0.4 * bestMag);
        const Real kelvin = bvToKelvin(bestCi);
        color = color + blackbodyColor(kelvin) * brightness;
    }

    return color;
}

} // namespace bh
