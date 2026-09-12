#pragma once

// A geometrically-thin, optically-thick equatorial accretion disk: the
// standard idealization (Shakura-Sunyaev-ish flux profile, Novikov-Thorne
// idea of "nothing stable inside the ISCO") used for exactly this kind of
// visualization. See DESIGN.md section 4.

#include "metric/kerr_schild.hpp"

#include <cmath>

namespace bh {

struct DiskParams {
    Real innerRadius = 6.0;   // set from the spin-dependent ISCO -- see applyIscoDefault()
    Real outerRadius = 60.0;  // set as a multiple of innerRadius -- see applyIscoDefault()
    Real peakTemperatureK = 7000.0;
    // Tuned against the now-normalized diskFluxShape() (peaks at 1.0, see
    // render/disk_shading.cuh) -- expect some blown-out white right at the
    // brightest, most-blueshifted point, same as real disk renders; that's
    // intentional, not a bug.
    Real brightnessScale = 0.08;
    // Separate, larger-than-physical exponent for the *color* (not
    // brightness) temperature falloff: T_color = peakK * flux^colorFalloffPower.
    // The physically-derived value is 0.25 (Stefan-Boltzmann via the flux
    // profile), but at any reasonable disk size that only drops to ~70-80%
    // of peak by the outer edge -- which still reads as "basically white"
    // once gamma-corrected for display, not the orange/red falloff people
    // expect from pictures of accretion disks. This is a deliberate,
    // labeled cheat for visual contrast; brightness (intensity) still uses
    // the physical flux directly, unaffected by this.
    Real colorFalloffPower = 0.6;
    bool enabled = true;
    // Diagnostic: render observed temperature directly as grayscale
    // (white = peakTemperatureK) instead of blackbody color + brightness --
    // see render/disk_shading.cuh. For figuring out what temperature range
    // is actually visible before tuning color/brightness constants blind.
    bool debugTemperatureView = false;
};

// Prograde equatorial ISCO radius (Bardeen, Press & Teukolsky 1972). The
// disk is assumed prograde (co-rotating with the hole) throughout -- see
// diskFourVelocity() in render/disk_shading.cuh.
inline Real iscoRadius(const BlackHoleParams& bh) {
    const Real aStar = bh.spin / bh.mass;
    const Real oneMinusA2 = 1.0 - aStar * aStar;
    const Real z1 = 1.0 + std::cbrt(oneMinusA2) * (std::cbrt(1.0 + aStar) + std::cbrt(1.0 - aStar));
    const Real z2 = std::sqrt(3.0 * aStar * aStar + z1 * z1);
    return bh.mass * (3.0 + z2 - std::sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)));
}

inline void applyIscoDefault(DiskParams& disk, const BlackHoleParams& bh) {
    disk.innerRadius = iscoRadius(bh);
    // A disk only 2-3x its own inner radius wide doesn't leave enough room
    // for the temperature profile to visibly cool toward the outer edge
    // (see the colorFalloffPower comment above) -- 10x gives a real
    // gradient across the visible disk instead of a uniformly bright ring.
    disk.outerRadius = disk.innerRadius * 10.0;
}

} // namespace bh
