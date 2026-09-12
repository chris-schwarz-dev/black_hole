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
    Real outerRadius = 20.0;
    Real peakTemperatureK = 7000.0;
    // Tuned against the now-normalized diskFluxShape() (peaks at 1.0, see
    // render/disk_shading.cuh) -- expect some blown-out white right at the
    // brightest, most-blueshifted point, same as real disk renders; that's
    // intentional, not a bug.
    Real brightnessScale = 0.08;
    bool enabled = true;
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
}

} // namespace bh
