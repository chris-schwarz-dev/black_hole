#pragma once

// A geometrically-thin, optically-thick equatorial accretion disk: the
// standard idealization (Shakura-Sunyaev-ish flux profile, Novikov-Thorne
// idea of "nothing stable inside the ISCO") used for exactly this kind of
// visualization. See DESIGN.md section 4.

#include "metric/kerr_schild.hpp"

#include <cmath>

namespace bh {

// A bright clump embedded in the disk, orbiting at a fixed radius --
// modeled loosely on the "hot spot" explanation for quasi-periodic
// variability seen in real accreting black holes. Its brightness/color
// boost is added on top of the disk's normal shading (render/disk_shading.cuh),
// so it still picks up the same Doppler beaming and redshift as the disk
// material around it: brighter and bluer when swinging toward the camera,
// dimmer and redder swinging away, on top of its own baseline boost.
struct HotSpot {
    bool enabled = false;
    Real radius = 9.0;        // set relative to the ISCO -- see applyIscoDefault()
    Real phase0 = 0.0;        // initial azimuthal angle, radians
    Real angularWidth = 0.35; // half-width of the bright clump, radians
    Real radialWidth = 1.2;   // half-width in disk-radius units
    Real brightnessBoost = 5.0;
    Real temperatureBoost = 0.6; // fractional peak-temperature increase at the spot's center
    // Accumulated (real-time * a time scale, see app/main.cpp) -- the
    // spot's current azimuthal position is phase0 + omega(radius)*elapsedTime,
    // computed in render/disk_shading.cuh using the same circular-orbit
    // angular velocity as the disk fluid itself.
    Real elapsedTime = 0.0;
};

struct DiskParams {
    Real innerRadius = 6.0;   // set from the spin-dependent ISCO -- see applyIscoDefault()
    Real outerRadius = 30.0;  // set as a multiple of innerRadius -- see applyIscoDefault()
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
    // A thin bright ring marking the ISCO -- i.e. exactly the disk's own
    // inner edge -- visible even with the disk itself off, as a reference
    // for "this is where stable orbits stop existing".
    bool showIscoMarker = false;
    HotSpot hotSpot;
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
    // (see the colorFalloffPower comment above). 10x (the original choice)
    // made the hole look tiny once the camera was pulled back to frame the
    // whole disk; 5x still shows the full white-to-orange gradient. The
    // outer edge is a free truncation either way -- real disks extend
    // hundreds to ~1e5 M -- and the thin-disk flux falls off as ~r^-3, so
    // the inner 5x ISCO already carries ~58% of the total luminosity
    // (10x: ~76%). See DESIGN.md section 23.
    disk.outerRadius = disk.innerRadius * 5.0;
    disk.hotSpot.radius = disk.innerRadius * 1.5;
}

} // namespace bh
