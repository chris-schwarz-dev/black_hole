#pragma once

// Accretion disk shading: orbital 4-velocity, combined gravitational +
// Doppler redshift factor, temperature profile, blackbody color. See
// DESIGN.md sections 4 and 6, and scene/disk.hpp for the disk parameters.

#include "metric/circular_orbit.hpp"
#include "metric/kerr_schild.hpp"
#include "render/blackbody.cuh"
#include "scene/disk.hpp"
#include "scene/physics_toggles.hpp"

namespace bh {

struct RedshiftParts {
    Real grav;     // pure positional/gravitational part
    Real doppler;  // pure kinematic part, from the disk material's orbital motion
};

// Combined redshift/Doppler factor for a photon with covariant momentum
// (pt,px,py,pz) crossing the equatorial disk at (x,y,0), where the disk
// material is on a prograde circular orbit, decomposed as g_total =
// g_grav * g_doppler so the two effects can be toggled independently
// (PhysicsToggles). g_tt, g_tphi, g_phiphi come from tensor-transforming
// our Cartesian covariant metric using d/dphi = (-y, x, 0) at fixed r
// (equatorial circle x^2+y^2 = r^2+a^2); see
// docs/kerr_schild_derivatives.md for the x,y <-> r,phi relations this
// leans on.
//
// The split: insert a *static* observer (zero orbital velocity, same
// construction as the camera tetrad's e0 in scene/camera.hpp) at the same
// point as the disk material. g_total = (p.u_static)/(p.u_camera) *
// (p.u_disk)/(p.u_static) -- the first factor is the redshift a static
// observer at that radius would see (pure gravitational/positional), the
// second is the extra shift from the disk's orbital motion relative to
// that same static observer (pure kinematic/Doppler). Since our initial
// photon momentum satisfies p.u_camera = -1 exactly (tetrad orthonormality,
// see scene/camera.hpp), g_grav reduces to -(p.u_static) directly.
__device__ inline RedshiftParts diskRedshiftFactor(Real x, Real y, Real r, const BlackHoleParams& bh,
                                                     Real pt, Real px, Real py, Real pz) {
    const Metric4 g = covariantMetric(x, y, 0.0, bh);
    const Real gPhiPhi = g.xx * y * y - 2.0 * g.xy * x * y + g.yy * x * x;
    const Real gTPhi = -g.tx * y + g.ty * x;
    const Real gTT = g.tt;

    const Real omega = circularOrbitOmega(r, bh);
    const Real denom = -(gTT + 2.0 * omega * gTPhi + omega * omega * gPhiPhi);
    if (denom <= 0.0 || gTT >= 0.0) {
        return {0.0, 0.0}; // no timelike circular/static observer here -- shouldn't happen outside the ISCO
    }
    const Real uT = 1.0 / sqrt(denom);
    const Real uPhi = omega * uT;
    // u^x = -y*uPhi, u^y = x*uPhi, u^z = 0.
    const Real gTotal = -(pt * uT + px * (-y * uPhi) + py * (x * uPhi));

    const Real uStaticT = 1.0 / sqrt(-gTT); // static observer: zero spatial velocity
    const Real gGrav = -(pt * uStaticT);
    const Real gDoppler = gGrav != 0.0 ? gTotal / gGrav : 0.0;
    return {gGrav, gDoppler};
}

// Shakura-Sunyaev-ish flux shape: zero at the ISCO (nothing stable orbits
// inside it, so no steady disk emission there), peaking just outside it,
// falling off ~1/r^3 further out. Normalized to peak at 1.0 (at x =
// rIsco/r = 36/49, found by solving d/dx[x^3(1-sqrt(x))] = 0 -- see
// DESIGN.md section 4 / the derivation this comment is summarizing) so that
// DiskParams::peakTemperatureK means what it says: the temperature actually
// reached at the brightest point of the disk, not some unreachable
// asymptote. Before this normalization the shape topped out around 0.057,
// silently capping the real peak temperature at ~49% of the configured
// value -- worth calling out since it's exactly the kind of "looks
// plausible but is quietly wrong" bug this project cares about avoiding.
__device__ inline Real diskFluxShape(Real r, Real rIsco) {
    constexpr Real kPeakShapeValue = 0.056648; // x^3(1-sqrt(x)) at x=36/49
    if (r <= rIsco) return 0.0;
    const Real ratio = rIsco / r;
    const Real term = 1.0 - sqrt(ratio);
    const Real raw = ratio * ratio * ratio * (term > 0.0 ? term : 0.0);
    return raw / kPeakShapeValue;
}

// How much of a brightness/temperature boost the hot spot (scene/disk.hpp)
// contributes at this disk point, in [0,1] -- a smooth (Gaussian-ish, no
// hard edges) product of angular and radial falloff around the spot's
// current position. The spot's azimuthal position advances using the same
// circular-orbit angular velocity as the disk fluid itself, so it stays
// embedded in the disk rather than sliding across it.
__device__ inline Real hotSpotFalloff(Real x, Real y, Real r, const BlackHoleParams& bh, const HotSpot& spot) {
    if (!spot.enabled) return 0.0;
    constexpr Real kPi = 3.14159265358979323846;
    const Real phiC = atan2(y, x);
    const Real spotOmega = circularOrbitOmega(spot.radius, bh);
    const Real spotPhase = spot.phase0 + spotOmega * spot.elapsedTime;
    Real deltaPhi = phiC - spotPhase;
    deltaPhi -= 2.0 * kPi * floor((deltaPhi + kPi) / (2.0 * kPi)); // wrap to [-pi,pi]
    const Real angularFalloff = exp(-(deltaPhi * deltaPhi) / (spot.angularWidth * spot.angularWidth));
    const Real dr = r - spot.radius;
    const Real radialFalloff = exp(-(dr * dr) / (spot.radialWidth * spot.radialWidth));
    return angularFalloff * radialFalloff;
}

// Combines the above into an observed color: gravitational + Doppler shift
// moves both the apparent temperature (hence blackbody color) and, via g^4,
// the apparent brightness -- relativistic beaming, the classic
// brighter-and-bluer-approaching / dimmer-and-redder-receding disk look.
__device__ inline Vec3 shadeDisk(Real x, Real y, Real r, const BlackHoleParams& bh, const DiskParams& disk,
                                  const PhysicsToggles& toggles, Real pt, Real px, Real py, Real pz) {
    const RedshiftParts parts = diskRedshiftFactor(x, y, r, bh, pt, px, py, pz);
    const Real gFactor = (toggles.gravRedshift ? parts.grav : 1.0) * (toggles.dopplerRedshift ? parts.doppler : 1.0);
    const Real flux = diskFluxShape(r, disk.innerRadius);
    const Real spotAmount = hotSpotFalloff(x, y, r, bh, disk.hotSpot);

    // Color uses colorFalloffPower (see scene/disk.hpp), not the physical
    // 0.25 -- brightness below still uses the raw flux, so this only
    // affects hue, not exposure. The hot spot additionally boosts apparent
    // temperature right at its center, on top of the ambient disk color.
    const Real tEmit = disk.peakTemperatureK * pow(flux, disk.colorFalloffPower) * (1.0 + spotAmount * disk.hotSpot.temperatureBoost);
    const Real tObs = gFactor * tEmit;

    if (disk.debugTemperatureView) {
        const Real v = tObs / disk.peakTemperatureK;
        return Vec3(v < 0.0 ? 0.0 : v, v < 0.0 ? 0.0 : v, v < 0.0 ? 0.0 : v);
    }

    const Real g2 = gFactor * gFactor;
    // g^4: relativistic beaming. The hot spot's own brightness boost rides
    // on top of (and so still gets multiplied by) that same beaming, same
    // as it would for a real bright clump of orbiting material.
    const Real intensity = disk.brightnessScale * flux * g2 * g2 * (1.0 + spotAmount * disk.hotSpot.brightnessBoost);

    // Real blackbody colors are quite desaturated (most of the visible
    // temperature range reads as near-white), which reads as flat/gray on
    // screen even though the underlying physics is correct -- see
    // DESIGN.md section 13. A mild artistic saturation boost (push each
    // channel away from the luminance-gray point) makes the temperature
    // gradient actually visible without changing where in the image any of
    // this comes from.
    const Vec3 base = blackbodyColor(tObs);
    const Real luma = 0.2126 * base.x + 0.7152 * base.y + 0.0722 * base.z;
    constexpr Real kSaturationBoost = 1.6;
    const Vec3 saturated(luma + (base.x - luma) * kSaturationBoost,
                          luma + (base.y - luma) * kSaturationBoost,
                          luma + (base.z - luma) * kSaturationBoost);
    return Vec3(saturated.x < 0.0 ? 0.0 : saturated.x, saturated.y < 0.0 ? 0.0 : saturated.y,
                saturated.z < 0.0 ? 0.0 : saturated.z) *
           intensity;
}

// A thin bright ring right at the ISCO -- visible even with the disk
// itself off, as a reference for where stable circular orbits stop
// existing. Not physically radiant (there's no claim real material glows
// there), so it bypasses the temperature/redshift pipeline entirely and
// just returns a fixed marker color when the crossing radius falls within
// a thin band of the inner edge.
__device__ inline bool tryShadeIscoMarker(Real rc, const DiskParams& disk, Vec3& outColor) {
    if (!disk.showIscoMarker) return false;
    const Real width = disk.innerRadius * 0.015;
    if (fabs(rc - disk.innerRadius) < width) {
        outColor = Vec3(0.35, 0.95, 1.0);
        return true;
    }
    return false;
}

} // namespace bh
