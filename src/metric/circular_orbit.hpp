#pragma once

// Shared circular-equatorial-orbit math, used both by the disk shading
// (render/disk_shading.cuh, device-side, per-pixel) and by initializing
// orbiting test-particle "planets" (scene/planet.hpp, host-side, once at
// scene setup). See DESIGN.md sections 4 and 7.

#include "metric/kerr_schild.hpp"

#include <cmath>

namespace bh {

// Prograde equatorial circular-orbit angular velocity dphi/dt. Boyer-
// Lindquist and Kerr-Schild agree exactly for circular orbits (the
// coordinate transform between them only mixes in dr, which is zero for a
// circular orbit) -- so this plain closed form is exact, not an
// approximation.
BH_HOST_DEVICE inline Real circularOrbitOmega(Real r, const BlackHoleParams& bh) {
    const Real sqrtM = std::sqrt(bh.mass);
    return sqrtM / (r * std::sqrt(r) + bh.spin * sqrtM);
}

// Builds a timelike geodesic state (see metric/geodesic.hpp's
// GeodesicState -- templated here so this header doesn't need to include
// geodesic.hpp) for a unit-mass test particle on a prograde circular
// equatorial orbit at coordinate radius r around a hole at (hx,hy,hz),
// placed at azimuthal angle `phase`. Host-only: this runs once per planet
// at scene setup, not per-pixel.
template <typename State>
inline State circularOrbitState(Real r, Real phase, Real hx, Real hy, Real hz, const BlackHoleParams& bh) {
    const Real x = hx + r * std::cos(phase);
    const Real y = hy + r * std::sin(phase);
    const Real z = hz;
    const Real lx = x - hx, ly = y - hy, lz = z - hz;

    const Metric4 g = covariantMetric(lx, ly, lz, bh);
    const Real gPhiPhi = g.xx * ly * ly - 2.0 * g.xy * lx * ly + g.yy * lx * lx;
    const Real gTPhi = -g.tx * ly + g.ty * lx;
    const Real gTT = g.tt;

    const Real omega = circularOrbitOmega(r, bh);
    const Real denom = -(gTT + 2.0 * omega * gTPhi + omega * omega * gPhiPhi);
    const Real uT = 1.0 / std::sqrt(denom > 0.0 ? denom : 1e-12);
    const Real uPhi = omega * uT;
    // Contravariant 4-velocity: u^x = -ly*uPhi, u^y = lx*uPhi, u^z = 0.
    const Real ux = -ly * uPhi, uy = lx * uPhi, uz = 0.0;

    State s{};
    s.t = 0.0; s.x = x; s.y = y; s.z = z;
    // Lower the index: p_mu = g_{mu nu} u^nu.
    s.pt = g.tt * uT + g.tx * ux + g.ty * uy + g.tz * uz;
    s.px = g.tx * uT + g.xx * ux + g.xy * uy + g.xz * uz;
    s.py = g.ty * uT + g.xy * ux + g.yy * uy + g.yz * uz;
    s.pz = g.tz * uT + g.xz * ux + g.yz * uy + g.zz * uz;
    return s;
}

// A stable circular orbit, left alone, orbits forever -- no dissipation
// mechanism in pure geodesic motion. To get a body that actually
// demonstrates falling in (as opposed to just orbiting decoratively), this
// reduces a state's angular momentum well below the circular value and
// re-solves the timelike mass-shell condition p.p=-1 for p_t, producing a
// genuine (still exact) geodesic with too little angular momentum to avoid
// plunging past the ISCO on its very first approach. `angularMomentumFactor`
// around 0.5-0.6 gives a clean single plunge; close to 1.0 gives a mildly
// eccentric but still-bound rosette orbit (relativistic apsidal
// precession) that won't itself decay further, since nothing here is
// radiating energy away.
template <typename State>
inline State perturbToDecayingOrbit(State s, Real angularMomentumFactor, Real hx, Real hy, Real hz,
                                     const BlackHoleParams& bh) {
    s.px *= angularMomentumFactor;
    s.py *= angularMomentumFactor;
    s.pz *= angularMomentumFactor;

    const Real lx = s.x - hx, ly = s.y - hy, lz = s.z - hz;
    const Metric4 g = contravariantMetric(lx, ly, lz, bh);
    const Real a = g.tt;
    const Real b = 2.0 * (g.tx * s.px + g.ty * s.py + g.tz * s.pz);
    const Real spatial = g.xx * s.px * s.px + 2.0 * g.xy * s.px * s.py + 2.0 * g.xz * s.px * s.pz +
                          g.yy * s.py * s.py + 2.0 * g.yz * s.py * s.pz + g.zz * s.pz * s.pz;
    const Real c = spatial + 1.0; // p.p = -1 => a*pt^2 + b*pt + (spatial+1) = 0
    const Real disc = b * b - 4.0 * a * c;
    if (disc >= 0.0 && a != 0.0) {
        // Want the future-directed root (p_t < 0, E = -p_t > 0), matching
        // circularOrbitState above. a = g^tt = -1-f is always negative
        // outside the horizon, which *flips* the usual intuition about
        // which sign of the +/- gives the more-negative root: with a<0,
        // dividing by 2a reverses the ordering, so "+sqrt" in the numerator
        // is the one that comes out more negative here, not "-sqrt". Get
        // this backwards and a planet's coordinate time runs backward
        // (caught exactly this way: a negative accumulated state.t on the
        // one planet built through this function, while the other two --
        // built directly by circularOrbitState, untouched by this bug --
        // had positive, increasing coordinate time as they should).
        s.pt = (-b + std::sqrt(disc)) / (2.0 * a);
    }
    return s;
}

} // namespace bh
