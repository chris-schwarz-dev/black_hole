#pragma once

#include "metric/kerr_schild.hpp"

namespace bh {

// Full phase-space state of a geodesic. Nothing here assumes the geodesic
// is null -- the mass-shell condition (p.p = 0 for photons, p.p = -m^2 for
// a massive particle) only comes in through how the initial state is built,
// so this same state/RHS is meant to be reused for the timelike test-particle
// integration in a later phase (small orbiting/infalling bodies -- see
// DESIGN.md section 7).
struct GeodesicState {
    Real t, x, y, z;     // position
    Real pt, px, py, pz; // covariant momentum p_mu

    BH_HOST_DEVICE GeodesicState operator+(const GeodesicState& o) const {
        return {t + o.t, x + o.x, y + o.y, z + o.z, pt + o.pt, px + o.px, py + o.py, pz + o.pz};
    }
    BH_HOST_DEVICE GeodesicState operator*(Real s) const {
        return {t * s, x * s, y * s, z * s, pt * s, px * s, py * s, pz * s};
    }

    // "How different are these two states" for adaptive step-size control
    // (integrator/rkf45.hpp) -- max absolute component difference. Position
    // and momentum are both O(1)-ish in these units (M=1), so a single
    // shared scale is fine; revisit if that stops being true (e.g. a scene
    // spanning wildly different distance scales).
    BH_HOST_DEVICE Real errorNorm(const GeodesicState& o) const {
        auto ad = [](Real v) { return v < 0.0 ? -v : v; };
        Real e = ad(t - o.t);
        e = ad(x - o.x) > e ? ad(x - o.x) : e;
        e = ad(y - o.y) > e ? ad(y - o.y) : e;
        e = ad(z - o.z) > e ? ad(z - o.z) : e;
        e = ad(pt - o.pt) > e ? ad(pt - o.pt) : e;
        e = ad(px - o.px) > e ? ad(px - o.px) : e;
        e = ad(py - o.py) > e ? ad(py - o.py) : e;
        e = ad(pz - o.pz) > e ? ad(pz - o.pz) : e;
        return e;
    }
};

namespace detail {

// Contracts a symmetric contravariant metric (derivative) against p_mu p_nu:
// sum_{mu,nu} M^{mu nu} p_mu p_nu.
BH_HOST_DEVICE inline Real contractSymmetric(const Metric4& m, Real pt, Real px, Real py, Real pz) {
    return m.tt * pt * pt + 2.0 * m.tx * pt * px + 2.0 * m.ty * pt * py + 2.0 * m.tz * pt * pz +
           m.xx * px * px + 2.0 * m.xy * px * py + 2.0 * m.xz * px * pz +
           m.yy * py * py + 2.0 * m.yz * py * pz +
           m.zz * pz * pz;
}

} // namespace detail

// dState/dlambda from Hamilton's equations for H = 1/2 g^{mu nu} p_mu p_nu:
//   dx^mu/dlambda =  g^{mu nu} p_nu
//   dp_mu/dlambda = -1/2 (d g^{alpha beta}/dx^mu) p_alpha p_beta
// p_t is exactly conserved (the metric doesn't depend on t), so its
// derivative is exactly zero rather than an integrated approximation to
// zero -- free accuracy, and a built-in correctness check: p_t should stay
// bit-for-bit constant along every ray.
//
// Uses the analytic metric derivatives (metric/kerr_schild.hpp), validated
// at startup against the finite-difference version by
// checkAnalyticMetricDerivatives() -- see app/main.cpp. This used to be
// finite-difference itself (see git history / DESIGN.md section 12); this
// is the Phase-1-perf-pass version.
BH_HOST_DEVICE inline GeodesicState geodesicRHS(const GeodesicState& s, const BlackHoleParams& bh) {
    const Metric4 g = contravariantMetric(s.x, s.y, s.z, bh);

    GeodesicState d{};
    d.t = g.tt * s.pt + g.tx * s.px + g.ty * s.py + g.tz * s.pz;
    d.x = g.tx * s.pt + g.xx * s.px + g.xy * s.py + g.xz * s.pz;
    d.y = g.ty * s.pt + g.xy * s.px + g.yy * s.py + g.yz * s.pz;
    d.z = g.tz * s.pt + g.xz * s.px + g.yz * s.py + g.zz * s.pz;

    const MetricDerivatives dg = contravariantMetricDerivatives(s.x, s.y, s.z, bh);

    d.pt = 0.0;
    d.px = -0.5 * detail::contractSymmetric(dg.dx, s.pt, s.px, s.py, s.pz);
    d.py = -0.5 * detail::contractSymmetric(dg.dy, s.pt, s.px, s.py, s.pz);
    d.pz = -0.5 * detail::contractSymmetric(dg.dz, s.pt, s.px, s.py, s.pz);
    return d;
}

} // namespace bh
