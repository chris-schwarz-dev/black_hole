#pragma once

#include "metric/kerr_schild.hpp"
#include "metric/multi_black_hole.hpp"
#include "scene/scene.hpp"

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

// Split into two separate functions -- not just an if/else inside one --
// on purpose: the render kernel picks between them with `if constexpr` on a
// compile-time template parameter (see render/raytracer.cu), so nvcc
// compiles two separate kernel bodies instead of one containing both a
// lean path and the heavier multi-hole path (matrix inversion + finite
// differences) behind a runtime branch. This is a standard defensive GPU
// perf practice -- a runtime branch that's uniform across a launch still
// costs whatever registers the *union* of both sides needs, which can tank
// occupancy even when only one side's instructions execute. (A suspected
// regression from exactly this was chased down early on and turned out to
// be a flawed single-frame benchmark that included one-time CUDA startup
// cost, not a real per-frame slowdown -- see DESIGN.md section 12 for the
// corrected numbers. The split was kept anyway since it's good practice
// regardless and costs nothing.)
//
// p_t is treated as exactly conserved in both. Strictly, that's only exact
// for a genuinely stationary metric -- if the holes are orbiting each
// other, the true spacetime is time-dependent and photon energy isn't
// conserved along a path that takes long enough for the holes to move
// noticeably. This renderer integrates each frame's rays against the
// scene's black-hole positions frozen at that frame's time (holes move
// between frames, not during a single frame's ray march), an excellent
// approximation as long as light-crossing time across the scene is short
// compared to the orbital period -- true at these scales, but worth
// stating rather than leaving implicit.
// Takes the hole's data as plain scalars rather than a struct reference
// into the (larger, by-value-kernel-parameter) Scene/BlackHoleInstance.
// Belt-and-suspenders alongside the function split above -- see that
// comment; this alone was not the fix for the suspected regression
// (there wasn't one), but avoiding struct/reference indirection in a
// per-RHS-call hot path is a reasonable default regardless.
BH_HOST_DEVICE inline GeodesicState singleHoleGeodesicRHS(const GeodesicState& s, Real hx, Real hy, Real hz,
                                                           Real mass, Real spin) {
    const Real rx = s.x - hx, ry = s.y - hy, rz = s.z - hz;
    BlackHoleParams params;
    params.mass = mass;
    params.spin = spin;
    const Metric4 g = contravariantMetric(rx, ry, rz, params);
    const MetricDerivatives dg = contravariantMetricDerivatives(rx, ry, rz, params);

    GeodesicState d{};
    d.t = g.tt * s.pt + g.tx * s.px + g.ty * s.py + g.tz * s.pz;
    d.x = g.tx * s.pt + g.xx * s.px + g.xy * s.py + g.xz * s.pz;
    d.y = g.ty * s.pt + g.xy * s.px + g.yy * s.py + g.yz * s.pz;
    d.z = g.tz * s.pt + g.xz * s.px + g.yz * s.py + g.zz * s.pz;
    d.pt = 0.0;
    d.px = -0.5 * detail::contractSymmetric(dg.dx, s.pt, s.px, s.py, s.pz);
    d.py = -0.5 * detail::contractSymmetric(dg.dy, s.pt, s.px, s.py, s.pz);
    d.pz = -0.5 * detail::contractSymmetric(dg.dz, s.pt, s.px, s.py, s.pz);
    return d;
}

BH_HOST_DEVICE inline GeodesicState multiHoleGeodesicRHS(const GeodesicState& s, const Scene& scene) {
    const Metric4 g = sceneContravariantMetric(s.x, s.y, s.z, scene);
    const MetricDerivatives dg = sceneContravariantMetricDerivativesFD(s.x, s.y, s.z, scene);

    GeodesicState d{};
    d.t = g.tt * s.pt + g.tx * s.px + g.ty * s.py + g.tz * s.pz;
    d.x = g.tx * s.pt + g.xx * s.px + g.xy * s.py + g.xz * s.pz;
    d.y = g.ty * s.pt + g.xy * s.px + g.yy * s.py + g.yz * s.pz;
    d.z = g.tz * s.pt + g.xz * s.px + g.yz * s.py + g.zz * s.pz;
    d.pt = 0.0;
    d.px = -0.5 * detail::contractSymmetric(dg.dx, s.pt, s.px, s.py, s.pz);
    d.py = -0.5 * detail::contractSymmetric(dg.dy, s.pt, s.px, s.py, s.pz);
    d.pz = -0.5 * detail::contractSymmetric(dg.dz, s.pt, s.px, s.py, s.pz);
    return d;
}

// Convenience dispatcher for non-hot-path callers (host-side code, tests) --
// never call this from inside the render kernel's per-step loop; use
// `if constexpr` + the two functions above there instead.
BH_HOST_DEVICE inline GeodesicState sceneGeodesicRHS(const GeodesicState& s, const Scene& scene) {
    if (scene.count <= 1) {
        const BlackHoleInstance& h = scene.holes[0];
        return singleHoleGeodesicRHS(s, h.x, h.y, h.z, h.params.mass, h.params.spin);
    }
    return multiHoleGeodesicRHS(s, scene);
}

} // namespace bh
