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

// d(g^{mu nu})/dx^axis by central finite difference (axis: 0=x, 1=y, 2=z).
// Kerr-Schild is stationary (no t-dependence), so there's no time
// derivative to take.
//
// Finite differences are a deliberate choice for Phase 1, not a placeholder
// forgotten in a hurry: closed-form analytic derivatives of g^{mu nu} exist
// (worked out in docs/kerr_schild_derivatives.md as a documented future
// optimization) but expand into a few dozen terms, and hand-coding those
// risks a silent sign or algebra error in exactly the computation this
// whole project is about getting right -- light bending is the one thing
// that has to be correct, not just "looks plausible". A central difference
// of an already-validated, ten-line metric function is trivially correct to
// O(h^2) by construction. Revisit this once profiling says it's worth it
// (see DESIGN.md section 8's precision/perf notes).
BH_HOST_DEVICE inline Metric4 metricDerivative(Real x, Real y, Real z, const BlackHoleParams& bh, int axis) {
    const Real r = kerrSchildRadius(x, y, z, bh.spin);
    const Real h = 1e-5 * (r > 1.0 ? r : 1.0);

    Real xp = x, yp = y, zp = z;
    Real xm = x, ym = y, zm = z;
    switch (axis) {
        case 0: xp += h; xm -= h; break;
        case 1: yp += h; ym -= h; break;
        default: zp += h; zm -= h; break;
    }

    const Metric4 gp = contravariantMetric(xp, yp, zp, bh);
    const Metric4 gm = contravariantMetric(xm, ym, zm, bh);
    const Real inv2h = 1.0 / (2.0 * h);

    Metric4 d;
    d.tt = (gp.tt - gm.tt) * inv2h;
    d.tx = (gp.tx - gm.tx) * inv2h;
    d.ty = (gp.ty - gm.ty) * inv2h;
    d.tz = (gp.tz - gm.tz) * inv2h;
    d.xx = (gp.xx - gm.xx) * inv2h;
    d.xy = (gp.xy - gm.xy) * inv2h;
    d.xz = (gp.xz - gm.xz) * inv2h;
    d.yy = (gp.yy - gm.yy) * inv2h;
    d.yz = (gp.yz - gm.yz) * inv2h;
    d.zz = (gp.zz - gm.zz) * inv2h;
    return d;
}

} // namespace detail

// dState/dlambda from Hamilton's equations for H = 1/2 g^{mu nu} p_mu p_nu:
//   dx^mu/dlambda =  g^{mu nu} p_nu
//   dp_mu/dlambda = -1/2 (d g^{alpha beta}/dx^mu) p_alpha p_beta
// p_t is exactly conserved (the metric doesn't depend on t), so its
// derivative is exactly zero rather than an integrated approximation to
// zero -- free accuracy, and a built-in correctness check: p_t should stay
// bit-for-bit constant along every ray.
BH_HOST_DEVICE inline GeodesicState geodesicRHS(const GeodesicState& s, const BlackHoleParams& bh) {
    const Metric4 g = contravariantMetric(s.x, s.y, s.z, bh);

    GeodesicState d{};
    d.t = g.tt * s.pt + g.tx * s.px + g.ty * s.py + g.tz * s.pz;
    d.x = g.tx * s.pt + g.xx * s.px + g.xy * s.py + g.xz * s.pz;
    d.y = g.ty * s.pt + g.xy * s.px + g.yy * s.py + g.yz * s.pz;
    d.z = g.tz * s.pt + g.xz * s.px + g.yz * s.py + g.zz * s.pz;

    const Metric4 dgx = detail::metricDerivative(s.x, s.y, s.z, bh, 0);
    const Metric4 dgy = detail::metricDerivative(s.x, s.y, s.z, bh, 1);
    const Metric4 dgz = detail::metricDerivative(s.x, s.y, s.z, bh, 2);

    d.pt = 0.0;
    d.px = -0.5 * detail::contractSymmetric(dgx, s.pt, s.px, s.py, s.pz);
    d.py = -0.5 * detail::contractSymmetric(dgy, s.pt, s.px, s.py, s.pz);
    d.pz = -0.5 * detail::contractSymmetric(dgz, s.pt, s.px, s.py, s.pz);
    return d;
}

} // namespace bh
