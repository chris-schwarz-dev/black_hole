#pragma once

// General superposition metric for 2-3 black holes -- see DESIGN.md
// section 3. Unlike the single-hole case, a sum of several Kerr-Schild
// perturbations doesn't stay invertible in closed form (the "g^{-1} = eta -
// f k k" trick relies on there being exactly one null vector k, not several
// non-parallel ones), so this path does an explicit 4x4 symmetric matrix
// inversion, and gets its derivatives by finite difference of the whole
// "sum + invert" pipeline rather than analytically.
//
// This is deliberately a separate, slower, more general path used only
// when scene.count > 1 -- the single-hole path (metric/kerr_schild.hpp,
// metric/geodesic.hpp) keeps its fast closed-form analytic derivatives
// unchanged. Trading speed for not having to hand-derive and validate a far
// larger set of analytic formulas under time pressure is the same
// reasoning as the original Phase 1 finite-difference choice -- revisit if
// profiling on the target hardware (RTX 3090 Ti) says the multi-hole case
// is worth the extra derivation work.

#include "metric/kerr_schild.hpp"
#include "scene/scene.hpp"

namespace bh {

// f * k_mu * k_nu only -- i.e. the covariant metric minus flat spacetime.
// Summing these across holes and adding flat spacetime once (not once per
// hole) is what makes superposition well-defined.
BH_HOST_DEVICE inline Metric4 kerrSchildPerturbation(Real x, Real y, Real z, const BlackHoleParams& bh) {
    const KerrSchildPoint p = kerrSchildPoint(x, y, z, bh);
    const Real f = p.f;
    Metric4 g;
    g.tt = f;
    g.tx = f * p.kx;
    g.ty = f * p.ky;
    g.tz = f * p.kz;
    g.xx = f * p.kx * p.kx;
    g.xy = f * p.kx * p.ky;
    g.xz = f * p.kx * p.kz;
    g.yy = f * p.ky * p.ky;
    g.yz = f * p.ky * p.kz;
    g.zz = f * p.kz * p.kz;
    return g;
}

BH_HOST_DEVICE inline Metric4 addMetric4(const Metric4& a, const Metric4& b) {
    Metric4 r;
    r.tt = a.tt + b.tt; r.tx = a.tx + b.tx; r.ty = a.ty + b.ty; r.tz = a.tz + b.tz;
    r.xx = a.xx + b.xx; r.xy = a.xy + b.xy; r.xz = a.xz + b.xz;
    r.yy = a.yy + b.yy; r.yz = a.yz + b.yz;
    r.zz = a.zz + b.zz;
    return r;
}

BH_HOST_DEVICE inline Metric4 flatMetric() {
    Metric4 g{};
    g.tt = -1.0; g.xx = 1.0; g.yy = 1.0; g.zz = 1.0;
    return g;
}

BH_HOST_DEVICE inline Metric4 sceneCovariantMetric(Real x, Real y, Real z, const Scene& scene) {
    Metric4 g = flatMetric();
    for (int i = 0; i < scene.count; ++i) {
        const BlackHoleInstance& h = scene.holes[i];
        g = addMetric4(g, kerrSchildPerturbation(x - h.x, y - h.y, z - h.z, h.params));
    }
    return g;
}

// Gauss-Jordan inverse of a symmetric 4x4 matrix (stored as the 10
// independent components in Metric4). Returns false, leaving `out`
// untouched, if singular -- shouldn't happen outside a horizon, but this is
// guarded rather than trusted.
BH_HOST_DEVICE inline bool invertMetric4(const Metric4& g, Metric4& out) {
    Real m[4][8];
    const Real a[4][4] = {
        {g.tt, g.tx, g.ty, g.tz},
        {g.tx, g.xx, g.xy, g.xz},
        {g.ty, g.xy, g.yy, g.yz},
        {g.tz, g.xz, g.yz, g.zz},
    };
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) m[i][j] = a[i][j];
        for (int j = 0; j < 4; ++j) m[i][4 + j] = (i == j) ? 1.0 : 0.0;
    }
    for (int col = 0; col < 4; ++col) {
        int pivotRow = col;
        Real best = m[col][col] < 0.0 ? -m[col][col] : m[col][col];
        for (int r = col + 1; r < 4; ++r) {
            const Real v = m[r][col] < 0.0 ? -m[r][col] : m[r][col];
            if (v > best) { best = v; pivotRow = r; }
        }
        if (best < 1e-300) return false;
        if (pivotRow != col) {
            for (int j = 0; j < 8; ++j) {
                const Real tmp = m[col][j];
                m[col][j] = m[pivotRow][j];
                m[pivotRow][j] = tmp;
            }
        }
        const Real pivotVal = m[col][col];
        for (int j = 0; j < 8; ++j) m[col][j] /= pivotVal;
        for (int r = 0; r < 4; ++r) {
            if (r == col) continue;
            const Real factor = m[r][col];
            if (factor == 0.0) continue;
            for (int j = 0; j < 8; ++j) m[r][j] -= factor * m[col][j];
        }
    }
    out.tt = m[0][4]; out.tx = m[0][5]; out.ty = m[0][6]; out.tz = m[0][7];
    out.xx = m[1][5]; out.xy = m[1][6]; out.xz = m[1][7];
    out.yy = m[2][6]; out.yz = m[2][7];
    out.zz = m[3][7];
    return true;
}

BH_HOST_DEVICE inline Metric4 sceneContravariantMetric(Real x, Real y, Real z, const Scene& scene) {
    const Metric4 g = sceneCovariantMetric(x, y, z, scene);
    Metric4 inv;
    if (!invertMetric4(g, inv)) {
        return flatMetric(); // defensive fallback; flat spacetime is its own inverse
    }
    return inv;
}

BH_HOST_DEVICE inline MetricDerivatives sceneContravariantMetricDerivativesFD(Real x, Real y, Real z, const Scene& scene) {
    // Step size relative to distance from the nearest hole (same spirit as
    // the single-hole FD step, generalized to "nearest" since there are
    // several centers now).
    Real nearest = 1e300;
    for (int i = 0; i < scene.count; ++i) {
        const BlackHoleInstance& h = scene.holes[i];
        const Real r = kerrSchildRadius(x - h.x, y - h.y, z - h.z, h.params.spin);
        nearest = r < nearest ? r : nearest;
    }
    const Real h = 1e-5 * (nearest > 1.0 ? nearest : 1.0);

    const Metric4 gxp = sceneContravariantMetric(x + h, y, z, scene);
    const Metric4 gxm = sceneContravariantMetric(x - h, y, z, scene);
    const Metric4 gyp = sceneContravariantMetric(x, y + h, z, scene);
    const Metric4 gym = sceneContravariantMetric(x, y - h, z, scene);
    const Metric4 gzp = sceneContravariantMetric(x, y, z + h, scene);
    const Metric4 gzm = sceneContravariantMetric(x, y, z - h, scene);
    const Real inv2h = 1.0 / (2.0 * h);

    MetricDerivatives out;
    out.dx.tt = (gxp.tt-gxm.tt)*inv2h; out.dx.tx=(gxp.tx-gxm.tx)*inv2h; out.dx.ty=(gxp.ty-gxm.ty)*inv2h; out.dx.tz=(gxp.tz-gxm.tz)*inv2h;
    out.dx.xx = (gxp.xx-gxm.xx)*inv2h; out.dx.xy=(gxp.xy-gxm.xy)*inv2h; out.dx.xz=(gxp.xz-gxm.xz)*inv2h;
    out.dx.yy = (gxp.yy-gxm.yy)*inv2h; out.dx.yz=(gxp.yz-gxm.yz)*inv2h;
    out.dx.zz = (gxp.zz-gxm.zz)*inv2h;

    out.dy.tt = (gyp.tt-gym.tt)*inv2h; out.dy.tx=(gyp.tx-gym.tx)*inv2h; out.dy.ty=(gyp.ty-gym.ty)*inv2h; out.dy.tz=(gyp.tz-gym.tz)*inv2h;
    out.dy.xx = (gyp.xx-gym.xx)*inv2h; out.dy.xy=(gyp.xy-gym.xy)*inv2h; out.dy.xz=(gyp.xz-gym.xz)*inv2h;
    out.dy.yy = (gyp.yy-gym.yy)*inv2h; out.dy.yz=(gyp.yz-gym.yz)*inv2h;
    out.dy.zz = (gyp.zz-gym.zz)*inv2h;

    out.dz.tt = (gzp.tt-gzm.tt)*inv2h; out.dz.tx=(gzp.tx-gzm.tx)*inv2h; out.dz.ty=(gzp.ty-gzm.ty)*inv2h; out.dz.tz=(gzp.tz-gzm.tz)*inv2h;
    out.dz.xx = (gzp.xx-gzm.xx)*inv2h; out.dz.xy=(gzp.xy-gzm.xy)*inv2h; out.dz.xz=(gzp.xz-gzm.xz)*inv2h;
    out.dz.yy = (gzp.yy-gzm.yy)*inv2h; out.dz.yz=(gzp.yz-gzm.yz)*inv2h;
    out.dz.zz = (gzp.zz-gzm.zz)*inv2h;
    return out;
}

} // namespace bh
