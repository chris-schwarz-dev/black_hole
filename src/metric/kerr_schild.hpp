#pragma once

// Kerr black hole in Kerr-Schild ("horizon-penetrating") Cartesian
// coordinates. See DESIGN.md section 2 for why this coordinate choice
// (avoids the coordinate singularity Schwarzschild/Boyer-Lindquist
// coordinates have right at the horizon, which is exactly where a lot of
// the interesting rays go) and docs/kerr_schild_derivatives.md for the
// underlying derivation and a from-scratch check against known formulas.
//
// Convention: mostly-plus signature (-,+,+,+), geometric units G=c=1.
// a = 0 reduces every formula here exactly to Schwarzschild in isotropic
// Cartesian coordinates -- that's the Phase 1 validation case (see
// DESIGN.md section 9, "verify an Einstein ring appears correctly").

#include "common.hpp"
#include <cmath>

namespace bh {

struct BlackHoleParams {
    Real mass = 1.0; // M, sets the length unit (everything is in units of M)
    Real spin = 0.0; // a = J/M; must satisfy 0 <= a <= mass (subextremal Kerr)
};

// The oblate-spheroidal radial coordinate r(x,y,z), shared by every other
// Kerr-Schild quantity below. Solves r^4 - (rho^2 - a^2) r^2 - a^2 z^2 = 0
// for the positive root, i.e. r^2 = [(rho^2-a^2) + sqrt((rho^2-a^2)^2 + 4a^2z^2)] / 2.
// At a=0 this collapses to r = |x,y,z| (plain Euclidean radius), which is
// the easy sanity check to run first.
BH_HOST_DEVICE inline Real kerrSchildRadius(Real x, Real y, Real z, Real a) {
    const Real rho2 = x * x + y * y + z * z;
    const Real term = rho2 - a * a;
    const Real disc = term * term + 4.0 * a * a * z * z;
    const Real r2 = 0.5 * (term + std::sqrt(disc));
    return std::sqrt(r2 > 0.0 ? r2 : 0.0);
}

// A symmetric rank-2 tensor's independent components in (t,x,y,z) order.
// Used for both the covariant metric g_{mu nu} and its inverse g^{mu nu} --
// which one it holds depends on which function produced it.
struct Metric4 {
    Real tt, tx, ty, tz, xx, xy, xz, yy, yz, zz;
};

// Shared intermediate values so the covariant/contravariant metric
// functions don't each recompute r, f, k from scratch.
struct KerrSchildPoint {
    Real r;
    Real f;          // 2 M r^3 / (r^4 + a^2 z^2)
    Real kx, ky, kz; // k_x, k_y, k_z (k_t is always exactly 1)
};

BH_HOST_DEVICE inline KerrSchildPoint kerrSchildPoint(Real x, Real y, Real z, const BlackHoleParams& bh) {
    const Real a = bh.spin;
    const Real r = kerrSchildRadius(x, y, z, a);
    const Real r2 = r * r;
    const Real denomF = r2 * r2 + a * a * z * z;
    const Real f = (denomF > 0.0) ? (2.0 * bh.mass * r * r2 / denomF) : 0.0;
    const Real q = r2 + a * a;
    const Real kx = (q != 0.0) ? (r * x + a * y) / q : 0.0;
    const Real ky = (q != 0.0) ? (r * y - a * x) / q : 0.0;
    const Real kz = (r != 0.0) ? z / r : 0.0;
    return {r, f, kx, ky, kz};
}

// Contravariant metric g^{mu nu} = eta^{mu nu} - f k^mu k^nu, with
// k^t = -1 and k^i = k_i (mostly-plus eta is its own inverse, and k is null
// w.r.t. eta, which is exactly what makes Kerr-Schild form invertible in
// closed form -- no matrix inversion needed anywhere in this renderer).
// This is the only metric quantity the per-step geodesic integration needs.
BH_HOST_DEVICE inline Metric4 contravariantMetric(Real x, Real y, Real z, const BlackHoleParams& bh) {
    const KerrSchildPoint p = kerrSchildPoint(x, y, z, bh);
    const Real f = p.f;
    Metric4 g;
    g.tt = -1.0 - f;
    g.tx = f * p.kx;
    g.ty = f * p.ky;
    g.tz = f * p.kz;
    g.xx = 1.0 - f * p.kx * p.kx;
    g.xy = -f * p.kx * p.ky;
    g.xz = -f * p.kx * p.kz;
    g.yy = 1.0 - f * p.ky * p.ky;
    g.yz = -f * p.ky * p.kz;
    g.zz = 1.0 - f * p.kz * p.kz;
    return g;
}

// Covariant metric g_{mu nu} = eta_{mu nu} + f k_mu k_nu, k_t = 1.
// Only needed once per frame, to build the camera's local tetrad -- never
// inside the per-step geodesic integration loop.
BH_HOST_DEVICE inline Metric4 covariantMetric(Real x, Real y, Real z, const BlackHoleParams& bh) {
    const KerrSchildPoint p = kerrSchildPoint(x, y, z, bh);
    const Real f = p.f;
    Metric4 g;
    g.tt = -1.0 + f;
    g.tx = f * p.kx;
    g.ty = f * p.ky;
    g.tz = f * p.kz;
    g.xx = 1.0 + f * p.kx * p.kx;
    g.xy = f * p.kx * p.ky;
    g.xz = f * p.kx * p.kz;
    g.yy = 1.0 + f * p.ky * p.ky;
    g.yz = f * p.ky * p.kz;
    g.zz = 1.0 + f * p.kz * p.kz;
    return g;
}

// Outer event horizon radius r+ = M + sqrt(M^2 - a^2) (subextremal Kerr).
BH_HOST_DEVICE inline Real outerHorizonRadius(const BlackHoleParams& bh) {
    const Real disc = bh.mass * bh.mass - bh.spin * bh.spin;
    return bh.mass + std::sqrt(disc > 0.0 ? disc : 0.0);
}

// d(g^{mu nu})/dx, d(g^{mu nu})/dy, d(g^{mu nu})/dz, all together (they share
// almost all of their intermediate values, so computing them as a set is
// much cheaper than three independent calls).
//
// This is the analytic form derived in docs/kerr_schild_derivatives.md,
// replacing the finite-difference version originally used in Phase 1 (see
// git history / DESIGN.md section 12 for why FD was the deliberate starting
// choice). Every term here is checked against the finite-difference version
// at startup by checkAnalyticMetricDerivatives() below -- if you change
// anything in this function, that check is what catches a transcription
// mistake before it silently bends light the wrong amount.
struct MetricDerivatives {
    Metric4 dx, dy, dz;
};

BH_HOST_DEVICE inline MetricDerivatives contravariantMetricDerivatives(Real x, Real y, Real z, const BlackHoleParams& bh) {
    const Real a = bh.spin;
    const Real M = bh.mass;

    const Real rho2 = x * x + y * y + z * z;
    const Real term = rho2 - a * a;
    const Real S = std::sqrt(term * term + 4.0 * a * a * z * z);
    const Real r2 = 0.5 * (term + S);
    const Real r = std::sqrt(r2 > 0.0 ? r2 : 0.0);

    const Real drx = (S > 0.0) ? r * x / S : 0.0;
    const Real dry = (S > 0.0) ? r * y / S : 0.0;
    const Real drz = (S > 0.0 && r > 0.0) ? z * (r2 + a * a) / (r * S) : 0.0;

    const Real D = r2 * r2 + a * a * z * z;
    const Real dDx = 4.0 * r2 * r * drx;
    const Real dDy = 4.0 * r2 * r * dry;
    const Real dDz = 4.0 * r2 * r * drz + 2.0 * a * a * z;

    const Real f = (D > 0.0) ? 2.0 * M * r * r2 / D : 0.0;
    const Real invD2 = (D > 0.0) ? 1.0 / (D * D) : 0.0;
    const Real dfx = 2.0 * M * (3.0 * r2 * drx * D - r * r2 * dDx) * invD2;
    const Real dfy = 2.0 * M * (3.0 * r2 * dry * D - r * r2 * dDy) * invD2;
    const Real dfz = 2.0 * M * (3.0 * r2 * drz * D - r * r2 * dDz) * invD2;

    const Real Q = r2 + a * a;
    const Real invQ2 = (Q != 0.0) ? 1.0 / (Q * Q) : 0.0;
    const Real dQx = 2.0 * r * drx;
    const Real dQy = 2.0 * r * dry;
    const Real dQz = 2.0 * r * drz;

    const Real kx = (Q != 0.0) ? (r * x + a * y) / Q : 0.0;
    const Real ky = (Q != 0.0) ? (r * y - a * x) / Q : 0.0;
    const Real kz = (r != 0.0) ? z / r : 0.0;

    const Real dkxx = ((drx * x + r) * Q - (r * x + a * y) * dQx) * invQ2;
    const Real dkxy = ((dry * x + a) * Q - (r * x + a * y) * dQy) * invQ2;
    const Real dkxz = ((drz * x) * Q - (r * x + a * y) * dQz) * invQ2;

    const Real dkyx = ((drx * y - a) * Q - (r * y - a * x) * dQx) * invQ2;
    const Real dkyy = ((dry * y + r) * Q - (r * y - a * x) * dQy) * invQ2;
    const Real dkyz = ((drz * y) * Q - (r * y - a * x) * dQz) * invQ2;

    const Real invR2 = (r != 0.0) ? 1.0 / r2 : 0.0;
    const Real dkzx = -z * drx * invR2;
    const Real dkzy = -z * dry * invR2;
    const Real dkzz = (r - z * drz) * invR2;

    MetricDerivatives out;

    out.dx.tt = -dfx;
    out.dx.tx = dfx * kx + f * dkxx;
    out.dx.ty = dfx * ky + f * dkyx;
    out.dx.tz = dfx * kz + f * dkzx;
    out.dx.xx = -dfx * kx * kx - f * 2.0 * dkxx * kx;
    out.dx.xy = -dfx * kx * ky - f * (dkxx * ky + kx * dkyx);
    out.dx.xz = -dfx * kx * kz - f * (dkxx * kz + kx * dkzx);
    out.dx.yy = -dfx * ky * ky - f * 2.0 * dkyx * ky;
    out.dx.yz = -dfx * ky * kz - f * (dkyx * kz + ky * dkzx);
    out.dx.zz = -dfx * kz * kz - f * 2.0 * dkzx * kz;

    out.dy.tt = -dfy;
    out.dy.tx = dfy * kx + f * dkxy;
    out.dy.ty = dfy * ky + f * dkyy;
    out.dy.tz = dfy * kz + f * dkzy;
    out.dy.xx = -dfy * kx * kx - f * 2.0 * dkxy * kx;
    out.dy.xy = -dfy * kx * ky - f * (dkxy * ky + kx * dkyy);
    out.dy.xz = -dfy * kx * kz - f * (dkxy * kz + kx * dkzy);
    out.dy.yy = -dfy * ky * ky - f * 2.0 * dkyy * ky;
    out.dy.yz = -dfy * ky * kz - f * (dkyy * kz + ky * dkzy);
    out.dy.zz = -dfy * kz * kz - f * 2.0 * dkzy * kz;

    out.dz.tt = -dfz;
    out.dz.tx = dfz * kx + f * dkxz;
    out.dz.ty = dfz * ky + f * dkyz;
    out.dz.tz = dfz * kz + f * dkzz;
    out.dz.xx = -dfz * kx * kx - f * 2.0 * dkxz * kx;
    out.dz.xy = -dfz * kx * ky - f * (dkxz * ky + kx * dkyz);
    out.dz.xz = -dfz * kx * kz - f * (dkxz * kz + kx * dkzz);
    out.dz.yy = -dfz * ky * ky - f * 2.0 * dkyz * ky;
    out.dz.yz = -dfz * ky * kz - f * (dkyz * kz + ky * dkzz);
    out.dz.zz = -dfz * kz * kz - f * 2.0 * dkzz * kz;

    return out;
}

// Same derivatives by central finite difference -- kept only as a
// from-scratch cross-check for contravariantMetricDerivatives(), never used
// in the actual render path. See checkAnalyticMetricDerivatives() below.
BH_HOST_DEVICE inline MetricDerivatives contravariantMetricDerivativesFD(Real x, Real y, Real z, const BlackHoleParams& bh) {
    const Real r = kerrSchildRadius(x, y, z, bh.spin);
    const Real h = 1e-6 * (r > 1.0 ? r : 1.0);

    auto centralDiff = [&](Real dx, Real dy, Real dz) -> Metric4 {
        const Metric4 gp = contravariantMetric(x + dx, y + dy, z + dz, bh);
        const Metric4 gm = contravariantMetric(x - dx, y - dy, z - dz, bh);
        const Real inv2h = 1.0 / (2.0 * h);
        Metric4 d;
        d.tt = (gp.tt - gm.tt) * inv2h; d.tx = (gp.tx - gm.tx) * inv2h;
        d.ty = (gp.ty - gm.ty) * inv2h; d.tz = (gp.tz - gm.tz) * inv2h;
        d.xx = (gp.xx - gm.xx) * inv2h; d.xy = (gp.xy - gm.xy) * inv2h;
        d.xz = (gp.xz - gm.xz) * inv2h; d.yy = (gp.yy - gm.yy) * inv2h;
        d.yz = (gp.yz - gm.yz) * inv2h; d.zz = (gp.zz - gm.zz) * inv2h;
        return d;
    };

    MetricDerivatives out;
    out.dx = centralDiff(h, 0, 0);
    out.dy = centralDiff(0, h, 0);
    out.dz = centralDiff(0, 0, h);
    return out;
}

// Runs the analytic derivatives against the finite-difference ones at a
// handful of sample points (on- and off-axis, near and far from the hole,
// spin zero and nonzero) and reports the largest relative discrepancy
// found. Called once at startup (see app/main.cpp) -- this is what lets us
// trust the analytic formulas for images instead of just eyeballing them,
// per the note in docs/kerr_schild_derivatives.md.
inline Real checkAnalyticMetricDerivatives() {
    const Real testPoints[][3] = {
        {10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0},
        {5.0, 5.0, 5.0}, {3.5, 0.0, 0.5}, {0.5, 3.5, -0.5},
        {-4.0, 2.0, 1.0}, {20.0, -3.0, 7.0}, {2.5, 2.5, 0.1},
    };
    const Real spins[] = {0.0, 0.5, 0.9, 0.99};

    Real worst = 0.0;
    for (Real a : spins) {
        BlackHoleParams bh;
        bh.mass = 1.0;
        bh.spin = a;
        for (const auto& p : testPoints) {
            const MetricDerivatives analytic = contravariantMetricDerivatives(p[0], p[1], p[2], bh);
            const MetricDerivatives fd = contravariantMetricDerivativesFD(p[0], p[1], p[2], bh);

            const Real* aFields = reinterpret_cast<const Real*>(&analytic);
            const Real* fFields = reinterpret_cast<const Real*>(&fd);
            for (int i = 0; i < 30; ++i) { // 3 axes * 10 components
                const Real scale = std::fabs(fFields[i]) > 1e-8 ? std::fabs(fFields[i]) : 1.0;
                const Real relErr = std::fabs(aFields[i] - fFields[i]) / scale;
                worst = relErr > worst ? relErr : worst;
            }
        }
    }
    return worst;
}

} // namespace bh
