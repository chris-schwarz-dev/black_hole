#pragma once

#include "common.hpp"

#include <cmath>

namespace bh {

// Embedded Runge-Kutta-Fehlberg 4(5): produces a 5th-order solution plus an
// error estimate (its difference from the embedded 4th-order solution),
// which the caller uses to adapt step size. Six RHS evaluations per step,
// versus classic RK4's four -- but far fewer *steps* overall in practice,
// since the step can grow a lot in smooth far-from-the-hole regions and
// only has to shrink where curvature actually demands it, instead of
// following the crude distance-only heuristic used before this (see
// DESIGN.md section 12 for the measurement that motivated replacing it).
//
// `State` must support operator+(State), operator*(Real), and
// errorNorm(const State&) -> Real. `rhs` is callable as rhs(state) -> State.
template <typename State>
struct RKF45Result {
    State value;
    Real errorNorm;
};

template <typename State, typename Rhs>
BH_HOST_DEVICE inline RKF45Result<State> rkf45Step(const State& s, Real h, Rhs&& rhs) {
    const State k1 = rhs(s) * h;
    const State k2 = rhs(s + k1 * (1.0 / 4.0)) * h;
    const State k3 = rhs(s + k1 * (3.0 / 32.0) + k2 * (9.0 / 32.0)) * h;
    const State k4 = rhs(s + k1 * (1932.0 / 2197.0) + k2 * (-7200.0 / 2197.0) + k3 * (7296.0 / 2197.0)) * h;
    const State k5 = rhs(s + k1 * (439.0 / 216.0) + k2 * (-8.0) + k3 * (3680.0 / 513.0) + k4 * (-845.0 / 4104.0)) * h;
    const State k6 = rhs(s + k1 * (-8.0 / 27.0) + k2 * (2.0) + k3 * (-3544.0 / 2565.0) +
                          k4 * (1859.0 / 4104.0) + k5 * (-11.0 / 40.0)) *
                     h;

    const State y4 = s + k1 * (25.0 / 216.0) + k3 * (1408.0 / 2565.0) + k4 * (2197.0 / 4104.0) + k5 * (-1.0 / 5.0);
    const State y5 = s + k1 * (16.0 / 135.0) + k3 * (6656.0 / 12825.0) + k4 * (28561.0 / 56430.0) +
                      k5 * (-9.0 / 50.0) + k6 * (2.0 / 55.0);

    RKF45Result<State> out;
    out.value = y5;
    out.errorNorm = y5.errorNorm(y4);
    return out;
}

// Drives rkf45Step with standard step-doubling/halving error control.
// Returns the accepted state and writes the step size to use *next* time
// through `h` (the caller keeps `h` across iterations of its marching loop
// rather than recomputing a guess from scratch every step) -- note this is
// NOT the step size that was actually used for the accepted step whenever
// one or more shrink retries happened first; a caller that needs to know
// exactly how far it advanced (e.g. to track progress toward a target
// affine-parameter span, as opposed to just marching until some other
// termination condition) must pass `usedStep`.
//
// `tolerance` is an absolute error tolerance in the same units as
// State::errorNorm's return value -- the caller picks it based on the
// physical scale of the problem (e.g. scaled by distance from the hole).
template <typename State, typename Rhs>
BH_HOST_DEVICE inline State adaptiveStep(const State& s, Real& h, Real tolerance, Real hMin, Real hMax, Rhs&& rhs,
                                          Real* usedStep = nullptr) {
    constexpr Real kSafety = 0.9;
    constexpr Real kMaxGrowth = 5.0;
    constexpr Real kMinShrink = 0.1;
    constexpr int kMaxAttempts = 8;

    for (int attempt = 0; attempt < kMaxAttempts; ++attempt) {
        const RKF45Result<State> res = rkf45Step(s, h, rhs);
        const Real err = res.errorNorm;

        if (err <= tolerance || h <= hMin) {
            if (usedStep) *usedStep = h;
            const Real ratio = err > 1e-300 ? tolerance / err : kMaxGrowth * kMaxGrowth; // effectively "huge"
            Real growth = kSafety * pow(ratio, 0.2);
            growth = growth < kMaxGrowth ? growth : kMaxGrowth;
            growth = growth > kMinShrink ? growth : kMinShrink;
            h *= growth;
            h = h < hMin ? hMin : (h > hMax ? hMax : h);
            return res.value;
        }

        Real shrink = kSafety * pow(tolerance / err, 0.2);
        shrink = shrink < 1.0 ? shrink : 1.0;
        shrink = shrink > kMinShrink ? shrink : kMinShrink;
        h *= shrink;
        h = h < hMin ? hMin : h;
    }
    // Ran out of retries (pathological error growth) -- accept whatever the
    // last, smallest-h attempt gave rather than stalling the whole ray.
    if (usedStep) *usedStep = h;
    return rkf45Step(s, h, rhs).value;
}

} // namespace bh
