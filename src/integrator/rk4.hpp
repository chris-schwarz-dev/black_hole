#pragma once

#include "common.hpp"

namespace bh {

// Generic fixed-step RK4. `State` must support operator+(State) and
// operator*(Real); `rhs` must be callable as rhs(state) -> State (the
// derivative). Deliberately generic and not aware of GeodesicState
// specifically: it's meant to be shared by null (photon) geodesics now and
// timelike (massive test-particle) geodesics later -- see DESIGN.md
// section 7.
//
// Fixed step for now: DESIGN.md section 8 calls out adaptive step size
// (RKF45/Dormand-Prince) as a real-time performance lever, but that's a
// Phase 7 concern. The render kernel compensates today with a step size
// that scales with distance from the hole -- crude, but enough for a
// correctness-focused first pass.
template <typename State, typename Rhs>
BH_HOST_DEVICE inline State rk4Step(const State& s, Real h, Rhs&& rhs) {
    const State k1 = rhs(s);
    const State k2 = rhs(s + k1 * (h * 0.5));
    const State k3 = rhs(s + k2 * (h * 0.5));
    const State k4 = rhs(s + k3 * h);
    return s + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
}

} // namespace bh
