#pragma once

// Small orbiting bodies ("planets") that can fall into a black hole -- see
// DESIGN.md section 7. Test particles: they respond to the scene's gravity
// (via the exact same generic geodesic machinery used for light rays, just
// with a timelike instead of null initial state -- the architectural reuse
// DESIGN.md called out as the reason this doesn't need to be its own
// system) but don't affect the metric back, and don't interact with each
// other. Integrated on the host, once per frame: there are only a handful
// of them, so this is cheap compared to the per-pixel GPU ray march.

#include "integrator/rkf45.hpp"
#include "math/vec3.hpp"
#include "metric/circular_orbit.hpp"
#include "metric/geodesic.hpp"
#include "scene/scene.hpp"

namespace bh {

constexpr int kMaxPlanets = 6;

struct Planet {
    GeodesicState state;
    Real radius = 0.4;
    Vec3 color{0.85, 0.65, 0.35};
    bool alive = true;
    // Updated each frame by updatePlanets(): how elongated (radially,
    // toward/away from the nearest hole) this planet should render as it
    // nears capture -- a cheap approximate stand-in for tidal
    // disruption/spaghettification, not a real geodesic-deviation
    // simulation. 1.0 = unstretched sphere.
    Real stretchFactor = 1.0;
    int nearestHole = 0;
    // Time dilation bookkeeping: state.t is the *coordinate* time elapsed
    // (the t-component of position, integrated along with the rest of the
    // state); properTime is the actual proper time this planet has
    // experienced. For a timelike geodesic normalized so p.p=-1 (true for
    // every state built by circularOrbitState/perturbToDecayingOrbit and
    // preserved by geodesic motion), the affine parameter *is* proper time
    // by construction -- so properTime is just the total affine-parameter
    // span updatePlanets has integrated over, no separate computation
    // needed. The two diverge from both gravitational and kinematic
    // (orbital-velocity) time dilation; comparing them is literally what
    // "time dilation" means for an orbiting observer.
    Real properTime = 0.0;
    // Adaptive integrator step-size hint, carried across frames (across
    // calls to updatePlanets) so it doesn't have to re-ramp up from a small
    // guess every single frame -- same idea as the render kernel's `h`,
    // just persisted longer since a planet's motion spans many frames
    // rather than being re-derived once per pixel per frame.
    Real stepSizeHint = 0.05;
};

struct PlanetSystem {
    Planet planets[kMaxPlanets];
    int count = 0;
};

// A handful of small bodies around hole 0: two on stable circular orbits
// (they'll just orbit decoratively) and one deliberately started on a
// decaying/plunging trajectory (see perturbToDecayingOrbit) so the "might
// fall into the black hole" part of the brief actually happens during
// normal viewing, not only in principle.
inline void setupDefaultPlanets(PlanetSystem& sys, const Scene& scene) {
    sys.count = 0;
    if (scene.count == 0) return;
    const BlackHoleInstance& home = scene.holes[0];
    const Real radii[] = {9.0, 12.5, 16.0};
    const Vec3 colors[] = {Vec3(0.9, 0.5, 0.3), Vec3(0.5, 0.7, 0.9), Vec3(0.8, 0.8, 0.5)};
    for (int i = 0; i < 3 && i < kMaxPlanets; ++i) {
        Planet& p = sys.planets[sys.count++];
        const Real phase = i * 2.09439510239; // 2*pi/3 apart
        p.state = circularOrbitState<GeodesicState>(radii[i], phase, home.x, home.y, home.z, home.params);
        if (i == 0) {
            p.state = perturbToDecayingOrbit(p.state, 0.55, home.x, home.y, home.z, home.params);
        }
        p.radius = 0.35;
        p.color = colors[i];
        p.alive = true;
    }
}

// Distance to the nearest hole, in units of that hole's own horizon radius
// (so the ratio means the same thing regardless of which hole's mass) --
// shared by updatePlanets's capture check/stretch ramp.
inline Real nearestHoleRatio(const GeodesicState& state, const Scene& scene, int& outNearestHole) {
    Real bestRatio = 1e300;
    for (int hIdx = 0; hIdx < scene.count; ++hIdx) {
        const BlackHoleInstance& hole = scene.holes[hIdx];
        const Real r = kerrSchildRadius(state.x - hole.x, state.y - hole.y, state.z - hole.z, hole.params.spin);
        const Real rHorizon = outerHorizonRadius(hole.params);
        const Real ratio = r / rHorizon;
        if (ratio < bestRatio) {
            bestRatio = ratio;
            outNearestHole = hIdx;
        }
    }
    return bestRatio;
}

// Integrates every alive planet forward by dTau (proper time -- see the
// comment on Planet::properTime for why the affine parameter and proper
// time are the same thing here), using the same adaptive RKF45 integrator
// the render kernel uses for photons (integrator/rkf45.hpp), not a fixed
// step. This isn't just for consistency: a genuinely plunging trajectory
// passes through the same sharply-increasing curvature near the horizon
// that motivated adaptive stepping for light in the first place, and a
// fixed step tuned for a gentle circular orbit turned out to be nowhere
// near small enough there -- caught by an integration that looked fine
// for 3-4 steps (radius correctly shrinking) and then blew up from r~3.6
// to r~650 in a single fixed step once curvature ramped up faster than the
// step size could track. The capture check now also runs *inside* the
// substep loop (via adaptiveStep's `usedStep` output to track progress
// toward dTau exactly), so a planet is flagged captured before any step
// that would carry it into that numerically extreme region, not after.
inline void updatePlanets(PlanetSystem& sys, const Scene& scene, Real dTau) {
    if (dTau <= 0.0) return;
    constexpr Real kMaxStep = 0.1;
    constexpr Real kMinStep = 1e-6;
    constexpr Real kRelTolerance = 1e-9;
    constexpr int kMaxIterationsPerCall = 20000; // defensive cap, not expected to bind in practice

    for (int i = 0; i < sys.count; ++i) {
        Planet& p = sys.planets[i];
        if (!p.alive) continue;

        Real remaining = dTau;
        for (int iter = 0; iter < kMaxIterationsPerCall && remaining > 0.0; ++iter) {
            const Real bestRatio = nearestHoleRatio(p.state, scene, p.nearestHole);
            if (bestRatio <= 1.5) {
                p.alive = false;
                break;
            }
            // Ramp stretch from 1x (ratio >= 4, "far") up to 3.5x (ratio ==
            // 1.5, about to be consumed). Quadratic so it stays subtle
            // until the final approach, then escalates.
            const Real farRatio = 4.0, nearRatio = 1.5;
            Real tt = (farRatio - bestRatio) / (farRatio - nearRatio);
            tt = tt < 0.0 ? 0.0 : (tt > 1.0 ? 1.0 : tt);
            p.stretchFactor = 1.0 + tt * tt * 2.5;

            const Real tol = kRelTolerance * (bestRatio > 1.0 ? bestRatio : 1.0);
            Real h = p.stepSizeHint > remaining ? remaining : p.stepSizeHint;
            if (h < kMinStep) h = kMinStep;
            Real usedStep = h;
            p.state = adaptiveStep(p.state, h, tol, kMinStep, kMaxStep,
                                    [&](const GeodesicState& st) { return sceneGeodesicRHS(st, scene); }, &usedStep);
            p.stepSizeHint = h; // carried to the next iteration/frame
            p.properTime += usedStep;
            remaining -= usedStep;
        }
    }
}

} // namespace bh
