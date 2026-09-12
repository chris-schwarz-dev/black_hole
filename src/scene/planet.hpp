#pragma once

// Small orbiting bodies ("planets") that can fall into a black hole -- see
// DESIGN.md section 7. Test particles: they respond to the scene's gravity
// (via the exact same generic geodesic machinery used for light rays, just
// with a timelike instead of null initial state -- the architectural reuse
// DESIGN.md called out as the reason this doesn't need to be its own
// system) but don't affect the metric back, and don't interact with each
// other. Integrated on the host, once per frame: there are only a handful
// of them, so this is cheap compared to the per-pixel GPU ray march.

#include "integrator/rk4.hpp"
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

// Integrates every alive planet forward by dtCoordinateTime (same
// geometric time units as the rest of the scene), fixed-step RK4
// subdivided so one frame's dt is never a single huge, inaccurate step.
// "Consumes" (stops updating/rendering) a planet once it crosses inside
// 1.5x any hole's horizon radius -- a simple capture criterion, not a
// physically modeled infall/merger.
inline void updatePlanets(PlanetSystem& sys, const Scene& scene, Real dtCoordinateTime) {
    constexpr Real kMaxSubstep = 0.05;
    const int substeps =
        dtCoordinateTime > 0.0 ? static_cast<int>(dtCoordinateTime / kMaxSubstep) + 1 : 0;
    const Real h = substeps > 0 ? dtCoordinateTime / substeps : 0.0;

    for (int i = 0; i < sys.count; ++i) {
        Planet& p = sys.planets[i];
        if (!p.alive) continue;

        for (int step = 0; step < substeps; ++step) {
            p.state = rk4Step(p.state, h, [&](const GeodesicState& st) { return sceneGeodesicRHS(st, scene); });
        }

        // Track distance to the nearest hole (in units of that hole's own
        // horizon radius, so the stretch ramp means the same thing
        // regardless of which hole's mass) both to decide capture and to
        // drive the tidal-stretch visual as it gets close.
        Real bestRatio = 1e300;
        for (int hIdx = 0; hIdx < scene.count; ++hIdx) {
            const BlackHoleInstance& hole = scene.holes[hIdx];
            const Real r = kerrSchildRadius(p.state.x - hole.x, p.state.y - hole.y, p.state.z - hole.z, hole.params.spin);
            const Real rHorizon = outerHorizonRadius(hole.params);
            const Real ratio = r / rHorizon;
            if (ratio < bestRatio) {
                bestRatio = ratio;
                p.nearestHole = hIdx;
            }
        }
        if (bestRatio <= 1.5) {
            p.alive = false;
            continue;
        }
        // Ramp stretch from 1x (ratio >= 4, "far") up to 3.5x (ratio == 1.5,
        // about to be consumed). Quadratic so it stays subtle until the
        // final approach, then escalates -- more dramatic right at the end
        // rather than a uniform stretch the whole way in.
        const Real farRatio = 4.0, nearRatio = 1.5;
        Real t = (farRatio - bestRatio) / (farRatio - nearRatio);
        t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
        p.stretchFactor = 1.0 + t * t * 2.5;
    }
}

} // namespace bh
