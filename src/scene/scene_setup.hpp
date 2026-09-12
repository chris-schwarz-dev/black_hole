#pragma once

// Default scene configurations (1-3 black holes) and their mutual orbital
// dynamics. The holes' own motion is plain Newtonian point-mass gravity
// (leapfrog-ish semi-implicit Euler with softening) -- deliberately not
// relativistic: DESIGN.md section 3 notes this only needs to be good enough
// to move the holes between frames, the physics that has to be right is
// what light and matter do *in* the resulting field, not how the sources
// themselves traverse their orbit.

#include "scene/scene.hpp"

#include <cmath>

namespace bh {

inline void buildScene(Scene& scene, int count) {
    scene.count = count < 1 ? 1 : (count > kMaxBlackHoles ? kMaxBlackHoles : count);

    if (scene.count == 1) {
        scene.holes[0] = BlackHoleInstance{};
        scene.holes[0].params.mass = 1.0;
        scene.holes[0].params.spin = 0.0;
        applyIscoDefault(scene.holes[0].disk, scene.holes[0].params);
        return;
    }

    if (scene.count == 2) {
        const Real m = 0.5;
        const Real separation = 16.0;
        // Circular two-body orbit: omega^2 = M_total / separation^3,
        // each mass orbits the shared center of mass at separation/2.
        const Real omega = std::sqrt((2.0 * m) / (separation * separation * separation));
        const Real speed = omega * (separation / 2.0);

        scene.holes[0] = BlackHoleInstance{};
        scene.holes[0].params.mass = m;
        scene.holes[0].x = -separation / 2.0;
        scene.holes[0].vy = -speed;

        scene.holes[1] = BlackHoleInstance{};
        scene.holes[1].params.mass = m;
        scene.holes[1].x = separation / 2.0;
        scene.holes[1].vy = speed;

        for (int i = 0; i < 2; ++i) {
            applyIscoDefault(scene.holes[i].disk, scene.holes[i].params);
            scene.holes[i].disk.outerRadius = 6.0; // keep each hole's disk well inside their mutual separation
        }
        return;
    }

    // count == 3: equal masses at an equilateral triangle's vertices.
    // Circular 3-body orbit speed v = sqrt(m/side) (see DESIGN.md /
    // git history for the derivation from the three-body force balance).
    const Real m = 1.0 / 3.0;
    const Real side = 16.0;
    const Real circumradius = side / std::sqrt(3.0);
    const Real speed = std::sqrt(m / side);

    for (int i = 0; i < 3; ++i) {
        const Real angle = 2.0 * 3.14159265358979323846 * i / 3.0 + 3.14159265358979323846 / 2.0;
        scene.holes[i] = BlackHoleInstance{};
        scene.holes[i].params.mass = m;
        scene.holes[i].x = circumradius * std::cos(angle);
        scene.holes[i].y = circumradius * std::sin(angle);
        // Tangential velocity, perpendicular to the radius vector.
        scene.holes[i].vx = -speed * std::sin(angle);
        scene.holes[i].vy = speed * std::cos(angle);
        applyIscoDefault(scene.holes[i].disk, scene.holes[i].params);
        scene.holes[i].disk.outerRadius = 4.0;
    }
}

// Semi-implicit Euler N-body update with softening (avoids a blow-up if two
// holes' centers pass very close to each other -- their *horizons* aren't
// modeled as colliding/merging, this is only about keeping the orbital
// trajectory well-behaved).
inline void updateOrbits(Scene& scene, Real dt) {
    if (scene.count < 2) return;

    Real ax[kMaxBlackHoles] = {0}, ay[kMaxBlackHoles] = {0}, az[kMaxBlackHoles] = {0};
    constexpr Real kSoftening = 1.0;
    for (int i = 0; i < scene.count; ++i) {
        for (int j = 0; j < scene.count; ++j) {
            if (i == j) continue;
            const Real dx = scene.holes[j].x - scene.holes[i].x;
            const Real dy = scene.holes[j].y - scene.holes[i].y;
            const Real dz = scene.holes[j].z - scene.holes[i].z;
            const Real dist2 = dx * dx + dy * dy + dz * dz + kSoftening * kSoftening;
            const Real invDist3 = 1.0 / (dist2 * std::sqrt(dist2));
            const Real a = scene.holes[j].params.mass * invDist3;
            ax[i] += a * dx;
            ay[i] += a * dy;
            az[i] += a * dz;
        }
    }
    for (int i = 0; i < scene.count; ++i) {
        scene.holes[i].vx += ax[i] * dt;
        scene.holes[i].vy += ay[i] * dt;
        scene.holes[i].vz += az[i] * dt;
    }
    for (int i = 0; i < scene.count; ++i) {
        scene.holes[i].x += scene.holes[i].vx * dt;
        scene.holes[i].y += scene.holes[i].vy * dt;
        scene.holes[i].z += scene.holes[i].vz * dt;
    }
}

} // namespace bh
