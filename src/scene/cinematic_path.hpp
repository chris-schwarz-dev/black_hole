#pragma once

// A scripted camera flythrough, for when interactive controls aren't the
// point -- rendering isn't real-time on this hardware (DESIGN.md sections
// 12-13), so a "smooth" result has to come from computing every frame at
// whatever speed it takes and assembling them afterward, not from playing
// the path back live. See app/main.cpp's cinematic mode (BH_CINEMATIC_DIR)
// and DESIGN.md section 19.
//
// Three phases: hold at a wide establishing distance (the whole disk
// visible) while orbiting once around the hole, then ease into a close
// approach. Uses the disk's own normal (world Z) as the "up" reference for
// the camera basis instead of world Y -- world Y is what the interactive
// FPS camera uses, but a full 360-degree orbit around the disk plane
// necessarily passes through points where world Y would be nearly parallel
// to the view direction (the "poles" of the orbit), which is exactly the
// degenerate case a cross-product-based camera basis can't handle. Z is
// never parallel to a view direction that's dominated by in-plane (X,Y)
// components, which every point on a low-inclination orbit is by
// construction. As a bonus this also means the disk reads as horizontal on
// screen throughout the whole orbit with no separate roll correction
// needed (see DESIGN.md section 17/18 for why the interactive camera needs
// one).

#include "math/vec3.hpp"
#include "scene/camera.hpp"
#include "scene/scene.hpp"

#include <cmath>

namespace bh {

struct CinematicPath {
    Real wideDistance = 60.0;
    Real closeDistance = 25.0;
    // Inclination sweeps smoothly between these over the orbit (one full
    // low-high-low cycle per orbit, so it's back at inclinationLowRadians
    // when the zoom phase starts) instead of staying fixed. Since Kerr is
    // exactly axisymmetric, a fixed-inclination orbit can never show the
    // shadow's own shape changing (a spinning hole's D-shaped asymmetry
    // always looks the same relative to the current viewpoint) -- only
    // *inclination* reveals that, sweeping from near edge-on (shadow most
    // asymmetric, disk most edge-on) to more face-on (shadow rounder, disk
    // opening up) and back.
    Real inclinationLowRadians = 0.175;  // ~10 degrees
    Real inclinationHighRadians = 1.134; // ~65 degrees
    Real orbitSeconds = 12.0;
    Real zoomSeconds = 6.0;

    Real totalSeconds() const { return orbitSeconds + zoomSeconds; }

    // Builds a path sized to the given scene: wide enough to see hole 0's
    // whole disk from the chosen FOV, closing in to a fixed multiple of its
    // horizon radius so the final shot is comparably dramatic regardless of
    // mass/spin.
    static CinematicPath forScene(const Scene& scene, Real verticalFovRadians) {
        CinematicPath path;
        if (scene.count > 0) {
            const BlackHoleInstance& h0 = scene.holes[0];
            const Real margin = 1.2;
            path.wideDistance = (h0.disk.outerRadius / std::tan(verticalFovRadians * 0.5)) * margin;
            path.closeDistance = outerHorizonRadius(h0.params) * 15.0;
            if (path.closeDistance > path.wideDistance * 0.6) {
                path.closeDistance = path.wideDistance * 0.6; // always a real zoom-in, never a zoom-out
            }
        }
        return path;
    }

    // t in [0, totalSeconds()]. Orbits around the origin (assumes hole 0 --
    // or the scene's overall center of interest -- sits there, true for
    // every default scene in scene/scene_setup.hpp).
    void evaluate(Real t, Camera& cam) const {
        Real azimuth, distance, inclination;
        if (t < orbitSeconds) {
            const Real orbitT = t / orbitSeconds;
            azimuth = 2.0 * kPi * orbitT;
            distance = wideDistance;
            // One low-high-low cycle per orbit: 0 at start/end, 1 at the midpoint.
            const Real sweep = 0.5 - 0.5 * std::cos(2.0 * kPi * orbitT);
            inclination = inclinationLowRadians + (inclinationHighRadians - inclinationLowRadians) * sweep;
        } else {
            azimuth = 2.0 * kPi; // hold heading; only distance changes from here
            Real zt = (t - orbitSeconds) / zoomSeconds;
            zt = zt < 0.0 ? 0.0 : (zt > 1.0 ? 1.0 : zt);
            const Real ease = zt * zt * (3.0 - 2.0 * zt); // smoothstep
            distance = wideDistance + (closeDistance - wideDistance) * ease;
            inclination = inclinationLowRadians; // back where the orbit ended; hold for the close approach
        }

        const Real ci = std::cos(inclination), si = std::sin(inclination);
        const Vec3 position(distance * ci * std::cos(azimuth), distance * ci * std::sin(azimuth), distance * si);

        const Vec3 forward = (position * -1.0).normalized();
        const Vec3 zUp(0, 0, 1); // the disk's own normal -- see the class comment
        const Vec3 right = forward.cross(zUp).normalized();
        const Vec3 up = right.cross(forward).normalized();

        cam.position = position;
        cam.forward = forward;
        cam.right = right;
        cam.up = up;
    }

private:
    static constexpr Real kPi = 3.14159265358979323846;
};

} // namespace bh
