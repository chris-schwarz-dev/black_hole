#pragma once

#include "common.hpp"
#include "metric/kerr_schild.hpp"
#include "scene/physics_toggles.hpp"
#include "scene/planet.hpp"
#include "scene/scene.hpp"

#include <cuda_runtime.h>

namespace bh {

// Everything the render kernel needs about the camera for one frame, in the
// covariant-tetrad form described in scene/camera.hpp. Built once per frame
// on the host; every pixel reuses it.
struct RenderCameraParams {
    Real camX, camY, camZ;
    Real e0t, e0x, e0y, e0z;
    Real e1t, e1x, e1y, e1z; // right
    Real e2t, e2x, e2y, e2z; // up
    Real e3t, e3x, e3y, e3z; // forward
    Real tanHalfFov;
    Real aspect; // width / height
};

// Background sky settings (render/background.cuh, DESIGN.md section 22).
// Brightness model: a magnitude-0 star contributes total pixel value
// `exposure` (spread over its ~1px image), and the Milky Way layer is in
// the same flux units, calibrated against catalog stars -- times
// milkyWayGain, a deliberate "long exposure" stretch: at the true ratio the
// Milky Way is barely visible next to the stars, exactly as to the naked eye.
// Exposure is defined against a reference pixel of (2 tan(fov/2) / 1080)^2
// steradians, so the look doesn't change with window size or dynamic
// resolution; zooming in (narrower FOV) dims the diffuse light relative to
// the stars, like a real camera.
struct SkyParams {
    cudaTextureObject_t milkyWay = 0; // 0 = no texture loaded (stars only)
    float exposure = 40.0f;
    float milkyWayGain = 6.0f;
    float starPsfPixels = 0.6f; // Gaussian sigma of a star image, in pixels
    bool stars = true;
};

void renderFrame(unsigned char* d_rgba, int width, int height,
                  const RenderCameraParams& cam, const Scene& scene, const PlanetSystem& planets,
                  const PhysicsToggles& toggles, const SkyParams& sky, cudaStream_t stream);

} // namespace bh
