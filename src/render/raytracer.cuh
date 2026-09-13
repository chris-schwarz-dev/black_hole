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

void renderFrame(unsigned char* d_rgba, int width, int height,
                  const RenderCameraParams& cam, const Scene& scene, const PlanetSystem& planets,
                  const PhysicsToggles& toggles, cudaStream_t stream);

} // namespace bh
