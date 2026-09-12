#include "render/raytracer.cuh"

#include "integrator/rkf45.hpp"
#include "metric/geodesic.hpp"
#include "render/background.cuh"

namespace bh {
namespace {

// Perf-pass tuning constants (see DESIGN.md section 12 for the measurement
// that motivated adaptive stepping over the original fixed-step heuristic).
constexpr Real kEscapeRadius = 60.0;
constexpr int kMaxSteps = 1000;    // accepted steps; adaptive stepping needs far fewer than the old fixed 4000
constexpr Real kStepScale = 0.05;  // initial step guess = kStepScale * r
constexpr Real kMinStep = 1e-5;
constexpr Real kMaxStep = 3.0;
constexpr Real kRelTolerance = 1e-8; // error tolerance, scaled by distance from the hole

__global__ void raytraceKernel(unsigned char* rgba, int width, int height,
                                RenderCameraParams cam, BlackHoleParams bhParams) {
    const int px = blockIdx.x * blockDim.x + threadIdx.x;
    const int py = blockIdx.y * blockDim.y + threadIdx.y;
    if (px >= width || py >= height) {
        return;
    }

    // Screen coords in [-1,1] scaled by FOV/aspect; y flipped so pixel row 0
    // (top of the image) is +y in camera space.
    const Real ndcX = (2.0 * (px + 0.5) / width - 1.0) * cam.tanHalfFov * cam.aspect;
    const Real ndcY = (1.0 - 2.0 * (py + 0.5) / height) * cam.tanHalfFov;

    Real nx = ndcX, ny = ndcY, nz = 1.0;
    const Real invLen = 1.0 / sqrt(nx * nx + ny * ny + nz * nz);
    nx *= invLen; ny *= invLen; nz *= invLen;

    // p^mu = e0^mu + nx*e1^mu + ny*e2^mu + nz*e3^mu is exactly null by
    // construction (e0 timelike unit, e1..e3 orthonormal spacelike, nx^2+
    // ny^2+nz^2=1) -- see scene/camera.hpp. We only ever need the covariant
    // form, which is this same linear combination of the tetrad's already-
    // lowered components.
    GeodesicState s{};
    s.t = 0.0;
    s.x = cam.camX; s.y = cam.camY; s.z = cam.camZ;
    s.pt = cam.e0t + nx * cam.e1t + ny * cam.e2t + nz * cam.e3t;
    s.px = cam.e0x + nx * cam.e1x + ny * cam.e2x + nz * cam.e3x;
    s.py = cam.e0y + nx * cam.e1y + ny * cam.e2y + nz * cam.e3y;
    s.pz = cam.e0z + nx * cam.e1z + ny * cam.e2z + nz * cam.e3z;

    const Real rHorizon = outerHorizonRadius(bhParams);

    Real h = kStepScale * kerrSchildRadius(s.x, s.y, s.z, bhParams.spin);
    if (h < kMinStep) h = kMinStep;
    if (h > kMaxStep) h = kMaxStep;

    bool captured = false;
    bool escaped = false;
    for (int i = 0; i < kMaxSteps; ++i) {
        const Real r = kerrSchildRadius(s.x, s.y, s.z, bhParams.spin);
        if (r <= rHorizon * 1.001) { captured = true; break; }
        if (r >= kEscapeRadius) { escaped = true; break; }

        const Real tol = kRelTolerance * (r > 1.0 ? r : 1.0);
        s = adaptiveStep(s, h, tol, kMinStep, kMaxStep,
                          [&](const GeodesicState& st) { return geodesicRHS(st, bhParams); });
    }
    // Exhausting the step budget only happens to rays lingering near the
    // photon sphere; overwhelmingly those fall in eventually, so treat this
    // the same as capture rather than leaving a stray escaped-looking pixel.
    if (!captured && !escaped) {
        captured = true;
    }

    Vec3 color(0.0, 0.0, 0.0);
    if (!captured) {
        // Far from the hole (escape radius = 60M, f ~ 2M/r ~ 3%) spacetime
        // is close enough to flat that dx^i/dlambda ~= p^i ~= p_i; good
        // enough to pick a background direction, not used for anything
        // quantitative.
        color = sampleBackground(Vec3(s.px, s.py, s.pz));
    }

    const int idx = (py * width + px) * 4;
    auto toByte = [](Real c) -> unsigned char {
        c = c < 0.0 ? 0.0 : (c > 1.0 ? 1.0 : c);
        return static_cast<unsigned char>(c * 255.0);
    };
    rgba[idx + 0] = toByte(color.x);
    rgba[idx + 1] = toByte(color.y);
    rgba[idx + 2] = toByte(color.z);
    rgba[idx + 3] = 255;
}

} // namespace

void renderFrame(unsigned char* d_rgba, int width, int height,
                  const RenderCameraParams& cam, const BlackHoleParams& bh,
                  cudaStream_t stream) {
    const dim3 block(16, 16);
    const dim3 grid((width + block.x - 1) / block.x, (height + block.y - 1) / block.y);
    raytraceKernel<<<grid, block, 0, stream>>>(d_rgba, width, height, cam, bh);
}

} // namespace bh
