#include "render/raytracer.cuh"

#include "integrator/rkf45.hpp"
#include "metric/geodesic.hpp"
#include "render/background.cuh"
#include "render/disk_shading.cuh"

namespace bh {
namespace {

// Perf-pass tuning constants (see DESIGN.md section 12 for the measurement
// that motivated adaptive stepping over the original fixed-step heuristic).
// Was 60 through Phase 1, sized for that era's much smaller default disk.
// Framing the current default disk (outer radius = 10x ISCO, scene/disk.hpp)
// needs a camera further out than that -- and a camera beyond kEscapeRadius
// at frame start made every ray "escape" instantly with zero integration
// (found by an oddly-instant render while diagnosing disk color, not by
// inspection -- worth remembering that a render finishing suspiciously fast
// usually means it did less work than intended, not that something got
// faster). 250 comfortably covers the default scene from a well-framed
// camera distance with room to spare.
constexpr Real kEscapeRadius = 250.0;
constexpr int kMaxSteps = 1000;    // accepted steps; adaptive stepping needs far fewer than the old fixed 4000
constexpr Real kStepScale = 0.05;  // initial step guess = kStepScale * r
constexpr Real kMinStep = 1e-5;
constexpr Real kMaxStep = 3.0;
constexpr Real kRelTolerance = 1e-8; // error tolerance, scaled by distance from the nearest hole

// Templated on whether this is the single-hole scene so nvcc compiles two
// separate kernel bodies -- see the comment on singleHoleGeodesicRHS /
// multiHoleGeodesicRHS in metric/geodesic.hpp for why a runtime branch here
// was a real performance trap, not a hypothetical one.
template <bool SingleHole>
__global__ void raytraceKernel(unsigned char* rgba, int width, int height,
                                RenderCameraParams cam, Scene scene, PlanetSystem planets,
                                PhysicsToggles toggles) {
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

    // Everything below is written as `if constexpr (SingleHole) { scalar
    // code touching only scene.holes[0] } else { loop over scene.count }`,
    // matching the SingleHole template split in metric/geodesic.hpp -- see
    // that file's comment on singleHoleGeodesicRHS for the reasoning
    // (defensive GPU practice, not a fix for a measured regression: the
    // regression this was originally chasing turned out to be a flawed
    // benchmark, see DESIGN.md section 12).
    // Unpacked once into plain locals -- see the comment on
    // singleHoleGeodesicRHS in metric/geodesic.hpp for why that matters.
    Real h0x = 0.0, h0y = 0.0, h0z = 0.0, h0mass = 1.0, h0spin = 0.0;
    if constexpr (SingleHole) {
        const BlackHoleInstance& h0 = scene.holes[0];
        h0x = h0.x; h0y = h0.y; h0z = h0.z;
        h0mass = h0.params.mass; h0spin = h0.params.spin;
    }

    Real rHorizon0 = 0.0;
    Real rHorizonMulti[kMaxBlackHoles];
    if constexpr (SingleHole) {
        BlackHoleParams p0; p0.mass = h0mass; p0.spin = h0spin;
        rHorizon0 = outerHorizonRadius(p0);
    } else {
        for (int i = 0; i < scene.count; ++i) {
            rHorizonMulti[i] = outerHorizonRadius(scene.holes[i].params);
        }
    }

    // Initial step guess from the nearest hole's distance.
    Real nearestR;
    if constexpr (SingleHole) {
        nearestR = kerrSchildRadius(s.x - h0x, s.y - h0y, s.z - h0z, h0spin);
    } else {
        nearestR = 1e300;
        for (int i = 0; i < scene.count; ++i) {
            const BlackHoleInstance& hi = scene.holes[i];
            const Real r = kerrSchildRadius(s.x - hi.x, s.y - hi.y, s.z - hi.z, hi.params.spin);
            nearestR = r < nearestR ? r : nearestR;
        }
    }
    Real h = kStepScale * nearestR;
    if (h < kMinStep) h = kMinStep;
    if (h > kMaxStep) h = kMaxStep;

    // For the "light bending off" comparison mode: the initial spatial
    // direction, fixed for the whole ray. In flat spacetime, a covariant
    // spatial momentum component *is* the corresponding velocity component
    // (mostly-plus eta has +1 on the spatial diagonal), so this is exactly
    // "propagate as if spacetime were flat" -- the same approximation
    // already used for the escaped-ray background direction below.
    Real straightDirX = s.px, straightDirY = s.py, straightDirZ = s.pz;
    const Real straightDirLen = sqrt(straightDirX * straightDirX + straightDirY * straightDirY + straightDirZ * straightDirZ);
    if (straightDirLen > 1e-300) {
        straightDirX /= straightDirLen; straightDirY /= straightDirLen; straightDirZ /= straightDirLen;
    }

    bool captured = false;
    bool escaped = false;
    bool hitDisk = false;
    bool hitPlanet = false;
    Vec3 diskColor(0.0, 0.0, 0.0);
    Vec3 planetColor(0.0, 0.0, 0.0);

    for (int i = 0; i < kMaxSteps; ++i) {
        Real minR;
        bool anyCaptured;
        if constexpr (SingleHole) {
            minR = kerrSchildRadius(s.x - h0x, s.y - h0y, s.z - h0z, h0spin);
            anyCaptured = minR <= rHorizon0 * 1.001;
        } else {
            minR = 1e300;
            anyCaptured = false;
            for (int h_i = 0; h_i < scene.count; ++h_i) {
                const BlackHoleInstance& hole = scene.holes[h_i];
                const Real r = kerrSchildRadius(s.x - hole.x, s.y - hole.y, s.z - hole.z, hole.params.spin);
                if (r <= rHorizonMulti[h_i] * 1.001) anyCaptured = true;
                minR = r < minR ? r : minR;
            }
        }
        if (anyCaptured) { captured = true; break; }
        if (minR >= kEscapeRadius) { escaped = true; break; }

        const GeodesicState prev = s;
        if (toggles.bendLight) {
            const Real tol = kRelTolerance * (minR > 1.0 ? minR : 1.0);
            s = adaptiveStep(s, h, tol, kMinStep, kMaxStep, [&](const GeodesicState& st) {
                if constexpr (SingleHole) {
                    return singleHoleGeodesicRHS(st, h0x, h0y, h0z, h0mass, h0spin);
                } else {
                    return multiHoleGeodesicRHS(st, scene);
                }
            });
        } else {
            // Straight line: the horizon/disk are still geometrically
            // present (so there's still a shadow silhouette and a disk to
            // hit), but nothing bends -- no photon ring, no background
            // distortion, a plain circular silhouette instead of the
            // lensed shadow. p_t,p_x,p_y,p_z stay constant (no force).
            s.x += straightDirX * h;
            s.y += straightDirY * h;
            s.z += straightDirZ * h;
            s.t += h;
        }

        // Planet hit: closest approach of this step's segment [prev,s] to
        // each alive planet's current center. Checked before the disk so a
        // planet passing in front of the disk (from the camera's point of
        // view along this bent ray) occludes it, which is the physically
        // sensible default for a solid opaque body.
        //
        // A planet near capture is rendered as an ellipsoid stretched along
        // the direction toward its nearest hole (Planet::stretchFactor,
        // computed host-side in scene/planet.hpp) -- a cheap approximate
        // stand-in for tidal disruption/spaghettification, done by scaling
        // down the radial component of the hit test's offset vector before
        // measuring it against the sphere radius (equivalent to testing
        // against an ellipsoid without ever building one explicitly).
        {
            const Real segX = s.x - prev.x, segY = s.y - prev.y, segZ = s.z - prev.z;
            const Real segLen2 = segX * segX + segY * segY + segZ * segZ;
            for (int pi = 0; pi < planets.count; ++pi) {
                const Planet& pl = planets.planets[pi];
                if (!pl.alive) continue;
                Real t = 0.0;
                if (segLen2 > 1e-12) {
                    const Real toPX = pl.state.x - prev.x, toPY = pl.state.y - prev.y, toPZ = pl.state.z - prev.z;
                    t = (toPX * segX + toPY * segY + toPZ * segZ) / segLen2;
                    t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
                }
                const Real cx = prev.x + t * segX, cy = prev.y + t * segY, cz = prev.z + t * segZ;
                const Real dx = cx - pl.state.x, dy = cy - pl.state.y, dz = cz - pl.state.z;

                Real testDx = dx, testDy = dy, testDz = dz;
                if (pl.stretchFactor > 1.0) {
                    const BlackHoleInstance& nh = scene.holes[pl.nearestHole];
                    Vec3 radial = Vec3(pl.state.x - nh.x, pl.state.y - nh.y, pl.state.z - nh.z).normalized();
                    const Real radialComp = dx * radial.x + dy * radial.y + dz * radial.z;
                    const Real invStretch = 1.0 / pl.stretchFactor;
                    // Shrink the radial component by the stretch factor
                    // before testing against the plain sphere radius --
                    // equivalent to the true offset needing to be that much
                    // further out along the radial axis to count as a miss.
                    testDx = dx - radialComp * radial.x + radialComp * radial.x * invStretch;
                    testDy = dy - radialComp * radial.y + radialComp * radial.y * invStretch;
                    testDz = dz - radialComp * radial.z + radialComp * radial.z * invStretch;
                }

                if (testDx * testDx + testDy * testDy + testDz * testDz <= pl.radius * pl.radius) {
                    const Vec3 normal = Vec3(dx, dy, dz).normalized();
                    const Vec3 rayDir = Vec3(segX, segY, segZ).normalized();
                    Real diffuse = -normal.dot(rayDir);
                    diffuse = diffuse < 0.15 ? 0.15 : diffuse; // small ambient floor
                    planetColor = pl.color * diffuse;
                    hitPlanet = true;
                    break;
                }
            }
            if (hitPlanet) break;
        }

        // Disk-plane crossing: every hole's disk lives in the shared z=0
        // plane (see scene/scene.hpp), so one crossing check covers all of
        // them; which (if any) hole's annulus the crossing point falls
        // into is checked per-hole. The ray can cross this plane more than
        // once over its whole path (strong lensing wraps disk images
        // above/below a shadow -- the photon-ring structure), but once
        // *this* ray hits an opaque disk we stop, exactly like a horizon
        // capture. Different pixels crossing at different points along
        // their own paths is what produces the higher-order images, no
        // extra bookkeeping needed.
        if (prev.z * s.z < 0.0) {
            const Real tFrac = prev.z / (prev.z - s.z); // in (0,1)
            const Real xc = prev.x + tFrac * (s.x - prev.x);
            const Real yc = prev.y + tFrac * (s.y - prev.y);
            if constexpr (SingleHole) {
                const BlackHoleInstance& h0 = scene.holes[0];
                const Real lx = xc - h0.x, ly = yc - h0.y;
                const Real rc = kerrSchildRadius(lx, ly, 0.0, h0.params.spin);
                if (h0.diskEnabled && rc >= h0.disk.innerRadius && rc <= h0.disk.outerRadius) {
                    const Real ptc = prev.pt + tFrac * (s.pt - prev.pt);
                    const Real pxc = prev.px + tFrac * (s.px - prev.px);
                    const Real pyc = prev.py + tFrac * (s.py - prev.py);
                    const Real pzc = prev.pz + tFrac * (s.pz - prev.pz);
                    diskColor = shadeDisk(lx, ly, rc, h0.params, h0.disk, toggles, ptc, pxc, pyc, pzc);
                    hitDisk = true;
                } else if (tryShadeIscoMarker(rc, h0.disk, diskColor)) {
                    hitDisk = true;
                }
            } else {
                for (int h_i = 0; h_i < scene.count; ++h_i) {
                    const BlackHoleInstance& hole = scene.holes[h_i];
                    const Real lx = xc - hole.x, ly = yc - hole.y;
                    const Real rc = kerrSchildRadius(lx, ly, 0.0, hole.params.spin);
                    if (hole.diskEnabled && rc >= hole.disk.innerRadius && rc <= hole.disk.outerRadius) {
                        const Real ptc = prev.pt + tFrac * (s.pt - prev.pt);
                        const Real pxc = prev.px + tFrac * (s.px - prev.px);
                        const Real pyc = prev.py + tFrac * (s.py - prev.py);
                        const Real pzc = prev.pz + tFrac * (s.pz - prev.pz);
                        diskColor = shadeDisk(lx, ly, rc, hole.params, hole.disk, toggles, ptc, pxc, pyc, pzc);
                        hitDisk = true;
                        break;
                    } else if (tryShadeIscoMarker(rc, hole.disk, diskColor)) {
                        hitDisk = true;
                        break;
                    }
                }
            }
            if (hitDisk) break;
        }
    }
    // Exhausting the step budget only happens to rays lingering near a
    // photon sphere; overwhelmingly those fall in eventually, so treat this
    // the same as capture rather than leaving a stray escaped-looking pixel.
    if (!captured && !escaped && !hitDisk && !hitPlanet) {
        captured = true;
    }

    Vec3 color(0.0, 0.0, 0.0);
    if (hitPlanet) {
        color = planetColor;
    } else if (hitDisk) {
        color = diskColor;
    } else if (!captured) {
        // Far from every hole (escape radius = 60M, f ~ 2M/r ~ 3%)
        // spacetime is close enough to flat that dx^i/dlambda ~= p^i ~=
        // p_i; good enough to pick a background direction, not used for
        // anything quantitative.
        color = sampleBackground(Vec3(s.px, s.py, s.pz));
    }

    // Tone-map on luminance and rescale all three channels by the same
    // factor, rather than compressing R/G/B independently. Per-channel
    // Reinhard was quietly desaturating everything bright -- three channels
    // each getting their own nonlinear squash pulls a saturated color
    // toward gray exactly where it's brightest (the hottest, most
    // interesting part of the disk). Scaling uniformly preserves hue/chroma
    // and only compresses brightness, which is all tone mapping is
    // supposed to do.
    color.x = color.x < 0.0 ? 0.0 : color.x;
    color.y = color.y < 0.0 ? 0.0 : color.y;
    color.z = color.z < 0.0 ? 0.0 : color.z;
    const Real luminance = 0.2126 * color.x + 0.7152 * color.y + 0.0722 * color.z;
    Real toneScale = 1.0;
    if (luminance > 1e-8) {
        const Real tonedLuminance = luminance / (1.0 + luminance); // Reinhard
        toneScale = tonedLuminance / luminance;
    }
    const Vec3 toned = color * toneScale;

    const int idx = (py * width + px) * 4;
    auto toByte = [](Real c) -> unsigned char {
        c = c < 0.0 ? 0.0 : (c > 1.0 ? 1.0 : c);
        c = pow(c, 1.0 / 2.2); // linear light -> gamma-encoded for display
        return static_cast<unsigned char>(c * 255.0 + 0.5);
    };
    rgba[idx + 0] = toByte(toned.x);
    rgba[idx + 1] = toByte(toned.y);
    rgba[idx + 2] = toByte(toned.z);
    rgba[idx + 3] = 255;
}

} // namespace

void renderFrame(unsigned char* d_rgba, int width, int height,
                  const RenderCameraParams& cam, const Scene& scene, const PlanetSystem& planets,
                  const PhysicsToggles& toggles, cudaStream_t stream) {
    const dim3 block(16, 16);
    const dim3 grid((width + block.x - 1) / block.x, (height + block.y - 1) / block.y);
    if (scene.count <= 1) {
        raytraceKernel<true><<<grid, block, 0, stream>>>(d_rgba, width, height, cam, scene, planets, toggles);
    } else {
        raytraceKernel<false><<<grid, block, 0, stream>>>(d_rgba, width, height, cam, scene, planets, toggles);
    }
}

} // namespace bh
