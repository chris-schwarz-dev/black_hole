#pragma once

// Camera + local orthonormal tetrad for a static observer in Kerr-Schild
// coordinates. This runs once per frame on the host (there's only one
// camera position per frame, unlike the per-pixel geodesic marching), so it
// stays plain portable C++ with no CUDA involved at all.

#include "math/vec3.hpp"
#include "metric/kerr_schild.hpp"
#include "metric/multi_black_hole.hpp"
#include "scene/scene.hpp"

#include <cmath>

namespace bh {

struct Camera {
    Vec3 position{0, 0, 25};
    Vec3 forward{0, 0, -1};
    Vec3 up{0, 1, 0};
    Vec3 right{1, 0, 0};
    Real verticalFovRadians = 0.8727; // ~50 degrees
};

// The covariant components (g_{mu nu} e_a^nu) of an orthonormal tetrad for
// a static observer at the camera position: e0 is the observer's 4-velocity,
// e1/e2/e3 correspond to the camera's right/up/forward axes respectively.
// Only the covariant form is kept because it's the only form the render
// kernel actually needs: given contravariant pixel-ray coefficients
// (nx,ny,nz) with nx^2+ny^2+nz^2=1, the ray's initial covariant momentum is
// just p_mu = e0_mu + nx*e1_mu + ny*e2_mu + nz*e3_mu -- no per-pixel metric
// evaluation required, because e_a^mu e_b^nu g_{mu nu} = eta_{ab} is exactly
// what "orthonormal tetrad" means.
struct CameraTetrad {
    Real e0t, e0x, e0y, e0z;
    Real e1t, e1x, e1y, e1z; // right
    Real e2t, e2x, e2y, e2z; // up
    Real e3t, e3x, e3y, e3z; // forward
};

namespace detail {

inline void lowerIndex(const Metric4& g, Real vt, Real vx, Real vy, Real vz,
                        Real& ot, Real& ox, Real& oy, Real& oz) {
    ot = g.tt * vt + g.tx * vx + g.ty * vy + g.tz * vz;
    ox = g.tx * vt + g.xx * vx + g.xy * vy + g.xz * vz;
    oy = g.ty * vt + g.xy * vx + g.yy * vy + g.yz * vz;
    oz = g.tz * vt + g.xz * vx + g.yz * vy + g.zz * vz;
}

// g_{mu nu} a^mu b^nu for two contravariant 4-vectors.
inline Real innerProduct(const Metric4& g, Real at, Real ax, Real ay, Real az,
                          Real bt, Real bx, Real by, Real bz) {
    Real ot, ox, oy, oz;
    lowerIndex(g, bt, bx, by, bz, ot, ox, oy, oz);
    return at * ot + ax * ox + ay * oy + az * oz;
}

} // namespace detail

// A static observer (zero coordinate angular velocity) only exists outside
// every hole's ergosphere; every camera position used so far is far enough
// out that this holds. A flythrough that dips inside an ergosphere is
// future work (it would need a "locally non-rotating frame" tetrad
// instead). Uses the general scene metric (metric/multi_black_hole.hpp)
// regardless of hole count -- this runs once per frame on the host, so the
// single-hole fast path's extra complexity isn't worth it here.
inline CameraTetrad computeStaticTetrad(const Camera& cam, const Scene& scene) {
    const Real x = cam.position.x, y = cam.position.y, z = cam.position.z;
    const Metric4 g = sceneCovariantMetric(x, y, z, scene);

    // e0: static observer, u^mu = (1/sqrt(-g_tt), 0, 0, 0).
    const Real u_t = 1.0 / std::sqrt(-g.tt);
    const Real e0[4] = {u_t, 0.0, 0.0, 0.0};

    // Candidate spatial vectors: pure coordinate-basis directions along the
    // camera's right/up/forward axes (zero time component to start).
    Real v[3][4] = {
        {0.0, cam.right.x, cam.right.y, cam.right.z},
        {0.0, cam.up.x, cam.up.y, cam.up.z},
        {0.0, cam.forward.x, cam.forward.y, cam.forward.z},
    };

    // Gram-Schmidt against e0 (timelike, <e0,e0> = -1): remove the
    // component along e0 by *adding* <v,e0>*e0 (projection coefficient for
    // a timelike unit vector carries a minus sign relative to the usual
    // spacelike formula).
    for (auto& vi : v) {
        const Real ip = detail::innerProduct(g, vi[0], vi[1], vi[2], vi[3], e0[0], e0[1], e0[2], e0[3]);
        for (int k = 0; k < 4; ++k) vi[k] += ip * e0[k];
    }

    // Gram-Schmidt among the (now spacelike) v's, normalizing as we go.
    Real e[3][4];
    for (int i = 0; i < 3; ++i) {
        Real w[4] = {v[i][0], v[i][1], v[i][2], v[i][3]};
        for (int j = 0; j < i; ++j) {
            const Real ip = detail::innerProduct(g, w[0], w[1], w[2], w[3], e[j][0], e[j][1], e[j][2], e[j][3]);
            for (int k = 0; k < 4; ++k) w[k] -= ip * e[j][k];
        }
        const Real norm2 = detail::innerProduct(g, w[0], w[1], w[2], w[3], w[0], w[1], w[2], w[3]);
        const Real invNorm = 1.0 / std::sqrt(norm2 > 0.0 ? norm2 : 1e-300);
        for (int k = 0; k < 4; ++k) e[i][k] = w[k] * invNorm;
    }

    CameraTetrad t{};
    Real ot, ox, oy, oz;
    detail::lowerIndex(g, e0[0], e0[1], e0[2], e0[3], ot, ox, oy, oz);
    t.e0t = ot; t.e0x = ox; t.e0y = oy; t.e0z = oz;
    detail::lowerIndex(g, e[0][0], e[0][1], e[0][2], e[0][3], ot, ox, oy, oz);
    t.e1t = ot; t.e1x = ox; t.e1y = oy; t.e1z = oz;
    detail::lowerIndex(g, e[1][0], e[1][1], e[1][2], e[1][3], ot, ox, oy, oz);
    t.e2t = ot; t.e2x = ox; t.e2y = oy; t.e2z = oz;
    detail::lowerIndex(g, e[2][0], e[2][1], e[2][2], e[2][3], ot, ox, oy, oz);
    t.e3t = ot; t.e3x = ox; t.e3y = oy; t.e3z = oz;
    return t;
}

} // namespace bh
