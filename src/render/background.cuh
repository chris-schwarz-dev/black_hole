#pragma once

// Background for rays that escape to infinity: two layers on one physical
// brightness scale (DESIGN.md section 22).
//
// 1. Point stars from the HYG catalog (render/star_catalog_data.cuh,
//    CC BY-SA 4.0 -- see the license note there), positioned by real
//    RA/Dec and colored from each star's B-V index through the same
//    blackbody code the accretion disk uses. Each star is a unit-flux
//    Gaussian of ~1 pixel in *screen* space. The per-pixel sky footprint
//    (the Jacobian of escaped direction w.r.t. pixel position, estimated
//    by the composite kernel from neighboring pixels) maps a star's sky
//    offset into screen pixels, so a star stays point-like when unlensed,
//    gets brighter where lensing magnifies (flux x magnification), and
//    stretches into arcs along the Einstein ring where the mapping is
//    strongly anisotropic -- all from the same evaluation, no special cases.
//
// 2. The diffuse Milky Way from NASA SVS "Deep Star Maps 2020" (the layer
//    with every Hipparcos/Tycho star removed -- render/sky_texture.hpp,
//    tools/fetch_milkyway.py). Stored as radiance in "magnitude-0 star flux
//    per steradian", calibrated against catalog stars, and sampled with
//    explicit gradients from the same footprint so trilinear/anisotropic
//    filtering picks the right mip level even where lensing squeezes a lot
//    of sky into one pixel. Lensing conserves surface brightness, so this
//    layer needs no magnification factor.
//
// Directions here are equatorial (ICRS): x -> RA 0h, y -> RA 6h, z -> north
// celestial pole. See worldToEquatorial() for the mapping from render space.
// Device-only -- included from the render kernel translation unit.

#include "math/vec3.hpp"
#include "render/blackbody.cuh"
#include "render/raytracer.cuh"
#include "render/star_catalog_data.cuh"

namespace bh {

namespace sky_detail {

constexpr Real kPi = 3.14159265358979323846;
constexpr Real kThetaBin = kPi / kStarThetaBins;
constexpr Real kPhiBin = 2.0 * kPi / kStarPhiBins;

// Upper bound on the star search radius (radians, ~1.7 deg). Only reached
// where lensing squeezes many degrees of sky into one pixel (a thin band
// hugging the shadow); stars beyond it are skipped there, and the Milky
// Way texture's coarse mip levels still carry that region's average light.
constexpr Real kMaxSearchRadius = 0.03;
// Magnification cap: right at the critical curve a point source's
// magnification formally diverges. Real stars have finite size, and an
// uncapped value would just paint single blown-out pixels.
constexpr Real kMaxMagnification = 100.0;
// Star halo: width relative to the core and share of the total flux.
constexpr Real kHaloScale = 4.0;
constexpr Real kHaloFraction = 0.1;

__device__ inline Vec3 starColor(Real bv) {
    // Unit *luminance* (not unit max channel), so flux maps to perceived
    // brightness the same way for red and blue stars.
    const Vec3 c = blackbodyColor(bvToKelvin(bv));
    const Real lum = 0.2126 * c.x + 0.7152 * c.y + 0.0722 * c.z;
    return lum > 1e-6 ? c * (1.0 / lum) : c;
}

} // namespace sky_detail

// Render space -> equatorial. The sky's north pole is render +Y (as before),
// but the old mapping (phi = atan2(z, x)) was an axis *swap*, i.e. a
// reflection -- the whole sky was mirror-imaged. Render space is right-
// handed (camera right = forward x up), so a proper rotation is
// eq = (X, -Z, Y).
__device__ inline Vec3 worldToEquatorial(const Vec3& w) { return Vec3(w.x, -w.z, w.y); }

// d: unit escape direction; jx, jy: change of that direction per one-pixel
// step in screen x and y (tangent vectors). omegaRef: reference pixel solid
// angle the exposure is defined against; omegaFlat: this pixel's solid
// angle without lensing (for capping magnification).
__device__ inline Vec3 sampleStars(const Vec3& d, const Vec3& jx, const Vec3& jy,
                                   Real omegaRef, Real omegaFlat, const SkyParams& sky) {
    using namespace sky_detail;

    // Gram matrix of the footprint; sqrt(det) = sky solid angle per pixel.
    Real a11 = jx.dot(jx), a12 = jx.dot(jy), a22 = jy.dot(jy);
    const Real omegaSky = sqrt(fmax(a11 * a22 - a12 * a12, 0.0));
    // Brightness factor: flux x magnification / pixel area, relative to the
    // reference pixel (= omegaRef / omegaSky), magnification capped.
    const Real gain = omegaRef / fmax(omegaSky, omegaFlat / kMaxMagnification);

    // Regularize before inverting: where lensing collapses one direction
    // the Gram matrix is near-singular.
    const Real eps = 1e-6 * (a11 + a22) + 1e-30;
    a11 += eps;
    a22 += eps;
    const Real invDet = 1.0 / (a11 * a22 - a12 * a12);

    // Star image profile: a sharp core plus a faint wide halo, each a
    // normalized Gaussian, mixed to unit total flux. The halo is what real
    // optics (and eyes) do to bright point sources -- it's invisible on
    // faint stars and gives bright ones a visibly larger, softer glow,
    // instead of every star being the same 1-pixel dot.
    const Real sigma = sky.starPsfPixels;
    const Real haloSigma = sigma * kHaloScale;
    const Real cut = 3.0 * haloSigma;
    const Real cut2 = cut * cut;
    const Real inv2Sigma2 = 1.0 / (2.0 * sigma * sigma);
    const Real inv2Halo2 = 1.0 / (2.0 * haloSigma * haloSigma);
    const Real coreNorm = (1.0 - kHaloFraction) / (2.0 * kPi * sigma * sigma);
    const Real haloNorm = kHaloFraction / (2.0 * kPi * haloSigma * haloSigma);

    // Sky-space search radius covering `cut` pixels in the worst direction.
    Real rs = cut * sqrt(a11 + a22);
    rs = rs > kMaxSearchRadius ? kMaxSearchRadius : rs;
    const Real rs2 = rs * rs;

    const Real theta = acos(fmin(fmax(d.z, -1.0), 1.0));
    Real phi = atan2(d.y, d.x);
    if (phi < 0.0) phi += 2.0 * kPi;

    int t0 = static_cast<int>(floor((theta - rs) / kThetaBin));
    int t1 = static_cast<int>(floor((theta + rs) / kThetaBin));
    t0 = t0 < 0 ? 0 : t0;
    t1 = t1 >= kStarThetaBins ? kStarThetaBins - 1 : t1;

    // Phi half-width in cells: cells get narrower toward the poles, so a
    // fixed +-1 neighborhood (the old code) missed stars there.
    int nPhi = kStarPhiBins; // full ring
    if (theta - rs > 0.0 && theta + rs < kPi) {
        const Real sinMin = fmin(sin(theta - rs), sin(theta + rs));
        const Real sinRs = sin(rs);
        if (sinRs < sinMin) {
            nPhi = static_cast<int>(ceil(asin(sinRs / sinMin) / kPhiBin));
        }
    }
    const bool fullRing = 2 * nPhi + 1 >= kStarPhiBins;
    const int pCenter = static_cast<int>(phi / kPhiBin);

    Vec3 color(0.0, 0.0, 0.0);
    for (int ti = t0; ti <= t1; ++ti) {
        const int pBegin = fullRing ? 0 : pCenter - nPhi;
        const int pEnd = fullRing ? kStarPhiBins - 1 : pCenter + nPhi;
        for (int pp = pBegin; pp <= pEnd; ++pp) {
            int pi = pp % kStarPhiBins;
            if (pi < 0) pi += kStarPhiBins;
            const StarGridCell cell = kStarGrid[ti * kStarPhiBins + pi];
            for (int i = 0; i < cell.count; ++i) {
                const StarEntry& star = kStars[cell.start + i];
                const Vec3 v(star.x - d.x, star.y - d.y, star.z - d.z);
                if (v.dot(v) > rs2) continue;
                // Sky offset -> screen-pixel offset (least squares through
                // the footprint Jacobian).
                const Real bx = v.dot(jx), by = v.dot(jy);
                const Real px = (a22 * bx - a12 * by) * invDet;
                const Real py = (a11 * by - a12 * bx) * invDet;
                const Real dpix2 = px * px + py * py;
                if (dpix2 >= cut2) continue;
                const Real w = star.flux * (coreNorm * exp(-dpix2 * inv2Sigma2) + haloNorm * exp(-dpix2 * inv2Halo2));
                color = color + starColor(star.ci) * w;
            }
        }
    }
    return color * (gain * sky.exposure);
}

__device__ inline Vec3 sampleMilkyWay(const Vec3& d, const Vec3& jx, const Vec3& jy, Real omegaRef,
                                      const SkyParams& sky) {
    using namespace sky_detail;
    if (!sky.milkyWay) return Vec3(0.0, 0.0, 0.0);

    auto toUv = [](const Vec3& dir, Real& u, Real& v) {
        const Vec3 n = dir.normalized();
        Real phi = atan2(n.y, n.x);
        if (phi < 0.0) phi += 2.0 * kPi;
        u = phi / (2.0 * kPi);
        v = acos(fmin(fmax(n.z, -1.0), 1.0)) / kPi;
    };
    Real u, v, ux, vx, uy, vy;
    toUv(d, u, v);
    toUv(d + jx, ux, vx);
    toUv(d + jy, uy, vy);
    Real dux = ux - u, duy = uy - u;
    dux -= rint(dux); // across the RA seam
    duy -= rint(duy);

    const float4 L = tex2DGrad<float4>(sky.milkyWay, static_cast<float>(u), static_cast<float>(v),
                                       make_float2(static_cast<float>(dux), static_cast<float>(vx - v)),
                                       make_float2(static_cast<float>(duy), static_cast<float>(vy - v)));
    const Real scale = sky.exposure * sky.milkyWayGain * omegaRef;
    return Vec3(L.x * scale, L.y * scale, L.z * scale);
}

__device__ inline Vec3 sampleBackground(const Vec3& d, const Vec3& jx, const Vec3& jy,
                                        Real omegaRef, Real omegaFlat, const SkyParams& sky) {
    Vec3 color = sampleMilkyWay(d, jx, jy, omegaRef, sky);
    if (sky.stars) color = color + sampleStars(d, jx, jy, omegaRef, omegaFlat, sky);
    return color;
}

} // namespace bh
