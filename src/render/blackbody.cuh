#pragma once

// Approximate blackbody color as a function of temperature in Kelvin.
// Classic polynomial fit to the Planckian locus (the "Tanner Helland" /
// Neil Bartlett approximation that's been passed around the graphics
// community for years) -- no lookup textures, matches the "no external
// assets" constraint from DESIGN.md. Valid roughly over 1000K-40000K,
// clamped outside that range. Device-only (called from the render kernel
// while shading the disk).

#include "math/vec3.hpp"

namespace bh {

__device__ inline Vec3 blackbodyColor(Real kelvin) {
    Real temp = kelvin / 100.0;
    temp = temp < 10.0 ? 10.0 : (temp > 400.0 ? 400.0 : temp);

    Real red, green, blue;

    red = (temp <= 66.0) ? 255.0 : 329.698727446 * pow(temp - 60.0, -0.1332047592);

    green = (temp <= 66.0) ? (99.4708025861 * log(temp) - 161.1195681661)
                           : (288.1221695283 * pow(temp - 60.0, -0.0755148492));

    if (temp >= 66.0) {
        blue = 255.0;
    } else if (temp <= 19.0) {
        blue = 0.0;
    } else {
        blue = 138.5177312231 * log(temp - 10.0) - 305.0447927307;
    }

    red = red < 0.0 ? 0.0 : (red > 255.0 ? 255.0 : red);
    green = green < 0.0 ? 0.0 : (green > 255.0 ? 255.0 : green);
    blue = blue < 0.0 ? 0.0 : (blue > 255.0 ? 255.0 : blue);

    return Vec3(red / 255.0, green / 255.0, blue / 255.0);
}

// B-V color index (the standard astronomical measure of a star's color,
// available for essentially every cataloged star) to an effective
// temperature in Kelvin, via Ballesteros' formula (Ballesteros 2012, "New
// insights into black body radiation"). Lets real star catalog data (B-V,
// no Kelvin given) feed directly into blackbodyColor() above -- the same
// code path used for the accretion disk's temperature-to-color mapping.
__device__ inline Real bvToKelvin(Real bv) {
    return 4600.0 * (1.0 / (0.92 * bv + 1.7) + 1.0 / (0.92 * bv + 0.62));
}

} // namespace bh
