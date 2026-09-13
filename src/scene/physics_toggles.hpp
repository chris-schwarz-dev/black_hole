#pragma once

// Independent on/off switches for the individual relativistic effects, for
// side-by-side comparison -- e.g. "what does this look like with light
// bending off" or "with only the Doppler part of the disk's redshift".
// Plain data, passed into the render kernel like Scene/PlanetSystem.

namespace bh {

struct PhysicsToggles {
    // Null geodesics bend through curved spacetime (true) vs. travel in
    // straight lines with the horizon/disk still geometrically present but
    // undistorting nothing (false) -- see render/raytracer.cu.
    bool bendLight = true;
    // The two multiplicative factors making up the disk's combined redshift
    // g = g_grav * g_doppler (see render/disk_shading.cuh's RedshiftParts)
    // can be toggled independently. Both also drive relativistic beaming
    // (the g^4 intensity term uses whichever factors are enabled), since
    // beaming and redshift are the same underlying effect showing up in
    // brightness vs. color.
    bool gravRedshift = true;
    bool dopplerRedshift = true;
};

} // namespace bh
