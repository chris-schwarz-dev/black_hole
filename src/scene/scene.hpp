#pragma once

// A scene is 1-3 black holes (DESIGN.md section 3: "one or more (2-3) black
// holes", superposition approximation), each optionally with its own
// accretion disk. Fixed-size array rather than a dynamic container -- this
// struct is passed by value into CUDA kernels, and 3 is the whole point's
// stated scope, not an arbitrary cap waiting to be lifted.
//
// Simplification, documented rather than accidental: every hole's spin axis
// is world-Z, and every hole (and its disk) lies in the shared z=0 plane.
// A physically general multi-Kerr spacetime would let each hole spin about
// its own arbitrary axis; that's real future work, not implemented here.

#include "metric/kerr_schild.hpp"
#include "scene/disk.hpp"

namespace bh {

constexpr int kMaxBlackHoles = 3;

struct BlackHoleInstance {
    BlackHoleParams params;
    Real x = 0.0, y = 0.0, z = 0.0;    // position (z should be 0 -- see the shared-plane note above)
    Real vx = 0.0, vy = 0.0, vz = 0.0; // velocity, only used if orbital dynamics are enabled
    DiskParams disk;
    bool diskEnabled = true;
};

struct Scene {
    BlackHoleInstance holes[kMaxBlackHoles];
    int count = 1;
};

} // namespace bh
