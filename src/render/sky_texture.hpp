#pragma once

// Host-side loader for the Milky Way background texture (a .bhsky file
// written by tools/fetch_milkyway.py from NASA SVS "Deep Star Maps 2020").
// Uploads every mip level into a CUDA mipmapped array and exposes a texture
// object with trilinear + anisotropic filtering; the render kernel samples
// it with explicit per-pixel gradients (render/background.cuh), so strongly
// demagnified sky near the shadow is filtered instead of aliasing.
//
// Optional asset: if no file is found the renderer still runs, just with
// the point-star layer on black (see findDefaultSkyTexture()).

#include <cuda_runtime.h>

#include <string>

namespace bh {

class SkyTexture {
public:
    SkyTexture() = default;
    ~SkyTexture();
    SkyTexture(const SkyTexture&) = delete;
    SkyTexture& operator=(const SkyTexture&) = delete;

    // Returns false (with a message on stderr) on any failure; the object
    // then stays empty and texture() returns 0.
    bool load(const std::string& path);

    cudaTextureObject_t texture() const { return tex_; }
    bool loaded() const { return tex_ != 0; }
    int width() const { return width_; }
    int height() const { return height_; }

private:
    cudaMipmappedArray_t mip_ = nullptr;
    cudaTextureObject_t tex_ = 0;
    int width_ = 0, height_ = 0;
};

// BH_SKY_TEXTURE if set (empty string = explicitly none), otherwise the
// largest of assets/milkyway_{16k,8k,4k}.bhsky that exists. Empty if none.
std::string findDefaultSkyTexture();

} // namespace bh
