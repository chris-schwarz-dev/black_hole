#include "render/sky_texture.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifndef BH_ASSETS_DIR
#define BH_ASSETS_DIR "assets"
#endif

namespace bh {

namespace {

bool cudaOk(cudaError_t err, const char* what) {
    if (err != cudaSuccess) {
        std::fprintf(stderr, "[black_hole] sky texture: CUDA error during %s: %s\n", what, cudaGetErrorString(err));
        return false;
    }
    return true;
}

bool fileExists(const std::string& path) {
    if (std::FILE* f = std::fopen(path.c_str(), "rb")) {
        std::fclose(f);
        return true;
    }
    return false;
}

} // namespace

SkyTexture::~SkyTexture() {
    if (tex_) cudaDestroyTextureObject(tex_);
    if (mip_) cudaFreeMipmappedArray(mip_);
}

bool SkyTexture::load(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) {
        std::fprintf(stderr, "[black_hole] sky texture: cannot open %s\n", path.c_str());
        return false;
    }
    char magic[8];
    std::uint32_t hdr[4];
    if (std::fread(magic, 1, 8, f) != 8 || std::memcmp(magic, "BHSKY001", 8) != 0 ||
        std::fread(hdr, sizeof(std::uint32_t), 4, f) != 4) {
        std::fprintf(stderr, "[black_hole] sky texture: %s is not a .bhsky file (regenerate with tools/fetch_milkyway.py)\n",
                     path.c_str());
        std::fclose(f);
        return false;
    }
    const unsigned width = hdr[0], height = hdr[1], levels = hdr[2];
    if (width == 0 || height == 0 || levels == 0 || levels > 20) {
        std::fprintf(stderr, "[black_hole] sky texture: bad header in %s\n", path.c_str());
        std::fclose(f);
        return false;
    }

    // Half-float RGBA: the file is RGB, CUDA textures need 1/2/4 channels.
    const cudaChannelFormatDesc desc = cudaCreateChannelDescHalf4();
    if (!cudaOk(cudaMallocMipmappedArray(&mip_, &desc, make_cudaExtent(width, height, 0), levels),
                "cudaMallocMipmappedArray")) {
        std::fclose(f);
        return false;
    }

    std::vector<std::uint16_t> rgb, rgba;
    for (unsigned l = 0; l < levels; ++l) {
        const unsigned w = width >> l ? width >> l : 1;
        const unsigned h = height >> l ? height >> l : 1;
        const size_t texels = static_cast<size_t>(w) * h;
        rgb.resize(texels * 3);
        if (std::fread(rgb.data(), sizeof(std::uint16_t), rgb.size(), f) != rgb.size()) {
            std::fprintf(stderr, "[black_hole] sky texture: %s is truncated (level %u)\n", path.c_str(), l);
            std::fclose(f);
            return false;
        }
        rgba.resize(texels * 4);
        for (size_t i = 0; i < texels; ++i) {
            rgba[i * 4 + 0] = rgb[i * 3 + 0];
            rgba[i * 4 + 1] = rgb[i * 3 + 1];
            rgba[i * 4 + 2] = rgb[i * 3 + 2];
            rgba[i * 4 + 3] = 0;
        }
        cudaArray_t level = nullptr;
        if (!cudaOk(cudaGetMipmappedArrayLevel(&level, mip_, l), "cudaGetMipmappedArrayLevel") ||
            !cudaOk(cudaMemcpy2DToArray(level, 0, 0, rgba.data(), w * 8, w * 8, h, cudaMemcpyHostToDevice),
                    "cudaMemcpy2DToArray")) {
            std::fclose(f);
            return false;
        }
    }
    std::fclose(f);

    cudaResourceDesc res{};
    res.resType = cudaResourceTypeMipmappedArray;
    res.res.mipmap.mipmap = mip_;

    cudaTextureDesc td{};
    td.addressMode[0] = cudaAddressModeWrap;  // right ascension wraps around
    td.addressMode[1] = cudaAddressModeClamp; // poles clamp
    td.filterMode = cudaFilterModeLinear;
    td.mipmapFilterMode = cudaFilterModeLinear;
    td.maxAnisotropy = 16;
    td.maxMipmapLevelClamp = static_cast<float>(levels - 1);
    td.readMode = cudaReadModeElementType;
    td.normalizedCoords = 1;
    if (!cudaOk(cudaCreateTextureObject(&tex_, &res, &td, nullptr), "cudaCreateTextureObject")) {
        tex_ = 0;
        return false;
    }
    width_ = static_cast<int>(width);
    height_ = static_cast<int>(height);
    std::printf("[black_hole] Milky Way background: %s (%ux%u, %u mip levels) -- NASA/GSFC SVS Deep Star Maps 2020\n",
                path.c_str(), width, height, levels);
    return true;
}

std::string findDefaultSkyTexture() {
    if (const char* v = std::getenv("BH_SKY_TEXTURE")) return v;
    for (const char* size : {"16k", "8k", "4k"}) {
        const std::string path = std::string(BH_ASSETS_DIR) + "/milkyway_" + size + ".bhsky";
        if (fileExists(path)) return path;
    }
    return {};
}

} // namespace bh
