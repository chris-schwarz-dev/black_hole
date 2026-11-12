#include "display/window.hpp"

#include <GLFW/glfw3.h>

#include "third_party/stb_easy_font.h"
#define STB_TRUETYPE_IMPLEMENTATION
#include "third_party/stb_truetype.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

void glfwErrorCallback(int code, const char* description) {
    std::fprintf(stderr, "[GLFW error %d] %s\n", code, description);
}

bool readFile(const char* path, std::vector<unsigned char>& out) {
    std::FILE* f = std::fopen(path, "rb");
    if (!f) return false;
    std::fseek(f, 0, SEEK_END);
    const long size = std::ftell(f);
    std::fseek(f, 0, SEEK_SET);
    out.resize(size > 0 ? static_cast<size_t>(size) : 0);
    const bool ok = size > 0 && std::fread(out.data(), 1, out.size(), f) == out.size();
    std::fclose(f);
    return ok;
}

} // namespace

namespace bh {

// A TrueType font rasterized (stb_truetype) into a GL alpha texture at the
// exact pixel size the overlay is drawn at, re-baked whenever that size
// changes (window resize) -- so text is always 1:1 with screen pixels,
// never a scaled-up bitmap.
struct FontAtlas {
    static constexpr int kFirstChar = 32, kNumChars = 95; // printable ASCII
    static constexpr int kAtlasSize = 1024;

    std::vector<unsigned char> ttf;
    stbtt_fontinfo info{};
    stbtt_bakedchar chars[kNumChars]{};
    unsigned int texture = 0;
    int pixelHeight = 0;
    float ascent = 0.0f; // pixels above the baseline at pixelHeight

    bool loadFirstAvailable() {
        std::vector<const char*> candidates;
        if (const char* v = std::getenv("BH_FONT")) candidates.push_back(v);
        for (const char* p : {"/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", // Debian/Ubuntu
                              "/usr/share/fonts/TTF/DejaVuSans.ttf",             // Arch
                              "/usr/share/fonts/dejavu-sans-fonts/DejaVuSans.ttf", // Fedora
                              "/usr/share/fonts/dejavu/DejaVuSans.ttf",
                              "/usr/share/fonts/truetype/ubuntu/Ubuntu-R.ttf",
                              "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
                              "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
                              "C:/Windows/Fonts/segoeui.ttf"}) {
            candidates.push_back(p);
        }
        for (const char* path : candidates) {
            if (readFile(path, ttf) && stbtt_InitFont(&info, ttf.data(), stbtt_GetFontOffsetForIndex(ttf.data(), 0))) {
                std::printf("[black_hole] overlay font: %s\n", path);
                return true;
            }
        }
        std::printf("[black_hole] no TrueType font found for the overlay (set BH_FONT=/path/to/font.ttf); "
                    "using the built-in blocky fallback\n");
        ttf.clear();
        return false;
    }

    bool bake(int px) {
        if (ttf.empty()) return false;
        if (px == pixelHeight && texture) return true;
        std::vector<unsigned char> bitmap(static_cast<size_t>(kAtlasSize) * kAtlasSize);
        if (stbtt_BakeFontBitmap(ttf.data(), 0, static_cast<float>(px), bitmap.data(), kAtlasSize, kAtlasSize,
                                 kFirstChar, kNumChars, chars) <= 0) {
            return false; // didn't fit (absurdly large window); caller falls back
        }
        int asc, desc, gap;
        stbtt_GetFontVMetrics(&info, &asc, &desc, &gap);
        ascent = asc * stbtt_ScaleForPixelHeight(&info, static_cast<float>(px));
        if (!texture) glGenTextures(1, &texture);
        glBindTexture(GL_TEXTURE_2D, texture);
        glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_ALPHA, kAtlasSize, kAtlasSize, 0, GL_ALPHA, GL_UNSIGNED_BYTE, bitmap.data());
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        pixelHeight = px;
        return true;
    }

    float width(const std::string& text) const {
        float w = 0.0f;
        for (unsigned char c : text) {
            if (c >= kFirstChar && c < kFirstChar + kNumChars) w += chars[c - kFirstChar].xadvance;
        }
        return w;
    }

    // (x, top) in pixels, y down. Glyph quads snap to whole pixels
    // (opengl_fillrule=1), so the baked coverage maps 1:1 to the screen.
    void draw(float x, float top, const std::string& text, float r, float g, float b) const {
        float baseline = std::round(top + ascent);
        x = std::round(x);
        glEnable(GL_TEXTURE_2D);
        glBindTexture(GL_TEXTURE_2D, texture);
        glColor4f(r, g, b, 1.0f);
        glBegin(GL_QUADS);
        for (unsigned char c : text) {
            if (c < kFirstChar || c >= kFirstChar + kNumChars) continue;
            stbtt_aligned_quad q;
            stbtt_GetBakedQuad(chars, kAtlasSize, kAtlasSize, c - kFirstChar, &x, &baseline, &q, 1);
            glTexCoord2f(q.s0, q.t0); glVertex2f(q.x0, q.y0);
            glTexCoord2f(q.s1, q.t0); glVertex2f(q.x1, q.y0);
            glTexCoord2f(q.s1, q.t1); glVertex2f(q.x1, q.y1);
            glTexCoord2f(q.s0, q.t1); glVertex2f(q.x0, q.y1);
        }
        glEnd();
        glDisable(GL_TEXTURE_2D);
    }
};

GLWindow::GLWindow(int width, int height, const char* title) {
    glfwSetErrorCallback(glfwErrorCallback);

    if (!glfwInit()) {
        std::fprintf(stderr, "glfwInit failed\n");
        std::exit(EXIT_FAILURE);
    }

    // Compatibility profile on purpose: the display path uses plain OpenGL
    // 1.1 (immediate-mode textured quad), which needs no extension loader
    // and no core-profile context. See DESIGN.md section 8.
    glfwWindowHint(GLFW_CLIENT_API, GLFW_OPENGL_API);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_ANY_PROFILE);

    window_ = glfwCreateWindow(width, height, title, nullptr, nullptr);
    if (!window_) {
        std::fprintf(stderr, "glfwCreateWindow failed\n");
        glfwTerminate();
        std::exit(EXIT_FAILURE);
    }

    glfwMakeContextCurrent(window_);
    glfwSwapInterval(1); // vsync; revisit once we care about uncapped fps numbers

    glGenTextures(1, &textureId_);
    glBindTexture(GL_TEXTURE_2D, textureId_);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
}

GLWindow::~GLWindow() {
    if (textureId_) {
        glDeleteTextures(1, &textureId_);
    }
    if (font_ && font_->texture) {
        glDeleteTextures(1, &font_->texture);
    }
    if (window_) {
        glfwDestroyWindow(window_);
    }
    glfwTerminate();
}

bool GLWindow::shouldClose() const {
    return glfwWindowShouldClose(window_);
}

void GLWindow::pollEvents() {
    glfwPollEvents();
}

void GLWindow::getFramebufferSize(int& width, int& height) const {
    glfwGetFramebufferSize(window_, &width, &height);
}

double GLWindow::timeSeconds() const {
    return glfwGetTime();
}

void GLWindow::ensureTextureSize(int width, int height) {
    if (width == textureWidth_ && height == textureHeight_) {
        return;
    }
    glBindTexture(GL_TEXTURE_2D, textureId_);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    textureWidth_ = width;
    textureHeight_ = height;
}

void GLWindow::presentFrame(const unsigned char* rgba, int width, int height) {
    ensureTextureSize(width, height);

    int fbWidth, fbHeight;
    getFramebufferSize(fbWidth, fbHeight);
    glViewport(0, 0, fbWidth, fbHeight);
    glClear(GL_COLOR_BUFFER_BIT);

    glBindTexture(GL_TEXTURE_2D, textureId_);
    glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, rgba);

    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(0.0, 1.0, 0.0, 1.0, -1.0, 1.0);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();

    glEnable(GL_TEXTURE_2D);
    glColor3f(1.0f, 1.0f, 1.0f);
    glBegin(GL_QUADS);
    // Row 0 of `rgba` is the top of the image; map it to v=0 so it lands at
    // the top of the window (screen-space y grows upward in this ortho set-up).
    glTexCoord2f(0.0f, 1.0f); glVertex2f(0.0f, 0.0f);
    glTexCoord2f(1.0f, 1.0f); glVertex2f(1.0f, 0.0f);
    glTexCoord2f(1.0f, 0.0f); glVertex2f(1.0f, 1.0f);
    glTexCoord2f(0.0f, 0.0f); glVertex2f(0.0f, 1.0f);
    glEnd();
    glDisable(GL_TEXTURE_2D);

    if (overlayVisible_ && !overlayRows_.empty()) {
        drawOverlay(fbWidth, fbHeight);
    }

    glfwSwapBuffers(window_);
}

void GLWindow::setOverlay(std::string title, std::vector<std::pair<std::string, std::string>> rows) {
    overlayTitle_ = std::move(title);
    overlayRows_ = std::move(rows);
}

namespace {

// Fallback only (no TrueType font found): stb_easy_font builds glyphs out
// of a few untextured quads on a ~5x7 grid -- legible but blocky at any
// resolution. Coordinates are in font units, scaled by `scale`.
void drawBlockyText(float x, float y, float scale, const std::string& text, float r, float g, float b) {
    static std::vector<char> buffer(64 * 1024);
    const int quads = stb_easy_font_print(0.0f, 0.0f, const_cast<char*>(text.c_str()), nullptr,
                                          buffer.data(), static_cast<int>(buffer.size()));
    glPushMatrix();
    glTranslatef(x, y, 0.0f);
    glScalef(scale, scale, 1.0f);
    glColor4f(r, g, b, 1.0f);
    glEnableClientState(GL_VERTEX_ARRAY);
    glVertexPointer(2, GL_FLOAT, 16, buffer.data());
    glDrawArrays(GL_QUADS, 0, quads * 4);
    glDisableClientState(GL_VERTEX_ARRAY);
    glPopMatrix();
}

} // namespace

void GLWindow::drawOverlay(int fbWidth, int fbHeight) {
    // Text size follows window height (18px at 720p, 27px at 1080p, ...)
    // and is rasterized at exactly that size.
    const int px = std::max(13, static_cast<int>(std::lround(fbHeight / 40.0)));
    if (!font_) {
        font_ = std::make_unique<FontAtlas>();
        font_->loadFirstAvailable();
    }
    const bool trueType = font_->bake(px);
    const float blockyScale = px / 9.0f; // stb_easy_font: ~9 units per text line
    auto textWidth = [&](const std::string& s) {
        return trueType ? font_->width(s) : stb_easy_font_width(const_cast<char*>(s.c_str())) * blockyScale;
    };
    auto drawText = [&](float x, float y, const std::string& s, float r, float g, float b) {
        if (trueType) font_->draw(x, y, s, r, g, b);
        else drawBlockyText(x, y, blockyScale, s, r, g, b);
    };

    const float lineHeight = std::round(px * 1.35f);
    const float pad = std::round(px * 0.7f), columnGap = std::round(px * 1.2f);
    const float margin = std::round(px * 0.6f);

    float keyColumn = 0.0f, descColumn = 0.0f;
    for (const auto& row : overlayRows_) {
        keyColumn = std::max(keyColumn, textWidth(row.first));
        descColumn = std::max(descColumn, textWidth(row.second));
    }
    const float width = std::max(keyColumn + columnGap + descColumn, textWidth(overlayTitle_));
    const float height = lineHeight * (overlayRows_.size() + 1.4f);

    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(0.0, fbWidth, fbHeight, 0.0, -1.0, 1.0); // pixels, y down
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    glTranslatef(margin, margin, 0.0f);

    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glColor4f(0.0f, 0.0f, 0.0f, 0.6f);
    glBegin(GL_QUADS);
    glVertex2f(0.0f, 0.0f);
    glVertex2f(width + 2 * pad, 0.0f);
    glVertex2f(width + 2 * pad, height + 2 * pad);
    glVertex2f(0.0f, height + 2 * pad);
    glEnd();

    float y = pad;
    drawText(pad, y, overlayTitle_, 1.0f, 0.85f, 0.55f);
    y += lineHeight * 1.4f;
    for (const auto& row : overlayRows_) {
        drawText(pad, y, row.first, 1.0f, 0.85f, 0.55f);
        drawText(pad + keyColumn + columnGap, y, row.second, 0.9f, 0.9f, 0.9f);
        y += lineHeight;
    }
    glDisable(GL_BLEND);
}

} // namespace bh
