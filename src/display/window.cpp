#include "display/window.hpp"

#include <GLFW/glfw3.h>

#include "third_party/stb_easy_font.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

void glfwErrorCallback(int code, const char* description) {
    std::fprintf(stderr, "[GLFW error %d] %s\n", code, description);
}

} // namespace

namespace bh {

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

// stb_easy_font builds glyphs out of untextured quads (x,y,z float + RGBA8
// per vertex, 16 bytes), so legacy GL vertex arrays can draw them directly.
void drawText(float x, float y, const std::string& text, float r, float g, float b) {
    static std::vector<char> buffer(64 * 1024);
    const int quads = stb_easy_font_print(x, y, const_cast<char*>(text.c_str()), nullptr,
                                          buffer.data(), static_cast<int>(buffer.size()));
    glColor4f(r, g, b, 1.0f);
    glEnableClientState(GL_VERTEX_ARRAY);
    glVertexPointer(2, GL_FLOAT, 16, buffer.data());
    glDrawArrays(GL_QUADS, 0, quads * 4);
    glDisableClientState(GL_VERTEX_ARRAY);
}

int textWidth(const std::string& text) {
    return stb_easy_font_width(const_cast<char*>(text.c_str()));
}

} // namespace

void GLWindow::drawOverlay(int fbWidth, int fbHeight) {
    // Font units: stb_easy_font glyphs are ~7 units tall on a 12-unit line.
    // Scale with window height so it reads the same at 720p and 4K.
    const float scale = std::max(1.0f, fbHeight / 480.0f);
    const float pad = 8.0f, lineHeight = 12.0f, columnGap = 14.0f;

    float keyColumn = 0.0f, descColumn = 0.0f;
    for (const auto& row : overlayRows_) {
        keyColumn = std::max(keyColumn, static_cast<float>(textWidth(row.first)));
        descColumn = std::max(descColumn, static_cast<float>(textWidth(row.second)));
    }
    const float width = std::max(keyColumn + columnGap + descColumn, static_cast<float>(textWidth(overlayTitle_)));
    const float height = lineHeight * (overlayRows_.size() + 1.5f);

    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(0.0, fbWidth, fbHeight, 0.0, -1.0, 1.0); // pixels, y down (stb_easy_font's convention)
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    glTranslatef(10.0f, 10.0f, 0.0f);
    glScalef(scale, scale, 1.0f);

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
    y += lineHeight * 1.5f;
    for (const auto& row : overlayRows_) {
        drawText(pad, y, row.first, 1.0f, 0.85f, 0.55f);
        drawText(pad + keyColumn + columnGap, y, row.second, 0.9f, 0.9f, 0.9f);
        y += lineHeight;
    }
    glDisable(GL_BLEND);
}

} // namespace bh
