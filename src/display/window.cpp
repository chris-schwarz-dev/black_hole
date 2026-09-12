#include "display/window.hpp"

#include <GLFW/glfw3.h>

#include <cstdio>
#include <cstdlib>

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

    glfwSwapBuffers(window_);
}

} // namespace bh
