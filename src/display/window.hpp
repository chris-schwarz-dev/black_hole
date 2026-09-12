#pragma once

// Thin wrapper around a GLFW window + a single GL texture used as a blit
// target. This is the entire "display" layer for now: CUDA computes a frame
// into a host RGBA8 buffer, and this class's job is only to get that buffer
// on screen. See DESIGN.md section 8 for why this is a plain texture upload
// rather than true CUDA-GL interop.

struct GLFWwindow;

namespace bh {

class GLWindow {
public:
    GLWindow(int width, int height, const char* title);
    ~GLWindow();

    GLWindow(const GLWindow&) = delete;
    GLWindow& operator=(const GLWindow&) = delete;

    bool shouldClose() const;
    void pollEvents();

    // Current framebuffer size in pixels (can differ from window size on
    // HiDPI displays, and changes on resize).
    void getFramebufferSize(int& width, int& height) const;

    // Seconds since the window was created (wraps glfwGetTime()).
    double timeSeconds() const;

    // Uploads a tightly-packed RGBA8 buffer (row 0 = top of image) and
    // presents it, scaled to fill the current framebuffer.
    void presentFrame(const unsigned char* rgba, int width, int height);

    // Escape hatch for input polling (key state, cursor mode/position):
    // wrapping every single GLFW input query would just be indirection, so
    // callers that need input talk to GLFW directly via this handle.
    GLFWwindow* nativeHandle() const { return window_; }

private:
    void ensureTextureSize(int width, int height);

    GLFWwindow* window_ = nullptr;
    unsigned int textureId_ = 0;
    int textureWidth_ = 0;
    int textureHeight_ = 0;
};

} // namespace bh
