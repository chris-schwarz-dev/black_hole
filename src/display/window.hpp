#pragma once

// Thin wrapper around a GLFW window + a single GL texture used as a blit
// target. This is the entire "display" layer for now: CUDA computes a frame
// into a host RGBA8 buffer, and this class's job is only to get that buffer
// on screen. See DESIGN.md section 8 for why this is a plain texture upload
// rather than true CUDA-GL interop.

#include <memory>
#include <string>
#include <utility>
#include <vector>

struct GLFWwindow;

namespace bh {

struct FontAtlas; // overlay text (display/window.cpp)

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

    // Help overlay: a translucent box in the top-left corner listing
    // (key, description) rows under a title, drawn at native window
    // resolution on top of the frame (so it stays crisp under dynamic
    // resolution scaling, and never ends up in screenshots/PPM dumps, which
    // are taken from the rendered buffer, not the window).
    void setOverlay(std::string title, std::vector<std::pair<std::string, std::string>> rows);
    void setOverlayVisible(bool visible) { overlayVisible_ = visible; }
    bool overlayVisible() const { return overlayVisible_; }

    // Uploads a tightly-packed RGBA8 buffer (row 0 = top of image) and
    // presents it, scaled to fill the current framebuffer, plus the overlay.
    void presentFrame(const unsigned char* rgba, int width, int height);

    // Escape hatch for input polling (key state, cursor mode/position):
    // wrapping every single GLFW input query would just be indirection, so
    // callers that need input talk to GLFW directly via this handle.
    GLFWwindow* nativeHandle() const { return window_; }

private:
    void ensureTextureSize(int width, int height);
    void drawOverlay(int fbWidth, int fbHeight);

    GLFWwindow* window_ = nullptr;
    unsigned int textureId_ = 0;
    int textureWidth_ = 0;
    int textureHeight_ = 0;
    std::string overlayTitle_;
    std::vector<std::pair<std::string, std::string>> overlayRows_;
    bool overlayVisible_ = true;
    std::unique_ptr<FontAtlas> font_; // created lazily on first overlay draw (needs the GL context)
};

} // namespace bh
