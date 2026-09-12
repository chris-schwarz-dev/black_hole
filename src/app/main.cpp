// Phase 1: real geodesic ray tracing. A GLFW window shows a Kerr black hole
// rendered by integrating null geodesics in Kerr-Schild coordinates on the
// GPU. Camera is a free-fly FPS-style controller; spin can be adjusted live
// with [ and ] to compare the Schwarzschild (a=0) and Kerr cases without a
// rebuild. See DESIGN.md sections 2, 9.

#include "display/window.hpp"
#include "metric/kerr_schild.hpp"
#include "render/raytracer.cuh"
#include "scene/camera.hpp"
#include "scene/disk.hpp"

#include <GLFW/glfw3.h> // key constants only; input polling goes through GLWindow::nativeHandle()

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {

void checkCuda(cudaError_t err, const char* what) {
    if (err != cudaSuccess) {
        std::fprintf(stderr, "CUDA error during %s: %s\n", what, cudaGetErrorString(err));
        std::exit(EXIT_FAILURE);
    }
}

void dumpFramePpm(const char* path, const unsigned char* rgba, int width, int height) {
    std::FILE* f = std::fopen(path, "wb");
    if (!f) {
        std::fprintf(stderr, "failed to open %s for writing\n", path);
        return;
    }
    std::fprintf(f, "P6\n%d %d\n255\n", width, height);
    for (int i = 0; i < width * height; ++i) {
        std::fputc(rgba[i * 4 + 0], f);
        std::fputc(rgba[i * 4 + 1], f);
        std::fputc(rgba[i * 4 + 2], f);
    }
    std::fclose(f);
    std::printf("[black_hole] wrote %s (%dx%d)\n", path, width, height);
}

// Standard FPS-style yaw/pitch free-fly camera, expressed directly in the
// Kerr-Schild Cartesian coordinates the renderer works in (fine for a
// free-fly camera that starts and stays outside the strong-field region).
struct CameraController {
    bh::Vec3 position{0, 0, 25};
    double yaw = 0.0;   // radians; yaw=0,pitch=0 looks down -z
    double pitch = 0.0;
    double lastMouseX = 0.0, lastMouseY = 0.0;
    bool haveLastMouse = false;

    void applyTo(bh::Camera& cam) const {
        const double cy = std::cos(yaw), sy = std::sin(yaw);
        const double cp = std::cos(pitch), sp = std::sin(pitch);
        bh::Vec3 forward(sy * cp, sp, -cy * cp);
        forward = forward.normalized();
        const bh::Vec3 worldUp(0, 1, 0);
        bh::Vec3 right = forward.cross(worldUp).normalized();
        bh::Vec3 up = right.cross(forward).normalized();
        cam.position = position;
        cam.forward = forward;
        cam.right = right;
        cam.up = up;
    }

    void update(GLFWwindow* w, double dt) {
        double mx, my;
        glfwGetCursorPos(w, &mx, &my);
        if (!haveLastMouse) {
            lastMouseX = mx;
            lastMouseY = my;
            haveLastMouse = true;
        }
        const double sensitivity = 0.0025;
        yaw += (mx - lastMouseX) * sensitivity;
        pitch -= (my - lastMouseY) * sensitivity;
        const double pitchLimit = 1.5; // a bit under 90 degrees
        pitch = std::clamp(pitch, -pitchLimit, pitchLimit);
        lastMouseX = mx;
        lastMouseY = my;

        bh::Camera tmp;
        applyTo(tmp);

        double speed = 8.0; // in units of M per second
        if (glfwGetKey(w, GLFW_KEY_LEFT_SHIFT) == GLFW_PRESS) speed *= 4.0;
        const double step = speed * dt;

        if (glfwGetKey(w, GLFW_KEY_W) == GLFW_PRESS) position = position + tmp.forward * step;
        if (glfwGetKey(w, GLFW_KEY_S) == GLFW_PRESS) position = position - tmp.forward * step;
        if (glfwGetKey(w, GLFW_KEY_D) == GLFW_PRESS) position = position + tmp.right * step;
        if (glfwGetKey(w, GLFW_KEY_A) == GLFW_PRESS) position = position - tmp.right * step;
        if (glfwGetKey(w, GLFW_KEY_SPACE) == GLFW_PRESS) position = position + bh::Vec3(0, 1, 0) * step;
        if (glfwGetKey(w, GLFW_KEY_LEFT_CONTROL) == GLFW_PRESS) position = position - bh::Vec3(0, 1, 0) * step;
    }
};

} // namespace

int main() {
    // Cross-check the analytic metric derivatives (metric/kerr_schild.hpp)
    // against finite differences before trusting them for a single frame --
    // see docs/kerr_schild_derivatives.md and DESIGN.md section 12.
    const double derivCheck = bh::checkAnalyticMetricDerivatives();
    std::printf("[black_hole] analytic metric derivative check: max relative error %.3e\n", derivCheck);
    if (derivCheck > 1e-6) {
        std::fprintf(stderr, "[black_hole] analytic metric derivatives disagree with finite differences "
                              "by more than expected -- refusing to render with them. "
                              "See docs/kerr_schild_derivatives.md.\n");
        return EXIT_FAILURE;
    }

    constexpr int kInitWidth = 1280;
    constexpr int kInitHeight = 720;

    bh::GLWindow window(kInitWidth, kInitHeight, "black_hole - phase 1 (Kerr geodesic ray tracing)");
    glfwSetInputMode(window.nativeHandle(), GLFW_CURSOR, GLFW_CURSOR_DISABLED);

    unsigned char* d_rgba = nullptr;
    unsigned char* h_rgba = nullptr;
    int bufWidth = 0, bufHeight = 0;

    auto reallocateBuffers = [&](int width, int height) {
        if (d_rgba) checkCuda(cudaFree(d_rgba), "cudaFree");
        if (h_rgba) checkCuda(cudaFreeHost(h_rgba), "cudaFreeHost");
        const size_t bytes = static_cast<size_t>(width) * static_cast<size_t>(height) * 4;
        checkCuda(cudaMalloc(&d_rgba, bytes), "cudaMalloc");
        checkCuda(cudaMallocHost(&h_rgba, bytes), "cudaMallocHost");
        bufWidth = width;
        bufHeight = height;
    };
    reallocateBuffers(kInitWidth, kInitHeight);

    bh::BlackHoleParams bhParams; // mass=1, spin=0: Schwarzschild, the Phase 1 validation case
    bh::DiskParams diskParams;
    bh::applyIscoDefault(diskParams, bhParams);
    CameraController controller;
    bh::Camera camera;

    const char* autoExitEnv = std::getenv("BH_AUTOEXIT_FRAMES");
    const long autoExitFrames = autoExitEnv ? std::atol(autoExitEnv) : -1;
    const char* dumpPathEnv = std::getenv("BH_DUMP_PPM");
    const char* dumpFrameEnv = std::getenv("BH_DUMP_PPM_FRAME");
    const long dumpAtFrame = dumpFrameEnv ? std::atol(dumpFrameEnv) : 30;
    const char* spinEnv = std::getenv("BH_SPIN");
    if (spinEnv) bhParams.spin = std::atof(spinEnv);
    // Initial camera pose overrides, mainly for scripted/headless testing
    // (e.g. a side-on view to check the Kerr shadow's asymmetry, which a
    // pole-on view can't show by symmetry).
    if (const char* v = std::getenv("BH_CAM_X")) controller.position.x = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_Y")) controller.position.y = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_Z")) controller.position.z = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_YAW")) controller.yaw = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_PITCH")) controller.pitch = std::atof(v);
    if (const char* v = std::getenv("BH_DISK_OUTER")) diskParams.outerRadius = std::atof(v);
    if (const char* v = std::getenv("BH_DISK_TEMP")) diskParams.peakTemperatureK = std::atof(v);
    if (const char* v = std::getenv("BH_DISK_BRIGHTNESS")) diskParams.brightnessScale = std::atof(v);
    if (const char* v = std::getenv("BH_DISK_OFF")) diskParams.enabled = false;

    long frame = 0;
    long framesSinceFpsPrint = 0;
    auto lastFpsPrint = std::chrono::steady_clock::now();
    auto lastFrameTime = std::chrono::steady_clock::now();

    bool bracketLeftDown = false, bracketRightDown = false, diskKeyDown = false;

    while (!window.shouldClose()) {
        window.pollEvents();

        GLFWwindow* nativeWindow = window.nativeHandle();
        if (glfwGetKey(nativeWindow, GLFW_KEY_ESCAPE) == GLFW_PRESS) {
            glfwSetWindowShouldClose(nativeWindow, GLFW_TRUE);
        }

        const auto now = std::chrono::steady_clock::now();
        const double dt = std::chrono::duration<double>(now - lastFrameTime).count();
        lastFrameTime = now;
        controller.update(nativeWindow, dt);
        controller.applyTo(camera);

        // Live spin adjustment (edge-triggered so holding the key doesn't spam the console).
        const bool leftNow = glfwGetKey(nativeWindow, GLFW_KEY_LEFT_BRACKET) == GLFW_PRESS;
        const bool rightNow = glfwGetKey(nativeWindow, GLFW_KEY_RIGHT_BRACKET) == GLFW_PRESS;
        if (leftNow && !bracketLeftDown) {
            bhParams.spin = std::max(0.0, bhParams.spin - 0.1 * bhParams.mass);
            bh::applyIscoDefault(diskParams, bhParams);
            std::printf("[black_hole] spin a = %.2f M (ISCO = %.2f M)\n", bhParams.spin, diskParams.innerRadius);
        }
        if (rightNow && !bracketRightDown) {
            bhParams.spin = std::min(0.999 * bhParams.mass, bhParams.spin + 0.1 * bhParams.mass);
            bh::applyIscoDefault(diskParams, bhParams);
            std::printf("[black_hole] spin a = %.2f M (ISCO = %.2f M)\n", bhParams.spin, diskParams.innerRadius);
        }
        bracketLeftDown = leftNow;
        bracketRightDown = rightNow;

        const bool diskKeyNow = glfwGetKey(nativeWindow, GLFW_KEY_K) == GLFW_PRESS;
        if (diskKeyNow && !diskKeyDown) {
            diskParams.enabled = !diskParams.enabled;
            std::printf("[black_hole] disk %s\n", diskParams.enabled ? "on" : "off");
        }
        diskKeyDown = diskKeyNow;

        int fbWidth, fbHeight;
        window.getFramebufferSize(fbWidth, fbHeight);
        if (fbWidth <= 0 || fbHeight <= 0) {
            continue; // minimized
        }
        if (fbWidth != bufWidth || fbHeight != bufHeight) {
            reallocateBuffers(fbWidth, fbHeight);
        }

        const bh::CameraTetrad tetrad = bh::computeStaticTetrad(camera, bhParams);
        bh::RenderCameraParams renderCam{};
        renderCam.camX = camera.position.x; renderCam.camY = camera.position.y; renderCam.camZ = camera.position.z;
        renderCam.e0t = tetrad.e0t; renderCam.e0x = tetrad.e0x; renderCam.e0y = tetrad.e0y; renderCam.e0z = tetrad.e0z;
        renderCam.e1t = tetrad.e1t; renderCam.e1x = tetrad.e1x; renderCam.e1y = tetrad.e1y; renderCam.e1z = tetrad.e1z;
        renderCam.e2t = tetrad.e2t; renderCam.e2x = tetrad.e2x; renderCam.e2y = tetrad.e2y; renderCam.e2z = tetrad.e2z;
        renderCam.e3t = tetrad.e3t; renderCam.e3x = tetrad.e3x; renderCam.e3y = tetrad.e3y; renderCam.e3z = tetrad.e3z;
        renderCam.tanHalfFov = std::tan(camera.verticalFovRadians * 0.5);
        renderCam.aspect = static_cast<double>(bufWidth) / static_cast<double>(bufHeight);

        bh::renderFrame(d_rgba, bufWidth, bufHeight, renderCam, bhParams, diskParams, /*stream=*/0);
        const size_t bytes = static_cast<size_t>(bufWidth) * static_cast<size_t>(bufHeight) * 4;
        checkCuda(cudaMemcpy(h_rgba, d_rgba, bytes, cudaMemcpyDeviceToHost), "cudaMemcpy D2H");

        window.presentFrame(h_rgba, bufWidth, bufHeight);

        if (dumpPathEnv && frame == dumpAtFrame) {
            dumpFramePpm(dumpPathEnv, h_rgba, bufWidth, bufHeight);
        }

        ++frame;
        ++framesSinceFpsPrint;
        const auto fpsNow = std::chrono::steady_clock::now();
        const std::chrono::duration<double> elapsed = fpsNow - lastFpsPrint;
        if (elapsed.count() >= 1.0) {
            std::printf("[black_hole] %.2f fps (%dx%d, spin=%.2f)\n",
                        framesSinceFpsPrint / elapsed.count(), bufWidth, bufHeight, bhParams.spin);
            framesSinceFpsPrint = 0;
            lastFpsPrint = fpsNow;
        }

        if (autoExitFrames >= 0 && frame >= autoExitFrames) {
            break;
        }
    }

    cudaFree(d_rgba);
    cudaFreeHost(h_rgba);
    return 0;
}
