// Real-time Kerr/multi-black-hole geodesic ray tracer. A GLFW window shows
// 1-3 black holes (superposition approximation for N>1, see DESIGN.md
// section 3) rendered by integrating null geodesics in Kerr-Schild
// coordinates on the GPU. Camera is a free-fly FPS-style controller; spin
// of hole 0 and the number of holes can be adjusted live. See DESIGN.md.

#include "display/window.hpp"
#include "metric/kerr_schild.hpp"
#include "render/raytracer.cuh"
#include "render/sky_texture.hpp"
#include "scene/camera.hpp"
#include "scene/cinematic_path.hpp"
#include "scene/physics_toggles.hpp"
#include "scene/planet.hpp"
#include "scene/scene.hpp"
#include "scene/scene_setup.hpp"

#include <GLFW/glfw3.h> // key constants only; input polling goes through GLWindow::nativeHandle()

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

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
    // Starts at a low, inclined angle above the disk plane (z=0 -- see
    // scene/scene.hpp), not pole-on: the disk's normal is world-Z, and a
    // pole-on view (camera on the z-axis looking straight down it, e.g.
    // yaw=pitch=0 from (0,0,D)) looks straight down the disk's face and
    // never shows the light-bending wraparound above/below the shadow that
    // an edge-on/inclined view does. This exact position/yaw combination
    // was validated visually while diagnosing disk color (DESIGN.md
    // section 16) to give that classic look.
    bh::Vec3 position{30, 0, 7};
    double yaw = -1.36; // radians
    double pitch = 0.0;
    // Rotates right/up around the forward axis. 0 gave a disk that wraps
    // *vertically* over the shadow (its long, un-foreshortened axis -- world
    // Y here -- mapped straight to screen-up); most popular renders show it
    // wrapping horizontally instead (like Saturn's rings edge-on). pi/2
    // swaps which screen axis each disk axis maps to, without moving the
    // camera or touching the disk's actual orientation (still exactly
    // perpendicular to the spin axis -- see the reply this shipped with).
    double roll = 1.5707963267948966; // pi/2
    double lastMouseX = 0.0, lastMouseY = 0.0;
    bool haveLastMouse = false;
    bool mouseLookEnabled = false; // off by default -- see the M key / BH_MOUSE_LOOK

    void applyTo(bh::Camera& cam) const {
        const double cy = std::cos(yaw), sy = std::sin(yaw);
        const double cp = std::cos(pitch), sp = std::sin(pitch);
        bh::Vec3 forward(sy * cp, sp, -cy * cp);
        forward = forward.normalized();
        const bh::Vec3 worldUp(0, 1, 0);
        bh::Vec3 right0 = forward.cross(worldUp).normalized();
        bh::Vec3 up0 = right0.cross(forward).normalized();

        const double cr = std::cos(roll), sr = std::sin(roll);
        bh::Vec3 right = right0 * cr + up0 * sr;
        bh::Vec3 up = up0 * cr - right0 * sr;

        cam.position = position;
        cam.forward = forward;
        cam.right = right;
        cam.up = up;
    }

    // Returns true if the camera actually moved/looked around this call --
    // used to drive dynamic resolution scaling (see main()).
    bool update(GLFWwindow* w, double dt) {
        bool moved = false;

        double mx, my;
        glfwGetCursorPos(w, &mx, &my);
        if (!haveLastMouse) {
            lastMouseX = mx;
            lastMouseY = my;
            haveLastMouse = true;
        }
        const double dx = mx - lastMouseX, dy = my - lastMouseY;
        if (mouseLookEnabled) {
            if (dx * dx + dy * dy > 0.25) { // ignore sub-pixel jitter so resolution doesn't flicker while "still"
                moved = true;
            }
            const double sensitivity = 0.0025;
            yaw += dx * sensitivity;
            pitch -= dy * sensitivity;
            const double pitchLimit = 1.5; // a bit under 90 degrees
            pitch = std::clamp(pitch, -pitchLimit, pitchLimit);
        }
        lastMouseX = mx;
        lastMouseY = my;

        bh::Camera tmp;
        applyTo(tmp);

        double speed = 8.0; // in units of M per second
        if (glfwGetKey(w, GLFW_KEY_LEFT_SHIFT) == GLFW_PRESS) speed *= 4.0;
        const double step = speed * dt;

        const bool keys[] = {
            glfwGetKey(w, GLFW_KEY_W) == GLFW_PRESS, glfwGetKey(w, GLFW_KEY_S) == GLFW_PRESS,
            glfwGetKey(w, GLFW_KEY_D) == GLFW_PRESS, glfwGetKey(w, GLFW_KEY_A) == GLFW_PRESS,
            glfwGetKey(w, GLFW_KEY_SPACE) == GLFW_PRESS, glfwGetKey(w, GLFW_KEY_LEFT_CONTROL) == GLFW_PRESS,
        };
        if (keys[0]) position = position + tmp.forward * step;
        if (keys[1]) position = position - tmp.forward * step;
        if (keys[2]) position = position + tmp.right * step;
        if (keys[3]) position = position - tmp.right * step;
        if (keys[4]) position = position + bh::Vec3(0, 1, 0) * step;
        if (keys[5]) position = position - bh::Vec3(0, 1, 0) * step;
        for (bool k : keys) moved = moved || k;

        return moved;
    }
};

// Toggle keys and scroll (zoom) are handled via GLFW callbacks, not by
// polling glfwGetKey() once per rendered frame like WASD movement is.
// Polling only sees the key state *at the moment a frame happens to run*;
// at the sub-1fps this renderer can hit (see DESIGN.md sections 12-13), a
// full press-and-release can easily happen entirely between two polls and
// never be observed at all -- not just "laggy", genuinely dropped.
// Callbacks queue every actual press event regardless of frame rate, so
// none of them get lost.
struct InputEvents {
    double scrollDelta = 0.0;
    bool spinDown = false, spinUp = false, diskToggle = false, orbitToggle = false;
    bool mouseToggle = false, screenshot = false, helpToggle = false;
    bool bendLightToggle = false, gravRedshiftToggle = false, dopplerRedshiftToggle = false;
    bool iscoMarkerToggle = false, hotSpotToggle = false;
};

void scrollCallback(GLFWwindow* w, double /*xoffset*/, double yoffset) {
    if (auto* events = static_cast<InputEvents*>(glfwGetWindowUserPointer(w))) {
        events->scrollDelta += yoffset;
    }
}

void keyCallback(GLFWwindow* w, int key, int /*scancode*/, int action, int /*mods*/) {
    if (action != GLFW_PRESS) return;
    if (key == GLFW_KEY_ESCAPE) {
        glfwSetWindowShouldClose(w, GLFW_TRUE); // one-shot and idempotent -- fine to handle right here
        return;
    }
    auto* events = static_cast<InputEvents*>(glfwGetWindowUserPointer(w));
    if (!events) return;
    switch (key) {
        case GLFW_KEY_LEFT_BRACKET: events->spinDown = true; break;
        case GLFW_KEY_RIGHT_BRACKET: events->spinUp = true; break;
        case GLFW_KEY_K: events->diskToggle = true; break;
        case GLFW_KEY_O: events->orbitToggle = true; break;
        case GLFW_KEY_M: events->mouseToggle = true; break;
        case GLFW_KEY_F12: events->screenshot = true; break;
        case GLFW_KEY_F1: events->helpToggle = true; break;
        case GLFW_KEY_1: events->bendLightToggle = true; break;
        case GLFW_KEY_2: events->gravRedshiftToggle = true; break;
        case GLFW_KEY_3: events->dopplerRedshiftToggle = true; break;
        case GLFW_KEY_I: events->iscoMarkerToggle = true; break;
        case GLFW_KEY_H: events->hotSpotToggle = true; break;
        default: break;
    }
}

// Renders a CinematicPath to a sequence of PPM files, at whatever speed
// each frame takes -- there's no live playback involved, so this isn't
// limited by interactive frame rate the way the windowed mode is. See
// scene/cinematic_path.hpp and DESIGN.md section 19.
void runCinematicSequence(const char* outputDir, const bh::Scene& sceneIn, const bh::PlanetSystem& planets,
                           const bh::PhysicsToggles& toggles, const bh::SkyParams& sky, int width, int height, double fps,
                           double orbitSecondsOverride, double zoomSecondsOverride, double fovRadians) {
    bh::Scene scene = sceneIn; // local mutable copy -- hot spot phase advances with virtual time below
    bh::CinematicPath path = bh::CinematicPath::forScene(scene, fovRadians);
    if (orbitSecondsOverride > 0.0) path.orbitSeconds = orbitSecondsOverride;
    if (zoomSecondsOverride > 0.0) path.zoomSeconds = zoomSecondsOverride;

    char mkdirCmd[600];
    std::snprintf(mkdirCmd, sizeof(mkdirCmd), "mkdir -p '%s'", outputDir);
    if (std::system(mkdirCmd) != 0) {
        std::fprintf(stderr, "[black_hole] couldn't create/access %s -- check the path and permissions\n", outputDir);
        std::exit(EXIT_FAILURE);
    }

    unsigned char* d_rgba = nullptr;
    unsigned char* h_rgba = nullptr;
    const size_t bytes = static_cast<size_t>(width) * static_cast<size_t>(height) * 4;
    checkCuda(cudaMalloc(&d_rgba, bytes), "cudaMalloc (cinematic)");
    checkCuda(cudaMallocHost(&h_rgba, bytes), "cudaMallocHost (cinematic)");

    const int totalFrames = static_cast<int>(std::ceil(path.totalSeconds() * fps));
    std::printf("[black_hole] cinematic mode: %d frames at %dx%d, %.1fs total (%.1fs orbit + %.1fs zoom)\n",
                totalFrames, width, height, path.totalSeconds(), path.orbitSeconds, path.zoomSeconds);

    const auto startTime = std::chrono::steady_clock::now();
    for (int i = 0; i < totalFrames; ++i) {
        const double t = i / fps;
        for (int hIdx = 0; hIdx < scene.count; ++hIdx) {
            scene.holes[hIdx].disk.hotSpot.elapsedTime = t; // virtual time, not wall-clock -- keeps the spot's motion tied to the video's own timeline
        }
        bh::Camera camera;
        camera.verticalFovRadians = fovRadians;
        path.evaluate(t, camera);

        const bh::CameraTetrad tetrad = bh::computeStaticTetrad(camera, scene);
        bh::RenderCameraParams renderCam{};
        renderCam.camX = camera.position.x; renderCam.camY = camera.position.y; renderCam.camZ = camera.position.z;
        renderCam.e0t = tetrad.e0t; renderCam.e0x = tetrad.e0x; renderCam.e0y = tetrad.e0y; renderCam.e0z = tetrad.e0z;
        renderCam.e1t = tetrad.e1t; renderCam.e1x = tetrad.e1x; renderCam.e1y = tetrad.e1y; renderCam.e1z = tetrad.e1z;
        renderCam.e2t = tetrad.e2t; renderCam.e2x = tetrad.e2x; renderCam.e2y = tetrad.e2y; renderCam.e2z = tetrad.e2z;
        renderCam.e3t = tetrad.e3t; renderCam.e3x = tetrad.e3x; renderCam.e3y = tetrad.e3y; renderCam.e3z = tetrad.e3z;
        renderCam.tanHalfFov = std::tan(fovRadians * 0.5);
        renderCam.aspect = static_cast<double>(width) / static_cast<double>(height);

        bh::renderFrame(d_rgba, width, height, renderCam, scene, planets, toggles, sky, /*stream=*/0);
        checkCuda(cudaMemcpy(h_rgba, d_rgba, bytes, cudaMemcpyDeviceToHost), "cudaMemcpy D2H (cinematic)");

        char framePath[600];
        std::snprintf(framePath, sizeof(framePath), "%s/frame_%05d.ppm", outputDir, i);
        dumpFramePpm(framePath, h_rgba, width, height);

        const auto now = std::chrono::steady_clock::now();
        const double elapsed = std::chrono::duration<double>(now - startTime).count();
        const double etaSeconds = (elapsed / (i + 1)) * (totalFrames - i - 1);
        std::printf("[black_hole] cinematic frame %d/%d (%.1fs elapsed, ~%.0fs remaining)\n",
                    i + 1, totalFrames, elapsed, etaSeconds);
    }

    checkCuda(cudaFree(d_rgba), "cudaFree (cinematic)");
    checkCuda(cudaFreeHost(h_rgba), "cudaFreeHost (cinematic)");

    std::printf("[black_hole] cinematic sequence done: %d frames written to %s\n", totalFrames, outputDir);
    std::printf("[black_hole] assemble into a video with:\n"
                "  ffmpeg -framerate %.3f -i %s/frame_%%05d.ppm -c:v libx264 -pix_fmt yuv420p %s/cinematic.mp4\n",
                fps, outputDir, outputDir);
}

} // namespace

int main() {
    // Cross-check the analytic metric derivatives (metric/kerr_schild.hpp)
    // against finite differences before trusting them for a single frame --
    // see docs/kerr_schild_derivatives.md and DESIGN.md section 12. This
    // only exercises the single-hole path; the multi-hole path
    // (metric/multi_black_hole.hpp) is finite-difference-based already, so
    // there's nothing analytic there to cross-check.
    const double derivCheck = bh::checkAnalyticMetricDerivatives();
    std::printf("[black_hole] analytic metric derivative check: max relative error %.3e\n", derivCheck);
    if (derivCheck > 1e-6) {
        std::fprintf(stderr, "[black_hole] analytic metric derivatives disagree with finite differences "
                              "by more than expected -- refusing to render with them. "
                              "See docs/kerr_schild_derivatives.md.\n");
        return EXIT_FAILURE;
    }

    std::printf(
        "[black_hole] controls:\n"
        "  WASD / Space / Ctrl  move       Shift  move faster       scroll  zoom (field of view)\n"
        "  M     toggle mouse-look (off by default -- laggy at low fps; mouse is free to use normally while off)\n"
        "  [ ]   decrease/increase hole 0 spin      K  toggle disk(s)\n"
        "  O     toggle orbital motion (multi-hole scenes)\n"
        "  1     toggle light bending (geodesic vs. straight-line rays)\n"
        "  2     toggle gravitational redshift      3  toggle Doppler redshift/beaming\n"
        "  I     toggle ISCO marker ring             H  toggle disk hot spot\n"
        "  F12   save a screenshot (screenshot_NNN.ppm, this directory)\n"
        "  F1    show/hide the on-screen controls box\n"
        "  Esc   quit\n");

    constexpr int kInitWidth = 1280;
    constexpr int kInitHeight = 720;

    bh::GLWindow window(kInitWidth, kInitHeight, "black_hole - Kerr / multi-black-hole geodesic ray tracer");
    // Cursor starts normal (visible, free) to match mouse-look starting off;
    // toggled to GLFW_CURSOR_DISABLED (captured, FPS-style) when M is pressed.
    glfwSetInputMode(window.nativeHandle(), GLFW_CURSOR, GLFW_CURSOR_NORMAL);

    InputEvents inputEvents;
    glfwSetWindowUserPointer(window.nativeHandle(), &inputEvents);
    glfwSetKeyCallback(window.nativeHandle(), keyCallback);
    glfwSetScrollCallback(window.nativeHandle(), scrollCallback);

    // On-screen controls box (same list as the console printout above).
    window.setOverlay("CONTROLS  (F1 to hide)", {
        {"W A S D / Space / Ctrl", "move  (hold Shift = faster)"},
        {"Scroll wheel", "zoom"},
        {"M", "mouse-look on/off"},
        {"[  /  ]", "black hole spin -/+"},
        {"K", "accretion disk on/off"},
        {"O", "orbital motion (2-3 holes)"},
        {"1", "light bending on/off"},
        {"2  /  3", "gravitational / Doppler redshift"},
        {"I", "ISCO marker ring"},
        {"H", "disk hot spot"},
        {"F12", "save screenshot"},
        {"Esc", "quit"},
    });
    if (const char* v = std::getenv("BH_HELP")) window.setOverlayVisible(std::atoi(v) != 0);

    // Buffers are sized to the window's framebuffer (the most pixels we'll
    // ever need), but a given frame may render fewer than that -- see the
    // dynamic resolution scaling below, main QoL/perf lever for a renderer
    // whose per-pixel cost is this high (DESIGN.md section 8/12/13).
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

    // Dynamic resolution scaling: render at a fraction of the window's
    // pixel count while the camera is actively being flown (mouse-look or
    // WASD/etc held down), snapping back to full resolution once it's
    // still. The existing GL presentation already bilinearly upscales
    // whatever size texture it's given to fill the window (display/window.cpp
    // sets GL_LINEAR filtering), so this needs no separate upscale step --
    // just render fewer pixels and hand that smaller buffer to presentFrame.
    bh::Real renderScale = 1.0;
    const bh::Real kMovingRenderScale = 0.45;
    bool dynamicResEnabled = true;
    if (const char* v = std::getenv("BH_DYNAMIC_RES")) dynamicResEnabled = std::atoi(v) != 0;

    const char* numHolesEnv = std::getenv("BH_NUM_HOLES");
    const int numHoles = numHolesEnv ? std::atoi(numHolesEnv) : 1;
    bh::Scene scene;
    bh::buildScene(scene, numHoles);
    bool orbitsEnabled = scene.count > 1; // multi-hole scenes orbit by default; single hole has nothing to orbit

    bh::PlanetSystem planets;
    bool planetsEnabled = false; // off by default for now -- BH_PLANETS=1 to bring them back
    if (const char* v = std::getenv("BH_PLANETS")) planetsEnabled = std::atoi(v) != 0;
    if (planetsEnabled) bh::setupDefaultPlanets(planets, scene);
    bh::Real planetTimeScale = 4.0; // real seconds -> geometric time units, purely for a lively default orbital speed
    if (const char* v = std::getenv("BH_PLANET_TIME_SCALE")) planetTimeScale = std::atof(v);

    CameraController controller;
    bh::Camera camera;
    // A wider, more elevated view by default when there's more than one
    // hole to fit in frame -- overrides all three of the single-hole
    // default's fields, since leaving yaw at its inclined-single-hole
    // default here would look in the wrong direction entirely.
    if (scene.count > 1) {
        controller.position = bh::Vec3(0, 14, 30);
        controller.yaw = 0.0;
        controller.pitch = -0.35;
    }

    const char* autoExitEnv = std::getenv("BH_AUTOEXIT_FRAMES");
    const long autoExitFrames = autoExitEnv ? std::atol(autoExitEnv) : -1;
    const char* dumpPathEnv = std::getenv("BH_DUMP_PPM");
    const char* dumpFrameEnv = std::getenv("BH_DUMP_PPM_FRAME");
    const long dumpAtFrame = dumpFrameEnv ? std::atol(dumpFrameEnv) : 30;
    const char* spinEnv = std::getenv("BH_SPIN");
    if (spinEnv) scene.holes[0].params.spin = std::atof(spinEnv);
    // Initial camera pose overrides, mainly for scripted/headless testing
    // (e.g. a side-on view to check the Kerr shadow's asymmetry, which a
    // pole-on view can't show by symmetry).
    if (const char* v = std::getenv("BH_CAM_X")) controller.position.x = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_Y")) controller.position.y = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_Z")) controller.position.z = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_YAW")) controller.yaw = std::atof(v);
    if (const char* v = std::getenv("BH_CAM_PITCH")) controller.pitch = std::atof(v);
    if (const char* v = std::getenv("BH_FOV_DEGREES")) camera.verticalFovRadians = std::atof(v) * 3.14159265358979323846 / 180.0;
    if (const char* v = std::getenv("BH_DISK_OUTER")) scene.holes[0].disk.outerRadius = std::atof(v);
    if (const char* v = std::getenv("BH_DISK_TEMP")) scene.holes[0].disk.peakTemperatureK = std::atof(v);
    if (const char* v = std::getenv("BH_DISK_BRIGHTNESS")) scene.holes[0].disk.brightnessScale = std::atof(v);
    if (std::getenv("BH_DEBUG_DISK_TEMP")) scene.holes[0].disk.debugTemperatureView = true;
    if (std::getenv("BH_DISK_OFF")) {
        for (int i = 0; i < scene.count; ++i) scene.holes[i].diskEnabled = false;
    }
    if (const char* v = std::getenv("BH_ORBITS")) orbitsEnabled = std::atoi(v) != 0;
    if (const char* v = std::getenv("BH_MOUSE_LOOK")) {
        controller.mouseLookEnabled = std::atoi(v) != 0;
        glfwSetInputMode(window.nativeHandle(), GLFW_CURSOR,
                          controller.mouseLookEnabled ? GLFW_CURSOR_DISABLED : GLFW_CURSOR_NORMAL);
    }
    if (const char* v = std::getenv("BH_ROLL")) controller.roll = std::atof(v);

    bh::PhysicsToggles toggles;
    if (const char* v = std::getenv("BH_BEND_LIGHT")) toggles.bendLight = std::atoi(v) != 0;
    if (const char* v = std::getenv("BH_GRAV_REDSHIFT")) toggles.gravRedshift = std::atoi(v) != 0;
    if (const char* v = std::getenv("BH_DOPPLER_REDSHIFT")) toggles.dopplerRedshift = std::atoi(v) != 0;
    if (const char* v = std::getenv("BH_ISCO_MARKER")) {
        for (int i = 0; i < scene.count; ++i) scene.holes[i].disk.showIscoMarker = std::atoi(v) != 0;
    }
    if (const char* v = std::getenv("BH_HOT_SPOT")) {
        for (int i = 0; i < scene.count; ++i) scene.holes[i].disk.hotSpot.enabled = std::atoi(v) != 0;
    }

    // Single-hole default framing: the (30,0,7) start position sat *inside*
    // the disk's outer radius (then 60M), so most of the disk was out
    // of frame. Pull back along the same line of sight (same yaw, so the
    // same ~12-degree inclination and look) to a distance that fits the
    // whole disk, plus its lensed far side arching over the shadow, in the
    // default 50-degree FOV. 1.75x outer radius was checked by rendering:
    // 1.58x already touches the left/right frame edges at 16:9, so
    // this leaves margin for other window shapes. Explicit BH_CAM_X/Y/Z
    // overrides still win.
    if (scene.count == 1 && !std::getenv("BH_CAM_X") && !std::getenv("BH_CAM_Y") && !std::getenv("BH_CAM_Z")) {
        const double distance = 1.75 * scene.holes[0].disk.outerRadius;
        const double cy = std::cos(controller.yaw), sy = std::sin(controller.yaw);
        const double cp = std::cos(controller.pitch), sp = std::sin(controller.pitch);
        const bh::Vec3 forward(sy * cp, sp, -cy * cp); // same convention as CameraController::applyTo
        controller.position = forward * -distance;
    }

    // Background sky: point stars are compiled in; the NASA Milky Way
    // texture is an optional asset (tools/fetch_milkyway.py). See
    // render/background.cuh and DESIGN.md section 22.
    bh::SkyTexture skyTexture;
    bh::SkyParams sky;
    {
        const std::string skyPath = bh::findDefaultSkyTexture();
        if (skyPath.empty()) {
            std::printf("[black_hole] no Milky Way texture found -- stars only. Run tools/fetch_milkyway.py "
                        "(see README) to add NASA's Milky Way background.\n");
        } else if (skyTexture.load(skyPath)) {
            sky.milkyWay = skyTexture.texture();
        }
    }
    if (const char* v = std::getenv("BH_SKY_EXPOSURE")) sky.exposure = static_cast<float>(std::atof(v));
    if (const char* v = std::getenv("BH_MILKY_WAY_GAIN")) sky.milkyWayGain = static_cast<float>(std::atof(v));
    if (const char* v = std::getenv("BH_STAR_PSF")) sky.starPsfPixels = static_cast<float>(std::atof(v));
    if (const char* v = std::getenv("BH_STARS")) sky.stars = std::atoi(v) != 0;

    // Cinematic mode: render a scripted flythrough to a PPM sequence instead
    // of opening the interactive loop at all -- see scene/cinematic_path.hpp
    // and DESIGN.md section 19 for why a scripted, offline-rendered path is
    // how this renderer gets a *smooth* result, given real-time playback
    // isn't realistic on hardware this far from the eventual target.
    if (const char* dir = std::getenv("BH_CINEMATIC_DIR")) {
        const int cinWidth = std::getenv("BH_CINEMATIC_WIDTH") ? std::atoi(std::getenv("BH_CINEMATIC_WIDTH")) : 960;
        const int cinHeight = std::getenv("BH_CINEMATIC_HEIGHT") ? std::atoi(std::getenv("BH_CINEMATIC_HEIGHT")) : 540;
        const double cinFps = std::getenv("BH_CINEMATIC_FPS") ? std::atof(std::getenv("BH_CINEMATIC_FPS")) : 24.0;
        const double cinOrbit = std::getenv("BH_CINEMATIC_ORBIT_SECONDS") ? std::atof(std::getenv("BH_CINEMATIC_ORBIT_SECONDS")) : 0.0;
        const double cinZoom = std::getenv("BH_CINEMATIC_ZOOM_SECONDS") ? std::atof(std::getenv("BH_CINEMATIC_ZOOM_SECONDS")) : 0.0;
        const double cinFov = std::getenv("BH_FOV_DEGREES")
                                   ? std::atof(std::getenv("BH_FOV_DEGREES")) * 3.14159265358979323846 / 180.0
                                   : 0.8727;
        runCinematicSequence(dir, scene, planets, toggles, sky, cinWidth, cinHeight, cinFps, cinOrbit, cinZoom, cinFov);
        return 0;
    }

    long frame = 0;
    long framesSinceFpsPrint = 0;
    auto lastFpsPrint = std::chrono::steady_clock::now();
    auto lastFrameTime = std::chrono::steady_clock::now();

    int screenshotCount = 0;

    while (!window.shouldClose()) {
        window.pollEvents();

        GLFWwindow* nativeWindow = window.nativeHandle();

        if (inputEvents.mouseToggle) {
            controller.mouseLookEnabled = !controller.mouseLookEnabled;
            glfwSetInputMode(nativeWindow, GLFW_CURSOR,
                              controller.mouseLookEnabled ? GLFW_CURSOR_DISABLED : GLFW_CURSOR_NORMAL);
            controller.haveLastMouse = false; // avoid a jump from wherever the free cursor drifted to
            std::printf("[black_hole] mouse-look %s\n", controller.mouseLookEnabled ? "on" : "off");
        }
        inputEvents.mouseToggle = false;

        const auto now = std::chrono::steady_clock::now();
        const double dt = std::chrono::duration<double>(now - lastFrameTime).count();
        lastFrameTime = now;
        const bool cameraMoved = controller.update(nativeWindow, dt);
        controller.applyTo(camera);
        renderScale = (dynamicResEnabled && cameraMoved) ? kMovingRenderScale : 1.0;

        // Scroll wheel = zoom, implemented as a field-of-view change (a
        // "lens zoom", not a dolly -- WASD already moves the camera itself).
        // A narrower FOV from the same spot also happens to be the easiest
        // way to see more of the disk's cooler, redder outer regions without
        // flying anywhere -- see the color/framing discussion in DESIGN.md
        // section 16 for why the default framing favors the hot inner disk.
        if (inputEvents.scrollDelta != 0.0) {
            camera.verticalFovRadians *= std::pow(0.9, inputEvents.scrollDelta);
            camera.verticalFovRadians = std::clamp(camera.verticalFovRadians, 0.05, 2.5);
            inputEvents.scrollDelta = 0.0;
        }

        // Live spin adjustment on hole 0.
        if (inputEvents.spinDown) {
            auto& p = scene.holes[0].params;
            p.spin = std::max(0.0, p.spin - 0.1 * p.mass);
            bh::applyIscoDefault(scene.holes[0].disk, p);
            std::printf("[black_hole] hole 0 spin a = %.2f M (ISCO = %.2f M)\n", p.spin, scene.holes[0].disk.innerRadius);
        }
        if (inputEvents.spinUp) {
            auto& p = scene.holes[0].params;
            p.spin = std::min(0.999 * p.mass, p.spin + 0.1 * p.mass);
            bh::applyIscoDefault(scene.holes[0].disk, p);
            std::printf("[black_hole] hole 0 spin a = %.2f M (ISCO = %.2f M)\n", p.spin, scene.holes[0].disk.innerRadius);
        }
        inputEvents.spinDown = inputEvents.spinUp = false;

        if (inputEvents.diskToggle) {
            const bool nowOn = !scene.holes[0].diskEnabled;
            for (int i = 0; i < scene.count; ++i) scene.holes[i].diskEnabled = nowOn;
            std::printf("[black_hole] disk(s) %s\n", nowOn ? "on" : "off");
        }
        inputEvents.diskToggle = false;

        if (inputEvents.orbitToggle && scene.count > 1) {
            orbitsEnabled = !orbitsEnabled;
            std::printf("[black_hole] orbital motion %s\n", orbitsEnabled ? "on" : "off");
        }
        inputEvents.orbitToggle = false;

        if (inputEvents.bendLightToggle) {
            toggles.bendLight = !toggles.bendLight;
            std::printf("[black_hole] light bending %s\n", toggles.bendLight ? "on" : "off");
        }
        inputEvents.bendLightToggle = false;
        if (inputEvents.gravRedshiftToggle) {
            toggles.gravRedshift = !toggles.gravRedshift;
            std::printf("[black_hole] gravitational redshift %s\n", toggles.gravRedshift ? "on" : "off");
        }
        inputEvents.gravRedshiftToggle = false;
        if (inputEvents.dopplerRedshiftToggle) {
            toggles.dopplerRedshift = !toggles.dopplerRedshift;
            std::printf("[black_hole] Doppler redshift/beaming %s\n", toggles.dopplerRedshift ? "on" : "off");
        }
        inputEvents.dopplerRedshiftToggle = false;

        if (inputEvents.iscoMarkerToggle) {
            const bool nowOn = !scene.holes[0].disk.showIscoMarker;
            for (int i = 0; i < scene.count; ++i) scene.holes[i].disk.showIscoMarker = nowOn;
            std::printf("[black_hole] ISCO marker %s\n", nowOn ? "on" : "off");
        }
        inputEvents.iscoMarkerToggle = false;

        if (inputEvents.hotSpotToggle) {
            const bool nowOn = !scene.holes[0].disk.hotSpot.enabled;
            for (int i = 0; i < scene.count; ++i) scene.holes[i].disk.hotSpot.enabled = nowOn;
            std::printf("[black_hole] disk hot spot %s\n", nowOn ? "on" : "off");
        }
        inputEvents.hotSpotToggle = false;

        if (inputEvents.helpToggle) window.setOverlayVisible(!window.overlayVisible());
        inputEvents.helpToggle = false;

        const bool takeScreenshot = inputEvents.screenshot;
        inputEvents.screenshot = false;

        // Clamp rather than skip: on slow hardware (this dev machine
        // included -- see DESIGN.md section 12/13) a single frame can
        // easily take longer than naive "stall" thresholds like 0.5s, and
        // skipping the physics update entirely on every frame silently
        // froze all orbital motion. Clamping still guards against a truly
        // pathological dt (e.g. the window was minimized for a while)
        // without breaking normal operation on hardware slower than the
        // eventual real-time target.
        const double clampedDt = dt > 0.0 ? std::min(dt, 2.0) : 0.0;
        if (orbitsEnabled && clampedDt > 0.0) {
            bh::updateOrbits(scene, clampedDt);
        }
        if (planetsEnabled && clampedDt > 0.0) {
            bh::updatePlanets(planets, scene, clampedDt * planetTimeScale);
        }
        if (clampedDt > 0.0) {
            // Reuses planetTimeScale (real seconds -> geometric time units)
            // for the same "lively default speed" reason planets do.
            for (int i = 0; i < scene.count; ++i) {
                scene.holes[i].disk.hotSpot.elapsedTime += clampedDt * planetTimeScale;
            }
        }

        int fbWidth, fbHeight;
        window.getFramebufferSize(fbWidth, fbHeight);
        if (fbWidth <= 0 || fbHeight <= 0) {
            continue; // minimized
        }
        if (fbWidth != bufWidth || fbHeight != bufHeight) {
            reallocateBuffers(fbWidth, fbHeight);
        }

        const int renderWidth = std::max(1, static_cast<int>(bufWidth * renderScale));
        const int renderHeight = std::max(1, static_cast<int>(bufHeight * renderScale));

        const bh::CameraTetrad tetrad = bh::computeStaticTetrad(camera, scene);
        bh::RenderCameraParams renderCam{};
        renderCam.camX = camera.position.x; renderCam.camY = camera.position.y; renderCam.camZ = camera.position.z;
        renderCam.e0t = tetrad.e0t; renderCam.e0x = tetrad.e0x; renderCam.e0y = tetrad.e0y; renderCam.e0z = tetrad.e0z;
        renderCam.e1t = tetrad.e1t; renderCam.e1x = tetrad.e1x; renderCam.e1y = tetrad.e1y; renderCam.e1z = tetrad.e1z;
        renderCam.e2t = tetrad.e2t; renderCam.e2x = tetrad.e2x; renderCam.e2y = tetrad.e2y; renderCam.e2z = tetrad.e2z;
        renderCam.e3t = tetrad.e3t; renderCam.e3x = tetrad.e3x; renderCam.e3y = tetrad.e3y; renderCam.e3z = tetrad.e3z;
        renderCam.tanHalfFov = std::tan(camera.verticalFovRadians * 0.5);
        // Aspect uses the true window size, not renderWidth/renderHeight --
        // both are scaled by the same factor so it comes out the same, but
        // this way rounding from the int cast never introduces a stretch.
        renderCam.aspect = static_cast<double>(bufWidth) / static_cast<double>(bufHeight);

        bh::renderFrame(d_rgba, renderWidth, renderHeight, renderCam, scene, planets, toggles, sky, /*stream=*/0);
        const size_t bytes = static_cast<size_t>(renderWidth) * static_cast<size_t>(renderHeight) * 4;
        checkCuda(cudaMemcpy(h_rgba, d_rgba, bytes, cudaMemcpyDeviceToHost), "cudaMemcpy D2H");

        window.presentFrame(h_rgba, renderWidth, renderHeight);

        if (dumpPathEnv && frame == dumpAtFrame) {
            dumpFramePpm(dumpPathEnv, h_rgba, renderWidth, renderHeight);
        }
        if (takeScreenshot) {
            char path[64];
            std::snprintf(path, sizeof(path), "screenshot_%03d.ppm", screenshotCount++);
            dumpFramePpm(path, h_rgba, renderWidth, renderHeight);
        }

        ++frame;
        ++framesSinceFpsPrint;
        const auto fpsNow = std::chrono::steady_clock::now();
        const std::chrono::duration<double> elapsed = fpsNow - lastFpsPrint;
        if (elapsed.count() >= 1.0) {
            std::printf("[black_hole] %.2f fps (%dx%d of %dx%d, holes=%d, spin0=%.2f)\n",
                        framesSinceFpsPrint / elapsed.count(), renderWidth, renderHeight, bufWidth, bufHeight,
                        scene.count, scene.holes[0].params.spin);
            framesSinceFpsPrint = 0;
            lastFpsPrint = fpsNow;

            // Time dilation readout: state.t (coordinate time) vs.
            // properTime (what the planet actually experiences) for each
            // alive planet -- see the comment on Planet::properTime for why
            // the affine parameter we already integrate over *is* proper
            // time here, no separate computation needed. The two diverge
            // from gravitational + orbital-velocity time dilation combined.
            if (planetsEnabled) {
                for (int i = 0; i < planets.count; ++i) {
                    const bh::Planet& p = planets.planets[i];
                    if (!p.alive) continue;
                    const bh::Real dilation = p.properTime > 1e-9 ? p.state.t / p.properTime : 1.0;
                    const bh::Real dbgR = bh::kerrSchildRadius(p.state.x - scene.holes[0].x, p.state.y - scene.holes[0].y, p.state.z - scene.holes[0].z, scene.holes[0].params.spin);
                    std::printf("[black_hole]   planet %d: coordinate time t=%.2f, proper time tau=%.2f (dt/dtau ~ %.3f) r=%.2f\n",
                                i, p.state.t, p.properTime, dilation, dbgR);
                }
            }
        }

        if (autoExitFrames >= 0 && frame >= autoExitFrames) {
            break;
        }
    }

    cudaFree(d_rgba);
    cudaFreeHost(h_rgba);
    return 0;
}
