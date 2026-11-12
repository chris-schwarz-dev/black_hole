# black_hole

Real-time CUDA/C++ ray tracer for 1-3 black holes: Kerr-general geodesic
light bending, an accretion disk (temperature, redshift, relativistic
beaming), multiple black holes via superposition, and small orbiting
bodies that can fall in. See `DESIGN.md` for the full architecture
brainstorm, decisions, and a section-by-section log of what's implemented
and validated — this file is just build/run instructions.

Dev machine: mobile RTX 3050 Ti under WSL2, performance is well below
real-time there (see DESIGN.md sections 12-13); built and tuned to run
properly, with much better performance, on a desktop RTX 3090 Ti.

## Build

Requires: CUDA toolkit + `nvcc`, a C++17 compiler, CMake >= 3.24,
`libglfw3-dev`, and an OpenGL dev package.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"
```

`CMAKE_CUDA_ARCHITECTURES` defaults to `86` (Ampere / RTX 30-series);
override with `-DCMAKE_CUDA_ARCHITECTURES=...` for other hardware (e.g. `89`
covers Ada/RTX 40-series too if needed).

## Run

```sh
./build/black_hole
```

Prints its control scheme on startup:

- **WASD** / **Space** / **Ctrl** — move, **Shift** — move faster, **scroll wheel** — zoom (field of view)
- **M** — toggle mouse-look (off by default; at sub-1fps on this hardware,
  FPS-style mouse-look accumulates a large jump between frames and feels
  janky — the mouse is free to use normally outside the window while it's off)
- **[** / **]** — decrease/increase hole 0's spin live (recomputes its ISCO)
- **K** — toggle the accretion disk(s) on/off
- **O** — toggle orbital motion (multi-hole scenes only)
- **1** — toggle light bending (geodesic vs. straight-line rays — see how
  much of the image is actually the lensing)
- **2** / **3** — toggle gravitational / Doppler redshift+beaming independently
- **I** — toggle a thin marker ring at the ISCO (works even with the disk off)
- **H** — toggle a bright orbiting hot spot embedded in the disk
- **F12** — save a screenshot (`screenshot_NNN.ppm` in the working directory)
- **F1** — show/hide the on-screen controls box (shown by default; `BH_HELP=0` starts with it hidden; text uses a system TrueType font, DejaVu Sans if installed, or `BH_FONT=/path/to/font.ttf`)
- **Esc** — quit

The renderer uses dynamic resolution scaling: it drops to ~45% linear
resolution while the camera is actively moving/looking around, and snaps
back to full resolution the instant it's still — the main lever for keeping
camera control responsive on hardware far from real-time.

### Scene configuration (env vars)

- `BH_NUM_HOLES=1|2|3` — how many black holes (default 1). 2 and 3 come
  with a default orbiting configuration (equal masses, circular orbits) and
  orbital motion enabled by default.
- `BH_SPIN=0.0-0.999` — initial spin of hole 0 (dimensionless, `a/M`).
- `BH_ORBITS=0|1` — force orbital motion off/on.
- `BH_PLANETS=0|1` — disable/enable the default orbiting bodies (default
  **off** for now; when on: two on stable circular orbits, one deliberately
  on a decaying orbit that plunges in during normal viewing).
- `BH_PLANET_TIME_SCALE=<real seconds -> geometric time units>` (default 4).
  Once a second, the console also prints each alive planet's coordinate
  time vs. proper time, their ratio, and current radius — a live time
  dilation readout (see DESIGN.md sections 20-21, including two real bugs
  this readout caught).
- `BH_ISCO_MARKER=1` — start with the ISCO marker ring on.
- `BH_HOT_SPOT=1` — start with the disk hot spot on.
- `BH_DISK_OFF=1` — disable the disk(s) at startup.
- `BH_DISK_OUTER=<M>`, `BH_DISK_TEMP=<Kelvin>`, `BH_DISK_BRIGHTNESS=<scale>`
  — tune hole 0's disk (default outer radius is 5x its ISCO; default peak
  temperature 7000K — see DESIGN.md section 16 for how these were tuned).
- `BH_DEBUG_DISK_TEMP=1` — diagnostic: render the disk's observed
  temperature directly as grayscale (white = peak) instead of color, useful
  when retuning `BH_DISK_TEMP`/`BH_DISK_OUTER`.
- `BH_DYNAMIC_RES=0` — disable dynamic resolution scaling (always render at
  full resolution).
- `BH_MOUSE_LOOK=1` — start with mouse-look on instead of off.
- `BH_BEND_LIGHT=0`, `BH_GRAV_REDSHIFT=0`, `BH_DOPPLER_REDSHIFT=0` — start
  with a physics toggle off instead of on (see the `1`/`2`/`3` keys above).

### Camera placement, for scripted/headless testing

- `BH_CAM_X`, `BH_CAM_Y`, `BH_CAM_Z` — initial camera position.
- `BH_CAM_YAW`, `BH_CAM_PITCH` — initial camera orientation (radians).
- `BH_FOV_DEGREES` — initial vertical field of view (default ~50; wider
  shows more of the disk's color gradient — see DESIGN.md section 18).
- `BH_ROLL` — camera roll (radians; default `pi/2`, which is what makes the
  disk wrap horizontally over the shadow instead of vertically — see
  DESIGN.md section 17).

Note the disk plane is world `z=0`; a camera looking down the `z` axis views
it pole-on, not edge-on — the default camera position is already off-axis
for the classic inclined look (see DESIGN.md section 13's notes on getting
this wrong the first time, and section 17 for the roll fix).

### Background sky (stars + NASA Milky Way)

Two layers on one physical brightness scale (DESIGN.md section 22):

- **Point stars** (`src/render/star_catalog_data.cuh`, compiled in): the
  real [HYG star database](https://github.com/astronexus/HYG-Database)
  (Hipparcos + Yale Bright Star + Gliese) down to magnitude 9 (~83k stars),
  with real positions and colors. Each star is drawn as an image about one
  pixel wide whose brightness follows its magnitude and the lensing
  magnification. **That data is CC BY-SA 4.0, not public domain**:
  `star_catalog_data.cuh`'s header comment carries the required attribution.
  Keep it if the file is copied elsewhere, and check CC BY-SA terms before
  redistributing the project with this file included. Regenerate with:
  ```sh
  curl -sL -o /tmp/hygdata.csv https://raw.githubusercontent.com/astronexus/HYG-Database/main/hyg/CURRENT/hygdata_v41.csv
  python3 tools/gen_stars.py /tmp/hygdata.csv src/render/star_catalog_data.cuh   # optional 3rd arg: mag limit (default 9)
  ```
- **Milky Way** (optional asset, not in git): the Milky Way layer of NASA's
  [Deep Star Maps 2020](https://svs.gsfc.nasa.gov/4851) (Hipparcos-2 +
  Tycho-2 + Gaia DR2). NASA removes the Hipparcos/Tycho stars from this
  layer, and the point-star layer draws those instead. Credit: NASA/Goddard
  Space Flight Center Scientific Visualization Studio; Gaia DR2:
  ESA/Gaia/DPAC. Download and convert once (needs `numpy` and `OpenEXR`):
  ```sh
  uv run --with numpy --with OpenEXR tools/fetch_milkyway.py --size 8k
  # or: pip install numpy OpenEXR && python3 tools/fetch_milkyway.py --size 8k
  ```
  This writes `assets/milkyway_8k.bhsky` (~270 MB, ~360 MB of GPU memory
  with mipmaps). `--size 16k` is sharper when zoomed in (~1.4 GB of GPU
  memory, fine on a 24 GB card); use `4k` for small GPUs. The renderer uses
  the largest file present, or stars only if there is none.

Sky tuning (env vars):

- `BH_SKY_EXPOSURE=<k>` (default 40): overall sky brightness. A magnitude-0
  star adds a total pixel value of `k`.
- `BH_MILKY_WAY_GAIN=<g>` (default 6): extra brightness for the Milky Way
  relative to the stars. At 1 the ratio is physically calibrated, which makes
  the Milky Way barely visible, as to the naked eye. The default looks like a
  long-exposure photo.
- `BH_STAR_PSF=<pixels>` (default 0.6): width of a star image's core
  (Gaussian sigma).
- `BH_STARS=0`: hide the point stars (Milky Way only).
- `BH_SKY_TEXTURE=<path>`: use a specific `.bhsky` file; empty = none.

### Cinematic mode (scripted flythrough, no interactive lag)

Since real-time playback isn't realistic on hardware far from the target
(see the fps numbers throughout DESIGN.md), a smooth result instead comes
from rendering a fixed camera path to a PPM sequence at a fixed *virtual*
frame rate, independent of how long each frame actually takes — the same
way any offline-rendered shot works, not by making rendering itself fast.
The path: wide establishing shot (whole disk visible) → one orbit around
the hole, sweeping inclination from edge-on up toward face-on and back
(shows the shadow's own shape changing for a spinning hole, which a
fixed-inclination orbit can't — Kerr is exactly axisymmetric in azimuth) →
smooth zoom into a close approach.

```sh
BH_CINEMATIC_DIR=/tmp/bh_flythrough ./build/black_hole
# ... wait (this can take a while at full settings on slow hardware) ...
ffmpeg -framerate 24 -i /tmp/bh_flythrough/frame_%05d.ppm -c:v libx264 -pix_fmt yuv420p /tmp/bh_flythrough/cinematic.mp4
```

(No `ffmpeg` in `PATH`? A static build with no root needed:
`curl -sL https://johnvansickle.com/ffmpeg/releases/ffmpeg-release-amd64-static.tar.xz | tar -xJ -C /tmp && cp /tmp/ffmpeg-*-amd64-static/{ffmpeg,ffprobe} ~/.local/bin/`.)

- `BH_CINEMATIC_WIDTH`/`BH_CINEMATIC_HEIGHT` (default 960x540), `BH_CINEMATIC_FPS`
  (default 24) — output resolution and frame rate.
- `BH_CINEMATIC_ORBIT_SECONDS`, `BH_CINEMATIC_ZOOM_SECONDS` — override the
  default phase durations (auto-picked from the disk size otherwise).
- `BH_FOV_DEGREES`, `BH_SPIN`, `BH_NUM_HOLES`, etc. all apply as usual.

### Headless / scripted testing

- `BH_AUTOEXIT_FRAMES=N` — exit after N frames instead of running until the
  window is closed.
- `BH_DUMP_PPM=path.ppm` + `BH_DUMP_PPM_FRAME=N` (default frame 30) — dump
  one frame as a binary PPM, e.g.:
  ```sh
  BH_DUMP_PPM=/tmp/frame.ppm BH_DUMP_PPM_FRAME=30 BH_AUTOEXIT_FRAMES=31 ./build/black_hole
  ```
  A single-frame run (`BH_AUTOEXIT_FRAMES=1`) includes one-time CUDA/driver
  startup cost in that frame's reported fps — not representative of
  steady-state performance; run several frames and look at a later reading
  instead (see DESIGN.md section 13's benchmarking-mistake note).

## Note on this dev environment (WSL2)

This machine's Linux side only has software Mesa GL/Vulkan (`llvmpipe`) — no
NVIDIA GL/Vulkan ICD is registered, so only CUDA gets real GPU access here
(via `/dev/dxg`). The display path therefore uses an explicit `cudaMemcpy`
(device → pinned host) + `glTexSubImage2D` upload rather than zero-copy
CUDA-GL interop (see `DESIGN.md` section 8) — this also means the compute
(CUDA) is genuinely GPU-accelerated even though the on-screen blit is done
in software, which is fine since the blit is trivially cheap next to the
geodesic-marching workload.
