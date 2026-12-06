# black_hole

A CUDA/C++ ray tracer that renders one to three Kerr (spinning) black holes by integrating null geodesics through curved spacetime per pixel, with a relativistic accretion disk and a real star catalog behind it.

![Spinning black hole (a = 0.9) with its accretion disk, seen 10 degrees above the disk plane](docs/images/hero.jpg)

## Authorship (human vs. LLM)

This project was a test of how far Claude (Claude Code) can go. Only about 5 % is based on my own
knowledge from university; the rest was done by Claude.

## Overview

Every pixel shoots a ray backward from the camera and integrates it as a light path through the Kerr metric until it falls through the horizon, hits the disk, or escapes to the sky. Nothing is faked with a screen-space distortion: the disk's far side arching over the shadow, the photon ring and the flattened shadow of a spinning hole all come out of the integration. The disk's color comes from a blackbody temperature profile shifted by gravitational redshift and Doppler shift, with relativistic beaming. The sky is the real HYG star catalog (about 83k stars to magnitude 9) plus NASA's Milky Way map, lensed through the same geodesics.

Everything below the window and the CUDA runtime is written from scratch: vector math, metric, integrators, disk model and blackbody color. GLFW and OpenGL only put the finished frame on screen.

## What it shows

How much of the picture is gravity. Same camera, light bending switched off (left) and on (right):

![Left: straight-line rays show a flat disk with a black ball in the middle. Right: geodesic rays show the far side of the disk lensed up over the shadow](docs/images/lensing_comparison.jpg)

Spin changes the shadow. Seen edge-on with the disk hidden, a non-spinning hole (left) casts a circular shadow; at a = 0.999 (right) frame dragging flattens one side into a D shape and shifts it sideways. Sky exposure is raised in this pair so the shadow's edge stands out.

![Black hole shadow at spin 0 (circle) and spin 0.999 (flattened D shape)](docs/images/kerr_shadow.jpg)

Two holes on circular orbits around each other, each with its own disk, lensing the Milky Way between them:

![Two orbiting black holes with accretion disks in front of the Milky Way](docs/images/binary.jpg)

Other features: test bodies on timelike geodesics that orbit or plunge in (with a live coordinate-time vs. proper-time readout), an ISCO marker ring, an orbiting hot spot, independent toggles for light bending, gravitational redshift and Doppler shift, and a scripted flythrough rendered to a fixed frame rate for video.

## How it works

Rays are integrated in Kerr-Schild coordinates, which stay regular at the horizon so rays can cross it without the coordinate blow-up of Schwarzschild/Boyer-Lindquist coordinates. The metric is flat space plus a null-vector term,

$$g_{\mu\nu} = \eta_{\mu\nu} + f\,\ell_\mu \ell_\nu, \qquad f = \frac{2Mr^3}{r^4 + a^2 z^2},$$

and each ray follows Hamilton's equations for $H = \tfrac12 g^{\mu\nu} p_\mu p_\nu$:

$$\frac{dx^\mu}{d\lambda} = g^{\mu\nu} p_\nu, \qquad \frac{dp_\mu}{d\lambda} = -\tfrac12\, \partial_\mu g^{\alpha\beta}\, p_\alpha p_\beta .$$

Integration uses adaptive RKF45 (at most 1000 accepted steps per pixel). Metric derivatives are central finite differences; the analytic version is derived in [docs/kerr_schild_derivatives.md](docs/kerr_schild_derivatives.md) but not yet used. Disk pixels use the redshift factor $g = -p \cdot u_\text{disk}$ for gas on circular orbits: observed temperature scales with $g$ and intensity with $g^4$. Multiple holes superpose their metric perturbations, which is an approximation (no exact multi-hole solution exists in general relativity), and the holes themselves move on Newtonian orbits.

One frame, from host input to screen:

```mermaid
flowchart LR
    main["app/main.cpp<br/>input, camera, env config"] -->|camera, scene| scene["scene/<br/>holes, disk, planets"]
    main -->|planets step| planet["scene/planet.hpp<br/>timelike geodesics (CPU)"]
    scene --> kernel["render/raytracer.cu<br/>raytraceKernel, 1 thread per pixel"]
    planet --> kernel
    kernel -->|"RKF45 steps"| geo["metric/geodesic.hpp<br/>Kerr-Schild Hamiltonian"]
    kernel -->|disk hit| disk["render/disk_shading.cuh<br/>blackbody, redshift, beaming"]
    kernel -->|"HDR + escape directions"| comp["compositeKernel<br/>stars + Milky Way, tone map"]
    comp -->|RGBA frame| win["display/window.cpp<br/>GL texture upload"]
```

What a single ray can end as:

```mermaid
stateDiagram-v2
    [*] --> Marching
    Marching --> Marching: RKF45 step accepted
    Marching --> Captured: crosses the horizon
    Marching --> DiskHit: crosses z = 0 between ISCO and outer radius
    Marching --> PlanetHit: passes within a body's radius
    Marching --> Escaped: r > 250 M
    Captured --> [*]: black
    DiskHit --> [*]: shaded disk color
    PlanetHit --> [*]: lit body
    Escaped --> [*]: lensed sky lookup
```

The full design discussion, decisions and a section-by-section log of what was built and how it was validated is in [DESIGN.md](DESIGN.md).

## Performance

Measured at 1280x720 on a laptop RTX 3050 Ti (4 GB) under WSL2, steady-state (first frame excluded):

| Scene | fps | Source |
|---|---|---|
| Default view, one hole | 0.49-0.52 | DESIGN.md section 22 |
| Close view above, a = 0.9 (the image at the top) | 0.20-0.32 | render logs for these screenshots |
| Edge-on, disk off, a = 0 / a = 0.999 | 0.12 / 0.10-0.11 | render logs for these screenshots |
| Two holes (general superposition path) | 0.01 | render log for the binary screenshot |

This is far from real time. The renderer is interactive anyway through dynamic resolution (it drops to 45% linear resolution while the camera moves), and the flythrough mode renders at a fixed virtual frame rate for smooth video. It was tuned with a desktop RTX 3090 Ti as the target, where it has not been benchmarked yet.

## Build and run

Requirements: Linux (developed under WSL2 on Windows), the CUDA toolkit with `nvcc` (built with CUDA 12.0), a C++17 compiler, CMake 3.24 or newer, `libglfw3-dev` and an OpenGL development package.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"
./build/black_hole
```

`CMAKE_CUDA_ARCHITECTURES` defaults to `86` (RTX 30-series); pass `-DCMAKE_CUDA_ARCHITECTURES=89` for RTX 40-series. The star catalog is compiled in. The NASA Milky Way layer is an optional download (about 270 MB):

```sh
pip install numpy OpenEXR
python3 tools/fetch_milkyway.py --size 8k
```

Move with WASD, Space and Ctrl; scroll to zoom; F1 shows all key bindings. Scenes are configured with environment variables, for example:

```sh
BH_SPIN=0.9 BH_NUM_HOLES=2 ./build/black_hole
```

The full list of controls and variables, the flythrough-to-video command and headless frame dumps are in [docs/usage.md](docs/usage.md).

## Project layout

```text
src/
  app/          main loop, input, camera controller, environment config
  metric/       Kerr-Schild metric, multi-hole superposition, geodesic equations, circular orbits
  integrator/   RK4 and adaptive RKF45, generic over host and device
  render/       CUDA ray-march and composite kernels, disk shading, blackbody, sky
  scene/        black holes, disk, test bodies, camera, flythrough path
  display/      GLFW window, frame upload, on-screen controls text
  third_party/  stb_truetype, stb_easy_font (public domain)
tools/          star catalog generator, Milky Way download and conversion
docs/           usage reference, analytic metric derivatives, README images
DESIGN.md       design decisions and the implementation and validation log
```

## Limitations

- Far from real time on the development laptop. Analytic metric derivatives would cut most of the six extra metric evaluations per step; this hasn't been done yet.
- Multiple black holes use a superposition of single-hole metrics, not numerical relativity. All holes share one spin axis, and their orbits are Newtonian.
- With two or three holes, faint concentric ripples show up in the Milky Way around each hole. The likely cause is the finite-difference derivatives in the multi-hole path; this is not fixed yet.
- The disk is geometrically thin and opaque, with an outer edge set to five times the ISCO radius for framing. Its color falloff is steeper than the physical $T \propto F^{1/4}$ so the gradient reads on screen (DESIGN.md section 16).
- The display path copies each frame through host memory, because WSL2 offers no NVIDIA OpenGL driver for zero-copy CUDA-GL interop.
- Correctness was checked visually against known results (circular shadow and photon ring at a = 0, ISCO shift with spin) and with the test-body time-dilation readout. There is no automated test suite.

## References and credits

- Star positions and colors: [HYG Database](https://github.com/astronexus/HYG-Database) v4.1 (Hipparcos, Yale Bright Star, Gliese), licensed CC BY-SA 4.0. The attribution is in the header of `src/render/star_catalog_data.cuh`.
- Milky Way: NASA/Goddard Space Flight Center Scientific Visualization Studio, [Deep Star Maps 2020](https://svs.gsfc.nasa.gov/4851); Gaia DR2: ESA/Gaia/DPAC.
- ISCO radius: Bardeen, Press and Teukolsky, *Rotating black holes*, ApJ 178 (1972). Disk flux profile after Shakura and Sunyaev (1973).
- `stb_truetype` and `stb_easy_font` by Sean Barrett (public domain).

## License

The project's own code does not have a license yet. The star catalog data compiled into the binary is CC BY-SA 4.0 (see above), which applies to any redistribution that includes it.
