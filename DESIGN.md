# Black Hole Ray Tracer — Design Notes / Brainstorm

Status: pre-code brainstorming. Nothing implemented yet. This file is meant to be
edited as decisions get made — treat the "Open Questions" section at the bottom
as the current TODO-for-discussion, and the phased roadmap as the plan of record
once we agree on it.

## 1. Vision

A CUDA/C++ (no third-party physics/math/rendering libraries, standard library
only where possible) ray tracer that renders one to three black holes with
physically-motivated light bending, an accretion disk, a lensed starfield
background, and — as a stretch — small bodies that can be perturbed and
eventually fall in. Real-time-ish is the dream; a correct offline renderer is
the realistic first milestone.

## 2. Core rendering physics

- **Backward ray tracing**: for each pixel, shoot a ray from the camera
  *backward in time* and integrate it as a **null geodesic** through curved
  spacetime until it hits something (disk, horizon, escapes to the
  background). This is the only tractable approach — forward-tracing photons
  from sources would never converge on the camera.
- **Metric**: **decided — build Kerr-general from day one**, with spin `a`
  as a per-black-hole parameter. Validate the implementation at `a = 0`
  first, where it must reduce to the known Schwarzschild lensing/Einstein
  ring result — that's your correctness check before trusting nonzero spin.
  Building Kerr-general code up front costs more early (Boyer-Lindquist/
  Kerr-Schild machinery, spin-axis orientation per hole) but avoids a
  throwaway rewrite, and most of the visually "interesting" stuff (asymmetric
  shadow, frame dragging, ISCO shift) needs it anyway.
- **Coordinates**: Schwarzschild coordinates blow up at the horizon
  (coordinate singularity at r = rs). Use **Kerr-Schild** (horizon-penetrating)
  coordinates instead once rays need to approach/cross the horizon — avoids
  numerical blow-up and is the natural choice once you add a second metric
  (Kerr) anyway.
- **Integrator**: RK4 with fixed step is a fine starting point; move to
  adaptive step size (RKF45 / Dormand-Prince) once you need speed and
  stability near the photon sphere, where curvature is highest and naive
  fixed-step RK4 either wastes steps far away or blows up close in.
- **Conserved quantities as a correctness check**: energy E and angular
  momentum L (and the Carter constant for Kerr) are conserved along a
  geodesic. Recompute them each step and watch for drift — a cheap built-in
  regression test for your integrator, and useful for adaptive step-size
  control (shrink step when drift exceeds a threshold).
- **Per-ray termination conditions**: captured by horizon (paint black),
  hit accretion disk (shade it), hit background sphere/starfield, or escaped
  (max radius / max steps cutoff).

## 3. Multiple black holes (2–3)

Important reality check: there is **no exact closed-form multi-black-hole
metric** in general relativity. Binary/trinary black hole spacetimes are
normally solved by full numerical relativity (discretizing and evolving the
Einstein field equations on a grid — BSSN/ADM formalism) — that's a
research-lab-scale problem (LIGO-adjacent), not a side project.

**Decided: superposition approximation.** It's the right cost/rigor trade-off
for this project — physically an approximation rather than a hack, and
avoids turning this into a numerical-relativity research project.

Practical options, cheapest to most rigorous, for reference:

1. **Superposition approximation** (recommended starting point): treat each
   black hole's field independently (each contributes its own Schwarzschild/
   Kerr-Schild metric perturbation on top of flat spacetime) and sum the
   contributions when integrating a ray or particle. Physically this is only
   valid in the well-separated, weak-field-between-them regime, but visually
   it holds up well and is still "doing GR," just an approximation to it
   rather than a numerology hack. This is the standard trick used by hobbyist
   and even some scientific-visualization renderers for multi-body lensing.
2. **Effective potential ray marching**: integrate step by step and at each
   point sum the acceleration/curvature contribution of each hole — same idea
   as (1) but framed as an N-body-style loop over sources per integration
   step. This is really the implementation shape of (1).
3. **Full numerical relativity**: physically correct, but out of scope —
   mentioned for completeness, not recommended.

The black holes' own **orbital motion** around each other (if you want them
to visibly orbit/inspiral) is a separate, much easier problem: treat them as
point masses and integrate their trajectories with **Newtonian or
post-Newtonian (PN) two/three-body mechanics**. Their motion doesn't need
full NR — only the field *light and matter move through* needs the
relativistic treatment above. A PN inspiral term also gives you a physically
motivated reason for them to slowly spiral together over simulated time
(gravitational-wave energy loss), which is a nice animation driver without
needing to simulate GW physics itself.

Multi-BH lensing is also where the visuals get genuinely more interesting
than a single hole: overlapping Einstein rings, caustics, and multiple
background images — this is a good payoff to call out to yourself for
motivation.

## 4. Accretion disk: flat analytic vs. simulated particles

Two tracks, not mutually exclusive:

- **Analytic thin disk** (recommended first): a flat annulus between the
  **ISCO** (innermost stable circular orbit — depends on mass and spin) and
  some outer radius. Temperature falls off with radius roughly like a
  Shakura–Sunyaev / Novikov–Thorne profile (T(r) ∝ r^-3/4-ish with an inner
  correction), map temperature to a blackbody RGB color, and apply Doppler
  beaming + gravitational redshift (see below). This is what produces the
  iconic tilted, asymmetrically-bright ring look (Interstellar / EHT style)
  for very little cost — you already have the geodesic integrator, you just
  need "did this ray cross the disk plane" at each step.
- **Particle/volumetric disk** (stretch goal): a swarm of orbiting
  particles/clumps, rendered by accumulating emission along the ray through a
  volume rather than a single plane intersection. Buys you turbulence, spiral
  arms, clumpiness, and a natural way for infalling planets to visually merge
  into the disk. Meaningfully more expensive (needs its own N-body/fluid-ish
  update pass plus volumetric integration during ray marching).

Either way: because of strong lensing, a ray can cross the disk plane
**multiple times** (you see the disk "behind" and even wrapped over/under the
black hole — this is literally the photon-ring structure). Check for
plane-crossing at every integration step, not just once, or you'll silently
lose the higher-order images that make the render look right.

## 5. Background: starfield / galaxy

- A distant sphere (skybox) of procedural stars (or a loaded galaxy texture)
  that escaping rays sample. Once geodesic integration works, lensing of this
  background (Einstein rings, duplicated/smeared star images, shifted
  positions) falls out for free — it's a good visual correctness check.
- Optional: tint/shift star colors along the ray by the accumulated
  redshift/blueshift, same machinery as the disk.

## 6. Physical effects checklist (what's easy to forget)

Already on your radar: light bending, redshift.

Worth adding to the list, roughly in order of "bang for buck":

- **Doppler beaming/boosting** on the disk — the approaching side is
  brighter and blue-shifted, the receding side dimmer and red-shifted. Huge
  visual contributor, cheap once the disk exists (relativistic aberration +
  intensity boost ∝ Doppler factor to the 3rd or 4th power).
- **Photon sphere / photon ring / higher-order lensed images** — not a
  separate feature to build, but a *thing to verify* once geodesics work:
  you should see thin bright rings of repeated/compressed disk images right
  at the shadow's edge (this is literally what the EHT M87/Sgr A* images
  show).
- **ISCO** — use it to set the disk's inner edge physically instead of an
  arbitrary radius; it moves inward for prograde spin, outward for
  retrograde, which is a nice visible consequence of adding Kerr.
- **Event horizon shadow shape** — for Kerr, the shadow is asymmetric/
  "D-shaped," not a circle. Good validation target once spin is in.
- **Frame dragging / ergosphere** (Kerr only) — visibly skews the disk and
  lensing asymmetrically; it's how you "see" spin beyond just the shadow
  shape.
- **Relativistic aberration of the starfield from camera motion** — if the
  camera itself moves at a meaningful fraction of c (e.g., a ship orbiting
  close in), stars bunch up forward. Separate from gravitational lensing but
  cheap to add with the same math.
- **Time dilation** — a nice, easy secondary readout: show proper time vs.
  coordinate time for a falling probe/clock. Doesn't require new rendering,
  just exposing a number you already compute.
- **Tidal forces / spaghettification** — an approximate visual stretch of an
  infalling object as it nears the hole; doesn't need full geodesic
  deviation, a cheap radius-dependent stretch factor sells it fine.
- **Multi-BH caustics / multiple images** — already mentioned in §3, but
  worth calling out as the visual reward for going beyond one hole.
- **Numerical robustness near the horizon** — not a "physical" effect but a
  practical must: horizon-penetrating coordinates + step-size clamping so
  rays don't diverge/NaN right where the interesting pixels are.

Lower priority / cosmetic stretch: relativistic jets from the poles, a
corona, gravitational-wave visualization for an inspiraling pair. Fun, not
essential.

## 7. Orbiting bodies / infalling planets

Scoped sensibly, this is not too ambitious:

- Treat small bodies as **test particles** — they respond to the black
  hole(s)' gravity but don't need to gravitationally affect the holes or
  each other with any precision. That removes the need for a "real" N-body
  GR solve.
- Two fidelity levels, pick based on how close they get to a hole:
  - Far away: plain Newtonian orbit integration (leapfrog/Verlet), optionally
    with a post-Newtonian precession correction for flavor.
  - Close in: switch the same body to a full **timelike geodesic**
    integration (same integrator infrastructure as the light rays, just a
    massive-particle geodesic instead of a null one) — nice architectural
    reuse: one generic "integrate a geodesic" routine parameterized by
    null-vs-timelike.
- Falling-in behavior: once a body crosses a capture radius/horizon, remove
  it (or play a tidal-disruption/spaghettification effect first) and
  optionally feed a brightness flash into the disk at that radius.
- This is naturally a phase-2/3 feature, not MVP — get one static black hole
  rendering correctly first.

## 8. Software / technical architecture

**Language & constraint interpretation**: C++ + CUDA. "No prebuilt solution
libraries, standard library only" is read as: no third-party physics/math/
rendering frameworks (no OptiX, no GLM, no existing geodesic-tracer code) —
write your own vec3/vec4/mat4, your own RK4/RKF45 integrator, your own
blackbody-to-RGB mapping. The C++ STL and the CUDA runtime/toolchain
themselves are fair game (they're the standard library for this platform).

**Decided: real-time, via CUDA + OpenGL interop.** CUDA cannot put pixels on
screen by itself — there's no window concept in the CUDA runtime — so a thin
presentation layer is a justified exception to "standard library only":

- **Windowing/input: GLFW.** Tiny (a handful of files), does only window
  creation, an OpenGL context, and input callbacks (keyboard/mouse for a
  fly-camera) — it doesn't touch rendering or physics, so it doesn't
  compromise the "no rendering/physics libraries" goal. SDL2 is an equally
  valid alternative if you end up wanting audio/gamepad/etc. later; GLFW is
  the more minimal choice for "just a window."
- **Display: OpenGL**, via CUDA-GL interop. Pattern (this is the same shape
  as NVIDIA's own `simpleCUDA2GL` sample, so it's well-trodden):
  1. Create a GL pixel buffer object (PBO) or texture, sized to the render
     resolution.
  2. Register it with CUDA once via `cudaGraphicsGLRegisterBuffer`/
     `RegisterImage`.
  3. Each frame: `cudaGraphicsMapResources` → get a device pointer → your
     render kernel writes pixels directly into it → `cudaGraphicsUnmapResources`.
  4. OpenGL blits it to the screen as a fullscreen textured quad (a couple
     dozen lines of GL, no scene graph needed).
  - Vulkan interop was considered and rejected for now: much more explicit
    boilerplate (external memory/semaphore setup) for no real benefit at
    this scale — revisit only if a specific need shows up later.
- **GL function loading**: not needed for now — the display path only does a
  texture upload and a fullscreen textured quad, which is plain OpenGL 1.1
  (`glTexImage2D`/`glTexSubImage2D` + immediate-mode quad), available
  directly from `libGL` with no extension loading. Revisit (e.g. add GLAD)
  only if a later phase needs a shader-based blit.
- **Dev-environment finding (WSL2)**: this machine's Linux side only has
  **software Mesa GL/Vulkan** (`llvmpipe`/`lavapipe` — no NVIDIA GL or Vulkan
  ICD is registered here); only CUDA gets real GPU access, via `/dev/dxg`.
  True zero-copy `cudaGraphicsGLRegisterBuffer` interop needs an
  NVIDIA-backed GL context, which isn't present. Pragmatic fix, adopted for
  now: CUDA renders on the real GPU as normal, then an explicit
  `cudaMemcpy` (device → pinned host buffer) feeds a plain
  `glTexSubImage2D` upload + textured-quad blit. That extra copy is ~8 MB at
  1080p — negligible next to the geodesic-marching compute cost — and this
  path works identically whether the GL backend ends up being software or a
  real NVIDIA driver (e.g. a native Linux/Windows build later). Revisit true
  interop only if profiling ever shows the copy actually matters.

**Suggested module layout**:

```
math/       vec3/vec4/mat4, quaternion — header-only, callable from host+device
metric/     Kerr-general metric (spin a per hole, a=0 reduces to Schwarzschild),
            superposed multi-BH field, geodesic right-hand-side functions
integrator/ generic ODE integrator (RK4, adaptive RKF45/Dormand-Prince),
            shared by null (light) and timelike (massive particle) geodesics
scene/      BH parameters (mass, spin, position, velocity), disk params,
            background/starfield, orbiting bodies
render/     CUDA kernels: ray generation from camera, geodesic marching loop,
            disk/horizon/background intersection & shading, redshift/Doppler
            color mapping
display/    GLFW window/context/input, GL PBO or texture, CUDA-GL interop
            glue, fullscreen-quad blit
sim/        orbital integrator for BH-BH motion (PN two/three-body) and for
            planet test particles
io/         optional frame/screenshot dump (PPM), plain-text scene config
            loader (hand-rolled, skip a JSON library)
app/        main loop, camera control, orchestration
```

**Precision — a concrete risk to test early, specific to the 3050 Ti**: the
earlier plan of "just use `double` for all geodesic integration" is in
tension with real-time on this GPU. Consumer Ampere (the 3050 Ti included)
has very weak FP64 throughput — roughly 1/32–1/64 of its FP32 rate, by
design (that headroom is reserved for the datacenter parts) — so naively
running the whole integrator in double could be a real bottleneck, not just
a style choice. Plan to test this empirically in Phase 0/1 rather than
assume it:
  - Try float32 first for the bulk of the march (Kerr-Schild form is more
    numerically well-behaved than Boyer-Lindquist near the horizon, which
    helps float32 survive further in).
  - Fall back to double only for the close-approach region (near the photon
    sphere/horizon) where curvature and step-size sensitivity are highest —
    a mixed-precision integrator, not an all-or-nothing choice.
  - Keep this as an explicit, measured decision (profile it) rather than
    guessing.

**Performance shape for real-time on a 3050 Ti** (mobile Ampere, compute
capability 8.6, typically 4 GB VRAM — compute-bound here, not memory-bound):
one CUDA thread per pixel doing the full geodesic march is the standard
architecture for this kind of renderer and a fine starting point. Concrete
levers, roughly in the order you'll want them:
  1. **Adaptive step size** (RKF45/Dormand-Prince) — most rays spend most of
     their length in weak-field space where large steps are safe; only
     shrink steps near strong curvature.
  2. **Early termination** — stop the moment a ray is captured, hits the
     disk, or exceeds an escape radius; don't march a fixed step count.
  3. **A hard max-step cap** with a defined fallback (treat as escaped) —
     bounds worst-case per-pixel cost so one stubborn ray near the photon
     sphere can't spike frame time.
  4. **Dynamic resolution scaling** — render at a reduced internal
     resolution while the camera is moving, snap to full resolution (and
     optionally accumulate jittered samples across a few still frames for
     free antialiasing) once the camera stops. This is the single biggest
     lever if strong-field pixels turn out to dominate cost.
  5. Treat 1080p/60 as the target but 1080p/30 (with full-res on a static
     camera) as a perfectly good fallback — a mobile 3050 Ti is not a large
     compute budget, and the physics correctness matters more than hitting
     60 everywhere.
  6. Plain per-frame kernel launches are fine at this scale; no need for
     persistent-kernel tricks.

## 9. Suggested phased roadmap

0. **Display pipeline de-risk**: GLFW window + GL context + CUDA-GL interop
   rendering a trivial CUDA-generated test pattern (gradient, moving noise)
   in real time. No physics yet — just prove the plumbing (interop, input,
   frame loop) works before any geodesic code exists.
1. Math + adaptive integrator scaffolding + Kerr-general metric (spin `a`
   per hole). Single black hole at `a = 0`, plain silhouette + lensed
   starfield background, no disk yet. Verify an Einstein ring appears
   correctly — this is the "does the physics work" milestone. Also where you
   run the float-vs-double precision experiment from §8.
2. Turn on nonzero spin on the same single hole: verify the shadow becomes
   asymmetric and frame dragging visibly skews the lensing.
3. Add the analytic thin accretion disk: spin-dependent ISCO for the inner
   edge, blackbody color, gravitational redshift.
4. Add Doppler beaming/boosting on the disk; verify asymmetric brightness.
5. Multiple black holes via superposition, static positions first (no
   orbital motion yet) — verify multi-body lensing/caustics look plausible.
6. Orbital dynamics for the black holes themselves (2–3 body, optionally PN
   inspiral) — the field now moves, dynamic resolution scaling (§8) starts
   to matter since the camera/scene is rarely static.
7. Small orbiting bodies/planets as timelike test-particle geodesics,
   including falling-in behavior.
8. Stretch: particle/volumetric disk, jets, tidal-disruption visuals.

## 10. Decisions made

- Real-time rendering, via CUDA + OpenGL interop (GLFW for window/input).
- Multi-BH gravity: superposition approximation (not full numerical
  relativity).
- Kerr-general metric from the start (validated at `a = 0` against
  Schwarzschild), rather than a Schwarzschild-only throwaway first pass.

## 11. Open questions (revisit as needed)

- **Frame-rate target**: 1080p/60 as the goal with 1080p/30 as an accepted
  fallback (per §8) — currently far off (see §12); revisit once perf work
  has actually happened.

## 12. Phase 1 results (measured, not projected)

Built: Kerr-general geodesic integration in Kerr-Schild coordinates
(Hamiltonian form, finite-difference metric derivatives — see
`metric/geodesic.hpp` and `docs/kerr_schild_derivatives.md` for the deferred
analytic-derivative path), a proper static-observer tetrad for the camera,
fixed-step RK4 with a distance-scaled step heuristic, and a procedural
lensed grid + starfield background. No disk yet.

**Correctness — validated visually, looks right:**
- `a = 0`: perfectly circular shadow, background grid bending sharply near
  it, and a dense compressed bundle of wrapped grid images right at the
  edge — the photon-ring signature (multiple higher-order lensed images
  piling up at the critical curve), exactly what falling out "for free" from
  a correct integrator was supposed to look like (§4/§6). Background stars
  near the shadow are visibly stretched into arcs, consistent with lensing
  magnification diverging near the critical curve.
- `a = 0.9`, viewed pole-on: shadow stays circular (correct — axisymmetry
  is preserved looking down the spin axis) but the lensed grid pattern
  visibly swirls compared to the mirror-symmetric `a=0` case — frame
  dragging measurably changing the geodesics. Viewed side-on the shadow
  shows the beginnings of the expected asymmetry, though a clean, clearly-
  oriented D-shape screenshot wasn't captured yet (needs a camera pose with
  the spin axis vertical in frame; try it live with `[`/`]` + mouse-look
  rather than the `BH_CAM_*` env vars used for this batch test).

## 13. Accretion disk, and multiple black holes (implemented)

**Disk**: `scene/disk.hpp` + `render/disk_shading.cuh`. Spin-dependent ISCO
(Bardeen-Press-Teukolsky) sets the inner edge; a Shakura-Sunyaev-ish
`x^3(1-sqrt(x))` flux profile (normalized to actually peak at 1.0 -- see the
comment in `diskFluxShape`, an easy normalization bug to get wrong and worth
flagging as exactly the kind of "looks plausible but is quietly wrong"
mistake this project cares about) drives a blackbody temperature, shifted by
an exact combined gravitational+Doppler factor `g = -(p . u_disk)` for a
disk fluid on a prograde circular orbit. `g^4` gives relativistic beaming.
Output is gamma-corrected (1/2.2) before writing 8-bit pixels -- linear
light values were being written raw before, which looked muddy/desaturated
even with correct underlying physics. Visually validated at `a=0` and
`a=0.7`: the disk wraps above and below the shadow (strong-lensing
higher-order image), ISCO visibly shrinks with spin, no instability.
Brightness/color tuning is still rough and left for the planned
quality-of-life pass.

**Multiple black holes**: `scene/scene.hpp` (up to 3 holes, fixed-size, all
sharing world-Z as spin axis and the z=0 plane -- documented simplifications,
not oversights), `metric/multi_black_hole.hpp` (superposition of covariant
perturbations, since a sum of non-parallel Kerr-Schild null vectors isn't
invertible in closed form like the single-hole case is -- explicit 4x4
Gauss-Jordan inversion instead, with finite-difference derivatives of the
whole "sum + invert" pipeline), `scene/scene_setup.hpp` (default 2- and
3-hole configurations with circular-orbit initial velocities, plus a plain
Newtonian N-body position update for their mutual motion -- deliberately
not relativistic, per the original superposition-approximation decision:
the holes' own bulk motion doesn't need to be relativistic, only the field
light and matter move through does).

Visually validated for 2 and 3 holes: distinct shadows, each with its own
disk, and the shared background grid visibly shows combined lensing
distortion from more than one hole's gravity in the region between them --
the "why 2-3 holes is more interesting than 1" payoff mentioned back in §3.

**Performance, measured**: the single-hole fast analytic path is unaffected
(~0.4 fps at 1280x720 on the dev 3050 Ti, matching Phase 1). The general
multi-hole path is substantially slower -- ~0.02-0.03 fps for 2 or 3 holes
on the same hardware, roughly 15-20x -- which tracks: each RHS evaluation
now does ~7 explicit 4x4 matrix inversions (1 for the metric itself, 6 for
the finite-difference derivatives) instead of 1 analytic evaluation, times
however many holes are being summed. This was always the expected shape of
the trade-off (§3's "superposition approximation, not full numerical
relativity" decision, and the multi-hole path's own header comment,
predicted exactly this before it was measured) -- not a bug, and squarely
in "revisit if profiling on the eventual RTX 3090 Ti says it's worth
deriving analytic multi-hole derivatives" territory rather than something
to chase further right now.

## 14. Orbiting bodies that can fall in (implemented)

`metric/circular_orbit.hpp` (shared with the disk shading -- the exact
prograde circular-orbit angular velocity formula was already needed there)
+ `scene/planet.hpp`. Test particles: built from the exact same
`GeodesicState`/RK4 machinery used for photons, just with a timelike
initial condition instead of a null one -- precisely the architectural
reuse DESIGN.md section 7 called out as the reason this wouldn't need its
own system. Integrated on the host (a handful of bodies, cheap compared to
the per-pixel GPU march), rendered by a closest-approach-to-segment check
against each alive planet added into the same per-step loop that already
checks the disk plane.

A subtlety worth recording: a body on an exact circular orbit outside the
ISCO is *stable* and will orbit forever -- there's no dissipation in pure
geodesic motion, so "planets that might fall in" doesn't happen on its own
if every body starts on a marginally-perfect circular orbit. Fixed by
`perturbToDecayingOrbit()`: take a circular-orbit state, scale down its
angular momentum, and re-solve the timelike mass-shell condition (`p.p =
-1`) for `p_t` -- the result is still an exact geodesic, just one with too
little angular momentum to avoid plunging past the ISCO on its first
approach. The default scene gives one of its three planets this treatment;
the other two stay on decorative stable circular orbits.

**A real bug found while validating this**: an initial `dt < 0.5` guard
(meant to reject a huge dt after a stall) was silently skipping the
orbit/planet physics update on *every* frame on this dev machine, because
render time itself is well above 0.5s/frame at sub-1fps here -- so nothing
ever moved. Fixed by clamping dt to a sane maximum instead of rejecting the
update outright; confirmed fixed by watching a planet actually traverse its
orbit and the deliberately-plunging one disappear (captured) over ~16
frames. Worth remembering: any dt-based safety threshold in this codebase
needs to stay wider than "how slow is this dev GPU," not narrower.

## 15. Performance / quality-of-life pass

- **Dynamic resolution scaling**: renders at 45% linear resolution (~20% of
  the pixels) while the camera is actively being flown (mouse-look beyond a
  small jitter threshold, or any movement key held), snapping back to full
  resolution the instant it's still. Free to add: `display/window.cpp`
  already uses `GL_LINEAR` texture filtering, so handing `presentFrame` a
  smaller buffer and letting the existing textured-quad blit stretch it to
  fill the window *is* the upscale step -- no separate upscale code needed.
  This is the single biggest interactive-usability lever available without
  touching the physics/integrator (see the perf numbers in sections 12-13:
  a renderer this far from real-time needs camera movement itself to stay
  responsive even if the settled image takes a while).
- **Startup controls printout**, since the key bindings had only ever lived
  in code comments.
- **F12 screenshot key** (`screenshot_NNN.ppm` in the working directory),
  reusing the same PPM writer the `BH_DUMP_PPM` env var already used for
  scripted testing.
- **Reinhard tone mapping** (`c / (1+c)`) replacing the flat clamp-to-1
  before gamma encoding -- bright disk regions now compress smoothly into
  highlights instead of clipping flat white.
- **Disk color saturation boost + lower default peak temperature**: a first
  attempt at the gray/silver-disk problem below, before actually
  diagnosing it (see section 16) -- kept as a real, if minor, improvement.

## 16. Disk color, actually diagnosed and fixed

Section 15's saturation-boost/lower-peak-temperature tweak was a guess, and
it didn't fix the real problem. Instead of guessing further, added a
diagnostic: `DiskParams::debugTemperatureView` (env var
`BH_DEBUG_DISK_TEMP=1`) renders observed temperature directly as grayscale
(white = peak), bypassing color and brightness entirely. That showed the
actual issue: at the disk's outer edge, temperature was still ~70-80% of
peak, which after gamma correction (which brightens mid-tones a lot) reads
as "basically white" -- there was never enough *range* across the visible
disk for a color gradient to show up, regardless of saturation tricks. Two
causes, both fixed:

1. **The disk was too narrow relative to its inner radius** (outer/inner
   ratio ~3x) for the physical `flux^0.25` falloff to drop far by the outer
   edge. `applyIscoDefault()` now sets `outerRadius = innerRadius * 10`,
   giving the temperature profile room to actually cool toward the edge.
2. **Also added `DiskParams::colorFalloffPower`** (default 0.6, vs. the
   physically-derived 0.25): color now uses `peakK * flux^colorFalloffPower`
   while brightness still uses the real `flux` directly, unaffected. This is
   a labeled, deliberate cheat for visual contrast, not a physical claim --
   the falloff people expect from pictures of accretion disks is steeper
   than pure Stefan-Boltzmann gives at any reasonable disk size once
   redshift/beaming and display gamma are accounted for.

Also fixed while re-tuning: the render kernel's escape radius was a
leftover constant (60M) sized for the old, much smaller default disk.
Framing the new wider disk needs a camera further out than 60M, and a
camera that starts beyond the escape radius makes every ray "escape"
instantly with zero integration -- caught by an oddly-instant render while
testing camera placement, not by inspection (worth remembering: a render
finishing suspiciously fast usually means it did less work than intended,
not that something got faster). Raised to 250.

Also switched tone mapping from **per-channel** to **luminance-based**
Reinhard: compute luminance, tone-map that scalar, then scale all three
channels by the same factor, rather than compressing R/G/B independently.
Per-channel compression pulls a saturated color toward gray exactly where
it's brightest -- the hottest, most interesting part of the disk -- which
was fighting against every other fix here.

Result, visually confirmed: a real white-hot-near-the-shadow to
orange-to-dark-red-at-the-outer-edge gradient, the classic accretion disk
look, rather than the previous flat gray/silver ring.

## 17. Real starfield (HYG catalog), disk wraps horizontally, mouse-look off by default

Three fixes from one round of feedback:

- **Real stars replace the procedural hash-noise starfield and the debug
  grid lines** (the grid had done its job validating lensing back in Phase
  1 and was just ugly by this point). `tools/gen_stars.py` downloads the
  [HYG Database](https://github.com/astronexus/HYG-Database) (Hipparcos +
  Yale Bright Star + Gliese catalogs combined) and filters it to
  naked-eye-visible stars (mag <= 6.0, ~5070 stars), emitting
  `src/render/star_catalog_data.cuh`: a `__device__` array of
  `{theta, phi, mag, ci}` plus a uniform 1-degree grid index (`StarGridCell`
  `{start, count}`) so the render kernel only checks a handful of candidate
  stars per background pixel (3x3 neighborhood of grid cells) instead of
  scanning the whole catalog. Each star's B-V color index converts to
  Kelvin via Ballesteros' formula (`blackbody.cuh::bvToKelvin`) and feeds
  into the *same* `blackbodyColor()` the accretion disk already uses --
  real star colors, not a made-up palette, through code that was already
  written and validated.
  **License note**: the HYG Database is **CC BY-SA 4.0**, not public
  domain -- it requires attribution and share-alike for this specific data
  if redistributed. `star_catalog_data.cuh`'s header comment carries that
  attribution; keep it if the file is copied elsewhere, and mind CC BY-SA
  terms before redistributing the project with this file included.
- **Disk now wraps horizontally instead of vertically** -- a camera-roll
  fix, not a change to the disk or black hole. The disk's long,
  un-foreshortened in-plane axis (world-Y at the default camera position)
  was mapping straight to screen-up; most popular renders show the disk
  wrapping left-right instead (Saturn's-rings-edge-on style). Added a roll
  angle to `CameraController`, rotating the computed right/up vectors
  around forward; `roll = pi/2` swaps which screen axis each disk axis maps
  to. Confirmed: the disk's spin-axis alignment itself was never wrong --
  it's exactly perpendicular to the spin axis by construction (the disk
  lives in z=0, the spin axis is world-Z) and always was; only the
  *camera's* orientation needed fixing.
- **Mouse-look off by default** (`M` to toggle, `BH_MOUSE_LOOK=1` env var) --
  at sub-1fps, FPS-style mouse-look accumulates a large cursor delta
  between frames and felt janky. Cursor starts in normal/free mode to
  match, switching to captured/FPS-style only once mouse-look is turned on.

## 18. Scroll-wheel zoom, event-based input, disk-color framing explained

- **Scroll wheel now zooms** (`camera.verticalFovRadians`, a lens-style FOV
  zoom, not a dolly -- WASD already moves the camera itself). Also
  incidentally the easiest way to see more of the disk's color gradient
  without flying anywhere: a wider FOV from the same spot captures more of
  the disk's angular extent, including its cooler, redder outer regions.
  Confirmed by rendering the default scene at 50 deg vs 95 deg vertical FOV
  from the same camera position -- the narrow FOV mostly shows the hot
  (near-white) inner disk, the wide FOV clearly shows the full
  white-to-orange-to-dark-red gradient. The default framing isn't wrong,
  it's just tighter than the full gradient needs.
- **All toggle keys (spin, disk, orbit, mouse-look, screenshot, Escape)
  switched from polling to GLFW key-callback events.** Polling
  (`glfwGetKey()` once per rendered frame) only sees whatever the key state
  happens to be *at the moment a frame runs*; at the sub-1fps this renderer
  can hit, a full press-and-release can land entirely between two polls and
  never be observed -- not lag, an outright dropped input. Callbacks queue
  every real press event regardless of frame rate, so a fast tap is never
  silently lost, however slow rendering gets. `BH_FOV_DEGREES` env var
  added alongside for scripted testing at a given zoom level.

## 19. Physics toggles and a scripted cinematic flythrough

**Independent physics toggles** (keys `1`/`2`/`3`, env vars
`BH_BEND_LIGHT`/`BH_GRAV_REDSHIFT`/`BH_DOPPLER_REDSHIFT`; `scene/physics_toggles.hpp`):
- **Light bending**: off makes null geodesics travel in straight lines
  instead of integrating the curved path -- the horizon/disk geometry is
  still there (so there's still a shadow silhouette and a disk to hit),
  it's just undistorted: a plain circle, no photon ring, no background
  warping. Implemented as a second position-update mode in the same
  marching loop (straight-line propagation using the ray's fixed initial
  spatial direction, since a covariant spatial momentum component *is* the
  corresponding flat-space velocity component), so it shares the same
  horizon/disk/planet-hit checks as the bent-light path rather than being a
  separate renderer. Visually confirmed: a plain undistorted circular
  shadow silhouette against straight, undistorted stars.
- **Gravitational vs. Doppler redshift**: the disk's combined redshift
  factor `g_total = g_grav * g_doppler` is now decomposed explicitly
  (`disk_shading.cuh::RedshiftParts`) by inserting a *static* observer (zero
  orbital velocity, same construction as the camera tetrad's `e0`) at the
  disk material's position: `g_grav` is the redshift that static observer
  would see (pure gravitational/positional), `g_doppler` is the extra shift
  from the disk's orbital motion relative to that same static observer
  (pure kinematic). Both factors also drive relativistic beaming (the `g^4`
  intensity term uses whichever are enabled) since beaming and redshift are
  the same effect showing up in brightness vs. color. Visually confirmed:
  turning Doppler off removes the approaching/receding brightness asymmetry
  entirely, leaving a radially-symmetric (purely gravitationally-dimmed)
  disk.

**Scripted cinematic flythrough** (`BH_CINEMATIC_DIR=<output dir>`;
`scene/cinematic_path.hpp`): renders a fixed camera path -- wide
establishing shot showing the whole disk, one full orbit around the hole at
that distance, then a smoothstep-eased zoom into a close approach -- to a
PPM sequence at a fixed *virtual* frame rate, independent of how long each
frame actually takes to compute. This is how a renderer this far from
real-time (sections 12-13) gets a smooth *result*: not by making playback
fast, but by decoupling "smooth" (the output video's frame rate) from
"fast" (how long rendering took), the same way any offline-rendered CG
shot works. `tools/`-adjacent by design: no ffmpeg call is made
automatically (not available in this dev environment); the tool prints the
exact `ffmpeg` command to assemble the sequence afterward.

The path deliberately does **not** reuse `CameraController`'s yaw/pitch/up
convention: a full 360-degree orbit around the disk plane necessarily
passes through points where world-Y (the interactive camera's up
reference) is nearly parallel to the view direction -- exactly the
degenerate case a cross-product camera basis can't handle, and is why the
interactive camera needed an explicit roll (section 17/18) rather than
just using this same trick. Using the disk's own normal (world-Z) as the up
reference instead sidesteps the degeneracy entirely for any orbit that
stays close to the disk plane, and as a bonus makes the disk read as
horizontal throughout the whole orbit with no roll correction needed.

Verified end-to-end with a short, low-resolution test sequence (12 frames,
320x180, 2s orbit + 1s zoom): frame 0 is a wide establishing shot, mid-orbit
frames show the same disk shape (correct -- Kerr is axisymmetric, so an
orbit at constant inclination and distance is a symmetry of the spacetime;
only the background stars behind the disk visibly shift) against a
different star background, and the final frame is a dramatic close-in shot
with clear wraparound lensing. A full-resolution, full-length render would
take considerably longer on this hardware (see the fps numbers throughout
this doc) but the mechanism itself is confirmed correct.

**Idea for a future version, not implemented**: since Kerr is exactly
axisymmetric, an orbit that only varies azimuth at fixed inclination can
never show the shadow's shape itself changing (its D-shaped asymmetry for
a spinning hole always looks the same relative to the current viewpoint).
Varying *inclination* over the path instead (e.g. sweeping from near
pole-on to near edge-on) would visibly show the shadow going from circular
to D-shaped, which a pure-azimuth orbit cannot.

## 20. Varying inclination, time dilation, ISCO marker, hot spot, ffmpeg

- **Cinematic path now varies inclination**, not just azimuth, over the
  orbit (one smooth low-high-low cycle per orbit, `CinematicPath::inclinationLowRadians/
  inclinationHighRadians`) -- exactly the fix section 19 flagged as needed,
  since a fixed-inclination orbit can't show Kerr's axisymmetric shadow
  changing shape. Verified: a mid-orbit frame (near the inclination peak)
  shows the disk opening up into a much more face-on view compared to the
  edge-on start/end frames.
- **ffmpeg installed** user-locally (`~/.local/bin`, a static build, no
  root needed -- this machine has no passwordless sudo) since the
  distro package needs root. Used to actually assemble a test cinematic
  sequence into an MP4, confirming the whole pipeline end-to-end rather
  than just trusting the PPM frames looked right individually.
- **Time dilation readout**: `Planet::properTime`, alongside the
  already-tracked `state.t` (coordinate time). For a timelike geodesic
  normalized so `p.p = -1` (true for every planet state this project
  builds), the affine parameter integrated over *is* proper time by
  construction -- so this needed no new integration, just accumulating the
  span `updatePlanets()` already integrates over into a separate field
  alongside the coordinate-time component the state was already tracking.
  Printed to the console once a second (alongside the fps line) for every
  alive planet: coordinate time, proper time, and their ratio. Renamed
  `updatePlanets`'s parameter from the misleading `dtCoordinateTime` to
  `dTau` while touching this -- it was never coordinate time, it's the
  proper-time span to integrate over, and the old name would have actively
  misled anyone reading the time-dilation code next to it.
- **ISCO marker**: `DiskParams::showIscoMarker`, a thin fixed-color ring
  exactly at the inner edge, checked independently of whether the disk
  itself is enabled (restructured the disk-crossing check in raytracer.cu
  so the crossing radius is computed unconditionally, disk hit and ISCO
  marker are then just two independent tests against it) -- so it works
  as a reference even with `K` (disk toggle) off. Verified: a clean thin
  ring, visibly lensed/wrapped behind the shadow same as the disk itself,
  confirming it goes through the same geodesic geometry rather than being
  drawn as a screen-space overlay.
- **Disk hot spot**: `DiskParams::HotSpot`, a bright clump at a fixed disk
  radius whose azimuthal position advances using the *same*
  `circularOrbitOmega` the disk fluid itself uses, so it stays embedded in
  the disk rather than sliding across it. Smooth (Gaussian, no hard edges)
  angular x radial falloff boosts both brightness and temperature on top of
  the disk's normal shading, so it still picks up the same Doppler beaming
  and redshift as the material around it. Verified by diffing a render
  against the same scene with the spot disabled: a clean, localized,
  clump-shaped difference (not scattered noise) right at the expected
  radius -- confirming the effect is real and correctly localized, even
  though at the specific test camera angle it visually blended into the
  already-bright approaching-side arc rather than standing out sharply
  (a framing/phase coincidence, not a bug -- `phase0` moves it).

## 21. Two real bugs found while validating section 20's time dilation readout

Adding the time dilation printout immediately exposed two genuine physics
bugs in the planet code that had been present since Phase "orbiting bodies"
-- neither was visible before because nothing had printed per-planet state
in a way that made them obvious.

**Bug 1 -- wrong root of the mass-shell quadratic.** `perturbToDecayingOrbit`
(`metric/circular_orbit.hpp`) solves `a*p_t^2 + b*p_t + c = 0` for `p_t`
after reducing angular momentum, picking the future-directed (`p_t < 0`)
root. `a = g^tt` is always negative outside the horizon, which *flips*
the usual intuition about which quadratic root comes out more negative:
with `a<0`, `(-b+sqrt(disc))/(2a)` is the more-negative root, not
`(-b-sqrt(disc))/(2a)` -- the code had the sign backwards. Caught directly
by the new readout: the perturbed planet's accumulated coordinate time was
*negative*, i.e. running backward, while the two untouched planets (built
directly by `circularOrbitState`, never routed through this function) had
positive, correctly increasing coordinate time. Fixed by flipping which
root is selected; verified all three planets now show positive time and a
dilation ratio > 1 (as physically required for any bound orbit outside the
horizon), with the plunging planet's ratio highest early on since it's
diving into the region where dilation is strongest.

**Bug 2 -- fixed-step integration wasn't robust enough for a real plunge.**
Fixing bug 1 changed the perturbed orbit's actual trajectory (the wrong
sign was, after all, integrating different, wrong physics), which exposed
a second, independent problem: `updatePlanets` used a plain fixed-step RK4
(`kMaxSubstep = 0.05`), tuned against gentle circular orbits, not the
sharply increasing curvature a genuinely plunging trajectory passes
through near the horizon -- exactly the regime that motivated adaptive
stepping for photons in the first place (section 12). Watching the radius
directly (added a temporary, then kept, radius column in the readout) showed
it shrinking correctly and smoothly (9.00 -> 8.03 -> 6.39 -> 3.59) and then
exploding to r~650 in a single subsequent fixed step -- a clear numerical
blow-up, not physics. Fixed by switching `updatePlanets` to the same
adaptive RKF45 integrator (`integrator/rkf45.hpp`) the render kernel
already uses, with the capture check now run *inside* the substep loop
(via a new `usedStep` output parameter on `adaptiveStep`, needed because
the existing `h` output is the recommended *next* step, not what was
actually used for the step just taken -- a caller tracking progress toward
a target span, unlike the render kernel's "march until some other
termination condition" usage, needs the real value) so a planet is flagged
captured before any step that would carry it into the numerically extreme
region past the horizon, not after. Verified: the plunging planet now
shrinks smoothly through the same radii as before and then is cleanly
captured (disappears from the log, `alive=false`) instead of blowing up;
the stable circular planet is unaffected (still exactly r=12.50 throughout).

**A benchmarking mistake worth remembering**: partway through this work a
suspected ~30x single-hole regression was chased for a while (compile-time
kernel dispatch via `if constexpr`, scalar-unpacking hole data to avoid
struct-reference indirection -- both kept as good GPU practice regardless)
before realizing the actual cause was measuring fps from a single-frame run
(`BH_AUTOEXIT_FRAMES=1`), which bundles one-time CUDA/driver startup cost
(tens of seconds on this machine) into that one frame's reported time.
Steady-state fps (several frames, looking at a later reading) was the right
number all along. Worth remembering before trusting any single-frame timing
here again.

**Performance — measured, and it's the real headline finding:** ~0.08-0.09
fps (≈12.5s/frame) at 1280×720 with `Real = double`. This is 2-3 orders of
magnitude off the 30-60fps real-time target from §8, on this dev machine
(mobile RTX 3050 Ti under WSL2). Ran the float-vs-double experiment flagged
in §8 while investigating: switching `Real` to `float` gave only a ~2x
speedup (0.17 fps) with no visible image degradation at this scene scale.
**Conclusion: precision was not the bottleneck.** The dominant cost is
sheer step count — up to `kMaxSteps=4000` RK4 steps per pixel, each doing 4
substeps × ~7 metric evaluations (1 base + 6 for the 3 finite-difference
directions), each with multiple `sqrt` calls. That points at the two levers
already identified in §8 as the real fix, now with evidence backing which
matters more here:
  1. **Adaptive step size** — most pixels are far from the hole and are
     paying near-constant per-step cost for a ray that barely curves; only
     photon-sphere-adjacent pixels need the small steps.
  2. **Analytic metric derivatives** (docs/kerr_schild_derivatives.md) —
     would cut ~6 of the 7 metric evaluations per RHS call.
  Both were deliberately deferred out of Phase 1 for correctness/robustness
  reasons (see the comments in `metric/geodesic.hpp` and `rk4.hpp`); this
  measurement is the evidence for prioritizing them sooner rather than
  strictly waiting for the §9 Phase 7 slot, since 12s/frame is too slow even
  for comfortable interactive *testing*, let alone real-time use.

## 22. Background sky rebuilt: real point-source stars + NASA Milky Way

Feedback: "why do the stars look so bad -- why can't we just use NASA
images?" Diagnosis of the section 17 starfield, all in `background.cuh`:

- **Every star was a flat, hard-edged disc** of fixed angular radius
  (0.0028 rad, a few pixels at the default view). A pixel either fell inside
  the nearest star's disc and got its full color, or got nothing: coins,
  not points, with aliased edges that shimmered under dynamic resolution.
- **Magnitude set the disc's color, not its total light**, so mag 0 clipped
  to a white blob and mag 6 (0.024) barely cleared the 0.01 ambient. All
  stars were the same size, and only the nearest star counted (no
  accumulation).
- **Too sparse**: ~5k naked-eye stars and no diffuse Milky Way, which is
  most of what makes real sky images look rich.
- **The sky was mirror-imaged.** The mapping phi = atan2(z, x) with pole = +Y
  is an axis swap, i.e. a reflection; render space is right-handed (camera
  right = forward x up). Fixed with eq = (X, -Z, Y), a proper rotation.
  Verified by rendering toward Orion with north up and comparing to NASA's
  reference map: Betelgeuse upper-left of the belt, Rigel lower-right,
  Pleiades/Hyades upper-right, as on the real sky.

**Why not just a NASA texture?** It's the standard approach and is now half
of the answer, but a texture alone has a specific failure mode here. Strong
lensing near the shadow magnifies a tiny patch of sky enormously, so a
texture's baked-in stars blow up into blurry blobs (same for scroll-zoom),
and where lensing compresses the sky it aliases without proper filtering.
So the work is split:

- **Diffuse Milky Way: NASA SVS "Deep Star Maps 2020"**
  (svs.gsfc.nasa.gov/4851), the "milkyway" layer: the full Hipparcos-2 +
  Tycho-2 + Gaia DR2 map with the Hipparcos/Tycho stars removed. It's
  smooth, so magnification just looks like magnified nebulosity.
  `tools/fetch_milkyway.py` downloads the EXR and reorients it (NASA: RA 0h
  centered, increasing left; ours: RA increasing right from column 0). It
  converts to radiance in **magnitude-0-star flux per steradian**, builds
  box-filtered mipmaps, and writes a trivial `.bhsky` file (no EXR
  dependency in C++). `render/sky_texture.cpp` uploads it as a CUDA
  mipmapped half4 texture with trilinear + 16x anisotropic filtering.
  **Calibration**: NASA's values are linear but in arbitrary units. I
  measured against the matching "hiptyc" bright-star layer: summing
  luminance x texel solid angle around ~600 HYG stars of mag 3-7 gives a
  consistent 2.5-2.7e-4 x 10^(-0.4 mag) across bins. Brighter stars read low
  because NASA clips them at 1.0. Sanity check: the whole diffuse layer then
  totals ~130 mag-0 stars' worth of light, vs ~156 for the catalog stars.
- **Point stars: HYG catalog down to mag 9** (~83k stars, filling the
  Hipparcos gap the NASA layer leaves), stored as equatorial unit vectors +
  flux + B-V.

**Two-pass render.** `raytraceKernel` now writes HDR color + the escape
direction per pixel; a new `compositeKernel` adds the sky and tone-maps.
The second pass exists because the sky needs each pixel's **footprint**: the
Jacobian of escape direction w.r.t. screen position, from neighboring
pixels' directions. Each axis takes the smaller of the forward and backward
differences, so pixels next to an image discontinuity across the photon
ring aren't mistaken for extreme demagnification. Where neighbors didn't
escape, it falls back to an isotropic unlensed footprint. That one Jacobian
drives both layers:

- Stars: each star's sky offset is mapped into screen pixels through the
  inverse Jacobian and evaluated against a fixed screen-space profile. The
  profile is a Gaussian core with sigma 0.6 px plus 10% of the flux in a
  4x-wider halo, so bright stars read bigger, as through real optics.
  Brightness = flux x (reference pixel solid angle / this pixel's sky solid
  angle) = flux x magnification, capped at 100x at the critical curve.
  Strongly anisotropic footprints along the Einstein ring stretch stars into
  arcs with no special-casing. The grid search radius now follows the
  footprint and widens in phi toward the poles (the old fixed 3x3-cell
  neighborhood missed stars there).
- Milky Way: sampled with `tex2DGrad` using the footprint's uv derivatives,
  so the mip level and anisotropy follow the lensing. No magnification
  factor: lensing conserves surface brightness.

**Exposure model**: pixel value = exposure x (flux per reference pixel),
with reference pixel = (2 tan(fov/2)/1080)^2 sr. That's independent of
window size and dynamic resolution; zooming in dims diffuse light relative
to stars, like a real camera. At the physically calibrated ratio the Milky
Way is barely visible, as to the naked eye, so `milkyWayGain` (default 6) is
an explicit, documented "long exposure" stretch. Defaults (exposure 40,
gain 6) were tuned by eye on three views: Orion, the galactic center
directly behind the hole, and the default disk view.

**Measured**: no fps change at 1280x720 on the 3050 Ti (0.49 -> 0.52 fps in
the default view, within noise). The composite pass is negligible next to
geodesic integration.

**Found, not fixed**: with 2-3 holes, faint concentric ripples appear in the
Milky Way texture around each hole. They come from small discontinuities in
escape direction between neighboring pixels in the multi-hole integrator
path; single-hole renders are clean. The old flat background hid this, and
the detailed texture exposes it. Candidate cause: the finite-difference
metric derivatives in `multi_black_hole.hpp` interacting with adaptive step
control. Worth looking at separately.

## 23. On-screen controls box, smaller default disk

- **Controls overlay** (`F1` toggles, `BH_HELP=0` starts hidden): a
  translucent box in the top-left listing the key bindings, drawn by
  `GLWindow::drawOverlay()` with legacy GL on top of the frame at native
  window resolution. Text comes from `src/third_party/stb_easy_font.h`
  (Sean Barrett, public domain / MIT), which builds glyphs from untextured
  quads, so there's no font texture or new dependency. Because it's drawn
  in the window, not into the rendered buffer, it stays sharp under dynamic
  resolution and never appears in F12 screenshots or PPM dumps.
- **Disk outer radius 10x -> 5x ISCO** (60M -> 30M at a = 0). With the
  camera pulled back to frame the whole disk (1.75x outer radius), 10x made
  the hole tiny. This doesn't make the disk any less physical: the outer
  edge was always an arbitrary truncation (real disks extend hundreds to
  ~1e5 M). The inner edge (ISCO) and everything near the hole -- lensing,
  beaming, redshift -- are unchanged. For a thin disk (flux ~ r^-3 (1 -
  sqrt(r_isco/r))) the region inside 5x ISCO already emits ~58% of the
  total luminosity (10x: ~76%), and the 30-60M annulus was the dim
  dark-brown outskirts. 5x still shows the full white-to-orange color
  gradient that motivated 10x in section 16. Default camera now starts at
  ~52M.

**Follow-up: the overlay text was blocky.** Not a resolution problem --
stb_easy_font draws each glyph as a handful of rectangles on a ~5x7 grid,
so it's blocky at any size. Replaced with `stb_truetype` (public domain,
vendored): a system TrueType font (DejaVu Sans, then Ubuntu/Liberation,
or `BH_FONT`) is rasterized into an alpha texture at exactly the on-screen
pixel size (window height / 40, so 18px at 720p) and re-baked on resize,
so glyphs map 1:1 to screen pixels. stb_easy_font stays only as the
fallback when no font file is found.
