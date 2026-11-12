#!/usr/bin/env python3
"""Download NASA's Milky Way background map and convert it into the
renderer's sky texture format (assets/milkyway_<size>.bhsky).

Source: NASA/Goddard Space Flight Center Scientific Visualization Studio,
"Deep Star Maps 2020", https://svs.gsfc.nasa.gov/4851 -- built from
Hipparcos-2, Tycho-2 and Gaia DR2 (Gaia DR2: ESA/Gaia/DPAC). The
"milkyway" layer is the full star map with every Hipparcos/Tycho star
removed: the diffuse glow of ~1.7 billion faint stars. The bright stars are
drawn as real point sources from the HYG catalog instead (tools/gen_stars.py),
which stays sharp under strong lensing magnification where a texture would
blur. See DESIGN.md section 22.

Requires numpy and OpenEXR (pip install numpy OpenEXR), e.g.:
    uv run --with numpy --with OpenEXR tools/fetch_milkyway.py --size 8k

Output format (.bhsky, little-endian):
    char[8]  magic "BHSKY001"
    uint32   width, height, mip_levels, reserved(0)
    then mip_levels images, largest first, each height x width x RGB float16.
    Row 0 = north celestial pole (colatitude theta = (row+0.5)/height * pi),
    column j = right ascension (j+0.5)/width * 2pi, increasing to the right.
    Values are sky radiance in units of "magnitude-0 star flux per
    steradian" -- the same flux unit the point stars use, so the two layers
    are on one physical brightness scale (see CALIBRATION below).

Calibration (--calibrate): NASA's maps are linear but in arbitrary units.
Measured once against the matching "hiptyc" bright-star layer by summing
map luminance x texel solid angle around ~600 catalog stars of magnitude
3-7 (brighter stars are clipped at 1.0 in NASA's map and read low):
    sum(lum * solid_angle) = CALIBRATION * 10^(-0.4 mag)
with CALIBRATION ~ 2.6e-4, consistent across magnitude bins (2.5e-4 to
2.7e-4 medians). Re-run with --calibrate to reproduce.
"""
import argparse
import math
import os
import struct
import sys
import urllib.request

import numpy as np

BASE_URL = "https://svs.gsfc.nasa.gov/vis/a000000/a004800/a004851/"
CALIBRATION = 2.6e-4
LUMA = np.array([0.2126, 0.7152, 0.0722])

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASSETS = os.path.join(ROOT, "assets")
DOWNLOAD = os.path.join(ASSETS, "download")


def fetch(name):
    os.makedirs(DOWNLOAD, exist_ok=True)
    path = os.path.join(DOWNLOAD, name)
    if os.path.exists(path):
        return path
    print(f"downloading {BASE_URL + name} ...", file=sys.stderr)
    tmp = path + ".part"
    urllib.request.urlretrieve(BASE_URL + name, tmp)
    os.replace(tmp, path)
    return path


def read_exr(path):
    import OpenEXR
    with OpenEXR.File(path) as f:
        return f.channels()["RGB"].pixels.astype(np.float32)


def calibrate(hyg_csv):
    import csv
    import random
    img = read_exr(fetch("hiptyc_2020_4k.exr")).astype(np.float64)
    H, W, _ = img.shape
    lum = img @ LUMA
    theta = (np.arange(H) + 0.5) / H * math.pi
    omega = (2 * math.pi / W) * (math.pi / H) * np.sin(theta)

    def star_sum(ra_h, dec_deg, rad_deg=0.25):
        u = (0.5 - ra_h / 24.0) % 1.0  # NASA layout: RA 0h centered, increasing left
        cx, cy = int(u * W), int((90 - dec_deg) / 180.0 * H)
        ry = int(rad_deg / 180 * H) + 1
        tot = 0.0
        for y in range(max(0, cy - ry), min(H, cy + ry + 1)):
            rx = min(W // 2, int(rad_deg / 360 * W / max(math.sin(theta[y]), 1e-3)) + 1)
            xs = np.arange(cx - rx, cx + rx + 1) % W
            tot += lum[y, xs].sum() * omega[y]
        return tot

    rows = []
    with open(hyg_csv, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            try:
                m, de = float(r["mag"]), float(r["dec"])
            except ValueError:
                continue
            if r["hip"] and abs(de) < 60:
                rows.append((float(r["ra"]), de, m))
    random.seed(1)
    for lo, hi in [(3, 4), (4, 5), (5, 6), (6, 7)]:
        sel = [s for s in rows if lo <= s[2] < hi]
        random.shuffle(sel)
        cs = sorted(star_sum(ra, de) / 10 ** (-0.4 * m) for ra, de, m in sel[:150])
        print(f"mag {lo}-{hi}: median calibration {cs[len(cs) // 2]:.3e}")


def convert(size, out_path):
    img = read_exr(fetch(f"milkyway_2020_{size}.exr"))
    H, W, _ = img.shape
    # NASA layout: RA 0h at the horizontal center, RA increasing to the
    # left. Ours: column j at RA (j+0.5)/W*2pi, increasing to the right.
    # Source column for ours j is (W/2 - 1 - j) mod W (exact, no resampling).
    src_cols = (W // 2 - 1 - np.arange(W)) % W
    img = img[:, src_cols, :]
    img = np.maximum(img, 0.0) / CALIBRATION  # -> mag-0 flux per steradian

    levels = [img]
    while levels[-1].shape[0] > 1:
        a = levels[-1]
        levels.append(0.25 * (a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2]))

    with open(out_path, "wb") as f:
        f.write(b"BHSKY001")
        f.write(struct.pack("<4I", W, H, len(levels), 0))
        for lvl in levels:
            f.write(np.ascontiguousarray(lvl.astype(np.float16)).tobytes())

    lum = img @ LUMA.astype(np.float32)
    print(f"wrote {out_path}: {W}x{H}, {len(levels)} mip levels; radiance "
          f"median {np.median(lum):.3g}, 99.9th pct {np.percentile(lum, 99.9):.3g}, "
          f"max {lum.max():.3g} (mag-0 flux / sr)", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--size", default="8k", choices=["4k", "8k", "16k"],
                    help="texture width (8k ~ 270 MB on disk and ~360 MB of GPU memory with mips; "
                         "16k is ~4x that)")
    ap.add_argument("--calibrate", metavar="HYG_CSV",
                    help="re-measure the flux calibration against the HYG catalog instead of converting")
    args = ap.parse_args()
    if args.calibrate:
        calibrate(args.calibrate)
        return
    os.makedirs(ASSETS, exist_ok=True)
    convert(args.size, os.path.join(ASSETS, f"milkyway_{args.size}.bhsky"))


if __name__ == "__main__":
    main()
