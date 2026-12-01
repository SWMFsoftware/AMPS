#!/usr/bin/env python3
"""Digitize the MAVEN/IUVS Ni and Fe radiance profiles of 3I/ATLAS (2025-10-03 07:25, case 2) from obs/Picture1.png.

The figure (supplied by the user, 2026-11-30) has two panels:
  left:  Ni radiance (kR), 227.0-237.0 nm;    right: Fe radiance (kR), 245.0-255.5 nm;
  bottom axis: spatial element 0..31;  top axis: relative distance from the comet (1e5 km);
  filled circles: radiance;  dashed lines: the 2-sigma envelope (label "2 sigma" in the panel);
  open circles around some points (elements 10-16): marked by the authors, meaning not stated in the figure.

Calibration is taken from the tick marks themselves (pixel positions measured in the image, not typed in by hand):
  bottom axis: 32 ticks, elements 0..31 (major every 5); top axis: 4 major ticks at -2, 0, 2, 4 (1e5 km);
  left axis: 25 ticks, major every 0.02 kR from 0.10 (top frame) to -0.02 (bottom frame).
Points: filled discs found by a morphological opening (disc radius 10 px removes the 3-6 px lines);
value = centroid.  The 2-sigma envelope: thin dark pixels (dashed lines) after masking the discs, their rings,
and the solid polyline; at each element the upper and lower dashed lines are fitted by a straight line within
+-0.35 element, each side of the element separately, and evaluated at the element (mean of the two sides).  sigma = (upper - lower)/4.

Usage: digitize_iuvs_profiles.py PNG [--out CSV]   (default: ../reference/iuvs_case2_ni_fe_profiles_digitized.csv)
"""
from __future__ import annotations

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

import argparse

ROOT = Path(__file__).resolve().parent.parent
# The source figure is not stored in the repository; pass its path.  The digitized table records its SHA-256.
EXPECTED_PNG_SHA256 = "1b22329a10cd63c376488ea5ce094195a6aa4b41de61c01368448572f7889878"
PNG = None
OUT = ROOT / "reference" / "iuvs_case2_ni_fe_profiles_digitized.csv"
MAXSEP = 300  # px (0.032 kR): largest distance searched between a point and its 2-sigma line


def load_gray():
    img = Image.open(PNG).convert("RGBA")
    bg = Image.new("RGBA", img.size, (255, 255, 255, 255))
    bg.alpha_composite(img)  # transparent pixels -> white
    return np.asarray(bg.convert("L")).astype(int)


def groups(a, gap=1):
    out, cur = [], [a[0]]
    for v in a[1:]:
        if v - cur[-1] <= gap:
            cur.append(v)
        else:
            out.append(cur)
            cur = [v]
    out.append(cur)
    return [float(np.mean(c)) for c in out]


def frame(dark, c0, c1):
    """Frame rows/cols: lines that cover most of the panel."""
    rs = dark[:, c0:c1].sum(1)
    rows = [i for i in range(len(rs)) if rs[i] > 0.72 * (c1 - c0)]
    cs = dark[300:1300, :].sum(0)
    cols = [j for j in range(c0, c1) if cs[j] > 900]
    r = groups(rows)
    c = groups(cols)
    return dict(top=r[0], bot=r[-1], left=c[0], right=c[-1])


def ticks(dark, p):
    L, R, T, B = int(round(p["left"])), int(round(p["right"])), int(round(p["top"])), int(round(p["bot"]))
    xb = groups(list(np.where(dark[B + 3:B + 9, L - 3:R + 4].all(0))[0] + L - 3))
    xt_all = groups(list(np.where(dark[T - 9:T - 3, L - 3:R + 4].all(0))[0] + L - 3))
    # major top ticks are 23 px long, minor ones shorter
    xt = [x for x in xt_all if dark[T - 20, int(round(x))]]
    yl = groups(list(np.where(dark[T - 3:B + 4, L - 10:L - 4].all(1))[0] + T - 3))
    return xb, xt, yl


def main():
    global PNG, OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("png", type=Path)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    PNG, OUT = args.png, args.out
    if hashlib.sha256(PNG.read_bytes()).hexdigest() != EXPECTED_PNG_SHA256:
        print(f"warning: {PNG} is not the figure digitized on 2026-11-30 (sha256 differs)")
    g = load_gray()
    dark = g < 128
    rows = []
    yy, xx = np.mgrid[-10:11, -10:11]
    disk = (xx ** 2 + yy ** 2) <= 100
    for panel, (c0, c1), atom, window in (("left", (300, 1950), "Ni", "227.0-237.0"),
                                          ("right", (2300, 4000), "Fe", "245.0-255.5")):
        p = frame(dark, c0, c1)
        xb, xt, yl = ticks(dark, p)
        assert len(xb) == 32, (panel, len(xb))
        assert len(xt) == 4, (panel, xt)
        assert len(yl) == 25, (panel, len(yl))
        # element -> x: least squares over the 32 ticks
        e = np.arange(32)
        ax, bx = np.polyfit(e, xb, 1)
        # distance (1e5 km) -> x over the 4 major top ticks
        d = np.array([-2.0, 0.0, 2.0, 4.0])
        ad, bd = np.polyfit(d, xt, 1)
        # kR -> y over the 25 left ticks (0.10 at the top, step 0.005)
        v = 0.10 - 0.005 * np.arange(25)
        ay, by = np.polyfit(v, yl, 1)
        km_per_element = ax / ad * 1e5
        center_element = (bd - bx) / ax
        resid_x = np.max(np.abs(ax * e + bx - xb))
        resid_y = np.max(np.abs(ay * v + by - yl))
        print(f"{panel}: frame {p}; {km_per_element:.0f} km/element; comet at element {center_element:.3f}; "
              f"tick fit residual x {resid_x:.2f} px, y {resid_y:.2f} px")

        T, B, L, R = int(p["top"]), int(p["bot"]), int(round(p["left"])), int(round(p["right"]))
        sub = dark[T + 3:B - 2, L - 30:R + 30]
        op = ndi.binary_opening(sub, structure=disk)
        lab, n = ndi.label(op)
        pts = {}
        for k, sl in enumerate(ndi.find_objects(lab)):
            m = lab[sl] == k + 1
            cy, cx = ndi.center_of_mass(m)
            cy += sl[0].start + T + 3
            cx += sl[1].start + L - 30
            el = (cx - bx) / ax
            ie = int(round(el))
            full = m.sum() > 900  # discs clipped by the frame have ~1/3 of the area
            if not full:
                # clipped disc at the frame: the x centroid is biased, the y centroid is not
                cx = ax * ie + bx
            pts[ie] = dict(x=ax * ie + bx, y=cy, clipped=not full, dx=el - ie)
        # mask for the dashed lines: remove discs (r <= 22), rings (r <= 30), solid polyline (+-6 px)
        H, W = dark.shape
        Y, X = np.mgrid[0:H, 0:W]
        keep = dark.copy()
        keep[:T + 4, :] = False
        keep[B - 3:, :] = False
        keep[:, :L + 4] = False
        keep[:, R - 3:] = False
        win = np.zeros_like(keep)
        win[T + 4:B - 3, L + 4:R - 3] = True
        for ie, q in pts.items():
            r2 = (X[T:B, L:R] - q["x"]) ** 2 + (Y[T:B, L:R] - q["y"]) ** 2
            keep[T:B, L:R] &= r2 > 30 ** 2
        ks = sorted(pts)
        for a, b in zip(ks[:-1], ks[1:]):
            if b != a + 1:
                continue
            x0, y0, x1, y1 = pts[a]["x"], pts[a]["y"], pts[b]["x"], pts[b]["y"]
            xs = np.arange(int(x0), int(x1) + 1)
            ys = y0 + (xs - x0) * (y1 - y0) / (x1 - x0)
            for xc, yc in zip(xs, ys):
                lo, hi = int(yc - 7), int(yc + 8)
                keep[max(lo, 0):hi, xc] = False
        # text labels in the corners ("Oct 03 07:25", window, "2 sigma") are outside the dashed-line search below
        for ie, q in sorted(pts.items()):
            cols = np.arange(int(q["x"] - 0.35 * ax), int(q["x"] + 0.35 * ax) + 1)
            up, lo = [], []
            for xc in cols:
                ycol = np.where(keep[T + 4:B - 3, xc])[0] + T + 4
                cand = groups(list(ycol), gap=2) if len(ycol) else []
                # in each column take the dash nearest to the point on each side, within MAXSEP px
                # (excludes the panel text near the top of the frame)
                above = [yv for yv in cand if q["y"] - MAXSEP < yv < q["y"]]
                below = [yv for yv in cand if q["y"] < yv < q["y"] + MAXSEP]
                if above:
                    up.append((xc, max(above)))
                if below:
                    lo.append((xc, min(below)))
            def at_x(sel):
                # The dashed polyline has its vertex at the element: fit the two sides separately and average
                # their values at the vertex (one fit across a sharp vertex would cut the apex).
                vals = []
                for side in (-1, 1):
                    a = np.array([pt for pt in sel if side * (pt[0] - q["x"]) > 0], float)
                    if len(a) >= 4:
                        vals.append(np.polyval(np.polyfit(a[:, 0], a[:, 1], 1), q["x"]))
                return float(np.mean(vals)) if vals else np.nan
            yu, ylo = at_x(up), at_x(lo)
            # ring check (open circle around the point, radius 24 px, thin anti-aliased line): fraction of
            # pixels darker than 200 on r = 23, 24, 25 px; 0.6-0.96 for ringed points, < 0.1 otherwise
            ang = np.linspace(0, 2 * np.pi, 360, endpoint=False)
            ring = 0
            for rr in (23, 24, 25):
                xr = np.clip((q["x"] + rr * np.cos(ang)).astype(int), 0, W - 1)
                yr = np.clip((q["y"] + rr * np.sin(ang)).astype(int), 0, H - 1)
                ring = max(ring, (g[yr, xr] < 200).mean())
            val = (q["y"] - by) / ay
            vu = (yu - by) / ay if np.isfinite(yu) else np.nan
            vl = (ylo - by) / ay if np.isfinite(ylo) else np.nan
            dist = (ax * ie + bx - bd) / ad * 1e5
            rows.append(dict(atom=atom, window_nm=window, spatial_element=ie, distance_km=round(dist, 0),
                             radiance_kR=round(val, 5), upper_2sigma_kR=round(vu, 5) if np.isfinite(vu) else "",
                             lower_2sigma_kR=round(vl, 5) if np.isfinite(vl) else "",
                             sigma_kR=round((vu - vl) / 4, 5) if np.isfinite(vu) and np.isfinite(vl) else "",
                             circled=int(ring > 0.6), clipped_at_frame=int(q["clipped"])))
        missing = sorted(set(range(32)) - set(pts))
        print(f"{panel}: {len(pts)} points; elements without a disc inside the frame: {missing}")
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    sha = hashlib.sha256(PNG.read_bytes()).hexdigest()
    print(f"wrote {OUT} (source {PNG.name} sha256 {sha})")


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    main()
