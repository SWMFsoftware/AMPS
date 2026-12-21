#!/usr/bin/env python3
"""Recover plotted oxygen-beam data for the GOCE surface-scattering study.

Requires NumPy, SciPy, Pillow, Matplotlib, PyMuPDF and Poppler's pdfimages.
The calibrations apply only to the exact PDF editions below.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import fitz
import matplotlib
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import maximum_filter
from scipy.signal import fftconvolve

matplotlib.use("Agg")
import matplotlib.pyplot as plt


SOURCES = {
    "xu": ("10.1007/s12567-025-00628-5",
           "0016e391ff72f44957c3f17e03138ea969e1628e7c9f2beb971c5897a51eb37c"),
    "jorge": ("10.1021/acs.jpcc.5c01627",
              "d493b25246b705e4cb57f9f705ed5af164083603031793c6b492e4433c085cb3"),
}
XU_CAL = {
    # X-axis tick locations from the original embedded bitmaps. Depth runs
    # downward in the bitmap. The y lists run upward in data coordinates.
    "6x": [844.5, 970, 1096, 1222, 1347.5],
    "6b": [443.5, 338.5, 234, 129.5, 25.5],
    "6d": [862, 758, 654, 549, 444],
    "8x": [882, 998, 1113.5, 1229, 1344.5, 1459.5],
    "8b": [431.5, 366.5, 301.5, 236.5, 171.5, 106.5],
    "8d": [855, 790, 725, 660, 595, 530],
    "9x": [208.5, 324, 439.5, 555, 670, 785.5],
    "9Al": [432.5, 366.5, 301, 235.5, 169.5, 104],
    "9FEP": [859.5, 793.5, 728, 662.5, 597, 531.5],
    # Polar origin (vertical axis and baseline), two labeled radial ticks.
    "5b": [1064.5, 386, 264, 142],
    "5d": [1064.5, 859, 737, 615],
}
JORGE_POLAR = [
    ("a", "FEP", 60, 163.558, 126.799, -1),
    ("b", "FEP", 45, 175.518, 126.799, 1),
    ("c", "Alodine", 60, 163.558, 195.868, -1),
    ("d", "Alodine", 45, 175.518, 195.868, 1),
]
# Point centers read from the enlarged source bitmaps in dense or overplotted
# series. The keys record the figure, material, incidence and specimen tilt.
# These are image coordinates. A series is allowed to have gaps. In particular,
# a curve or a partial glyph with an unclear legend symbol cannot supply a row.
REVIEWED_CENTERS = {
    (5, "Alodine", 60, 0): [
        (1065, 313), (1071, 316), (1077, 315), (1084, 317), (1091, 319),
        (1097, 320), (1104, 321), (1111, 323), (1117, 325), (1123, 328),
        (1128, 333), (1130, 339), (1128, 351), (1125, 359), (1120, 367),
        (1103, 378), (1083, 384),
    ],
    (5, "Alodine", 45, 0): [
        (1073, 289), (1081, 289), (1090, 292), (1098, 297), (1107, 300),
        (1113, 306), (1122, 310), (1130, 315),
    ],
    (5, "Alodine", 30, 0): [(1103, 283)],
    (5, "Alodine", 15, 0): [(1027, 369), (1032, 376), (1039, 381), (1051, 385)],
    (8, "Alodine", 60, 0): [(882, 320), (911, 311), (940, 305)],
    (8, "Alodine", 45, 0): [(969, 291), (998, 285), (1027, 273), (1056, 263), (1085, 253)],
    (8, "Alodine", 30, 0): [(1056, 252), (1085, 246), (1114, 243)],
    (8, "Alodine", 15, 0): [(1143, 230), (1171, 217), (1200, 210)],
    (8, "Alodine", 0, 0): [(1229, 197), (1258, 191), (1316, 178), (1402, 169)],
    (8, "FEP", 60, 0): [(882, 793), (911, 783), (940, 770), (969, 761), (998, 750), (1027, 741)],
    (8, "FEP", 45, 0): [(969, 752), (998, 743), (1027, 734), (1056, 727)],
    (8, "FEP", 30, 0): [(1056, 717), (1085, 713), (1114, 699), (1143, 690), (1200, 665)],
    (8, "FEP", 15, 0): [(1143, 675), (1172, 672), (1200, 658), (1230, 654)],
    (8, "FEP", 0, 0): [(1229, 640), (1258, 636), (1287, 629), (1316, 625),
                         (1345, 618), (1374, 610), (1402, 606)],
    (9, "Alodine", 60, 20): [(225, 332), (256, 315), (287, 303), (381, 253), (590, 192)],
    (9, "Alodine", 45, 20): [(321, 292), (352, 277), (382, 265), (559, 197)],
    (9, "Alodine", 60, 45): [(320, 273), (362, 255), (405, 239), (450, 223),
                             (497, 209), (550, 200)],
    (9, "Alodine", 45, 45): [(579, 189), (621, 181), (663, 176), (708, 169)],
    (9, "FEP", 60, 20): [(225, 781), (256, 773), (287, 762),
                           (351, 744), (382, 730), (412, 716), (594, 636)],
    (9, "FEP", 45, 20): [(321, 734), (352, 722), (383, 714), (639, 623)],
    (9, "FEP", 60, 45): [(320, 748), (362, 720), (405, 698), (450, 678),
                          (497, 657), (550, 637), (614, 610)],
    (9, "FEP", 45, 45): [(579, 641), (621, 637), (664, 621), (708, 613)],
}
ENERGY = "fractional_translational_energy_transfer"
THETA = "final_polar_angle_deg"
CHI = "deflection_angle_deg"
FIELDS = (
    "source", "doi", "figure", "panel", "material", "series",
    "incidence_deg", "specimen_tilt_deg", "x_quantity", "x", "y_quantity",
    "y", "x_readback_bound", "y_readback_bound", "plotted_low", "plotted_high",
    "source_x", "source_y", "method",
)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def row(source, figure, panel, material, series, incidence, tilt,
        x_quantity, x, y_quantity, y, dx, dy, px, py, method, limits=("", "")):
    return dict(zip(FIELDS, (
        source, SOURCES[source][0], figure, panel, material, series, incidence,
        tilt, x_quantity, round(x, 5), y_quantity, round(y, 6),
        round(dx, 6), round(dy, 6), *limits, round(px, 4), round(py, 4), method,
    )))


def calibrated_axis(pixel_ticks, labels):
    slope, intercept = np.polyfit(pixel_ticks, labels, 1)
    if max(abs(slope * np.asarray(pixel_ticks) + intercept - labels)) > abs(slope):
        raise ValueError("Axis tick locations disagree by more than one pixel or point")
    return lambda value: slope * value + intercept, abs(slope)


def color_masks(bitmap):
    red, green, blue = np.moveaxis(np.asarray(bitmap), -1, 0)
    return {
        "yellow": (red > 195) & (green > 195) & (blue < 115),
        "red": (red > 175) & (green < 105) & (blue < 100),
        "blue": (red < 115) & (green < 115) & (blue > 170),
        "green": (red < 80) & (green > 80) & (blue < 85),
        "orange": (red > 190) & (green >= 105) & (green < 190) & (blue < 120),
    }


def find_markers(mask, radius, minimum):
    """Match marker interiors and penalize color outside the glyph.

    Occluded glyphs can have a lower score. Retain only separated maxima.
    A soft center fit uses the central three-by-three samples of the score.
    """
    half = radius + 5
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    distance = np.hypot(xx, yy)
    inner = distance <= radius - 1
    ring = (distance >= radius + 2) & (distance <= radius + 4)
    template = inner / inner.sum() - 0.7 * ring / ring.sum()
    score = fftconvolve(mask, template, mode="same")
    candidates = np.argwhere((score >= minimum) &
                             (score == maximum_filter(score, size=2 * radius - 3)))
    for y, x in candidates:
        if y == 0 or x == 0 or y + 1 == score.shape[0] or x + 1 == score.shape[1]:
            continue
        patch = score[y - 1:y + 2, x - 1:x + 2]
        weights = np.exp(20.0 * (patch - score[y, x]))
        subpixel = np.arange(-1, 2)
        yield (x + np.dot(weights.sum(axis=0), subpixel) / weights.sum(),
               y + np.dot(weights.sum(axis=1), subpixel) / weights.sum(),
               score[y, x])


def xu_candidates(bitmap, bounds, specs):
    left, top, _, _ = bounds
    masks = color_masks(bitmap.crop(bounds))
    for color, incidence, minimum in specs:
        for x, y, score in find_markers(masks[color], 9, minimum):
            yield incidence, 0, x + left, y + top, score, "raster_template"


def xu_rows(pdf, output):
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        images = {}
        for page, figures in ((10, (5,)), (11, (6,)), (12, (7, 8)), (13, (9,))):
            prefix = tmp / str(page)
            subprocess.run(["pdfimages", "-f", str(page), "-l", str(page), "-png",
                            str(pdf), str(prefix)], check=True)
            for index, figure in enumerate(figures):
                with Image.open(tmp / f"{page}-{index:03}.png") as image:
                    images[figure] = image.convert("RGB")
    expected = {5: (1418, 1014), 6: (1418, 1008), 8: (1501, 1033), 9: (827, 988)}
    if any(images[figure].size != size for figure, size in expected.items()):
        raise ValueError("Unexpected source image dimensions")

    results = []
    for figure in expected:
        image = images[figure]
        overlay = image.copy()
        draw = ImageDraw.Draw(overlay)
        for material, panel in (("Alodine", "b"), ("FEP", "d")):
            alodine = material == "Alodine"
            if figure == 5:
                cx, cy, tick_200, tick_400 = XU_CAL["5" + panel]
                delta = (cy - tick_400) / 400
                if abs(cy - tick_200 - 200 * delta) > 1:
                    raise ValueError("Polar tick calibration is inconsistent")
                bounds = (970, 246, 1290, 398) if alodine else (967, 607, 1290, 873)
                colors = zip(("orange", "green", "red", "blue", "yellow"), range(0, 61, 15))
                specs = [(color, incidence, 0.60) for color, incidence in colors]
                if alodine:
                    specs = []
                x_quantity, y_quantity = "signed_in_plane_final_angle_deg", "relative_flux"
            elif figure in (6, 8):
                xlabels = np.arange(0, 81, 20) if figure == 6 else np.arange(40, 141, 20)
                ylabels = np.arange(5) / 10 if figure == 6 else np.arange(6) / 5
                xaxis, xunit = calibrated_axis(XU_CAL[f"{figure}x"], xlabels)
                yaxis, yunit = calibrated_axis(XU_CAL[f"{figure}{panel}"], ylabels)
                if figure == 6:
                    bounds = (832, 232, 1361, 444) if alodine else (832, 678, 1361, 862)
                    specs = [(color, incidence, 0.46)
                             for color, incidence in zip(
                                 ("orange", "green", "blue", "red", "yellow"), range(0, 61, 15))]
                    x_quantity, y_quantity = THETA, "thermal_desorption_flux_fraction"
                else:
                    bounds = (872, 150, 1416, 331) if alodine else (872, 591, 1416, 805)
                    specs = []
                    x_quantity, y_quantity = CHI, ENERGY
            else:
                panel = "Al" if alodine else "FEP"
                xaxis, xunit = calibrated_axis(XU_CAL["9x"], np.arange(40, 141, 20))
                yaxis, yunit = calibrated_axis(XU_CAL["9" + panel], np.arange(6) / 5)
                bounds = (199, 156, 740, 344) if alodine else (199, 590, 741, 808)
                specs = []
                x_quantity, y_quantity = CHI, ENERGY

            retained = {}
            candidates = list(xu_candidates(image, bounds, specs)) if specs else []
            candidates.extend(
                (incidence, tilt, px, py, 1., "reviewed_raster_marker")
                for (fig, name, incidence, tilt), points in REVIEWED_CENTERS.items()
                if (fig, name) == (figure, material)
                for px, py in points
            )
            for incidence, tilt, px, py, score, method in candidates:
                pixels = 4
                if figure == 5:
                    radius = np.hypot(px - cx, cy - py)
                    if radius < 18:
                        continue  # The original graph cannot resolve angle at its origin.
                    x = np.degrees(np.arctan2(px - cx, cy - py))
                    y = radius / delta
                    dx, dy = np.degrees(np.arcsin(pixels / radius)), pixels / delta
                    if not -90 <= x <= 92:
                        continue
                else:
                    x, y = xaxis(px), yaxis(py)
                    dx, dy = pixels * xunit, pixels * yunit
                    if not 0 <= y <= 1:
                        continue
                if method == "raster_template":
                    # In-plane scans have a five-degree detector increment.
                    # Keep actual measured centers and use the grid only to
                    # reject curve fragments and duplicate identifications.
                    nominal = round(x / 5) * 5
                    if abs(x - nominal) > 1.1:
                        continue
                    key = incidence, tilt, nominal
                else:
                    key = incidence, tilt, round(px), round(py)
                if key in retained and retained[key][0] >= score:
                    continue
                retained[key] = score, row(
                    "xu", figure, panel, material, "measurement", incidence, tilt,
                    x_quantity, x, y_quantity, y, dx, dy, px, py, method,
                )
            for _, point in retained.values():
                px, py = point["source_x"], point["source_y"]
                draw.line((px - 3, py, px + 3, py), fill="white", width=2)
                draw.line((px, py - 3, px, py + 3), fill="black", width=1)
                results.append(point)
        overlay.save(output / f"xu-figure-{figure}-overlay.png")
    return results


def color(path, field):
    values = path.get(field)
    return tuple(round(100 * number) for number in values) if values else None


def midpoint(rectangle):
    return ((rectangle.x0 + rectangle.x1) / 2, (rectangle.y0 + rectangle.y1) / 2)


def vertices(path):
    return [path["items"][0][1]] + [item[2] for item in path["items"]]


def jorge_energy(drawings):
    xaxis, xunit = calibrated_axis([112.045, 138.876, 165.707, 192.538, 219.368, 246.199],
                                   np.arange(25, 151, 25))
    yaxis, yunit = calibrated_axis([330.308, 310.305, 290.302, 270.299, 250.296, 230.293],
                                   np.arange(6) / 5)
    for path in drawings:
        rect = path["rect"]
        stroke, fill = color(path, "color"), color(path, "fill")
        if not (126 < rect.x0 < rect.x1 < 232 and 239 < rect.y0 <= rect.y1 < 317):
            continue
        if rect.width > 50 and stroke in ((12, 47, 70), (100, 50, 5)):
            material = "FEP" if stroke == (12, 47, 70) else "Alodine"
            dash = path["dashes"]
            incidence = 60 if dash in ("[] 0", "[ 9.699 2.424 1.516 2.424 ] 0") else 45
            for px, py in vertices(path):
                yield row("jorge", 13, "energy", material, "3D-RAW", incidence, "",
                          CHI, xaxis(px), ENERGY, yaxis(py), .05 * xunit, .05 * yunit,
                          px, py, "vector_polyline_vertex")
        elif fill == (57, 68, 83) and abs(rect.width - 4.167) < .015 and abs(rect.height - 4.167) < .015:
            px, py = midpoint(rect)
            yield row("jorge", 13, "energy", "FEP", "measurement", "", "",
                      CHI, xaxis(px), ENERGY, yaxis(py), .1 * xunit, .1 * yunit,
                      px, py, "full_vector_marker")
        elif fill == (98, 73, 52) and abs(rect.width - rect.height) < .015 and (
            abs(rect.width - 4.822) < .015 or abs(rect.width - 5.893) < .015
        ):
            px, py = midpoint(rect)
            yield row("jorge", 13, "energy", "Alodine", "measurement", "", "",
                      CHI, xaxis(px), ENERGY, yaxis(py), .1 * xunit, .1 * yunit,
                      px, py, "full_vector_marker")


def jorge_polar(drawings):
    outer_radius = 57.557
    for path in drawings:
        rect = path["rect"]
        if path["type"] not in ("f", "fs") or not (2.9 < rect.width < 4.7):
            continue
        fill = color(path, "fill")
        choices = {
            # The plotted legend shows a square for untilted data. The
            # caption calls it a circle. The legend and paths agree.
            (12, 47, 70): (0, 3.263, 3.263),
            (37, 47, 71): (20, 4.614, 4.614),
            (62, 47, 72): (45, 3.103, 2.952),
            (39, 39, 40): ("", 3.589, 3.589),
        }
        if fill not in choices:
            continue
        tilt, width, height = choices[fill]
        if abs(rect.width - width) > .04 or abs(rect.height - height) > .04:
            continue
        if tilt == "" and not any(item[0] == "c" for item in path["items"]):
            continue
        px, py = midpoint(rect)
        if tilt == 45:
            # A regular pentagon's circumcenter is below its box center.
            py = rect.y0 + width / (2 * np.cos(np.pi / 10))
        for panel, material, incidence, cx, cy, side in JORGE_POLAR:
            u, v = (px - cx) * side, cy - py
            radius = np.hypot(u, v)
            if min(u, v) < -.20 or not 2 < radius <= outer_radius + .2:
                continue
            angle = np.degrees(np.arctan2(max(0, u), max(0, v)))
            yield row("jorge", 13, panel, material, "3D-RAW" if tilt == "" else "measurement",
                      incidence, tilt, THETA, angle, "normalized_plot_radius",
                      radius / outer_radius, np.degrees(np.arcsin(.2 / radius)),
                      .2 / outer_radius, px, py, "full_vector_marker")


def jorge_integrals(drawings):
    xaxis, xunit = calibrated_axis([367.455, 411.307, 455.159, 499.01], [0, 20, 40, 60])
    yaxes = [calibrated_axis([425.817, 316.894], [lo, hi])
             for lo, hi in ((.3, .9), (0, .3))]
    gray = []
    for path in drawings:
        r = path["rect"]
        if not (365 < r.x0 <= r.x1 < 502 and 325 < r.y0 <= r.y1 < 412):
            continue
        stroke, fill = color(path, "color"), color(path, "fill")
        if stroke in ((12, 47, 70), (100, 50, 5)) and r.width > 131 and len(path["items"]) == 4:
            quantity = int(stroke == (100, 50, 5))
            # Both orange lines are solid. Use the matching outlined marker
            # at the last plotted incidence to identify the material.
            points = vertices(path)
            end = points[-1]
            marker = [p for p in drawings if color(p, "color") == stroke
                      and np.linalg.norm(np.asarray(midpoint(p["rect"])) - end) < .015
                      and 3 < p["rect"].width < 4 and 3 < p["rect"].height < 6]
            if len(marker) != 1:
                raise ValueError("Ambiguous Figure 14 material marker")
            material = "Alodine" if len(marker[0]["items"]) == 8 else "FEP"
            for px, py in points:
                yaxis, yunit = yaxes[quantity]
                bars = [p["rect"] for p in drawings if color(p, "color") == stroke
                        and p["rect"].width < .015 and p["rect"].height > 1
                        and abs(p["rect"].x0 - px) < .015
                        and p["rect"].y0 < py < p["rect"].y1
                        and abs(midpoint(p["rect"])[1] - py) < .04]
                if len(bars) > 1:
                    raise ValueError("Ambiguous Figure 14 error bar")
                limits = (round(yaxis(bars[0].y1), 6), round(yaxis(bars[0].y0), 6)) if bars else ("", "")
                yield row("jorge", 14, "integrals", material, "beam_derived_estimate",
                          "", "", "incident_angle_deg", round(xaxis(px)),
                          ("energy_accommodation", "trapping_probability")[quantity],
                          yaxis(py), .05 * xunit, .05 * yunit, px, py,
                          "vector_polyline_vertex", limits)
        elif fill == (58, 58, 60) and 3.8 < r.width < 4.75:
            # Translucent strokes clip some horizontal edges of the gray
            # markers. All accepted glyphs retain their full vertical height.
            if abs(r.height - 4.715) < .02 or abs(r.height - 7.084) < .02:
                px, py = midpoint(r)
                gray.append((px, py, "Alodine" if r.height < 6 else "FEP"))
    for material in ("Alodine", "FEP"):
        markers = sorted((round(xaxis(px) / 15) * 15, py)
                         for px, py, name in gray if name == material)
        if [angle for angle, _ in markers] != [0, 0, 15, 15, 30, 30, 45, 45, 60, 60]:
            raise ValueError("Expected two 3D-RAW markers at each Figure 14 incidence")
        for index, (angle, py) in enumerate(markers):
            quantity = index % 2  # Higher points use the blue, left-hand scale.
            px = 367.455 + 131.555 * angle / 60
            yaxis, yunit = yaxes[quantity]
            yield row("jorge", 14, "integrals", material, "3D-RAW", "", "",
                      "incident_angle_deg", angle,
                      ("energy_accommodation", "trapping_probability")[quantity],
                      yaxis(py), .05 * xunit, .1 * yunit, px, py, "vector_marker_vertical_center")


def plot_readback(rows, output):
    fig, panels = plt.subplots(3, 2, figsize=(10, 10), constrained_layout=True)
    for axis, material in zip(panels[0], ("Alodine", "FEP")):
        for incidence, marker in ((45, "s"), (60, "o")):
            flux = [r for r in rows if r["source"] == "xu" and r["figure"] == 5
                    and r["material"] == material and r["incidence_deg"] == incidence]
            axis.errorbar([r["x"] for r in flux], [r["y"] for r in flux],
                          xerr=[r["x_readback_bound"] for r in flux],
                          yerr=[r["y_readback_bound"] for r in flux],
                          fmt=marker, markersize=3, label=f"Incidence {incidence}°")
        axis.set(title=f"Xu Figure 5 · {material}", xlabel="Signed final angle (°)",
                 ylabel="Relative O flux (plot units)")
        axis.legend()
    for axes, material in zip(panels[1:].T, ("Alodine", "FEP")):
        for axis, (quantity, label) in zip(axes, (("energy_accommodation", "Energy accommodation"),
                                                 ("trapping_probability", "Trapping probability"))):
            for series, marker, legend in (
                ("beam_derived_estimate", "o", "Beam-derived estimate"), ("3D-RAW", "s", "3D-RAW")
            ):
                points = sorted((r for r in rows if r["source"] == "jorge" and r["figure"] == 14
                                 and r["material"] == material and r["y_quantity"] == quantity
                                 and r["series"] == series), key=lambda r: r["x"])
                axis.plot([r["x"] for r in points], [r["y"] for r in points],
                          marker=marker, markersize=4, label=legend)
                for r in points:
                    if r["plotted_low"] != "":
                        axis.vlines(r["x"], r["plotted_low"], r["plotted_high"], color="tab:blue")
            axis.set(title=f"Jorge Figure 14 · {material}", xlabel="Incident angle (°)", ylabel=label)
            axis.legend()
    fig.savefig(output / "beam-readback.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xu", type=Path, required=True)
    parser.add_argument("--jorge", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    for source in SOURCES:
        if sha256(getattr(args, source)) != SOURCES[source][1]:
            parser.error(f"{source} PDF checksum differs from the calibrated edition")
    args.output.mkdir(parents=True, exist_ok=True)
    rows = xu_rows(args.xu, args.output)
    with fitz.open(args.jorge) as document:
        paths = document[12].get_drawings()
        rows.extend(jorge_polar(paths))
        rows.extend(jorge_energy(paths))
        rows.extend(jorge_integrals(paths))
    counts = Counter()
    for (source, figure), name in (
        (("xu", 5), "xu-figure-5-flux"), (("xu", 6), "xu-figure-6-thermal-fraction"),
        (("xu", 8), "xu-figure-8-in-plane-energy"), (("xu", 9), "xu-figure-9-tilted-energy"),
        (("jorge", 13), "jorge-figure-13"), (("jorge", 14), "jorge-figure-14"),
    ):
        points = [record for record in rows if (record["source"], record["figure"]) == (source, figure)]
        if not points:
            raise ValueError(f"No records found for {name}")
        with (args.output / (name + ".csv")).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(sorted(points, key=lambda p: (
                p["panel"], p["material"], p["series"], str(p["incidence_deg"]),
                str(p["specimen_tilt_deg"]), p["x_quantity"], p["y_quantity"], p["x"], p["y"],
            )))
        counts.update((name, r["panel"], r["material"], r["series"], r["y_quantity"]) for r in points)
    plot_readback(rows, args.output)
    manifest = {
        "source": {name: {"doi": doi, "sha256": digest} for name, (doi, digest) in SOURCES.items()},
        "script_sha256": sha256(Path(__file__)),
        "source_pdf_pages": {"xu": {"5": 10, "6": 11, "8": 12, "9": 13}, "jorge": {"13": 13, "14": 13}},
        "xu_tick_calibration": XU_CAL,
        "counts": [{"file": k[0] + ".csv", "panel": k[1], "material": k[2], "series": k[3],
                    "quantity": k[4], "n": v} for k, v in sorted(counts.items())],
        "sha256": {path.name: sha256(path) for path in sorted(args.output.iterdir())
                   if path.suffix in (".csv", ".png")},
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Recovered {len(rows)} plotted points and curve vertices in {args.output}")


if __name__ == "__main__":
    main()
