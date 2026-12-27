#!/usr/bin/env python3
"""Render the nitrogen force measurements in NASA TP-3701 Tables 5–8 and 21–24.

The sole input is n2-force-measurements.csv from the NASA table readback.
It preserves printed precision, including trailing zeroes. The figure can
be reproduced outside AMPS with NumPy, Matplotlib and Poppler's pdftops.
"""
import argparse
import csv
from decimal import Decimal
import hashlib
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation
import numpy as np


TABLE_SHA256 = "3406443b3aca7a6428e0c98dd78345cb4beba4c6c8039a9a237905a61d20d0c7"
ANGLES = (0, 25, 50, 75, 85)
SPECIMENS = {
    "solar-array": "ISS solar array",
    "sio2-kapton": "SiO₂–Kapton",
    "kapton": "Kapton",
    "z93-al": "Z-93 aluminum",
}
BEAMS = {1870: ("#006C9D", "o"), 3180: ("#B84C13", "s")}
INK = "#192C3D"
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9.5,
    "mathtext.fontset": "dejavusans", "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .7, "axes.edgecolor": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "text.color": INK, "axes.axisbelow": True, "legend.frameon": False,
    "pdf.fonttype": 42, "figure.facecolor": "white",
    "savefig.transparent": False, "savefig.facecolor": "white",
}


def read_measurements(tables_path):
    """Check source identity and reconstruct every engineering bar independently."""
    path = Path(tables_path) / "n2-force-measurements.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != TABLE_SHA256:
        raise ValueError(f"Expected the archived NASA force measurement digest for {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    grouped = {}
    for row in rows:
        key = row["specimen"], int(row["incident_mean_speed_m_s"])
        for field in ("fn", "ft"):
            # The 10% engineering allowance applies to each nonzero measured
            # coefficient. Decimal retains the original least significant
            # printed place (e.g. 1.00). Zero shear at incidence zero is the
            # tabulated symmetry convention and gets no additional allowance.
            value = Decimal(row[field])
            last_place = Decimal(1).scaleb(value.as_tuple().exponent)
            error = abs(value) / 10 + last_place / 2 if value else Decimal(0)
            if not np.isclose(float(error), float(row[field + "_envelope"]), atol=1e-15, rtol=0):
                raise ValueError(f"Inconsistent uncertainty at {key}, {row['incidence_deg']} degrees")
        grouped.setdefault(key, []).append(row)
    for material in SPECIMENS:
        for speed in BEAMS:
            if tuple(int(r["incidence_deg"]) for r in grouped[material, speed]) != ANGLES:
                raise ValueError(f"Unexpected incidence series for {material}, {speed} m/s")
    return grouped


def pressure_offsets(records):
    """Return the interval for a nonnegative constant outgoing normal speed / V.

    For a collimated beam at theta from the normal, f_n = cos(theta) + b.
    An angle-independent mean return speed at a fixed specimen and incident
    speed requires an intersection over all five measured pressure ranges.
    This test uses no assumed specimen temperature.
    """
    ordinate = np.array([float(r["fn"]) for r in records]) - np.cos(np.radians(ANGLES))
    halfwidth = np.array([float(r["fn_envelope"]) for r in records])
    return max(0., float(np.max(ordinate - halfwidth))), float(np.min(ordinate + halfwidth))


def render(tables_path, figures_path):
    """Draw all 40 published force pairs and the two momentum-transfer limits."""
    grouped = read_measurements(tables_path)
    destination = Path(figures_path)
    destination.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 4, sharex=True, sharey="row", figsize=(6.5, 4.45))
        fig.subplots_adjust(left=.105, right=.987, bottom=.134, top=.773, hspace=.18, wspace=.132)
        angles = np.linspace(0., 85., 250)
        cosine = np.cos(np.radians(angles))
        for column, material in enumerate(SPECIMENS):
            pressure, shear = axes[:, column]
            pressure.set_title(SPECIMENS[material], fontsize=9.5, pad=8)
            for ax in (pressure, shear):
                ax.set_xlim(-6, 92)
                ax.set_xticks([0, 25, 50, 75])
                ax.tick_params(axis="both", length=3, pad=3)
                ax.grid(axis="y", color="#DCE3E8", lw=.65)
            pressure.set_ylim(.05, 2.085)
            pressure.set_yticks([.5, 1, 1.5, 2])
            shear.set_ylim(-.08, 1.18)
            shear.set_yticks([0, .25, .5, .75, 1])

            # All coefficients use the incident rate times molecular mass
            # times the mean incident speed. No further cosine factor enters
            # the shear and pressure on an illuminated flat specimen.
            pressure.plot(angles, 2*cosine, "--", color=INK, lw=1.15)
            shear.plot(angles, np.zeros_like(angles), "--", color=INK, lw=1.15)
            shear.plot(angles, np.sin(np.radians(angles)), color=INK, lw=1.15)
            for speed, (color, marker) in BEAMS.items():
                records = grouped[material, speed]
                lower, upper = pressure_offsets(records)
                if lower > upper:
                    raise ValueError(f"No compatible pressure offset for {material} at {speed} m/s")
                # The curve illustrates the midpoint of the allowed interval.
                # It is inferred from these very data and cannot establish
                # a temperature, surface property or independent prediction.
                pressure.plot(angles, cosine + (lower+upper)/2, color=color, lw=1.0)
                # Separate coincident markers on the printed page by ±2.2 pt.
                # This translation is a display transform only. All numerical
                # quantities and the analytical lines use the native angles.
                shift = -2.2 if speed == 1870 else 2.2
                offset = ScaledTranslation(shift/72, 0., fig.dpi_scale_trans)
                for axis, key in ((pressure, "fn"), (shear, "ft")):
                    center = [float(r[key]) for r in records]
                    error = [float(r[key+"_envelope"]) for r in records]
                    axis.errorbar(ANGLES, center, yerr=error, fmt=marker, ms=3.8, mew=.85,
                                  mfc=color if speed == 1870 else "white", mec=color, ecolor=color,
                                  capsize=1.65, elinewidth=.95, transform=axis.transData+offset)
        axes[0, 0].set_ylabel(r"Pressure coefficient $f_n$")
        axes[1, 0].set_ylabel(r"Shear coefficient $f_t$")
        fig.text(.55, .025, "Incidence angle from the surface normal (deg)", ha="center", fontsize=9.5)
        # Ordering fills the legend column by column. Both colored pressure
        # curves share the speed assignment of their corresponding markers.
        legend = []
        for speed, (color, marker) in BEAMS.items():
            legend.extend([Line2D([], [], color=color, ls="", marker=marker, ms=4.8,
                                  mfc=color if speed == 1870 else "white",
                                  label=f"{speed:,} m/s, measured"),
                           Line2D([], [], color=color, lw=1, label=f"{speed:,} m/s, pressure shape")])
        legend.extend([Line2D([], [], color=INK, ls="--", lw=1.15, label="Specular"),
                       Line2D([], [], color=INK, lw=1.15, label="Diffuse shear")])
        fig.legend(handles=legend, loc="upper center", bbox_to_anchor=(.518, .997), ncol=3,
                   handletextpad=.45, handlelength=1.8, columnspacing=1.4, fontsize=8.7)
        for extension in ("pdf", "png"):
            fig.savefig(destination / f"nitrogen-forces.{extension}", dpi=600)
        plt.close(fig)
    # EPS via the PDF preserves all embedded glyphs on Matplotlib 3.1.2.
    subprocess.run(["pdftops", "-eps", str(destination / "nitrogen-forces.pdf"),
                    str(destination / "nitrogen-forces.eps")], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables_path", type=Path)
    parser.add_argument("figures_path", type=Path)
    args = parser.parse_args()
    render(args.tables_path, args.figures_path)
