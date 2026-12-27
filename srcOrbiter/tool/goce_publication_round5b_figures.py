#!/usr/bin/env python3
"""Render journal figures from the fixed GOCE mechanism tables.

Usage: goce_publication_round5b_figures.py TABLE_DIRECTORY FIGURE_DIRECTORY
The three source CSVs plus manifest.json are sufficient for a figure replay.
Dependencies are Matplotlib, NumPy and Poppler's pdftops. Output uses
embedded fonts in EPS/PDF and a 600 dpi white-background PNG for every figure.
"""
import argparse
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


INK = "#192C3D"
BLUE = "#006C9D"
ORANGE = "#B84C13"
GRID = "#DCE3E8"
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": .7, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 9,
    "legend.handletextpad": .5, "legend.columnspacing": 1.2,
    "pdf.fonttype": 42, "figure.facecolor": "white",
    "savefig.transparent": False, "savefig.facecolor": "white",
}


def series(rows, key):
    return np.array([float(row[key]) for row in rows])


def save(fig, output, name):
    """Preserve a common page size so all three formats align in a manuscript."""
    for extension in ("pdf", "png"):
        fig.savefig(output / f"{name}.{extension}", dpi=600)
    plt.close(fig)
    # Matplotlib 3.1.2 on Passion omits the minus glyph from the Type 42
    # EPS subset. Use the complete PDF subset for the vector EPS as well.
    subprocess.run(["pdftops", "-eps", str(output / f"{name}.pdf"),
                    str(output / f"{name}.eps")], check=True)


def wall_plot(rows, output):
    """Show the observed epoch span separately from the signed facet split."""
    by_wall = {r["model"]: r for r in rows if r["reference"] == "dria"}
    keys = ["diffuse", "maxwell", "cll", "folded-e0", "folded-e05"]
    labels = ["Diffuse", "Maxwell", "CLL", "Folded, e = 0", "Folded, e = 0.5"]
    ordered = [by_wall[key] for key in keys]
    y = np.arange(len(keys))[::-1]
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.5, 3.15), sharey=True)
    fig.subplots_adjust(left=.173, right=.981, top=.807, bottom=.198, wspace=.20)
    for ax in (left, right):
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=GRID, linewidth=.6)
        ax.tick_params(axis="y", length=0, pad=5)
        ax.axvline(0, color="#667783", linewidth=.9)
    left.set_yticks(y)
    left.set_yticklabels(labels)
    left.set_ylim(-.55, 4.55)
    left.set_xlim(-2.78, .48)
    left.set_xticks([-2.5, -2, -1.5, -1, -.5, 0])
    left.hlines(y, series(ordered, "min_delta_deceleration_um_s2"),
                series(ordered, "max_delta_deceleration_um_s2"), lw=2.25, color=BLUE)
    left.plot(series(ordered, "delta_deceleration_um_s2"), y, "D", color=INK,
              markeredgecolor="white", markeredgewidth=.7, markersize=6)
    left.set_xlabel("Deceleration change (µm/s²)", labelpad=6)
    left.legend(handles=[Line2D([], [], marker="D", ls="", color=INK, markersize=5, label="Mean"),
                         Line2D([], [], lw=2.25, color=BLUE, label="Epoch range")],
                ncol=2, loc="lower center", bbox_to_anchor=(.5, 1.04), handlelength=1.5)

    # These bars are changes in signed force projected onto the gas axis
    # and normalized by q. A positive component can offset a negative one.
    right.set_xlim(-.98, .34)
    right.set_xticks([-.9, -.6, -.3, 0, .3])
    for delta, field, color in ((.155, "normal", BLUE), (-.155, "tangential", ORANGE)):
        right.barh(y+delta, series(ordered, "delta_" + field + "_drag_area_m2"),
                   height=.25, color=color)
    right.set_xlabel("Mean drag-area change (m²)", labelpad=6)
    right.legend(handles=[Patch(facecolor=BLUE, label="Normal"), Patch(facecolor=ORANGE, label="Tangential")],
                 ncol=2, loc="lower center", bbox_to_anchor=(.5, 1.04), handlelength=1.2)
    for ax, letter in zip((left, right), ("a", "b")):
        ax.text(-.01, 1.118, f"({letter})", weight="bold", transform=ax.transAxes, va="center")
    save(fig, output, "wall-mechanisms")


def orbit_plot(epochs, changes, output):
    """Plot two different identities for the time-varying effective area."""
    rows = [r for r in epochs if r["model"] == "dria"]
    split = [r for r in changes if r["model"] == "dria" and r["reference"] == "first_epoch"]
    times = [datetime.fromisoformat(r["utc"]) for r in rows]
    if len(times) != 50 or [r["utc"] for r in rows] != [r["utc"] for r in split]:
        raise ValueError("Incomplete or unmatched development epochs")
    minutes = np.array([(t - times[0]).total_seconds()/60 for t in times])
    fig, axes = plt.subplots(3, 1, figsize=(6.5, 5.65), sharex=True)
    fig.subplots_adjust(left=.126, right=.981, top=.935, bottom=.095, hspace=.443)

    def lines(ax, letter, label, terms, limits, ticks):
        # Solid black points mark the sampled resultant or product. Distinct
        # dash patterns identify the two terms in monochrome print.
        ax.set_ylabel(label, labelpad=5)
        ax.set_ylim(*limits)
        ax.set_yticks(ticks)
        ax.set_xlim(-1, 179)
        ax.grid(axis="y", color=GRID, lw=.65)
        ax.axhline(0, lw=.75, color="#75828D")
        for (name, values), color, pattern, marker, width in zip(
                terms, (INK, BLUE, ORANGE), ("-", (0, (5, 2)), (0, (2, 1.5))),
                ("o", None, None), (1.05, 1.45, 1.45)):
            ax.plot(minutes, values, color=color, linestyle=pattern, marker=marker,
                    markersize=2.7, lw=width, label=name)
        ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(.51, 1.), borderaxespad=.25)
        ax.text(0, 1.113, f"({letter})", weight="bold", transform=ax.transAxes, va="center")

    lines(axes[0], "a", "Drag change\n(mN)",
          [("Total", 1e3*series(split, "drag_change_N")),
           ("Dynamic pressure term", 1e3*series(split, "pressure_term_N")),
           ("Drag-area term", 1e3*series(split, "drag_area_term_N"))], (-1, 10), [0, 3, 6, 9])

    def relative(field):
        values = series(rows, field)
        return 100 * (values/values[0] - 1)

    lines(axes[1], "b", "Change from\nfirst epoch (%)",
          [("Drag area", relative("drag_area_m2")), ("Projected area", relative("projected_area_m2")),
           ("Drag coefficient", relative("drag_coefficient"))], (-32, 37), [-30, -15, 0, 15, 30])
    lines(axes[2], "c", "Drag-area change\n(m²)",
          [("Total", series(split, "drag_area_change_m2")),
           ("Mass-fraction term", series(split, "mass_fraction_term_m2")),
           ("Species-response term", series(split, "species_response_term_m2"))],
          (-.25, .245), [-.2, -.1, 0, .1, .2])
    axes[2].set_xticks(np.arange(0, 176, 25))
    axes[2].set_xlabel("Elapsed time from 28 October 2013, 21:02:20 UTC (min)", labelpad=5)
    save(fig, output, "orbit-decomposition")


def render(source, output):
    """Check the archived table digests before assuming fixed display limits."""
    manifest = json.loads((source / "manifest.json").read_text())

    def data(name):
        path = source / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["tables_sha256"][name]:
            raise ValueError(f"Wrong table digest for {path}")
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream))

    contrasts, epochs, changes = map(data, ("wall-contrasts.csv", "epochs.csv", "changes.csv"))
    output.mkdir(exist_ok=True)
    with plt.rc_context(STYLE):
        wall_plot(contrasts, output)
        orbit_plot(epochs, changes, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path)
    parser.add_argument("figures", type=Path)
    args = parser.parse_args()
    render(args.tables, args.figures)
