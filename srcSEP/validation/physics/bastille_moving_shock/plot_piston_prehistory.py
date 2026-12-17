"""Plot the finest matched carried and ambient-reset conditional piston cases."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(source, output):
    receipt = json.loads((source / "receipt.json").read_text())
    if receipt["status"] != "PASS":
        raise ValueError("the timeline needs a completed receipt")
    count = max(row["cells"] for row in receipt["cases"])
    fig, axes = plt.subplots(3, 2, figsize=(12, 9.0), sharex=True, sharey="row")
    for column, hypothesis in enumerate(("lower-contact", "upper-contact")):
        case = source / f"{hypothesis}-n{count}"
        with (case / "timeline.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        join = float(next(r["epoch_s"] for r in rows if r["arm"] == "reset"))
        for arm, label, color, style in (
                ("carried", "Earlier plasma retained", "#1f6098", "-"),
                ("reset", "Ambient reset at join", "#aa4423", "--")):
            values = [r for r in rows if r["arm"] == arm]

            def number(key):
                # Blank detector fields represent no identified transition
                # at that cut and must leave gaps in the plotted trajectory.
                return np.array([float(r[key]) if r[key] else np.nan for r in values])

            t = (number("epoch_s") - join) / 60
            if arm == "carried":
                axes[0, column].plot(t, number("contact_m") / 695700000,
                                     color="0.4", linestyle=":", label="Trial contact")
            radius = number("detected_shock_m") / 695700000
            axes[0, column].plot(t, radius, style, color=color, label=label)
            multiple = number("zone_count") > 1
            axes[0, column].scatter(t[multiple], radius[multiple], s=12, facecolors="none",
                                    edgecolors=color)
            axes[1, column].plot(t, number("mass_kg_per_wb") * 1e3, style, color=color)
            axes[2, column].plot(t, number("thermal_j_per_wb") * 1e-9, style, color=color)
        axes[0, column].set_title(hypothesis.replace("-", " ").capitalize())
        axes[2, column].set_xlabel("Minutes from the last fitted LASCO epoch")
        for ax in axes[:, column]:
            ax.grid(alpha=0.23)
            ax.axvline(0, color="0.3", lw=0.6)
    axes[0, 0].set_ylabel("Radial position (solar radii)")
    axes[1, 0].set_ylabel("Common-shell mass (g/Wb)")
    axes[2, 0].set_ylabel("Common-shell thermal energy (GJ/Wb)")
    axes[0, 0].legend(loc="best", fontsize=9)
    fig.suptitle(f"Bastille Day sensitivity to earlier swept plasma · {count:,} radial cells")
    fig.text(0.5, 0.018,
             "Comparison shell spans the contact to the carried-arm compression centroid. "
             "Open circles mark multiple compression zones. Both tracks are conditional.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.047, 1, 0.956))
    fig.savefig(output, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.source, args.output)
