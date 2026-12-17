"""Plot the calibrated C3 sectors and fit-independent brightness edge picks."""

import argparse
import copy
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np

from prepare_event import digest


def plot(source, output):
    receipt = json.loads((source/"independent-edges.json").read_text())
    data = source/"independent-edge-profiles.npz"
    if digest(data) != receipt["profiles_sha256"]:
        raise ValueError("profile array hash differs from edge receipt")
    with np.load(data) as packet:
        radius = packet["radius_rsun"]
        pa = packet["position_angle_deg"]
        # The radial factor suppresses the common near-Sun intensity range.
        # It is a display transform only, with no effect on the measured picks.
        fixed = packet["fixed_msb"]*radius**3
    bound = np.nanquantile(np.abs(fixed), .99)
    colors = SymLogNorm(linthresh=.02*bound, vmin=-bound, vmax=bound)
    cmap = copy.copy(plt.cm.RdBu_r)
    cmap.set_bad(".8")
    fig, axes = plt.subplots(3, 4, figsize=(14, 10), sharex=True, sharey=True,
                            constrained_layout=True)
    for ax, row, values in zip(axes.flat, receipt["exposures"], fixed):
        mesh = ax.pcolormesh(pa, radius, values.T, shading="nearest", cmap=cmap, norm=colors)
        for sector in row["sectors"]:
            picks = [p["projected_rsun"] for p in sector["edges"]]
            ax.scatter([sector["pa_deg"]]*len(picks), picks,
                       s=7, facecolor="#202020", edgecolor="white", linewidth=.3)
        ax.set_title(row["reception_utc"][11:19], loc="left", fontsize=10)
        ax.set_xlim(-5, 355)
        ax.set_xticks([0, 90, 180, 270])
    for ax in axes.flat[len(fixed):]:
        ax.set_visible(False)
    fig.colorbar(mesh, ax=[ax for ax in axes.flat if ax.get_visible()], shrink=.82,
                 label=r"Fixed-reference brightness difference × $(r/R_{\odot})^3$ [MSB]")
    for ax in axes[-1, :3]:
        ax.set_xlabel("Position angle [degrees]")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"Projected radius [$R_{\odot}$]")
    fig.suptitle("Bastille Day LASCO C3 brightness edges · 14 July 2000 reception UTC\n"
                 "Angles increase north through east. Dots mark candidate edges. Grey indicates missing coverage.",
                 fontsize=13)
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.source, args.output)
