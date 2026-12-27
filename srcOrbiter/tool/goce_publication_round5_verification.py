#!/usr/bin/env python3
"""Render the mixed-gas plate and matched GOCE verification figures.

The default mode checks the audited archives and extracts two portable
tables.  The --plot-from mode needs only these tables and this script.
All drag inputs are signed projections of gas-on-body forces onto the
bulk gas velocity, in N.  Conversion to microNewtons occurs at display.
"""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import product
from pathlib import Path
import subprocess

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.stats import t


# The numerical CSVs below were already audited against native force files.
# Pin their digests directly so a changed CSV cannot be blessed by editing a
# sibling summary.  The two contrast tables give independent references
# for the recomputed intervals at each step and in each solver.
SLAB = "slab-drag-checks"
SPACECRAFT = "spacecraft-time-step"
REPORTS = {
    "goce-publication-r3b-20261224/final/runs.csv":
        "91c74f2574dbb4b0f77a31aaa3a7abf13c0688b012425ffb5bfb2cbc496ada26",
    "goce-publication-r3b-20261224/final/failed-gates.csv":
        "be12ad0384ac7ad3d94a9d29de153101c45693e70a6b3334a6db0c843ef1aaa6",
    "goce-publication-r4c-time-step-20261224/trajectories.csv":
        "3c559bf8de1e17078a66c00dac9c823281ba77690cbbde63791e6195759a3ed2",
    "goce-publication-r4c-time-step-20261224/contrasts.csv":
        "2965b9b8509d16571d86bc33d0c9a514c14013cfcb0c35d9bfc21da2196d4c92",
    "goce-publication-r3c-mt-20261224/report/contrasts.csv":
        "1f330fdbb0dc41bbf1bf436ab7a9a8aba9754e87b9c9feed5d77af93d61cc583",
}
WALLS = ("dria", "cll")
SPEEDS = (2, 5, 10)
ANGLES = (0, 45, 75, 85)
GASES = ("O_NRLMSIS", "total")
SLAB_LIMIT = 1.959963984540054
GROUPS = ("amps_coarse", "amps_fine", "sparta_coarse", "sparta_fine")
# Signs in each contrast follow the archived definition of the first term
# minus the second.  The two solver-specific refinement comparisons use
# disjoint trajectories even though they have identical physical exposure.
DIFFERENCES = {
    "amps_fine_minus_coarse": ("amps_fine", "amps_coarse"),
    "sparta_fine_minus_coarse": ("sparta_fine", "sparta_coarse"),
    "coarse_amps_minus_sparta": ("amps_coarse", "sparta_coarse"),
    "fine_amps_minus_sparta": ("amps_fine", "sparta_fine"),
}
BLUE = "#115783"
ORANGE = "#AA4612"
INK = "#1F2B32"
GRID = "#D9DFE3"


def read_table(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def save_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def from_archive(root):
    """Keep both scored channels for every run, even when one failed."""
    for name, digest in REPORTS.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Verification archive differs from the recorded input: {name}")
    slabs = root / "goce-publication-r3b-20261224/final"
    steps = root / "goce-publication-r4c-time-step-20261224"
    failed = {(r["seed"], r["gas"]) for r in read_table(slabs / "failed-gates.csv")}
    fields = ("wall", "speed", "angle_deg", "replicate", "seed", "gas",
              "measured_N", "steady_N", "native_se_N", "native_status")
    plate = []
    for record in read_table(slabs / "runs.csv"):
        if record["gas"] in GASES:
            row = {key: record[key] for key in fields}
            row["drag_check"] = "FAIL" if (row["seed"], row["gas"]) in failed else "PASS"
            plate.append(row)
    # The coarse code-to-code interval originated with Round 3.  The three
    # other rows belong to the subsequent matched time-step experiment.
    old = read_table(root / "goce-publication-r3c-mt-20261224/report/contrasts.csv")
    new = read_table(steps / "contrasts.csv")
    checks = {row["contrast"]: [float(row[k]) for k in ("delta_N", "low95_N", "high95_N")]
              for row in new if row["quantity"] == "drag"}
    coarse, = [row for row in old if row["quantity"] == "drag" and row["units"] == "N"]
    checks["coarse_amps_minus_sparta"] = [float(coarse[k]) for k in ("delta", "low95", "high95")]
    return plate, read_table(steps / "trajectories.csv"), checks


def slab_values(rows):
    """Recompute each signed standardized drag residual and verify membership."""
    values = defaultdict(dict)
    pairs = defaultdict(list)
    outcomes = Counter()
    for row in rows:
        key = (row["wall"], int(row["speed"]), int(row["angle_deg"]), row["gas"])
        replicate = int(row["replicate"])
        error = float(row["measured_N"]) - float(row["steady_N"])
        uncertainty = float(row["native_se_N"])
        if uncertainty <= 0 or not np.isfinite([error, uncertainty]).all():
            raise ValueError(f"Invalid force or native uncertainty for {key}")
        z = error / uncertainty
        result = "FAIL" if abs(z) > SLAB_LIMIT else "PASS"
        if result != row["drag_check"] or replicate in values[key]:
            raise ValueError(f"Changed verdict or duplicate replicate for {key}")
        values[key][replicate] = z
        pairs[row["seed"]].append((key[:3], replicate, row["native_status"], result))
        if result == "FAIL":
            outcomes[(row["gas"], int(np.sign(z)))] += 1
    # A pair shares the same physical trajectory.  The native decision is
    # therefore a per-run union of the two failures, not a count of samples.
    if len(pairs) != 192 or set(values) != set(product(WALLS, SPEEDS, ANGLES, GASES)):
        raise ValueError("Incomplete mixed-gas plate matrix")
    if any(set(samples) != set(range(1, 9)) for samples in values.values()):
        raise ValueError("Expected eight distinct replicates in each plate cell")
    for seed, samples in pairs.items():
        if len(samples) != 2 or samples[0][:3] != samples[1][:3]:
            raise ValueError(f"Incorrect pairing of atomic O and mixture for seed {seed}")
        expected = "FAIL" if any(entry[3] == "FAIL" for entry in samples) else "PASS"
        if expected != samples[0][2]:
            raise ValueError(f"Native trajectory decision differs at seed {seed}")
    if outcomes != {("O_NRLMSIS", -1): 5, ("total", 1): 5}:
        raise ValueError("Unexpected distribution of the original drag misses")
    return values


def spacecraft_values(rows, checks):
    """Compute pointwise 95% intervals using entire trajectories as units."""
    samples = {name: {} for name in GROUPS}
    for row in rows:
        group = samples[row["cohort"]]
        index = int(row["trajectory"])
        value = float(row["drag_N"])
        if index in group or not np.isfinite(value):
            raise ValueError(f"Invalid trajectory {row['cohort']}/{index}")
        group[index] = value
    if any(set(group) != set(range(1, 9)) for group in samples.values()):
        raise ValueError("Expected eight trajectories for each solver and step")

    # Each archived entry already pools three equal-duration windows within
    # one realization.  Their temporal covariance stays inside that value.
    groups = {key: np.array(list(group.values())) for key, group in samples.items()}
    means = {name: np.mean(group) for name, group in groups.items()}
    variances = {name: np.var(group, ddof=1) / len(group) for name, group in groups.items()}
    estimates = {}
    for name, sample in groups.items():
        half = t.ppf(0.975, len(sample) - 1) * np.sqrt(variances[name])
        estimates[name] = (means[name], means[name] - half, means[name] + half)
    for name, (left, right) in DIFFERENCES.items():
        delta = means[left] - means[right]
        # Welch-Satterthwaite degrees of freedom account for distinct seed
        # variances in each solver and at each step.  All groups have n=8.
        a, b = variances[left], variances[right]
        df = (a + b) ** 2 / (a ** 2 / 7 + b ** 2 / 7)
        half = t.ppf(0.975, df) * np.sqrt(a + b)
        estimates[name] = (delta, delta - half, delta + half)
        if checks is not None:
            np.testing.assert_allclose(estimates[name], checks[name], rtol=1e-10, atol=1e-18)
    return groups, estimates


def render(fig, output, stem):
    """Use the same physical canvas for opaque vector and 600-dpi raster art."""
    pdf = output / f"{stem}.pdf"
    fig.savefig(pdf, facecolor="white", metadata={"CreationDate": None})
    fig.savefig(output / f"{stem}.png", dpi=600, facecolor="white")
    plt.close(fig)
    # The native Matplotlib 3.1.2 Type 42 EPS backend drops the minus glyph
    # on this host.  Poppler preserves the PDF font map and all vector paths.
    subprocess.run(["pdftops", "-eps", "-level3", str(pdf),
                    str(output / f"{stem}.eps")], check=True)


def plot_slab(output, values):
    """The x offsets separate replicates only and never alter the plotted z."""
    fig, axes = plt.subplots(3, 2, sharex=True, sharey=True, figsize=(6.5, 4.55))
    fig.subplots_adjust(left=0.105, bottom=0.14, right=0.895, top=0.82, hspace=0.13, wspace=0.10)
    for column, wall in enumerate(WALLS):
        axes[0, column].set_title(wall.upper(), fontsize=10, weight="bold", pad=6)
        for row, speed in enumerate(SPEEDS):
            ax = axes[row, column]
            ax.set_xlim(-0.5, 3.5)
            ax.set_ylim(-3.25, 3.25)
            ax.set_xticks(range(len(ANGLES)))
            ax.set_xticklabels(ANGLES)
            ax.set_yticks([-2, 0, 2])
            ax.axhline(0, color="#A5B1B9", lw=0.65)
            for sign in (-1, 1):
                ax.axhline(sign * SLAB_LIMIT, color=INK, ls=(0, (4, 3)), lw=0.8)
            for x in (0.5, 1.5, 2.5):
                ax.axvline(x, color=GRID, lw=0.55)
            for index, angle in enumerate(ANGLES):
                for gas, color, marker, offset in zip(GASES, (BLUE, ORANGE), ("o", "^"), (-0.20, 0.20)):
                    scores = values[wall, speed, angle, gas]
                    # Left to right within a series is the archived replicate
                    # order. The circle around a miss overlays the same point.
                    z = np.array([scores[i] for i in range(1, 9)])
                    x = index + offset + np.linspace(-0.16, 0.16, len(z))
                    ax.plot(x, z, linestyle="none", color=color, marker=marker,
                            ms=3.5, markeredgewidth=0.25, markeredgecolor="white")
                    failed = np.abs(z) > SLAB_LIMIT
                    ax.plot(x[failed], z[failed], linestyle="none", marker="o",
                            ms=6.5, markerfacecolor="none", markeredgecolor=INK, markeredgewidth=0.8)
            if column == 1:
                ax.text(1.03, 0.5, rf"$S_{{\mathrm{{O}}}}={speed}$",
                        transform=ax.transAxes, va="center")
    fig.text(0.5, 0.025, "Incidence angle, deg", ha="center", fontsize=10)
    fig.text(0.015, 0.48, "Drag residual / native standard error", va="center",
             rotation="vertical", fontsize=10)
    handles = [Line2D([], [], marker="o", ls="none", color=BLUE, label="Atomic O", ms=5),
               Line2D([], [], marker="^", ls="none", color=ORANGE, label="Mixture", ms=5),
               Line2D([], [], color=INK, ls=(0, (4, 3)), lw=0.8, label="±1.96 limits"),
               Line2D([], [], color=INK, marker="o", ls="none", markerfacecolor="none",
                      label="Failed drag check", ms=6)]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False,
               handlelength=1.6, columnspacing=1.4, handletextpad=0.4)
    render(fig, output, SLAB)


def plot_spacecraft(output, groups, estimates):
    """Show trajectory scatter and differences between independent cohorts."""
    fig, axes = plt.subplots(2, 1, figsize=(6.5, 4.40))
    fig.subplots_adjust(left=0.265, right=0.704, bottom=0.13, top=0.91, hspace=0.82)
    labels = [("AMPS, coarse", "AMPS, fine", "SPARTA, coarse", "SPARTA, fine"),
              ("Fine − coarse, AMPS", "Fine − coarse, SPARTA",
               "AMPS − SPARTA, coarse", "AMPS − SPARTA, fine")]
    for index, ax in enumerate(axes):
        ax.set_ylim(3.5, -0.5)
        ax.set_yticks(range(4))
        ax.set_yticklabels(labels[index])
        ax.tick_params(axis="y", length=0, pad=6)
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.axhline(1.5, lw=0.6, color=GRID)
        if index == 0:
            ax.set_xlim(154.0, 156.0)
            ax.set_xticks(np.arange(154.0, 156.1, 0.5))
            ax.set_xlabel("Drag, µN")
            names = GROUPS
            colors = (BLUE, BLUE, ORANGE, ORANGE)
            title = "(a) Trajectory and ensemble means"
        else:
            ax.set_xlim(-0.8, 0.8)
            ax.set_xticks(np.arange(-0.8, 0.81, 0.4))
            ax.axvline(0, lw=0.95, color=INK)
            ax.set_xlabel("Drag difference, µN")
            names = tuple(DIFFERENCES)
            colors = (BLUE, ORANGE, INK, INK)
            title = "(b) Time-step and solver differences"
        ax.text(-0.575, 1.13, title, weight="bold", fontsize=10, transform=ax.transAxes)
        ax.text(1.03, 1.13, "Estimate [95% CI], µN", weight="bold", transform=ax.transAxes)
        for y, (name, color) in enumerate(zip(names, colors)):
            mean, lower, upper = np.array(estimates[name]) * 1e6
            if index == 0:
                # A small vertical offset separates the individual trajectories
                # from their ensemble interval without changing abscissas.
                ax.plot(groups[name] * 1e6, np.full(8, y - 0.18), linestyle="none",
                        marker="o", markerfacecolor="white", color=color, ms=3.4, mew=0.85)
            ax.errorbar(mean, y + (0.18 if index == 0 else 0), xerr=upper - mean,
                        fmt="D", color=color, ms=4.2, lw=1.3, capsize=2.6, capthick=1.0)
            text = f"{mean:.2f} [{lower:.2f}, {upper:.2f}]" if index == 0 else (
                f"{mean:+.3f} [{lower:+.3f}, {upper:+.3f}]")
            ax.text(1.03, y, text.replace("-", "−"), va="center",
                    transform=ax.get_yaxis_transform(), fontsize=8.5)
    render(fig, output, SPACECRAFT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="directory for publication figures and tables")
    parser.add_argument("--plot-from", type=Path, help="regenerate from both portable CSV tables")
    args = parser.parse_args()
    if args.plot_from is None:
        base = Path(__file__).resolve().parents[2] / "test_output/srcOrbiter"
        slab, spacecraft, checks = from_archive(base)
    else:
        slab = read_table(args.plot_from / f"{SLAB}.csv")
        spacecraft = read_table(args.plot_from / f"{SPACECRAFT}.csv")
        checks = None
    values = slab_values(slab)
    groups, estimates = spacecraft_values(spacecraft, checks)
    args.output.mkdir(parents=True, exist_ok=True)
    save_table(args.output / f"{SLAB}.csv", slab)
    save_table(args.output / f"{SPACECRAFT}.csv", spacecraft)
    # Keep searchable, embedded TrueType labels in the vector outputs.
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "axes.linewidth": 0.7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
                         "xtick.color": INK, "ytick.color": INK}):
        plot_slab(args.output, values)
        plot_spacecraft(args.output, groups, estimates)


if __name__ == "__main__":
    main()
