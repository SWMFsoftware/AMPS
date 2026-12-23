"""Regenerate the slab diagnostic figure and its plotted values from windows.csv."""

import csv
import math
from statistics import mean

from goce_slab_integration import DRAG_LIMIT, OXYGEN


def label(row):
    law, _, angle, *_ = row["state"].split("-")
    gas = "O" if row["gas"] == OXYGEN else "total"
    model = law.capitalize() if row["campaign"].startswith("v2") else law.upper()
    return f"{model} {int(angle[1:])}°  {gas}"


def series(rows):
    """Separate the selected historical cases from their independent repeats."""
    checked = [r for r in rows if r["gas"] in (OXYGEN, "total")]
    early = [r for r in checked if r["window"] == "early_200"]
    original = [r for r in early if r["campaign"] == "v2_original" and r["historical_run_status"] == "FAIL"]
    v2 = []
    for r in original:
        # The original five low-S misses all missed on the total. The
        # remaining high-S miss involved O only. Do not average O and total.
        if (r["gas"] == "total") != ("-s2-" in r["state"]):
            continue
        fresh = [p for p in early if p["campaign"] == "v2_startup" and
                 (p["state"], p["gas"]) == (r["state"], r["gas"])]
        if len(fresh) != 3:
            raise ValueError("Missing independent startup seeds")
        ref = float(r["steady_N"])
        # Display one native SE of the independent-seed mean. Between-seed
        # empirical intervals and original pointwise gates are separate.
        v2.append(dict(state=r["state"], label=label(r), gas=r["gas"], original_seed=r["seed"],
                       predicted_pct=float(r["startup_shift_pct"]),
                       original_pct=100*(float(r["measured_N"])/ref-1),
                       original_se_pct=100*float(r["native_se_N"])/ref,
                       fresh_pct=100*(mean(float(p["measured_N"]) for p in fresh)/ref-1),
                       fresh_se_pct=100*math.sqrt(sum(float(p["native_se_N"])**2 for p in fresh))/len(fresh)/ref))
    v4 = []
    for r in checked:
        if not r["campaign"].startswith("v4") or abs(float(r["native_z"])) <= DRAG_LIMIT:
            continue
        rep = int(r["replicate"])
        sigma = float(r["native_se_N"])
        v4.append(dict(state=r["state"], gas=r["gas"], seed=r["seed"], replicate=rep,
                       label=label(r) + (f"  r{rep}" if rep else "  orig."),
                       count_in_native_se=float(r["count_N"])/sigma,
                       impulse_in_native_se=float(r["impulse_N"])/sigma,
                       observed_in_native_se=float(r["native_z"])))
    if len(v2) != 6 or len(v4) != 9:
        raise ValueError("Historical selections changed")
    return v2, v4


def render(directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with (directory/"windows.csv").open(newline="") as stream:
        v2, v4 = series(list(csv.DictReader(stream)))
    for filename, values in (("v2-selected.csv", v2), ("v4-misses.csv", v4)):
        with (directory/filename).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, values[0].keys())
            writer.writeheader()
            writer.writerows(values)

    blue, orange, ink = "#17618D", "#B8451D", "#1C2D3B"
    # The archived Matplotlib 3.1.2 Type 42 EPS backend loses the Unicode
    # minus glyph when rendered by Ghostscript. Embed outlines in the EPS
    # so the signs of the residuals survive printing. Keep TrueType in PDF.
    with plt.rc_context({"font.size": 9, "axes.edgecolor": "#B0B9BF", "text.color": ink,
                         "xtick.color": ink, "ytick.color": ink, "ps.fonttype": 3, "pdf.fonttype": 42}):
        fig, (left, right) = plt.subplots(1, 2, figsize=(10.6, 4.5))
        fig.subplots_adjust(left=.155, right=.99, top=.87, bottom=.24, wspace=.52)
        for ax, data in ((left, v2), (right, v4)):
            ax.set_yticks(range(len(data)))
            ax.set_yticklabels([r["label"] for r in data])
            ax.set_ylim(len(data)-.45, -.55)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.tick_params(axis="y", length=0, pad=6)
            ax.axvline(0, color="#8D9BA3", lw=.85)
            ax.grid(axis="y", color="#DFE6EA", linewidth=.6)
            ax.set_axisbelow(True)

        left.set_title("(a)  V2   Early drag after 174 moves", loc="left", fontsize=11, weight="bold", pad=14)
        for i, row in enumerate(v2):
            for key, y, color, marker, text in (("original", i-.16, blue, "o", "Original"),
                                                ("fresh", i+.16, orange, "s", "3-seed mean")):
                left.errorbar(row[key+"_pct"], y, xerr=row[key+"_se_pct"], fmt=marker, color=color,
                              ms=4.5, capsize=2, linewidth=1.1, label=text if i == 0 else None)
            left.plot(row["predicted_pct"], i, "x", color=ink, ms=7, mew=1.6,
                      label="Empty box" if i == 0 else None)
        left.axhline(4.5, color="#8D9BA3", linewidth=.8)
        left.set_xlabel("Drag relative to steady theory (%)")
        left.set_xlim(-5.6, 3.7)
        left.set_xticks([-5, -4, -3, -2, -1, 0, 1, 2, 3])

        right.set_title("(b)  V4   Individual drag misses", loc="left", fontsize=11, weight="bold", pad=14)
        for i, row in enumerate(v4):
            count, observed = row["count_in_native_se"], row["observed_in_native_se"]
            right.plot([count, observed], [i, i], color=ink, lw=1.5)
            right.plot(count, i, "o", markersize=7, color=blue, markerfacecolor="white", mew=1.5,
                       label="Count term" if i == 0 else None)
            right.plot(observed, i, "s", markersize=4.2, color=orange, label="Observed" if i == 0 else None)
        right.axhline(3.5, color="#8D9BA3", linewidth=.8)
        for sign in (-1, 1):
            right.axvline(sign*DRAG_LIMIT, color=ink, lw=1, ls="--", label="95% limits" if sign == 1 else None)
        right.set_xlim(-2.7, 2.7)
        right.set_xlabel("Drag residual (native standard errors)")
        for ax in (left, right):
            ax.legend(loc="upper center", bbox_to_anchor=(.5, -.205), frameon=False, ncol=3,
                      fontsize=8.5, handlelength=1.6, handletextpad=.4, columnspacing=1.0)
        for suffix in ("png", "eps", "pdf"):
            fig.savefig(directory / ("slab-discrepancies."+suffix), dpi=300, facecolor="white")
        plt.close(fig)
