#!/usr/bin/env python3
"""Plot the 28–29 October development comparison in three publication formats."""

import argparse
import csv
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def plot_dev(path, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    date = [datetime.fromisoformat(row["utc"]) for row in rows]
    model = np.array([float(row["model_deceleration_um_s2"]) for row in rows])
    measured = {pair: np.array([-float(row[f"ccd_{pair}_signed_um_s2"]) for row in rows])
                for pair in ("14", "36")}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42})
    figure, (upper, middle, lower) = plt.subplots(3, 1, figsize=(7.1, 6.1), sharex=True,
                                                 constrained_layout=True)
    upper.plot(date, model, color="black", lw=1.2, label="DRIA · NRLMSIS 2.1")
    for pair, color, marker in (("14", "#166186", "o"), ("36", "#A23A15", "^")):
        upper.plot(date, measured[pair], marker, ms=2.8, color=color, label=f"CCD X {pair[0]}–{pair[1]}")
        middle.plot(date, model - measured[pair], marker, ms=2.8, color=color, label=f"X {pair[0]}–{pair[1]}")
    middle.axhline(0, lw=0.7, color="0.4")
    lower.plot(date, measured["36"] - measured["14"], color="#43386B", marker=".", lw=0.7, ms=2.8)
    upper.set_ylabel("Deceleration (µm s⁻²)")
    upper.set_title("GOCE development arc · legacy diagnostic")
    upper.legend(loc="upper left", ncol=3, frameon=False)
    upper.set_ylim(top=24)
    middle.set_ylabel("Model − CCD (µm s⁻²)")
    lower.set_ylabel("CCD 3–6 − 1–4 (µm s⁻²)")
    lower.set_xlabel("October 2013 (UTC)")
    lower.xaxis.set_major_locator(mdates.HourLocator(byhour=[0, 6, 12, 18], tz=timezone.utc))
    lower.xaxis.set_major_formatter(mdates.DateFormatter("%d %H:%M", tz=timezone.utc))
    for axis in (upper, middle, lower):
        axis.grid(axis="y", color="0.90", linewidth=0.7)
    for fmt in ("pdf", "png", "eps"):
        figure.savefig(path.with_suffix(f".{fmt}"), dpi=350)
    plt.close(figure)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("development", type=Path)
    args = parser.parse_args()
    with (args.development / "development-epochs.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if (len(rows) != 100 or any(
            not row["utc"].startswith(("2013-10-28", "2013-10-29")) for row in rows)):
        raise ValueError("Expected the fixed 100-epoch GOCE development grid")
    plot_dev(args.development / "development-arc", rows)


if __name__ == "__main__":
    main()
