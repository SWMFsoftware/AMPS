"""Plot the two predeclared GOES-8 hours for the standalone Parker control.

This is a descriptive replay of the fixed-source control. It uses the
comparison CSV directly and refuses incomplete five-minute windows. The
receipt carries the numerical input and code hashes. No observational or
P3 verdict is inferred from the control.
"""

import argparse
import csv
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
from statistics import mean


HOUR_STARTS = (
    datetime.fromisoformat("2000-07-14T16:00:00+00:00"),
    datetime.fromisoformat("2000-07-15T13:00:00+00:00"),
)
CHANNELS = (">10 MeV", ">100 MeV")
CADENCE = timedelta(minutes=5)
HOUR = timedelta(hours=1)
PFU = "p cm^-2 s^-1 sr^-1"


def utc(value):
    """Require explicit UTC so every instrument cut compares the same epoch."""
    if not value.endswith("Z"):
        raise ValueError(f"Expected explicit archive UTC: {value!r}")
    return datetime.fromisoformat(value[:-1] + "+00:00")


def intensity(s):
    """Missing or unresolved values leave a gap in a logarithmic profile."""
    if not s:
        return None
    v = float(s)
    if not math.isfinite(v) or v < 0:
        raise ValueError(f"Invalid intensity {s!r}")
    return v or None


def read_eps(path):
    """Read matching point estimates at the original exposure boundaries."""
    result = {channel: {} for channel in CHANNELS}
    with path.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            channel = row["channel"]
            if (row["platform"], row["instrument"]) != ("GOES-8", "EPS") or channel not in result:
                continue
            start, stop = utc(row["start_UTC"]), utc(row["stop_UTC"])
            if stop - start != CADENCE or start in result[channel] or row["comparison_units"] != PFU:
                raise ValueError(f"Incompatible or duplicate exposure in {channel} at {start}")
            result[channel][start] = (intensity(row["observation"]), intensity(row["model"]))
    return result


def summarize(data):
    """Form a ratio of complete hourly means with identical sampling."""
    result = {}
    for channel, rows in data.items():
        hours = []
        for start in HOUR_STARTS:
            exposures = [rows.get(start + j*CADENCE) for j in range(HOUR//CADENCE)]
            if any(row is None or None in row for row in exposures):
                raise ValueError(f"Missing matched positive exposure for {channel} at {start}")
            hours.append(tuple(mean(v) for v in zip(*exposures)))
        result[channel] = {"hours_pfu_observation_model": hours,
                           "log_change_observation_model": [math.log(b/a)
                                                            for a, b in zip(*hours)]}
    lo, hi = (result[channel]["log_change_observation_model"] for channel in CHANNELS)
    result["hardness"] = {"log_change_observation_model": [b-a for a, b in zip(lo, hi)]}
    return result


def plot(data, summary, dest):
    """Show continuous context, predeclared exposures, and changes in a separate panel."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as dates
    import matplotlib.pyplot as plt

    obs_color, control_color = "#245d8a", "#a34626"
    fig = plt.figure(figsize=(10.6, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(3, 1, height_ratios=[1, 1, 1.25])
    axes = [fig.add_subplot(gs[0]), fig.add_subplot(gs[1])]
    fig.suptitle("Bastille Day proton trends\nGOES-8 EPS and the four-rank fixed-source Parker control",
                 fontsize=14, weight="bold")
    start = datetime.fromisoformat("2000-07-14T10:00:00+00:00")
    stop = datetime.fromisoformat("2000-07-15T14:37:00+00:00")
    times = [start + i*CADENCE for i in range((stop-start)//CADENCE)]
    for i, (axis, channel) in enumerate(zip(axes, CHANNELS)):
        for col, name, color in ((0, "GOES-8 observations", obs_color),
                                 (1, "Fixed-source control", control_color)):
            values = []
            for t in times:
                row = data[channel].get(t)
                values.append(row[col] if row is not None and row[col] else math.nan)
            axis.plot([t+CADENCE/2 for t in times], values, color=color, lw=1.3,
                      label=name, marker="." if col == 0 else None, ms=2.5)
        for t in HOUR_STARTS:
            axis.axvspan(t, t+HOUR, color="#d9ca92", alpha=0.4, lw=0)
        axis.set(yscale="log", ylabel=f"{channel} (pfu)", xlim=(start, stop))
        axis.grid(axis="y", alpha=0.22)
        axis.xaxis.set_major_formatter(dates.DateFormatter("%d Jul %H:%M"))
        if i == 0:
            axis.legend(loc="lower right", frameon=False, ncol=2)
            axis.tick_params(labelbottom=False)

    changes = fig.add_subplot(gs[2])
    for i, key in enumerate((*CHANNELS, "hardness")):
        obs, control = summary[key]["log_change_observation_model"]
        for col, value, color in ((0, obs, obs_color), (1, control, control_color)):
            x = i+(col-0.5)*0.32
            changes.bar(x, value, width=0.29, color=color)
            changes.annotate(f"{value:+.2f}", (x,value), xytext=(0, 4 if value >= 0 else -5),
                             textcoords="offset points", ha="center",
                             va="bottom" if value >= 0 else "top", fontsize=9)
    changes.set_xticks([0,1,2])
    changes.set_xticklabels([">10 MeV", ">100 MeV", ">100 / >10"])
    changes.set_ylabel("Late / early log change")
    changes.set_title("14 Jul 16–17 UTC and 15 Jul 13–14 UTC · complete matched hours", fontsize=10)
    changes.axhline(0, color="#424242", lw=0.8)
    changes.grid(axis="y", alpha=0.22)
    changes.margins(y=0.18)
    for suffix in ("png","pdf"):
        fig.savefig(dest.with_suffix("."+suffix), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path, help="standalone radiation comparison output directory")
    parser.add_argument("--output", type=Path, required=True,
                        help="new figure and receipt directory")
    args = parser.parse_args()
    model_receipt = args.control/"results.json"
    model = json.loads(model_receipt.read_text())
    if model["mpi_spatial_ranks"] != 4 or model["scope"] != (
            "Descriptive high-energy extension of the standalone upstream Parker pilot"):
        raise ValueError("Expected the standalone four-rank control receipt")
    table = args.control/"native-cadence-comparisons.csv"
    data = read_eps(table)
    stats = summarize(data)
    args.output.mkdir(parents=True)
    plot(data,stats,args.output/"goes8-fixed-source-trends")
    sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    receipt = {"scope":"Descriptive fixed-source control; physical P3 verdict unavailable",
               "MPI_ranks":model["mpi_spatial_ranks"], "simulation_hours":model["physical_duration_s"]/3600,
               "exposure_starts_UTC":[t.isoformat() for t in HOUR_STARTS], "exposures_per_hour":12,
               "point_estimates":stats, "comparison_csv_sha256":sha(table),
               "control_receipt_sha256":sha(model_receipt), "plotter_sha256":sha(Path(__file__))}
    (args.output/"trend-comparison.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__ == "__main__":
    main()
