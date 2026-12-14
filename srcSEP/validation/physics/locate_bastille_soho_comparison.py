"""Add the SOHO heliocentric location to the existing near-1 AU comparison."""

import argparse
import csv
from datetime import datetime
import json
import math
from pathlib import Path

import numpy as np

from run_bastille_line import AU, EPOCH, digest
from run_bastille_parker import SHOCK_SOHO
from run_bastille_parker_hourly import BANDS, HOUR, bounds, elapsed, utc, WINDOWS


def heliocentric_radius(ephemeris):
    # Vectors from the Sun center to SOHO are in AU. The comparison uses
    # only their norm, so it does not depend on the vector frame's axes.
    raw = ephemeris.read_text()
    required = ("SOHO (spacecraft) (-21)", "Sun (10)", "Output units    : AU-D",
                "GEOMETRIC cartesian states", "Calendar Date (UT )")
    if any(item not in raw for item in required):
        raise ValueError("expected the Horizons SOHO, Sun-center, UT and geometric AU product")
    block = raw.split("$$SOE\n", 1)[1].split("$$EOE", 1)[0]
    times = []
    radii = []
    for row in csv.reader(block.splitlines(), skipinitialspace=True):
        timestamp = datetime.strptime(row[1], "A.D. %Y-%b-%d %H:%M:%S.%f")
        times.append(elapsed(timestamp))
        radii.append(math.hypot(*map(float, row[2:5])))
    if not np.array_equal(times, np.arange(29) * HOUR):
        raise ValueError("SOHO ephemeris does not cover the scheduled model hours")
    if not all(math.isfinite(radius) and radius > 0 for radius in radii):
        raise ValueError("SOHO ephemeris contains invalid radii")
    return np.asarray(times), np.asarray(radii)


def rows_from(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        return list(reader.fieldnames), list(reader)


def save_csv(path, fields, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fields)
        out.writeheader()
        out.writerows(rows)


def make_plot(path, bands, separation, shock_h, min_radius, max_radius):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(4, 1, figsize=(11, 9), sharex=True, constrained_layout=True,
                             gridspec_kw={"height_ratios": [0.8, 1, 1, 1]})
    fig.suptitle(f"Bastille Day · SOHO at {min_radius:.5f}–{max_radius:.5f} AU from the Sun")
    t = np.linspace(0, shock_h, 300)
    axes[0].plot(t, separation(t * HOUR), color="#354561", lw=2)
    axes[0].set_ylabel("Shock to SOHO\nalong line (AU)")
    axes[0].set_title("Straight shock-frame model line", loc="left", fontsize=10)
    series = (
        ("hstof_relative_to_outer", "SOHO HSTOF (published curves)", "#212121"),
        ("isotropic_relative_to_outer", "Parker isotropic", "#2a6fa3"),
        ("directional_relative_to_outer", "Parker with pitch correction", "#b35d38"),
    )
    for ax, (lo, hi) in zip(axes[1:], BANDS):
        rows = [row for row in bands
                if float(row["energy_low_MeV"]) == lo and row["matched_time_centroid_UTC"]]
        hours = np.array([elapsed(datetime.fromisoformat(row["matched_time_centroid_UTC"].rstrip("Z")))
                          / HOUR for row in rows])
        full = np.array([float(row["covered_minutes"]) >= 59.999 for row in rows])
        for key, label, color in series:
            data = np.array([float(row[key]) if row[key] else np.nan for row in rows])
            ax.semilogy(hours[full], data[full], "o", ms=4, color=color, label=label)
            ax.semilogy(hours[~full], data[~full], "o", ms=4, color=color, mfc="none")
        ax.axhline(1, ls=":", lw=0.8, color="#777777")
        ax.set_ylabel(f"{lo:.2f}–{hi:.2f} MeV\nRelative intensity")
    for ax in axes:
        for lo, hi in WINDOWS.values():
            a, b = np.asarray(bounds((lo, hi))) / HOUR
            ax.axvspan(a, b, color="#cedce6", alpha=0.35)
        ax.axvline(shock_h, color="#a04a31", ls="--", lw=1)
        ax.grid(alpha=0.2)
        ax.set_xlim(0, 28)
    axes[1].legend(loc="best", fontsize=9)
    axes[-1].set_xlabel("Hours after 14 July 10:54 UTC\n"
                        "Open circles mark partial hours. Shading marks spectral windows. "
                        "The dashed line marks shock arrival at SOHO.")
    fig.savefig(path, dpi=175)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--ephemeris", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    htime, radius = heliocentric_radius(args.ephemeris)
    baseline = json.loads(args.baseline.read_text())
    source = baseline["geometry"]
    crossing = elapsed(SHOCK_SOHO)
    if (baseline["physical_duration_s"] != 28 * HOUR or source["source_start_utc"] != utc(0)
            or source["shock_SOHO_UTC"] != utc(crossing)):
        raise ValueError("ephemeris and comparison use different clock conventions")
    projection = math.cos(math.radians(source["theta_Bn_deg"]))

    def separation(seconds):
        # Project the planar shock's normal displacement along the model line.
        return (crossing - seconds) * source["shock_speed_m_s"] / (AU * projection)

    input_csv = args.comparison / "matched-hourly-bands.csv"
    fields, bands = rows_from(input_csv)
    location_fields = ("SOHO_heliocentric_AU_at_centroid", "model_shock_to_SOHO_arc_AU_at_centroid")
    for row in bands:
        time = row["matched_time_centroid_UTC"]
        if not time:
            continue
        t = elapsed(datetime.fromisoformat(time.rstrip("Z")))
        if not 0 <= t < crossing:
            raise ValueError("comparison sample lies outside upstream model time")
        row[location_fields[0]] = np.interp(t, htime, radius)
        row[location_fields[1]] = separation(t)
    save_csv(args.output / "soho-proton-comparison-with-location.csv", [*fields, *location_fields], bands)
    lo, hi = float(radius.min()), float(radius.max())
    make_plot(args.output / "soho-near-1au-proton-comparison.png", bands, separation, crossing / HOUR, lo, hi)

    meta = dict(model_start_UTC=EPOCH.isoformat() + "Z", hour_22_UTC=utc(22 * HOUR),
                shock_crossing_UTC=utc(crossing), shock_crossing_elapsed_hours=crossing / HOUR,
                computational_shock_frame_domain_AU=baseline["far_boundary_AU"],
                shock_to_SOHO_arc_AU={"at_start": separation(0), "at_hour_22": separation(22 * HOUR)},
                SOHO_heliocentric_AU_range=[lo, hi], ephemeris_sha256=digest(args.ephemeris),
                baseline_sha256=digest(args.baseline), comparison_sha256=digest(input_csv),
                Horizons_reference="https://ssd-api.jpl.nasa.gov/doc/horizons.html",
                scope="Location annotation of the existing near-1 AU precursor comparison")
    (args.output / "results.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    print(f"SOHO near-1 AU comparison saved at {args.output}")


if __name__ == "__main__":
    main()
