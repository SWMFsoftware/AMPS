"""Retrospective sizing for the proposed Bastille Day coronal start.

Read the December 16 archive and run two *front-only* ray sweeps. The extra
knots illustrate the sensitivity of a PCHIP derivative to the available
heights. No particle solver uses these knots. No onset is a validation gate.
All datetimes are UTC without a local offset, as in the pilot readers.
"""

import argparse
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
import subprocess
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as dates
import matplotlib.pyplot as plt

from compare_decay import read_goes_integral
from compare_hourly_spectra import checked_archive
from run_tube_pilot import CLOCK, HERE, ROOT, digest, load_history, utc


EVIDENCE = ROOT / "test_output/srcSEP"
PILOT = EVIDENCE / "bastille-post-passage-pilot-v1"
PRIMARY = PILOT / "full/resonant-parker"
REFINED = PILOT / "refined-sheath/resonant-parker-refined"
MANIFEST = EVIDENCE / "bastille-48h.dkZytiN0/observations/admitted/SHA256SUMS"
OBS_PIN = "4b7f1a74dffbaa66318b5af675cd53b3533dcdbfcb5203dba3ac96219925d2a3"
CHANNELS = {10: "p3_flux_ic", 30: "p4_flux_ic", 100: "p7_flux_ic"}
EARLY = datetime(2000, 7, 14, 9, 55)
START = datetime(2000, 7, 14, 10)
END = datetime(2000, 7, 15)
# Retrospective sampling warning only. A narrow band around the daily
# maximum identifies a nearly flat segment without choosing a time lag.
# The flag never changes a sample, the peak, or any acceptance criterion.
PLATEAU_FRACTION = 0.001


def verify(path, pin):
    if digest(path) != pin:
        raise ValueError(f"Expected the archived pilot bytes at {path}")


def front_sweeps(out):
    """Probe exactly the same equatorial field and density in both histories."""
    libraries = [PILOT / "full/front/libsep_corona_swcme.a",
                 PILOT / "full/coronal/libsep_coronal_cme.a"]
    verify(libraries[0], "9e2f75583003d5b4e4750650dfba0dd5970bcc7e5952b1ae752bd2feffea6298")
    verify(libraries[1], "ec1362bc69653094fbfe746f9761eae0bcbda8d4cb43b12a1207590b9cd7aaf2")
    source = HERE / "front_sizing.cpp"
    binary = out / "front-sizing"
    cmd = ["g++", "-std=c++17", "-O2", "-Isrc/models/sep_corona_swcme",
           "-Isrc/models/sep_corona_swcme/include", "-Isrc/models/sep_coronal_cme/include",
           "-Isrc/models/sep_common", source, *libraries, "-o", binary]
    with (out / "front-build.log").open("w") as log:
        print(" ".join(map(str, cmd)), file=log, flush=True)
        subprocess.run(["g++", "--version"], stdout=log, check=True)
        subprocess.run(cmd, check=True, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)

    # Hold the original absolute knots fixed. Add a planning height of
    # 1.10 solar radii at 09:55, then the *inferred* 1.39 at 10:19 minus
    # 499 s. Recomputing the spline changes the old first-knot speed too.
    # The diagnostic deck must never overwrite the archived configuration.
    trial = out / "early"
    trial.mkdir()
    deck = (PRIMARY / "conditional.event").read_text()
    for old, new in [("10:45:48Z", "09:55:00Z"), ("run.end_s = 100272", "run.end_s = 103320"),
                     ("0,1439,2926,100272", "0,941,3048,4487,5974,103320"),
                     ("3624597000,", "765270000,967023000,3624597000,")]:
        if deck.count(old) != 1:
            raise ValueError(f"Unexpected input at {old}")
        deck = deck.replace(old, new)
    (trial / "conditional.event").write_text(deck)
    asset = "analytic_quadrupole.csv"
    (trial / asset).write_bytes((PRIMARY / asset).read_bytes())
    sweeps = {}
    for name, folder, clock in [("original", PRIMARY, CLOCK), ("early", trial, EARLY)]:
        path = out / (name + ".csv")
        with path.open("w") as results, (out / (name + ".log")).open("w") as log:
            subprocess.run([binary, folder], stdout=results, stderr=log, check=True)
        with path.open() as stream:
            sweeps[name] = [(clock + timedelta(seconds=float(r["elapsed_s"])), r)
                            for r in csv.DictReader(stream)]
    return sweeps


def rise(samples):
    """First native time reaching 10% of this series' maximum on the 14th.

    An amplitude-independent description of shape. A diffusive first
    nonzero value is meaningless. We retain native tags and do not infer a
    flight time by subtracting the rise times of different distributions.
    """
    window = [(t, v) for t, v in samples if START <= t < END]
    if not window or any(v is None for _, v in window):
        raise ValueError("Incomplete July 14 diagnostic window")
    # Preserve the peak epoch as well as the threshold. A change of sampling
    # cell can set the peak and hence alter an earlier fractional rise time.
    peak_time, peak = max(window, key=lambda pair: pair[1])
    first = next((t for t, v in window if v >= .1 * peak), None) if peak > 0 else None
    return {"peak": peak, "peak_utc": peak_time.isoformat()+"Z", "tenth": .1*peak,
            "first_tenth_utc": first.isoformat()+"Z" if first else None}


def radio_diagnostic(sweeps):
    """Compare the reported IZMIRAN lane with the sampled equatorial ray.

    Gopalswamy et al. (2012), GLE 59, identify the 130 MHz start as the
    harmonic. Also report the fundamental interpretation. This measures
    density at an emitter under a mode hypothesis, not on the line to Earth.
    The two pinned decks are fully ionized pure hydrogen without electron
    inertia, so n_e = n_p and rho = m_p n_p. A downstream source would
    require an actual solved jump before applying its compression.
    """
    lane_mhz = 130.
    plasma_mhz = .00898  # f_pe in MHz = coefficient * sqrt(n_e in cm^-3)
    mu0, mp = 1.25663706212e-6, 1.67262192369e-27  # H/m and kg, AMPS constants
    early = sweeps["early"]
    by_time = dict(early)
    target = datetime(2000, 7, 14, 10, 11)  # nearest minute to 10:19 minus 499 s
    point = by_time[target]
    field = float(point["B_nT"])*1.e-9
    density = float(point["np_cm3"])
    local_u = float(point["u1_km_s"])
    needed = {h: (lane_mhz/(h*plasma_mhz))**2 for h in (1, 2)}

    # The earlier compilations give 10:28 reception. Compare the same
    # trial trajectory at both surrounding minutes after one historical
    # 499 s correction. Neither interpolate between samples nor assign a
    # new observed frequency to that alternative time.
    late_pick = datetime(2000, 7, 14, 10, 28)
    solar_time = late_pick - timedelta(seconds=499)
    minute = solar_time.replace(second=0)
    bracket = []
    for epoch in (minute, minute + timedelta(minutes=1)):
        row = by_time[epoch]
        ne = float(row["np_cm3"])
        bracket.append({"utc": epoch.isoformat()+"Z", "status": row["status"],
                        "radius_Rsun": float(row["radius_Rsun"]), "ne_cm3": ne,
                        "harmonic_MHz": 2*plasma_mhz*math.sqrt(ne)})

    def critical_density(speed):
        # u1 > v_A requires n_e > B^2/(mu0*m_p*u1^2). Return cm^-3.
        # This necessary condition alone does not certify a fast shock.
        if speed <= 0:
            raise ValueError("The inflow must be positive for this diagnostic")
        return (field/(speed*1.e3))**2/(mu0*mp)*1.e-6

    maxima = {}
    for name, series in sweeps.items():
        # Keep shock-normal inflow separate from heliocentric front speed.
        # Their extrema can occur at a different time from the radio sample.
        t, row = max(series, key=lambda tr: float(tr[1]["u1_km_s"]))
        maxima[name] = {"utc": t.isoformat()+"Z", "inflow_km_s": float(row["u1_km_s"])}
    max_u = max(entry["inflow_km_s"] for entry in maxima.values())
    top_t, top = max(early, key=lambda tr: float(tr[1]["np_cm3"]))
    top_ne = float(top["np_cm3"])
    compressed = [float(row["compression"])*float(row["np_cm3"]) for _, row in early
                  if row["status"] == "solved-fast-shock"]
    # The fixed-field sensitivity changes density only in the speed formula.
    # No source, plasma or jump in the front sweeps is modified.
    return {"lane_MHz": lane_mhz, "density_required_cm3_by_harmonic": needed,
            "alternative_pick": {"reception_utc": late_pick.isoformat()+"Z",
                                 "solar_utc": solar_time.isoformat()+"Z",
                                 "trial_samples": bracket},
            "sampled_max_inflow": maxima,
            "sampled_max_upstream": {"utc": top_t.isoformat()+"Z", "ne_cm3": top_ne,
                                     "harmonic_MHz": 2*plasma_mhz*math.sqrt(top_ne)},
            "max_solved_jump_ne_cm3": max(compressed) if compressed else None,
            "trial": {"utc": target.isoformat()+"Z", "radius_Rsun": float(point["radius_Rsun"]),
                      "field_G": field*1.e4, "ne_cm3": density, "status": point["status"],
                      "plasma_MHz": plasma_mhz*math.sqrt(density), "u1_km_s": local_u,
                      "harmonic_density_ratio": needed[2]/density,
                      "vA_at_harmonic_density_km_s": field/math.sqrt(mu0*mp*needed[2]*1.e6)*1.e-3,
                      "critical_ne_local_cm3": critical_density(local_u),
                      "critical_ne_at_max_inflow_cm3": critical_density(max_u)}}


def observer_changes(rows, settings):
    """Identify cell changes in the archived sampler through the daily peak window.

    Invert the outer geometric mesh of Pilot::Grid. The shock-relative
    distance to 1 AU is d. Faces measured outwards from the layer are
    cut*(outer/cut)^(i/n), all distances in metres. Report the zero-based
    interval from the layer outward, independent of the array orientation.
    The coincidence of a jump and a change of cell calls for a convergence
    check. These numbers supply no correction to the published intensity.
    """
    au = 149597870700.
    n = 56*settings["refine"]
    cut = 2.e8  # pinned 1e8 m confinement plus 1e8 m transition
    changes = []
    previous = None
    for r in rows:
        time_utc = CLOCK + timedelta(seconds=r["stop_s"])
        if time_utc >= END:
            break
        d = au-r["R_m"]
        outer = settings["outer_au"]*au-r["R_m"]
        if not cut < d < outer:
            raise ValueError("Observer outside upstream geometric grid")
        # The C++ mesh stores *negative* upstream distances. At an exact
        # face the upper_bound convention selects the interval nearer the
        # shock. Compare directly at the candidate face to resolve ties.
        i = round(n*math.log(d/cut)/math.log(outer/cut))
        cell = i - int(d <= cut*math.pow(outer/cut, i/n))
        if previous is not None and previous[0] != cell:
            if abs(previous[0]-cell) != 1:
                raise ValueError("Multiple faces crossed in one output interval")
            # Faces depend on i/n. Any integer subdivision preserves a
            # coarse face, so repeat timestamps cannot certify convergence.
            change = {"utc": time_utc.isoformat()+"Z", "cells": [previous[0], cell],
                      "face_index": max(previous[0], cell), "outer_cells": n}
            for e in CHANNELS:
                key = f"j_gt_{e}"
                change[f"adjacent_gt{e}_pfu"] = [previous[1][key], r[key]]
            changes.append(change)
        previous = (cell, r)
    return changes


def peak_plateau(rows, key, measurement, changes, fraction=PLATEAU_FRACTION):
    """Find the contiguous near-peak segment ending at the first maximum.

    Scan backwards from the archived peak through consecutive accepted
    steps. A dip below (1 - fraction) * peak breaks the plateau even if a
    previous cell transition reached almost the same intensity. Only flag a
    later maximum if a cell change took the series *into* this plateau.
    A maximum on the transition itself retains its separate exact flag.
    """
    peak = measurement["peak"]
    if peak <= 0:
        return None
    peak_time = utc(measurement["peak_utc"])
    lower = peak*(1.-fraction)
    entry, level = peak_time, peak
    for row in reversed(rows):
        stamp = CLOCK + timedelta(seconds=row["stop_s"])
        if stamp >= peak_time:
            continue
        if stamp < START or row[key] < lower:
            break
        entry, level = stamp, row[key]
    # A plateau present at the beginning of the series has no observed
    # entry. The jump list likewise contains no entry for the first step.
    entry_utc = entry.isoformat()+"Z"
    return {"fraction": fraction, "entry_utc": entry_utc, "entry_pfu": level,
            "entry_at_cell_change": entry_utc in changes,
            "seconds_to_peak": (peak_time-entry).total_seconds()}


def render(out, obs, history, sweeps):
    """Keep instrument tags and per-step model readbacks on one UTC axis."""
    fig, axes = plt.subplots(3, 1, figsize=(11.5, 9.6))
    fig.subplots_adjust(left=.095, right=.965, top=.885, bottom=.114, hspace=.57)
    navy, orange, teal, plum = "#15355b", "#b44a16", "#05776b", "#7e4396"
    fig.text(.095, .948, "Bastille Day   /   When does the simulated source turn on?",
             fontsize=18, color=navy, weight="bold")
    fig.text(.095, .914, "14 July 2000  •  UTC  •  GOES corrected EPS integral channels and the archived resonant/Parker pilot",
             fontsize=11, color="#435369")
    a, b, c = axes
    for label, series, color, mark in zip(obs, obs.values(), (orange, teal), ("o", "s")):
        t = [x for x in series if START <= x < START + timedelta(hours=8)]
        for ax in [a, c]:
            ax.plot(t, [series[x][CHANNELS[100]] for x in t], marker=mark, color=color,
                    linestyle="none", markersize=4, label=label)
    a.set_title("A   Both spacecraft see the high-energy rise before the pilot injects seeds", loc="left")
    a.set(yscale="log", ylim=(.006, 1e3), ylabel=">100 MeV  (pfu)")
    seed = CLOCK + timedelta(seconds=history[0]["start_s"])
    for t, text, col in [(CLOCK, "Front starts\n10:45:48", navy), (seed, "First seeds\n11:10:45", plum)]:
        a.axvline(t, color=col, ls="--", lw=1.2)
        a.text(t+timedelta(minutes=1.5), .026, text, color=col, fontsize=10)
    a.legend(loc="upper left", frameon=False, ncol=2)
    b.set_title("B   Extending the height history alone leaves this analytic corona subfast through 11:00", loc="left")
    b.axhline(1., color=".5", ls=":", lw=1.5)
    for name, color, style, label in [("early", teal, "-", "Earlier front trial (no SEP run)"),
                                      ("original", navy, "--", "Original front")]:
        pairs = [(t, float(r["fast_Mach"])) for t, r in sweeps[name] if t <= START+timedelta(hours=2)]
        b.plot(*zip(*pairs), color=color, ls=style, label=label, lw=2)
    b.set(ylabel="Fast Mach number", ylim=(-.06, 1.29))
    b.legend(loc="lower right", frameon=False)
    for ax in [a, b]:
        ax.set_xlim(EARLY, START+timedelta(minutes=90))
        ax.xaxis.set_major_locator(dates.MinuteLocator(byminute=[0, 15, 30, 45]))
    # Truncate only the display range. Preserve all native values when
    # deriving statistics. An axis boundary is never a detection threshold.
    times = [CLOCK + timedelta(seconds=r["stop_s"]) for r in history]
    c.plot(times, [r["j_gt_100"] for r in history], color=navy, lw=2, label="Pilot at 1 AU")
    c.set_title("C   The intensity deficit persists after the modeled rise", loc="left")
    c.set(yscale="log", ylim=(1e-6, 2e3), ylabel=">100 MeV  (pfu)",
          xlim=(START, START+timedelta(hours=8)))
    c.xaxis.set_major_locator(dates.HourLocator(interval=1))
    c.legend(loc="lower right", frameon=False, ncol=3)
    for ax in axes:
        ax.xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
        ax.grid(alpha=.16)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.title.set_color(navy)
    fig.text(.095, .049, "Dots are five-minute archive tags. The line in C uses accepted model steps. Values below the axis are omitted.",
             fontsize=10, color=navy)
    fig.text(.095, .025, "B uses the same equatorial background in both cases. The step in C at 14:45 coincides with a change of sampling cell.",
             fontsize=10, color=navy)
    for ext in ("png", "pdf"):
        fig.savefig(out / ("onset." + ext), dpi=160)
    plt.close(fig)


def render_shapes(out, obs, history, sweeps, report):
    """Show separate observables on consistent fractional and UTC axes.

    Source crossings have different dimensions from intensities. Each curve
    uses its own maximum in the same fixed interval as rise(). Restrict only
    the display to the first eight hours and keep absolute levels in the
    companion plot and receipt. The separation of two curves is not an
    estimate of the transit time of a particle.
    """
    navy, orange, teal, plum = "#15355b", "#b44a16", "#05776b", "#7e4396"
    limit = START + timedelta(hours=8)
    steps = [(CLOCK + timedelta(seconds=r["stop_s"]), r) for r in history]
    steps = [(t, r) for t, r in steps if START <= t <= limit]
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.15), sharex=True, sharey=True)
    fig.subplots_adjust(left=.073, right=.98, top=.74, bottom=.25, wspace=.26)
    for ax, (energy, channel) in zip(axes, CHANNELS.items()):
        for i, (label, values) in enumerate(obs.items()):
            peak = report[label][energy]["peak"]
            t = [x for x in values if START <= x <= limit]
            ax.plot(t, [values[x][channel]/peak for x in t], linestyle="none", marker=("o", "s")[i],
                    color=(orange, teal)[i], markersize=3, label=label)
        for prefix, label, color in [("gross_upward_", "Shock crossings in momentum", plum),
                                     ("j_gt_", "Pilot intensity at 1 AU", navy)]:
            key = prefix + str(energy)
            peak = report["primary"][key]["peak"]
            # Convert each step-integrated count to the mean rate in that step.
            # Using its count without the divisor would introduce artificial
            # dips wherever the solver shortens a step to hit an output cut.
            y = [r[key]/(r["stop_s"]-r["start_s"] if prefix == "gross_upward_" else 1.)/peak
                 for _, r in steps]
            ax.plot([t for t, _ in steps], y, lw=2, color=color, label=label)
        ax.axhline(.1, ls=":", color=".35", lw=1.1)
        ax.set(ylim=(-.035, 1.05), xlim=(START, limit))
        ax.set_title(f">{energy} MeV", color=navy, weight="bold", loc="left")
        ax.xaxis.set_major_locator(dates.HourLocator(interval=2))
        ax.xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
        ax.grid(alpha=.12)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylabel("Fraction of own peak")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False)
    fig.text(.073, .087, "14 July 2000 UTC. Each peak uses 10:00–24:00. The dotted line marks 10% of that peak.", color=navy)
    fig.text(.073, .032, "The >30 MeV pilot crosses 10% as the observer changes cells at 14:45. This timing is sensitive to sampling.", color=navy)
    for ext in ("png", "pdf"):
        fig.savefig(out / ("rise." + ext), dpi=160)
    plt.close(fig)

    # Diagnose why even an earlier leading edge is subfast. Compare the
    # normal inflow with the full fast speed, not the heliocentric CME
    # speed or the normal component of the Alfven speed. In this probe
    # the provider exports M_fast = u1/c_fast. Leave nonforward rows out.
    rows = [(t, float(r["u1_km_s"]), float(r["fast_Mach"])) for t, r in sweeps["early"]
            if float(r["fast_Mach"]) > 0 and t <= START + timedelta(minutes=90)]
    fig, ax = plt.subplots(figsize=(11.5, 4.1))
    fig.subplots_adjust(left=.092, right=.976, top=.93, bottom=.24)
    ax.plot([t for t, _, _ in rows], [u/m for _, u, m in rows], color=teal, lw=2.5,
            label="Fast magnetosonic speed")
    ax.plot([t for t, _, _ in rows], [u for _, u, _ in rows], color=navy, lw=2.5,
            label="Shock-frame inflow along the normal")
    ax.set(xlim=(EARLY, START+timedelta(minutes=90)), ylim=(0, 4800), ylabel="Speed (km/s)")
    ax.legend(frameon=False, loc="upper right")
    ax.xaxis.set_major_locator(dates.MinuteLocator(byminute=[0, 15, 30, 45]))
    ax.xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
    ax.grid(alpha=.16)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.text(.09, .063, "14 July 2000 UTC. Earlier front trial on the original equatorial ray. A fast shock requires the inflow to exceed the fast speed.", color=navy)
    for ext in ("png", "pdf"):
        fig.savefig(out / ("speeds." + ext), dpi=160)
    plt.close(fig)


def main():
    begin = time.monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new diagnostic directory")
    out = parser.parse_args().out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    paths = checked_archive(MANIFEST, OBS_PIN)
    obs = {"GOES-"+i: read_goes_integral(paths["goes"+i+"-eps.csv"], "GOES-"+i)
           for i in ("08", "10")}
    report = {"scope": "Retrospective onset diagnostic. No event score.", "manifest_sha256": OBS_PIN,
              "units": {"observed_and_modeled": "pfu", "gross_upward": "protons / (s Wb)"}}
    for name, table in obs.items():
        times = [START + timedelta(minutes=5*i) for i in range(14*12)]
        report[name] = {e: rise([(t, table[t][key]) for t in times]) for e, key in CHANNELS.items()}
    for name, folder, stop, pin in [
            ("primary", PRIMARY, 273072, "cce47cc1bbffa22b4f10651fe9a32d3cc88e151eaf381492fd9303fc58c2aad8"),
            ("refined", REFINED, 116052, "75bec9906cd112fe1ffe3bc403d22509a9f259c9a963a696caaf523c240a8d49")]:
        verify(folder / "result.json", pin)
        receipt = json.loads((folder / "result.json").read_text())
        for f, sha in receipt["inputs_sha256"].items():
            verify(folder / f, sha)
        verify(folder / "history.csv", receipt["outcomes_sha256"]["history.csv"])
        rows = load_history(folder / "history.csv", stop)
        if name == "primary":
            primary = rows
        # Each upward momentum-face payment is a number per Wb during
        # one step. Divide by its own physical duration, including splits.
        metrics = {"history_sha256": digest(folder / "history.csv"),
                   "observer_cell_changes": observer_changes(rows, receipt["configuration"]),
                   "first_seed_s": next(r["start_s"] for r in rows if r["seeds"] > 0)}
        for prefix in ("j_gt_", "gross_upward_"):
            for e in CHANNELS:
                key = prefix + str(e)
                metrics[key] = rise([(CLOCK+timedelta(seconds=r["stop_s"]),
                                      r[key]/(r["stop_s"]-r["start_s"]) if prefix == "gross_upward_"
                                      else r[key]) for r in rows])
        # Report coincidences on both grids. A flag identifies an ambiguous
        # sample, without inventing a replacement intensity or arrival time.
        changed = {item["utc"] for item in metrics["observer_cell_changes"]}
        for e in CHANNELS:
            measurement = metrics[f"j_gt_{e}"]
            for tag in ("peak", "first_tenth"):
                measurement[tag+"_at_cell_change"] = measurement[tag+"_utc"] in changed
            plateau = peak_plateau(rows, f"j_gt_{e}", measurement, changed)
            measurement["peak_plateau"] = plateau
            measurement["peak_sampling_warning"] = measurement["peak_at_cell_change"] or (
                plateau is not None and plateau["entry_at_cell_change"])
        report[name] = metrics
    sweeps = front_sweeps(out)
    report["radio"] = radio_diagnostic(sweeps)
    for name, data in sweeps.items():
        report[name] = {"sampled_changes_utc": [[t.isoformat()+"Z", r["status"], float(r["radius_Rsun"])]
                        for i, (t, r) in enumerate(data) if i == 0 or r["status"] != data[i-1][1]["status"]],
                        "sha256": digest(out / (name + ".csv"))}
    render(out, obs, primary, sweeps)
    render_shapes(out, obs, primary, sweeps, report)
    report["wall_s"] = time.monotonic() - begin
    report["script_sha256"] = digest(Path(__file__))
    report["front_source_sha256"] = digest(HERE / "front_sizing.cpp")
    # Write the receipt last so a partial build, sweep or plot cannot be
    # mistaken for a completed analysis of the archived model.
    tmp = out / "diagnostic.json.part"
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    tmp.replace(out / "diagnostic.json")


if __name__ == "__main__":
    main()
