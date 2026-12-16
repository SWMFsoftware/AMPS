"""Compare the conditional post-passage scattering experiment with archival observations."""

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

from compare_beyond_1au import MC_END, load_model, save, wind_regime
from compare_decay import BASE, CUT, DECAY_PANELS, comparisons, epam_context, plot_spectra, wind_and_sampex
from compare_hourly_spectra import HOUR, PANEL_TIMES, checked_archive, fold
from run_tube_pilot import END_S, digest, load_history, utc
from supplemental_spectra import soho_and_ape

PRIMARY = "resonant-parker"
CURVES = {
    PRIMARY: ("Resonant upstream / Parker downstream", "#261938", "-"),
    "resonant-bohm": ("Resonant upstream / Bohm downstream", "#dc782b", "-."),
    "thin-parker": ("Fixed-width upstream / Parker downstream", "#176a9a", "--"),
    "broad-parker": ("Broad upstream / Parker downstream", "#647484", ":"),
    "resonant-parker-zero-work": ("Resonant / no new seeds or shock work", "#24845f", "--"),
}
GOES = {"GOES-08": "#a83644", "GOES-10": "#cc8231", "ACE": "#098479"}


def prefix(path):
    with path.open("rb") as stream:
        header = next(stream)
        return header + b"".join(row for row in stream if float(row.split(b",", 2)[1]) <= END_S)


def collect(models, manifests):
    paths, context, supplement, native = manifests
    primary = models[PRIMARY]
    rows = list(comparisons({BASE: primary}, paths))
    for reader in (epam_context(primary, context[0], context[1]),
                   soho_and_ape(supplement, primary, utc, include_downstream=True),
                   wind_and_sampex(native, primary)):
        rows.extend(reader)
    return rows


def exposure_summary(models, cohorts, rows, config, refined):
    record = config["observations"]
    first, last = map(utc, record["trend_exposures_start_utc"])
    start, stop = map(utc, record["nominal_sheath"])
    bands = record["thresholds_MeV"]
    hours = tuple(start + i*HOUR for i in range((stop-start)//HOUR))
    observed = {(utc(row["start_utc"]),row["lower_MeV"]): row["observed"] for row in rows
                if row["platform"]=="GOES-08" and row["instrument"]=="EPS"
                and row["upper_MeV"] is None}

    def trend(means):
        result = {}
        for band, (early, late) in means.items():
            result[band] = dict(early_pfu=early, late_pfu=late, late_over_early=late/early,
                                log_change=math.log(late/early))
        return dict(channels=result,
                    log_hardness_change_30_over_10=result[30]["log_change"]-result[10]["log_change"])

    def ratios(model, tags):
        result = {}
        for band in bands:
            on = math.fsum(fold(model[hour], band)*HOUR.total_seconds() for hour in hours)
            off = math.fsum(fold(tags["earlier_j"][hour], band)*HOUR.total_seconds() for hour in hours)
            fresh = math.fsum(fold(tags["fresh_j"][hour], band)*HOUR.total_seconds() for hour in hours)
            # Resolve effects far below one ulp of the total by evaluating
            # log((off+fresh)/off) from the independent fresh cohort.
            result[band] = dict(on_pfu_s=on, off_pfu_s=off, fresh_pfu_s=fresh,
                                log_ratio=math.log1p(fresh/off))
        return result

    obs = trend({band:(observed[first, band],observed[last, band]) for band in bands})
    cases = {name:trend({band:(fold(series[first], band),fold(series[last], band)) for band in bands})
             for name, series in models.items()}
    for case in cases.values():
        for band, metrics in case["channels"].items():
            metrics["model_over_observed_early"] = metrics["early_pfu"] / obs["channels"][band]["early_pfu"]
            metrics["model_over_observed_late"] = metrics["late_pfu"] / obs["channels"][band]["late_pfu"]
    materiality = {name:ratios(series, cohorts[name]) for name, series in models.items()}
    adjustments = {}
    adjusted_trends = {}
    if refined is not None:
        adjustments["grid_and_step"] = ratios(*refined)
        adjusted_trends["grid_and_step"] = trend({
            band:(fold(refined[0][first], band),fold(refined[0][last], band)) for band in bands})
    if "resonant-parker-extended-caps" in materiality:
        adjustments["radial_caps"] = materiality["resonant-parker-extended-caps"]
        adjusted_trends["radial_caps"] = cases["resonant-parker-extended-caps"]
    # This is a lower bound on the numerical evidence still required.
    # Refinements changed both caps together, and do not resolve an
    # uncertain connection, downstream physics or detector projection.
    shifts = {key:{b: abs(values[b]["log_ratio"]-materiality[PRIMARY][b]["log_ratio"]) for b in bands}
              for key, values in adjustments.items()}
    trend_shifts = {key:{b:values["channels"][b]["log_change"]-cases[PRIMARY]["channels"][b]["log_change"]
                         for b in bands} for key,values in adjusted_trends.items()}
    return dict(goes8=obs, cases=cases, nominal_sheath_materiality=materiality,
                numeric_log_shifts=shifts, numeric_trend_shifts=trend_shifts,
                adjusted_trends=adjusted_trends, physical_attribution_status="SKIP")


def plot(models, cohorts, rows, histories, out, all_hours):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    primary = models[PRIMARY]
    times = list(primary)
    mids = [hour+HOUR/2 for hour in times]
    start = utc("2000-07-15T15:00:00Z")
    stop = utc("2000-07-15T19:00:00Z")
    first = [h for h in times if h>=start and h<stop]
    def date_axis(ax):
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d Jul\n%H:%M"))
    fig, axes = plt.subplots(4, 1, figsize=(11, 9), sharex=True, constrained_layout=True)
    for ax, b in zip(axes, (10, 30, 100, None)):
        ax.axvspan(CUT, stop, color="#e7f1ec", label="Wind sheath clock")
        ax.axvspan(stop, MC_END, color="#f4eef8", label="Wind MC2 clock")
        ax.axvline(CUT, color=".4", lw=1)
        def ordinate(series, hour):
            if b is not None:
                return fold(series[hour], b)
            denominator = fold(series[hour], 10)
            return fold(series[hour], 30)/denominator if denominator>0 else math.nan
        for key, (label, color, ls) in CURVES.items():
            ax.plot(mids, [ordinate(models[key], h) for h in times],
                    label=label, color=color, ls=ls, lw=1.4)
        for name, color in GOES.items():
            obs = {(utc(r["start_utc"]), r["lower_MeV"]): r["observed"] for r in rows
                   if r["platform"]==name and r["upper_MeV"] is None and r["observed"] and r["observed"]>0}
            if b is not None:
                values = {h: obs.get((h,b),math.nan) for h in times}
            else:
                values = {h:obs[h,30]/obs[h,10] for h in times if (h,30) in obs and (h,10) in obs}
            ax.plot([h+HOUR/2 for h in values], list(values.values()), color=color, linestyle="none",
                    marker="o", ms=2.4, label=name)
        if b is not None:
            ax.set(yscale="log", ylim=(1e-9,None), ylabel=f">{b} MeV [pfu]")
        else:
            ax.set(ylabel=">30 / >10 MeV", ylim=(0,1))
        ax.grid(alpha=.2)
    axes[0].legend(ncol=3, fontsize=8)
    axes[-1].set_xlim(times[0], times[-1]+HOUR)
    axes[-1].set_xlabel("UTC")
    date_axis(axes[-1])
    fig.suptitle("Bastille Day at 1 AU\nConditional prescribed scattering · absolute intensities")
    save(fig, out, "post-passage-intensity")
    plt.close(fig)

    samples = defaultdict(list)
    for row in rows:
        if row["upper_MeV"] is not None or row.get("archive_center_MeV") is not None:
            samples[utc(row["start_utc"])].append(row)
    variants = [(label,models[key],color,ls) for key,(label,color,ls) in CURVES.items()
                if key!=PRIMARY and key!="resonant-parker-zero-work"]
    for hours, name in ((first,"sheath"),(PANEL_TIMES,"pre-passage"),(DECAY_PANELS,"extended")):
        available = [h for h in hours if h in primary]
        if available:
            fig = plot_spectra(primary, samples, available, f"Bastille Day {name} proton spectra",
                               comparison_models=variants, model_label="Resonant / Parker", continuation=True)
            save(fig,out,f"post-passage-spectra-{name}")
            plt.close(fig)
    if all_hours:
        with PdfPages(out/"post-passage-spectra-all-hours.pdf") as pdf:
            for i in range(0,len(times),4):
                fig = plot_spectra(primary,samples,times[i:i+4],"Hourly proton spectra at 1 AU",
                                   comparison_models=variants, model_label="Resonant / Parker", continuation=True)
                pdf.savefig(fig)
                plt.close(fig)

    # The cohort and shock ledgers localize effects before and after delivery
    # to the observer. Gross crossings can include the same proton twice.
    fig, axes = plt.subplots(3,1,figsize=(10,8),sharex=True,constrained_layout=True)
    for key in (PRIMARY, "thin-parker", "broad-parker", "resonant-bohm"):
        label, color, ls = CURVES[key]
        full = models[key]
        subset = [h for h in times if h>=start]
        mid = [h+HOUR/2 for h in subset]
        fresh = cohorts[key]["fresh_j"]
        axes[0].plot(mid,[fold(fresh[h],10)/fold(full[h],10)*100 for h in subset],
                     label=label,color=color,ls=ls)
        axes[1].plot(mid,[fold(full[h],10) for h in subset],color=color,ls=ls)
        dt = [r["stop_s"]-r["start_s"] for r in histories[key]]
        epochs = [CUT+(r["stop_s"]-END_S)/3600*HOUR for r in histories[key]]
        axes[2].plot(epochs,[r["gross_upward_10"]/d for r,d in zip(histories[key],dt)],color=color,ls=ls)
    axes[0].legend(fontsize=8, ncol=2)
    axes[0].set(ylabel="Fresh fraction >10 MeV [%]")
    axes[1].set(yscale="log", ylabel="Intensity >10 MeV [pfu]")
    axes[2].set(yscale="log", ylabel="Gross shock crossings\n[s⁻¹ Wb⁻¹]")
    for ax in axes:
        ax.set_xlim(CUT, times[-1]+HOUR)
        ax.grid(alpha=.2)
    date_axis(axes[-1])
    fig.suptitle("Shock acceleration and arrival at the observer")
    save(fig,out,"post-passage-cohorts")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix",type=Path)
    parser.add_argument("design",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--refined",type=Path)
    parser.add_argument("--observations",type=Path,nargs=4,required=True,
                        metavar="MANIFEST",help="GOES/ACE, event context, SOHO/Wind APE, Wind/SAMPEX manifests")
    parser.add_argument("--all-hours",action="store_true")
    args = parser.parse_args()
    config = json.loads(args.design.read_text())
    observations = config["observations"]
    keys = ("integral_goes_ace","event_context","soho_wind_ape","wind_sampex")
    checked = [(m,observations[key+"_manifest_sha256"]) for m,key in zip(args.observations,keys)]
    inputs = [checked_archive(m,sha) for m,sha in checked]
    run, models, cohorts, errors = load_model(args.matrix)
    if run["suite"]!="post-passage":
        raise ValueError("comparison requires the post-passage experiment")
    for downstream in ("parker","bohm"):
        names = tuple(f"{up}-{downstream}" for up in ("resonant","thin"))
        first, second = [args.matrix/name for name in names]
        if prefix(first/"history.csv")!=prefix(second/"history.csv"):
            raise ValueError(f"{downstream} controls have different histories at passage")
        if digest(first/"crossing.csv")!=digest(second/"crossing.csv"):
            raise ValueError(f"{downstream} controls have different particle states at passage")
    rows = collect(models,(inputs[0],checked[1],inputs[2],inputs[3]))
    refined = None
    if args.refined:
        fine_run, fine, fine_cohorts, fine_errors = load_model(args.refined)
        if run["executable_sha256"]!=fine_run["executable_sha256"]:
            raise ValueError("refinement and nominal decks used different executables")
        name = "resonant-parker-refined"
        refined = fine[name], fine_cohorts[name]
        errors.update(fine_errors)
    summary = exposure_summary(models,cohorts,rows,config,refined)
    for row in rows:
        hour = utc(row["start_utc"])
        lo, hi = row["lower_MeV"], row["upper_MeV"]
        center = row.get("archive_center_MeV")
        row["phase"] = wind_regime(hour)
        for case, series in models.items():
            bins = series[hour]
            if center is not None:
                row[case] = next((j for a,b,j in bins if a<=center<b),None)
            elif lo is not None and bins[0][0]<=lo and (hi is None or hi<=bins[-1][1]):
                row[case] = fold(bins,lo,hi)
            else:
                row[case] = None
    args.output.mkdir(parents=True)
    with (args.output/"comparison.csv").open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
    summary.update(comparison_sha256=digest(args.output/"comparison.csv"),
                   run_sha256=digest(args.matrix/"results.json"), frozen_design_sha256=digest(args.design),
                   observation_manifest_sha256={str(m):sha for m,sha in checked},
                   checked_momentum_integral_errors=errors,
                   experimental_scope=config["scope"], event_validation="SKIP")
    (args.output/"comparison.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    histories = {name:load_history(args.matrix/name/"history.csv",run["stop_s"]) for name in CURVES}
    plot(models,cohorts,rows,histories,args.output,args.all_hours)


if __name__=="__main__":
    main()
