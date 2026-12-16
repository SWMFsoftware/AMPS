"""Join the active Bastille extension to pinned 1 AU spacecraft intensities."""

import argparse
from collections import defaultdict
import csv
from datetime import timedelta, timezone
import json
import math
from pathlib import Path

from compare_decay import (BASE, CUT, DECAY_PANELS, comparisons, epam_context, plot_spectra,
                           verify_case, wind_and_sampex)
from compare_hourly_spectra import HOUR, PANEL_TIMES, checked_archive, fold, utc_stamp
from run_beyond_1au import CONTINUATION, read_cohorts
from run_tube_pilot import CLOCK, END_S, average, digest, load_history, utc
from supplemental_spectra import soho_and_ape

NOMINAL = "broad-parker"
ANISOTROPIC = "broad-parker-anisotropic"
BANDS = (10, 30, 100)
SHEATH_START, SHEATH_STOP = map(utc, ("2000-07-15T15:00:00Z","2000-07-15T19:00:00Z"))
MC_END = utc("2000-07-16T09:00:00Z")
SELECTED_SHEATH = tuple(SHEATH_START + i*HOUR for i in range(4))


def read_components(path):
    groups = {k:defaultdict(list) for k in ("earlier_j","fresh_j","fresh_shock_j")}
    with path.open(newline="") as input_file:
        for row in csv.DictReader(input_file):
            start = CLOCK+timedelta(seconds=float(row["start_s"]))
            end = CLOCK+timedelta(seconds=float(row["stop_s"]))
            lo,hi = (float(row[k]) for k in ("T_low_MeV","T_high_MeV"))
            if end-start!=HOUR or not 0<lo<hi:
                raise ValueError("invalid time or energy coverage for tagged hourly spectra")
            for field,data in groups.items():
                j=float(row[field])
                if not (math.isfinite(j) and j>=0) or (data[start] and data[start][-1][1]!=lo):
                    raise ValueError("invalid or missing cohort spectrum bin")
                data[start].append((lo,hi,j))
    return groups


def wind_regime(hour):
    # These dates label panels with the published Wind chronology. This
    # reader has no independent line connectivities or spacecraft mask.
    if hour+HOUR<=CUT:
        return "pre-passage"
    if hour<CUT:
        return "mixed-passage-hour"
    if hour<SHEATH_STOP:
        return "Wind-sheath-reference"
    return "Wind-MC2-reference" if hour<MC_END else "post-MC2-context"


def load_model(matrix):
    receipt=json.loads((matrix/"results.json").read_text())
    if receipt["design_sha256"]!=digest(CONTINUATION) or receipt["crossing_s"]!=END_S:
        raise ValueError("model receipt uses a different design or crossing")
    models, cohorts, errors={},{},{}
    for name, record in receipt["cases"].items():
        folder=matrix/name
        artifacts=record["outcomes_sha256"]
        model, error=verify_case(matrix,name,{"status":record["status"],**{
            stem+"_sha256":artifacts[stem+".csv"] for stem in ("history","hourly")}},receipt["stop_s"])
        for item in ("cohort-hourly.csv","cohorts.csv"):
            if digest(folder/item)!=artifacts[item]:
                raise ValueError(f"{name} cohort receipt does not identify {item}")
        groups=read_components(folder/"cohort-hourly.csv")
        earlier, fresh=groups["earlier_j"],groups["fresh_j"]
        if any(list(series)!=list(model) for series in groups.values()):
            raise ValueError("cohort and full model have different UTC coverage")
        for hour, spectrum in model.items():
            if not len(spectrum)==len(earlier[hour])==len(fresh[hour]):
                raise ValueError("cohort and full model have different energy coverage")
            for (a,b,j),(c,d,i),(e,f,k) in zip(spectrum,earlier[hour],fresh[hour]):
                if (a,b)!=(c,d) or (a,b)!=(e,f) or not math.isclose(j,i+k,rel_tol=2e-12,abs_tol=1e-300):
                    raise ValueError(f"combined hourly spectrum failed its cohort ledger for {name}")
        models[name],cohorts[name],errors[name]=model,groups,error
    return receipt,models,cohorts,errors


def compare_observations(models, cohorts, paths, root, options):
    nominal=models[NOMINAL]
    rows=list(comparisons({BASE:nominal,ANISOTROPIC:models[ANISOTROPIC]},paths))
    readers=((options.event_context,lambda m,h: epam_context(nominal,m,h)),
             (options.particle_supplement,lambda m,h:soho_and_ape(
                 checked_archive(m,h),nominal,utc,include_downstream=True)),
             (options.additional_supplement,lambda m,h:wind_and_sampex(checked_archive(m,h),nominal)))
    manifests={}
    for option, reader in readers:
        if option:
            manifest, sha=Path(option[0]),option[1]
            rows.extend(reader(manifest,sha))
            manifests[str(manifest)]=sha
    groups=cohorts[NOMINAL]
    for row in rows:
        hour=utc(row["start_utc"])
        row["model_phase"]=wind_regime(hour)
        lo,hi=row["lower_MeV"],row["upper_MeV"]
        center=row.get("archive_center_MeV")
        row["comparison_response"]="archive energy center" if center is not None else "nominal band"
        traces=[("model",nominal),("model_no_new_seed",groups["earlier_j"]),
                ("model_fresh_seeds",groups["fresh_j"]),("model_anisotropic",models[ANISOTROPIC])]
        if "broad-parker-refined" in models:
            traces.extend((("model_refined",models["broad-parker-refined"]),
                           ("model_refined_no_new_seed",cohorts["broad-parker-refined"]["earlier_j"]),
                           ("model_refined_fresh_seeds",cohorts["broad-parker-refined"]["fresh_j"])))
        for label, model in traces:
            bins=model[hour]
            if center is not None:
                # Wind's native center-only rates have no archived upper
                # and lower edges. Compare the containing model bin and
                # leave missing energy response metadata visible.
                row[label]=next((j for a,b,j in bins if a<=center<b),None)
            elif lo is not None and bins[0][0]<=lo and (hi is None or hi<=bins[-1][1]):
                row[label]=fold(bins,lo,hi)
            else:
                row[label]=None
        row.pop("case_min",None)
        row.pop("case_max",None)
        original_scope=row.get("scope","")
        row["scope"]=" ".join((original_scope,"Retrospective comparison with the trial seed fraction and analytic connection.")).strip()
    with (root/"comparison.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
    return rows,manifests


def save(fig,out,name):
    for ext in ("png","pdf"):
        fig.savefig(out/f"{name}.{ext}",dpi=170)


def plot(models, cohorts, rows, shock_rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    chosen="broad-parker-refined" if "broad-parker-refined" in models else NOMINAL
    nominal=models[chosen]
    earlier=cohorts[chosen]["earlier_j"]
    times=list(nominal)
    mids=[h+HOUR/2 for h in times]
    palette={"GOES-08":"#2e5f94","GOES-10":"#b05931","ACE":"#177465"}
    main_label="Continued 1.0"+(" (refined)" if chosen!=NOMINAL else "")
    variants=(("Continued 0.1",models[ANISOTROPIC],"#8f4b2c",":"),
              ("No new seeds 1.0",earlier,"#688497","--"))
    fig,axes=plt.subplots(3,1,figsize=(11,8),sharex=True,constrained_layout=True)
    for ax,band in zip(axes,BANDS):
        ax.axvspan(CUT,SHEATH_STOP,color="#e8f1f0")
        ax.axvspan(SHEATH_STOP,MC_END,color="#f3eff8")
        ax.axvline(CUT,color=".38",lw=1)
        for label,series,color,style in ((main_label,nominal,"#261938","-"),*variants):
            ax.plot(mids,[positive(fold(series[h],band)) for h in times],
                    color=color,ls=style,lw=1.5,label=label)
        for satellite,color in palette.items():
            obs=[r for r in rows if r["platform"]==satellite and r["lower_MeV"]==band and
                 r["upper_MeV"] is None and r["observed"] is not None and r["observed"]>0]
            if obs:
                ax.plot([utc(r["start_utc"])+HOUR/2 for r in obs],[r["observed"] for r in obs],
                        ls="none",marker="o",ms=2.5,color=color,label=satellite)
        ax.set(yscale="log",ylabel="Proton flux [pfu]",title=f">{band} MeV")
        values=[fold(series[h],band) for h in times if h>=SHEATH_START
                for series in (nominal,earlier,models[ANISOTROPIC])]
        positive_values=[v for v in values if v>0]
        if positive_values:
            ax.set_ylim(bottom=max(1e-12,min(positive_values)/3))
        ax.grid(alpha=.2,which="major")
    axes[0].legend(ncol=3,fontsize=8)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d Jul\n%H:%M",tz=timezone.utc))
    fig.suptitle("Bastille Day proton intensities at 1 AU\n"
                 "Labels give the accelerator $\\kappa_\\perp/\\kappa_\\parallel$. "
                 "Shading marks Wind sheath and cloud times.")
    save(fig,out,"bastille-beyond-1au-integral")
    plt.close(fig)

    spectra=defaultdict(list)
    for row in rows:
        if row["upper_MeV"] is not None or row.get("archive_center_MeV") is not None:
            spectra[utc(row["start_utc"])].append(row)
    for hours,name,title in (
            (PANEL_TIMES,"bastille-differential-hours","Proton spectra before shock passage"),
            (SELECTED_SHEATH,"bastille-beyond-1au-sheath-spectra","Proton spectra during the nominal Wind sheath hours"),
            (DECAY_PANELS,"bastille-beyond-1au-spectra","Proton spectra during the active continuation")):
        admitted=tuple(h for h in hours if h in nominal)
        if admitted:
            fig=plot_spectra(nominal,spectra,admitted,title,comparison_models=variants,
                             model_label=main_label,continuation=True)
            save(fig,out,name)
            plt.close(fig)
    with PdfPages(out/"bastille-beyond-1au-all-hours.pdf") as pdf:
        for i in range(0,len(times),4):
            fig=plot_spectra(nominal,spectra,times[i:i+4],"Hourly proton spectra at 1 AU",
                             comparison_models=variants,model_label=main_label,continuation=True)
            pdf.savefig(fig)
            plt.close(fig)

    fig,axes=plt.subplots(3,1,figsize=(10,8),sharex=True,constrained_layout=True)
    for ax,band in zip(axes,BANDS):
        for label,case,color in (("Ratio 1.0",chosen,"#261938"),("Ratio 0.1",ANISOTROPIC,"#8f4b2c")):
            history=shock_rows[case]
            times=[CLOCK+timedelta(seconds=r["stop_s"]) for r in history]
            for field,style,place in ((f"fresh_shock_gt_{band}","-","shock"),
                                      (f"fresh_gt_{band}","--","observer")):
                ax.plot(times,[positive(r[field]) for r in history],ls=style,
                        color=color,lw=1.3,label=f"{label}, {place}")
        ax.set(yscale="log",ylim=(1e-16,None),ylabel="Proton flux [pfu]",title=f"Fresh protons >{band} MeV")
        ax.grid(alpha=.19)
        ax.set_xlim(CUT,SHEATH_STOP)
    axes[0].legend(ncol=2,fontsize=8)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M",tz=timezone.utc))
    axes[-1].set_xlabel("15 July 2000 UTC")
    fig.suptitle("Post-passage seeds at the moving shock and at 1 AU\n"
                 "Ratios denote $\\kappa_\\perp/\\kappa_\\parallel$ in the accelerator")
    save(fig,out,"bastille-beyond-1au-fresh-tail")
    plt.close(fig)


def positive(x):
    return x if x>0 else math.nan


def metrics(models, cohorts):
    summary={}
    for name,model in models.items():
        summary[name]={}
        for band in BANDS:
            hours=[h for h in SELECTED_SHEATH if h in model]
            old=cohorts[name]["earlier_j"]
            fresh=cohorts[name]["fresh_j"]
            # Use sums over complete hours with no geometrical or flux fit.
            # The Wind mask is for descriptive engineering readback only.
            a=math.fsum(fold(old[h],band)*3600 for h in hours)
            b=math.fsum(fold(fresh[h],band)*3600 for h in hours)
            first,last=DECAY_PANELS[0],DECAY_PANELS[-1]
            relative=[fold(fresh[h],band)/fold(old[h],band)
                      for h in (first,last) if h in old and fold(old[h],band)>0]
            summary[name][str(band)]=dict(nominal_sheath_complete_hours=len(hours),
                earlier_fluence=a,fresh_fluence=b,fresh_fraction=b/(a+b) if a+b>0 else None,
                log_continued_vs_no_new=math.log1p(b/a) if a>0 else None,
                late_minus_early_decay_correction=math.log1p(relative[1])-math.log1p(relative[0])
                if len(relative)==2 else None)
    return summary


def resolution_metrics(models, cohorts, first_segment, full_controls):
    """Read paired sensitivity in the same observer windows and physical units."""
    def compare(other, groups, windows, baseline):
        result={}
        for name,hours in windows.items():
            hours=list(hours)
            for band in BANDS:
                nominal=math.fsum(fold(cohorts[baseline]["fresh_j"][h],band)*3600 for h in hours)
                changed=math.fsum(fold(groups["fresh_j"][h],band)*3600 for h in hours)
                full=math.fsum(fold(models[baseline][h],band)*3600 for h in hours)
                total=math.fsum(fold(other[h],band)*3600 for h in hours)
                def shift(a,b):
                    return {"nominal":a,"control":b,"absolute_shift":abs(a-b),
                            "fractional_shift":abs(a-b)/a if a>0 else None,
                            "within_one_percent":abs(math.log(b/a))<=math.log(1.01) if a>0 and b>0 else None}
                result[f"{name}:>{band}"]=dict(fresh_fluence=shift(nominal,changed),
                                              total_fluence=shift(full,total))
        return result

    windows={"nominal_Wind_sheath":SELECTED_SHEATH,
             "complete_post_crossing":tuple(h for h in models[NOMINAL] if h>=SHEATH_START)}
    controls={name:compare(models[name],cohorts[name],windows,NOMINAL) for name in
              ("broad-parker-refined","broad-parker-extended-caps","broad-parker-inner-absorbing")
              if name in models}
    for directory in first_segment:
        _, more, components, _=load_model(directory)
        for name, model in more.items():
            baseline=ANISOTROPIC if "anisotropic" in name else NOMINAL
            controls[name]=compare(model,components[name],{"nominal_Wind_sheath":SELECTED_SHEATH},baseline)
    for directory in full_controls:
        _, more, components, _=load_model(directory)
        for name,model in more.items():
            baseline=ANISOTROPIC if "anisotropic" in name else NOMINAL
            controls[name+"-full-clock"]=compare(model,components[name],windows,baseline)
    return controls


def plot_momentum_resolution(controls, out):
    from matplotlib import pyplot as plt

    figure,axes=plt.subplots(1,3,figsize=(10,3.6),constrained_layout=True)
    variants=(("broad-parker-momentum","broad-parker-momentum256","Ratio 1.0","#261938"),
              ("broad-parker-anisotropic-momentum","broad-parker-anisotropic-momentum256","Ratio 0.1","#8f4b2c"))
    plotted=False
    for ax,band in zip(axes,BANDS):
        key=f"nominal_Wind_sheath:>{band}"
        for medium,fine,label,color in variants:
            if medium in controls:
                a=controls[medium][key]["fresh_fluence"]
                sizes=[64,128]
                fluences=[positive(a["nominal"]),positive(a["control"])]
                if fine in controls:
                    sizes.append(256)
                    fluences.append(positive(controls[fine][key]["fresh_fluence"]["control"]))
                ax.plot(sizes,fluences,marker="o",color=color,label=label)
                plotted=True
        ax.set(title=f">{band} MeV",xscale="log",yscale="log")
        ax.set_xticks([64,128,256],["64","128","256"])
        ax.set_xlabel("Bins per momentum decade")
        ax.grid(alpha=.2)
    if plotted:
        axes[0].set_ylabel("Fresh fluence [pfu s]")
        axes[0].legend(fontsize=8)
        figure.suptitle("Sheath-window momentum resolution at 1 AU\n"
                        "Ratios denote $\\kappa_\\perp/\\kappa_\\parallel$ in the accelerator")
        save(figure,out,"bastille-beyond-1au-momentum-resolution")
    plt.close(figure)


def prefix_metrics(receipt, matrix, original):
    """Compare the original crossing inventory with the new extended warmup."""
    if original is None:
        return {}
    previous=json.loads((original/"results.json").read_text())
    archive=original/BASE/"history.csv"
    if digest(archive)!=previous["cases"][BASE]["history_sha256"]:
        raise ValueError("original active prefix digest mismatch")
    before=load_history(archive,END_S)
    after=load_history(matrix/NOMINAL/"history.csv",receipt["stop_s"])
    crossing=next(row for row in after if row["stop_s"]==END_S)
    low,high=(utc("2000-07-15T13:00:00Z")-CLOCK).total_seconds(),(utc("2000-07-15T14:00:00Z")-CLOCK).total_seconds()
    return dict(original_sha256=digest(archive),
                archived_crossing_inventory_per_Wb=before[-1]["inventory"],
                extended_crossing_inventory_per_Wb=crossing["inventory"],
                last_complete_pre_passage_hour_utc="2000-07-15T13:00:00Z",
                flux_pfu={str(b):{"archived":average(before,f"j_gt_{b}",low,high),
                                  "extended":average(after,f"j_gt_{b}",low,high)} for b in BANDS})


def reacceleration_control(receipt, cohorts):
    zero="broad-parker-zero-work"
    if zero not in cohorts:
        return {}
    moving=cohorts[NOMINAL]["earlier_j"]
    held=cohorts[zero]["earlier_j"]
    windows={"nominal_Wind_sheath":SELECTED_SHEATH,
             "complete_post_crossing":tuple(hour for hour in moving if hour>=SHEATH_START)}
    results={}
    for name,hours in windows.items():
        for energy in BANDS:
            with_work=math.fsum(fold(moving[h],energy)*3600 for h in hours)
            no_work=math.fsum(fold(held[h],energy)*3600 for h in hours)
            results[f"{name}:>{energy}"]={"with_post_crossing_shock_work":with_work,
                                         "zero_post_crossing_shock_work":no_work}
    return dict(earlier_shock_J_per_Wb=receipt["cases"][NOMINAL]["earlier_shock_J_per_Wb"],
                fluences=results)


def export_return_flux(receipts,out):
    """Add the observer-frame outward current to the separate tube flux terms."""
    with (out/"fresh-observer-return-flux.csv").open("w",newline="") as stream:
        fields=("case","start_utc","stop_utc","threshold_MeV",
                "advective_out_per_m2_s","diffusive_out_per_m2_s","net_out_per_m2_s")
        writer=csv.writer(stream)
        writer.writerow(fields)
        for case, rows in receipts.items():
            for row in rows:
                t0,t1=[utc_stamp(CLOCK+timedelta(seconds=row[key])) for key in ("start_s","stop_s")]
                for energy in BANDS:
                    adv=row[f"fresh_advective_out_gt_{energy}"]
                    diff=row[f"fresh_diffusive_out_gt_{energy}"]
                    writer.writerow([case,t0,t1,energy,adv,diff,adv+diff])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix",type=Path)
    parser.add_argument("observation_manifest",type=Path)
    parser.add_argument("observation_sha256")
    parser.add_argument("output",type=Path)
    for flag in ("event-context","particle-supplement","additional-supplement"):
        parser.add_argument("--"+flag,nargs=2,metavar=("MANIFEST","SHA256"))
    parser.add_argument("--first-segment",type=Path,action="append",default=[],
                        help="receipted independent time and momentum controls (repeatable)")
    parser.add_argument("--full-controls",type=Path,action="append",default=[],
                        help="receipted independent controls over the complete campaign clock")
    parser.add_argument("--archived-prefix",type=Path,help="receipted original active matrix")
    options=parser.parse_args()
    receipt,models,cohorts,errors=load_model(options.matrix)
    paths=checked_archive(options.observation_manifest,options.observation_sha256)
    out=options.output
    out.mkdir(parents=True)
    rows,sources=compare_observations(models,cohorts,paths,out,options)
    shock_names=[NOMINAL,ANISOTROPIC]
    if "broad-parker-refined" in models:
        shock_names.append("broad-parker-refined")
    shock_rows={name:read_cohorts(options.matrix/name/"cohorts.csv") for name in shock_names}
    export_return_flux(shock_rows,out)
    plot(models,cohorts,rows,shock_rows,out)
    count=defaultdict(int)
    for row in rows:
        if row["observed"] is not None:
            count[f'{row["platform"]}/{row["instrument"]}']+=1
    controls=resolution_metrics(models,cohorts,options.first_segment,options.full_controls)
    plot_momentum_resolution(controls,out)
    report=dict(scope=receipt["scope"], observational_status="SKIP",complete_hours=len(models[NOMINAL]),
        channel_hours=len(rows), observation_manifest_sha256=options.observation_sha256,
        supplemental_manifests=sources, model_receipt_sha256=digest(options.matrix/"results.json"),
        hourly_threshold_recount_relative=errors, contrasts=metrics(models,cohorts),
        observer_data_rows=dict(sorted(count.items())), source_fit=False, connectivity_admitted=False,
        pre_crossing=prefix_metrics(receipt,options.matrix,options.archived_prefix),
        reacceleration_control=reacceleration_control(receipt,cohorts),
        numerical_controls=controls)
    (out/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(f"{report['complete_hours']} complete UTC hours, {len(rows)} channel-hours")


if __name__ == "__main__":
    main()
