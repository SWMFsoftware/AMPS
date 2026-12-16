"""Compare the extended Bastille Parker control with native UTC fluxes."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timedelta, timezone
import hashlib
import json
import math
from pathlib import Path
import re

from compare_hourly_spectra import (EPS_BANDS, HOUR, PANEL_TIMES, SHOCK, checked_archive,
                                   fold, load_epam, mean_of_native_hour, model_hours,
                                   read_goes, utc_stamp)
from run_tube_pilot import CLOCK, END_S, average, digest, load_history, utc
from supplemental_spectra import observation_row, sampex_pet, soho_and_ape, wind_3dp

INTEGRAL = {f"p{i}_flux_ic": e for i, e in enumerate((10, 30, 50, 60, 100), 3)}
HEPAD = [(f"p{i}_flux", a, b) for i, (a, b) in enumerate(((350, 420), (420, 510), (510, 700)), 8)]
CUT = CLOCK+timedelta(seconds=END_S)
DECAY_PANELS = tuple(map(utc, ("2000-07-15T15:00:00Z", "2000-07-16T02:00:00Z",
                               "2000-07-16T14:00:00Z", "2000-07-17T13:00:00Z")))
BASE = "nominal-1-outflow-r2"


def read_goes_integral(path, satellite):
    """Admit corrected NOAA integral channels and native UTC tags only."""
    metadata, data = path.read_text().split("\ndata: \n", 1)
    if f':satellite_id = "{satellite}"' not in metadata or ':sample-time = "5"' not in metadata:
        raise ValueError(f"unexpected NOAA product metadata in {path}")
    for key, e in INTEGRAL.items():
        if (not re.search(rf'^{key}:description = "[^"\n]*>\s*{e} MeV corrected\.', metadata, re.M)
                or f'{key}:units = "p/(cm^2 s sr)"' not in metadata
                or f'{key}:missing_value = "-99999"' not in metadata):
            raise ValueError(f"missing corrected integral metadata for {key}")
    table = {}
    for row in csv.DictReader(data.splitlines()):
        start = datetime.fromisoformat(row["time_tag"])
        if start in table:
            raise ValueError(f"repeated UTC tag in {path}")
        values = {key: float(row[key]) for key in INTEGRAL}
        table[start] = {key: val if math.isfinite(val) and val >= 0 else None
                        for key, val in values.items()}
    return table


def read_ace_integral(path):
    """Read the hourly SIS listing with its documented fill value."""
    raw = path.read_text()
    if any(f"ACE_SIS Prot flux (>{lo} Mev)" not in raw for lo in (10, 30)):
        raise ValueError("expected OMNI/SPDF hourly ACE/SIS listing")
    records = raw.split("YYYY DAY HR", 1)[1].split("</pre>", 1)[0].splitlines()[1:]
    table = {}
    for row in records:
        year, day, hour, low, high = row.split()
        date = datetime.strptime(f"{year} {day} {hour}", "%Y %j %H")
        values = tuple(map(float, (low, high)))
        if date in table or any(not math.isfinite(v) or v < 0 for v in values):
            raise ValueError("invalid ACE/SIS hourly record")
        table[date] = [v if v != 99999.99 else None for v in values]
    return table


def verify_case(matrix, case, receipt, stop_s):
    folder = matrix/case
    files = {"history.csv":"history_sha256", "hourly.csv":"hourly_sha256"}
    if receipt["status"] != "PASS" or any(digest(folder/name) != receipt[key]
                                            for name, key in files.items()):
        raise ValueError(f"unverified model history for {case}")
    model = model_hours(folder/"hourly.csv", stop_s)
    history = load_history(folder/"history.csv", stop_s)
    error = 0.
    # The spectrum is accumulated in C++ on the accepted time steps. Use
    # the independent per-step threshold ledger to check these same hours.
    for t, bins in model.items():
        start = (t-CLOCK).total_seconds()
        for e in INTEGRAL.values():
            expected = average(history, f"j_gt_{e}", start, start+3600)
            actual = fold(bins, e)
            error = max(error, abs(expected-actual)/max(expected, actual, 1e-300))
    if error>1e-12:
        raise ValueError(f"inconsistent threshold integral for {case}: {error:g}")
    return model, error


def comparisons(models, paths):
    nom = models[BASE]
    for suffix in ("08", "10"):
        satellite = f"GOES-{suffix}"
        eps = paths[f"goes{suffix}-eps.csv"]
        products = [
            ("EPS", [(key,e,None) for key,e in INTEGRAL.items()], read_goes_integral(eps,satellite)),
            ("EPS", EPS_BANDS, read_goes(eps,EPS_BANDS,satellite)),
            ("HEPAD", HEPAD, read_goes(paths[f"goes{suffix}-hepad.csv"],HEPAD,satellite)),
        ]
        for hour in nom:
            for inst, bands, native in products:
                for key, lo, hi in bands:
                    value, count = mean_of_native_hour(native,hour,key)
                    yield record(models,hour,satellite,inst,key,lo,hi,value,count)
    if "ace-sis-hourly.html" in paths:
        sis = read_ace_integral(paths["ace-sis-hourly.html"])
        for hour in nom:
            for lo, value in zip((10,30),sis.get(hour,(None,None))):
                yield record(models,hour,"ACE","SIS",f"SIS>{lo}",lo,None,value,int(value is not None))


def model_phase(hour):
    if hour+HOUR<=CUT:
        return "active-shock"
    return "source-off" if hour>=CUT else "mixed"


def record(models, hour, platform, inst, key, lo, hi, observed, count):
    end = hour+HOUR
    modeled = {case:fold(hours[hour],lo,hi) for case,hours in models.items()}
    return dict(start_utc=utc_stamp(hour), stop_utc=utc_stamp(end), model_phase=model_phase(hour),
                platform=platform, instrument=inst, channel=key, lower_MeV=lo, upper_MeV=hi,
                units="p cm^-2 s^-1 sr^-1"+(" MeV^-1" if hi is not None else ""),
                observed=observed, valid_native_records=count, model=modeled[BASE],
                case_min=min(modeled.values()), case_max=max(modeled.values()),
                scope="nominal channel bounds; HEPAD is uncorrected" if inst=="HEPAD"
                else "nominal channel bounds; no absolute amplitude fit")


def epam_context(hours, manifest, sha):
    paths = checked_archive(manifest,sha)
    # The existing LEMS30 reader needs both the HAPI channel metadata and
    # the native time-tagged ion samples. Admit them under the same pin.
    for name in ("metadata/AC_H1_EPM.json","raw/ace-epam-ions-context.csv"):
        if name not in paths:
            raise ValueError(f"missing pinned ACE/EPAM archive member: {name}")
    channels,native = load_epam(manifest.parent)
    for hour in hours:
        if hour<SHOCK["ACE"]<hour+HOUR:
            continue
        for key,lo,hi in channels:
            values = [native[hour].get(i,{}).get(key) for i in range(12)]
            if all(value is not None for value in values):
                yield observation_row(hour,"ACE","EPAM",key,lo,hi,math.fsum(values)/12,12,
                                      "LEMS30 ion context by native UTC time tags",duration=3600)


def wind_and_sampex(paths, hours):
    wind = [p for key,p in sorted(paths.items()) if key.startswith("raw/wi_sosp_3dp_")]
    pet = [p for key,p in sorted(paths.items()) if key.startswith("raw/sampex_pet_")]
    yield from wind_3dp(wind,hours,utc,include_downstream=True)
    yield from sampex_pet(pet,paths["raw/sampex-polar-2000-07.asc"],hours,utc)


def plot(models, rows, out, *, all_spectra=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    colors = {"GOES-08":"#234f83", "GOES-10":"#b15132", "ACE":"#11826e"}
    phase_color = "#eaf1f7"
    model_color = "#251830"
    nominal = models[BASE]
    times = sorted(nominal)
    midpoints = [t+HOUR/2 for t in times]
    fig, axes = plt.subplots(3,1,figsize=(10.5,8.0),sharex=True,constrained_layout=True)
    for ax, e in zip(axes,(10,30,100)):
        series = [[fold(bins,e) for bins in hours.values()] for hours in models.values()]
        central = [fold(nominal[t],e) for t in times]
        ax.axvspan(CUT,times[-1]+HOUR, color=phase_color)
        ax.axvline(CUT,color=".30",lw=1,ls=":")
        ax.fill_between(midpoints,[min(a) for a in zip(*series)],[max(a) for a in zip(*series)],
                        color=model_color, alpha=.16, label="Grid and incoming-case spread")
        ax.plot(midpoints,central,color=model_color,lw=1.7,label="Nominal model")
        for name,color in colors.items():
            obs = [r for r in rows if r["platform"]==name and r["upper_MeV"] is None
                   and r["lower_MeV"]==e and r["observed"] is not None and r["observed"]>0]
            if obs:
                ax.plot([utc(r["start_utc"])+HOUR/2 for r in obs],[r["observed"] for r in obs],
                        linestyle="none",marker="o",ms=2.7,color=color,label=name)
        ax.set(yscale="log",ylabel="Proton flux [pfu]",title=f">{e} MeV",xlim=(times[0],times[-1]+HOUR))
        # Arbitrarily small pre-arrival tails of the diffusive equation can
        # span hundreds of decades. Set the plot floor from the source-off
        # model curves. Keep all the original values in the CSV output.
        late = [v for curve in series for t,v in zip(times,curve) if t>=CUT and v>0]
        if late:
            ax.set_ylim(bottom=min(late)/3)
        ax.grid(alpha=.18,which="major")
    axes[0].legend(ncol=3,fontsize=8)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d Jul\n%H:%M",tz=timezone.utc))
    fig.suptitle("Bastille Day at 1 AU\nShading begins at the model's shock passage and source shutdown")
    for suffix in ("png","pdf"):
        fig.savefig(out/f"bastille-48h-integral.{suffix}",dpi=170)
    plt.close(fig)

    spectra = defaultdict(list)
    for row in rows:
        if row["upper_MeV"] is not None or row.get("archive_center_MeV") is not None:
            spectra[utc(row["start_utc"])].append(row)
    for hours,filename,title in (
            (PANEL_TIMES,"bastille-differential-hours","Proton spectra before the model's 1 AU shock passage"),
            (DECAY_PANELS,"bastille-48h-spectra","Proton spectra during the 48-hour source-off calculation")):
        fig = plot_spectra(nominal,spectra,hours,title)
        for suffix in ("png","pdf"):
            fig.savefig(out/f"{filename}.{suffix}",dpi=170)
        plt.close(fig)
    if all_spectra:
        from matplotlib.backends.backend_pdf import PdfPages

        with PdfPages(out/"bastille-hourly-spectra-all.pdf") as pdf:
            for i in range(0,len(times),4):
                fig = plot_spectra(nominal,spectra,times[i:i+4],"Bastille Day proton spectra at 1 AU")
                pdf.savefig(fig)
                plt.close(fig)


def plot_spectra(model,spectra,hours,title,*,comparison_models=(),
                 model_label="1 AU hourly model mean", continuation=False):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    styles = {"GOES-08":("o","#21609a","GOES-8 EPS"), "GOES-10":("*","#7a4faa","GOES-10 EPS"),
              "EPAM":("D","#9a562c","ACE EPAM ions"), "EPHIN":("^","#007f76","SOHO EPHIN"),
              "ERNE LED":("v","#c65b15","SOHO ERNE LED"), "ERNE HED":("s","#b52e4a","SOHO ERNE HED"),
              "3DP SST":("x","#207aaf","Wind 3DP"), "APE-B":("P","#596b26","Wind APE-B"),
              "PET":("h","#8d3e73","SAMPEX PET polar cap"), "HEPAD":("s","#69747b","GOES HEPAD context")}
    model_color = "#251830"
    fig,axes = plt.subplots(2,2,figsize=(12,8),sharex=True,sharey=True)
    fig.subplots_adjust(left=.11,right=.98,bottom=.135,top=.78,hspace=.23,wspace=.13)
    shown = set()
    for ax,hour in zip(axes.flat,hours):
        bins = [(a,b,j) for a,b,j in model[hour] if a<740 and b>.04]
        intensity = [j if j>0 else math.nan for _,_,j in bins]
        ax.step([bins[0][0]]+[b for _,b,_ in bins], intensity+[intensity[-1]],where="post",
                color=model_color,lw=1.4)
        for _,other,color,linestyle in comparison_models:
            additional=[(a,b,j if j>0 else math.nan) for a,b,j in other[hour] if a<740 and b>.04]
            ax.step([additional[0][0]]+[b for _,b,_ in additional],
                    [j for _,_,j in additional]+[additional[-1][-1]],where="post",
                    color=color,ls=linestyle,lw=1.2)
        if max(j for _,_,j in bins)<1e-10:
            ax.text(.97,.04,"Model below plotting range",ha="right",transform=ax.transAxes,fontsize=9)
        if hour>=CUT:
            ax.set_facecolor("#eaf1f7")
        elif hour<CUT<hour+HOUR:
            ax.set_facecolor("#fff4e7")
        for r in spectra[hour]:
            if r["observed"] is None or r["observed"]<=0:
                continue
            lo,hi,center = r["lower_MeV"],r["upper_MeV"],r.get("archive_center_MeV")
            xerr = None
            if center is None:
                center = math.sqrt(lo*hi)
                xerr = [[center-lo],[hi-center]]
            style = r["platform"] if r["instrument"]=="EPS" else r["instrument"]
            marker,color,_ = styles[style]
            duration = r.get("observed_seconds")
            partial = duration is not None and duration<3540
            shown.add(style)
            ax.errorbar(center,r["observed"],xerr=xerr,fmt=marker,ms=4,mec=color,
                        mfc="white" if partial else color,color=color,lw=.8,alpha=.9)
        # Match the original comparison's limits on every page and prevent
        # very small pre-arrival diffusion tails from dominating log autoscale.
        ax.set(xscale="log",yscale="log",xlim=(.04,740),ylim=(1e-10,4e6),
               title=f"{hour:%d Jul %H:%M}–{hour+HOUR:%H:%M} UTC")
        ax.grid(alpha=.19)
    for ax in list(axes.flat)[len(hours):]:
        ax.set_visible(False)
    legend = [Line2D([],[],color=model_color,label=model_label)]
    legend += [Line2D([],[],color=color,ls=linestyle,label=label)
               for label,_,color,linestyle in comparison_models]
    legend += [Line2D([],[],color=color,marker=marker,ls="none",label=label)
               for key,(marker,color,label) in styles.items() if key in shown]
    fig.suptitle(title,fontsize=16,y=.973)
    fig.legend(handles=legend,loc="upper center",bbox_to_anchor=(.53,.922),
               ncol=4,frameon=False,fontsize=9)
    fig.text(.53,.08,"Proton kinetic energy [MeV]",ha="center")
    fig.text(.03,.46,"Differential intensity [cm⁻² s⁻¹ sr⁻¹ MeV⁻¹]",va="center",rotation=90)
    phase = ("Blue marks post-passage hours in the analytic continuation. Tan marks the mixed hour."
             if continuation else "Blue marks source-off hours and tan marks the transition hour.")
    fig.text(.53,.033,"Bars span energy bands. Hollow markers have <59 min of exposure. Wind 3DP uses native centers and medians.\n"
                       +phase+" The CSV retains lower fluxes.",
             ha="center",fontsize=8.5)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix",type=Path)
    parser.add_argument("original",type=Path,help="frozen pre-extension pilot results.json")
    parser.add_argument("observation_manifest",type=Path)
    parser.add_argument("observation_sha256")
    parser.add_argument("output",type=Path)
    parser.add_argument("--event-context",nargs=2,metavar=("MANIFEST","SHA256"),
                        help="pinned main Bastille bundle with ACE/EPAM ion context")
    parser.add_argument("--particle-supplement",nargs=2,metavar=("MANIFEST","SHA256"),
                        help="pinned SOHO EPHIN and ERNE and Wind APE-B spectra")
    parser.add_argument("--additional-supplement",nargs=2,metavar=("MANIFEST","SHA256"),
                        help="pinned native Wind 3DP and SAMPEX PET context")
    parser.add_argument("--all-spectra",action="store_true",help="also plot every complete UTC hour in one PDF")
    a = parser.parse_args()
    receipt = json.loads((a.matrix/"results.json").read_text())
    frozen = json.loads(a.original.read_text())
    control = receipt["passive_control"]
    stop_s = control["stop_s"]
    if control["start_s"]!=END_S or receipt["design_sha256"]!=frozen["design_sha256"]:
        raise ValueError("passive experiment changed the frozen pre-passage design")
    # Verify the nominal active prefix as bytes including its header. This
    # catches accidental changes to the first run before comparing data.
    with (a.matrix/BASE/"history.csv").open("rb") as history:
        prefix = hashlib.sha256(next(history))
        for row in history:
            if float(row.split(b",", 2)[1])>END_S:
                break
            prefix.update(row)
    if prefix.hexdigest()!=frozen["cases"][BASE]["history_sha256"]:
        raise ValueError("extended nominal model changed the pre-passage history")
    models, errors = {}, {}
    for case, record in receipt["cases"].items():
        models[case], errors[case] = verify_case(a.matrix,case,record,stop_s)
    paths = checked_archive(a.observation_manifest,a.observation_sha256)
    rows = list(comparisons(models,paths))
    nominal = models[BASE]
    supplements = {}
    for option,reader in ((a.event_context,lambda manifest,sha: epam_context(nominal,manifest,sha)),
                          (a.particle_supplement,lambda manifest,sha: soho_and_ape(
                              checked_archive(manifest,sha),nominal,utc,include_downstream=True)),
                          (a.additional_supplement,lambda manifest,sha: wind_and_sampex(
                              checked_archive(manifest,sha),nominal))):
        if option:
            manifest,sha = Path(option[0]),option[1]
            for r in reader(manifest,sha):
                r["model_phase"] = model_phase(utc(r["start_utc"]))
                rows.append(r)
            supplements[str(manifest)] = sha
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.output/"comparison.csv").open("w",newline="") as stream:
        fields = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    plot(models,rows,a.output,all_spectra=a.all_spectra)
    counts = Counter((r["platform"],r["instrument"],r["model_phase"]) for r in rows if r["observed"] is not None)
    changes = {}
    for threshold in (10,30,100):
        records = [r for r in rows if r["platform"]=="GOES-08" and r["lower_MeV"]==threshold
                   and r["upper_MeV"] is None and r["model_phase"]=="source-off"]
        first, last = records[0], records[-1]
        changes[str(threshold)] = {"first_hour":first["start_utc"],"last_hour":last["start_utc"],
            "model_pfu":[first["model"],last["model"]],"GOES-08_pfu":[first["observed"],last["observed"]]}
    summary = {"observational_status":"SKIP", "scope":"exploratory 1 AU source-off control with no refit",
               "utc_start":utc_stamp(CLOCK), "utc_switch":utc_stamp(CUT),
               "utc_stop":utc_stamp(CLOCK+timedelta(seconds=stop_s)),
               "model_hours":len(models[BASE]), "channel_hours":len(rows),
               "nominal_active_history_sha256":prefix.hexdigest(),
               "hourly_recount_max_relative_error":errors,
               "source_off_first_and_last_hour":changes,
               "observation_manifest_sha256":a.observation_sha256,
               "supplemental_manifests":supplements,
               "spectrum_panel_hours_utc":[utc_stamp(h) for h in (*PANEL_TIMES,*DECAY_PANELS)],
               "observational_coverage":{"/".join(key):val for key,val in sorted(counts.items())}}
    (a.output/"comparison.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print(f"{summary['model_hours']} complete UTC hours, {len(rows)} channel-hours, max discrepancy {max(errors.values()):.3g}")


if __name__=="__main__":
    main()
