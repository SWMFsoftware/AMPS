"""Compare the frozen nominal Bastille pilot with archived spectra by UTC hour."""

import argparse
from collections import defaultdict
import csv
from datetime import datetime, timedelta, timezone
import json
import math
from pathlib import Path
import re

from run_tube_pilot import ARCHIVE, CLOCK, END_S, digest, load_history, prepare, utc
from prepare_event import verify_manifest
from supplemental_spectra import observation_row, sampex_pet, soho_and_ape, wind_3dp

HOUR = timedelta(hours=1)
FIVE_MIN = timedelta(minutes=5)
DIFF = "p cm^-2 s^-1 sr^-1 MeV^-1"
PFU = "p cm^-2 s^-1 sr^-1"
SHOCK = {"GOES-8":utc("2000-07-15T14:37:00Z"),"ACE":utc("2000-07-15T14:16:19Z")}
PANEL_TIMES = tuple(map(utc, ("2000-07-14T11:00:00Z","2000-07-14T16:00:00Z",
                              "2000-07-15T00:00:00Z","2000-07-15T13:00:00Z")))
ONSET_BANDS = ((10,30),(30,60),(60,100),(100,300))
EPS_BANDS = [(f"p{i}_flux_c", a, b) for i, (a, b) in enumerate(
    ((.6, 4), (4, 9), (9, 15), (15, 44), (40, 80), (80, 165), (165, 500)), 1)]


def utc_stamp(value):
    """The event reader uses naive datetimes on a fixed UTC clock."""
    return value.isoformat()+"Z"


def fold(bins, lower, upper=None):
    """Integrate represented cell means over energy, then divide by band width.

    The solver's native bins are conservative number bins in log momentum.
    The exported differential intensity is a mean per MeV inside each bin.
    Apply an ideal top-hat response with exactly clipped energy overlaps.
    """
    stop = bins[-1][1] if upper is None else upper
    if not bins[0][0]<=lower<stop<=bins[-1][1]:
        raise ValueError("energy channel outside the model grid")
    integrated=math.fsum(max(0.,min(stop,b)-max(lower,a))*j for a,b,j in bins)
    return integrated if upper is None else integrated/(stop-lower)


def model_hours(path, end_s=END_S):
    series=defaultdict(list)
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            start,stop=(CLOCK+timedelta(seconds=float(r[k])) for k in ("start_s","stop_s"))
            a,b,j=(float(r[k]) for k in ("T_low_MeV","T_high_MeV","j_per_cm2_s_sr_MeV"))
            if stop-start!=HOUR or start.minute or start.second or not (0<a<b and math.isfinite(j) and j>=0):
                raise ValueError("invalid model spectrum bin or hour")
            if series[start] and a!=series[start][-1][1]:
                raise ValueError("missing or noncontiguous model energy bins")
            series[start].append((a,b,j))
    first=CLOCK.replace(minute=0,second=0)+HOUR
    final=CLOCK+timedelta(seconds=end_s)
    wanted=[first+i*HOUR for i in range((final-first)//HOUR)]
    if list(series)!=wanted or len({len(b) for b in series.values()})!=1:
        raise ValueError("model hour or energy coverage is incomplete")
    return series


def read_goes(path, bands, satellite="GOES-08"):
    meta,tab=path.read_text().split("\ndata: \n",1)
    if f':satellite_id = "{satellite}"' not in meta or ':sample-time = "5"' not in meta:
        raise ValueError("unrecognized GOES satellite or accumulation")
    for key,lo,hi in bands:
        # Use the corrected EPS description limits. For P3 the archive
        # long_label differs, so record both responses in the CSV.
        match=re.search(rf'^{key}:description = "[^"]*?([0-9.]+)\s*-\s*([0-9.]+) MeV',
                        meta,re.M)
        if (match is None or tuple(map(float,match.groups()))!=(lo,hi) or
            f'{key}:units = "p/(cm^2 s sr MeV)"' not in meta or
            f'{key}:missing_value = "-99999"' not in meta):
            raise ValueError(f"unrecognized GOES metadata for {key}")
    table={}
    for row in csv.DictReader(tab.splitlines()):
        t=datetime.fromisoformat(row["time_tag"])
        if t in table:
            raise ValueError("duplicated GOES time tag")
        table[t]={}
        for key,_,_ in bands:
            v=float(row[key])
            table[t][key]=v if math.isfinite(v) and v>=0 else None
    return table


def mean_of_native_hour(table, hour, key):
    # Require twelve native five-minute samples. No filling or partial
    # averages across the onset, spacecraft passage, or flagged records.
    raw=[table.get(hour+i*FIVE_MIN,{}).get(key) for i in range(12)]
    n=sum(v is not None for v in raw)
    return math.fsum(raw)/12 if n==12 else None,n


def load_epam(root):
    meta=json.loads((root/"metadata/AC_H1_EPM.json").read_text())
    params={r["name"]:r for r in meta["parameters"]}
    channels=[]
    for i in range(1,9):
        key=f"P{i}"
        p=params[key]
        bounds=re.search(r"([0-9.]+)-([0-9.]+) MeV Ions",p["description"])
        if not bounds or "LEMS30" not in p["description"] or p["units"]!="1/(cm**2-s-sr-MeV)":
            raise ValueError("unrecognized ACE ion band metadata")
        channels.append((key,*map(float,bounds.groups())))
    series=defaultdict(dict)
    with (root/"raw/ace-epam-ions-context.csv").open(newline="") as s:
        for time,*values in csv.reader(s):
            if len(values)!=16:
                raise ValueError("invalid EPAM context record")
            t=utc(time)
            hour=t.replace(minute=0,second=0,microsecond=0)
            slot=int((t-hour).total_seconds())//300
            if slot in series[hour]:
                raise ValueError("repeated EPAM slot")
            ints=[float(v) for v in values[:8]]
            series[hour][slot]={
                key:v if math.isfinite(v) and v>=0 and v!=float(params[key]["fill"]) else None
                for (key,_,_),v in zip(channels,ints)}
    return channels,series


def join(model,root,preflight):
    eps=EPS_BANDS
    hepad=[(f"p{i}_flux",a,b) for i,(a,b) in enumerate(((350,420),(420,510),(510,700)),8)]
    folder=root/"radiation-pilot-v1/observations"
    g=read_goes(folder/"g08_eps_5m_20000701_20000731.csv",eps)
    h=read_goes(folder/"g08_hepad_5m_20000701_20000731.csv",hepad)
    ions,ep=load_epam(root)
    archive=defaultdict(dict)
    for r in preflight["radiation_exposures"]:
        if r["instrument"] in ("SIS","EPS") and r["mask"]=="nominal_time_overlap_only":
            t=utc(r["start_utc"])
            archive[r["instrument"],r["channel"]][t]=r["observed_archive_value"]
    rows=[]
    for t,bins in model.items():
        def add(platform,inst,key,lo,hi,obs,count,use,modeled=None):
            rows.append(dict(start_utc=utc_stamp(t),stop_utc=utc_stamp(t+HOUR),
                platform=platform,instrument=inst,channel=key,lower_MeV=lo,upper_MeV=hi,
                observed=obs,model=modeled,valid_native_records=count,
                units=PFU if hi is None else DIFF,scope=use))
        for inst,table,bands in (("EPS",g,eps),("HEPAD",h,hepad)):
            for key,a,b in bands:
                val,n=mean_of_native_hour(table,t,key)
                add("GOES-8",inst,key,a,b,val,n,
                    "uncorrected high-energy context" if inst=="HEPAD" else "nominal differential",
                    fold(bins,a,b))
                if key=="p3_flux_c":
                    add("GOES-8",inst,"p3_long_label_check",8.7,14.5,val,n,
                        "alternate metadata bounds",fold(bins,8.7,14.5))
        for inst,platform,thresholds in (("EPS","GOES-8",(10,30,50,60,100)),
                                         ("SIS","ACE",(10,30))):
            for a in thresholds:
                key=f">{a} MeV"
                tab=archive[inst,key]
                eligible=t+HOUR<=SHOCK[platform]
                if inst=="EPS":
                    native=[tab.get(t+i*FIVE_MIN) for i in range(12)]
                    count=sum(v is not None for v in native)
                    val=math.fsum(native)/12 if count==12 else None
                else:
                    val=tab.get(t)
                    count=int(val is not None)
                add(platform,inst,key,a,None,val if eligible else None,count if eligible else 0,
                    "nominal integral threshold",fold(bins,a) if eligible else None)
        for key,a,b in ions:
            native=[ep[t].get(i,{}).get(key) for i in range(12)]
            count=sum(v is not None for v in native)
            val=math.fsum(native)/12 if count==12 else None
            add("ACE","EPAM",key,a,b,val,count,"ion context by time tags")
    return rows


def checked_archive(manifest, sha):
    # Check a supplied trust pin and every archive member before opening
    # any additional observations. Pass only manifest-listed paths onward.
    files = verify_manifest(manifest, sha)
    return {relative: manifest.parent / relative for relative in files}


def additional_observations(paths, model):
    table = read_goes(paths["raw/goes10-eps.csv"], EPS_BANDS, "GOES-10")
    # The original EPS model fold already covers these exact nominal
    # bands. The second spacecraft supplies geometric/response context
    # in native UTC and receives no fitted normalization or model residual.
    for hour in model:
        for key, lo, hi in EPS_BANDS:
            value, count = mean_of_native_hour(table, hour, key)
            yield observation_row(hour, "GOES-10", "EPS-10", key, lo, hi, value,
                                  count, "nominal differential; context",
                                  duration=3600 if value is not None else None)
    wind = [p for key, p in sorted(paths.items()) if key.startswith("raw/wi_sosp_3dp_")]
    sampex = [p for key, p in sorted(paths.items()) if key.startswith("raw/sampex_pet_")]
    yield from wind_3dp(wind, model, utc)
    yield from sampex_pet(sampex, paths["raw/sampex-polar-2000-07.asc"], model, utc)


def rise_diagnostic(rows,output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    # Integral thresholds share the same fast particles. Differences are
    # valid for identical HCI sampling and exact shared energy faces.
    metrics={}
    for e in (10,30,50,60,100):
        metrics[f">{e}"]=[r[f"j_gt_{e}"] for r in rows]
    for lo,hi in ONSET_BANDS:
        energy_range=[r[f"j_gt_{lo}"]-r[f"j_gt_{hi}"] for r in rows]
        if any(j<0 for j in energy_range):
            raise ValueError("integral thresholds are out of order")
        metrics[f"{lo}–{hi}"]=energy_range
    receipt={}
    dates=[CLOCK+timedelta(seconds=r["stop_s"]) for r in rows]
    for label,seq in metrics.items():
        peak=max(seq)
        receipt[label]={"peak_pfu":peak}
        for f in (.01,.1,.5):
            i=next(i for i,v in enumerate(seq) if v>=f*peak)
            receipt[label][f"{f:g}_peak_utc"]=utc_stamp(dates[i])
    fig,axes=plt.subplots(2,1,figsize=(9,6.3),sharex=True,constrained_layout=True)
    for ax,labels,title in zip(axes,((">10",">30",">60",">100"),
                                    tuple(f"{lo}–{hi}" for lo,hi in ONSET_BANDS)),
                               ("Overlapping integral channels","Disjoint energy bands")):
        for label in labels:
            peak=receipt[label]["peak_pfu"]
            line,=ax.plot(dates,[v/peak for v in metrics[label]],label=label+" MeV")
            crossing=utc(receipt[label]["0.1_peak_utc"])
            ax.plot(crossing,metrics[label][dates.index(crossing)]/peak,
                    "o",color=line.get_color(),ms=3)
        ax.axhline(.1,color=".55",linestyle=":",lw=.9)
        ax.set_xlim(utc("2000-07-14T12:00:00Z"),utc("2000-07-14T19:00:00Z"))
        ax.set(yscale="log",ylim=(.001,1.18),title=title,ylabel="Fraction of model peak")
        ax.grid(alpha=.18)
        ax.legend(ncol=4,fontsize=8,loc="lower right")
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M",tz=timezone.utc))
    axes[1].set_xlabel("14 July 2000 UTC · dots mark first samples at or above 10% of peak")
    fig.suptitle("Energy dependence of the modeled rise at 1 AU")
    for ext in ("pdf","png"):
        fig.savefig(output/f"energy-rise-times.{ext}",dpi=165)
    plt.close(fig)
    return receipt


def plots(model,rows,output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    obs_colors={"EPS":"#21609a","SIS":"#008171","HEPAD":"#82858e","EPAM":"#9a562c",
                "EPS-10":"#7a4faa","EPHIN":"#007f76","ERNE LED":"#c65b15","ERNE HED":"#b52e4a",
                "APE-B":"#596b26","3DP SST":"#237697","PET":"#8d3e73"}
    extra = (("EPS-10", "*", "GOES-10 EPS"), ("EPHIN", "^", "SOHO EPHIN"),
             ("ERNE LED", "v", "SOHO ERNE LED"), ("ERNE HED", "s", "SOHO ERNE HED"),
             ("3DP SST", "x", "Wind 3DP"), ("APE-B", "P", "Wind APE-B"),
             ("PET", "h", "SAMPEX PET polar cap"))
    markers = {"EPS":"o", "HEPAD":"s", "EPAM":"D", **{i:m for i,m,_ in extra}}
    available = {r["instrument"] for r in rows if r["observed"] is not None}
    extra = tuple(item for item in extra if item[0] in available)
    def proxies(include):
        return [Line2D([],[],color=obs_colors[i],ls="none",marker=m,label=name)
                for i,m,name in include]
    for kind in ("differential","integral"):
        expanded = kind == "differential" and bool(extra)
        fig,axes=plt.subplots(2,2,figsize=(12.4,8.6) if expanded else (11.4,8.1),sharex=True,sharey=True)
        fig.subplots_adjust(left=.11,right=.975,bottom=.13,top=.78 if expanded else .83,wspace=.10,hspace=.24)
        title = "Integral proton intensity versus energy threshold"
        if kind == "differential":
            title = "Proton spectra across near-Earth spacecraft" if expanded else "Differential proton spectra and ACE ion context"
        fig.suptitle(title,fontsize=17,y=.972)
        subtitle = ("Bastille Day · nominal 1 AU model hour means and archive samples in the same UTC hour"
                    if expanded else "Bastille Day · 60-minute UTC means · conditional 1 AU replay")
        fig.text(.51,.922,subtitle,ha="center")
        for t,ax in zip(PANEL_TIMES,axes.flat):
            selected=[r for r in rows if r["start_utc"]==utc_stamp(t)]
            if kind=="differential":
                bins=model[t]
                curve=[(math.sqrt(a*b),j) for a,b,j in bins if .037<=math.sqrt(a*b)<=720 and j>0]
                if curve:
                    a,b=zip(*curve)
                    ax.plot(a,b,color="#202735",lw=1.2)
                for r in selected:
                    center=r.get("archive_center_MeV")
                    if (r["upper_MeV"] is None and center is None) or r["scope"]=="alternate metadata bounds":
                        continue
                    a,b=r["lower_MeV"],r["upper_MeV"]
                    c=center if center is not None else math.sqrt(a*b)
                    xerr=[[c-a],[b-c]] if center is None else None
                    inst=r["instrument"]
                    for key in ("observed","model"):
                        v=r[key]
                        if v is None or v<=0:
                            continue
                        marker=markers[inst]
                        shade=obs_colors[inst] if key=="observed" else "#202735"
                        # Hollow colored markers denote exposure averages with
                        # fewer than 59 observed minutes. They remain usable
                        # as context without imputing unobserved flux.
                        seconds=r.get("observed_seconds")
                        partial=seconds is not None and seconds<3540
                        ax.errorbar(c,v,xerr=xerr,fmt=marker if key=="observed" else "o",
                                    ms=4,mfc=shade if key=="observed" and not partial else "white",
                                    color=shade,ecolor=shade,lw=.75,alpha=.85)
                ax.set(xlim=(.04,740),ylim=(1e-10,4e6),xscale="log",yscale="log")
                if max((j for _,j in curve),default=0.)<1e-10:
                    ax.text(.97,.08,"Model below plotted range",ha="right",transform=ax.transAxes)
            else:
                a=(10,30,50,60,100)
                ax.plot(a,[fold(model[t],e) for e in a],"-o",color="#202735",ms=3)
                for inst,m in (("EPS","o"),("SIS","D")):
                    points=[(r["lower_MeV"],r["observed"]) for r in selected
                            if r["instrument"]==inst and r["upper_MeV"] is None and r["observed"]]
                    if points:
                        a,b=zip(*points)
                        ax.plot(a,b,marker=m,ls="none",color=obs_colors[inst],ms=5,mfc="none" if inst=="SIS" else obs_colors[inst])
                    if inst=="SIS" and not points:
                        ax.text(.97,.08,"ACE/SIS gap",va="bottom",ha="right",transform=ax.transAxes,color="#008171")
                ax.set(xlim=(8,125),ylim=(1e-10,5e4),xscale="log",yscale="log")
                if fold(model[t],10)<1e-10:
                    ax.text(.97,.08,"Model below plotted range",ha="right",transform=ax.transAxes)
            ax.set_title(t.strftime("%d Jul %H:%M")+"–"+(t+HOUR).strftime("%H:%M"),loc="left",fontsize=11)
            ax.grid(alpha=.22)
        picks=(("EPS","o","GOES-8 EPS"),("HEPAD","s","GOES-8 HEPAD context"),
               ("EPAM","D","ACE/EPAM ions")) if kind=="differential" else (
                   ("EPS","o","GOES-8 EPS"),("SIS","D","ACE/SIS"))
        handles=[Line2D([],[],color="#202735",label="Pilot model"),*proxies(picks)]
        if kind=="differential":
            handles.extend(proxies(extra))
            handles.append(Line2D([],[],color="#202735",marker="o",mfc="white",ls="none",label="Model band mean"))
        fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.51,.899),
                   ncol=5 if expanded else len(handles),frameon=False,fontsize=9)
        fig.text(.51,.073,"Energy (MeV)" if kind=="differential" else "Threshold energy (MeV)",ha="center")
        fig.text(.026,.48,"Differential intensity (pfu/MeV)" if kind=="differential" else "Integral intensity (pfu)",
                 rotation=90,va="center")
        note=("Horizontal bars show channel bounds" if kind=="differential" else
              "Native missing hours are preserved")
        if expanded:
            note = "Bars show nominal channel bounds · Hollow colored markers have <59 min exposure · Wind 3DP uses native centers"
        fig.text(.51,.033,note+" · trial yield · exploratory comparison · no P3 score",
                 ha="center",fontsize=9,color="#4b505a")
        for ext in ("png","pdf"):
            fig.savefig(output/f"bastille-{kind}-hours.{ext}",dpi=165)
        plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay",type=Path)
    parser.add_argument("nominal",type=Path,help="frozen matrix directory holding results.json")
    parser.add_argument("--archive",type=Path,default=ARCHIVE)
    parser.add_argument("--output", type=Path, help="write figures and receipts outside the frozen replay")
    parser.add_argument("--particle-supplement", nargs=2, metavar=("MANIFEST", "SHA256"),
                        help="pinned SOHO/Wind archive supplement for the observational overlay")
    parser.add_argument("--additional-supplement", nargs=2, metavar=("MANIFEST", "SHA256"),
                        help="pinned GOES-10, Wind 3DP and SAMPEX PET archive supplement")
    a=parser.parse_args()
    design=json.loads((a.nominal/"results.json").read_text())
    match=design["cases"]["nominal-1-outflow-r2"]["history_sha256"]
    if digest(a.replay/"history.csv")!=match:
        raise ValueError("nominal replay history differs from the approved pilot")
    model=model_hours(a.replay/"hourly.csv")
    history=load_history(a.replay/"history.csv",END_S)
    from run_tube_pilot import average
    # Independent threshold time integrals use endpoint intensities from
    # the original driver. Check every hour before overlaying observations.
    error=0.
    for t,bins in model.items():
        start=(t-CLOCK).total_seconds()
        for e in (10,30,50,60,100):
            want=average(history,f"j_gt_{e}",start,start+3600)
            got=fold(bins,e)
            error=max(error,abs(got-want)/max(want,got,1e-300))
    if error>1e-12:
        raise ValueError(f"hourly energy/time folding differs from history by {error}")
    # Independently integrate a constant differential spectrum across
    # partial cells, including one integral extending to the model end.
    check=((1.,2.,4.),(2.,5.,4.))
    if fold(check,1.25,3.5)!=4 or fold(check,1.25)!=15:
        raise ValueError("incorrect nominal band operator")
    prep=prepare(a.archive)
    rows=join(model,a.archive,prep)
    supplemental = {}
    for option, reader in ((a.particle_supplement, lambda paths: soho_and_ape(paths, model, utc)),
                           (a.additional_supplement, lambda paths: additional_observations(paths, model))):
        if option:
            manifest, sha = Path(option[0]), option[1]
            paths = checked_archive(manifest, sha)
            rows.extend(reader(paths))
            supplemental[str(manifest)] = {"sha256": sha, "files_verified": len(paths)}
    output = a.output or a.replay
    output.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(field for row in rows for field in row))
    with (output/"comparison.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    plots(model,rows,output)
    receipt=dict(scope="exploratory comparison of frozen nominal isotropic 1 AU model; no response fold or refit",
                 observational_status="SKIP",hours=len(model),verified_archive_files=prep["manifest_files_verified"],
                 model_sha256={p:digest(a.replay/p) for p in ("history.csv","hourly.csv","parameters.txt")},
                 design_sha256=design["design_sha256"],max_hour_threshold_relative_difference=error,
                 first_passage_interpretation="fractions of each modeled curve's maximum, not observed onsets",
                 onsets=rise_diagnostic(history,output))
    if supplemental:
        receipt["supplemental_manifests"] = supplemental
    (output/"comparison.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(f"{len(model)} complete model hours; {len(rows)} channel-hours; max consistency residual {error:.3g}")


if __name__=="__main__":
    main()
