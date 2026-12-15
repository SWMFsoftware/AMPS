"""Plot the model-only tube history and the independently admitted timing comparison."""

import argparse
from collections import defaultdict
import csv
from datetime import timedelta
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from run_tube_pilot import CLOCK, CUTS, digest, load_history, utc


def limit_to_decades(axis, peak, decades):
    """Keep the comparison visible when parabolic diffusion has tiny tails.

    This limits the displayed range only. All native values stay in CSV.
    """
    if peak>0:
        axis.set_ylim(peak/10**decades,peak*2)


def render(model, spectra, data, hours, dest):
    days = [CLOCK+timedelta(seconds=r["stop_s"]) for r in model]
    fig, axes = plt.subplots(3,1,figsize=(11,8),sharex=True,constrained_layout=True)
    fig.suptitle("Bastille Day | conditional moving-shock grid pilot",fontsize=16)
    axes[0].plot(days,[r["compression"] for r in model],color="#234c71",label="Compression")
    other=axes[0].twinx()
    other.plot(days,[r["seed_per_s_per_Wb"]/1e15 for r in model],color="#ad5832",label="Seed supply")
    axes[0].set_ylabel("Density ratio")
    other.set_ylabel(r"Seeds ($10^{15}$ s$^{-1}$ Wb$^{-1}$)",color="#ad5832")
    colors=("#234c71","#1a7e68","#ad5832")
    first="first_shock_upward_100" in model[0]
    field="first_shock_upward" if first else "gross_upward"
    peak_crossing=peak_intensity=0.
    for color,e in zip(colors,(10,30,100)):
        crossing=[r[f"{field}_{e}"]/(r["stop_s"]-r["start_s"]) for r in model]
        peak_crossing=max(peak_crossing,max(crossing))
        peak_intensity=max(peak_intensity,max(r[f"j_gt_{e}"] for r in model))
        axes[1].plot(days,crossing,color=color,label=f"{e} MeV")
        axes[2].plot(days,[r[f"j_gt_{e}"] or float("nan") for r in model],color=color)
    axes[1].set(ylabel=r"Shock crossings (s$^{-1}$ Wb$^{-1}$)",yscale="log",
                title=("First acceleration across each threshold" if first else
                       "Gross upward shock crossings, including recrossings"))
    axes[1].legend(loc="upper right",ncol=3)
    axes[2].set(ylabel="Integral intensity (pfu)",yscale="log",
                title="Model only at the equatorial 1 AU radius",
                xlabel="UTC in July 2000 · display limited to the upper 9 decades")
    limit_to_decades(axes[1],peak_crossing,9)
    limit_to_decades(axes[2],peak_intensity,9)
    for ax in axes:
        for a,b in CUTS:
            ax.axvspan(utc(a),utc(b),color="#efdbad",alpha=.48,linewidth=0)
        ax.grid(alpha=.22)
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %H:%M"))
    fig.savefig(dest/"model-history.png",dpi=170)
    fig.savefig(dest/"model-history.pdf")
    plt.close(fig)

    # Exposures from spacecraft response cannot be inferred from a
    # line grid. Show the model's hourly-edge snapshots in plasma-frame
    # energy, distinct from hourly means and any instrument observation.
    curves=defaultdict(list)
    with spectra.open(newline="") as source:
        for row in csv.DictReader(source):
            curves[float(row["stop_s"])].append(
                (float(row["T_center_MeV"]),float(row["j_per_cm2_s_sr_MeV"])))
    fig,ax=plt.subplots(figsize=(9.3,5.4),constrained_layout=True)
    display_peak=0.
    for t in sorted(curves)[::3]:
        selected=[(e,j) for e,j in curves[t] if 0.10<=e<=3000 and j>0]
        if selected:
            a,b=zip(*selected)
            display_peak=max(display_peak,max(b))
            ax.plot(a,b,label=(CLOCK+timedelta(seconds=t)).strftime("%d Jul %H:%M"))
    ax.set(title="Model-only proton spectra at 1 AU, sampled every three hours",
           xlabel="Plasma-frame proton kinetic energy (MeV)",
           ylabel=r"Differential intensity (pfu MeV$^{-1}$)",xscale="log",yscale="log")
    ax.legend(ncol=3,fontsize=8)
    limit_to_decades(ax,display_peak,12)
    ax.grid(alpha=.2)
    fig.savefig(dest/"model-spectra.png",dpi=170)
    fig.savefig(dest/"model-spectra.pdf")
    plt.close(fig)

    timing=data["L1_timing"]
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.4),constrained_layout=True)
    ax=axs[0]
    lo,hi=timing["SOHO_minus_ACE_lag_bounds_s"]
    ax.axvspan(lo,hi,color="#c5dfcb",alpha=.8,label="Observed ramp bracket")
    for row,(name,value) in enumerate(timing["planes"].items()):
        lag=value["lag_s"]
        ax.plot(lag,row,"o",color="#234c71")
        ax.annotate(f"{lag:.1f} s",(lag,row),xytext=(0,8),textcoords="offset points",ha="center")
    ax.set_yticks(range(len(timing["planes"])))
    ax.set_yticklabels([name.replace("_","/") for name in timing["planes"]])
    ax.set_xlim(-72,275)
    ax.set(xlabel="SOHO minus ACE passage (s)",title="Plane timing against the archive")
    ax.set_ylim(-.45,len(timing["planes"])-.4)
    ax.legend(loc="lower right",fontsize=8)
    ax.grid(axis="x",alpha=.2)
    ax=axs[1]
    for i,channel in enumerate((">10 MeV",">30 MeV",">50 MeV",">60 MeV",">100 MeV")):
        value=hours[channel]["log_change"]
        if value is not None:
            ax.barh(i,value,color="#ad5832" if value<0 else "#1a7e68")
            ax.text(value/2,i,f"{value:+.2f}",va="center",ha="center",color="white")
    ax.set_yticks(range(5))
    ax.set_yticklabels([">10",">30",">50",">60",">100"])
    ax.set(xlabel="Observed ln(late / early mean intensity)",ylabel="GOES-8 EPS threshold (MeV)",
           title="Archived proton changes in the two fixed hours")
    ax.axvline(0,color="black",lw=.8)
    fig.suptitle("Bastille Day data checks | Early 14 Jul 16 UTC · Late 15 Jul 13 UTC")
    fig.savefig(dest/"observational-evidence.png",dpi=170)
    fig.savefig(dest/"observational-evidence.pdf")
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign",type=Path)
    args=parser.parse_args()
    dest=args.campaign
    receipt=json.loads((dest/"results.json").read_text())
    name=("nominal-1-outflow-r2" if "nominal-1-outflow-r2" in receipt["cases"]
          else "nominal-1-outflow-r1")
    run=receipt["cases"][name]
    root=dest/name
    model,spectra=root/"history.csv",root/"spectra.csv"
    if (digest(model)!=run["history_sha256"] or digest(spectra)!=run["spectra_sha256"]):
        raise ValueError("plots require the retained nominal outputs")
    render(load_history(model,100272),spectra,json.loads((dest/"data-preparation.json").read_text()),
           json.loads((dest/"observed-goes-hours.json").read_text()),dest)


if __name__=="__main__":
    main()
