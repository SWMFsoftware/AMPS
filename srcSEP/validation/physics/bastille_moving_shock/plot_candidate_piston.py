"""Plot the two controlled C35/45 piston evolutions and their plateau readbacks."""

import argparse
import csv
from datetime import datetime, timedelta
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DESIGN = HERE / "candidate_piston_v1.json"


def plot(campaign, output):
    design=json.loads(DESIGN.read_text())
    origin=datetime.fromisoformat(design["clock_origin_utc"].replace("Z","+00:00"))
    end=design["time_s"][-1]
    rs=design["solar_radius_m"]
    resolution=max(design["numerics"]["cells"])
    cases=(("lower-contact","#166a96"),("upper-contact","#a33e2c"))
    figure, (geometry, compression, density)=plt.subplots(
        3, 1, figsize=(8.7,9.0), gridspec_kw={"height_ratios":[1.1,.8,1]})
    for name,color in cases:
        base=campaign / f"{name}-density1-n{resolution}"
        with (base/"timeline.csv").open() as stream:
            rows=list(csv.DictReader(stream))
        when=[origin+timedelta(seconds=float(r["epoch_s"])) for r in rows]
        computed=[float(r["detected_shock_m"])/rs if r["detected_shock_m"] else None for r in rows]
        geometry.plot(when,[float(r["contact_m"])/rs for r in rows],color=color,linestyle="--",
                      label=name.replace("-"," ")+" input")
        geometry.plot(when,computed,color=color,label=name.replace("-"," ")+" predicted shock")
        compression.plot(when,[float(r["compression"]) if r["compression"] else None for r in rows],
                         color=color,label=name.replace("-"," ")+" cell ratio")
        compression.plot(when,[float(r["ideal_gas_compression"]) if r["ideal_gas_compression"] else None
                               for r in rows],color=color,linestyle=":",alpha=.75)
        with (base/"profiles.csv").open() as stream:
            profiles=[r for r in csv.DictReader(stream) if float(r["epoch_s"])==end]
        density.plot([float(r["center_m"])/rs for r in profiles],
                     [float(r["electron_cm3"]) for r in profiles],color=color,
                     label=name.replace("-"," "))
        density.axvline(computed[-1],color=color,linewidth=.9,alpha=.65)
    for ax in (geometry,compression):
        for event in design["time_s"]:
            ax.axvline(origin+timedelta(seconds=event),color="0.65",linewidth=.65,alpha=.4)
        ax.xaxis.set_major_locator(mdates.MinuteLocator(byminute=(0,15,30,45)))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        ax.set_xlabel("Approximate solar UTC on 14 July 2000")
        ax.grid(alpha=.18)
    geometry.set_ylabel("Apex radius (solar radii)")
    geometry.legend(loc="upper left",ncol=2,fontsize=8)
    compression.axhline(4,color="0.35",linestyle="--",linewidth=.8,label="Ideal gas upper limit")
    compression.set_ylabel("Density ratio")
    compression.set_title("Cell averages (solid) and local ideal gas jump (dotted)",fontsize=10,loc="left")
    compression.legend(loc="lower right",fontsize=8)
    density.set(xlim=(23,40),xlabel="Piston model radius (solar radii)",ylabel=r"Electron density (cm$^{-3}$)",yscale="log")
    density.set_title("Evolved radial profile at the final exposure, with detected shocks marked",
                      fontsize=10,loc="left")
    density.grid(alpha=.18)
    density.legend(loc="upper right",fontsize=8)
    figure.suptitle("Two conditional interpretations of the C35/45 ejecta contact")
    figure.tight_layout(rect=(0,0,1,.965))
    figure.savefig(output,dpi=170)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    plot(args.campaign,args.output)
