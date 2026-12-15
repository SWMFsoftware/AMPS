"""Plot the four-rank conditional geometry, with no particle data import."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", type=Path, help="completed check_line_geometry output")
    parser.add_argument("prefix", type=Path, help="output stem for PNG and PDF")
    args = parser.parse_args()
    # The diagnostic shows rates per Wb because a prescribed tube flux
    # changes extensive numbers and areas by the same factor.
    # Use the same immutable proposal revision as the front sizing receipt.
    plan = Path(__file__).with_name("pilot_design_v1_review3.json")
    efficiency = json.loads(plan.read_text())["nominal_shared_with_P3"]["trial_seed_fraction"]
    with (args.geometry/"line-4.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [float(row["elapsed_s"]) for row in rows] != [*range(0,100272,60),100272]:
        raise ValueError("the four-rank geometry receipt does not span the full trial")

    def column(key):
        return np.array([float(row[key]) for row in rows])

    hours = column("elapsed_s")/3600
    au = 149597870700.
    color = "#087f8c"
    second = "#8b3d22"
    fig, ((a,b),(c,d)) = plt.subplots(2,2,figsize=(11,7),sharex=True)
    fig.subplots_adjust(left=.11,right=.96,bottom=.15,top=.83,hspace=.4,wspace=.32)
    fig.text(.11,.935,"Bastille Day moving-shock geometry",fontsize=19,weight="bold")
    fig.text(.11,.89,"Conditional equatorial tube · Four MPI ranks · Epoch 14 July 2000 10:45:48 UTC",
             fontsize=10)

    a.plot(hours,column("inner_radius_m")/au,label="Inner vertex",color=color)
    a.plot(hours,column("outer_radius_m")/au,label="Outer vertex",color=second)
    a.axhline(1,color="#333333",ls=":",label="Virtual observer")
    a.set(title="Advected line coverage",ylabel="Radius (AU)")
    a.legend(frameon=False,fontsize=8,loc="center right",bbox_to_anchor=(1,.65))
    b.plot(hours,(column("observer_arclength_m")-column("shock_arclength_m"))/au,color=color)
    b.set(title="Along the tube to the observer",ylabel="Separation (AU)")
    # The code represents physical subfast states with zero compression
    # and zero sweep. Plot compression only where a jump exists.
    compression = column("compression")
    c.plot(hours,np.where(compression>1,compression,np.nan),color=color)
    c.set(title="Regular fast-shock compression",ylabel="Density ratio")
    d.plot(hours,efficiency*column("swept_protons_per_s_per_Wb")/1e15,color=color)
    d.set(title="Trial seed supply from swept protons",ylabel="Rate ($10^{15}$ protons s$^{-1}$ Wb$^{-1}$)")
    for ax in (a,b,c,d):
        ax.grid(alpha=.2)
    for ax in (c,d):
        ax.set_xlabel("Elapsed model time (hours)")
    fig.text(.11,.045,"Seed supply uses the proposed trial efficiency of $10^{-6}$. "
             "Particle acceleration and the intensity at the observer require the transport solve.",
             fontsize=9)
    args.prefix.parent.mkdir(parents=True,exist_ok=True)
    for suffix in (".pdf",".png"):
        fig.savefig(args.prefix.with_suffix(suffix),dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
