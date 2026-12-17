"""Plot measured and predicted C3 brightness at the withheld exposure."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from prepare_event import digest


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reduction",type=Path)
    parser.add_argument("output",type=Path)
    a=parser.parse_args()
    receipt=json.loads((a.reduction/"thomson-receipt.json").read_text())
    profiles=a.reduction/"thomson-profiles.npz"
    if receipt["profiles_sha256"]!=digest(profiles):
        raise ValueError("profile bytes differ from the fit receipt")
    with np.load(profiles) as p:
        obs=p["observed_fixed_msb"][-1]
        outer=p["fast_broad_fixed_msb"][-1]
        filled=p["filled_anchor_inner_fixed_msb"][-1]
        values=[obs,outer,filled,obs-filled,p["observed_running_msb"][-1],
                p["filled_anchor_inner_running_msb"][-1]]
        extent=(-5.,355.,p["radius_Rsun"][0],p["radius_Rsun"][-1])
    scale=np.nanquantile(np.abs(obs),.98)*1.e10
    fig,ax=plt.subplots(2,3,sharex=True,sharey=True,figsize=(12.5,7.7))
    titles=("Fixed reference observed","One broad layer","Filled outer layer plus inner rim",
            "Fixed difference residual","Running difference observed","Running difference predicted")
    cmap=plt.get_cmap("RdBu_r")
    cmap.set_bad("0.84")
    for grid,title,axes in zip(values,titles,ax.flat):
        # The grid is a set of native-profile measurements. A masked
        # angle/radius location remains grey in every comparison.
        view=axes.imshow(grid.T*1.e10,extent=extent,origin="lower",aspect="auto",
                         cmap=cmap,vmin=-scale,vmax=scale,interpolation="nearest")
        axes.set_title(title,fontsize=10)
        axes.set_xticks(np.arange(0,360,60))
    fig.suptitle("LASCO C3 Thomson brightness at 12:46:27 UTC reception",fontsize=15,y=.98)
    fig.text(.49,.105,"Position angle east of solar north (degrees)",ha="center")
    fig.text(.025,.53,"Apparent solar radii",va="center",rotation=90)
    fig.text(.49,.055,"Aperture and brightness scale are common to all panels. The two predictions used no brightness fit "
             "from this exposure.",ha="center",fontsize=9)
    fig.subplots_adjust(bottom=.16,top=.90,left=.075,right=.89,wspace=.12,hspace=.20)
    bar=fig.add_axes([.91,.22,.013,.60])
    fig.colorbar(view,cax=bar,label="Brightness excess (10⁻¹⁰ mean solar brightness)",extend="both")
    fig.savefig(a.output,dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()
