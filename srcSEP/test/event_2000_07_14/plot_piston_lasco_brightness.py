"""Plot the fixed-reference comparison on one shared physical brightness scale."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles",type=Path)
    parser.add_argument("figure",type=Path)
    parser.add_argument("--cells",type=int,default=1280)
    args=parser.parse_args()
    profiles=np.load(args.profiles)
    radius=profiles["radius_rsun"]
    angles=profiles["pa_deg"]
    observed=profiles["observed_fixed_msb"][-1]
    # Mask support and share observed limits between all three maps.
    # Quoted brightness residuals use the full signed samples, not the
    # clipped display range.
    limit=float(np.nanquantile(np.abs(observed),.98))
    fig,axes=plt.subplots(1,3,figsize=(12.9,4.1),sharex=True,sharey=True,constrained_layout=True)
    for ax, name, field in zip(axes,("LASCO C3","Lower contact","Upper contact"),(
            observed,profiles[f"lower-contact-n{args.cells}_carried_fixed_msb"][-1],
            profiles[f"upper-contact-n{args.cells}_carried_fixed_msb"][-1])):
        image=ax.pcolormesh(angles,radius,field.T,cmap="RdBu_r",shading="auto",
                            vmin=-limit,vmax=limit,rasterized=True)
        ax.set_title(name)
        ax.set_xlabel("Position angle [deg]")
        ax.set_xticks(np.arange(0,360,90))
    axes[0].set_ylabel("Apparent radius [solar radii]")
    fig.suptitle("Bastille Day at 12:46 UTC  |  Fixed-reference total-brightness excess")
    fig.colorbar(image,ax=axes,extend="both",label="Mean solar brightness")
    fig.savefig(args.figure,dpi=170)
