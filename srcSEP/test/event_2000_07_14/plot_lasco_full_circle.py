"""Render the C3 radius strips and native detector overlays from a frozen receipt."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from lasco_continuation import CATALOG, catalog_times, detector_coordinates, read_image
from lasco_rim_screen import project_cap
from prepare_coronal_inputs import verify_asset
from prepare_event import digest


def strips(product, rows, output):
    radius, angles = product["radius_Rsun"], product["pa_deg"]
    traces = product["running_delta_msb"]*1.e10
    selected = np.arange(0,len(angles),3)
    scale = np.nanquantile(np.abs(traces[:,selected,:]), .985)
    cmap = plt.cm.RdBu_r.copy() if hasattr(plt.cm.RdBu_r,"copy") else plt.get_cmap("RdBu_r")
    cmap.set_bad("0.82")
    fig, axes = plt.subplots(3,4,figsize=(14,8.8),sharex=True,sharey=True)
    for i,ax in zip(selected,axes.flat):
        # An exposure is one column, with no interpolation across time.
        im = ax.imshow(traces[:,i,:].T,origin="lower",aspect="auto",
                       extent=(-.5,len(rows)-.5,radius[0],radius[-1]),
                       vmin=-scale,vmax=scale,cmap=cmap,interpolation="nearest")
        ax.set_title(f"PA {angles[i]:.0f}°",fontsize=10)
        ax.set_xticks(np.arange(1,len(rows),2))
        ax.set_xticklabels([rows[j]["reception_utc"][11:16] for j in range(1,len(rows),2)],
                           fontsize=9,rotation=35,ha="right")
    fig.text(.018,.52,"Detector radius (apparent solar radii)",rotation=90,va="center")
    fig.text(.52,.067,"SOHO reception UTC on July 14, 2000",ha="center")
    fig.text(.52,.03,"Each column is one exposure. Grey marks missing or masked support.",
             fontsize=9,ha="center")
    fig.suptitle("LASCO C3 running differences around the annulus",y=.98,fontsize=14)
    fig.subplots_adjust(left=.07,right=.87,top=.92,bottom=.14,hspace=.28,wspace=.14)
    bar = fig.add_axes([.893,.22,.014,.60])
    fig.colorbar(im,cax=bar,label="Brightness difference (10⁻¹⁰ mean solar brightness)")
    fig.savefig(output,dpi=145)
    plt.close(fig)


def overlays(packet, product, receipt, fits, output):
    case = next(case for case in fits["fits"] if case["case"] == "catalog-t35-w45")
    catalog = catalog_times(packet/CATALOG)
    epochs = receipt["epochs"]
    radius,angles = product["radius_Rsun"], product["pa_deg"]
    fig, axes = plt.subplots(3,4,figsize=(14,10.4),sharex=True,sharey=True)
    for i,(row,ax) in enumerate(zip(epochs,axes.flat)):
        name = row["product"]
        verify_asset(packet/name,receipt["files"][name])
        h,image = read_image(packet/name,catalog[name])
        # Draw original calibrated native pixels. Log colour emphasizes
        # different radii and no observation is modified for feature fitting.
        log_img = np.log10(image)
        limits = np.nanquantile(log_img,[.025,.975])
        ax.imshow(log_img,origin="lower",vmin=limits[0],vmax=limits[1],
                  cmap="gray",interpolation="nearest")
        r,valid = radius,product["stencil_valid"][i]
        for j,pa in enumerate(angles):
            # Pick markers are the actual dual-window candidates. Use only
            # radius locations appearing in both windows within four cells.
            a,b = [z["candidates_Rsun"][j] for z in row["by_window"]]
            common = [x for x in a if any(abs(x-y) <= 4*(r[1]-r[0]) for y in b)]
            if common:
                theta = np.deg2rad(pa)
                arcsec = float(h["RSUN"])*np.asarray(common)
                drow,dcol = detector_coordinates(h,-np.sin(theta)*arcsec,np.cos(theta)*arcsec)
                ax.plot(dcol,drow,".",color="#fdd672",ms=1.6,alpha=.72)
        if "geometries" in row:
            res = next(f for f in row["geometries"] if f["case"] == case["case"])
            # Use endpoint radii of every conditional interval for the
            # illustrated geometry, without picking a single moving front.
            apex = sorted({x for item in res["triplet_intervals"] for x in item["apex_Rsun"]})
            projected, _ = project_cap(apex,case["direction_hci"],case["width_deg"],
                                       angles,np.asarray(row["soho_hci_m"]),float(h["RSUN"]))
            for path in projected:
                inside = (path >= r[0]) & (path <= r[-1])
                index = np.rint((np.where(inside,path,r[0])-r[0])/(r[1]-r[0])).astype(int)
                path = np.where(inside & valid[np.arange(len(angles)),index],path,np.nan)
                # Do not draw a track across the physical detector mask.
                theta = np.deg2rad(np.r_[angles,360.])
                arcsec = float(h["RSUN"])*np.r_[path,path[0]]
                drow,dcol = detector_coordinates(h,-np.sin(theta)*arcsec,np.cos(theta)*arcsec)
                ax.plot(dcol,drow,color="#6ee3ff",lw=.40,alpha=.5)
        ax.set_title(row["reception_utc"][11:19])
        ax.set(xlim=(0,1024),ylim=(0,1024),xticks=[],yticks=[])
    for empty in axes.flat[len(epochs):]:
        empty.set_axis_off()
    fig.suptitle("Bastille Day LASCO C3 candidate rims on native Level 1 frames",y=.98,fontsize=15)
    fig.text(.5,.052,"Yellow marks are brightness edges supported by both stencil sizes. Cyan curves show all matching "
             "C35/45 cap interval endpoints.",ha="center",fontsize=9)
    fig.text(.5,.027,"Panel times are SOHO reception UTC on 14 July 2000. Candidate arcs do not identify a shock or contact.",
             ha="center",fontsize=9)
    fig.tight_layout(rect=(0,.074,1,.945))
    fig.savefig(output,dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet",type=Path,required=True)
    parser.add_argument("--fits",type=Path,required=True)
    parser.add_argument("reduction",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    receipt = json.loads((args.reduction/"full-circle.json").read_text())
    product_path = args.reduction/"full-circle-profiles.npz"
    if receipt["profile_sha256"] != digest(product_path) or receipt["fit_sha256"] != digest(args.fits):
        raise ValueError("figure inputs differ from reduction receipt")
    args.output.mkdir(parents=True,exist_ok=False)
    with np.load(product_path) as product:
        strips(product,receipt["epochs"],args.output/"rim-radius-time.png")
        overlays(args.packet,product,receipt,json.loads(args.fits.read_text()),
                 args.output/"rim-native-overlays.png")


if __name__ == "__main__":
    main()
