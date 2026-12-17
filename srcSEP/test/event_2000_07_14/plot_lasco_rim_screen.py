"""Plot every conditional apex interval in the LASCO rim screen receipt."""

import argparse
from datetime import datetime
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import dates
from matplotlib import pyplot as plt


def plot(receipt, output):
    epochs = receipt["epochs"]
    cases = epochs[1]["conditional_fits"]
    names = [item["case"] for item in cases]
    times = [datetime.fromisoformat(row["reception_utc"]) for row in epochs]
    fig, axes = plt.subplots(2,4,figsize=(13.5,6.7),sharex=True,sharey=True)
    # Vertical marks show observed-epoch candidate ranges. No curve links
    # ambiguous optics between frames. Crosses near the top distinguish absent
    # angular support from a plotted frame whose radii do not join outward.
    for i,(ax,case) in enumerate(zip(axes.flat,names)):
        anchor = epochs[0]["frozen_anchor_check"][i]["same_triplet_screen"]
        first_r = cases[i]["last_fit_apex_Rsun"]
        ax.plot(times[0],first_r, marker="D", color="#343434", ms=5,
                markerfacecolor="#343434" if anchor else "white", zorder=4)
        order_count = receipt["contiguous_order_check"][i]["ordered_frames"]
        for index,(time,row) in enumerate(zip(times[1:],epochs[1:]),1):
            possible = row["conditional_fits"][i]["candidate_intervals"]
            color = "#227583" if index <= order_count else "#AB6741"
            for item in possible:
                a,b = item["apex_Rsun"]
                ax.plot([time,time],[a,b], color=color, linewidth=2.)
                # Grid intervals containing only one sampled radius are
                # visually distinct from a frame with no admissible radius.
                ax.plot(time,(a+b)/2., marker="_", color=color, ms=4)
            if not possible:
                ax.plot(time,51.,marker="x",color="#a32744",ms=5)
        ax.set_title(case)
        ax.set_ylim(13,52.5)
        ax.set_xticks(times[::2])
        ax.xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
        ax.grid(axis="y",alpha=.22)
    fig.text(.027,.54,"Deprojected cap apex distance (solar radii)",rotation=90,va="center")
    fig.text(.5,.104,"SOHO reception UTC on 14 July 2000",ha="center")
    fig.suptitle("Bastille Day LASCO C3 continuation candidates",fontsize=15,y=.98)
    fig.text(.5,.059,
        "Diamonds show the original last fit. Filled diamonds also pass the new local shape check. "
        "Bars show all screened radius intervals.",ha="center",fontsize=9.)
    fig.text(.5,.032,
        "Teal epochs allow an outward ordered prefix. Brown epochs have candidates after that prefix ends. "
        "Red crosses mark absent shape coverage.",ha="center",fontsize=9.)
    fig.tight_layout(rect=(.06,.14,.995,.94),w_pad=1.)
    fig.savefig(output,dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    plot(json.loads(args.receipt.read_text()),args.output)


if __name__ == "__main__":
    main()
