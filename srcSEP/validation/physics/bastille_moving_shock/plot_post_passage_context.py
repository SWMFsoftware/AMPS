"""Summarize the extended Wind and ACE records for geometry and exposure admission."""

import argparse
import csv
from datetime import datetime, timedelta, timezone
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
from matplotlib.colors import LogNorm
import matplotlib.pyplot as plt
import numpy as np

from run_tube_pilot import digest

START = datetime(2000, 7, 15, 16, tzinfo=timezone.utc)
HOUR = timedelta(hours=1)
STOP = datetime(2000, 7, 17, 15, tzinfo=timezone.utc)
CLOUD_START = datetime(2000, 7, 15, 19, tzinfo=timezone.utc)
CLOUD_END = datetime(2000, 7, 16, 9, tzinfo=timezone.utc)
HOURS = [START+i*HOUR for i in range((STOP-START)//HOUR)]


def hapi(path, metadata, names):
    fields = {r["name"]:r for r in json.loads(metadata.read_text())["parameters"]}
    sizes = [math.prod(fields[name].get("size", [])) for name in names]
    fills = [float(fields[name]["fill"]) for name in names]
    output = []
    with path.open(newline="") as stream:
        for utc, *fields in csv.reader(stream):
            time = datetime.fromisoformat(utc.replace("Z","+00:00"))
            values = [float(value) for value in fields]
            if len(values) != sum(sizes):
                raise ValueError(f"HAPI parameter count changed in {path}")
            output.append((time, values))
    return [(t, [v if math.isfinite(v) and v!=f else math.nan
                 for v,f in zip(vals,[fill for fill,n in zip(fills,sizes) for _ in range(n)])])
            for t,vals in output]


def pitch_angles(paths):
    # Native samples are 272 eV in the solar wind frame, 20 bins of nine
    # degrees each. The product has no per-record direction-quality flags.
    # Preserve unsupported cells as missing in the quicklook, and publish
    # coverage without inferring an open path from pitch-angle asymmetry.
    for path in paths:
        with path.open() as stream:
            for line in stream:
                if line.startswith("#") or not line.strip():
                    continue
                year,doy,hour,minute,second,_,*values = line.split()
                if len(values)!=20:
                    raise ValueError(f"unexpected PAD columns in {path}")
                time = datetime(int(year),1,1,tzinfo=timezone.utc)+timedelta(
                    days=int(doy)-1,hours=int(hour),minutes=int(minute),seconds=int(second))
                yield time, [v if math.isfinite(v) and v>0 else math.nan for v in map(float,values)]


def hourly(rows, width):
    grouped = [[] for _ in HOURS]
    for stamp,values in rows:
        if START<=stamp<STOP:
            grouped[(stamp-START)//HOUR].append(values)
    medians, counts = [], []
    for bucket in grouped:
        array = np.array(bucket).reshape((-1,width))
        cols = [column[np.isfinite(column)] for column in array.T]
        medians.append([np.median(col) if len(col) else math.nan for col in cols])
        counts.append([len(col) for col in cols])
    return np.array(medians), np.array(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    args = parser.parse_args()
    folder = args.folder
    field, ions = [folder/name for name in ("wind-mfi.csv","wind-3dp-ion.csv")]
    field_meta, ion_meta = [folder/name for name in ("WI_H0_MFI@1.json","WI_PM_3DP.json")]
    pad = sorted(folder.glob("ace_swepam_pa272ev_2000-*_v1.dat"))
    if len(pad)!=3:
        raise ValueError("three ACE daily pitch-angle files are required")
    b, b_counts = hourly(hapi(field,field_meta,("B3GSE",)),3)
    ions_native = hapi(ions,ion_meta,("P_DENS","P_VELS","P_TEMP","A_DENS"))
    speed, speed_counts = hourly(((t,[math.hypot(*p[1:4]),p[0]]) for t,p in ions_native),2)
    pitch, pitch_counts = hourly(pitch_angles(pad),20)
    fig, (mag, flow, angles) = plt.subplots(3,1,figsize=(11,7),sharex=True,constrained_layout=True)
    for i, component in enumerate("xyz"):
        mag.plot([h+HOUR/2 for h in HOURS], b[:,i],label=f"B{component} GSE")
    mag.legend(ncol=3)
    mag.set(ylabel="Wind MFI [nT]")
    flow.plot([h+HOUR/2 for h in HOURS],speed[:,0], color="#365d76",marker=".",ms=3)
    flow.set(ylabel="Wind 3DP |V| [km/s]")
    valid = pitch[np.isfinite(pitch)]
    mesh = angles.pcolormesh(mdates.date2num(HOURS+[STOP]),np.arange(0,181,9),pitch.T,
                             cmap="viridis",norm=LogNorm(np.percentile(valid,2),np.percentile(valid,98)))
    angles.set(ylabel="ACE pitch angle [°]", xlabel="UTC in July 2000")
    angles.set_yticks([0,45,90,135,180])
    fig.colorbar(mesh,ax=angles,label="272 eV phase density [s³ cm⁻⁶]")
    for ax in (mag,flow,angles):
        for limit in (CLOUD_START,CLOUD_END):
            ax.axvline(limit,color=".45",lw=1,ls=":")
    angles.xaxis.set_major_formatter(mdates.DateFormatter("%d %H:%M"))
    fig.suptitle("Downstream input quicklook · Wind and ACE hourly medians\n"
                 "Dotted lines mark nominal Wind cloud boundaries")
    fig.savefig(folder/"downstream-context.png",dpi=170)
    fig.savefig(folder/"downstream-context.pdf")
    sizes = [("wind_mfi",b_counts),("wind_3dp",speed_counts),("ace_272eV",pitch_counts)]
    record = dict(scope="provisional downstream context, connectivity unknown",
                  sha256={p.name:digest(p) for p in (field,ions,field_meta,ion_meta,*pad)},
                  hourly_finite_samples={str(t):{name:values[i].tolist() for name,values in sizes}
                                          for i,t in enumerate(HOURS)})
    (folder/"coverage.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
