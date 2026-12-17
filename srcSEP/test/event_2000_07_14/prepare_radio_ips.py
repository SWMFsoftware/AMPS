"""Prepare Wind radio and Nagoya IPS coverage for the Bastille Day event."""

import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from prepare_event import digest


HERE = Path(__file__).resolve().parent
PINS = HERE / "bastille_radio_ips_v1.json"
CLOCK = np.datetime64("2000-07-14T00:00:00", "ns")
END = np.datetime64("2000-07-16T00:00:00", "ns")
PLOT_STEP_S = 300
IPS_HEADER = "SOURCE   YRMNDY    UT DIST HLA  HLO GLA  GLO CARR    V  ER g-value"


def inspect_ips(path):
    """Read fixed-width native fields and retain the printed time precision.

    The original P-point geometry is in heliocentric and heliographic
    coordinates. Missing speed estimates do not censor a measured g value.
    """
    header, records = path.read_text().split(IPS_HEADER + "\n", 1)
    if "P-point" not in header or "An error of -999 means" not in header:
        raise ValueError("unrecognized Nagoya IPS coordinate or fill metadata")
    for line in records.splitlines():
        date = line[9:15]
        if date not in ("000714", "000715"):
            continue
        hour, distance = float(line[15:21]), float(line[21:26])
        hla, hlo, gla, glo, rotation, speed, error = (
            int(line[a:b]) for a, b in ((26,30), (30,35), (35,39), (39,44),
                                        (44,49), (49,54), (54,58)))
        utc = datetime.strptime(date, "%y%m%d") + timedelta(hours=hour)
        g = float(line[58:])
        if not (0 <= hour < 24 and 0 < distance <= 1.1 and 0 <= g < np.inf):
            raise ValueError("invalid event IPS time, impact parameter, or g value")
        yield {"source": line[:9].strip(), "date_yymmdd": date, "UT_decimal_hours": hour,
               "nominal_utc": utc.isoformat()+"Z", "impact_parameter_AU": distance,
               "HLA_deg": hla, "HLO_deg": hlo, "GLA_deg": gla, "GLO_deg": glo,
               "Carrington_rotation_at_P_point": rotation, "speed_km_s": None if speed == -999 else speed,
               "speed_error_native_km_s": None if error == -999 else error,
               "g_value": g, "source_row": line}


def attr_bound(cdf, name, value, units):
    """Enforce native variable validity, fill and expected units."""
    attrs = cdf.varattsget(name)
    as_read = value.dtype.type
    if attrs["UNITS"] != units:
        raise ValueError(f"unexpected units for {name}")
    valid = np.isfinite(value) & (value >= attrs["VALIDMIN"]) & (value <= attrs["VALIDMAX"])
    # TNR background has valid limits but no native FILLVAL.
    return valid & (value != as_read(attrs["FILLVAL"])) if "FILLVAL" in attrs else valid


def read_cdf(path, mode):
    """Read Level 2 radio observables in their own receive time and units."""
    import cdflib

    cdf = cdflib.CDF(path, validate=True)
    source = cdf.globalattsget()
    if ([name.lower() for name in source["Logical_source"]] != [f"wi_l2_wav_{mode.lower()}"] or
            source["Logical_file_id"] != [path.stem] or cdf.varinq("Epoch").Data_Type != 33):
        raise ValueError(f"unrecognized TT2000 product {path}")
    frequencies = cdf.varget("FREQUENCY")
    active = attr_bound(cdf, "FREQUENCY", frequencies, "Hz") & (frequencies > 0)
    # Validate against the pinned 2000 daily file and its records. The
    # generic RAD1/RAD2 Epoch VALIDMIN in these CDFs postdates the event.
    epoch = cdf.varget("Epoch")
    nominal = cdflib.cdfepoch.to_datetime(epoch)
    if not (np.all((CLOCK - np.timedelta64(300, "s") <= nominal) &
                   (nominal < END + np.timedelta64(300, "s"))) &
            np.all(np.diff(nominal).astype(np.int64) > 0)):
        raise ValueError(f"invalid UTC sweep epochs in {path}")
    if mode == "TNR":
        name, background_name = "PSD_V2", "BACKGROUND"
        record_mode = cdf.varget("MODE")
        metadata = {"receiver_modes": dict(Counter(map(int, record_mode))),
                    "antenna_A_codes": dict(Counter(map(int, cdf.varget("ANT_A")))),
                    "antenna_B_codes": dict(Counter(map(int, cdf.varget("ANT_B"))))}
        # This CDF has one UTC receive stamp per spectrum. Preserve mode
        # records. No antenna/raw channel pointing is inferred.
        offsets = np.zeros((len(epoch), len(frequencies)))
        quality = np.broadcast_to(np.isin(record_mode, (0,1,2,3,4))[:,None], offsets.shape)
        sequence = np.broadcast_to(np.arange(len(epoch))[:,None], offsets.shape)
    else:
        name, background_name = "PSD_V2_S", "BACKGROUND_S"
        raw_offsets = cdf.varget("TIMING_S")
        record_mode = cdf.varget("RECEIVER_MODE")
        config = cdf.varget("SENSOR_CONFIG")
        flags = cdf.varget("QUALITY_FLAG")
        sequence = cdf.varget("NUM")
        # Offsets and NUM belong to the S antenna PSD. Obtain individual
        # channel receive times first, then use NUM and a narrow time
        # tolerance to identify repeat appearances of a freeze sample.
        quality = (attr_bound(cdf, "TIMING_S", raw_offsets, "s") &
                   np.isin(record_mode, (1,2,3)) & np.isin(config, (1,2)) &
                   np.isin(flags, (3,4))[:,None] &
                   (sequence != cdf.varattsget("NUM")["FILLVAL"]))
        offsets = np.where(quality, raw_offsets, 0)
        metadata = {"quality_flag_rows": dict(Counter(map(int, flags))),
                    "receiver_modes_before_dedup": dict(Counter(map(int, record_mode[quality]))),
                    "sensor_config_before_dedup": dict(Counter(map(int, config[quality])))}
    psd = cdf.varget(name)
    bg = cdf.varget(background_name)
    active &= attr_bound(cdf, background_name, bg, "V^2/Hz") & (bg > 0)
    good = quality & attr_bound(cdf, name, psd, "V^2/Hz") & (psd > 0) & active[None,:]
    # Work in seconds relative to one UTC origin. All requested epochs
    # are outside UTC leap seconds. No conversion to an emitting time.
    time = ((nominal-CLOCK).astype(np.int64)[:,None] +
            np.rint(offsets.astype(np.float64)*1e9).astype(np.int64))
    metadata.update(file=path.name, row_count=len(epoch),
                    native_epoch_type="TT2000", native_spectral_units="V^2/Hz",
                    quantity=cdf.varattsget(name)["CATDESC"], variable=name,
                    active_channels=int(np.count_nonzero(np.any(good,axis=0))),
                    valid_points_before_dedup=int(np.count_nonzero(good)))
    axis = frequencies[active].astype(float)
    if np.any(np.diff(axis) <= 0):
        raise ValueError(f"nonmonotone active frequency axis in {path}")
    return axis, time[:,active], sequence[:,active], psd[:,active], bg[active], good[:,active], metadata


def unique_samples(time, sequence, value):
    """Collapse only repeated parent observation IDs at the same epoch.

    Float32 offsets cause microsecond discrepancies in nominally repeated
    RAD1 freeze samples. Sort by observation time and use a 1 ms tolerance
    within one frequency/file. A reused ID at a different time stays distinct.
    """
    order = np.argsort(time, kind="stable")
    t, n, v = time[order], sequence[order], value[order]
    repeats = (np.diff(t) <= 1_000_000) & (n[:-1] == n[1:])
    if np.any(repeats & (v[:-1] != v[1:])):
        raise ValueError("repeated radio parent sample has inconsistent PSD")
    keep = np.r_[True, ~repeats] if len(t) else np.zeros(0, dtype=bool)
    return t[keep], v[keep]


def summarize_receiver(raw, files, mode):
    """Produce per-frequency display medians and counts on 5 min UTC bins.

    Do not fill data gaps or average across frequencies. Each day's PSD
    is normalized by that file's receiver background for display only.
    """
    sources = [read_cdf(raw/item["file"], mode) for item in files]
    axis = np.unique(np.concatenate([item[0] for item in sources]))
    count = np.zeros((len(axis),576), dtype=np.int32)
    display = np.full(count.shape, np.nan)
    all_totals = {}
    for freqs, time, seq, psd, bg, good, receipt in sources:
        totals, first, last, spacings, all_samples = [], [], [], [], []
        for fi, freq in enumerate(freqs):
            eligible = good[:,fi]
            t, x = unique_samples(time[eligible,fi], seq[eligible,fi], psd[eligible,fi])
            valid = (0 <= t) & (t < 172800_000_000_000)
            t, x = t[valid], x[valid]
            if not len(t):
                continue
            all_samples.append((t, int(freq)))
            f = np.searchsorted(axis,freq)
            groups = t // (PLOT_STEP_S*1_000_000_000)
            # A group may receive independent samples from both daily
            # files because receiver sweeps can cross midnight. Merge the
            # values before the median instead of overwriting a minute bin.
            for block in np.split(np.arange(len(t)), np.flatnonzero(np.diff(groups))+1):
                key = (f, groups[block[0]])
                totals.append((key,10*np.log10(x[block].astype(float)/bg[fi])))
            first.append(int(t[0]))
            last.append(int(t[-1]))
            if len(t)>1:
                spacings.append(np.diff(t)/1e9)
        stats = np.concatenate(spacings) if spacings else np.zeros(0)
        receipt.update(unique_points=sum(len(t) for t,_ in all_samples),
                       first_sample_utc=str(CLOCK+np.timedelta64(min(first),"ns"))+"Z",
                       last_sample_utc=str(CLOCK+np.timedelta64(max(last),"ns"))+"Z",
                       sample_spacing_per_frequency_s_10_50_90_max=(
                           np.quantile(stats,(.1,.5,.9,1)).tolist() if len(stats) else []))
        for key, values in totals:
            all_totals.setdefault(key, []).append(values)
    for (f, k), table in all_totals.items():
        values = np.concatenate(table)
        display[f,k] = np.median(values)
        count[f,k] = len(values)
    return axis, display, count, [item[-1] for item in sources]


def plot_radio(out, panels):
    """Use a common display scale for receiver-relative contrast."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(3,1,figsize=(11.5,8.5),sharex=True,constrained_layout=True)
    centers = (np.arange(576)+.5)*PLOT_STEP_S/3600
    for ax, (mode, (freq, values, _, _)) in zip(axes, panels.items()):
        # Plot only observed channel centers. Missing combinations are
        # visibly blank, and spacing is not painted as observed bandwidth.
        f, t = np.nonzero(np.isfinite(values))
        image = ax.scatter(centers[t],freq[f]/1000,c=values[f,t],marker="s",s=2,
                           vmin=0,vmax=30,cmap="magma",linewidths=0,rasterized=True)
        ax.set_yscale("log")
        ax.set_ylabel(mode+" [kHz]")
        for cut in (10.5,38.5):
            ax.axvline(cut,color="#4086ab",linewidth=.8,linestyle="--")
        ax.axvspan(14,14+1/6,color="#4cae7b",alpha=.32)
        ax.set_xlim(9,40)
    # A shared scale describes display contrast relative to each
    # receiver/file background. It does not calibrate the receivers
    # against one another. Green is the published association window.
    fig.colorbar(image,ax=list(axes),label="Relative to receiver background [dB]",pad=.02)
    axes[-1].set_xticks(range(10,41,2))
    axes[-1].set_xticklabels([f"14 {h:02d}:00" if h<24 else
                              f"15 {h-24:02d}:00" for h in range(10,41,2)],rotation=35)
    axes[-1].set_xlabel("Wind reception UTC [July 2000]")
    fig.suptitle("Bastille Day Wind/WAVES receiver spectra\n"
                 "Dashed lines mark the catalog window. Green marks the reported second burst.")
    fig.savefig(out/"wind-waves-context.png",dpi=155)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--plot",action="store_true")
    args = parser.parse_args()
    pinned = json.loads(PINS.read_text())
    for item in pinned["files"]:
        if digest(args.raw/item["file"]) != item["sha256"]:
            raise ValueError(f"not the pinned archive file: {item['file']}")
    panels = {mode: summarize_receiver(args.raw,[item for item in pinned["files"]
                                           if item["mode"]==mode],mode)
              for mode in ("RAD2","RAD1","TNR")}
    ips = list(inspect_ips(args.raw/"nagoya-gvalue00.txt"))
    # The published IPS result spans a broad 17±3 h interval after the
    # flare. Report native g>=1.5 P-point records in that window without
    # turning the impact parameter into a front radius.
    peak = datetime(2000,7,14,10,24)
    t0, t1 = (peak+timedelta(hours=t) for t in (14,20))
    within = [r for r in ips if t0 <= datetime.fromisoformat(r["nominal_utc"][:-1]) < t1]
    enhanced = [r for r in within if r["g_value"] >= 1.5]
    args.output.mkdir(parents=True,exist_ok=False)
    with (args.output/"nagoya-event-ips.csv").open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(ips[0]))
        writer.writeheader()
        writer.writerows(ips)
    np.savez_compressed(args.output/"wind-waves-coverage.npz", **{
        f"{mode}_{key}": value for mode, panel in panels.items()
        for key, value in zip(("frequency_Hz","median_relative_dB","sample_count"),panel[:3])})
    if args.plot:
        plot_radio(args.output, panels)
    # During the optical gap a distinct bright signal is present. Track
    # both published 10-minute controls rather than assigning all strong
    # RAD2 points to the primary diffuse feature.
    windows={}
    for name,start_s,stop_s in (("before_second_burst",13*3600+50*60,14*3600),
                               ("second_burst",14*3600,14*3600+10*60),
                               ("after_second_burst",14*3600+10*60,14*3600+20*60)):
        freq, spec, _, _ = panels["RAD2"]
        values = spec[(2e6<=freq)&(freq<=6e6),start_s//300:stop_s//300]
        valid = values[np.isfinite(values)]
        windows[name] = {"covered_frequency_time_cells": len(valid),
                         "median_receiver_relative_dB": float(np.median(valid)),
                         "90th_percentile_receiver_relative_dB": float(np.quantile(valid,.9))}
    receipt={
        "scope": "Radio and IPS observational coverage, no SEP inputs, lane or shock-radius fit",
        "event_admission": "SKIP",
        "raw_manifest_sha256": digest(PINS),
        "generator_sha256": digest(Path(__file__)),
        "tool_versions":{"cdflib":version("cdflib"),"numpy":np.__version__},
        "receive_clock_utc": str(CLOCK)+"Z",
        "display_bin_s": PLOT_STEP_S,
        "receiver_products": {mode:summary[-1] for mode,summary in panels.items()},
        "late_lasco_gap_radio_coverage": {
            # Use the complete display bins 11:30--18:00 reception UTC
            # and retain each receiver's native support. The earliest
            # 5 min plot bin includes part of the original fitted history.
            "window_utc": ["2000-07-14T11:30:00Z","2000-07-14T18:00:00Z"],
            "covered_bins": {mode:int(np.count_nonzero(np.any(panel[2][:,138:216]>0,axis=0)))
                             for mode,panel in panels.items()},
            "unique_receiver_samples": {mode:int(panel[2][:,138:216].sum())
                                         for mode,panel in panels.items()},
        },
        "second_burst_rad2_2_to_6_MHz": windows,
        "ips_total_rows": len(ips), "ips_17h_window_utc": [t.isoformat()+"Z" for t in (t0,t1)],
        "ips_17h_rows": len(within), "ips_17h_g_at_least_1_5_rows": len(enhanced),
        "ips_17h_g_at_least_1_5_impact_parameter_range_AU": [
            min(r["impact_parameter_AU"] for r in enhanced),
            max(r["impact_parameter_AU"] for r in enhanced)],
        "table_sha256": {f:digest(args.output/f) for f in
                         ("nagoya-event-ips.csv","wind-waves-coverage.npz")},
    }
    (args.output/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
