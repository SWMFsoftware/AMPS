"""Compare matched HSTOF Figure 1 and Parker broad-band hourly intensities."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from run_bastille_line import AU, digest, read_inputs
from run_bastille_parker import DURATION, SHOCK_SOHO, read_markers, reference, samples, solve
from run_bastille_parker_hourly import (
    BANDS, HOUR, UNITS, WINDOWS, bounds, elapsed, intensity, pointing_records,
    projected, read_band_curves, utc,
)

EARLY_HOUR = 22
TIME_NODES, TIME_WEIGHTS = np.polynomial.legendre.leggauss(2)
ENERGY_NODES, ENERGY_WEIGHTS = np.polynomial.legendre.leggauss(8)


def pieces(curve):
    """Clip uninterrupted printed line segments to hours and exposure edges."""
    shock = elapsed(SHOCK_SOHO)
    exposure_bounds = [edge for window in WINDOWS.values() for edge in bounds(window)]
    cuts = np.unique(np.r_[np.arange(0., DURATION, HOUR), exposure_bounds, shock])
    observed, intervals = [], []
    for start, end in zip(curve[:-1], curve[1:]):
        # Consecutive raster columns describe a drawn line segment.
        # Empty columns include obscured locations. Leave those times empty.
        if end[1]-start[1] != 1:
            continue
        lo, hi = start[0], end[0]
        ends = np.r_[lo, cuts[(cuts>lo)&(cuts<hi)], hi]
        for left, right in zip(ends[:-1], ends[1:]):
            if left<0 or right>shock:
                continue
            average_fraction = ((left+right)/2-lo)/(hi-lo)
            observed.append(start[5:]+average_fraction*(end[5:]-start[5:]))
            intervals.append([left, right])
    spans = np.asarray(intervals)
    means = np.asarray(observed)
    width = spans[:,1]-spans[:,0]
    midpoint = spans.mean(axis=1)
    # Model and curve share identical time support. Integrate the printed
    # curve by its clipped trapezoid and the model by two-point quadrature.
    t = (midpoint[:,None]+width[:,None]*TIME_NODES/2).ravel()
    if np.any(np.diff(t)<=0) or np.any(width<=0) or means.shape!=(len(spans),len(BANDS)):
        raise ValueError("invalid published curve integration intervals")
    return spans, means, t


def response(counts, gradient, grid, requested, pitch, angle_weights, source, quality, energy):
    directional, isotropic = projected(counts, gradient, grid, requested, pitch,
                                       angle_weights, source, quality)
    shape = (-1, len(BANDS), len(ENERGY_NODES))
    def average(values):
        # Broad-band intensities are averages per MeV. Do not replace the
        # integral over the band with the value at its center.
        bands = (intensity(values.reshape(shape), energy)*ENERGY_WEIGHTS/2).sum(axis=-1)
        return (bands.reshape(-1,2,len(BANDS))*TIME_WEIGHTS[None,:,None]/2).sum(axis=1)
    return average(isotropic), average(directional)


def mean_on(mask, support, values):
    if not np.any(mask):
        return np.full(values.shape[1], np.nan)
    return np.average(values[mask], weights=support[mask], axis=0)


def finite(value):
    return float(value) if np.isfinite(value) else None


def write_table(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def build_comparison(out, spans, observed, isotropic, directional, energy_reference, markers):
    midpoint = spans.mean(axis=1)
    support = np.diff(spans, axis=1)[:,0]
    hours = (midpoint//HOUR).astype(int)
    # Fix the normalization window to the published outer spectral
    # exposure. Each curve divides by its own mean over the shared support.
    # This is a descriptive shape view. The physical run uses its original
    # near-exposure normalization and never reads these scale factors.
    anchors = {}
    for name in WINDOWS:
        begin, end = bounds(WINDOWS[name])
        mask = (midpoint>=begin)&(midpoint<end)
        anchors[name] = dict(seconds=float(support[mask].sum()),
                             observed=mean_on(mask,support,observed),
                             isotropic=mean_on(mask,support,isotropic),
                             directional=mean_on(mask,support,directional))
    anchor = anchors["outer"]
    if anchor["seconds"]<=0 or not all(np.all(np.isfinite(anchor[k]) & (anchor[k]>0))
                                       for k in ("observed","isotropic","directional")):
        raise ValueError("missing common support in the published outer exposure")
    n = DURATION//HOUR
    coverage = np.bincount(hours, weights=support, minlength=n)/HOUR
    if np.max(coverage)>1+1e-12:
        raise ValueError("duplicated printed exposure")
    means = {k:np.stack([mean_on(hours==i,support,arr) for i in range(n)])
             for k,arr in (("observed",observed),("isotropic",isotropic),("directional",directional))}
    stats = {}
    for j, (lo, hi) in enumerate(BANDS):
        key = f"{lo:.2f}–{hi:.2f} MeV"
        use = (coverage>0)&(np.arange(n)<EARLY_HOUR)
        iso_ratio = means["isotropic"][use,j]/means["observed"][use,j]
        relative_shape = iso_ratio/(anchor["isotropic"][j]/anchor["observed"][j])
        stats[key] = dict(early_median_model_over_observed=float(np.median(iso_ratio)),
                          early_model_over_observed_range=[float(np.min(iso_ratio)),float(np.max(iso_ratio))],
                          early_median_relative_to_outer_ratio=float(np.median(relative_shape)))
    rows = []
    for i in range(n):
        for j, (lo,hi) in enumerate(BANDS):
            obs,iso,direction = (means[k][i,j] for k in ("observed","isotropic","directional"))
            matched = midpoint[hours==i]
            widths = support[hours==i]
            center = None if not len(matched) else utc(np.average(matched,weights=widths))
            rows.append((i,utc(i*HOUR),utc((i+1)*HOUR),center,coverage[i]*60,lo,hi,
                         finite(obs),finite(iso),finite(direction),
                         finite(iso/obs),finite(direction/obs),
                         finite(obs/anchor["observed"][j]),
                         finite(iso/anchor["isotropic"][j]),
                         finite(direction/anchor["directional"][j])))
    write_table(out/"matched-hourly-bands.csv",
                ("model_hour","start_UTC","end_UTC","matched_time_centroid_UTC","covered_minutes",
                 "energy_low_MeV","energy_high_MeV","hstof_figure1_intensity",
                 "parker_isotropic_intensity","parker_directional_intensity",
                 "isotropic_over_hstof","directional_over_hstof","hstof_relative_to_outer",
                 "isotropic_relative_to_outer","directional_relative_to_outer"), rows)

    # Check the absolute-unit lineage independently of the Parker result.
    # Infer band means from the printed Figure 2 channel centers with
    # log-linear interpolation inside the observed energy range. These are
    # approximate cross-figure scale diagnostics, not added measurements.
    channels,requested = energy_reference
    audit = []
    for name, values in markers.items():
        f = np.exp(np.interp(np.log(requested),np.log(channels[::-1]),np.log(values[::-1])))
        from_spectrum = (intensity(f,requested)*ENERGY_WEIGHTS/2).sum(axis=1)
        from_trace = anchors[name]["observed"]
        for j,(lo,hi) in enumerate(BANDS):
            audit.append((name,lo,hi,anchors[name]["seconds"]/60,from_trace[j],
                          from_spectrum[j],from_spectrum[j]/from_trace[j]))
    write_table(out/"published-figure-scale-audit.csv",
                ("exposure","energy_low_MeV","energy_high_MeV","figure1_covered_minutes",
                 "figure1_intensity","figure2_implied_intensity","figure2_over_figure1"),audit)
    make_plot(out, coverage, means, anchor)
    return dict(early_hours_with_coverage=int(np.count_nonzero(coverage[:EARLY_HOUR])),
                early_covered_minutes=float(coverage[:EARLY_HOUR].sum()*60),
                early_first_covered_UTC=utc(spans[0,0]),
                comparison_statistics=stats,
                figure2_over_figure1_range=[float(min(row[-1] for row in audit)),
                                            float(max(row[-1] for row in audit))])


def make_plot(out, coverage, means, anchor):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    columns = ("observed","isotropic","directional")
    colors = {"observed":"#262626","isotropic":"#3a72a0","directional":"#ab592d"}
    labels = {"observed":"HSTOF Figure 1","isotropic":"Parker isotropic","directional":"Parker + pitch correction"}
    fig, axes = plt.subplots(3, 2, figsize=(11,7.4), sharex=True, constrained_layout=True)
    x = np.arange(len(coverage))+.5
    good = coverage >= (59.99/60)
    partial = (coverage>0)&~good
    for j,(lo,hi) in enumerate(BANDS):
        for row,(panel,relative) in enumerate(zip(axes[j],(False,True))):
            for brand in columns:
                data = means[brand][:,j]
                if relative:
                    data = data/anchor[brand][j]
                panel.semilogy(x,np.where(good,data,np.nan),"o-",ms=3,lw=1,color=colors[brand],
                               label=labels[brand])
                panel.semilogy(x,np.where(partial,data,np.nan),"o",mfc="none",ms=4,color=colors[brand])
            panel.axvline(EARLY_HOUR,ls=":",lw=.8,color="#777777")
            panel.axvspan(*(np.array(bounds(WINDOWS["outer"]))/HOUR),color="#e5e8eb",alpha=.7)
            if relative:
                panel.axhline(1,ls="--",lw=.6,color="#777777")
            panel.set(ylabel=f"{lo:.2f}–{hi:.2f} MeV", xlim=(0,28))
            if row==0:
                panel.set_ylabel(f"{lo:.2f}–{hi:.2f} MeV\nIntensity")
            panel.grid(alpha=.18)
    axes[0,0].set_title("Absolute intensity (cm⁻² s⁻¹ sr⁻¹ MeV⁻¹)")
    axes[0,1].set_title("Relative to each curve’s outer-exposure mean")
    axes[0,1].legend(loc="upper left",fontsize=8)
    for panel in axes[-1]:
        panel.set_xlabel("Hours after 14 July 10:54 UTC · hollow markers: partial coverage")
    fig.suptitle("Bastille Day at SOHO · Matched temporal support in three proton bands")
    fig.savefig(out/"matched-broad-band-comparison.png",dpi=180)
    plt.close(fig)


def main():
    from mpi4py import MPI

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle",type=Path,required=True)
    parser.add_argument("--baseline",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    comm = MPI.COMM_WORLD
    if comm.Get_size()!=4:
        raise RuntimeError("use four spatial MPI ranks for the comparison replay")
    root = comm.Get_rank()==0
    started = time.monotonic()
    if root:
        subprocess.run(["sha256sum","--quiet","-c","SHA256SUMS"],cwd=args.bundle,check=True)
        args.output.mkdir(parents=True,exist_ok=False)
        baseline=json.loads(args.baseline.read_text())
        geometry,later,_=read_inputs(args.bundle)
        geometry["shock_SOHO_UTC"]=utc(elapsed(SHOCK_SOHO))
        if (geometry!=baseline["geometry"] or
                digest(args.bundle/"SHA256SUMS")!=baseline["archive_manifest_sha256"]):
            raise ValueError("the requested archive or geometry differs from the Parker baseline")
        curve,raster=read_band_curves(args.bundle,args.output)
        spans,observed,t=pieces(curve)
        energy=np.array([(lo+hi)/2+(hi-lo)/2*ENERGY_NODES for lo,hi in BANDS])
        records,good=pointing_records(args.bundle,geometry,t,later)
        t,z,_,requested,pitch,weights=samples(geometry,records,energy.ravel())
        source=tuple(baseline["source"][key] for key in ("f_reference","momentum_slope"))
        model=(t,z,np.asarray(baseline["energy_grid_MeV"]),geometry["shock_frame_drift_m_s"])
    else:
        model=None
    t,z,grid,speed=comm.bcast(model,root=0)
    counts,gradient,ledger=solve(comm,3200,3*AU,16,t,z,grid,speed)
    if root:
        iso,direction=response(counts,gradient,grid,requested,pitch,weights,source,good,energy)
        analytic,_=reference(t[:,None],z[:,None],grid[None,:],speed)
        late=t>=EARLY_HOUR*HOUR
        relative=np.abs(counts/analytic-1)
        late_error=float(np.max(relative[late]))
        if late_error>.01 or np.any(~np.isfinite(iso)) or np.any(iso<=0):
            raise ValueError(f"failed the late analytic and positivity checks: {late_error:.3%}")
        channels,markers,fig2_hash=read_markers(args.bundle)
        result=build_comparison(args.output,spans,observed,iso,direction,(channels,energy),markers)
        result.update(ranks=comm.Get_size(),comparison_intensity_units=UNITS,
                      wall_s=time.monotonic()-started,numerical_balance_relative_error=ledger,
                      max_pointwise_analytic_relative_error_late=late_error,
                      max_pointwise_analytic_relative_error_early=float(np.max(relative[~late])),
                      baseline_sha256=digest(args.baseline),figure1_sha256=digest(raster),
                      figure2_sha256=fig2_hash,script_sha256=digest(Path(__file__)),
                      status="Descriptive comparison of digitized curves. Absolute cross-figure scale unresolved.")
        (args.output/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        print(f"Matched {result['early_hours_with_coverage']} hourly bins before hour {EARLY_HOUR} across 3 bands.",
              flush=True)


if __name__=="__main__":
    main()
