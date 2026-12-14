"""Sample the four-rank Parker pilot at SOHO and compare published spectra."""

import argparse
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
import subprocess
import time

import numpy as np
from PIL import Image

from bastille_20000715_preflight import load_csv
from run_bastille_line import AU, EPOCH, MP, Q, digest, read_inputs
from run_bastille_parker import (
    DURATION, SHOCK_SOHO, diffusion, fold, kinematics, read_markers, reference,
    samples, solve,
)

HOUR = 3600
BANDS = ((.25, .50), (.50, .75), (.75, 1.00))
WINDOWS = {
    "outer": ("09:45", "11:15"),
    "inner": ("11:15", "12:45"),
    "near": ("12:45", "14:15"),
}
COLORS = {"outer": "#8043a4", "inner": "#c35d20", "near": "#287339"}
UNITS = "Proton intensity (cm⁻² s⁻¹ sr⁻¹ MeV⁻¹)"
PHASE_UNITS = "Phase density (s³ km⁻⁶ sr⁻¹)"


def elapsed(epoch):
    return (epoch-EPOCH).total_seconds()


def utc(seconds):
    return (EPOCH+timedelta(seconds=float(seconds))).isoformat()+"Z"


def bounds(times):
    return [elapsed(datetime.fromisoformat("2000-07-15T"+entry)) for entry in times]


def intensity(f, energy):
    # F in s^3/km^6 per steradian. With dN=F v^2 dv dOmega dV,
    # differential intensity is v^3 F dv/dE. Convert J and m^2 to MeV
    # and cm^2 after evaluating the relativistic dv/dE.
    gamma, _, v = kinematics(energy)
    return f*(1e-18*1e-4*(1e6*Q)/MP)*v*v/gamma**3


def hourly_samples(bundle, geometry, later):
    # Integrate each elapsed hour by midpoint quadrature (up to 5 minutes
    # per cell). The last hour ends at the measured SOHO ramp for sampling.
    steps = []
    shock = elapsed(SHOCK_SOHO)
    for i in range(DURATION//HOUR):
        start, stop = i*HOUR, min((i+1)*HOUR,shock)
        if stop<=start:
            continue
        edges=np.linspace(start,stop,math.ceil((stop-start)/300)+1)
        steps.extend((i,.5*(left+right),right-left) for left,right in zip(edges[:-1],edges[1:]))
    hour, times, duration=np.array(steps).T
    records,good=pointing_records(bundle,geometry,times,later)
    return records,hour.astype(int),duration,good


def pointing_records(bundle, geometry, times, later):
    # A nearby ACE vector supplies pointing only. No interpolated field
    # enters the detector projection. The isotropic model needs no direction.
    earlier=[(epoch,np.asarray(v[:3])) for epoch,v in
             load_csv(bundle/"raw/ace-mag-extended-upstream.csv")]
    source=sorted(earlier+later+[(epoch,np.array(v)) for epoch,v in
                load_csv(bundle/"raw/ace-mag.csv") if epoch>later[-1][0]],key=lambda record:record[0])
    mags=np.asarray([elapsed(epoch) for epoch,_ in source])
    records,good=[],[]
    for t in times:
        i=int(np.clip(np.searchsorted(mags,t),1,len(mags)-1))
        idx=min((i-1,i),key=lambda j:abs(mags[j]-t))
        field=source[idx][1]
        available=abs(mags[idx]-t)<=8.1 and np.all(np.isfinite(field)) and np.all(field!=-1e31) and np.linalg.norm(field)>0
        good.append(available)
        # This direction is a placeholder whose directional result is masked.
        records.append((EPOCH+timedelta(seconds=float(t)),
                        field if available else np.array(geometry["field_direction_GSE"])))
    return records,np.array(good)



def read_band_curves(bundle, out):
    """Digitize the three broad-band curves from the original Figure 1 raster."""
    prefix=out/"figure1"
    subprocess.run(["pdfimages","-f","2","-l","2","-png",str(bundle/"raw/iop04.pdf"),str(prefix)],
                   check=True)
    path=out/"figure1-000.png"
    with Image.open(path) as image:
        if image.size!=(674,579):
            raise ValueError("unexpected Figure 1 raster")
        ink=np.asarray(image.convert("L"),dtype=float)
    # Time ticks at DOY 196.8 and 197.2 (pixels 209 and 319).
    # The logarithmic flux scale uses y=83.5 (10^4) and y=233 (10^-1).
    # Track each grayscale curve within the stroke order. Mask the columns
    # containing vertical event lines so those marks never enter the curve.
    columns=[x for x in range(167,428) if x not in (331,332,333,423,424,425)]
    recorded=[]
    previous=np.array([195,213,227])
    for x in columns:
        if x>=426:
            # Ramp region: the dark trace remains below the plot legend.
            minimum=155
        elif x>=410:
            minimum=163
        else:
            minimum=175
        candidates=np.arange(minimum,238)
        pixels=ink[:,x]
        contrast=np.maximum(pixels[candidates-3],pixels[candidates+3])-pixels[candidates]
        picked=[]
        for j,(target,scale) in enumerate(((4,36),(151,26),(204,18))):
            permissible=(np.abs(candidates-previous[j])<14)
            if picked:
                permissible &= ((candidates-picked[-1])>=5)&((candidates-picked[-1])<=30)
            quality=((pixels[candidates]-target)/scale)**2+.025*(candidates-previous[j])**2
            quality-=.5*np.clip(contrast/40,0,1)
            quality[~permissible]=np.inf
            i=np.argmin(quality)
            if not np.isfinite(quality[i]) or contrast[i]<13 or abs(pixels[candidates[i]]-target)>scale:
                break
            picked.append(candidates[i])
        if len(picked)<3:
            continue
        previous=np.asarray(picked)
        day=196.8+(x-209)*.4/110
        t=elapsed(datetime(2000,7,14)+timedelta(days=day-196))
        if t<elapsed(SHOCK_SOHO):
            recorded.append([t,x,*picked,*10**(4-(previous-83.5)*5/(233-83.5))])
    curve=np.array(recorded)
    if len(curve)<200 or not np.all(np.diff(curve[:,0])>0):
        raise ValueError("Figure 1 band tracing lost temporal coverage")
    return curve,path


def projected(counts, derivative, grid, requested, pitch, weights, source, good):
    # Evaluate the local first harmonic from the numerical diffusive flux.
    # A harmonic of unit magnitude can drive a negative directional phase
    # density. In that regime keep only the isotropic prediction.
    lo=np.searchsorted(grid, requested)-1
    if np.any(lo<0) or np.any(lo+1>=len(grid)):
        raise ValueError("requested detector energy is outside the Parker grid")
    fraction=np.log(requested/grid[lo])/np.log(grid[lo+1]/grid[lo])
    evaluate=lambda v: v[:,lo]*(1-fraction)+v[:,lo+1]*fraction
    f=evaluate(counts)
    _,_,speed=kinematics(requested)
    harmonic=-3*diffusion(requested)/speed*evaluate(derivative)
    direction,iso=fold(f,harmonic,requested,pitch,weights,source)
    valid=(np.all(abs(harmonic)<f,axis=-1)&good[:,None])
    return np.where(valid,direction,np.nan),iso


def hourly_mean(hour, weights, spectra):
    # A missing directional entry means the hourly directional average is
    # unavailable at that energy. Do not fill it or renormalize to good time.
    return np.array([np.average(spectra[hour==i],axis=0,weights=weights[hour==i])
                     for i in range(DURATION//HOUR)])


def figures(out, energy, iso, direction, measures, markers, curve, band_iso, band_direction, raster):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import LogNorm
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter

    n=len(iso)
    obs=markers
    with PdfPages(out/"hourly-proton-spectra.pdf") as pdf:
        for first in range(0,n,8):
            fig,axes=plt.subplots(4,2,figsize=(10,12),constrained_layout=True)
            fig.suptitle("Bastille Day · Hourly proton spectra at SOHO (UTC)")
            for i,ax in enumerate(axes.flat,start=first):
                if i>=n:
                    ax.set_visible(False)
                    continue
                lo,hi=i*HOUR,(i+1)*HOUR
                ax.loglog(energy,iso[i],color="#215d8b",ls=":",lw=2,label="Parker isotropic")
                if np.any(np.isfinite(direction[i])):
                    ax.loglog(energy,direction[i],color="#215d8b",lw=2,label="Parker with pitch correction")
                shown=False
                for name,times in WINDOWS.items():
                    begin,end=bounds(times)
                    if min(hi,end)>max(lo,begin):
                        ax.loglog(energy,obs[name],"o",ms=3,color=COLORS[name],
                                  label=f"HSTOF {times[0]}–{times[1]}")
                        shown=True
                if not shown:
                    ax.text(.03,.08,"No published 13-channel exposure",fontsize=8,transform=ax.transAxes)
                if measures[i]<HOUR:
                    ax.text(.03,.23,f"{measures[i]/60:.1f} min upstream before shock",
                            fontsize=8,transform=ax.transAxes)
                ax.legend(loc="best",fontsize=7)
                ax.set_title(f"Hour {i:02d} · {utc(lo)[5:16].replace('T',' ')} to {utc(hi)[11:16]}",fontsize=10)
                ax.set(xlabel="Proton energy (MeV)",ylabel=PHASE_UNITS)
                ax.xaxis.set_major_locator(FixedLocator([.2,.3,.5,1.,1.8]))
                ax.xaxis.set_major_formatter(ScalarFormatter())
                ax.xaxis.set_minor_locator(NullLocator())
                ax.grid(alpha=.17)
            pdf.savefig(fig)
            plt.close(fig)

    # A common color scale shows model evolution and uncovered observation
    # times without duplicating the exposure averages into artificial hours.
    fig,axes=plt.subplots(2,1,figsize=(11,6.8),sharex=True,constrained_layout=True)
    energies=np.sqrt(energy[:-1]*energy[1:])
    e_edges=np.r_[energy[0]**2/energies[0],energies,energy[-1]**2/energies[-1]][::-1]
    vmax=max(np.max(iso),max(np.max(v) for v in obs.values()))
    norm=LogNorm(vmin=vmax*1e-7,vmax=vmax)
    shock=elapsed(SHOCK_SOHO)/HOUR
    times=np.r_[np.arange(n),shock]
    image=axes[0].pcolormesh(times,e_edges,np.maximum(iso[:,::-1].T,norm.vmin),
                             cmap="cividis",norm=norm,shading="flat")
    axes[0].set_title("Parker hourly spectra (isotropic)")
    for name,row in obs.items():
        start,stop=np.array(bounds(WINDOWS[name]))/HOUR
        axes[1].pcolormesh([start,stop],e_edges,row[::-1,None],cmap="cividis",norm=norm,shading="flat")
    axes[1].set_title("SOHO/HSTOF published 90-minute spectra")
    for ax in axes:
        ax.set(xlim=(0,n),yscale="log",ylabel="Energy (MeV)")
        ax.set_facecolor("#eeeeee")
        ax.yaxis.set_major_locator(FixedLocator([.2,.3,.5,1,1.8]))
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.axvline(shock,ls="--",lw=1,color="#a44c38")
    axes[1].set_xlabel("Physical hours after 14 July 10:54 UTC")
    fig.colorbar(image,ax=axes,label=PHASE_UNITS)
    fig.savefig(out/"proton-spectrum-time-energy.png",dpi=180)
    plt.close(fig)

    fig,axes=plt.subplots(3,1,figsize=(10,7.4),sharex=True)
    fig.subplots_adjust(left=.12,right=.98,bottom=.09,top=.9,hspace=.32)
    fig.text(.022,.49,UNITS,rotation=90,va="center")
    middle=np.arange(n)+measures/(2*HOUR)
    for i,(ax,(low,high)) in enumerate(zip(axes,BANDS)):
        # Through chart annotations and the native shock coverage, gaps
        # remain empty. The raster line is sampled by pixel, not by an
        # asserted instrumental or observing cadence.
        jump=np.r_[False,np.diff(curve[:,1])>1]
        drawn=curve[:,5+i].copy()
        drawn[jump]=np.nan
        ax.semilogy(curve[:,0]/HOUR,drawn,color="0.25",lw=1.3,label="HSTOF Figure 1 curve")
        ax.semilogy(middle,band_iso[:,i],"o:",color="#215d8b",ms=3,label="Parker · isotropic phase-density conversion")
        ax.semilogy(middle,band_direction[:,i],"o-",color="#b35c23",ms=3,label="Parker · converted with pitch correction")
        ax.set(title=f"{low:.2f}–{high:.2f} MeV",
               ylim=(.1*np.min(curve[:,5+i]),1.6*max(np.max(curve[:,5+i]),np.max(band_iso[:,i]))))
        ax.grid(alpha=.2)
        ax.axvline(shock,ls="--",color="#a44c38",lw=1)
    axes[0].legend(fontsize=8,loc="upper left")
    axes[-1].set(xlim=(0,n),xlabel="Physical hours after 14 July 10:54 UTC")
    fig.suptitle("SOHO proton flux · Three matching energy bands")
    fig.savefig(out/"proton-band-time-series.png",dpi=180)
    plt.close(fig)

    # Review the extracted curve positions directly on the original chart.
    fig,ax=plt.subplots(figsize=(11,4.5),constrained_layout=True)
    ax.imshow(plt.imread(str(raster)),cmap="gray")
    handles=[]
    for i,color in enumerate(("#2b7aa2","#bf603d","#3c8b65")):
        ax.scatter(curve[:,1],curve[:,i+2],s=3,color=color)
        handles.append(Line2D([],[],marker="o",ls="",color=color,label=f"{BANDS[i][0]:g}–{BANDS[i][1]:g} MeV"))
    ax.set(xlim=(95,440),ylim=(266,80),title="Figure 1 raster and digitized curve positions")
    ax.legend(handles=handles,loc="upper right",fontsize=8)
    ax.set_axis_off()
    fig.savefig(out/"hstof-figure1-readback.png",dpi=160)
    plt.close(fig)


def write_products(args, geometry, energy, markers, time_weights, hour, f_iso, f_dir,
                   qweights, qenergy, meta):
    def save(name,fields,rows):
        with (args.output/name).open("w") as stream:
            writer=csv.writer(stream)
            writer.writerow(fields)
            writer.writerows(rows)

    curve,raster=read_band_curves(args.bundle,args.output)
    hours=np.arange(DURATION//HOUR)
    measured=np.bincount(hour,weights=time_weights,minlength=len(hours))
    if not (np.all(measured[:-1]==HOUR) and abs(measured[-1]-(elapsed(SHOCK_SOHO)%HOUR))<1e-6):
        raise ValueError("hourly integration does not cover the upstream interval exactly")
    iso=f_iso[:,:len(energy)]
    direction=f_dir[:,:len(energy)]
    band_iso=(intensity(f_iso[:,len(energy):].reshape(-1,3,len(qweights)),qenergy)*qweights).sum(axis=-1)
    band_dir=(intensity(f_dir[:,len(energy):].reshape(-1,3,len(qweights)),qenergy)*qweights).sum(axis=-1)
    iso,direction,band_iso,band_dir=[hourly_mean(hour,time_weights,f) for f in (iso,direction,band_iso,band_dir)]
    finite=lambda value: float(value) if np.isfinite(value) else ""
    labels=lambda i:(i,utc(i*HOUR),utc((i+1)*HOUR),utc(i*HOUR+measured[i]),measured[i])
    fields=("model_hour","start_UTC","end_UTC","end_of_upstream_sampling_UTC","upstream_seconds")
    save("model-hourly-spectra.csv",(*fields,"energy_MeV","isotropic_phase_density","directional_phase_density"),
         ((*labels(i),e,iso[i,j],finite(direction[i,j])) for i in hours for j,e in enumerate(energy)))
    save("hstof-figure2-spectra.csv",("exposure","start_UTC","end_UTC","energy_MeV","observed_phase_density"),
         ((name,utc(bounds(WINDOWS[name])[0]),utc(bounds(WINDOWS[name])[1]),e,value)
          for name,f in markers.items() for e,value in zip(energy,f)))
    save("model-hourly-bands.csv",(*fields,"lower_MeV","upper_MeV","isotropic_intensity","directional_intensity"),
         ((*labels(i),*band,band_iso[i,j],finite(band_dir[i,j])) for i in hours for j,band in enumerate(BANDS)))
    save("hstof-figure1-curves.csv",("digitized_UTC","x_pixel","y_low_energy","y_mid_energy","y_high_energy",
                                    "intensity_0.25_0.50","intensity_0.50_0.75","intensity_0.75_1.00"),
         ((utc(t),*row) for t,*row in curve))
    figures(args.output,energy,iso,direction,measured,markers,curve,band_iso,band_dir,raster)
    meta.update(geometry=geometry,model_hours=len(hours),energy_channels=len(energy),
                modeled_upstream_seconds=measured.tolist(),Figure_1_curve_samples=len(curve),
                Figure_1_raster_sha256=digest(raster),phase_density_units=PHASE_UNITS,
                band_intensity_units=UNITS,band_conversion="Figure 2 F assumed to be directional velocity-space phase density",
                hourly_directional_coverage=np.sum(np.isfinite(direction),axis=1).tolist(),
                scope="conditional Parker pilot; original observation windows and curve support")
    (args.output/"results.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")


def main():
    from mpi4py import MPI

    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle",type=Path,required=True)
    parser.add_argument("--baseline",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    comm=MPI.COMM_WORLD
    if comm.Get_size()!=4:
        raise RuntimeError("the hourly case uses the pilot's four spatial ranks")
    evaluator=comm.Get_rank()==0
    start=time.monotonic()
    if evaluator:
        subprocess.run(["sha256sum","--quiet","-c","SHA256SUMS"],cwd=args.bundle,check=True)
        args.output.mkdir(parents=True)
        baseline=json.loads(args.baseline.read_text())
        geometry,later,_=read_inputs(args.bundle)
        geometry["shock_SOHO_UTC"]=SHOCK_SOHO.isoformat()+"Z"
        if geometry!=baseline["geometry"] or digest(args.bundle/"SHA256SUMS")!=baseline["archive_manifest_sha256"]:
            raise ValueError("the baseline source uses a different observational geometry or archive")
        energy,markers,raster_sha=read_markers(args.bundle)
        nodes,weights=np.polynomial.legendre.leggauss(8)
        qweights=weights/2
        qenergy=np.array([.5*(hi+lo)+nodes*.5*(hi-lo) for lo,hi in BANDS])
        records,hour,time_weights,good=hourly_samples(args.bundle,geometry,later)
        t,z,_,request,mu,weights=samples(geometry,records,np.r_[energy,qenergy.ravel()])
        source=tuple(baseline["source"][key] for key in ("f_reference","momentum_slope"))
        spec=geometry,t,z,np.array(baseline["energy_grid_MeV"])
    else:
        spec=None
    geometry,t,z,grid=comm.bcast(spec,root=0)
    speed=geometry["shock_frame_drift_m_s"]
    counts,gradient,ledger=solve(comm,3200,3*AU,16,t,z,grid,speed)
    if evaluator:
        direction,iso=projected(counts,gradient,grid,request,mu,weights,source,good)
        analytic,_=reference(t[:,None],z[:,None],grid[None,:],speed)
        late=t>22*HOUR
        error=float(np.max(np.abs(counts[late]/analytic[late]-1)))
        if error>.01 or np.any(~np.isfinite(iso)) or np.any(iso<=0):
            raise RuntimeError(f"hourly Parker comparison failed: late-time error {error:.3%}")
        meta=dict(MPI_ranks=comm.Get_size(),space_cells=3200,max_dt_seconds=16,physical_duration_hours=DURATION/HOUR,
                  wall_s=time.monotonic()-start,max_relative_analytic_error_after_22h=error,
                  Parker_flux_balance_relative_error=ledger,pointing_samples=int(np.count_nonzero(good)),
                  samples=len(t),baseline_sha256=digest(args.baseline),hstof_figure2_sha256=raster_sha,
                  script_sha256=digest(Path(__file__)))
        write_products(args,geometry,energy,markers,time_weights,hour,iso,direction,qweights,qenergy,meta)
        print(f"Wrote 28 hourly spectra on four spatial ranks to {args.output}",flush=True)


if __name__=="__main__":
    main()
