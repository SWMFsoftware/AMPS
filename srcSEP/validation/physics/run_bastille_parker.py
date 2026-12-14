"""Four-rank spatial Parker pilot for the 15 July 2000 proton spectra."""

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
from scipy.linalg import solve_banded
from scipy.optimize import least_squares

from bastille_20000715_preflight import frozen_cut
from run_bastille_line import AU, C, EPOCH, MP, Q, ROOT, WINDOWS, digest, read_inputs

SHOCK_SOHO = datetime(2000, 7, 15, 14, 17, 51)
DURATION = 28*3600
SOURCE_CHANNELS = (7, 8, 9)
COLORS = ("#275991", "#B15424", "#518565")
# Fixed, inspected disks in the original raster, in increasing k/k1 order.
# At high k the last printed channel corresponds to < 0.15 MeV and is outside
# the comparison. The fit consumes only the declared three near markers.
PIXEL_X = (263,302,337,366,395,420,438,460,484,513,548,592,654)
PIXEL_Y = {
    "near": (882,848,813,808,797,758,783,776,751,748,725,720,683),
    "inner": (1361,1341,1334,1316,1312,1326,1314,1286,1283,1277,1278,1255,1221),
    "outer": (1866,1874,1867,1869,1848,1872,1928,1819,1834,1822,1823,1800,1748),
}
DECADE_TICKS = {"near": (739,814.5), "inner": (1253.5,1329.5), "outer": (1776,1852.5)}
E_REF = .4834
LAMBDA_REF = .06892*AU
RIGIDITY_EXPONENT = 1/3


def kinematics(energy):
    gamma = 1+np.asarray(energy)*1e6*Q/(MP*C*C)
    momentum = np.sqrt((gamma-1)*(gamma+1))  # p/(m_p c)
    return gamma, momentum, C*momentum/gamma


def diffusion(energy):
    _, p, v = kinematics(energy)
    _, p_ref, _ = kinematics(E_REF)
    return v*LAMBDA_REF*(p/p_ref)**RIGIDITY_EXPONENT/3


def phase_shape(energy, slope):
    # The source slope is defined on the invariant momentum distribution.
    # Observatory phase density is per velocity cube: d^3p=m^3 gamma^5 d^3v.
    gamma, p, _ = kinematics(energy)
    gref, pref, _ = kinematics(E_REF)
    return (gamma/gref)**5*(p/pref)**(-slope)


def read_markers(bundle):
    path = bundle/"derived/hstof-figure2-000.png"
    with Image.open(path) as image:
        if image.size!=(1736,2099):
            raise ValueError("unexpected HSTOF source raster")
        ink = np.asarray(image.convert("L"))<128
    xx, yy = np.meshgrid(np.arange(-7,8), np.arange(-7,8))
    disk = xx**2+yy**2<=7**2
    result = {}
    for name, rows in PIXEL_Y.items():
        for x, y in zip(PIXEL_X, rows):
            if np.mean(ink[y-7:y+8,x-7:x+8][disk])<.80:
                raise ValueError(f"HSTOF marker does not match published disk at {name}/{x}")
        tick3,tick4=DECADE_TICKS[name]
        result[name]=10**(-3-(np.asarray(rows)-tick3)/(tick4-tick3))
    energy=2**(-2*(np.asarray(PIXEL_X)-360.5)/(596-360.5))
    return energy,result,digest(path)


def samples(geometry, records, energy):
    """Form the directional HSTOF response from measured MAG and known view."""
    # Orient the measured field upstream relative to the front. The
    # instrument points 37 degrees west of Sun. The particles arrive from
    # that direction. Integrate a top-hat aperture with the solid-angle
    # Jacobian, using the center of each published energy channel.
    p, w=np.polynomial.legendre.leggauss(3)
    directions, weights=[],[]
    for lon, wl in zip(np.radians(37+2*p),w):
        for lat, wb in zip(np.radians(17*p),w):
            directions.append((-math.cos(lat)*math.cos(lon),math.cos(lat)*math.sin(lon),-math.sin(lat)))
            weights.append(wl*wb*math.cos(lat))
    weights=np.asarray(weights)/sum(weights)
    gamma, _, speed=kinematics(energy)
    v=speed[:,None,None]*np.asarray(directions)-np.array(geometry["flow_GSE_m_s"])
    g=1/np.sqrt(1-np.sum((v/C)**2,axis=-1))
    e=(g-1)*MP*C*C/(1e6*Q)
    volume_ratio=(gamma[:,None]/g)**5
    time_s, z, windows, mu=[],[],[],[]
    normal=np.array(geometry["shock_normal_GSE"])
    projection=math.cos(math.radians(geometry["theta_Bn_deg"]))
    for epoch, vector in records:
        magnitude=np.linalg.norm(vector)
        if not np.isfinite(magnitude) or magnitude<=0 or np.any(vector==-1e31):
            raise ValueError("invalid ACE field vector in a HSTOF exposure")
        direction = vector*np.sign(vector@normal)/magnitude
        mu.append((v@direction)/np.linalg.norm(v,axis=-1))
        time_s.append((epoch-EPOCH).total_seconds())
        z.append((SHOCK_SOHO-epoch).total_seconds()*geometry["shock_speed_m_s"]/projection)
        windows.append((60*epoch.hour+epoch.minute-585)//90)
    return np.asarray(time_s),np.asarray(z),np.asarray(windows),e,np.asarray(mu),weights*volume_ratio


class SpatialStep:
    """A backward-Euler conservative solve with two interface values per rank."""

    def __init__(self, comm, spacing, dt, kappa, flow, n):
        self.comm=comm
        self.rank,self.size=comm.Get_rank(),comm.Get_size()
        self.n=n
        self.e=len(kappa)
        self.band=np.zeros((self.e,3,n))
        # The shock-frame face flux is -U*f_right-kappa*d_s f. The first
        # cell uses a half-cell diffusive distance to the source F/F_sh=1,
        # and the last has zero far-boundary phase density.
        d=kappa*dt/spacing**2
        a=flow*dt/spacing
        self.band[:,0,1:]=-(d+a)[:,None]
        self.band[:,2,:-1]=-d[:,None]
        self.band[:,1,:]=(1+2*d+a)[:,None]
        self.forcing=np.zeros(self.e)
        links=np.zeros((2,self.e,n))
        if self.rank==0:
            self.band[:,1,0]+=d
            self.forcing=2*d
        else:
            links[0,:,0]=d
        if self.rank==self.size-1:
            self.band[:,1,-1]+=d
        else:
            links[1,:,-1]=d+a
        self.left,self.right=[self.local(rhs) for rhs in links]
        response=np.ascontiguousarray([self.left[:,[0,-1]],self.right[:,[0,-1]]])
        all_response=np.zeros((self.size,2,self.e,2))
        self.comm.Allgather(response,all_response)
        # Each endpoint is its inhomogeneous solution plus the responses
        # to the two neighboring values. This Schur complement reconstructs
        # the same interface flux as a single global tridiagonal solve.
        matrix=np.tile(np.eye(2*self.size),(self.e,1,1))
        for r in range(self.size):
            if r>0:
                matrix[:,2*r:2*r+2,2*r-1]-=all_response[r,0]
            if r+1<self.size:
                matrix[:,2*r:2*r+2,2*r+2]-=all_response[r,1]
        self.inverse=np.linalg.inv(matrix)
        self.ends=np.empty((self.size,self.e,2))

    def local(self,rhs):
        return np.array([solve_banded((1,1),a,b,check_finite=False) for a,b in zip(self.band,rhs)])

    def advance(self, state):
        state[:,0]+=self.forcing
        updated=self.local(state)
        self.comm.Allgather(np.ascontiguousarray(updated[:,[0,-1]]),self.ends)
        endpoints=np.einsum("eij,ej->ei",self.inverse,self.ends.transpose(1,0,2).reshape(self.e,-1))
        if self.rank>0:
            updated+=self.left*endpoints[:,2*self.rank-1,None]
        if self.rank+1<self.size:
            updated+=self.right*endpoints[:,2*self.rank+2,None]
        return updated,endpoints


def solve(comm, cells, cap, dt, t, z, energy, speed):
    local_rank=comm.Get_rank()
    rank_count=comm.Get_size()
    if cells%rank_count:
        raise ValueError("cells must divide evenly among field-line ranks")
    dx=cap/cells
    owned=cells//rank_count
    begin=local_rank*owned
    end=begin+owned
    dist=np.clip(np.floor(z/dx-.5).astype(int),-1,cells-2)
    owner=np.maximum(0,dist)//owned
    state=np.zeros((len(energy),owned))
    solution=np.zeros((len(t),len(energy)))
    derivative=np.zeros_like(solution)
    kappa=diffusion(energy)
    steps={}
    integral=np.zeros(len(energy))
    time_now=0
    # Several spacecraft can sample at the same UTC but at different
    # distances from the moving shock. Advance the conservative system once
    # per deadline and publish each requested position from its owning rank.
    lookup={}
    for j, finish in enumerate(t):
        lookup.setdefault(finish, []).append(j)
    for finish in np.unique(np.r_[np.arange(dt,DURATION+1,dt), t, DURATION]):
        span=finish-time_now
        if span not in steps:
            steps[span]=SpatialStep(comm,dx,span,kappa,speed,owned)
        state,ends=steps[span].advance(state)
        if local_rank==0:
            integral+=span*(-speed*state[:,0]+2*kappa/dx*(1-state[:,0]))
        if local_rank==rank_count-1:
            integral-=span*2*kappa/dx*state[:,-1]
        time_now=finish
        for j in lookup.get(finish, ()):
            if owner[j]!=local_rank:
                continue
            i=dist[j]
            if i<0:
                left,right,x0,spacing=1.,state[:,0],0.,dx/2
            else:
                left=state[:,i-begin]
                right=state[:,i+1-begin] if i+1<end else ends[:,2*(local_rank+1)]
                x0,spacing=(i+.5)*dx,dx
            derivative[j]=(right-left)/spacing
            solution[j]=left+derivative[j]*(z[j]-x0)
    total=comm.allreduce(state.sum(axis=1)*dx)
    error=np.max(np.abs(comm.allreduce(integral)-total)/total)
    if not np.isfinite(error) or error>1e-9:
        raise RuntimeError(f"global Parker flux continuity residual {error}")
    return comm.reduce(solution,root=0),comm.reduce(derivative,root=0),float(error)


def reference(t,z,energy,speed):
    kappa=diffusion(energy)
    _,_,v=kinematics(energy)
    # Reuse the independent half-line step-source solution from the event
    # preflight. Inputs here are a broadcast of elapsed SI time, arc length
    # and proton energy. Convert its angular harmonic back to -lambda F_z.
    loss,harmonic=frozen_cut(AU*speed/kappa,speed/1000,z/AU,t/3600,v/1000)
    f=np.exp(-loss)
    return f,f*harmonic


def fold(values, beta, energy, pitch, weights, source):
    phase=source[0]*phase_shape(energy,source[1])
    isotropic=np.sum(values*weights*phase,axis=-1)
    directional=np.sum((values+pitch*beta)*weights*phase,axis=-1)
    return directional,isotropic


def detect(counts, gradient, energy, requested, mu, weights, source):
    _,_,v=kinematics(requested)
    scale=3*diffusion(requested)/v
    evaluate=lambda values: np.array([np.interp(np.log(requested),np.log(energy),row) for row in values])
    flux=-evaluate(gradient)*scale
    return fold(evaluate(counts),flux,requested,mu,weights,source)


def output_products(out, geometry, energy, observation, source, meta, prediction, isotropic, windows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fields=("window","energy_MeV","HSTOF_phase_density","Parker_directional","Parker_isotropic")
    fig,axes=plt.subplots(2,2,figsize=(11,7),constrained_layout=True,sharex=True)
    trace={}
    with (out/"spectra.csv").open("w") as stream:
        writer=csv.writer(stream)
        writer.writerow(fields)
        for n,(name,axis,color) in enumerate(zip(WINDOWS,axes.flat,COLORS)):
            mask=windows==n
            model=prediction[mask].mean(axis=0)
            iso=isotropic[mask].mean(axis=0)
            data=observation[name]
            trace[name]={"phase_density":model.tolist(),"phase_density_isotropic":iso.tolist(),
                         "observation":data.tolist(),"samples":int(mask.sum())}
            writer.writerows(zip([name]*len(energy),energy,data,model,iso))
            axis.loglog(energy,data,"k.",ms=7,label="SOHO/HSTOF markers")
            axis.loglog(energy,model,color=color,label="Parker with streaming correction")
            axis.loglog(energy,iso,color=color,ls=":",label="Parker isotropic")
            axis.set_title(f"{name.capitalize()} exposure")
            axis.set_ylabel("Phase density (s³ km⁻⁶ sr⁻¹)")
            axis.grid(alpha=.2)
    axes[0,0].legend(fontsize=8)
    axis=axes[1,1]
    axis.semilogx(energy,np.array(trace["outer"]["phase_density"])/trace["near"]["phase_density"],
                  color=COLORS[0],label="Parker")
    axis.semilogx(energy,observation["outer"]/observation["near"],"k.",ms=7,label="HSTOF")
    axis.set(title="Outer-to-near ratio",ylabel="Outer / near phase density")
    axis.grid(alpha=.2)
    axis.legend(fontsize=8)
    for axis in axes[1]:
        axis.set_xlabel("Proton energy (MeV)")
    fig.suptitle("Bastille Day  |  28 h single-line Parker shock precursor")
    fig.savefig(out/"parker-hstof-spectra.png",dpi=175)
    plt.close(fig)
    meta.update(geometry=geometry,source={"f_reference":source[0],"momentum_slope":source[1],
                                          "fit_channel_indices":SOURCE_CHANNELS},
                channel_energy_MeV=energy.tolist(),exposures=trace)
    (out/"results.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")


def main():
    from mpi4py import MPI

    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    comm=MPI.COMM_WORLD
    rank=comm.Get_rank()
    start=time.monotonic()
    if comm.Get_size()!=4:
        raise RuntimeError("this pilot requires four spatial MPI ranks")
    bundle,out=args.bundle.resolve(),args.output.resolve()
    if rank==0:
        subprocess.run(["sha256sum","--quiet","-c","SHA256SUMS"],cwd=bundle,check=True)
        out.mkdir(parents=True)
        g,records,_=read_inputs(bundle)
        observed,markers,raster_sha=read_markers(bundle)
        spec=(g,observed,markers,raster_sha,*samples(g,records,observed))
    else:
        spec=None
    geometry,observed,markers,raster_sha,t,z,windows,request,mu,weights=comm.bcast(spec,root=0)
    geometry["shock_SOHO_UTC"]=SHOCK_SOHO.isoformat()+"Z"
    speed=geometry["shock_frame_drift_m_s"]
    times=t[:,None,None]
    locations=z[:,None,None]
    ref,first=reference(times,locations,request,speed)
    near=windows==2
    chosen=list(SOURCE_CHANNELS)
    def fit(params):
        spec,_=fold(ref[near],first[near],request,mu[near],weights,(np.exp(params[0]),params[1]))
        return np.log(spec.mean(axis=0)[chosen]/markers["near"][chosen])
    calibrated=least_squares(fit,[math.log(.0007),4.9]).x
    source=(float(np.exp(calibrated[0])),float(calibrated[1]))
    predicted_ref,_=fold(ref,first,request,mu,weights,source)
    energy=np.geomspace(.10,2.60,48)
    assert request.min()>energy[0] and request.max()<energy[-1]
    checks=[]
    for cells,step in ((800,64),(1600,32)):
        rank_started=time.monotonic()
        counts,gradient,ledger=solve(comm,cells,3*AU,step,t,z,energy,speed)
        if rank==0:
            model,isotropic=detect(counts,gradient,energy,request,mu,weights,source)
            comparison=np.array([model[windows==i].mean(axis=0) for i in range(3)])
            exact=np.array([predicted_ref[windows==i].mean(axis=0) for i in range(3)])
            analytic_error=float(np.max(np.abs(comparison/exact-1)))
            checks.append(dict(space_cells=cells,max_step_s=step,flux_relative_error=ledger,
                               max_exposure_relative_error_to_half_line=analytic_error,
                               wall_s=time.monotonic()-rank_started,
                               phase_density= comparison.tolist()))
            print(f"{cells} cells, {cells//4} per rank, maximum analytic deviation {analytic_error:.3%}",flush=True)
    if rank==0:
        shift=float(np.max(np.abs(np.array(checks[1]["phase_density"])/checks[0]["phase_density"]-1)))
        if checks[1]["max_exposure_relative_error_to_half_line"]>.01 or shift>.01:
            raise RuntimeError(f"spatial or half-line check exceeded one percent: {checks}, {shift}")
        meta=dict(physical_duration_s=DURATION,end_utc=(EPOCH+timedelta(seconds=DURATION)).isoformat()+"Z",
                  energy_grid_MeV=energy.tolist(),mpi_ranks=comm.Get_size(),
                  decomposition="contiguous upstream segments, all energies on each rank",
                  far_boundary_AU=3,lambda_reference_AU=LAMBDA_REF/AU,
                  lambda_rigidity_exponent=RIGIDITY_EXPONENT,checks=checks,joint_refinement_shift=shift,
                  maximum_absolute_view_first_harmonic=float(np.max(abs(first/ref))),
                  source_fit_log_residual=fit(calibrated).tolist(),process_wall_s=time.monotonic()-start,
                  archive_manifest_sha256=digest(bundle/"SHA256SUMS"),hstof_raster_sha256=raster_sha,
                  script_sha256=digest(Path(__file__)),
                  revision=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                  scope="standalone conditional Parker pilot, observational validation unscored")
        output_products(out,geometry,observed,markers,source,meta,model,isotropic,windows)
        print(f"Completed {DURATION/3600:g} physical hours with {comm.Get_size()} ranks in {out}",flush=True)


if __name__=="__main__":
    main()
