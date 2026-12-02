#!/usr/bin/env python3
"""Independent B9 density, confinement and feedback sizing in host time."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


HERE = Path(__file__).resolve().parent
C = 299792458.0
TUBE_VOLUME = 1e15


def calculate(density, duration, cells, speeds, resolved, damping, frozen, split_harmonics=False):
    """Evolve host equal-time counts on two disjoint cell-centred meshes.

    This grid puts the finite-band wall on a face. It samples the physical
    coefficient at each interior face independently of the native link mesh.
    Assign that face's kinetic first moment to its resonant magnetic bin.
    """
    b = json.loads((HERE / "b6_legacy_fixture.json").read_text())
    slab = json.loads((HERE / "b6_legacy_slab_fixture.json").read_text())
    field = float(b["cell"]["field_t"])
    m = float(slab["physical_proton"]["mass_kg"])
    q = float(slab["physical_proton"]["charge_c"])
    rho = float(b["cell"]["number_density_per_m3"]) * m
    va = field / math.sqrt(float(b["constants_si"]["mu0_h_per_m"]) * rho)
    gamma_a = 1 / math.sqrt(1 - (va / C)**2)
    lo, hi = map(float, slab["band_per_m"])
    geom = np.geomspace(1e-8, 1e-2, 128)
    edge = np.r_[geom[0] * math.sqrt(geom[0]/geom[1]),
                 np.sqrt(geom[:-1]*geom[1:]), geom[-1]*math.sqrt(geom[-1]/geom[-2])]
    shape = lambda k: (1 + (float(slab["bendover_m"]) * k)**2)**(-5/6)
    z, w = np.polynomial.legendre.leggauss(24)
    limits = np.clip(edge, lo, hi)
    width = np.diff(limits)
    band_integrals = width/2 * (shape((limits[:-1]+limits[1:])[:, None]/2 +
                                      width[:, None]*z/2) @ w)
    seed = band_integrals / np.sum(band_integrals) if resolved else np.array([1.0])
    x, quadrature = np.polynomial.legendre.leggauss(speeds)
    v = 2e6 + 2e5*x
    shell = v*v*np.exp(-1/(1-x*x))*quadrature
    number = density*shell[:, None, None]/shell.sum()
    gp = 1/np.sqrt(1-(v/C)**2)
    p = gp*m*v
    a = gamma_a*q*field/p
    pitch = a[:, None]/hi + (1-a[:, None]/hi)*np.linspace(0, 1, cells+1)
    faces = np.stack((-pitch[:, ::-1], pitch), axis=1)
    centers = (faces[:, :, :-1]+faces[:, :, 1:])/2
    delta = np.diff(faces, axis=2)
    clock = 1/(gamma_a*(1+va*v[:, None, None]*centers/C**2))
    # H=F/a and the two connected intervals retain their own particle count.
    initial = number * delta * (1 + (-0.2 if damping else 0.2)*centers)/(2*clock)
    mu = faces[:, :, 1:-1]
    k = a[:, None, None]/abs(mu)
    if resolved:
        bins = np.searchsorted(edge, k, side="right") - 1
        integrals = band_integrals[bins]
    else:
        bins = np.zeros_like(k, dtype=int)
        integrals = np.sum(band_integrals)
    bins_per_branch = len(seed)
    if split_harmonics:
        # The negative and positive pitch intervals each see their own
        # harmonic. E_B,h starts at half the branch's magnetic energy.
        bins = bins + np.arange(2)[None, :, None]*bins_per_branch
        seed = np.tile(seed/2, 2)
    # W'_eta = seed/volume/gamma_a times the normalized spectral shape.
    # The two harmonic signs divide 2 E_B equally and occupy opposite walls.
    diffusion_per_j = (math.pi*q*field/(2*m*gp*rho*va**2))[:, None, None] * (
        (1-mu*mu)*k*shape(k)/(TUBE_VOLUME*integrals*gamma_a**2))
    if split_harmonics:
        diffusion_per_j *= 2
    dmu = np.diff(centers, axis=2)
    momentum_work = gamma_a*va*p[:, None, None]*dmu*TUBE_VOLUME
    size = initial.size

    def rhs(_, value):
        count = value[:size].reshape(initial.shape)
        wave = seed if frozen else value[size:]
        flux = -diffusion_per_j * wave[bins] * np.diff(clock*count/delta, axis=2) / dmu
        rates = np.diff(np.pad(-flux, ((0,0), (0,0), (1,1))), axis=2)
        wave_rate = np.bincount(bins.ravel(), (-0.5*momentum_work*flux).ravel(),
                                minlength=len(seed))
        return np.r_[rates.ravel(), np.zeros_like(wave_rate) if frozen else wave_rate]

    schedule = (0, duration/3, 2*duration/3, duration)
    y0 = np.r_[initial.ravel(), seed]
    run = solve_ivp(rhs, (0, duration), y0, t_eval=schedule,
                    method="DOP853", rtol=5e-9, atol=4e-12)
    if not run.success:
        raise RuntimeError(run.message)
    final = run.y[:size,-1].reshape(initial.shape)
    waves = run.y[size:]
    # The isolated particles outside both accessible intervals do not change
    # in either arm. They cancel in the first-moment and streaming contrasts.
    lab = (v[:,None,None]*centers+va)/(1+va*v[:,None,None]*centers/C**2)
    streaming = np.sum(lab*(final-initial))
    kinetic = np.sum((final-initial)*centers*gamma_a*va*p[:,None,None])*TUBE_VOLUME
    wave_gain = float(np.sum(waves[:,-1]-seed))
    if np.min(run.y[:size]) < -1e-8 or np.max(abs(np.sum(final-initial, axis=2))) > 1e-9:
        raise RuntimeError("negative counts or lost connected pitch mass")
    if not frozen and abs(kinetic+2*wave_gain) > 5e-9:
        raise RuntimeError("independent first moment and magnetic work disagree")
    initial_rate = rhs(0, y0)[size:]
    result = {"streaming_change_per_m2_s": float(streaming), "magnetic_change_j": wave_gain,
            "min_supported_seed_fraction_remaining": float(np.min(waves[seed>0]/seed[seed>0,None])),
            "max_bin_relative_energy_change": float(np.max(abs(waves[seed>0]/seed[seed>0,None]-1))),
            "initial_total_power_j_per_s": float(2*np.sum(initial_rate)),
            "initial_active_density_per_m3": float(initial.sum()),
            "kinetic_change_j": float(kinetic), "rhs_calls": run.nfev}
    if split_harmonics:
        negative, positive = np.split(waves, 2)
        support = seed[:bins_per_branch] > 0
        combined = negative[support] + positive[support]
        result["max_harmonic_fraction_difference"] = float(np.max(
            abs(negative[support]-positive[support])/combined))
    return result


def matched_mesh(density, duration, step, resolved, damping, frozen):
    """Compute the infinite-count host-batch expectation on a matched grid.

    Independently assemble the edge-aligned graph and solve its forward
    equation with fixed wave weights per host interval. This separates
    expected discretization and splitting bias from finite-cohort effects.
    """
    base = json.loads((HERE / "b6_legacy_fixture.json").read_text())
    slab = json.loads((HERE / "b6_legacy_slab_fixture.json").read_text())
    B = float(base["cell"]["field_t"])
    mass = float(slab["physical_proton"]["mass_kg"])
    charge = float(slab["physical_proton"]["charge_c"])
    rho = float(base["cell"]["number_density_per_m3"])*mass
    alfven = B/math.sqrt(float(base["constants_si"]["mu0_h_per_m"])*rho)
    ga = 1/math.sqrt(1-(alfven/C)**2)
    low, high = map(float, slab["band_per_m"])
    shape = lambda k: (1+(k*float(slab["bendover_m"]))**2)**(-5/6)
    edges = 1e-8*np.exp((np.arange(129)-0.5)*math.log(1e6)/127)
    cuts = np.clip(edges, low, high)
    z, w = np.polynomial.legendre.leggauss(24)
    widths = np.diff(cuts)
    integrals = widths/2*(shape((cuts[:-1]+cuts[1:])[:,None]/2+widths[:,None]*z/2)@w)
    seed = integrals/integrals.sum() if resolved else np.ones(1)
    speeds = 2e6+2e5*(-1+2*(np.arange(16)+0.5)/16)
    radial = speeds**2*np.exp(-1/(1-((speeds-2e6)/2e5)**2))
    radial *= density/radial.sum()
    initial, clock_by_width, lab, kinetic = [], [], [], []
    left, right, bins, conductance_per_j, delta_work = [], [], [], [], []
    omega = charge*B/mass
    sign = -1 if damping else 1
    for speed,count in zip(speeds,radial):
        gp = 1/math.sqrt(1-(speed/C)**2)
        momentum = gp*mass*speed
        a = ga*omega/(gp*speed)
        spectral = np.r_[low, edges[(edges>low)&(edges<high)], high]
        accessible = np.unique(np.clip(a/spectral, 0, 1))
        positive = np.concatenate([np.linspace(l,r,math.ceil((r-l)/0.025)+1)[:-1]
                                   for l,r in zip(accessible[:-1],accessible[1:])] + [accessible[-1:]])
        for pitch in (-positive[::-1],positive):
            dm = np.diff(pitch)
            dual = (np.r_[0,dm]+np.r_[dm,0])/2
            clock = 1/(ga*(1+alfven*speed*pitch/C**2))
            offset = len(initial)
            initial.extend(count*(1+sign*0.2*pitch)*dual/(2*clock))
            clock_by_width.extend(clock/dual)
            lab.extend((speed*pitch+alfven)/(1+alfven*speed*pitch/C**2))
            kinetic.extend(ga*alfven*momentum*pitch*TUBE_VOLUME)
            left.extend(offset+np.arange(len(dm)))
            right.extend(offset+1+np.arange(len(dm)))
            mu = (pitch[1:]+pitch[:-1])/2
            k = a/abs(mu)
            bin_index = np.searchsorted(edges,k,side="right")-1 if resolved else np.zeros(len(dm),int)
            bins.extend(bin_index)
            normalization = integrals[bin_index] if resolved else integrals.sum()
            diffusion = math.pi*omega/(2*gp*rho*alfven**2) * (1-mu**2)*k*shape(k)/(
                ga**2*TUBE_VOLUME*normalization)
            conductance_per_j.extend(diffusion/dm)
            delta_work.extend(-ga*alfven*momentum*TUBE_VOLUME*dm/2)
    count = initial = np.asarray(initial)
    left, right, bins = map(np.asarray,(left,right,bins))
    clock_by_width, conductance_per_j, delta_work = map(np.asarray,
        (clock_by_width,conductance_per_j,delta_work))
    wave = seed.copy()
    for begin in np.arange(0,duration,duration if frozen else step):
        gain = conductance_per_j*wave[bins]
        def rhs(_, state):
            f = clock_by_width*state[:len(initial)]
            flux = gain*(f[left]-f[right])
            counts = np.bincount(right,flux,minlength=len(f))-np.bincount(left,flux,minlength=len(f))
            change = np.bincount(bins,delta_work*flux,minlength=len(wave))
            return np.r_[counts,change]
        stop = min(duration,begin+(duration if frozen else step))
        advanced = solve_ivp(rhs,(begin,stop),np.r_[count,wave],method="DOP853",
                            rtol=5e-9,atol=4e-12,t_eval=[stop])
        if not advanced.success:
            raise RuntimeError(advanced.message)
        count = advanced.y[:len(initial),-1]
        if not frozen:
            wave = advanced.y[len(initial):,-1]
            if np.min(wave)<0:
                raise RuntimeError("matched expectation exhausted a magnetic bin")
    wave_gain = np.sum(wave-seed)
    kinetic_change = np.dot(kinetic,count-initial)
    if not frozen and abs(kinetic_change+2*wave_gain)>5e-9:
        raise RuntimeError("matched mesh failed its independent first-moment ledger")
    return {"streaming_change_per_m2_s":float(np.dot(lab,count-initial)),
            "magnetic_change_j":float(wave_gain),
            "minimum_supported_fraction":float(np.min(wave[seed>0]/seed[seed>0]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--density", type=float, default=250.0)
    parser.add_argument("--duration", type=float, default=2400.0)
    parser.add_argument("--matched-mesh-dt",type=float,
                        help="include the native-grid infinite-count batch expectation at this host step")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.density <= 0 or args.duration <= 0:
        parser.error("density and duration must be positive")
    result = {"scope": "independent host-time sizing, not a linked B9 gate",
              "density_per_m3": args.density, "duration_s": args.duration, "cases": {}}
    for model in ("integrated", "resolved"):
        for sign in ("growth", "damping"):
            rows = []
            for cells, speeds in ((32,12),(64,18),(128,26)):
                coupled, frozen = (calculate(args.density,args.duration,cells,speeds,
                                               model=="resolved",sign=="damping",fix)
                                   for fix in (False,True))
                contrast = coupled["streaming_change_per_m2_s"]-frozen["streaming_change_per_m2_s"]
                rows.append({"pitch_cells_per_side":cells, "speed_nodes":speeds,
                             "coupled":coupled, "frozen":frozen,
                             "streaming_contrast_per_m2_s":contrast})
            harmonic = calculate(args.density,args.duration,128,26,model=="resolved",
                                 sign=="damping",False,split_harmonics=True)
            last = rows[-1]
            harmonic["streaming_difference_from_equal_per_m2_s"] = (
                harmonic["streaming_change_per_m2_s"]-last["coupled"]["streaming_change_per_m2_s"])
            last["separate_harmonic_reference"] = harmonic
            if args.matched_mesh_dt is not None:
                if args.matched_mesh_dt<=0:
                    parser.error("matched-mesh step must be positive")
                live, held = (matched_mesh(args.density,args.duration,args.matched_mesh_dt,
                                           model=="resolved",sign=="damping",fix)
                              for fix in (False,True))
                last["matched_mesh"] = {"host_step_s":args.matched_mesh_dt,"coupled":live,"frozen":held,
                    "streaming_contrast_per_m2_s":live["streaming_change_per_m2_s"]-held["streaming_change_per_m2_s"]}
            result["cases"][model+"-"+sign] = rows
    result["sha256"] = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (Path(__file__), HERE/"b6_legacy_fixture.json",
                                  HERE/"b6_legacy_slab_fixture.json")}
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,sort_keys=True)
        stream.write("\n")
    for name,rows in result["cases"].items():
        last=rows[-1]
        print(name, "contrast", last["streaming_contrast_per_m2_s"],
              "wave change", last["coupled"]["magnetic_change_j"],
              "minimum bin reserve", last["coupled"]["min_supported_seed_fraction_remaining"])


if __name__ == "__main__":
    main()
