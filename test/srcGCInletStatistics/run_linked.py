#!/usr/bin/env python3
"""Capture one-rank static GCV-18 development data through production ECSIM."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import re
import subprocess

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gammainc

from reference import INV_SQRT2PI, Fixture, require, rule, sha256, velocity_cuts


CASES = ("a", "a-prime")
ORDINALS = 1 << 20
# Development checks for prescribed fields in code units. The tolerances
# include binary64 interpolation and accumulation over 16 equal steps.
TRAJECTORY_TOL = 2e-12
RATE_TOL_FRACTION_OF_ENVELOPE = 4e-11
FIELD_ULP_BUDGET = 128


def load(path):
    return json.loads(Path(path).read_text())


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def launch(executable, folder, args):
    (folder/"PT"/"plots").mkdir(parents=True)
    command = ["mpiexec", "-n", "1", str(executable), *map(str, args)]
    env = {"OMP_NUM_THREADS": "1"}
    manifest = {"status": "development", "executable_sha256": sha256(executable), "command": command,
                "environment": env, "ranks": 1}
    try:
        with (folder/"stdout.log").open("w") as out, (folder/"stderr.log").open("w") as err:
            rc = subprocess.run(command, cwd=folder, env={**os.environ, **env}, stdout=out, stderr=err, timeout=180)
        manifest["exit_code"] = rc.returncode
        require(rc.returncode == 0, f"AMPS failed in {folder}")
    finally:
        dump(folder/"run_manifest.json", manifest)


def trace_rows(path):
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    require(rows and rows[-1] == ["END"], f"incomplete linked trace {path}")
    return rows[:-1]


def floats(row):
    result = tuple(float.fromhex(x) for x in row)
    require(all(map(math.isfinite,result)), "non-finite linked trace")
    return result


def metadata(row):
    require(row[0] == "C" and len(row) == 10, "malformed linked trace header")
    h, dt, m, q, envelope = floats(row[4:9])
    return {"case": row[1], "units": row[2], "seed": int(row[3]), "steps": int(row[9]), "h": h, "dt": dt,
            "m": m, "q": q, "spatial_envelope": envelope}


def geometry(rows, f):
    meta = metadata(rows[0])
    require(meta["case"] == f.case and meta["units"] == f.p["units"] and meta["steps"] == f.final_step
            and (meta["h"], meta["dt"], meta["m"], meta["q"]) == (f.h, f.dt, f.m, f.q), "compiled fixture scale mismatch")
    sample = {"case": f.case, "units": f.p["units"], "B_centres": [], "folded_gather_y_bz_dybz": []}
    budget = FIELD_ULP_BUDGET*np.finfo(float).eps
    for row in rows[1:]:
        if row[0] == "B":
            require(int(row[1]) == len(sample["B_centres"]), "missing or unordered raw centre row")
            sample["B_centres"].append(list(floats(row[2:])))
        elif row[0] == "G":
            y, bz, dybz, bx, by, ex, ey, ez, dxbz = floats(row[1:])
            require(abs(bx-f.b_x) <= budget*f.B0 and abs(by) <= budget*f.B0 and abs(dxbz) <= budget*f.B0/f.h and
                    max(abs(ex), abs(ey-f.ey), abs(ez)) <= budget*f.ey, "compiled field is not the stated static fixture")
            sample["folded_gather_y_bz_dybz"].append([y, bz, dybz])
    errors = Fixture(f.p, f.case, sample).check_linked_gather()
    return meta, sample, errors


def parameter_file(f, seed, path):
    values = (f.h,f.dt,f.m,f.q,f.B0,f.b_x,f.b_z0,f.slope,f.ey,f.n,*f.bulk,f.tpar,f.tperp,
              f.w,f.v_max,f.mu_cap,f.plane_x)
    path.write_text("gcv18-static-runtime-v1 "+f.case+" "+" ".join(format(x, ".17g") for x in values)
                    + f" {f.final_step} {seed}\n")


def scale_config(design, observed_mass, observed_q):
    # Same code length, time, velocity and represented-count scales.
    # Rescale B and E by (m/q) so Omega, v_E and D32 stay fixed, and both
    # reservoir temperatures by m so the velocity width stays fixed.
    require(observed_mass > 0 and observed_q < 0 and design["units"] == "NORM", "invalid compiled species scale")
    mass_ratio = observed_mass/design["m"]
    b_ratio = mass_ratio*abs(design["q"]/observed_q)
    p = dict(design, m=observed_mass, q=observed_q)
    for key in ("B0", "Ey"):
        p[key] *= b_ratio
    for key in ("temperature_parallel", "temperature_perpendicular"):
        p[key] *= mass_ratio
    return p


def prepare(executable, design_path, out, build_identity):
    design = load(design_path)
    out.mkdir()
    (out/"design.json").write_bytes(design_path.read_bytes())
    (out/"build-identity.txt").write_bytes(build_identity.read_bytes())
    launch(executable, out/"compiled-units", ["--units"])
    info = re.findall(r"^GCV18_UNITS NORM (\S+) (\S+)$", (out/"compiled-units"/"stdout.log").read_text(), re.M)
    require(len(info) == 1, "missing or ambiguous compiled input units")
    p = scale_config(design, *floats(info[0]))
    dump(out/"resolved-config.json",p)
    centres = {}
    for c in CASES:
        f = Fixture(p,c)
        inp = out/f"gather-{c}.input"
        parameter_file(f, 0, inp)
        folder = out/f"gather-{c}"
        launch(executable, folder, ["--gather", inp])
        rows = trace_rows(folder/"gcv18-static.trace")
        meta, centres[c], errors = geometry(rows, f)
        require(all(row[0] in ("C", "B", "G") for row in rows), "geometry run emitted stochastic data")
        dump(folder/"result.json", {"status": "development", "metadata": meta, "fold_disagreement": errors})
    dump(out/"centres.json",centres)
    seeds = {c: child.generate_state(p["seeds_per_ensemble"], dtype=np.uint64).tolist()
             for c, child in zip(CASES, np.random.SeedSequence(p["production_seed"]).spawn(len(CASES)))}
    dump(out/"seeds.json",seeds)


@lru_cache(maxsize=1)
def normal_rule():
    return leggauss(32)


def local_flux(f, y):
    """Independent v quadrature with the positive-part mu integral solved analytically."""
    B, bx, bz, grad, tau = f.field(y)
    mean = f.bulk[0]*bx+f.bulk[2]*bz
    basic = f.vt*np.arange(-10,11)
    cuts = velocity_cuts(f, [(1,0,0)], np.r_[basic,-f.v_max,f.v_max], B,bx,bz,grad,f.m/f.q*tau)
    n, w = normal_rule()
    v, v_weight = rule(n,w,cuts[:-1],cuts[1:])
    base, _, _ = f.characteristic(y, v, 0)
    upper, _, _ = f.characteristic(y, v, f.mu_cap)
    slope = np.maximum(0, (upper-base)/f.mu_cap)
    lower_mu = np.where(base >= 0, 0, np.divide(-base, slope, where=slope>0, out=np.full_like(base, f.mu_cap)))
    lower_mu = np.clip(lower_mu, 0, f.mu_cap)
    lam = B/f.tperp
    depth = lam*(f.mu_cap-lower_mu)
    # The constant and linear pieces integrate to 1-exp(-depth) and
    # gamma(2,depth)/lambda. gammainc evaluates small depths stably.
    moment = np.exp(-lam*lower_mu)*(np.maximum(0,base+slope*lower_mu)*(-np.expm1(-depth))+
                                    slope/lam*gammainc(2, depth))
    density = f.n*INV_SQRT2PI/f.vt*np.exp(-0.5*((v-mean)/f.vt)**2)
    return float(np.sum(v_weight*density*moment))


def parse_run(rows, f, seed, expected_centres):
    meta, actual_centres, fold_error = geometry(rows, f)
    require(meta["seed"] == seed and actual_centres == expected_centres, "run changed its seed or captured geometry")
    attempts, verdicts, deposits, lost, planes, proposed = {}, {}, {}, {}, {}, {}
    snapshots = {s:{} for s in range(1, f.final_step+1)}
    energy = {}
    largest_rate_error = 0.0
    for row in rows[1:]:
        kind = row[0]
        if kind in ("B","G"):
            continue
        if kind == "R":
            st, el, ordinal = map(int,row[1:4])
            y,z,rate,estimate,draw = floats(row[4:9])
            envelope = meta["spatial_envelope"]
            key = st,el,ordinal
            require(key not in proposed and 0<=st<f.final_step and 0<=el<64 and 0<=ordinal<ORDINALS and
                    el == int(y/f.h)+8*int(z/f.h) and 0<=rate<=envelope and 0<=estimate and 0<draw<1,
                    "invalid sampled face proposal")
            selected = int(row[9])
            require(selected in (0,1) and selected == (draw*envelope<rate), "spatial rate thinning decision changed")
            proposed[key] = (y,z,selected)
            discrepancy = abs(local_flux(f, y)-rate)
            largest_rate_error = max(largest_rate_error,discrepancy/envelope)
        elif kind == "A":
            tag,el,st,ordinal = map(int,row[1:5])
            y,z,time,v,mu,w,wgc = floats(row[5:])
            key = st,el,ordinal
            expected_tag = (2<<62)+(el*f.final_step+st)*ORDINALS+ordinal
            require(tag == expected_tag and tag not in attempts and proposed.pop(key) == (y,z,1) and
                    st*f.dt <= time < (st+1)*f.dt and w==f.w, "crossing identity or sampled point changed")
            B = f.field(y)[0]
            ref_wgc = w*(0.5*f.m*v*v+mu*B)
            require(abs(wgc-ref_wgc) <= FIELD_ULP_BUDGET*np.finfo(float).eps*ref_wgc, "crossing energy uses inconsistent fields")
            attempts[tag] = [tag,y,z,time,v,mu,w]
        elif kind == "V":
            tag,outcome = map(int,row[1:3])
            require(tag not in verdicts and tag in attempts and outcome in (2,4), "duplicate or invalid inlet verdict")
            verdicts[tag] = (outcome,*floats(row[3:]))
        elif kind == "D":
            tag,st,generation = map(int,row[1:4])
            require(tag not in deposits and generation==st+1 and float.fromhex(row[4])==f.w,
                    "invalid first-deposit generation, identifier or effective weight")
            deposits[tag]=st
        elif kind == "S":
            st,tag = map(int,row[1:3])
            require(tag not in snapshots[st], "duplicated resident tag in a step")
            snapshots[st][tag] = [tag,*floats(row[3:])]
        elif kind == "L":
            tag,st,face = map(int,row[1:4])
            require(tag in deposits and tag not in lost and 0<=face<6, "invalid mover loss record")
            lost[tag] = (st,face,*floats(row[4:]))
        elif kind == "P":
            tag = int(row[1])
            require(tag not in planes,"duplicate linked plane record")
            (planes[tag],) = floats(row[2:])
        elif kind == "W":
            st,count = map(int,row[1:3])
            require(st not in energy, "duplicate production deposit diagnostic")
            energy[st] = (count,*floats(row[3:]))
        else:
            raise ValueError(f"unexpected linked record {kind}")
    require(largest_rate_error<=RATE_TOL_FRACTION_OF_ENVELOPE, "independent crossing flux disagrees with Kin::Rate")
    require(all(v[2]==0 for v in proposed.values()) and set(attempts)==set(verdicts), "missing accepted proposal or inlet verdict")
    case_data, metrics = check_characteristics(f, attempts, verdicts, deposits, lost, planes, snapshots, energy)
    case_data["seed"]=seed
    metrics.update(fold_error=fold_error, max_rate_disagreement_divided_by_envelope=largest_rate_error,
                   proposals=len(proposed)+len(attempts))
    return case_data, metrics


def check_characteristics(f, attempts, verdicts, deposits, lost, planes, snapshots, energy):
    accepted = {tag for tag,row in verdicts.items() if row[0]==2}
    immediate = set(attempts)-accepted
    require(accepted==set(deposits) and set(lost)<=accepted, "invalid accepted or first-deposit ledger")
    require(set(energy)==set(snapshots), "missing completed production deposit")
    pos_error = vel_error = energy_error = plane_error = deposit_difference = 0.0
    expected_at_step = {st:set() for st in snapshots}
    expected_plane = {}
    expected_lost = set()
    for tag, (_,y,z,entry,v,mu,w) in attempts.items():
        vx,vz,_ = f.characteristic(y,v,mu)
        require(vx>0 and abs(v)<=f.v_max and 0<=mu<=f.mu_cap, "sample leaves admissible crossing window")
        X0 = np.array([0,y,z])
        V = np.array([vx,0,vz])
        tz = (f.lz-z)/vz if vz>0 else (-z/vz if vz<0 else math.inf)
        life = min(f.lx/vx,tz)
        birth_step = math.floor(entry/f.dt)
        age = (birth_step+1)*f.dt-entry
        expected_accept = age<life
        require(expected_accept == (tag in accepted), "inlet outcome disagrees with independent characteristic")
        if expected_accept:
            require(deposits[tag] == birth_step+1, "accepted tag missed its first deposit")
        actual_end = np.array(verdicts[tag][1:4])
        ref_energy = w*(0.5*f.m*v*v+mu*f.field(y)[0])
        pos_error = max(pos_error,np.max(np.abs(actual_end-X0-age*V))/f.h)
        energy_error = max(energy_error,abs(verdicts[tag][4]-ref_energy)/ref_energy)
        plane_age=f.plane_x/vx
        if plane_age<life and entry+plane_age<f.final_time:
            expected_plane[tag]=entry+plane_age
        if expected_accept and entry+life<f.final_time:
            require(tag in lost and lost[tag][0]==math.floor((entry+life)/f.dt), "mover exit step disagrees with oracle")
            expected_lost.add(tag)
            vel_error=max(vel_error,np.max(np.abs(np.array(lost[tag][5:])-V))/f.vt)
        for st in range(birth_step+1, f.final_step+1):
            here = snapshots[st]
            age_here = st*f.dt-entry
            if age_here>=life:
                break
            expected_at_step[st].add(tag)
            require(tag in here, "missing active characteristic in production snapshot")
            _,xx,yy,zz,active_v,active_mu,B,ex,ez,wt = here[tag]
            B_ref,bx,bz,_,_=f.field(y)
            pos_error=max(pos_error,np.max(np.abs(np.array([xx,yy,zz])-X0-age_here*V))/f.h)
            vel_error=max(vel_error,abs(active_v-v)/f.vt)
            require(active_mu==mu and wt==w and abs(B-B_ref)<=FIELD_ULP_BUDGET*np.finfo(float).eps*B_ref and
                    max(abs(ex-f.ey*bz/B_ref),abs(ez+f.ey*bx/B_ref))<=FIELD_ULP_BUDGET*np.finfo(float).eps*f.ey/B_ref,
                    "resident magnetic moment, weight or field mismatch")
    require(expected_lost==set(lost) and set(expected_plane)==set(planes), "recorded loss or plane population differs from oracle")
    for tag,expected in expected_plane.items():
        plane_error=max(plane_error,abs(planes[tag]-expected)/f.dt)
    for st, here in snapshots.items():
        require(set(here)==expected_at_step[st] and energy[st][0]==len(here), "incomplete completed-deposit state")
        actual, expected=energy[st][1:]
        if expected:
            deposit_difference=max(deposit_difference,abs(actual-expected)/expected)
        else:
            require(actual==0,"empty deposit has nonzero energy")
    require(max(pos_error,vel_error,energy_error,plane_error)<=TRAJECTORY_TOL, "linked characteristic residual exceeds declared bound")
    final = snapshots[f.final_step]
    out = {"attempts":list(attempts.values()), "accepted":sorted(accepted), "immediate_exits":sorted(immediate),
           "first_deposit":sorted(deposits), "later_exits":sorted(lost), "final_residents":sorted(final),
           "snapshots":{str(st):list(snapshots[st].values()) for st in f.p["slab_steps"]},
           "plane_crossings":sorted(planes.items())}
    metrics = {"status":"development_pass", "attempts":len(attempts), "accepted":len(accepted), "later_exits":len(lost),
               "immediate_exits":len(immediate), "first_deposits":len(deposits), "plane_crossings":len(planes),
               "max_position_residual_over_h":float(pos_error), "max_speed_residual_over_vt":float(vel_error),
               "max_crossing_and_owner_energy_residual":float(energy_error), "max_plane_time_residual_over_dt":float(plane_error),
               "max_total_deposit_energy_residual":float(deposit_difference)}
    return out, metrics


def capture(executable,out,jobs):
    cfg_path=out/"resolved-config.json"
    centre_path=out/"centres.json"
    cfg=load(cfg_path)
    require(load(out/"compiled-units"/"run_manifest.json")["executable_sha256"]==sha256(executable),
            "capture must use the executable that supplied the compiled units and geometry")
    centres=load(centre_path)
    seeds=load(out/"seeds.json")
    reference, calibration=load(out/"references.json"),load(out/"calibration.json")
    require(reference["input_sha256"]==calibration["input_sha256"]==sha256(cfg_path) and
            reference["centre_record_sha256"]==sha256(centre_path) and
            calibration["reference_result_sha256"]==sha256(out/"references.json"), "preproduction inputs or cutoffs were changed")
    inputs = [(case,i,seed) for case in CASES for i,seed in enumerate(seeds[case])]
    observed={"input_sha256":sha256(cfg_path), "centre_record_sha256":sha256(centre_path)}
    report={"status":"development", "input_sha256":observed["input_sha256"], "executable_sha256":sha256(executable),
            "calibration_sha256":sha256(out/"calibration.json"), "cases":{}}

    def run(case,i,seed):
        f=Fixture(cfg,case,centres[case])
        folder=out/f"{case}-{i:02d}"
        inp=out/f"{case}-{i:02d}.input"
        parameter_file(f,seed,inp)
        launch(executable,folder,[inp])
        state, metrics=parse_run(trace_rows(folder/"gcv18-static.trace"),f,seed,centres[case])
        dump(folder/"result.json",metrics)
        return case,state,metrics

    for case in CASES:
        observed[case]={"units":cfg["units"],"seeds":[]}
        report["cases"][case]=[]
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        for case,state,metrics in executor.map(lambda args: run(*args),inputs):
            observed[case]["seeds"].append(state)
            report["cases"][case].append(metrics)
    dump(out/"observed.json",observed)
    dump(out/"linked-summary.json",report)


def main():
    ar=argparse.ArgumentParser(description=__doc__)
    ar.add_argument("stage",choices=("prepare","capture"))
    ar.add_argument("executable",type=Path)
    ar.add_argument("output_directory",type=Path)
    ar.add_argument("--design",type=Path)
    ar.add_argument("--build-identity",type=Path)
    ar.add_argument("--jobs",type=int,default=1)
    a=ar.parse_args()
    exe=a.executable.resolve(strict=True)
    out=a.output_directory.resolve()
    if a.stage=="prepare":
        require(a.design and a.build_identity,"prepare requires the design and build identity")
        prepare(exe,a.design.resolve(strict=True),out,a.build_identity.resolve(strict=True))
    else:
        capture(exe,out,a.jobs)


if __name__=="__main__":
    main()
