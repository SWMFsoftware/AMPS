#!/usr/bin/env python3
"""Score the linked F2 manufactured PEC hold and prescribed sphere impacts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np

# Deterministic fixture charge allowance in the proposal. The spatial moment
# uses the same relative arithmetic allowance times the physical radius.
CHARGE_TOL = 2e-12
RADIUS = 1.0625
GAP = 5/128
SPEED = 1/4
DT = 1/8


def static_case(folder, patch, fault):
    raw = np.fromfile(folder/"cavity.f64")
    version, ne_raw, nb_raw, amplitude, dt, free = raw[:6]
    ne, nb = int(ne_raw), int(nb_raw)
    if ((version, amplitude, dt) != (1, 2.**-19, 1/8) or ne%3 or nb%3 or
            not np.isfinite(raw).all() or raw.size != 6+nb+9*(ne+nb)):
        raise ValueError("invalid eight-step cavity file")
    lower = raw[6:6+nb].reshape(-1, 3)
    history = raw[6+nb:].reshape(9, ne+nb)
    # Independent physical geometry and electric coefficients. Trilinear
    # face integration gives the uniform centre-potential transpose
    # column with signs given by cube corners. The region supporting this
    # field is clear of the interface and the homogeneous PEC rows.
    fine = (np.all((lower>=4)&(lower<12), axis=1) if patch=="central"
            else np.zeros(len(lower), dtype=bool))
    coords = set()
    offsets = np.array(list(np.ndindex(2, 2, 2)))
    for p, in_fine in zip(lower, fine):
        h = .5 if in_fine else 1.
        for x in p+h*offsets:
            # Half-cell points on patch faces are constrained. Interior
            # refined nodes and coincident coarse points are independent.
            on_patch = patch=="central" and np.all((x>=4)&(x<=12)) and np.any((x==4)|(x==12))
            if not on_patch or np.all(x==np.floor(x)):
                coords.add(tuple(x))
    coords = np.array(sorted(coords))
    at_wall = (coords==0)|(coords==16)
    wall_tangent = np.column_stack([np.any(at_wall[:,np.arange(3)!=d],axis=1) for d in range(3)])
    if ne != coords.size or free != ne-np.count_nonzero(wall_tangent):
        raise ValueError("wrong PEC free-row count")
    reference = np.zeros((len(coords),3))
    h = .5 if patch=="central" else 1.
    support = np.all((coords>=8)&(coords<=8+h),axis=1)
    if support.sum()!=8:
        raise ValueError("wrong manufactured source support")
    reference[support] = amplitude*np.where(coords[support]==8,-1.,1.)
    expected = np.r_[reference.ravel(), np.zeros(nb)]
    discrepancy = np.max(abs(history-expected))/amplitude
    fault_error = dict(present=0., omitted=1., reversed=2.)[fault]
    return dict(passed=bool(discrepancy==fault_error), oracle_discrepancy=float(discrepancy),
                fault=fault, steps=8, cells=len(lower), free=int(free))


def score_impacts(records, patch, ranks, arm):
    if len(records)!=10:
        raise ValueError("expected startup and four pushes, with both species")
    seen = set()
    charge_error = moment_error = tail_error = 0.
    previous = {}
    for row in sorted(records, key=lambda row: int(row["step"])):
        t, q = int(row["step"]), float(row["q"])
        if (row["patch"]!=patch or int(row["ranks"])!=ranks or q not in (-1, 1) or
                not 0<=t<=4 or (t,q) in seen):
            raise ValueError("invalid or repeated impact record")
        seen.add((t,q))
        # For an inward launch x(t) = centre + (R+gap-speed*t) n and
        # t_hit=gap/speed=5/32. The push interval is 1/8. The outgoing
        # electron in the miss arm contributes zero charge and moment.
        incoming = q>0 or arm=="unequal"
        arrived = t>=2 and incoming
        q_ref = q*(.25 if q>0 else .5)
        retained = q_ref*arrived
        normal = np.array([0.,0.,1.]) if q>0 else np.array([0.,.6,.8])
        moment = np.array([float(row[k]) for k in ("mx","my","mz")])
        mobile = np.array([float(row[k]) for k in ("px","py","pz")])
        current = np.array([float(row[k]) for k in ("jx","jy","jz")])
        actual = float(row["charge"])
        if not np.isfinite(np.r_[moment,mobile,current,actual]).all():
            raise ValueError("nonfinite contact ledger")
        if (int(row["live"]),int(row["hits"])) != (1-int(arrived),int(arrived)):
            return dict(passed=False, reason="event time or owner population")
        charge_error = max(charge_error, abs(actual-retained)/abs(q_ref))
        moment_error = max(moment_error, np.max(abs(moment-retained*RADIUS*normal))/(abs(q_ref)*RADIUS))
        velocity = (-SPEED if incoming else SPEED)*normal
        mobile_ref = np.zeros(3) if arrived else q_ref*((RADIUS+GAP)*normal+t*DT*velocity)
        moment_error = max(moment_error,np.max(abs(mobile-mobile_ref))/(abs(q_ref)*RADIUS))
        full = q_ref*velocity*DT if t and (t<=2 or not incoming) else np.zeros(3)
        tail = q_ref*velocity*(2*DT-GAP/SPEED) if t==2 and incoming else np.zeros(3)
        # Each completed push changes the combined mobile and surface
        # dipole by the current integrated along the actual path. The
        # full-step response also includes the untravelled part upon
        # absorption. Use Q*speed*dt as the current-impulse scale.
        total = mobile+moment
        difference = current-(total-previous[q]) if t else current
        previous[q] = total
        tail_error = max(tail_error, np.max(abs(difference-tail))/(abs(q_ref)*SPEED*DT),
                         np.max(abs(current-full))/(abs(q_ref)*SPEED*DT))
    return dict(passed=bool(max(charge_error,moment_error,tail_error)<=CHARGE_TOL),
                charge_error=charge_error,moment_error=moment_error,current_tail_error=tail_error)


def impact_case(log, patch, ranks, arm):
    records = [dict(token.split("=") for token in row.split()[1:])
               for row in log.splitlines() if row.startswith("F2_CONTACT ")]
    result = score_impacts(records, patch, ranks, arm)
    if not result["passed"]:
        return result
    # Keep global charge correct while corrupting the recorded longitude.
    # A correctly paired first moment must detect this even with correct counts.
    planted = [dict(row) for row in records]
    hit = next(row for row in planted if row["hits"]=="1")
    hit["mz"] = str(-float(hit["mz"]))
    if score_impacts(planted, patch, ranks, arm)["passed"]:
        raise ValueError("impact scorer missed the antipodal moment fault")
    planted = [dict(row) for row in records]
    hit = next(row for row in planted if row["q"]=="1" and row["step"]=="2")
    hit["jz"] = str(float(hit["jz"])+2*.25*SPEED*(2*DT-GAP/SPEED))
    if score_impacts(planted, patch, ranks, arm)["passed"]:
        raise ValueError("impact scorer missed the reversed current tail")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--patch",choices=("uniform","central","fine"),required=True)
    p.add_argument("--ranks",type=int,choices=(1,4),required=True)
    p.add_argument("--arm",choices=("present","omitted","reversed","unequal","miss"),required=True)
    a=p.parse_args()
    impact=a.arm in ("unequal","miss")
    if a.patch=="fine" and not impact:
        p.error("uniform fine is a prescribed-impact companion")
    (a.out/"PT/plots").mkdir(parents=True,exist_ok=False)
    env = dict(os.environ,OMP_NUM_THREADS="1", AMPS_CAVITY_SIGN="2", AMPS_CAVITY_PC="volume",
               AMPS_NODAL_B_GATHER="volume", AMPS_CAVITY_STATIC_SOURCE="off" if impact else a.arm,
               AMPS_CAVITY_BODY="absorb" if impact else "off", AMPS_CAVITY_IMPACT=a.arm if impact else "")
    argv = ["mpiexec", "-n", str(a.ranks), str(a.binary.resolve()), f"--nodal-cavity-{a.patch}"]
    result=dict(status="ERROR",command=argv, patch=a.patch, ranks=a.ranks, arm=a.arm,
                executable_sha256=hashlib.sha256(a.binary.read_bytes()).hexdigest())
    try:
        with (a.out/"run.log").open("w") as log:
            subprocess.run(argv,cwd=a.out,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=300)
        metrics = (impact_case((a.out/"run.log").read_text(), a.patch, a.ranks, a.arm) if impact
                   else static_case(a.out,a.patch,a.arm))
        result.update(metrics,status="PASS" if metrics["passed"] else "FAIL")
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        result["reason"]=str(exc)
    (a.out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))
    return int(result["status"]!="PASS")


if __name__=="__main__":
    raise SystemExit(main())
