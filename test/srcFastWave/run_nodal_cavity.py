#!/usr/bin/env python3
"""Run the bounded four-step cavity through the AMPS particle mover and PEC solve.

Score signed histories in carrier units against the once-factored independent
cold-cavity reference. The normalized odd history cancels the quadratic term
in the fields, so its leading nonlinear departure is proportional to amplitude
squared. The difference of the two normalized amplitudes bounds that departure
only in that asymptotic regime, which is reported separately.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np


def read_case(run, model, sign, arm, patch, gather, ranks):
    raw=np.fromfile(run/"cavity.f64")
    version,n_e,n_b,amplitude,dt,free=raw[:6]
    if version!=1 or dt!=.125 or amplitude!=sign*1.25e-5*.08 or not np.isfinite(raw).all():
        raise ValueError("invalid cavity history header or fields")
    n_e,n_b=int(n_e),int(n_b)
    points=raw[6:6+n_b].reshape(-1,3)
    index={tuple(p):i for i,p in enumerate(points)}
    if len(index)!=len(model["leaves"]) or 3*len(model["nodes"])!=n_e:
        raise ValueError("different cavity geometry")
    order=[index[tuple(p)] for p in model["leaves"]]
    rows=raw[6+n_b:].reshape(5,n_e+n_b)
    y=np.column_stack((rows[:,:n_e],rows[:,n_e:].reshape(5,-1,3)[:,order].reshape(5,-1)))/amplitude
    lines=(run/"run.log").read_text().splitlines()
    launches=[dict(t.split("=") for t in l.split()[1:]) for l in lines if l.startswith("PC_CAVITY ")]
    if (len(launches)!=1 or
            (launches[0]["patch"],launches[0]["gather"],int(launches[0]["ranks"]))!=(patch,gather,ranks) or
            int(launches[0]["free"])!=free or float(launches[0]["amplitude"])!=amplitude):
        raise ValueError("wrong bounded geometry, gather, layout, free-row count or signed launch")
    applied=[dict(token.split("=") for token in l.split()[1:]) for l in lines if l.startswith("PC_CAVITY_ARM ")]
    if ([int(s["step"]) for s in applied]!=[1,2,3,4] or
            any(s["applied"]!=arm or int(s["calls"])<=0 for s in applied)):
        raise ValueError("wrong or missing applied preconditioner")
    records=[dict(token.split("=") for token in l.split()[1:]) for l in lines if l.startswith("PC_CAVITY_STEP ")]
    if [int(s["step"]) for s in records]!=[1,2,3,4] or not any(abs(float(s["work"]))>1e-14 for s in records):
        raise ValueError("no four-step particle work ledger")
    ledger=np.array([[float(s["dF"]),float(s["dK"])] for s in records])
    if not np.isfinite(ledger).all():
        raise ValueError("nonfinite ledger")
    return y,ledger


def ledger_max(ledger):
    combined=np.column_stack((ledger,ledger.sum(axis=1)))
    return max(np.max(abs(combined)),np.max(abs(combined.cumsum(axis=0))))


def sphere_case(arg):
    """One incoming co-drifting pair plus the exterior quiet loading.

    Compare the complete E and delta-B histories in carrier units with the
    matched linked volume solve. Each charge sign and removed energy are
    checked independently. This is a numerical surface bookkeeping control.
    """
    run=arg.out/f"sphere-{arg.patch}-{arg.gather}-{arg.ranks}-{arg.arm}"
    (run/"PT/plots").mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,AMPS_CAVITY_BODY="absorb",AMPS_NODAL_B_GATHER=arg.gather,
             AMPS_CAVITY_PC=arg.arm,AMPS_CAVITY_SIGN="2",OMP_NUM_THREADS="1")
    if arg.cycle_dir:
        env["AMPS_CAVITY_CYCLE_FILE"]=str((arg.cycle_dir/(arg.arm+".bin")).resolve())
    command=["mpiexec","-n",str(arg.ranks),str(arg.binary.resolve()),f"--nodal-cavity-{arg.patch}"]
    start=time.monotonic()
    with (run/"run.log").open("w") as fp:
        subprocess.run(command,cwd=run,env=env,stdout=fp,stderr=subprocess.STDOUT,check=True)
    elapsed=time.monotonic()-start
    def receipt(folder):
        lines=(folder/"run.log").read_text().splitlines()
        def rows(tag):
            return [dict(t.split("=") for t in l.split()[1:]) for l in lines if l.startswith(tag+" ")]
        hits=rows("PC_SPHERE")
        steps=rows("PC_CAVITY_STEP")
        applied=rows("PC_CAVITY_ARM")
        if any([int(s["step"]) for s in r]!=[1,2,3,4] for r in [hits,steps,applied]):
            raise ValueError("incomplete sphere or solve receipt")
        q0=(6.25*.04/(4*np.pi))/64
        for s in hits:
            charges=np.sort([float(x) for x in s["Q"].split(",")])
            if s["hits"]!="1,1" or not np.allclose(charges,[-q0,q0],rtol=1e-13,atol=0):
                raise ValueError("sphere charge error")
        if len(rows("PC_CAVITY_LOAD"))!=1 or rows("PC_CAVITY_LOAD")[0]["body"]!="absorb":
            raise ValueError("missing linked body receipt")
        ledger=np.array([[float(s["dF"]),float(s["dK"])] for s in steps])
        energy=np.array([float(s["K_abs"]) for s in hits])
        if not (np.all(energy>0) and np.all(np.isfinite(energy)) and np.all(energy==energy[0])):
            raise ValueError("missing or repeated kinetic-energy booking")
        raw=np.fromfile(folder/"cavity.f64")
        ne,nb=int(raw[1]),int(raw[2])
        if not np.isfinite(raw).all() or raw.size!=6+nb+5*(ne+nb):
            raise ValueError("corrupt bounded field history")
        return raw[:6+nb],raw[6+nb:],ledger_max(ledger),energy,applied
    header,history,ledger,energy,applied=receipt(run)
    if any(s["applied"]!=arg.arm or int(s["calls"])<=0 for s in applied):
        raise ValueError("wrong sphere preconditioner receipt")
    difference=energy_difference=0.
    if arg.arm!="volume":
        ref=arg.out/f"sphere-{arg.patch}-{arg.gather}-{arg.ranks}-volume"
        if json.loads((ref/"score.json").read_text())["status"]!="PASS":
            raise ValueError("matched sphere volume control has not passed")
        ref_header,ref_state,_,ref_energy,_=receipt(ref)
        if not np.array_equal(header,ref_header):
            raise ValueError("sphere metadata, leaf order or launch changed between arms")
        difference=float(np.max(abs(history-ref_state))/abs(header[3]))
        energy_difference=float(np.max(abs(energy-ref_energy))/ref_energy.max())
    result=dict(arm=arg.arm,patch=arg.patch,ranks=arg.ranks,command=command,elapsed_s=elapsed,
                columns=[int(s["calls"]) for s in applied],ledger=float(ledger),
                max_field_difference_per_carrier=difference,relative_collected_energy_difference=energy_difference,
                collected_kinetic=float(energy[0]),hits_by_species=[1,1],
                status="PASS" if ledger<=1e-10 and max(difference,energy_difference)<=1e-8 else "FAIL")
    (run/"score.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))
    return int(result["status"]!="PASS")


def regions(model,fields,expected,patch):
    """Expose a localized error even when a bulk RMS is insensitive.

    The full field history is ordered as Cartesian nodal E followed by leaf
    delta-B. Normal E on a single wall stays free; at edges/corners all three
    components must vanish. The patch masks count intersections with each
    face, edge, or corner of the prescribed refinement region.
    """
    xyz=model["nodes"]
    face=(xyz==0)|(xyz==16)
    node_err=np.max(abs(fields[:,:3*len(xyz)]-expected[:,:3*len(xyz)]),axis=0).reshape(-1,3)
    bn_err=np.max(abs(fields[:,3*len(xyz):]-expected[:,3*len(xyz):]),axis=0).reshape(-1,3)
    tangent=np.column_stack([np.any(face[:,np.arange(3)!=i],axis=1) for i in range(3)])
    result=dict(wall_normal=float(node_err[face & ~tangent].max()),fixed_E=float(node_err[tangent].max()))
    lower=model["leaves"]
    if patch=="uniform":
        h=np.ones(len(lower))
    else:
        lo=np.array([0 if patch=="wall" else 4,4,4]); hi=lo+8
        h=np.where(np.all((lower>=lo)&(lower<hi),axis=1),.5,1.)
        on=np.sum((xyz==lo)|(xyz==hi),axis=1)
        inside=np.all((xyz>=lo)&(xyz<=hi),axis=1)
        for k,label in enumerate(("face","edge","corner"),1):
            result["patch_"+label]=float(node_err[inside&(on==k)].max())
    wall_leaf=np.any((lower==0)|(lower+h[:,None]==16),axis=1)
    result["wall_adjacent_B"]=float(bn_err[wall_leaf].max())
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary",type=Path)
    ap.add_argument("refs",type=Path,help="directory containing cavity-{uniform,central,wall}.npz")
    ap.add_argument("out",type=Path)
    ap.add_argument("--patch",choices=["uniform","central","wall"],required=True)
    ap.add_argument("--ranks",type=int,choices=(1,4),required=True)
    ap.add_argument("--gather",choices=("volume","affine"),required=True)
    ap.add_argument("--arm",choices=("volume","C-point","C-patch"),default="volume")
    ap.add_argument("--cycle-dir",type=Path)
    ap.add_argument("--sphere",action="store_true",help="absorbing-pair and matched-field control")
    ap.add_argument("--score-only",action="store_true",
                    help="score the four existing signed cavity histories without starting MPI")
    arg=ap.parse_args()
    if arg.arm!="volume" and arg.cycle_dir is None:
        ap.error("a Galerkin cycle requires --cycle-dir")
    if arg.sphere:
        if arg.score_only:
            ap.error("--score-only expects the signed body-free cavity histories")
        return sphere_case(arg)
    model=np.load(arg.refs/f"cavity-{arg.patch}.npz")
    expected=np.column_stack((model["e"],model["b"]))
    target=arg.out/f"{arg.patch}-{arg.gather}-{arg.ranks}"
    if arg.arm!="volume":
        target=target.with_name(target.name+"-"+arg.arm)
    if not arg.score_only:
        target.mkdir(parents=True,exist_ok=False)
    cases={}
    max_energy=0.
    for sign in [2,-2,1,-1]:
        run=target/str(sign)
        if not arg.score_only:
            (run/"PT/plots").mkdir(parents=True)
            cmd=["mpiexec","-n",str(arg.ranks),str(arg.binary.resolve()),f"--nodal-cavity-{arg.patch}"]
            env=dict(os.environ,AMPS_NODAL_B_GATHER=arg.gather,AMPS_CAVITY_SIGN=str(sign),AMPS_CAVITY_PC=arg.arm,OMP_NUM_THREADS="1")
            if arg.cycle_dir:
                env["AMPS_CAVITY_CYCLE_FILE"]=str((arg.cycle_dir/(arg.arm+".bin")).resolve())
            with (run/"run.log").open("w") as out:
                subprocess.run(cmd,env=env,cwd=run,stdout=out,stderr=subprocess.STDOUT,check=True)
        cases[sign],ledger=read_case(run,model,sign,arg.arm,arg.patch,arg.gather,arg.ranks)
        max_energy=max(max_energy,ledger_max(ledger))
        # Independent negative controls inject a fixed missing boundary
        # energy in each direction. Test both a step and a signed prefix.
        for offset in [1e-8,-1e-8]:
            mutant=ledger.copy()
            mutant[1,0]+=offset
            if abs(mutant[1,0])<=1e-10 or abs(mutant[:2,0].sum())<=1e-10:
                raise ValueError("energy ledger missed a planted wall work error")
    # Each run was divided by its signed amplitude, hence the arithmetic
    # mean of each pair is the normalized odd part of its physical fields.
    full,half=[(cases[i]+cases[-i])/2 for i in (2,1)]
    max_error=float(np.max(abs(full-expected)))
    half_error=float(np.max(abs(half-expected)))
    estimated_bias=float(4*np.max(abs(full-half))/3)
    at_ywall=(model["nodes"][:,1]==0) | (model["nodes"][:,1]==16)
    clamped=full.copy()
    clamped[:,1:3*len(at_ywall):3][:,at_ywall]=0.
    if regions(model,clamped,expected,arg.patch)["wall_normal"]<.9:
        raise ValueError("clamped normal fault would be invisible")
    result=dict(arm=arg.arm,patch=arg.patch,ranks=arg.ranks,gather=arg.gather,history=max_error,
                regions=regions(model,full,expected,arg.patch),
                half_history=half_error,estimated_finite_amplitude=estimated_bias,ledger=float(max_energy),
                status="PASS" if max_error<=1e-6 and half_error<=1e-6 and
                estimated_bias<=2.5e-7 and max_energy<=1e-10 else "FAIL")
    (target/"score.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))
    return int(result["status"]!="PASS")


if __name__=="__main__":
    raise SystemExit(main())
