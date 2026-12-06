#!/usr/bin/env python3
"""Score ECSIM completed-step restart against independent uninterrupted executions.

The checkpoint itself is never an evolved reference. Its own writer is the
exact reload oracle. Full continuous trajectories are used for re-deposition
and subsequent steps, where equivalent MPI sum orders may round differently.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import zlib

import numpy as np

TOL = 2e-11
FIELDS = 1 + 6 + 6 + 2 + 1 + 3 + 243
PACKET = ("AS_RESTART_1 rest 90 1 {steps} 101 0.0015239900142573678 "
          "0.006095960057029471 0.05 0.04237248371256173 0.003459698807672241 0 0 0 0 1\n1 0 0\n")


def run(binary, path, n, steps, args=(), error=None):
    path.mkdir()
    (path / "application-screen.params").write_text(PACKET.format(steps=steps))
    launch = ["mpiexec", "-n", str(n), str(binary), *map(str, args)]
    with (path / "run.log").open("w") as stream:
        result = subprocess.run(launch, cwd=path, stdout=stream, stderr=subprocess.STDOUT,
                                env={**os.environ, "OMP_NUM_THREADS": "1",
                                     "AMPS_SCREEN_FULL_ORBIT": "1",
                                     "AMPS_SCREEN_CURRENT_ESTIMATOR": "laboratory"},
                                timeout=240)
    log = (path / "run.log").read_text()
    if error:
        # AMPS exits via MPI_Abort, except on builds where the AMPS exit
        # hook cleanly finalizes. The precise refusal and no completed step
        # are the discriminators in either case.
        if error not in log or "APP_COMPLETE" in log:
            raise AssertionError(f"{path}: missing {error} or advanced after refusal")
    elif result.returncode or f"APP_COMPLETE {steps}" not in log:
        raise RuntimeError(f"{path}: missing successful completion ({result.returncode})")
    return log


def read(path, kind, step, n):
    width = {"fields": FIELDS, "markers": 10, "rebuilt": 247, "corners": 7}[kind]
    parts = [np.fromfile(path / f"k1-{kind}-{step}-{rank}.bin", dtype=np.float64).reshape(-1,width)
             for rank in range(n)]
    data = np.vstack(parts)
    if not np.isfinite(data).all() or not len(data) or len(np.unique(data[:,0])) != len(data):
        raise RuntimeError(f"invalid {kind} keys/values at step {step}")
    if kind=="corners" and len(data) not in (512,729):
        raise RuntimeError("missing corner owners")
    if kind in ("fields","rebuilt") and len(data) != 512:
        raise RuntimeError("missing centre owners")
    return data[np.argsort(data[:,0])]


def compare(x,y,exact=False):
    if x.shape != y.shape or not np.array_equal(x[:,0],y[:,0]):
        raise AssertionError("state keys changed")
    delta = np.abs(x-y)
    if exact:
        if not np.array_equal(x.view(np.uint64),y.view(np.uint64)):
            raise AssertionError(f"serialized values changed: max {delta.max()}")
    elif np.any(delta > TOL*(1+np.maximum(np.abs(x),np.abs(y)))):
        raise AssertionError(f"evolved state exceeds bound: max {delta.max()}")
    return float(delta.max())


def owner_divergence(corners):
    """D_h sums four positive minus four negative corner components per axis."""
    periodic=len(corners)==512
    side=8 if periodic else 9
    keys=np.arange(512)
    x,y,z=keys%8,(keys//8)%8,keys//64
    result=np.zeros(512)
    for iz in (0,1):
        for iy in (0,1):
            for ix in (0,1):
                ids=(x+ix)%side+side*((y+iy)%side+side*((z+iz)%side))
                result+=.25*(corners[ids,1]*(2*ix-1)+corners[ids,2]*(2*iy-1)+corners[ids,3]*(2*iz-1))
    return result


def trajectory(binary,root,n,split):
    end=2*split
    base=root/f"r{n}-s{split}"
    base.mkdir()
    whole,writer,resume=[base/k for k in ("whole","writer","resume")]
    saved=writer/"checkpoint"
    continuous_log=run(binary,whole,n,end)
    run(binary,writer,n,split,["--ecsim-checkpoint",saved])
    log=run(binary,resume,n,end,["--ecsim-resume",saved])
    def hits(text):
        return {int(t[1]): tuple(map(int,t[2:])) for line in text.splitlines()
                if (t:=line.split()) and t[0]=="K1_HITS"}
    expected_hits=hits(continuous_log)
    if hits(log)!={s: expected_hits[s] for s in range(split,end+1)}:
        raise AssertionError("cumulative physical sphere-hit history changed across restart")
    saved_fields=read(writer,"fields",split,n)
    saved_markers=read(writer,"markers",split,n)
    for kind,old in (("fields",saved_fields),("markers",saved_markers),("corners",read(writer,"corners",split,n))):
        compare(old,read(resume,kind,split,n),exact=True)
    db=float(np.max(np.abs(saved_fields[:,7:10]-saved_fields[:,10:13])))
    drho=float(np.max(np.abs(saved_fields[:,13]-saved_fields[:,14])))
    if min(db,drho)<=1e-12:
        raise AssertionError(f"indistinguishable levels B={db:g} rho={drho:g}")
    rebuilt=read(resume,"rebuilt",split+1,n)
    current_mass=compare(rebuilt,np.column_stack((saved_fields[:,0],saved_fields[:,16:])))
    field_max=particle_max=residual_max=divergence_max=0.
    for step in range(split,end+1):
        f=read(resume,"fields",step,n)
        ref=read(whole,"fields",step,n)
        corners=read(resume,"corners",step,n)
        corner_ref=read(whole,"corners",step,n)
        field_max=max(field_max,compare(f,ref),compare(corners,corner_ref))
        for physical,measured in ((corners,f),(corner_ref,ref)):
            div=owner_divergence(physical)
            diff=abs(measured[:,15]-div)
            if np.any(diff>TOL*(1+abs(div))):
                raise AssertionError("production divergence disagrees with the physical corner stencil")
            divergence_max=max(divergence_max,float(diff.max()))
        m=read(resume,"markers",step,n)
        mref=read(whole,"markers",step,n)
        if not np.array_equal(m[:,:4],mref[:,:4]):
            raise AssertionError("marker identity, owning cell, species or represented weight changed")
        particle_max=max(particle_max,compare(m,mref))
        for gamma in (0.5,0.51):
            d=f[:,15]-ref[:,15]-4*np.pi*((1-gamma)*(f[:,13]-ref[:,13])+gamma*(f[:,14]-ref[:,14]))
            allowed=TOL*(1+np.maximum(abs(f[:,15]),abs(ref[:,15]))+
                         4*np.pi*(1+np.maximum(abs(f[:,13:15]),abs(ref[:,13:15])).max(axis=1)))
            if np.any(abs(d)>allowed):
                raise AssertionError("Gauss residual exceeds propagated bound")
            residual_max=max(residual_max,float(abs(d).max()))
    receipts=[list(map(int,line.split()[1:])) for line in log.splitlines() if line.startswith("K1_SETUP ")]
    if len(receipts)!=n*(end-split+1) or len(read(resume,"markers",end,n))==0:
        raise RuntimeError("incomplete resumed step receipts")
    for step,rank,cur,prev,cold,load,dep,build in receipts:
        if not (0<=rank<n and {cur,prev}=={0,24} and cold==load==0 and dep==build==int(step>split)):
            raise AssertionError("incorrect history/one-time setup counters")
    return dict(status="PASS",split=split,ranks=n,B_level_separation=db,charge_level_separation=drho,
                rebuilt_J_M_max=current_mass,field_max=field_max,particle_max=particle_max,
                residual_max=residual_max,divergence_max=divergence_max,physical_hits=expected_hits[end])


def fault_control(binary,root,fault):
    source=root/"r1-s3"/"writer"/"checkpoint"
    if fault=="rearm-after-first-call":
        run(binary,root/"test-rearm",1,6,["--ecsim-resume",source,"--k1-rearm"],
            "ECSIM_RESTART_INVALID_SETUP_PHASE")
        return
    path=root/("fault-"+fault)
    shutil.copytree(source,path,copy_function=os.link)
    manifest=path/"complete"
    if fault=="missing":
        manifest.unlink()
        expected="ECSIM_RESTART_INVALID_OR_MISSING_DESCRIPTOR"
    elif fault=="generation":
        (path/"fields").unlink()
        os.link(root/"r1-s4"/"writer"/"checkpoint"/"fields",path/"fields")
        expected="ECSIM_RESTART_GENERATION_MISMATCH"
    else:
        data=bytearray(manifest.read_bytes())
        # Word 5 encodes the logical slot. Keep both CRCs self-consistent,
        # so the fault tests field roles rather than the file checksum.
        struct.pack_into("<Q",data,64+5*8,0 if fault=="reverse-slot" else 3)
        struct.pack_into("<I",data,48,zlib.crc32(data[64:]))
        struct.pack_into("<I",data,52,zlib.crc32(data[:52]))
        manifest.unlink()
        manifest.write_bytes(data)
        expected=None if fault=="reverse-slot" else "ECSIM_RESTART_INCOMPATIBLE_DESCRIPTOR"
    sub=root/("test-"+fault)
    run(binary,sub,1,6,["--ecsim-resume",path],expected)
    if not expected:
        original=read(source.parent,"fields",3,1)
        broken=read(sub,"fields",3,1)
        if np.array_equal(original[:,7:10],broken[:,7:10]) or not np.array_equal(original[:,7:10],broken[:,10:13]):
            raise AssertionError("swapped selector fault escaped logical B comparison")


def layout_check(binary,root):
    # Compare the same continuous initial-value problem across decompositions.
    # OFF/ON restart equivalence within one layout alone could preserve a
    # rank-dependent force law. The optional legacy arm reproduces the
    # original loss of an updated electric corner during block exchange.
    arms={n:root/f"r{n}-s3"/"whole" for n in (1,4)}
    bounded=len(read(arms[1],"corners",0,1))==729
    maxima={"field":0.,"marker":0.}
    for step in range(7):
        for kind in ("fields","corners","markers"):
            target="marker" if kind=="markers" else "field"
            v=compare(read(arms[1],kind,step,1),read(arms[4],kind,step,4))
            maxima[target]=max(maxima[target],v)
    if bounded:
        def hits(path):
            return [line for line in (path/"run.log").read_text().splitlines() if line.startswith("K1_HITS ")]
        if hits(arms[1])!=hits(arms[4]):
            raise AssertionError("bounded collection differs across MPI layouts")
        legacy=root/"legacy-r4"
        run(binary,legacy,4,6,["--legacy-bounded-exchange"])
        witness={}
        for label,path in (("one",arms[1]),("owner",arms[4]),("legacy",legacy)):
            lines=[l.split() for l in (path/"run.log").read_text().splitlines() if l.startswith("K1_E_OWNER ")]
            witness[label]={t[2]:float(t[3]) for t in lines}
            if set(witness[label])!={"pre-exchange","post-exchange"}:
                raise RuntimeError("missing bounded publication witness")
        exact=witness["one"]["pre-exchange"]
        if abs(witness["legacy"]["pre-exchange"]-exact)>TOL or abs(witness["legacy"]["post-exchange"]-exact)<1e-4:
            raise AssertionError("legacy control did not isolate the E overwrite")
        if any(abs(t-exact)>TOL for t in witness["owner"].values()):
            raise AssertionError("owner publication overwrote the updated corner")
        maxima.update(witness=witness,legacy_hits=hits(legacy),owner_hits=hits(arms[4]))
    return dict(status="PASS",**maxima)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    exe=args.binary.resolve()
    root=args.output.resolve()
    root.mkdir()
    cases=[]
    for n in (1,4):
        for split in (3,4):
            try:
                result=trajectory(exe,root,n,split)
            except (AssertionError,RuntimeError,OSError,ValueError,subprocess.TimeoutExpired) as error:
                result=dict(ranks=n,split=split,status="FAIL" if isinstance(error,AssertionError) else "ERROR",
                            reason=str(error))
            cases.append(result)
            print(result,flush=True)
    faults={}
    if all(c["status"]=="PASS" for c in cases if c["ranks"]==1):
        for name in ("missing","generation","invalid-slot","reverse-slot","rearm-after-first-call"):
            try:
                fault_control(exe,root,name)
                faults[name]="PASS"
            except (AssertionError,RuntimeError,OSError,ValueError,subprocess.TimeoutExpired) as error:
                faults[name]=dict(status="FAIL" if isinstance(error,AssertionError) else "ERROR",reason=str(error))
    layouts={"status":"SKIPPED"}
    if all(c["status"]=="PASS" for c in cases):
        try:
            layouts=layout_check(exe,root)
        except (AssertionError,ValueError,RuntimeError,OSError,subprocess.TimeoutExpired) as error:
            layouts=dict(status="FAIL" if isinstance(error,AssertionError) else "ERROR",reason=str(error))
    (root/"summary.json").write_text(json.dumps(dict(cases=cases,faults=faults,layout_equivalence=layouts,
        executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest()),indent=2)+"\n")
    return int(not all(c["status"]=="PASS" for c in cases) or (len(faults)!=5 or any(status!="PASS" for status in faults.values())) or layouts["status"]!="PASS")


if __name__=="__main__":
    raise SystemExit(main())
