#!/usr/bin/env python3
"""Run C1/C2 linked guard controls against the declared private full-orbit builds.

Usage: fo_guard_checks.py VARIANT EXECUTABLE NEW_OUTPUT [--ranks 1]
See FullOrbitGuards::Run and FULL_ORBIT_IMPROVEMENT_PROPOSAL.md, Appendix A.
Each subcase starts AMPS in an empty directory. A required refusal must give
the specified message and a nonzero exit. Report setup errors separately from
a completed computation or an accidentally permitted configuration.

The positive 375-point builds select DivEDiscretization=YUXI and
GhostCells=2,2,2. The lapenta375-thin negative deliberately retains one
ghost on each axis. Physical cell widths and the cold loading stay fixed.
"""
import argparse
import json
import hashlib
import os
from pathlib import Path
import subprocess


def cases(variant,ranks):
    # Use separate, freshly configured executables for changes to stencil
    # storage or the legacy callee. The setter/direct assignments below
    # instead exercise the ability to change r between consecutive solves
    # of one AMPS process without a topology change.
    if variant in ("boris", "omitted"):
        mover = "Boris" if variant == "boris" else "force-free"
        return [("startup-mover", ["mover","parallel"],
                 "ECSIM full-orbit mover mismatch: expected Lapenta2017; resolved " + mover + " via legacy")]
    if variant=="lapenta81half":
        return [("deck81-reject-half",["grad-div","initial"],"please set the right divE discretization type in input file!")]
    if variant=="lapenta375-thin":
        return [("one-ghost-rejection",["grad-div","initial"],
                 "ECSIM full-orbit 375-point stencil requires at least two ghost cells on every axis")]
    rows = [("deck-blend",["grad-div","initial"],None)]
    if variant=="lapenta375half":
        rows.extend([("set-375-zero",["grad-div","setter","0"],None),
                     ("direct-375-quarter",["grad-div","next-solve","0.25"],None)])
    if variant=="lapenta375":
        rows.append(("set-375-half",["grad-div","setter","0.5"],None))
    if variant=="lapenta81":
        if ranks>1:
            rows.append(("rank-divergence",["grad-div","rank-divergence","9.094947017729282e-13"],
                         "ECSIM solver configuration disagreement across ranks: corrCoeff"))
        rows.extend([("parallel-impulse",["mover","parallel"],None),
                     ("transverse-rotation",["mover","rotation"],None),
                     ("wrong-E-rejected",["mover","wrong-buffer"],"guard fixture: midpoint velocity mismatch"),
                     ("study-tiny-blend",["grad-div","next-solve","0x1p-40"],None),
                     ("direct-81-half",["grad-div","next-solve","0.5"],"please set the right divE discretization type in input file!")])
        for op in ("setter","rebuild"):
            for key in ("-1","2","nan","inf"):
                rows.append((op+"-"+key,["grad-div",op,key],"the range of ratioDivC2C is [0,1]"))
    return rows


def check(log,code,args,variant,refusal):
    # A typed production refusal must be both a nonzero process exit and
    # the expected diagnostic. For example, an out-of-bounds corner lookup
    # in the thin 375 case cannot certify the new pre-assembly guard.
    if refusal:
        if code and refusal in log:
            return "PASS", "required refusal"
        return ("FAIL","invalid case advanced") if code==0 else ("ERROR","unexpected diagnostic")
    if code:
        return ("FAIL" if "guard fixture: midpoint " in log else "ERROR"), "unexpected AMPS exit"
    if args[0]=="mover":
        # Before returning success the linked adapter compares both species
        # with the analytic impulse/Cayley rotation, and the native Jhat+ME
        # with the particle midpoint current. Requiring a single witness
        # also catches a launcher that successfully ran a different path.
        if log.count("FO_MOVER_V1 ")!=1: return "ERROR", "missing or duplicate mover record"
        return "PASS", "velocity and deposited midpoint current matched"
    from solver_config import cold_expected
    records=[json.loads(s.split(" ",1)[1]) for s in log.splitlines() if s.startswith("ECSIM_SOLVER_CONFIG_V1 ")]
    marker=[s.split() for s in log.splitlines() if s.startswith("FO_GRAD_DIV_V1 ")]
    if len(marker)!=1 or not records: return "ERROR", "missing matrix witness or receipt"
    stencil=375 if "375" in variant else 81
    initial=0.5 if variant=="lapenta375half" else 0.
    values=[initial] if args[1]=="initial" else [initial,float.fromhex(args[2]) if args[2].startswith("0x") else float(args[2])]
    if tuple(map(float,marker[0][1:]))!=(stencil,values[0],values[-1]):
        return "FAIL","stored blend disagrees with requested matrix"
    if len(records)!=len(values): return "ERROR","wrong receipt count"
    expected=[]
    for i,value in enumerate(values):
        # The fixture builds one mesh before the first solve, and leaves its
        # topology fixed. All matrix-coefficient changes occur at epoch 1.
        m=cold_expected("laboratory",1)
        m.update(step=i+1,stencil=stencil,corrCoeff=value)
        expected.append(m)
    return "CHECK_RECEIPTS",expected


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant",choices=("lapenta81","lapenta81half","lapenta375","lapenta375half","lapenta375-thin","boris","omitted"))
    parser.add_argument("amps",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--ranks",type=int,default=1)
    a=parser.parse_args()
    exe=a.amps.resolve(); out=a.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    digest=hashlib.sha256(exe.read_bytes()).hexdigest()
    results=[]
    for name,args,refusal in cases(a.variant,a.ranks):
        case=out/name; case.mkdir()
        cmd=["mpiexec","-n",str(a.ranks),str(exe),"--fo-guard",*args]
        with (case/"run.log").open("w") as f:
            rc=subprocess.run(cmd,cwd=case,stdout=f,stderr=subprocess.STDOUT,
                              env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")).returncode
        log=(case/"run.log").read_text(errors="replace")
        try:
            status,detail=check(log,rc,args,a.variant,refusal)
            if status=="CHECK_RECEIPTS":
                from solver_config import check_receipts
                expected=detail
                check_receipts(case/"run.log",expected)
                if name=="study-tiny-blend":
                    # The physical production range permits 2^-40 on 81
                    # rows. The study requires *exactly* zero at each solve.
                    study=[dict(row,corrCoeff=0.) for row in expected]
                    try:
                        check_receipts(case/"run.log",study)
                    except ValueError as error:
                        if "config_mismatch:corrCoeff" not in str(error):
                            raise
                    else:
                        raise ValueError("tiny nonzero accepted by exact-zero study scorer")
                status,detail="PASS","matrix and production receipts matched"
        except (ValueError,OSError) as error:
            status,detail="ERROR",str(error)
        r=dict(case=name,status=status,detail=detail,executable_sha256=digest,
               command=cmd,returncode=rc,expected_diagnostic=refusal)
        results.append(r)
        (case/"result.json").write_text(json.dumps(r,indent=2)+"\n")
        print(name,status,detail,flush=True)
    (out/"results.json").write_text(json.dumps(results,indent=2)+"\n")
    return int(any(r["status"]!="PASS" for r in results))

if __name__=="__main__":
    raise SystemExit(main())
