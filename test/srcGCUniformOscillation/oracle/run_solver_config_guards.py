"""C3 linked first-solve controls on the strict frozen full-orbit build.

Expected configuration comes from the A.1 case, independently of the deck
parser and emitted line. A run proves the positive control only if a physical
mesh, measured masked-neighbour signal (active arm), and actual solve exist.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

from solver_config import TAG, cold_expected, check_receipts


class FailedControl(Exception):
    """A completed calculation violated the numerical or refusal contract."""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_scorer_controls(directory, record, expected):
    """Replay the actual laboratory receipt with one fault per log.

    In particular, a dt one representable number above the fixture's exact
    1/4 must fail even though its default six-digit printout would agree.
    These control logs are derivatives of the linked run's stdout. They are
    never input to the solver or treated as its numerical output.
    """
    changes = dict(b_location="corner", time_step_mode="species-global",
                   ecsim_assembly="LEGACY", unit_system="SI", relativistic_push=True,
                   coupler="FLUID", spatial_filter="full-periodic",
                   dt=float.fromhex("0x1.0000000000001p-2"))
    cases = [(key, [dict(record, **{key: value})], expected, "config_mismatch:" + key)
             for key, value in changes.items()]
    cases.extend([("wrong-arm", [record], cold_expected("support-normalized", 1), "config_mismatch:estimator"),
                  ("missing", [], expected, "solver receipt count:"),
                  ("duplicate", [record, record], expected, "solver receipt count:")])
    outcomes = {}
    for name, records, wanted, error in cases:
        path = directory / ("fault-" + name + ".log")
        path.write_text("".join(TAG + " " + json.dumps(r) + "\n" for r in records))
        try:
            check_receipts(path, [wanted])
        except ValueError as exc:
            if not str(exc).startswith(error):
                raise ValueError(f"{name} gave an unrelated diagnostic: {exc}") from exc
            outcomes[name] = str(exc)
        else:
            raise FailedControl(f"{name} faulty receipt accepted")
    (directory / "scorer-controls.json").write_text(json.dumps(outcomes, indent=2) + "\n")


def main(exe, out):
    exe=exe.resolve()
    out=out.resolve()
    out.mkdir()
    registry=exe.parent/"build/define-registry.json"
    info=json.loads(registry.read_text())
    if info["input_sha256"]!="0537030bf21801d4b8007200e5f30bc43fb8fc1d14279c948e16e0e014696340":
        raise ValueError("frozen strict deck required")
    rows=[]
    # Keep the source deck identical while switching through the normal
    # driver selector. Each layout must exercise a real production solve.
    # The missing-letter case uses the same executable and positive setup
    # so only the intentional option-name refusal satisfies that control.
    for ranks,arm,variant in [(4,"laboratory","-mixed-equivalent"),(4,"advective","-mixed-conflict"),
                              (1,"laboratory",""),(4,"laboratory",""),
                              (1,"support-normalized",""),(4,"support-normalized",""),
                              (1,"support-normalized","-typo")]:
        case=out/f"{arm}-{ranks}r{variant}"
        case.mkdir()
        expected=cold_expected(arm,1)  # first solve on the fixed physical mesh
        env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
        env.pop("AMPS_SCREEN_CURRENT_ESTIMATOR",None)
        env.pop("AMPS_SCREEN_COMOVING_CURRENT",None)
        env.pop("AMPS_SCREEN_CURRENT_ESTIMATR",None)
        trial=[str(exe),"--fo-charge-advection","taper","moving","2","--first-solve"]
        refusal=None
        if variant.startswith("-mixed"):
            # One MPI world, two groups. Legacy zero leaves the laboratory
            # selection of this frozen deck active. The named group requests
            # either that arm or the genuinely different advective current.
            # Bound a broken collective so it cannot hang the campaign.
            cmd=["timeout","--kill-after=5s","300s","mpiexec","-n","2","env",
                 "AMPS_SCREEN_COMOVING_CURRENT=0",*trial,":","-n","2","env",
                 "AMPS_SCREEN_CURRENT_ESTIMATOR="+arm,*trial]
            if variant=="-mixed-conflict":
                refusal="ECSIM comoving current: configure one agreed mode before the first solve"
        else:
            typo=variant=="-typo"
            env["AMPS_SCREEN_CURRENT_ESTIMATR" if typo else "AMPS_SCREEN_CURRENT_ESTIMATOR"]=arm
            cmd=["mpiexec","-n",str(ranks),*trial]
            if typo:
                refusal="unknown AMPS_SCREEN option AMPS_SCREEN_CURRENT_ESTIMATR"
        (case/"manifest.json").write_text(json.dumps(dict(expected=expected,command=cmd,
            exe_sha256=sha(exe),registry_sha256=sha(registry),intentional_typo=variant=="-typo",
            expected_refusal=refusal),indent=2)+"\n")
        with (case/"stdout.log").open("w") as log:
            rc=subprocess.run(cmd,cwd=case,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
        log=case/"stdout.log"
        lines=log.read_text(errors="replace").splitlines()
        diagnostic=None
        try:
            if variant.startswith("-mixed") and rc in (124,137):
                raise ValueError("mixed-selector collective timed out")
            if refusal:
                if rc==0:
                    raise FailedControl("invalid startup selection accepted")
                if not any(refusal in s for s in lines):
                    raise ValueError("expected specific startup refusal")
                if any(s.startswith(TAG+" ") for s in lines):
                    raise FailedControl("selection refusal was delayed until after solve entry")
            else:
                if rc: raise ValueError(f"MPI exit {rc}")
                record, = check_receipts(log,[expected])
                if variant=="-mixed-equivalent" and "FO_SPARSE_SOLVE_V1 NEW matched" not in lines:
                    raise ValueError("mixed-selector launch did not complete the production solve")
                if ranks==1 and arm=="laboratory":
                    check_scorer_controls(case, record, expected)
                mesh=[s.split() for s in lines if s.startswith("FO_SPARSE_MESH_V1 ")]
                if len(mesh)!=1 or mesh[0][1:6]!=["16384","1","1","1","1"]:
                    raise ValueError("invalid A.1 physical mesh")
                if arm=="support-normalized":
                    # In the dyadic taper the first occupied plane has
                    # F(chi)=1-155/1024. Its contributing particles all have
                    # the same x drift, so F(chi*u_x)/F(chi)=1/16 in NORM.
                    # A zero-filled estimator would keep the factor F(chi).
                    # Find the physical corner across owners to verify the
                    # actual response independently of the printed arm name.
                    matches=[]
                    for table in case.glob("charge-rank-*.tsv"):
                        data=np.loadtxt(table)
                        matches.extend(data[np.all(data[:,:3]==[17,0,0],axis=1)])
                    if len(matches)!=1:
                        raise ValueError("missing A.1 masked-neighbour signal")
                    if matches[0][3]!=1/16 or matches[0][6]!=1-155/1024:
                        raise FailedControl("incorrect A.1 masked-neighbour velocity or support")
            status="PASS"
        except FailedControl as exc:
            diagnostic=str(exc)
            status="FAIL"
        except (ValueError,OSError) as exc:
            diagnostic=str(exc)
            status="ERROR"
        rows.append(dict(case=case.name,exit=rc,status=status,diagnostic=diagnostic))
        (out/"results.json").write_text(json.dumps(rows,indent=2)+"\n")
        print(case.name,status,diagnostic or "",flush=True)
    return int(any(row["status"]!="PASS" for row in rows))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    sys.exit(main(args.executable,args.output))
