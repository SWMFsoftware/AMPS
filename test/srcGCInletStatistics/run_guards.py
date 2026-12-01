#!/usr/bin/env python3
"""Linked B-9 and B-10 controls with exact topology and error outcomes."""

import argparse
from fractions import Fraction
import hashlib
import json
import struct
import os
from pathlib import Path
import subprocess


def nextafter_positive(x, toward):
    bits = struct.unpack("!Q", struct.pack("!d", x))[0]
    return struct.unpack("!d", struct.pack("!Q", bits + (1 if toward>x else -1)))[0]


GEOMETRY = {
    "upper-face": (7.5, 256, -1/512, 1/256),
    "upper-in": (nextafter_positive(7.5, 0), 256, -1/512, 1/256),
    "upper-out": (nextafter_positive(7.5, 8), 256, -1/512, 1/256),
    "upper-rounded-in": (7.5, nextafter_positive(256, 0), -1/512, 1/256),
    "lower-face": (0.5, 256, 1/512, 1/256),
    "lower-in": (nextafter_positive(0.5, 1), 256, 1/512, 1/256),
    "lower-out": (nextafter_positive(0.5, 0), 256, 1/512, 1/256),
    "upper-tangent": (8, 256, 0, 1/256),
    "lower-tangent": (0, 256, 0, 1/256),
    "edge-out": (7.5, 256, -1/512, 1/16),
    "lookup-roundoff": (nextafter_positive(3.5, 0), 256, -1/512, 1/256),
}
STATIC_ERRORS = {kind: "StaticReservoirLevelMismatch" for kind in ("static-start", "static-level-step", "static-b-step")}
STATIC_ERRORS["static-driven-step"] = "StaticReservoirFieldChanged"
COUPLED_ERRORS = {"fd-policy": "HomogeneousReservoirRequiresFD", "fd-field-start": "HomogeneousReservoirMagneticMismatch",
                  "fd-field-step": "HomogeneousReservoirMagneticMismatch"}


def run(executable, folder, ranks, arguments, env):
    (folder/"PT"/"plots").mkdir(parents=True)
    command=["mpiexec", "-n", str(ranks), str(executable), *map(str,arguments)]
    environment={"OMP_NUM_THREADS":"1", **env}
    with (folder/"stdout.log").open("w") as out, (folder/"stderr.log").open("w") as err:
        rc = subprocess.run(command, cwd=folder, env={**os.environ, **environment}, stdout=out, stderr=err, timeout=90).returncode
    manifest={"command":command, "environment":environment, "returncode":rc,
              "executable_sha256":hashlib.sha256(executable.read_bytes()).hexdigest()}
    (folder/"run_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    trace_files=list(folder.glob("gcv18-*.trace"))
    rows=[line.split() for p in trace_files for line in p.read_text().splitlines()]
    logs="\n".join(path.read_text(errors="replace") for path in
                   (folder/"stdout.log",folder/"stderr.log",folder/"PT"/"amps_error.log") if path.exists())
    return rc, rows, logs


def event(rows, prefix):
    return [row for row in rows if row and row[0] == prefix]


def check_exit_geometry(rows, case):
    z, age, ey, v = GEOMETRY[case]
    # A uniform B=(1,0,0) gives Vx=v and Vz=-Ey. Classify the exact
    # rational endpoints even when their rounded binary64 values equal a wall.
    x = Fraction(age)*Fraction(v)
    z_end = Fraction(z)-Fraction(age)*Fraction(ey)
    lo, hi = (-4,4) if case=="lookup-roundoff" else (0,8)
    inside = x<16 and (lo<z_end<hi or (z_end==lo and ey<=0))
    crossing, verdict, first = (event(rows,k) for k in ("A","V","D"))
    assert len(crossing)==len(verdict)==1 and len(first)==int(inside), (case, "counts")
    tag=crossing[0][1]
    assert verdict[0][1]==tag and int(verdict[0][2])==(2 if inside else 4), (case, "verdict", verdict)
    target=float(z_end)
    if inside and target==hi:
        target=nextafter_positive(target,lo)
    actual=float.fromhex(verdict[0][5])
    assert actual==target, (case, "stored z", actual.hex(),target.hex())
    if inside:
        assert first[0][1]==tag and int(first[0][2])==1, (case,"first deposit")
    return {"status":"PASS", "inside":inside, "stored_z":actual.hex(), "first_deposits":len(first)}


def check_stop(rc, rows, logs, reason, direct):
    assert rc!=0 and f"GC inlet {reason}" in logs, (reason, rc, logs[-800:])
    for key in (("A","V","D") if direct else ("I","D")):
        assert not event(rows,key), (reason, "marker pipeline started", key)
    return {"status":"PASS", "typed_error":reason}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("statistics_executable",type=Path)
    p.add_argument("routing_norm",type=Path)
    p.add_argument("routing_si",type=Path)
    p.add_argument("static_input",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    out=a.output.resolve()
    se=a.statistics_executable.resolve(strict=True)
    inp=a.static_input.resolve(strict=True)
    result={}
    for case in (*GEOMETRY,*STATIC_ERRORS):
        rc,rows,logs=run(se,out/case,1,["--guard",inp,case],{})
        if case in GEOMETRY:
            assert rc==0 and event(rows,"END"), (case,rc,logs[-800:])
            result[case]=check_exit_geometry(rows,case)
        else:
            result[case]=check_stop(rc,rows,logs,STATIC_ERRORS[case],True)
    for units,exe in (("NORM",a.routing_norm),("SI",a.routing_si)):
        exe=exe.resolve(strict=True)
        for case,reason in COUPLED_ERRORS.items():
            key=f"{units}-{case}"
            rc,rows,logs=run(exe,out/key,1,[],{"GCV18_CASE":"local","GCV18_SCOPE_FAULT":case})
            result[key]=check_stop(rc,rows,logs,reason,False)
        key=f"{units}-remote-adjacent"
        rc,rows,logs=run(exe,out/key,4,[],{"GCV18_CASE":"synchronized","GCV18_ADJACENT_ENDPOINT":"1"})
        assert rc==0, (key,logs[-800:])
        events=event(rows,"I")
        assert sorted(int(row[4]) for row in events)==[0,1,2], (key,events)
        deposits=event(rows,"D")
        assert len(deposits)==1 and len(event(rows,"P"))==1, (key,"missing unique owner deposit or first push")
        result[key]={"status":"PASS", "deposits":1, "crossings":1, "sender_diagnostics":1}
    (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"{len(result)} linked inlet guard controls PASS")


if __name__=="__main__":
    main()
