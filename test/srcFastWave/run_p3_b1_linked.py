#!/usr/bin/env python3
"""Prepare linked B1 cases and reproducible local MPI commands.

This tool creates run directories, case receipts and a Bash launcher. It
never writes in the AMPS build tree. The launcher records both successful
and failed executions and keeps running the other independent cases.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import shlex


def cases():
    full = product(("uniform","central"),("native","composite"),(1,4),(.125,.0625),
                   ("face","edge","entry"),(1,-1))
    for geometry,method,ranks,dt,path,sign in full:
        name=f"{geometry}-{method}-{ranks}-{dt}-{path}-"+("plus" if sign>0 else "minus")
        yield name,dict(geometry=geometry,method=method,ranks=ranks,dt=dt,path=path,sign=sign,fault="none")
    for method,fault in product(("native","composite"),("cross","hanging","impulse","lift")):
        yield f"{method}-fault-{fault}",dict(geometry="central",method=method,ranks=4,dt=.125,
                                              path="face",sign=1,fault=fault)


def command(executable, folder, case):
    return ["mpirun","-np",str(case["ranks"]),"-x","OMP_NUM_THREADS=1",
            "--wdir",str(folder),"--output-filename",str(folder/"mpi"),
            str(executable),"--fo-b1-pulse",*(str(case[key]) for key in
            ("method","geometry","path","sign","dt","fault"))]


def prepare(out,executable):
    if not executable.is_file():
        raise FileNotFoundError(executable)
    (out/"runs").mkdir(parents=True,exist_ok=True)
    matrix=dict(cases())
    (out/"cases.json").write_text(json.dumps(matrix,indent=2)+"\n")
    launcher=["#!/usr/bin/env bash","set -euo pipefail"]
    for name,case in matrix.items():
        folder=out/"runs"/name
        (folder/"PT/plots").mkdir(parents=True)
        launch=shlex.join(command(executable,folder,case))
        log=shlex.quote(str(folder/"run.log"))
        status=shlex.quote(str(folder/"status"))
        (folder/"command.txt").write_text(launch+"\n")
        launcher.extend(("status=0",f"{launch} > {log} 2>&1 || status=$?",
                         f"printf '%s\\n' \"$status\" > {status}"))
    (out/"run-all.sh").write_text("\n".join(launcher)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("executable",type=Path)
    args=p.parse_args()
    prepare(args.out.resolve(),args.executable.resolve())
