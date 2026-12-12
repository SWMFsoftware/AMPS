#!/usr/bin/env python3
"""Compare both sphere geometries through Lapenta2017, MPI and a material file."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
from itertools import product

DT = 1/8
CENTRE = [8.125, 7.875, 4.125]
RADIUS = 1.0625
TOL = 2e-13


def expected(path, policy, geometry):
    # Use explicit launch coordinates and the closed-form line/sphere
    # quadratic for the first-contact reference. For the endpoint path
    # the launch cell type was frozen by the physical coordinates:
    # chord and shallow endpoints are outside the staircase, oblique
    # ends in a cell with interior centre.
    launch_data = {
        "chord": ([-15/256, 0., RADIUS-1/1024], [15/16, 0., 0.]),
        "shallow": ([0., 0., RADIUS+1/32], [0., 0., -.5]),
        "oblique": ([0., 0., -RADIUS-1/32], [.25, 0., .5]),
    }
    x, v = launch_data[path]
    end = [p+DT*u for p,u in zip(x,v)]
    if policy=="absorb":
        deleted = geometry=="trajectory" or path=="oblique"
        return [] if deleted else [c+y for c,y in zip(CENTRE,end)]+v
    if geometry=="endpoint":
        if path!="chord":
            r = math.sqrt(math.fsum(y*y for y in end))
            n = [y/r for y in end]
            end = [(2*RADIUS-r)*a for a in n]
            vn = math.fsum(a*u for a,u in zip(n,v))
            v = [u-2*min(vn,0.)*a for u,a in zip(v,n)]
    else:
        a = math.fsum(u*u for u in v)
        b = math.fsum(y*u for y,u in zip(x,v))
        c = math.fsum(y*y for y in x)-RADIUS**2
        hit_time = (-b-math.sqrt(b*b-a*c))/a
        cross = [p+hit_time*u for p,u in zip(x,v)]
        n = [y/RADIUS for y in cross]
        vn = math.fsum(u*y for u,y in zip(v,n))
        v = [u-2*vn*y for u,y in zip(v,n)]
        end = [y+(DT-hit_time)*u for y,u in zip(cross,v)]
    return [c+y for c,y in zip(CENTRE,end)]+v


def launch(binary, folder, ranks, policy, geometry, path):
    (folder/"PT/plots").mkdir(parents=True,exist_ok=False)
    material = folder/"sphere.in"
    # Omit the trajectory key so those cases exercise the default. The
    # two families are otherwise launched with the same geometry, data
    # and integration schedule.
    key = "  particle_geometry = endpoint\n" if geometry=="endpoint" else ""
    material.write_text(f"#begin material: sphere\n  particle_boundary = {policy}\n{key}#end material\n")
    env = dict(os.environ,OMP_NUM_THREADS="1", AMPS_CAVITY_BODY="absorb",
               AMPS_CAVITY_IMPACT="", AMPS_CAVITY_SPHERE_MATERIAL=str(material.resolve()),
               AMPS_CAVITY_SPHERE_PATH=path)
    cmd = ["mpiexec","-n",str(ranks),str(binary),"--nodal-cavity-central"]
    with (folder/"run.log").open("w") as log:
        proc = subprocess.run(cmd,cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=180)
    return proc.returncode,(folder/"run.log").read_text(),cmd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("out", type=Path)
    args=p.parse_args()
    binary=args.binary.resolve()
    args.out.mkdir(parents=True,exist_ok=False)
    summary={}
    for ranks, policy, geometry, path in product((1,4),("absorb","reflect"),("trajectory","endpoint"),
                                                  ("chord","shallow","oblique")):
        name=f"{ranks}-{policy}-{geometry}-{path}"
        code, log, cmd=launch(binary,args.out/name,ranks,policy,geometry,path)
        rows=[line.split()[1:] for line in log.splitlines() if line.startswith("SPHERE_GEOMETRY ")]
        if code or len(rows)!=1 or rows[0][:3]!=[policy,geometry,str(ranks)]:
            summary[name]=dict(status="ERROR",returncode=code,command=cmd)
            continue
        row=rows[0]
        ref=expected(path,policy,geometry)
        error=max((abs(float(a)-b) for a,b in zip(row[4:],ref)),default=0.)
        passed=len(row)==10 and int(row[3])==bool(ref) and math.isfinite(error) and error<=TOL
        summary[name]=dict(status="PASS" if passed else "FAIL",max_error=error,expected=ref,
                           observed=list(map(float,row[4:])),live=int(row[3]),command=cmd)
    name="refuse-endpoint-ambipolar"
    code, log, cmd=launch(binary,args.out/name,4,"ambipolar","endpoint","oblique")
    refused=code!=0 and "endpoint ambipolar needs a separate cell-budget implementation" in log
    summary[name]=dict(status="PASS" if refused else "FAIL",command=cmd)
    counts={status:sum(row["status"]==status for row in summary.values()) for status in ("PASS","FAIL","ERROR")}
    result=dict(binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),counts=counts,cases=summary)
    (args.out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(counts)
    return int(counts["FAIL"]+counts["ERROR"]!=0)


if __name__=="__main__":
    raise SystemExit(main())
