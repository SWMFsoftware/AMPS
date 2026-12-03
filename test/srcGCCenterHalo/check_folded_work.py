#!/usr/bin/env python3
"""Independent D25 face, edge and vertex coefficients in the I3 work test."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from check_case_l import gamma
from check_production import LIGHT_SPEED_SI, SIDE


LIMIT = 1e-10


def unique_insert(table, key, value):
    if key in table:
        raise ValueError(f"duplicate record {key}")
    table[key] = value


def score(directory, ranks, unit):
    flags = {x+1+3*(y+1)+9*(z+1): (x,y,z) for x,y,z in product((-1,0,1),repeat=3)
             if (x,y,z)!=(0,0,0)}
    moments, work, gathers = {}, {}, {}
    for rank in range(ranks):
        with (directory/f"center-production-rank-{rank:03d}.txt").open() as file:
            base = file.readline().split()
            time = file.readline().split()
            si = unit == "si"
            expected = (1000,100,100*LIGHT_SPEED_SI) if si else (1,1,1)
            if base[:4] != ["I", str(rank), str(ranks), "0"] or tuple(map(float,base[4:])) != expected:
                raise ValueError("folded work requires its declared unit, rank and bounded configuration")
            dt = 0.125/LIGHT_SPEED_SI if si else 0.125
            if time[0] != "U" or tuple(map(float,time[1:])) != (dt, 1e-4 if si else 1.0):
                raise ValueError("incorrect folded work scaling")
            for line in file:
                tag,*row=line.split()
                if tag == "P":
                    marker,*quantities=row
                    unique_insert(moments,int(marker),tuple(map(float,quantities)))
                elif tag == "F":
                    trial,marker,value=row
                    unique_insert(gathers,(int(trial),int(marker)),F(float.fromhex(value)))
                elif tag == "T":
                    trial,value=row
                    unique_insert(work,(int(trial),rank),F(float.fromhex(value)))
                else:
                    raise ValueError(f"incorrect folded work record {tag}")

    if (set(moments)!=set(range(8)) or set(gathers)!=set(product(flags,range(8))) or
            set(work)!=set(product(flags,range(ranks)))):
        raise ValueError("missing trial, work or marker coverage")
    for marker, values in moments.items():
        position=tuple(SIDE-0.25 if marker & (1<<d) else 0.25 for d in range(3))
        moment=(1000 if unit=="si" else 1)*2.0**-63
        if values!=(*position,moment,2.0**60):
            raise ValueError("folded work did not load the declared marker states")

    errors = {}
    # The face mask has at most 64 real cells. At most the eight test
    # markers feed each centre. Every nonzero work term has the same
    # sign. Allow 60 further operations for the field gather, direction,
    # volume and unit factors, plus one merge per rank.
    bound=gamma(64+8+60+ranks)
    if bound>LIMIT/10:
        raise ValueError("folded-work comparison has insufficient forward support")
    for trial, faces in flags.items():
        count=sum(bool(face) for face in faces)
        coefficient=F(31,32)**count
        expected={marker: coefficient if all(not side or bool(marker & (1<<d))==(side>0)
                    for d,side in enumerate(faces)) else F(0) for marker in range(8)}
        marker_sum=sum(gathers[trial,i] for i in expected)
        grid_sum=sum(work[trial,rank] for rank in range(ranks))
        exact_work=sum(expected.values())
        errors[trial]={
            "wall_axes": count,
            "gather_error": float(max(abs(gathers[trial,i]-v) for i,v in expected.items())),
            "grid_error": float(abs(grid_sum-exact_work)/exact_work),
            "adjoint_error": float(abs(grid_sum-marker_sum)/exact_work),
        }
    peak=max(row[key] for row in errors.values() for key in ("gather_error","grid_error","adjoint_error"))
    return {"status":"PASS" if peak<=LIMIT else "FAIL", "maximum_error":peak,
            "roundoff_support":float(bound), "trials":errors}


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("directory",type=Path)
    args.add_argument("ranks",type=int,choices=(1,2,4,8))
    args.add_argument("unit",choices=("norm","si"))
    args.add_argument("--out",required=True,type=Path)
    p=args.parse_args()
    try:
        result=score(p.directory,p.ranks,p.unit)
    except (ArithmeticError, IndexError, OSError, ValueError) as error:
        result={"status":"ERROR","reason":str(error)}
    result.update(scope="GCV-02 case B folded virtual work",unit=p.unit,ranks=p.ranks)
    p.out.write_text(json.dumps(result,indent=2)+"\n")
    print(f"Bounded folded work {p.unit} np{p.ranks}: {result['status']}", result.get("reason",""))
    return {"PASS":0,"FAIL":1,"ERROR":2}[result["status"]]


if __name__=="__main__":
    raise SystemExit(main())
