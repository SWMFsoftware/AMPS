#!/usr/bin/env python3
"""Measure the GCV-22 first-step deposit, solve and push layout differences."""

import argparse
import json
from pathlib import Path

import numpy as np

from gcv10_preflight import kv


def first_step(run):
    params = kv(run/"gcv05.params")
    count = int(params["cells_per_dim"][0])
    cells = count**3
    markers = 2*cells*int(params["particles_per_cell_dim"][0])**3
    width = float(params["xmax"][0])-float(params["xmin"][0])
    arrays = {tag: {} for tag in ("F0", "F1", "A", "K", "Q", "P", "N")}
    for trace in sorted(run.glob("gcv22-rank-*.trace")):
        with trace.open() as stream:
            for line in stream:
                if line.startswith("#"):
                    continue
                tag, *row = line.split()
                if tag == "M":
                    continue
                stage = int(row[0])
                if tag == "F":
                    tag += str(stage)
                elif stage != 0:
                    break
                nkeys = 3 if tag in ("A","P","N") else 2
                key = tuple(map(int,row[1:nkeys]))
                table = arrays[tag]
                if key in table:
                    raise ValueError(f"duplicate {tag} record {key}")
                table[key] = tuple(map(float.fromhex,row[nkeys:]))
    sizes = {"F0": cells, "F1": cells, "A": 3*cells, "K": cells, "Q": cells, "P": markers, "N": markers}
    if any(len(arrays[tag])!=size for tag,size in sizes.items()):
        raise ValueError(f"incomplete first-step records in {run}")
    if arrays["N"].keys()!=arrays["P"].keys():
        raise ValueError("push record IDs differ between the initial and final marker states")
    # The snapshot ID joins before/after records within a layout only.
    # Match across layouts by the initial species and exact quiet site.
    initial = { (key[1],row[1:4]): row[:9] for key,row in arrays["P"].items() }
    midpoint = { (key[1],row[1:4]): row[9:12] for key,row in arrays["P"].items() }
    end = { (key[1],row[1:4]): arrays["N"][key] for key,row in arrays["P"].items() }
    if len(initial)!=markers:
        raise ValueError("initial quiet sites are not unique")
    ordered = {tag: np.array([rows[key] for key in sorted(rows)],dtype=np.longdouble)
               for tag,rows in arrays.items() if tag not in ("P","N")}
    ordered.update(end=end, midpoint=midpoint, initial=initial,
                   width=width, cell_width=width/count,
                   electron=int(kv(run/"gcv05_code_manifest.txt")["electron_species"][0]))
    if np.any(ordered["F0"][:,:3]) or np.any(ordered["K"][:,:3]):
        raise ValueError("this witness requires exactly zero initial electric field")
    return ordered


def difference(a, b, two_norm=False):
    norm = np.linalg.norm if two_norm else lambda x: np.max(abs(x))
    scale = norm(a)
    error = norm(a-b)
    return {"relative": float(error/scale) if scale else None, "absolute": float(error), "scale": float(scale)}


def compare(a, b):
    if a["initial"]!=b["initial"] or not np.array_equal(a["F0"],b["F0"]):
        raise ValueError("first-step initial data differ across layouts")
    deposit = {
        "stored_Jhat": difference(a["K"][:,6:9],b["K"][:,6:9]),
        "magnetization_current": difference(a["K"][:,9:12],b["K"][:,9:12]),
        "centre_moment": difference(a["Q"],b["Q"]),
        "mass": difference(a["K"][:,12:],b["K"][:,12:]),
        "rhs": difference(a["A"][:,0],b["A"][:,0]),
    }
    e_half = difference(a["K"][:,3:6],b["K"][:,3:6],True)
    solve = {
        # With E^n=0, E^{n+theta}=x/E_conv before storage rounding.
        # Report the stored field here. The certified solver-unknown
        # comparison needs the actual pre-conversion vector.
        "half_E": e_half,
        "advanced_E": difference(a["F1"][:,:3],b["F1"][:,:3],True),
        "advanced_B": difference(a["F1"][:,3:6],b["F1"][:,3:6],True),
    }
    keys = sorted(a["initial"])
    am, bm = (np.array([x["midpoint"][key] for key in keys],dtype=np.longdouble) for x in (a,b))
    an, bn = (np.array([x["end"][key] for key in keys],dtype=np.longdouble) for x in (a,b))
    dv = np.max(np.linalg.norm(am-bm,axis=1))
    v = np.max(np.linalg.norm(am,axis=1))
    dx = an[:,1:4]-bn[:,1:4]
    dx -= a["width"]*np.rint(dx/a["width"])
    is_gc = [key[0]==a["electron"] for key in keys]
    push = {
        "midpoint_velocity_relative": float(dv/v),
        "position_error_over_cell_width": float(np.max(np.linalg.norm(dx,axis=1))/a["cell_width"]),
        "electron_parallel_velocity": difference(an[is_gc,7],bn[is_gc,7]),
    }
    return {"deposit":deposit, "solve":solve, "push":push}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs",type=Path)
    parser.add_argument("unit",choices=("norm","si"))
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    cases = {}
    for name in ("C2","U"):
        layout = f"{args.unit}-{name}"
        folders = sorted(args.runs.glob(f"{layout}-*/repeat-1"))
        if len(folders)!=8:
            raise ValueError(f"{layout} needs all eight layouts")
        root = args.runs/f"{layout}-mpi-np1-omp1"/"repeat-1"
        reference = first_step(root)
        cases[name] = {path.parent.name: compare(reference,first_step(path)) for path in folders}
    result = {"scope":"measured stage differences for the GCV-22(b) planner",
              "unit":args.unit, "cases":cases}
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
