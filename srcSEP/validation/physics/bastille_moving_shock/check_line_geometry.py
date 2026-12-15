"""Replay the conditional material tube on one and four MPI ranks."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quality(path):
    """Check every required epoch, including the short terminal step."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [float(row["elapsed_s"]) for row in rows] != [*range(0, 100272, 60), 100272]:
        raise ValueError("material trajectory has missing or misordered cuts")
    active = 0
    max_residual = 0.
    for row in rows:
        residual = abs(float(row["surface_residual_m"]))
        flow = float(row["swept_protons_per_s_per_Wb"])
        # An intersection with the virtual observer is distinct from the
        # model's identification of a true fast shock. Verify both.
        if not (residual <= 1000 and
                float(row["inner_radius_m"]) < 149597870700 < float(row["outer_radius_m"]) and
                float(row["observer_arclength_m"])-float(row["shock_arclength_m"]) > -1.0):
            raise ValueError(f"invalid material root at {row['elapsed_s']} s")
        if row["classification"] == "solved-fast-shock":
            active += 1
            if not (math.isfinite(flow) and flow > 0 and float(row["compression"]) > 1):
                raise ValueError(f"invalid active sweep at {row['elapsed_s']} s")
        elif row["classification"] != "subfast-front" or flow != 0:
            raise ValueError(f"unqualified front at {row['elapsed_s']} s")
        max_residual = max(max_residual, residual)
    return {"cuts": len(rows), "solved_fast": active, "subfast": len(rows)-active,
            "max_surface_residual_m": max_residual, "sha256": sha(path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True)
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    app = root/"srcSEP"
    models = root/"src/models"
    front = models/"sep_corona_swcme"
    coronal = models/"sep_coronal_cme"
    exe = out/"line-geometry"
    deck = here/"conditional.event"
    sources = [here/"line_geometry.cpp", app/"util/sep_reduced_geometry.cpp",
               app/"util/sep_reduced_source.cpp", app/"adapters/reduced_shock_background_adapter.cpp"]
    receipt = {"scope": "axisymmetric conditional material line, geometry and swept protons only",
               "deck_sha256": sha(deck), "field_sha256": sha(here/"analytic_quadrupole.csv"),
               "sources_sha256": {str(p.relative_to(root)): sha(p) for p in sources},
               "commands": [], "runs": {}}

    def run(argv, log, rows=None):
        argv = list(map(str,argv))
        receipt["commands"].append(argv)
        start = time.monotonic()
        with (out/log).open("w") as errors:
            if rows is None:
                subprocess.run(argv,cwd=root,stdout=errors,stderr=errors,check=True)
            else:
                with rows.open("w") as stream:
                    subprocess.run(argv,cwd=root,stdout=stream,stderr=errors,check=True)
        return time.monotonic()-start

    run(["make","-C",coronal,"lib"], "coronal.log")
    run(["make","-C",front,"lib"], "provider.log")
    run([os.environ.get("MPICXX","mpic++"),"-DOMPI_SKIP_MPICXX","-O2","-std=c++17",
         "-Wall","-Wextra","-Wpedantic","-Werror",
         *("-I"+str(p) for p in (front/"shock_front",front/"include",coronal/"include",
                                 models/"sep_common",root/"src/pic",app/"util")),
         *sources,front/"build/libsep_corona_swcme.a",coronal/"build/libsep_coronal_cme.a",
         "-o",exe],"build.log")
    receipt["exe_sha256"] = sha(exe)
    for ranks in (1,4):
        output = out/f"line-{ranks}.csv"
        elapsed = run(["mpiexec","-n",ranks,exe,deck],f"line-{ranks}.log",output)
        result = receipt["runs"][str(ranks)] = quality(output)
        result["wall_s"] = elapsed
        print(f"[BDAY-G0{ranks}] PASS ranks={ranks} wall_s={elapsed:.3f} "
              f"cuts={result['cuts']} max_surface_error_m={result['max_surface_residual_m']:.5g}",
              flush=True)
    # The rank layout changes ownership only. Each vertex evaluates the
    # same local operations, and rank 0 builds every row in stable order.
    same = receipt["runs"]["1"]["sha256"] == receipt["runs"]["4"]["sha256"]
    (out/"geometry.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(f"[BDAY-G05] {'PASS' if same else 'FAIL'} rank-independent geometry evidence={out}")
    return 0 if same else 1


if __name__ == "__main__":
    raise SystemExit(main())
