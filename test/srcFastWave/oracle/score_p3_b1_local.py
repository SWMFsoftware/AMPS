#!/usr/bin/env python3
"""Score the local B1 field spaces without conflating tests and admission.

The pinned-wall cases deliberately lose part of the physical charge.
Their control succeeds only if the restricted equation closes and the
independent full charge test rejects the constrained representation.
Likewise the expected wrong operators pass only as fault detectors.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from p3_b1_forms import GEOMETRIES,TOL


def read(path):
    """Empty, corrupt or non-finite evidence is an infrastructure error."""
    def invalid(value):
        raise ValueError(f"{path}: nonfinite {value}")
    return json.loads(path.read_text(),parse_constant=invalid)


def stats(rows):
    return dict(Counter(r["status"] for r in rows))


def score(packet,baseline):
    result={"cases":[],"fields":{}}
    cases=result["cases"]

    def record(card,status,**metrics):
        cases.append(dict(card=card,status=status,**metrics))

    for name in ("pec-baseline.json","wind-all-steps.json","refinement-final.json"):
        record("B1.0","PASS" if (packet/"b1-replay"/name).read_bytes()==(baseline/name).read_bytes()
               else "FAIL",record=name)
    points=read(packet/"points.json")
    if len(points)!=440:
        raise ValueError(f"B1.2: expected 440 signed and reversed scans, found {len(points)}")
    for row in points:
        record("B1.2",row["status"],geometry=row["geometry"],coarse_width=row["coarse_width"],
               path=row["name"],sign=row["sign"],reverse=row["reverse"],
               force=row["force_error"],work=row["work_error"])

    for geometry in GEOMETRIES:
        static=read(packet/"static-final"/f"{geometry}.json")
        if len(static) != (12 if geometry=="uniform" else 13):
            raise ValueError(f"B1.1: incomplete {geometry} chart")
        for row in static:
            record("B1.1",row["status"],geometry=geometry,fault=row["fault"],
                   potential=row.get("potential"),sign=row.get("sign"),minimum=row.get("minimum"))
        pair=read(packet/"recheck"/f"dynamics-{geometry}.json")
        for width,mesh in pair.items():
            for method,data in mesh.items():
                for sample in data["prescribed"]:
                    arithmetic=max(sample["stats"].values())
                    held=sample["full_error"]
                    correct_held = held>100*TOL if method=="pinned" else held<=TOL
                    ok=arithmetic<=TOL and sample["error"]<=TOL and correct_held
                    record("B1.3","PASS" if ok else "FAIL",geometry=geometry,coarse_width=32/int(width),
                           field_space=method,dt=sample["dt"],path=sample["path"],held=held,
                           restricted_error=sample["error"],arithmetic=arithmetic)
        for method in ("R","S"):
            lo,hi=[pair[n][method] for n in ("4","8")]
            if len(lo["trials"])!=2 or len(lo["best"])!=9 or lo["labels"]!=hi["labels"]:
                raise ValueError("incomplete manufactured field matrix")
            rows=[]
            for a,b in zip(lo["trials"],hi["trials"]):
                if a["dt"] != b["dt"]:
                    raise ValueError("inconsistent clock")
                # Separate time discretizations. The allowance covers
                # observed field solve differences with a safety factor.
                # It is not a continuum or quadrature-model tolerance.
                uncertainty=16*max(*a["stats"].values(),*b["stats"].values(),np.finfo(float).eps)
                for i,orientation in enumerate(hi["labels"]):
                    ratios=[(a[k][i]-uncertainty)/(b[k][i]+uncertainty)
                            for k in ("error_e","error_b")]
                    best=(lo["best"][i]-uncertainty)/(hi["best"][i]+uncertainty)
                    ok=min(*ratios,best)>=1.5 and max(a["gauss_error"],b["gauss_error"],
                                                     *a["stats"].values(),*b["stats"].values())<=TOL
                    row=dict(geometry=geometry,field_space=method,dt=a["dt"],orientation=orientation,
                             electric_reduction=ratios[0],magnetic_reduction=ratios[1],
                             static_vector_reduction=best)
                    rows.append(row)
                    record("B1.4-driven","PASS" if ok else "FAIL",**row)
            spectrum_ok=all(x["spectrum"]["slow"]==0 and
                            max(x["spectrum"][k] for k in ("spectral_residual","gram_difference",
                                                          "curl_integration"))<=TOL for x in (lo,hi))
            record("B1.4-spectrum","PASS" if spectrum_ok else "FAIL",
                   geometry=geometry,field_space=method,coarse_slow=lo["spectrum"]["slow"],
                   fine_slow=hi["spectrum"]["slow"],
                   fine_minimum_phase=hi["spectrum"]["minimum_phase"])
            for width,item in ((8,lo),(4,hi)):
                fault=item["faults"]
                ok=(fault["omit_cross_relative"]>100*TOL and fault["omitted_current"]>100*TOL and
                    abs(fault["omitted_current"]-fault["expected_current"])<=TOL)
                record("B1.4-faults","PASS" if ok else "FAIL",geometry=geometry,field_space=method,
                       coarse_width=width,**fault)
            required=[r for r in cases if r.get("geometry")==geometry and
                      r.get("field_space",method) in (method,"pinned")]
            result["fields"].setdefault(geometry,{})[method]=dict(
                local_status="PASS" if all(r["status"]=="PASS" for r in required) else "FAIL",
                min_electric_reduction=min(r["electric_reduction"] for r in rows),
                min_magnetic_reduction=min(r["magnetic_reduction"] for r in rows),
                slow=[lo["spectrum"]["slow"],hi["spectrum"]["slow"]],
                static_minimum=min(r["minimum"] for r in static if r["fault"] is None),
                fine_max_held=max(r["full_error"] for r in hi["prescribed"]),
            )
    result["counts"]={card:stats([r for r in cases if r["card"]==card])
                      for card in sorted({r["card"] for r in cases})}
    result["linked_qualification"]="SKIPPED"
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packet",type=Path)
    p.add_argument("baseline",type=Path)
    args=p.parse_args()
    print(json.dumps(score(args.packet,args.baseline),indent=2,allow_nan=False))
