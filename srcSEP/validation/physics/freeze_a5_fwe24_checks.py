#!/usr/bin/env python3
"""Assemble a candidate FWE24 numerical manifest from two pre-score studies.

The accepted-time bisections bound temporal error at the identical spatial
resolution. The double-precision Python chart reconstructs momenta from
C± ≃ mc². Its representation allowance is scaled by the operands entering the
difference, separately from the empirical time-bisection and accumulation
errors. No nominal scored run is an input.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

PHYSICS=Path(__file__).resolve().parent
ROOT=PHYSICS.parents[1]
EPS=sys.float_info.epsilon
FIELDS=("plus_ratio","minus_ratio","delta_var_j2")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("python_study",type=Path)
    parser.add_argument("cpp_tables",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    data=json.loads(args.python_study.read_text())
    if set(data["chart"])!={"81","161","321"}: raise ValueError("F2 mesh membership")
    roots=dict(data["inputs"])
    for name,digest in roots.items():
        if sha(ROOT/name)!=digest: raise ValueError("stale reference input "+name)
    for rel in ("util/sep_finite_wave_a5_reference.cpp","util/sep_finite_wave_a5_reference.h",
                "test/a5_fwe24_temporal_reference.cpp","util/sep_finite_wave_a5_fwe24_fixture.h",
                "validation/physics/freeze_a5_fwe24_checks.py"):
        roots[rel]=sha(ROOT/rel)
    # The shared W1/E1 study pins the complete historical source manifest.
    # Invalidate the FWE24 evidence when the prior reference, its independent
    # temporal review, or one of the source files reviewed there changes.
    orbit=json.loads((PHYSICS/"a5_reference/w1-e1-review.json").read_text())
    historical="validation/physics/a5_reference/w1-e1.json"
    if roots[historical]!=orbit["radau_reference_sha256"]:
        raise ValueError("W1/E1 time study does not identify the retained Radau reference")
    for name,digest in orbit["source_sha256"].items():
        if sha(ROOT/name)!=digest: raise ValueError("stale historical orbit input "+name)
        roots[name]=digest
    values={}
    def value(key,x,a=0):
        if key in values or not math.isfinite(x) or not math.isfinite(a) or a<0:
            raise ValueError("invalid value "+key)
        values[key]=(x,a)
    r1=data["r1"]
    value("r1.hit",r1["hit"],1e-13*r1["hit"])
    value("r1.green_s",r1["green_s"])
    for key,(x,a) in r1["mesh"].items(): value("r1.exit."+key,x,a)
    for i,x in enumerate(r1["equilibrium_measure"]): value(f"r1.measure.{i}",x)
    for i,arr in enumerate(r1["nonuniform"]):
        if len(arr)!=19 or arr[8]!=.5: raise ValueError("R1 random mesh")
        for j,x in enumerate(arr): value(f"r1.random.{i}.{j}",x)
    # In the independent Python mesh the smallest coordinate interval is
    # subtracted from a full C± to recover a cell offset. In units of h,
    # this subtraction inherits an error ≤ eps*|C±|/dC. Four coordinate/
    # reward evaluations on two dimensions give the eight-operand reserve.
    # This is an empirical forward-error guard, not a bound on space error.
    # Pick the *smallest* dC from the two branches, with the canonical
    # binary64 W1 source momentum transformed independently in Python.
    import a5_continuum_chronology_reference as model
    pp,pt,e=model.plasma_source()
    f2=model.f2_setup()
    for name,x in (("mass",model.M_P),("charge",model.Q_P),("field",model.B0),
                   ("va",model.VA0),("mu0",model.MU0),("volume",model.VOL0),
                   ("c",model.C_L),("weight",model.S5B_WEIGHT),("p_parallel",pp),
                   ("p_perp",pt),("klo",f2["k_lo"]),("khi",f2["k_hi"]),
                   ("wplus",f2["w_bins"][1]),("wminus",f2["w_bins"][-1]),("time",f2["t_end"])):
        value("si."+name,x)
    cs=max(abs(e-model.VA0*pp),abs(e+model.VA0*pp))
    dc_unit=min(2*model.VA0*model.wave_gamma(model.VA0)*model.orbit(pp,pt,s)[1] for s in (+1,-1))
    def cancellation(h): return 8*EPS*cs/(dc_unit*h)
    report={"source_sha256":roots,"reference":data,"refinement":{}}
    for i,(coarse,fine) in enumerate(zip(*data["initial_rates"])):
        value("f2.rate."+str(i),fine,2*abs(coarse-fine)+cancellation(.6/1600)*abs(fine))
    for side in (81,161,321):
        path=args.cpp_tables/f"time-{side}.csv"
        with path.open() as stream: rows=list(csv.DictReader(stream))
        cpp={(r["cut"],r["quantity"]):r for r in rows}
        expected={(t,q) for t in ("T","2T") for q in FIELDS}
        if side<321: expected.add(("T","fixed_L1"))
        if set(cpp)!=expected or len(cpp)!=len(rows): raise ValueError("C++ time table membership")
        if any(int(r["fine_steps"]) < 2*int(r["coarse_steps"]) or float(r["max_fraction"])>.5 for r in rows):
            raise ValueError("C++ time grid was not bisected")
        h=.48/(side-1)
        reference=data["chart"][str(side)]
        stored={"cpp_sha256":sha(path),"cpp_rows":rows,"cut_allowances":{}}
        report["refinement"][str(side)]=stored
        for cut in ("T","2T"):
            for i,field in enumerate(FIELDS):
                row=cpp[cut,field]
                steps=sum(int(cpp[t,field]["coarse_steps"])+reference[t]["steps"]
                          for t in (("T",) if cut=="T" else ("T","2T")))
                coarse_to_fine=float(row["change"])+reference[cut]["change"][i]
                x=reference[cut]["fine"][i]
                count=16*steps
                gamma=count*EPS/(1-count*EPS)
                allowance=2*coarse_to_fine+(gamma+cancellation(h))*abs(x)
                if abs(float(row["fine"])-x)>allowance:
                    raise ValueError(f"independent F2 time solvers disagree at {side}/{cut}/{field}")
                value(f"f2.{side}.{cut}.{field}",x,allowance)
                stored["cut_allowances"][cut+"."+field]={"temporal_absolute_change":coarse_to_fine,
                    "accumulated_relative_rounding":gamma,"relative_chart_representation":cancellation(h),
                    "reference_difference":float(row["fine"])-x,"limit":allowance}
        if side<321:
            fixed=reference["fixed"]
            if fixed["maximum_fine_fraction"]>.50000001 or fixed["coarse_steps"]<=0:
                raise ValueError("fixed-W grid was not bisected")
            row=cpp["T","fixed_L1"]
            # Population L1 scales with total initial mass one. The 1e-17
            # requested Poisson tail and long-double sum over terms are
            # separate from the two time-halving estimates and independent
            # exponential evaluation. Retain the earlier 64 eps64 ceiling.
            temporal=2*(float(row["change"])+fixed["change_L1"]+fixed["exponential_L1"])
            ulp80=2**-63
            limit=min(64*EPS,temporal+1e-17+32*ulp80*(int(row["coarse_steps"])+1))
            value(f"f2.{side}.fixed_L1",0,limit)
    args.output.mkdir(parents=True,exist_ok=True)
    review=args.output/"fwe24-reference.json"
    review.write_text(json.dumps(report,sort_keys=True,indent=2,allow_nan=False)+"\n")
    manifest=dict(roots)
    manifest["validation/physics/a5_reference/fwe24-reference.json"]=sha(review)
    text="".join(f"sha256 {p} {h}\n" for p,h in sorted(manifest.items()))
    text+="".join(f"value {k} {v[0]:.17e} {v[1]:.17e}\n" for k,v in sorted(values.items()))
    dest=args.output/"FWE24.limits"
    dest.write_text(text)
    print(f"FWE24 candidate reference {sha(dest)}; {len(values)} coordinates")

if __name__=="__main__": main()
