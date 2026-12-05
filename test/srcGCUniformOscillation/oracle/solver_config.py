"""Compare production solver receipts with the independently frozen fixture.

A case with mesh rebuilds supplies one expected dictionary per change. The
first-solve time step comes from the case input, never from the observed log.
A missing receipt or wrong resolved setting makes the case an ERROR.
"""
import argparse
import json
import math
from pathlib import Path
import sys

TAG = "ECSIM_SOLVER_CONFIG_V1"
MASKS = {"laboratory":"none","local-smoothed":"require-positive","zero-filled":"zero-fill",
         "support-normalized":"normalize-support","advective":"normalize-support","solenoidal":"normalize-support"}
INTEGERS = {"step","mesh_generation","stencil"}
NUMBERS = {"theta","corrCoeff","dt"}
BOOLEAN = {"relativistic_push"}
STRINGS = {"estimator","mask_policy","magnetic_emf","gauss_correction","full_orbit_mover",
           "mesh_type","b_location","time_step_mode","ecsim_assembly","unit_system",
           "coupler","spatial_filter"}
FIELDS = INTEGERS | NUMBERS | BOOLEAN | STRINGS


def cold_expected(estimator, mesh_generation):
    """Build Appendix A.1's expected effective settings from the test card.

    The fixture sets dt=1/4 directly in solver units with theta=1/2. Its
    baseline Maxwell operator uses the compact 81-entry row and exactly zero
    grad-div blend. These binary-exact settings can be checked directly.
    The generation is the collective epoch of the observed physical mesh.
    """
    return dict(step=1,mesh_generation=mesh_generation,estimator=estimator,mask_policy=MASKS[estimator],
                magnetic_emf="off",gauss_correction="off",theta=0.5,corrCoeff=0.0,stencil=81,
                full_orbit_mover="Lapenta2017",mesh_type="uniform",b_location="center",
                time_step_mode="single-global",ecsim_assembly="NEW",unit_system="NORM",
                relativistic_push=False,coupler="off",spatial_filter="off",dt=0.25)


def unique(pairs):
    # The usual JSON decoder silently takes the last duplicate. Two values
    # for a coefficient or a mover make the record ambiguous for replay.
    result={}
    for key,value in pairs:
        if key in result:
            raise ValueError(f"duplicate receipt key:{key}")
        result[key]=value
    return result


def verify_schema(obj):
    # bool is a subclass of int in Python. Use exact types to distinguish
    # an enabled physical switch from an integer stencil size, and reject
    # NaN/infinity before comparison. A non-finite field-step receipt has
    # no physical interpretation even when both inputs contain that token.
    if not isinstance(obj,dict) or set(obj)!=FIELDS:
        raise ValueError("invalid solver receipt keys")
    for k in FIELDS:
        v=obj[k]
        if k in NUMBERS:
            if type(v) not in (int,float) or not math.isfinite(v):
                raise ValueError("invalid receipt number:"+k)
        elif k in INTEGERS and (type(v) is not int or v<0):
            raise ValueError("invalid receipt integer:"+k)
        elif k in BOOLEAN and type(v) is not bool:
            raise ValueError("invalid receipt boolean:"+k)
        elif k in STRINGS and type(v) is not str:
            raise ValueError("invalid receipt string:"+k)


def check_receipts(log_path, expectations):
    # Rank zero emits an ordered change stream. Other solver output may be
    # interleaved. Any text beginning with the receipt prefix must use the
    # supported schema. Requiring the full ordered count catches omitted
    # changes and accidental output on multiple ranks.
    rows=[]
    for line in Path(log_path).read_text(errors="replace").splitlines():
        if not line.startswith("ECSIM_SOLVER_CONFIG_"):
            continue
        tag,_,body=line.partition(" ")
        if tag!=TAG:
            raise ValueError("unknown solver receipt version")
        row=json.loads(body,object_pairs_hook=unique)
        verify_schema(row)
        rows.append(row)
    if not expectations or len(rows)!=len(expectations):
        raise ValueError(f"solver receipt count: expected {len(expectations)}, found {len(rows)}")
    for actual,expected in zip(rows,expectations):
        verify_schema(expected)
        # These are operator selections or round-tripped input scalars.
        # Residual tolerances apply to the computed solution downstream.
        # Using one here would accept a slightly nonzero grad-div blend
        # or a different step and score a different discrete problem.
        for key in expected:
            if actual[key]!=expected[key]:
                raise ValueError("config_mismatch:"+key)
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log",type=Path)
    parser.add_argument("expected",type=Path,help="JSON array of expected configurations in solve order")
    args=parser.parse_args()
    try:
        result=check_receipts(args.log,json.loads(args.expected.read_text(),object_pairs_hook=unique))
        print(f"PASS {len(result)} solver configuration records")
    except (ValueError,OSError,TypeError) as exc:
        sys.exit(f"ERROR {exc}")
