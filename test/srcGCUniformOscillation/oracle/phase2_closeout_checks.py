#!/usr/bin/env python3
"""Exercise the closeout checkers on analytic controls and a linked capture."""

import argparse
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from gcv12_comparison import evaluate_profiles
from gcv22_first_step import first_step
from gcv22_layout_budget import periodic_cic_lipschitz, solve_bound
from phase2_solve_certificate import certify, run_frames
from slab_profiles import reference


def reject(call, message):
    try:
        call()
    except ValueError as exc:
        if message in str(exc):
            return
        raise
    raise AssertionError(f"expected rejection containing {message!r}")


def residual_checks():
    # Binary64 left-to-right dot loses the middle 1. The true residual
    # of the recorded row is zero. Test inclusive equality separately.
    unknown = {key:(1.0,0.0,0.0,(),()) for key in range(3)}
    row = {0:(1.0,1.0,1.0,(0,1,2),(1e16,1.0,-1e16))}
    result = certify(row,unknown,2**-54)
    assert result["relative_residual"] == 0 and result["production_relative_residual"] == 1
    limit = 2**-40
    unknown = {0:(1-limit,0.0,0.0,(),())}
    row = {0:(0.0,1.0,0.0,(0,),(1.0,))}
    assert certify(row,unknown,limit)["within_tolerance"]
    assert not certify(row,unknown,float(np.nextafter(limit,0.0)))["within_tolerance"]
    assert solve_bound(2,0,0,Fraction(1,8),Fraction(1,8)) == Fraction(4,7)
    field = np.zeros((8,3))
    field[:,0] = np.arange(8)%2
    assert periodic_cic_lipschitz(field,2,1) == 1
    print("PASS exact residual arithmetic, inclusive tolerance, solve propagation and CIC slope")


def capture_checks(run):
    # Use one rank so a copied stream contains the complete physical
    # grid. Each fault changes only one property of the linked trace.
    path = run/"phase2-solve-rank-000.trace"
    text = path.read_text()
    frames = list(run_frames(run))
    step, deposit = frames[0][:2]
    prefix = f"G {step} {deposit} "
    lines = text.splitlines()
    topology = next(i for i,line in enumerate(lines) if line.startswith("T "))
    duplicate = lines.copy()
    duplicate[topology+2] = duplicate[topology]
    faults = (
        (text.replace(prefix+"snapshot\n","",1),"missing snapshot"),
        (text.replace(prefix+"assemble",f"G {step} {deposit+1} assemble",1),"stale"),
        (text.replace(prefix+"publish\n","",1),"published field"),
        (text.replace(prefix+"publish\n",(prefix+"publish\n")*2,1),"duplicate published"),
        ("\n".join(duplicate)+"\n","duplicate or malformed topology"),
    )
    with TemporaryDirectory() as directory:
        destination = Path(directory)/path.name
        for fault, error in faults:
            destination.write_text(fault)
            # With a single captured solve, a missing publication is
            # diagnosed at the completion record.
            reject(lambda:list(run_frames(Path(directory))),
                   "termination" if error == "published field" and len(frames) == 1 else error)
    print("PASS five linked trace corruption controls")


def storage_check(run):
    # Compare the raw increment with independently captured stored fields
    # on the declared C2/U step A x=b, where E^n=0 and theta=1/2.
    fields = first_step(run)
    frames = run_frames(run)
    try:
        _, _, _, conversion, rows = next(frames)
    finally:
        frames.close()
    ordered = [rows[index] for index in range(len(rows))]
    unknown = np.array([row[0] for row in ordered],dtype=float).reshape(-1,3)
    half = unknown/conversion
    assert np.array_equal(half,fields["K"][:,3:6])
    assert np.array_equal(2*half,fields["F1"][:,:3])
    assert np.array_equal(np.array([row[1:3] for row in ordered]),fields["A"])
    print("PASS raw unknown/RHS/residual mapping and binary64 half/advanced E storage")


def comparator_checks():
    # These are arithmetic vectors from O1. No linked reference data
    # or assumption about the physical seed law enters this self-check.
    beta = Decimal("0.00001")
    current, magnetic = reference(beta)
    gc = np.column_stack([np.zeros(len(current)),current,magnetic])
    fo = np.broadcast_to(gc,(8,*gc.shape)).copy()
    zero = {"fo_bias":0.0,"gc_bias":0.0}
    contract = {"alpha":0.0027,"family_points":2*len(current),"calibration":"student-t",
                "seed_law_evidence":"arithmetic control","current":dict(zero),"magnetic":dict(zero)}
    result = evaluate_profiles(gc,fo,beta,contract)
    assert result["current"]["within_envelope"]
    assert max(result["current"]["simultaneous_seed_term_over_scale"]) == 0
    assert abs(result["calibration"]["student_t_critical"]-10.02147424197) < 1e-8
    gc[16,1] += 1e-3*max(map(abs,current))
    assert evaluate_profiles(gc,fo,beta,contract)["current"]["zero_envelope_mismatch"]
    contract["current"]["gc_bias"] = 0.0011
    assert evaluate_profiles(gc,fo,beta,contract)["current"]["within_envelope"]
    contract["current"]["fo_bias"] = 0.002
    assert evaluate_profiles(gc,fo,beta,contract)["current"]["within_O6_ceiling"]
    contract["current"]["fo_bias"] = float(np.nextafter(0.002,1.0))
    assert not evaluate_profiles(gc,fo,beta,contract)["current"]["within_O6_ceiling"]
    contract["calibration"] = "bounded"
    for column,name,scale in ((1,"current",max(map(abs,current))),
                              (2,"magnetic",max(magnetic)-min(magnetic))):
        normalized = fo[0,:,column]/scale
        contract[name].update(seed_lower=(normalized-1e-5).tolist(),
                              seed_upper=(normalized+1e-5).tolist())
    assert evaluate_profiles(gc,fo,beta,contract)["magnetic"]["within_O6_ceiling"]
    contract["magnetic"]["seed_lower"] = 2
    reject(lambda:evaluate_profiles(gc,fo,beta,contract),"bounded-seed law")
    print("PASS proposed comparator zero, interior, O-6 and bounded-seed controls")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--captured-run",type=Path,help="one-rank phase2 solve trace")
    args = parser.parse_args()
    residual_checks()
    comparator_checks()
    if args.captured_run:
        capture_checks(args.captured_run)
        storage_check(args.captured_run)


if __name__ == "__main__":
    main()
