#!/usr/bin/env python3
"""Planted numerical S0a decision controls. No linked solver output is used."""
import json
from pathlib import Path
import tempfile

import numpy as np

import p3_s0a_score as scorer


def save(path,data):
    path.write_text(json.dumps(data))
    return path


def generate(directory):
    """Use explicitly synthetic scorer fixtures with known metric means.

    All checks refer to this scorer-level construction. A real control
    needs independently certified linked records before using this schema.
    """
    rng = np.random.default_rng(3164285)
    base = np.array([300.,300.,60000.,60000.,300.,300.,60000.,60000.,4.])
    t = np.arange(200)
    cfg = {"solver":"planted-scoring-fixture","field_space":"enriched-divergence",
           "mesh":"mixed","population":"original","step_s":.1,"clock":"staggered",
           "relocation":"OFF","body":False}

    def make(label,mode,values):
        name = f"{label}-{mode}.json"
        # Small arithmetic noise leaves all intentionally planted threshold
        # changes resolved. The final gate uses the actual required 151–200.
        body = {"mode":mode,"configuration":cfg,"seed":scorer.SEEDS[label],
                "synthetic_scoring_fixture":True,
                "checks":{key:"PASS" for key in scorer.CHECKS+("null_law","null_active")},
                "samples":[{"push":int(i)+1,"metrics":dict(zip(scorer.METRICS,row)),
                            "absolute_error":dict.fromkeys(scorer.METRICS,1.e-11)}
                           for i,row in zip(t,values)]}
        save(directory/name,body)
        return name

    off = {}
    nulls = {}
    candidate = {}
    for label in scorer.LABELS:
        phase = rng.normal()
        profile = base+scorer.SIZES*(.01*phase+.05*np.sin(.08*t[:,None]+phase))
        off[str(label)] = make(label,"OFF",profile)
        if label in scorer.PAIRED:
            nulls[str(label)] = {mode:make(label,mode,
                profile+.01*scorer.SIZES*rng.normal(size=(200,9))) for mode in ("L","C")}
            # Resolved slowdown plus heating. Other observables are inside
            # the admissible sizes. The candidate magnitudes exceed both
            # the fixed engineering allocations and frozen OFF ranges.
            shift = np.zeros(9)
            shift[[0,2]]=scorer.SIZES[[0,2]]*[-2.1,2.1]
            candidate[str(label)] = make(label,"split",profile+shift)
    control = save(directory/"controls.json",dict(configuration=cfg,off=off,nulls=nulls))
    split = save(directory/"split.json",candidate)
    return control,split


def test_all():
    with tempfile.TemporaryDirectory(prefix="p3-s0a-scoring-") as temp:
        directory = Path(temp)
        controls,split = generate(directory)
        freeze = save(directory/"off-freeze.json",scorer.freeze_off(controls)[0])
        pre = scorer.preflight(controls,freeze)
        assert pre["status"]=="PASS" and pre["authorize_split"]
        assert min(s["lower_clean"] for s in pre["scenarios"])>=.8
        receipt = save(directory/"ready.json",pre)
        case = scorer.score(controls,freeze,receipt,split)
        assert case["status"]=="FAIL"
        print("PASS two informative nulls, frozen forecast, and two-seed drag signature")

        # Remove the effect on one seed. A retained large result on the
        # other seed no longer yields a source rejection or admission.
        split_file = directory/"4101-split.json"
        modified = json.loads(split_file.read_text())
        modified["samples"] = json.loads((directory/"4101-OFF.json").read_text())["samples"]
        save(split_file,modified)
        assert scorer.score(controls,freeze,receipt,split)["status"]=="SKIPPED"
        print("PASS a material effect on only one seed is inconclusive")

        # Subsequent changes in the control files break the hashed receipt.
        null_path = directory/"4101-C.json"
        contaminated = json.loads(null_path.read_text())
        key = scorer.METRICS[-1]
        for row in contaminated["samples"]:
            row["metrics"][key]+=.8
        save(null_path,contaminated)
        assert scorer.preflight(controls,freeze)["status"]=="SKIPPED"
        try:
            scorer.score(controls,freeze,receipt,split)
        except ValueError:
            pass
        else:
            raise AssertionError("changed controls passed an old preflight")
        print("PASS inadmissible continuing null and modified controls invalidate candidate admission")

        # Retain material null variability but force a required upstream
        # state certificate unavailable. The gate must withhold admission.
        contaminated["checks"]["sources"]="SKIPPED"
        save(null_path,contaminated)
        try:
            scorer.preflight(controls,freeze)
        except scorer.Blocked:
            pass
        else:
            raise AssertionError("unverified sources passed the preflight")
        print("PASS a missing independent source certificate blocks preflight")

    n = np.zeros((2,9))
    sigma = scorer.SIZES.copy()
    rho = np.array([np.full_like(n,.99),np.full_like(n,.9),n])
    unclear = scorer.forecast(sigma,rho)
    assert unclear["lower_clean"]<.8 and unclear["clean"]<.8
    assert sum(unclear["counts"])==scorer.TRIALS
    apparent_speed_heat = scorer.SIZES*np.array([-2.,0.,-2.,0.,0.,0.,0.,0.,0.])
    assert scorer.source_decision(n+apparent_speed_heat,n+apparent_speed_heat,sigma)=="SKIPPED"
    assert scorer.source_decision(n,n,sigma)=="PASS"
    # Exact threshold ties are inside, and an interval straddling the
    # limit cannot prove a safe pass or a resolved directional effect.
    assert scorer.source_decision(n+sigma,n+sigma,sigma)=="PASS"
    assert scorer.source_decision(n+.9*sigma,n+1.1*sigma,sigma)=="SKIPPED"
    print("PASS low model specificity, wrong heating sign, zero change, ties and uncertainty")


if __name__=="__main__":
    test_all()
