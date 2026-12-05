"""Compare every live bin refusal in a sizing pilot with matching continuum bins.

Execute with /usr/bin/python3 -B. The input is a complete pilot JSON, including
unsuccessful replicas. This is a diagnosis of bin reserves on the stationary
two-branch deck, not a test of the finite-marker refusal probability.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
PHYSICS = Path(__file__).resolve().parents[1]/"validation/physics"
sys.path.insert(0, str(PHYSICS))
import numpy as np
from solar_orbiter_joint_live import InfeasibleReservoir, ResolvedSlab
from solar_orbiter_joint_mesh_study import save
from solar_orbiter_qualification import controlled_deck


def study(path, output):
    """Replay the actual 50 s host batches at fixed density and initial spectrum.

    In the reference, dW_j=-nV/2 times the kinetic-energy current on the
    resonance strips belonging to j. All particles in the same host interval
    see W_j at its start. Compare W_j before, the signed interval debit and
    W_j after at the exact cut where each compiled replica refused. Comparing
    only branch totals can conceal the depletion of a weak bin.
    """
    raw = path.read_bytes()
    pilot = json.loads(raw)
    deck = controlled_deck()
    if (pilot["fixture_sha256"] != deck["fixture_sha256"] or pilot["density_per_m3"] != 250
            or pilot["plus_fraction"] != .75 or pilot["cuts_s"] != list(range(50, 2401, 50))):
        raise ValueError("pilot does not match the 250/m³ stationary full-window two-branch deck")
    group, = [g for g in pilot["groups"] if g["arm"] == "live"]
    failures = {}
    all_keys = set()
    for replica in group["replicas"]:
        key = str(replica["key"]["key_u64"])
        if key in all_keys:
            raise ValueError("pilot repeats a full-shell key")
        all_keys.add(key)
        if replica["returncode"] == 0 and replica["refusal"] is None:
            continue
        error = replica["refusal"]
        if (replica["returncode"] != 3 or not error or error["cause"] != "energy_overdraw"
                or error["branch"] not in (-1, 1) or not 0 <= error["bin"] < 128
                or error["t_s"] not in pilot["cuts_s"]
                or not 0 <= error["initial_magnetic_J"] < -error["requested_change_J"]):
            raise ValueError("pilot contains an incomplete run or a different failure")
        failures[key] = error
    if not failures:
        raise ValueError("pilot contains no per-bin overdraw to investigate")
    output.mkdir(parents=True, exist_ok=False)
    design = dict(pilot_sha256=hashlib.sha256(raw).hexdigest(), fixture_sha256=deck["fixture_sha256"],
                  mesh_and_phase=[(640, 0.), (960, .25), (1280, .5)],
                  source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                      [Path(__file__), *(PHYSICS/f for f in ("solar_orbiter_joint_live.py",
                        "solar_orbiter_joint_mesh_study.py", "solar_orbiter_joint_continuum.py",
                        "solar_orbiter_qualification.py", "solar_orbiter_inputs.py"))]},
                  full_shell_keys=sorted(all_keys), native_refusals=failures,
                  horizon_s=2400, host_s=50, reference_density_per_m3=250)
    save(output/"design.json", design)
    rows = []
    for cells, phase in design["mesh_and_phase"]:
        slab = ResolvedSlab(cells, minus_axis_offset_cells=phase, density=250.)
        state = slab.initial
        active = state.magnetic_J > 0
        minimum = 1.
        reference_bins = {}
        for t in pilot["cuts_s"]:
            try:
                new, payment = slab.advance(state, 50., frozen=False)
            except InfeasibleReservoir as exc:
                save(output/f"n{cells}-refusal.json", dict(cut_s=t, bin_slot=exc.index,
                     initial_magnetic_J=exc.stored_J, requested_change_J=exc.requested_J))
                raise
            # A reference debit must be visible in *both* the wave owner and
            # independently decoded relativistic kinetic energy. Keep the
            # frozen 1e-10 J source-suite work allowance on every batch.
            particle = slab.count_scale*float((new.population-state.population) @ slab.grid.kinetic_J)
            if abs(particle + 2*math.fsum(payment)) > 1.e-10:
                raise ArithmeticError("reference wave-bin current differs from kinetic readback")
            minimum = min(minimum, float(np.min(new.magnetic_J[active]/slab.initial.magnetic_J[active])))
            for key, witness in failures.items():
                if t == witness["t_s"]:
                    j = witness["bin"] + (slab.bins if witness["branch"] < 0 else 0)
                    reference_bins[key] = dict(before_J=state.magnetic_J[j], requested_J=payment[j],
                                               after_J=new.magnetic_J[j], seed_J=slab.initial.magnetic_J[j])
            state = new
        if reference_bins.keys() != failures.keys():
            raise ValueError("a refused native bin is missing its reference readback")
        row = dict(cells=cells, minus_axis_offset_cells=phase, matched_cuts=reference_bins,
                   min_any_bin_fraction_of_seed_including_initial=minimum)
        save(output/f"n{cells}.json", row)
        rows.append(row)
    save(output/"summary.json", dict(scope="independent finite-batch reserve sizing only", rows=rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    study(args.pilot, args.output)
