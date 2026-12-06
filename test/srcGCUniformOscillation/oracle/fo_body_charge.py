#!/usr/bin/env python3
"""Run the physical sphere transfer, correction shadow and paired restart cards."""
import argparse
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import re
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("binary", type=Path)
parser.add_argument("results", type=Path)
parser.add_argument("--k1-bounded", type=Path, help="scored bounded K1 prerequisite summary.json")
suite = parser.add_mutually_exclusive_group()
suite.add_argument("--maxwell-only", action="store_true", help="run the three closed-volume mesh/timestep settings only")
suite.add_argument("--accounting-only", action="store_true", help="run the impact, correction and restart controls only")
args = parser.parse_args()
binary = args.binary.resolve(strict=True)
root = args.results.resolve()
root.mkdir(parents=True, exist_ok=False)
rows = []


def ballistic_flux_error(case, charge):
    """Signed final (Q_flux-Q_free)/abs(Q), in the zero-self-force limit.

    For drift along +z the outgoing particle has the opposite charge to
    the incident one. Integrating its corner CIC deposit over the plane z=6
    gives a flux -Q (v/h) T(z). The initial incident partner has velocity
    -v and charge +Q, so its single assembled midpoint current has the same
    sign. With both transverse shapes wholly inside the face, their plane
    sums are one. All inputs are dyadic; the prediction is evaluated exactly.
    """
    spacing = Fraction(1, 2) if case == "maxwell-fine" else Fraction(1)
    dt = Fraction(1, 8) if case == "maxwell-halfdt" else Fraction(1, 4)
    z0, dz = Fraction(667, 128), dt / 4

    def face_hat(z):
        return max(0, 1 - abs(z - 6) / spacing)

    # Ampère's law gives minus integrated outward current as the equivalent
    # charge in the cube. At the final time its independent free charge is Q.
    charge_fraction = dz / spacing * (
        face_hat(z0) + sum(face_hat(z0 + n * dz) for n in range(int(6 / dt))))
    return float((charge_fraction - 1) * (1 if charge > 0 else -1))


def run(folder, ranks, spec, case, checkpoint=None):
    folder.mkdir()
    cmd = ["mpiexec", "-n", str(ranks), str(binary), "--fo-body-charge", spec, case]
    if checkpoint is not None:
        cmd.append(os.path.relpath(checkpoint, folder))
    with (folder / "run.log").open("w") as log:
        p = subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                           env={**os.environ, "OMP_NUM_THREADS": "1", "AMPS_SCREEN_CURRENT_ESTIMATOR": "laboratory"})
    text = (folder / "run.log").read_text()
    if case == "restart-wrong-material":
        if p.returncode and "ECSIM_RESTART_INCOMPATIBLE_DESCRIPTOR" in text:
            return
        raise AssertionError("wrong material did not produce the expected refusal")
    if re.search(r"^FO_(BODY_MAXWELL|BODY_CORRECTION|INSULATING_BODY)_V1 .* FAIL$", text, re.M):
        raise AssertionError("linked physical criterion failed")
    if p.returncode or not re.search(r"^FO_(BODY_MAXWELL|BODY_RESTART|BODY_CORRECTION|INSULATING_BODY)_V1 ", text, re.M):
        raise RuntimeError(f"missing receipt or MPI exit {p.returncode}")
    if checkpoint is None and not re.search(r"^FO_(BODY_MAXWELL|BODY_CORRECTION|INSULATING_BODY)_V1 .* PASS$", text, re.M):
        raise RuntimeError("missing scorer verdict")
    if case.startswith("maxwell-"):
        receipt = re.search(r"^FO_BODY_MAXWELL_V1 (.+) PASS$", text, re.M)
        fields = dict(entry.split("=", 1) for entry in receipt.group(1).split() if "=" in entry)
        values = {key: float(fields[key]) for key in ("representedQ", "finalErrorOverAbsQ",
                  "peakErrorOverAbsQ", "maxQuadratureErrorOverAbsQ", "peakAmpereRemainderOverAbsQ")}
        if not all(math.isfinite(x) for x in values.values()):
            raise RuntimeError("nonfinite flux diagnostic")
        predicted = ballistic_flux_error(case, values["representedQ"])
        values["ballisticFinalErrorOverAbsQ"] = predicted
        values["departureFromBallistic"] = values["finalErrorOverAbsQ"] - predicted
        return values


def state(folder, step):
    result = {}
    for f in folder.glob(f"body-state-{step}-*.dat"):
        for line in f.read_text().splitlines():
            key, *data = line.split()
            if int(key) in result or len(data) != 4:
                raise RuntimeError("duplicated centre or corrupt columns")
            vector = tuple(float(x) for x in data)
            if not all(math.isfinite(x) for x in vector):
                raise RuntimeError("nonfinite state")
            result[int(key)] = vector
    if set(result) != set(range(512)):
        raise RuntimeError("incomplete 8^3 physical lattice")
    return result


def compare_restart(folder, ranks, spec):
    checkpoint = folder / "checkpoint"
    for action in ("whole", "save", "resume", "wrong-material"):
        run(folder / action, ranks, spec, "restart-" + action, checkpoint)
    difference = [0.] * 4
    peak = [0., 0.]
    for step in range(7):
        whole = state(folder / "whole", step)
        for name in (["save"] if step < 3 else ["save", "resume"] if step == 3 else ["resume"]):
            actual = state(folder / name, step)
            for key, vector in whole.items():
                for j in range(4):
                    difference[j] = max(difference[j], abs(actual[key][j] - vector[j]))
                # Exact byte-level recovery of both serialized densities at
                # reload. Compare with the writer, avoiding MPI sum-order
                # assumptions about two independent pre-checkpoint runs.
                if step == 3 and name == "save":
                    peak[0] = max(peak[0], abs(actual[key][0]))
                    peak[1] = max(peak[1], abs(actual[key][1] - actual[key][0]))
        if step == 3:
            writer = state(folder / "save", step)
            reader = state(folder / "resume", step)
            if any(tuple(x.hex() for x in writer[k][:2]) != tuple(x.hex() for x in reader[k][:2]) for k in writer):
                raise AssertionError("stored body charge changed on read")
    # Use the prescribed local NORM charge enclosure for re-deposition. Both
    # charge levels enter R with nonnegative weights summing to one; the
    # additional 512 eps term bounds the independently scored divergence in
    # this small-amplitude field fixture (covered by bounded K1).
    bound = 2e-11
    residual_bound = 4 * math.pi * bound + 512 * 2.**-52
    if min(peak) <= 100 * bound or max(difference[:2]) > bound or max(difference[2:]) > residual_bound:
        raise AssertionError(f"reservoir restart discrepancy {difference}, split signal {peak}")
    return {"difference_old_new_Rgamma_Rhalf": difference, "split_signal": peak}


def check(name, operation):
    try:
        metrics = operation() or {}
        rows.append({"case": name, "status": "PASS", **metrics})
    except AssertionError as exc:
        rows.append({"case": name, "status": "FAIL", "detail": str(exc)})
    except (OSError, KeyError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        rows.append({"case": name, "status": "ERROR", "detail": str(exc)})
    print(rows[-1], flush=True)


k1 = {}
if args.k1_bounded:
    k1 = {(c.get("ranks"), c.get("split")): c.get("status")
          for c in json.loads(args.k1_bounded.read_text())["cases"]}
for ranks in (1, 4):
    for species in ("electron", "ion"):
        for mode in (() if args.accounting_only else ("maxwell-base", "maxwell-halfdt", "maxwell-fine")):
            name = f"{ranks}-{species}-{mode}"
            check(name, lambda: run(root / name, ranks, species, mode))
        if args.maxwell_only:
            continue
        for mode in ("store", "omit", "corr-store", "corr-reference", "corr-omit", "corr-protected", "corr-remote"):
            name = f"{ranks}-{species}-{mode}"
            check(name, lambda: run(root / name, ranks, species, mode))
        name = f"{ranks}-{species}-restart"
        if all(k1.get((ranks, split)) == "PASS" for split in (3, 4)):
            folder = root / name
            folder.mkdir()
            check(name, lambda: compare_restart(folder, ranks, species))
        else:
            rows.append({"case": name, "status": "SKIPPED", "detail": "bounded plain K1 prerequisite pending"})
(root / "summary.json").write_text(json.dumps(rows, indent=2) + "\n")
raise SystemExit(any(r["status"] in ("ERROR", "FAIL") for r in rows))
