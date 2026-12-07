"""Run the fixed-budget 2-by-2 periodic Gauss support trial on one mesh."""

import argparse
from collections import Counter
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.sparse.csgraph import connected_components

from fo_gauss_linear_audit import STEPS, fields, jacobian, moment_rows, read_centres, read_markers


REGIONS = {"domain": (0, 16), "left-bulk": (0, 5), "left-flank": (5, 7),
           "central-gap": (7, 9), "right-flank": (9, 11), "right-bulk": (11, 16)}
STEPS_TOTAL = 128
PHASE = "phase2"
RANKS = 4
QUADRATURE_FLAG = "--double-axial-quadrature"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def json_file(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)
        stream.write("\n")


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def region_rows(n, region):
    lo, hi = REGIONS[region]
    x = np.arange(n**3) % n
    return (x >= lo*n//16) & (x < hi*n//16)


def audit_support(path, n, linear_events, event_status):
    """Check the signed request and its unavoidable norm on active rows.

    A CIC derivative column sums to zero because each particle's shape
    is a partition of unity. The row graph joins any centres touched by
    one displacement degree of freedom. Each connected active component
    therefore has a constant left null vector provided no nonzero
    derivative was excluded. Its mean request sets a lower bound on the
    unsupported volume norm, independently of GMRES or the line search.
    """
    snapshots = read_centres(path/"gauss-linear-centres.bin", n)
    ranks = [read_markers(path/f"gauss-linear-markers-r{r}.bin") for r in range(RANKS)]
    h = 8/n
    masks = {name: region_rows(n, name) for name in REGIONS}
    results = []
    for step, snapshot, *owners in zip_longest(STEPS, snapshots, *ranks):
        require(step is not None and snapshot is not None and all(x is not None for x in owners),
                "mismatched audit snapshot counts")
        wanted, image, active = snapshot
        data = np.concatenate(owners)
        # Differentiate the centre tents without the production solver.
        # Compare the tangent image before inspecting its residual.
        j = jacobian(data[:, :3], data[:, 3], n, h, active)
        require(np.array_equal(j.getnnz(axis=1) != 0, active), "incorrect active mask")
        checked_image = j @ data[:, 4:].ravel()
        norm = np.linalg.norm(wanted[active])
        require(np.linalg.norm(checked_image-image) <= 1e-10*norm,
                "independent tangent-image comparison failed")
        column_sum = float(np.abs(j.sum(axis=0)).max())
        require(column_sum <= 32*np.finfo(float).eps*np.abs(j.data).max(),
                "active rows lost part of a particle derivative")
        j.data[:] = 1.0
        active_rows = j[active]
        components, labels = connected_components(active_rows @ active_rows.T, directed=False)
        counts = np.bincount(labels)
        mean = np.bincount(labels, weights=wanted[active])/counts
        component_mode = mean[labels]
        # The regional value of the null projection describes where the
        # incompatible component lies. The Pythagorean lower bound
        # applies globally; restricted to a region the image can trade
        # charge with other rows in the same connected component.
        incompatible = np.zeros(n**3)
        incompatible[active] = component_mode
        result = {}
        for name, mask in masks.items():
            rows = mask & active
            signed = float(h**3*np.sum(wanted[rows], dtype=np.longdouble))
            issued = linear_events[(step, name)]
            scale = h**3*np.sum(np.abs(wanted[rows]))
            require(int(issued["active"]) == rows.sum() and int(issued["total"]) == mask.sum(),
                    f"{step}, {name}: solver and audit row counts disagree")
            require(abs(float(issued["signed"])-signed) <= 32*np.finfo(float).eps*scale,
                    f"{step}, {name}: signed active diagnostic disagrees")
            result[name] = {
                "active_rows": int(rows.sum()), "total_rows": int(mask.sum()),
                "signed_active": signed,
                "signed_excluded": float(h**3*np.sum(wanted[mask & ~active], dtype=np.longdouble)),
                "conservation_mode_norm": float(h**1.5*np.linalg.norm(incompatible[mask])),
                "unresolved_norm": float(h**1.5*np.linalg.norm(wanted[rows]-image[rows])),
            }
        results.append({"step": step, "outcome": event_status[step],
                        "components": components, "movable_markers": len(data),
                        "max_derivative_column_sum": column_sum, "regions": result})
    return results


def run(output, amps, deck, n, budgets, budget_hash, q, arm):
    refinement = "half-h" if n == 16 else "quarter-h"
    path = output/f"{arm}-q{q}"
    path.mkdir()
    argv = ["mpiexec", "--bind-to", "none", "-n", str(RANKS), str(amps),
            "--fo-gauss-pilot", "electron", arm, PHASE, "taper", refinement]
    if arm == "on":
        argv.extend(["--calibrated", *(format(budgets[name], ".17g") for name in REGIONS),
                     "--audit-linear"])
    else:
        argv.append("--write-requests")
    if q == 2:
        argv.append(QUADRATURE_FLAG)
    overrides = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
                 "AMPS_SCREEN_CURRENT_ESTIMATOR": "laboratory"}
    env = {k: v for k, v in os.environ.items() if not k.startswith("AMPS_SCREEN_")}
    env.update(overrides)
    json_file(path/"manifest.json", {"command": argv, "overrides": overrides,
                                    "budget_sha256": budget_hash, "deck_sha256": checksum(deck),
                                    "executable_sha256": checksum(amps),
                                    "cpu_affinity": sorted(os.sched_getaffinity(0))})
    start = time.monotonic()
    with (path/"run.log").open("x") as stream:
        execution = subprocess.run(argv, cwd=path, env=env, stdout=stream,
                                   stderr=subprocess.STDOUT, timeout=1800)
    require(execution.returncode == 0, f"{path}: AMPS or MPI exited with {execution.returncode}")
    lines = (path/"run.log").read_text().splitlines()
    pilot, = fields(lines, "FO_GAUSS_PILOT_V1")
    loading, = fields(lines, "FO_GAUSS_PILOT_LOADING")
    refinement, = fields(lines, "FO_GAUSS_REFINEMENT")
    solves, = fields(lines, "FO_GAUSS_PILOT_SOLVES")
    require((pilot["species"], pilot["arm"], pilot["phase"], int(pilot["ranks"]), int(pilot["steps"]))
            == ("electron", arm, PHASE, RANKS, STEPS_TOTAL), "pilot receipt mismatch")
    require((int(loading["axial_quadrature"]), int(loading["block_cells"])) == (q, n//2),
            "quadrature receipt mismatch")
    require((refinement["density"], int(refinement["mesh"]), float(refinement["spacing"]),
             float(refinement["dt"]), float(refinement["cadence"]), float(refinement["duration"]))
            == ("taper", n, 8/n, .125, .125, 16), "mesh/time receipt mismatch")
    require(int(solves["solves"]) == STEPS_TOTAL
            and int(solves["cap"]) == 30 and float(solves["tolerance"]) == 1e-6
            and int(solves["not_converged"]) == 0
            and int(solves["nonfinite"]) == 0 and float(solves["relative_residual"]) <= float(solves["tolerance"]),
            "electric solve verification failed")
    moments = list(moment_rows(lines))
    require([int(row["step"]) for row in moments] == list(range(STEPS_TOTAL+1)), "incomplete moments")
    # Existing result.json readers used the final (ion) repeated column.
    # Keep those aliases while publishing both species under explicit names.
    for row in moments:
        row.update({name: row["s1_"+name] for name in ("ux", "uy", "uz", "variance")})
    for name in ("s0_W", "s1_W"):
        np.testing.assert_allclose([x[name] for x in moments], 24., rtol=0, atol=1e-11)
    result = {"elapsed_s": time.monotonic()-start, "pilot": pilot, "solve": solves,
              "initial": moments[0], "final": moments[-1]}

    if arm == "off":
        detail, = fields(lines, "FO_GAUSS_PILOT_CALIBRATION")
        require(int(detail["mesh"]) == n and int(detail["samples"]) == STEPS_TOTAL+1
                and int(detail["axial_quadrature"]) == q and pilot["exposure"] == "control"
                and not list(fields(lines, "FO_GAUSS_EVENT")), "invalid OFF calibration/control receipt")
        density = path/"gauss-density-request.f64"
        data = np.fromfile(density, dtype="=f8").reshape(STEPS_TOTAL+1, n**3)
        h = 8/n
        implied = h**1.5*np.linalg.norm(data, axis=1)*4*np.pi*float(detail["gamma"])/float(detail["eta"])
        np.testing.assert_allclose(implied, [x["Rgamma"] for x in moments], rtol=1e-12, atol=1e-15)
        result.update({"request_file_sha256": checksum(density), "status": "PASS"})
    else:
        actual = list(fields(lines, "FO_GAUSS_REGION"))
        require({r["name"]: float(r["absolute"]) for r in actual} == budgets
                and all(float(r["relative"]) == .05 for r in actual),
                "driver changed a frozen absolute or relative allowance")
        for row in actual:
            lo, hi = REGIONS[row["name"]]
            require(row["first"] == f"{lo*n//16},0,0" and row["end"] == f"{hi*n//16},{n},{n}",
                    "incorrect physical region")
        events = list(fields(lines, "FO_GAUSS_EVENT"))
        requests = list(fields(lines, "FO_GAUSS_PILOT_REQUEST"))
        event_status = {int(e["step"]): e["status"] for e in events}
        require([int(e["step"]) for e in events] == [int(r["event"]) for r in requests]
                == list(range(1, STEPS_TOTAL+1)),
                "incomplete exposure ledger")
        resolved = [float(r["norm"]) > float(r["error"]) for r in requests]
        committed = [int(r["committed"]) == 1 for r in requests]
        require(all(c == (e["status"] == "applied") and (not c or r)
                    for c, e, r in zip(committed, events, resolved)),
                "event, arithmetic enclosure and commit ledgers disagree")
        met = sum(resolved) >= 32 and 2*sum(committed) >= sum(resolved)
        require((int(pilot["scheduled"]), int(pilot["resolved"]), int(pilot["commits"]), pilot["exposure"])
                == (STEPS_TOTAL, sum(resolved), sum(committed), "met" if met else "insufficient"),
                "exposure criterion does not agree with production")
        linear = {}
        step = 1
        for line in lines:
            for row in fields([line], "FO_GAUSS_BUDGET"):
                if row["phase"] == "linear":
                    linear[(step, row["region"])] = row
            if line.startswith("FO_GAUSS_EVENT "):
                step += 1
        audit, = fields(lines, "FO_GAUSS_LINEAR_AUDIT_V1")
        require((int(audit["mesh"]), int(audit["ranks"]), float(audit["spacing"]), float(audit["cap"]))
                == (n, RANKS, 8/n, 1/64), "linear audit or displacement cap mismatch")
        result.update({"status": "PASS" if met else "SKIPPED",
                       "event_outcomes": dict(Counter(event_status.values())),
                       "linear_refusals_by_region": {
                           name: sum(r["region"] == name and r["decision"] == "2"
                                     for r in linear.values()) for name in REGIONS},
                       "linear_active_rows_by_region": {
                           name: sorted({int(r["active"]) for r in linear.values() if r["region"] == name})
                           for name in REGIONS},
                       "max_excluded_norm_by_region": {
                           name: max((float(r["excluded"]) for r in linear.values() if r["region"] == name),
                                     default=0.) for name in REGIONS},
                       "signed_support_snapshots": audit_support(path, n, linear, event_status)})
    json_file(path/"result.json", result)
    print(n, arm, q, result["status"], pilot["resolved"], pilot["commits"],
          round(result["elapsed_s"], 1), flush=True)
    return result


def summarize(output, n, amps, deck, budget_hash):
    results = {}
    for q in (1, 2):
        results[q] = {}
        for arm in ("off", "on"):
            case = output/f"{arm}-q{q}"
            manifest = json.loads((case/"manifest.json").read_text())
            require((manifest["budget_sha256"], manifest["executable_sha256"], manifest["deck_sha256"])
                    == (budget_hash, checksum(amps), checksum(deck)), "inconsistent case provenance")
            results[q][arm] = json.loads((case/"result.json").read_text())
        require(results[q]["off"]["initial"] == results[q]["on"]["initial"],
                "correction arms started with different deposited moments")
    # Same-grid Q1 and Q2 preserve the initial centre and corner moments
    # exactly in exact arithmetic. Weight excludes roundoff accumulated
    # while summing many markers; the resulting residual must stay zero.
    q1 = np.fromfile(output/"off-q1"/"gauss-density-request.f64", dtype="=f8").reshape(STEPS_TOTAL+1, -1)
    q2 = np.fromfile(output/"off-q2"/"gauss-density-request.f64", dtype="=f8").reshape(STEPS_TOTAL+1, -1)
    np.testing.assert_array_equal(q1[0], np.zeros_like(q1[0]))
    np.testing.assert_array_equal(q2[0], q1[0])
    # Paired OFF differences describe sensitivity at the held-out phase.
    # They are never fed back to the frozen decision thresholds.
    differences = {name: float((8/n)**1.5*np.linalg.norm((q2-q1)[1:, region_rows(n, name)],
                                                       axis=1).max())
                   for name in REGIONS}
    json_file(output/"summary.json", {"mesh": n, "budget_sha256": budget_hash,
                                     "off_quadrature_sensitivity": differences, "pairs": results})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=(16, 32))
    parser.add_argument("amps", type=Path)
    parser.add_argument("deck", type=Path)
    parser.add_argument("frozen_budget", type=Path)
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--case", choices=("off-q1", "on-q1", "off-q2", "on-q2"),
                      help="run one arm in a shared campaign with a pre-copied frozen-budget.json")
    mode.add_argument("--summarize", action="store_true",
                      help="validate and consolidate the four completed case receipts")
    args = parser.parse_args()
    budget_path = args.frozen_budget.resolve()
    budget_hash = checksum(budget_path)
    budget = json.loads(budget_path.read_text())
    budgets = budget["budgets"]
    require(set(budgets) == set(REGIONS) and all(np.isfinite(x) and x > 0 for x in budgets.values()),
            "invalid frozen regional absolute allowances")
    require(budget["relative_limit"] == .05 and budget["pilot_phase"] == PHASE,
            "incompatible absolute allowance provenance")
    if args.case or args.summarize:
        require(json.loads((args.output/"frozen-budget.json").read_text()) == budget,
                "the saved common budget differs from the split-arm budget")
    else:
        args.output.mkdir()
        json_file(args.output/"frozen-budget.json", budget)
    amps, deck = args.amps.resolve(), args.deck.resolve()
    if args.case:
        arm, q = args.case.split("-q")
        run(args.output, amps, deck, args.n, budgets, budget_hash, int(q), arm)
    elif not args.summarize:
        for q in (1, 2):
            for arm in ("off", "on"):
                run(args.output, amps, deck, args.n, budgets, budget_hash, q, arm)
    require(checksum(budget_path) == budget_hash, "frozen budget changed during the campaign")
    if not args.case:
        summarize(args.output, args.n, amps, deck, budget_hash)


if __name__ == "__main__":
    main()
