"""Linked B12 fixed-key controls through the B11 stationary host witness."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

from b11_benchmark_contract import Case, STORAGE
from b11_conditional_replay import shell_chain
from b11_frozen_shadow import key_state
from b9_keyed_replay import advance_keyed
from b12_paired_comparison import check_committed_exchange
from b12_paired_contract import (FIXTURE, NATIVE_DECK, b_null_cases, b_null_name,
                                 check_b_null_report, digest, fixture, load)
from run_b11_legacy_benchmark import (grid, native_particles, rank_dir, read_contract, records,
                                      score_artifacts, shape)
from run_b12_paired_models import write_report


def check_marker(predicted_pitch, predicted_depth, observed, depth_allowance):
    if predicted_pitch != float(observed["pitch"]):
        raise ArithmeticError("B12 keyed endpoint differs")
    depth = float(observed["depth"])
    if not math.isfinite(depth) or depth < 0 or abs(predicted_depth-depth) > depth_allowance:
        raise ArithmeticError("B12 keyed carried depth differs")


def check_events(predicted, observed):
    if predicted != observed:
        raise ArithmeticError("B12 keyed event path differs")


def replay_null(artifacts, case, cfg, deck, work_history):
    """Replay each marker across both host cuts and decode link work in J.

    Under fixed waves the same birth/death generator applies in both host
    intervals. The independent link conductances determine rates in s^-1.
    The native per-marker mark stream supplies the direction and exponential
    optical depth. Work is w γ_A v_A p′ Δμ and holding work has that sign.
    """
    owner = case.ranks-1
    path = rank_dir(artifacts, owner)
    cuts, observed = defaultdict(dict), defaultdict(list)
    for row in records(path/f"b11-clocks-{owner}.csv"):
        cut, identity = int(row["cut"]), int(row["id"])
        if identity in cuts[cut] or int(row["cell"]) != 10:
            raise ValueError("duplicate B12 clock or incorrect owner cell")
        cuts[cut][identity] = row
    steps = cfg["host_steps"]
    if (set(cuts) != set(range(steps+1)) or
            any(rows.keys() != cuts[0].keys() for rows in cuts.values())):
        raise ValueError("incomplete B12 null clock report")
    for row in records(path/f"b11-events-{owner}.csv"):
        cut, identity = int(row["interval"]), int(row["id"])
        if not 1 <= cut <= steps or identity not in cuts[0]:
            raise ValueError("unknown B12 event cut or marker")
        observed[cut, identity].append((float(row["mu_from"]), float(row["mu_to"]),
                                        int(row["reported_bin"])))

    edges, integrals = grid(deck, 128, 32)
    groups = defaultdict(list)
    for identity, row in sorted(cuts[0].items()):
        groups[float(row["primed_momentum"])].append(identity)
        check_marker(float(row["pitch"]), 0., row, 0.)
    predicted, work, operands = {}, defaultdict(list), defaultdict(list)
    carried, event_count = 0, 0
    for momentum, ids in groups.items():
        weights = np.array([float(cuts[0][i]["weight"]) for i in ids])
        pitch, nodes = np.unique([float(cuts[0][i]["pitch"]) for i in ids], return_inverse=True)
        chain, _, _ = shell_chain(deck, edges, integrals, momentum, pitch,
                                  integrals/integrals.sum(), shape)
        random_words = key_state(case.seed, np.array(ids, dtype=np.uint64))
        depth = np.zeros(len(ids), dtype=np.longdouble)
        # The independent/native link-rate allowance is 1e-12 relative.
        # Optical depth error accumulates at most as that rate error times
        # the elapsed host seconds and the largest available hazard. Include
        # a floating-point allowance for stored depths and subtracts.
        elapsed_rate_bound = max(chain.rate)*cfg["host_step_s"]
        for cut in range(1, steps+1):
            events = defaultdict(list)

            def mark(markers, source, target):
                for i, a, b in zip(markers, pitch[source], pitch[target]):
                    k = deck.gamma_a*deck.charge*deck.field/(momentum*abs((a+b)/2))
                    bin_index = int(edges.searchsorted(k, side="right")-1)
                    events[ids[i]].append((float(a), float(b), bin_index))
                    scale = weights[i]*deck.gamma_a*deck.alfven*momentum
                    work[cut].append(scale*(b-a))
                    operands[cut].append(scale*(abs(b)+abs(a)))

            event_count += advance_keyed(chain.left, chain.right, nodes, random_words,
                                         depth, cfg["host_step_s"], observe=mark)
            for i, identity in enumerate(ids):
                row = cuts[cut][identity]
                if (float(row["primed_momentum"]) != momentum or
                        float(row["weight"]) != weights[i]):
                    raise ValueError("B12 null marker changed speed or weight")
                bound = cut*1e-12*elapsed_rate_bound + 64*np.finfo(float).eps*(1+depth[i])
                check_marker(pitch[nodes[i]], depth[i], row, bound)
                check_events(events[identity], observed.pop((cut, identity), []))
                predicted[cut, identity] = (float(pitch[nodes[i]]), tuple(events[identity]))
                carried += depth[i] > 0
    if observed or not carried or not event_count:
        raise ArithmeticError("B12 null did not witness jumps and carried depth")
    ledgers = records(path/f"b9-native-rank-{owner}.csv")
    particles = native_particles(artifacts, case.ranks)
    cumulative = 0.
    for cut, ledger in enumerate(ledgers, 1):
        expected = math.fsum(work[cut])
        cumulative += expected
        allowance = 64*np.finfo(float).eps*(2. + math.fsum(operands[cut]))
        # The fixed-wave reservoir pays the independently replayed work.
        if abs(float(ledger["holding_total_j"])-expected) > allowance:
            raise ArithmeticError("B12 keyed frozen holding work differs")
        if abs(work_history[cut]-cumulative) > cut*allowance:
            raise ArithmeticError("B12 keyed frozen particle work differs")
        def momentum(row):
            parallel = case.orientation*row["v_line_m_per_s"]
            perpendicular = row["v_normal_m_per_s"]
            mass_gamma = deck.mass/math.sqrt(1-(math.hypot(parallel, perpendicular)/deck.c)**2)
            return mass_gamma*parallel, mass_gamma*perpendicular

        cohort = [(old["weight"], *momentum(old), *momentum(particles[cut][identity]))
                  for identity, old in particles[cut-1].items()]
        # The full native waveform has already been checked to be exactly
        # fixed by score_artifacts. Use the branch total for this additional
        # field-aligned kinematic and closed-cell holding-work check.
        check_committed_exchange(cohort, [1.], [1.], float(ledger["holding_total_j"]),
                                 deck.mass, deck.c, deck.alfven, case.branch, True)
    return {"markers": len(cuts[0]), "cuts": steps, "events": int(event_count),
            "carried_markers": int(carried), "final_work_j": cumulative,
            "path_sha256": hashlib.sha256(repr(sorted(predicted.items())).encode()).hexdigest()}


def run(args, root, started, model, ranks):
    contract, deck = read_contract()
    cfg = contract["smoke"]
    case = Case(model, "feedback-null-frozen", 1, 1, ranks, cfg["representatives"], cfg["seed"])
    key = b_null_name(model, ranks)
    case_dir = root/key
    case_dir.mkdir()
    report, request = case_dir/"report", case_dir/"request.txt"
    request.write_text(f"srcsep-b11-depth-v1 {case.arm} 1 1 {cfg['host_step_s']} "
                       f"{cfg['host_steps']} {case.representatives} {case.seed} {cfg['density_per_m3']}\n")
    command = [args.mpiexec, "-n", str(ranks), str(args.amps), "--test", "B11N01",
               "--test-input", str(request), "--test-output", str(report), "--test-output-dir",
               str(case_dir/"artifacts"), "--shock-model", "analytical", "--turbulence-model", model,
               "--turbulence-source", STORAGE[model], "--coupling", "off", "--cascade", "off",
               "--reflection", "off"]
    row = {"check": key, "status": "ERROR", "request_sha256": digest(request), "command": command,
           "log": str(Path(key)/"native.log")}
    entered = time.monotonic()
    try:
        with tempfile.TemporaryDirectory(dir=case_dir) as scratch, (root/row["log"]).open("x") as log:
            remaining = args.timeout_s-(time.monotonic()-started)
            if remaining <= 0:
                raise TimeoutError("B12 null campaign deadline has expired")
            native = subprocess.run(command, cwd=scratch, stdout=log, stderr=subprocess.STDOUT,
                                    env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=remaining)
        native_path = report/"results.json"
        entry, = load(native_path)["results"]
        if entry["id"] != "B11N01" or (native.returncode == 0) != (entry["status"] == "PASS"):
            raise ValueError("B12 null native identity or exit status differs")
        row["native_sha256"] = digest(native_path)
        if entry["status"] == "FAIL":
            raise ArithmeticError(entry["message"])
        if entry["status"] != "PASS":
            raise ValueError(entry["message"])
        artifacts = report/"B11N01"/"replicate-0"
        metrics = {m["name"]: m["value"] for m in entry["metrics"]}
        audit = score_artifacts(artifacts, case, metrics, cfg, contract, deck)
        row["metrics"] = replay_null(artifacts, case, cfg, deck, audit["work_history_j"])
        row["raw_sha256"] = {str(p.relative_to(root)): digest(p)
                             for p in sorted(artifacts.rglob("*.csv"))}
        row.update(status="PASS", reason="fixed-key null events, carrying depth and holding work")
    except (ArithmeticError, AssertionError) as error:
        row.update(status="FAIL", reason=str(error))
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as error:
        row.update(status="ERROR", reason=str(error))
    return {**row, "process_wall_s": time.monotonic()-entered}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", type=Path, required=True)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout-s", type=int, default=180)
    args = parser.parse_args()
    if not 1 <= args.jobs <= 4 or not 0 < args.timeout_s <= 600:
        parser.error("bounded B12 null requires at most four processes and 600 seconds")
    fixture(FIXTURE)
    started = time.monotonic()
    args.amps = args.amps.resolve(strict=True)
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    sha = digest(args.amps)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = [pool.submit(run, args, root, started, model, ranks) for model, ranks in b_null_cases()]
        rows = [job.result() for job in runs]
    payload = {"schema": 1, "build_revision": args.build_revision, "amps_sha256": sha,
               "native_deck_sha256": digest(NATIVE_DECK), "results": rows,
               "duration_s": time.monotonic()-started}
    write_report(root, payload)
    checks = check_b_null_report(payload, root, args.build_revision, args.amps)
    for row in rows:
        print(row["status"], row["check"], row["reason"], flush=True)
    return int(any(row["status"] != "PASS" for row in rows) or any(c[1] != "PASS" for c in checks))


if __name__ == "__main__":
    raise SystemExit(main())
