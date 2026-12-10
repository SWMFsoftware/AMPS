"""Replay complete native B9 histories with independently constructed rates."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
from pathlib import Path

import numpy as np

from b11_benchmark_contract import digest
from b11_frozen_shadow import draw_open, key_state
from b9_feedback_evidence import init_panels, read_campaign
from run_b9_feedback_qualification import publish
from run_b11_legacy_benchmark import native_particles, rank_dir, read_contract, records


def advance_keyed(left, right, nodes, keys, depth, seconds, *, observe=None):
    """Advance one frozen host interval. Node, random word and depth are in/out.

    Rates are per host second. A particle spends unitless optical depth
    λ Δt in a residence interval at node hazard λ. The remaining depth
    survives a batch with insufficient exposure, including a zero-rate
    batch. An event at the exact cut belongs to the current Scatter call.
    Extended precision matches the native local clock arithmetic. Rates
    themselves come from the independent shell model. An optional observer
    receives local marker indices and the two node indices for accepted
    events. It consumes neither random words nor optical depth.
    """
    left, right = np.asarray(left, dtype=np.longdouble), np.asarray(right, dtype=np.longdouble)
    rate = left + right
    remaining = np.full(len(nodes), seconds, dtype=np.longdouble)
    active = np.flatnonzero(rate[nodes] > 0)
    events = 0
    while len(active):
        fresh = active[depth[active] == 0]
        depth[fresh] = -np.log(draw_open(keys, fresh).astype(np.longdouble))
        hazards = rate[nodes[active]]
        waits = depth[active] / hazards
        fires = waits <= remaining[active]
        cutoff = active[~fires]
        depth[cutoff] = np.maximum(0, depth[cutoff] - remaining[cutoff] * hazards[~fires])
        active = active[fires]
        time_left = remaining[active] - waits[fires]
        if np.any(time_left >= remaining[active]):
            raise ArithmeticError("keyed replay clock cannot advance")
        remaining[active] = time_left
        depth[active] = 0
        old = nodes[active]
        up = draw_open(keys, active).astype(np.longdouble) * rate[old] >= left[old]
        if np.any(np.where(up, right[old], left[old]) <= 0):
            raise ArithmeticError("keyed replay crossed a wall")
        nodes[active] += np.where(up, 1, -1)
        if observe is not None:
            observe(active, old, nodes[active])
        events += len(active)
        active = active[(remaining[active] > 0) & (rate[nodes[active]] > 0)]
    return events


def replay_arm(artifacts, case, step, steps, deck):
    """Compare exact marker destinations and events, then ledgers in total J.

    Compact receipts contain intermediate occupancies and endpoint marker
    identities. They support no direct comparison of intermediate residual
    depths. The replay carries its own depth and random word throughout.
    """
    integrated = case["model"] == "integrated"
    frozen = case["arm"].endswith("-frozen")
    owner = case["ranks"] - 1
    directory = rank_dir(artifacts, owner)
    cohorts = native_particles(artifacts, case["ranks"])
    initial, final = cohorts[0], cohorts[steps]
    if not initial or initial.keys() != final.keys():
        raise ValueError("keyed replay requires matching endpoint marker IDs")
    panels, fractions = init_panels(initial, deck, not integrated)
    indices = {-1: 0} if integrated else {j: j for j in np.flatnonzero(fractions)}
    before = np.zeros((steps, len(fractions)))
    after = np.zeros_like(before)
    seen = set()
    for row in records(directory/f"b9-native-bins-rank-{owner}.csv"):
        cut, index = int(row["interval"]), int(row["bin"])
        if not 0 <= cut < steps or index not in indices or (cut, index) in seen:
            raise ValueError("invalid keyed replay owner identity")
        if any(float(row[column]) != 0 for column in ("inactive_j_before", "inactive_j_after")):
            raise ValueError("keyed replay requires one active branch")
        seen.add((cut, index))
        before[cut, indices[index]] = float(row["magnetic_j_before"])
        after[cut, indices[index]] = float(row["magnetic_j_after"])
    if (len(seen) != steps*len(indices) or not np.isfinite(before).all()
            or not np.isfinite(after).all() or np.any(before < 0) or np.any(after < 0)
            or not np.array_equal(before[1:], after[:-1])
            or (frozen and not np.array_equal(before, after))):
        raise ValueError("incomplete or discontinuous keyed replay owner history")
    ledger = records(directory/f"b9-native-rank-{owner}.csv")
    if [int(row["interval"]) for row in ledger] != list(range(steps)):
        raise ValueError("keyed replay is missing a native event cut")
    counts = defaultdict(dict)
    for row in records(directory/f"b9-counts-{owner}.csv"):
        cut = int(row["cut"])
        node = float(row["primed_momentum"]), float(row["pitch"])
        amount = float(row["physical_count"])
        if node in counts[cut] or not math.isfinite(amount) or amount <= 0:
            raise ValueError("invalid keyed replay occupancy")
        counts[cut][node] = amount
    if set(counts) != set(range(steps+1)):
        raise ValueError("keyed replay requires every occupancy cut")
    events = np.zeros(steps, dtype=np.int64)
    by_bin = np.zeros_like(before)
    for panel in panels:
        nodes = panel.state.copy()
        keys = key_state(case["seed"], panel.ids)
        depth = np.zeros(len(nodes), dtype=np.longdouble)
        momentum = initial[int(panel.ids[0])]["primed_momentum"]
        resonant = np.zeros(len(panel.pitch), dtype=bool)
        resonant[nodes] = [bool(initial[int(i)]["resonant"]) for i in panel.ids]
        chain, psi = panel.generator(before[0])
        seed = before[0, 0]
        if integrated and seed <= 0:
            raise ValueError("integrated keyed replay requires a positive seed")
        for cut in range(steps+1):
            amounts = np.bincount(nodes, panel.weight, minlength=len(panel.pitch))
            for i in np.flatnonzero(resonant):
                native_count = counts[cut].pop((momentum, panel.pitch[i]), 0.)
                if not math.isclose(amounts[i], native_count, rel_tol=3e-14):
                    raise ArithmeticError(f"keyed replay occupancy differs at cut {cut}")
            if cut == steps:
                break
            if integrated:
                # Q(W) = W/W_seed Q_seed. Reapply the local host interval
                # cut rather than summing effective times in double.
                scale = np.longdouble(before[cut, 0])/seed
            else:
                scale = 1
                chain, psi = panel.generator(before[cut])
            # Sum signed work via the bin-pitch potentials. Their discrete
            # gradients are per-link particle energy changes at fixed p′.
            events[cut] += advance_keyed(chain.left.astype(np.longdouble)*scale,
                                         chain.right.astype(np.longdouble)*scale,
                                         nodes, keys, depth, step)
            delta_counts = np.bincount(nodes, panel.weight, minlength=len(panel.pitch)) - amounts
            by_bin[cut] += delta_counts @ psi
        if any(final[int(identity)]["pitch"] != panel.pitch[node] or
               final[int(identity)]["primed_momentum"] != momentum or
               final[int(identity)]["weight"] != weight
               for identity, node, weight in zip(panel.ids, nodes, panel.weight)):
            raise ArithmeticError("keyed replay final marker state differs")
    if any(counts.values()):
        raise ValueError("keyed replay found unknown occupied nodes")
    work_error = payment_error = 0.
    for cut, row in enumerate(ledger):
        work = float(row["particle_change_total_j"])
        holding = float(row["holding_total_j"])
        if not math.isfinite(work) or not math.isfinite(holding) or int(row["events"]) != events[cut]:
            raise ArithmeticError(f"keyed replay event ledger differs at cut {cut+1}")
        work_error = max(work_error, abs(work - by_bin[cut].sum()))
        payment = by_bin[cut] + 2*(after[cut] - before[cut])
        payment_error = max(payment_error, abs(holding-work) if frozen else
                            max(abs(holding), np.max(np.abs(payment))))
    # The existing B9 compact ledger gate includes velocity, count, owner
    # and summation roundoff on this fixture. Reuse the same 3e-14 J limit.
    if max(work_error, payment_error) > 3e-14:
        raise ArithmeticError("keyed replay signed work or wave payment differs")
    return dict(cuts=steps, particles=len(initial), events=int(events.sum()),
                work_error_j=work_error, payment_error_j=payment_error)


def replay_trial(task):
    directory, row, step, steps = task
    _, deck = read_contract()
    artifacts = directory/row["check"]/"report/B11N01/replicate-0"
    try:
        return dict(check=row["check"], status="PASS",
                    **replay_arm(artifacts, row["case"], step, steps, deck))
    except (ArithmeticError, ValueError) as error:
        return dict(check=row["check"], status="FAIL", reason=str(error))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--key", type=int, help="filter to one development key")
    args = parser.parse_args()
    manifest, rows = read_campaign(args.campaign)
    cfg = manifest["config"]
    selected = [row for row in rows if args.key is None or row["case"]["seed"] == args.key]
    if not selected or any(row["status"] != "PASS" or row["observer"] != "compact"
                           for row in selected):
        raise ValueError("development replay requires complete compact arm histories")
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(replay_trial, [(args.campaign, row, cfg["host_step_s"],
                                               cfg["host_steps"]) for row in selected]))
    publish(args.output, dict(scope="development pathwise replay, no mean-law certificate",
                             campaign_sha256=digest(args.campaign/"results.json"), results=results))
    return int(any(row["status"] != "PASS" for row in results))


if __name__ == "__main__":
    raise SystemExit(main())
