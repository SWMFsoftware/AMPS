"""Measure finite-time two-branch work scatter and cost on the compiled kernel.

This controlled pilot measures scatter and wall time for 3, 15 and 60
representatives per stratum. With --early-feedback it also measures both arms
at 250 SEP/m³ with the selected host step. These small samples cannot qualify a
2,400-second history, or the probability of exhausting a live reservoir.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

PHYSICS = Path(__file__).resolve().parents[1] / "validation/physics"
sys.path.insert(0, str(PHYSICS))
from solar_orbiter_qualification import campaign_seeds, controlled_deck
from solar_orbiter_shell_mesh import wall_quadrature


def run(probe, seed, representatives, deck, shell, spacing, cuts, frozen, density, retain_bins=False):
    """Advance fixed physical strata using independently keyed representatives."""
    mass = float(deck["physical_proton"]["mass_kg"])
    cell = deck["cell"]
    header = (cell["field_t"], mass * float(cell["number_density_per_m3"]), mass,
              deck["physical_proton"]["charge_c"], deck["permeability_H_per_m"],
              deck["light_speed_m_per_s"], spacing, .75, cell["volume_m3"], len(shell))
    lines = [" ".join(map(str, header)), f"{seed} {representatives} {int(frozen)} {len(cuts)}",
             " ".join(map(str, cuts))]
    for row in shell:
        lines.append(" ".join(map(str, (row["branch"], row["primed_momentum_kg_m_s"],
            row["pitch"], density*row["represented_count"], row["wall_side"]))))
    start = time.monotonic()
    mode = "--history-pilot-bins" if retain_bins else "--history-pilot"
    proc = subprocess.run([probe, mode], input="\n".join(lines) + "\n",
                          capture_output=True, text=True, check=False)
    receipt = dict(seconds=time.monotonic()-start, returncode=proc.returncode,
                   diagnostic=proc.stderr.strip(), cuts=[], refusal=None)
    for line in proc.stdout.splitlines():
        if line.startswith("BIN "):
            _, cut, branch, index, initial, requested, published = line.split()
            row = receipt["cuts"][-1]
            if not retain_bins or float(cut) != row["t_s"] or branch not in ("1", "-1"):
                raise ValueError("unexpected spectral ledger row")
            vector = row["magnetic_bins_J"]["plus" if branch == "1" else "minus"]
            numbers = list(map(float, (initial, requested, published)))
            if int(index) != len(vector) or not all(map(math.isfinite, numbers)) or min(numbers[::2]) < 0:
                raise ValueError("invalid or out-of-order spectral ledger")
            vector.append(numbers)
            continue
        if line.startswith("REFUSED "):
            _, cut, cause, code, branch, bin_index, before, requested = line.split()
            receipt["refusal"] = dict(t_s=float(cut), cause=cause, status_code=int(code),
                                      branch=int(branch), bin=int(bin_index),
                                      initial_magnetic_J=float(before), requested_change_J=float(requested))
            continue
        cut, plus, minus, work, events, stored_plus, stored_minus, drift_plus, drift_minus = line.split()
        row = dict(t_s=float(cut), plus_requested_J=float(plus), minus_requested_J=float(minus),
                   particle_work_J=float(work), events=int(events),
                   plus_published_J=float(stored_plus), minus_published_J=float(stored_minus),
                   plus_predictable_J=float(drift_plus), minus_predictable_J=float(drift_minus))
        if not all(math.isfinite(value) for value in row.values()):
            raise ValueError("nonfinite pilot output")
        if retain_bins:
            row["magnetic_bins_J"] = {"plus": [], "minus": []}
        receipt["cuts"].append(row)
    if proc.returncode == 0 and [row["t_s"] for row in receipt["cuts"]] != cuts:
        raise ValueError("incomplete compiled history")
    if (proc.returncode == 3) != (receipt["refusal"] is not None):
        raise ValueError("inconsistent typed refusal and process exit")
    if retain_bins:
        audit_bins(receipt["cuts"], frozen)
    return receipt


def audit_bins(cuts, frozen):
    """Check actual pre/post storage and the signed mark receipts at every cut.

    Stored joules have one binary64 rounding per host cut. Bound that rounding
    using the local energy scale accumulated across cuts, including bins that
    subsequently drain. A frozen arm must preserve the initial store exactly.
    Independently sum the 128 requested payments to recover each branch total.
    """
    initial_by_branch = {}
    rounding = {"plus": [0.]*128, "minus": [0.]*128}
    cumulative_scale = {"plus": 0., "minus": 0.}
    eps = sys.float_info.epsilon
    for cut in cuts:
        for branch, rows in cut["magnetic_bins_J"].items():
            if len(rows) != 128:
                raise ValueError("incomplete spectral ledger")
            initial = [row[0] for row in rows]
            if initial_by_branch.setdefault(branch, initial) != initial:
                raise ValueError("initial spectrum changed between cuts")
            for j, (before, request, after) in enumerate(rows):
                rounding[branch][j] += eps*max(after, sys.float_info.min)
                if frozen and before != after:
                    raise ValueError("frozen bin changed")
                if not frozen and abs((after-before)-request) > rounding[branch][j] + 4*eps*abs(request):
                    raise ValueError("live bin publication disagrees with realized work")
            requests = [row[1] for row in rows]
            cumulative_scale[branch] += math.fsum(map(abs, requests))
            if abs(math.fsum(requests)-cut[branch+"_requested_J"]) > 8*eps*cumulative_scale[branch]:
                raise ValueError("sum of bin work disagrees with branch work")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--early-feedback", action="store_true",
                        help="measure live and frozen arms independently at 50 and 100 s")
    parser.add_argument("--host-step", type=float, choices=(50., 25., 12.5), default=50.,
                        help="early-feedback host interval in plasma seconds; reuse pilot keys across refinements")
    parser.add_argument("--refine-strata", action="store_true",
                        help="double both preparation quadratures at unchanged pitch mesh and density")
    parser.add_argument("--precision-pilot", action="store_true",
                        help="use 16 fresh replicas per arm at the refined 60-representative, 50 s-step deck")
    parser.add_argument("--full-window-pilot", action="store_true",
                        help="time four fresh replicas per arm through 2,400 s at 60 representatives")
    parser.add_argument("--retain-bin-ledger", action="store_true",
                        help="archive initial, cumulatively requested and published magnetic joules per bin")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("output exists; choose a fresh receipt")
    if args.precision_pilot and args.full_window_pilot:
        parser.error("choose one pilot design")
    extended_pilot = args.precision_pilot or args.full_window_pilot
    if extended_pilot and not (args.early_feedback and args.refine_strata and args.host_step==50.):
        parser.error("the extended pilot designs require --early-feedback --refine-strata --host-step 50")
    # Record the generation code and executable before drawing a replica.
    # A live editing session must never silently attach a later file hash
    # to a receipt from an already-loaded module or running executable.
    sources = (Path(__file__).resolve(), PHYSICS / "solar_orbiter_qualification.py",
               PHYSICS / "solar_orbiter_shell_mesh.py", args.probe.resolve(strict=True))
    provenance = {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in sources}
    deck = controlled_deck()
    # A coarse but explicit common phase-space preparation for COST only.
    # Deposit the accessible half dual cell at the corresponding canonical
    # wall; a purely interior Gauss rule gives biased initial branch work.
    # The V and density (1 SEP/m³) fix each stratum's represented count.
    spacing = .04
    speed_order, pitch_order = (8, 4) if args.refine_strata else (4, 2)
    shell = wall_quadrature(speed_order, pitch_order, spacing)
    if not args.early_feedback and args.host_step != 50.:
        parser.error("--host-step applies only to --early-feedback")
    end_time = 2400. if args.full_window_pilot else 100.
    cuts = ([j*args.host_step for j in range(1, int(end_time/args.host_step)+1)]
            if args.early_feedback else [.5, 1., 2.])
    density = 250. if args.early_feedback else 1.
    arms = ("live", "frozen") if args.early_feedback else ("frozen",)
    groups = []
    for representatives in ((60,) if extended_pilot else (3, 15, 60)):
        for arm in arms:
            # Distinct arm keys: an imposed common-random-number coupling
            # would require its own coverage demonstration. The physical
            # strata and backgrounds are identical in the two arms.
            window = "early" if args.early_feedback else "frozen-short"
            prep = f"{window}-h004-r{representatives}"
            if args.refine_strata:
                prep += "-s8-p4"
            purpose = "pilot-precision" if args.precision_pilot else "pilot"
            if args.full_window_pilot:
                purpose = "pilot-full-window"
            count = 16 if args.precision_pilot else 4
            seeds = campaign_seeds([(purpose, prep, i, "B-"+arm) for i in range(count)], 64)
            def one_replica(key):
                return dict(key=key, **run(args.probe.resolve(), key["key_u64"], representatives,
                                           deck, shell, spacing, cuts, arm=="frozen", density,
                                           retain_bins=args.retain_bin_ledger))

            # The complete-window pilot uses four independent, serial CPU
            # processes. Keep every output in seed order, including early
            # refusals; no rejected replicate frees a seed for replacement.
            if args.full_window_pilot:
                with ThreadPoolExecutor(max_workers=4) as pool:
                    reps = list(pool.map(one_replica, seeds))
            else:
                reps = [one_replica(key) for key in seeds]
            group = dict(arm=arm, representatives=representatives, particles=len(shell)*representatives,
                         max_particle_count_weight=max(row["represented_count"] for row in shell)
                                                   * density / representatives,
                         replicas=reps)
            # Each key is one full shell. Never estimate the target from
            # accepted-only runs. Archive every rejected batch and partial
            # trajectory so the first failing physical interval is visible.
            if all(row["returncode"] == 0 for row in reps):
                group["work_by_cut"] = []
                for i, cut in enumerate(cuts):
                    summary = {"t_s": cut}
                    for name in ("plus_requested_J", "minus_requested_J", "particle_work_J",
                                 "plus_predictable_J", "minus_predictable_J"):
                        values = [row["cuts"][i][name] for row in reps]
                        summary[name] = dict(mean=statistics.mean(values),
                                             descriptive_se=statistics.stdev(values)/math.sqrt(len(values)))
                    group["work_by_cut"].append(summary)
            groups.append(group)
    receipt = dict(scope="source kernel, pilot sizing only", spacing=spacing,
                   speed_order=speed_order, pitch_order_per_subinterval=pitch_order, density_per_m3=density,
                   plus_fraction=.75, strata=len(shell), fixture_sha256=deck["fixture_sha256"],
                   cuts_s=cuts, retain_bin_ledger=args.retain_bin_ledger,
                   probe_sha256=provenance[str(sources[-1])], pilot_sha256=provenance[str(sources[0])],
                   source_sha256=provenance, groups=groups)
    changed = [str(path) for path in sources if not path.is_file()
               or hashlib.sha256(path.read_bytes()).hexdigest() != provenance[str(path)]]
    receipt["inputs_changed_during_run"] = changed
    # Publish one complete immutable receipt. link() fails if another
    # process has already written this output path.
    with tempfile.NamedTemporaryFile(mode="w", dir=args.out.parent) as f:
        json.dump(receipt, f, indent=2, allow_nan=False)
        f.write("\n")
        f.flush()
        os.link(f.name, args.out)
    # A nonzero child status remains actionable even in a cost pilot.
    return int(bool(changed) or any(row["returncode"] for group in groups for row in group["replicas"]))


if __name__ == "__main__":
    sys.exit(main())
