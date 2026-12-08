#!/usr/bin/env python3
"""Score a leaf-cell continuity oracle on linked prescribed trajectories.

The oracle uses a virtual uniform h=1/2 centre-CIC lattice. Charges are
extensive. A coarse control volume sums its eight virtual-cell charges,
and a coarse face sums the fine subtile fluxes. The flux is for the
observed trajectory and start-of-push represented charge, independently
of the native Maxwell current.
"""
from collections import defaultdict
from itertools import product
import argparse
import json
import os
from math import ceil, floor
from pathlib import Path
import sys

from check_amr_particle_crossing import CASES, LAYOUTS, TestFailure, score_case, read_case

H = 0.5
ROUNDING = 2e-12


def virtual_cells(leaves):
    mapping = {}
    for _, low, high in leaves:
        width = (high[0] - low[0]) / 4
        for cell in product(range(4), repeat=3):
            start = [round((q + c * width) / H) for q, c in zip(low, cell)]
            parts = round(width / H)
            key = (width, *start)
            for offsets in product(range(parts), repeat=3):
                fine = tuple(x + i for x, i in zip(start, offsets))
                if fine in mapping:
                    raise ValueError("two real cells own the same virtual cell")
                mapping[fine] = key
    if len(mapping) != 16**3 or len(set(mapping.values())) != 15 * 4**3:
        raise ValueError("incomplete 2:1 leaf coverage")
    return mapping


def charge(shape, point):
    lower = [floor(q) for q in point]
    fractions = [q - i for q, i in zip(point, lower)]
    result = defaultdict(float)
    for bits in product(range(2), repeat=3):
        cell = tuple(i + b for i, b in zip(lower, bits))
        weight = 1.0
        for b, a in zip(bits, fractions):
            weight *= a if b else (1 - a)
        result[shape[cell]] += weight
    return result


def flux(shape, start, end):
    # Integrate the derivative of the axial hat over each straight segment.
    # At a fixed face its two transverse hats are linear in path parameter,
    # so their product is quadratic and Simpson's rule integrates exactly.
    delta = [b - a for a, b in zip(start, end)]
    splits = {0., 1.}
    for a, b, speed in zip(start, end, delta):
        for knot in range(floor(min(a, b)) + 1, ceil(max(a, b))):
            splits.add((knot - a) / speed)
    total = defaultdict(float)
    partitions = set()
    times = sorted(splits)
    for t0, t1 in zip(times, times[1:]):
        tm = (t0 + t1) / 2
        lower = [floor(a + d * tm) for a, d in zip(start, delta)]
        for axis, speed in enumerate(delta):
            if speed == 0:
                continue
            transverse = [j for j in range(3) if j != axis]
            for bits in product(range(2), repeat=2):
                samples = []
                for t in (t0, tm, t1):
                    weight = 1.
                    for j, bit in zip(transverse, bits):
                        a = start[j] + delta[j] * t - lower[j]
                        weight *= a if bit else 1 - a
                    samples.append(weight)
                value = speed * (t1 - t0) * (samples[0] + 4 * samples[1] + samples[2]) / 6
                if not value:
                    continue
                left = lower.copy()
                for j, bit in zip(transverse, bits):
                    left[j] += bit
                right = left.copy()
                right[axis] += 1
                l, r = shape[tuple(left)], shape[tuple(right)]
                if l == r:
                    continue
                total[l] += value
                total[r] -= value
                if l[0] != r[0]:
                    partitions.add((axis, tuple(left), l, r))
    return total, partitions


def score(path, ranks, case, fine_base=8., charge_sign=1):
    orbit, states = score_case(path, "mixed", ranks, case, local_weights=True, fine_base=fine_base, charge_sign=charge_sign)
    leaves, _ = read_case(path, "mixed", ranks, case, local_weights=True, fine_base=fine_base, charge_sign=charge_sign)
    cells = virtual_cells(leaves)
    values = dict(max_one_push_fixed_weight_error=0., max_two_push_fixed_weight_error=0.,
                  max_native_marker_charge_defect=0., max_native_cell_charge_defect=0.,
                  max_native_two_push_cell_defect=0., max_native_source_error=0.)
    ratio = set()
    face_subtiles = set()
    time_defect = defaultdict(lambda: defaultdict(float))
    for marker in sorted({marker for _, marker in states}):
        fixed = charge_sign * states[0, marker][2]
        if fixed != charge_sign * 2 * (1 + marker / 16):
            raise TestFailure("the unequal-weight launch changed represented charge")
        previous = {}
        for step in range(1, orbit["steps"] + 1):
            old, new = states[step - 1, marker], states[step, marker]
            q0, q1 = charge_sign * old[2], charge_sign * new[2]
            x0, x1 = ((x / H - 0.5 for x in state[3]) for state in (old, new))
            x0, x1 = tuple(x0), tuple(x1)
            before, after = charge(cells, x0), charge(cells, x1)
            out, partitions = flux(cells, x0, x1)
            face_subtiles.update(partitions)
            delta = {}
            for cell in before.keys() | after.keys() | out.keys():
                fixed_defect = fixed * (after[cell] - before[cell] + out[cell])
                delta[cell] = fixed_defect
                actual = q1 * after[cell] - q0 * before[cell] + q0 * out[cell]
                source = (q1 - q0) * after[cell]
                values["max_one_push_fixed_weight_error"] = max(
                    values["max_one_push_fixed_weight_error"], abs(fixed_defect))
                values["max_native_cell_charge_defect"] = max(
                    values["max_native_cell_charge_defect"], abs(actual))
                values["max_native_source_error"] = max(
                    values["max_native_source_error"], abs(actual - source))
                time_defect[step][cell] += actual
            if step > 1:
                closure = max(abs((delta.get(c, 0.) + previous.get(c, 0.)) / 2)
                              for c in delta.keys() | previous.keys())
                values["max_two_push_fixed_weight_error"] = max(
                    values["max_two_push_fixed_weight_error"], closure)
            previous = delta
            values["max_native_marker_charge_defect"] = max(
                values["max_native_marker_charge_defect"], abs(q1 - q0))
            if old[1] != new[1]:
                ratio.add(q1 / q0)
    for step in range(2, orbit["steps"] + 1):
        first, second = time_defect[step - 1], time_defect[step]
        per_cell = max(abs((first[c] + second[c]) / 2) for c in first.keys() | second.keys())
        values["max_native_two_push_cell_defect"] = max(values["max_native_two_push_cell_defect"], per_cell)
    for observable in ("max_one_push_fixed_weight_error", "max_two_push_fixed_weight_error",
                       "max_native_source_error"):
        if values[observable] > ROUNDING:
            raise TestFailure(f"continuity oracle did not close {observable}")
    if not face_subtiles:
        raise TestFailure("trajectory never sampled an unequal-resolution face flux")
    by_level = {}
    for width in (0.5, 1.):
        base = fine_base if width == 0.5 else 2.
        correct = [entry[2] / base for entry in states.values() if entry[1] == width]
        counts = [sum(s[1] == width for (n, _), s in states.items() if n == step)
                  for step in range(orbit["steps"] + 1)]
        by_level[str(width)] = dict(min_correction=min(correct), max_correction=max(correct),
                                    min_count=min(counts), max_count=max(counts))
    directions = {}
    for src, dst in ((1., .5), (.5, 1.)):
        events = [t for t in orbit["transitions"] if t["h_before"] == src]
        after = [states[t["step"], t["marker"]][2] / (fine_base if dst == .5 else 2.) for t in events]
        directions[f"{src}->{dst}"] = dict(markers=len(events),
                                            remote=sum(t["origin"] != t["destination"] for t in events),
                                            min_arriving_correction=min(after), max_arriving_correction=max(after))
    return dict(by_level=by_level, crossing_directions=directions,
                physical_endpoint=orbit["physical_endpoint_errors"], trajectories="PASS", fixed_weight_oracle="PASS",
                native_charge="PASS" if values["max_native_marker_charge_defect"] == 0 else "FAIL",
                cross_interface_ratios=sorted(ratio), coarse_fine_subtiles=len(face_subtiles),
                interrank_crossings=sum(t["origin"] != t["destination"] for t in orbit["transitions"]),
                trajectory_max=orbit["max_errors"], **values)


def controls(root):
    """Observe successful linked runs and reject intentionally damaged receipts."""
    def expect(ok, reason):
        if not ok:
            raise TestFailure(reason)

    stats = {}
    refused = {
        "stale": "weight transport: stale fixed-mesh generation",
        "unroutable": "sphere transport: endpoint outside allocated particle exchange layer",
        "remote-unroutable": "sphere transport: endpoint outside allocated particle exchange layer",
        "wrong-owner": "weight transport: missing or stale owner publication",
        "wrong-mover": "weight transport: requires 3D host MPI full-orbit ECSIM",
        "late": "weight transport: select before the first particle sweep",
        "gc-species": "weight transport: guiding-centre species unsupported",
    }
    for arm, message in refused.items():
        ranks = 4 if arm in ("wrong-owner", "remote-unroutable") else 1
        case = root / arm / f"r{ranks}-straight"
        status = int((case / "exit.status").read_text())
        expect(status != 0 and status != 124 and message in (case / "run.log").read_text(),
               f"{arm}: expected a typed refusal")
        stats[arm] = message
    archive = os.environ.get("AMPS_AMR_EQUAL_ARCHIVE")
    equal_records = 0
    for ranks in LAYOUTS:
        for case in CASES:
            for mesh in ("uniform", "mixed"):
                name = f"{mesh}-{ranks}-{case}"
                for rank in range(ranks):
                    namefile = Path(name) / f"crossing-rank-{rank:03}.txt"
                    legacy = (root / "equal" / "legacy" / namefile).read_bytes()
                    expect(legacy == (root / "equal" / "owner" / namefile).read_bytes(),
                           f"{namefile}: equal-weight candidate changed a record")
                    if archive:
                        expect(legacy == (Path(archive) / namefile).read_bytes(),
                               f"{namefile}: prior deterministic baseline changed")
                    equal_records += 1
        birth = (root / "guards" / f"r{ranks}-straight" / "run.log").read_text()
        for rank in range(ranks):
            expect(f"FO_WEIGHT_BIRTH_CONTROL rank={rank} correction=0.5 PASS" in birth,
                   "missing newborn exclusion")
        linked = (root / "birth-deposit" / f"r{ranks}" / "run.log").read_text()
        rows = [dict(item.split("=") for item in line.split()[2:])
                for line in linked.splitlines() if line.startswith("FO_WEIGHT_BIRTH_DEPOSIT PASS ")]
        expect(len(rows) == 2, "missing native birth deposit or next transport")
        for stage, (base, correction) in enumerate(((8., .5), (2., 2.)), 1):
            data = rows[stage - 1]
            q = float(data["q"])
            expect(int(data["stage"]) == stage and int(data["remote"]) == int(ranks > 1)
                   and float(data["base"]) == base and float(data["correction"]) == correction
                   and q > 0 and float(data["Q"]) == 4*q and float(data["outside"]) == 0,
                   "the native charge deposit must preserve the physical birth weight")
        stats[f"birth_native_r{ranks}"] = rows
        periodic = (root / "periodic" / f"r{ranks}" / "run.log").read_text()
        expect("FO_PERIODIC_WEIGHT PASS survivors=24 remote=" in periodic, "periodic crossing missing")
        remote = int(periodic.split("survivors=24 remote=")[1].split()[0])
        expect(remote == 0 if ranks == 1 else remote > 0, "periodic real-owner crossing unexercised")
        stats[f"periodic_remote_r{ranks}"] = remote
    stats["equal_weight_matching_rank_files"] = equal_records
    stats["prior_equal_archive"] = archive
    for exitfile in root.glob("**/exit.status"):
        if exitfile.relative_to(root).parts[0] not in refused and int(exitfile.read_text()):
            raise ValueError(f"linked run process exited unsuccessfully: {exitfile}")

    # Apply a single missing or extra conversion to an observed marker in an
    # actual inter-rank transition. Keep the recorded base*correction product
    # internally consistent. An oracle which checks only that product or the
    # marker count would accept this fault.
    case = root / "owner" / "r4-straight"
    orbit, _ = score_case(case, "mixed", 4, "straight", local_weights=True)
    crossing = next(t for t in orbit["transitions"] if t["origin"] != t["destination"])
    base = lambda h: 8 if h == .5 else 2
    change = base(crossing["h_before"]) / base(crossing["h_after"])
    for fault, factor in (("omitted", 1/change), ("doubled", change)):
        replica = root / "receipt-faults" / fault
        replica.mkdir(parents=True, exist_ok=True)
        edited = 0
        for source in case.glob("crossing-rank-*.txt"):
            rows = []
            for line in source.read_text().splitlines(keepends=True):
                row = line.split()
                if row[0] == "P" and (int(row[1]), int(row[2])) == (crossing["step"], crossing["marker"]):
                    row[6:8] = [str(float(v)*factor) for v in row[6:8]]
                    line = " ".join(row) + "\n"
                    edited += 1
                rows.append(line)
            (replica / source.name).write_text("".join(rows))
        expect(edited == 1, "fault must change exactly one state")
        result = score(replica, 4, "straight")
        expect(result["native_charge"] == "FAIL" and result["max_native_cell_charge_defect"] > ROUNDING,
               f"charge oracle accepted {fault} conversion")
        stats[fault] = result["max_native_marker_charge_defect"]
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--arm", choices=("legacy", "owner", "poison", "reverse", "pair", "controls"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    outcomes = {}
    try:
        if args.arm == "controls":
            outcomes = controls(args.campaign)
        for ranks in (() if args.arm == "controls" else LAYOUTS):
            for case in (("straight",) if args.arm == "pair" else CASES):
                path = args.campaign / f"r{ranks}-{case}"
                receipt = (path / "run.log").read_text()
                if ("FO_WEIGHT_TRANSPORT_V1 policy=owner-conservative" in receipt) != (args.arm != "legacy"):
                    raise ValueError(f"{path}: wrong effective policy")
                for sign in ((1, -1) if args.arm == "pair" else (1,)):
                    result = score(path, ranks, case, .25 if args.arm == "reverse" else 8., sign)
                    outcomes[f"r{ranks}-{case}-{sign}"] = result
                    expect = [0.25, 4.] if args.arm == "legacy" else [1.]
                    if result["cross_interface_ratios"] != expect:
                        raise TestFailure("wrong change of represented charge across numerical interface")
                    if args.arm != "legacy" and (result["max_native_marker_charge_defect"] != 0
                            or max(result["max_native_cell_charge_defect"],
                                   result["max_native_two_push_cell_defect"]) > ROUNDING):
                        raise TestFailure("surviving marker or extensive leaf balance lost charge")
                if args.arm == "pair":
                    _, positive = read_case(path, "mixed", ranks, case, local_weights=True)
                    _, negative = read_case(path, "mixed", ranks, case, local_weights=True, charge_sign=-1)
                    if positive != negative:
                        raise TestFailure("co-moving opposite charges separated")
            if args.arm != "pair":
                coarse = outcomes[f"r{ranks}-gyro-base-1"]["physical_endpoint"]
                fine = outcomes[f"r{ranks}-gyro-half-1"]["physical_endpoint"]
                for component in ("x", "v"):
                    if not 3.5 <= coarse[component] / fine[component] <= 4.5:
                        raise TestFailure("gyro orbit missed the reviewed second-order interval")
        status, reason = "PASS", ""
    except TestFailure as e:
        status, reason = "FAIL", str(e)
    except (ValueError, OSError, KeyError, ZeroDivisionError) as e:
        status, reason = "ERROR", str(e)
    args.output.write_text(json.dumps(dict(status=status, arm=args.arm, reason=reason, outcomes=outcomes), indent=2)+"\n")
    print(status, args.arm, reason)
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
