#!/usr/bin/env python3
"""Compare saved reference states against the stand-alone AMPS level replay."""
import argparse
from collections import Counter, defaultdict
from itertools import groupby
import json
import math
from pathlib import Path
import subprocess


TOLERANCE = 1.e-11


class Mismatch(ValueError):
    """An available numerical result violated its reference criterion."""


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def agree(condition, detail):
    if not condition:
        raise Mismatch(detail)


def read_cycles(paths, passes):
    """Keep one physical push in memory. Each rank must report every push."""
    streams = [path.open() for path in paths]
    try:
        groups = [groupby(stream, key=lambda line: int(line.split(maxsplit=2)[1]))
                  for stream in streams]
        while True:
            next_groups = [next(group, None) for group in groups]
            if all(group is None for group in next_groups):
                break
            require(all(group is not None for group in next_groups), "missing rank cycle")
            cycles = {group[0] for group in next_groups}
            require(len(cycles) == 1, f"ranks have different cycles {cycles}")
            fields = defaultdict(dict)
            for rank, (_, records) in enumerate(next_groups):
                order = []
                for line in records:
                    kind, cycle, sweep, target, level, *values = line.split()
                    stage = int(sweep), int(target), int(level), kind
                    view = fields[stage]
                    if kind == "G":
                        order.append(stage[:3])
                        require(not view or view[0] == values, f"different metadata {stage}")
                        view[0] = values
                        continue
                    if kind in ("before", "after", "before_inject", "after_inject", "M"):
                        key = tuple(map(int, values[:3]))
                        values = [rank, *values[3:]]
                    else:
                        width = 4 if kind == "S" else 3
                        key = tuple(map(int, values[:width]))
                        values = values[width:]
                    require(key not in view, f"duplicate key {stage} {key}")
                    view[key] = values
                expected_order = [(sweep, level, level)
                                  for sweep in range(passes) for level in (1, 0)]
                require(order == expected_order, f"wrong fine-to-coarse solve sequence on rank {rank}")
            yield cycles.pop(), fields
    finally:
        for stream in streams:
            stream.close()


def norm(values):
    return math.sqrt(math.fsum(entry*entry for entry in values))


def metric(summary, kind, actual, expected, floor=0.):
    require(len(actual) == len(expected) and len(actual) > 0, f"bad metric input {kind}")
    require(all(math.isfinite(x) for x in actual) and all(math.isfinite(x) for x in expected),
            f"nonfinite data {kind}")
    difference = norm(a-b for a, b in zip(actual, expected))
    scale = max(norm(expected), floor)
    relative = difference/scale if scale else (0. if difference == 0. else math.inf)
    summary[kind] = max(summary.get(kind, 0.), relative)


def row_view(fields, sweep, level, kind):
    record = fields.get((sweep, level, level, kind))
    require(record, f"missing {kind}, pass {sweep}, level {level}")
    return record


def particle_view(fields, sweep, target, phase):
    view = {}
    for level in (0, 1):
        particles = fields.get((sweep, target, level, phase))
        require(particles, f"missing {phase}, pass {sweep}, target {target}, particles at {level}")
        for key, particle in particles.items():
            require(key not in view, f"marker appears on two levels: {phase} {key}")
            view[key] = level, particle
    return view


def replay_input(fields, sweep, target, before, matrix, phi, geometry, motions, fault):
    # Geometry and topology stay fixed through a correction event. Marker
    # coordinates, owner and weight always come from this solve's own state.
    coupled, body_mask = geometry[target][14:16]
    lines = [f"{target} {coupled} {body_mask}\n"]
    for level in (0, 1):
        lines.append(" ".join(geometry[level][:12]) + "\n")
    for cell, row in matrix.items():
        lines.append("R {} {} {} {} {}\n".format(*cell, row[0], phi[cell][0]))
    for level in (0, 1):
        for key, flags in row_view(fields, sweep, level, "S").items():
            lines.append("S {} {} {} {} {} {}\n".format(level, *key, flags[0]))

    tokens = {}
    for token, (key, (level, marker)) in enumerate(before.items()):
        tokens[token] = key
        _, box, charge, *x = marker
        if fault != "omit-adjacent" or level == target:
            lines.append("P {} {} {} {} {} {} {}\n".format(level, box, token, charge, *x))
        if key in motions and len(motions[key]) > 2:
            samples = motions[key][8:]
            require(len(samples) == 8, f"missing potential samples for {key}")
            lines.append("M {} {} {} {} {} {}\n".format(token, charge, *x, " ".join(samples)))
    return "".join(lines), tokens


def score_solve(fields, executable, sweep, target, metrics, counts, tolerances, fault):
    geometry = {level: row_view(fields, sweep, level, "G")[0] for level in (0, 1)}
    gamma, theta = map(float, geometry[target][12:14])
    require(gamma == .51 and .5 <= theta <= .52, f"unexpected history/field clock {gamma}/{theta}")
    before = particle_view(fields, sweep, target, "before")
    after = particle_view(fields, sweep, target, "after")
    motions = row_view(fields, sweep, target, "M")
    matrix = row_view(fields, sweep, target, "H")
    phi = row_view(fields, sweep, target, "phi")
    row_sets = {name: row_view(fields, sweep, target, name)
                for name in ("own", "jc", "jf", "rhs", "mask", "old", "new", "div")}
    for label, rows in [*row_sets.items(), ("phi", phi)]:
        require(rows.keys() == matrix.keys(), f"missing receiving {label} rows")
    require({key for key, (level, _) in before.items() if level == target} == motions.keys(),
            "mover records must cover all home-level markers")

    data, tokens = replay_input(fields, sweep, target, before, matrix, phi, geometry, motions, fault)
    command = subprocess.run([executable], input=data, text=True, capture_output=True, check=False)
    require(command.returncode == 0, command.stderr)
    arrays = defaultdict(lambda: ([], []))
    solve_rhs, solve_applied = [], []
    seen_rows, seen_positions, seen_moves = set(), set(), set()
    for line in command.stdout.splitlines():
        kind, *data = line.split()
        if kind == "R":
            cell = tuple(map(int, data[:3]))
            require(cell not in seen_rows, f"duplicate candidate row {cell}")
            seen_rows.add(cell)
            mask, applied, own, jc, jf = map(float, data[3:8])
            agree(mask == float(row_sets["mask"][cell][0]), f"wrong mask {cell}")
            for name, value in zip(("own", "jc", "jf"), (own, jc, jf)):
                arrays[name][0].append(value)
                arrays[name][1].append(float(row_sets[name][cell][0]))
            arrays["matrix"][0].extend(map(float, data[8:]))
            arrays["matrix"][1].extend(map(float, matrix[cell][1:]))
            if mask:
                solve_applied.append(applied)
                solve_rhs.append(float(row_sets["rhs"][cell][0]))
            rhs = (float(row_sets["div"][cell][0]) - 4.*math.pi*(
                (1.-gamma)*float(row_sets["old"][cell][0]) +
                gamma*float(row_sets["new"][cell][0])))/gamma
            arrays["rhs"][0].append(mask*rhs)
            arrays["rhs"][1].append(float(row_sets["rhs"][cell][0]))
            counts["active_rows" if mask else "masked_rows"] += 1
        elif kind == "P":
            key = tokens[int(data[0])]
            require(key not in seen_positions, f"duplicate candidate marker {key}")
            seen_positions.add(key)
            frozen, boundary = map(int, data[1:])
            reason = motions[key][1]
            counts[reason] += 1
            if reason == "delete":
                agree(key not in after, f"deleted marker survived {key}")
                continue
            agree((reason == "interface") == bool(frozen) and
                  (reason == "wall") == bool(boundary and not frozen),
                  f"wrong freeze classification on {key}")
        elif kind == "M":
            key = tokens[int(data[0])]
            require(key not in seen_moves, f"duplicate candidate displacement {key}")
            seen_moves.add(key)
            limited = bool(int(data[1]))
            actual = list(map(float, data[2:]))
            move = motions[key]
            reason = move[1]
            if reason in ("move", "limited"):
                agree(limited == (reason == "limited"), f"wrong limiter branch {key}")
            expected = list(map(float, move[2:5]))
            arrays["displacement"][0].extend(actual)
            arrays["displacement"][1].extend(expected)
        else:
            raise ValueError(f"unknown candidate record {kind}")

    require(seen_rows == matrix.keys(), "partial candidate rows")
    require(seen_positions == motions.keys(), "partial candidate markers")
    require(seen_moves == {key for key, move in motions.items() if len(move) > 2},
            "partial candidate displacements")
    for name, (actual, expected) in arrays.items():
        metric(metrics, name, actual, expected)
    before_ids = {key for key in before if key not in motions or motions[key][1] != "delete"}
    agree(before_ids == after.keys(), "redistribution dropped or created an unrecorded marker")
    endpoint_error = 0.
    for key in before_ids:
        level, a = before[key]
        new_level, b = after[key]
        agree(level == new_level and a[2] == b[2], f"weight or level changed for {key}")
        reason = motions[key][1] if key in motions else "other_level"
        if reason in ("move", "limited"):
            delta = map(float, motions[key][2:5])
        else:
            delta = (0., 0., 0.)
        for axis, (x, dx, y) in enumerate(zip(a[3:], delta, b[3:])):
            _, spacing, cells, periodic = geometry[level][4*axis:4*axis+4]
            spacing = float(spacing)
            difference = float(x)+dx-float(y)
            # Redistribution changes the physical chart representative at
            # a periodic seam, even if the relocation itself was vetoed.
            if int(periodic):
                length = spacing*int(cells)
                if abs(difference)>.5*length:
                    counts["seam_translations"] += 1
                difference = math.remainder(difference, length)
            endpoint_error = max(endpoint_error, abs(difference)/spacing)
    metrics["redistributed_endpoint"] = max(metrics.get("redistributed_endpoint", 0.), endpoint_error)
    ratio = norm(a-b for a, b in zip(solve_applied, solve_rhs))/(norm(solve_rhs) or 1.)
    tolerances.append((ratio, float(geometry[target][16])))
    counts["level_solves"] += 1


def compare_adjacent(a, b):
    require(a.keys() == b.keys(), "adjacent charge views use different rows")
    return norm(float(a[key][0])-float(b[key][0]) for key in a)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("--ranks", required=True, type=int)
    parser.add_argument("--passes", required=True, type=int, choices=(1, 3))
    parser.add_argument("--pushes", default=3, type=int)
    parser.add_argument("--fault", choices=("omit-adjacent", "drop-level-record"),
                        help="negative control")
    args = parser.parse_args()
    paths = sorted(args.run.glob("p3-levels-*.tsv"))
    require(len(paths) == args.ranks, "missing or extra rank audit")
    require((args.run/"status").read_text().strip() == "0", "reference execution error")
    counts = Counter()
    metrics, tolerances = {}, []
    cycles, previous_history, adjacent = [], {}, []
    for cycle, fields in read_cycles(paths, args.passes):
        require(cycle == len(cycles)+1, f"unexpected cycle {cycle}")
        cycles.append(cycle)
        if cycle == 1 and args.fault == "drop-level-record":
            del fields[0, 1, 1, "phi"]
        for sweep in range(args.passes):
            for level in (1, 0):
                if level in previous_history:
                    agree(previous_history[level] == row_view(fields, sweep, level, "old"),
                          f"old history changed before cycle {cycle}, pass {sweep}, level {level}")
                score_solve(fields, str(args.executable.resolve()), sweep, level,
                            metrics, counts, tolerances, args.fault)
        stage = args.passes, -1
        before = particle_view(fields, *stage, "before_inject")
        after = particle_view(fields, *stage, "after_inject")
        agree(before.keys() <= after.keys(), "boundary injection removed existing markers")
        agree(all(after[key] == record for key, record in before.items()),
              "boundary injection changed an existing marker")
        counts["injected"] += len(after)-len(before)
        for sweep in range(args.passes):
            # The coarse contribution to the fine charge can change only
            # after the coarse move. The next fine deposit observes it.
            # On the last pass use the final history deposit only when
            # injection left the marker set unchanged.
            fine = row_view(fields, sweep, 1, "jc")
            after_coarse = (row_view(fields, sweep+1, 1, "jc") if sweep+1 < args.passes
                            else fields.get((*stage, 1, "jc")) if before == after else None)
            fine_change = None if after_coarse is None else compare_adjacent(fine, after_coarse)
            # Coarse rows receive the fine particles after their move.
            # A prior coarse solve provides a matched pre-fine deposit
            # for passes 2 and 3 on the same field and geometry.
            coarse_change = (compare_adjacent(row_view(fields, sweep-1, 0, "jf"),
                                              row_view(fields, sweep, 0, "jf"))
                             if sweep else None)
            adjacent.append({"cycle": cycle, "pass": sweep,
                             "coarse_move_fine_density_l2": fine_change,
                             "fine_move_coarse_density_l2": coarse_change})
        for level in (0, 1):
            history = fields.get((*stage, level, "history"))
            require(history and history.keys() == row_view(fields, 0, level, "H").keys(),
                    "missing final history rows")
            deposited = [fields.get((*stage, level, part), {}) for part in ("own", "jc", "jf")]
            require(all(part.keys() == history.keys() for part in deposited),
                    "incomplete deposit after boundary injection")
            metric(metrics, "final_history",
                   [sum(float(part[key][0]) for part in deposited) for key in history],
                   [float(values[0]) for values in history.values()])
            previous_history[level] = history
    require(len(cycles) == args.pushes, f"wrong number of physical pushes: {cycles}")
    required_metrics = {"own", "jc", "jf", "matrix", "rhs", "displacement",
                        "redistributed_endpoint", "final_history"}
    require(required_metrics <= metrics.keys(), "missing scored numerics")
    arithmetic_pass = all(value <= TOLERANCE for value in metrics.values())
    residual_pass = all(value <= limit for value, limit in tolerances)
    print(json.dumps({
        "arithmetic": "PASS" if arithmetic_pass else "FAIL",
        "reference_solver": "PASS" if residual_pass else "FAIL",
        "cycles": cycles, "counts": counts, "max_relative_error": metrics,
        "adjacent_level_changes": adjacent,
        "largest_reference_residual": max(value for value, _ in tolerances),
        "max_reference_limit_ratio": max(value/limit for value, limit in tolerances),
        "arithmetic_tolerance": TOLERANCE,
    }, indent=2, allow_nan=False))
    return 0 if arithmetic_pass and residual_pass else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Mismatch as error:
        print(json.dumps({"status": "FAIL", "reason": str(error)}))
        raise SystemExit(1)
    except (OSError, ValueError) as error:
        print(json.dumps({"status": "ERROR", "reason": str(error)}))
        raise SystemExit(2)
