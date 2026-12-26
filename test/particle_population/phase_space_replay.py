#!/usr/bin/env python3
"""Replay the frozen charged-particle bank using the AMPS planning entry point."""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
import hashlib
from itertools import groupby
import json
import math
import pathlib
import shlex
import subprocess

D = Decimal
MOMENT_LIMIT = D("2e-13")
STATE_LIMIT = D("1e-11")
TWO_PI = D("6.2831853071795864769252867665590057683943387987502116419498891846156328")
STAGES = {"weight": 0, "split": 1, "merge": 2}
SNAPSHOTS = ("before", "after_weight", "after_split", "after_merge")


def read_reference(path):
    with path.open(newline="", encoding="utf-8") as stream:
        for name, rows in groupby(csv.reader(stream), key=lambda row: row[0]):
            yield name, [row[1:] for row in rows]


def fixture(rows):
    return next(values for stage, event, *values in rows if event == "fixture")


def snapshots(rows, sign):
    result = defaultdict(dict)
    for stage, event, *values in rows:
        if event != "particle" or int(values[1]) <= 0:
            continue
        phase = tuple(float(value) for value in values[4:])
        result[stage][int(values[1])] = (*phase[:6], sign * phase[6])
    return result


def reference_events(rows):
    # Parse semantic draw keys independently from printed values. A rejected
    # pair or a light-spread refusal may consume no draws.
    grids = [values for stage, event, *values in rows if event == "merge_grid"]
    bins_per_axis = int(grids[0][0]) if grids else 0

    def bin_key(x, y, z):
        return ((int(x) * bins_per_axis + int(y)) * bins_per_axis + int(z)) + 1

    selections = defaultdict(list)
    clips, bins, absolute_spread = {}, {}, {}
    decisions = {}
    draws = []
    ordinal = 0
    group = attempt = 0
    for stage, event, *values in rows:
        if stage not in STAGES:
            continue
        stage_number = STAGES[stage]
        if event == "merge_attempt":
            group = bin_key(*values[1:4])
            attempt = int(values[4])
            ordinal = 0
        elif event == "velocity_pair":
            group, attempt, ordinal = int(values[0]), 0, 0
            selections[stage_number, "velocity_pair", group, attempt] = list(map(int, values[1:3]))
        elif event == "draw":
            purpose, value = values
            if purpose == "merge_window":
                group, attempt = 0, 0
            draws.append((stage_number, group, attempt, ordinal, value))
            ordinal += 1
        elif event == "weight_candidate" and int(values[2]):
            selections[0, "candidates", 0, 0].append(int(values[0]))
        elif event == "count_candidate":
            selections[1, "candidates", 0, 0].append(int(values[1]))
        elif event == "velocity_order":
            selections[stage_number, "velocity_order", 0, 0].append(int(values[1]))
        elif event == "velocity_bin":
            bins[stage_number, int(values[1])] = tuple(map(int, values[2:]))
        elif event == "spatial_child":
            clips[stage_number, int(values[0])] = int(values[2])
        elif event == "velocity_amplitude":
            absolute_spread[stage_number, group] = float(values[2])
        elif event == "merge_bin":
            selections[2, "merge_bin", bin_key(*values[2:]), 0].append(int(values[1]))
        elif event == "fast_weight_order":
            selections[2, "fast_weight_order", group, attempt].append(int(values[2]))
        elif event == "accurate_proximity_order":
            selections[2, "accurate_order", group, attempt].append(int(values[2]))
        elif event == "merge_selected":
            selections[2, "merge_group", group, attempt].append(int(values[2]))
        elif event == "merge_reject" and group != 0:
            decisions[group, attempt] = values[0]
        elif event == "merge_attempt_end" and int(values[0]):
            decisions[group, attempt] = ""
    expected = dict(selections)
    for (group, attempt), reason in decisions.items():
        if reason in {"proximity", "light_ratio"}:
            expected.pop((2, "merge_group", group, attempt), None)
    return draws, expected, clips, bins, decisions, absolute_spread


def write_case(stream, name, rows):
    f = fixture(rows)
    records = snapshots(rows, int(f[5]))["before"]
    draws, *_ = reference_events(rows)
    raised = int(f[2] == "presplit" and int(f[9]) > int(f[8]) ** 3)
    values = [name, *f[:3], raised, *f[6:9], *f[10:25], f[27], len(draws)]
    print(*values, file=stream)
    for particle_id, record in records.items():
        print(particle_id, *record, file=stream)
    for draw in draws:
        print(*draw, file=stream)


def read_amps(path):
    with path.open(encoding="utf-8") as stream:
        def rows():
            for raw in stream:
                fields = shlex.split(raw)
                if fields[0] == "case":
                    name = fields[1]
                else:
                    yield name, fields
        for name, items in groupby(rows(), key=lambda row: row[0]):
            yield name, [values for _, values in items]


def precise(particle):
    return tuple(D.from_float(value) for value in particle)


def column(particle):
    vx, vy, vz = particle[3:6]
    return (D(1), vx, vy, vz, (vx * vx + vy * vy + vz * vz) / 2)


def solve(matrix, rhs):
    """Independent high-precision dense elimination with row pivoting."""
    matrix = [list(row) + [value] for row, value in zip(matrix, rhs)]
    n = len(matrix)
    for i in range(n):
        pivot = max(range(i, n), key=lambda row: abs(matrix[row][i]))
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        if not matrix[i][i]:
            raise ArithmeticError("rank-deficient oracle")
        for j in range(i + 1, n):
            factor = matrix[j][i] / matrix[i][i]
            matrix[j][i:] = [u - factor * v for u, v in zip(matrix[j][i:], matrix[i][i:])]
    solution = [D(0)] * n
    for i in reversed(range(n)):
        solution[i] = (matrix[i][-1] - sum(matrix[i][j] * solution[j]
                                         for j in range(i + 1, n))) / matrix[i][i]
    return solution


def independent_merge(before, count):
    # Form the augmented constraints in input coordinates. The production
    # kernel instead solves a scaled and centered QR problem.
    columns = list(map(column, before))
    rhs = [sum(p[-1] * a[row] for p, a in zip(before, columns)) for row in range(5)]
    if count == 5:
        return solve(zip(*columns[:count]), rhs)
    rows = []
    for i in range(count):
        correction = D(1) / before[i][-1]
        rows.append([correction if i == j else D(0) for j in range(count)] + list(columns[i]))
    for i in range(5):
        rows.append([a[i] for a in columns[:count]] + [D(0)] * 5)
    return solve(rows, [D(1)] * count + rhs)[:count]


def sine_cosine(angle):
    # Work on [-pi, pi] so the series stops when Decimal addition stabilizes.
    if angle > TWO_PI / 2:
        angle -= TWO_PI
    sine, cosine = angle, D(1)
    s_term, c_term = sine, cosine
    for index in range(1, 101):
        s_term *= -(angle * angle) / (2 * index * (2 * index + 1))
        c_term *= -(angle * angle) / (2 * index * (2 * index - 1))
        if sine + s_term == sine and cosine + c_term == cosine:
            break
        sine += s_term
        cosine += c_term
    return sine, cosine


def independent_velocity(before, draws):
    first, second = before
    total = first[-1] + second[-1]
    center = [(first[-1] * x + second[-1] * y) / total for x, y in zip(first[3:6], second[3:6])]
    factor = (first[-1] * second[-1]).sqrt() / total
    delta = [factor * (x - y) for x, y in zip(first[3:6], second[3:6])]
    amplitude = sum(component * component for component in delta).sqrt()
    azimuth = TWO_PI * D.from_float(float(draws[0]))
    polar = 2 * D.from_float(float(draws[1])) - 1
    radial = (1 - polar * polar).sqrt()
    sine, cosine = sine_cosine(azimuth)
    random = [amplitude * component for component in (radial * cosine, radial * sine, polar)]
    children = []
    for i, increment in enumerate((delta, delta, random, random)):
        sign = 1 if i % 2 == 0 else -1
        original = before[i % 2]
        velocity = tuple(x + sign * y for x, y in zip(center, increment))
        children.append((*original[:3], *velocity, total / 4))
    return children


def independent_spatial(parent, fixture_values, stage):
    f = fixture_values
    geometry = f[2]
    width = D.from_float(float(f[27]))
    target = D(f[9])
    distance = width / (10 * D(f[8]))
    if geometry == "constant":
        distance = width / (10 * (target.ln() / 3).exp())
    elif geometry == "presplit":
        if stage == 0:
            distance = 4 * width / target.sqrt()
        elif target > D(f[8]) ** 3:
            distance /= 2
    v = parent[3:6]
    # The offset decision is the declared binary64 comparison.
    eligible = sum(float(component) ** 2 for component in v) >= 1e-13
    amplitude = distance / sum(component * component for component in v).sqrt() if eligible else D(0)
    inset = width / 10**10
    children = []
    for sign in (-1, 1):
        pos = tuple(min((int(cell) + 1) * width - inset,
                        max(int(cell) * width + inset, x + sign * amplitude * component))
                    for x, cell, component in zip(parent[:3], f[11:14], v))
        children.append((*pos, *v, parent[-1] / 2))
    return children


def relative(value, expected, scale):
    if scale:
        return abs(value - expected) / scale
    return D("Infinity") if value != expected else D(0)


def moments(before, after):
    values = []
    for row in range(5):
        old = [p[-1] * column(p)[row] for p in before]
        new = [p[-1] * column(p)[row] for p in after]
        values.append(relative(sum(new), sum(old), sum(abs(x) for x in old + new)))
    center = [sum(p[-1] * p[i] for p in before) / sum(p[-1] for p in before) for i in range(3, 6)]
    energies = []
    floor = D(0)
    for particles in (before, after):
        energy = D(0)
        for p in particles:
            for value, origin in zip(p[3:6], center):
                spread = abs(value - origin)
                rounding = D.from_float(math.ulp(float(value))) / 2
                energy += p[-1] * spread * spread
                floor += p[-1] * (2 * spread * rounding + rounding * rounding)
        energies.append(energy)
    change = abs(energies[1] - energies[0])
    return max(values), relative(energies[1], energies[0], sum(energies)), change, floor


def group_state(before, expected, actual, h):
    width = D.from_float(h)
    vmax = max(sum(v * v for v in p[3:6]).sqrt() for p in before)
    weight = sum(p[-1] for p in before)
    scales = [width] * 3 + [vmax] * 3 + [weight]
    return max(relative(actual_value, expected_value, scale)
               for e, a in zip(expected, actual) for expected_value, actual_value, scale in zip(e, a, scales))


def explained_bin_ties(expected, actual, records):
    """Check only inversions. Both location sort keys must tie in each."""
    if set(expected) != set(actual):
        return False
    positions = {key: i for i, key in enumerate(actual)}
    for i, first in enumerate(expected):
        for second in expected[i + 1:]:
            if positions[first] < positions[second]:
                continue
            for d in (0, 3):
                a, b = records[first][d], records[second][d]
                if abs(a - b) > 1e-9 * (abs(a) + abs(b)):
                    return False
    return True


def deposit_difference(before, after, width, cell):
    """Eight unconstrained trilinear cell loads per represented particle."""
    h = D.from_float(width)
    weights = [D(0)] * 8
    for sign, particles in ((-1, before), (1, after)):
        for p in particles:
            fraction = [x / h - int(c) for x, c in zip(p[:3], cell)]
            for corner in range(8):
                value = p[-1]
                for axis, t in enumerate(fraction):
                    value *= t if (1 << axis) & corner else 1 - t
                weights[corner] += sign * value
    return max(map(abs, weights)) / sum(p[-1] for p in before)


def score(name, rows, output, own):
    f = fixture(rows)
    mode, shape, h = f[1], f[4], float(f[27])
    archives = snapshots(rows, int(f[5]))
    draws, expected, clips, bins, decisions, spreads = reference_events(rows)
    # Recover the retained lineage from versioned edit keys. Case traces
    # identify only originals, never storage slots after a new edit.
    records = dict(archives["before"])
    lineage = dict(zip(records, records))
    children = max(records, default=0)
    actual = {0: [], 1: [], 2: []}
    observations, actual_clips, actual_bins, actual_decisions = {}, {}, {}, {}
    draw_values = {(stage, pair, ordinal): value for stage, pair, attempt, ordinal, value in draws
                   if stage in (0, 1)} if not own else {}
    counts = Counter()
    maxima = defaultdict(float)
    failures = []
    details = {}
    reason_pairs = Counter()
    observed_grid = None
    for event, *fields in output:
        if event == "select":
            stage, kind, group, attempt, *keys = fields
            if keys:
                observations[int(stage), kind, int(group), int(attempt)] = list(map(int, keys))
        elif event == "clip":
            stage, key, mask = map(int, fields)
            actual_clips[stage, key] = mask
        elif event == "velocity_bin":
            stage, key, *indices = map(int, fields)
            actual_bins[stage, key] = tuple(indices)
        elif event == "decision":
            bin_id, attempt, reason = fields
            actual_decisions[int(bin_id), int(attempt)] = reason
        elif event == "grid":
            observed_grid = list(map(float, fields))
        elif event == "draw":
            stage, group, ordinal, value = fields
            draw_values[int(stage), int(group), int(ordinal)] = value
        elif event == "edit":
            stage, outputs, *keys = map(int, fields)
            actual[stage].append((keys, []))
        elif event == "output":
            key, *record = fields
            actual[stage][-1][1].append((int(key), tuple(map(float, record))))
        elif event == "result":
            before_count, heavy_count, split_count, merge_count, draws_used, error = fields
            counts["draws"] = int(draws_used)
            if error:
                details["planner_error"] = error
    if not own:
        raw_grid = next((values for _, event, *values in rows if event == "merge_grid"), None)
        if raw_grid:
            expected_grid = list(map(float, raw_grid[:2] + raw_grid[5:]))
            if not observed_grid or observed_grid[0] != expected_grid[0]:
                failures.append("shifted merge grid")
            elif observed_grid != expected_grid:
                # The shifted-window endpoints can round differently across
                # builds. The state gate uses input peak speed, and an
                # exact comparison of bin memberships still follows.
                speed = max(math.hypot(*record[3:6]) for record in archives["after_split"].values())
                difference = max(abs(a-b) for a, b in zip(expected_grid[1:], observed_grid[1:]))
                normalized = relative(D.from_float(difference), D(0), D.from_float(speed))
                maxima["shifted_merge_grid"] = float(normalized)
                counts["shifted_merge_grid_rounding"] += 1
                if normalized > STATE_LIMIT:
                    failures.append("shifted merge grid")
        elif observed_grid:
            failures.append("unexpected merge grid")
        for key in decisions.keys() | actual_decisions.keys():
            a, b = decisions.get(key), actual_decisions.get(key)
            if a is None or b is None or (a == "") != (b == ""):
                failures.append(f"merge acceptance {key}")
            elif a and b:
                reason_pairs[f"{a} | {b}"] += 1
    counts["clipped_tuples"] = sum(mask != 0 for mask in actual_clips.values())
    for stage in range(3):
        if not own:
            by_id = {lineage[key]: value for key, value in records.items()}
            for key in sorted(expected.keys() | observations.keys()):
                if key[0] == stage:
                    obs = [lineage.get(i, i) for i in observations.get(key, [])]
                    ref = expected.get(key, [])
                    if ref != obs:
                        if key[1] == "merge_bin" and explained_bin_ties(ref, obs, by_id):
                            details.setdefault("tied_bin_order", []).append(key[2])
                            counts["tied_bin_orders"] += 1
                        else:
                            failures.append(f"selection {key}")
            for label, reference, amps in (("clip mask", clips, actual_clips), ("velocity bins", bins, actual_bins)):
                translated = {(s, lineage.get(key, key)): value for (s, key), value in amps.items() if s == stage}
                if translated != {key: value for key, value in reference.items() if key[0] == stage}:
                    failures.append(label)
        for keys, new in actual[stage]:
            old_lineage = [lineage.pop(key) for key in keys]
            before = [precise(records.pop(key)) for key in keys]
            after = [precise(particle) for key, particle in new]
            counts["accepted"] += 1
            lab, thermal, thermal_change, floor = moments(before, after)
            maxima["moment"] = max(maxima["moment"], float(lab))
            maxima["centered_energy"] = max(maxima["centered_energy"], float(thermal))
            if lab > MOMENT_LIMIT:
                failures.append("laboratory invariant")
            # Only velocity splits change stored velocities.
            rounding_limited = stage != 2 and mode == "velocity" and thermal_change <= floor
            if thermal > MOMENT_LIMIT and not rounding_limited:
                failures.append("centered invariant")
            if stage == 2:
                correct = [(*p[:6], weight) for p, weight in
                           zip(before, independent_merge(before, len(new)))]
            elif mode == "velocity":
                pair = next((key[2] for key, members in observations.items()
                             if key[:2] == (stage, "velocity_pair") and members == keys), None)
                exact_draws = [draw_values[stage, pair, i] for i in range(2)]
                correct = independent_velocity(before, exact_draws)
                if shape == "translated_cold":
                    counts["cold_tuples"] += 1
                    maxima["cold_floor_fraction"] = max(maxima["cold_floor_fraction"],
                                                         float(relative(thermal_change, D(0), floor)))
                    if (stage, pair) in spreads:
                        details["cold_reference_spread"] = spreads[stage, pair]
            else:
                correct = independent_spatial(before[0], f, stage)
            if correct:
                state = group_state(before, correct, after, h)
                maxima["independent_state"] = max(maxima["independent_state"], float(state))
                if state > STATE_LIMIT:
                    failures.append("independent state")
            resulting_ids = old_lineage[:len(new)] + list(range(children + 1, children + 1 +
                                                                max(0, len(new) - len(old_lineage))))
            expected_states = archives[SNAPSHOTS[stage + 1]]
            if not own and all(key in expected_states for key in resulting_ids):
                reference_after = [precise(expected_states[key]) for key in resulting_ids]
                reference_lab, _, reference_thermal, reference_floor = moments(before, reference_after)
                maxima["reference_laboratory"] = max(maxima["reference_laboratory"], float(reference_lab))
                if reference_lab > MOMENT_LIMIT:
                    counts["reference_laboratory_breaches"] += 1
                    details.setdefault("reference_laboratory_breaches", []).append(old_lineage)
                if correct:
                    reference_state = group_state(before, correct, reference_after, h)
                    maxima["reference_state"] = max(maxima["reference_state"], float(reference_state))
                    if reference_state > STATE_LIMIT:
                        counts["reference_state_breaches"] += 1
                        details.setdefault("reference_state_breaches", []).append(old_lineage)
                if shape == "translated_cold":
                    ref_fraction = relative(reference_thermal, D(0), reference_floor)
                    maxima["reference_cold_floor_fraction"] = max(maxima["reference_cold_floor_fraction"],
                                                                    float(ref_fraction))
                    if ref_fraction > 1:
                        counts["reference_cold_breaches"] += 1
            for d in range(3):
                old_moment = sum(p[d] * p[-1] for p in before)
                new_moment = sum(p[d] * p[-1] for p in after)
                normalized = relative(new_moment, old_moment, D.from_float(h) * sum(p[-1] for p in before))
                maxima["first_spatial_moment"] = max(maxima["first_spatial_moment"], float(normalized))
            maxima["unconstrained_nodal_charge"] = max(maxima["unconstrained_nodal_charge"],
                float(deposit_difference(before, after, h, f[11:14])))
            for index, (key, record) in enumerate(new):
                if index < len(old_lineage):
                    lineage[key] = old_lineage[index]
                else:
                    children += 1
                    lineage[key] = children
                records[key] = record
        if not own:
            expected_states = archives[SNAPSHOTS[stage + 1]]
            by_id = {lineage[key]: value for key, value in records.items()}
            if expected_states.keys() != by_id.keys():
                failures.append(f"stage {stage} survivor IDs")
            elif by_id:
                stored = list(map(precise, expected_states.values()))
                observed = [precise(by_id[key]) for key in expected_states]
                state = group_state(stored, stored, observed, h)
                maxima["snapshot_state"] = max(maxima["snapshot_state"], float(state))
                if state > STATE_LIMIT:
                    failures.append(f"stage {stage} snapshot state")
    if not own and counts["draws"] != len(draws):
        failures.append("draw count")
    if "planner_error" in details:
        failures.append("planner error")
    if failures:
        details["discrepancies"] = failures
    return counts, maxima, details, reason_pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=pathlib.Path)
    parser.add_argument("executable", type=pathlib.Path)
    parser.add_argument("output", type=pathlib.Path)
    parser.add_argument("--trace-sha256", help="expected SHA-256 of the frozen input")
    args = parser.parse_args()
    with args.trace.open("rb") as file:
        trace_hash = hashlib.file_digest(file, "sha256").hexdigest()
    if args.trace_sha256 and args.trace_sha256 != trace_hash:
        raise ValueError("frozen trace SHA-256 mismatch")
    args.output.mkdir(parents=True, exist_ok=True)
    inputs = args.output / "cases.in"
    with inputs.open("w", encoding="utf-8") as stream:
        for name, rows in read_reference(args.trace):
            write_case(stream, name, rows)
    report = {}
    with localcontext() as ctx:
        ctx.prec = 80
        for stream in ("reference", "own"):
            output = args.output / f"{stream}.out"
            with inputs.open(encoding="utf-8") as source, output.open("w", encoding="utf-8") as target, (
                    args.output / f"{stream}.err").open("w", encoding="utf-8") as err:
                subprocess.run([str(args.executable), stream], stdin=source, stdout=target, stderr=err, check=True)
            counts = defaultdict(Counter)
            maxima = defaultdict(lambda: defaultdict(float))
            cases = {}
            reason_pairs = Counter()
            for (name, rows), (actual_name, actual) in zip(read_reference(args.trace), read_amps(output), strict=True):
                if name != actual_name:
                    raise ValueError(f"case stream mismatch {name} {actual_name}")
                mode = fixture(rows)[1]
                counted, measured, detail, decisions = score(name, rows, actual, stream == "own")
                counts[mode].update(counted)
                reason_pairs.update(decisions)
                counts[mode]["cases"] += 1
                counts[mode]["active"] += bool(counted["accepted"])
                counts[mode]["discrepancies"] += bool(detail.get("discrepancies"))
                for key, value in measured.items():
                    maxima[mode][key] = max(maxima[mode][key], value)
                if detail:
                    cases[name] = detail
            report[stream] = dict(counts=counts, maxima=maxima, cases=cases, merge_rejection_reasons=reason_pairs)
    report["trace_sha256"] = trace_hash
    report["status"] = "FAIL" if any(counts["discrepancies"] for stream in ("reference", "own")
                                     for counts in report[stream]["counts"].values()) else "PASS"
    with (args.output / "result.json").open("w", encoding="utf-8") as file:
        json.dump(report, file, indent=2, sort_keys=True, allow_nan=False)
        file.write("\n")
    return int(report["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
