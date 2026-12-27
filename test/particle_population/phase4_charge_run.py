#!/usr/bin/env python3
"""Run and audit the Phase 4 diagonal charge forecast on a completed OFF tape."""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

from charge_campaign import CHANNELS, LEAVES, MASTERS, TRIALS, check_cell, require, rows


METHODS = {"native": "native-constrained-amr", "nodal": "composite-nodal"}
CASES = tuple(f"{solver}-{geometry}" for solver in METHODS for geometry in ("wind", "sphere"))
REGIONS = {"all": LEAVES, "downstream": 512, "lateral": 1120, "other-coarse": 1952, "fine": 4096}
SITES = {("master", "all"): MASTERS, **{("leaf", key): count for key, count in REGIONS.items()}}
COUNTS = ("within", "excess", "unresolved", "exposed", "positive_D", "zero_D", "zero_D_excess", "over_0.10")
ACTIVITY = ("attempts", "accepted_groups", "removed", "draws", "refusals")


class MissingInput(Exception):
    """The supplied observer history has missing evidence."""


def input_path(path):
    if not path.is_file():
        raise MissingInput(str(path))
    return path


def deck_settings(path):
    settings = {}
    for line in input_path(path).read_text().splitlines():
        field, found, value = line.split("!", 1)[0].partition("=")
        if found:
            field = field.strip().lower()
            if field in {"steps", "sample_every", "step_s", "body", "population_observer_steps",
                         "particle_population", "method", "seed", "base_cells", "particle_geometry"}:
                require(field not in settings, f"duplicate deck setting {field}")
                settings[field] = value.strip().lower()
    return settings


def check_input(tape, deck, case, seed, pushes, cadence):
    solver, geometry = case.split("-")
    sphere = geometry == "sphere"
    settings = deck_settings(deck)
    expected = {"steps": str(pushes), "sample_every": str(cadence), "body": "on" if sphere else "off",
                "population_observer_steps": str(pushes), "particle_population": "none",
                "method": METHODS[solver], "seed": str(seed), "base_cells": "16"}
    for field, value in expected.items():
        require(settings.get(field) == value, f"expected deck {field}={value}")
    require(Decimal(settings.get("step_s", "NaN")) == Decimal("0.1"), "expected 0.1 s deck steps")
    if sphere:
        require(settings.get("particle_geometry") == "trajectory", "expected trajectory sphere")
    files = {deck}
    manifest_path = tape / "run_manifest.json"
    if pushes == 600 or manifest_path.is_file():
        linked = json.loads(input_path(manifest_path).read_text())
        layout = {"ranks": 4, "threads": 1, "steps": pushes, "seed": seed, "solver": solver,
                  "geometry": geometry, "observation_inputs": []}
        if pushes == 600:
            layout.update(sample_every=cadence, population_observer_steps=pushes)
        require(all(linked.get(field) == value for field, value in layout.items()), "wrong linked run manifest")
        require(linked["input_sha256"] == digest(deck), "deck hash differs from linked receipt")
        require(re.fullmatch(r"[0-9a-f]{64}", linked["executable_sha256"]) is not None and
                re.fullmatch(r"[0-9a-f]{40}", linked["source_revision"]) is not None,
                "invalid linked source or executable identity")
        files.add(manifest_path)
    for rank in range(4):
        config = tape / f"population_config_v1-r{rank}.tsv"
        record, = list(rows(input_path(config)))
        for field, value in {"rank": rank, "ranks": 4, "steps": pushes, "run_steps": pushes,
                             "seed": seed, "method": METHODS[solver], "body": int(sphere)}.items():
            require(record[field] == str(value), f"wrong {field} in {config.name}")
        for kind in ("config", "trace", "current", "transport", "balance", "contact", "vertices", "nodes"):
            files.add(input_path(tape / f"population_{kind}_v1-r{rank}.tsv"))
        for push in range(pushes + 1):
            for kind, suffix in (("cells", "tsv"), ("ids", "bin"), ("particles", "bin")):
                files.add(input_path(tape / f"population_{kind}_v1-r{rank}-s{push}.{suffix}"))
    science = input_path(tape / "science-history.csv")
    with science.open(newline="") as stream:
        samples = [(int(row["step"]), Decimal(row["t_s"])) for row in csv.DictReader(stream)]
    require([step for step, _ in samples] == list(range(0, pushes+1, cadence)), "wrong science cadence")
    require(all(abs(seconds - Decimal(step)/10) <= Decimal("1e-12") for step, seconds in samples),
            "science times do not match the 0.1 s replay clock")
    files.add(science)
    for optional in ("run_manifest.json", "exit.json", "exit.status", "stdout.log"):
        path = tape / optional
        if path.is_file():
            files.add(path)
    if (tape / "exit.json").is_file():
        receipt = json.loads((tape / "exit.json").read_text())
        require(receipt.get("returncode", receipt.get("exit_code", 0)) == 0, "linked replay input run failed")
    return sorted(files)


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def snapshot(paths, out, root):
    stamps = {}
    with out.open("x") as stream:
        for path in paths:
            meta = path.stat()
            stamps[path] = meta.st_dev, meta.st_ino, meta.st_size, meta.st_mtime_ns
            try:
                name = path.relative_to(root)
            except ValueError:
                name = path
            stream.write(f"{digest(path)}  {name}\n")
    return stamps


def check_unchanged(stamps):
    for path, expected in stamps.items():
        meta = path.stat()
        require((meta.st_dev, meta.st_ino, meta.st_size, meta.st_mtime_ns) == expected, f"tape changed at {path}")


def audit_steps(output, pushes):
    sites = defaultdict(set)
    activity = defaultdict(Counter)
    for row in rows(output / "charge-activity.tsv"):
        step, trial, leaf = int(row["step"]), row["trial"], int(row["leaf"])
        require(1 <= step <= pushes and trial in TRIALS and 0 <= leaf < LEAVES, "unexpected active leaf")
        key = step, trial
        require(leaf not in sites[key], "duplicate activity leaf")
        sites[key].add(leaf)
        for field in ACTIVITY:
            activity[key][field] += int(row[field])
        activity[key]["operated_cells"] += int(int(row["removed"]) > 0)
    per_trial = defaultdict(Counter)
    seen = set()
    midpoint = Decimal(0)
    for row in rows(output / "charge-steps.tsv"):
        step, trial = int(row["step"]), row["trial"]
        key = step, trial
        require(key in sites and key not in seen, "duplicate or unexpected step activity")
        seen.add(key)
        count = len(sites[key])
        require(count == (512 if trial.startswith("M1b") else 1632) == int(row["eligible_cells"]),
                "incorrect scope size")
        require(sites[key] == sites[1, trial], "scope membership changed during replay")
        group = activity[key]
        require(all(group[field] == int(row[field]) for field in ACTIVITY), "step activity does not close")
        require(group["accepted_groups"] == group["removed"], "expected one removal per diagonal group")
        if step == 1:
            require(group["removed"] > 0, "candidate did not exercise first sweep")
        for field in (*ACTIVITY, "operated_cells"):
            per_trial[trial][field] += group[field]
        for field in ("suppressed_hits", "suppressed_exits"):
            per_trial[trial][field] += int(row[field])
        midpoint = max(midpoint, Decimal(row["max_midpoint_disagreement"]))
    require(len(seen) == len(sites) == pushes * len(TRIALS), "step activity incomplete")
    require(midpoint <= Decimal("2e-11"), "independent midpoint failed its gross-scale gate")
    return per_trial, str(midpoint)


def score_summary(output, pushes, late):
    expected = {("single", k, k) for k in range(1, pushes+1)} | {
        ("launch-prefix", 1, k) for k in range(1, pushes+1)} | {
        ("late-prefix", late, k) for k in range(late, pushes+1)}
    seen = set()
    totals = defaultdict(Counter)
    partitions = defaultdict(Counter)
    full = {}
    peaks = {}
    for row in rows(output / "charge-windows.tsv"):
        family, first, last = row["family"], int(row["first"]), int(row["last"])
        window = family, first, last
        trial, channel = row["trial"], int(row["channel"])
        kind, region = row["site_kind"], row["region"]
        site = kind, region
        key = (*window, trial, channel, *site)
        require(window in expected and trial in TRIALS and 0 <= channel < len(CHANNELS) and site in SITES and
                key not in seen, "duplicate or unexpected scoring row")
        seen.add(key)
        total = int(row["sites"])
        counters = {field: int(row[field]) for field in COUNTS}
        require(total == SITES[site] and sum(counters[field] for field in COUNTS[:3]) == total and
                counters["zero_D"]+counters["positive_D"] == total and
                0 <= counters["zero_D_excess"] <= min(counters["zero_D"], counters["excess"]) and
                0 <= counters["over_0.10"] <= counters["positive_D"] and
                all(0 <= n <= total for n in counters.values()), "inconsistent site counts")
        for label in ("peak_", "ratio_"):
            witness = {field[len(label):]: value for field, value in row.items() if field.startswith(label)}
            require(first <= int(witness["P_step"]) <= last and first <= int(witness["D_step"]) <= last and
                    0 <= int(witness["site"]) < (LEAVES if kind == "leaf" else MASTERS) and
                    0 <= int(witness["P_master"]) < MASTERS and 0 <= int(witness["D_master"]) < MASTERS and
                    0 <= Decimal(witness["P_lo_C"]) <= Decimal(witness["P_C"]) <= Decimal(witness["P_hi_C"]) and
                    0 <= Decimal(witness["D_lo_C"]) <= Decimal(witness["D_C"]) <= Decimal(witness["D_hi_C"]),
                    "invalid charge interval witness")
        if channel == 0:
            require(counters["within"] == total and Decimal(row["peak_P_hi_C"]) == 0,
                    "electron population increment is not structurally zero")
        group = (*window, trial, channel)
        if region == "all":
            totals[kind, family, trial, CHANNELS[channel]].update(counters)
            peak_key = kind, family, trial, CHANNELS[channel]
            if peak_key not in peaks or Decimal(row["ratio_lower_ratio"]) > Decimal(peaks[peak_key]["ratio_lower_ratio"]):
                peaks[peak_key] = row
            if kind == "leaf":
                partitions[group].subtract(counters)
            if family != "single" and last == pushes:
                full[first, trial, channel, kind] = row
        else:
            partitions[group].update(counters)
    require(len(seen) == len(expected) * len(TRIALS) * len(CHANNELS) * len(SITES), "score rows incomplete")
    require(all(not any(group.values()) for group in partitions.values()), "regional counts do not close")
    return expected, full, totals, peaks


def audit_terminal(output, full, late):
    for first in (1, late):
        counts = defaultdict(Counter)
        seen = set()
        for row in rows(output / f"charge-cells-from-{first}.tsv"):
            trial, channel, leaf = row["trial"], int(row["channel"]), int(row["leaf"])
            key = trial, channel, leaf
            require(trial in TRIALS and 0 <= channel < len(CHANNELS) and 0 <= leaf < LEAVES and
                    key not in seen, "duplicate or unexpected terminal leaf")
            seen.add(key)
            state = check_cell(row).lower()
            count = counts[trial, channel]
            count[state] += 1
            count["zero_D"] += Decimal(row["D_C"]) == 0
            count["zero_D_excess"] += Decimal(row["D_C"]) == 0 and state == "excess"
        require(len(seen) == len(TRIALS) * len(CHANNELS) * LEAVES, "incomplete terminal leaf map")
        for (trial, channel), count in counts.items():
            window = full[first, trial, channel, "leaf"]
            require(all(count[field] == int(window[field]) for field in
                        ("within", "excess", "unresolved", "zero_D", "zero_D_excess")),
                    "terminal leaf map differs from full window")
        seen = set()
        for row in rows(output / f"charge-masters-from-{first}.tsv"):
            series, channel, master = row["series"], int(row["channel"]), int(row["master"])
            key = series, channel, master
            require(series in (*TRIALS, "OFF") and 0 <= channel < len(CHANNELS) and 0 <= master < MASTERS and
                    key not in seen, "duplicate or unexpected terminal master")
            seen.add(key)
            if channel == 0 and series != "OFF":
                require(Decimal(row["peak_C"]) == 0 and Decimal(row["peak_error_C"]) == 0,
                        "electron master is not a structural zero")
        require(len(seen) == (1+len(TRIALS))*len(CHANNELS)*MASTERS, "incomplete terminal master map")


def emit_json(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2)
        stream.write("\n")


def run(args):
    tape, output, exe = (p.resolve() for p in (args.tape, args.output, args.executable))
    deck = args.deck.resolve() if args.deck else tape / "run.in"
    pushes, late, cadence = (3, 2, 1) if args.short_fixture else (600, 401, 10)
    output.mkdir()
    result = {"case": args.case, "seed": args.seed, "tape": str(tape), "method": "diagonal",
              "scope": "fixed-field charge replay", "status": "ERROR", "allocation": "PROVISIONAL",
              "linked_intervention": "SKIPPED", "steps": pushes, "sample_every": cadence, "ranks": 4,
              "step_s": "0.1", "short_fixture": args.short_fixture, "full_windows": [[1, pushes], [late, pushes]]}
    code = 2
    try:
        inputs = check_input(tape, deck, args.case, args.seed, pushes, cadence)
        shutil.copyfile(deck, output / "run.in")
        command = [str(exe), str(tape), str(output / "replay")]
        if args.short_fixture:
            command.append("--short-fixture")
        result["command"] = command
        result["executable_sha256"] = digest(input_path(exe))
        stamps = snapshot(inputs, output / "input.sha256", tape)
        with (output / "replay.log").open("x") as log:
            process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
        check_unchanged(stamps)
        if process.returncode != 0:
            result["status"] = {77: "SKIPPED", 1: "FAIL"}.get(process.returncode, "ERROR")
            code = process.returncode if process.returncode in {77, 1, 2} else 2
        else:
            require(re.search(r"^REPLAY_COMPLETE .* allocation=PROVISIONAL merge=diagonal$",
                              (output / "replay.log").read_text(), flags=re.MULTILINE), "missing completion receipt")
            replay = output / "replay"
            activity, midpoint = audit_steps(replay, pushes)
            expected, full, totals, peaks = score_summary(replay, pushes, late)
            audit_terminal(replay, full, late)
            leaf = [counts for key, counts in totals.items() if key[0] == "leaf"]
            master = [counts for key, counts in totals.items() if key[0] == "master"]
            def verdict(group):
                if any(c["excess"] for c in group):
                    return "FAIL"
                if any(c["unresolved"] for c in group):
                    return "SKIPPED"
                return "PASS"
            result.update(status=verdict(leaf), master_diagnostic=verdict(master), windows=len(expected),
                          midpoint_max_gross_relative=midpoint, activity=activity,
                          leaf_scores=len(expected)*len(TRIALS)*len(CHANNELS)*LEAVES,
                          master_scores=len(expected)*len(TRIALS)*len(CHANNELS)*MASTERS,
                          full_window_scores=list(full.values()),
                          aggregates=[dict(zip(("site_kind", "family", "trial", "channel"), key), **counts)
                                      for key, counts in totals.items()],
                          worst_ratio_witnesses=list(peaks.values()))
            code = {"PASS": 0, "FAIL": 1, "SKIPPED": 77}[result["status"]]
    except MissingInput as error:
        result.update(status="SKIPPED", reason=f"missing {error}")
        code = 77
    except Exception as error:
        result.update(status="ERROR", reason=str(error))
    emit_json(output / "result.json", result)
    print(f"{result['status']} {args.case} seed={args.seed} windows={result.get('windows', 0)} {output}", flush=True)
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tape", type=Path)
    parser.add_argument("output", type=Path, help="fresh output directory")
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--deck", type=Path, help="input snapshot, defaults to TAPE/run.in")
    parser.add_argument("--short-fixture", action="store_true", help="three-push engineering control only")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        return run(args)


if __name__ == "__main__":
    sys.exit(main())
