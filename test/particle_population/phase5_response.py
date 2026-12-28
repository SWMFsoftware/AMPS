#!/usr/bin/env python3
"""Score the compact response receipts for one linked C16 wind run.

The C++ observer is the independent direct particle redeposition oracle. This
reader joins its per-rank results to the global commit and solve clocks, and
applies the fixed numerical gates. The inputs are AMPS engineering evidence.
"""

import argparse
import csv
import json
import math
from pathlib import Path
import re


GROSS_RESPONSE_LIMIT = 2e-11
TRUE_RESIDUAL_LIMIT = 1e-10
WORK_LIMIT = 2e-11
SPECIES_MOMENT_LIMIT = 2e-13
PROBES = ("constant", "affine", "alternating")
ASSEMBLED = tuple("csr_" + probe for probe in PROBES)
RESPONSE_COLUMNS = ("step", "generation", "rank", "solver", "markers",
                    "gather", "source", *PROBES, *ASSEMBLED, "drift_moments")
WIND_COUNTS = ("ion_before", "ion_after", "ion_arrivals", "electron_before",
               "electron_after", "electron_arrivals", "downstream_before",
               "downstream_after", "lateral_before", "lateral_after", "selected_cells",
               "triggered_cells", "idle_cells", "removed", "refused", "draws", "active_cells")
WIND_WEIGHTS = ("ion_weight_before", "ion_weight_after", "electron_weight_before",
                "electron_weight_after")
WIND_MOMENTS = ("max_corner_relative", "max_diagonal_relative", "max_corner_abs",
                "prefix_peak", "prefix_excess", "late_peak", "late_excess")
METHODS = {"native-constrained-amr": "native", "composite-nodal": "nodal"}
SOLVE_TAGS = {"WIND_NATIVE_AMR_SOLVE": "native", "WIND_NODAL_SOLVE": "nodal"}
SCOPE_NCELLS = {"downstream-coarse": 512, "downstream-lateral-coarse": 1632}
NUMERICAL_ABORTS = ("ECSIM_POPULATION_RESPONSE_MISMATCH", "scaled physical residual failed",
                    "perturbation Maxwell work balance failed",
                    "mover samples disagree with the field-visible work")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def gate(condition, message):
    if not condition:
        raise ArithmeticError(message)


def count(value, label):
    require(re.fullmatch(r"[0-9]+", value) is not None, f"invalid count {label}: {value!r}")
    return int(value)


def finite(value, label):
    result = float(value)
    require(math.isfinite(result), f"nonfinite {label}: {value!r}")
    return result


def limited(value, scale, label):
    gate(abs(value) <= scale, f"{label} {value:.17g} exceeds {scale:.17g}")
    return abs(value)


def table(path, required, exact=False):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = reader.fieldnames or ()
        require(len(fields) == len(set(fields)) and set(required) <= set(fields)
                and (not exact or tuple(fields) == required), f"invalid header in {path.name}")
        for row in reader:
            require(None not in row and None not in row.values(),
                    f"truncated or extra columns in {path.name}:{reader.line_num}")
            yield row


def settings(path, sphere=False):
    blocks = {}
    block = None
    for line in path.read_text().splitlines():
        line = line.partition("!")[0].strip()
        if line.startswith("#begin "):
            block = line.split()[1].rstrip(":").lower()
            require(block not in blocks, f"duplicate {block} input block")
            blocks[block] = {}
        elif line.startswith("#end "):
            block = None
        elif block and "=" in line:
            key, value = (item.strip().lower() for item in line.split("=", 1))
            require(key not in blocks[block], f"duplicate input {block}.{key}")
            blocks[block][key] = value
    wind = blocks["lunar_wind"]
    require(wind["body"] == ("on" if sphere else "off") and count(wind["base_cells"], "base_cells") == 16
            and finite(wind["refined_width_km"], "refined_width_km") > 0,
            "incorrect body setting or C16 refinement")
    steps = count(wind["steps"], "steps")
    require(steps > 0, "input declares no pushes")
    solver = METHODS[blocks["ecsim_method"]["method"]]
    thermal = [finite(wind[f"{species}_temperature_k"], species) for species in ("electron", "ion")]
    require(min(thermal) >= 0, "negative input temperature")
    mode = blocks["population_experiment"]["mode"]
    if sphere:
        # Strip the prefix only after verifying that both the caller and
        # the run explicitly opted into the absorbing-body experiment.
        material = blocks["material"]
        require(mode.startswith("sphere-") and material["particle_geometry"] == "trajectory" and
                material["particle_boundary"] == "absorb" and float(material["relative_permittivity"]) == 1.
                and float(wind["radius_km"]) == 1737.4, "expected the absorbing sphere card")
        mode = mode[len("sphere-"):]
    require(mode in {"baseline", "continuous", "impulse"}, f"unexpected experiment mode {mode}")
    amr = blocks["amr"]
    require(amr["particle_population"] == ("none" if mode == "baseline" else "adaptive"),
            "experiment mode disagrees with the AMR settings")
    scope = amr.get("population_scope")
    if mode != "baseline":
        require(scope in SCOPE_NCELLS, "unsupported adaptive scope")
    return steps, solver, ("cold" if max(thermal) == 0 else "warm"), mode, scope


def solve_records(path, steps, solver):
    ranks = set()
    rows = []
    peak = dict(residual=0., field_work=0., source_work=0.)
    rank_prefix = "AMPS: The total number of the MPI processes="
    with path.open(errors="replace") as stream:
        for line in stream:
            if line.startswith(rank_prefix):
                ranks.add(count(line[len(rank_prefix):].strip(), "MPI size"))
            words = line.split()
            if not words or words[0] not in SOLVE_TAGS:
                continue
            tag = words[0]
            require(SOLVE_TAGS[tag] == solver and len(words) == (12 if solver == "native" else 7),
                    f"unexpected solve record {line.strip()}")
            step = count(words[1], "solve step")
            require(step == len(rows) + 1 and step <= steps, f"unexpected solve step {step}")
            iterations = count(words[3], "solve iterations")
            pushed = count(words[6], "pushed markers")
            require(pushed > 0, f"empty C16 wind solve at push {step}")
            if solver == "native":
                count(words[7], "solve restarts")
                actions = count(words[8], "solve actions")
                require(actions >= iterations, f"missing native solve actions at push {step}")
                for column in words[9:]:
                    finite(column, "native shadow statistic")
            for name, index, limit in (("residual", 2, TRUE_RESIDUAL_LIMIT),
                                       ("field_work", 4, WORK_LIMIT), ("source_work", 5, WORK_LIMIT)):
                value = finite(words[index], f"solve {step} {name}")
                if name == "residual":
                    require(value >= 0, f"negative scaled true residual at push {step}")
                peak[name] = max(peak[name], limited(value, limit, f"solve {step} {name}"))
            rows.append(pushed)
    require(len(ranks) == 1 and min(ranks) > 0, "missing or inconsistent MPI size")
    require(len(rows) == steps, f"expected {steps} solves, found {len(rows)}")
    return ranks.pop(), rows, peak


def transactions(path, steps, mode, scope):
    columns = ("push", "enabled", *WIND_COUNTS, *WIND_WEIGHTS, *WIND_MOMENTS)
    states, removed, activity = [], 0, []
    peak = dict.fromkeys(WIND_MOMENTS, 0.)
    for step, row in enumerate(table(path, columns), 1):
        require(count(row["push"], "transaction push") == step and step <= steps,
                f"missing, repeated or extra transaction at push {step}")
        enabled = count(row["enabled"], "enabled")
        require(enabled in (0, 1) and bool(enabled) == (mode != "baseline" and
                (mode != "impulse" or not activity)), f"inconsistent enable flag at push {step}")
        counts = {key: count(row[key], key) for key in WIND_COUNTS}
        weights = {key: finite(row[key], key) for key in WIND_WEIGHTS}
        moments = {key: finite(row[key], key) for key in WIND_MOMENTS}
        require(min(weights.values()) >= 0, f"negative population weight at push {step}")
        require(min(moments.values()) >= 0, f"negative transaction diagnostic at push {step}")
        deletion = counts["removed"]
        gate((enabled or deletion == 0) and counts["ion_before"] - counts["ion_after"] == deletion
             and counts["electron_before"] == counts["electron_after"],
             f"population transaction count mismatch at push {step}")
        downstream = counts["downstream_before"] - counts["downstream_after"]
        lateral = counts["lateral_before"] - counts["lateral_after"]
        gate(downstream >= 0 and lateral >= 0 and downstream + lateral == deletion,
             f"geographic deletion census differs at push {step}")
        active = counts["active_cells"]
        triggered = counts["triggered_cells"]
        idle = counts["idle_cells"]
        selected = counts["selected_cells"]
        gate(triggered <= selected and (not enabled or triggered == active + idle),
             f"inconsistent trigger census at push {step}")
        gate(enabled or not any((counts["draws"], counts["refused"], active, idle)),
             f"controller activity while disabled at push {step}")
        if scope:
            gate((scope != "downstream-coarse" or lateral == 0)
                 and selected == SCOPE_NCELLS[scope], f"wrong geographic mask at push {step}")
        else:
            gate(selected in SCOPE_NCELLS.values(), f"wrong baseline geographic mask at push {step}")
        gate((deletion == 0) == (active == 0), f"inconsistent edit activity at push {step}")
        gate(all(counts[f"{species}_arrivals"] <= counts[f"{species}_after"]
                 for species in ("ion", "electron")), f"not all arriving markers survived push {step}")
        for species in ("ion", "electron"):
            before = weights[f"{species}_weight_before"]
            after = weights[f"{species}_weight_after"]
            limited(after - before, SPECIES_MOMENT_LIMIT * (before + after),
                    f"push {step} {species} transaction weight")
        for key in ("max_corner_relative", "max_diagonal_relative", "prefix_excess", "late_excess"):
            limit = SPECIES_MOMENT_LIMIT if key.endswith("relative") else 0.
            limited(moments[key], limit, f"push {step} {key}")
        for key, value in moments.items():
            peak[key] = max(peak[key], value)
        states.append(counts["ion_after"] + counts["electron_after"])
        removed += deletion
        if deletion:
            activity.append(step)
    require(len(states) == steps, f"expected {steps} transactions, found {len(states)}")
    return removed, activity, states, peak


def preparations(directory, solver, ranks, pushes, states):
    count_expected = len(pushes) + (solver == "native")
    totals = [0] * count_expected
    peak = {name: 0. for name in ("gather", "source", *PROBES, "drift_moments")}
    if solver == "native":
        peak.update(dict.fromkeys(ASSEMBLED, 0.))
    prefix = "population_next_response_v1-r"
    files = [directory / f"{prefix}{rank}.tsv" for rank in range(ranks)]
    require(set(directory.glob(f"{prefix}*.tsv")) == set(files), "incomplete or extra response rank set")
    for rank, path in enumerate(files):
        observed = 0
        for step, row in enumerate(table(path, RESPONSE_COLUMNS, exact=True), 1):
            label = f"preparation {step} rank {rank}"
            require(count(row["step"], "preparation step") == step and step <= count_expected,
                    f"missing, repeated or extra {label}")
            require(count(row["generation"], "generation") == step - 1, f"stale generation at {label}")
            require(count(row["rank"], "rank") == rank and row["solver"] == solver,
                    f"rank or solver mismatch at {label}")
            totals[step - 1] += count(row["markers"], "local prepared markers")
            if solver == "nodal":
                require(all(row[name] == "NA" for name in ASSEMBLED), f"unexpected sparse rows at {label}")
            for name in peak:
                # The C++ norm explicitly writes positive infinity when
                # the reference scale is zero and the difference is nonzero.
                value = float(row[name])
                require(value >= 0, f"negative gross-normalized discrepancy {name} at {label}")
                peak[name] = max(peak[name], limited(value, GROSS_RESPONSE_LIMIT, f"{label} {name}"))
            observed = step
        require(observed == count_expected, f"expected {count_expected} preparations on rank {rank}, found {observed}")
    # Task 8 edits happen after the mover. The k-th solve uses generation
    # k−1, whereas transaction k's census includes physical boundary events.
    # Native carries one more preparation for the final committed population.
    for step, actual in enumerate(totals, 1):
        if step <= len(pushes):
            gate(actual == pushes[step - 1], f"prepared and moved census differ at push {step}")
        if step > 1:
            gate(actual == states[step - 2], f"preparation {step} differs from committed census")
    return count_expected, peak


def score(directory, sphere=False):
    steps, solver, thermal, mode, scope = settings(directory / "run.in", sphere=sphere)
    exit_receipt = json.loads((directory / "exit.json").read_text())
    output = directory / "stdout.log"
    if exit_receipt["returncode"]:
        with output.open(errors="replace") as stream:
            for line in stream:
                for marker in NUMERICAL_ABORTS:
                    gate(marker not in line, line.strip())
        raise ValueError(f"MPI exited with {exit_receipt['returncode']}")
    ranks, pushes, solve_peak = solve_records(output, steps, solver)
    require(exit_receipt["mpi_processes"] == ranks, "exit and runtime MPI sizes differ")
    removed, activity, states, transaction_peak = transactions(directory / "population_wind_v1.tsv",
                                                               steps, mode, scope)
    prepared, response_peak = preparations(directory, solver, ranks, pushes, states)
    exposed = [step for step in activity if step < prepared]
    return dict(status="PASS", path=str(directory), solver=solver, thermal=thermal, ranks=ranks,
                solved=steps, prepared=prepared, native_final_preparation=solver == "native",
                mode=mode, scope=scope, live_control=mode != "baseline", removed=removed,
                transaction_count=len(states), edit_pushes=activity, prepared_edit_pushes=exposed,
                live_edit_exposure=("PASS" if exposed else "SKIPPED"),
                solve_maxima=solve_peak, response_maxima=response_peak,
                transaction_maxima=transaction_peak)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--sphere", action="store_true")
    args = parser.parse_args()
    directory = args.directory
    try:
        result = score(directory, sphere=args.sphere)
    except ArithmeticError as error:
        result = dict(status="FAIL", path=str(directory), reason=str(error))
    except (OSError, ValueError, KeyError, IndexError, TypeError, csv.Error) as error:
        result = dict(status="ERROR", path=str(directory), reason=str(error))
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    raise SystemExit({"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]])
