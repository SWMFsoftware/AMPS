#!/usr/bin/env python3
"""Check rank receipts, C16 layers, and the two-species wind balance.

This check uses the independent outer-face event stream and the known launch.
It complements the charge and next-solve tests. It cannot infer a small change
in local field response from conservation of total represented number.
"""

import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path

from phase5_response import WIND_COUNTS, WIND_WEIGHTS, count, finite, gate, require, settings, table
from phase6_surface import LIMIT, impact_ledger, number
from phase4_metrics import CHARGE_C, single_receipt


RANK_FIELDS = ("push", "enabled", "before", "arrivals", "removed", "refused", "draws",
               "active_cells", "local_maximum", "transient_slots", "seconds")
LAYER_FIELDS = ("push", "region", "i", "cells", "before", "after", "arrivals", "selected",
                "triggered", "idle", "active")
FLUX_FIELDS = ("step", "time_s", "face", "species", "direction", "macro_count",
               "represented_number", "charge_norm", "px_norm", "py_norm", "pz_norm", "kinetic_norm")
FACES = ("x-min", "x-max", "y-min", "y-max", "z-min", "z-max")
SPECIES = {"electron": "electron", "proton": "ion"}


def launch(directory, steps, *, sphere=False):
    # The common launch has 8 particles of EACH species per h_f^3 tile,
    # even on coarse leaves. The sphere rejects paired launch sites in
    # the solid and leaves the fine marker weight unaffected. Recover
    # represented launch number from the accepted tuple census and fine
    # marker weight, not from an effective or analytic exterior volume.
    params = {}
    tuples = {}
    with (directory / "stdout.log").open(errors="replace") as stream:
        for line in stream:
            if line.startswith(("LUNAR_PILOT_SETUP ", "LUNAR_PILOT_INPUT ")):
                words = line.split()
                require(words[0] not in params, f"duplicate {words[0]}")
                params[words[0]] = dict(w.split("=", 1) for w in words[1:])
            elif line.startswith("WIND_TUPLES "):
                _, kind, push, n, _, _ = line.split()
                i = count(push, "tuple push")
                require(i not in tuples and kind == ("inlet" if i else "launch"), "bad tuple clock")
                tuples[i] = count(n, "tuple count")
    setup = params["LUNAR_PILOT_SETUP"]
    case = params["LUNAR_PILOT_INPUT"]
    require(case["body"] == ("on" if sphere else "off") and case["base_cells"] == "16"
            and case["markers_per_fine_cell_species"] == "8"
            and number(case["box_width_m"]) == 13584000 and number(case["patch_width_m"]) == 6792000
            and number(case["fine_width_m"]) == 424500 and count(case["steps"], "steps") == steps,
            "launch is outside the C16 geometry contract")
    initial = 8 * 32**3
    require(set(tuples) == set(range(steps + 1)), "missing or extra inlet receipt")
    unit = number(setup["marker_weight_unit"])
    density = number(case["density_m3"])
    dt = number(case["step_s"])
    require(min(density, unit, dt) > 0, "invalid launch normalization")
    if sphere:
        require(number(case["radius_m"]) == 1737400 and setup["frame"] == "moon-centred",
                "unsupported sphere radius or frame")
        scale = number(setup["n_unit_m3"]) * number(setup["length_unit_m"])**3
        require(abs(scale - unit) <= LIMIT * unit, "sphere physical number normalization mismatch")
        gate(0 < tuples[0] < 2 * initial and tuples[0] % 2 == 0, "incorrect paired sphere launch count")
        initial = tuples[0] // 2
        fine_weight = density * number(case["fine_width_m"])**3 / (8 * unit)
        return initial, fine_weight * initial, dt, tuples
    gate(tuples[0] == 2 * initial, "incorrect total launch count")
    return initial, density * number(case["box_width_m"])**3 / unit, dt, tuples


def owners(directory, global_rows, ranks):
    # A rank can have no eligible cells. Require its empty refusal file and
    # its row on every push, otherwise a missed collective is undetectable.
    n = len(global_rows)
    total = [Counter() for _ in global_rows]
    reasons = Counter()
    peak = 0
    for kind in ("rank", "refusals"):
        expected = {f"population_wind_{kind}_v1_r{r}.tsv" for r in range(ranks)}
        require({p.name for p in directory.glob(f"population_wind_{kind}_v1_r*.tsv")} == expected,
                f"missing or extra {kind} files")
    for rank in range(ranks):
        refusal = Counter()
        seen = set()
        file = directory / f"population_wind_refusals_v1_r{rank}.tsv"
        for row in table(file, ("push", "reason", "count"), exact=True):
            t = count(row["push"], "refusal push")
            k = count(row["count"], "refusal count")
            label = row["reason"].strip()
            require(1 <= t <= n and label and k and (t, label) not in seen,
                    f"invalid refusal summary rank {rank} push {t}")
            seen.add((t, label))
            reasons[label] += k
            refusal[t] += k
        file = directory / f"population_wind_rank_v1_r{rank}.tsv"
        t = 0
        for t, row in enumerate(table(file, RANK_FIELDS, exact=True), 1):
            m = {k: count(row[k], k) for k in RANK_FIELDS[:-1]}
            require(t <= n and m["push"] == t and finite(row["seconds"], "seconds") >= 0,
                    f"invalid rank clock rank {rank} push {t}")
            # Each successful group consumes 16 distinct eligible ions and
            # removes one. Failed attempts may revisit the same originals.
            gate(m["enabled"] == global_rows[t-1]["enabled"] and m["transient_slots"] == 0
                 and m["arrivals"] + 16*m["removed"] <= m["before"] <= m["local_maximum"]
                 and m["refused"] == refusal[t] and m["draws"] >= m["removed"] + m["refused"]
                 and m["active_cells"] <= m["removed"],
                 f"rank accounting mismatch rank {rank} push {t}")
            total[t-1].update(m)
            peak = max(peak, m["before"])
        require(t == n, f"rank {rank} ended early")
    for t, (m, g) in enumerate(zip(total, global_rows), 1):
        gate(all(m[k] == g[k] for k in ("removed", "draws", "refused", "active_cells"))
             and all(m[k] == g["ion_"+k] + g["electron_"+k] for k in ("before", "arrivals")),
             f"owner/global mismatch push {t}")
    return dict(refusal_reasons=dict(reasons), peak_rank_count=peak)


def layers(directory, global_rows, combined):
    stream = table(directory / "population_wind_layers_v1.tsv", LAYER_FIELDS, exact=True)
    inventory = Counter()
    for t, g in enumerate(global_rows, 1):
        total = Counter()
        for name in ("downstream", "lateral"):
            region = Counter()
            for i in range(16):
                row = next(stream, None)
                require(row and (row["push"], row["region"], row["i"]) == (str(t), name, str(i)),
                        f"layer order or coverage push {t} {name} {i}")
                m = {k: count(row[k], k) for k in LAYER_FIELDS[3:]}
                # Physical leaf geometry gives two 16x16 planes and ten
                # disjoint shells of 16x16 - 12x12 leaves. Count arrivals
                # in occupancy but exclude them from the floor(27*1.5)+1
                # threshold and all groups of sixteen.
                cells = 256 * (i < 2) if name == "downstream" else 112 * (2 <= i < 12)
                selected = cells if name == "downstream" or combined else 0
                dropped = m["before"] - m["after"]
                eligible = m["before"] - m["arrivals"]
                gate(m["cells"] == cells and m["selected"] == selected and m["triggered"] <= selected
                     and (cells or not m["before"]) and m["after"] >= m["arrivals"]
                     and 41*m["triggered"] <= eligible and 16*dropped <= eligible
                     and (not selected or m["triggered"] or eligible <= 40*selected)
                     and m["active"] <= dropped and bool(m["active"]) == bool(dropped)
                     and m["active"] + m["idle"] == g["enabled"] * m["triggered"],
                     f"layer accounting mismatch push {t} {name} {i}")
                region.update(m)
                if cells and 76 <= t <= 150:
                    inventory[f"{name}_{i}"] += m["after"]
            gate(all(region[k] == g[name+"_"+k] for k in ("before", "after")),
                 f"regional summary mismatch push {t} {name}")
            total.update(region)
        gate(total["before"] - total["after"] == g["removed"]
             and total["arrivals"] <= g["ion_arrivals"]
             and all(total[k] == g[k+"_cells"] for k in ("selected", "triggered", "active", "idle")),
             f"global layer totals mismatch push {t}")
    require(next(stream, None) is None, "extra layer records")
    return dict(layer_inventory_76_150=dict(inventory) if len(global_rows) >= 150 else None)


def boundary(directory, global_rows, *, sphere=False, baseline=False):
    # Launch plus integrated net face flux gives represented number at both
    # sides of every merge. The cumulative marker count additionally loses
    # all earlier accepted eliminations, but never a refused proposal.
    n0, w0, dt, tuples = launch(directory, len(global_rows), sphere=sphere)
    stream = table(directory / "boundary-flux.tsv", FLUX_FIELDS, exact=True)
    markers = dict.fromkeys(SPECIES.values(), n0)
    net = dict.fromkeys(SPECIES.values(), w0)
    scale = net.copy()
    peak = dict.fromkeys(SPECIES.values(), Decimal(0))
    bypass = Counter()
    surface = []
    signed_face_sum = Decimal(0)
    if sphere:
        log = (directory / "stdout.log").read_text(errors="replace").splitlines()
        impacts = impact_ledger(log, len(global_rows))
        unit = number(single_receipt(log, "LUNAR_PILOT_SETUP")["marker_weight_unit"])
        charge_unit = unit * Decimal(str(CHARGE_C))
        surface.append(dict(step=0, retained_charge_C=0., total_charge_C=0., boundary_charge_C=0.,
                            charge_error_C={"before": 0., "after": 0.},
                            species={s: dict(macro_count=0, interval_macro_count=0, cumulative_number=0.,
                                             interval_number=0., cumulative_charge_C=0.) for s in SPECIES}))
    for t, g in enumerate(global_rows, 1):
        incoming, outgoing = Counter(), Counter()
        for face in FACES:
            for label, sp in SPECIES.items():
                for direction in ("in", "out"):
                    row = next(stream, None)
                    require(row and (row["step"], row["face"], row["species"], row["direction"]) ==
                            (str(t), face, label, direction)
                            and abs(number(row["time_s"]) - t*dt) <= t*dt*Decimal("1e-15"),
                            f"face coverage or clock mismatch push {t} {face} {label} {direction}")
                    k = count(row["macro_count"], "face count")
                    w = number(row["represented_number"])
                    require(w >= 0 and bool(k) == bool(w), "invalid face weight")
                    charge = number(row["charge_norm"])
                    gate(charge == (-w if sp == "electron" else w),
                         f"species charge mismatch push {t} {face} {label}")
                    if sphere:
                        signed_face_sum += charge if direction == "in" else -charge
                    if direction == "in":
                        incoming[sp] += k
                        net[sp] += w
                    else:
                        outgoing[sp] += k
                        net[sp] -= w
                    scale[sp] += w
        # A substep flight that exits through a second face contributes
        # both fluxes and never enters an owner list. The physical net
        # includes those pairs, the protected-arrival census excludes them.
        gate(sum(g[s+"_arrivals"] for s in markers) == tuples[t], f"arrival tuples push {t}")
        collections = {}
        if sphere:
            hit, previous = impacts[t], impacts[t-1]
        for label, sp in SPECIES.items():
            rim = incoming[sp] - g[sp+"_arrivals"]
            gate(0 <= rim <= outgoing[sp], f"impossible rim crossing push {t} {sp}")
            bypass[sp] += rim
            markers[sp] += incoming[sp] - outgoing[sp]
            if sphere:
                # Collection happens in the production mover, before
                # any merge. A merge changes ion marker census after the
                # owner sweep and has no weight or collection delta.
                k = hit.counts[label] - previous.counts[label]
                w = hit.number_norm[label] - previous.number_norm[label]
                if baseline:
                    gate(abs(w - k * w0 / n0) <= LIMIT * hit.number_norm[label],
                         f"baseline impact represented weight push {t} {label}")
                markers[sp] -= k
                net[sp] -= w
                scale[sp] += w
                collections[label] = dict(macro_count=hit.counts[label], interval_macro_count=k,
                                          cumulative_number=float(hit.number_norm[label] * unit),
                                          interval_number=float(w * unit),
                                          cumulative_charge_C=float(hit.signed_norm[label] * charge_unit))
            for phase in ("before", "after"):
                if sp == "ion" and phase == "after":
                    markers[sp] -= g["removed"]
                gate(markers[sp] == g[sp+"_"+phase], f"marker balance push {t} {sp} {phase}")
                error = abs(g[sp+"_weight_"+phase] - net[sp]) / scale[sp]
                gate(error <= LIMIT, f"represented balance push {t} {sp} {phase}: {error}")
                peak[sp] = max(peak[sp], error)
        if sphere:
            totals, errors = {}, {}
            for phase in ("before", "after"):
                signed_total = g["ion_weight_"+phase] - g["electron_weight_"+phase] + hit.retained_norm
                error = abs(signed_total - signed_face_sum)
                gate(error <= LIMIT * sum(scale.values()), f"signed live and surface charge push {t} {phase}")
                totals[phase] = float(signed_total * charge_unit)
                errors[phase] = float(error * charge_unit)
            surface.append(dict(step=t, retained_charge_C=float(hit.retained_norm * charge_unit),
                                total_charge_C=totals["after"], boundary_charge_C=float(signed_face_sum * charge_unit),
                                charge_error_C=errors, species=collections))
    require(next(stream, None) is None, "extra flux records")
    result = dict(peak_weight_error=float(max(peak.values())),
                  species_weight_error={s: float(x) for s, x in peak.items()},
                  rim_crossings=dict(bypass), final_markers=markers)
    if sphere:
        result["surface_history"] = surface
    return result


def score(directory, *, sphere=False):
    directory = Path(directory)
    steps, solver, thermal, mode, scope = settings(directory/"run.in", sphere=sphere)
    exit_info = json.loads((directory/"exit.json").read_text())
    ranks = exit_info["mpi_processes"]
    require(exit_info["returncode"] == 0 and type(ranks) is int and ranks > 0, "incomplete MPI exit")
    data = []
    activity = False
    fields = ("push", "enabled", *WIND_COUNTS)
    for t, row in enumerate(table(directory/"population_wind_v1.tsv", fields + WIND_WEIGHTS), 1):
        m = {key: count(row[key], key) for key in fields}
        require(m["push"] == t and m["enabled"] == int(mode != "baseline"
                and (mode != "impulse" or not activity)), f"invalid transaction clock push {t}")
        activity |= bool(m["removed"])
        m.update({key: number(row[key]) for key in WIND_WEIGHTS})
        data.append(m)
    require(len(data) == steps, "incomplete global transaction sequence")
    with localcontext() as domain:
        domain.prec = 36
        return dict(status="PASS", path=str(directory), steps=steps, ranks=ranks,
                    solver=solver, thermal=thermal, mode=mode, scope=scope,
                    **owners(directory, data, ranks),
                    **layers(directory, data, scope == "downstream-lateral-coarse"),
                    **boundary(directory, data, sphere=sphere, baseline=mode == "baseline"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", nargs="+", type=Path)
    parser.add_argument("--sphere", action="store_true")
    args = parser.parse_args()
    results = []
    for path in args.directories:
        try:
            results.append(score(path, sphere=args.sphere))
        except ArithmeticError as exc:
            results.append(dict(status="FAIL", path=str(path), reason=str(exc)))
        except (OSError, ValueError, KeyError, IndexError, TypeError, csv.Error) as exc:
            results.append(dict(status="ERROR", path=str(path), reason=str(exc)))
    print(json.dumps(results, indent=2, sort_keys=True, allow_nan=False))
    raise SystemExit(max({"PASS": 0, "FAIL": 1, "ERROR": 2}[r["status"]] for r in results))
