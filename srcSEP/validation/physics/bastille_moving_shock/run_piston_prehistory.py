"""Compare carried and reset AMPS radial piston plasma after the same optical join."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DESIGN = HERE / "piston_prehistory_v1.json"
EXTENSION = HERE / "candidate_piston_v1.json"
MODELS = ROOT / "src/models"
INCLUDES = (MODELS / "sep_corona_swcme/include", MODELS / "sep_corona_swcme/shock_front",
            MODELS / "sep_coronal_cme/include", MODELS / "sep_common", ROOT / "srcSEP/util")
SOURCES = (
    HERE / "piston_prehistory.cpp",
    MODELS / "sep_corona_swcme/src/piston_solver.cpp",
    MODELS / "sep_coronal_cme/src/ellipsoid_geometry.cpp",
)
# SI constants match the model; the archived composition lists ion counts
# relative to protons, not relative to electrons.
MP_KG = 1.67262192369e-27
M_ALPHA_KG = 6.6446573357e-27
KB_J_K = 1.380649e-23


class VerificationFailure(RuntimeError):
    """A fully executed numerical criterion failed."""


def require(condition, message):
    if not condition:
        raise VerificationFailure(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pin(path, expected):
    if sha(path) != expected:
        raise ValueError(f"changed input: {path}")


def load_design(verify):
    design = json.loads(DESIGN.read_text())
    pin(EXTENSION, design["extension_design_sha256"])
    extension = json.loads(EXTENSION.read_text())
    archive = design["archived_optical_prefix"]
    if not verify:
        path = ROOT / archive["path"]
        pin(path, archive["sha256"])
        fits = json.loads(path.read_text())
        row, = (case for case in fits["fits"] if case["case"] == archive["case"])
        if (fits["source_elapsed_s"] != archive["source_elapsed_s"] or
                row["apex_rsun"] != archive["apex_rsun"]):
            raise ValueError("stored prefix knots differ from the optical source")
        for name, digest in extension["source_sha256"].items():
            pin(ROOT / extension["source_paths"][name], digest)
    return design, extension


def contact_knots(archive, extension, path, late_speed_scale=1.0):
    # The fit supplies three earlier apex positions. Their use as contacts
    # is a hypothesis. Require the later history to share its final knot
    # exactly so there is no velocity/position jump from replacing surfaces.
    if (archive["source_elapsed_s"][-1] != extension["time_s"][0] or
            archive["apex_rsun"][-1] != path[0]):
        raise ValueError("contact does not join the archived prefix")
    knots = archive["source_elapsed_s"] + extension["time_s"][1:]
    radius = [r * extension["solar_radius_m"] for r in archive["apex_rsun"] + path[1:]]
    slopes = [(b - a) / (t1 - t0) for a, b, t0, t1 in
              zip(radius, radius[1:], knots, knots[1:])]
    wind = extension["ambient"]["outward_speed_m_s"]
    # A matching material wind speed at the earliest epoch is a controlled
    # ramp from ambient. Harmonic means prescribe the shared derivatives
    # at interior knots, including the join. These are conditional speeds.
    rates = [wind] + [2 * a * b / (a + b) for a, b in
                      zip(slopes, slopes[1:])] + [slopes[-1]]
    if not math.isfinite(late_speed_scale) or late_speed_scale <= 0:
        raise ValueError("the post-join knot speed multiplier must be finite and positive")
    # Change only the derivative at the first optical knot after the
    # join (m/s, on the radial ray). This changes the acceleration between
    # measured positions while preserving the exact prefix and join speed.
    rates[3] *= late_speed_scale
    for i, slope in enumerate(slopes):
        if slope <= 0:
            raise ValueError("nonmonotone contact positions")
        # Exact minimum of the quadratic derivative of each cubic segment.
        # A positive knot speed alone does not prevent interior reversal.
        left, right = rates[i:i+2]
        a = 3 * (left + right - 2 * slope)
        b = 6 * slope - 4 * left - 2 * right
        extremum = -b / (2 * a) if a else -1
        interior = left + extremum * (b + extremum * a) if 0 < extremum < 1 else left
        if min(left, right, interior) <= 0:
            raise ValueError("contact reverses between fitted knots")
    return list(zip(knots, radius, rates))


def energy_residual(row):
    # These are the signed production radial-solver ledger operands.
    # The denominator bounds cancellation without substituting any missing
    # source. The prescribed parallel field has no transverse source work.
    terms = ("initial_energy_j", "current_energy_j", "piston_work_j", "outer_work_j",
             "body_work_j", "volume_heating_j", "radial_magnetic_boundary_work_j")
    scale = sum(abs(float(row[key])) for key in terms)
    return abs(float(row["energy_residual_j"])) / scale


def analyze(history, profiles, knots, cells, rho, field, numerical):
    with history.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    with profiles.open(newline="") as stream:
        states = list(csv.DictReader(stream))
    start, join, end = (knots[i][0] for i in (0, 2, -1))
    carried = {float(r["epoch_s"]): r for r in rows if r["arm"] == "carried"}
    reset = {float(r["epoch_s"]): r for r in rows if r["arm"] == "reset"}
    require(len(carried) + len(reset) == len(rows) and
            set(reset) == {t for t in carried if t >= join} and
            min(carried) == start and min(reset) == join and max(reset) == end,
            "history missing matched support through the final epoch")
    require(len(states) == 8 * cells and
            all(float(q["right_m"]) > float(q["left_m"]) and
                min(float(q[k]) for k in ("rho_kg_m3", "pressure_pa", "radial_b_t")) > 0
                for q in states),
            "material profiles lack positive cell states at the retained epochs")
    left, right = carried[join], reset[join]
    for t, row in reset.items():
        for key in ("contact_m", "outer_m", "common_cut_m"):
            require(math.isclose(float(row[key]), float(carried[t][key]),
                                 rel_tol=numerical["boundary_roundoff_relative"]),
                    "physical coordinates disagree across the comparison")
    # The modified arm starts with ambient density. In a radial r^-2
    # ambient the mass per flux inside the comparison cut is linear in
    # radial length. The only cut error comes from the fractional last cell
    # using the shell mean instead of the exact ambient density. Bound it
    # by the full cell's density range times its cut volume, over flux.
    reset_at_join = [q for q in states if q["arm"] == "reset" and float(q["epoch_s"]) == join]
    cut, contact = (float(right[k]) for k in ("common_cut_m", "contact_m"))
    expected = rho / field * (cut - contact)
    lo, hi = next((float(q["left_m"]), float(q["right_m"])) for q in reset_at_join
                  if float(q["left_m"]) <= cut <= float(q["right_m"]))
    bound = rho / field * ((cut - lo) * (cut * cut + cut * lo + lo * lo) / 3) * (
        1 / lo**2 - 1 / hi**2)
    require(abs(float(right["mass_kg_per_wb"]) - expected) <= bound + 1e-12 * abs(expected),
            "reset initial column disagrees with the analytic ambient cut")
    require(float(right["piston_work_j"]) == 0 and float(left["piston_work_j"]) > 0 and
            float(left["mass_kg_per_wb"]) > float(right["mass_kg_per_wb"]) + bound,
            "the carried branch lost detectable prefix inventory at the join")
    maximum = max(map(energy_residual, rows))
    tolerance = numerical["maximum_energy_residual_over_absolute_ledger"]
    require(maximum <= tolerance, f"radial work closure residual {maximum:g} exceeds {tolerance:g}")
    return {
        "maximum_energy_relative_residual": maximum,
        "join": {arm: table[join] for arm, table in (("carried", carried), ("reset", reset))},
        "final": {arm: table[end] for arm, table in (("carried", carried), ("reset", reset))},
        "reset_join_ambient_mass_per_wb": expected,
        "reset_join_ambient_partial_cell_error_bound": bound,
    }


def verify_diagnostics(history, cells, zones, count):
    """Check the complete cell and compression inventory against the timeline."""
    with history.open(newline="") as stream:
        timeline = {(r["arm"], r["epoch_s"]): r for r in csv.DictReader(stream)}
    by_epoch = {}
    with zones.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["arm"], row["epoch_s"]
            by_epoch.setdefault(key, []).append(row)
    require(set(by_epoch) <= set(timeline), "compression export contains a foreign epoch")
    for key, row in timeline.items():
        groups = by_epoch.get(key, [])
        require(len(groups) == int(row["zone_count"]),
                "compression export omitted a region")
        require(not groups or groups[-1]["radius_m"] == row["detected_shock_m"],
                "outer compression export disagrees with timeline")
        preceding = -2
        for index, group in enumerate(groups):
            first, last = int(group["first_cell"]), int(group["last_cell"])
            require(preceding + 1 < first <= last < count and int(group["zone"]) == index,
                    "compression zones overlap or are not radially ordered")
            preceding = last

    # Independently reconstruct all active cell runs from the serialized
    # primitive states at each time, even at epochs with no compression.
    # This verifies exact coverage without admitting any region as a shock.
    import itertools
    seen = set()
    with cells.open(newline="") as stream:
        for key, records in itertools.groupby(csv.DictReader(stream),
                                               lambda r: (r["arm"], r["epoch_s"])):
            rows = list(records)
            require(key not in seen and key in timeline and len(rows) == count,
                    "cell export missing a complete unique material snapshot")
            seen.add(key)
            require(all(int(r["cell"]) == i for i, r in enumerate(rows)) and
                    all(a["right_m"] == b["left_m"] for a, b in zip(rows, rows[1:])),
                    "cell export has nonconforming bounds or indices")
            active = [i for i, r in enumerate(rows)
                      if float(r["artificial_pressure_pa"]) / float(r["total_pressure_pa"]) > 0.02]
            expected = [i for g in by_epoch.get(key, [])
                        for i in range(int(g["first_cell"]), int(g["last_cell"]) + 1)]
            require(active == expected, "compression zones do not match active cells")
    require(seen == set(timeline), "cell export missed timeline cuts")
    return {"epochs": len(seen), "zones": sum(map(len, by_epoch.values()))}


def run(output, verify, cell_overrides=None, late_speed_scale=1.0, diagnostics=False):
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    receipt = {"schema": "bastille-piston-prehistory-receipt-v1", "status": "ERROR",
               "event_admission": "SKIP", "commands": [], "cases": [], "sha256": {}}

    def invoke(argv, name, timeout=120):
        started = time.monotonic()
        args = list(map(str, argv))
        with (output / name).open("w") as log:
            process = subprocess.run(args, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                                     check=False, timeout=timeout)
        receipt["commands"].append({"argv": args, "wall_s": time.monotonic() - started,
                                    "returncode": process.returncode, "log": str(name)})
        process.check_returncode()

    def add_hash(path):
        receipt["sha256"][str(path.relative_to(ROOT))] = sha(path)

    try:
        design, extension = load_design(verify)
        receipt["scope"] = design["scope"]
        receipt["admission_reason"] = design["admission"]
        receipt["configuration"] = design
        receipt["source_revision"] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        add_hash(DESIGN)
        add_hash(EXTENSION)
        add_hash(Path(__file__).resolve())
        if not verify:
            add_hash(ROOT / design["archived_optical_prefix"]["path"])
            for rel in extension["source_paths"].values():
                add_hash(ROOT / rel)
        flags = [os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-Wall", "-Wextra",
                 "-Wpedantic", "-Werror", *("-I" + str(p) for p in INCLUDES)]
        invoke([flags[0], "--version"], "compiler.log")
        for i, source in enumerate(SOURCES):
            dep = output / f"source-{i}.d"
            invoke([*flags, "-MM", "-MF", dep, source], f"source-{i}.log")
            for filename in dep.read_text().replace("\\\n", " ").split(":", 1)[1].split():
                add_hash((ROOT / filename).resolve())
        exe = output / "piston-prehistory"
        invoke([*flags, *SOURCES, "-o", exe], "compile.log")
        receipt["executable_sha256"] = sha(exe)

        a, n = extension["ambient"], extension["numerics"]
        # Charge neutrality fixes n_p = n_e/(1+2a_alpha). Both arms use
        # the same composition, pressure closure and density normalization.
        electrons = a["electron_density_ref_m3"]
        ratio = a["alpha_to_proton_number_ratio"]
        np = electrons / (1 + 2 * ratio)
        rho = np * (MP_KG + ratio * M_ALPHA_KG)
        pressure = KB_J_K * (electrons * a["electron_temperature_k"] +
                             np * (a["proton_temperature_k"] + ratio * a["alpha_temperature_k"]))
        numerical = design["numerics"]
        cells = cell_overrides or numerical["verification_cells" if verify else "campaign_cells"]
        receipt["requested_runs"] = {"cells": cells, "late_speed_scale": late_speed_scale,
                                     "full_cell_and_zone_diagnostics": diagnostics}
        for label, path in extension["hypotheses"].items():
            knots = contact_knots(design["archived_optical_prefix"], extension, path,
                                  late_speed_scale)
            for count in cells:
                case = output / f"{label}-n{count}"
                case.mkdir()
                inputs = case / "inputs.txt"
                rows = (
                    (count, n["cadence_s"], n["outer_radius_rsun"] * extension["solar_radius_m"],
                     n["solid_angle_sr"], n["cfl"]),
                    (a["reference_radius_m"], rho, pressure, a["radial_field_ref_t"],
                     a["outward_speed_m_s"], a["gamma"]),
                    *knots,
                )
                inputs.write_text("".join(" ".join(format(x, ".17g") for x in row) + "\n"
                                          for row in rows))
                history = case / "timeline.csv"
                profiles = case / "profiles.csv"
                # The optional full profiles leave original timeline and
                # knot-profile formats intact. Use temporary paths for the
                # new diagnostic pair until both files pass cross-checks.
                final_diagnostics = [case / name for name in ("cells.csv", "zones.csv")]
                diagnostic_temp = [p.with_suffix(".csv.tmp") for p in final_diagnostics]
                artifacts = [inputs, history, profiles]
                invoke([exe, inputs, history, profiles, *(diagnostic_temp if diagnostics else [])],
                       case.relative_to(output) / "run.log", timeout=900)
                summary = analyze(history, profiles, knots, count, rho, a["radial_field_ref_t"],
                                  numerical)
                if diagnostics:
                    summary["diagnostics"] = verify_diagnostics(history, *diagnostic_temp, count)
                    for temp, dest in zip(diagnostic_temp, final_diagnostics):
                        temp.replace(dest)
                    artifacts.extend(final_diagnostics)
                receipt["cases"].append({"label": case.name, "cells": count, "metrics": summary,
                                         "sha256": {f.name: sha(f) for f in artifacts}})
        for path, digest in receipt["sha256"].items():
            pin(ROOT / path, digest)
        receipt["status"] = "PASS"
        print(f"[BDAY-PREHISTORY01] PASS matched_arm_pairs={len(receipt['cases'])} event=SKIP")
    except VerificationFailure:
        receipt["status"] = "FAIL"
        print("[BDAY-PREHISTORY01] FAIL")
        raise
    finally:
        temp = output / ".receipt.json.tmp"
        temp.write_text(json.dumps(receipt, indent=2) + "\n")
        temp.replace(output / "receipt.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--cells", type=int, nargs="+", choices=(320, 640, 1280, 2560),
                        help="replace the declared cell-count list")
    parser.add_argument("--late-speed-scale", type=float, default=1.,
                        help="scale the contact speed at the first post-join knot only")
    parser.add_argument("--diagnostics", action="store_true",
                        help="export all material cells and compression regions at every output cut")
    args = parser.parse_args()
    if args.cells and len(set(args.cells)) != len(args.cells):
        parser.error("--cells contains a duplicate resolution")
    run(args.output, args.verify, args.cells, args.late_speed_scale, args.diagnostics)
