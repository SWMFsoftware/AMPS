#!/usr/bin/env python3
"""Prepare, run and report the two-reference GOCE DRIA inflow study."""

import argparse
import csv
import fcntl
import math
from pathlib import Path
import re
import sys
import tempfile

from goce_drag_inflow_pilot import ROOT, RANKS, digest, read_json, write_json


STUDY = ROOT / "studies/spacecraft_drag/flight"
SCHEMA = "amps-goce-controlled-inflow/1"
FIRST_SEED = 2014300000
FACTORS = ("direction", "speed", "temperature")
VARIANTS = (*FACTORS, "joint")


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-13)


def inflow(conditions):
    """Use mesh-frame velocity and neutral temperature from archived inputs."""
    velocity = conditions["flow_grf_m_s"]
    speed = math.hypot(*velocity)
    temperature = conditions["msis_result"]["Tn"]
    if not all(math.isfinite(v) and v > 0 for v in (speed, temperature)):
        raise ValueError("Archived inflow must be finite, with nonzero speed and positive temperature")
    return {"direction": tuple(v / speed for v in velocity),
            "speed": speed, "temperature": temperature}


def angle(a, b):
    """Angle between unit vectors, stable for almost-parallel ram directions."""
    difference = math.hypot(*(x-y for x, y in zip(a, b)))
    total = math.hypot(*(x+y for x, y in zip(a, b)))
    return 2 * math.atan2(difference, total)


def select_references(inputs, pilot_cases):
    """Freeze a reproducible input-only selection before examining forces."""
    names = list(inputs)
    if len(names) != 50 or len(pilot_cases) != 5:
        raise ValueError("Expected the 50-epoch flight grid and its five established pilot states")
    references = pilot_cases[1], pilot_cases[3]
    if references[0] not in names[:25] or references[1] not in names[25:]:
        raise ValueError("The quarter-arc reference states must lie in separate chronological halves")

    choices = {}
    for reference, half in zip(references, (names[:25], names[25:])):
        anchor = inputs[reference]
        choices[reference] = {
            # Python max retains the first epoch for an exact tie.
            "direction": max(half, key=lambda name: angle(inputs[name]["direction"], anchor["direction"])),
            **{factor: max(half, key=lambda name: abs(inputs[name][factor] - anchor[factor]))
               for factor in ("speed", "temperature")},
        }
        if reference in choices[reference].values():
            raise ValueError(f"The archived half-arc has no contrast for some input at {reference}")
    return choices


def reserved_rank_seeds(ledgers):
    """Read small provenance ledgers only. The independent F2 blocks are six-rank intervals."""
    reserved = set()
    for ledger in ledgers:
        data = read_json(ledger)
        if "runs" in data:
            # M2, M3 and D2 campaign manifests describe where each seed table lives.
            for run in data["runs"]:
                table = ledger.parent / run["path"] / "epochs.csv"
                with table.open(newline="") as stream:
                    for row in csv.DictReader(stream):
                        seed = int(row["seed"])
                        reserved.update(range(seed, seed + RANKS))
        elif "jobs" in data:
            for job in data["jobs"]:
                reserved.update(job["rank_seeds"])
        elif isinstance(data.get("cases"), list):
            for row in data["cases"]:
                seed = row["seed"]
                reserved.update(range(seed, seed + RANKS))
        elif "seeds" in data:
            for seed in data["seeds"].values():
                reserved.update(range(seed, seed + data["ranks"]))
        else:
            raise ValueError(f"Unknown seed ledger {ledger}")
    return reserved


def render_case(name, baseline, velocity, temperature, seed):
    """Change only the selected upstream fields and seed in the source case."""
    output, counts = baseline, []
    for field, value in (("velocity_m_s", ", ".join(map(repr, velocity))),
                         ("temperature_k", repr(temperature)), ("seed", str(seed))):
        output, count = re.subn(rf"(?m)^(      {field} = ).+$",
                                lambda m: m[1] + value, output)
        counts.append(count)
    if counts != [1, 1, 1]:
        raise ValueError(f"Cannot find unique velocity, temperature and seed controls for {name}")
    return re.sub(r"^  #begin case: \S+", f"  #begin case: {name}", output)


def prepare(m3, output, ledgers, first_seed):
    """Hash the native archive and write one deck with eight independent runs."""
    sys.path.insert(0, str(STUDY))
    from goce_snapshot_compare import evaluate

    campaign = read_json(m3 / "campaign.json")
    (entry,) = [r for r in campaign["runs"] if r["wall"] == "dria" and r["replicate"] == 1]
    reference = m3 / entry["path"]
    source_deck = reference / "flight.in"
    build = m3 / "build.json"
    baseline_manifest = read_json(reference / "run-manifest.json")
    audited_sources = {
        source_deck: entry["deck_sha256"],
        reference / "wall.json": entry["wall_sha256"],
        reference / "epochs.csv": entry["epochs_sha256"],
        build: baseline_manifest["build_receipt_sha256"],
        ROOT / "input/goce-flight/goce.bdf": campaign["mesh_sha256"],
        ROOT / "input/species.input": campaign["species_sha256"],
    }
    for path, expected in audited_sources.items():
        if digest(path) != expected:
            raise ValueError(f"Source receipt mismatch for {path}")
    if (baseline_manifest["ranks_per_case"], baseline_manifest["threads_per_rank"]) != (RANKS, 1):
        raise ValueError("The archived runs must use six ranks and one thread each")
    # Hash both the launch receipt and the actual executable so that archived
    # baselines and interventions are compared on exactly the same solver.
    build_detail = read_json(build)
    if (build_detail["executable_sha256"] != baseline_manifest["executable_sha256"]
            or digest(Path(build_detail["executable"])) != build_detail["executable_sha256"]):
        raise ValueError("The archived solver no longer matches the original receipts")

    with (reference / "epochs.csv").open(newline="") as stream:
        epochs = list(csv.DictReader(stream))
    names = [row["case"] for row in epochs]
    if names != [f"two-orbits-{n:03d}" for n in range(1, 51)]:
        raise ValueError("Unexpected flight grid or epoch order")
    info = {}
    for name in names:
        path = reference / name / "conditions.json"
        if digest(path) != entry["conditions_sha256"][name]:
            raise ValueError(f"Changed archival inflow {path}")
        audited_sources[path] = entry["conditions_sha256"][name]
        info[name] = read_json(path)
    inputs = {name: inflow(data) for name, data in info.items()}
    choices = select_references(inputs, campaign["pilot_cases"])
    reserved = reserved_rank_seeds([m3 / "campaign.json", *ledgers])
    last_seed = first_seed + RANKS * len(choices) * len(VARIANTS) - 1
    if first_seed < 1 or last_seed > 2**31 - 1:
        raise ValueError("The planned rank seeds fall outside the AMPS integer range")
    if reserved.intersection(range(first_seed, last_seed + 1)):
        raise ValueError("The planned rank seeds overlap a reserved campaign interval")
    wall = read_json(reference / "wall.json")
    text = source_deck.read_text()
    common, _ = text.split("  ! 2013-", 1)
    pattern = r"^  #begin case: (\S+)\n.*?^  #end case$"
    case_blocks = {match[1]: match[0] for match in re.finditer(pattern, text, re.M | re.S)}
    if set(case_blocks) != set(names):
        raise ValueError("Source deck does not match the archived epoch grid")

    jobs, decks, baselines = [], [], {}
    output.mkdir()
    for anchor, targets in choices.items():
        source = reference / anchor / anchor
        force_path = source / "PT/plots/force.json"
        # Apply the current audit to the baseline as well as the new runs.
        # The archived conditions file uses short gas names. The audit
        # compares against the executable's full NRLMSIS species names.
        density = {f"{gas}_NRLMSIS": value
                   for gas, value in info[anchor]["species_number_density_m3"].items()}
        evaluate(source.parent, dict(info[anchor], species_number_density_m3=density),
                 mpi_ranks=RANKS, wall=wall, deck_path=source_deck,
                 deck_sha256=entry["deck_sha256"], mesh_sha256=campaign["mesh_sha256"],
                 require_components=True)
        baselines[anchor] = {
            "time_utc": info[anchor]["utc"],
            "archive_case": str(source),
            "force_sha256": digest(force_path),
        }
        for variant in VARIANTS:
            name = f"ref-{anchor[-3:]}-{variant}"
            seed = first_seed + RANKS * len(jobs)
            seed_block = list(range(seed, seed + RANKS))
            sources = {factor: targets[factor] if variant in (factor, "joint") else anchor
                       for factor in FACTORS}
            speed = inputs[sources["speed"]]["speed"]
            direction = inputs[sources["direction"]]["direction"]
            velocity = [speed * u for u in direction]
            temperature = inputs[sources["temperature"]]["temperature"]

            # Hold density, composition, wall, geometry, integration time
            # step and projection onto the reference inertial direction
            # fixed. Do not copy observational channels into synthetic runs.
            keys = ("simulated_density_kg_m3", "species_number_density_m3", "along_grf",
                    "mass_kg", "wall_K", "alpha", "mesh_sha256")
            data = {key: info[anchor][key] for key in keys}
            data.update(flow_grf_m_s=velocity, msis_result={"Tn": temperature}, cases={name: seed},
                        atmosphere="Controlled DRIA inflow substitution")
            folder = output / name
            folder.mkdir()
            conditions = folder / "conditions.json"
            write_json(conditions, data)
            decks.append(render_case(name, case_blocks[anchor], velocity, temperature, seed))
            jobs.append({"case": name, "anchor": anchor, "variant": variant, "sources": sources,
                         "run_seed": seed, "rank_seeds": seed_block,
                         "conditions_sha256": digest(conditions),
                         "flow_angle_difference_deg": math.degrees(angle(inputs[anchor]["direction"], direction)),
                         "speed_difference_m_s": speed - inputs[anchor]["speed"],
                         "temperature_difference_K": temperature - inputs[anchor]["temperature"]})
    (output / "flight.in").write_text(
        "! Controlled DRIA direction, speed and temperature sensitivities.\n"
        + common[common.index("#begin application"):].rstrip() + "\n\n"
        + "\n\n".join(decks) + "\n#end application\n")
    with (output / "epochs.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case",))
        # Start one perturbation at each reference before moving to the next
        # factor, so an interrupted campaign still covers both half-arcs.
        dispatch_order = sorted(jobs, key=lambda job: VARIANTS.index(job["variant"]))
        writer.writerows((job["case"],) for job in dispatch_order)
    write_json(output / "design.json", {
        "schema": SCHEMA, "build": str(build), "wall": wall, "ranks": RANKS,
        "baselines": baselines, "choices": choices, "jobs": jobs,
        "seed_ledger_sha256": {str(path): digest(path) for path in ledgers},
        "source_sha256": {str(path): sha for path, sha in audited_sources.items()},
        "deck_sha256": digest(output / "flight.in"), "epochs_sha256": digest(output / "epochs.csv"),
    })


def load_design(output):
    design = read_json(output / "design.json")
    if design["schema"] != SCHEMA:
        raise ValueError("Unknown campaign format")
    files = {output / "flight.in": design["deck_sha256"],
             output / "epochs.csv": design["epochs_sha256"]}
    files.update({output / job["case"] / "conditions.json": job["conditions_sha256"]
                  for job in design["jobs"]})
    files.update({Path(path): sha for path, sha in design["source_sha256"].items()})
    for path, expected in files.items():
        if digest(path) != expected:
            raise ValueError(f"Changed campaign input {path}")
    return design


def run(output, jobs):
    """Reuse the existing MPI launcher and its complete native force audit."""
    sys.path.insert(0, str(STUDY))
    from run_goce_interval import run as run_archive_case

    with (output / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        design = load_design(output)
        return run_archive_case(output, jobs, None, Path(design["build"]), True, wall=design["wall"])


def observable(force, conditions):
    """Flow-aligned effective area and deceleration along the fixed flight axis."""
    flow = force["inflow"]
    q = 0.5 * flow["mass_density_kg_m-3"] * flow["speed_m_s"]**2
    total = force["total"]
    along = conditions["along_grf"]
    mass = conditions["mass_kg"]
    variance = math.fsum(along[i] * total["force_covariance_N2"][i][j] * along[j]
                         for i in range(3) for j in range(3))
    if total["hits"] <= 0 or variance < 0:
        raise ValueError("Expected positive final impact count and nonnegative projected variance")
    return {"drag_area_m2": total["drag_N"] / q,
            "drag_area_sigma_m2": total["sigma_drag_N"] / q,
            "deceleration_um_s2": -1e6 * math.fsum(a*f for a, f in zip(along, total["force_N"])) / mass,
            "deceleration_sigma_um_s2": 1e6 * math.sqrt(variance) / mass,
            "hits": total["hits"]}


def write_comparison(output, contrasts, baselines):
    """Write the paired numerical results and produce a plot after all eight audits."""
    columns = ("anchor", "variant", "direction_source", "speed_source", "temperature_source",
               "hits", "flow_angle_difference_deg", "speed_difference_m_s", "temperature_difference_K",
               "drag_area_m2", "drag_area_change_m2", "drag_area_change_sigma_m2", "deceleration_um_s2",
               "signed_along_acceleration_change_um_s2", "deceleration_change_sigma_um_s2")
    with (output / "comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in contrasts:
            sources = {f"{factor}_source": epoch for factor, epoch in row["sources"].items()}
            writer.writerow({**row, **sources,
                             "signed_along_acceleration_change_um_s2": -row["deceleration_change_um_s2"]})
    if len(contrasts) != len(baselines) * len(VARIANTS):
        return

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    index = {(row["anchor"], row["variant"]): row for row in contrasts}
    figure, axes = plt.subplots(figsize=(6.6, 3.5), constrained_layout=True)
    axes.axhline(0, color="#68727a", linewidth=0.9, zorder=0)
    axes.grid(axis="y", alpha=0.2)
    for anchor, offset, color, marker in zip(baselines, (-0.12, 0.12),
                                             ("#244f78", "#b05e38"), ("o", "D")):
        points = [index[anchor, variant] for variant in VARIANTS]
        axes.errorbar([i + offset for i in range(len(VARIANTS))],
                      [row["drag_area_change_m2"] for row in points],
                      yerr=[row["drag_area_change_sigma_m2"] for row in points],
                      label=f"Reference {anchor[-3:]}", fmt=marker, color=color,
                      markersize=4.6, elinewidth=1.15, capsize=3.2)
    axes.set_xticks(range(len(VARIANTS)))
    axes.set_xticklabels(("Relative-flow\ndirection", "Relative\nspeed",
                          "Neutral gas\ntemperature", "All three"))
    axes.set_ylabel("Effective drag-area change (m²)")
    axes.set_title("GOCE DRIA controlled inflow sensitivity", loc="left", weight="bold")
    legend = axes.legend(frameon=False, ncol=2, fontsize=9, loc="upper left")
    legend.set_title("Bars show ±1 standard deviation under independent impacts", prop={"size": 8})
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)
    for extension in ("pdf", "png"):
        figure.savefig(output / f"controlled-inflow-contrast.{extension}", dpi=300)
    plt.close(figure)


def report(output):
    """Report audited contrasts with uncertainty from the shared reference."""
    design = load_design(output)
    results, statuses = {}, {}
    for anchor, item in design["baselines"].items():
        folder = Path(item["archive_case"])
        path = folder / "PT/plots/force.json"
        if digest(path) != item["force_sha256"] or (folder / "run.status").read_text().strip() != "0":
            raise ValueError(f"Changed or incomplete archived baseline {anchor}")
        results[anchor, "baseline"] = observable(read_json(path), read_json(folder.parent / "conditions.json"))
    contrasts = []
    for job in design["jobs"]:
        name, anchor, variant = (job[key] for key in ("case", "anchor", "variant"))
        folder = output / name / name
        metrics_path = folder / "metrics.json"
        status_path = folder / "run.status"
        if not metrics_path.is_file():
            if (folder / "force-check-error.txt").exists():
                status = "audit error"
            elif status_path.is_file():
                status = "audit pending" if status_path.read_text().strip() == "0" else "solver error"
            else:
                status = "started" if (folder / "amps.log").exists() else "queued"
            statuses[name] = status
            continue
        metrics = read_json(metrics_path)
        force = read_json(folder / "PT/plots/force.json")
        values = observable(force, read_json(folder.parent / "conditions.json"))
        if (status_path.read_text().strip() != "0" or metrics["case"] != name
                or metrics["seed"] != job["run_seed"] or metrics["samples"] != 1000
                or force["random_seed"]["run_seed"] != job["run_seed"]
                or force["sample_length_iterations"] != 1000 or force["mpi_processes"] != RANKS
                or not close(values["drag_area_m2"], metrics["drag_area_m2"])
                or not close(values["deceleration_um_s2"], -1e6 * metrics["signed_along_accel_m_s2"])):
            raise ValueError(f"Native result disagrees with audited metrics at {name}")
        statuses[name] = "audited"
        results[anchor, variant] = values
        base = results[anchor, "baseline"]
        contrasts.append({**job, **values,
                          "drag_area_change_m2": values["drag_area_m2"] - base["drag_area_m2"],
                          "drag_area_change_sigma_m2": math.hypot(values["drag_area_sigma_m2"],
                                                                 base["drag_area_sigma_m2"]),
                          "deceleration_change_um_s2": values["deceleration_um_s2"] - base["deceleration_um_s2"],
                          "deceleration_change_sigma_um_s2": math.hypot(values["deceleration_sigma_um_s2"],
                                                                      base["deceleration_sigma_um_s2"])})

    interactions = {}
    for anchor in design["baselines"]:
        if all((anchor, variant) in results for variant in VARIANTS):
            # (joint - base) - sum(single - base) equals joint - sum(single)
            # plus two times base. The common reference variance has weight 4.
            single = [results[anchor, factor] for factor in FACTORS]
            joint, base = (results[anchor, variant] for variant in ("joint", "baseline"))
            interactions[anchor] = {
                "drag_area_interaction_m2": joint["drag_area_m2"] - math.fsum(v["drag_area_m2"] for v in single)
                + 2 * base["drag_area_m2"],
                "drag_area_interaction_sigma_m2": math.hypot(joint["drag_area_sigma_m2"],
                    *(v["drag_area_sigma_m2"] for v in single), 2 * base["drag_area_sigma_m2"]),
            }
    summary = {"schema": SCHEMA, "completed": len(contrasts), "planned": len(statuses),
               "uncertainty": "Conditional one-standard-deviation estimates using independent impacts and seeds",
               "statuses": statuses, "baselines": {a: results[a, "baseline"] for a in design["baselines"]},
               "contrasts": contrasts, "joint_minus_sum_of_single_effects": interactions}
    # Build each report in a private directory. Publish results.json last so
    # a complete summary is visible only after its comparison artifacts.
    with tempfile.TemporaryDirectory(prefix=".f2-report-", dir=output) as directory:
        temporary = Path(directory)
        write_json(temporary / "results.json", summary)
        write_comparison(temporary, contrasts, design["baselines"])
        for artifact in temporary.iterdir():
            if artifact.name != "results.json":
                artifact.replace(output / artifact.name)
        (temporary / "results.json").replace(output / "results.json")
    print(f"Audited {len(contrasts)}/{len(statuses)} controlled inflows", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    setup = commands.add_parser("prepare")
    setup.add_argument("m3", type=Path)
    setup.add_argument("output", type=Path)
    setup.add_argument("--seed-ledger", type=Path, action="append", default=[])
    setup.add_argument("--first-seed", type=int, default=FIRST_SEED)
    launch = commands.add_parser("run")
    launch.add_argument("output", type=Path)
    launch.add_argument("--jobs", type=int, default=2)
    summarize = commands.add_parser("report")
    summarize.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.m3.resolve(), args.output.resolve(),
                [path.resolve() for path in args.seed_ledger], args.first_seed)
    elif args.command == "run":
        raise SystemExit(run(args.output.resolve(), args.jobs))
    else:
        report(args.output.resolve())
