#!/usr/bin/env python3
"""Prepare and audit a particle-number timing pilot at the fixed GOCE midpoint."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys


REPO = Path(__file__).resolve().parents[2]
RUN_ROOT = REPO / "test_output/srcOrbiter"
M3 = RUN_ROOT / "goce-gsi-m3-20261217"
D2 = RUN_ROOT / "goce-gsi-d2-20261217-DxeUAnz5/campaign"
MIDPOINT = "two-orbits-025"
RANKS = 6
SEED_BASE = 2014200000
PARTICLE_COUNTS = (500, 1000)
REPLICATES = 2


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def prepare(root):
    """Copy one verified inflow and the DRIA control, changing only the seeds."""
    m3 = read_json(M3 / "campaign.json")
    if m3["pilot_cases"][len(m3["pilot_cases"]) // 2] != MIDPOINT:
        raise ValueError("The archived pilot midpoint changed")
    (reference,) = [run for run in m3["runs"] if (run["wall"], run["replicate"]) == ("dria", 1)]
    source = M3 / reference["path"]
    source_conditions = source / MIDPOINT / "conditions.json"
    source_deck = source / "flight.in"
    audited = {
        source_conditions: reference["conditions_sha256"][MIDPOINT],
        source_deck: reference["deck_sha256"],
        source / "epochs.csv": reference["epochs_sha256"],
        source / "wall.json": reference["wall_sha256"],
        REPO / "input/goce-flight/goce.bdf": m3["mesh_sha256"],
        REPO / "input/species.input": m3["species_sha256"],
    }
    for path, digest in audited.items():
        if sha256(path) != digest:
            raise ValueError(f"Archive input digest mismatch for {path}")
    (source_epoch,) = [row for row in read_rows(source / "epochs.csv") if row["case"] == MIDPOINT]
    source_text = source_deck.read_text()
    header = source_text.split("  ! 2013-", 1)[0]
    (case_block,) = re.findall(
        rf"^  #begin case: {MIDPOINT}\n.*?^  #end case$", source_text, re.MULTILINE | re.DOTALL
    )

    # Reuse neither completed nor reserved ranks. The full original ledgers
    # contain all wall offsets, including presets absent from the pilot.
    reserved = set()
    for directory in (M3, D2, RUN_ROOT / "goce-gsi-m2-seeds-20261217"):
        for run in read_json(directory / "campaign.json")["runs"]:
            table = directory / run["path"] / "epochs.csv"
            for row in read_rows(table):
                seed = int(row["seed"])
                reserved.update(range(seed, seed + RANKS))
    # The earlier controlled inflow pilot reserves six separate seed intervals.
    (inflow,) = RUN_ROOT.glob("goce-drag-inflow-pilot-20261217-*/run/pilot.json")
    for row in read_json(inflow)["cases"]:
        reserved.update(range(row["seed"], row["seed"] + RANKS))

    root.mkdir(parents=True, exist_ok=True)
    jobs = []
    for particles in PARTICLE_COUNTS:
        for replicate in range(1, REPLICATES + 1):
            seed = SEED_BASE + RANKS * len(jobs)
            rank_seeds = set(range(seed, seed + RANKS))
            if rank_seeds & reserved or max(rank_seeds) > (1 << 31) - 1:
                raise ValueError(f"Rank-seed interval overlaps or wraps at {seed}")
            reserved.update(rank_seeds)
            job = root / f"N{particles}-rep{replicate}"
            (job / MIDPOINT).mkdir(parents=True)
            deck = job / "flight.in"
            updated, count = re.subn(
                rf"^(      seed = ){source_epoch['seed']}$", rf"\g<1>{seed}",
                case_block, flags=re.MULTILINE,
            )
            if count != 1:
                raise ValueError("Expected exactly one archived seed in the midpoint deck")
            deck.write_text(f"{header}  ! {source_epoch['utc']}\n{updated}\n#end application\n")
            conditions = job / MIDPOINT / "conditions.json"
            write_json(conditions, dict(read_json(source_conditions), cases={MIDPOINT: seed}))
            epoch_table = job / "epochs.csv"
            with epoch_table.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(source_epoch))
                writer.writeheader()
                writer.writerow(dict(source_epoch, seed=seed))
            jobs.append({
                "directory": job.name, "reference_particle_number": particles,
                "replicate": replicate, "run_seed": seed, "rank_seeds": sorted(rank_seeds),
                "deck_sha256": sha256(deck), "conditions_sha256": sha256(conditions),
                "epochs_sha256": sha256(epoch_table),
            })
    write_json(root / "pilot.json", {
        "case": MIDPOINT, "utc": source_epoch["utc"], "ranks": RANKS,
        "description": "Fixed-state timing and particle-weight check using two seeds per level",
        "sample_windows_iterations": [25, 50, 100, 200, 400, 800, 1000],
        "source_files_sha256": {str(path): digest for path, digest in audited.items()},
        "jobs": jobs, "wall": read_json(source / "wall.json"),
    })


def run(root, job, build):
    """Run the existing six-rank driver with its native-force audit enabled."""
    from run_goce_interval import run as run_archive_case
    pilot = read_json(root / "pilot.json")
    (plan,) = [row for row in pilot["jobs"] if row["directory"] == job]
    folder = root / job
    for relative, digest in (("flight.in", plan["deck_sha256"]),
                             (f"{MIDPOINT}/conditions.json", plan["conditions_sha256"]),
                             ("epochs.csv", plan["epochs_sha256"])):
        if sha256(folder / relative) != digest:
            raise ValueError(f"Changed pilot input {folder / relative}")
    if read_json(build)["reference_particle_number"] != plan["reference_particle_number"]:
        raise ValueError("Executable receipt has the wrong reference particle number")
    return run_archive_case(folder, 1, None, build, True, wall=pilot["wall"])


def record_refined_build(root, tree):
    """Verify the refined executable's generated inputs against the D3 build."""
    baseline = read_json(root / "build-N500.json")
    original = Path(baseline["executable"]).parent
    executable = tree / "amps"
    if not executable.is_file():
        raise ValueError("The refined executable has not been built")
    for relative, digest in baseline["source_sha256"].items():
        if sha256(tree / relative) != digest:
            raise ValueError(f"Source differs from the D3 build receipt for {relative}")
    weight_source = Path("pic/pic_weight_time.cpp")
    before = (original / "build" / weight_source).read_text()
    after = (tree / "build" / weight_source).read_text()
    old_setting = "double PIC::ParticleWeightTimeStep::maxReferenceInjectedParticleNumber=500;"
    new_setting = old_setting.replace("=500", "=1000")
    if before.count(old_setting) != 1 or before.replace(old_setting, new_setting) != after:
        raise ValueError("Generated particle weighting source has unexpected changes")
    configuration = original / "goce-flight.conf"
    refined_config = tree / "goce-flight.conf"
    if configuration.read_text().replace("ReferenceInjectionParticleNumber=500",
                                         "ReferenceInjectionParticleNumber=1000") != refined_config.read_text():
        raise ValueError("Refined application configuration has unexpected changes")
    # Compare all other generated source, including the model headers, to
    # protect the physical controls against unnoticed preprocessing changes.
    source_types = {".cpp", ".cc", ".h", ".hpp", ".f", ".f90", ".F90", ".dfn"}
    before_files = {p.relative_to(original / "build") for p in (original / "build").rglob("*")
                    if p.is_file() and p.suffix in source_types}
    after_files = {p.relative_to(tree / "build") for p in (tree / "build").rglob("*")
                   if p.is_file() and p.suffix in source_types}
    if before_files != after_files:
        raise ValueError("Generated source file lists differ between builds")
    changed = [str(path) for path in sorted(before_files - {weight_source})
               if sha256(original / "build" / path) != sha256(tree / "build" / path)]
    if changed:
        raise ValueError(f"Unexpected differences in generated source: {', '.join(changed)}")
    receipt = dict(
        baseline, reference_particle_number=1000, executable=str(executable),
        executable_sha256=sha256(executable), generated_weight_source_sha256=sha256(tree / "build" / weight_source),
        production_case_config_sha256=sha256(refined_config), build_log=str(root / "build-N1000.log"),
        build_command="make -j6 amps LINK_SWMF_SHARED_LIB=on",
        configure_command="ampsConfig.pl on copied D3 goce-flight configuration with reference particle number 1000",
    )
    write_json(root / "build-N1000.json", receipt)


def report(root):
    """Read audited run metrics and verify the particle-weight refinement."""
    pilot = read_json(root / "pilot.json")
    rows = []
    statuses = {}
    for job in pilot["jobs"]:
        case = root / job["directory"] / MIDPOINT / MIDPOINT
        metrics = case / "metrics.json"
        exit_status = case / "run.status"
        status = "queued"
        if (case / "amps.log").is_file():
            status = "started"
        if exit_status.is_file():
            status = "audit pending" if exit_status.read_text().strip() == "0" else "solver error"
        if (case / "force-check-error.txt").is_file():
            status = "audit error"
        statuses[job["directory"]] = status
        if not metrics.exists():
            continue
        result = read_json(metrics)
        if exit_status.read_text().strip() != "0" or result["seed"] != job["run_seed"]:
            raise ValueError(f"Audited result has inconsistent status or seed in {case}")
        weights = dict(re.findall(
            r"Global Particle Weight \(([^)]+)\) = ([0-9.eE+-]+)", (case / "amps.log").read_text()
        ))
        if set(weights) != set(pilot["wall"]["species_parameters"]):
            raise ValueError(f"Particle-weight log is incomplete in {case}")
        statuses[job["directory"]] = "audited"
        rows.append({
            "directory": job["directory"], "reference_particle_number": job["reference_particle_number"],
            "seed": result["seed"], "hits": result["impacts"],
            "deceleration_um_s2": -1e6 * result["signed_along_accel_m_s2"],
            "independent_hit_sigma_um_s2": 1e6 * result["along_poisson_sigma_m_s2"],
            "relative_hit_sigma_percent": 100 * result["along_poisson_sigma_m_s2"]
            / abs(result["signed_along_accel_m_s2"]),
            "species_particle_weights": {name: float(value) for name, value in weights.items()},
        })
    for name in pilot["wall"]["species_parameters"]:
        # The printed particle weights have seven significant digits. Scaling
        # all species by the reference number must recover a common flux.
        values = [row["species_particle_weights"][name] * row["reference_particle_number"] for row in rows]
        if values and not all(math.isclose(value, values[0], rel_tol=2e-6) for value in values):
            raise ValueError(f"Particle weight did not scale as configured for {name}")
    levels = {}
    for count in PARTICLE_COUNTS:
        level = [row for row in rows if row["reference_particle_number"] == count]
        if level:
            values = [row["deceleration_um_s2"] for row in level]
            levels[count] = {
                "completed": len(values),
                "mean_hits": statistics.mean(row["hits"] for row in level),
                "mean_deceleration_um_s2": statistics.mean(values),
                "seed_sd_um_s2": statistics.stdev(values) if len(values) > 1 else None,
            }
    result = {
        "completed": len(rows), "planned": len(pilot["jobs"]), "statuses": statuses,
        "runs": rows, "levels": levels,
    }
    temporary = root / "results.json.tmp"
    write_json(temporary, result)
    temporary.replace(root / "results.json")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    command = parser.add_subparsers(dest="command", required=True)
    for mode in ("prepare", "run", "report"):
        sub = command.add_parser(mode)
        sub.add_argument("root", type=Path)
        if mode == "run":
            sub.add_argument("job")
            sub.add_argument("build", type=Path)
    build_receipt = command.add_parser("record-refined-build")
    build_receipt.add_argument("root", type=Path)
    build_receipt.add_argument("tree", type=Path)
    options = parser.parse_args()
    if options.command == "prepare":
        prepare(options.root.resolve())
    elif options.command == "run":
        sys.path.insert(0, str(REPO / "studies/spacecraft_drag/flight"))
        raise SystemExit(run(options.root.resolve(), options.job, options.build.resolve()))
    elif options.command == "record-refined-build":
        record_refined_build(options.root.resolve(), options.tree.resolve())
    else:
        report(options.root.resolve())
