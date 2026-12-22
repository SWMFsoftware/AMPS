#!/usr/bin/env python3
"""Rebuild and exercise the epoch-025 GOCE discretization controls separately."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import shlex
import subprocess

import numpy as np
from scipy.stats import norm

from goce_convergence_compile import (COMPILED_COUNT, D3_SETTINGS, GENERATED_DATE, GLOBAL_CONFIG,
                                     MT_MACRO, RNG_HEADER, WEIGHT_SOURCE, apply_flux_overlay, build_settings,
                                     change_count, copy_source_tree, disable_generated_normal_flux, generated_sources,
                                     verify_generated_overlay)
from goce_expanded_convergence import (CASES, ITERATIONS, PILOT, RANKS, WINDOWS,
                                        check_hash, mt_reserved_seeds, required_injection_flux, reserved_seeds,
                                        state_identity)
from goce_convergence_inventory import (BND as INVENTORY_BOUNDARY, BUFFER as INVENTORY_BUFFER, GENERATED_PATHS, INVENTORY_PREFIX,
                                        MOVER as INVENTORY_MOVER, SAMPLE_PREFIX,
                                        SAMPLING as INVENTORY_SAMPLING, instrument_boundary, instrument_main,
                                        instrument_buffer, instrument_mover, instrument_sampling, instrument_sources)
from goce_convergence_native import audit_native
from goce_convergence_report import parameters_from_log, plt, save, write_csv
from goce_sampling_convergence import REPO, read_json, sha256, write_json
from goce_snapshot_compare import read_echo
from run_goce_interval import PILOT as CACHE_ROOT, verify_mpi_group
from run_gracefo_sample import physical_cpus, run_case

LEVEL_SETTINGS = {
    "baseline": ("500", None, None),
    "half-step": ("250", None, None),
    "fine-cut-cell": ("500", "0.1", None),
    "larger-domain": ("781.25", None, "0.75"),
}
FLOOR = b"_PIC_NIGHTLY_TEST__GRID_RESOLUTION_FLOOR_VALUE_ "
ANCHOR = b"    //output the particle statistics for the nightly tests\n"
DIAGNOSTIC = br'''    // Read existing mover counters after the final sample. This adds one
    // collective after integration and has no access to the RNG or particle states.
    namespace Diagnostics=PIC::Mover::ForceFreeCutSurfaceDiagnostics;
    Diagnostics::cCounters mover;
    Diagnostics::Reduce(mover);
    if (PIC::ThisThread==0) {
      const auto* mesh=PIC::Mesh::mesh;
      printf("GOCE_CONVERGENCE_DIAGNOSTICS {\"bounds_m\":[[%.17g,%.17g,%.17g],[%.17g,%.17g,%.17g]],\"inside_body_hook\":%s,\"species_timestep_s\":[",
          mesh->xGlobalMin[0],mesh->xGlobalMin[1],mesh->xGlobalMin[2],mesh->xGlobalMax[0],mesh->xGlobalMax[1],mesh->xGlobalMax[2],
          Diagnostics::InsideBody==NULL ? "false" : "true");
      for (int s=0;s<PIC::nTotalSpecies;s++) printf("%s%.17g",s ? "," : "",PIC::ParticleWeightTimeStep::GetGlobalTimeStep(s));
      const unsigned long long values[]={mover.Moves,mover.Segments,mover.BlocksVisited,mover.Interactions,
          mover.InteractionsAtSegmentStart,mover.Absorbed,mover.DomainBoundary,mover.OnSurfaceStarts,
          mover.HitPointsMovedOntoFace,mover.InsideBeforeMove,mover.InsideAfterMove,mover.ErrorNotLeaving,
          mover.ErrorTooManyInteractions,mover.ErrorUnallocatedBlock,mover.ErrorOutsideDomain,mover.ErrorWalk,mover.ErrorNonFinite};
      printf("],\"mover_counters\":[");
      for (int i=0;i<Diagnostics::cCounters::nFields;i++) printf("%s%llu",i ? "," : "",values[i]);
      printf("]}\n");
    }

'''
COUNTERS = ("moves", "segments", "blocks_visited", "surface_interactions", "interactions_at_segment_start",
            "absorbed", "domain_boundary", "on_surface_starts", "hit_points_moved_to_face", "inside_before_move",
            "inside_after_move", "error_not_leaving", "error_too_many_interactions", "error_unallocated_block",
            "error_outside_domain", "error_walk", "error_nonfinite")
MIDPOINT = CASES[2]
REFERENCE_SPEED_M_S = 11000.0
SEEDS = {("half-step", "run"): 2015100000, ("fine-cut-cell", "probe"): 2015100006,
         ("fine-cut-cell", "run"): 2015100012, ("larger-domain", "probe"): 2015100018,
         ("larger-domain", "run"): 2015100024}
EXPOSURE = {"baseline": (ITERATIONS, WINDOWS, 1), "half-step": (4575, (*WINDOWS, 1000, 1000, 1000), 2),
            "fine-cut-cell": (ITERATIONS, WINDOWS, 1), "larger-domain": (2575, (*WINDOWS, 1000), 1)}
MT_AUXILIARY_SEED_OFFSET = 200000


def replace_once(raw, original, replacement):
    if raw.count(original) != 1:
        raise ValueError(f"Expected one occurrence of {original!r}")
    return raw.replace(original, replacement)


def add_diagnostics(source):
    return replace_once(source, ANCHOR, DIAGNOSTIC + ANCHOR)


def alter_settings(source, control, normal_flux):
    count, floor, offset = LEVEL_SETTINGS[control]
    source = build_settings(source, count, "mersenne-twister" if normal_flux else "default", normal_flux)
    if floor:
        source = replace_once(source, FLOOR + b"0.2", FLOOR + floor.encode("ascii"))
    if offset:
        for side in (b"xMinOffset=", b"xMaxOffset="):
            source = replace_once(source, side + b"0.5,0.5,0.5", side + b",".join([offset.encode("ascii")] * 3))
    return source


def verify_controls(original, variant, control, reviewed_overlay=None):
    """Verify the generated code changes match only declared inputs and the source diagnostic."""
    count, floor, offset = LEVEL_SETTINGS[control]
    reviewed_overlay = reviewed_overlay or {}
    files = generated_sources(original) | reviewed_overlay.keys()
    if files != generated_sources(variant):
        raise ValueError("Generated file list differs")
    expected_differences = set()
    actual_differences = set()
    for relative in sorted(files):
        if relative in reviewed_overlay:
            before = reviewed_overlay[relative]
        else:
            before = (original / relative).read_bytes()
        after = (variant / relative).read_bytes()
        if reviewed_overlay and relative == GLOBAL_CONFIG:
            after = disable_generated_normal_flux(after)
        placeholder = b"//The following changes are added while reading input file. [DATE]"
        before = GENERATED_DATE.sub(placeholder, before)
        after = GENERATED_DATE.sub(placeholder, after)
        expected = before
        if relative == Path("build/main/main.cpp"):
            expected = add_diagnostics(before)
            if reviewed_overlay:
                expected = instrument_main(expected)
        elif reviewed_overlay and relative == RNG_HEADER:
            expected, count_macros = re.subn(rb"(?m)^#define _RND_MODE_ _RND_MODE_DEFAULT_[ \t]*$", MT_MACRO, before)
            if count_macros != 1:
                raise ValueError("Expected one original RNG macro")
        elif count != "500" and relative == WEIGHT_SOURCE:
            expected = change_count(before, COMPILED_COUNT, count, b";")
        elif relative == GLOBAL_CONFIG:
            if floor:
                expected = replace_once(before, FLOOR + b"0.2", FLOOR + floor.encode("ascii"))
        elif relative == GENERATED_PATHS[INVENTORY_SAMPLING]:
            if offset:
                for side in (b"xMinOffset[3]=", b"xMaxOffset[3]="):
                    expected = replace_once(expected, side + b"{0.5,0.5,0.5}",
                                            side + b"{" + b",".join([offset.encode("ascii")] * 3) + b"}")
            if reviewed_overlay:
                expected = instrument_sampling(expected)
        elif reviewed_overlay and relative == GENERATED_PATHS[INVENTORY_MOVER]:
            expected = instrument_mover(before)
        elif reviewed_overlay and relative == GENERATED_PATHS[INVENTORY_BUFFER]:
            expected = instrument_buffer(before)
        elif reviewed_overlay and relative == GENERATED_PATHS[INVENTORY_BOUNDARY]:
            expected = instrument_boundary(before)
        if before != expected:
            expected_differences.add(relative)
        if relative in reviewed_overlay:
            verify_generated_overlay(after, expected)
            if expected != before:
                actual_differences.add(relative)
        else:
            if before != after:
                actual_differences.add(relative)
            if expected != after:
                raise ValueError(f"Unexpected control change in {relative}")
    if expected_differences != actual_differences:
        raise ValueError("A declared control had no generated effect")
    return {str(relative): sha256(variant / relative) for relative in sorted(actual_differences | reviewed_overlay.keys())}


def build_control(root, control, make_jobs, overlay_paths=()):
    baseline = read_json(PILOT / "build-N500.json")
    original = Path(baseline["executable"]).parent
    check_hash(original / "amps", baseline["executable_sha256"])
    root.mkdir(parents=True, exist_ok=True)
    tree = root / f"build-{control}"
    copy_source_tree(original, tree)
    overlay = apply_flux_overlay(tree, overlay_paths)
    reviewed_overlay = {path: copy.read_bytes() for path, copy in overlay.items()}
    overlay_hashes = {str(copy.relative_to(tree)): sha256(copy) for copy in overlay.values()}
    for relative in D3_SETTINGS:
        file = tree / relative
        file.write_bytes(alter_settings(file.read_bytes(), control, bool(overlay)))
    source = tree / "srcOrbiter/main.cpp"
    source.write_bytes(add_diagnostics(source.read_bytes()))
    if overlay:
        instrument_sources(tree)
    log = root / f"build-{control}.log"
    command = ["make", f"-j{make_jobs}", "amps", "LINK_SWMF_SHARED_LIB=on"]
    with log.open("x") as stream:
        subprocess.run(command, check=True, cwd=tree, stdout=stream, stderr=subprocess.STDOUT)
    for relative, digest in baseline["source_sha256"].items():
        check_hash(original / relative, digest)
        if relative != "srcOrbiter/main.cpp":
            check_hash(tree / relative, digest)
    check_hash(tree / "share/lib/libSHARE.a", baseline["shared_library_sha256"])
    check_hash(tree / "input/species.input", baseline["species_sha256"])
    differences = verify_controls(original, tree, control, reviewed_overlay)
    config = dict(baseline, control=control, reference_particle_number=float(LEVEL_SETTINGS[control][0]),
                  executable=str(tree / "amps"), executable_sha256=sha256(tree / "amps"),
                  isolated_diagnostic_source_sha256=sha256(source),
                  production_case_config_sha256=sha256(tree / "goce-flight.conf"),
                  rng="mersenne-twister" if overlay else "default",
                  injection_flux="normal-drift" if overlay else "legacy-total-speed",
                  reviewed_flux_sources_sha256=overlay_hashes,
                  inventory_instrumentation=bool(overlay),
                  canonical_particle_sort_ignores_padding_tracer=bool(overlay),
                  generated_source_differences=differences, build_command=shlex.join(command), build_log=str(log))
    write_json(root / f"build-{control}.json", config)


def prepare_job(root, campaign, control, stage):
    """Freeze receipts before the solver. Probe digests anchor the dt-matching calculation."""
    ledger = read_json(campaign / "plan.json")
    rng = ledger.get("rng", "default")
    corrected = required_injection_flux(ledger) == "normal-drift"
    reserved = mt_reserved_seeds() if corrected else reserved_seeds()
    allocated_seeds = {key: value + (MT_AUXILIARY_SEED_OFFSET if corrected else 0) for key, value in SEEDS.items()}
    unallocated = reserved | {seed for job in ledger["jobs"] for seed in job["rank_seeds"]}
    allocated = [rank_seed for seed in allocated_seeds.values() for rank_seed in range(seed, seed + RANKS)]
    if len(set(allocated)) != len(allocated) or set(allocated) & unallocated:
        raise ValueError("Auxiliary seed block intersects a previous realization")
    if stage == "probe" and (control, stage) not in SEEDS:
        raise ValueError("Only the geometry controls require a startup probe")
    pilot = read_json(PILOT / "pilot.json")
    (original,) = [job for job in pilot["jobs"] if job["reference_particle_number"] == 500 and job["replicate"] == 1]
    archive = PILOT / original["directory"]
    archive_deck = archive / "flight.in"
    archive_conditions = archive / MIDPOINT / "conditions.json"
    check_hash(archive_deck, original["deck_sha256"])
    check_hash(archive_conditions, original["conditions_sha256"])
    dt_probe_sha = None
    baseline_dt = None
    if stage == "probe":
        iterations, windows, pooled = 1, (25,), 1
        speed = REFERENCE_SPEED_M_S
    else:
        iterations, windows, pooled = EXPOSURE[control]
        speed = REFERENCE_SPEED_M_S
        if control != "baseline":
            baseline = root / "run-baseline/result.json"
            reference = read_json(baseline)
            if not reference.get("same_seed_replay_exact"):
                raise ValueError("A matched baseline replay must finish before the other controls")
            baseline_dt = reference["step_s"]
        if control == "half-step":
            speed *= 2
        elif control != "baseline":
            probe = root / f"probe-{control}/result.json"
            probed = read_json(probe)
            dt_probe_sha = sha256(probe)
            speed *= probed["step_s"] / baseline_dt

    replay = archive
    seed = allocated_seeds.get((control, stage), original["run_seed"])
    if corrected and control == "baseline":
        (primary,) = [job for job in ledger["jobs"] if (job["case"], job["level"], job["replicate"]) == (MIDPOINT, "500", 1)]
        replay = REPO / primary["directory"]
        seed = primary["seed"]
        if not (replay / MIDPOINT / MIDPOINT / "metrics.json").is_file():
            raise ValueError("The corrected 025/N500/replicate-1 result must finish before its diagnostic replay")
        check_hash(replay / "flight.in", primary["deck_sha256"])
        check_hash(replay / MIDPOINT / "conditions.json", primary["conditions_sha256"])
    deck = replace_once(archive_deck.read_bytes(), f"seed = {original['run_seed']}\n".encode(), f"seed = {seed}\n".encode())
    deck = replace_once(deck, b"characteristic_speed_m_s = 11000\n", f"characteristic_speed_m_s = {speed:.17g}\n".encode())
    deck = replace_once(deck, b"iterations = 1575\n", f"iterations = {iterations}\n".encode())
    path = root / f"{stage}-{control}"
    (path / MIDPOINT / MIDPOINT).mkdir(parents=True)
    deck_path = path / "flight.in"
    deck_path.write_bytes(deck)
    conditions = dict(state_identity(read_json(archive_conditions)), cases={MIDPOINT: seed})
    conditions_path = path / MIDPOINT / "conditions.json"
    write_json(conditions_path, conditions)
    receipt = {"control": control, "stage": stage, "case": MIDPOINT, "utc": conditions["utc"], "seed": seed,
               "rank_seeds": list(range(seed, seed + RANKS)), "archived_seeds_intentional_replay": control == "baseline",
               "characteristic_speed_m_s": speed, "iterations_requested": iterations, "windows_iterations": windows,
               "pooled_final_windows": pooled, "archived_deck_sha256": original["deck_sha256"],
               "archived_conditions_sha256": original["conditions_sha256"], "deck_sha256": sha256(deck_path),
               "conditions_sha256": sha256(conditions_path), "probe_result_sha256": dt_probe_sha,
               "baseline_step_s": baseline_dt, "use_baseline_cache": control in ("baseline", "half-step"),
               "rng": rng, "injection_flux": required_injection_flux(ledger),
               "replay_reference": str(replay.relative_to(REPO)) if control == "baseline" else None}
    write_json(path / "input.json", receipt)
    return path


def read_mover_diagnostics(log, species):
    text = log.read_text()
    (line,) = [line for line in text.splitlines() if line.startswith("GOCE_CONVERGENCE_DIAGNOSTICS ")]
    result = json.loads(line.split(" ", 1)[1])
    if len(result["mover_counters"]) != len(COUNTERS):
        raise ValueError(f"Incomplete mover counter record in {log}")
    result["mover_counters"] = dict(zip(COUNTERS, result["mover_counters"]))
    result["mover_errors"] = sum(result["mover_counters"][name] for name in COUNTERS if name.startswith("error_"))
    steps, weights = parameters_from_log(log, species)
    if (len(result["species_timestep_s"]) != len(steps) or len(set(result["species_timestep_s"])) != 1
            or any(not np.isclose(value, result["species_timestep_s"][0], rtol=8e-7, atol=0) for value in steps.values())):
        raise ValueError(f"Exact time step disagrees with the printed species steps in {log}")
    result["step_s"] = result["species_timestep_s"][0]
    result["species_weights"] = weights
    mesh = re.findall(r"minimum cell size:([0-9.eE+,-]+)", text)
    if not mesh:
        raise ValueError(f"Missing AMR resolution evidence in {log}")
    result["minimum_cell_sizes_m"] = [float(value) for value in mesh[-1].split(",")]
    (first_block_count, *_) = re.findall(r"The total number of blocks: (\d+)", text)
    result["mesh_blocks"] = int(first_block_count)
    return result


def combine_force_windows(history, samples):
    """Pool disjoint native force windows by iteration count and propagate impact covariance."""
    tail = history[-samples:]
    lengths = np.array([row["sample_length_iterations"] for row in tail], dtype=float)
    weights = lengths / lengths.sum()
    force = np.sum([weight * np.asarray(row["total"]["force_N"]) for weight, row in zip(weights, tail)], axis=0)
    covariance = np.sum([weight**2 * np.asarray(row["total"]["force_covariance_N2"])
                         for weight, row in zip(weights, tail)], axis=0)
    return force, covariance


def particle_budget(log, history, diagnostics):
    text = log.read_text()
    if "GOCE normal-flux injection enabled" not in text:
        raise ValueError(f"No native normal-flux receipt in {log}")
    (native,) = [json.loads(line[len(INVENTORY_PREFIX):]) for line in text.splitlines() if line.startswith(INVENTORY_PREFIX)]
    samples = [tuple(map(int, line[len(SAMPLE_PREFIX):].split())) for line in text.splitlines() if line.startswith(SAMPLE_PREFIX)]
    counts = diagnostics["mover_counters"]
    expected = list(enumerate(np.cumsum([record["total"]["hits"] for record in history]).tolist()))
    remaining = native["remaining"] + counts["absorbed"] + counts["domain_boundary"]
    reflected_remaining = native["remaining_reflected"] + native["reflected_absorbed"] + native["reflected_escapes"]
    residual = native["initial"] + native["injected"] - remaining
    reflected_residual = native["first_reflections"] - reflected_remaining
    species_weights = diagnostics["species_weights"]
    if len(native["species"]) != len(species_weights) or {row["name"] for row in native["species"]} != species_weights.keys():
        raise ValueError(f"Particle inventory is missing species in {log}")
    species_inventories = []
    for row in native["species"]:
        difference = row["injected"] - row["escaped"] - row["absorbed"] - row["remaining"]
        weight = species_weights[row["name"]]
        species_inventories.append(dict(row, particle_weight=weight, model_particle_residual=difference,
                                       **{f"{key}_molecules": weight * row[key] for key in ("injected", "escaped", "absorbed", "remaining")},
                                       molecule_residual=weight * difference))
    aggregates = {"injected": native["injected"], "remaining": native["remaining"],
                  "absorbed": counts["absorbed"], "escaped": counts["domain_boundary"]}
    species_budgets_close = (all(row["model_particle_residual"] == 0 for row in species_inventories)
                             and all(total == sum(row[key] for row in species_inventories) for key, total in aggregates.items()))
    repeat_reflections = None
    if diagnostics["mover_errors"] == 0 and counts["absorbed"] == 0:
        repeat_reflections = counts["surface_interactions"] - native["first_reflections"]
    return {"inventory": native, "inventory_residual_particles": residual,
            "reflection_inventory_residual_particles": reflected_residual,
            "particle_inventory_closes": residual == 0 and native["initial"] == 0 and native["injected"] > 0,
            "species_inventory": species_inventories, "species_particle_budgets_close": species_budgets_close,
            "reflected_inventory_closes": reflected_residual == 0,
            "window_interactions_match_native_hits": samples == expected,
            "mover_active": counts["moves"] > 0,
            "reflected_escapes_observed": native["first_reflections"] > 0 and native["reflected_escapes"] > 0
                                          and counts["domain_boundary"] > 0,
            "repeat_reflections_over_full_integration": repeat_reflections,
            "summed_sample_hits": expected[-1][1],
            "mover_interactions_after_last_sample": counts["surface_interactions"] - expected[-1][1],
            "cumulative_mover_interactions_at_window_outputs": samples}


def replay_comparison(reference, trial):
    if len(reference) != len(trial):
        raise ValueError("Reference and diagnostic histories have different lengths")
    rows = []
    for before, after in zip(reference, trial):
        if before["sample_length_iterations"] != after["sample_length_iterations"]:
            raise ValueError("Reference and diagnostic histories have different windows")
        delta = np.asarray(after["total"]["force_N"]) - np.asarray(before["total"]["force_N"])
        rows.append({"window_iterations": before["sample_length_iterations"], "native_records_equal": before == after,
                     "production_hits": before["total"]["hits"], "diagnostic_hits": after["total"]["hits"],
                     **{f"diagnostic_minus_production_force_{axis}_N": float(force) for axis, force in zip("xyz", delta)}})
    return rows


def audit_job(path, wall):
    job = read_json(path / "input.json")
    point = path / MIDPOINT
    native = point / MIDPOINT
    conditions = read_json(point / "conditions.json")
    check_hash(point / "conditions.json", job["conditions_sha256"])
    manifest = read_json(path / "run-manifest.json")
    check_hash(point / "amps", manifest["executable_sha256"])
    if any(manifest[key] != job[key] for key in ("deck_sha256", "conditions_sha256", "seed", "rank_seeds", "injection_flux", "rng")):
        raise ValueError(f"Auxiliary execution receipt differs from frozen inputs in {path}")
    expected_species = {f"{name}_NRLMSIS" for name in conditions["species_number_density_m3"]}
    logs = read_mover_diagnostics(native / "amps.log", expected_species)
    history = audit_native(point, conditions, wall=wall, deck_path=path / "flight.in",
                           deck_sha256=job["deck_sha256"], mesh_sha256=conditions["mesh_sha256"],
                           characteristic_speed_m_s=job["characteristic_speed_m_s"],
                           iterations_requested=job["iterations_requested"], sample_windows=tuple(job["windows_iterations"]))
    if job.get("injection_flux") == "normal-drift":
        logs.update(particle_budget(native / "amps.log", history, logs))
        (layout,) = [json.loads(line.split(" ", 1)[1]) for line in (native / "amps.log").read_text().splitlines()
                     if line.startswith("GOCE_CONVERGENCE_LAYOUT ")]
        logs["verified_particle_layout"] = layout
    along = np.asarray(conditions["along_grf"])
    mass = conditions["mass_kg"]
    used = job["pooled_final_windows"]
    force, covariance = combine_force_windows(history, used)
    windows = []
    slots = 0
    for sample in history:
        length = sample["sample_length_iterations"]
        force_window = np.asarray(sample["total"]["force_N"])
        cov_window = np.asarray(sample["total"]["force_covariance_N2"])
        moves_at_start = max(0, slots - 1)
        slots += length
        moves_at_end = slots - 1
        start, end = moves_at_start * logs["step_s"], moves_at_end * logs["step_s"]
        windows.append({"start_s": start, "stop_s": end, "iterations": length, "moves_exposed": moves_at_end - moves_at_start,
                        "first_sampling_slot_1_based": slots - length + 1, "last_sampling_slot_1_based": slots,
                        "first_move_1_based": moves_at_start + 1, "last_move_1_based": moves_at_end,
                        "hits": sample["total"]["hits"], "hits_per_s": sample["total"]["hits"] / (end - start),
                        "deceleration_um_s2": float(-1e6 * force_window @ along / mass),
                        "hit_sigma_um_s2": float(1e6 * np.sqrt(max(0.0, along @ cov_window @ along)) / mass)})
    logs.update(force_N=force.tolist(), force_hit_covariance_N2=covariance.tolist(),
                projected_area_m2=history[-1]["projected_area_m2"],
                deceleration_um_s2=float(-1e6 * force @ along / mass),
                independent_hit_sigma_um_s2=float(1e6 * np.sqrt(max(0.0, along @ covariance @ along)) / mass),
                burn_in_s=windows[-used]["start_s"], sample_exposure_s=windows[-1]["stop_s"] - windows[-used]["start_s"],
                sample_hits=sum(row["hits"] for row in windows[-used:]), control=job["control"],
                windows=windows, archive_observation_scoring=False)
    if job["control"] == "baseline":
        # Inserting the diagnostic only after integration must leave all
        # native force and component values identical. The same relative
        # deck path and case directory names are used in both runs.
        original = REPO / job.get("replay_reference", str((PILOT / "N500-rep1").relative_to(REPO))) / MIDPOINT / MIDPOINT / "PT/plots"
        specific = native / "PT/plots"
        reference = [json.loads(line) for line in (original / "force-history.jsonl").read_text().splitlines()]
        logs["replay_windows"] = replay_comparison(reference, history)
        same_forces = all(row["native_records_equal"] for row in logs["replay_windows"])
        same_components = sha256(specific / "force-components.jsonl") == sha256(original / "force-components.jsonl")
        logs["same_seed_replay_exact"] = same_forces and same_components
        if "verified_particle_layout" in logs:
            text = (original.parent.parent / "amps.log").read_text()
            (native_stride,) = re.findall(r"ParticleDataLength=(\d+)", text)
            logs["native_record_stride_unchanged"] = int(native_stride) == logs["verified_particle_layout"]["particle_record_bytes"]
    return logs


def run_control(root, campaign, control, stage):
    cpus = physical_cpus()
    if len(cpus) != RANKS:
        raise ValueError("Assign exactly six available physical CPUs to this job")
    # Require a true six-rank MPI world before writing a claim or invoking AMPS.
    verify_mpi_group(cpus)
    build_path = root / f"build-{control}.json"
    build = read_json(build_path)
    plan = read_json(campaign / "plan.json")
    if build.get("rng", "default") != plan.get("rng", "default") or build.get("injection_flux", "legacy-total-speed") != required_injection_flux(plan):
        raise ValueError("Diagnostic build and the primary campaign must use the same RNG and injection mode")
    executable = Path(build["executable"])
    check_hash(executable, build["executable_sha256"])
    path = prepare_job(root, campaign, control, stage)
    point = path / MIDPOINT
    native = point / MIDPOINT
    (point / "amps").symlink_to(executable)
    inputs = read_json(path / "input.json")
    mesh = REPO / "input/goce-flight/goce.bdf"
    conditions = read_json(point / "conditions.json")
    check_hash(mesh, conditions["mesh_sha256"])
    (native / mesh.name).write_bytes(mesh.read_bytes())
    cache_hashes = {}
    if inputs["use_baseline_cache"]:
        for cache in sorted((CACHE_ROOT / "dria-1").glob("amr.sig=*.bin")):
            snapshot = native / cache.name
            snapshot.write_bytes(cache.read_bytes())
            cache_hashes[cache.name] = sha256(snapshot)
    write_json(path / "run-manifest.json", dict(inputs, executable_sha256=build["executable_sha256"],
               build_receipt_sha256=sha256(build_path), cpu_group=cpus, started_utc=datetime.now(timezone.utc).isoformat(),
               ranks=RANKS, threads_per_rank=1, cache_sha256=cache_hashes))
    if run_case(point, MIDPOINT, RANKS, cpus, input_path="../../flight.in"):
        raise ValueError(f"AMPS exited nonzero in {path}")
    wall = read_json(PILOT / "pilot.json")["wall"]
    result = audit_job(path, wall)
    write_json(path / "result.json", result)
    if (result["mover_errors"] or result["mover_counters"]["absorbed"] or result.get("same_seed_replay_exact") is False
            or any(result.get(key) is False for key in ("particle_inventory_closes", "reflected_inventory_closes", "species_particle_budgets_close",
                                                       "window_interactions_match_native_hits", "mover_active"))
            or result.get("native_record_stride_unchanged") is False
            or (stage == "run" and result.get("reflected_escapes_observed") is False)):
        return 1
    return 0


def slow_inflow_fraction(mean, sigma, speed, support_sigma=None):
    """Fraction of inward Maxwellian number flux with normal speed below a threshold."""
    lower = -mean / sigma
    upper = np.inf
    if support_sigma is not None:
        lower = max(lower, -support_sigma)
        upper = support_sigma
    if upper <= lower:
        return None
    at_speed = max(lower, min((speed - mean) / sigma, upper))

    def integral(limit):
        return (mean * (norm.sf(lower) - norm.sf(limit))
                + sigma * (norm.pdf(lower) - norm.pdf(limit)))

    denominator = integral(upper)
    numerator = integral(at_speed)
    return None if denominator <= 0 else float(np.clip(numerator / denominator, 0, 1))


def slow_exposure(path, metrics):
    """Report a ballistic timescale diagnostic without modeling GOCE hit geometry."""
    plots = path / MIDPOINT / MIDPOINT / "PT/plots"
    boltzmann = float(read_echo(plots / "drag-coefficient-test.dat")["boltzmann_constant"])
    inflow = read_json(plots / "force.json")["inflow"]
    corrected = read_json(path / "input.json").get("injection_flux") == "normal-drift"
    support = 10 * np.sqrt(2) if corrected else None
    lengths = np.diff(metrics["bounds_m"], axis=0)[0]
    for species in inflow["species"]:
        sigma = np.sqrt(boltzmann * inflow["temperature_k"] / species["mass_kg"])
        for axis, extent, velocity in zip("xyz", lengths, inflow["velocity_m_s"]):
            threshold = extent / metrics["burn_in_s"]
            for side, mean in (("min", velocity), ("max", -velocity)):
                yield {"control": metrics["control"], "species": species["name"], "axis": axis, "side": side,
                       "full_domain_crossing_length_m": extent, "burn_in_s": metrics["burn_in_s"],
                       "normal_speed_for_full_crossing_m_s": threshold,
                       "truncated_thermal_support_sd": support,
                       "inward_number_flux_fraction_slower": slow_inflow_fraction(mean, sigma, threshold, support)}


def primary_baseline(campaign, wall):
    """Reopen all eight production-setting midpoint realizations for the comparison."""
    plan = read_json(campaign / "plan.json")
    controls = []
    covariance = []
    for job in plan["jobs"]:
        if (job["case"], job["level"]) != (MIDPOINT, "500"):
            continue
        directory = REPO / job["directory"]
        point = directory / MIDPOINT
        conditions = read_json(point / "conditions.json")
        check_hash(point / "conditions.json", job["conditions_sha256"])
        if not (point / MIDPOINT / "run.status").exists():
            raise ValueError("Production midpoint replicates must finish before the auxiliary comparison")
        samples = audit_native(point, conditions, wall=wall, deck_path=directory / "flight.in",
                               deck_sha256=job["deck_sha256"], mesh_sha256=conditions["mesh_sha256"],
                               characteristic_speed_m_s=REFERENCE_SPEED_M_S)
        force, cov = combine_force_windows(samples, 1)
        controls.append(force)
        covariance.append(cov)
    if len(controls) != 8:
        raise ValueError("The primary baseline must have eight native force records")
    return np.asarray(controls), np.asarray(covariance), conditions


def audit_exposure(control, measured, reference):
    dt_ratio = measured["step_s"] / reference["step_s"]
    domain = np.asarray(measured["bounds_m"])
    reference_domain = np.asarray(reference["bounds_m"])
    widths = np.diff(domain, axis=0) / np.diff(reference_domain, axis=0)
    weight_ratios = [weight / reference["species_weights"][species] for species, weight in measured["species_weights"].items()]
    if control == "fine-cut-cell":
        cell_match = np.all(np.asarray(measured["minimum_cell_sizes_m"]) < 0.99 * np.asarray(reference["minimum_cell_sizes_m"]))
    else:
        cell_match = True
    # Check small binary64 differences in step compensation and limits.
    # Weight values have only seven significant digits in the solver log.
    return {
        "step_ratio": dt_ratio, "matched_step_control": bool(np.isclose(dt_ratio, 0.5 if control == "half-step" else 1, rtol=2e-12, atol=0)),
        "matched_exposure": bool(np.isclose(measured["sample_exposure_s"], reference["sample_exposure_s"], rtol=2e-12, atol=0)
                                  and measured["burn_in_s"] >= (1 - 2e-12) * reference["burn_in_s"]),
        "max_relative_weight_change": float(np.max(np.abs(np.asarray(weight_ratios) - 1))),
        "matched_weights": bool(np.allclose(weight_ratios, 1, rtol=2e-6, atol=0)),
        "cut_cell_refinement_observed": bool(cell_match),
        "new_widths_over_baseline": widths[0].tolist(),
        "matched_domain_control": bool(np.allclose(widths, 1.25 if control == "larger-domain" else 1, rtol=2e-12, atol=0)
                                       and np.allclose(domain.mean(axis=0), reference_domain.mean(axis=0), rtol=0, atol=2e-12)),
        "matched_projected_area": bool(np.isclose(measured["projected_area_m2"], reference["projected_area_m2"], rtol=1e-12, atol=0)),
        "no_counted_loss": measured["mover_errors"] == 0 and measured["mover_counters"]["absorbed"] == 0,
        "complete_particle_budget": all(measured.get(key) is True for key in ("particle_inventory_closes",
                                         "reflected_inventory_closes", "window_interactions_match_native_hits", "mover_active",
                                         "species_particle_budgets_close", "reflected_escapes_observed")),
    }


def compare_auxiliary(control, measured, baseline, covariances, conditions):
    direction = -np.asarray(conditions["along_grf"])
    mass = conditions["mass_kg"]
    for observable, vector, scale in [(key, np.eye(3)[index], 1.0) for index, key in enumerate(("force_x_N", "force_y_N", "force_z_N"))] + [
            ("deceleration_um_s2", direction, 1e6 / mass)]:
        original = (baseline @ vector) * scale
        mean = float(original.mean())
        seed_se = float(original.std(ddof=1) / np.sqrt(len(original)))
        hit_se = float(np.sqrt(np.einsum("i,kij,j->k", vector, covariances, vector).sum()) * scale / len(original))
        changed = float((np.asarray(measured["force_N"]) @ vector) * scale)
        uncertainty = float(np.sqrt(max(0, vector @ np.asarray(measured["force_hit_covariance_N2"]) @ vector)) * scale)
        joint = float(np.hypot(seed_se, uncertainty))
        yield {"control": control, "observable": observable, "baseline_mean": mean, "control_value": changed,
               "control_minus_baseline": changed - mean, "baseline_seed_mean_se": seed_se, "baseline_hit_mean_se": hit_se,
               "control_hit_sigma": uncertainty, "combined_se": joint, "within_two_se": bool(abs(changed - mean) <= 2 * joint)}


def plot_controls(output, contrasts, windows):
    if contrasts:
        along = [row for row in contrasts if row["observable"] == "deceleration_um_s2"]
        fig, ax = plt.subplots(figsize=(6.8, 3.4), constrained_layout=True)
        ax.axhline(0, color="#777777", linewidth=0.8)
        positions = list(range(len(along)))
        ax.errorbar(positions, [row["control_minus_baseline"] for row in along],
                    yerr=[2 * row["combined_se"] for row in along], fmt="o", color="#21646a",
                    capsize=3, label="±2 combined SE")
        ax.set_xticks(positions)
        ax.set_xticklabels([row["control"].replace("-", " ") for row in along])
        ax.set_ylabel("Control minus baseline deceleration (µm/s²)")
        ax.legend(frameon=False)
        ax.spines["right"].set_visible(False)
        ax.spines["top"].set_visible(False)
        save(fig, output, "goce-025-discretization-controls")

    fig, ax = plt.subplots(figsize=(6.8, 3.4), constrained_layout=True)
    for control, color in zip(LEVEL_SETTINGS, ("#263746", "#a8432e", "#21646a", "#7b6a3d")):
        history = [row for row in windows if row["control"] == control]
        if history:
            edges = [history[0]["start_s"], *(row["stop_s"] for row in history)]
            y = [row["deceleration_um_s2"] for row in history]
            ax.step(np.asarray(edges) * 1e3, [*y, y[-1]], where="post", color=color, label=control.replace("-", " "))
    ax.set_xlabel("Physical time since injection began (ms)")
    ax.set_ylabel("Window deceleration (µm/s²)")
    ax.legend(frameon=False)
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    save(fig, output, "goce-025-discretization-window-history")


def report_controls(root, campaign, output):
    """Re-audit diagnostics and report conditional force differences after exposure checks."""
    output.mkdir()
    wall = read_json(PILOT / "pilot.json")["wall"]
    baseline_path = root / "run-baseline"
    reference = audit_job(baseline_path, wall)
    original, covariance, conditions = primary_baseline(campaign, wall)
    rows = []
    contrasts = []
    windows = []
    slow = []
    per_species = []
    for control in LEVEL_SETTINGS:
        directory = root / f"run-{control}"
        if not (directory / "result.json").is_file():
            rows.append(dict(control=control, status="PENDING"))
            continue
        results = audit_job(directory, wall)
        receipt = read_json(directory / "run-manifest.json")
        control_build = root / f"build-{control}.json"
        check_hash(control_build, receipt["build_receipt_sha256"])
        check_hash(Path(read_json(control_build)["executable"]), receipt["executable_sha256"])
        if control in ("fine-cut-cell", "larger-domain"):
            check_hash(root / f"probe-{control}" / "result.json", receipt["probe_result_sha256"])
            if receipt["cache_sha256"]:
                raise ValueError(f"Unexpected cached AMR inputs in {directory}")
        row = {"control": control, "burn_in_s": results["burn_in_s"], "sample_exposure_s": results["sample_exposure_s"],
               "sample_hits": results["sample_hits"], "step_s": results["step_s"], "mesh_blocks": results["mesh_blocks"],
               "projected_area_m2": results["projected_area_m2"],
               "mover_errors": results["mover_errors"], **results["mover_counters"],
               "applicable_inside_body_hook": results["inside_body_hook"], "command_sha256": sha256(directory / MIDPOINT / MIDPOINT / "command.json"),
               "executable_sha256": receipt["executable_sha256"], "deck_sha256": receipt["deck_sha256"],
               "conditions_sha256": receipt["conditions_sha256"]}
        row.update(audit_exposure(control, results, reference))
        for key in ("inventory_residual_particles", "reflection_inventory_residual_particles", "mover_active", "reflected_escapes_observed",
                    "repeat_reflections_over_full_integration",
                    "window_interactions_match_native_hits", "summed_sample_hits", "mover_interactions_after_last_sample"):
            if key in results:
                row[key] = results[key]
        if "inventory" in results:
            row.update({f"inventory_{key}": value for key, value in results["inventory"].items() if key != "species"})
            per_species.extend(dict(species, control=control) for species in results["species_inventory"])
        recent = results["windows"][-3:]
        change = recent[-1]["deceleration_um_s2"] - recent[0]["deceleration_um_s2"]
        sigma = np.hypot(recent[-1]["hit_sigma_um_s2"], recent[0]["hit_sigma_um_s2"])
        row.update(late_window_hit_rate_ratio=recent[-1]["hits_per_s"] / recent[0]["hits_per_s"],
                   late_window_deceleration_change_um_s2=change, late_window_conditional_2sigma=bool(abs(change) <= 2 * sigma))
        windows.extend(dict(window, control=control, output=index) for index, window in enumerate(results["windows"]))
        slow.extend(slow_exposure(directory, results))
        if control == "baseline":
            row["same_seed_replay_exact"] = results["same_seed_replay_exact"]
            row["native_record_stride_unchanged"] = results.get("native_record_stride_unchanged")
            qualified = (row["same_seed_replay_exact"] and row["no_counted_loss"] and row["complete_particle_budget"]
                         and row["native_record_stride_unchanged"] is True)
        else:
            qualified = reference["same_seed_replay_exact"] and all(row[key] for key in (
                "matched_step_control", "matched_exposure", "matched_weights", "cut_cell_refinement_observed",
                "matched_domain_control", "matched_projected_area", "no_counted_loss", "complete_particle_budget"))
            if qualified:
                checks = list(compare_auxiliary(control, results, original, covariance, conditions))
                contrasts.extend(checks)
                row["all_force_components_within_two_se"] = all(check["within_two_se"] for check in checks)
            qualified = qualified and row.get("all_force_components_within_two_se") and row["late_window_conditional_2sigma"]
        row["status"] = "PASS" if qualified else "FAIL"
        rows.append(row)
    write_csv(output / "numerical-controls.csv", rows)
    write_csv(output / "numerical-force-contrasts.csv", contrasts)
    write_csv(output / "numerical-window-exposure.csv", windows)
    write_csv(output / "slow-inflow-exposure.csv", slow)
    write_csv(output / "species-particle-budget.csv", per_species)
    write_csv(output / "replay-comparison.csv", reference["replay_windows"])
    write_json(output / "summary.json", {"controls": rows, "status_counts": dict(Counter(row["status"] for row in rows))})
    if windows:
        plot_controls(output, contrasts, windows)
    return int(any(row["status"] != "PASS" for row in rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    build = sub.add_parser("build")
    run = sub.add_parser("run")
    report = sub.add_parser("report")
    for cmd in (build, run):
        cmd.add_argument("root", type=Path)
        cmd.add_argument("control", choices=LEVEL_SETTINGS)
    build.add_argument("--make-jobs", type=int, default=3)
    build.add_argument("--normal-flux-overlay", type=Path, nargs=2, default=(), metavar=("BOUNDARY_CPP", "HELPER_H"))
    run.add_argument("campaign", type=Path)
    run.add_argument("--probe", action="store_true")
    report.add_argument("root", type=Path)
    report.add_argument("campaign", type=Path)
    report.add_argument("output", type=Path)
    options = parser.parse_args()
    if options.command == "build":
        if options.make_jobs < 1:
            parser.error("--make-jobs must be positive")
        build_control(options.root.resolve(), options.control, options.make_jobs, options.normal_flux_overlay)
    elif options.command == "run":
        return run_control(options.root.resolve(), options.campaign.resolve(), options.control,
                           "probe" if options.probe else "run")
    else:
        return report_controls(options.root.resolve(), options.campaign.resolve(), options.output.resolve())


if __name__ == "__main__":
    raise SystemExit(main())
