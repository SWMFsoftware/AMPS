#!/usr/bin/env python3
"""Independently audit the finished, inspected 300-case GOCE development grid.

Use only the standard library. In particular the proof of force closure,
orbit projection and trapezoid integration below does not call the campaign
launcher, its native reader or the plotting pipeline. The observational
input is the archived October 28–29 reduction. This is an arithmetic and
provenance check, not a calibration, reduction or hold-out comparison.
"""
import argparse
from collections import defaultdict
import csv
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile


REPO = Path(__file__).resolve().parents[2]
RUNS = REPO / "test_output/srcOrbiter"
ROOT = RUNS / "goce-publication-r4a-300-20261224"
ORBIT = RUNS / "goce-two-orbits-50-20261216"
REDUCTION = RUNS / "goce-publication-r4c-development-20261224/reduction"
FINAL = ROOT / "development-final"
COMPARISON = FINAL / "comparison"
PLAN_SHA = "f2bf7e66012939a20a451ed2fdf0ea6db4ee509f62ca9de3d60058b0c8b81d14"
OBS_SHA = "9ea87ce8e4b7712918256dd615556e34b9e8342b1985d43bc00cc9124dbccdf5"
# Independent six-law design roster, in rank-seed allocation order.
WALLS = ("dria", "diffuse", "maxwell", "cll", "folded-e0", "folded-e05")
CASES = tuple(f"two-orbits-{number:03d}" for number in range(1, 51))
PAIRS = ("14", "36")
SPECIES = {name + "_NRLMSIS" for name in ("N2", "O2", "O", "HE", "H", "AR", "N")}
LENGTHS = (25, 50, 100, 200, 400, 800, 1000, 1000, 1000, 1000)
# The first sampling slot precedes any particle advance. The W1–W3
# projection uses only full windows and excludes the first 2,574 moves.
FIRST_SCORED = 7
FRAME = ("the Cartesian axes of the surface mesh as read (after SurfaceMeshScalingFactor), "
         "SI units; force_N is the force exerted by the gas on the body")
# Native force records print the chosen wall and temperatures. Model
# coefficients also appear in the startup text, including the two distinct
# eccentricities represented by the same cll_partial_folded kernel.
ECHO = {
    "dria": "model dria, alpha_E=0.82 ",
    "diffuse": "model diffuse, wall temperature=400 K",
    "maxwell": "model maxwell, accommodation=0.76,",
    "cll": "model cll, alpha_n=0.76, sigma_t=0.510102051,",
    "folded-e0": "model cll_partial_folded, a=0.76, eccentricity=0 ",
    "folded-e05": "model cll_partial_folded, a=0.76, eccentricity=0.5 ",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    """Read native files in bounded chunks, including the realized AMR grids."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verified(path, expected):
    require(sha(path) == expected, f"SHA-256 mismatch for {path}")


def read(path):
    return json.loads(path.read_text())


def unique(records, fields, expected):
    """Reject missing, repeated or surplus keys before any joins or weighting."""
    table = {}
    for row in records:
        key = tuple(row[k] for k in fields)
        require(key not in table, f"Duplicate {key}")
        table[key] = row
    require(table.keys() == set(expected), f"Incorrect roster for {fields}")
    return table


def table(path, fields, expected):
    with path.open(newline="") as stream:
        return unique(csv.DictReader(stream), fields, expected)


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def dot(left, right):
    require(len(left) == len(right) == 3, "Expected three Cartesian components")
    return math.fsum(x*y for x, y in zip(left, right))


def compare(expected, observed, label, absolute=0.0, relative=1e-12):
    """Arithmetic tolerances are for float roundoff, never flight agreement."""
    observed = float(observed)
    require(math.isfinite(expected) and math.isfinite(observed)
            and math.isclose(expected, observed, abs_tol=absolute, rel_tol=relative),
            f"{label}: reconstructed {expected:.17g}, archived {observed:.17g}")
    return abs(expected - observed)


def deceleration(force, along, mass):
    """Force on the body, GRF in N, projected onto the inertial flight tangent.

    Orbital braking is positive. The delta-v integral below instead uses
    signed acceleration, hence the opposite sign of the deceleration error.
    """
    require(math.isfinite(mass) and mass > 0, "Invalid spacecraft mass")
    compare(1, dot(along, along), "flight tangent norm")
    return -1e6 * dot(force, along) / mass


def check_inputs():
    """Anchor the audit to the plan digest recorded before the first run."""
    verified(ROOT / "plan.json", PLAN_SHA)
    plan = read(ROOT / "plan.json")
    require(plan["native_schedule"] == list(LENGTHS) and plan["burn_moves"] == 2574
            and plan["scored_moves"] == 3000 and plan["ranks"] == 6
            and plan["threads_per_rank"] == 1, "Unexpected campaign design")
    for path, key in ((ROOT / "flight.in", "deck_sha256"), (ROOT / "build.json", "build_sha256"),
            (REPO / "input/species.input", "species_sha256"),
            (REPO / "input/goce-flight/goce.bdf", "mesh_sha256"),
            (REPO / "input/goce-flight/flight-two-orbits-50-six-walls.in", "official_deck_sha256"),
            (ORBIT / "orbit-grid.json", "orbit_grid_sha256")):
        verified(path, plan[key])
    build = read(ROOT / "build.json")
    exe = Path(build["executable"])
    verified(exe, plan["executable_sha256"])
    require(build["injection_flux"] == "normal-drift" and build["rng"] == "mersenne-twister"
            and build["reference_particle_number"] == 500, "Wrong linked configuration")
    for group in ("source_sha256", "flux_overlay_sha256"):
        for path, digest in build[group].items():
            verified(exe.parent / path, digest)
    for path, digest in plan["geophysical_sources_sha256"].items():
        verified(Path(path), digest)
    grid = read(ORBIT / "orbit-grid.json")
    verified(ORBIT / "epochs.csv", grid["epoch_manifest_sha256"])
    verified(REDUCTION / "two-orbit-observations.csv", OBS_SHA)
    receipt = read(COMPARISON / "manifest.json")
    require(receipt["status"] == "DIAGNOSTIC_ONLY" and receipt["candidate_status"] == "SKIPPED"
            and receipt["candidate_epochs_evaluated"] == 0, "Unexpected comparison scope")
    for name, digest in receipt["inputs_sha256"].items():
        verified(Path(name), digest)
    for name, digest in receipt["outputs_sha256"].items():
        verified(COMPARISON / name, digest)
    return plan


def check_orbit(state, row):
    """Check the neutral co-rotation sign independently of the inertial tangent."""
    require(state["utc"] == row["utc"] and state["gps_s"] == row["gps_s"], "Epoch mismatch")
    compare(1002.152, state["mass_kg"], "archived mass in kg")
    rotation = state["grf_from_ecef"]
    for i, basis in enumerate(rotation):
        for j, other in enumerate(rotation):
            compare(float(i == j), dot(basis, other), "orthogonal rotation", 1e-12)
        compare(-dot(basis, state["ecef_velocity_m_s"]), state["flow_grf_m_s"][i],
                "gas velocity in GRF, m/s", 1e-10)
    a, b, c = rotation
    determinant = math.fsum(a[i] * (b[(i+1)%3] * c[(i+2)%3] - b[(i+2)%3] * c[(i+1)%3])
                            for i in range(3))
    compare(1, determinant, "proper rotation")
    require(state["along_grf"][0] > 0.99, "Unexpected flight direction in GRF")


def window(record, parts, state, index, maxima):
    """Return a force assembled from per-species momentum tallies in N.

    All ten records, including startup, are checked. Use precise sums to
    minimize sensitivity to the native MPI reduction order. Force closures
    use the native audit's 1e-14 N absolute and 1e-9 relative tolerances.
    """
    length = LENGTHS[index]
    for row in (record, parts):
        require(row["output_number"] == index and row["sample_length_iterations"] == length,
                "Window count or exposure changed")
    inputs, total = record["inflow"], record["total"]
    flow = state["flow_grf_m_s"]
    speed = math.sqrt(dot(flow, flow))
    for i in range(3):
        compare(flow[i], inputs["velocity_m_s"][i], "native flow in GRF, m/s")
    compare(speed, inputs["speed_m_s"], "speed in m/s")
    compare(state["msis_result"]["Tn"], inputs["temperature_k"], "neutral temperature in K")
    expected = {(k,) for k in SPECIES}
    gases, forces, splits = (unique(row["species"], ("name",), expected)
                             for row in (inputs, record, parts))
    for key, gas in gases.items():
        compare(state["species_number_density_m3"][key[0].split("_")[0]],
                gas["number_density_m-3"], "number density per cubic meter")
        require(gas["mass_kg"] > 0, "Invalid species mass")
    density = math.fsum(g["number_density_m-3"] * g["mass_kg"] for g in gases.values())
    compare(density, inputs["mass_density_kg_m-3"], "native mass density")
    compare(density, state["simulated_density_kg_m3"], "archived mass density", relative=1e-10)
    hits = sum(s["hits"] for s in forces.values())
    require(hits == total["hits"] == total["hit_counter"], "Species hit-count mismatch")
    force = []
    for axis in range(3):
        momentum = []
        for key, species in forces.items():
            split = splits[key]
            component = species["momentum_rate_sum_N"][axis] / length
            momentum.append(component)
            compare(component, species["force_N"][axis], "species momentum normalization", 1e-14, 1e-9)
            compare(component, split["normal_force_N"][axis] + split["tangential_force_N"][axis],
                    "species normal + tangential force", 1e-14, 1e-9)
        value = math.fsum(momentum)
        force.append(value)
        mismatch = compare(value, total["force_N"][axis], "native Cartesian closure", 1e-14, 1e-9)
        maxima["species_force_N"] = max(maxima["species_force_N"], mismatch)
        split = parts["total"]
        mismatch = compare(value, split["normal_force_N"][axis] + split["tangential_force_N"][axis],
                           "normal + tangential force", 1e-14, 1e-9)
        maxima["normal_plus_tangential_N"] = max(maxima["normal_plus_tangential_N"], mismatch)
    power = math.fsum(s["wall_translational_power_W"] for s in splits.values())
    compare(power, parts["total"]["wall_translational_power_W"], "wall translational power", 1e-10)
    compare(-power, parts["total"]["gas_translational_power_W"], "gas translational power", 1e-10)
    drag = dot(flow, force) / speed
    compare(drag, total["drag_N"], "gas-direction force in N", 1e-14, 1e-9)
    area = record["projected_area_m2"]
    require(area > 0, "Invalid projection")
    compare(drag / (0.5 * density * speed**2 * area), total["Cd"], "native Cd", 1e-14, 1e-9)
    return force, power, hits


def trajectory(job, plan, state, final, maxima):
    """Check every recorded native hash before reconstructing the W1–W3 pool."""
    case, wall = job["case"], job["wall"]
    path = ROOT / "jobs" / wall / case
    verified(path / "conditions.json", job["conditions_sha256"])
    conditions = read(path / "conditions.json")
    for key in ("utc", "mass_kg", "along_grf", "flow_grf_m_s", "msis_result",
                "species_number_density_m3", "grf_from_ecef"):
        require(conditions[key] == state[key], f"{case} {wall} changed {key}")
    result = read(path / "result.json")
    attempt = ROOT / result["attempt"]
    native = attempt / case
    plots = native / "PT/plots"
    require(result["status"] == "AUDITED" and result["plan_sha256"] == PLAN_SHA
            and result["job"] == job and attempt.parent == path, "Wrong run receipt")
    required = [native / name for name in ("amps.log", "command.json", "run.status", "goce.bdf")]
    required += [plots / name for name in ("force-history.jsonl", "force-components.jsonl",
                                            "force.json", "VolumeMesh.dat", "drag-coefficient-test.dat")]
    required.append(attempt / "launch.json")
    native_hashes = result["native_sha256"]
    require({str(p.relative_to(ROOT)) for p in required} == native_hashes.keys(), "Native hash roster")
    for name, digest in native_hashes.items():
        verified(ROOT / name, digest)
    require(native_hashes[str((native / "goce.bdf").relative_to(ROOT))] == plan["mesh_sha256"],
            "Native mesh changed")
    launch = read(attempt / "launch.json")
    command = read(native / "command.json")
    require(launch["rank_seeds"] == job["rank_seeds"] and launch["plan_sha256"] == PLAN_SHA
            and launch["executable_sha256"] == plan["executable_sha256"]
            and command == launch["command"] and command[-9:] == [
                "-n", "6", "../amps", "-i", str(ROOT / "flight.in"), "-case", case, "-wall", wall]
            and (native / "run.status").read_text().strip() == "0", "Invalid MPI receipt")
    text = (native / "amps.log").read_text()
    require("GOCE normal-flux injection enabled" in text, "Missing linked inflow evidence")
    resolved = re.findall(r"(?m)^resolved_sha256=([0-9a-f]{64})$", text)
    require(len(resolved) == 1 and all(f"species {name}: {ECHO[wall]}" in text for name in SPECIES),
            f"Unexpected resolved settings at {case} {wall}")
    history, components = ([json.loads(s) for s in (plots / name).read_text().splitlines()]
                           for name in ("force-history.jsonl", "force-components.jsonl"))
    require(len(history) == len(components) == len(LENGTHS)
            and history[-1] == read(plots / "force.json"), "Missing or inconsistent force record")
    scored = []
    for i, (record, parts) in enumerate(zip(history, components)):
        runtime = record["runtime_input"]
        wall_state = record["gas_surface_interaction"]
        require((runtime["case"], runtime["wall"], runtime["resolved_sha256"]) == (case, wall, resolved[0])
                and record["frame"] == FRAME and record["mpi_processes"] == 6
                and record["openmp_threads_per_process"] == 1
                and record["random_seed"]["run_seed"] == job["seed"]
                and wall_state["wall_temperature_k"] == 400
                and wall_state["model"] == {k: job["wall_settings"]["model"] for k in SPECIES},
                "Unexpected native job identity")
        pooled = window(record, parts, state, i, maxima)
        if i >= FIRST_SCORED:
            scored.append(pooled)
    mean_force = [math.fsum(row[0][i] for row in scored)/3 for i in range(3)]
    wall_power = math.fsum(row[1] for row in scored)/3
    hits = sum(row[2] for row in scored)
    require((final["sample_first_move"], final["sample_last_move"]) == ("2575", "5574")
            and final["force_frame"] == "GOCE body GRF" and state["utc"] == final["utc"] == job["utc"]
            and int(final["total_model_hits"]) == hits, "Wrong exported exposure")
    for axis, value in zip("xyz", mean_force):
        mismatch = compare(value, final[f"force_{axis}_N"], "mean Cartesian force", 1e-14, 1e-9)
        maxima["exported_force_N"] = max(maxima["exported_force_N"], mismatch)
    compare(wall_power, final["mean_wall_translational_power_W"], "mean wall power", 1e-10)
    compare(-wall_power, final["mean_gas_translational_power_W"], "mean gas power", 1e-10)
    return dict(case=case, wall=wall, utc=job["utc"], seed=job["seed"], model_hits=hits,
                force_x_N=mean_force[0], force_y_N=mean_force[1], force_z_N=mean_force[2],
                deceleration_um_s2=deceleration(mean_force, state["along_grf"], state["mass_kg"]),
                native_volume_mesh_sha256=native_hashes[str((plots / "VolumeMesh.dat").relative_to(ROOT))],
                receipt_sha256=sha(path / "result.json"))


def integrate(times, values):
    """Composite trapezoid over every adjacent UTC pair using signed intervals."""
    seconds = [(b-a).total_seconds() for a, b in zip(times, times[1:])]
    require(len(times) == len(values) and seconds and all(t > 0 for t in seconds), "Invalid UTC sequence")
    return math.fsum(dt * (p+q)/2 for dt, p, q in zip(seconds, values, values[1:]))


def compare_pairs(orbit, reconstructed, maxima):
    """Use two independent archived versions of the diagnostic CCD projections.

    Match each path to the observations by UTC and case ID. Integrals use the
    original (signed along-track) sign of the acceleration difference. The
    epoch residual is instead in the positive braking convention.
    """
    observed = table(REDUCTION / "two-orbit-observations.csv", ("case",), orbit)
    times = [datetime.fromisoformat(orbit[c,]["utc"]) for c in CASES]
    duration = (times[-1] - times[0]).total_seconds()
    require(all((b-a).total_seconds() == 217.547085 for a, b in zip(times, times[1:])),
            "Missing interval in the fixed two-revolution grid")
    detail = table(COMPARISON / "development-epochs.csv", ("wall", "pair", "case"),
                   ((w, p, c) for w in WALLS for p in PAIRS for c in CASES))
    summary = table(COMPARISON / "development-summary.csv", ("wall", "pair"),
                    ((w, p) for w in WALLS for p in PAIRS))
    metrics = []
    for wall in WALLS:
        for pair in PAIRS:
            differences = []
            for index, case in enumerate(CASES):
                row = detail[wall, pair, case]
                observed_row = observed[case,]
                require(row["utc"] == observed_row["utc"] == orbit[case,]["utc"]
                        and observed_row["status"] == "DIAGNOSTIC_ONLY", "Observation join")
                observed_decel = -float(observed_row[f"ccd_{pair}_signed_um_s2"])
                archived = -1e6 * float(orbit[case,][f"egg_pair_{pair[0]}_{pair[1]}_signed_along_m_s2"])
                compare(archived, observed_decel, "earlier observation projection", 1e-10)
                compare(observed_decel, row["raw_ccd_deceleration_um_s2"], "raw CCD")
                predicted = reconstructed[case, wall]["deceleration_um_s2"]
                delta = compare(predicted, row["model_deceleration_um_s2"], "deceleration", 1e-10)
                maxima["deceleration_um_s2"] = max(maxima["deceleration_um_s2"], delta)
                error = predicted - observed_decel
                differences.append(error)
                compare(error, row["residual_um_s2"], "deceleration error", 1e-10)
                require(observed_decel > 0, "Undefined relative residual on this development arc")
                compare(100*error/observed_decel, row["relative_error_percent"], "percent residual", 1e-9)
                before = times[max(index-1, 0)]
                after = times[min(index+1, len(times)-1)]
                compare((after-before).total_seconds()/2, row["integration_weight_s"], "UTC weight", 1e-9)
            signed = integrate(times, differences)
            metrics_row = dict(mean_residual_um_s2=signed/duration,
                mae_um_s2=integrate(times, [abs(e) for e in differences])/duration,
                rmse_um_s2=math.sqrt(integrate(times, [e*e for e in differences])/duration),
                integrated_signed_residual_m_s=-1e-6*signed)
            ref = summary[wall, pair]
            require(int(ref["epoch_count"]) == len(times), "Partial summary")
            compare(duration, ref["duration_s"], "elapsed seconds")
            for key, value in metrics_row.items():
                mismatch = compare(value, ref[key], key, 1e-12)
                maxima[key] = max(maxima[key], mismatch)
            metrics.append(dict(wall=wall, pair=pair, epoch_count=len(times), duration_s=duration, **metrics_row))
    return metrics


def audit(output):
    require(not output.exists(), f"Preserve the earlier audit at {output}")
    plan = check_inputs()
    grid = [(case, wall) for case in CASES for wall in WALLS]
    jobs = unique(plan["jobs"], ("case", "wall"), grid)
    forces = table(FINAL / "audited-model-forces.csv", ("case", "wall"), grid)
    orbit = table(ORBIT / "epochs.csv", ("case",), ((case,) for case in CASES))
    ledger = table(ROOT / "seed-ledger.csv", ("case", "wall", "rank"),
                   ((case, wall, str(rank)) for case, wall in grid for rank in range(6)))
    maxima = defaultdict(float)
    seeds, reconstructed = set(), {}
    for i, case in enumerate(CASES):
        ref = plan["original_state_inputs"][case]
        state_path = ORBIT / case / "conditions.json"
        verified(state_path, ref["sha256"])
        state = read(state_path)
        check_orbit(state, orbit[case,])
        for j, wall in enumerate(WALLS):
            job = jobs[case, wall]
            base = 2016400000 + 300*j + 6*i
            rank_ids = [int(ledger[case, wall, str(k)]["seed"]) for k in range(6)]
            require(base == job["seed"] and list(range(base, base+6)) == rank_ids == job["rank_seeds"]
                    and not seeds.intersection(rank_ids), "Repeated or incorrect rank seed")
            seeds.update(rank_ids)
            reconstructed[case, wall] = trajectory(job, plan, state, forces[case, wall], maxima)
    rows = list(reconstructed.values())
    meshes = {r["native_volume_mesh_sha256"] for r in rows}
    require(len(meshes) == 1, "Realized AMR meshes differ")
    metrics = compare_pairs(orbit, reconstructed, maxima)
    summary = dict(status="NATIVE_AND_DEVELOPMENT_ARITHMETIC_REPRODUCED",
        plan_sha256=PLAN_SHA, audit_sha256=sha(Path(__file__)), reduction_sha256=OBS_SHA,
        build_sha256=plan["build_sha256"], executable_sha256=plan["executable_sha256"],
        native_volume_mesh_sha256=next(iter(meshes)), cases=len(rows), distinct_rank_seeds=len(seeds),
        native_hashes_checked=len(rows)*10, native_windows=len(rows)*len(LENGTHS),
        scored_windows=len(rows)*(len(LENGTHS)-FIRST_SCORED),
        scored_model_hits=sum(r["model_hits"] for r in rows), comparison_rows=len(metrics)*len(CASES),
        summary_rows=len(metrics), max_absolute_difference=dict(maxima),
        production_sampling="OPEN", independent_flight_score="SKIPPED", candidate_epochs_evaluated=0)
    # Publish only complete cohorts. No CSV appears in the target directory
    # if a native hash, force decomposition or sign check fails.
    with tempfile.TemporaryDirectory(dir=output.parent) as staging:
        draft = Path(staging) / "audit"
        draft.mkdir()
        write(draft / "forces.csv", rows)
        write(draft / "metrics.csv", metrics)
        summary["outputs_sha256"] = {p.name: sha(p) for p in sorted(draft.glob("*.csv"))}
        (draft / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        draft.rename(output)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory in an existing writable parent")
    audit(parser.parse_args().output.resolve())
