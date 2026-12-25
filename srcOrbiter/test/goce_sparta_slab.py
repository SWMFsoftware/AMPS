#!/usr/bin/env python3
"""Cross-check AMPS and SPARTA on the archived pure-O V5 CLL slab."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np

import goce_drifting_slab as slab
from goce_slab_advanced import panel_force


CASE = "cll-s5-a45-o-pure"
SPECIES = "O_NRLMSIS"
SPARTA_KB = 1.380649e-23  # units si, SPARTA update.cpp at d45cd118e48c7
SPARTA_SOURCE_SHA256 = "08c2af312bc415cd9cf66e988b873843b778e32ae684de7fb8a8ec7e61133253"
# Cyclically permute axes and velocity together for the rotation control.
# At 1.0 padding a box spans 3 body widths instead of 2 at 0.5 padding.
# Use 18 rather than 12 cells per axis to hold physical cell width fixed.
ARMS = {"nominal": (0.5, 1, 12, (0, 1, 2)),
        "larger_box": (1.0, 1, 18, (0, 1, 2)),
        "half_step": (0.5, 2, 12, (0, 1, 2)),
        "rotate_axes": (0.5, 1, 12, (2, 0, 1))}
SEEDS = (122260081, 122260113, 122260157, 122260199)
CPUS = (6, 7, 8, 9)
BURN = 800
WINDOW = 400
WINDOWS = 5
FNUM = 2.0e11
COMPONENT_SE = 4.0
DRAG_SE = 1.96


def vec(values):
    return " ".join(f"{x:.17g}" for x in values)


def surface(triangles):
    """Serialize exactly the vertices and winding read by the AMPS case."""
    points, faces = {}, []
    for triangle in triangles:
        ids = [points.setdefault(tuple(p), len(points) + 1) for p in triangle]
        faces.append(" ".join(map(str, ids)))
    lines = ["Matched V5 verification slab in metres", "", f"{len(points)} points",
             f"{len(faces)} triangles", "", "Points", ""]
    lines.extend(f"{i} {vec(p)}" for p, i in points.items())
    lines.extend(("", "Triangles", ""))
    lines.extend(f"{i} {face}" for i, face in enumerate(faces, 1))
    return "\n".join(lines) + "\n"


def deck(state, seed, padding, subdivisions, cells, axes, lower, upper):
    span = upper - lower
    box = np.column_stack((lower-padding*span, upper+padding*span)).ravel()
    # Each SPARTA arm has the same physical burn and scoring durations.
    # CLL uses tangential energy accommodation in SPARTA. Its value
    # sigma*(2-sigma) is equivalent to AMPS tangential momentum sigma.
    dt = state["amps_dt_s"] / subdivisions
    sigma = state["cll_tangential_momentum_accommodation"]
    tangent_energy = sigma * (2-sigma)
    gas_k = state["gas_temperature_k"] * slab.KB / SPARTA_KB
    wall_k = state["wall_temperature_k"] * slab.KB / SPARTA_KB
    window = WINDOW * subdivisions
    velocity = np.asarray(state["velocity"])[list(axes)]
    return f"""# Collisionless common V5 slab control. No flight data.
seed {seed}
dimension 3
units si
boundary o o o
create_box {vec(box)}
create_grid {cells} {cells} {cells}
global fnum {FNUM:.17g}
species gas.species O
mixture incident O nrho {state['number_density_m3']:.17g} temp {gas_k:.17g} vstream {vec(velocity)}
read_surf surface.sparta
surf_collide kernel cll {wall_k:.17g} {state['cll_normal_energy_accommodation']:.17g} {tangent_energy:.17g} 0 0
surf_modify all collide kernel
fix inlet emit/face incident all
timestep {dt:.17g}
stats {window}
stats_style step cpu np nattempt ncoll nscoll
run {BURN*subdivisions}
compute tally surf all incident fx fy fz n
fix sampled ave/surf all 1 {window} {window} c_tally[*]
compute total reduce sum f_sampled[1] f_sampled[2] f_sampled[3] f_sampled[4]
fix output ave/time {window} 1 {window} c_total[1] c_total[2] c_total[3] c_total[4] file force-blocks.out
stats_style step cpu np nattempt ncoll nscoll c_total[1] c_total[2] c_total[3]
run {WINDOWS*window}
"""


def read_amps(amps, build, case=CASE):
    """Freeze the completed production-case native data, not summary percentages."""
    run = amps / case
    paths = {name: path for name, path in (
        ("native_force", run / "PT/plots/force.json"), ("input", run / "slab.in"),
        ("geometry", run / "goce.bdf"), ("plan", amps / "plan.json"),
        ("status", run / "run.status"), ("result", run / "result.json"),
        ("log", run / "run.log"), ("build_receipt", build))}
    plan = json.loads(paths["plan"].read_text())
    result = json.loads(paths["result"].read_text())
    native = json.loads(paths["native_force"].read_text())
    layout = plan["jobs"][case]
    receipt = json.loads(build.read_text())
    # Historical test results already identified the reference conditions
    # and production path. Retain those identities and reject extra gases.
    if paths["status"].read_text().strip() != "0" or result["oracle_force_status"] != "PASS":
        raise ValueError("Expected the completed, independently scored native CLL case")
    if (slab.digest(Path(receipt["executable"])) != receipt["executable_sha256"]
            or receipt["executable_sha256"] != layout["executable_sha256"]
            or slab.digest(build) != layout["build_receipt_sha256"]
            or slab.digest(paths["input"]) != layout["input_sha256"]):
        raise ValueError("Archived pure-oxygen executable, build, or input digest mismatch")
    values = native["species"]
    inflow = native["inflow"]
    gas, = inflow["species"]
    value, = values
    wall = native["gas_surface_interaction"]
    velocity = inflow["velocity_m_s"]
    mass = result["mass_kg"]
    reference_bdf, area, normal, triangles = slab.read_slab()
    if (paths["geometry"].read_text() != reference_bdf
            or gas["name"] != SPECIES or value["name"] != SPECIES
            or wall["model"] != {SPECIES: "cll"} or layout["velocity_m_s"] != velocity
            or result["native_velocity_m_s"] != velocity
            or mass != layout["effective_mass_kg"]
            or inflow["temperature_k"] != slab.GAS_K
            or wall["wall_temperature_k"] != slab.WALL_K):
        raise ValueError("Native slab geometry, atmosphere, species, or wall does not match V5")
    # Resolve the exact typed wall settings from its run deck and check
    # their native echo independently before preparing the external run.
    params = dict(line.strip().split(" = ", 1) for line in paths["input"].read_text().splitlines()
                  if " = " in line)
    coeff = {name: float(params[name]) for name in
             ("normal_energy_accommodation", "tangential_momentum_accommodation")}
    echoed = dict(line.split("=", 1) for line in (run / "PT/plots/drag-coefficient-test.dat").read_text().splitlines()
                  if "=" in line)
    if any(not math.isclose(float(echoed[f"species.{SPECIES}.{k}"]), v, rel_tol=6e-10)
           for k, v in coeff.items()):
        raise ValueError("Native CLL parameter echo disagrees with the archived deck")
    n = float(params["number_density_m-3"])
    speed = float(np.linalg.norm(velocity))
    q = 0.5 * n * mass * speed**2
    if n != slab.DENSITY or not math.isclose(n*mass, inflow["mass_density_kg_m-3"], rel_tol=2e-13):
        raise ValueError("Native dynamic pressure differs from prescribed state")
    reference = panel_force(np.array(velocity), area, normal, mass, "cll", coeff, order=128)
    return dict(
        velocity=velocity, gas_temperature_k=slab.GAS_K, wall_temperature_k=slab.WALL_K,
        number_density_m3=n, mass_kg=mass, dynamic_pressure_pa=q,
        amps_dt_s=result["native_dt_s"],
        cll_normal_energy_accommodation=coeff["normal_energy_accommodation"],
        cll_tangential_momentum_accommodation=coeff["tangential_momentum_accommodation"],
        analytic_reference_N=reference.tolist(), amps_force_N=value["force_N"],
        amps_component_se_N=value["sigma_force_N"], amps_drag_se_N=value["sigma_drag_N"],
        amps_hits=value["hits"], file_sha256={str(p.resolve()): slab.digest(p) for p in paths.values()},
    ), triangles


def prepare(amps, build, sparta, sparta_source, out):
    state, triangles = read_amps(amps, build)
    sparta = sparta.resolve()
    if slab.digest(sparta_source) != SPARTA_SOURCE_SHA256:
        raise ValueError("Expected the original pinned SPARTA source archive")
    out.mkdir(parents=True)
    jobs = {}
    for arm, (padding, subdivisions, cells, axes) in ARMS.items():
        rotated = triangles[:, :, list(axes)]
        text = surface(rotated)
        lower, upper = rotated.min(axis=(0, 1)), rotated.max(axis=(0, 1))
        for i, base in enumerate(SEEDS):
            name = f"{arm}-{i+1}"
            path = out / name
            path.mkdir()
            seed = base + 10000 * list(ARMS).index(arm)
            (path / "surface.sparta").write_text(text)
            (path / "gas.species").write_text(f"O 15.9994 {state['mass_kg']:.17g} 0 0 0 0 0 1 0\n")
            (path / "slab.sparta.in").write_text(
                deck(state, seed, padding, subdivisions, cells, axes, lower, upper))
            # A path still arriving from an initially empty box must have
            # |v| along the largest bulk-flow axis below the total domain
            # width divided by burn time. The Gaussian probability in
            # this interval is a reservoir bound, not a force correction.
            speed = np.asarray(state["velocity"])[list(axes)]
            axis = int(np.argmax(abs(speed)))
            box_span = (1+2*padding)*(upper-lower)
            max_speed = float(box_span[axis])/(BURN*state["amps_dt_s"])
            sigma = math.sqrt(slab.KB*state["gas_temperature_k"]/state["mass_kg"])
            mu = abs(speed[axis])
            pslow = 0.5*(math.erfc((mu-max_speed)/(math.sqrt(2)*sigma))
                         - math.erfc((mu+max_speed)/(math.sqrt(2)*sigma)))
            jobs[name] = dict(
                arm=arm, seed=seed, domain_padding_extent_fraction=padding, subdivisions=subdivisions,
                cells_per_axis=cells, domain_cell_widths_m=(box_span/cells).tolist(),
                sparta_axes_from_amps=list(axes), unrelaxed_reservoir_probability_upper=pslow,
                first_sample_step=BURN*subdivisions+1,
                block_steps=WINDOW*subdivisions, burn_steps=BURN*subdivisions,
                command=["taskset", "-c", str(CPUS[i]), str(sparta), "-in", "slab.sparta.in"],
                input_sha256={p.name: slab.digest(p) for p in sorted(path.iterdir())},
            )
    slab.write_json(out / "plan.json", dict(
        scope="Independent controlled convex slab benchmark. Archive GOCE table excluded.",
        source_sha256=SPARTA_SOURCE_SHA256, executable_sha256=slab.digest(sparta),
        runner_sha256=slab.digest(Path(__file__)), state=state, jobs=jobs,
        sparta_version="d45cd118e48c77190e32be8163a63e692d91a3e0",
        component_sigma_limit=COMPONENT_SE, drag_sigma_limit=DRAG_SE,
        normalization="F_mesh/(0.5*rho*U^2*1_m2). No pixel area used.",
    ))


def run(out):
    plan = json.loads((out / "plan.json").read_text())
    def lane(index):
        # Each lane owns one core, and runs its disjoint seed for each arm.
        for arm in ARMS:
            name = f"{arm}-{index+1}"
            path = out / name
            job = plan["jobs"][name]
            if (slab.digest(Path(job["command"][3])) != plan["executable_sha256"]
                    or slab.digest(Path(__file__)) != plan["runner_sha256"]
                    or any(slab.digest(path / file) != dg for file, dg in job["input_sha256"].items())):
                raise ValueError(f"Frozen input changed in {name}")
            with (path / "stdout.log").open("x") as log_handle:
                status = subprocess.run(job["command"], cwd=path, stdout=log_handle,
                                        stderr=subprocess.STDOUT).returncode
            (path / "run.status").write_text(f"{status}\n")
            if status != 0:
                raise RuntimeError(f"SPARTA failed in {name}")
    with ThreadPoolExecutor(max_workers=len(CPUS)) as pool:
        list(pool.map(lane, range(len(CPUS))))


def read_blocks(path, spec):
    values = np.loadtxt(path)
    # SPARTA writes a pre-sample zero row when fix ave/time is activated
    # on the output grid. Verify its timestamp and zero channels before
    # omitting it. Never discard any of the scored post-burn-in rows.
    if (values.shape == (WINDOWS+1, 5)
            and values[0, 0] == spec["burn_steps"] and (values[0, 1:] == 0).all()):
        values = values[1:]
    if values.shape != (WINDOWS, 5) or not np.isfinite(values).all():
        raise ValueError(f"Incomplete force blocks in {path}")
    expected = spec["burn_steps"] + spec["block_steps"]*np.arange(1, WINDOWS+1)
    if not np.array_equal(values[:, 0], expected) or (values[:, 4] <= 0).any():
        raise ValueError(f"Unexpected force-window steps or event counts in {path}")
    return values[:, 1:4], float(np.sum(values[:, 4]) * spec["block_steps"])


def report(out):
    plan = json.loads((out / "plan.json").read_text())
    state = plan["state"]
    q = state["dynamic_pressure_pa"]
    direction = np.array(state["velocity"])/np.linalg.norm(state["velocity"])
    arm_results, blocks, checksums = {}, [], {}
    arms = list(dict.fromkeys(spec["arm"] for spec in plan["jobs"].values()))
    for arm in arms:
        per_seed, total_hits, startup = [], 0.0, []
        for i in range(1, len(SEEDS)+1):
            name = f"{arm}-{i}"
            path = out / name
            if (path / "run.status").read_text().strip() != "0":
                raise ValueError(f"Unfinished run in {name}")
            spec = plan["jobs"][name]
            if any(slab.digest(path / file) != dg for file, dg in spec["input_sha256"].items()):
                raise ValueError(f"Frozen SPARTA input changed in {name}")
            for file in ("force-blocks.out", "stdout.log", "run.status"):
                checksums[f"{name}/{file}"] = slab.digest(path / file)
            forces, hits = read_blocks(path / "force-blocks.out", spec)
            forces = forces[:, np.argsort(spec.get("sparta_axes_from_amps", [0, 1, 2]))]
            stats = [line.split() for line in (path / "stdout.log").read_text().splitlines()]
            # With stats_style as prescribed, the only 6/9-field rows
            # starting with an integer step are native SPARTA statistics.
            stats = [r for r in stats if len(r) in (6, 9) and r[0].isdigit()]
            if not stats or any(float(r[3]) != 0 or float(r[4]) != 0 for r in stats):
                raise ValueError(f"Expect zero gas-gas collision attempts in {name}")
            coefficients = np.column_stack((forces, forces @ direction))/q
            for j, row in enumerate(coefficients, 1):
                blocks.append([arm, i, j, *row])
            per_seed.append(coefficients.mean(axis=0))
            startup.append(coefficients[0] - coefficients[-1])
            total_hits += hits
        per_seed, startup = map(np.asarray, (per_seed, startup))
        arm_results[arm] = dict(
            centre=per_seed.mean(axis=0), se=per_seed.std(axis=0, ddof=1)/math.sqrt(len(SEEDS)),
            first_minus_last_mean=startup.mean(axis=0),
            first_minus_last_se=startup.std(axis=0, ddof=1)/math.sqrt(len(SEEDS)),
            weightless_hits_from_block_means=total_hits, independent_replicates=len(SEEDS),
        )
    force = np.array(state["amps_force_N"])
    analytic = np.array(state["analytic_reference_N"])
    targets = {
        "AMPS": dict(centre=np.r_[force, force@direction]/q,
                     se=np.r_[state["amps_component_se_N"], state["amps_drag_se_N"]]/q),
        "analytical": dict(centre=np.r_[analytic, analytic@direction]/q, se=np.zeros(4)),
        **arm_results,
    }
    limits = np.array([plan["component_sigma_limit"]]*3+[plan["drag_sigma_limit"]])
    comparison = {}
    for key in ("AMPS", "analytical", *(arm for arm in arms if arm != "nominal")):
        first, second = (targets[x] for x in ("nominal", key))
        delta = first["centre"]-second["centre"]
        se = np.hypot(first["se"], second["se"])
        zd = delta/se
        comparison[key] = dict(difference=delta.tolist(), combined_se=se.tolist(), z=zd.tolist(),
                               gates=(abs(zd)<=limits).tolist())
    for key, target in targets.items():
        targets[key] = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in target.items()}
    with (out / "coefficient-blocks.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("arm", "replicate", "window", "Cx", "Cy", "Cz", "Cd"))
        writer.writerows(blocks)
    ok = all(all(data["gates"]) for data in comparison.values())
    slab.write_json(out / "comparison.json", dict(
        status="PASS" if ok else "FAIL", targets=targets,
        contrast_nominal_minus=comparison, scored_outputs_sha256=checksums,
        analysis_sha256=slab.digest(Path(__file__)), normalization=plan["normalization"],
        native_amps_hits=state["amps_hits"],
    ))
    return 0 if ok else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("plan")
    for name in ("amps", "build", "sparta", "sparta_source", "out"):
        command.add_argument(name, type=Path)
    for method in ("run", "report"):
        commands.add_parser(method).add_argument("out", type=Path)
    args = parser.parse_args()
    if args.command == "plan":
        prepare(args.amps, args.build, args.sparta, args.sparta_source, args.out)
    elif args.command == "run":
        run(args.out)
    else:
        raise SystemExit(report(args.out))
