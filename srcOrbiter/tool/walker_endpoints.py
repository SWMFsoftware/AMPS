#!/usr/bin/env python3
"""Generate, execute and mix AMPS clean and covered Walker CLL endpoints.

Use an NRLMSISE-00 reference state, documented substrate mass and explicit
mesh-frame velocity. The executable must be the seeded collisionless Orbiter
drag test, configured with model-data-path=. and exactly the nonzero reference
species. The resulting mixture is a spacecraft-level drag calculation. The
AMPS runs evaluate the two CLL endpoints on the supplied mesh.

`prepare` writes a schema 2 input, a common plan and two copies of the mesh.
`run` launches the two walls on separate seed intervals and audits the force
records before writing mixed-drag.json. For a job dispatched by a batch
launcher, run AMPS with `-i ../walker.in -wall WALL` in each endpoint folder,
save the solver exit code in `run.status`, and invoke `mix`. Both paths
check the input echo against the source-derived accommodation coefficients.
The input state must contain all six reference gases. Only exactly zero
densities are omitted from the AMPS deck.

The Walker source interpolates drag coefficients at fixed reference area
and inflow. This workflow also reports the equivalent force and drag area
from that scalar interpolation. The reported sampling error assumes
independent histories and fixed coverage. Repeated impacts may correlate
within a history, so the estimate needs independent-seed checks for a
concave spacecraft. SESAM's bulk accommodation is computed separately by
oxygen_coverage.py.
"""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

from oxygen_coverage import ReferenceState, evaluate, mix_drag_area_m2


WALLS = ("clean", "covered")
MODELS = ("walker-rsm-cll", "walker-mehta-cll")
PLAN_SCHEMA = "amps-orbiter-walker-endpoints/1"
MAX_SEED = 2_147_483_647


def digest(path):
    with path.open("rb") as source:
        result = sha256()
        for block in iter(lambda: source.read(1024 * 1024), b""):
            result.update(block)
        return result.hexdigest()


def write_json(path, result):
    contents = json.dumps(result, indent=2, allow_nan=False) + "\n"
    with path.open("x") as stream:
        stream.write(contents)


def close(actual, expected, description, *, rtol=1e-12, atol=0):
    if (not math.isfinite(actual) or not math.isfinite(expected)
            or not math.isclose(actual, expected, rel_tol=rtol, abs_tol=atol)):
        raise ValueError(f"{description} differs from the endpoint setup: {actual} vs {expected}")


def endpoint_parameters(reference, state):
    """Expand the RSM common coefficient or the Mehta species coefficients."""
    parameters = {wall: {} for wall in WALLS}
    for gas, density in state.number_density_m3.items():
        if density == 0:
            continue
        # Orbiter requires positive density for every compiled species.
        # Omitting an exactly zero species leaves the physical mixture intact.
        value = reference["endpoints"]["mixture" if reference["model"] == "walker-rsm-cll" else gas]
        for wall in WALLS:
            parameters[wall][gas.upper() + "_NRLMSIS"] = {
                "normal_energy_accommodation": value[wall + "_normal_energy_accommodation"],
                "tangential_momentum_accommodation": value["tangential_momentum_accommodation"],
            }
    return parameters


def render_deck(plan):
    """Write one common inflow and two complete CLL blocks for D3."""
    state = plan["reference_state"]
    text = ["#begin application: orbiter", "  schema = 2", "  #begin run",
            f"    iterations = {plan['iterations']}",
            f"    required_mpi_ranks = {plan['ranks']}",
            f"    seed = {plan['seeds']['clean']}", "  #end run",
            "  #begin time_step",
            f"    characteristic_speed_m_s = {plan['characteristic_speed_m_s']:.17g}",
            "  #end time_step", "  #begin upstream",
            "    velocity_m_s = " + ", ".join(f"{v:.17g}" for v in plan["velocity_m_s"]),
            f"    temperature_k = {state['neutral_temperature_k']:.17g}"]
    for gas, density in plan["density_m3"].items():
        text.extend((f"    #begin species: {gas}", f"      number_density_m-3 = {density:.17g}",
                     "    #end species"))
    text.append("  #end upstream")
    for wall in WALLS:
        text.extend((f"  #begin wall: {wall}",
                     f"    seed_offset = {plan['seeds'][wall] - plan['seeds']['clean']}",
                     "    #begin physics: gas_surface_interaction", "      model = cll",
                     f"      wall_temperature_k = {plan['wall_temperature_k']:.17g}"))
        for gas, values in plan["parameters"][wall].items():
            text.append(f"      #begin species: {gas}")
            text.extend(f"        {key} = {value:.17g}" for key, value in values.items())
            text.append("      #end species")
        text.extend(("    #end physics", "  #end wall"))
    text.append("#end application")
    return "\n".join(text) + "\n"


def prepare(args):
    """Freeze the state, endpoint settings and artifacts needed by both runs."""
    if args.model not in MODELS:
        raise ValueError("The endpoint runner accepts the Walker CLL prescriptions")
    state_data = json.loads(args.reference_state.read_text())
    state = ReferenceState(**state_data)
    reference = evaluate(args.model, state, args.isotherm)
    if (not all(math.isfinite(v) for v in args.velocity_m_s)
            or not all(math.isfinite(v) and v > 0 for v in (
                state.relative_speed_m_s, args.characteristic_speed_m_s, args.wall_temperature_k))
            or args.iterations < 1 or args.ranks < 1 or args.seed < 1
            or args.seed + 2 * args.ranks - 1 > MAX_SEED):
        raise ValueError("Invalid velocity, temperatures, iterations, rank count or reserved seeds")
    close(math.sqrt(math.fsum(v*v for v in args.velocity_m_s)), state.relative_speed_m_s,
          "Mesh-frame flow speed")
    if not args.provenance.strip():
        raise ValueError("Describe the provenance and scope of the material and inflow state")
    plan = {
        "schema": PLAN_SCHEMA,
        "provenance": args.provenance,
        "reference_state": state_data,
        "reference_state_sha256": digest(args.reference_state),
        "reference": reference,
        "parameters": endpoint_parameters(reference, state),
        "density_m3": {gas.upper() + "_NRLMSIS": n
                       for gas, n in state.number_density_m3.items() if n > 0},
        "velocity_m_s": args.velocity_m_s,
        "wall_temperature_k": args.wall_temperature_k,
        "characteristic_speed_m_s": args.characteristic_speed_m_s,
        "iterations": args.iterations,
        "ranks": args.ranks,
        "seeds": {"clean": args.seed, "covered": args.seed + args.ranks},
        "executable": str(args.executable.resolve(strict=True)),
        "executable_sha256": digest(args.executable),
        "mesh_sha256": digest(args.mesh),
    }
    args.directory.mkdir()
    deck = args.directory / "walker.in"
    deck.write_text(render_deck(plan))
    plan["deck_sha256"] = digest(deck)
    for wall in WALLS:
        case_dir = args.directory / wall
        case_dir.mkdir()
        shutil.copyfile(args.mesh, case_dir / "goce.bdf")
    write_json(args.directory / "plan.json", plan)


def load_plan(directory):
    plan = json.loads((directory / "plan.json").read_text())
    deck = directory / "walker.in"
    if (plan["schema"] != PLAN_SCHEMA or digest(deck) != plan["deck_sha256"]
            or deck.read_text() != render_deck(plan)
            or digest(Path(plan["executable"])) != plan["executable_sha256"]
            or any(digest(directory / wall / "goce.bdf") != plan["mesh_sha256"] for wall in WALLS)):
        raise ValueError("Modified or unsupported Walker plan, deck, executable or endpoint mesh")
    # Recompute physics from the frozen state instead of accepting a manually
    # entered coverage weight or accommodation coefficient in the plan.
    state = ReferenceState(**plan["reference_state"])
    reference = evaluate(plan["reference"]["model"], state, plan["reference"]["isotherm"])
    expected_density = {gas.upper() + "_NRLMSIS": n
                        for gas, n in state.number_density_m3.items() if n > 0}
    if (reference["model"] not in MODELS
            or reference != plan["reference"]
            or endpoint_parameters(reference, state) != plan["parameters"]
            or plan["density_m3"] != expected_density):
        raise ValueError("Walker coefficients or coverage differ from the literature calculation")
    if (type(plan["ranks"]) is not int or plan["ranks"] < 1
            or any(type(plan["seeds"][wall]) is not int for wall in WALLS)
            or plan["seeds"]["clean"] < 1
            or plan["seeds"]["covered"] != plan["seeds"]["clean"] + plan["ranks"]
            or plan["seeds"]["covered"] + plan["ranks"] - 1 > MAX_SEED):
        raise ValueError("Endpoint rank seeds overlap or fall outside the supported range")
    return plan


def run(directory, plan):
    """Run each endpoint exactly once in its own directory using pinned seeds."""
    for wall in WALLS:
        path = directory / wall
        status_file = path / "run.status"
        if status_file.exists():
            read_endpoint(directory, plan, wall)
            continue
        command = ["mpiexec", "-n", str(plan["ranks"]), plan["executable"],
                   "-i", "../walker.in", "-wall", wall]
        with (path / "solver.log").open("x") as log:
            log.write(" ".join(command) + "\n")
            log.flush()
            completed = subprocess.run(command, cwd=path, stdout=log, stderr=subprocess.STDOUT,
                                       env=dict(os.environ, OMP_NUM_THREADS="1"))
        with status_file.open("x") as status:
            status.write(f"{completed.returncode}\n")
        completed.check_returncode()


def read_endpoint(directory, plan, wall):
    path = directory / wall
    if (path / "run.status").read_text().strip() != "0":
        raise ValueError(f"{wall} endpoint did not complete successfully")
    plots = path / "PT" / "plots"
    sample_path = plots / "force.json"
    record = json.loads(sample_path.read_text())
    echo_path = plots / "drag-coefficient-test.dat"
    settings = {}
    for line in echo_path.read_text().splitlines():
        if line and not line.startswith("#"):
            key, value = line.split("=", 1)
            if key in settings:
                raise ValueError(f"Duplicate {wall} endpoint echo field {key}")
            settings[key] = value
    if (record["schema"] != "amps-orbiter-force-record/1"
            or record["mpi_processes"] != plan["ranks"]
            or record["openmp_threads_per_process"] != 1
            or record["runtime_input"]["wall"] != wall
            or record["runtime_input"]["case"] != ""
            or (path / record["runtime_input"]["path"]).resolve() != (directory / "walker.in").resolve()
            or record["runtime_input"]["resolved_sha256"] != settings["resolved_sha256"]
            or len(settings["resolved_sha256"]) != 64
            or record["random_seed"]["run_seed"] != plan["seeds"][wall]
            or settings["wall"] != wall
            or int(settings["seed"]) != plan["seeds"][wall]
            or int(settings["iterations"]) != plan["iterations"]
            or int(settings["sample_length"]) != record["sample_length_iterations"]
            or record["sample_length_iterations"] <= 0
            or record["gas_surface_interaction"]["model"] != dict.fromkeys(plan["density_m3"], "cll")):
        raise ValueError(f"{wall} force record does not match the completed endpoint")
    if record["total"]["hits"] <= 0:
        raise ValueError(f"{wall} force sample recorded zero impacts. The inflow must reach the body before sampling.")
    close(float(settings["characteristic_speed_m_s"]), plan["characteristic_speed_m_s"],
          f"{wall} echoed time-step speed", rtol=6e-10)
    close(record["gas_surface_interaction"]["wall_temperature_k"], plan["wall_temperature_k"],
          f"{wall} wall temperature")
    for gas, parameters in plan["parameters"][wall].items():
        for key, value in parameters.items():
            close(float(settings[f"species.{gas}.{key}"]), value, f"{wall} {gas} {key}", rtol=6e-10)
    inflow = record["inflow"]
    if inflow["velocity_m_s"] != plan["velocity_m_s"]:
        raise ValueError(f"{wall} force record has a different incident velocity")
    close(inflow["temperature_k"], plan["reference_state"]["neutral_temperature_k"],
          f"{wall} neutral temperature")
    close(inflow["speed_m_s"], plan["reference_state"]["relative_speed_m_s"],
          f"{wall} relative speed")
    densities = {gas["name"]: gas["number_density_m-3"] for gas in inflow["species"]}
    if densities != plan["density_m3"] or len(densities) != len(inflow["species"]):
        raise ValueError(f"{wall} force record has a different gas mixture")
    rho = inflow["mass_density_kg_m-3"]
    if any(gas["mass_kg"] <= 0 for gas in inflow["species"]):
        raise ValueError(f"{wall} has invalid particle mass")
    close(rho, math.fsum(gas["mass_kg"] * densities[gas["name"]] for gas in inflow["species"]),
          f"{wall} mass density")
    q = 0.5 * rho * inflow["speed_m_s"]**2
    total = record["total"]
    if (q <= 0 or record["projected_area_m2"] <= 0 or total["drag_N"] < 0 or total["sigma_drag_N"] < 0
            or len(total["force_N"]) != 3):
        raise ValueError(f"{wall} has invalid force, area, uncertainty or dynamic pressure")
    close(math.fsum(u*f for u, f in zip(inflow["velocity_m_s"], total["force_N"])) / inflow["speed_m_s"],
          total["drag_N"], f"{wall} force projection")
    close(total["drag_N"], total["Cd"] * q * record["projected_area_m2"], f"{wall} drag normalization")
    return {
        "force_N": total["force_N"], "drag_N": total["drag_N"], "drag_area_m2": total["drag_N"] / q,
        "dynamic_pressure_pa": q, "projected_area_m2": record["projected_area_m2"],
        "independent_hit_drag_sigma_N": total["sigma_drag_N"],
        "inflow": inflow, "sample_length": record["sample_length_iterations"],
        "sample_number": record["output_number"], "frame": record["frame"],
        "resolved_sha256": record["runtime_input"]["resolved_sha256"],
        "force_sha256": digest(sample_path), "input_echo_sha256": digest(echo_path),
    }


def mix(clean, covered, theta):
    """Apply Walker's complete-body drag interpolation at fixed flow."""
    for key in ("inflow", "dynamic_pressure_pa", "projected_area_m2", "sample_length",
                "sample_number", "frame"):
        if clean[key] != covered[key]:
            raise ValueError(f"Clean and covered endpoints differ in {key}")
    q = clean["dynamic_pressure_pa"]
    area = mix_drag_area_m2(clean["drag_area_m2"], covered["drag_area_m2"], theta)
    # Walker's prescription applies to the drag scalar. Report only a
    # sampling estimate under independent endpoints and independent hits.
    sigma = math.hypot((1 - theta)*clean["independent_hit_drag_sigma_N"],
                       theta*covered["independent_hit_drag_sigma_N"])
    return {"covered_fraction": theta, "drag_area_m2": area, "drag_N": area*q,
            "Cd": area / clean["projected_area_m2"],
            "independent_hit_drag_area_sigma_m2": sigma/q,
            "independent_hit_drag_sigma_N": sigma}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("prepare", help="Create the paired endpoint deck and receipt")
    p.add_argument("reference_state", type=Path, help="JSON fields matching ReferenceState")
    p.add_argument("mesh", type=Path, help="BDF mesh for the isolated goce-flight build")
    p.add_argument("executable", type=Path, help="Collisionless Orbiter drag-test executable")
    p.add_argument("directory", type=Path, help="Fresh endpoint job directory")
    p.add_argument("--provenance", required=True, help="Material and inflow source and study scope")
    p.add_argument("--model", choices=MODELS, default=MODELS[0])
    p.add_argument("--isotherm", choices=("langmuir", "freundlich"), default="langmuir")
    for name in ("iterations", "ranks", "seed"):
        p.add_argument("--" + name, type=int, required=True)
    p.add_argument("--velocity-m-s", type=float, nargs=3, required=True)
    p.add_argument("--characteristic-speed-m-s", type=float, required=True)
    p.add_argument("--wall-temperature-k", type=float, required=True)
    for action in ("run", "mix"):
        commands.add_parser(action).add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "prepare":
            prepare(args)
        else:
            plan = load_plan(args.directory)
            if args.command == "run":
                run(args.directory, plan)
            rows = {wall: read_endpoint(args.directory, plan, wall) for wall in WALLS}
            interpolation = mix(rows["clean"], rows["covered"], plan["reference"]["covered_fraction"])
            write_json(args.directory / "mixed-drag.json", {
                "schema": PLAN_SCHEMA, "model": plan["reference"]["model"],
                "isotherm": plan["reference"]["isotherm"], "provenance": plan["provenance"],
                "scope": "AMPS complete-body Walker CLL drag interpolation on the supplied mesh",
                "plan_sha256": digest(args.directory / "plan.json"),
                "mesh_sha256": plan["mesh_sha256"], "executable_sha256": plan["executable_sha256"],
                "endpoint_forces": rows, "interpolated_drag": interpolation,
            })
    except (OSError, ValueError, TypeError, KeyError, OverflowError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
