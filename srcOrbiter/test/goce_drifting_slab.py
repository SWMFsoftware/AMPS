#!/usr/bin/env python3
"""Compare the production collisionless mover with the analytical slab force.

The tested geometry is the closed plate.mail from the original V2 plan.
The binary expects a file called goce.bdf in each run directory. The deck
uses known laboratory-style inputs. It is not a model of GOCE flight flow.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
PLATE = ROOT / "srcOrbiter/test/flat-plate/plate.mail"
SPECIES = ROOT / "input/species.input"
CONSTANTS = ROOT / "src/general/constants.h"
KB = 1.3806503e-23  # J/K, AMPS constants.h
GAS_K = 293.0
WALL_K = 300.0
DENSITY = 1.0e14  # molecules per m^3 of each species in the test reservoir
WINDOWS = (25, 50, 100, 200)
# NRLMSIS numerical molar masses used in the pinned species.input, g/mol.
MOLAR_MASS = dict(N2=28.0134, O2=31.9988, O=15.9994, HE=4.0, H=1.0, AR=39.948, N=14.0067)
MASS = {f"{name}_NRLMSIS": value / (1e3 * 6.02214076e23) for name, value in MOLAR_MASS.items()}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def read_slab():
    """Check the supplied rectangular solid before using its convex-panel oracle."""
    first, *body = PLATE.read_text().splitlines()
    vertices, faces = map(int, first.split())
    if (vertices, faces, len(body)) != (8, 12, 20):
        raise ValueError("Expected the eight-node, twelve-triangle slab")
    # Encode the existing mesh in the fixed large-field NASTRAN syntax.
    # Round once here to what the GRID fields can represent. The oracle and
    # AMPS then see the same physical vertices in metres, without rescaling.
    coords = [[f"{float(value):.11g}" for value in row.split()] for row in body[:vertices]]
    xyz = np.array(coords, dtype=float)
    indices = np.array([list(map(int, row.split())) for row in body[vertices:]])
    tri = xyz[indices - 1]
    cross = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    areas = np.linalg.norm(cross, axis=1) / 2
    normals = cross / (2 * areas[:, None])
    if np.any(areas <= 0) or np.any(np.einsum("fij,fj->fi", xyz[None, :, :] - tri[:, :1], normals) > 1e-10):
        raise ValueError("Slab triangles do not bound an outward-wound convex solid")
    cards = ["$ plate.mail in metre units. Geometry of this analytical control only."]
    for index, (x, y, z) in enumerate(coords, 1):
        if max(map(len, (x, y, z))) > 16:
            raise ValueError("GRID field overflow")
        cards.extend((f"GRID*   {index:<16}{0:<16}{x:<16}{y:<16}", f"*       {z:<16}"))
    for index, (a, b, c) in enumerate(indices, 1):
        cards.append(f"CTRIA3  {index:<8}{1:<8}{a:<8}{b:<8}{c:<8}")
    return "\n".join(cards) + "\n", areas, normals, tri


def incoming_moments(inward_drift, thermal_std):
    """First and second positive-part moments of the incoming 1-D Gaussian."""
    a = inward_drift / thermal_std
    eta = math.erfc(-a / math.sqrt(2)) / 2
    phi = math.exp(-a * a / 2) / math.sqrt(2 * math.pi)
    return (inward_drift * eta + thermal_std * phi,
            (inward_drift**2 + thermal_std**2) * eta + inward_drift * thermal_std * phi)


def panel_force(velocity, area, normal, mass, law):
    """Sum the Schaaf–Chambre incident momentum flux over the convex slab.

    Specular reflection reverses the incident normal velocity, giving two
    incident normal momenta per hit and zero shear. For fully diffuse
    reflection the wall emits a flux-weighted Maxwellian with the positive
    mean sqrt(pi k T_wall/(2m)) and zero mean tangent velocity. Because the
    geometry is convex and the outgoing velocity points outward, there is
    neither shielding nor a later collision. No shadow correction is used.
    """
    parts = []
    for face_area, n in zip(area, normal):
        un = float(velocity @ n)
        flux, mom = incoming_moments(-un, math.sqrt(KB * GAS_K / mass))
        if law == "specular":
            f = -2 * mom * n
        elif law == "diffuse":
            vn_out = math.sqrt(math.pi * KB * WALL_K / (2 * mass))
            f = -(mom + flux * vn_out) * n + flux * (velocity - un * n)
        else:
            raise ValueError(f"Unsupported V2 slab law {law}")
        parts.append(mass * DENSITY * face_area * f)
    return np.sum(parts, axis=0)


def make_deck(case, seed, velocity, wall):
    species = "".join(f"    #begin species: {s}\n      number_density_m-3 = {DENSITY:.17g}\n    #end species\n" for s in MASS)
    # Four full AMPS windows are planned, with the first 175 samples excluded
    # from the last window. This is fixed for all states before any force is read.
    return f"""#begin application: orbiter
  schema = 1
  #begin upstream
    velocity_m_s = {', '.join(format(v, '.17g') for v in velocity)}
    temperature_k = {GAS_K:.17g}
{species}  #end upstream
  #begin time_step
    characteristic_speed_m_s = 8000
  #end time_step
  #begin physics: gas_surface_interaction
    model = {wall}
    wall_temperature_k = {WALL_K:.17g}
  #end physics
  #begin case: {case}
    #begin run
      seed = {seed}
      iterations = {sum(WINDOWS) - 2}
    #end run
  #end case
#end application
"""


def prepare(output, receipt, ranks):
    build = json.loads(receipt.read_text())
    if build.get("injection_flux") != "normal-drift" or build.get("rng") != "mersenne-twister":
        raise ValueError("Use an audited corrected-injection Mersenne Twister build receipt")
    exe = Path(build["executable"])
    if digest(exe) != build["executable_sha256"] or digest(SPECIES) != build["species_sha256"]:
        raise ValueError("Build executable or species input fails the recorded SHA-256 check")
    bdf, areas, normals, tri = read_slab()
    ram = -normals[0]
    tangent = tri[0, 1] - tri[0, 0]
    tangent /= np.linalg.norm(tangent)
    thermal = math.sqrt(2 * KB * GAS_K / MASS["O_NRLMSIS"])
    output.mkdir(parents=True)
    shutil.copyfile(receipt, output / "build.json")
    (output / "slab.bdf").write_text(bdf)
    cases = {}
    for ratio in (2, 5, 10):
        for angle in (0, 45, 75, 85):
            theta = math.radians(angle)
            velocity = ratio * thermal * (math.cos(theta) * ram + math.sin(theta) * tangent)
            direction = velocity / np.linalg.norm(velocity)
            silhouette = float(np.sum(areas * np.maximum(-normals @ direction, 0)))
            for wall in ("specular", "diffuse"):
                case = f"{wall}-s{ratio}-a{angle:02}"
                seed = 1733000000 + len(cases) * 100
                ref = {s: panel_force(velocity, areas, normals, m, wall) for s, m in MASS.items()}
                ref["total"] = np.sum(list(ref.values()), axis=0)
                command = ["mpiexec", "-n", str(ranks), str(exe), "-i", "slab.in", "-case", case]
                work = output / case
                work.mkdir()
                shutil.copyfile(output / "slab.bdf", work / "goce.bdf")
                (work / "slab.in").write_text(make_deck(case, seed, velocity, wall))
                cases[case] = dict(wall=wall, seed=seed, command=command, velocity_m_s=velocity.tolist(),
                                   oxygen_speed_ratio=ratio, incidence_deg=angle, projected_area_m2=silhouette,
                                   input_sha256=digest(work / "slab.in"),
                                   reference_force_N={s: vec.tolist() for s, vec in ref.items()})
    plan = dict(ranks=ranks, windows=WINDOWS, source_revision=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), script_sha256=digest(Path(__file__)),
                build_receipt_sha256=digest(receipt), mesh_source_sha256=digest(PLATE),
                mesh_sha256=digest(output / "slab.bdf"), constants_source_sha256=digest(CONSTANTS), cases=cases,
                component_sigma_limit=4.0, drag_sigma_limit=1.959963984540054)
    write_json(output / "plan.json", plan)


def audit(work, case, spec, plan):
    """Reject mismatched provenance and incomplete samples before scoring."""
    path = work / "PT/plots"
    history = [json.loads(row) for row in (path / "force-history.jsonl").read_text().splitlines()]
    final = json.loads((path / "force.json").read_text())
    score_index = len(plan["windows"]) - 1
    if (list(plan["windows"]) != [r["sample_length_iterations"] for r in history[:score_index + 1]]
            or history[-1] != final):
        raise ValueError("Missing or inconsistent final sample window")
    # The old request of 375 ran past the prescribed 200-slot window because
    # the runtime exits at the first output strictly beyond that iteration.
    # Preserve the full native history and score the originally planned window.
    force = history[score_index]
    if (force["runtime_input"]["case"] != case or force["mpi_processes"] != plan["ranks"]
            or force["openmp_threads_per_process"] != 1 or force["random_seed"]["run_seed"] != spec["seed"]):
        raise ValueError("Runtime case, rank count, thread count or seed differs from the plan")
    inflow = force["inflow"]
    wall = force["gas_surface_interaction"]
    species = {entry["name"]: entry for entry in inflow["species"]}
    velocity = np.array(spec["velocity_m_s"])
    if (not np.allclose(velocity, inflow["velocity_m_s"], rtol=1e-13, atol=0)
            or inflow["temperature_k"] != GAS_K or wall["wall_temperature_k"] != WALL_K
            or species.keys() != MASS.keys() or wall["model"] != dict.fromkeys(MASS, spec["wall"])
            or any(row["number_density_m-3"] != DENSITY or not math.isclose(row["mass_kg"], MASS[s], rel_tol=1e-13)
                   for s, row in species.items())):
        raise ValueError("Recorded incoming flow or wall differs from the plan")
    echo = dict(row.split("=", 1) for row in (path / "drag-coefficient-test.dat").read_text().splitlines() if "=" in row)
    if not math.isclose(float(echo["boltzmann_constant"]), KB, rel_tol=1e-10):
        raise ValueError("Different Boltzmann constant in the build and oracle")
    rows = {row["name"]: row for row in force["species"]}
    rows["total"] = force["total"]
    if rows.keys() != spec["reference_force_N"].keys():
        raise ValueError("Force record contains different species")
    direction = velocity / np.linalg.norm(velocity)
    coeff_area = 2 / (inflow["mass_density_kg_m-3"] * float(velocity @ velocity))
    result = {}
    for name, row in rows.items():
        oracle = np.array(spec["reference_force_N"][name])
        measured = np.array(row["force_N"])
        sigma = np.array(row["sigma_force_N"])
        sigma_drag = row["sigma_drag_N"]
        if np.any(sigma <= 0) or sigma_drag <= 0:
            raise ValueError(f"Nonpositive sampled uncertainty for {name}")
        dz = (measured - oracle) / sigma
        drag_ref = float(oracle @ direction)
        drag_z = (row["drag_N"] - drag_ref) / sigma_drag
        accepted = np.max(np.abs(dz)) <= plan["component_sigma_limit"] and abs(drag_z) <= plan["drag_sigma_limit"]
        result[name] = dict(status="PASS" if accepted else "FAIL", force_N=measured.tolist(), hits=row["hits"],
                            force_residual_sigma=dz.tolist(), drag_residual_sigma=drag_z,
                            drag_N=row["drag_N"], drag_sigma_N=sigma_drag, drag_reference_N=drag_ref)
        if name == "total":
            result[name].update(cd_area_m2=coeff_area * row["drag_N"], cd_area_reference_m2=coeff_area * drag_ref,
                                cd_area_sigma_m2=coeff_area * sigma_drag)
    # The mixture total and the O contribution are prespecified V2 tests.
    # Other species are useful diagnostics and are not additional gates.
    final = "PASS" if all(result[s]["status"] == "PASS" for s in ("total", "O_NRLMSIS")) else "FAIL"
    return dict(status=final, sample_length_iterations=force["sample_length_iterations"],
                native_history_windows=[row["sample_length_iterations"] for row in history],
                area_model_m2=force["projected_area_m2"], area_exact_m2=spec["projected_area_m2"], species=result)


def run(output, jobs):
    plan = json.loads((output / "plan.json").read_text())
    build = json.loads((output / "build.json").read_text())
    if (digest(Path(build["executable"])) != build["executable_sha256"]
            or digest(Path(__file__)) != plan["script_sha256"]):
        raise ValueError("Executable or driver changed after the plan was prepared")

    def execute(entry):
        case, spec = entry
        work = output / case
        code = None
        try:
            if (digest(work / "slab.in") != spec["input_sha256"]
                    or digest(work / "goce.bdf") != plan["mesh_sha256"]):
                raise ValueError("Run mesh or deck changed after the oracle was frozen")
            with (work / "run.log").open("x") as log:
                code = subprocess.run(spec["command"], env=dict(os.environ, OMP_NUM_THREADS="1"), cwd=work,
                                      stdout=log, stderr=subprocess.STDOUT, check=False).returncode
            (work / "run.status").write_text(f"{code}\n")
            if code != 0:
                raise ValueError("AMPS execution failed")
            result = audit(work, case, spec, plan)
        except (OSError, ValueError, KeyError, IndexError) as exc:
            result = dict(status="ERROR", exit_status=code, reason=str(exc))
        write_json(work / "result.json", result)
        print(f"{case} {result['status']}", flush=True)
        return case, result

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        results = dict(pool.map(execute, plan["cases"].items()))
    status_counts = {status: sum(r["status"] == status for r in results.values()) for status in ("PASS", "FAIL", "ERROR")}
    write_json(output / "result.json", dict(counts=status_counts, cases=results))
    if status_counts["ERROR"]:
        return 2
    return int(bool(status_counts["FAIL"]))


def readout(output):
    """Audit completed native runs without changing their frozen inputs or outputs."""
    plan = json.loads((output / "plan.json").read_text())
    build = json.loads((output / "build.json").read_text())
    if digest(Path(build["executable"])) != build["executable_sha256"]:
        raise ValueError("Executable changed after the plan was prepared")
    results = {}
    for case, spec in plan["cases"].items():
        work = output / case
        if not (work / "run.status").exists():
            results[case] = dict(status="RUNNING" if (work / "run.log").exists() else "PENDING")
            continue
        try:
            if ((work / "run.status").read_text().strip() != "0"
                    or digest(work / "slab.in") != spec["input_sha256"]
                    or digest(work / "goce.bdf") != plan["mesh_sha256"]):
                raise ValueError("AMPS execution, deck provenance or mesh provenance failed")
            results[case] = audit(work, case, spec, plan)
        except (OSError, ValueError, KeyError, IndexError) as exc:
            results[case] = dict(status="ERROR", reason=str(exc))
    counts = {s: sum(r["status"] == s for r in results.values()) for s in ("PASS", "FAIL", "ERROR", "RUNNING", "PENDING")}
    print(counts)
    write_json(output / "result-audited.json", dict(counts=counts, cases=results, readout_sha256=digest(Path(__file__))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    plan = commands.add_parser("plan")
    plan.add_argument("output", type=Path)
    plan.add_argument("receipt", type=Path)
    plan.add_argument("--ranks", type=int, choices=range(1, 7), default=1)
    launch = commands.add_parser("run")
    launch.add_argument("output", type=Path)
    launch.add_argument("--jobs", type=int, choices=range(1, 7), default=1)
    analyze = commands.add_parser("readout")
    analyze.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "plan":
        prepare(args.output.resolve(), args.receipt.resolve(), args.ranks)
        return 0
    if args.command == "readout":
        readout(args.output.resolve())
        return 0
    return run(args.output.resolve(), args.jobs)


if __name__ == "__main__":
    raise SystemExit(main())
