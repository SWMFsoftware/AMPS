#!/usr/bin/env python3
"""Exercise the native GOCE facet-force sampler with matched enabled and omitted inputs."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

from goce_phase2_integration import CASE, RANKS, digest, prepare as prepare_phase2, records, write_json


RUNS = ("uniform-on", "uniform-off", "mixed-on", "mixed-off", "specular-on")
REJECT = {
    "invalid-value": "run.facet_forces must be true or false",
    "invalid-scope": "facet_forces",
}
OUTPUT = Path("PT/plots")
AXES = "xyz"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prepare(root):
    root.mkdir()
    manifest = {}
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        source = Path(tmp) / "fixtures"
        prepare_phase2(source)
        fixtures = {mode: ((source / mode / "phase2.in").read_text(),
                           (source / mode / "goce.bdf").read_bytes())
                    for mode in ("uniform", "mixed")}
    for name in (*RUNS, *REJECT):
        deck, mesh = fixtures["mixed" if name.startswith("mixed-") else "uniform"]
        if name in ("uniform-on", "mixed-on", "specular-on", "invalid-value"):
            value = "1" if name in REJECT else "true"
            deck = deck.replace("    iterations = 175\n",
                                f"    iterations = 175\n    facet_forces = {value}\n", 1)
        if name == "specular-on":
            # Pure specular reflection on a stationary wall is elastic. Use the
            # same geometry, incident gas, and solver path as the DRIA control
            # to check the physical meaning of each native vector and power.
            deck, count = re.subn(
                r"(    #begin physics: gas_surface_interaction\n).*?(    #end physics\n)",
                r"\g<1>      model = specular\n\g<2>", deck, flags=re.DOTALL,
            )
            require(count == 1, "Expected one uniform physics block")
        if name == "invalid-scope":
            # Schema 2 cases may set the seed. The diagnostic applies to
            # the common run so all selected cases use the same format.
            deck, count = re.subn(r"^(      seed = \d+)$", r"\1\n      facet_forces = true",
                                  deck, flags=re.MULTILINE)
            require(count == 1, "Expected one case seed in the Phase 2 fixture")
        destination = root / name
        destination.mkdir()
        (destination / "run.in").write_text(deck, encoding="ascii")
        (destination / "goce.bdf").write_bytes(mesh)
        manifest[name] = {"input_sha256": digest(deck.encode("ascii")), "mesh_sha256": digest(mesh)}
    write_json(root / "fixtures.json", manifest)


def run(root, name, executable):
    path = root / name
    args = ["mpiexec", "--bind-to", "none", "-n", str(RANKS), str(executable),
            "-i", "run.in", "-case", CASE, "-wall", "control"]
    if name in REJECT:
        args.append("--check-input")
    write_json(path / "command.json", {"argv": args, "omp_threads": 1,
                                      "executable_sha256": digest(executable.read_bytes())})
    with (path / "solver.log").open("x") as log:
        completed = subprocess.run(args, cwd=path, stdout=log, stderr=subprocess.STDOUT,
                                   env=dict(os.environ, OMP_NUM_THREADS="1"))
    require((completed.returncode != 0) == (name in REJECT),
            f"{name}: unexpected return code {completed.returncode}")
    if name in REJECT:
        require(REJECT[name] in (path / "solver.log").read_text(), f"{name}: wrong error")


def geometry(path, mesh):
    with path.open(newline="") as src:
        rows = list(csv.DictReader(src))
    # Read the GOCE GRID* coordinates and triangle connectivity independently.
    nodes, triangles = {}, []
    lines = iter(mesh.decode("ascii").splitlines())
    for line in lines:
        fields = line.split()
        if fields and fields[0] == "GRID*":
            continuation = next(lines).split()
            nodes[int(fields[1])] = tuple(map(float, (*fields[3:5], continuation[1])))
        elif fields and fields[0] == "CTRIA3":
            triangles.append((int(fields[2]), tuple(nodes[int(i)] for i in fields[3:6])))
    require(len(rows) == len(triangles) == 300, "Missing GOCE triangles")
    normals = {}
    for i, (row, (attr, reference)) in enumerate(zip(rows, triangles)):
        require(int(row["face_index"]) == i and int(row["mesh_file_id"]) == 1 and
                int(row["attribute"]) == attr, f"Incorrect face provenance for {i}")
        verts = tuple(tuple(float(row[f"{a}{j}_m"]) for a in AXES) for j in range(3))
        # The native reader may repair winding in its outward-normal pass.
        require(set(verts) == set(reference), f"Incorrect triangle vertices for {i}")
        p, q = [[end[j]-verts[0][j] for j in range(3)] for end in verts[1:]]
        cross = [p[(j+1)%3]*q[(j+2)%3]-p[(j+2)%3]*q[(j+1)%3] for j in range(3)]
        magnitude = math.sqrt(math.fsum(x*x for x in cross))
        normal = tuple(float(row["n"+a]) for a in AXES)
        require(math.isclose(float(row["area_m2"]), 0.5*magnitude, rel_tol=5e-14),
                f"Incorrect triangle area for {i}")
        require(math.isclose(math.fsum(x*x for x in normal), 1.0, rel_tol=5e-14)
                and math.isclose(abs(math.fsum(u*v for u, v in zip(normal, cross))),
                                 magnitude, rel_tol=5e-14),
                f"Invalid face normal for {i}")
        normals[i] = normal
    return normals


def closure(observed, expected, absolute_scale, n, label):
    """Bound the reordered sums by binary64 roundoff, using their absolute scales."""
    u = sys.float_info.epsilon/2
    # Cover both summation orders, the rank/thread additions, projections,
    # and division by the sample length. n bounds either accumulation.
    product = n*u
    bound = 2*product/(1-product)*max(absolute_scale, abs(observed), abs(expected))
    error = abs(observed-expected)
    require(math.isfinite(bound) and error <= bound,
            f"{label}: closure error {error} exceeds roundoff bound {bound}")
    return error


def check_facets(directory, history, components, mesh):
    files = directory / OUTPUT
    geom = files / "facet-geometry.csv"
    normals = geometry(geom, mesh)
    geom_hash = digest(geom.read_bytes())
    samples = {(row["output_number"], row["sample_length_iterations"]): row for row in history}
    species = {row["name"] for row in history[0]["species"]}
    groups = defaultdict(list)
    seen = set()
    max_error = 0.0
    with (files / "facet-forces.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = (int(row["output_number"]), int(row["sample_length_iterations"]))
            i, name = int(row["face_index"]), row["species"]
            require(key in samples and i in normals and name in species and
                    row["geometry_sha256"] == geom_hash, "Unknown facet, mesh or sample")
            require((*key, i, name) not in seen, "Repeated facet/species/window row")
            seen.add((*key, i, name))
            hit = int(row["hits"])
            rate = float(row["hit_rate_s-1"])
            force, abs_force, normal_force, shear = [
                tuple(float(row[f"{prefix}f{a}_N"]) for a in AXES)
                for prefix in ("", "abs_", "normal_", "tangential_")]
            power, wall, abs_power = [float(row[f"{p}translational_power_W"])
                                     for p in ("gas_", "wall_", "abs_gas_")]
            require(hit >= 0 and math.isfinite(rate) and ((rate > 0) if hit else rate == 0),
                    "Invalid facet hit count or weighted rate")
            require(power == -wall and abs_power >= abs(power)
                    and all(math.isfinite(x) for x in (*force, *abs_force, *normal_force, *shear,
                                                       power, wall, abs_power)),
                    "Invalid force or energy rate")
            require(all(a >= abs(b) for a, b in zip(abs_force, force)), "Invalid absolute force")
            if not hit:
                require(not any((*force, *abs_force, power, abs_power)), "Force in an empty row")
            unit = normals[i]
            signed_normal = math.fsum(x*y for x, y in zip(force, unit))
            scale = math.fsum(abs_force)
            max_error = max(max_error, closure(math.fsum(x*y for x, y in zip(shear, unit)),
                                              0.0, scale, 24, "shear orthogonality"))
            for j in range(3):
                max_error = max(max_error,
                                closure(force[j], normal_force[j]+shear[j], scale, 24, "face split"),
                                closure(normal_force[j], signed_normal*unit[j], scale, 24, "face normal"))
            groups[(*key, name)].append((hit, rate, force, abs_force, normal_force, shear, power, abs_power))
    require(len(seen) == len(history)*len(normals)*len(species), "Incomplete facet output")

    for key, sample in samples.items():
        part = components[key]
        for target, original in [(name, [*groups[(*key, name)]]) for name in sorted(species)] + [
                (None, [r for name in sorted(species) for r in groups[(*key, name)]])]:
            body = sample["total"] if target is None else next(s for s in sample["species"] if s["name"] == target)
            body_comp = part["total"] if target is None else next(s for s in part["species"] if s["name"] == target)
            n_hits = sum(r[0] for r in original)
            require(n_hits == body["hits"], f"{key}/{target}: total hits")
            n = n_hits + len(original) + sample["mpi_processes"] + 20
            total_rate = math.fsum(r[1] for r in original)
            closure(total_rate, body["hit_rate_s-1"], total_rate, n, "hit rate")
            for j in range(3):
                full_scale = math.fsum(math.fsum(r[3]) for r in original)
                for index, field in ((2, "force_N"), (4, "normal_force_N"), (5, "tangential_force_N")):
                    max_error = max(max_error, closure(math.fsum(r[index][j] for r in original),
                                                      (body if index == 2 else body_comp)[field][j],
                                                      full_scale, n, f"{key}/{target}/{field}{j}"))
            power_scale = math.fsum(r[7] for r in original)
            closure(math.fsum(r[6] for r in original), body_comp["gas_translational_power_W"],
                    power_scale, n, "power")
    return {"geometry_sha256": geom_hash, "facet_species_rows": len(seen),
            "maximum_component_closure_error_N": max_error, "last_sample": history[-1]["total"]}


def verify_specular(directory):
    history = records(directory)
    mesh = (directory / "goce.bdf").read_bytes()
    files = directory / OUTPUT
    parts = [json.loads(line) for line in (files / "force-components.jsonl").read_text().splitlines()]
    components = {(r["output_number"], r["sample_length_iterations"]): r for r in parts}
    result = check_facets(directory, history, components, mesh)
    normals = geometry(files / "facet-geometry.csv", mesh)
    samples = {sample["output_number"]: sample for sample in history}
    max_shear = max_energy_ratio = 0.0
    populated = 0
    for sample in history:
        require(set(sample["gas_surface_interaction"]["model"].values()) == {"specular"},
                "Specular test did not dispatch the specular wall law")
    with (files / "facet-forces.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            hits = int(row["hits"])
            if hits == 0:
                continue
            populated += 1
            normal = normals[int(row["face_index"])]
            force = [float(row[f"f{axis}_N"]) for axis in AXES]
            force_scale = math.fsum(float(row[f"abs_f{axis}_N"]) for axis in AXES)
            inward = -math.fsum(x*y for x, y in zip(normal, force))
            # Incoming v·n is nonpositive on the outward normal. At each hit
            # the impulse on the wall is normal and points into the body.
            # Bound summation error independently of the computed shear.
            operations = hits + RANKS + 24
            closure(min(inward, 0.0), 0.0, force_scale, operations,
                    "specular force must point into the wall")
            for axis in AXES:
                error = closure(float(row[f"tangential_f{axis}_N"]), 0.0, force_scale,
                                operations, "specular shear")
                max_shear = max(max_shear, error)

            inflow = samples[int(row["output_number"])]["inflow"]
            mass = next(item["mass_kg"] for item in inflow["species"] if item["name"] == row["species"])
            # Scale the absolute power residual by a nonzero reference from
            # this run's specified upstream Maxwellian. This scale is not a
            # bound on an individual thermal velocity. Summing |delta E|
            # prevents a positive residual from canceling a negative one.
            boltzmann_j_per_k = 1.380649e-23
            reference_energy_j = (mass * inflow["speed_m_s"]**2
                                  + 3 * boltzmann_j_per_k * inflow["temperature_k"]) / 2
            power_scale = float(row["hit_rate_s-1"]) * reference_energy_j
            ratio = float(row["abs_gas_translational_power_W"]) / power_scale
            require(math.isfinite(ratio) and ratio <= 1e-12,
                    f"Specular reflection changed translational energy ({ratio:g} relative)")
            max_energy_ratio = max(max_energy_ratio, ratio)
    require(populated > 0, "Specular oracle evaluated no populated facet samples")
    result.update({"populated_facet_species_rows": populated, "maximum_specular_shear_N": max_shear,
                   "maximum_specular_absolute_energy_ratio": max_energy_ratio})
    return result


def verify(root):
    manifest = json.loads((root / "fixtures.json").read_text())
    results = {}
    for mode in ("uniform", "mixed"):
        enabled, omitted = [root / f"{mode}-{state}" for state in ("on", "off")]
        for path in (enabled, omitted):
            require(manifest[path.name] == {"input_sha256": digest((path / "run.in").read_bytes()),
                   "mesh_sha256": digest((path / "goce.bdf").read_bytes())}, "Fixture digest mismatch")
        history, legacy = records(enabled), records(omitted)
        for current, old in zip(history, legacy):
            # The resolved deck records the new setting. Everything else,
            # including all physical samples and their metadata, must match.
            current["runtime_input"].pop("resolved_sha256")
            old["runtime_input"].pop("resolved_sha256")
            require(current == old, f"{mode}: facet diagnostics changed the force record")
        path = OUTPUT / "force-components.jsonl"
        require((enabled/path).read_bytes() == (omitted/path).read_bytes(),
                f"{mode}: facet diagnostics changed the component records")
        for filename in ("facet-forces.csv", "facet-geometry.csv"):
            require(not (omitted/OUTPUT/filename).exists(), "Default run produced facet output")
        parts = [json.loads(line) for line in (enabled/path).read_text().splitlines()]
        components = {(r["output_number"], r["sample_length_iterations"]): r for r in parts}
        results[mode] = check_facets(enabled, history, components, (enabled/"goce.bdf").read_bytes())
    specular = root / "specular-on"
    require(manifest[specular.name] == {"input_sha256": digest((specular / "run.in").read_bytes()),
            "mesh_sha256": digest((specular / "goce.bdf").read_bytes())}, "Specular fixture digest mismatch")
    results["specular"] = verify_specular(specular)
    for name, diagnostic in REJECT.items():
        path = root / name
        require(diagnostic in (path/"solver.log").read_text() and
                not any((path/OUTPUT/name).exists() for name in ("facet-geometry.csv", "force.json")),
                f"{name}: unsuccessful preflight rejection")
    write_json(root / "verification.json", {"positive_runs": len(RUNS),
               "preflight_rejections": list(REJECT), "ranks": RANKS, "results": results})
    print("Verified matched facet runs and the linked stationary specular control.")


def verify_flight(reference, enabled):
    """Check the complete eight-rank nightly case with facet sampling enabled."""
    reference_files = reference / OUTPUT
    enabled_files = enabled / OUTPUT
    windows = (25, 50, 100, 200, 400, 800, 1000)
    histories = []
    for directory in (reference_files, enabled_files):
        history = [json.loads(line) for line in (directory / "force-history.jsonl").read_text().splitlines()]
        require(tuple(row["sample_length_iterations"] for row in history) == windows,
                f"Unexpected flight sampling windows in {directory}")
        require(history[-1] == json.loads((directory / "force.json").read_text()),
                f"Final flight sample differs from history in {directory}")
        for row in history:
            require(row["mpi_processes"] == 8 and row["openmp_threads_per_process"] == 1
                    and row["runtime_input"]["case"] == "epoch-042"
                    and row["random_seed"]["run_seed"] == 2013102842,
                    f"Incorrect epoch, rank, or seed provenance in {directory}")
        histories.append(history)
    inputs = [history[0]["runtime_input"]["path"] for history in histories]
    old_deck, new_deck = ((directory / path).read_text()
                          for directory, path in zip((reference, enabled), inputs))
    reduced, count = re.subn(r"^[ \t]+facet_forces = true\n", "", new_deck, flags=re.MULTILINE)
    require(count == 1 and reduced == old_deck, "Expected paired decks with only the facet switch changed")
    for history, path in zip(histories, inputs):
        for row in history:
            require(row["runtime_input"].pop("path") == path, "Input path changed within one flight run")
    require(histories[0] == histories[1], "Facet sampling changed a native flight force window")
    echo = "drag-coefficient-test.dat"
    old, new = ((directory / echo).read_text().splitlines() for directory in (reference_files, enabled_files))
    old_input, new_input = ("input=" + path for path in inputs)
    require(old.count(old_input) == new.count(new_input) == 1
            and [line for line in old if line != old_input] == [line for line in new if line != new_input],
            "Facet sampling changed the drag echo")
    names = ("force-components.jsonl", "test_Orbiter_Drag_Coefficient.dat", "test_Orbiter.dat",
             "amps.cut-cell.surface-data.out=6.dat")
    for name in names:
        require((reference_files / name).read_bytes() == (enabled_files / name).read_bytes(),
                f"Facet sampling changed {name}")
    mesh = (enabled / "goce.bdf").read_bytes()
    require(mesh == (reference / "goce.bdf").read_bytes(), "The paired runs loaded different meshes")
    entries = [json.loads(line) for line in (enabled_files / names[0]).read_text().splitlines()]
    components = {(row["output_number"], row["sample_length_iterations"]): row for row in entries}
    result = check_facets(enabled, histories[1], components, mesh)
    result.update({"mpi_processes": 8, "windows": list(windows), "identical_files": list(names)})
    write_json(enabled / "verified-facets.json", result)
    print("Verified all seven epoch-042 windows, four byte-identical outputs, and the drag echo.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for action in ("prepare", "run", "verify"):
        sub = commands.add_parser(action)
        sub.add_argument("root", type=Path)
        if action == "run":
            sub.add_argument("name", choices=(*RUNS, *REJECT))
            sub.add_argument("executable", type=Path)
    flight = commands.add_parser("verify-flight")
    flight.add_argument("reference", type=Path)
    flight.add_argument("enabled", type=Path)
    args = parser.parse_args()
    if args.action == "run":
        run(args.root.resolve(), args.name, args.executable.resolve())
    elif args.action == "prepare":
        prepare(args.root.resolve())
    elif args.action == "verify-flight":
        verify_flight(args.reference.resolve(), args.enabled.resolve())
    else:
        verify(args.root.resolve())
