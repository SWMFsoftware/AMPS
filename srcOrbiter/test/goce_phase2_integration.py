#!/usr/bin/env python3
"""Prepare and verify linked Phase 2 GOCE controls on three MPI ranks.

Use the archived case geometry, inflow and DRIA coefficients. The facet
assignments are numerical controls with the existing DRIA and CLL wall
settings. Reusing one seed across the successful checks makes equality
of particle histories testable. These runs are replays of a control with
changed software settings and do not give independent uncertainty samples.
"""

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from tag_nastran_materials import write_tagged

REPO = Path(__file__).resolve().parents[2]
DECK = REPO / "input/goce-flight/flight-two-orbits-50-six-walls.in"
MESH = REPO / "input/goce-flight/goce.bdf"
# The numerical control below was defined on this exact archived geometry.
# Changing the source requires an explicit review of its group assignments.
SOURCE_SHA256 = "9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277"
CASE = "two-orbits-001"
RANKS = 3
SEED = 2014500000
POSITIVE = ("legacy-reference", "uniform", "pixel-center", "homogeneous",
            "grouped", "mixed", "mixed-renumbered")
# None selects normal mesh startup. Syntax failures use input-only preflight.
NEGATIVE = {
    "invalid-pixels": ("--check-all", "projection.pixels"),
    "invalid-legacy-grid": ("--check-all", "legacy projection requires"),
    "duplicate-id": ("--check-all", "assigned more than once"),
    "invalid-id": ("--check-all", "requires positive integer"),
    "legacy-facet-ids": ("--check-all", "Use attribute_ids"),
    "bad-mesh-digest": (None, "SHA-256 mismatch"),
    "missing-attribute": (None, "attribute 83 has no material assignment"),
    "unknown-attribute": (None, "attribute 99 is absent from the mesh"),
    "untagged": (None, "attribute 1 has no material assignment"),
}
PROJECTION = """  #begin projection
    method = pixel_center
    write_map = false
  #end projection
"""


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def selected_block(text, kind, name):
    # The shared deck uses two-space indentation for the direct selectors.
    # The padding anchors distinguish them from the nested physics blocks.
    block, = re.findall(rf"^  #begin {kind}: {name}\n(.*?)^  #end {kind}$",
                        text, flags=re.MULTILINE | re.DOTALL)
    return block


def material_physics(mesh, surfaces):
    lines = ["    #begin physics: gas_surface_materials",
             f"      mesh_sha256 = {digest(mesh)}"]
    for name, attribute_ids, physics in surfaces:
        lines += [f"      #begin material: {name}",
                  "        attribute_ids = " + ", ".join(map(str, attribute_ids))]
        lines += ["    " + line for line in physics.splitlines()]
        lines += ["      #end material"]
    lines += ["    #end physics"]
    return "\n".join(lines) + "\n"


def prepare(root):
    data = MESH.read_bytes()
    if digest(data) != SOURCE_SHA256:
        raise ValueError("GOCE geometry changed. Review the control assignments.")
    original_ids, changed_lines = [], []
    for line in data.decode("ascii").splitlines(keepends=True):
        if line.startswith("CTRIA3  "):
            original_id = int(line[8:16])
            original_ids.append(original_id)
            # Change just the element number here. The tagging tool below
            # independently replaces the property groups in both fixtures.
            line = line[:8] + f"{10000 + 3 * original_id:<8}" + line[16:]
        changed_lines.append(line)
    if len(original_ids) != 300 or len(set(original_ids)) != len(original_ids):
        raise ValueError("Expected the 300 distinct CTRIA3 elements of the GOCE mesh")
    renumbered = "".join(changed_lines).encode("ascii")

    # Reproduce the original numerical split from the audited source EIDs.
    # Save complete maps in reverse order to exercise the offline EID join.
    # In the second fixture swap the tags as well as changing the EIDs so
    # neither a hard-coded PID nor an element number can identify the law.
    root.mkdir()
    controls = root / "control-maps"
    controls.mkdir()
    sparse = controls / "renumbered.bdf"
    sparse.write_bytes(renumbered)

    def tagged_copy(name, source, source_digest, ids, tags):
        mapping = controls / (name + ".csv")
        output = controls / (name + ".bdf")
        rows = [f"{eid},{tags[i % 2]}\n" for i, eid in enumerate(ids)]
        mapping.write_text("element_id,attribute_id\n" + "".join(reversed(rows)))
        receipt = write_tagged(source, mapping, output, source_digest)
        write_json(controls / (name + ".json"), receipt)
        return output.read_bytes()

    tagged = tagged_copy("mixed", MESH, SOURCE_SHA256, original_ids, (17, 83))
    shifted_mesh = tagged_copy("mixed-renumbered", sparse, digest(renumbered),
                               [10000 + 3*i for i in original_ids], (83, 17))

    text = DECK.read_text()
    # All force comparisons use the same selected state and the same seeds.
    # A 175-iteration request ends with the first populated 200-iteration
    # sample after the startup windows of 25, 50 and 100 iterations.
    case, count = re.subn(r"^      seed = \d+$", f"      seed = {SEED}",
                         selected_block(text, "case", CASE), flags=re.MULTILINE)
    if count != 1:
        raise ValueError("Could not replace exactly one reference run seed")
    laws = {law: selected_block(text, "wall", law).split("\n", 1)[1]
            for law in ("dria", "cll")}
    mixed = [("control_a", [17], laws["dria"]), ("control_b", [83], laws["cll"])]
    shifted = [("control_a", [83], laws["dria"]), ("control_b", [17], laws["cll"])]
    single = material_physics(data, [("uniform_control", [1], laws["dria"])])
    grouped = material_physics(tagged, [("uniform_control", [83, 17], laws["dria"])])
    mapped = material_physics(tagged, mixed)
    setups = {
        "legacy-reference": ("", laws["dria"], data),
        "uniform": ("", laws["dria"], data),
        "pixel-center": (PROJECTION, laws["dria"], data),
        "homogeneous": ("", single, data),
        "grouped": (PROJECTION, grouped, tagged),
        "mixed": (PROJECTION, mapped, tagged),
        "mixed-renumbered": (PROJECTION, material_physics(shifted_mesh, shifted), shifted_mesh),
        "invalid-pixels": (PROJECTION.replace("method = pixel_center",
                                              "method = pixel_center\n    pixels = 8193"),
                           laws["dria"], data),
        "invalid-legacy-grid": (PROJECTION.replace("method = pixel_center",
                                                  "method = legacy\n    pixels = 1024"),
                                laws["dria"], data),
        "duplicate-id": ("", mapped.replace("attribute_ids = 83", "attribute_ids = 17"), tagged),
        "invalid-id": ("", single.replace("attribute_ids = 1", "attribute_ids = 0"), data),
        "legacy-facet-ids": ("", single.replace("attribute_ids", "facet_ids"), data),
        "bad-mesh-digest": ("", mapped, tagged + b"\n"),
        "missing-attribute": ("", material_physics(tagged, [mixed[0]]), tagged),
        "unknown-attribute": ("", grouped.replace("83, 17", "83, 17, 99"), tagged),
        "untagged": ("", material_physics(data, mixed), data),
    }
    if set(setups) != set(POSITIVE + tuple(NEGATIVE)):
        raise ValueError("Fixture definitions and declared tests differ")
    manifest = {}
    for name, (settings, physics, mesh) in setups.items():
        destination = root / name
        destination.mkdir()
        deck = ("#begin application: orbiter\n  schema = 2\n  #begin run\n"
                f"    iterations = 175\n    required_mpi_ranks = {RANKS}\n  #end run\n"
                f"{settings}  #begin wall: control\n    seed_offset = 0\n"
                f"{physics}  #end wall\n  #begin case: {CASE}\n{case}  #end case\n"
                "#end application\n").encode("ascii")
        (destination / "phase2.in").write_bytes(deck)
        (destination / "goce.bdf").write_bytes(mesh)
        manifest[name] = {"input_sha256": digest(deck), "mesh_sha256": digest(mesh)}
    write_json(root / "fixtures.json", manifest)


def launch(root, name, executable):
    directory = root / name
    launch_options = [NEGATIVE[name][0]] if name in NEGATIVE and NEGATIVE[name][0] else [
        "-case", CASE, "-wall", "control"
    ]
    command = ["mpiexec", "--bind-to", "none", "-n", str(RANKS), str(executable),
               "-i", "phase2.in", *launch_options]
    write_json(directory / "command.json", {
        "argv": command, "executable_sha256": digest(executable.read_bytes()),
    })
    with (directory / "solver.log").open("x") as log:
        result = subprocess.run(command, cwd=directory, env=dict(os.environ, OMP_NUM_THREADS="1"),
                                stdout=log, stderr=subprocess.STDOUT, check=False)
    (directory / "run.status").write_text(f"{result.returncode}\n")
    if (result.returncode != 0) != (name in NEGATIVE):
        raise ValueError(f"Unexpected exit status {result.returncode} for {name}")


def records(directory):
    output = directory / "PT/plots"
    history = [json.loads(line) for line in (output / "force-history.jsonl").read_text().splitlines()]
    if [row["sample_length_iterations"] for row in history] != [25, 50, 100, 200]:
        raise ValueError(f"Unexpected sampling schedule for {directory}")
    if history[-1] != json.loads((output / "force.json").read_text()):
        raise ValueError(f"Final sample differs from the history for {directory}")
    for row in history:
        if (row["mpi_processes"] != RANKS or row["openmp_threads_per_process"] != 1
                or row["random_seed"]["run_seed"] != SEED):
            raise ValueError(f"Incorrect MPI, thread or seed provenance for {directory}")
        flow = row["inflow"]
        dynamic_pressure = 0.5 * flow["mass_density_kg_m-3"] * flow["speed_m_s"]**2
        expected = row["total"]["Cd"] * row["projected_area_m2"] * dynamic_pressure
        if not math.isclose(row["total"]["drag_N"], expected, rel_tol=1e-12, abs_tol=1e-15):
            raise ValueError(f"Drag normalization failed for {directory}")
    if history[-1]["total"]["hits"] <= 0:
        raise ValueError(f"No wall impacts in the final sample for {directory}")
    return history


def comparable(record, geometry=False, material=False):
    row = dict(record)
    row.pop("runtime_input")
    if material:
        row.pop("gas_surface_interaction")
    if geometry:
        row.pop("projected_area_m2")
        row.pop("projection", None)
        row["total"] = {k: v for k, v in row["total"].items() if k not in ("Cd", "sigma_Cd")}
    return row


def expected_materials(deck, mesh):
    # Each fixture contains one compact physics definition per material.
    # Read its literal numerical values independently of the C++ resolver
    # so the force receipts must name the laws and coefficients we supplied.
    # Recount actual facets from the fixed-width PID field independently of
    # the native loader. In particular, one material may cover two groups.
    counts = Counter(int(line[16:24]) for line in mesh.splitlines() if line.startswith(b"CTRIA3  "))
    expected = []
    for name, block in re.findall(r"^      #begin material: (\S+)\n(.*?)^      #end material$",
                                  deck, flags=re.MULTILINE | re.DOTALL):
        tags, = re.findall(r"^        attribute_ids = (.*)$", block, flags=re.MULTILINE)
        ids = [int(value) for value in re.split(r"[,\s]+", tags)]
        model, = re.findall(r"^          model = (\S+)$", block, flags=re.MULTILINE)
        wall_temperature, = re.findall(r"^          wall_temperature_k = (\S+)$", block, flags=re.MULTILINE)
        species_parameters = {}
        for species, coefficients in re.findall(
                r"^          #begin species: (\S+)\n(.*?)^          #end species$",
                block, flags=re.MULTILINE | re.DOTALL):
            values = (line.strip().split(" = ") for line in coefficients.splitlines())
            species_parameters[species] = {key: float(value) for key, value in values}
        expected.append({"name": name, "attribute_ids": ids, "facet_count": sum(counts[i] for i in ids),
                         "wall_temperature_k": float(wall_temperature), "model": model,
                         "species_parameters": species_parameters})
    return expected


def verify(root):
    manifest = json.loads((root / "fixtures.json").read_text())
    if set(manifest) != set(POSITIVE + tuple(NEGATIVE)):
        raise ValueError("Incomplete linked fixture manifest")
    history = {}
    for name, expected in manifest.items():
        directory = root / name
        for file, key in (("phase2.in", "input_sha256"), ("goce.bdf", "mesh_sha256")):
            if digest((directory / file).read_bytes()) != expected[key]:
                raise ValueError(f"Modified fixture {directory / file}")
        status = int((directory / "run.status").read_text())
        if name in NEGATIVE:
            _, diagnostic = NEGATIVE[name]
            if (status == 0 or diagnostic.lower() not in (directory / "solver.log").read_text().lower()
                    or (directory / "PT/plots/force.json").exists()):
                raise ValueError(f"Expected a pre-injection rejection for {name}")
        elif status == 0:
            history[name] = records(directory)
        else:
            raise ValueError(f"Run failed for {name}")

    def compare(a, b, **settings):
        for actual, expected in zip(history[a], history[b]):
            if comparable(actual, **settings) != comparable(expected, **settings):
                raise ValueError(f"Unexpected force change in {a} versus {b}")
        components = "PT/plots/force-components.jsonl"
        if (root / a / components).read_bytes() != (root / b / components).read_bytes():
            raise ValueError(f"Unexpected component force change in {a} versus {b}")

    compare("uniform", "legacy-reference")
    compare("pixel-center", "uniform", geometry=True)
    compare("homogeneous", "uniform", material=True)
    compare("grouped", "pixel-center", material=True)
    compare("mixed-renumbered", "mixed", material=True)
    for name in ("pixel-center", "grouped", "mixed", "mixed-renumbered"):
        projection = history[name][-1]["projection"]
        if projection != {"method": "pixel_center", "pixels": 4000, "write_map": False}:
            raise ValueError(f"Projection provenance differs for {name}")
        if (root / name / "PT/plots/OrbiterProjectionArea.dat").exists():
            raise ValueError(f"Unexpected projection map for {name}")
    for name in ("homogeneous", "grouped", "mixed", "mixed-renumbered"):
        physics = history[name][-1]["gas_surface_interaction"]
        # Startup prints physical settings only after the mesh has been
        # bound. Its receipt and the force record must identify the same
        # materials, temperatures and coefficients.
        echoed = [json.loads(line.split("=", 1)[1])
                  for line in (root / name / "solver.log").read_text().splitlines()
                  if "bound facet material configuration=" in line]
        if (physics["mode"] != "facet_materials" or physics["mesh_sha256"] != manifest[name]["mesh_sha256"]
                or physics["mesh_scale_to_m"] != 1.0
                or physics["materials"] != expected_materials((root / name / "phase2.in").read_text(),
                                                             (root / name / "goce.bdf").read_bytes())
                or any(row["gas_surface_interaction"] != physics for row in history[name])
                or echoed != [physics]):
            raise ValueError(f"Material provenance differs for {name}")
    if history["mixed"][-1]["total"]["drag_N"] == history["pixel-center"][-1]["total"]["drag_N"]:
        raise ValueError("Mixed CLL and DRIA control did not change the recorded drag")
    results = {name: {"hits": rows[-1]["total"]["hits"], "drag_N": rows[-1]["total"]["drag_N"],
                      "projected_area_m2": rows[-1]["projected_area_m2"],
                      "Cd": rows[-1]["total"]["Cd"]} for name, rows in history.items()}
    write_json(root / "verification.json", {
        "verified_positive": results, "verified_negative": list(NEGATIVE),
        "same_seed_history_matches": ["uniform/legacy-reference", "pixel-center/uniform",
                                      "homogeneous/uniform", "grouped/pixel-center", "mixed-renumbered/mixed"],
        "sample_windows": [25, 50, 100, 200], "ranks": RANKS,
    })
    print(f"Verified {len(POSITIVE)} positive GOCE controls and {len(NEGATIVE)} pre-injection rejections.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for action in ("prepare", "launch", "verify"):
        command = commands.add_parser(action)
        command.add_argument("root", type=Path)
        if action == "launch":
            command.add_argument("name", choices=(*POSITIVE, *NEGATIVE))
            command.add_argument("executable", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.root.resolve())
    elif args.command == "launch":
        launch(args.root.resolve(), args.name, args.executable.resolve())
    else:
        verify(args.root.resolve())
