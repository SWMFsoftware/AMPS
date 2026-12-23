#!/usr/bin/env python3
"""Prepare AMPS inputs for sourced direct nodes of the TU Delft GOCE table."""

import argparse
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_goce_sparta_reference import TABLE, digest, read_table
from convert_goce_sparta_mesh import intersections, read_bdf, shell_ready, topology


ARCHIVE_SHA256 = "ae6599143b59f1fab80868cefc8286b3727b57c60b59c36445fd02f9e0f390e2"
KB_J_K = 1.380649e-23
SEED_MAX = 2**31 - 1
APPLICATION_TEMPLATE = Path(__file__).resolve().parents[2] / "input/goce-flight.conf"
MESH_BASENAME = "goce-sparta-metres.bdf"


def text_field(value, key):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{key} requires nonempty source or frame information")
    return value


def number(value, key, positive=False):
    if (type(value) not in (int, float) or not math.isfinite(value)
            or positive and value <= 0):
        raise ValueError(f"{key} requires a finite{' positive' if positive else ''} number")
    return float(value)


def integer(value, key, lo=1, hi=SEED_MAX):
    if type(value) is not int or not lo <= value <= hi:
        raise ValueError(f"{key} must be an integer in [{lo}, {hi}]")
    return value


def vector(values, key):
    if not isinstance(values, list) or len(values) != 3:
        raise ValueError(f"{key} requires an explicit three-vector")
    return np.array([number(n, key) for n in values])


def rotation(rows):
    if not isinstance(rows, list) or len(rows) != 3:
        raise ValueError("Table-to-mesh rotation requires a 3x3 matrix")
    matrix = np.array([vector(row, "table_to_mesh_rotation") for row in rows])
    if (not np.allclose(matrix @ matrix.T, np.eye(3), rtol=0, atol=1e-12)
            or not math.isclose(np.linalg.det(matrix), 1.0, rel_tol=0, abs_tol=1e-12)):
        raise ValueError("Table-to-mesh rotation must be orthogonal and right-handed")
    return matrix


def validated_mesh(mesh, definition):
    """Bind authoritative mesh provenance to the exact audited BDF bytes."""
    file_hash = digest(mesh.read_bytes())
    if file_hash != definition["bdf_sha256"] or definition["coordinate_unit"] != "m":
        raise ValueError("The configured mesh hash and metre units are required")
    text_field(definition["source"], "geometry.source")
    text_field(definition["matching_evidence"], "geometry.matching_evidence")
    vector(definition["table_origin_in_mesh_m"], "geometry.table_origin_in_mesh_m")
    points, faces = read_bdf(mesh)
    if (not points or not faces or any(len(set(face)) != 3 for face in faces)
            or any(v < 0 or v >= len(points) for face in faces for v in face)):
        raise ValueError("Mesh has invalid BDF node references or faces")
    if len({frozenset(face) for face in faces}) != len(faces):
        raise ValueError("Mesh has duplicate faces")
    for face in faces:
        a, b, c = (points[i] for i in face)
        ab, ac = ([v-w for v, w in zip(p, a)] for p in (b, c))
        if not any(ab[j]*ac[k] - ab[k]*ac[j] for j, k in ((0, 1), (1, 2), (2, 0))):
            raise ValueError("Mesh has a degenerate face")
    report, contacts = topology(points, faces), intersections(points, faces)
    if not shell_ready(report, contacts):
        raise ValueError("Mesh is not one closed, consistently outward, embedded shell")
    return dict(bdf_sha256=file_hash, topology=report, intersections=contacts,
                definition=definition)


def validate_conditions(info, table_rows, table_to_mesh, ranks):
    """Keep exact direct table keys and never solve unknown input states from forces."""
    result, species_masses, seen, seeds_used = [], None, set(), set()
    for node in info:
        raw_key = node["table_node"]
        key = tuple(vector(raw_key, "node table coordinates"))
        if key in seen or key not in table_rows:
            raise ValueError(f"Unknown or duplicate archived table node {raw_key}")
        seen.add(key)
        if node["reference_kind"] != "direct_simulation":
            raise ValueError(f"Archive node {raw_key} is not an identified direct simulation")
        for field in ("direct_node_evidence", "inflow_evidence", "wall_evidence"):
            text_field(node[field], field)
        if node["gas_gas_collisions"] is not False or node["wall_model"] != "diffuse":
            raise ValueError("This generator supports a collisionless reservoir and constant diffuse re-emission")
        u_body = vector(node["gas_minus_spacecraft_table_m_s"], "gas_minus_spacecraft_table_m_s")
        gas_k = number(node["gas_temperature_k"], "gas_temperature_k", positive=True)
        mass_s = number(node["speed_ratio_mass_kg"], "speed_ratio_mass_kg", positive=True)
        u = float(np.linalg.norm(u_body))
        s = u / math.sqrt(2 * KB_J_K * gas_k / mass_s)
        delta_s = number(node["speed_ratio_abs_tolerance"], "speed_ratio_abs_tolerance", positive=True)
        if delta_s >= 0.25 or u == 0 or abs(s - key[0]) > delta_s:
            raise ValueError(f"Signed velocity, reference mass and temperature do not match S for {raw_key}")
        text_field(node["speed_ratio_tolerance_evidence"], "speed_ratio_tolerance_evidence")
        wall_k = number(node["diffuse_emission_temperature_k"], "diffuse_emission_temperature_k", positive=True)
        physical_wall_k = number(node["physical_wall_temperature_k"], "physical_wall_temperature_k", positive=True)
        characteristic = number(node["characteristic_speed_m_s"], "characteristic_speed_m_s", positive=True)
        uncertainty = node["coefficient_uncertainty"]
        text_field(uncertainty["source"], "coefficient_uncertainty.source")
        if uncertainty["kind"] == "standard_error":
            if any(x < 0 for x in vector(uncertainty["body_standard_errors"], "body_standard_errors")):
                raise ValueError("Coefficient standard errors cannot be negative")
        elif uncertainty["kind"] != "unavailable":
            raise ValueError("Uncertainty must be specified as standard_error or unavailable")
        species = {}
        for name, fields in node["species"].items():
            if re.fullmatch(r"[A-Z][A-Z0-9_]*", name) is None:
                raise ValueError(f"Invalid AMPS species name {name!r}")
            species[name] = (number(fields["mass_kg"], "species.mass_kg", positive=True),
                             number(fields["number_density_m-3"], "species.number_density_m-3", positive=True))
        masses = {name: m for name, (m, _) in species.items()}
        if not masses or (species_masses is not None and species_masses != masses):
            raise ValueError("All nodes must use the same nonempty compiled species names and masses")
        species_masses = masses
        density = math.fsum(m * n for m, n in species.values())
        seed = integer(node["seed"], "node seed", hi=SEED_MAX-ranks+1)
        seed_span = set(range(seed, seed+ranks))
        if seeds_used & seed_span:
            raise ValueError(f"Node MPI seeds overlap at {raw_key}")
        seeds_used.update(seed_span)
        result.append(dict(definition=node, table_coefficients=list(table_rows[key]),
                           calculated_speed_ratio=s, gas_minus_spacecraft_mesh_m_s=(table_to_mesh @ u_body).tolist(),
                           mass_density_kg_m3=density, dynamic_pressure_pa=0.5*density*u*u,
                           gas_temperature_k=gas_k, physical_wall_temperature_k=physical_wall_k,
                           diffuse_emission_temperature_k=wall_k, characteristic_speed_m_s=characteristic,
                           species=species, rank_seeds=sorted(seed_span)))
    if not result:
        raise ValueError("At least one author-identified direct node is required")
    return result, species_masses


def format_vector(values):
    return ", ".join(f"{x:.17g}" for x in values)


def make_deck(node, ranks, iterations):
    """A fixed-flow deck prevents combining one node with another node's wall."""
    species = "".join(f"    #begin species: {name}\n      number_density_m-3 = {n:.17g}\n"
                      "    #end species\n" for name, (_, n) in node["species"].items())
    return f"""#begin application: orbiter
  schema = 2
  #begin run
    iterations = {iterations}
    required_mpi_ranks = {ranks}
    seed = {node['rank_seeds'][0]}
  #end run
  #begin upstream
    velocity_m_s = {format_vector(node['gas_minus_spacecraft_mesh_m_s'])}
    temperature_k = {node['gas_temperature_k']:.17g}
{species}  #end upstream
  #begin time_step
    characteristic_speed_m_s = {node['characteristic_speed_m_s']:.17g}
  #end time_step
  #begin projection
    method = pixel_center
    pixels = 4000
    write_map = false
  #end projection
  #begin wall: benchmark
    seed_offset = 0
    #begin physics: gas_surface_interaction
      model = diffuse
      wall_temperature_k = {node['diffuse_emission_temperature_k']:.17g}
    #end physics
  #end wall
#end application
"""


def make_configuration(numerics, names):
    template = APPLICATION_TEMPLATE.read_text()
    # Only change known records in the reviewed configuration. Keep its
    # force-free cut-surface mover and disabled gas collisions, and turn
    # on the verified normal flux sampler for the benchmark runs.
    changes = {
        r"^SpeciesList=.*$": f"SpeciesList={','.join(names)}",
        r"^#General$": "#General\n  Rnd=MersenneTwister\n  define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_",
        r"^  ReferenceInjectionParticleNumber=.*$": f"  ReferenceInjectionParticleNumber={numerics['reference_injection_count']}",
        r"^  InitialSampleLength=.*$": f"  InitialSampleLength={numerics['initial_sample_length']}",
        r"^  RequestedParticleBufferLength=.*$": f"  RequestedParticleBufferLength={numerics['particle_buffer_length']}",
        r"^    meshfile=goce\.bdf$": f"    meshfile={MESH_BASENAME}",
        # Orbiter multiplies these inputs by the span of the body AABB
        # separately along each axis. They are dimensionless fractions.
        r"^    xMinOffset=0\.5,0\.5,0\.5": f"    xMinOffset={format_vector(numerics['low_domain_extent_fractions'])}",
        r"^    xMaxOffset=0\.5,0\.5,0\.5": f"    xMaxOffset={format_vector(numerics['high_domain_extent_fractions'])}",
    }
    # Unused cross-section continuation in the collision-off block names
    # a fixed gas from the flight configuration. Remove the directive
    # and its operand together for the benchmark's arbitrary species list.
    template, found = re.subn(r"^  CollisionCrossSection=const[^\n]*\n    const \(N2_NRLMSIS,N2_NRLMSIS\)= 3\.4E-19\n",
                             "", template, flags=re.M)
    if found != 1:
        raise ValueError("Unexpected collision setup in the reviewed template")
    for pattern, replacement in changes.items():
        template, found = re.subn(pattern, replacement, template, flags=re.M)
        if found != 1:
            raise ValueError(f"Unexpected template match count for {pattern}")
    return template


def prepare(archive, geometry, contract, output):
    if digest(archive.read_bytes()) != ARCHIVE_SHA256:
        raise ValueError("Expected the pinned original TU Delft 0.82 force archive")
    with ZipFile(archive) as source:
        table = source.read(TABLE)
    table_rows, _ = read_table(table)
    spec = json.loads(contract.read_text())
    if spec["table_sha256"] != digest(table) or spec["reference_area_m2"] != 1:
        raise ValueError("Force table digest and the document's fixed 1 m² area are required")
    text_field(spec["coordinate_source"], "coordinate_source")
    numerics = spec["numerics"]
    ranks = integer(numerics["mpi_ranks"], "MPI ranks", hi=512)
    iterations = integer(numerics["iterations"], "iterations")
    integer(numerics["initial_sample_length"], "initial_sample_length", hi=iterations)
    integer(numerics["reference_injection_count"], "reference_injection_count")
    integer(numerics["particle_buffer_length"], "particle_buffer_length")
    for key in ("low_domain_extent_fractions", "high_domain_extent_fractions"):
        if any(x <= 0 for x in vector(numerics[key], key)):
            raise ValueError("Domain padding must preserve positive exterior space")
    text_field(numerics["source"], "numerics.source")
    basis = rotation(spec["table_to_mesh_rotation"])
    audited = validated_mesh(geometry, spec["geometry"])
    cases, masses = validate_conditions(spec["nodes"], table_rows, basis, ranks)
    config = make_configuration(numerics, masses)
    output.mkdir(parents=True)
    generated_bdf = output / MESH_BASENAME
    generated_bdf.write_bytes(geometry.read_bytes())
    if digest(generated_bdf.read_bytes()) != audited["bdf_sha256"]:
        raise ValueError("Geometry changed during preparation")
    (output / "goce-sparta-benchmark.conf").write_text(config)
    references = [archive, contract, geometry, APPLICATION_TEMPLATE, Path(__file__),
                  Path(__file__).with_name("convert_goce_sparta_mesh.py")]
    species_text = "#species\n" + "".join(f"#component={s}\n  mass={m:.17g}\n  charge=0\n"
                                          for s, m in masses.items()) + "#endspecies\n"
    (output / "species.input").write_text(species_text)
    for i, case in enumerate(cases, 1):
        name = f"direct-{i:03d}"
        deck = output / f"{name}.in"
        deck.write_text(make_deck(case, ranks, iterations))
        case.update(amps_deck=deck.name, deck_sha256=digest(deck.read_bytes()),
                    reference_kind="direct_simulation")
    (output / "manifest.json").write_text(json.dumps({
        "scope": "Input preparation only. Linked runtime and comparison pending.",
        "inputs_sha256": {str(p.resolve()): digest(p.read_bytes()) for p in references},
        "generated_config_sha256": digest((output / "goce-sparta-benchmark.conf").read_bytes()),
        "generated_species_sha256": digest((output / "species.input").read_bytes()),
        "table_sha256": digest(table), "geometry": audited, "numerics": numerics,
        "reference_area_m2": 1, "mesh_to_table_force_rotation": basis.T.tolist(),
        "normalization": "C_table = mesh_to_table_force_rotation @ F_mesh_N / (q_Pa * 1_m2)",
        "cases": cases,
    }, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("geometry", type=Path, help="Author-confirmed AMPS free-field metre BDF")
    parser.add_argument("contract", type=Path, help="Documented direct-node definition JSON")
    parser.add_argument("output", type=Path, help="Fresh output directory")
    args = parser.parse_args()
    try:
        prepare(args.archive, args.geometry, args.contract, args.output)
    except KeyError as missing:
        parser.error(f"Required direct-node contract field missing: {missing}")
    except (TypeError, ValueError) as invalid:
        parser.error(str(invalid))


if __name__ == "__main__":
    main()
