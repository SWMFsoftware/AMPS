#!/usr/bin/env python3
"""Extract complete, unchanged M0 histories from ordinary lunar plasma outputs."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import re
import statistics
import sys

# Reuse the frozen nightly region definitions and existing solve thresholds.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "srcMoonPlasma" / "tools"))
from analyze_wake_campaign import RESIDUAL_LIMIT, WORK_LIMIT, select_region

SPECIES = ("electron", "proton")
METHODS = {"native-constrained-amr": "native", "composite-nodal": "nodal"}
FACES = tuple(f"{axis}-{end}" for axis in "xyz" for end in ("min", "max"))
PRIMARY = ("inflow_B_rms_nT", "upstream_ion_speed_km_s", "wake_ion_density_over_inlet",
           "wake_electron_temperature_K", "electron_collection_rate_s", "proton_collection_rate_s")
REGIONS = ("wake", "outer_wake", "upstream", "outlet", "inflow", "x+", "x-", "y+", "y-",
           "z+", "z-", "core", "downstream", "lateral", "downstream_lateral", "surface_band")
WINDOW = range(410, 601, 10)
BALANCE_TOL = 2e-13
SPECTRUM_TOL = 1e-12
# AMPS constants.h supplies the charge and permittivity, and the lunar
# diagnostic uses the exact SI Boltzmann constant in lunar_wind_sampling.h.
CHARGE_C = 1.602176565e-19
EPSILON_0 = 8.854187817620e-12
KB = 1.380649e-23
CELL_HEADER = ("x_m", "y_m", "z_m", "width_m", "bx_T", "by_T", "bz_T", "ex_V_m", "ey_V_m",
               "ez_V_m", "rho_mobile_C_m3", "rho_retained_C_m3", "jx_A_m2", "jy_A_m2",
               "jz_A_m2", "gauss_cell_C_m3") + tuple(
    f"{tag}_{field}" for tag in "ei" for field in
    ("markers", "density_m3", "ux_m_s", "uy_m_s", "uz_m_s", "temperature_K",
     "t_parallel_K", "t_perpendicular_K"))
ENERGY_KEYS = ("kinetic_e_J", "kinetic_i_J", "electric_J", "magnetic_J")
FLUX_KEYS = ("step", "time_s", "face", "species", "direction", "macro_count",
             "represented_number", "charge_norm", "px_norm", "py_norm", "pz_norm", "kinetic_norm")
FIELD_KEYS = ("step", "time_s", "face", "outgoing_perturbation_work_norm")
SURFACE_KEYS = ("species", "longitude_deg", "z_over_r", "area_m2", "fluence_m2_inverse",
                "signed_charge_C_m2")
SPECTRUM_KEYS = ("species", "v_low_m_s", "v_high_m_s", "represented_particles")


class Unavailable(ValueError):
    """An unavailable process completion receipt or unsupported campaign case."""


def require(ok, message):
    if not ok:
        raise ValueError(message)


def finite(value):
    value = float(value)
    require(math.isfinite(value), "nonfinite required numerical value")
    return value


def nonnegative(value):
    value = finite(value)
    require(value >= 0, "negative nonnegative quantity")
    return value


def integer(value):
    require(re.fullmatch(r"[0-9]+", str(value)) is not None, "invalid unsigned integer")
    return int(value)


def close(first, second):
    return math.isclose(first, second, rel_tol=2e-14, abs_tol=0.)


def sha256(path):
    with path.open("rb") as stream:
        digester = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digester.update(chunk)
        return digester.hexdigest()


def json_object(path):
    def unique(pairs):
        mapped = dict(pairs)
        require(len(mapped) == len(pairs), f"{path.name}: duplicate JSON key")
        return mapped

    result = json.loads(path.read_text(), object_pairs_hook=unique)
    require(isinstance(result, dict), f"{path.name}: expected object")
    return result


def ordinary_hashes(directory, manifest, files, diagnostic):
    """Verify the linked executable and the launcher's ordinary data seal."""
    command = manifest["command"]
    require(isinstance(command, list) and len(command) >= 3 and command[-2:] == ["-i", "run.in"],
            "unexpected linked command in manifest")
    executable = Path(command[-3])
    if not executable.is_absolute():
        executable = directory / executable
    verified = executable.is_file()
    if verified:
        require(sha256(executable) == manifest["executable_sha256"], "linked executable hash mismatch")
    elif not diagnostic:
        raise Unavailable("linked executable is unavailable for hash verification")
    identity = dict(executable_hash_verified=verified, ordinary_hashes_verified=0)
    if diagnostic:
        return identity
    complete = directory / "complete.json"
    if not complete.is_file():
        if "source_inventory_sha256" in manifest:
            raise Unavailable("Phase 4 launcher is still missing its completed ordinary-data seal")
        return identity
    receipt = json_object(complete)
    sums = directory / "SHA256SUMS"
    require(receipt["status"] == "PASS" and sha256(sums) == receipt["ordinary_sha256"],
            "ordinary output hash manifest does not match completed seal")
    hashes = {}
    for entry in sums.read_text().splitlines():
        digest, sep, name = entry.partition("  ")
        require(sep and re.fullmatch(r"[0-9a-f]{64}", digest) and
                name == Path(name).name and name not in hashes and not name.startswith("population_"),
                "malformed ordinary output hash record")
        hashes[name] = digest
    require(len(hashes) == integer(receipt["count"]) and set(files) <= hashes.keys(),
            "incomplete ordinary output hash records")
    for name in files:
        require(sha256(directory / name) == hashes[name], f"{name}: ordinary output hash mismatch")
    identity.update(ordinary_hashes_verified=len(files), ordinary_manifest_sha256=receipt["ordinary_sha256"])
    return identity


def table(path, header, delimiter=","):
    with path.open(newline="") as stream:
        reader = csv.reader(stream, delimiter=delimiter, strict=True)
        require(tuple(next(reader, ())) == header, f"{path.name}: unexpected columns")
        for row in reader:
            require(len(row) == len(header) and all(row), f"{path.name}:{reader.line_num}: row width")
            yield row


def receipt_map(tokens):
    require(all("=" in token for token in tokens), "malformed startup receipt")
    pairs = [token.split("=", 1) for token in tokens]
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate startup receipt key")
    return result


def get_lines(log, label):
    return [line.split()[1:] for line in log if line.startswith(label + " ")]


def single_receipt(log, label):
    rows = get_lines(log, label)
    require(len(rows) == 1, f"expected one {label} receipt")
    return receipt_map(rows[0])


def parse_deck(text):
    blocks = {}
    block = None
    for raw in text.splitlines():
        line = raw.partition("!")[0].strip()
        if not line:
            continue
        if line.startswith("#begin "):
            name = line[7:].strip()
            require(block is None and name not in blocks, "nested or duplicate input block")
            block = blocks[name] = {}
        elif line.startswith("#end "):
            require(block is not None and line[5:].strip() == name.split(":")[0].strip(),
                    "mismatched input block end")
            block = None
        else:
            key, sep, value = line.partition("=")
            require(block is not None and sep and key.strip() not in block, "invalid input setting")
            block[key.strip()] = value.strip()
    require(block is None, "unterminated input block")
    return blocks


def read_case(directory, log, manifest, exit_info, diagnostic):
    deck_file = directory / "run.in"
    require(sha256(deck_file) == manifest["input_sha256"], "run.in hash mismatch")
    deck = parse_deck(deck_file.read_text())
    wind = deck["lunar_wind: setup"]
    method = deck["ecsim_method: full_orbit"]["method"]
    body = wind["body"]
    geometry = {"off": "wind", "on": "sphere"}[body]
    solver = METHODS[method]
    if "method" in manifest:
        require(manifest["method"] == method, "manifest method mismatch")
    if "solver" in manifest:
        require(manifest["solver"] in (solver, method), "manifest solver mismatch")
    if "body" in manifest:
        require(manifest["body"] is (body == "on"), "manifest body mismatch")
    if "geometry" in manifest:
        require(manifest["geometry"] == geometry, "manifest geometry mismatch")
    require(manifest.get("observation_inputs", []) == [], "unexpected observation dependencies")
    for key in ("executable_sha256", "source_revision"):
        expected_length = 64 if key.endswith("sha256") else 40
        require(re.fullmatch("[0-9a-f]{" + str(expected_length) + "}", manifest[key]),
                f"missing or invalid {key}")

    inputs = single_receipt(log, "LUNAR_PILOT_INPUT")
    scales = single_receipt(log, "LUNAR_PILOT_SETUP")
    numerics = single_receipt(log, "LUNAR_PILOT_NUMERICS")
    species_rows = list(map(receipt_map, get_lines(log, "LUNAR_PILOT_SCALE")))
    require(len(species_rows) == 2 and {x["species"] for x in species_rows} == set(SPECIES),
            "incomplete species setup receipt")
    species_rows = {x["species"]: x for x in species_rows}
    ranks = integer(numerics["ranks"])
    require(ranks == exit_info.get("mpi_processes", ranks) and
            manifest.get("ranks") in (None, ranks), "MPI receipts disagree")
    layouts = {integer(m.group(1)) for line in log
               if (m := re.fullmatch(r"AMPS: The total number of the MPI processes=(\d+)", line))}
    threads = {integer(m.group(1)) for line in log if (m := re.fullmatch(
        r"AMPS: The total number of the OpenMP threads per each MPI process=(\d+)", line))}
    require(layouts == {ranks} and threads == {1} and manifest.get("threads", 1) == 1,
            "MPI/thread receipts disagree")

    steps, seed, base = [integer(inputs[key]) for key in ("steps", "seed", "base_cells")]
    cadence = integer(wind["sample_every"])
    require(0 < steps and 0 < cadence and ranks > 0, "empty simulation clock or MPI layout")
    ppc = integer(inputs["markers_per_fine_cell_species"])
    for key, value in (("steps", steps), ("seed", seed), ("base_cells", base),
                       ("markers_per_fine_cell", ppc)):
        require(integer(wind[key]) == value and manifest.get(key, value) == value,
                f"{key} setup receipt mismatch")
    dt, density, width, patch, radius, ratio = [finite(inputs[key]) for key in
        ("step_s", "density_m3", "box_width_m", "patch_width_m", "radius_m", "mass_ratio")]
    require(dt > 0 and density > 0 and width > 0 and radius > 0 and ratio > 0 and ppc > 0,
            "invalid physical setup receipt")
    for key, scale, value in (("step_s", 1., dt), ("density_cm3", 1e6, density),
                              ("box_width_km", 1000., width), ("refined_width_km", 1000., patch),
                              ("radius_km", 1000., radius), ("ion_electron_mass_ratio", 1., ratio)):
        require(close(finite(wind[key]) * scale, value), f"{key} setup receipt mismatch")
    b0_nt = tuple(map(finite, inputs["imf_nt"].split(",")))
    u0_km_s = tuple(map(finite, inputs["wind_km_s"].split(",")))
    for key, actual in (("imf_nt", b0_nt), ("wind_km_s", u0_km_s)):
        require(len(actual) == 3 and tuple(map(finite, wind[key].split())) == actual,
                f"{key} setup receipt mismatch")
    csim = finite(scales["c_sim_m_s"])
    require(close(csim, finite(wind["light_speed_km_s"]) * 1000.), "reduced light speed mismatch")
    require(inputs["body"] == body and numerics["method"] == method and
            scales["frame"] == "moon-centred", "executed case does not match requested frame/method/body")
    fine = finite(inputs["fine_width_m"])
    require(base in (16, 32, 64) and close(fine, width / (base * (2 if patch else 1))),
            "unsupported base mesh or fine width")
    particle_weight_unit = finite(scales["marker_weight_unit"])
    require(particle_weight_unit > 0 and close(particle_weight_unit,
            finite(scales["n_unit_m3"]) * finite(scales["length_unit_m"]) ** 3), "weight unit mismatch")
    configuration = [row for row in get_lines(log, "WIND_CONFIGURATION") if row and row[0] == "fine"]
    require(len(configuration) == 1, "missing equal-weight fine loading receipt")
    weight_receipt = receipt_map(configuration[0][1:])
    weight_norm = finite(weight_receipt["weight_f"])
    require(integer(weight_receipt["seed"]) == seed and
            close(weight_norm * particle_weight_unit, density * fine**3 / ppc), "fine marker weight mismatch")
    masses = {s: finite(species_rows[s]["mass_kg"]) for s in SPECIES}
    temps = {s: nonnegative(species_rows[s]["temperature_k"]) for s in SPECIES}
    require(masses["electron"] > 0 and close(masses["proton"] / masses["electron"], ratio) and
            temps["electron"] == finite(wind["electron_temperature_k"]) and
            temps["proton"] == finite(wind["ion_temperature_k"]), "species mass/temperature mismatch")

    amr = deck["amr: ecsim"]
    require(amr.get("particle_population", "none") == "none" and
            amr["weight_transport"] == "conservative" and amr["weight_exchange"] == "neighbors",
            "M0 count identity requires unchanged conservative weight transport")
    observer_steps = integer(wind.get("population_observer_steps", "0"))
    require(observer_steps <= steps and manifest.get("population_observer_steps", observer_steps) == observer_steps,
            "observer clock disagrees with manifest")
    require(manifest.get("sample_every", cadence) == cadence, "sample cadence disagrees with manifest")
    material = deck.get("material: sphere", {})
    require(body == "off" or (material.get("particle_boundary") == "absorb" and
                              material.get("particle_geometry") == "trajectory"),
            "expected trajectory-absorbing sphere")
    require(wind["field_boundary"] == "characteristic" and wind["reservoir_faces"] == "all" and
            len(get_lines(log, "ECSIM_BOUNDED_RADIATION_V1")) == 1,
            "missing characteristic walls or all-face reservoirs")
    source = deck.get("native_source: ecsim", {})
    require((solver == "native" and source.get("current") == "bounded-relative") or
            (solver == "nodal" and not source), "unexpected source setup")
    require(deck.get("gauss_relocation: ecsim", {}).get("method", "off") == "off" and
            deck.get("bounded_magnetic: ecsim", {}).get("reconstruction") == "level-local",
            "unexpected Gauss relocation or B reconstruction")
    histogram = finite(wind["histogram_max_km_s"]) * 1000.
    require(histogram > 0, "missing spectrum setup")

    # Only complete C16 M0 histories on the frozen physical fixture are
    # PC0 precision inputs. Diagnostic mode exercises the same extraction
    # on archived runs but cannot supply statistics to the precision scorer.
    if not diagnostic and not (
            (steps, cadence, ranks, base, dt, ppc) == (600, 10, 4, 16, .1, 8)
            and (width, patch, radius) == (13584000., 6792000., 1737400.)
            and (u0_km_s, b0_nt, ratio, csim) == ((-300., 0., 0.), (0., 1.5, 0.), 16., 3e6)
            and close(density, 200.27698558307637) and all(t == 60000. for t in temps.values())
            and histogram == 1e6):
        raise Unavailable("run does not match the frozen 60 s, four-rank, one-second C16 M0 case")
    return dict(solver=solver, geometry=geometry, seed=seed, ranks=ranks, threads=1,
                steps=steps, sample_every=cadence, step_s=dt, base_cells=base,
                box_width_m=width, patch_width_m=patch, fine_width_m=fine, radius_m=radius,
                density_m3=density, imf_nT=b0_nt, wind_km_s=u0_km_s, mass_kg=masses,
                inlet_electron_temperature_K=temps["electron"], inlet_proton_temperature_K=temps["proton"],
                c_sim_m_s=csim, weight_norm=weight_norm, marker_weight_unit=particle_weight_unit,
                histogram_max_m_s=histogram, markers_per_fine_cell=ppc, frame=scales["frame"],
                population_observer_steps=observer_steps)


def mesh(config):
    """Construct exact index keys before inspecting any sampled cells."""
    base, box, patch, fine = (config[k] for k in
        ("base_cells", "box_width_m", "patch_width_m", "fine_width_m"))
    ticks = base * (2 if patch else 1)
    half_patch = round(patch / (2 * fine))
    require(close(patch, 2 * half_patch * fine) and 0 <= half_patch < base and
            (not patch or (base - half_patch) % 2 == 0), "unaligned refinement patch")
    lo, hi = ticks // 2 - half_patch, ticks // 2 + half_patch
    stride = 2 if patch else 1
    keys = {(x, y, z, stride) for x, y, z in product(range(0, ticks, stride), repeat=3)
            if not (lo <= x < hi and lo <= y < hi and lo <= z < hi)}
    if patch:
        keys.update((*xyz, 1) for xyz in product(range(lo, hi), repeat=3))
    require(sum(w**3 for *_, w in keys) == ticks**3, "mesh volume coverage")
    return {key: (tuple((idx + key[3] / 2) * fine - box / 2 for idx in key[:3]),
                  key[3] * fine) for key in sorted(keys)}


def cell_key(xyz, width, config):
    fine = config["fine_width_m"]
    origin = -config["box_width_m"] / 2
    tick_values = [(value - origin - width / 2) / fine for value in xyz] + [width / fine]
    key = tuple(round(x) for x in tick_values)
    require(all(abs(x - i) <= 1e-9 for x, i in zip(tick_values, key)), "off-grid centre or width")
    return key


def masks(centre, width, config):
    x, y, z = centre
    radius, box, patch = (config[k] for k in ("radius_m", "box_width_m", "patch_width_m"))
    r = math.hypot(*centre)
    if config["geometry"] == "sphere" and r <= radius:
        return ()
    # A uniform fine run uses the physical masks of the C16 companion.
    a = patch / 2 if patch else box / 4
    coarse = 2 * config["fine_width_m"] if patch else box / 16
    h = width / 2
    b = a + 2 * coarse
    outputs = [select_region(dict(zip(("x_m", "y_m", "z_m"), centre)), radius)]
    if x < -box / 2 + 1698000.:  # inherited nightly physical outlet slab (m)
        outputs.append("outlet")
    downstream = x + h <= -b
    lateral = x + h <= a and (abs(y) - h >= b or abs(z) - h >= b)
    if downstream:
        outputs.append("downstream")
    if lateral:
        outputs.append("lateral")
    if downstream or lateral:
        outputs.append("downstream_lateral")
    if max(map(abs, centre)) < a / 2:
        outputs.append("core")
    if radius < r <= radius + coarse:
        outputs.append("surface_band")
    for index, axis in enumerate("xyz"):
        if all(abs(value) < a - coarse for d, value in enumerate(centre) if d != index):
            for sign, label in ((1., "+"), (-1., "-")):
                if a - coarse <= sign * centre[index] < a:
                    outputs.append(axis + label)
                    if axis + label == "x+":
                        outputs.append("inflow")
    return tuple(name for name in outputs if name is not None)


class Gates:
    def __init__(self):
        self.worst = {}
        self.failures = {}

    def check(self, label, error, limit, where):
        error = abs(error)
        require(math.isfinite(error) and math.isfinite(limit) and limit >= 0,
                f"{label}: invalid arithmetic at {where}")
        # Check exact-zero scales without dividing by zero or exporting
        # a nonfinite number in the result.
        ratio = error / limit if limit else (None if error else 0.)
        if ratio is not None and not math.isfinite(ratio):
            ratio = None
        old = self.worst.get(label)
        if old is None or (old["fraction_of_limit"] is not None and
                           (ratio is None or ratio > old["fraction_of_limit"])):
            self.worst[label] = dict(error=error, limit=limit, where=where, fraction_of_limit=ratio)
        if error > limit:
            failed = self.failures.setdefault(label, dict(count=0, first=where))
            failed["count"] += 1


def region_moments(cells, config, equal_weight=True):
    if not cells:
        return dict(cells=0, volume_m3=0., status="unavailable")
    volume = math.fsum(c[0] for c in cells)
    result = dict(cells=len(cells), volume_m3=volume, status="available")
    result["B_rms_nT"] = math.sqrt(math.fsum(c[0] * c[1] for c in cells) / volume)
    result["E_rms_mV_m"] = math.sqrt(math.fsum(c[0] * c[2] for c in cells) / volume)
    for j, species in enumerate(SPECIES):
        # (macro count, represented number, mean velocity, local T, T||, Tperp)
        samples = [c[3 + j] for c in cells]
        counts = Counter(r[0] for r in samples)
        number = math.fsum(r[1] for r in samples)
        markers = sum(r[0] for r in samples)
        raw = dict(markers=markers, number=number, density_over_inlet=number / volume / config["density_m3"],
                   neff=markers if equal_weight else None, cell_counts=sorted(counts.items()))
        result[species] = raw
        if not number:
            raw.update(status="empty", mean_m_s=None, speed_km_s=None, temperature_K=None,
                       local_temperature_K=None, local_parallel_K=None, local_perpendicular_K=None)
            continue
        live = [r for r in samples if r[0]]
        mean = tuple(math.fsum(r[1] * r[2][d] for r in live) / number for d in range(3))
        local = math.fsum(r[1] * r[3] for r in live) / number
        between = math.fsum(r[1] * math.dist(r[2], mean) ** 2 for r in live) / number
        directional = [r for r in live if math.isfinite(r[4]) and math.isfinite(r[5])]
        available = math.fsum(r[1] for r in directional)
        parallel, perpendicular = (math.fsum(r[1] * r[component] for r in directional) / available
                                   if available else None for component in (4, 5))
        raw.update(status="available", mean_m_s=mean, speed_km_s=-mean[0] / 1000.,
                   temperature_K=local + (config["mass_kg"][species] / (3 * KB)) * between,
                   local_temperature_K=local, local_parallel_K=parallel, local_perpendicular_K=perpendicular,
                   directional_weight_coverage=available / number)
    return result


def check_step(value, step, dt, label):
    require(close(finite(value), step * dt), f"{label}: unexpected physical clock at step {step}")


def solver_receipts(log, config, gates):
    label = "WIND_NATIVE_AMR_SOLVE" if config["solver"] == "native" else "WIND_NODAL_SOLVE"
    other = "WIND_NODAL_SOLVE" if config["solver"] == "native" else "WIND_NATIVE_AMR_SOLVE"
    rows = get_lines(log, label)
    require(len(rows) == config["steps"] and not get_lines(log, other), "incomplete/mixed solver receipts")
    residuals, field_work, source_work, columns, pushed = [], [], [], [], []
    for step, row in enumerate(rows, 1):
        require(len(row) == (11 if config["solver"] == "native" else 6) and integer(row[0]) == step,
                f"malformed solver record at step {step}")
        r, fw, sw = nonnegative(row[1]), finite(row[3]), finite(row[4])
        gates.check("scaled_true_solve_residual", r, RESIDUAL_LIMIT, step)
        gates.check("field_work_defect", fw, WORK_LIMIT, step)
        gates.check("source_work_defect", sw, WORK_LIMIT, step)
        residuals.append(r)
        columns.append(integer(row[2]))
        field_work.append(fw)
        source_work.append(sw)
        pushed.append(integer(row[5]))
        if config["solver"] == "native":
            integer(row[6])
            integer(row[7])
            tuple(map(finite, row[8:]))
    return dict(residual=residuals, field_work_defect=field_work, source_work_defect=source_work,
                gmres_columns=columns, pushed=pushed)


def flux_ledger(directory, config, gates):
    steps, dt = config["steps"], config["step_s"]
    face_rows, work = {}, {}
    for row in table(directory / "boundary-flux.tsv", FLUX_KEYS, "\t"):
        step = integer(row[0])
        face, species, direction = row[2:5]
        key = step, face, species, direction
        require(1 <= step <= steps and face in FACES and species in SPECIES and direction in ("in", "out")
                and key not in face_rows, f"invalid or duplicate flux row {key}")
        check_step(row[1], step, dt, "boundary flux")
        count, weight, charge = integer(row[5]), nonnegative(row[6]), finite(row[7])
        momentum, kinetic = tuple(map(finite, row[8:11])), nonnegative(row[11])
        require((count > 0) == (weight > 0), f"inconsistent flux weight and count {key}")
        if not count:
            require(not (charge or any(momentum) or kinetic), f"nonzero empty flux row {key}")
        gates.check("face_equal_marker_weight", weight - count * config["weight_norm"],
                    BALANCE_TOL * weight, key)
        sign = -1 if species == "electron" else 1
        gates.check("signed_face_charge", charge - sign * weight, BALANCE_TOL * weight, key)
        face_rows[key] = (count, weight * config["marker_weight_unit"], charge, *momentum, kinetic)
    require(len(face_rows) == steps * 24, "incomplete boundary flux ledger")
    for row in table(directory / "field-boundary-work.tsv", FIELD_KEYS, "\t"):
        step = integer(row[0])
        face = row[2]
        key = step, face
        require(1 <= step <= steps and face in FACES and key not in work, f"invalid or duplicate field-work row {key}")
        check_step(row[1], step, dt, "field boundary work")
        work[key] = nonnegative(row[3])
    require(len(work) == steps * 6 and any(work.values()), "incomplete or vanishing characteristic-work ledger")
    return face_rows, work


def impact_ledger(log, config, gates):
    lines = get_lines(log, "WIND_SPHERE_STEP")
    if config["geometry"] == "wind":
        require(not lines, "body-free run contains sphere contacts")
        return [((0, 0), (0., 0.), None)] * (config["steps"] + 1)
    require(len(lines) == config["steps"] + 1, "incomplete impact ledger")
    result = []
    for step, row in enumerate(lines):
        require(len(row) == 6 and integer(row[0]) == step, f"malformed sphere ledger at {step}")
        counts = tuple(map(integer, row[1:3]))
        charges = tuple(map(finite, row[3:5]))
        stored = finite(row[5])
        require((charges[0] <= 0 <= charges[1]), f"impact charge signs at step {step}")
        received = (-charges[0], charges[1])
        require((not step and not any(counts + charges + (stored,))) or
                (step and all(now >= then for now, then in zip(counts, result[-1][0])) and
                 all(now >= then for now, then in zip(received, result[-1][1]))),
                f"nonmonotonic impact history at step {step}")
        for s, charge in enumerate(received):
            gates.check("impact_equal_marker_weight", charge - counts[s] * config["weight_norm"],
                        BALANCE_TOL * charge, (step, SPECIES[s]))
        gates.check("retained_charge_log", stored - math.fsum(charges),
                    BALANCE_TOL * math.fsum(received), step)
        result.append((counts, received, stored))
    return result


def spectrum_sample(path, config):
    vmax = config["histogram_max_m_s"]
    bounds = [-math.inf] + [vmax * (i / 32. - 1.) for i in range(65)] + [math.inf]
    keys = {(species, lo, hi) for species in SPECIES for lo, hi in zip(bounds, bounds[1:])}
    bins = {s: {} for s in SPECIES}
    for species, low, high, weight in table(path, SPECTRUM_KEYS):
        lo, hi = float(low), float(high)
        key = species, lo, hi
        require(key in keys, f"{path.name}: invalid or repeated bin")
        keys.remove(key)
        bins[species][lo] = nonnegative(weight)
    require(not keys, f"{path.name}: missing spectrum bins")
    return {s: [bins[s][lo] for lo in bounds[:-1]] for s in SPECIES}


def surface_sample(path, config, step, previous, gates):
    # Native labels describe a uniform grid in longitude and z/r.
    # Verify the keyed grid and integrate the reported area for each bin.
    area_expected = 4 * math.pi * config["radius_m"]**2 / (24 * 12)
    keys = {(s, i, j) for s in SPECIES for i, j in product(range(24), range(12))}
    output = {s: {} for s in SPECIES}
    for species, lon, vert, area, fluence, charge in table(path, SURFACE_KEYS):
        lon, vert, area = finite(lon), finite(vert), nonnegative(area)
        i, j = round((lon + 180.) / 15. - .5), round((vert + 1.) * 6. - .5)
        key = species, i, j
        require(key in keys and abs(lon - ((i + .5) * 15. - 180.)) <= 1e-12 and
                abs(vert - ((j + .5) / 6. - 1.)) <= 1e-12 and close(area, area_expected),
                f"{path.name}: invalid/duplicate surface bin or area")
        keys.remove(key)
        value = nonnegative(fluence)
        sign = -1 if species == "electron" else 1
        gates.check("signed_surface_fluence", finite(charge) - sign * CHARGE_C * value,
                    BALANCE_TOL * CHARGE_C * value, (step, key))
        output[species][(i, j)] = value * area
    require(not keys, f"{path.name}: missing surface bins")
    cumulative, interval = {}, {}
    for s in SPECIES:
        bins = output[s]
        cumulative[s] = math.fsum(bins.values())
        if previous is not None:
            increments = [value - previous[s][key] for key, value in bins.items()]
            require(all(delta >= 0. for delta in increments), f"{path.name}: decreasing cumulative fluence")
            interval[s] = math.fsum(increments)
    return output, cumulative, interval


def plasma_sample(directory, step, config, geometry, gates):
    sample = {}
    retained = []
    rank_cells = {}
    b0 = config["imf_nT"]
    ux, uy, uz = config["wind_km_s"]
    bx, by, bz = b0
    # Velocities in km/s times nT gives microvolts per metre.
    e0 = (-(uy*bz-uz*by)*1e-6, -(uz*bx-ux*bz)*1e-6, -(ux*by-uy*bx)*1e-6)
    physical_weight = config["weight_norm"] * config["marker_weight_unit"]
    radius = config["radius_m"]
    for rank in range(config["ranks"]):
        rank_count = 0
        path = directory / f"plasma-{step}-r{rank}.csv"
        for raw in table(path, CELL_HEADER):
            rank_count += 1
            xyz, width = tuple(map(finite, raw[:3])), finite(raw[3])
            key = cell_key(xyz, width, config)
            require(key in geometry and key not in sample, f"{path.name}: unexpected or multiply owned leaf")
            centre, ideal_width = geometry[key]
            vol = ideal_width**3
            magnetic, electric = tuple(map(finite, raw[4:7])), tuple(map(finite, raw[7:10]))
            charge, current = finite(raw[10]), tuple(map(finite, raw[12:15]))
            finite(raw[15])  # The binned Gauss diagnostic is distinct from the solver residual.
            stored = float(raw[11])
            if config["geometry"] == "sphere":
                require(math.isfinite(stored), f"{path.name}: missing signed retained charge")
                retained.append((stored * vol, abs(stored * vol)))
            else:
                require(math.isnan(stored), f"{path.name}: unexpected body charge store")
            values = []
            for tag_index, offset in enumerate((16, 24)):
                count = integer(raw[offset])
                density = nonnegative(raw[offset + 1])
                require((count > 0) == (density > 0), f"{path.name}: inconsistent marker count and density")
                quantity = density * vol
                velocity = tuple(map(float, raw[offset + 2:offset + 5]))
                temperature, parallel, perpendicular = map(float, raw[offset + 5:offset + 8])
                if count:
                    require(all(map(math.isfinite, velocity)) and math.isfinite(temperature) and temperature >= 0,
                            f"{path.name}: invalid occupied cell moments")
                    if any(magnetic):
                        require(all(math.isfinite(t) and t >= 0 for t in (parallel, perpendicular)),
                                f"{path.name}: invalid occupied cell directional temperatures")
                        gates.check("temperature_trace_identity", temperature - (parallel + 2 * perpendicular) / 3,
                                    BALANCE_TOL * temperature, (step, rank, key, tag_index))
                    else:
                        require(math.isnan(parallel) and math.isnan(perpendicular),
                                f"{path.name}: directional temperatures without magnetic direction")
                else:
                    require(all(map(math.isnan, (*velocity, temperature, parallel, perpendicular))),
                            f"{path.name}: defined velocity/temperature for empty cell")
                gates.check("cell_equal_marker_weight", quantity - physical_weight * count,
                            BALANCE_TOL * quantity, (step, rank, key, tag_index))
                values.append((count, quantity, velocity, temperature, parallel, perpendicular))
            number_e, number_i = (value[1] for value in values)
            qscale = CHARGE_C / vol
            gates.check("mobile_charge", charge - qscale * (number_i - number_e),
                        BALANCE_TOL * qscale * (number_i + number_e), (step, rank, key))
            for d, component in enumerate(current):
                e, i = [value[1] * value[2][d] if value[0] else 0. for value in values]
                gates.check("laboratory_current", component - qscale * (i - e),
                            BALANCE_TOL * qscale * (abs(i) + abs(e)), (step, rank, key, d))
            if not step:
                expected = config["markers_per_fine_cell"] * key[3]**3
                outside = math.hypot(*(max(abs(x)-width/2, 0.) for x in centre)) >= radius
                solid = math.hypot(*(abs(x)+width/2 for x in centre)) < radius
                if config["geometry"] == "wind" or outside:
                    error = max(abs(v[0] - expected) for v in values)
                elif solid:
                    error = max(v[0] for v in values)
                else:
                    error = max(abs(values[0][0] - values[1][0]), values[0][0] - expected, 0)
                gates.check("launch_census", error, 0., (rank, key))
                gates.check("launch_B_nT", math.dist(tuple(b * 1e9 for b in magnetic), b0),
                            BALANCE_TOL * math.hypot(*b0), (rank, key))
                gates.check("launch_E_V_m", math.dist(electric, e0),
                            BALANCE_TOL * math.hypot(*e0), (rank, key))
            b_error2 = math.dist(tuple(b * 1e9 for b in magnetic), b0)**2
            e_error2 = (1000 * math.dist(electric, e0))**2
            sample[key] = (vol, b_error2, e_error2, *values, magnetic, electric)
        rank_cells[str(rank)] = rank_count
    require(len(geometry) == len(sample), f"step {step}: incomplete full leaf tiling")
    return sample, rank_cells, math.fsum(v[0] for v in retained), math.fsum(v[1] for v in retained)


def extract(directory, diagnostic=False):
    result = dict(schema_version=1, case_directory=str(directory.resolve()), scope="unchanged M0 diagnostics",
                  extractor_sha256=sha256(Path(__file__)))
    exit_file = directory / "exit.json"
    if not exit_file.is_file():
        return {**result, "status": "SKIPPED", "reason": "run completion receipt is unavailable"}
    try:
        status = json_object(exit_file)
        require(type(status["returncode"]) is int and status["returncode"] == 0,
                "launcher exited with an error")
        manifest = json_object(directory / "run_manifest.json")
        log = (directory / "stdout.log").read_text(errors="replace").splitlines()
        config = read_case(directory, log, manifest, status, diagnostic)
        result.update({key: config[key] for key in ("solver", "geometry", "seed", "ranks")},
                      config=config, run_manifest=manifest, exit=status)
        steps = list(range(0, config["steps"], config["sample_every"])) + [config["steps"]]
        plasma_files = {f"plasma-{k}-r{r}.csv" for k in steps for r in range(config["ranks"])}
        spectrum_files = {f"spectrum-{k}.csv" for k in steps}
        surface_files = {f"surface-{k}.csv" for k in steps} if config["geometry"] == "sphere" else set()
        needed = plasma_files | spectrum_files | surface_files | {
            "run.in", "run_manifest.json", "exit.json", "stdout.log", "science-history.csv",
            "boundary-flux.tsv", "field-boundary-work.tsv",
        }
        result["identity"] = ordinary_hashes(directory, manifest, sorted(needed), diagnostic)
        gates = Gates()
        solver = solver_receipts(log, config, gates)
        partition = {}
        for fields in get_lines(log, "LUNAR_PARTITION"):
            receipt = receipt_map(fields)
            rank = integer(receipt["rank"])
            require(rank < config["ranks"] and rank not in partition, "invalid partition rank receipt")
            partition[str(rank)] = integer(receipt["cells"])
        require(len(partition) == config["ranks"], "incomplete startup partition receipts")
        flux, outgoing = flux_ledger(directory, config, gates)
        hits = impact_ledger(log, config, gates)
        grid = mesh(config)
        region_keys = {name: [] for name in REGIONS}
        for key, (centre, width) in grid.items():
            for region in masks(centre, width, config):
                region_keys[region].append(key)
        history_table = list(table(directory / "science-history.csv", ("step", "t_s", *ENERGY_KEYS, "probe_inside")))
        require([integer(row[0]) for row in history_table] == steps, "incomplete/duplicate science-history steps")
        for glob, expected in (("plasma-*-r*.csv", plasma_files), ("spectrum-*.csv", spectrum_files),
                               ("surface-*.csv", surface_files)):
            require(expected == {p.name for p in directory.glob(glob)},
                    f"unexpected or missing {glob.split('-')[0]} output ranks/steps")
        history, fluid = assemble_history(directory, config, gates, solver, flux, outgoing, hits,
                                         grid, region_keys, history_table)
        require(all(row["rank_cells"] == partition for row in history),
                "rank leaf counts differ from fixed startup partition")
        result.update(history=history, startup_history=[row["step"] for row in history if row["step"] <= 400],
                      solver_receipts=solver, gates=gates.worst, gate_failures=gates.failures,
                      total_boundary_work_norm=math.fsum(outgoing.values()), flux_ledger=fluid)
        if gates.failures:
            result.update(status="FAIL", reason="one or more mechanical gates exceeded their frozen limit")
        elif diagnostic:
            result.update(status="SKIPPED", reason="diagnostic mode is excluded from Phase 4 scoring")
        else:
            add_primary(result)
    except Unavailable as exc:
        result.update(status="SKIPPED", reason=str(exc))
    except (OSError, ValueError, KeyError, TypeError, OverflowError, csv.Error) as exc:
        result.update(status="ERROR", reason=str(exc))
    return result


def assemble_history(directory, config, gates, solver, flux, outgoing, hits, grid, region_keys, science_rows):
    history = []
    previous_step = 0
    previous_surface = None
    prev_counts = {s: 0 for s in SPECIES}
    cumulative_counts = {(s, d): 0 for s, d in product(SPECIES, ("in", "out"))}
    cumulative_weights = {k: [] for k in cumulative_counts}
    face_history = []
    weight_unit = config["marker_weight_unit"]
    density = config["density_m3"]
    expected = {s: {} for s in SPECIES}
    for science in science_rows:
        step = integer(science[0])
        time = finite(science[1])
        check_step(time, step, config["step_s"], "science history")
        energies = dict(zip(ENERGY_KEYS, map(nonnegative, science[2:6])))
        require(science[6] in ("yes", "no", "unavailable"), "malformed virtual probe receipt")
        for k in range(previous_step + 1, step + 1):
            gates.check("pushed_marker_count", solver["pushed"][k - 1] - sum(prev_counts.values()), 0., k)
            for s in SPECIES:
                for d in ("in", "out"):
                    values = [flux[(k, f, s, d)] for f in FACES]
                    cumulative_counts[(s, d)] += sum(v[0] for v in values)
                    cumulative_weights[(s, d)].append(math.fsum(v[1] for v in values))
            prev_counts = {s: expected[s]["initial_markers"] + cumulative_counts[(s, "in")] -
                           cumulative_counts[(s, "out")] - hits[k][0][j] for j, s in enumerate(SPECIES)}
            require(all(count >= 0 for count in prev_counts.values()), f"negative ledger census at step {k}")
        cells, rank_cells, retained, gross_retained = plasma_sample(directory, step, config, grid, gates)
        spectrum = spectrum_sample(directory / f"spectrum-{step}.csv", config)
        bins, cumulative_collection, increment_collection = None, {}, {}
        if config["geometry"] == "sphere":
            bins, cumulative_collection, increment_collection = surface_sample(
                directory / f"surface-{step}.csv", config, step, previous_surface, gates)
            logged_gross = math.fsum(hits[step][1]) * weight_unit * CHARGE_C
            gates.check("retained_charge_snapshot", retained - hits[step][2] * weight_unit * CHARGE_C,
                        BALANCE_TOL * logged_gross, step)
            gates.check("retained_charge_gross", max(0., gross_retained - logged_gross),
                        BALANCE_TOL * logged_gross, step)
        values = list(cells.values())
        summary = {}
        for index, s in enumerate(SPECIES):
            c = [row[3 + index] for row in values]
            count = sum(v[0] for v in c)
            number = math.fsum(v[1] for v in c)
            if step == 0:
                expected[s].update(initial_markers=count, initial_number=number)
                prev_counts[s] = count
            incoming, outgoing_particles = (math.fsum(cumulative_weights[(s, d)]) for d in ("in", "out"))
            collected = hits[step][1][index] * weight_unit
            balance = math.fsum((expected[s]["initial_number"], incoming, -outgoing_particles, -collected))
            scale = math.fsum((expected[s]["initial_number"], incoming, outgoing_particles, collected))
            marker_error, number_error = count - prev_counts[s], number - balance
            gates.check("exact_marker_count", marker_error, 0., (step, s))
            gates.check("represented_number_balance", number_error, BALANCE_TOL * scale, (step, s))
            gates.check("spectrum_total", math.fsum(spectrum[s]) - number, SPECTRUM_TOL * number, (step, s))
            reconstructed_K = math.fsum(v[1] * (
                .5 * config["mass_kg"][s] * math.hypot(*v[2])**2 + 1.5 * KB * v[3])
                for v in c if v[0])
            kinetic = energies[ENERGY_KEYS[index]]
            gates.check("kinetic_energy_sample", reconstructed_K - kinetic, BALANCE_TOL * kinetic, (step, s))
            macro_increment = hits[step][0][index] - hits[previous_step][0][index]
            if bins is not None:
                gates.check("surface_fluence_total", cumulative_collection[s] - collected,
                            BALANCE_TOL * collected, (step, s))
                if step:
                    logged_increment = (hits[step][1][index] - hits[previous_step][1][index]) * weight_unit
                    gates.check("surface_fluence_interval", increment_collection[s] - logged_increment,
                                BALANCE_TOL * collected, (step, s))
            summary[s] = dict(markers=count, represented_number=number, count_error=marker_error,
                              represented_balance_error=number_error, cumulative_in=incoming,
                              cumulative_out=outgoing_particles,
                              cumulative_macro_in=cumulative_counts[(s, "in")],
                              cumulative_macro_out=cumulative_counts[(s, "out")],
                              cumulative_collection=cumulative_collection.get(s),
                              cumulative_macro_hits=hits[step][0][index] if bins is not None else None,
                              collection_increment=increment_collection.get(s),
                              macro_hit_increment=macro_increment if bins is not None and step else None,
                              spectrum_overflow=[spectrum[s][0], spectrum[s][-1]])
        magnetic = .5 * EPSILON_0 * config["c_sim_m_s"]**2 * math.fsum(
            c[0] * math.hypot(*c[5])**2 for c in values)
        electric_lower = .5 * EPSILON_0 * math.fsum(c[0] * math.hypot(*c[6])**2 for c in values)
        gates.check("magnetic_energy_sample", magnetic - energies["magnetic_J"],
                    BALANCE_TOL * energies["magnetic_J"], step)
        # E is corner-lumped by production. A corner mean yields only the
        # Jensen lower bound on energy, not an independent equality.
        gates.check("electric_energy_lower_bound", max(0., electric_lower - energies["electric_J"]),
                    BALANCE_TOL * energies["electric_J"], step)
        interval_work = math.fsum(outgoing[(k, face)] for k in range(previous_step + 1, step + 1)
                                  for face in FACES)
        energies["total_J"] = math.fsum(energies.values())
        energies["relative_to_launch_minus_one"] = (energies["total_J"] - history[0]["energy"]["total_J"]
                                                   ) / history[0]["energy"]["total_J"] if history else 0.
        regions = {name: region_moments([cells[key] for key in keys], config,
                                      equal_weight="cell_equal_marker_weight" not in gates.failures)
                   for name, keys in region_keys.items()}
        # Per-layer planar-mean subtraction in the x+ slab, using equal
        # fine-cell volumes and keeping empty cells in the spatial variance.
        layer_density = {}
        for key in region_keys["inflow"]:
            volume, _, _, _, protons, _, _ = cells[key]
            layer_density.setdefault(grid[key][0][0], []).append(protons[1] / volume / density)
        region_noise = {str(x): statistics.pvariance(values) for x, values in sorted(layer_density.items())}
        history.append(dict(step=step, time_s=time, rank_cells=rank_cells, regions=regions, census=summary,
                            spectrum_represented_number=spectrum, retained_charge_C=retained if bins else None,
                            energy=energies, interval_boundary_work_norm=interval_work,
                            inflow_ion_density_variance_by_x_m=region_noise))
        for face, s, d in product(FACES, SPECIES, ("in", "out")) if step else ():
            values = [flux[(k, face, s, d)] for k in range(previous_step + 1, step + 1)]
            face_history.append(dict(first_excluded_step=previous_step, last_included_step=step, face=face,
                                     species=s, direction=d, macros=sum(v[0] for v in values),
                                     represented_number=math.fsum(v[1] for v in values),
                                     charge_norm=math.fsum(v[2] for v in values),
                                     momentum_norm=[math.fsum(v[i] for v in values) for i in (3, 4, 5)],
                                     kinetic_norm=math.fsum(v[6] for v in values)))
        previous_surface = bins
        previous_step = step
    return history, face_history


def add_primary(result):
    history = [row for row in result["history"] if row["step"] >= WINDOW.start]
    require([row["step"] for row in history] == list(WINDOW), "incomplete scoring window")
    prior = [row["time_s"] for row in result["history"] if row["step"] == WINDOW.start - WINDOW.step]
    require(prior == [40.], "missing 40 s collection anchor")
    body = result["geometry"] == "sphere"
    count_series = {}
    primary_series = {key: [] for key in PRIMARY}
    for row in history:
        interval = row["time_s"] - prior[0]
        require(interval == 1., "non-unit scoring interval")
        prior[0] = row["time_s"]
        r = row["regions"]
        values = (r["inflow"].get("B_rms_nT"), r["upstream"].get("proton", {}).get("speed_km_s"),
                  r["wake"].get("proton", {}).get("density_over_inlet"),
                  r["wake"].get("electron", {}).get("temperature_K"))
        for key, value in zip(PRIMARY, values):
            primary_series[key].append(value)
        for region in REGIONS:
            for s in SPECIES:
                for label in ("markers", "neff"):
                    count_series.setdefault(f"{region}_{s}_{label}", []).append(
                        r[region].get(s, {}).get(label))
        for key, s in zip(PRIMARY[4:], SPECIES):
            census = row["census"][s]
            primary_series[key].append(census["collection_increment"] / interval if body else None)
            count_series.setdefault(f"{s}_collection_macros", []).append(census["macro_hit_increment"])
            count_series.setdefault(f"{s}_collection_represented", []).append(census["collection_increment"])
    expected = PRIMARY if body else PRIMARY[:4]
    missing = [key for key in expected if any(value is None for value in primary_series[key])]
    if missing:
        result.update(status="SKIPPED", reason=f"unavailable primary samples in {', '.join(missing)}")
    else:
        result.update(status="PASS")
    result.update(primary_series=primary_series, count_series=count_series,
                  times_s=[row["time_s"] for row in history],
                  primary={key: statistics.fmean(series) if key in expected and key not in missing else None
                           for key, series in primary_series.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--diagnostic", action="store_true",
                        help="audit a complete archived case without issuing Phase 4 primary scores")
    args = parser.parse_args()
    result = extract(args.run_directory, args.diagnostic)
    print(json.dumps(result, allow_nan=False, indent=2))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2, "SKIPPED": 0 if args.diagnostic else 3}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
