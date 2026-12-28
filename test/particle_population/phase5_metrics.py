#!/usr/bin/env python3
"""Compare paired C16 body-free or absorbing-sphere snapshot histories."""

import argparse
import csv
import json
import math
from pathlib import Path
import re
from typing import NamedTuple

import phase4_metrics as p4


STEPS = (2, 50, 150, 600, 1200)
PRIMARY = p4.PRIMARY[:4]
VECTORS = (("B_nT", "magnetic", 1.e9), ("E_mV_m", "electric", 1.e3),
           ("J_A_m2", "current", 1.))
HISTORY_HEADER = ("step", "t_s", *p4.ENERGY_KEYS, "probe_inside")


class Cell(NamedTuple):
    # First five fields match the Phase 4 regional moment input.
    volume: float
    b_perturbation2: float
    e_perturbation2: float
    electron: tuple
    proton: tuple
    magnetic: tuple
    electric: tuple
    current: tuple
    # Stored densities are in C/m^3 over the entire Cartesian cell.
    # The plasma diagnostic excludes solid-centred samples from regional
    # statistics. Its global conservation audit still needs every cell.
    retained_charge_C: float = None
    mobile_charge_C: float = None


def case(directory, baseline, sphere=False):
    receipt = directory / "exit.json"
    if not receipt.is_file():
        raise p4.Unavailable(f"{directory}: run completion receipt unavailable")
    exit_info = p4.json_object(receipt)
    p4.require(type(exit_info["returncode"]) is int and exit_info["returncode"] == 0,
               f"{directory}: run exited unsuccessfully")
    manifest = p4.json_object(directory / "run_manifest.json")
    deck_path = directory / "run.in"
    p4.require(p4.sha256(deck_path) == manifest["input_sha256"], f"{directory}: input hash mismatch")
    deck = p4.parse_deck(deck_path.read_text())
    wind = deck["lunar_wind: setup"]
    method = deck["ecsim_method: full_orbit"]["method"]
    steps, cadence, base, seed = [p4.integer(wind[name]) for name in
                                 ("steps", "sample_every", "base_cells", "seed")]
    width, patch, radius = [p4.finite(wind[name]) * 1000. for name in
                            ("box_width_km", "refined_width_km", "radius_km")]
    dt = p4.finite(wind["step_s"])
    mode = deck["population_experiment: ecsim"]["mode"]
    body, geometry = ("on", "sphere") if sphere else ("off", "wind")
    if sphere:
        material = deck['material: sphere']
        p4.require(mode.startswith('sphere-') and material['particle_boundary'] == 'absorb'
                   and material['particle_geometry'] == 'trajectory'
                   and p4.finite(material['relative_permittivity']) == 1.,
                   'expected trajectory absorption on the insulating sphere')
        mode = mode[len('sphere-'):]
    amr = deck["amr: ecsim"]
    allowed_modes = {"baseline"} if baseline else {"continuous", "impulse"}
    p4.require(mode in allowed_modes and amr["particle_population"] == ("none" if baseline else "adaptive"),
               f"{directory}: unexpected phase 5 arm")
    p4.require(baseline or amr.get("population_scope") in {"downstream-coarse", "downstream-lateral-coarse"},
               f"{directory}: unsupported intervention scope")
    p4.require(wind["body"] == body and (base, width, patch, radius) ==
               (16, 13584000., 6792000., 1737400.), f"{directory}: expected {geometry} fixed central C16")
    p4.require(steps in STEPS and cadence == (1 if steps == 2 else 10) and dt == .1,
               f"{directory}: unsupported sample clock")
    solver = p4.METHODS[method]
    ranks = p4.integer(manifest["ranks"])
    p4.require(ranks in (4, 8) and ranks == exit_info["mpi_processes"] and manifest["threads"] == 1,
               f"{directory}: unsupported or inconsistent MPI layout")
    temps = dict(zip(p4.SPECIES, (p4.nonnegative(wind["electron_temperature_k"]),
                                  p4.nonnegative(wind["ion_temperature_k"]))))
    thermal = "warm" if any(temps.values()) else "cold"
    for name, value in dict(solver=solver, seed=seed, steps=steps, thermal=thermal, geometry=geometry).items():
        p4.require(manifest[name] == value, f"{directory}: manifest disagrees on {name}")
    p4.require(not manifest.get("observation_inputs"), f"{directory}: unexpected observation dependencies")
    for name, digits in (("source_revision", 40), ("executable_sha256", 64)):
        p4.require(re.fullmatch(rf"[0-9a-f]{{{digits}}}", manifest[name]) is not None,
                   f"{directory}: invalid {name}")
    log = (directory / "stdout.log").read_text(errors="replace").splitlines()
    setup = p4.single_receipt(log, "LUNAR_PILOT_SETUP")
    stats = p4.single_receipt(log, "LUNAR_PILOT_NUMERICS")
    inputs = p4.single_receipt(log, "LUNAR_PILOT_INPUT")
    for name, value in dict(seed=seed, steps=steps, base_cells=base, step_s=dt, box_width_m=width,
                            patch_width_m=patch, radius_m=radius, fine_width_m=width / (2 * base)).items():
        p4.require(p4.close(p4.finite(inputs[name]), value), f"{directory}: executed {name} mismatch")
    p4.require(setup["frame"] == "moon-centred" and stats["method"] == method and
               p4.integer(stats["ranks"]) == ranks and inputs["body"] == body,
               f"{directory}: unexpected executed solver, geometry, or frame")
    species = list(map(p4.receipt_map, p4.get_lines(log, "LUNAR_PILOT_SCALE")))
    p4.require(len(species) == 2 and {row["species"] for row in species} == set(p4.SPECIES),
               f"{directory}: missing species setup")
    masses = {row["species"]: p4.finite(row["mass_kg"]) for row in species}
    p4.require(all(mass > 0 for mass in masses.values()) and
               all(p4.finite(row["temperature_k"]) == temps[row["species"]] for row in species),
               f"{directory}: invalid executed species scales")
    density, light = p4.finite(inputs["density_m3"]), p4.finite(setup["c_sim_m_s"])
    p4.require(density > 0 and p4.close(density, p4.finite(wind["density_cm3"]) * 1.e6)
               and p4.close(light, p4.finite(wind["light_speed_km_s"]) * 1000.) and light > 0,
               f"{directory}: inconsistent executed physical scales")
    vectors = {name: tuple(map(p4.finite, inputs[name].split(","))) for name in ("imf_nt", "wind_km_s")}
    p4.require(all(len(v) == 3 and v == tuple(map(p4.finite, wind[name].split()))
                   for name, v in vectors.items()), f"{directory}: executed background mismatch")
    config = dict(base_cells=base, box_width_m=width, patch_width_m=patch, fine_width_m=width / (2 * base),
                  radius_m=radius, step_s=dt, steps=steps, sample_every=cadence, ranks=ranks, seed=seed,
                  geometry=geometry, solver=solver, frame=setup["frame"], density_m3=density,
                  imf_nT=vectors["imf_nt"], wind_km_s=vectors["wind_km_s"], c_sim_m_s=light,
                  inlet_temperature_K=temps, mass_kg=masses, thermal=thermal,
                  markers_per_fine_cell=p4.integer(wind["markers_per_fine_cell"]))
    p4.require(config["markers_per_fine_cell"] > 0 and config["markers_per_fine_cell"] ==
               p4.integer(inputs["markers_per_fine_cell_species"]), f"{directory}: launch intensity mismatch")
    # Match all other inputs, including solver, inlet and wall policies.
    del deck["population_experiment: ecsim"]
    deck["amr: ecsim"] = {k: v for k, v in amr.items() if k in ("weight_transport", "weight_exchange")}
    p4.require(deck["amr: ecsim"] == dict(weight_transport="conservative", weight_exchange="neighbors"),
               f"{directory}: expected conservative neighbor transport")
    return config, manifest, deck, dict(mode=mode, scope=amr.get("population_scope"))


def sample_steps(config):
    return list(range(0, config["steps"] + 1, config["sample_every"]))


def output_hashes(directory, config):
    expected = {f"plasma-{step}-r{rank}.csv" for step in sample_steps(config) for rank in range(config["ranks"])}
    p4.require(expected == {path.name for path in directory.glob("plasma-*-r*.csv")},
               f"{directory}: unexpected or missing plasma output steps or ranks")
    needed = expected | {"science-history.csv", "run.in", "run_manifest.json", "stdout.log", "exit.json"}
    hashes = {}
    for line in (directory / "SHA256SUMS").read_text().splitlines():
        digest, sep, name = line.partition("  ")
        p4.require(sep and re.fullmatch(r"[0-9a-f]{64}", digest) and name and
                   Path(name).name == name and name not in hashes, f"{directory}: malformed output hash record")
        hashes[name] = digest
    p4.require(needed <= hashes.keys(), f"{directory}: missing scientific output hashes")
    for name in sorted(needed):
        p4.require(p4.sha256(directory / name) == hashes[name], f"{directory}: {name} hash mismatch")
    return hashes


def histories(directory, config):
    history = {}
    for row in p4.table(directory / "science-history.csv", HISTORY_HEADER):
        step = p4.integer(row[0])
        p4.check_step(row[1], step, config["step_s"], "science history")
        p4.require(step not in history and row[-1] in {"yes", "no", "unavailable"},
                   f"{directory}: duplicate or invalid science-history record")
        history[step] = dict(zip(p4.ENERGY_KEYS, map(p4.nonnegative, row[2:6])))
    p4.require(list(history) == sample_steps(config), f"{directory}: incomplete or misordered science history")
    return history


def particle_moments(fields, volume, magnetic, label):
    count, density = p4.integer(fields[0]), p4.nonnegative(fields[1])
    velocity = tuple(map(float, fields[2:5]))
    temperature, parallel, perpendicular = map(float, fields[5:8])
    p4.require((count > 0) == (density > 0), f"{label}: inconsistent cell marker count and density")
    if count:
        p4.require(all(map(math.isfinite, velocity)) and math.isfinite(temperature) and temperature >= 0,
                   f"{label}: invalid occupied cell moments")
        if any(magnetic):
            p4.require(all(math.isfinite(t) and t >= 0 for t in (parallel, perpendicular)) and
                       abs(temperature - (parallel + 2 * perpendicular) / 3) <= p4.BALANCE_TOL * temperature,
                       f"{label}: invalid directional temperature or trace")
        else:
            p4.require(math.isnan(parallel) and math.isnan(perpendicular), f"{label}: undefined B direction")
    else:
        p4.require(all(map(math.isnan, (*velocity, temperature, parallel, perpendicular))),
                   f"{label}: defined moments in an empty cell")
    return count, p4.nonnegative(density * volume), velocity, temperature, parallel, perpendicular


def cross(a, b):
    return tuple(a[(d + 1) % 3] * b[(d + 2) % 3] - a[(d + 2) % 3] * b[(d + 1) % 3] for d in range(3))


def snapshot(directory, step, config, grid):
    cells = {}
    owners = {}
    b0 = config["imf_nT"]
    e0 = tuple(-x * 1.e-6 for x in cross(config["wind_km_s"], b0))
    for rank in range(config["ranks"]):
        path = directory / f"plasma-{step}-r{rank}.csv"
        label = str(path)
        for raw in p4.table(path, p4.CELL_HEADER):
            width = p4.finite(raw[3])
            key = p4.cell_key(tuple(map(p4.finite, raw[:3])), width, config)
            p4.require(key in grid and key not in cells, f"{path}: unexpected or multiply owned leaf {key}")
            owners[key] = rank
            volume = grid[key][1] ** 3
            magnetic = tuple(map(p4.finite, raw[4:7]))
            electric = tuple(map(p4.finite, raw[7:10]))
            current = tuple(map(p4.finite, raw[12:15]))
            retained = None
            if config["geometry"] == "sphere":
                retained = p4.finite(raw[11]) * volume
            else:
                p4.require(math.isnan(float(raw[11])), f"{path}: unexpected body charge store")
            mobile = p4.finite(raw[10]) * volume
            species = [particle_moments(raw[i:i + 8], volume, magnetic, label) for i in (16, 24)]
            cells[key] = Cell(volume, math.dist(tuple(x * 1.e9 for x in magnetic), b0)**2,
                              (math.dist(electric, e0) * 1.e3)**2, *species, magnetic, electric, current,
                              retained, mobile)
    p4.require(len(cells) == len(grid), f"{directory}: incomplete leaf tiling at step {step}")
    return cells, owners


def vector_metrics(vectors, volumes, total_volume):
    if not volumes:
        return None
    norms = [math.hypot(*v) for v in vectors]
    return dict(mean=[math.fsum(w * v[d] for w, v in zip(volumes, vectors)) / total_volume for d in range(3)],
                rms=math.sqrt(math.fsum(w * value**2 for w, value in zip(volumes, norms)) / total_volume),
                peak=max(norms), component_peak_abs=[max(abs(v[d]) for v in vectors) for d in range(3)])


def regional_comparison(before, after, keys, config):
    left, right = ([side[key] for key in keys] for side in (before, after))
    volumes = [cell.volume for cell in left]
    volume = math.fsum(volumes)
    summaries = [p4.region_moments(cells, config, equal_weight=False) for cells in (left, right)]
    for summary, cells in zip(summaries, (left, right)):
        if not cells:
            continue
        summary["laboratory_current_A_m2"] = vector_metrics([row.current for row in cells], volumes, volume)
        for name in p4.SPECIES:
            species = summary[name]
            parallel, perpendicular = species["local_parallel_K"], species["local_perpendicular_K"]
            species["local_Tperp_over_Tparallel"] = (perpendicular / parallel if parallel and
                                                     perpendicular is not None else None)
    # Compare paired vectors at the same leaf. The difference of RMS field
    # magnitudes by itself can miss transmission with changing signs.
    delta = {}
    for name, attribute, scale in VECTORS:
        differences = [tuple(scale * (b - a) for a, b in zip(getattr(l, attribute), getattr(r, attribute)))
                       for l, r in zip(left, right)]
        delta[name] = vector_metrics(differences, volumes, volume)
    return dict(baseline=summaries[0], active=summaries[1], active_minus_baseline=delta)


def primary(regions, arm):
    r = {key: value[arm] for key, value in regions.items()}
    return dict(zip(PRIMARY, (r["inflow"].get("B_rms_nT"), r["upstream"].get("proton", {}).get("speed_km_s"),
                              r["wake"].get("proton", {}).get("density_over_inlet"),
                              r["wake"].get("electron", {}).get("temperature_K"))))


def energy_comparison(left, right, initial):
    baseline, active = (dict(arm, total_J=math.fsum(arm.values())) for arm in (left, right))
    delta = {name: active[name] - baseline[name] for name in p4.ENERGY_KEYS}
    # Subtract the components before summing small changes between totals.
    delta["total_J"] = math.fsum(delta.values())
    for value in (baseline, active):
        value["relative_to_launch_minus_one"] = (value["total_J"] - initial) / initial if initial else None
    delta["relative_to_launch_minus_one"] = delta["total_J"] / initial if initial else None
    return dict(baseline=baseline, active=active, active_minus_baseline=delta)


def impacts(directory, config):
    """Measure physical uptake rather than the number of macro-particles.

    Merging makes weights unequal. Subtract cumulative *represented*
    particles in solver units before applying the physical weight unit.
    A sample at push n measures (n-cadence,n], divided by elapsed SI
    seconds. In particular the 410..600 window covers exactly (40,60].
    There is no collection-rate estimate at launch. Keep raw impact counts
    to expose the difference between marker and represented flux.
    """
    from phase6_surface import impact_ledger, number
    lines = (directory/"stdout.log").read_text(errors="replace").splitlines()
    history = impact_ledger(lines, config["steps"])
    unit = number(p4.single_receipt(lines, "LUNAR_PILOT_SETUP")["marker_weight_unit"])
    p4.require(unit > 0, "invalid physical marker weight")
    cadence = config["sample_every"]
    duration = cadence * config["step_s"]
    result = {}
    for step in sample_steps(config):
        now = history[step]
        rates = {key: None for key in p4.PRIMARY[4:]}
        if step:
            previous = history[step-cadence]
            for species in p4.SPECIES:
                physical = (now.number_norm[species] - previous.number_norm[species])*unit
                rates[species + "_collection_rate_s"] = p4.nonnegative(float(physical)/duration)
        result[step] = dict(cumulative_hits=now.counts, represented_particles={
            sp: float(now.number_norm[sp]*unit) for sp in p4.SPECIES}, rates=rates)
    return result


def primary_window(history, steps, keys=PRIMARY):
    samples = [row for row in history if row["step"] in steps]
    metrics = {}
    for name in keys:
        # Do not impute zero when a wake sample is empty. The only
        # structural omission is the rate at t=0, before the first push.
        selected = [r for r in samples if r["step"] or name not in p4.PRIMARY[4:]]
        left, right = ([row["primary"][arm][name] for row in selected] for arm in ("baseline", "active"))
        paired = [b - a for a, b in zip(left, right) if a is not None and b is not None]
        complete = bool(selected) and len(paired) == len(selected)
        if complete:
            size = len(paired)
            metrics[name] = dict(status="PASS", baseline=math.fsum(left) / size, active=math.fsum(right) / size,
                                 active_minus_baseline=math.fsum(paired) / size, paired_samples=size)
        else:
            metrics[name] = dict(status="SKIPPED", reason="incomplete paired metric", paired_samples=len(paired))
    return dict(steps=[row["step"] for row in samples], metrics=metrics)


def phase4_margins(statistics, config, late):
    if late["steps"] != list(p4.WINDOW) or not statistics or config["thermal"] == "cold":
        return dict(status="SKIPPED", reason="requires Phase 4 statistics and complete warm 41–60 s window")
    archived = p4.json_object(statistics)
    p4.require(archived["schema_version"] == 1, "unexpected Phase 4 statistics schema")
    selection = archived["selection"]
    if ((selection["base_cells"], selection["step_s"], selection["sample_every"]) != (16, .1, 10)
            or selection["times_s"] != list(range(41, 61))):
        return dict(status="SKIPPED", reason="incompatible Phase 4 statistics selection")
    # The fixed Phase 4 physical card and the paired simulation settings are
    # required for a meaningful comparison with the archived numeric margin.
    if not (config["wind_km_s"] == (-300., 0., 0.) and config["imf_nT"] == (0., 1.5, 0.) and
            config["c_sim_m_s"] == 3.e6 and p4.close(config["density_m3"], 200.27698558307637) and
            p4.close(config["mass_kg"]["proton"] / config["mass_kg"]["electron"], 16.) and
            config["markers_per_fine_cell"] == 8 and all(t == 60000. for t in config["inlet_temperature_K"].values())):
        return dict(status="SKIPPED", reason="incompatible Phase 4 physical parameters")
    arm = archived["arms"][f'{config["solver"]}-{config.get("geometry", "wind")}']
    if arm["status"] != "PASS":
        return dict(status="SKIPPED", reason="corresponding Phase 4 arm is unavailable")
    values = {}
    for name, metric in late["metrics"].items():
        scale = arm["metrics"][name]["baseline_scale"]
        if scale["status"] == "PASS" and metric["status"] == "PASS":
            margin = p4.finite(scale["margin_abs"])
            p4.require(margin > 0, f"invalid Phase 4 margin for {name}")
            difference = abs(metric["active_minus_baseline"])
            values[name] = dict(margin_abs=margin, absolute_difference=difference,
                                fraction_of_margin=difference / margin, within_margin=difference <= margin)
    return dict(status="PASS" if values else "SKIPPED", statistics_sha256=p4.sha256(statistics),
                interpretation="descriptive one-pair differences", metrics=values)


def compare(baseline, active, statistics=None, sphere=False):
    first, manifest_a, deck_a, _ = case(baseline, True, sphere)
    second, manifest_b, deck_b, intervention = case(active, False, sphere)
    p4.require(first == second and deck_a == deck_b, "paired physical inputs, seed or MPI layout differ")
    p4.require(all(manifest_a[k] == manifest_b[k] for k in ("source_revision", "executable_sha256")),
               "paired executable identities differ")
    hashes_a, hashes_b = (output_hashes(d, first) for d in (baseline, active))
    p4.require(all(hashes_a[f"plasma-0-r{r}.csv"] == hashes_b[f"plasma-0-r{r}.csv"]
                   for r in range(first["ranks"])), "paired sampled launch states differ")
    energy_a, energy_b = (histories(d, first) for d in (baseline, active))
    p4.require(energy_a[0] == energy_b[0], "paired launch energies differ")
    launch_energy = math.fsum(energy_a[0].values())
    keys_to_score = p4.PRIMARY if sphere else PRIMARY
    collections = ({arm: impacts(directory, first) for arm, directory in
                    (("baseline", baseline), ("active", active))} if sphere else {})
    grid = p4.mesh(first)
    region_keys = {name: [] for name in (*p4.REGIONS, "whole_box")}
    for key, (centre, width) in grid.items():
        # Match the fixed Phase 4 exterior diagnostic. The independent
        # charge ledger and total energy still integrate the entire grid.
        if sphere and math.hypot(*centre) <= first["radius_m"]:
            continue
        for name in (*p4.masks(centre, width, first), "whole_box"):
            region_keys[name].append(key)
    history = []
    owners = None
    for step in sample_steps(first):
        (before, owner_a), (after, owner_b) = (snapshot(d, step, first, grid) for d in (baseline, active))
        if owners is None:
            owners = owner_a
        p4.require(owner_a == owner_b == owners, f"ownership mismatch across the pair at step {step}")
        regions = {key: regional_comparison(before, after, keys, first) for key, keys in region_keys.items()}
        metrics = {arm: primary(regions, arm) for arm in ("baseline", "active")}
        for arm, record in collections.items():
            metrics[arm].update(record[step]["rates"])
        delta = {}
        for name in keys_to_score:
            a, b = metrics["baseline"][name], metrics["active"][name]
            delta[name] = b - a if a is not None and b is not None else None
        metrics["active_minus_baseline"] = delta
        history.append(dict(step=step, time_s=step * first["step_s"], regions=regions, primary=metrics,
                            energy=energy_comparison(energy_a[step], energy_b[step], launch_energy)))
        if sphere:
            history[-1]["impacts"] = {arm: rec[step] for arm, rec in collections.items()}
    late = primary_window(history, p4.WINDOW if first["steps"] >= 600 else (), keys_to_score)
    return dict(schema_version=1, status="PASS", baseline=str(baseline.resolve()), active=str(active.resolve()),
                config=first, intervention=intervention, executable_sha256=manifest_a["executable_sha256"],
                source_revision=manifest_a["source_revision"], history=history,
                input_sha256=dict(baseline=manifest_a["input_sha256"], active=manifest_b["input_sha256"]),
                startup=primary_window(history, range(0, 401), keys_to_score), window_41_60_s=late,
                phase4_margins=phase4_margins(statistics, first, late))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("active", type=Path)
    parser.add_argument("--statistics", type=Path)
    parser.add_argument("--sphere", action="store_true")
    args = parser.parse_args()
    try:
        result = compare(args.baseline, args.active, args.statistics, args.sphere)
        serialized = json.dumps(result, indent=2, allow_nan=False)
    except p4.Unavailable as error:
        result = dict(schema_version=1, status="SKIPPED", reason=str(error))
        serialized = json.dumps(result, indent=2)
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError, csv.Error) as error:
        result = dict(schema_version=1, status="ERROR", reason=str(error))
        serialized = json.dumps(result, indent=2)
    print(serialized)
    return int(result["status"] == "ERROR") * 2


if __name__ == "__main__":
    raise SystemExit(main())
