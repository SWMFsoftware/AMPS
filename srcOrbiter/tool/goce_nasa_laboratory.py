#!/usr/bin/env python3
"""NASA TP-3701 N2 force comparison and production plate verification."""

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import ive

from goce_nasa_laboratory_data import (ANGLES_DEG, CARRIER_ROWS, FIT_ROWS, FORCE_ROWS,
                                     MATERIALS, PDF_SHA256, SPEEDS_M_S)

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PDF = Path("/data/vtenishe/goce/raw/gas-surface-interaction/nasa/19980003332.pdf")
SPECIES = "N2_NRLMSIS"
MASS_KG = 28.0134 / (1000 * 6.02214076e23)
KB_SI_J_K = 1.380649e-23
# The AMPS fixture reports the constant compiled into constants.h. Use
# that value for numerical comparisons against the AMPS kernel and the SI
# constant above for the independent publication readback.
KB_FIXTURE_J_K = 1.3806503e-23
FIXTURE_WALL_K = 300
NUMBER_DENSITY_M3 = 1e21
RELATIVE_LAB_ENVELOPE = 0.10
MOMENT_SE_LIMIT = 5
MOMENT_SE_LIMIT_SUPPLEMENTARY = 6
# Rows transform a mesh-frame vector into the CEA plate frame defined in
# PlateScatteringTest.cpp. Positive normal points into the gas.
PLATE_FRAME = np.array([[.8, .48, .36], [-.6, .64, .48], [0., -.6, .8]])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def trig(angle):
    theta = math.radians(angle)
    return math.sin(theta), math.cos(theta)


def uncertainty(value):
    """The report's ±10% estimate plus half the printed decimal place."""
    number = Decimal(value)
    return abs(float(number)) * RELATIVE_LAB_ENVELOPE + (
        float(Decimal('0.5').scaleb(number.as_tuple().exponent)) if number else 0.0)


def load_tables():
    observations, fits, carriers = [], [], []
    conditions = [(speed, material) for speed in SPEEDS_M_S for material in MATERIALS]
    if len(FORCE_ROWS) != len(conditions) or set(FIT_ROWS) != {table + 32 for table in FORCE_ROWS}:
        raise ValueError("Incomplete NASA table index")
    for (table, measurements), (speed, material) in zip(FORCE_ROWS.items(), conditions):
        force_lines, fit_lines = measurements.splitlines(), FIT_ROWS[table + 32].splitlines()
        if len(force_lines) != len(ANGLES_DEG) or len(fit_lines) != len(ANGLES_DEG):
            raise ValueError(f"Incorrect NASA table row count for table {table}")
        for angle, line, fit in zip(ANGLES_DEG, force_lines, fit_lines):
            ft, fn, speed_ratio, out_speed, out_angle = line.split()
            labels = dict(specimen=material, incident_mean_speed_m_s=speed, incidence_deg=angle)
            observations.append(dict(**labels, table=table, pdf_page=table + 16, ft=ft, fn=fn,
                                     paper_derived_speed_ratio=speed_ratio,
                                     paper_derived_mean_speed_m_s=out_speed,
                                     paper_derived_scattering_angle_deg=out_angle,
                                     ft_envelope=uncertainty(ft), fn_envelope=uncertainty(fn)))
            skew, drift_speed, drift_angle, fit_temperature = fit.split()
            fits.append(dict(**labels, table=table + 32, pdf_page=table + 48,
                             printed_speed_ratio_s=skew, drift_speed_m_s=drift_speed,
                             drift_angle_deg=drift_angle, fitted_temperature_k=fit_temperature))
    carrier_lines = CARRIER_ROWS.splitlines()
    if len(carrier_lines) != len(ANGLES_DEG):
        raise ValueError("Incorrect NASA table row count for table 65")
    for angle, line, solar in zip(ANGLES_DEG, carrier_lines, observations[:5]):
        ft_he, ft_h2, ft_diff_percent, fn_he, fn_h2, fn_diff_percent = line.split()
        if (ft_h2, fn_h2) != (solar["ft"], solar["fn"]):
            raise ValueError("Table 65 H2 carrier force columns differ from Table 5")
        carriers.append(dict(incidence_deg=angle, ft_He=ft_he, ft_H2=ft_h2, fn_He=fn_he, fn_H2=fn_h2,
                             printed_ft_difference_pct=ft_diff_percent, printed_fn_difference_pct=fn_diff_percent,
                             fn_carrier_difference=float(fn_he) - float(fn_h2),
                             ft_carrier_difference=float(ft_he) - float(ft_h2), table=65, pdf_page=81))
    return observations, fits, carriers


def interval(center, radius):
    return center - radius, center + radius


def intersection(bounds):
    """Keep the crossed endpoints if there is no compatible value."""
    return max(low for low, _ in bounds), min(high for _, high in bounds)


def force_rows(observations, fits):
    keys = ("specimen", "incident_mean_speed_m_s", "incidence_deg")
    if len(observations) != len(fits):
        raise ValueError("Different counts for the direct force data and fitted rows")
    for row, fit in zip(observations, fits):
        if any(row[key] != fit[key] for key in keys):
            raise ValueError("Direct force and derived fit conditions differ")
        sin_theta, cos_theta = trig(row["incidence_deg"])
        ft, fn = float(row["ft"]), float(row["fn"])
        ft_error, fn_error = row["ft_envelope"], row["fn_envelope"]
        speed = row["incident_mean_speed_m_s"]
        outward_speed = speed * (fn - cos_theta)
        outgoing_tangent = speed * (sin_theta - ft)
        # A first velocity moment can be recovered from a force component.
        # A kinetic-energy moment cannot be recovered from it alone.
        normal_low, normal_high = interval(outward_speed, speed * fn_error)
        table_angle = float(fit["drift_angle_deg"])
        table_temp = float(fit["fitted_temperature_k"])
        table_drift = float(fit["drift_speed_m_s"])
        nocilla_mean, _ = nocilla_moments(table_drift, table_angle, KB_SI_J_K * table_temp / MASS_KG)
        drift_ratio = table_drift / math.sqrt(2 * KB_SI_J_K * table_temp / MASS_KG)
        valid_s = math.isclose(float(fit["printed_speed_ratio_s"]), drift_ratio, rel_tol=.015)
        yield dict(**row, specular_ft=0.0, specular_fn=2 * cos_theta, diffuse_ft=sin_theta,
                   specular_ft_within=abs(ft) <= ft_error,
                   specular_fn_within=abs(fn - 2 * cos_theta) <= fn_error,
                   diffuse_ft_within=abs(ft - sin_theta) <= ft_error,
                   outgoing_mean_n_m_s=outward_speed, outgoing_mean_t_m_s=outgoing_tangent,
                   outward_speed_lo_m_s=normal_low, outward_speed_hi_m_s=normal_high,
                   shear_ratio=ft / sin_theta if sin_theta else None,
                   shear_ratio_lo=(ft - ft_error) / sin_theta if sin_theta else None,
                   shear_ratio_hi=(ft + ft_error) / sin_theta if sin_theta else None,
                   nocilla_fit_table=fit["table"], nocilla_fit_ft=sin_theta - nocilla_mean[1] / speed,
                   nocilla_fit_fn=cos_theta + nocilla_mean[0] / speed,
                   nocilla_fit_s_computed=drift_ratio,
                   nocilla_fit_s_agrees_1p5_percent=valid_s,
                   nocilla_production_supports_angle=table_angle >= 0)


def shape_rows(rows):
    for max_angle in (85, 75):
        for specimen in MATERIALS:
            eligible = [r for r in rows if r["specimen"] == specimen and r["incidence_deg"] <= max_angle]
            for speed in (*SPEEDS_M_S, None):
                group = [r for r in eligible if speed is None or r["incident_mean_speed_m_s"] == speed]
                shear = [(r["shear_ratio_lo"], r["shear_ratio_hi"]) for r in group if r["incidence_deg"]]
                maxwell_lo, maxwell_hi = intersection([(0, 1), *shear])
                cll_lo, cll_hi = intersection([(0, 2), *shear])
                # Only compare normal shape within one speed series: the exact
                # wall temperature and drift between source settings are unknown.
                norm_lo, norm_hi = (None, None) if speed is None else intersection([
                    (0, math.inf), *((r["outward_speed_lo_m_s"], r["outward_speed_hi_m_s"]) for r in group)])
                # Translate a speed intersection into the wall temperatures
                # a fully accommodated law would require. This is a model
                # feasibility report, without estimating sample temperature.
                normal_compatible = norm_lo <= norm_hi if speed is not None else None
                convert_to_k = 2 * MASS_KG / (math.pi * KB_SI_J_K)
                yield dict(specimen=specimen, incident_mean_speed_m_s=speed, max_incidence_deg=max_angle,
                           cases=len(group), oblique_cases=len(shear),
                           specular_shear_within=sum(r["specular_ft_within"] for r in group if r["incidence_deg"]),
                           specular_normal_within=sum(r["specular_fn_within"] for r in group),
                           diffuse_shear_within=sum(r["diffuse_ft_within"] for r in group if r["incidence_deg"]),
                           maxwell_sigma_lo=maxwell_lo, maxwell_sigma_hi=maxwell_hi,
                           maxwell_shear_compatible=maxwell_lo <= maxwell_hi,
                           cll_sigma_lo=cll_lo, cll_sigma_hi=cll_hi,
                           cll_shear_compatible=cll_lo <= cll_hi,
                           diffuse_normal_lo_m_s=norm_lo, diffuse_normal_hi_m_s=norm_hi,
                           diffuse_normal_shape_compatible=normal_compatible,
                           implied_diffuse_temperature_lo_k=convert_to_k * norm_lo**2 if normal_compatible else None,
                           implied_diffuse_temperature_hi_k=convert_to_k * norm_hi**2 if normal_compatible else None)


def nocilla_moments(drift_speed, angle, thermal_variance):
    """Integrate NASA Eq. 13 times positive normal speed for the flux PDF."""
    sine, cosine = trig(angle)
    thermal_speed = math.sqrt(2 * thermal_variance)
    shift = drift_speed * cosine / thermal_speed
    normal_integrals = [quad(lambda x: x**power * math.exp(-(x - shift)**2),
                             0, math.inf, epsabs=1e-10)[0] for power in (1, 2, 3)]
    mean_normal = thermal_speed * normal_integrals[1] / normal_integrals[0]
    normal_second = thermal_speed**2 * normal_integrals[2] / normal_integrals[0]
    drift_tangent = drift_speed * sine
    return (np.array([mean_normal, drift_tangent, 0.0]),
            np.array([normal_second, thermal_variance + drift_tangent**2, thermal_variance]))


@dataclass(frozen=True)
class Control:
    name: str
    speed: int
    angle: int
    model: str
    parameters: dict


def controls(fits):
    for speed in SPEEDS_M_S:
        for angle in ANGLES_DEG:
            for model in ("specular", "diffuse"):
                yield Control(f"{model}-{speed}-{angle:02}", speed, angle, model, {})
        for angle in (25, 75):
            yield Control(f"maxwell-{speed}-{angle}", speed, angle, "maxwell", {"accommodation": .5})
            yield Control(f"cll-{speed}-{angle}", speed, angle, "cll",
                          {"normal_energy_accommodation": .5, "tangential_momentum_accommodation": .5})
    for fit in fits:
        angle = float(fit["drift_angle_deg"])
        if angle >= 0:
            speed, incidence, specimen = (fit[k] for k in ("incident_mean_speed_m_s", "incidence_deg", "specimen"))
            yield Control(f"nocilla-{specimen}-{speed}-{incidence:02}", speed, incidence, "nocilla",
                          {"drift_speed_m_s": float(fit["drift_speed_m_s"]), "drift_angle_deg": angle,
                           "temperature_k": float(fit["fitted_temperature_k"])})


def write_deck(path, cases, samples):
    text = ["! NASA TP-3701 monoenergetic controls. Fixture wall temperature is numerical.",
            "#begin application: orbiter", "  schema = 1", "  #begin upstream",
            f"    temperature_k = {FIXTURE_WALL_K}", f"    #begin species: {SPECIES}",
            f"      number_density_m-3 = {NUMBER_DENSITY_M3}", "    #end species", "  #end upstream",
            "  #begin time_step", "    characteristic_speed_m_s = 3500", "  #end time_step",
            "  #begin run", "    iterations = 100", f"    wall_samples = {samples}", "  #end run",
            "  #begin physics: gas_surface_interaction", f"    wall_temperature_k = {FIXTURE_WALL_K}",
            "  #end physics"]
    for seed, case in cases:
        text.extend([f"  #begin case: {case.name}", "    #begin upstream",
                     f"      velocity_m_s = {-case.speed}, 0, 0", "    #end upstream",
                     "    #begin run", f"      wall_angle_deg = {case.angle}", f"      wall_seed = {seed}",
                     "    #end run", "    #begin physics: gas_surface_interaction", f"      model = {case.model}"])
        if case.parameters:
            text.append(f"      #begin species: {SPECIES}")
            text.extend(f"        {key} = {value}" for key, value in case.parameters.items())
            text.append("      #end species")
        text.extend(["    #end physics", "  #end case"])
    path.write_text("\n".join(text + ["#end application", ""]))


def reference_moments(case, incoming, boltzmann):
    """First and componentwise second velocity moments in the plate frame."""
    thermal_variance = boltzmann * FIXTURE_WALL_K / MASS_KG
    specular = incoming * np.array([-1, 1, 1])
    diffuse_mean = np.array([math.sqrt(math.pi * thermal_variance / 2), 0, 0])
    diffuse_second = thermal_variance * np.array([2, 1, 1])
    if case.model == "specular":
        return specular, specular**2
    if case.model == "diffuse":
        return diffuse_mean, diffuse_second
    if case.model == "maxwell":
        p = case.parameters["accommodation"]
        return (1 - p) * specular + p * diffuse_mean, (1 - p) * specular**2 + p * diffuse_second
    if case.model == "nocilla":
        return nocilla_moments(case.parameters["drift_speed_m_s"], case.parameters["drift_angle_deg"],
                               boltzmann * case.parameters["temperature_k"] / MASS_KG)
    alpha_n = case.parameters["normal_energy_accommodation"]
    sigma_t = case.parameters["tangential_momentum_accommodation"]
    # CLL tangents are shifted Gaussians and the normal is Rice distributed.
    shift = specular[0] * math.sqrt(1 - alpha_n)
    variance_n = alpha_n * thermal_variance
    w = shift**2 / (4 * variance_n)
    normal_mean = math.sqrt(variance_n * math.pi / 2) * ((1+2*w)*ive(0, w) + 2*w*ive(1, w))
    mean = np.array([normal_mean, (1 - sigma_t) * incoming[1], (1 - sigma_t) * incoming[2]])
    second = mean**2 + sigma_t * (2 - sigma_t) * thermal_variance
    second[0] = shift**2 + 2 * variance_n
    return mean, second


def verify_runtime_echo(log, deck, case):
    """Read AMPS' resolved configuration independently of the requested deck."""
    lines = log.splitlines()

    def value(prefix):
        matches = [line[len(prefix):] for line in lines if line.startswith(prefix)]
        if len(matches) != 1:
            raise ValueError(f"Expected one {prefix!r} echo in {case.name}")
        return matches[0]

    if value("case=") != case.name or Path(value("input=")).resolve() != deck.resolve():
        raise ValueError(f"The solver loaded an unexpected deck or case for {case.name}")
    if ([float(v) for v in value("upstream_velocity_m_s=").split()] != [-case.speed, 0, 0]
            or float(value("upstream_temperature_k=")) != FIXTURE_WALL_K
            or float(value(f"upstream_number_density_m-3[{SPECIES}]=")) != NUMBER_DENSITY_M3
            or float(value("boltzmann_constant=")) != KB_FIXTURE_J_K
            or not math.isclose(float(value(f"mass_kg[{SPECIES}]=")), MASS_KG, rel_tol=1e-9)):
        raise ValueError(f"Unexpected resolved gas properties in {case.name}")

    model, *fields = value(f"species {SPECIES}: model ").split(", ")
    labels = {"accommodation": ("accommodation", ""), "normal_energy_accommodation": ("alpha_n", ""),
              "tangential_momentum_accommodation": ("sigma_t", ""), "drift_speed_m_s": ("U_r", " m/s"),
              "drift_angle_deg": ("theta_r", " deg"), "temperature_k": ("T_r", " K")}
    expected = {labels[key][0]: (number, labels[key][1]) for key, number in case.parameters.items()}
    expected["wall temperature"] = (FIXTURE_WALL_K, " K")
    observed = dict(field.split("=", 1) for field in fields)
    if model != case.model or len(observed) != len(fields) or observed.keys() != expected.keys():
        raise ValueError(f"Unexpected scattering model or parameter names in {case.name}")
    for key, (number, unit) in expected.items():
        numeric = observed[key][:-len(unit)] if unit else observed[key]
        if not observed[key].endswith(unit) or not math.isclose(float(numeric), number, rel_tol=1e-8):
            raise ValueError(f"Unexpected value or unit for {key} in {case.name}")


def verify_run(directory, case, seed, samples):
    summary = json.loads((directory / "wall-summary.json").read_text())
    checks = {"angle_deg": case.angle, "samples": samples, "seed": seed, "absorbed": 0,
              "wall_temperature_k": FIXTURE_WALL_K, "mpi_ranks": 1, "samples_by_rank": [samples]}
    if any(summary[key] != value for key, value in checks.items()):
        raise ValueError(f"Input or count mismatch in {case.name}")
    if not math.isclose(summary["mass_kg"], MASS_KG, rel_tol=1e-14) or summary["boltzmann_j_k"] != KB_FIXTURE_J_K:
        raise ValueError(f"N2 mass or compiled Boltzmann constant mismatch in {case.name}")
    sine, cosine = trig(case.angle)
    incoming = case.speed * np.array([-cosine, sine, 0])
    if not np.allclose(summary["incoming_m_s"], incoming, atol=2e-10, rtol=0):
        raise ValueError(f"Incident velocity mismatch in {case.name}")
    outgoing = np.fromfile(directory / "wall-events.f64", dtype="<f8").reshape(-1, 3)
    if len(outgoing) != samples or not np.isfinite(outgoing).all() or not np.all(outgoing[:, 0] > 0):
        raise ValueError(f"Invalid outgoing events in {case.name}")
    mean, second = reference_moments(case, incoming, KB_FIXTURE_J_K)
    residuals = []
    for power, target in ((1, mean), (2, second)):
        values = outgoing**power
        observed = np.mean(values, axis=0)
        se = values.std(axis=0, ddof=1) / math.sqrt(samples)
        residual = abs(observed - target)
        rounding = 2e-11 * case.speed**power
        residuals.extend(np.divide(np.maximum(residual - rounding, 0), se,
                                   out=np.where(residual <= rounding, 0.0, math.inf), where=se > 0))
    flux = NUMBER_DENSITY_M3 * -incoming[0]
    if not all(math.isclose(summary[key], flux, rel_tol=1e-10)
               for key in ("impact_flux_m-2_s-1", "measured_impact_flux_m-2_s-1")):
        raise ValueError(f"Incident flux mismatch in {case.name}")
    stress = np.asarray(summary["wall_stress_pa"])
    impulse_scale = MASS_KG * flux * case.speed
    expected_stress = MASS_KG * flux * (incoming - outgoing.mean(axis=0))
    closure = float(np.max(np.abs(stress - expected_stress))) / impulse_scale
    area = summary["aperture_m2"]
    if area != 1.0:
        raise ValueError(f"Unexpected plate aperture in {case.name}")
    power_scale = .5 * MASS_KG * flux * area * case.speed**2
    [force] = [json.loads(line) for line in (directory / "PT/plots/force-components.jsonl").read_text().splitlines()]
    [species_force] = force["species"]
    if (force["schema"] != "amps-orbiter-force-components/1" or species_force["name"] != SPECIES
            or force["output_number"] != 0 or force["sample_length_iterations"] != 1
            or {k: v for k, v in species_force.items() if k != "name"} != force["total"]
            or species_force["gas_translational_power_W"] != -species_force["wall_translational_power_W"]):
        raise ValueError(f"Force-component receipt mismatch in {case.name}")
    # Accumulate both signed force vectors and the absolute per-event
    # components from the event velocities, independently of the native
    # force writer. Rotate the total back to verify the native stress.
    delta = incoming - outgoing
    normal_events = delta[:, :1] * PLATE_FRAME[0]
    tangent_events = delta[:, 1:] @ PLATE_FRAME[1:]
    component_scale = MASS_KG * flux * area
    reconstructed = {"normal_force_N": component_scale * normal_events.mean(axis=0),
                     "tangential_force_N": component_scale * tangent_events.mean(axis=0),
                     "abs_normal_force_N": component_scale * abs(normal_events).mean(axis=0),
                     "abs_tangential_force_N": component_scale * abs(tangent_events).mean(axis=0)}
    native_components = {key: np.array(species_force[key]) for key in reconstructed}
    if any(value.shape != (3,) or not np.isfinite(value).all() for value in native_components.values()):
        raise ValueError(f"Malformed force-component vectors in {case.name}")
    component_closure = max(float(np.max(abs(native_components[key] - expected)))
                            for key, expected in reconstructed.items()) / (impulse_scale * area)
    native_force = native_components["normal_force_N"] + native_components["tangential_force_N"]
    component_stress_closure = float(np.max(abs(PLATE_FRAME @ native_force / area - stress))) / impulse_scale
    power = power_scale * (1 - np.sum(np.mean(outgoing**2, axis=0)) / case.speed**2)
    power_closure = abs(species_force["wall_translational_power_W"] - power) / power_scale
    max_z = max(residuals)
    closures_pass = max(closure, component_closure, component_stress_closure, power_closure) <= 1e-10
    return dict(case=case.name, model=case.model, speed_m_s=case.speed, incidence_deg=case.angle,
                seed=seed, impacts=samples, ft=stress[1] / impulse_scale, fn=-stress[0] / impulse_scale,
                ft_oracle=(incoming[1] - mean[1]) / case.speed,
                fn_oracle=(mean[0] - incoming[0]) / case.speed,
                momentum_closure_fraction=closure, power_closure_fraction=power_closure,
                force_component_closure_fraction=component_closure,
                force_component_stress_closure_fraction=component_stress_closure,
                max_moment_standard_errors=max_z,
                pass_supplementary_6se=max_z <= MOMENT_SE_LIMIT_SUPPLEMENTARY and closures_pass,
                status="PASS" if max_z <= MOMENT_SE_LIMIT and closures_pass else "FAIL")


def geometry_hashes(directory):
    return {path.name: digest(path) for path in directory.glob("amr.sig=*.bin")}


def prior_geometry_cache(roots, samples):
    """Require identical native geometry from multiple successful cases."""
    completed = [path.parent for root in roots for path in sorted((root / "runs").glob("*/run.log"))
                 if f"PASS plate scattering: {samples} impacts, 0 absorbed" in path.read_text()]
    if len(completed) < 2:
        raise ValueError("At least two successful runs are required to verify reusable plate geometry")
    hashes = geometry_hashes(completed[0])
    expected_suffixes = {"mesh.bin", "CenterNodeMeasure.v5.bin", "TriangulationExternalNormalVector.bin"}
    if set(filename.split(".", 2)[2] for filename in hashes) != expected_suffixes:
        raise ValueError("Incomplete plate geometry cache")
    if any(geometry_hashes(directory) != hashes for directory in completed[1:]):
        raise ValueError("Prior plate runs produced differing geometry, cell measures or normals")
    return dict(source=str(completed[0]), files=hashes, matching_completed_cases=len(completed))


def run_controls(args, cases, deck, cache):
    new_cases = 0
    success = f"PASS plate scattering: {args.samples} impacts, 0 absorbed"
    for seed, case in cases:
        # Completed attempts can be reused only after repeating the complete
        # native verification. An interrupted attempt remains on disk. Its
        # case gets the same seed in a fresh directory.
        resumed_from = next((root for root in args.resume
                             if (root / "runs" / case.name / "run.log").is_file()
                             and success in (root / "runs" / case.name / "run.log").read_text()), None)
        previous_root = args.replay or resumed_from or args.output
        previous = bool(args.replay or resumed_from)
        directory = previous_root / "runs" / case.name
        case_deck = previous_root / deck.name
        identity = dict(case=case.name, model=case.model, speed_m_s=case.speed, incidence_deg=case.angle,
                        seed=seed, impacts=0)
        command = ["mpiexec", "--bind-to", "none", "-n", "1", "taskset", "-c", str(args.cpu),
                   str(args.amps), "-i", str(case_deck.resolve()), "-case", case.name]
        if args.replay and args.allow_incomplete and not directory.exists():
            yield dict(**identity, status="SKIPPED", detail="Original run never started")
            continue
        if not previous and args.max_new_cases is not None and new_cases >= args.max_new_cases:
            yield dict(**identity, status="SKIPPED", detail="Deferred to a subsequent execution segment")
            continue
        if not previous:
            new_cases += 1
            directory.mkdir(parents=True)
            if cache:
                # These are native AMR files keyed by their geometry
                # signatures. Never reuse solver stdout or wall events.
                for filename in cache["files"]:
                    shutil.copyfile(Path(cache["source"]) / filename, directory / filename)
            write_json(directory / "command.json", command)
            with (directory / "run.log").open("x") as log:
                try:
                    subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                                   check=True, timeout=120, env={**os.environ, "OMP_NUM_THREADS": "1"})
                except (subprocess.SubprocessError, OSError) as error:
                    print(f"ERROR {case.name}: {error}", flush=True)
                    yield dict(**identity, status="ERROR", detail=str(error))
                    continue
        elif command != json.loads((directory / "command.json").read_text()):
            raise ValueError(f"Recorded command differs in {case.name}")
        try:
            run_log = (directory / "run.log").read_text()
            if success not in run_log:
                raise ValueError("Missing successful plate report")
            if cache and not previous and geometry_hashes(directory) != cache["files"]:
                raise ValueError("The solver used a geometry different from the audited plate cache")
            verify_runtime_echo(run_log, case_deck, case)
            row = verify_run(directory, case, seed, args.samples)
        except (ValueError, OSError, KeyError) as error:
            row = dict(**identity, status="ERROR", detail=str(error))
        row.update(run_directory=str(directory), reused=bool(resumed_from))
        print(f"{row['status']} {case.name} (seed {seed})" + (" rechecked" if resumed_from else ""), flush=True)
        yield row


def figures(output, rows):
    specimens = ("ISS solar array", "SiO₂-coated Kapton", "Kapton", "Z-93-coated aluminum")
    palette = ("#147488", "#9b4b27")
    markers = ("o", "s")
    angles = np.array(ANGLES_DEG)
    for shape, stem in ((False, "nasa-n2-force-coefficients"), (True, "nasa-n2-shape-constraints")):
        fig, axes = plt.subplots(4, 2, figsize=(7.8, 9.5), sharex=True)
        for index, (material, name) in enumerate(zip(MATERIALS, specimens)):
            for col, component in enumerate(("ft", "fn")):
                ax = axes[index, col]
                ax.axvspan(82.5, 88.5, color="#e7e5e3", zorder=0)
                for speed, color, marker in zip(SPEEDS_M_S, palette, markers):
                    group = [r for r in rows if r["specimen"] == material and r["incident_mean_speed_m_s"] == speed]
                    if shape:
                        key = "shear_ratio" if col == 0 else "outgoing_mean_n_m_s"
                        if col == 0:
                            group = group[1:]
                            error = [r["shear_ratio_hi"] - r[key] for r in group]
                        else:
                            error = [r["outward_speed_hi_m_s"] - r[key] for r in group]
                        ax.errorbar([r["incidence_deg"] for r in group], [r[key] for r in group], yerr=error,
                                    color=color, marker=marker, ms=4, ls="none", capsize=2,
                                    label=f"{speed:,} m/s")
                    else:
                        values = [float(r[component]) for r in group]
                        ax.errorbar(angles, values, yerr=[r[f"{component}_envelope"] for r in group],
                                    color=color, marker=marker, ms=4, ls="none", capsize=2, label=f"{speed:,} m/s")
                        ax.plot(angles, [r[f"nocilla_fit_{component}"] for r in group], color=color,
                                marker="D", mfc="none", ms=6, ls="none",
                                label="NASA Nocilla fit" if speed == SPEEDS_M_S[0] else None)
                if not shape:
                    theta = np.radians(np.linspace(0, 85, 250))
                    ax.plot(np.degrees(theta), np.zeros_like(theta) if col == 0 else 2 * np.cos(theta),
                            "k--", lw=1, label="Specular")
                    if col == 0:
                        ax.plot(np.degrees(theta), np.sin(theta), color="#555555", lw=1, label="Diffuse")
                elif col == 0:
                    ax.axhline(1.0, color="#555555", lw=1, label="Diffuse shear")
                ax.set_xlim(-3, 89)
                ax.grid(axis="y", color="#e5e7eb", linewidth=.6)
                if col == 0:
                    ax.set_ylabel(name, fontsize=9)
        axes[0, 0].set_title("Shear ratio  $f_t/\\sin\\theta$" if shape else "Tangential coefficient  $f_t$")
        axes[0, 1].set_title("Mean exit normal speed (m/s)" if shape else "Normal coefficient  $f_n$")
        for ax in axes[-1]:
            ax.set_xticks(angles)
            ax.set_xlabel("Incidence from the outward normal (deg)")
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, ncol=3, loc="lower center", bbox_to_anchor=(.5, .033),
                   frameon=False, fontsize=8)
        fig.text(.5, .016, "Bars show the NASA engineering envelope plus printed rounding. Shading marks 85°.",
                 ha="center", fontsize=8)
        fig.subplots_adjust(left=.16, right=.975, top=.95, bottom=.15, hspace=.26, wspace=.24)
        for suffix in ("png", "eps", "pdf"):
            fig.savefig(output / f"{stem}.{suffix}", dpi=360)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source", type=Path, default=DEFAULT_PDF)
    parser.add_argument("--amps", type=Path, help="absolute or relative path to the N2 production plate fixture")
    parser.add_argument("--replay", type=Path, help="read old linked outputs without rerunning")
    parser.add_argument("--resume", type=Path, action="append", default=[],
                        help="reuse verified cases from one or more prior attempts")
    parser.add_argument("--max-new-cases", type=int, help="limit new executions in this segment")
    parser.add_argument("--cache-plate-geometry", action="store_true",
                        help="reuse identical native geometry and measures from completed attempts")
    parser.add_argument("--allow-incomplete", action="store_true", help="report missing runs during replay")
    parser.add_argument("--first-case", help="run a named case first, keeping all original case seeds")
    parser.add_argument("--cpu", type=int, default=18, help="Linux CPU ID for the single MPI rank")
    parser.add_argument("--samples", type=int, default=20000)
    args = parser.parse_args()
    if args.samples < 100 or args.cpu < 0 or (args.replay and not args.amps):
        parser.error("provide at least 100 samples, a nonnegative CPU ID and --amps with --replay")
    if args.allow_incomplete and not args.replay:
        parser.error("--allow-incomplete requires --replay")
    if args.resume and (args.replay or not args.amps):
        parser.error("--resume requires --amps and works independently of --replay")
    if args.cache_plate_geometry and not args.resume:
        parser.error("--cache-plate-geometry requires --resume")
    if args.max_new_cases is not None and (args.max_new_cases < 0 or args.replay or not args.amps):
        parser.error("--max-new-cases requires --amps, no --replay, and a nonnegative limit")
    if digest(args.source) != PDF_SHA256:
        raise ValueError("NASA PDF hash differs from the pinned table readback source")
    if args.amps:
        args.amps = args.amps.resolve(strict=True)
    if args.replay:
        args.replay = args.replay.resolve(strict=True)
    args.resume = [path.resolve(strict=True) for path in args.resume]
    args.output.mkdir(parents=True, exist_ok=False)
    args.output = args.output.resolve()
    observations, fits, carriers = load_tables()
    write_csv(args.output / "n2-force-measurements.csv", observations)
    write_csv(args.output / "n2-nocilla-published-fits.csv", fits)
    write_csv(args.output / "n2-carrier-control.csv", carriers)
    comparison = list(force_rows(observations, fits))
    write_csv(args.output / "n2-force-comparison.csv", comparison)
    write_csv(args.output / "n2-shape-constraints.csv", list(shape_rows(comparison)))
    deck = args.output / "nasa-n2-plate.in"
    cases = list(enumerate(controls(fits), start=370100))
    write_deck(deck, cases, args.samples)
    if args.first_case:
        if not args.amps or args.first_case not in {case.name for _, case in cases}:
            parser.error("--first-case requires --amps and a configured case name")
        cases.sort(key=lambda item: item[1].name != args.first_case)
    receipt = dict(source_pdf=str(args.source), source_sha256=PDF_SHA256,
                   source_ref="https://ntrs.nasa.gov/citations/19980003332",
                   revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                   driver_sha256=digest(Path(__file__)),
                   table_reader_sha256=digest(Path(__file__).with_name("goce_nasa_laboratory_data.py")),
                   amp_sha256=digest(args.amps) if args.amps else None,
                   input_sha256=digest(deck), samples=args.samples,
                   cpu=args.cpu if args.amps else None, openmp_threads=1, mpi_ranks=1,
                   first_case=args.first_case, prior_attempts=[str(path) for path in args.resume],
                   max_new_cases=args.max_new_cases,
                   reference_comparison="Reduced force coefficients for seeded N2 after NASA carrier reduction.",
                   qualification="Engineering interval diagnostics. Absolute temperature-dependent material validation SKIPPED.")
    for previous_root in ([args.replay] if args.replay else args.resume):
        previous = json.loads((previous_root / "provenance.json").read_text())
        for key in ("amp_sha256", "input_sha256", "source_sha256"):
            if receipt[key] != previous[key]:
                raise ValueError(f"Prior attempt {key} differs from the recorded value in {previous_root}")
    cache = prior_geometry_cache(args.resume, args.samples) if args.cache_plate_geometry else None
    receipt["plate_geometry_cache"] = cache
    write_json(args.output / "provenance.json", receipt)
    figures(args.output, comparison)
    if args.amps:
        linked = list(run_controls(args, cases, deck, cache))
        write_csv(args.output / "n2-plate-controls.csv", linked)
        counts = {status: sum(row["status"] == status for row in linked)
                  for status in ("PASS", "FAIL", "ERROR", "SKIPPED")}
        print("Linked controls\n" + ", ".join(f"{n} {status}" for status, n in counts.items()))
        print("Four further source rows require unsupported negative Nocilla drift angles.")
        failures = [row["case"] for row in linked if row["status"] in ("FAIL", "ERROR")]
        if failures:
            raise SystemExit(f"Failed runtime, analytical or accounting checks in {', '.join(failures)}")


if __name__ == "__main__":
    main()
