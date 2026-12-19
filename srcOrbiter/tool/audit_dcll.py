#!/usr/bin/env python3
"""Audit published diffuse–CLL sampling variants at the Table 3 beam point.

This offline driver exercises Table 2 as printed. It also varies the two
conventions that differ in Eq. 33a while retaining the drifts and scale
factors of Table 2. It does not expose a boundary condition to AMPS.
"""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import io
import json
from math import cos, pi, radians, sin, sqrt
from pathlib import Path

import numpy as np
from scipy import constants, integrate, special


DOI = "10.1016/j.ast.2025.111550"
OXYGEN_MASS_KG = 15.999 * constants.atomic_mass
VARIANTS = (
    ("table_2", True, True),
    ("folded_independent_phases", True, False),
    ("signed_shared_phase", False, True),
    ("eq33a_sign_and_phase_with_table2_scales", False, False),
)


@dataclass(frozen=True)
class Beam:
    energy_ev: float
    incidence_deg: float
    temperature_k: float
    alpha_n: float
    alpha_t: float
    diffuse: tuple
    impulsive: tuple

    @property
    def thermal_speed(self):
        return sqrt(2.0 * constants.k * self.temperature_k / OXYGEN_MASS_KG)

    @property
    def incident(self):
        speed = sqrt(2.0 * self.energy_ev * constants.e / OXYGEN_MASS_KG)
        angle = radians(self.incidence_deg)
        return np.array([-speed * cos(angle), speed * sin(angle), 0.0])


def load_beam(path):
    data = path.read_bytes()
    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8"))))
    if len(rows) != 1:
        raise ValueError("Expected the single Table 3 fit")
    row = rows[0]
    if (row["source_doi"], row["source_table"], row["incident_species"], row["surface"]) != (
        DOI, "3", "O", "amorphous SiO2"
    ):
        raise ValueError("Expected the cited O–silica beam calibration")
    fields = ("incident_energy_eV", "incidence_from_normal_deg", "wall_temperature_K",
              "alpha_normal_energy", "alpha_tangential_energy")
    beam = Beam(*(float(row[k]) for k in fields), *(
        tuple(float(row[f"{prefix}_{axis}"]) for axis in ("normal", "in_plane", "out_of_plane"))
        for prefix in ("d", "s")))
    # Restrict the test to the archived calibration point. Values 0 and 1
    # are excluded because this audit uses a nondegenerate Rice survival
    # function for the signed normal variant.
    if (beam.energy_ev, beam.incidence_deg, beam.temperature_k) != (5.0, 60.0, 675.0):
        raise ValueError("The reference audit applies at 5 eV, 60 degrees and 675 K")
    if (not 0.0 < beam.alpha_n < 1.0 or not 0.0 < beam.alpha_t < 1.0
            or any(not np.isfinite(v) or v <= 0.0 for v in beam.diffuse + beam.impulsive)):
        raise ValueError("The reference audit requires finite positive scales and nondegenerate accommodations")
    return beam, hashlib.sha256(data).hexdigest()


def reflect(beam, incident, uniform, folded, shared):
    """Evaluate the literal Table 2 transforms for an array of 12 draws.

    Components are normal, incidence-plane tangent and transverse
    tangent. The incident vector has zero transverse component by that
    definition. All arithmetic here uses u/c_mp, v/c_mp, w/c_mp. The
    normal Rice drift uses a signed incoming normal as printed. Its
    sign affects individual random draws but leaves the Rice marginal
    invariant. In Table 2, theta_6 is sampled but never used.
    """
    alpha_n, alpha_t = beam.alpha_n, beam.alpha_t
    diffuse_radius = np.sqrt(-np.log(uniform[:, (0, 4, 8)]))
    impulsive_radius = np.sqrt(-np.log(uniform[:, (1, 5, 9)]) * [alpha_n, alpha_t, alpha_t])
    diffuse_phase = 2 * pi * uniform[:, (2, 6, 10)]
    impulsive_phase = 2 * pi * uniform[:, (3, 7, 11)]
    diffuse = diffuse_radius * np.cos(diffuse_phase)
    if folded:
        diffuse[:, 0] = np.abs(diffuse[:, 0])
    impulsive = impulsive_radius * np.cos(impulsive_phase)
    impulsive[:, 0] = np.hypot(impulsive[:, 0] + sqrt(1 - alpha_n) * incident[..., 0],
                              impulsive_radius[:, 0] * np.sin(impulsive_phase[:, 0]))
    impulsive[:, 1] += sqrt(1 - alpha_t) * incident[..., 1]
    if shared:
        impulsive[:, 2] = impulsive_radius[:, 2] * np.cos(diffuse_phase[:, 2])
    return (np.array([alpha_n, alpha_t, alpha_t]) * beam.diffuse * diffuse
            + np.array([1 - alpha_n, 1 - alpha_t, 1 - alpha_t]) * beam.impulsive * impulsive)


def analytic(beam, incident, folded, shared):
    """Evaluate beam moments and wall-equilibrium tests independently.

    A single radial projection is a centered Gaussian with variance 1/2.
    The mean magnitude of that projection after folding is 1/sqrt(pi).
    For the impulsive normal component use Rice moments from the scaled
    modified Bessel functions. This avoids Monte Carlo as the oracle.
    """
    an, at = beam.alpha_n, beam.alpha_t
    diffuse_n = an * beam.diffuse[0]
    impulsive_n = (1 - an) * beam.impulsive[0]
    normal_drift = sqrt(1 - an) * abs(incident[0])
    tangent_drift = (1 - at) * beam.impulsive[1] * sqrt(1 - at)
    rice_variance_parameter = an / 2
    z = normal_drift**2 / (4 * rice_variance_parameter)
    rice_mean = sqrt(pi * rice_variance_parameter / 2) * (
        (1 + 2*z) * special.i0e(z) + 2*z * special.i1e(z))
    diffuse_mean = 1 / sqrt(pi) if folded else 0.0
    normal_mean = diffuse_n * diffuse_mean + impulsive_n * rice_mean
    normal_second = (diffuse_n**2 / 2 + impulsive_n**2 * (an + normal_drift**2)
                     + 2 * diffuse_n * impulsive_n * diffuse_mean * rice_mean)
    a_parallel, a_transverse = (at * d for d in beam.diffuse[1:])
    b_parallel, b_transverse = ((1 - at) * s * sqrt(at) for s in beam.impulsive[1:])
    var_parallel = (a_parallel**2 + b_parallel**2) / 2
    var_transverse = (a_transverse**2 + b_transverse**2) / 2
    if shared:
        # The two independent radii each have mean sqrt(pi)/2, and their
        # shared cosine has mean square 1/2.
        var_transverse += pi * a_transverse * b_transverse / 4
    parallel_mean = tangent_drift * incident[1]

    # A reciprocal kernel preserves the equilibrium wall incident flux.
    # The incident squared tangential speed has mean one in c_mp units.
    # Rotating into the incidence plane makes its transverse component
    # zero but preserves this squared-speed moment.
    equilibrium_tangential_second = var_parallel + var_transverse + tangent_drift**2

    negative_normal = 0.0
    if not folded:
        # Conditional on the Rice radius r, the signed Gaussian diffuse
        # term must be less than -impulsive_n*r. Integrate this tail
        # against the Rice density derived from a Gaussian pair.
        def normal_failure(r):
            argument = r * normal_drift / rice_variance_parameter
            rice_density = (r / rice_variance_parameter * special.i0e(argument)
                            * np.exp(-(r - normal_drift)**2 / (2 * rice_variance_parameter)))
            gaussian_tail = special.ndtr(-sqrt(2) * impulsive_n * r / diffuse_n)
            return rice_density * gaussian_tail
        negative_normal, error = integrate.quad(normal_failure, 0.0, np.inf, epsabs=1e-12)
        if error > 1e-9:
            raise ValueError(f"Normal tail quadrature did not converge to 1e-9, error {error}")

    return {
        "mean_normal": normal_mean,
        "mean_in_plane": parallel_mean,
        "mean_transverse": 0.0,
        "square_normal": normal_second,
        "square_in_plane": var_parallel + parallel_mean**2,
        "square_transverse": var_transverse,
        "nonoutward_fraction": negative_normal,
        "equilibrium_tangential_energy_ratio": equilibrium_tangential_second,
    }


def estimate(observations):
    return float(observations.mean()), float(observations.std(ddof=1) / sqrt(len(observations)))


def audit(beam, sample_count, seed):
    random = np.random.Generator(np.random.PCG64(seed))
    # Midpoints of the 52-bit grid give an open interval. Fixed common
    # draws keep the comparison paired across the four interpretations.
    uniform = ((random.bit_generator.random_raw((sample_count, 12)) >> 12) + 0.5) * 2.0**-52
    incident = beam.incident / beam.thermal_speed
    equilibrium = np.column_stack((-np.sqrt(random.exponential(size=sample_count)),
                                   np.sqrt(random.exponential(size=sample_count))))
    rows = {}
    all_checks = True
    for name, folded, shared in VARIANTS:
        outgoing = reflect(beam, incident, uniform, folded, shared)
        equilibrium_out = reflect(beam, equilibrium, uniform, folded, shared)
        squared = outgoing**2
        values = {
            "mean_normal": outgoing[:, 0],
            "mean_in_plane": outgoing[:, 1],
            "mean_transverse": outgoing[:, 2],
            "square_normal": squared[:, 0],
            "square_in_plane": squared[:, 1],
            "square_transverse": squared[:, 2],
            "nonoutward_fraction": outgoing[:, 0] <= 0.0,
            "equilibrium_tangential_energy_ratio": (equilibrium_out[:, 1:]**2).sum(axis=1),
        }
        theory = analytic(beam, incident, folded, shared)
        checks = {}
        for key, samples in values.items():
            mean, standard_error = estimate(samples)
            passed = abs(mean - theory[key]) <= 6.0 * standard_error + 1e-9
            all_checks &= passed
            checks[key] = {"estimate": mean, "standard_error": standard_error,
                           "analytic": theory[key], "passes_sampler_check": bool(passed)}
        excess_energy, excess_sigma = estimate(squared.sum(axis=1) > np.dot(incident, incident))
        # Unit target follows directly from Maxwellian flux at wall
        # temperature. The outgoing axes are still rotated into each
        # particle's incident frame, so compare tangential energy.
        ratio, ratio_sigma = estimate(values["equilibrium_tangential_energy_ratio"])
        rows[name] = {
            "folded_diffuse_normal": folded,
            "shared_transverse_phase": shared,
            "checks_dimensionless": checks,
            "transverse_rms_m_s": sqrt(checks["square_transverse"]["estimate"]) * beam.thermal_speed,
            "mean_nominal_wall_impulse_per_unit_mass_m_s": (
                beam.incident - beam.thermal_speed * outgoing.mean(axis=0)).tolist(),
            "beam_outgoing_energy_above_incident_fraction": excess_energy,
            "beam_outgoing_energy_above_incident_standard_error": excess_sigma,
            "wall_equilibrium_tangential_energy_test": (
                "PASS" if abs(ratio - 1) <= 6 * ratio_sigma else "FAIL"),
            "beam_outward_velocity_test": (
                "PASS" if bool(np.all(outgoing[:, 0] > 0.0)) else "FAIL"),
        }
    return rows, all_checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coefficient_table", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--samples", type=int, default=500000)
    parser.add_argument("--seed", type=int, default=2016121807)
    args = parser.parse_args()
    if args.samples < 10000 or args.seed < 0:
        parser.error("Use at least 10,000 samples and a nonnegative seed")
    beam, digest = load_beam(args.coefficient_table)
    variants, passed = audit(beam, args.samples, args.seed)
    with args.output.open("x") as out:
        json.dump({
            "source_doi": DOI,
            "table_sha256": digest,
            "samples_per_variant": args.samples,
            "seed": args.seed,
            "rng": "numpy PCG64",
            "numpy_version": np.__version__,
            "oxygen_mass_kg": OXYGEN_MASS_KG,
            "beam": vars(beam),
            "incident_m_s": beam.incident.tolist(),
            "thermal_speed_m_s": beam.thermal_speed,
            "sampler_checks": "PASS" if passed else "FAIL",
            "variants": variants,
        }, out, indent=2, allow_nan=False)
        out.write("\n")
    # Deliberate equation alternatives can fail physical checks while the
    # numerical transcriptions pass. Keep these verdicts separate.
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()
