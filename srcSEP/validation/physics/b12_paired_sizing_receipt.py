"""Extract B11 planning evidence and evaluate the B12 onset moments."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from scipy.integrate import quad


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FIXTURE = "b11_legacy_benchmark_fixture.json"
SLAB = "b6_legacy_slab_fixture.json"
PLASMA = "b6_legacy_fixture.json"


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archive_id(path):
    # Prefer the repo-relative pointer. The bytes are identified by the digest.
    try:
        pointer = path.resolve().relative_to(ROOT)
    except ValueError:
        pointer = path.name
    return {"local_archive": str(pointer), "sha256": digest(path)}


def onset_moments(fixture, slab, plasma):
    """Compute the continuous-time initial rates for the two native projections."""
    q = float(slab["physical_proton"]["charge_c"])
    mass = float(slab["physical_proton"]["mass_kg"])
    field = float(plasma["cell"]["field_t"])
    c = float(plasma["constants_si"]["c_m_per_s"])
    rho = float(plasma["cell"]["number_density_per_m3"]) * mass
    mu0 = float(plasma["constants_si"]["mu0_h_per_m"])
    alfven = field / math.sqrt(mu0*rho)
    gamma_a = 1/math.sqrt(1-(alfven/c)**2)
    bend = float(slab["bendover_m"])
    speed = fixture["wave_frame_speed_m_per_s"]
    width = fixture["speed_half_width_m_per_s"]

    # In y = bend*k, with k [1/m], the slab shape and pitch root are
    # S=(1+y²)^(-5/6), |mu*|=a/y. The common dk=dy/bend cancels in g.
    lo, hi = (bend*float(k) for k in slab["band_per_m"])
    resonance_speed = bend*gamma_a*q*field/mass

    def integral(f, lower, upper, points=None):
        return quad(f, lower, upper, epsabs=0, epsrel=2e-11, points=points)[0]

    def shape(y):
        return (1+y*y)**(-5/6)

    def bump(v):
        x = (v-speed)/width
        return math.exp(-1/(1-x*x)) if abs(x) < 1 else 0.

    def threshold(y):
        # Solve |mu*|=1 for v [m/s] with the relativistic gyrofrequency.
        v_gamma = resonance_speed/y
        return v_gamma/math.hypot(1, v_gamma/c)

    normalization = 4*math.pi*integral(lambda v: v*v*bump(v), speed-width, speed+width)
    prefactor = (math.pi**2*q*field*fixture["anisotropy"] *
                 fixture["reference_density_per_m3"]/(gamma_a*rho*alfven*normalization))

    def calculate(edges, flat_power):
        fractions = []
        powers = []
        for left, right in zip(edges, edges[1:]):
            if left == right:
                continue
            energy = integral(shape, left, right)
            start = max(speed-width, threshold(right))
            cut = threshold(left)

            def weak_power(v):
                a = resonance_speed*math.sqrt(1-(v/c)**2)/v
                lower = max(left, a)
                if lower >= right:
                    return 0.
                if flat_power:
                    # Integrate flat power times a/y - (a/y)^3.
                    width_ratio = (right-lower)/lower
                    moment = math.log1p(width_ratio) - (
                        0.5*(a/lower)**2*(right-lower)/right*(1+lower/right))
                    weak_integral = a*energy/(right-left)*moment
                else:
                    weak_integral = integral(
                        lambda y: shape(y)*(1-(a/y)**2)*a/y, lower, right)
                return v**3*bump(v)*weak_integral

            power = 0.
            if start < speed+width:
                knots = [cut] if start < cut < speed+width else None
                power = prefactor*integral(weak_power, start, speed+width, knots)
            fractions.append(energy)
            powers.append(power)

        # g_i = power_i/energy_i [s^-1]. The common unnormalized seed
        # measure cancels in R = <g_i²>/<g_i>². Equal L/R seed energies
        # and equal initial harmonic rates give the same R as branch bins.
        seed = math.fsum(fractions)
        mean = math.fsum(powers)/seed
        second = math.fsum(p*p/e for p, e in zip(powers, fractions))/seed
        return {"mean_fractional_energy_rate_per_s": mean, "rate_square_mean_per_s2": second,
                "feedback_rate_second_moment_ratio": second/mean**2}

    grid_a = [lo*math.exp(i*math.log(hi/lo)/128) for i in range(128)]+[hi]
    grid_b = [min(hi, max(lo, bend*1e-8*math.exp((i-.5)*math.log(1e6)/127)))
              for i in range(129)]
    return {"four_spectrum_candidate": calculate(grid_a, True),
            "legacy_resolved": calculate(grid_b, False), "legacy_integrated_ratio": 1.}


def extract(refinement_path, statistics_path):
    refinement = read(refinement_path)
    statistics = read(statistics_path)
    # Reject an extraction against changed B11 dependencies. The pilot replay
    # has no internal dependency map, so retain its byte hash and exact fields.
    for name, sha256 in refinement["dependencies"].items():
        if digest(HERE/name) != sha256:
            raise ValueError(f"B11 refinement dependency changed: {name}")
    fixture, slab, plasma = (read(HERE/name) for name in (FIXTURE, SLAB, PLASMA))
    contrasts = {}
    sizing = {}
    for sign, epsilon in (("growth", fixture["anisotropy"]), ("damping", -fixture["anisotropy"])):
        case = refinement["cases"][str(epsilon)]
        contrasts[sign] = {
            "integrated_continuous_j": case["integrated"]["contrast_j"],
            "integrated_matched_native_mesh_j": case["matched_native_mesh"]["integrated"]["contrast_j"],
            "resolved_128_equal_harmonic_j": case["equal_harmonic_by_wave_bins"]["128"]["contrast_j"],
            "resolved_512_equal_harmonic_j": case["equal_harmonic_by_wave_bins"]["512"]["contrast_j"],
        }
        sizing[sign] = statistics["pooled_sizing"][sign]["projections"]["60"]
    growth = statistics["groups"]["feedback-growth:60"]
    return {
        "schema": 1,
        "scope": "B12 planning estimates from archived B11 work and independent onset quadrature",
        "generator_sha256": digest(Path(__file__)),
        "sources": {"refinement": archive_id(refinement_path), "statistics": archive_id(statistics_path)},
        "b11_refinement_dependencies_sha256": refinement["dependencies"],
        "density_per_m3": fixture["reference_density_per_m3"],
        "duration_s": fixture["reference_duration_s"],
        "matched_native_host_step_s": fixture["weekly_preflight"]["host_step_s"],
        "contrasts_live_minus_frozen_particle_work_j": contrasts,
        "pilot_representatives_per_node": 60,
        "sizing_at_90_percent_upper_variance_on_eight_slots": sizing,
        "growth_arm_diagnostics": {"accepted_pairs": growth["accepted_pairs"],
                                   "arms": growth["arm_sample_statistics"]},
        "candidate_onset": onset_moments(fixture, slab, plasma),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refinement", type=Path, required=True)
    parser.add_argument("--statistics", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(extract(args.refinement, args.statistics), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
