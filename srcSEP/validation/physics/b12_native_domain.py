"""Independent candidate-domain screen for the stationary B12 proton shell."""

import math

import numpy as np

from b11_legacy_benchmark_reference import read_contract
from finite_amplitude_response import Probe, integrate_rk4, linear_pitch
from warm_parallel_maxwellian import Plasma, solve_point


def screen(thermal, limits):
    """Return seed amplitude and nondispersive and warm-plasma scales.

    In a cold parallel proton plasma k d_i = k v_A/Ω_p. The independent
    warm dispersion instead solves for the two circular-mode frequencies.
    The frequency split sizes the plasma approximation and does not enter
    the arithmetic A–B onset tolerance. Seed amplitudes also do not bound
    reachable waves in a finite-marker live run.
    """
    shell, slab = read_contract()
    # The rest mass of the electrons and the Boltzmann constant are only
    # needed by the independent thermal reference. Its equilibrium is
    # quasineutral and has zero drift; the proposal declares zero alpha.
    if (thermal["alpha_to_proton_density"] != 0 or
            thermal["distribution"] != "isotropic-nonrelativistic-Maxwellian"):
        raise ValueError("B12 thermal screen requires zero-alpha Maxwellians")
    mu0 = slab.field**2/(slab.rho*slab.alfven**2)
    kelvin_to_joule = 1.380649e-23
    gyro = slab.charge*slab.field/slab.mass
    thermal_speed = math.sqrt(2*kelvin_to_joule*thermal["proton_temperature_k"]/slab.mass)
    k_hi = slab.band[1]
    k_di = k_hi*slab.alfven/gyro
    values = {"k_di": k_di, "k_rho_i": k_hi*thermal_speed/gyro, "omega_over_gyro": k_di,
              "rms_delta_b_over_b": math.sqrt(2*mu0*shell["initial_magnetic_j"]/slab.volume)/slab.field,
              "alfven_over_c": slab.alfven/slab.c}
    if set(values) != set(limits) or not all(math.isfinite(limit) and limit > 0 for limit in limits.values()):
        raise ValueError("invalid B12 wave-domain limits")
    n = slab.rho/slab.mass
    equilibrium = Plasma(dict(
        proton_density_m3=str(n), electron_density_m3=str(n), magnetic_field_t=str(slab.field),
        proton_temperature_k=str(thermal["proton_temperature_k"]),
        electron_temperature_k=str(thermal["electron_temperature_k"]),
        proton_mass_kg=str(slab.mass), electron_mass_kg="9.1093837139e-31",
        charge_magnitude_c=str(slab.charge), light_speed_mps=str(slab.c),
        vacuum_permeability_hpm=str(mu0), boltzmann_jpk=str(kelvin_to_joule),
        proton_drift_mps="0", electron_drift_mps="0", propagation="parallel",
        distribution=thermal["distribution"], provenance="B12 candidate proton slab"))
    modes = [solve_point(equilibrium, str(k_di), helicity, 25, 40) for helicity in (1, -1)]
    edge_response = edge_orbit(slab, shell, values["rms_delta_b_over_b"])
    return {"at_seed": values, "limits": limits,
            "outside_seed_limits": [key for key in values if values[key] > limits[key]],
            "max_magnetic_j_for_rms_limit": shell["initial_magnetic_j"]*
            (limits["rms_delta_b_over_b"]/values["rms_delta_b_over_b"])**2,
            "upper_edge_per_m": k_hi, "warm_modes_at_upper_edge": modes,
            "one_gyroperiod_edge_orbit": edge_response}


def edge_orbit(slab, shell, amplitude):
    """Compare nonlinear and linear phase-spread at one resonant edge.

    Put all rms amplitude into a prescribed circular wave as a local
    sensitivity probe. This orbit is a controlled Lorentz calculation, with
    no wave growth or enclosed shell accuracy claim. The ratio diagnoses a
    finite-time departure from a first-order orbit at the same amplitude.
    """
    k = np.array([slab.band[1]])
    v = shell["wave_frame_speed_m_per_s"]
    gamma = 1/math.sqrt(1-(v/slab.c)**2)
    p = gamma*slab.mass*v
    zeta = slab.gamma_a*slab.charge*slab.field/(p*k[0])
    proton_pz = slab.gamma_a*(p*zeta + slab.alfven*gamma*slab.mass)
    transverse = p*math.sqrt(1-zeta*zeta)
    mc = slab.mass*slab.c
    probe = Probe(slab.mass, slab.charge, slab.c, slab.field, slab.alfven, 1,
                  (transverse/mc, 0., proton_pz/mc))
    output = []
    for count in (256, 512):
        orbit = integrate_rk4(probe, k, amplitude, 32, count, ["1"], 512)
        momentum = orbit["states"][0][:, 1:]
        delta_pitch = momentum[:, 2]/np.linalg.norm(momentum, axis=1)-probe.mean_pitch
        first_order = linear_pitch(probe, k, amplitude, orbit["times"][0], orbit["phases"])
        linear_mean_square = float(np.mean(first_order**2))
        output.append({"steps": count, "nonlinear_mean_square_pitch_change": float(np.mean(delta_pitch**2)),
                       "linear_mean_square_pitch_change": linear_mean_square})
    return output
