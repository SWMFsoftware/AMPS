#!/usr/bin/env python3
"""Screen symmetric quiet parallel loads for the 64×4×4 SLAB-EQ fixture."""
import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

from slab_eq_parallel import CHARGE_MAGNITUDE, ELECTRON_MASS, NZ


def quiet_velocities(streams, thermal_speed):
    """Equal-weight Gaussian bins represented by conditional means.

    Phi^{-1}(j/N) defines bin edges. The first moment on bin [a,b]
    is phi(a)-phi(b) for a standard normal. Enforce exact sign pairs
    and rescale the second moment to T_parallel/m_e = thermal_speed².
    This is a discrete load. Its poles and modes need their own check.
    """
    if streams < 2 or streams % 2:
        raise ValueError("an even number of streams is required")
    normal = NormalDist()
    densities = ([0.] + [
        math.exp(-normal.inv_cdf(i/streams)**2/2)/math.sqrt(2*math.pi)
        for i in range(1, streams)] + [0.])
    bin_means = streams*(np.array(densities[:-1])-densities[1:])
    symmetric = (bin_means-bin_means[::-1])/2
    return symmetric*(thermal_speed/np.sqrt(np.mean(symmetric**2)))


def cold_stream_spectrum(electron_velocity, density, k, thermal_speed):
    """Independent electrostatic cold-stream spectrum in continuous space/time.

    Use the state (δn_s/n_s, δv_s/v_t) rescaled by sqrt(m_s*n_s).
    In units k*v_t the Fourier eigenproblem is

      w eta = (U/v_t) eta + u
      w u   = (U/v_t) u + g (g^T eta),
      g_s = q_s sqrt(4 pi n_s/m_s)/(k*v_t).

    Keeping all beam variables avoids a polynomial with repeated roots and
    near-cancelled poles. Include the separate cold ion stream. This is a
    velocity-discretization diagnostic, independent of the mesh update.
    """
    n = len(electron_velocity)
    velocity = np.r_[electron_velocity, 0.]
    response = 4*math.pi*CHARGE_MAGNITUDE**2*density
    g = np.r_[np.full(n, -math.sqrt(response/(n*ELECTRON_MASS))),
              math.sqrt(response)]/(k*thermal_speed)
    transit = np.diag(velocity/thermal_speed)
    spectrum = np.linalg.eigvals(np.block([[transit, np.eye(n+1)], [np.outer(g,g), transit]]))
    return float(max(spectrum.imag)*k*thermal_speed)


def sampled_longitudinal(velocities, density, k, dt, steps):
    """Replay the linear longitudinal ECSIM sector of a uniform four-cell torus.

    The unperturbed streams repeat at each z_j = (j+1/2)h and translate by
    U_s*dt per step. S is the linear corner gather at the actual offset.
    S' is its derivative away from a shape knot. Their conjugates deposit
    velocity and position perturbations back to the corner mode. With
    theta=1/2 and h=1, eliminating the midpoint velocity from Ampère gives

      E_mid = (E - 2*pi*dt sum(q*n_s*(conj(S)*dv+U_s*conj(S')*dz)))
              / (1 + dt²/4 sum(omega_ps²*|S|²))
      dv_new = dv + dt*(q/m)*S*E_mid
      dz_new = dz + dt*dv_new
      E_new = 2*E_mid - E.

    The U_s*dz term is essential for the moving streams. The stream offset
    and operator change every step. A unit seed is a linear response probe.
    The model omits transverse variation of the slab and cannot qualify it.
    """
    n = len(velocities)
    charge = CHARGE_MAGNITUDE*np.r_[np.full(n, -1.), 1.]
    mass = np.r_[np.full(n, ELECTRON_MASS), 1.]
    weights = density*np.r_[np.full(n, 1/n), 1.]
    velocity = np.r_[velocities, 0.]
    plasma_sq = 4*math.pi*weights*charge**2/mass
    dz = np.zeros(n+1, dtype=complex)
    dv = np.zeros_like(dz)
    e = 1.+0j
    log_scale = 0.
    largest_log_field = 0.
    margin = 0.5
    for step in range(steps):
        offset = 0.5+step*dt*velocity
        index = np.floor(offset)
        fraction = offset-index
        margin = min(margin, float(np.min(np.minimum(fraction,1-fraction))))
        phase = np.exp(1j*k*index)
        edge = np.expm1(1j*k)
        gather = phase*(1+fraction*edge)
        derivative = phase*edge
        midpoint_current = np.sum(charge*weights*(gather.conj()*dv+velocity*derivative.conj()*dz))
        midpoint_e = (e-2*math.pi*dt*midpoint_current)/(1+dt**2/4*np.sum(plasma_sq*np.abs(gather)**2))
        dv += dt*(charge/mass)*gather*midpoint_e
        dz += dt*dv
        e = 2*midpoint_e-e
        if e:
            largest_log_field = max(largest_log_field, log_scale+math.log(abs(e)))
        # The recurrence is homogeneous. Renormalize the *whole* state
        # together so a rejected long-horizon case never overflows and
        # the field amplification still refers to the original seed.
        scale = max(abs(e), float(np.max(np.abs(dz))), float(np.max(np.abs(dv))))
        if not math.isfinite(scale):
            raise ValueError("nonfinite longitudinal perturbation before renormalization")
        if scale > 1e40 or 0 < scale < 1e-40:
            log_scale += math.log(scale)
            e /= scale
            dz /= scale
            dv /= scale
    if margin <= 64*np.finfo(float).eps*max(1., float(np.max(np.abs(offset)))):
        raise ValueError("longitudinal replay cannot distinguish a CIC knot from a one-sided derivative")
    log_limit = math.log(np.finfo(float).max)-1e-12
    return {"peak_over_initial_field": math.exp(largest_log_field) if largest_log_field <= log_limit else None,
            "log10_peak_over_initial_field": largest_log_field/math.log(10),
            "log10_final_over_initial_field": (log_scale+math.log(abs(e)))/math.log(10) if e else None,
            "minimum_distance_to_cic_knot_cells": margin}


def report(density, speed, dt, steps, stream_counts):
    k = 2*math.pi/NZ
    # For the two-beam control, solve the independent cubic in
    # z=omega²/(k*v_t)². This includes the dilute case with positive real
    # roots as well as the original pair of negative roots. It avoids
    # inferring stability from failure to bracket the original roots.
    ion = 4*math.pi*density*CHARGE_MAGNITUDE**2/(k*speed)**2
    electron = ion/ELECTRON_MASS
    roots = np.roots([1., -(2+ion+electron), 1+2*ion-electron, -ion])
    cubic_gamma = max(abs(np.sqrt(complex(z)).imag) for z in roots)*k*speed
    computed = cold_stream_spectrum(np.array([-speed, speed]), density, k, speed)
    if not math.isclose(cubic_gamma, computed, rel_tol=1e-10, abs_tol=1e-13*k*speed):
        raise ValueError("independent two-stream matrix disagrees with the analytic polynomial")

    # For zero drift both cold species produce the implicit midpoint
    # oscillator. At a cell centre |S|=|cos(k/2)|, so the analytic field is
    # cos(2 n atan(omega_eff dt/2)) for a zero initial velocity perturbation.
    omega_eff = k*speed*math.sqrt(ion+electron)*abs(math.cos(k/2))
    control_steps = 7
    reference = abs(math.cos(2*control_steps*math.atan(omega_eff*dt/2)))
    cold = sampled_longitudinal(np.zeros(1), density, k, dt, control_steps)
    measured = 10**cold["log10_final_over_initial_field"] if cold["log10_final_over_initial_field"] is not None else 0.
    control_error = abs(reference-measured)
    if control_error > 512*np.finfo(float).eps:
        raise ValueError("sampled cold response disagrees with the implicit midpoint oscillator")
    loads = {"two_beams": np.array([-speed,speed]), "cold_control": np.zeros(1)}
    loads.update({f"gaussian_bins_{n}": quiet_velocities(n, speed) for n in stream_counts})
    return {"scope": "uniform axial development screen, not linked slab qualification",
            "units": "declared NORM slab, h=1", "dt": dt, "density": density,
            "parallel_thermal_speed": speed, "steps": steps, "controls": {
                "two_beam_analytic_growth": cubic_gamma, "two_beam_eigenvalue_growth": computed,
                "cold_oscillator_absolute_error": control_error},
            "loads": {name: {"v_parallel": v.tolist(), "mean": float(np.mean(v)),
                             "second_moment_over_target": float(np.mean(v*v)/speed**2),
                             "modes": {str(i): {
                                 "continuous_stream_growth": cold_stream_spectrum(v,density,i*k,speed),
                                 "sampled": sampled_longitudinal(v,density,i*k,dt,steps)}
                                 for i in range(1,NZ//2+1)}}
                      for name,v in loads.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("setup_log", type=Path, help="NORM SLAB_EQ_SETUP stdout")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--streams", type=int, nargs="+", default=[8, 16, 32, 64, 128])
    args = parser.parse_args()
    rows = [dict(word.split("=") for word in line.split()[1:])
            for line in args.setup_log.read_text().splitlines() if line.startswith("SLAB_EQ_SETUP ")]
    if len(rows) != 1 or args.steps < 1 or float(rows[0]["c"]) != 1.0:
        parser.error("provide a single NORM setup log, with positive step count")
    setup = rows[0]
    values = [float(setup[key]) for key in ("density","vz","dt")]
    if any(not math.isfinite(value) or value <= 0 for value in values):
        parser.error("the linked warm setup must have positive density, speed and dt")
    args.out.write_text(json.dumps(report(*values,args.steps,args.streams), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
