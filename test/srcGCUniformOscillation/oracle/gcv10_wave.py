#!/usr/bin/env python3
"""Prepare and project the discrete circular R-mode GCV-10 development fixture."""

import argparse
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np

import gcv05_oracle as uniform

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "srcGCWhistler" / "oracle"))
import gcv06_oracle as whistler


CELLS = 8
SITE_AXIS = 2
SITES = SITE_AXIS**3
KH = 2 * math.pi / CELLS
RATIO = 3.0
KDE = 0.25
OMEGA_DT_BASE = 0.5
BHAT = np.ones(3) / math.sqrt(3.0)
E1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
BASIS = np.stack((E1, np.cross(BHAT, E1)), axis=1)


def diagonal_model(params):
    """Rotate the transverse cold midpoint system onto the diagonal mesh mode."""
    md = uniform.build_model(params)
    c, kappa, n, b0, h, dt = (
        float(md[key]) for key in ("c_unit", "kappa", "n", "absB", "h", "dt")
    )
    wce = abs(float(md["q"][0])) * b0 / float(md["m"][0])
    if md["ncell"] != CELLS or md["nl"] != SITE_AXIS:
        raise ValueError("diagonal wave oracle needs the declared mesh and marker lattice")
    if not np.allclose(np.array(md["b"], dtype=float), BHAT, rtol=0.0, atol=8*np.finfo(float).eps):
        raise ValueError("diagonal wave oracle needs B0 along the positive (1,1,1) direction")
    species = [
        {"name": name, "q": float(md["q"][index]), "m": float(md["m"][index]), "n": n,
         "kind": "GC" if index == 0 else "FO", "pol": md["pol"] if index == 0 else False,
         "xi": range(SITES)}
        for index, name in enumerate(("electron", "ion"))
    ]
    # Each derivative has the transverse face averages cos(kh/2)^2.
    # Its lab-frame vector is parallel to B0, so the reused 2-D transverse
    # system sees D = i * sqrt(3) * 2*sin(kh/2)*cos(kh/2)^2/h.
    d = math.sqrt(3.0) * 2 / h * math.sin(KH / 2) * math.cos(KH / 2)**2
    model = whistler.Model({"c_E": c**2, "kappa": kappa}, b0, d, h, dt, species,
                           discrete_space=False)
    for s in model.species:
        offsets = np.array(params["lattice_offset_" + s["name"]], dtype=float)
        # In both fixture and oracle, the ion site key is a + 2*b + 4*c.
        # g already includes the subcell phase, so each ion velocity
        # coefficient multiplies exp(ik dot x_cell_lower) at initialization.
        sites = np.array([(a, b, c) for c, b, a in product(range(SITE_AXIS), repeat=3)])
        xi = (sites + offsets) / SITE_AXIS
        s["g"] = np.prod(1 - xi + xi * np.exp(1j * KH), axis=1)
        s["S"] = float(np.mean(np.abs(s["g"])**2))
    return md, model, wce


def branches(model):
    operator = model.code_propagator()
    weights = model.energy_weights()
    roots, vectors, omega, _ = whistler.eig_discrete(operator, model.dt, model)
    classified = whistler.classify(omega, vectors)
    field_share = np.sum(weights[:4, None] * abs(vectors[:4])**2, axis=0)
    # The field-supported high-frequency L branch has the largest field
    # share among the L roots. Pure ion gyromotion can have either helicity.
    significant = [j for j in range(len(roots)) if field_share[j] > 1e-9]
    right = min((j for j in significant if classified[j]["pol"] == "R" and omega[j] > 0),
                key=lambda j: omega[j])
    left = max((j for j in significant if classified[j]["pol"] == "L" and omega[j] > 0),
               key=lambda j: field_share[j])
    left_backward = max((j for j in significant if classified[j]["pol"] == "L" and omega[j] < 0),
                        key=lambda j: field_share[j])
    scale = np.sqrt(weights)
    energy_operator = scale[:, None] * operator / scale[None, :]
    # Assemble the direct midpoint reference in the energy basis before
    # solving it. The raw SI E/B/velocity components differ greatly in
    # magnitude, so an unbalanced solve would pollute the SI check.
    mass, generator = model.semi_discrete()
    mass = scale[:, None] * mass / scale[None, :]
    generator = scale[:, None] * generator / scale[None, :]
    half_step = 0.5*model.dt*generator
    midpoint = np.linalg.solve(mass-half_step, mass+half_step)
    midpoint_error = np.max(abs(energy_operator-midpoint))
    energy_error = np.max(abs(energy_operator.conj().T @ energy_operator - np.eye(model.dim)))
    unit_vectors = scale[:, None] * vectors[:, [right, left, left_backward]]
    projection_error = np.max(abs(unit_vectors.conj().T @ unit_vectors - np.eye(3)))
    if max(midpoint_error, energy_error, projection_error) > 1e-12:
        raise ValueError("diagonal propagator or energy projections failed their self-check")
    return roots, vectors, omega, right, left, left_backward, {
        "midpoint_operator_error": float(midpoint_error),
        "energy_operator_error": float(energy_error),
        "projection_orthogonality_error": float(projection_error),
    }


def make_inputs(output, unit, case, pol, amplitude, seed, thermal_factor, levels, pilot_steps):
    c2_file = Path(__file__).resolve().parents[1] / f"gcv05v3_params_{unit}_c2.txt"
    c2 = uniform.read_params(c2_file)
    background = uniform.build_model(c2)
    c, b0, me, qe, kappa = (float(background["c_unit"]), float(background["absB"]),
                            float(background["m"][0]), float(background["q"][0]),
                            float(background["kappa"]))
    wce = abs(qe) * b0 / me
    wpe = RATIO * wce
    de = c / wpe
    h = math.sqrt(3) * KH * de / KDE
    dt0 = OMEGA_DT_BASE / wce
    params = dict(c2)
    params.update({
        "case": [case], "dt": [repr(dt0)], "xmin": [repr(-CELLS*h/2)], "xmax": [repr(CELLS*h/2)],
        "B0": [repr(float(x)) for x in b0 * BHAT], "number_density": [repr(wpe**2 * me / (kappa*qe**2))],
        "v_parallel0_electron": ["0"], "v0_ion": ["0", "0", "0"], "polarization": [pol],
        "gcv10_thermal_seed": [str(seed)], "gcv10_temperature_factors": [repr(thermal_factor)]*2,
    })
    _, reference, _ = diagonal_model(params)
    initial = branches(reference)
    period_steps = math.ceil(2 * math.pi / abs(np.angle(initial[0][initial[3]])))
    base_steps = pilot_steps if pilot_steps is not None else period_steps
    output.mkdir(exist_ok=True, parents=True)
    for level in range(levels):
        params["dt"] = [repr(dt0 / 2**level)]
        params["n_steps"] = [str(base_steps * 2**level)]
        md, model, wce = diagonal_model(params)
        roots, vectors, omega, right, left, _, checks = branches(model)
        lam = roots[right]
        eigenstate = vectors[:, right].copy()
        eigenstate *= np.exp(-1j * np.angle(eigenstate[model.slices["B"]][0]))
        # A circular complex B amplitude has complex norm sqrt(2) times
        # its constant physical magnitude after taking Re(B exp(ikx)).
        eigenstate *= amplitude * model.B0 * math.sqrt(2) / np.linalg.norm(
            eigenstate[model.slices["B"]])
        e = BASIS @ eigenstate[model.slices["E"]]
        b = BASIS @ eigenstate[model.slices["B"]]
        b_previous = b / lam
        e_previous_half = (e + e / lam) / 2
        # B^0 - B^-1 = -dt * C1 E^-1/2, checked in B code units.
        faraday = b - b_previous + model.dt * 1j * model.k * np.cross(BHAT, e_previous_half)
        history_error = np.linalg.norm(faraday) / (model.B0 * amplitude) if amplitude else 0.0
        if history_error > 1e-12:
            raise ValueError("backward eigenmode phase fails the discrete Faraday update")
        ion_velocity = [BASIS @ eigenstate[vs] for vs in model.species[1]["vslices"]]
        # Use the v3 coefficient on the full periodic cold symbol, since
        # the narrow uniform-current A_u conditioning doesn't apply to W.
        # This supports pilot solver settings. Warm, moving-lattice support
        # needs its own independent bound at freeze.
        conditioning = []
        for polarization in ("on", "off"):
            trial = dict(params, polarization=[polarization])
            rc = uniform.residual_conditioning(uniform.build_model(trial), trial)
            sigma_min = rc["information_spectra"]["initial_offsets"]["sigma_min_A"]
            conditioning.append(1 + rc["kappa_abs"]/sigma_min)
        kappa_res = max(conditioning)
        tau = uniform.round_up_2sig(max(
            uniform.TAU_V3_FLOOR, uniform.TAU_V3_C * uniform.EPS_MACHINE * kappa_res))
        params["solver_tol"] = [repr(tau)]
        run = output / f"L{level}"
        run.mkdir()
        text = "# GCV-10 diagonal wave development pilot\n" + "".join(
            f"{key} {' '.join(values)}\n" for key, values in params.items())
        (run / "gcv05.params").write_text(text)
        rows = ["GCV10_DIAGONAL_WAVE 1", f"{unit.upper()} {case} {pol}",
                f"{model.dt:.17g} {model.h:.17g} {model.B0:.17g} {model.species[0]['n']:.17g}"]
        for vector in (e, e_previous_half, b, b_previous, *ion_velocity):
            rows.append(" ".join(f"{v:.17g}" for z in vector for v in (z.real, z.imag)))
        seed_text = "\n".join(rows) + "\n"
        (run / "gcv10_wave.seed").write_text(seed_text)
        plan = {
            "scope": "GCV-10 development cold-mode seed and projection",
            "case": case, "unit": unit, "polarization": pol, "seed": seed,
            "temperature_factor": thermal_factor,
            "amplitude_delta_b_over_b": amplitude, "steps": base_steps * 2**level,
            "covers_one_cold_R_period": base_steps >= period_steps,
            "omega_dt": wce * model.dt, "physical_kde": KDE, "modified_kde": model.k * de,
            "omega_pe_over_omega_ce": RATIO, "omega_R_over_omega_ce": omega[right] / wce,
            "omega_L_over_omega_ce": omega[left] / wce,
            "CIC_consistent_mass": {s["name"]: s["S"] for s in model.species},
            "faraday_history_relative_error": float(history_error),
            "cold_full_symbol_kappa_res": kappa_res, "pilot_solver_tolerance": tau, **checks,
            "parameters_sha256": hashlib.sha256(text.encode()).hexdigest(),
            "seed_sha256": hashlib.sha256(seed_text.encode()).hexdigest(),
        }
        (run / "gcv10_wave_plan.json").write_text(json.dumps(plan, indent=2, allow_nan=False) + "\n")


def read_modes(run):
    path = run / "gcv10_wave_modes.dat"
    with path.open() as source:
        if source.readline().strip() != "# GCV10_DIAGONAL_WAVE_MODES 1":
            raise ValueError(f"{path}: unknown wave record version")
        rows = []
        for line in source:
            fields = line.split()
            if fields[:2] == ["#", "GCV10_WAVE_COMPLETED"]:
                if int(fields[2]) != len(rows) - 1 or source.read():
                    raise ValueError(f"{path}: inconsistent completion record")
                return np.array(rows)
            if len(fields) != 1 + (2+SITES)*3*2 or int(fields[0]) != len(rows):
                raise ValueError(f"{path}: invalid or missing wave state")
            values = np.array([float.fromhex(token) for token in fields[1:]])
            if not np.all(np.isfinite(values)):
                raise ValueError(f"{path}: non-finite Fourier coefficients")
            rows.append((values[::2] + 1j * values[1::2]).reshape(2+SITES, 3))
    raise ValueError(f"{path}: missing completion record")


def project_modes(state, weights, vectors):
    """Return modal amplitudes normalized by the discrete energy norm."""
    return state @ (weights[:, None] * np.conj(vectors))


def validate_projection(params):
    _, model, _ = diagonal_model(params)
    roots, vectors, _, right, left, left_backward, checks = branches(model)
    indices = [right, left, left_backward]
    weights = model.energy_weights()
    modes = vectors[:, indices]
    operator = model.code_propagator()
    # The expected coefficients evolve independently as lambda^n. The
    # pure R and R/L mixture test isolation as well as recovery of a
    # conjugate-polarization contaminant at the same spatial mode.
    for initial in (np.array([1, 0, 0]), np.array([1, 0.025j, 0.017-0.012j])):
        state = modes @ initial
        error = 0.0
        for step in range(32):
            projected = project_modes(state[None, :], weights, modes)[0]
            expected = initial * roots[indices]**step
            error = max(error, float(np.max(abs(projected - expected))))
            state = operator @ state
        key = "pure_R_error" if not np.any(initial[1:]) else "mixed_RL_error"
        checks[key] = error
    if max(checks.values()) > 1e-12:
        raise ValueError("pure or mixed diagonal mode failed projection self-check")
    return checks


def summarize(run, control=None, replay=None):
    params = uniform.read_params(run / "gcv05.params")
    _, model, wce = diagonal_model(params)
    _, vectors, omega, right, left, left_backward, checks = branches(model)
    rows = read_modes(run)
    if len(rows) != 1 + int(params["n_steps"][0]):
        raise ValueError("wave sample count does not cover the declared run")
    if replay is not None:
        reference = json.loads(replay.read_text())
        seed_hash = hashlib.sha256((run/"gcv10_wave.seed").read_bytes()).hexdigest()
        if (reference.get("wave_seed_sha256") != seed_hash or
                reference["thermal_seed"] != int(params["gcv10_thermal_seed"][0]) or
                reference["dt"] != model.dt or reference.get("counterfactual_fault")):
            raise ValueError("wave replay identity does not match the linked run")
        modes = np.array(reference["wave_fourier_state"])
        re = modes[..., 0]+1j*modes[..., 1]
        if re.shape != rows.shape or not np.all(np.isfinite(re)):
            raise ValueError("replay Fourier state differs from the linked layout")
        actual_state = (rows @ BASIS).reshape(len(rows), model.dim)
        ref_state = (re @ BASIS).reshape(len(re), model.dim)
        energy_weight = np.sqrt(model.energy_weights())
        error = np.linalg.norm((actual_state-ref_state)*energy_weight, axis=1)
        r_seed = project_modes(actual_state[:1], model.energy_weights(), vectors[:, right:right+1])[0, 0]
        checks["wave_state_error_over_initial_R"] = float(error.max()/abs(r_seed))
    if control is not None:
        if params != uniform.read_params(control / "gcv05.params"):
            raise ValueError("paired control parameters differ from the seeded run")
        control_rows = read_modes(control)
        if control_rows.shape != rows.shape:
            raise ValueError("paired control has a different averaging window")
        rows -= control_rows
    state = (rows @ BASIS).reshape(len(rows), model.dim)
    w = model.energy_weights()
    # The discrete generator is skew adjoint in this energy inner
    # product. Projection uses E, B, and all 8 ion velocity sidebands.
    # Retain the warm longitudinal part separately from the cold
    # transverse projection. The full energy ledger uses raw fields.
    coefficients = project_modes(state, w, vectors[:, [right, left, left_backward]])
    initial_r = abs(coefficients[0, 0])
    if not initial_r > 0:
        raise ValueError("no resolved initial R signal")
    l_leakage = np.linalg.norm(coefficients[:, 1:], axis=1) / initial_r
    r_phase = np.unwrap(np.angle(coefficients[:, 0]))
    return {
        "scope": "development projection on the cold discrete energy modes",
        "paired_thermal_control": control is not None,
        "samples": len(rows), **checks,
        "cold_omega_R_over_omega_ce": omega[right] / wce,
        "cold_omega_L_over_omega_ce": omega[left] / wce,
        "initial_relative_L_leakage": float(l_leakage[0]),
        "maximum_relative_L_leakage": float(l_leakage.max()),
        "measured_R_cycles": float((r_phase[0]-r_phase[-1])/(2*math.pi)),
        "minimum_r_amplitude_over_initial": float(np.min(abs(coefficients[:, 0])/initial_r)),
        "maximum_r_phase_error_rad": float(np.max(abs(
            r_phase-r_phase[0] + np.arange(len(rows))*omega[right]*model.dt))),
        "maximum_r_amplitude_change_relative": float(np.max(abs(abs(coefficients[:, 0])/initial_r-1))),
        "maximum_longitudinal_E_relative_to_initial_E": float(np.max(abs(rows[:, 0] @ BHAT))
            / np.linalg.norm(rows[0, 0])),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("make")
    make.add_argument("output", type=Path)
    make.add_argument("unit", choices=("norm", "si"))
    make.add_argument("--case", choices=("W", "W-db"), default="W")
    make.add_argument("--polarization", choices=("on", "off"), default="on")
    make.add_argument("--amplitude", type=float, default=0.005)
    make.add_argument("--seed", type=int, default=100)
    make.add_argument("--thermal-factor", type=float, default=1.0)
    make.add_argument("--levels", type=int, choices=range(1, 5), default=1)
    make.add_argument("--pilot-steps", type=int)
    project = commands.add_parser("project")
    project.add_argument("run", type=Path)
    project.add_argument("--control", type=Path)
    project.add_argument("--replay", type=Path)
    project.add_argument("--out", type=Path, required=True)
    validate = commands.add_parser("validate")
    validate.add_argument("params", type=Path)
    args = parser.parse_args()
    if args.command == "make":
        if not (0 <= args.amplitude <= 0.02 and math.isfinite(args.thermal_factor)
                and args.thermal_factor >= 0 and 0 <= args.seed < 2**64
                and (args.pilot_steps is None or args.pilot_steps >= 1)):
            parser.error("invalid pilot amplitude, temperature, seed, or step count")
        make_inputs(args.output, args.unit, args.case, args.polarization, args.amplitude,
                    args.seed, args.thermal_factor, args.levels, args.pilot_steps)
    elif args.command == "project":
        args.out.write_text(json.dumps(summarize(args.run, args.control, args.replay),
                                       indent=2, allow_nan=False)+"\n")
    else:
        print(json.dumps(validate_projection(uniform.read_params(args.params)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
