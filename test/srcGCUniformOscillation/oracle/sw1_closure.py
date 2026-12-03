#!/usr/bin/env python3
"""Freeze, launch and score the SW-1 linked translated-rest measurement.

The application-screen executable supplies staggered Fourier coefficients
from the production ECSIM step. This scorer compares paired signed runs and
checks Faraday independently in Fourier space. It keeps linked numerical
wiring and physical attribution as separate results.
"""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np

from application_reference import sw1
from application_screen import ROOT, load_run, run_case, sha, write_json


AXIAL = ((1, 0, 0), (5, 0, 0), (8, 0, 0), (13, 0, 0))
OBLIQUE = (15, 1, 1)
FIELDS = ("E_OLD", "E_RECON", "E_STORED", "E_SOLVED", "B_OLD", "B_NEW")
CURRENTS = ("JM_INTRINSIC", "JM_MOVING")
FILTER_CHANNELS = {
    "E_OLD_GATHER": "E_OLD", "E_SOLVED_GATHER": "E_SOLVED",
    "B_OLD_GATHER": "B_OLD", "B_NEW_GATHER": "B_NEW",
    "J_THETA_VISIBLE": "J_THETA_RAW",
}
# F has nonzero support at each offset [-2,2]^3. Each mass coupling
# spans at most one cell in each coordinate. On the frozen periodic
# mesh the 1-D pairs inside the filter support number 2+3+3+3+2.
SEAM_DIAGONAL_TERMS = 13**3
SEED_SIGNS = {"plus": 1, "minus": -1}
FRAMES = ("moving", "rest")
# Reuse the application's startup and conservative true-residual limits.
STARTUP_RELATIVE = 1e-12
SOLVE_RELATIVE = 1e-12
COMBINED_SOLVE_TARGET = 9e-13
SCHEMA = "SW1_CLOSURE_2"
# Allow for double grid rounding, sparse curl arithmetic, Fourier projection,
# and the independent Python complex arithmetic. Use B0 as an absolute scale
# since subtraction of the uniform guide field can hide a small signal.
ARITHMETIC_RELATIVE = 128 * np.finfo(float).eps


def array(value):
    """Serialize complex scalars/vectors as adjacent real and imaginary parts."""
    value = np.asarray(value)
    return np.stack((value.real, value.imag), axis=-1).tolist()


def phasors(text):
    values = np.asarray(text, dtype=float)
    if len(values) != 6 or not np.isfinite(values).all():
        raise ValueError("expected three finite complex components")
    return values[::2] + 1j*values[1::2]


def norm(vector):
    return float(np.linalg.norm(vector))


def projection(value, direction, resolution):
    if norm(direction) <= resolution:
        return None
    return np.vdot(direction, value)/np.vdot(direction, direction)


def model_factors(k, h, u):
    """Compact centre/corner staggered curl and two scalar response models."""
    half = np.asarray(k)*h/2
    cos = np.cos(half)
    # Apply sin in the differentiated coordinate and the two cosine
    # averages transversely. Direct products also work at Nyquist.
    d = (2/h)*np.sin(half)*np.array([cos[1]*cos[2], cos[0]*cos[2], cos[0]*cos[1]])
    omega = k @ u
    transport = None if omega == 0 else float((d @ u)/omega)
    return d, transport, float(np.prod(cos)), float(np.prod(np.sinc(half/np.pi)))


def compact_filter_factor(k, h):
    """S is the tensor binomial filter and F = 2S − S² preserves DC.

    Each 1-D [1/4, 1/2, 1/4] pass has symbol cos²(k_d h/2). F is
    symmetric on the periodic uniform lattice, so gather and adjoint
    scatter have the same multiplier even on the staggered lattices.
    """
    s = np.prod(np.cos(np.asarray(k)*h/2)**2)
    return float(s*(2-s))


def time_record(step, dt, theta):
    t0 = (step-1)*dt
    return np.asarray([t0, t0+theta*dt, t0+dt])


def transport_summary(vector, reference, resolution):
    """Report complex transfer, with a phase only when that projection is resolved."""
    transfer = projection(vector, reference, resolution)
    return {"vector": array(vector), "norm": norm(vector),
            "projection_on_reference": None if transfer is None else array(transfer),
            "phase_rad": None if transfer is None or abs(transfer)*norm(reference) <= resolution
            else float(np.angle(transfer))}


def translated_step(moving, rest, times, theta, c, k, h, u, field_resolution):
    """Evaluate the exact Faraday ledger for translated endpoint differences.

    Fourier analysis uses e^{-ik·x}; translating a field by U t multiplies
    its coefficient by P = e^{-ik·U t}. Faraday uses the real grid's
    compact curl iD and the solver's E_theta. P changes within each step,
    so the transported rest field contributes an additional endpoint term.
    Only the motional *component* of the measured electric field has gain g.
    """
    t0, tt, t1 = times
    dt = t1-t0
    d, t_curl, model_a, model_s = model_factors(k, h, u)
    p0, pt, p1 = np.exp(-1j*(k @ u)*times)
    m0, m1, em = (moving[tag] for tag in ("B_OLD", "B_NEW", "E_SOLVED"))
    r0, r1, er = (rest[tag] for tag in ("B_OLD", "B_NEW", "E_SOLVED"))
    delta_e = em-pt*er
    btheta = (1-theta)*m0+theta*m1
    q = np.cross(u, btheta)
    gain = projection(-c*delta_e, q, max(norm(u), c)*field_resolution)
    raw_gain = None if gain is None else projection(-c*(em-er), q, 0.)
    bias = None if gain is None else projection(c*(1-pt)*er, q, 0.)
    e_motional = None if gain is None else -gain*q/c
    e_remainder = None if gain is None else delta_e-e_motional
    b_before = m0-p0*r0
    b_after = m1-p1*r1
    change = b_after-b_before
    induction = -1j*c*dt*np.cross(d, delta_e)
    # Both rest endpoints must have their own translation. Dropping either
    # part is visible even when both individual Faraday updates are exact.
    shift = (p0-pt)*r0+(pt-p1)*r1
    return {
        "time": {"old": t0, "theta": tt, "new": t1},
        "wavevector": k.tolist(), "curl_wavevector": d.tolist(),
        "rigid_phase_increment_rad": float(-(k @ u)*dt),
        "pure_curl_g1_linear_phase_increment_rad": float(-(d @ u)*dt),
        "pure_curl_g1_transport_fraction": t_curl,
        "model_a_gain": model_a, "model_s_gain": model_s,
        "unshifted_electric_difference": array(em-er), "translated_electric_difference": array(delta_e),
        "moving_e_old": array(moving["E_OLD"]), "rest_e_old": array(rest["E_OLD"]),
        "moving_e_solved": array(em), "rest_e_solved": array(er),
        "moving_e_solve_change": array(em-moving["E_OLD"]),
        "rest_e_solve_change": array(er-rest["E_OLD"]),
        "moving_b_theta_affine": array(btheta),
        "motional_normalizer": array(q), "motional_normalizer_norm": norm(q),
        "gain_resolution_floor": max(norm(u), c)*field_resolution,
        "gain": None if gain is None else array(gain),
        "raw_gain": None if raw_gain is None else array(raw_gain),
        "raw_minus_translated_gain": None if bias is None else array(raw_gain-gain),
        "expected_raw_gain_bias": None if bias is None else array(bias),
        "raw_gain_bias_defect": None if bias is None else float(abs(raw_gain-gain-bias)),
        "motional_transport_component": None if gain is None or t_curl is None else array(gain*t_curl),
        "electric_remainder": None if e_remainder is None else array(e_remainder),
        "moving_magnetic_advance": transport_summary(m1, m0, field_resolution),
        "rest_magnetic_advance": transport_summary(r1, r0, field_resolution),
        "shifted_rest_vs_moving_advance": transport_summary(m1, p1*r1, field_resolution),
        "unshifted_magnetic_endpoint_defect": transport_summary(m1-r1, r1, field_resolution),
        "translated_magnetic_endpoint_defect": transport_summary(b_after, p1*r1, field_resolution),
        "faraday": {
            "magnetic_change": array(change), "induction": array(induction), "rest_shift": array(shift),
            "motional_induction": None if gain is None else array(-1j*c*dt*np.cross(d, e_motional)),
            "remainder_induction": None if gain is None else array(-1j*c*dt*np.cross(d, e_remainder)),
            # (D × (U × B)) = U (D · B) − B (D · U).
            "motional_induction_divergence_part": None if gain is None
            else array(1j*dt*gain*u*(d @ btheta)),
            "defect_norm": norm(change-induction-shift),
        },
    }


def freeze(directory, profile, seed, amplitude, rank_layouts=None, sensitivity=False, input_files=(),
           markers=16, arm="unfiltered"):
    """Build selected Cartesian panels and immutable configuration receipts."""
    if not 0 < seed < 2**64 or not 0 < amplitude < 1:
        raise ValueError("need a nonzero uint64 seed and 0 < amplitude < 1")
    directory.mkdir(parents=True)
    ranks = rank_layouts or ((1, 4) if profile == "full" else (1,))
    if profile == "full":
        full = [(mode, pol) for mode in AXIAL for pol in (1, 2)] + [(OBLIQUE, 1)]
        half = [(mode, 1) for mode in (*AXIAL, OBLIQUE)] + [(AXIAL[1], 2), (AXIAL[2], 2)]
    else:
        full = half = [(AXIAL[2], pol) for pol in ((1,) if profile == "quick" else (1, 2))]
    scales = sw1()
    cases, groups = {}, []

    def params(case, mode, frame, count, dt_scale, pol, amp, e_fraction, rank):
        dt_omega = dt_scale*scales["dt_omega_i"]
        path = directory/f"{case}.params"
        # AS_PERIODIC_2 retains the existing application packet layout.
        # CLOSURE enables a signed cosine seed, with no external forcing.
        tokens = ("AS_PERIODIC_2", frame, 45, 1, count, seed, dt_omega,
                  scales["alfven_over_c"], scales["wind_over_c"], scales["electron_vt_over_c"],
                  scales["ion_vt_over_c"], amp, 0., 0., 0, 1)
        path.write_text(" ".join(map(str, tokens))+"\n"+" ".join(map(str, mode))+"\n"
                        +f"CLOSURE {pol} 0.0 {e_fraction}\n")
        cases[case] = {"params_file": path.name, "params_sha256": sha(path), "frame": frame,
                       "angle_deg": 45, "grid_factor": 1, "steps": count, "seed": seed,
                       "dt_omega_i": dt_omega, "seed_amplitude_over_b0": amp, "modes": [mode],
                       "ranks": rank, "polarization": pol, "phase_rad": 0., "rest_e_fraction": e_fraction}

    for rank in ranks:
        for steps, panel in ((1, full), (2, half)):
            # The reviewed half-step matrix starts on one MPI layout.
            if steps == 2 and rank != ranks[0]:
                continue
            for mode, pol in panel:
                stem = f"m{'_'.join(map(str, mode))}-r{rank}-dt{steps}-p{pol}"
                variants = [("primary", amplitude, 0.)]
                if sensitivity and mode in (AXIAL[1], AXIAL[2]):
                    variants.extend((("half-amplitude", amplitude/2, 0.),
                                     ("second-e", amplitude, .5)))
                for variant, amp, e_fraction in variants:
                    group = {"mode": mode, "polarization": pol, "ranks": rank, "steps": steps,
                             "variant": variant, "amplitude_over_b0": amp, "signed_cases": {},
                             "zero_cases": {}}
                    for frame in FRAMES:
                        # Unseeded particles/fields do not depend on mode or
                        # polarization. A zero trace nonetheless must project
                        # the same mode, so use the shared multimode case below.
                        zero = f"zero-r{rank}-dt{steps}-{frame}"
                        group["zero_cases"][frame] = zero
                        group["signed_cases"][frame] = {}
                        for sign, factor in SEED_SIGNS.items():
                            case = f"{stem}-{variant}-{frame}-{sign}"
                            params(case, mode, frame, steps, 1/steps, pol, factor*amp, e_fraction, rank)
                            group["signed_cases"][frame][sign] = case
                    groups.append(group)
            modes = list(dict.fromkeys(mode for mode, _ in panel))
            for frame in FRAMES:
                name = f"zero-r{rank}-dt{steps}-{frame}"
                params(name, modes[0], frame, steps, 1/steps, 1, 0., 0., rank)
                case = cases[name]
                path = directory/case["params_file"]
                header, _, trailer = path.read_text().splitlines()
                path.write_text(header.rsplit(" ", 1)[0]+f" {len(modes)}\n"
                                +"".join(" ".join(map(str, mode))+"\n" for mode in modes)+trailer+"\n")
                case.update(params_sha256=sha(path), modes=modes)
    artifacts = {}
    for original in input_files:
        original = Path(original)
        copied = directory/original.name
        with copied.open("xb") as stream:
            stream.write(original.read_bytes())
        artifacts[copied.name] = sha(copied)
    predictions = []
    for mode in dict.fromkeys(tuple(group["mode"]) for group in groups):
        k = 2*np.pi*np.asarray(mode)/[16., 16., 8.]
        u = np.array([scales["wind_over_c"], 0., 0.])
        d, transport, model_a, model_s = model_factors(k, .5, u)
        for subdivision in (1, 2):
            dt = scales["dt_omega_i"]/scales["alfven_over_c"]/subdivision
            entry = {"mode": mode, "dt": dt, "rigid_phase_rad": float(-(k @ u)*dt),
                     "compact_filter_amplitude_multiplier": compact_filter_factor(k, .5),
                     "pure_curl_transport_fraction": transport}
            for label, gain in (("g1", 1.), ("model_a", model_a), ("model_s", model_s)):
                wdt = gain*(d @ u)*dt
                entry[label] = {"gain": gain, "phase_shorthand_rad": float(-wdt),
                                "old_field_phase_rad": float(-np.arctan(wdt)),
                                "midpoint_field_phase_rad": float(-2*np.arctan(wdt/2))}
            predictions.append(entry)
    path = directory/"predictions.json"
    solver_target = COMBINED_SOLVE_TARGET if arm == "combined" else SOLVE_RELATIVE
    write_json(path, {"schema": SCHEMA, "profile": profile, "scales": scales, "cases": cases,
                      "groups": groups, "build_receipts": artifacts,
                      "arm": arm, "markers_per_species_cell": markers, "counter_stride": 8192,
                      "phase_and_transport_predictions": predictions,
                      "limits": {"startup_relative": STARTUP_RELATIVE, "solve_relative": SOLVE_RELATIVE,
                                 "solver_target_relative": solver_target,
                                 "arithmetic_relative": ARITHMETIC_RELATIVE},
                      "analysis_sha256": {name: sha(Path(__file__).with_name(name)) for name in
                                          (Path(__file__).name, "application_screen.py", "application_reference.py")},
                      "physical_attribution": "finite-c and temporal bounds require independent support"})
    with (directory/"SHA256SUMS").open("x") as stream:
        for item in sorted(directory.iterdir()):
            if item.name != "SHA256SUMS":
                stream.write(f"{sha(item)}  {item.name}\n")
    for item in directory.iterdir():
        item.chmod(0o444)
    return path


def close(actual, expected, label, scale=1.):
    if norm(np.asarray(actual)-expected) > ARITHMETIC_RELATIVE*scale:
        raise ValueError(f"{label} differs from its declared configuration")


def parse_observer(path):
    """Parse passive observer rows with unambiguous step/mode/species keys."""
    records = {tag: {} for tag in ("LOAD", "SETUP", "TIME", "FIELD", "PUSH", "JM", "FILTER", "DIAGONAL", "TARGET")}
    key_count = {"LOAD": 0, "SETUP": 0, "TIME": 1, "FIELD": 3, "PUSH": 3, "JM": 2, "DIAGONAL": 1, "TARGET": 1}
    with path.open() as stream:
        for line in stream:
            columns = line.split()
            if not columns:
                continue
            if columns[0] == "APP_LOAD":
                tag = "LOAD"
            elif columns[0] == "APP_FILTER_DIAGONAL":
                tag = "DIAGONAL"
            elif columns[0] == "APP_SOLVE_TARGET":
                tag = "TARGET"
            elif columns[0].startswith("APP_CLOSURE_"):
                tag = columns[0][len("APP_CLOSURE_"):]
            else:
                continue
            if tag not in records:
                continue
            if tag == "FILTER":
                if records[tag] or len(columns) != 2:
                    raise ValueError("invalid or duplicate APP_CLOSURE_FILTER")
                records[tag][()] = columns[1]
                continue
            n = key_count[tag]
            key = tuple(value if tag == "FIELD" and j == 2 else int(value)
                        for j, value in enumerate(columns[1:1+n]))
            if len(key) != n or key in records[tag]:
                raise ValueError(f"invalid or duplicate APP_CLOSURE_{tag} key {key}")
            row = columns[1+n:]
            value = phasors(row) if tag in ("FIELD", "PUSH", "JM") else np.asarray(row, dtype=float)
            if not np.isfinite(value).all():
                raise ValueError(f"nonfinite APP_CLOSURE_{tag} {key}")
            records[tag][key] = value
    return records


def check_diagonal(rows, combined):
    if not combined:
        if rows:
            raise ValueError("unexpected compact filter diagonal witness in unfiltered arm")
        return None
    if rows.keys() != {(1,)} or rows[1,].shape != (3,):
        raise ValueError("combined arm must report the nine-entry diagonal witness at step 1")
    max_error, ratio, terms = rows[1,]
    if max_error < 0 or ratio < 0 or terms != SEAM_DIAGONAL_TERMS:
        raise ValueError("invalid combined filter diagonal witness")
    return {"entries": 9, "seam_cell": [0, 0, 0], "tap_pairs": int(terms),
            "max_absolute_error": max_error, "fraction_of_roundoff_limit": ratio}


def push_current_error(fields, current_scale):
    """Compare currents on the same side of the filter and at the same seed mode."""
    # The push witness projects q w V_mid through CIC at the old marker
    # positions. J_M has no particle velocity witness. Add its separately
    # measured raw scatter before comparing to Jhat + M F E_theta.
    particle_terms = [fields[name] for name in ("PUSH_electron", "PUSH_ion", "J_M")]
    solve = fields["J_THETA_RAW"] if "J_THETA_RAW" in fields else fields["J_THETA"]
    # Include an absolute scale for nearly cancelled currents and each
    # term's norm before summation to account for cancellation.
    scale = current_scale + norm(solve) + sum(map(norm, particle_terms))
    return norm(sum(particle_terms)-solve)/(ARITHMETIC_RELATIVE*scale)


def load(directory, packet_file):
    manifest, packet, config, legacy = load_run(directory)
    if manifest["prediction_sha256"] != sha(packet_file):
        raise ValueError("run does not come from this frozen sweep")
    setup = legacy["APP_SETUP"][()]
    n = np.asarray(setup[:3], dtype=int)
    steps, ranks = (int(x) for x in setup[3:5])
    h, dt, n0, b0, omega, qe, qi, me, mi, ux, vte, vti = setup[5:]
    if steps != config["steps"] or ranks != config["ranks"] or ranks != manifest["ranks"]:
        raise ValueError("runtime step or rank count differs from the packet")
    if list(n) != [32, 32, 16] or h != .5:
        raise ValueError("closure run did not realize the frozen base mesh")
    records = parse_observer(directory/"stdout.log")
    realized_arm = records["FILTER"].get((), "unfiltered")
    if realized_arm != packet["arm"]:
        raise ValueError(f"runtime filter arm was {realized_arm}, expected {packet['arm']}")
    diagonal = check_diagonal(records["DIAGONAL"], realized_arm == "combined")
    if records["LOAD"].keys() != {()} or not np.array_equal(records["LOAD"][()],
            [packet["markers_per_species_cell"], packet["counter_stride"]]):
        raise ValueError("marker count or counter layout differs from the frozen launch")
    if set(records["SETUP"]) != {()} or len(records["SETUP"][()]) != 18:
        raise ValueError("missing or invalid APP_CLOSURE_SETUP")
    details = records["SETUP"][()]
    pol, amp, phase, e_fraction, theta, c = details[:6]
    u = details[6:9]
    guide = details[9:12]
    basis = details[15:18]
    scales = packet["scales"]
    close(details[:6], [config["polarization"], config["seed_amplitude_over_b0"], config["phase_rad"],
                         config["rest_e_fraction"], .5, 1.], "closure settings")
    close(details[12:15], config["modes"][0], "seed mode")
    close(u, [scales["wind_over_c"] if config["frame"] == "moving" else 0., 0., 0.], "velocity")
    close([ux, omega, dt*omega, vte, vti], [u[0], scales["alfven_over_c"], config["dt_omega_i"],
                                          scales["electron_vt_over_c"], scales["ion_vt_over_c"]], "units")
    close(guide/b0, [math.sqrt(.5), 0., math.sqrt(.5)], "background magnetic direction")
    close(norm(basis), 1., "magnetic seed polarization magnitude")
    close([4*np.pi*n0*qi*qi/mi, 100*me/mi, qe/qi, b0*qi/(mi*omega)], [1., 1., -1., 1.], "normalization")
    step_keys = {(i,) for i in range(1, steps+1)}
    mode_keys = {(i, m) for (i,) in step_keys for m in range(len(config["modes"]))}
    filter_tags = (*FILTER_CHANNELS, "J_THETA_RAW") if realized_arm == "combined" else ()
    sampled_tags = (*FIELDS, *filter_tags)
    primary_fields = {key for key in records["FIELD"] if key[2] not in CURRENTS}
    if records["TIME"].keys() != step_keys or primary_fields != {
            (*key, tag) for key in mode_keys for tag in sampled_tags}:
        raise ValueError("closure step/mode records missing or unexpected")
    target = packet["limits"]["solver_target_relative"]
    if records["TARGET"].keys() != step_keys or any(
            row.shape != (1,) or row[0] != target for row in records["TARGET"].values()):
        raise ValueError("effective GMRES target differs from the frozen sweep")
    for key in step_keys:
        if records["TIME"][key].shape != (3,):
            raise ValueError("bad shape for closure time")
        close(records["TIME"][key], time_record(key[0], dt, theta), "field observer timestamp", max(dt, 1.))
    for required, keys in (("JM", mode_keys), ("PUSH", {(*key, s) for key in mode_keys for s in (0, 1)})):
        if records[required].keys() != keys:
            raise ValueError(f"incomplete required {required} observer")
    for name in CURRENTS:
        keys = {key[:2] for key in records["FIELD"] if key[2] == name}
        if keys and keys != mode_keys:
            raise ValueError(f"incomplete optional {name} observer")
    field = records["FIELD"]
    abs_scale = ARITHMETIC_RELATIVE*b0
    field_limit = abs_scale
    errors = {}
    current_scale = (abs(qe)+abs(qi))*n0*max(vte, vti, norm(u))
    if diagonal is not None:
        errors["seam_diagonal_over_roundoff_guard"] = diagonal["fraction_of_roundoff_limit"]
    modes = []
    for m, mode in enumerate(config["modes"]):
        k = 2*np.pi*np.asarray(mode)/(n*h)
        d, _, _, _ = model_factors(k, h, u)
        filter_factor = compact_filter_factor(k, h)
        if m == 0:
            # A cosine mode has positive-k coefficient A e^{iφ}/2.
            seed_b = 0.5*amp*b0*basis*np.exp(1j*phase)
            seed_e = e_fraction*seed_b-np.cross(u, seed_b)/c
            errors["initial_seed_b_over_roundoff_guard"] = norm(field[1, m, "B_OLD"]-seed_b)/field_limit
            errors["initial_seed_e_over_roundoff_guard"] = norm(field[1, m, "E_OLD"]-seed_e)/field_limit
        rows = []
        for i in range(1, steps+1):
            key = (i, m)
            f = {tag: field[(*key, tag)] for tag in sampled_tags}
            f.update({tag: field[(*key, tag)] for tag in CURRENTS if (*key, tag) in field})
            legacy_mode = legacy["APP_MODE"][key]
            f["J_HAT"] = phasors(legacy_mode[6:12])
            f["J_THETA"] = phasors(legacy_mode[12:18])
            f["M_E"] = f["J_THETA"]-f["J_HAT"]
            f["J_M"] = records["JM"][key]
            for s, name in enumerate(("electron", "ion")):
                f[f"PUSH_{name}"] = records["PUSH"][(*key, s)]
            errors[f"mode{m}_step{i}_push_vs_solve_current_over_roundoff_guard"] = push_current_error(f, current_scale)
            # Independent comparison of the sampled field read by Faraday
            # against the solver's x/E_conv+E^n reconstructed in the probe.
            errors[f"mode{m}_step{i}_e_reconstruct_over_roundoff_guard"] = (
                norm(f["E_RECON"]-f["E_SOLVED"])/field_limit)
            errors[f"mode{m}_step{i}_e_stored_over_roundoff_guard"] = (
                norm(f["E_STORED"]-f["E_SOLVED"])/field_limit)
            errors[f"mode{m}_step{i}_existing_e_observer_over_roundoff_guard"] = (
                norm(phasors(legacy_mode[:6])-f["E_RECON"])/field_limit)
            induction = -1j*c*dt*np.cross(d, f["E_SOLVED"])
            limit = ARITHMETIC_RELATIVE*(b0+norm(f["B_OLD"])+norm(f["B_NEW"])+norm(induction))
            errors[f"mode{m}_step{i}_raw_faraday_over_roundoff_guard"] = (
                norm(f["B_NEW"]-f["B_OLD"]-induction)/limit)
            if realized_arm == "combined":
                for filtered, raw in FILTER_CHANNELS.items():
                    # The stagger phase is already removed from each FFT
                    # lattice. It cannot absorb a discrepancy between
                    # fields before and after the production filter.
                    scale = b0 if raw in FIELDS else abs(qi)*n0*max(vte, vti, norm(u))
                    scale += norm(f[raw])
                    errors[f"mode{m}_step{i}_{filtered}_filter_transfer_over_roundoff_guard"] = (
                        norm(f[filtered]-filter_factor*f[raw])/(ARITHMETIC_RELATIVE*scale))
            if rows:
                errors[f"mode{m}_step{i}_b_continuity_over_roundoff_guard"] = (
                    norm(f["B_OLD"]-rows[-1]["B_NEW"])/field_limit)
            rows.append(f)
        modes.append(rows)
    # The raw oblique launch can violate Gauss by construction. Retain
    # the actual defect and gate the neutral axial launches separately.
    initial = legacy["APP_STATE"][0,]
    startup = {"gauss_h_over_b0": initial[0]*h/b0, "charge_4pi_h_over_b0": 4*np.pi*initial[1]*h/b0,
               "div_b_h_over_b0": initial[2]*h/b0}
    errors["initial_charge_over_guard"] = startup["charge_4pi_h_over_b0"]/STARTUP_RELATIVE
    errors["initial_div_b_over_guard"] = startup["div_b_h_over_b0"]/STARTUP_RELATIVE
    if not any(config["modes"][0][1:]) or amp == 0:
        errors["initial_gauss_over_guard"] = startup["gauss_h_over_b0"]/STARTUP_RELATIVE
    first = legacy["APP_FIRST"][()]
    first_current_scale = abs(qi)*n0*(np.prod(n)*h**3)*vte
    errors["first_integrated_current_over_guard"] = (
        norm(first[1:4]-first[4:7]-first[7:10])/first_current_scale/STARTUP_RELATIVE)
    residual = max(x[0] for x in legacy["APP_RESIDUAL"].values())
    if residual < 0:
        raise ValueError("nonphysical negative true residual bound")
    errors["certified_residual_over_limit"] = residual/SOLVE_RELATIVE
    species = {}
    for s, label in enumerate(("electron", "ion")):
        moment = legacy["APP_MOMENTS"][0, s]
        species[label] = {"count": int(moment[0]), "weight": moment[1], "charge": moment[2],
                          "mean_velocity": (moment[3:6]/moment[1]).tolist()}
        errors[f"{label}_initial_count_over_guard"] = (
            abs(moment[0]/(packet["markers_per_species_cell"]*np.prod(n))-1)/STARTUP_RELATIVE)
        expected_weight = n0*np.prod(n)*h**3
        errors[f"{label}_initial_weight_over_guard"] = abs(moment[1]/expected_weight-1)/STARTUP_RELATIVE
        expected_charge = (qe if s == 0 else qi)*expected_weight
        errors[f"{label}_initial_charge_over_guard"] = abs(moment[2]/expected_charge-1)/STARTUP_RELATIVE
    return {"config": config, "manifest": manifest, "n": n, "h": h, "b0": b0, "c": c, "u": u,
            "dt": dt, "theta": theta, "basis": basis, "times": records["TIME"], "fields": modes,
            "checks": errors, "startup": startup, "residual": residual, "initial_species": species,
            "first_assembled_current": first[1:4].tolist(),
            "filter_diagonal": diagonal,
            "solver_target_relative": target,
            "source_log_sha256": sha(directory/"stdout.log")}


def signed_fields(plus, minus, zero):
    """Use the odd-in-seed component and report the seed-even background."""
    if plus.keys() != minus.keys() or plus.keys() != zero.keys():
        raise ValueError("different channels in matched signs and zero trace")
    odd = {name: (plus[name]-minus[name])/2 for name in plus}
    even = {name: (plus[name]+minus[name])/2-zero[name] for name in plus}
    return odd, even


def paired_group(group, runs):
    mode = group["mode"]
    steps = group["steps"]
    moving = runs[group["signed_cases"]["moving"]["plus"]]
    dt, theta, h, c, u, b0 = (moving[name] for name in ("dt", "theta", "h", "c", "u", "b0"))
    k = 2*np.pi*np.asarray(mode)/(moving["n"]*h)
    field_limit = ARITHMETIC_RELATIVE*b0
    traces, even_norms, signed_startup = {}, {}, {}
    members = []
    for frame in FRAMES:
        plus, minus = (runs[group["signed_cases"][frame][sign]] for sign in SEED_SIGNS)
        zero = runs[group["zero_cases"][frame]]
        members.extend((plus, minus, zero))
        for signed in (plus, minus):
            close(signed["basis"], moving["basis"], "paired spin polarization")
        for source in (plus, minus, zero):
            close(source["u"], u if frame == "moving" else np.zeros(3), "paired drift")
            close([source[name] for name in ("dt", "theta", "h", "c", "b0")],
                  [dt, theta, h, c, b0], "paired geometry and time levels", max(dt, c, 1.))
            for step in range(1, steps+1):
                close(source["times"][step,], moving["times"][step,], "paired time levels", max(dt, 1.))
            if source["config"]["seed"] != moving["config"]["seed"]:
                raise ValueError("matched closure runs used different load seeds")
        zero_mode = tuple(tuple(x) for x in zero["config"]["modes"]).index(tuple(mode))
        signed_startup[frame] = {
            "plus": {"constraints": plus["startup"], "initial_species": plus["initial_species"],
                     "first_assembled_current": plus["first_assembled_current"]},
            "minus": {"constraints": minus["startup"], "initial_species": minus["initial_species"],
                      "first_assembled_current": minus["first_assembled_current"]},
        }
        paired = [signed_fields(p, m, z) for p, m, z in
                  zip(plus["fields"][0], minus["fields"][0], zero["fields"][zero_mode])]
        traces[frame] = [odd for odd, _ in paired]
        even_norms[frame] = [{channel: norm(value) for channel, value in even.items()} for _, even in paired]
    if len({s["manifest"]["executable_sha256"] for s in members}) != 1:
        raise ValueError("matched signs, zero and frames require the same executable")
    solved = []
    for step in range(1, steps+1):
        moving_step, rest_step = (traces[frame][step-1] for frame in FRAMES)
        measurement = translated_step(moving_step, rest_step, moving["times"][step,], theta, c, k, h, u, field_limit)
        measurement["faraday"]["arithmetic_guard"] = 4*field_limit
        for frame, f in zip(FRAMES, (moving_step, rest_step)):
            measurement[f"{frame}_currents"] = {name: array(value) for name, value in f.items()
                                              if name not in FIELDS and not name.endswith("_GATHER")}
            measurement[f"{frame}_filtered_gather_fields"] = {name: array(value) for name, value in f.items()
                                                               if name.endswith("_GATHER")}
        solved.append(measurement)
    linked = "PASS" if (all(max(x["checks"].values()) <= 1 for x in members)
                        and all(x["faraday"]["defect_norm"] <= x["faraday"]["arithmetic_guard"] for x in solved)) else "FAIL"
    return {**group, "linked_observer_status": linked, "measurements": solved, "startup": signed_startup,
            "seed_even_norms": even_norms, "physical_attribution_status": "SKIPPED",
            "physical_attribution_reason": "need independent finite-c, seed-odd loading and time-centre bounds",
            "additional_oblique_reference_required": bool(any(mode[1:])),
            "axis_and_conventions": {"time": "d_i/c_sim", "position": "d_i", "fields": "Gaussian code units",
                                     "velocity": "c_sim", "fourier": "exp(-i k.x), at field's own lattice"},
            "observables": {"J_HAT": "production total explicit current as recorded by APP_MODE",
                            "M_E": "production total mass response J_theta − J_hat as recorded by APP_MODE",
                            "J_M": "separate production magnetization current when observer is present",
                            "PUSH": "species midpoint velocity response scattered with CIC at X^(n+1/2)",
                            "species_resolved_solve_terms_status": "SKIPPED"}}, traces


def across_time_steps(full_group, full_trace, half_group, half_trace, dt, u, k, c, theta, resolution):
    """Compare a common endpoint, and support the full-step normalization.

    The full and two half solves are at distinct times. Averaging the two
    half gains is displayed only as a temporal-sensitivity diagnostic. The
    first half endpoint *does* coincide with the full solve at theta=1/2,
    so the observed rest magnetic field there supports the full reference.
    """
    full = full_group["measurements"][0]
    half_first, half_second = half_group["measurements"]
    close(full["time"]["new"], half_second["time"]["new"], "common magnetic endpoint", max(dt, 1.))
    close(full["time"]["theta"], half_first["time"]["new"], "reference midpoint", max(dt, 1.))
    for frame in FRAMES:
        close(full_trace[frame][0]["B_OLD"], half_trace[frame][0]["B_OLD"],
              "refinement common magnetic start", resolution/ARITHMETIC_RELATIVE)
    p_mid = np.exp(-1j*(k @ u)*full["time"]["theta"])
    p_end = np.exp(-1j*(k @ u)*full["time"]["new"])
    end_defect_full = full_trace["moving"][0]["B_NEW"]-p_end*full_trace["rest"][0]["B_NEW"]
    end_defect_half = half_trace["moving"][1]["B_NEW"]-p_end*half_trace["rest"][1]["B_NEW"]
    reference_affine = (1-theta)*full_trace["rest"][0]["B_OLD"]+theta*p_end*full_trace["rest"][0]["B_NEW"]
    reference_time_center = p_mid*half_trace["rest"][0]["B_NEW"]
    reference_q = np.cross(u, reference_affine)
    shifted_motional_e = -np.cross(u, reference_time_center)/c
    normalization_gain = projection(-c*shifted_motional_e, reference_q, max(c, norm(u))*resolution)
    midpoint_drift = half_trace["rest"][0]["B_NEW"] - \
        ((1-theta)*full_trace["rest"][0]["B_OLD"]+theta*full_trace["rest"][0]["B_NEW"])
    average_half = None if half_first["gain"] is None or half_second["gain"] is None else (
        np.asarray(half_first["gain"])+np.asarray(half_second["gain"]))/2
    return {"mode": full_group["mode"], "ranks": full_group["ranks"],
            "polarization": full_group["polarization"], "variant": full_group["variant"],
            "magnetic_endpoint_time": full["time"]["new"],
            "translated_endpoint_defect_full_dt": array(end_defect_full),
            "translated_endpoint_defect_two_half_steps": array(end_defect_half),
            "translated_endpoint_defect_difference_norm": norm(end_defect_full-end_defect_half),
            "full_theta_time": full["time"]["theta"],
            "half_solve_times": [half_first["time"]["theta"], half_second["time"]["theta"]],
            "midpoint_rest_magnetic_support": array(reference_time_center),
            "midpoint_rest_magnetic_support_from": "first half-step endpoint",
            "rest_full_step_affine_error_norm": norm(midpoint_drift),
            "full_step_reference_gain_using_translated_rest_normalizer": None
            if normalization_gain is None else array(normalization_gain),
            "full_gain": full["gain"],
            "mean_half_solve_gain_sensitivity": None if average_half is None else average_half.tolist(),
            "full_minus_mean_half_gain_sensitivity": None if average_half is None or full["gain"] is None
            else (np.asarray(full["gain"])-average_half).tolist(),
            "time_center_uncertainty": "unbounded; half-solve interpolation and full-reference midpoint have no error certificate"}


def report(campaign):
    packet_path = campaign/"predictions.json"
    packet = json.loads(packet_path.read_text())
    if packet["schema"] != SCHEMA:
        raise ValueError("incompatible sweep schema")
    results, groups, traces, runs = {}, {}, {}, {}
    for name, config in packet["cases"].items():
        path = campaign/"runs"/name
        if not path.exists():
            results[name] = {"status": "SKIPPED", "reason": "case has not run"}
            continue
        try:
            run = load(path, packet_path)
            runs[name] = run
            checks = run["checks"]
            violation = [label for label, fraction in checks.items() if fraction > 1]
            results[name] = {"status": "FAIL" if violation else "PASS", "checks_fraction_of_limit": checks,
                             "violations": violation, "true_residual_upper": run["residual"],
                             "filter_diagonal": run["filter_diagonal"],
                             "solver_target_relative": run["solver_target_relative"],
                             "source_log_sha256": run["source_log_sha256"], "manifest": run["manifest"],
                             "current_channels": sorted(run["fields"][0][0].keys()-set(FIELDS))}
        except (ValueError, KeyError, OSError, IndexError, ZeroDivisionError) as exc:
            results[name] = {"status": "ERROR", "reason": str(exc)}
    for group in packet["groups"]:
        key = (tuple(group["mode"]), group["ranks"], group["polarization"], group["steps"], group["variant"])
        required = set(group["zero_cases"].values()) | {
            case for signs in group["signed_cases"].values() for case in signs.values()}
        if required - runs.keys():
            groups[key] = {**group, "linked_observer_status": "ERROR" if any(results[case]["status"] == "ERROR"
                for case in required) else "SKIPPED", "physical_attribution_status": "SKIPPED",
                "reason": "incomplete matched panel", "unavailable": sorted(required-runs.keys())}
            continue
        try:
            groups[key], traces[key] = paired_group(group, runs)
        except (ValueError, KeyError, IndexError) as exc:
            groups[key] = {**group, "linked_observer_status": "ERROR", "physical_attribution_status": "SKIPPED",
                           "reason": str(exc)}
    time_comparisons, sensitivities = [], []
    for key in traces:
        mode, rank, pol, steps, variant = key
        group = groups[key]
        if steps == 1 and (half_key := (mode, rank, pol, 2, variant)) in traces:
            source = runs[group["signed_cases"]["moving"]["plus"]]
            try:
                time_comparisons.append(across_time_steps(group, traces[key], groups[half_key], traces[half_key],
                    source["dt"], source["u"], np.asarray(group["measurements"][0]["wavevector"]),
                    source["c"], source["theta"], ARITHMETIC_RELATIVE*source["b0"]))
            except ValueError as exc:
                time_comparisons.append({"key": key, "status": "ERROR", "reason": str(exc)})
        targets = [("polarization", (mode, rank, 2, steps, variant))] if pol == 1 else []
        if variant == "primary":
            targets.extend((label, (mode, rank, pol, steps, label)) for label in ("half-amplitude", "second-e"))
        for label, other in targets:
            if other not in traces:
                continue
            alt = groups[other]
            differences = []
            for step, (first, second) in enumerate(zip(group["measurements"], alt["measurements"])):
                low, high = first["gain"], second["gain"]
                change = None if low is None or high is None else (np.asarray(high)-low).tolist()
                mag = {}
                for frame in FRAMES:
                    a = traces[key][frame][step]["B_NEW"]/group["amplitude_over_b0"]
                    b = traces[other][frame][step]["B_NEW"]/alt["amplitude_over_b0"]
                    mag[frame] = norm(b-a)
                differences.append({"theta_time": first["time"]["theta"], "gain_difference": change,
                                    "seed_amplitude_normalized_b_difference_norm": mag})
            sensitivities.append({"matrix_keys": [key, other], "change": label, "measurements": differences})
    statuses = [r["status"] for r in results.values()]
    comparison_statuses = [g["linked_observer_status"] for g in groups.values()]
    comparison_statuses.extend(x.get("status", "PASS") for x in time_comparisons)
    priorities = ("ERROR", "FAIL", "SKIPPED", "PASS")
    return {"status": next(s for s in priorities if s in statuses+comparison_statuses),
            "arm": packet["arm"],
            "formal_application_status": "SKIPPED",
            "meaning": "linked numerical checks only; finite-c, time-centre and loading uncertainty bounds remain open",
            "run_counts": {status: statuses.count(status) for status in priorities},
            "predictions_sha256": sha(packet_path), "cases": results, "panels": list(groups.values()),
            "common_endpoint_comparisons": time_comparisons, "paired_sensitivities": sensitivities}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    stage = commands.add_parser("freeze", help="write the planned launches before running them")
    stage.add_argument("directory", type=Path)
    stage.add_argument("--profile", choices=("quick", "smoke", "full"), default="full")
    stage.add_argument("--seed", type=int, default=101)
    stage.add_argument("--amplitude", type=float, default=1e-3, help="signed magnetic seed magnitude relative to B0")
    stage.add_argument("--ranks", type=int, nargs="+", help="ordered MPI layouts; half-step runs on the first one")
    stage.add_argument("--markers", type=int, choices=(16, 64, 256), default=16)
    stage.add_argument("--arm", choices=("unfiltered", "combined"), default="unfiltered",
                       help="record which launch configuration the executable represents")
    stage.add_argument("--sensitivity", action="store_true", help="add half-amplitude and paired secondary electric seeds")
    stage.add_argument("--build-receipt", type=Path, action="append", default=[])
    launch = commands.add_parser("run", help="launch the declared signed and zero cases")
    launch.add_argument("executable", type=Path)
    launch.add_argument("directory", type=Path)
    launch.add_argument("--launcher", default="mpiexec")
    launch.add_argument("--case", action="append", help="run only given case names")
    launch.add_argument("--revision", help="Git revision when building from an exported tree")
    score = commands.add_parser("score", help="report runtime checks and measured complex closure")
    score.add_argument("directory", type=Path)
    score.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.command == "freeze":
        if args.ranks and (min(args.ranks) < 1 or len(set(args.ranks)) != len(args.ranks)):
            parser.error("rank layouts must be unique positive values")
        freeze(args.directory, args.profile, args.seed, args.amplitude, args.ranks, args.sensitivity,
               args.build_receipt, args.markers, args.arm)
        return 0
    if args.command == "run":
        packet_path = args.directory/"predictions.json"
        packet = json.loads(packet_path.read_text())
        if packet["schema"] != SCHEMA:
            parser.error("incompatible sweep schema")
        selected = args.case or packet["cases"]
        if invalid := set(selected)-packet["cases"].keys():
            parser.error(f"unknown cases: {', '.join(sorted(invalid))}")
        for artifact, digest in packet["build_receipts"].items():
            if sha(args.directory/artifact) != digest:
                parser.error(f"modified build receipt: {artifact}")
        output = args.directory/"runs"
        output.mkdir(exist_ok=True)
        os.environ["AMPS_SCREEN_MARKERS_PER_SPECIES"] = str(packet["markers_per_species_cell"])
        os.environ["AMPS_SCREEN_COUNTER_STRIDE"] = str(packet["counter_stride"])
        os.environ["AMPS_SCREEN_TERMINAL_FIELDS"] = "0"
        if packet["arm"] == "combined":
            os.environ["AMPS_SCREEN_SPATIAL_FILTER"] = "combined"
        else:
            os.environ.pop("AMPS_SCREEN_SPATIAL_FILTER", None)
        revision = args.revision or subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"], text=True).strip()
        statuses = []
        executable_sha = sha(args.executable)
        for name in selected:
            destination = output/name
            if destination.exists():
                receipt = json.loads((destination/"run_manifest.json").read_text())
                if receipt["executable_sha256"] != executable_sha or receipt["prediction_sha256"] != sha(packet_path):
                    raise ValueError(f"existing case receipt does not match executable or sweep: {name}")
                status = receipt["returncode"]
            else:
                status = run_case(args.executable, packet_path, name, destination, packet["cases"][name]["ranks"],
                                  args.launcher, revision)
            statuses.append(status)
            print(f"{name} exit={status}", flush=True)
        return int(any(statuses))
    try:
        result = report(args.directory)
    except (ValueError, KeyError, OSError, IndexError) as exc:
        result = {"status": "ERROR", "reason": str(exc)}
    if args.out is not None:
        write_json(args.out, result)
    else:
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return int(result["status"] in ("FAIL", "ERROR"))


if __name__ == "__main__":
    raise SystemExit(main())
