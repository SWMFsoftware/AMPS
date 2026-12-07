"""Score the frozen vacuum-wave packet traces written by fo_amr_vacuum_wave.py."""

import argparse
import json
from pathlib import Path

import numpy as np

from fo_amr_vacuum_wave import (
    ALGEBRA_LIMIT, ANGLES, ARMS, DOWNSTREAM, END_TIME, HISTORY_LIMIT,
    Packet, STEPS_PER_TIME, UPSTREAM, write_json,
)


def peak(signal):
    return float(np.max(np.abs(signal)))


def transmission(signal, reference):
    gain = np.vdot(reference, signal) / np.vdot(reference, reference)
    angle = float(np.angle(gain))
    return {"gain_real": float(gain.real), "gain_imag": float(gain.imag),
            "amplitude_ratio": float(np.abs(gain)), "phase_rad": angle,
            "phase_cycles": angle / (2 * np.pi), "center_delay": angle / (2 * np.pi),
            "relative_waveform_l2": float(np.linalg.norm(signal - reference) / np.linalg.norm(reference))}


def reflection(mixed, control, incident, reflected):
    incident_amplitude = peak(control[incident])
    return {"amplitude_ratio": peak((mixed - control)[reflected]) / incident_amplitude,
            "incident_amplitude": incident_amplitude,
            "raw_mixed_background": peak(mixed[reflected]) / incident_amplitude,
            "raw_uniform_background": peak(control[reflected]) / incident_amplitude,
            "pre_interface_matched_difference": peak((mixed - control)[incident]) / incident_amplitude}


def scorer_control():
    # Traces with separated windows exercise subtraction and complex signs.
    incident = np.array([True, True, False, False])
    reference = np.array([2j, 1, .04j, .02], dtype=complex)
    observed = reference.copy()
    observed[-1] += .06j
    r = reflection(observed, reference, incident, ~incident)["amplitude_ratio"]
    target = .94 * np.exp(-.21j)
    gain = transmission(reference * target, reference)
    return {"reflection_error": abs(r - .03), "gain_amplitude_error": abs(gain["amplitude_ratio"] - .94),
            "phase_error": abs(gain["phase_rad"] + .21)}


def read_histories(directory, arms=ARMS, angles=ANGLES, end_time=END_TIME,
                   steps_per_time=STEPS_PER_TIME):
    fields, histories, topology = {}, {}, {}
    for arm, n in arms:
        for angle in angles:
            prefix = f"{arm}-{n}-{angle}"
            description = json.loads((directory / f"{prefix}.json").read_text())
            topology[prefix] = description
            for steps in steps_per_time:
                name = f"{prefix}-{steps}"
                with np.load(directory / f"{name}.npz", allow_pickle=False) as data:
                    t, field = data["time"], data["fields"]
                    h, quadrature = data["history"], data["quadrature_energy"]
                count = end_time * steps + 1
                if (not np.array_equal(t, np.arange(count) * (1 / steps)) or
                        h.shape != (count, 5) or field.shape != (count, 2, 2) or
                        quadrature.shape != (2,) or not all(np.isfinite(a).all() for a in (h, field, quadrature))):
                    raise ValueError(f"Invalid trace {name}")
                if min(h[:, 0]) <= 0:
                    raise ValueError(f"Nonpositive field energy in {name}")
                fields[arm, n, angle, steps] = field
                maxima = np.max(np.abs(h[:, 1:]), axis=0)
                histories[name] = dict(zip(("weak_electric_div", "magnetic_div", "ampere_residual",
                                            "faraday_residual"), map(float, maxima)))
                histories[name].update(
                    initial_energy=float(h[0, 0]), final_energy=float(h[-1, 0]),
                    maximum_relative_energy_drift=peak(h[:, 0] / h[0, 0] - 1),
                    independent_endpoint_energy_error=peak(quadrature / h[[0, -1], 0] - 1))
    return fields, histories, topology


def history_checks(histories, topology, controls):
    return {
        "commuting_identities": all(max(*v["topology"]["transfer_commutators"], v["topology"]["curl_grad"],
                                        v["topology"]["div_curl"]) <= ALGEBRA_LIMIT for v in topology.values()),
        "midpoint_equations": all(max(h["ampere_residual"], h["faraday_residual"]) <= ALGEBRA_LIMIT
                                  for h in histories.values()),
        "divergences": all(max(h["weak_electric_div"], h["magnetic_div"]) <= HISTORY_LIMIT for h in histories.values()),
        "energy_history": all(h["maximum_relative_energy_drift"] <= HISTORY_LIMIT for h in histories.values()),
        "independent_endpoint_energy": all(h["independent_endpoint_energy_error"] <= ALGEBRA_LIMIT for h in histories.values()),
        "sensitivity_controls": (max(controls.values()) <= ALGEBRA_LIMIT and
                                 all(v["diagnostic_faults"]["gradient_electric_div"] > .01 and
                                     v["diagnostic_faults"]["flux_magnetic_div"] > .01 and
                                     abs(v["diagnostic_faults"]["scaled_field_energy_ratio"] - .99**2) <= ALGEBRA_LIMIT
                                     for v in topology.values()))}


def run(directory):
    fields, histories, topology = read_histories(directory)
    rows, refinement = {}, {}
    for angle in ANGLES:
        packet = Packet(angle)
        for steps in STEPS_PER_TIME:
            t = np.arange(END_TIME * steps + 1) * (1 / steps)
            incident, reflected, transmitted = packet.windows(t)
            expected = packet.analytic(DOWNSTREAM, t)[transmitted]
            background = peak(packet.analytic(UPSTREAM, t)[reflected])
            for n in (4, 8):
                mixed = fields["mixed", n, angle, steps]
                coarse = fields["uniform", n, angle, steps]
                fine = fields["uniform", 2 * n, angle, steps]
                for pol, label in enumerate(("TE", "TM")):
                    r = reflection(mixed[:, 0, pol], coarse[:, 0, pol], incident, reflected)
                    r["continuum_window_background"] = background / r["incident_amplitude"]
                    sample = mixed[transmitted, 1, pol]
                    coarse_sample, fine_sample = coarse[transmitted, 1, pol], fine[transmitted, 1, pol]
                    rows[angle, label, n, steps] = {
                        "reflection": r,
                        "transmission_vs_continuum": transmission(sample, expected),
                        "transmission_vs_uniform_coarse": transmission(sample, coarse_sample),
                        "transmission_vs_uniform_fine": transmission(sample, fine_sample),
                        "uniform_coarse_vs_continuum": transmission(coarse_sample, expected),
                        "uniform_fine_vs_continuum": transmission(fine_sample, expected)}
    for (angle, label, n, steps), row in rows.items():
        other_steps = next(k for k in STEPS_PER_TIME if k != steps)
        other_width = next(k for arm, k in ARMS if arm == "mixed" and k != n)
        dt_pair = rows[angle, label, n, other_steps]
        h_pair = rows[angle, label, other_width, steps]
        r = row["reflection"]
        ratio = r["amplitude_ratio"]
        dt_change = abs(ratio - dt_pair["reflection"]["amplitude_ratio"])
        h_change = abs(ratio - h_pair["reflection"]["amplitude_ratio"])
        support = max(dt_change, h_change, r["raw_uniform_background"])
        phase = row["transmission_vs_continuum"]["phase_rad"]
        dt_phase = dt_pair["transmission_vs_continuum"]["phase_rad"]
        row["refinement"] = {"reflection_timestep_change": dt_change, "reflection_grid_change": h_change,
                             "reflection_support_estimate": support,
                             "transmitted_phase_timestep_change_rad": abs(phase - dt_phase),
                             "transmitted_amplitude_timestep_change": abs(
                                 row["transmission_vs_continuum"]["amplitude_ratio"] -
                                 dt_pair["transmission_vs_continuum"]["amplitude_ratio"])}
        row["reflection_below_one_percent"] = ratio <= .01
        row["reflection_support_below_point_two_percent"] = support <= .002
    for angle in ANGLES:
        for pol in ("TE", "TM"):
            fine = rows[angle, pol, 8, 80]["transmission_vs_continuum"]
            coarse = rows[angle, pol, 4, 80]["transmission_vs_continuum"]
            refinement[f"{angle}-{pol}"] = {
                "waveform_error_reduction": coarse["relative_waveform_l2"] / fine["relative_waveform_l2"],
                "waveform_improves": fine["relative_waveform_l2"] < coarse["relative_waveform_l2"],
                "fine_phase_within_limit": abs(fine["phase_rad"]) <= .15,
                "fine_amplitude_within_limit": abs(fine["amplitude_ratio"] - 1) <= .02}
    controls = scorer_control()
    statuses = {**history_checks(histories, topology, controls),
        "reflection_amplitude": all(v["reflection_below_one_percent"] for v in rows.values()),
        "reflection_support": all(v["reflection_support_below_point_two_percent"] for v in rows.values()),
        "transmitted_waveform_refinement": all(v["waveform_improves"] for v in refinement.values()),
        "fine_transmitted_phase": all(v["fine_phase_within_limit"] for v in refinement.values()),
        "fine_transmitted_amplitude": all(v["fine_amplitude_within_limit"] for v in refinement.values())}
    return {"scope": "standalone fixed planar compatible-cochain vacuum packet; normalized c=1",
            "checks": {k: "PASS" if v else "FAIL" for k, v in statuses.items()},
            "linked_amr_wave_and_particles": "SKIPPED", "scorer_controls": controls,
            "propagation_refinement": refinement, "histories": histories, "geometry_controls": topology,
            "packets": {"-".join(map(str, key)): value for key, value in rows.items()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    result = run(args.traces)
    write_json(args.receipt, result)
    print(json.dumps(result["checks"], indent=2))
    raise SystemExit(1 if "FAIL" in result["checks"].values() else 0)
