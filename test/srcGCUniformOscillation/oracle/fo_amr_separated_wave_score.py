"""Score fixed-window scattering, including finite-domain and timestep controls."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from fo_amr_separated_wave import (
    DOMAINS, SCREEN_LIMIT, SETUPS, UNIFORM, WIDTHS, analytic_screen, case_dir, case_path, digest, read, verify_lock,
)
from fo_amr_vacuum_wave import CENTER, STEPS_PER_TIME, write_json
from fo_amr_vacuum_wave_score import history_checks, peak, read_histories, reflection, scorer_control, transmission


def compare(root, name, steps_per_time=STEPS_PER_TIME):
    if len(steps_per_time) != 2 or steps_per_time[1] != 2 * steps_per_time[0]:
        raise ValueError("Expected a timestep pair with an independent halving")
    setup = SETUPS[name]
    packet = setup.packet()
    fields, histories, topology = {}, {}, {}
    for domain in DOMAINS:
        arms = [("mixed", n) for n in WIDTHS]
        if domain == "primary":
            arms += [("uniform", n) for n in UNIFORM]
        f, h, meta = read_histories(case_dir(root, name, domain), arms, [setup.angle], setup.end_time,
                                    steps_per_time)
        fields.update({(domain, arm, n, s): v for (arm, n, _, s), v in f.items()})
        histories.update({f"{domain}/{key}": values for key, values in h.items()})
        topology.update({f"{domain}/{key}": values for key, values in meta.items()})
    if name != "normal":
        locked = verify_lock(root, name)
        selection_time = read(root / "oblique-lock.json")["time_utc"]
        if any((v["selection_sha256"] != locked or v["start_utc"] <= selection_time)
               for k, v in topology.items() if "/mixed-" in k):
            raise ValueError("Mixed propagation did not follow the frozen selection")
    rows = {}
    for steps in steps_per_time:
        t = np.arange(setup.end_time * steps + 1) * (1 / steps)
        inc, ret, tx = setup.windows(t)
        reference = packet.analytic(setup.down, t[tx])
        # Unscored attribution. Implicit midpoint rotates a continuum
        # Fourier mode by exactly 2 atan(omega dt/2) per step. Holding
        # that temporal dispersion fixed isolates the spatial residual.
        midpoint_frequency = 2 * steps * np.arctan(packet.w / (2 * steps))
        modal_amplitude = packet.amplitude * np.exp(1j * packet.k * (setup.down - CENTER))
        midpoint_reference = np.exp(-1j * np.outer(t[tx], midpoint_frequency)) @ modal_amplitude
        for n in WIDTHS:
            mixed, period, far = [fields[d, "mixed", n, steps] for d in DOMAINS]
            coarse, fine = [fields["primary", "uniform", k, steps] for k in (n, 2 * n)]
            for p, pol in enumerate(("TE", "TM")):
                r = reflection(mixed[:, 0, p], coarse[:, 0, p], inc, ret)
                samples = mixed[tx, 1, p]
                boundary = {}
                for key, diff in (("period", mixed - period), ("far", period - far)):
                    boundary[key] = {w: peak(diff[window, location, p]) / r["incident_amplitude"]
                                     for w, window, location in (("incident", inc, 0), ("return", ret, 0),
                                                                ("transmission", tx, 1))}
                rows[n, steps, pol] = {
                    "reflection": r, "boundary_sensitivity": boundary,
                    "mixed_vs_continuum": transmission(samples, reference),
                    "diagnostic_mixed_vs_midpoint_continuum": transmission(samples, midpoint_reference),
                    "diagnostic_midpoint_continuum_vs_physical": transmission(midpoint_reference, reference),
                    "mixed_vs_uniform_coarse": transmission(samples, coarse[tx, 1, p]),
                    "mixed_vs_uniform_fine": transmission(samples, fine[tx, 1, p]),
                    "uniform_coarse_vs_continuum": transmission(coarse[tx, 1, p], reference),
                    "uniform_fine_vs_continuum": transmission(fine[tx, 1, p], reference)}
    for (n, steps, pol), row in rows.items():
        paired_n = next(k for k in WIDTHS if k != n)
        paired_steps = next(k for k in steps_per_time if k != steps)
        r = row["reflection"]["amplitude_ratio"]
        parts = {"raw_uniform": row["reflection"]["raw_uniform_background"],
                 "grid_pair": abs(r - rows[paired_n, steps, pol]["reflection"]["amplitude_ratio"]),
                 "dt_pair": abs(r - rows[n, paired_steps, pol]["reflection"]["amplitude_ratio"]),
                 "period": row["boundary_sensitivity"]["period"]["return"],
                 "far_interface": row["boundary_sensitivity"]["far"]["return"]}
        support = max(parts.values())
        row.update(support_components=parts, support=support, largest_support=max(parts, key=parts.get),
                   reflection_plus_support=r + support, amplitude_pass=r <= .01,
                   support_pass=support <= .002)
    fine_n, coarse_n = max(WIDTHS), min(WIDTHS)
    small_step = max(steps_per_time)
    refinements = {}
    for pol in ("TE", "TM"):
        fine = rows[fine_n, small_step, pol]["mixed_vs_continuum"]
        coarse = rows[coarse_n, small_step, pol]["mixed_vs_continuum"]
        refinements[pol] = dict(waveform_error_reduction=coarse["relative_waveform_l2"] / fine["relative_waveform_l2"],
                                waveform_improves=fine["relative_waveform_l2"] < coarse["relative_waveform_l2"],
                                fine_phase_pass=abs(fine["phase_rad"]) <= .15,
                                fine_amplitude_pass=abs(fine["amplitude_ratio"] - 1) <= .02)
    checks = {**history_checks(histories, topology, scorer_control()),
        "reflection_amplitude": all(v["amplitude_pass"] for v in rows.values()),
        "reflection_support": all(v["support_pass"] for v in rows.values()),
        "transmitted_waveform_refinement": all(v["waveform_improves"] for v in refinements.values()),
        "fine_transmitted_phase": all(v["fine_phase_pass"] for v in refinements.values()),
        "fine_transmitted_amplitude": all(v["fine_amplitude_pass"] for v in refinements.values())}
    return {"checks": {k: "PASS" if v else "FAIL" for k, v in checks.items()},
            "histories": histories, "propagation_refinement": refinements,
            "rows": {"-".join(map(str, key)): value for key, value in rows.items()}}


def verify_rejection(root, name):
    """Certify the decision before reporting SKIPPED on a no-lock campaign."""
    if any((root / name).glob("*/mixed-*")):
        raise ValueError(f"Mixed output for unselected candidate {name}")
    analytic_file = root / name / "analytic.json"
    original = read(analytic_file)
    with TemporaryDirectory() as scratch:
        recomputed = analytic_screen(Path(scratch), name)
    for record in (original, recomputed):
        del record["time_utc"]
    if original != recomputed:
        raise ValueError(f"Inconsistent analytic rejection for {name}")
    if not original["admitted"]:
        return
    screen = read(root / name / "uniform-screen.json")
    if (screen["name"] != name or screen["setup"] != original["setup"] or screen["mixed_records_present"] or
            screen["admitted"]):
        raise ValueError(f"Invalid selection state or admitted candidate without a lock: {name}")
    evidence = [root / "card.md", analytic_file]
    measured = {}
    setup = SETUPS[name]
    for n in UNIFORM:
        meta = case_path(root, name, "primary", "uniform", n)
        if read(meta)["setup"] != original["setup"]:
            raise ValueError(f"Wrong uniform geometry: {meta}")
        evidence.append(meta)
        for steps in STEPS_PER_TIME:
            path = case_path(root, name, "primary", "uniform", n, steps)
            evidence.append(path)
            with np.load(path) as data:
                t, field = data["time"], data["fields"]
            count = setup.end_time * steps + 1
            if (not np.array_equal(t, np.arange(count) * (1 / steps)) or
                    field.shape != (count, 2, 2) or not np.isfinite(field).all()):
                raise ValueError(f"Invalid uniform screening trace: {path}")
            inc, ret, _ = setup.windows(t)
            measured[f"{n}-{steps}"] = {p: peak(field[ret, 0, j]) / peak(field[inc, 0, j])
                                         for j, p in enumerate(("TE", "TM"))}
    hashes = {str(path.relative_to(root)): digest(path) for path in evidence}
    maximum = max(x for pair in measured.values() for x in pair.values())
    if (screen["hashes"] != hashes or screen["backgrounds"] != measured or
            screen["max_background"] != maximum or maximum <= SCREEN_LIMIT):
        raise ValueError(f"Unverified uniform rejection for {name}")


def score(root):
    lock = root / "oblique-lock.json"
    if not lock.exists():
        for name in ("A", "B", "C"):
            verify_rejection(root, name)
        return {"normal": compare(root, "normal"), "oblique": {"checks": {"reflection": "SKIPPED"}},
                "selection": None, "linked_amr_wave_and_particles": "SKIPPED"}
    selected = read(lock)["name"]
    return {"normal": compare(root, "normal"), "oblique": compare(root, selected),
            "selection": selected, "linked_amr_wave_and_particles": "SKIPPED"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    result = score(a.root)
    write_json(a.output, result)
    checks = {k: result[k]["checks"] for k in ("normal", "oblique")}
    print(json.dumps(checks, indent=2))
    raise SystemExit(any("FAIL" in c.values() for c in checks.values()))
