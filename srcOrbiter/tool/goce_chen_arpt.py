#!/usr/bin/env python3
"""Audit the Chen Ar–Pt MD reference and compare the linked AMPS CLL controls."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ive


DEFAULT_SOURCE = Path("/data/vtenishe/goce/raw/gas-surface-interaction/chen2026")
NATIVE_REVISION = "fa7f840a22d43c932cd5bfa83d605add5d0c5880"
NATIVE_URL = f"https://github.com/YichongChen1997/ScatteringKernels/tree/{NATIVE_REVISION}"
SOURCE_HASHES = {
    "dvsm_events.txt": "1f163f0e03155e24c1495f786c77c49ca910fbe469b00c9b05fcc78946efb474",
    "alpha_arpt_table.txt": "8e525e981845fb37d358c689a495ab771dcc81a9e23a8a51d3348b429b300f96",
    "ptrap_arpt_table.txt": "ec7795d908d371285763c0ddc62cbc16f2baa03c4198b5c6e817e75b98a9b345",
}
ENERGIES_EV = (0.4, 1, 2, 5, 10)
ANGLES_DEG = (15, 30, 45, 60, 75)
N_INCIDENT = 2500
# Match the masses and thermal scale used in the upstream beam and its
# coefficient extractor. The file velocities are in m/s to 0.01 m/s.
AR_MASS_KG = 39.948 * 1.66054e-27
EV_J = 1.602176634e-19
WALL_K = 300.0
KB_J_K = 1.380649e-23
VELOCITY_ROUNDING_M_S = 0.005
COEFFICIENT_ROUNDING = 0.000005
CONTROLS = ("sparta-convention", "momentum-convention")
COORDS = ("x", "y", "z")
ANGLE_BINS = np.linspace(0, 90, 10)
ENERGY_RATIO_BINS = [0, .1, .25, .5, .75, 1, 1.5, np.inf]
FILINOV_FILES = (
    ("filinov2018-i-arxiv.pdf", "f792f2fd1756520321b6a04c5116e805f8cd8910e61159b6d3b008ef953491d2",
     16, 302, 310, "Table 2. Residence time"),
    ("filinov2018-ii-arxiv.pdf", "98317ebb7e96a15ccd9fca1014dd74e74e2409ee5a4fb1e8998926496d32bd64",
     11, 0, 305, "Table 2. Initial sticking"),
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lines(path):
    return (line.split() for line in path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#"))


def table(path, n_components):
    rows = lines(path)
    dimensions = tuple(map(int, next(rows)))
    energies, angles = [tuple(map(float, next(rows))) for _ in dimensions]
    if (dimensions != (6, 7) or energies != (0.05, *ENERGIES_EV)
            or angles != (0, *ANGLES_DEG, 90)):
        raise ValueError(f"Unexpected padded grid in {path}")
    values = np.array([list(map(float, row)) for row in rows])
    if (values.shape != (n_components * 6, 7)
            or not np.all((0 <= values) & (values <= 1))):
        raise ValueError(f"Invalid table coefficients in {path}")
    return values.reshape(n_components, *dimensions)[:, 1:, 1:-1]


def load_reference(directory):
    for name, expected in SOURCE_HASHES.items():
        if digest(directory / name) != expected:
            raise ValueError(f"Unexpected Chen source hash for {name}")
    alpha_t, alpha_n = table(directory / "alpha_arpt_table.txt", 2)
    [trapping] = table(directory / "ptrap_arpt_table.txt", 1)
    rows = lines(directory / "dvsm_events.txt")
    dimensions = tuple(map(int, next(rows)))
    energies, angles = [tuple(map(float, next(rows))) for _ in dimensions]
    if dimensions != (5, 5) or energies != ENERGIES_EV or angles != ANGLES_DEG:
        raise ValueError("Unexpected event-library grid")
    cases = []
    for i, j in itertools.product(range(len(energies)), range(len(angles))):
        energy, theta, count, p = next(rows)
        count = int(count)
        p = float(p)
        if (float(energy), float(theta)) != (energies[i], angles[j]):
            raise ValueError("Unexpected event-library bin order")
        if not 0 <= count <= N_INCIDENT:
            raise ValueError("Invalid return count in event library")
        if abs(p - (1 - count / N_INCIDENT)) > 5e-7 or p != trapping[i, j]:
            raise ValueError("The event header, count and trapping table disagree")
        v = np.array([list(map(float, next(rows))) for _ in range(count)]).reshape(-1, 3)
        if not np.isfinite(v).all() or (v[:, 2] <= 0).any():
            raise ValueError("The event library contains an invalid reflected velocity")
        speed = math.sqrt(2 * energies[i] * EV_J / AR_MASS_KG)
        angle = math.radians(angles[j])
        beam = np.array([speed * math.sin(angle), 0.0, -speed * math.cos(angle)])
        cases.append((energies[i], angles[j], p, alpha_t[i, j], alpha_n[i, j], beam, v))
    if next(rows, None) is not None:
        raise ValueError("Unexpected trailing event-library records")
    if sum(len(case[-1]) for case in cases) != 50251:
        raise ValueError("Unexpected total native returned count")
    return cases


def kinetic_energy(velocities):
    return 0.5 * AR_MASS_KG / EV_J * np.einsum("ij,ij->i", velocities, velocities)


def moments(beam, velocities):
    """Return-only per-impact observables in the source wall frame."""
    if not len(velocities):
        return {}
    speed = np.linalg.norm(beam)
    impulse = AR_MASS_KG * (beam - velocities)
    energy_ev = kinetic_energy(velocities)
    angle_deg = np.degrees(np.arctan2(np.hypot(*velocities[:, :2].T), velocities[:, 2]))
    moments_out = {}
    for axis, v, j in zip(COORDS, velocities.T, impulse.T):
        moments_out[f"out_{axis}_m_s"] = v.mean()
        moments_out[f"sd_{axis}_m_s"] = v.std(ddof=1)
        moments_out[f"wall_impulse_{axis}_kg_m_s"] = j.mean()
        moments_out[f"se_wall_impulse_{axis}_kg_m_s"] = j.std(ddof=1) / math.sqrt(len(j))
    covariance = np.cov(velocities.T / speed)
    for first, second in ((0, 1), (0, 2), (1, 2)):
        moments_out[f"cov_{COORDS[first]}{COORDS[second]}_over_speed2"] = covariance[first, second]
    moments_out["out_energy_ev"] = energy_ev.mean()
    moments_out["se_out_energy_ev"] = energy_ev.std(ddof=1) / math.sqrt(len(energy_ev))
    moments_out["wall_energy_gain_ev"] = kinetic_energy(beam[None, :])[0] - energy_ev.mean()
    moments_out["out_polar_angle_deg"] = angle_deg.mean()
    return moments_out


def check_coefficients(beam, velocities, alpha_t, alpha_n):
    if not len(velocities):
        if (alpha_t, alpha_n) != (1, 1):
            raise ValueError("A zero-return cell is missing its published placeholder coefficients")
        return {}
    vx, _, vz = velocities.T
    k_tw = KB_J_K * WALL_K
    half_mass = 0.5 * AR_MASS_KG
    denominator = half_mass * beam[2]**2 - k_tw
    raw_t = 1 - vx.mean() / beam[0]
    raw_n = half_mass * (beam[2]**2 - np.mean(vz**2)) / denominator
    # Bound the input rounding before adding the table rounding. Clipping
    # cannot amplify the resulting difference. This keeps the negative
    # normal coefficient visible as measured while checking the CLL input.
    tolerance_t = VELOCITY_ROUNDING_M_S / beam[0] + COEFFICIENT_ROUNDING
    tolerance_n = (half_mass / abs(denominator) * np.mean(
        (2 * abs(vz) + VELOCITY_ROUNDING_M_S) * VELOCITY_ROUNDING_M_S
    ) + COEFFICIENT_ROUNDING)
    if (abs(alpha_t - np.clip(raw_t, 0, 1)) > tolerance_t
            or abs(alpha_n - np.clip(raw_n, 0, 1)) > tolerance_n):
        raise ValueError("The event velocities do not reproduce the archived coefficients")
    return {"alpha_t_direct": raw_t, "alpha_n_direct": raw_n,
            "normal_clipped": bool(raw_n < 0 or raw_n > 1)}


def control_cases(cases):
    for index, (energy, angle, _, alpha_t, alpha_n, beam, velocities) in enumerate(cases):
        for branch, name in enumerate(CONTROLS):
            # The SPARTA module treats the table value as tangential energy
            # accommodation. The momentum control converts the calibration
            # extractor's definition literally, using sigma_t = alpha_t.
            sigma = 1 - math.sqrt(1 - alpha_t) if branch == 0 else alpha_t
            energy_key = f"{energy:g}".replace(".", "p")
            case = f"e{energy_key}-theta{angle:g}-{name}"
            yield (case, 840001 + index * 20 + branch * 5, energy, angle, name,
                   float(sigma), float(alpha_n), beam, velocities)


def write_deck(path, controls, samples):
    text = [
        "! Chen Ar–Pt. The same-table controls apply only at native beam states.",
        "! Reference-free CLL controls at the four zero-return bins are retained in the deck.",
        "#begin application: orbiter", "  schema = 1", "  #begin upstream",
        "    temperature_k = 300", "    #begin species: AR",
        "      number_density_m-3 = 1.5e21", "    #end species", "  #end upstream",
        "  #begin time_step", "    characteristic_speed_m_s = 11000", "  #end time_step",
        "  #begin run", "    iterations = 100", f"    wall_samples = {samples}", "  #end run",
        "  #begin physics: gas_surface_interaction", f"    wall_temperature_k = {WALL_K}",
        "  #end physics",
    ]
    for case, seed, _, angle, _, sigma, alpha_n, beam, _ in controls:
        text += [
            f"  #begin case: {case}", "    #begin upstream",
            f"      velocity_m_s = {-np.linalg.norm(beam):.17g}, 0, 0", "    #end upstream",
            "    #begin run", f"      wall_angle_deg = {angle}", f"      wall_seed = {seed}",
            "    #end run", "    #begin physics: gas_surface_interaction", "      model = cll",
            "      #begin species: AR", f"        normal_energy_accommodation = {alpha_n!r}",
            f"        tangential_momentum_accommodation = {sigma!r}", "      #end species",
            "    #end physics", "  #end case",
        ]
    path.write_text("\n".join(text + ["#end application", ""]))


def cll_analytical(beam, sigma, alpha_n, thermal_variance):
    """Independent moments from the Rice and Gaussian representations of CLL."""
    alpha_t_energy = sigma * (2 - sigma)
    mean = (1 - sigma) * beam
    sd = np.full(3, math.sqrt(alpha_t_energy * thermal_variance))
    normal_sigma = math.sqrt(alpha_n * thermal_variance)
    normal_shift = -beam[2] * math.sqrt(1 - alpha_n)
    second_normal = normal_shift**2 + 2 * normal_sigma**2
    # Bessel functions scaled by exp(-w) give the finite Rice mean even
    # when the noncentral specular contribution is much larger than kT.
    if normal_sigma:
        w = (normal_shift / (2 * normal_sigma))**2
        mean[2] = normal_sigma * math.sqrt(math.pi / 2) * (
            (1 + 2 * w) * ive(0, w) + 2 * w * ive(1, w))
    else:
        mean[2] = normal_shift
    sd[2] = math.sqrt(max(0, second_normal - mean[2]**2))
    return mean, sd, 0.5 * AR_MASS_KG / EV_J * (np.sum(mean[:2]**2 + sd[:2]**2) + second_normal)


def verify_control(directory, beam, seed, angle, samples, sigma, alpha_n):
    summary = json.loads((directory / "wall-summary.json").read_text())
    # The AMPS plate writes (outward normal, incident tangent, binormal)
    # in a right-handed frame. Cyclic rotation recovers Chen x, y, z.
    order = [1, 2, 0]
    if ((summary["seed"], summary["angle_deg"], summary["samples"], summary["absorbed"],
         summary["wall_temperature_k"], summary["mpi_ranks"]) !=
            (seed, angle, samples, 0, WALL_K, 1)
            or not math.isclose(summary["mass_kg"], AR_MASS_KG, rel_tol=1e-14)
            or not np.allclose(np.asarray(summary["incoming_m_s"])[order], beam,
                               atol=1e-10, rtol=0)):
        raise ValueError(f"Beam inputs or counts differ from the intended run in {directory}")
    v = np.fromfile(directory / "wall-events.f64", dtype="<f8").reshape(-1, 3)[:, order]
    if len(v) != samples or not np.isfinite(v).all() or (v[:, 2] <= 0).any():
        raise ValueError(f"Invalid reflected AMPS trajectories in {directory}")
    energy = kinetic_energy(v)
    mean, sd, energy_mean = cll_analytical(
        beam, sigma, alpha_n, summary["boltzmann_j_k"] * WALL_K / summary["mass_kg"])
    residual_m_s = v.mean(axis=0) - mean
    # A component may be deterministic when its accommodation is zero.
    # Separate accumulation tolerance from its zero statistical variance.
    deterministic = sd == 0
    if np.any(np.abs(residual_m_s[deterministic]) > 2e-9):
        raise ValueError(f"Deterministic CLL velocity did not match in {directory}")
    z = np.abs(residual_m_s[~deterministic]) / (sd[~deterministic] / math.sqrt(samples))
    z_energy = abs(energy.mean() - energy_mean) / (energy.std(ddof=1) / math.sqrt(samples))
    if max(z_energy, *z) > 6:
        raise ValueError(f"CLL mean or energy differs by more than six standard errors in {directory}")
    # Recover the force reported by the production wall from single-hit momentum.
    incident_flux = summary["impact_flux_m-2_s-1"]
    stress = np.asarray(summary["wall_stress_pa"])[order]
    impulse_stress = AR_MASS_KG * incident_flux * (beam - v.mean(axis=0))
    # Summing a nonzero beam component times incident flux can amplify
    # cancellation in the nearly zero-transverse-stress components.
    rounding_pa = 1e-10 * AR_MASS_KG * incident_flux * np.linalg.norm(beam)
    if not np.allclose(stress, impulse_stress, atol=rounding_pa, rtol=0):
        raise ValueError(f"Production momentum accumulation failed closure in {directory}")
    [record] = [json.loads(line) for line in
                (directory / "PT/plots/force-components.jsonl").read_text().splitlines()]
    [ar] = record["species"]
    if (record["schema"], ar["name"], record["total"]) != (
            "amps-orbiter-force-components/1", "AR", {k: v for k, v in ar.items() if k != "name"}):
        raise ValueError(f"Unexpected production component record in {directory}")
    wall_power = EV_J * incident_flux * summary["aperture_m2"] * (
        kinetic_energy(beam[None, :])[0] - energy.mean())
    wall_error = abs(ar["wall_translational_power_W"] - wall_power)
    tolerance_watts = 1e-10 * incident_flux * summary["aperture_m2"] * (
        kinetic_energy(beam[None, :])[0] * EV_J)
    if wall_error > tolerance_watts or ar["gas_translational_power_W"] != -ar["wall_translational_power_W"]:
        raise ValueError(f"Production translational energy did not close in {directory}")
    return v, max(z_energy, *z), np.max(np.abs(stress - impulse_stress)), wall_error


def joint_bins(v, beam):
    """Joint probability on fixed polar-angle and kinetic-energy-ratio bins."""
    polar = np.degrees(np.arctan2(np.hypot(*v[:, :2].T), v[:, 2]))
    ratio = kinetic_energy(v) / kinetic_energy(beam[None, :])[0]
    counts, _, _ = np.histogram2d(polar, ratio, bins=(ANGLE_BINS, ENERGY_RATIO_BINS))
    if counts.sum() != len(v):
        raise ValueError("The joint histogram discarded trajectories")
    return counts / len(v)


def csv_output(path, rows):
    names = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as destination:
        writer = csv.DictWriter(destination, names)
        writer.writeheader()
        writer.writerows(rows)


def extract_filinov(source, output):
    """Extract Tables 2 from the two pinned PDFs without guessing censored lifetimes."""
    tables = []
    for name, expected, page, x, width, caption in FILINOV_FILES:
        path = source / name
        if digest(path) != expected:
            raise ValueError(f"Unexpected Filinov PDF hash for {path}")
        # The tables occupy opposite columns on the two pinned PDF pages.
        # Keep the extracted text so the transcription is directly auditable.
        text = subprocess.check_output(
            ["pdftotext", "-f", str(page), "-l", str(page), "-x", str(x),
             "-y", "0", "-W", str(width), "-H", "792", "-layout", str(path), "-"],
            text=True)
        if caption not in text:
            raise ValueError(f"Could not locate {caption} in {path}")
        tables.append(text[text.index(caption):])
    (output / "filinov-residence-table-source.txt").write_text(tables[0].split("7. Conclusion")[0])
    (output / "filinov-sticking-table-source.txt").write_text(
        tables[1].split("The temperature dependence")[0])
    residence = []
    pattern = re.compile(
        r"^\s*(?:(80|190|300) K\s+)?(?:(0|30|45|60)◦\s+)?"
        r"(\d+\.\d+)\s+(>?)(\d+)(?:\((\d+)\))?\s+(0\.\d+)\s*$", re.MULTILINE)
    for temperature, theta, energy, censor, value, spread, ratio in pattern.findall(tables[0]):
        if temperature:
            active_temperature = int(temperature)
        if theta:
            active_angle = int(theta)
        residence.append(dict(wall_temperature_k=active_temperature, angle_deg=active_angle,
                              incident_energy_mev=float(energy), time_ps=int(value),
                              relation=">" if censor else "point estimate",
                              printed_uncertainty_ps=int(spread) if spread else "",
                              approximate_to_full_time_ratio=float(ratio)))
    sticking = []
    pattern = re.compile(r"^\s*(?:(80|190|300) K\s+)?(NT|NQ|Rst)"
                         r"((?:\s+0\.\d+){4})\s*$", re.MULTILINE)
    rows = pattern.findall(tables[1])
    # The temperature in the printed table is vertically centered in
    # each three-row group. Assign it to all three source components.
    for group in (rows[i:i+3] for i in range(0, len(rows), 3)):
        if [row[1] for row in group] != ["NT", "NQ", "Rst"] or not group[1][0]:
            raise ValueError("Unexpected population grouping in the Filinov table")
        for _, definition, values in group:
            for angle, ratio, value in zip((0, 30, 45, 60), (.5, .62, .84, 1.41), values.split()):
                sticking.append(dict(wall_temperature_k=int(group[1][0]), angle_deg=angle,
                                     incident_energy_over_kt_300=ratio, probability=float(value),
                                     quantity=definition))
    if len(residence) != 17 or len(sticking) != 36:
        raise ValueError("Unexpected number of published Filinov rows")
    values = {(row["wall_temperature_k"], row["angle_deg"], row["quantity"]):
              row["probability"] for row in sticking}
    for temp, angle in itertools.product((80, 190, 300), (0, 30, 45, 60)):
        nt, nq, rst = (values[temp, angle, key] for key in ("NT", "NQ", "Rst"))
        if abs(nt + nq - rst) > .0015:
            raise ValueError("The published initial trapped-plus-quasi-trapped sum is inconsistent")
    csv_output(output / "filinov-residence.csv", residence)
    csv_output(output / "filinov-initial-sticking.csv", sticking)
    return {name: expected for name, expected, *_ in FILINOV_FILES}


def plot(output, md_rows, compare_rows):
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 7), constrained_layout=True)
    for ax, metric, label in zip(
            axes.flat, ("nonreturn_fraction", "wall_impulse_x_kg_m_s",
                        "wall_impulse_z_kg_m_s", "joint_angle_energy_tv"),
            ("MD nonreturn fraction", "MD wall tangential impulse [10⁻²² kg m/s]",
             "MD wall normal impulse [10⁻²² kg m/s]", "CLL vs MD joint distribution distance")):
        if metric == "joint_angle_energy_tv" and not compare_rows:
            ax.set_axis_off()
            continue
        ladder = compare_rows if metric == "joint_angle_energy_tv" else md_rows
        if metric == "joint_angle_energy_tv":
            # Plot the difference of distribution distances. A positive
            # value means the momentum-convention CLL control is closer.
            lookup = {(x["energy_ev"], x["angle_deg"], x["control"]): x.get(metric, np.nan)
                      for x in ladder}
            grid = [[lookup[e, a, CONTROLS[0]] - lookup[e, a, CONTROLS[1]]
                     for a in ANGLES_DEG] for e in ENERGIES_EV]
            label += "\nSPARTA convention minus momentum convention"
        else:
            by_case = {(x["energy_ev"], x["angle_deg"]): x.get(metric, np.nan) for x in ladder}
            scale = 1e22 if "impulse" in metric else 1
            grid = [[by_case[e, a] * scale for a in ANGLES_DEG] for e in ENERGIES_EV]
        ax.set_facecolor("0.90")
        limit = {"vmin": -1, "vmax": 1, "cmap": "coolwarm"} if metric == "joint_angle_energy_tv" else {}
        image = ax.imshow(grid, origin="lower", aspect="auto", **limit)
        for (i, j), val in np.ndenumerate(grid):
            if math.isnan(val):
                ax.text(j, i, "—", ha="center", va="center")
        ax.set_xticks(range(len(ANGLES_DEG)))
        ax.set_xticklabels(ANGLES_DEG)
        ax.set_yticks(range(len(ENERGIES_EV)))
        ax.set_yticklabels(ENERGIES_EV)
        ax.set(xlabel="Incidence from outward normal [°]", ylabel="Incident energy [eV]", title=label)
        fig.colorbar(image, ax=ax)
    fig.savefig(output / "chen-arpt.pdf")
    fig.savefig(output / "chen-arpt.png", dpi=180)
    plt.close(fig)


def comparison_plots(output, rows, anchor):
    plt.ioff()
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.5), constrained_layout=True)
    labels = ("wall_impulse_x_over_incident_momentum", "wall_impulse_z_over_incident_momentum",
              "wall_energy_gain_over_incident_energy")
    titles = ("Tangential wall impulse", "Normal wall impulse", "Wall energy gain")
    for column, (quantity, label) in enumerate(zip(labels, titles)):
        lookup = {(x["control"], x["energy_ev"], x["angle_deg"]):
                  x.get(f"model_minus_md_{quantity}", np.nan) for x in rows}
        grids = np.array([[[lookup[control, e, a] for a in ANGLES_DEG] for e in ENERGIES_EV]
                          for control in CONTROLS])
        # One symmetric color normalization per observable supports direct
        # comparison of the two coefficient conventions.
        magnitude = max(np.nanmax(np.abs(grids)), 1e-5)
        for ax, control, grid in zip(axes[:, column], CONTROLS, grids):
            image = ax.imshow(grid, origin="lower", aspect="auto", cmap="coolwarm",
                              vmin=-magnitude, vmax=magnitude)
            ax.set_facecolor("0.90")
            ax.set_xticks(range(len(ANGLES_DEG)))
            ax.set_xticklabels(ANGLES_DEG)
            ax.set_yticks(range(len(ENERGIES_EV)))
            ax.set_yticklabels(ENERGIES_EV)
            ax.set(title=f"{label}\n{control}", xlabel="Incidence angle [°]", ylabel="Energy [eV]")
        fig.colorbar(image, ax=axes[:, column])
    fig.suptitle("AMPS CLL minus Chen MD, conditional on return\n"
                 "Differences scaled by incident momentum or energy")
    fig.savefig(output / "chen-arpt-cll-residuals.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(11, 4), constrained_layout=True)
    vmax = max(a.max() for a in anchor.values())
    for ax, (name, distribution) in zip(axes, anchor.items()):
        image = ax.imshow(distribution.T, origin="lower", aspect="auto", vmax=vmax, vmin=0)
        ax.set_xticks(range(len(ANGLE_BINS) - 1))
        ax.set_xticklabels([f"{x:g}–{y:g}" for x, y in zip(ANGLE_BINS, ANGLE_BINS[1:])],
                           rotation=45, ha="right")
        ax.set_yticks(range(len(ENERGY_RATIO_BINS) - 1))
        ax.set_yticklabels([f"{x:g}–{y:g}" for x, y in
                            zip(ENERGY_RATIO_BINS, ENERGY_RATIO_BINS[1:])])
        ax.set(title=name, xlabel="Exit polar angle [°]", ylabel="Exit / incident kinetic energy")
    fig.colorbar(image, ax=axes, label="Probability per bin")
    fig.suptitle("Ar–Pt at 5 eV and 60° incidence")
    fig.savefig(output / "chen-arpt-joint-anchor.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--filinov-source", type=Path, help="directory of pinned Filinov PDFs")
    parser.add_argument("--amps", type=Path, help="single-rank Ar plate-scattering AMPS executable")
    parser.add_argument("--replay", type=Path, help="reuse and verify a completed run directory")
    parser.add_argument("--samples", type=int, default=25000, help="AMPS trials per nonempty bin and control")
    args = parser.parse_args()
    if args.samples < 100:
        parser.error("--samples must be at least 100")
    if args.replay and not args.amps:
        parser.error("--replay requires the original --amps executable for provenance")
    script_hash = digest(Path(__file__))
    cases = load_reference(args.source)
    args.output.mkdir(parents=True, exist_ok=False)
    md_rows = []
    for energy, angle, trapped, alpha_t, alpha_n, beam, v in cases:
        md_rows.append(dict(energy_ev=energy, angle_deg=angle, incidents=N_INCIDENT,
                            returned=len(v), unreturned=N_INCIDENT - len(v),
                            nonreturn_fraction=trapped, alpha_t_input=alpha_t,
                            alpha_n_input=alpha_n, **check_coefficients(beam, v, alpha_t, alpha_n),
                            **moments(beam, v)))
    csv_output(args.output / "md-reference.csv", md_rows)
    controls = list(control_cases(cases))
    deck = args.output / "chen-arpt.in"
    write_deck(deck, controls, args.samples)
    executable_hash = digest(args.amps) if args.amps else None
    previous_hash = None
    if args.replay:
        previous_receipt = args.replay / "run-inputs.json"
        if not previous_receipt.is_file():
            previous_receipt = args.replay / "provenance.json"
        if previous_receipt.is_file():
            previous_hash = json.loads(previous_receipt.read_text())["amps_sha256"]
        if ((previous_hash and previous_hash != executable_hash)
                or (args.replay / deck.name).read_bytes() != deck.read_bytes()):
            raise ValueError("The replay and generated executable or benchmark deck differ")
    inputs = dict(amps_sha256=executable_hash, analyzer_sha256=script_hash, deck_sha256=digest(deck))
    (args.output / "run-inputs.json").write_text(json.dumps(inputs, indent=2) + "\n")
    original_binaries = set()
    model_rows = []
    anchor = {}
    lookup = {(row["energy_ev"], row["angle_deg"]): row for row in md_rows}
    if args.amps:
        for case, seed, energy, angle, name, sigma, alpha_n, beam, md_v in controls:
            row = dict(case=case, energy_ev=energy, angle_deg=angle, control=name, md_returned=len(md_v),
                       sigma_t=sigma, alpha_n=alpha_n, model_samples=0)
            if len(md_v):
                directory = (args.replay or args.output) / "runs" / case
                command = ["mpiexec", "-n", "1", str(args.amps.resolve()), "-i",
                           str(((args.replay or args.output) / deck.name).resolve()), "-case", case]
                if args.replay:
                    original = json.loads((directory / "command.json").read_text())
                    # Raw runs and their deck may be moved into durable campaign
                    # storage. Match the command semantics and compiled hash,
                    # while allowing relocation of the two absolute paths.
                    if (len(original) != 8 or original[:3] != command[:3]
                            or original[4] != "-i" or Path(original[5]).name != deck.name
                            or original[6:] != command[6:]
                            or f"PASS plate scattering: {args.samples} impacts, 0 absorbed"
                            not in (directory / "run.log").read_text()):
                        raise ValueError(f"The original command or exit report differs in {directory}")
                    # A reporting failure can leave a complete collection of raw
                    # runs without a final report. Verify the original executable
                    # in that case before accepting its recorded results.
                    if previous_hash is None and original[3] not in original_binaries:
                        if digest(Path(original[3])) != executable_hash:
                            raise ValueError(f"Recorded executable differs in {directory}")
                        original_binaries.add(original[3])
                else:
                    directory.mkdir(parents=True)
                    (directory / "command.json").write_text(json.dumps(command) + "\n")
                    with (directory / "run.log").open("w") as log:
                        subprocess.run(command, cwd=directory, stdout=log,
                                       stderr=subprocess.STDOUT, check=True)
                    (directory / "PT/plots/OrbiterProjectionArea.dat").unlink(missing_ok=True)
                v, z, stress_error, wall_error = verify_control(
                    directory, beam, seed, angle, args.samples, sigma, alpha_n)
                md_bins, model_bins = (joint_bins(x, beam) for x in (md_v, v))
                row.update(model_samples=len(v), max_analytical_z=z, stress_error_pa=stress_error,
                           energy_closure_watts=wall_error,
                           wall_event_sha256=digest(directory / "wall-events.f64"),
                           joint_angle_energy_tv=0.5 * np.abs(md_bins - model_bins).sum(),
                           comparison_status="same-table numerical comparison", **moments(beam, v))
                for axis in ("x", "z"):
                    key = f"wall_impulse_{axis}_kg_m_s"
                    row[f"model_minus_md_wall_impulse_{axis}_over_incident_momentum"] = (
                        (row[key] - lookup[energy, angle][key]) / (AR_MASS_KG * np.linalg.norm(beam)))
                row["model_minus_md_wall_energy_gain_over_incident_energy"] = (
                    (row["wall_energy_gain_ev"] - lookup[energy, angle]["wall_energy_gain_ev"]) / energy)
                if (energy, angle) == (5, 60):
                    anchor["Chen MD"] = md_bins
                    anchor[name] = model_bins
            else:
                row["comparison_status"] = "zero MD returns; CLL comparison undefined"
            model_rows.append(row)
            print(case, row["comparison_status"], flush=True)
    if model_rows:
        csv_output(args.output / "cll-comparison.csv", model_rows)
        comparison_plots(args.output, model_rows, anchor)
    plot(args.output, md_rows, model_rows)
    filinov = extract_filinov(args.filinov_source, args.output) if args.filinov_source else {}
    provenance = dict(source_doi="10.1016/j.taml.2026.100738", source_code=NATIVE_URL,
                      source_files=SOURCE_HASHES, deck_sha256=digest(deck),
                      analyzer_sha256=script_hash, native_cases=len(cases),
                      md_incidents=N_INCIDENT * len(cases), md_returned=sum(x["returned"] for x in md_rows),
                      md_zero_return_cases=sum(not x["returned"] for x in md_rows),
                      amps_cases=sum(bool(x["model_samples"]) for x in model_rows),
                      amps_sha256=executable_hash,
                      filinov_reference_files=filinov, replay_path=str(args.replay) if args.replay else None)
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(provenance, indent=2))


if __name__ == "__main__":
    main()
