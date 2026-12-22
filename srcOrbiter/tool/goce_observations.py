#!/usr/bin/env python3
"""Audit GOCE flight metadata and replay the already inspected development arc."""

import argparse
import csv
from datetime import datetime, timedelta, timezone
import json
import hashlib
from pathlib import Path
import subprocess
import sys

import numpy as np

from goce_observation_corrections import reduce_native

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/spacecraft_drag/flight"))
from goce_observation_metadata import adjacent, collect, day_summary, ns

DATA = Path("/data/vtenishe/goce/raw/esa-flight-20131028-30")
BUNDLE = DATA / "goce-2013-10-28-to-30.tar"
D2 = REPO / "test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison"
TWO_ORBIT_GRID = REPO / "test_output/srcOrbiter/goce-two-orbits-50-20261216/epochs.csv"

START = datetime(2013, 10, 28, tzinfo=timezone.utc)
CANDIDATE_START = START + timedelta(days=2)
DEVELOPMENT = REPO / "test_output/srcOrbiter/goce-100-epochs-20261215"
DOCS = DATA.parent / "documentation"
CATALOGUE = DOCS / "goce-flight-archive-list.csv"
EOP = Path("/data/vtenishe/groops/raw/data/earthRotation/EOP_20C04_IAU2000.txt")
WIND_CONTEXT = (REPO / "test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY"
                / "comparison-final/time-average.csv")
CANDIDATE_BLOCKERS = (
    "Dated, acquisition-mode CCD calibration by pair/axis, with bias, scale and alignment",
    "Native detector flag polarity and validated mapping to acquisition-mode axis clipping",
    "Dated operating-mode and propulsion telemetry",
    "Residual rotation and acceleration transfer to the center of mass",
    "Signed solar, albedo, terrestrial IR, thermal recoil and applicable propulsion terms",
    "Joint observation and atmospheric covariance, including shared and temporal terms",
    "Review and approval of the frozen scoring protocol and model/driver provenance",
)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def do_metadata(output, execution):
    from goce_interval import read_checksums
    from goce_snapshot import gps_seconds

    inventory, headers, hashes = {}, {}, {}
    hashes[str(CATALOGUE)] = sha256(CATALOGUE)
    checksums = read_checksums()
    with CATALOGUE.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["role"] != "core":
                continue
            path = DATA / row["filename"]
            digest = sha256(path)
            if digest != checksums[path.name]:
                raise ValueError(f"SHA-256 mismatch for {path}")
            hashes[str(path)] = digest
            collect(path, row["product_type"], inventory, headers)
    days = {}
    for date in (START, START + timedelta(days=1), CANDIDATE_START):
        day = day_summary(inventory, ns(gps_seconds(date)), ns(gps_seconds(date + timedelta(days=1))))
        day["role"] = "candidate only" if date == CANDIDATE_START else "development"
        days[date.date().isoformat()] = day
    for reference in (
        BUNDLE, DOCS / "goce--egg--monthly--20131001.pdf",
        DOCS / "GOCE-thermospheric-dataset-user-manual.pdf",
        DOCS / "GOCE-Mass-Properties.goc", DOCS / "GOCE-TLM-packets-description.xlsx",
        DOCS / "1-s2.0-S0273117716303726-main.pdf", DOCS / "dissertation_Visser_digi_v1101.pdf",
        DOCS / "goce-interval-acquisition-20261215.md",
    ):
        hashes[str(reference)] = sha256(reference)
    write_json(output / "metadata.json", {
        "metadata_audit": "PASS", "candidate_eligibility": "SKIPPED",
        "candidate_eligible_epochs": 0, "observation_or_model_values_read": False,
        "gps_minus_utc_s": 16, "blocking_dependencies": CANDIDATE_BLOCKERS,
        "days": days, "granules": headers,
    })
    write_json(output / "manifest.json", {**execution, "inputs_sha256": hashes})


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def bracket_with_weights(table, time, nominal, label):
    times = sorted(table)
    epochs = adjacent(times, time, nominal + 0.001)
    if not epochs:
        raise ValueError(f"Missing adjacent {label} epochs for offset {time}")
    if len(epochs) == 1:
        return ((epochs[0], 1.0),)
    lo, hi = epochs
    alpha = (time - lo) / (hi - lo)
    return ((lo, 1 - alpha), (hi, alpha))


def read_raw(utc, gps, egg, pso):
    """Compare archived projection with interpolation of native projections."""
    from goce_snapshot import (eop_matrix, goce_quaternion, inertial_components, interpolate,
                               orbit_series, proper, values)

    states, rotations = orbit_series(pso)
    matrices = {t: proper(np.array([values(record, f"R_GRF_IRF/Row{j}")
                                    for j in (1, 2, 3)])) for t, record in egg["attitude"].items()}
    if matrices.keys() != egg["quaternion"].keys():
        raise ValueError("GIM and IAQ time grids differ")
    dq = max(np.linalg.norm(matrix - goce_quaternion(
        values(egg["quaternion"][t], "Corr_Quat/Q_Grad", count=4))) for t, matrix in matrices.items())
    if dq > 1e-7:
        raise ValueError("GIM/IAQ orientation disagreement")

    def along_at(t):
        bracket_with_weights(states, t, 10, "SST_PRD_2")
        for delta in (-1, 0, 1):
            bracket_with_weights(rotations, t + delta, 1, "SST_PRM_2")
        _, _, _, velocity = inertial_components(states, rotations, t)
        attitude = proper(sum(matrices[at] * weight
                              for at, weight in bracket_with_weights(matrices, t, 1, "EGG_GIM_1i")))
        along = attitude @ velocity / np.linalg.norm(velocity)
        if along[0] < 0.99:
            raise ValueError("GRF +X is inconsistent with flight direction")
        return along

    reference_delta = np.linalg.norm(eop_matrix(EOP, utc) - proper(interpolate(rotations, 0.0)))
    if reference_delta > 2e-6:
        raise ValueError("Native Earth rotation disagrees with IERS/ERFA")

    # Use the archived projection convention as a reproducibility check. The
    # proposed corrected product applies each correction at the native epoch.
    raw = np.zeros((3, 3))
    native_projected = np.zeros(2)
    contributors = []
    for epoch, weight in bracket_with_weights(egg["acceleration"], 0.0, 1, "EGG_CCD_1i"):
        block = egg["acceleration"][epoch]
        native_gps = block.findtext("Tt_GPS")
        ccd = np.array([values(block, f"Acc_Ccm/{axis}", "m/s^2") for axis in "XYZ"])
        along = along_at(epoch)
        signed = reduce_native(native_gps, ccd, along)["raw_signed_along_m_s2"]
        raw += weight * ccd
        native_projected += weight * signed
        contributors.append({"gps_s": native_gps, "weight": weight,
                             "along_grf": along.tolist(), "ccd_axis_pair_grf_m_s2": ccd.tolist()})
    aligned = reduce_native(gps, raw, along_at(0.0))["raw_signed_along_m_s2"]
    return aligned, native_projected, contributors, dq, reference_delta


def trapezoid_weights(times, nominal, valid):
    """Do not integrate across an unavailable point or missing time step."""
    intervals = np.diff(times)
    if np.any(intervals <= 0):
        raise ValueError("Unordered or duplicate comparison epoch")
    supported = (intervals <= nominal) & valid[:-1] & valid[1:]
    half_widths = np.where(supported, intervals / 2, 0)
    return np.pad(half_widths, (0, 1)) + np.pad(half_widths, (1, 0))


def statistics(rows, pair, scope):
    epochs = [datetime.fromisoformat(row["utc"]) for row in rows]
    seconds = np.array([(epoch - epochs[0]).total_seconds() for epoch in epochs])
    measured = np.array([-row[f"ccd_{pair}_signed_um_s2"] for row in rows])
    model = np.array([row["model_deceleration_um_s2"] for row in rows])
    sigma = np.array([row["model_conditional_mc_sigma_um_s2"] for row in rows])
    residual = model - measured
    weights = trapezoid_weights(seconds, 1728, np.ones(len(rows), dtype=bool))
    assessed = np.sum(weights)
    # The archived 100-case nominal seeds advance by one while MPI ranks
    # use consecutive seeds. The cross-epoch Monte Carlo covariance is
    # unavailable. A weighted sum of the marginal standard deviations
    # bounds the conditional sigma for any valid cross-epoch covariance.
    conditional_sigma_upper = weights @ sigma / assessed
    measured_peak = np.argmax(measured)
    predicted_peak = np.argmax(model)
    return {"scope": scope, "x_pair": pair, "epoch_count": len(rows),
            "mean_mae_rmse_weighting": "arithmetic over existing fixed grid",
            "integration_weighting": "trapezoids over adjacent UTC intervals",
            "status": "DIAGNOSTIC_ONLY",
            "mean_measured_deceleration_um_s2": np.mean(measured),
            "mean_modeled_deceleration_um_s2": np.mean(model),
            "mean_model_minus_measured_deceleration_um_s2": np.mean(residual),
            "mae_um_s2": np.mean(abs(residual)), "rmse_um_s2": np.sqrt(np.mean(residual**2)),
            "pearson_correlation": np.corrcoef(model, measured)[0, 1],
            "measured_peak_um_s2": measured[measured_peak], "measured_peak_utc": rows[measured_peak]["utc"],
            "modeled_peak_um_s2": model[predicted_peak], "modeled_peak_utc": rows[predicted_peak]["utc"],
            "peak_timing_model_minus_measured_s":
                (epochs[predicted_peak] - epochs[measured_peak]).total_seconds(),
            "signed_delta_v_model_minus_measured_m_s": float(-weights @ residual * 1e-6),
            "integrated_coverage_s": float(assessed),
            "model_time_average_conditional_mc_sigma_upper_bound_um_s2": float(conditional_sigma_upper)}


def do_development(output, execution):
    from goce_interval import read_epoch_products
    from goce_snapshot import MASS_KG

    comparison = DEVELOPMENT / "comparison.csv"
    archived = read_csv(comparison)
    times = [datetime.fromisoformat(row["utc"]) for row in archived]
    if (len(times) != 100 or sorted(set(times)) != times
            or any(not START <= utc < CANDIDATE_START for utc in times)):
        raise ValueError("Requested records are outside the fixed 28–29 October archive grid")
    gps, selected = read_epoch_products(times, catalogue=CATALOGUE)
    reduced, contributors = [], []
    hashes = {str(source): sha256(source) for source in (comparison, WIND_CONTEXT, EOP, CATALOGUE)}
    for row, utc in zip(archived, times):
        blocks = selected[utc]
        hashes.update(blocks["sources"])
        signed, native, native_fields, dq, earth_delta = read_raw(
            utc, gps[utc], blocks["egg"], blocks["pso"])
        reference = np.array([-float(row[f"egg_{pair}_um_s2"]) for pair in ("14", "36")])
        if not np.allclose(signed * 1e6, reference, rtol=0, atol=1e-8):
            raise ValueError(f"Independent archive replay mismatch at {utc}")
        model = float(row["amps_dria_um_s2"])
        reduced_row = {
            "utc": row["utc"], "gps_s": str(gps[utc]), "status": "DIAGNOSTIC_ONLY",
            "model_deceleration_um_s2": model,
            "model_conditional_mc_sigma_um_s2": float(row["amps_monte_carlo_sigma_um_s2"]),
            "nrlmsis21_density_kg_m3": float(row["density_kg_m3"]),
            # Collisionless fixed-composition/model-state flux is linear in
            # bulk density. These derivatives are not uncertainty estimates.
            "model_dd_dlog_density_um_s2": model,
            "model_dd_dmass_um_s2_per_kg": -model / MASS_KG,
            "gim_iaq_frobenius": dq, "native_earth_iers_frobenius": earth_delta,
        }
        for index, pair in enumerate(("14", "36")):
            raw = float(signed[index] * 1e6)
            reduced_row.update({
                f"ccd_{pair}_signed_um_s2": raw,
                f"ccd_{pair}_native_projected_then_aligned_um_s2": float(native[index] * 1e6),
                f"ccd_{pair}_archive_replay_delta_um_s2": raw - reference[index],
                f"ccd_{pair}_drag_signed_um_s2": None,
                f"model_minus_ccd_{pair}_deceleration_um_s2": model + raw,
                f"raw_model_minus_ccd_{pair}_percent": 100 * (model + raw) / -raw if raw < 0 else None,
            })
        reduced.append(reduced_row)
        contributors.append({"utc": row["utc"], "contributors": native_fields,
                             "sources_sha256": blocks["sources"]})
    attach_development_flags(contributors, selected, hashes)
    for row, native in zip(reduced, contributors):
        row["native_vc2_supported_contributors"] = sum(
            item["vc2_timing_and_status_word_check"] for item in native["contributors"])
        row["native_ccd_contributors"] = len(native["contributors"])
    write_csv(output / "development-epochs.csv", reduced)
    write_json(output / "native-contributors.json", contributors)
    groups = [("full development grid", reduced)]
    groups += [(date, [row for row in reduced if row["utc"].startswith(date)])
               for date in ("2013-10-28", "2013-10-29")]
    write_csv(output / "development-summary.csv", [
        statistics(rows, pair, scope) for scope, rows in groups for pair in ("14", "36")])
    wind = [row for row in read_csv(WIND_CONTEXT) if row["quantity"] == "deceleration_um_s2"]
    if len(wind) != 3 or any(not START <= datetime.fromisoformat(row["start_utc"])
                             < datetime.fromisoformat(row["end_utc"]) < CANDIDATE_START for row in wind):
        raise ValueError("Wind-only contrast must come from the archived development arc")
    write_csv(output / "development-wind-context.csv", wind)
    write_json(output / "manifest.json", {**execution, "inputs_sha256": hashes,
              "archive_replay": "PASS", "legacy_status": "DIAGNOSTIC_ONLY",
              "legacy_limitations": ["legacy boundary injection", "legacy random streams"],
              "corrected_drag": "SKIPPED",
              "full_uncertainty": "SKIPPED", "candidate_touched": False,
              "model_sigma_scope": "Archived marginal conditional Monte Carlo and arc upper bound only"})


def attach_development_flags(epochs, product_rows, hashes):
    """Attach EGG flags and adjacent VC2 timing/status to each native contributor."""
    from goce_interval import read_checksums

    inventory, headers = {}, {}
    checksums = read_checksums()
    egg_files = {Path(source) for item in product_rows.values() for source in item["sources"]
                 if "_EGG_NOM_" in source}
    target_times = [datetime.fromisoformat(epoch["utc"]) for epoch in epochs]
    margin = timedelta(seconds=2)
    attitude_files = set()
    for row in read_csv(CATALOGUE):
        if row["product_type"] != "STR_VC2_1B" or row["role"] != "core":
            continue
        begin = datetime.fromisoformat(row["validity_start_utc"].replace("Z", "+00:00"))
        end = datetime.fromisoformat(row["validity_stop_utc"].replace("Z", "+00:00"))
        if any(begin - margin <= target <= end + margin for target in target_times):
            attitude_files.add(DATA / row["filename"])
    for files, kind in ((egg_files, "EGG_NOM_1B"), (attitude_files, "STR_VC2_1B")):
        for path in sorted(files):
            digest = sha256(path)
            if digest != checksums[path.name]:
                raise ValueError(f"SHA-256 mismatch for {path}")
            hashes[str(path)] = digest
            collect(path, kind, inventory, headers)
    attitude_times = sorted(inventory["STR_VC2_1i"])
    for epoch in epochs:
        for item in epoch["contributors"]:
            stamp = ns(item["gps_s"])
            item["native_egg_flags"] = {key: inventory[key][stamp] for key in
                                       ("EGG_TCT_1i", "EGG_CTR_1i", "EGG_GGT_1i")}
            support = adjacent(attitude_times, stamp, 501_000_000, snap=1_000)
            item["native_vc2_support"] = [
                {"gps_ns": t, "raw_flags": inventory["STR_VC2_1i"][t]} for t in support]
            item["vc2_timing_and_status_word_check"] = bool(support) and all(
                inventory["STR_VC2_1i"][t]["Val_Flag"] == "1" for t in support)


def do_two_orbits(output, execution):
    from goce_interval import read_epoch_products

    comparison = D2 / "wall-comparison.csv"
    archive_summary = D2 / "arc-egg-residuals.csv"
    grid = read_csv(TWO_ORBIT_GRID)
    times = [datetime.fromisoformat(row["utc"]) for row in grid]
    if (len(times) != 50 or sorted(set(times)) != times
            or any(not START <= utc < CANDIDATE_START for utc in times)):
        raise ValueError("Expected the fixed 50-epoch development grid")
    hashes = {str(source): sha256(source) for source in (comparison, TWO_ORBIT_GRID, archive_summary, EOP, CATALOGUE)}
    gps, selected = read_epoch_products(times, catalogue=CATALOGUE)
    replay, contributors, by_case = [], [], {}
    for row, utc in zip(grid, times):
        blocks = selected[utc]
        hashes.update(blocks["sources"])
        signed, native, native_fields, dq, earth_delta = read_raw(
            utc, gps[utc], blocks["egg"], blocks["pso"])
        reference = np.array([float(row[f"egg_pair_{pair}_signed_along_m_s2"]) * 1e6
                              for pair in ("1_4", "3_6")])
        if not np.allclose(signed * 1e6, reference, rtol=0, atol=1e-8):
            raise ValueError(f"Two-orbit CCD replay mismatch at {utc}")
        entry = {"utc": row["utc"], "case": row["case"], "gps_s": str(gps[utc]),
                 "gim_iaq_frobenius": dq, "native_earth_iers_frobenius": earth_delta}
        for index, pair in enumerate(("14", "36")):
            value = float(signed[index] * 1e6)
            entry.update({f"ccd_{pair}_signed_um_s2": value,
                          f"ccd_{pair}_native_projected_then_aligned_um_s2": float(native[index] * 1e6),
                          f"ccd_{pair}_archive_replay_delta_um_s2": value - reference[index]})
        by_case[row["case"]] = entry
        replay.append(entry)
        contributors.append({"utc": row["utc"], "contributors": native_fields,
                             "sources_sha256": blocks["sources"]})

    paired = {}
    for row in read_csv(comparison):
        entry = by_case[row["case"]]
        if row["utc"] != entry["utc"] or row["run_status"] != "audited":
            raise ValueError(f"Invalid UTC or audit state for {row['case']}")
        for pair in ("14", "36"):
            if abs(float(row[f"egg_{pair}_um_s2"]) + entry[f"ccd_{pair}_signed_um_s2"]) > 1e-8:
                raise ValueError(f"D2 join CCD mismatch at {row['utc']}")
        cases = paired.setdefault(row["model"], {})
        if row["case"] in cases:
            raise ValueError(f"Duplicate D2 case {row['model']}/{row['case']}")
        cases[row["case"]] = row
    if len(paired) != 6 or any(cases.keys() != by_case.keys() for cases in paired.values()):
        raise ValueError("D2 requires all six archived wall models on the same 50 epochs")

    elapsed = np.array([(date - times[0]).total_seconds() for date in times])
    # The archived per-two-orbit grid uses uniform spacing to the nearest
    # microsecond. No interval may exceed that planned spacing by >1 µs.
    weights = trapezoid_weights(elapsed, elapsed[-1] / (len(elapsed) - 1) + 1e-6,
                                np.ones(len(elapsed), dtype=bool))
    duration = sum(weights)
    original = {(row["model"], row["egg_x_pair"].replace("–", "")): row
                for row in read_csv(archive_summary)}
    metrics = []
    for model, cases in paired.items():
        predicted = np.array([float(cases[row["case"]]["deceleration_um_s2"]) for row in replay])
        for pair in ("14", "36"):
            measured = np.array([-row[f"ccd_{pair}_signed_um_s2"] for row in replay])
            residual = predicted - measured
            mean = float(weights @ residual / duration)
            mae = float(weights @ abs(residual) / duration)
            rmse = float(np.sqrt(weights @ (residual**2) / duration))
            delta_v = float(-weights @ residual * 1e-6)
            old = original[(model, pair)]
            checks = (("arc_mean_amps_minus_egg_deceleration_um_s2", mean),
                      ("arc_mae_um_s2", mae), ("arc_rmse_um_s2", rmse),
                      ("signed_integrated_along_track_acceleration_residual_m_s", delta_v))
            if any(abs(float(old[field]) - new) > 1e-8 for field, new in checks):
                raise ValueError(f"D2 metrics differ for {model}/{pair}")
            metrics.append({"model": model, "x_pair": pair, "epochs": len(times),
                            "integrated_coverage_s": duration, "mean_residual_um_s2": mean,
                            "mae_um_s2": mae, "rmse_um_s2": rmse,
                            "mean_mae_rmse_weighting": "time-weighted trapezoids",
                            "signed_delta_v_model_minus_measured_m_s": delta_v,
                            "status": "DIAGNOSTIC_ONLY"})
    attach_development_flags(contributors, selected, hashes)
    for row, native in zip(replay, contributors):
        row["native_vc2_supported_contributors"] = sum(
            item["vc2_timing_and_status_word_check"] for item in native["contributors"])
        row["native_ccd_contributors"] = len(native["contributors"])
        row["status"] = "DIAGNOSTIC_ONLY"
    write_csv(output / "two-orbit-observations.csv", replay)
    write_csv(output / "two-orbit-wall-context.csv", metrics)
    write_json(output / "native-contributors.json", contributors)
    write_json(output / "manifest.json", {**execution, "inputs_sha256": hashes,
              "archive_replay": "PASS", "legacy_status": "DIAGNOSTIC_ONLY",
              "legacy_limitations": ["legacy boundary injection", "legacy random streams"],
              "corrected_drag": "SKIPPED", "candidate_touched": False})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("metadata", "development", "two-orbits"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    flight = REPO / "studies/spacecraft_drag/flight"
    execution = {
        "command": [sys.executable, *sys.argv],
        "revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
        "python": sys.version, "numpy": np.__version__,
        "scripts_sha256": {str(path): sha256(path) for path in (
            Path(__file__), Path(__file__).with_name("goce_observation_metadata.py"),
            Path(__file__).with_name("goce_observation_corrections.py"),
            (flight / "goce_snapshot.py"), (flight / "goce_interval.py"))},
    }
    args.output.mkdir(parents=True, exist_ok=False)
    if args.mode == "metadata":
        do_metadata(args.output, execution)
    elif args.mode == "development":
        do_development(args.output, execution)
    else:
        do_two_orbits(args.output, execution)


if __name__ == "__main__":
    main()
