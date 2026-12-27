"""Join audited GOCE model forces to the fixed development CCD reduction.

This entry point is restricted to the inspected two-orbit development grid.
The candidate date is represented only by a separate metadata audit.
"""

import argparse
from datetime import datetime
import json
from pathlib import Path

import numpy as np

import goce_observations as observation


ARCHIVE = observation.REPO/"test_output/srcOrbiter/goce-two-orbits-50-20261216"
GRID_SHA = "0f6ec2d778807c6718288405e8a36befecc1a90af00f4da820323dd7cf8ea9fd"
REFERENCE_SHA = "9ea87ce8e4b7712918256dd615556e34b9e8342b1985d43bc00cc9124dbccdf5"
WALLS = ("dria", "diffuse", "maxwell", "cll", "folded-e0", "folded-e05")
PAIRS = ("14", "36")
LEGACY_SHA = "21f6d20286603482ec55b8f056a9736ade76790b480baf165605e169c129cfd8"


def verify(path, sha):
    if observation.sha256(path) != sha:
        raise ValueError(f"Source digest differs for {path}")


def projection(force, along, mass):
    """Project gas-on-body force in GRF and report positive drag deceleration."""
    force, along = np.asarray(force, float), np.asarray(along, float)
    if (force.shape != (3,) or not np.isfinite(force).all()
            or along.shape != (3,) or not np.isclose(np.linalg.norm(along), 1, rtol=0, atol=1e-12)
            or not np.isfinite(mass) or mass <= 0):
        raise ValueError("Expected a finite GRF force, unit inertial-flight direction and positive mass")
    return float(-1e6*(force @ along)/mass)


def read_observed(reduction):
    data = reduction/"two-orbit-observations.csv"
    verify(data, REFERENCE_SHA)
    manifest_path = reduction/"manifest.json"
    manifest = json.loads(manifest_path.read_text())
    if manifest["archive_replay"] != "PASS" or manifest["candidate_touched"] is not False:
        raise ValueError("Expected the fixed-grid native development reduction")
    grid_path = ARCHIVE/"epochs.csv"
    verify(grid_path, GRID_SHA)
    grid = observation.read_csv(grid_path)
    measured = observation.read_csv(data)
    if len(grid) != 50 or len(measured) != len(grid):
        raise ValueError("Incomplete development grid or observation reduction")
    times = []
    for original, row in zip(grid, measured):
        now = datetime.fromisoformat(row["utc"])
        if not (observation.START <= now < observation.CANDIDATE_START
                and row["case"] == original["case"] and row["utc"] == original["utc"]
                and row["status"] == "DIAGNOSTIC_ONLY"
                and int(row["native_ccd_contributors"]) > 0
                and row["native_vc2_supported_contributors"] == row["native_ccd_contributors"]):
            raise ValueError("An observing epoch does not match the frozen development grid and flags")
        times.append(now)
    elapsed = np.array([(t-times[0]).total_seconds() for t in times])
    max_step = elapsed[-1]/(len(elapsed)-1)+1e-6
    weights = observation.trapezoid_weights(elapsed, max_step, np.ones(len(elapsed), dtype=bool))
    return measured, weights


def read_model(path, digest, measured, legacy):
    """Reject a partial six-wall matrix and enforce exact case and UTC joins."""
    verify(path, digest)
    if legacy:
        verify(path, LEGACY_SHA)
    inputs = {str(path): digest}
    reference = {r["case"]: r["utc"] for r in measured}
    states, rows = {}, {}
    for r in observation.read_csv(path):
        case = r["case"]
        wall = r["model"] if legacy else r["wall"]
        key = (wall, case)
        if (key in rows or wall not in WALLS or case not in reference or r["utc"] != reference[case]):
            raise ValueError(f"Unregistered or duplicated model row {key}")
        if legacy:
            if r["run_status"] != "audited":
                raise ValueError(f"Legacy output lacks native audit {key}")
            value = float(r["deceleration_um_s2"])
        else:
            if r["force_frame"] != "GOCE body GRF" or int(r["total_model_hits"]) <= 0 or (
                    int(r["sample_first_move"]), int(r["sample_last_move"])) != (2575, 5574):
                raise ValueError(f"Force frame or exposure differs from the development protocol {key}")
            if case not in states:
                f = ARCHIVE/case/"conditions.json"
                states[case] = json.loads(f.read_text())
                inputs[str(f)] = observation.sha256(f)
                if states[case]["utc"] != r["utc"]:
                    raise ValueError(f"Unmatched mass or along-track direction at {case}")
            c = states[case]
            value = projection([float(r[f"force_{axis}_N"]) for axis in "xyz"],
                               c["along_grf"], c["mass_kg"])
        if not np.isfinite(value):
            raise ValueError(f"Nonfinite deceleration for {key}")
        rows[key] = value
    if rows.keys() != {(w, c) for w in WALLS for c in reference}:
        raise ValueError("Expected one audited model force for each of the 300 selections")
    return rows, inputs


def arrays(measured, model, weights):
    """Keep instrument pairs separate and use only supported time intervals."""
    duration = weights.sum()
    if duration <= 0:
        raise ValueError("No supported observation intervals")
    metric_rows, time_rows = [], []
    for wall in WALLS:
        predicted = np.array([model[wall, r["case"]] for r in measured])
        for pair in PAIRS:
            y = np.array([-float(r[f"ccd_{pair}_signed_um_s2"]) for r in measured])
            if not np.isfinite(y).all():
                raise ValueError("Missing observed acceleration on the declared grid")
            residual = predicted-y
            metric_rows.append(dict(wall=wall, pair=pair, epoch_count=len(y), duration_s=float(duration),
                mean_residual_um_s2=float(weights @ residual / duration),
                mae_um_s2=float(weights @ abs(residual) / duration),
                rmse_um_s2=float(np.sqrt(weights @ residual**2 / duration)),
                integrated_signed_residual_m_s=float(-1e-6*(weights @ residual))))
            for date, p, a, err, weight in zip(measured, predicted, y, residual, weights):
                time_rows.append(dict(wall=wall, pair=pair, case=date["case"], utc=date["utc"],
                    raw_ccd_deceleration_um_s2=a, model_deceleration_um_s2=p,
                    residual_um_s2=err, relative_error_percent=100*err/a if a > 0 else "",
                    integration_weight_s=weight))
    return metric_rows, time_rows


def plot(out, records, legacy):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as dates
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 2, figsize=(11, 8), sharex=True, sharey="row")
    colors = ("#186058", "#865291", "#9c5f16", "#1a4e83", "#ad312e", "#596b19")
    for j, pair in enumerate(PAIRS):
        top, middle, bottom = (axes[i, j] for i in range(3))
        top.set_title(f"EGG X pair {pair[0]}–{pair[1]}")
        for i, wall in enumerate(WALLS):
            r = [v for v in records if v["pair"] == pair and v["wall"] == wall]
            x = [datetime.fromisoformat(v["utc"]) for v in r]
            if i == 0:
                top.plot(x, [v["raw_ccd_deceleration_um_s2"] for v in r], "k.",
                         label="EGG Level 1b")
            top.plot(x, [v["model_deceleration_um_s2"] for v in r], color=colors[i], label=wall)
            middle.plot(x, [v["residual_um_s2"] for v in r], color=colors[i])
            bottom.plot(x, [v["relative_error_percent"] if v["relative_error_percent"] != ""
                            else np.nan for v in r], color=colors[i])
        for axis in (middle, bottom):
            axis.axhline(0, color="0.55", linewidth=.7)
        for axis in (top, middle, bottom):
            axis.grid(axis="y", alpha=.25)
        bottom.xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
        bottom.set_xlabel("UTC, 28–29 October 2013")
    for i, label in enumerate(("Deceleration (µm/s²)", "Model − EGG (µm/s²)",
                               "Relative difference (%)")):
        axes[i, 0].set_ylabel(label)
    source = "historical AMPS" if legacy else "corrected-inflow AMPS"
    fig.suptitle(f"GOCE two-orbit development grid, {source} and raw EGG")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=7,
               frameon=False, bbox_to_anchor=(.5, .002))
    fig.tight_layout(rect=(0, .035, 1, .97))
    fig.savefig(out/"development-comparison.png", dpi=200)
    fig.savefig(out/"development-comparison.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def compare(reduction, readiness, model_path, model_sha, out, legacy=False):
    eligibility = json.loads(readiness.read_text())
    if (eligibility["candidate_eligibility"] != "SKIPPED"
            or eligibility["candidate_eligible_epochs"] != 0
            or eligibility["observation_or_model_values_read"] is not False):
        raise ValueError("The candidate eligibility record differs from the metadata-only audit")
    measured, weights = read_observed(reduction)
    model, inputs = read_model(model_path, model_sha, measured, legacy)
    metrics, records = arrays(measured, model, weights)
    if legacy:
        # Test the pipeline on previously published development metrics.
        # Never fit a wall or choose epochs from residuals.
        import math
        checks = (("mean_residual_um_s2", "mean_residual_um_s2"), ("mae_um_s2", "mae_um_s2"),
                  ("rmse_um_s2", "rmse_um_s2"),
                  ("integrated_signed_residual_m_s", "signed_delta_v_model_minus_measured_m_s"))
        ref = reduction/"two-orbit-wall-context.csv"
        inputs[str(ref)] = observation.sha256(ref)
        before = {(r["model"], r["x_pair"]): r for r in observation.read_csv(ref)}
        for row in metrics:
            old = before[row["wall"], row["pair"]]
            if any(not math.isclose(row[now], float(old[then]), rel_tol=0, abs_tol=1e-8)
                   for now, then in checks):
                raise ValueError("Legacy metric replay differs")
    out.mkdir(parents=True)
    observation.write_csv(out/"development-epochs.csv", records)
    observation.write_csv(out/"development-summary.csv", metrics)
    plot(out, records, legacy)
    for p in (readiness, reduction/"two-orbit-observations.csv", reduction/"manifest.json"):
        inputs[str(p)] = observation.sha256(p)
    observation.write_json(out/"manifest.json", dict(
        status="DIAGNOSTIC_ONLY", model_source="archived legacy" if legacy else "audited development",
        arc="inspected two-orbit development grid", candidate_status="SKIPPED",
        candidate_epochs_evaluated=0, corrected_observation_status="SKIPPED",
        inputs_sha256=inputs, implementation_sha256=observation.sha256(Path(__file__)),
        outputs_sha256={f.name: observation.sha256(f) for f in out.iterdir()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reduction", type=Path)
    parser.add_argument("readiness", type=Path)
    parser.add_argument("model_csv", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--model-sha256", required=True)
    parser.add_argument("--legacy-replay", action="store_true")
    args = parser.parse_args()
    compare(args.reduction, args.readiness, args.model_csv, args.model_sha256,
            args.output, args.legacy_replay)
