"""Score the 16-step SW-1 plane-seam screen and save its spatial diagnostics.

Run on the parent of four sw1_baseline campaigns named unfiltered, combined,
interior and seam-y. The three comparison arms may stop at their native GC
guards. Only the seam treatment is scored against the proposed screen.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from application_screen import sha, write_json


PACKETS = {
    "moving": "eb3e9e41082973536e87990b165336c403e65def373b39218559b1d42397b97e",
    "rest": "b2f28ef34937910e38903093b214135e3e5335e321bfa1c5e4ee0eb3583f1c7b",
}
ARMS = ("unfiltered", "combined", "interior", "seam-y")


def diagnostics(case, frame, output, population):
    # The stated fixture has 32 planes along x and y. Index the raw records
    # by step and global plane. Keep missing samples distinguishable from
    # zeros, in particular in an initialized, spatially uniform field.
    planes = np.full((17, 2, 32, 6), np.nan)
    layers = np.full((17, 32, 5), np.nan)
    margins = {"deposit": [], "predictor": []}
    for line in (case / "stdout.log").read_text().splitlines():
        row = line.split()
        if not row:
            continue
        if row[0] == "SW1_SEAM_PLANE":
            position = tuple(map(int, row[1:4]))
            if np.any(np.isfinite(planes[position])):
                raise ValueError("duplicate field plane")
            planes[position] = list(map(float, row[4:]))
        elif row[0] == "SW1_SEAM_IONS":
            position = tuple(map(int, row[1:3]))
            if np.any(np.isfinite(layers[position])):
                raise ValueError("duplicate ion layer")
            layers[position] = list(map(float, row[3:]))
        elif row[0] == "SW1_SEAM_MARGIN":
            step, generation, calls = map(int, (row[1], row[3], row[4]))
            ratio, x, y, z, distance = map(float, row[5:])
            margins[row[2]].append(dict(step=step, generation=generation, count=calls,
                                        ratio=ratio, xyz=[x, y, z], distance_cells=distance))
    if not (np.isfinite(planes).all() and np.isfinite(layers).all() and (layers[:, :, 0] > 0).all()):
        raise ValueError("incomplete field or ion observations")
    for site, records in margins.items():
        if [r["step"] for r in records] != ([1] if site == "deposit" else []) + list(range(1, 17)):
            raise ValueError(f"missing or duplicate {site} generation")
        if any(r["count"] != 32*32*16*16 or not np.isfinite(r["ratio"]) for r in records):
            raise ValueError(f"incomplete {site} population")
    # Production deposit and the existing poststep marker resampling evaluate
    # the same physical state. Keep both results and their discrepancy.
    replay_difference = max(abs(r["ratio"]-population[str(r["step"])][1]) for r in margins["deposit"][1:])
    weight = layers[:, :, :1]
    u = layers[:, :, 1:4]/weight
    variance = layers[:, :, 4]/weight[:, :, 0] - np.sum(u*u, axis=2)
    if (variance <= 0).any():
        raise ValueError("invalid thermal variance")
    # Normalized Fourier coefficient sum(f_j exp(-2 pi i m x_j/L))/N.
    # E has stagger 0 and B has stagger 1/2 in both axial transforms.
    modes = np.fft.rfft(planes, axis=2)/32
    modes[:, :, :, 3:] *= np.exp(-1j*np.pi*np.arange(17)/32)[None, None, :, None]
    np.savez_compressed(output/f"{frame}-spatial.npz", E=modes[:, :, :, :3], B=modes[:, :, :, 3:],
                        ion_weight=weight[:, :, 0], ion_mean_v=u, ion_thermal_variance=variance)
    diagnostics_row = {"extrema": margins, "max_deposit_vs_population_difference": replay_difference,
                       "step12_layer_thermal_variance_over_initial": (variance[12]/variance[0]).tolist()}
    if frame == "moving":
        diagnostics_row["step12_layer_streamwise_loss_percent"] = (100*(1-u[12,:,0]/u[0,:,0])).tolist()
    # For noisy, unseeded modes the phase of the vector inner product reports
    # the collective phase advance. No phase is assigned to a zero cross power.
    for axis, label in enumerate(("tangent_x", "normal_y")):
        field = modes[:, axis, 1, 3:]
        products = np.sum(field[1:]*field[:-1].conj(), axis=1)
        diagnostics_row[f"m1_B_phase_advance_{label}_rad"] = [
            float(np.angle(z)) if abs(z) else None for z in products]
    return diagnostics_row


def score(output):
    summary = {"arms": {}, "diagnostics": {}, "gates": {}}
    identity = set()
    for arm in ARMS:
        base = output/arm
        manifest = json.loads((base/"campaign.json").read_text())
        result = json.loads((base/"result.json").read_text())
        identity.add(manifest["executable_sha256"])
        if result["errors"] or manifest["arm"] != arm or manifest["ranks"] != 4 or manifest["threads"] != 1:
            raise ValueError(f"invalid campaign {arm}: {result['errors']}")
        summary["arms"][arm] = {}
        for frame, digest in PACKETS.items():
            name = f"{frame}-a45-s101-n16"
            if sha(base/name/"application-screen.params") != digest:
                raise ValueError(f"changed SW-1 deck in {arm} {frame}")
            run = result["runs"][name]
            residuals = run["certified_residual_upper"]
            if not residuals or not all(np.isfinite(v) and v >= 0 for v in residuals.values()):
                raise ValueError("invalid solve witness")
            row = {"completed": run["last_completed_step"], "returncode": run["returncode"],
                   "step12_min_ratio": run["population"]["12"][1],
                   "step16_min_ratio": run["population"].get("16", [None, None])[1],
                   "certified_solves": len(residuals), "worst_residual_upper": max(residuals.values()),
                   "first_gmres_iterations": run["solves"]["1"][0], "guards": run["gc_guard_messages"]}
            if frame == "moving":
                vx = run["ion_ux"]
                row["step12_speed_loss_percent"] = 100*(1-vx[12]/vx[0])
            summary["arms"][arm][frame] = row
            if arm == "seam-y":
                expected = {str(i) for i in range(1, 17)}
                summary["gates"][f"{frame}_completion"] = row["returncode"] == 0 and row["completed"] == 16
                summary["gates"][f"{frame}_residual"] = set(residuals) == expected and max(residuals.values()) <= 1e-12
                for tag, records in run["coupling_audits"].items():
                    summary["gates"][f"{frame}_{tag}"] = set(records) == expected and all(
                        0 <= error <= bound for error, bound, control in records.values())
                summary["diagnostics"][frame] = diagnostics(base/name, frame, output, run["population"])
    if len(identity) != 1:
        raise ValueError("comparison arms used different binaries")
    summary["binary_sha256"] = identity.pop()
    moving = summary["arms"]["seam-y"]["moving"]
    summary["gates"]["moving_step12_speed"] = moving["step12_speed_loss_percent"] <= 0.20
    summary["gates"]["moving_step12_population"] = moving["step12_min_ratio"] >= 0.5
    summary["status"] = "PASS" if all(summary["gates"].values()) else "FAIL"
    write_json(output/"summary.json", summary)
    return int(summary["status"] != "PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    directory = parser.parse_args().output
    try:
        raise SystemExit(score(directory))
    except (ValueError, KeyError, IndexError, OSError) as exc:
        write_json(directory/"summary.json", {"status": "ERROR", "reason": str(exc)})
        raise
