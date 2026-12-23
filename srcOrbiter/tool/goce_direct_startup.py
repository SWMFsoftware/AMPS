#!/usr/bin/env python3
"""Bound the cold-start deficit of *first* impacts in the GOCE N500 study.

The calculation uses the unperturbed incident reservoir. It deliberately
counts shadowed facets too, since removing rays can only lower an upper
bound on a nonnegative quantity. Secondary impacts need a separate analysis.
"""

import argparse
import math
from pathlib import Path

import numpy as np

from goce_planar_subdivision import integrity, parse
from goce_sampling_convergence import RUN_ROOT, read_json, sha256, write_json


# These plans pin the trial conditions, build and mesh. In particular the
# archived GOCE configuration uses metre coordinates, an axis-aligned box
# expanded by half the hull span on each side, ballistic motion and no gas
# collisions. Changing the physics or the box requires revisiting this proof.
PLANS = {
    "goce-phase3a-burn-in-20261222": "f1c561795e6c9d8962e789737feed9bdd9f06519e61a5b91200f1c3370efc469",
    "goce-phase4a-long-n500-20261223": "fcaf97f168ee2455184c3a45d9fa052c7235829df6328175609a03b0949844f1",
}
VOLUME_SHA256 = "3f141c364926d6af55c894377e314039fcf2ba6de5dc64966a18f9339ee3af90"
# The native step and global particle weights use seven significant digits.
# Use a full last-place relative allowance on both sides of each conversion.
LOG_RTOL = 1e-6


def envelopes(triangles, limits):
    """Return componentwise source-to-impact reach [m] and area bounds [m²]."""
    points = np.asarray(triangles, dtype=float)
    box = np.asarray(limits, dtype=float)
    if (points.ndim != 3 or points.shape[1:] != (3, 3) or len(points) == 0
            or box.shape != (2, 3) or not np.isfinite(points).all()
            or not np.isfinite(box).all() or not np.all((box[0] < points) & (points < box[1]))):
        raise ValueError("Expected finite triangles strictly inside the source box")
    reach = np.maximum(points.max((0, 1)) - box[0], box[1] - points.min((0, 1)))
    a, b, c = points.transpose(1, 0, 2)
    vectors = 0.5 * np.cross(b - a, c - a)
    if not np.all(np.linalg.norm(vectors, axis=1) > 0):
        raise ValueError("Degenerate facet")
    # For any given velocity v, sum_f (-v.A_f)_+ <= sum_j |v_j| P_j
    # by subadditivity of positive parts. Sum each orientation separately.
    # P includes every face and is generally larger than the silhouette.
    area = np.maximum(np.maximum(vectors, 0).sum(0), np.maximum(-vectors, 0).sum(0))
    return reach, area


def direct_bounds(reach, area, times, flow, temperature, mass, density, kb, wall_k, alpha):
    """Upper bounds per elapsed time on molecules/s and mean force norm [N]."""
    reach, area, flow, times = (np.asarray(x, dtype=float) for x in (reach, area, flow, times))
    if (any(x.shape != (3,) or not np.isfinite(x).all() for x in (reach, area, flow))
            or np.any(reach <= 0) or np.any(area < 0) or times.ndim != 1 or not times.size
            or not np.all(np.isfinite(times) & (times > 0)) or not 0 <= alpha <= 1
            or not all(math.isfinite(x) and x > 0 for x in (temperature, mass, density, kb, wall_k))):
        raise ValueError("Invalid state or time in direct-flight bound")
    # At t > 0 a missing direct arrival must still backtrack into the box
    # at time zero. All three constraints |v_j| <= reach_j / t hold together.
    # Applying only the face-normal constraint can include fast streamwise
    # trajectories that would have crossed a different box face long ago.
    cap = reach[None, :] / times[:, None]
    sigma = math.sqrt(kb * temperature / mass)
    distance = np.maximum(np.abs(flow) - cap, 0.0)
    # A Gaussian interval probability is at most its width times its
    # maximum density in that interval, and at most one. The full reservoir
    # dominates the unrenormalized normal support used at each boundary.
    component = 2 * cap / (math.sqrt(2 * math.pi) * sigma) * np.exp(-0.5 * (distance / sigma)**2)
    probability = np.minimum(component, 1.0).prod(axis=1)
    arrivals = density * probability * (cap @ area)

    # Bound the expected *absolute* impulse as m (|v| + sqrt(E |v'|²)).
    # For flux-weighted diffuse emission E |v'|² = 4 k T_r / m.
    # Convention-A DRIA sets k T_r/m = (1-alpha)|v|²/3 + alpha k Tw/m.
    # The RMS bound applies to the expectation, never to an individual draw.
    speed_sq = np.square(cap).sum(axis=1)
    rms_out = np.sqrt(4 * ((1 - alpha) * speed_sq / 3 + alpha * kb * wall_k / mass))
    force = arrivals * mass * (np.sqrt(speed_sq) + rms_out)
    if not np.all(np.isfinite(force) & (force > 0) & np.isfinite(arrivals) & (arrivals > 0)):
        raise ArithmeticError("Direct-flight bound outside supported floating-point range")
    return arrivals, force


def report(output):
    """Reopen a fixed representative of each state. No sampled forces enter the bound."""
    # Keep the analytic helpers usable without the local campaign runner.
    from goce_burn_in import FIRST_MATCHED_WINDOW, audit, checked_inputs
    from goce_convergence_report import CASES, MESH, parameters_from_log, write_csv
    from goce_expanded_convergence import check_hash
    from goce_snapshot_compare import read_echo

    vertices, facets = parse(MESH)
    shape = integrity(vertices, facets)
    if shape["signed_volume_m3"] <= 0:
        raise ValueError("The GOCE surface must have outward winding")
    xyz = np.array([[vertices[n] for n in ids] for _, ids in facets.values()], dtype=float)
    low, high = xyz.min((0, 1)), xyz.max((0, 1))
    half_span = (high - low) / 2
    limits = np.array([low - half_span, high + half_span])
    reach, area = envelopes(xyz, limits)
    rows, totals, sources = [], [], {}
    for directory, digest in PLANS.items():
        path = RUN_ROOT / directory / "burn-in-plan.json"
        check_hash(path, digest)
        plan = read_json(path)
        for job in plan["jobs"]:
            # First replicate is chosen by identifier. Only the deterministic
            # inflow, geometry, schedule, masses and weights are needed.
            if (job["level"], job["replicate"]) != ("500", 1):
                continue
            case = job["case"]
            root, receipt, executable = checked_inputs(plan, job)
            config = executable.parent / "input/goce-flight.conf"
            check_hash(config, receipt["production_case_config_sha256"])
            plots, windows = audit(plan, job, root, receipt)
            check_hash(plots / "force.json",
                       read_json(root / "burn-in-result.json")["force_files_sha256"]["force.json"])
            check_hash(plots / "VolumeMesh.dat", VOLUME_SHA256)
            if not sources:
                # Identical volume files across the five jobs. Tecplot uses
                # six mantissa decimals, with all coordinates below 10 m.
                with (plots / "VolumeMesh.dat").open() as stream:
                    next(stream)
                    node_count = int(next(stream).split("N=")[1].split(",")[0])
                    points = np.loadtxt(stream, max_rows=node_count)
                measured = np.array([points.min(0), points.max(0)])
                if not np.allclose(measured, limits, atol=5.01e-7, rtol=0):
                    raise ValueError("Realized box differs from the frozen GOCE domain")
            native = read_json(plots / "force.json")
            flow = native["inflow"]
            cond = read_json(root / case / "conditions.json")
            echo = read_echo(plots / "drag-coefficient-test.dat")
            log = plots.parents[1] / "amps.log"
            steps, weights = parameters_from_log(log, set(plan["wall"]["species_parameters"]))
            if plan["wall"]["model"] != "dria" or case in sources or len(set(steps.values())) != 1:
                raise ValueError("Expected unique DRIA states with identical species time steps")
            step = next(iter(steps.values()))
            sources[case] = dict(directory=job["directory"], log_sha256=sha256(log),
                                 force_sha256=sha256(plots / "force.json"), dt_printed_s=step,
                                 config_sha256=receipt["production_case_config_sha256"])
            for window in windows[FIRST_MATCHED_WINDOW:]:
                # Monotonicity makes the left sum of the decreasing bound
                # conservative over each move, including partial first flights.
                burn = window["first_move_1_based"] - 1
                times = np.arange(burn, window["last_move_1_based"]) * step * (1 - LOG_RTOL)
                label = dict(case=case, prior_moves=burn, sampled_moves=len(times))
                batch = []
                for sp in flow["species"]:
                    name = sp["name"]
                    rate, force = direct_bounds(
                        reach, area, times, flow["velocity_m_s"], flow["temperature_k"],
                        sp["mass_kg"], sp["number_density_m-3"], float(echo["boltzmann_constant"]),
                        plan["wall"]["wall_temperature_k"],
                        plan["wall"]["species_parameters"][name]["energy_accommodation"])
                    hits = rate.mean() * step * (1 + LOG_RTOL) / (weights[name] * (1 - LOG_RTOL))
                    acceleration = force.mean() * 1e6 / cond["mass_kg"]
                    batch.append(dict(**label, species=name, hits_per_move_upper=hits,
                                      deceleration_abs_upper_um_s2=acceleration))
                rows.extend(batch)
                totals.append(dict(**label, **{key: math.fsum(row[key] for row in batch)
                                               for key in ("hits_per_move_upper", "deceleration_abs_upper_um_s2")}))
    if set(sources) != set(CASES):
        raise ValueError("Missing fixed-state input")
    output.mkdir()
    write_csv(output / "species.csv", rows)
    write_csv(output / "totals.csv", totals)
    write_json(output / "receipt.json", dict(
        scope="Upper bounds on expected first arrivals only. Repeated impacts and Monte Carlo scatter excluded.",
        source_sha256=sha256(Path(__file__)), plans=PLANS, inputs=sources, mesh_sha256=sha256(MESH),
        volume_sha256=VOLUME_SHA256, domain_m=limits.tolist(), reach_m=reach.tolist(), area_m2=area.tolist()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Fresh directory under test_output/srcOrbiter")
    report(parser.parse_args().output)
