#!/usr/bin/env python3
"""Plan a transit-time follow-up of the V2 specular S=2 normal-incidence case."""

import argparse
import itertools
import json
import math
from pathlib import Path
import re
import shutil

import numpy as np

import goce_drifting_slab as slab


CASE = "specular-s2-a00"
# Use ten percent of the campaign's 0.2% force-precision scale for the
# conservative upper bound on the missing startup contribution. This sizes
# the diagnostic run and leaves the existing statistical gates unchanged.
RELATIVE_BOUND = 0.0002


def transit_geometry(mesh, tri):
    """Use native AMR cells and a conservative allowance for Tecplot rounding."""
    with mesh.open() as stream:
        stream.readline()
        header = stream.readline()
        n, e = map(int, re.search(r"N=(\d+), E=(\d+)", header).groups())
        nodes = np.loadtxt(itertools.islice(stream, n))
        cells = np.loadtxt(itertools.islice(stream, e), dtype=int) - 1
    if nodes.shape != (n, 3) or cells.shape != (e, 8) or np.any(cells < 0) or np.any(cells >= n):
        raise ValueError("Invalid native Tecplot brick geometry")
    # The six-digit mantissa near the specimen's metre scale has < 1e-6 m
    # endpoint error. Allow 4e-6 m for vector norms involving two endpoints.
    if abs(nodes).max() >= 10 or abs(tri).max() >= 10:
        raise ValueError("Tecplot precision allowance needs review at this scale")
    corners = np.array(list(itertools.product(*zip(nodes.min(axis=0), nodes.max(axis=0)))))
    path_upper = np.linalg.norm(tri[..., None, :] - corners, axis=3).max() + 4e-6
    diagonal_lower = np.linalg.norm(np.ptp(nodes[cells], axis=1), axis=1).min() - 4e-6
    # localTimeStep() uses .3 times the cell diagonal divided by 8000 m/s.
    # The global minimum therefore exceeds this conservative lower bound.
    return float(path_upper), float(0.3 * diagonal_lower / 8000)


def missing_force_upper(speed, cap, area, mass):
    """Upper bound on missing specular drag [N] from velocities below cap.

    Faster molecules on any incident ray reach the slab by the chosen time.
    Bound the slower contribution by the maximum drifting Gaussian density
    over |v|<=cap times the integral of 2 v_n^2 over the inward hemisphere.
    Its normal-squared integral is 2*pi*cap^5/15. Summing absolute panel
    forces now bounds any component, regardless of cancellation in drag.
    """
    std = math.sqrt(slab.KB * slab.GAS_K / mass)
    gaussian_max = math.exp(-max(speed - cap, 0.0)**2 / (2 * std**2)) / (2 * math.pi * std**2)**1.5
    return 2 * slab.DENSITY * mass * area * gaussian_max * 2 * math.pi * cap**5 / 15


def prepare(original, output):
    donor = original / CASE
    plan = json.loads((original / "plan.json").read_text())
    case = plan["cases"][CASE]
    _, area, _, tri = slab.read_slab()
    native_mesh = donor / "PT/plots/VolumeMesh.dat"
    path_upper, dt_lower = transit_geometry(native_mesh, tri)
    windows = [25]
    while len(windows) < 20:
        # AMPS samples before the move, so the first slot has zero moves.
        burn = sum(windows) - 1
        velocity_cap = path_upper / (burn * dt_lower)
        u = np.array(case["velocity_m_s"])
        speed = float(np.linalg.norm(u))
        upper = {s: missing_force_upper(speed, velocity_cap, float(sum(area)), mass) for s, mass in slab.MASS.items()}
        upper["total"] = sum(upper.values())
        relative = {s: upper[s] / float(np.array(case["reference_force_N"][s]) @ u / speed)
                    for s in ("O_NRLMSIS", "total")}
        windows.append(min(2 * windows[-1], 1000))
        if max(relative.values()) < RELATIVE_BOUND:
            break
    else:
        raise ValueError("Unable to size the diagnostic burn-in")

    output.mkdir(parents=True)
    dest = output / CASE
    dest.mkdir()
    for source, copy in ((original / "slab.bdf", output / "slab.bdf"),
                         (donor / "goce.bdf", dest / "goce.bdf"), (original / "build.json", output / "build.json")):
        shutil.copyfile(source, copy)
    new_seed = 1733100000
    deck = slab.make_deck(CASE, new_seed, case["velocity_m_s"], case["wall"])
    deck = deck.replace(f"iterations = {sum(slab.WINDOWS) - 2}", f"iterations = {sum(windows) - 2}")
    (dest / "slab.in").write_text(deck)
    case.update(seed=new_seed, input_sha256=slab.digest(dest / "slab.in"))
    plan.update(cases={CASE: case}, windows=windows, script_sha256=slab.digest(Path(slab.__file__)), startup_diagnostic=dict(
        prior_plan_sha256=slab.digest(original / "plan.json"), volume_mesh_sha256=slab.digest(native_mesh),
        source_sha256=slab.digest(Path(__file__)), path_upper_m=path_upper, time_step_lower_s=dt_lower,
        burn_in_moves=burn, remaining_velocity_cap_m_s=velocity_cap, relative_force_upper_bound=relative,
        relative_force_design_goal=RELATIVE_BOUND))
    slab.write_json(output / "plan.json", plan)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prepare(args.original.resolve(), args.output.resolve())
