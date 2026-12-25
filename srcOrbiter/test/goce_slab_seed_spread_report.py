"""Trace the S=10 SPARTA slab residual to counts, impulses and seed scatter."""

import argparse
import csv
import math
from pathlib import Path
import re

import numpy as np
from scipy.stats import t

import goce_common_force as common
import goce_slab_moments as moments
import goce_slab_seed_spread as campaign
import goce_sparta_slab as slab


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_trial(directory, spec, plan_sha, template, direction):
    """Check the exact native exposure and two differently rounded force logs.

    Keep the 6-significant-digit force blocks as the registered observable.
    The 8-digit stdout values are only a rounding sensitivity check. Get
    integer hit totals from SPARTA's end-of-run counters, which reset
    between the 800 burn-in moves and the 2000 scored moves.
    """
    receipt = common.verify_job(directory, spec, plan_sha)
    require(set(receipt["output_sha256"]) == set(campaign.OUTPUTS), "Incomplete native hashes")
    for name, text in template.items():
        expected = text.replace("seed 216220001\n", f"seed {spec['seed']}\n")
        require((directory/name).read_text() == expected, f"Changed {directory/name}")
    require((spec["burn_steps"], spec["block_steps"]) == (800, 400), "Changed sample schedule")
    blocks, count = slab.read_blocks(directory/"force-blocks.out", spec)
    text = (directory/"stdout.log").read_text()
    for label in ("Particles stuck", "Collide attempts", "Collide occurs"):
        require(re.findall(rf"^{label}\s*= (\d+)", text, re.M) == ["0", "0"], label)
    totals = re.findall(r"^SurfColl occurs\s*= (\d+)", text, re.M)
    require(len(totals) == 2 and abs(count-int(totals[-1])) < 0.5, "Unmatched hit totals")
    rows = [line.split() for line in text.splitlines()]
    stats = [row for row in rows if len(row) == 9 and row[0].isdigit()]
    require([int(row[0]) for row in stats] == list(range(800, 2801, 400)), "Incomplete stdout")
    precise = np.array([row[-3:] for row in stats[1:]], dtype=float)
    require(np.allclose(blocks, precise, rtol=5.1e-6, atol=0), "Force histories differ")
    force = blocks.mean(axis=0)
    return (np.r_[force, force @ direction], int(totals[-1]),
            float((precise.mean(axis=0)-force) @ direction))


def estimates(values):
    """Independent observations are whole trajectories, never their blocks."""
    n = len(values)
    avg = values.mean()
    sd = values.std(ddof=1)
    se = sd/math.sqrt(n)
    half = se*t.ppf(0.975, n-1)
    return dict(mean=float(avg), sd=float(sd), se=float(se),
                low95=float(avg-half), high95=float(avg+half))


def decompose(forces, counts, predicted_force, expected_count):
    """Use the reference momentum per impact to fix the count term.

    Write F-F0 = F0*(H/H0-1) + (F-H*F0/H0) with H the integer number
    of impacts. The latter term includes the measured count multiplying
    the mean-impulse change. Both terms have force units. The sum of
    their variances needs their covariance, even on a convex surface.
    """
    difference = forces-predicted_force
    count = predicted_force*(counts/expected_count-1)
    impulse = difference-count
    covariance = np.cov(count, impulse, ddof=1)
    require(math.isclose(covariance.sum(), np.var(forces, ddof=1), rel_tol=1e-10),
            "Per-seed force variance failed to close")
    return dict(force_N=estimates(forces), residual_N=estimates(difference),
                relative_percent=100*float(difference.mean())/abs(predicted_force),
                count_term_N=estimates(count), impulse_term_N=estimates(impulse),
                covariance_N2=covariance[0, 1],
                count_impulse_correlation=float(np.corrcoef(count, impulse)[0, 1]))


def report(exploration, replication, destination):
    """Reopen both new nominal cohorts separately from both earlier quartets."""
    source = campaign.SOURCE
    common.check(source/"plan.json", campaign.SOURCE_SHA)
    origin = common.verified_plan(source)
    control = origin["native_slab_control"]
    for f, sha in control["file_sha256"].items():
        common.check(Path(f), sha)
    state = np.array(control["velocity"])
    direction = state/np.linalg.norm(state)
    mass = control["mass_kg"]
    coefficients = {k[4:]: v for k, v in control.items() if k.startswith("cll_")}
    # Use a separate Kummer-function CLL integral to check the Bessel-
    # function oracle and compute the expected hit rate. No Poisson
    # variance is imposed on SPARTA's stochastically rounded face births.
    mesh = Path(control["slab_force_report"]).parent/"PT/plots/VolumeMesh.dat"
    _, _, panels = moments.geometry(mesh)
    require(control["number_density_m3"] == moments.slab.DENSITY and
            control["gas_temperature_k"] == moments.slab.GAS_K and
            control["wall_temperature_k"] == moments.slab.WALL_K, "Gas or wall mismatch")
    for order in (64, 96):
        rate, force, _ = moments.steady(panels, state, mass, "cll", coefficients, order)
        require(np.allclose(force, control["analytic_reference_N"], rtol=1e-12, atol=0),
                "Independent reference disagrees")
    targets = np.r_[force, force @ direction]
    template = {f: (source/"slab-01"/f).read_text()
                for f in origin["control_jobs"]["slab-01"]["input_sha256"]}
    weight = float(re.search(r"^global fnum (\S+)", template["slab.in"], re.M)[1])
    step = float(re.search(r"^timestep (\S+)", template["slab.in"], re.M)[1])
    require(step == control["amps_dt_s"] and weight == slab.FNUM, "Timing or weight mismatch")
    expected_count = rate*(2000*step)/weight
    result = dict(expected_hits=expected_count, reference_N=targets.tolist(),
                  force_order=["X", "Y", "Z", "drag"], groups={})
    history = common.ARCHIVE/"goce-publication-r3c-speed-diagnosis-20261224"
    seen, rows = set(), []
    for label, folder, seeds in (
            ("registered", source, range(216220001, 216220005)),
            ("diagnostic", history, range(216222000, 216222004)),
            ("exploratory", exploration, campaign.SEEDS),
            ("repeat", replication, campaign.REPLICATION)):
        sha = (folder/"plan.sha256").read_text().split()[0]
        common.check(folder/"plan.json", sha)
        spec = common.load(folder/"plan.json")
        if folder == source:
            jobs = spec["control_jobs"]
        elif folder == history:
            jobs = {k: v for k, v in spec["jobs"].items() if v["arm"] == "nominal"}
        else:
            require(spec["source_sha256"] == campaign.SOURCE_SHA and
                    spec["binary_sha256"] == origin["executable_sha256"]["sparta"],
                    "Incorrect source or solver")
            jobs = spec["jobs"]
        require([j["seed"] for j in jobs.values()] == list(seeds), f"Roster mismatch in {label}")
        require(not seen.intersection(seeds), "Repeated seed across cohorts")
        seen.update(seeds)
        sample = []
        for name, job in jobs.items():
            values, count, rounding = read_trial(folder/name, job, sha, template, direction)
            sample.append((values, count, rounding))
            rows.append([label, job["seed"], count, *values, rounding])
        forces = np.stack([x[0] for x in sample])
        counts = np.array([x[1] for x in sample])
        group = dict(plan_sha256=sha, n=len(sample), hits=estimates(counts),
                     max_abs_rounding_N=max(abs(x[2]) for x in sample),
                     x_drag_correlation=np.corrcoef(forces[:, 0], forces[:, 3])[0, 1])
        for k, name in enumerate(result["force_order"]):
            group[name] = decompose(forces[:, k], counts, targets[k], expected_count)
        # Nonoverlapping, consecutively assigned quartets visualize the
        # variation in the original error estimator. The larger sample's
        # primary estimate still uses one independent value per seed.
        quartets = forces[:, 3].reshape(-1, 4)
        error = quartets.std(axis=1, ddof=1)/2
        group["quartet_se_N"] = error.tolist()
        group["quartets_outside_1_96_se"] = int(
            (abs(quartets.mean(axis=1)-targets[3]) > 1.96*error).sum())
        result["groups"][label] = group

    destination.mkdir(parents=True)
    with (destination/"seeds.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cohort", "seed", "hits", "X_N", "Y_N", "Z_N", "drag_N", "stdout_minus_block_drag_N"])
        writer.writerows(rows)
    result["seeds_sha256"] = common.digest(destination/"seeds.csv")
    common.save(destination/"spread.json", result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("exploration", type=Path)
    cli.add_argument("replication", type=Path)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    report(args.exploration, args.replication, args.destination)
