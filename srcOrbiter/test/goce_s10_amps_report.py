"""Audit the fixed S=10 AMPS ensemble and contrast it with native SPARTA.

All forces are gas on body in the slab mesh frame. Compare the projection
onto the signed gas flow in N, independently of either projection area.
"""

import argparse
import csv
import json
import math
from pathlib import Path
import re

import numpy as np
from scipy.stats import t

import goce_common_force as common
import goce_s10_amps_campaign as runs
import goce_slab_seed_spread as sparta
from goce_slab_seed_spread_report import decompose, estimates, read_trial, require


AMPS_SHA = "914d20d988c87870b2f839990d6824f5625900d26a0dc0fb0889159e6b81c44d"
REPEAT = common.ARCHIVE/"goce-s10-seed-repeat-20261224"
REPEAT_SHA = "85be1565b10234f0e60ba8dbba5929a7a6c4732e7fef95274e50c35a3dc17d36"
LABELS = ("X", "Y", "Z", "drag")


def checked_window(record, components, original, seed, number, length, rate, unit):
    """Check every output, including startup, without treating it as a replicate."""
    for obj in (record, components):
        require(obj["output_number"] == number and obj["sample_length_iterations"] == length,
                "Wrong AMPS sequence or exposure")
    for field in ("schema", "frame", "runtime_input", "gas_surface_interaction", "inflow"):
        require(record[field] == original[field], f"Wrong {field}")
    require(record["mpi_processes"] == record["openmp_threads_per_process"] == 1 and
            record["random_seed"]["run_seed"] == seed, "Wrong AMPS topology or seed")
    total = record["total"]
    gas, = record["species"]
    hits = total["hits"]
    require(gas["name"] == "O_NRLMSIS" and hits == gas["hits"] == total["hit_counter"]
            and hits > 0 and math.isclose(total["hit_rate_s-1"], hits*rate/length, rel_tol=1e-10),
            "Inconsistent AMPS weight or count")
    parts = components["total"]
    f = np.asarray(total["force_N"])
    normal = np.asarray(parts["normal_force_N"])
    tangent = np.asarray(parts["tangential_force_N"])
    require(f.shape == (3,) and np.isfinite(f).all()
            and np.allclose(f, gas["force_N"], rtol=1e-12, atol=1e-17)
            and np.allclose(f, normal+tangent, rtol=1e-10, atol=1e-17)
            and np.allclose(f*length, total["momentum_rate_sum_N"], rtol=1e-12, atol=1e-17)
            and math.isclose(total["drag_N"], f @ unit, rel_tol=1e-10, abs_tol=1e-17)
            and parts["gas_translational_power_W"] == -parts["wall_translational_power_W"],
            "AMPS momentum or energy ledger failed")
    cov = np.asarray(total["force_covariance_N2"])
    require(cov.shape == (3, 3) and np.isfinite(cov).all() and
            math.isclose(unit @ cov @ unit, total["sigma_drag_N"]**2, rel_tol=1e-10),
            "Inconsistent AMPS drag variance")
    return np.r_[f, f @ unit], hits, total["sigma_drag_N"]


def amps_sample(out, name, spec, plan, sha, original, unit):
    """Reopen native files and check the independent exposure and weight."""
    path = out/name
    receipt = common.verify_job(path, spec, sha)
    require(receipt["command"] == spec["command"] and
            set(receipt["output_sha256"]) == set(runs.OBSERVABLES), "Incomplete AMPS receipt")
    cfg = dict(plan["configuration"], windows=plan["windows"], seed=spec["seed"])
    runs.single.audit(path, runs.CASE, cfg, common.load(runs.BASE/"plan.json"))
    plots = path/"PT/plots"
    geom = "SurfaceTriangulation.dat"
    common.check(plots/geom, common.digest(runs.BASE/runs.CASE/"PT/plots"/geom))
    ref = plan["reference"]
    dt, rate = ref["mesh_dt_s"], ref["weight_per_step_s_inv"]
    log = (path/"run.log").read_text()
    for key, target in (("Time Step", dt), ("Particle Weight", dt*rate)):
        value, = re.findall(rf"Global {key} \(O_NRLMSIS\) = (\S+)", log)
        require(float(value) == float(f"{target:.6e}"), f"Unexpected {key}")
    records, splits = ([json.loads(line) for line in (plots/f).read_text().splitlines()]
                       for f in ("force-history.jsonl", "force-components.jsonl"))
    require(len(records) == len(splits) == len(plan["windows"]), "Missing AMPS windows")
    values = [checked_window(r, c, original, spec["seed"], i, n, rate, unit)
              for i, (r, c, n) in enumerate(zip(records, splits, plan["windows"]))]
    # The first six windows are excluded by design. Each of the remaining
    # windows covers 1000 moves. First and last stay paired within each run.
    forces, hits, sigma = map(np.asarray, zip(*values[6:]))
    return forces.mean(0), int(hits.sum()), forces[0]-forces[-1], np.linalg.norm(sigma)/len(sigma)


def sparta_sample(plan, unit):
    """Use the 512 untouched SPARTA trials, excluding all experimental binaries."""
    common.check(sparta.SOURCE/"plan.json", sparta.SOURCE_SHA)
    common.check(REPEAT/"plan.json", REPEAT_SHA)
    source, repeat = common.verified_plan(sparta.SOURCE), common.load(REPEAT/"plan.json")
    cfg = source["native_slab_control"]
    require(all(cfg[k] == v for k, v in plan["state"].items()), "Different physical states")
    require(repeat["source_sha256"] == sparta.SOURCE_SHA and
            repeat["binary_sha256"] == source["executable_sha256"]["sparta"] and
            [s["seed"] for s in repeat["jobs"].values()] == sparta.REPLICATION,
            "Wrong SPARTA cohort")
    template = {f: (sparta.SOURCE/"slab-01"/f).read_text()
                for f in source["control_jobs"]["slab-01"]["input_sha256"]}
    samples = [read_trial(REPEAT/name, spec, REPEAT_SHA, template, unit)
               for name, spec in repeat["jobs"].items()]
    # Use the actual SPARTA step rather than the slightly different AMPS
    # internal precision. The SPARTA input used the printed AMPS time step.
    dt = float(re.search(r"^timestep (\S+)", template["slab.in"], re.M)[1])
    weight = float(re.search(r"^global fnum (\S+)", template["slab.in"], re.M)[1])
    ref = plan["reference"]
    frequency = ref["expected_hits_per_move"]*ref["weight_per_step_s_inv"]
    force, hits, _ = map(np.asarray, zip(*samples))
    return force, hits, frequency*dt*2000/weight


def welch(a, b):
    """AMPS minus SPARTA on independent trajectories of unequal variance."""
    va, vb = np.var(a, ddof=1)/len(a), np.var(b, ddof=1)/len(b)
    se = math.sqrt(va+vb)
    require(0 < se < math.inf, "Degenerate cross-code comparison")
    df = (va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    half = t.ppf(0.975, df)*se
    delta = float(a.mean()-b.mean())
    return dict(mean=delta, se=se, low95=delta-half, high95=delta+half, df=df)


def plot(destination, result):
    """Compare measured deviations and their count and impulse contributions."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    for ax, heading, fields, labels in [
            (axes[0], "Force minus analytical solution", [(k, "residual_N") for k in LABELS],
             ("X", "Y", "Z", "Drag")),
            (axes[1], "Contributions to drag difference",
             [("drag", k) for k in ("count_term_N", "impulse_term_N", "residual_N")],
             ("Impact count", "Impulse per hit", "Total"))]:
        ax.axvline(0, color="#566273", lw=1)
        for code, offset, color, symbol in [
                ("AMPS", .095, "#136686", "o"), ("SPARTA", -.095, "#b85119", "s")]:
            values = [result[code][name][field] for name, field in fields]
            ax.errorbar([e["mean"]*1e6 for e in values], offset-np.arange(len(fields)),
                        xerr=[(e["high95"]-e["mean"])*1e6 for e in values],
                        fmt=symbol, color=color, capsize=4, label=code)
        ax.set_yticks(-np.arange(len(labels)))
        ax.set_yticklabels(labels)
        ax.set_ylim(.45-len(labels), .5)
        ax.set_xlabel("Difference (µN)")
        ax.set_title(heading, fontsize=11, fontweight="bold", loc="left", pad=10)
        for side in ("right", "top"):
            ax.spines[side].set_visible(False)
        ax.grid(axis="x", color="#dce3ea", lw=0.6)
        ax.set_axisbelow(True)
    fig.subplots_adjust(left=.068, right=.975, top=.77, bottom=.24, wspace=.5)
    fig.text(.045, .92, "Oxygen slab at speed ratio 10 and 45° incidence", fontsize=14,
             fontweight="bold")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper right", frameon=False, ncol=2)
    fig.text(.045, .035, "Each solver used 512 trajectories. Bars show pointwise 95% Student intervals. "
             "Drag is projected along the gas velocity.", fontsize=9)
    for ext in ("png", "pdf"):
        fig.savefig(destination/("force-differences."+ext), dpi=180)
    plt.close(fig)


def report(out, destination=None, expected=AMPS_SHA):
    """Audit available jobs on request. Never estimate a partial ensemble."""
    common.check(out/"plan.json", expected)
    plan = runs.verify(out)
    for name, sha in plan["state"]["file_sha256"].items():
        common.check(Path(name), sha)
    ref = runs.theory(plan["state"], plan["configuration"])
    require(ref == plan["reference"], "Analytical reference changed")
    original = common.load(runs.BASE/runs.CASE/"PT/plots/force.json")
    u = np.asarray(plan["state"]["velocity"])
    unit = u/np.linalg.norm(u)
    jobs = plan["jobs"]
    complete = [name for name in jobs if (out/name/"receipt.json").is_file()]
    if destination is not None:
        require(len(complete) == runs.REPLICATES, "All trajectory receipts are required")
    raw = [amps_sample(out, name, jobs[name], plan, expected, original, unit) for name in complete]
    if destination is None:
        print("AMPS complete trajectories audited", len(raw), "of", runs.REPLICATES)
        return
    amps, ah, drift, noise = map(np.asarray, zip(*raw))
    sp, sh, sp_count = sparta_sample(plan, unit)
    reference = np.r_[ref["expected_force_N"], ref["expected_drag_N"]]
    amps_count = sum(plan["windows"][6:])*ref["expected_hits_per_move"]
    result = dict(status="DIAGNOSTIC", amps_plan_sha256=expected, sparta_plan_sha256=REPEAT_SHA,
                  reference_N=dict(zip(LABELS, reference)), AMPS_minus_SPARTA_N={},
                  first_minus_last_AMPS_N={}, predicted_AMPS_SE_N=ref["expected_SE_N"],
                  internal_AMPS_SE_N=np.linalg.norm(noise)/len(noise),
                  observed_to_Poisson_drag_variance=float(np.var(amps[:, 3], ddof=1)
                                                         /(len(amps)*ref["expected_SE_N"]**2)))
    rows = []
    for code, f, h, h0, roster in (("AMPS", amps, ah, amps_count, runs.ROSTER),
                                  ("SPARTA", sp, sh, sp_count, sparta.REPLICATION)):
        require(f.shape == (runs.REPLICATES, 4) and np.isfinite(f).all() and
                (h > 0).all() and len(set(roster)) == len(f), "Invalid ensemble")
        group = dict(expected_hits=h0, hits=estimates(h), total_hits=int(h.sum()), seeds=len(f))
        for k, name in enumerate(LABELS):
            group[name] = decompose(f[:, k], h, reference[k], h0)
        result[code] = group
        rows.extend([code, seed, int(count), *force] for seed, count, force in zip(roster, h, f))
    for k, name in enumerate(LABELS):
        result["AMPS_minus_SPARTA_N"][name] = welch(amps[:, k], sp[:, k])
        result["first_minus_last_AMPS_N"][name] = estimates(drift[:, k])
    destination.mkdir(parents=True)
    with (destination/"trajectories.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["solver", "seed", "hits", "X_N", "Y_N", "Z_N", "drag_N"])
        writer.writerows(rows)
    result["trajectories_sha256"] = common.digest(destination/"trajectories.csv")
    common.save(destination/"comparison.json", result)
    plot(destination, result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("campaign", type=Path)
    cli.add_argument("--expected-plan", default=AMPS_SHA)
    cli.add_argument("--destination", type=Path, help="Absent for audit only. Use a new directory.")
    args = cli.parse_args()
    report(args.campaign.resolve(), args.destination, args.expected_plan)
