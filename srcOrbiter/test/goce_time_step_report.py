"""Compare the four verified GOCE force cohorts at matched physical exposure."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.stats import t

import goce_common_force as common
import goce_common_force_report as reader
import goce_sparta_half_step as sparta


def read_cohort(path, jobs, prefix="F_"):
    """Average the three windows within a trajectory before comparisons."""
    with path.open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["job"] in jobs]
    reader.require(len(rows) == 3*len(jobs), f"Wrong cohort size in {path}")
    samples, hits = [], 0
    for name, job in sorted(jobs.items()):
        records = sorted((r for r in rows if r["job"] == name), key=lambda r: int(r["window"]))
        reader.require([int(r["window"]) for r in records] == [1, 2, 3]
                       and all(int(r["seed"]) == job["seed"] for r in records),
                       f"Wrong seed or window in {name}")
        values = np.array([[float(r[f"{prefix}{k}_N"]) for k in reader.LABELS] for r in records])
        counts = [int(r["hits"]) for r in records]
        reader.require(np.isfinite(values).all() and min(counts) > 0, "Invalid force window")
        hits += sum(counts)
        samples.append(values.mean(axis=0))
    return np.array(samples), hits


def contrast(cohorts, terms):
    """Welch–Satterthwaite uncertainty for independent cohort means."""
    delta = np.zeros(4)
    variances = []
    for group, coefficient in terms:
        values = cohorts[group]
        reader.require(values.shape == (8, 4), "Incomplete trajectory cohort")
        delta += coefficient*values.mean(axis=0)
        variances.append(coefficient**2*np.var(values, axis=0, ddof=1)/len(values))
    var = np.array(variances)
    total = var.sum(axis=0)
    reader.require(np.all(total > 0), "Undefined contrast variance")
    se = np.sqrt(total)
    df = total**2/(var**2/7).sum(axis=0)
    half = t.ppf(.975, df)*se
    return dict(delta_N=delta, se_N=se, low95_N=delta-half, high95_N=delta+half,
                standardized=delta/se, welch_df=df)


def fine(root, digest, coarse, code):
    common.check(root/"plan.json", digest)
    p = common.load(root/"plan.json")
    key = "coarse_plan_sha256" if code == "amps" else "previous_plan_sha256"
    reader.require(p[key] == sparta.COARSE_SHA, "Changed coarse reference")
    state = coarse["state"]
    dt = state["dt_s"]/2
    required = dict(state, dt_s=dt) if code == "amps" else state
    reader.require(p["state"] == required and (code == "amps" or p["dt_s"] == dt)
                   and p["burn_moves"] == 2*coarse["burn_moves"]
                   and p["window_moves"] == 2*coarse["window_moves"]
                   and p["windows"] == coarse["windows"], "Unmatched physical state or exposure")
    result = common.load(root/"report/summary.json")
    status = "NATIVE_AUDIT_PASS" if code == "amps" else "COMPLETE"
    reader.require(result["status"] == status and result["plan_sha256"] == digest,
                   "Fine native readback required")
    for name, spec in p["jobs"].items():
        case = root/name
        common.verify_job(case, spec, digest)
        registered = (result["native"][name]["receipt_sha256"] if code == "amps"
                      else result["receipts"][name])
        common.check(case/"receipt.json", registered)
    windows = root/"report/windows.csv"
    common.check(windows, result["windows_sha256"])
    return p, windows


def figure(path, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 4, sharex=True, sharey=True, figsize=(11, 3.8))
    labels = ("AMPS fine − coarse", "SPARTA fine − coarse", "AMPS − SPARTA at half step",
              "Difference between refinements")
    colors = ("#156082", "#9c471b", "#315d38", "#555d77")
    for key, ax in zip(reader.LABELS, axes):
        ax.axvline(0, color="0.5", lw=1)
        for n, (row, color) in enumerate(zip((d for d in rows if d["quantity"] == key), colors)):
            x = row["delta_N"]*1e6
            dx = (row["high95_N"]-row["delta_N"])*1e6
            ax.errorbar(x, n, xerr=dx, fmt="o", capsize=3, color=color)
        ax.set_title("Drag" if key == "drag" else key)
        ax.set_xlabel("Force difference (µN)")
        ax.set_yticks(range(4))
        ax.set_yticklabels(labels)
        ax.set_ylim(3.5, -.5)
        ax.grid(axis="x", color="0.9")
    fig.suptitle("GOCE at speed ratio 10 with matched physical exposure", y=.97)
    fig.text(.5, .035, "Eight trajectories per solver and step   •   Pointwise 95% intervals",
             ha="center", fontsize=9)
    fig.subplots_adjust(left=.225, right=.985, top=.83, bottom=.19, wspace=.12)
    fig.savefig(path/"time-step-contrasts.png", dpi=180)
    fig.savefig(path/"time-step-contrasts.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def compare(amps_root, amps_sha, sparta_root, sparta_sha, dest):
    baseline, coarse = sparta.baseline()
    fine_a, a_csv = fine(amps_root, amps_sha, baseline, "amps")
    fine_s, s_csv = fine(sparta_root, sparta_sha, baseline, "sparta")
    coarse_csv = sparta.COARSE/"report/windows.csv"
    seed_ids = [j["seed"] for p in (baseline, fine_a, fine_s) for j in p["jobs"].values()]
    reader.require(len(seed_ids) == len(set(seed_ids)) == 32, "Reused trajectory seed")
    cohorts, hit_totals = {}, {}
    for group, data in (
            ("amps_coarse", (coarse_csv, {n: j for n, j in baseline["jobs"].items()
                                         if j["engine"] == "amps"})),
            ("sparta_coarse", (coarse_csv, {n: j for n, j in baseline["jobs"].items()
                                           if j["engine"] == "sparta"})),
            ("amps_fine", (a_csv, fine_a["jobs"])),
            ("sparta_fine", (s_csv, fine_s["jobs"], ""))):
        # The coarse table holds both engines. Filter only the registered
        # job names before checking the size of either cohort.
        cohorts[group], hit_totals[group] = read_cohort(*data)
    rows = []
    limits = baseline["combined_se_limits"]
    for tag, terms in (
        ("amps_fine_minus_coarse", (("amps_fine", 1), ("amps_coarse", -1))),
        ("sparta_fine_minus_coarse", (("sparta_fine", 1), ("sparta_coarse", -1))),
        ("fine_amps_minus_sparta", (("amps_fine", 1), ("sparta_fine", -1))),
        ("refinement_interaction", (("amps_fine", 1), ("amps_coarse", -1),
                                    ("sparta_fine", -1), ("sparta_coarse", 1)))):
        result = contrast(cohorts, terms)
        for i, key in enumerate(reader.LABELS):
            fields = {k: float(v[i]) for k, v in result.items()}
            limit = None if tag == "refinement_interaction" else limits[i]
            passed = None if limit is None else abs(fields["standardized"]) <= limit
            rows.append(dict(contrast=tag, quantity=key, **fields, limit=limit, passed=passed))
    means = {k: {stat: val.tolist() for stat, val in reader.summarize(v).items()}
             for k, v in cohorts.items()}
    dest.mkdir(parents=True)
    reader.csv_table(dest/"contrasts.csv", rows)
    reader.csv_table(dest/"trajectories.csv", [
        dict(cohort=k, trajectory=i+1, **{q+"_N": f for q, f in zip(reader.LABELS, vals)})
        for k, group in cohorts.items() for i, vals in enumerate(group)])
    figure(dest, rows)
    common.save(dest/"report.json", dict(
        numerical_screens="PASS" if not any(r["passed"] is False for r in rows) else "FAIL",
        coarse_plan_sha256=sparta.COARSE_SHA, amps_fine_plan_sha256=amps_sha,
        sparta_fine_plan_sha256=sparta_sha, coarse_source_windows_sha256=coarse["artifact_sha256"]["windows.csv"],
        readback_windows_sha256={k: common.digest(path) for k, path in
                                (("amps_fine", a_csv), ("sparta_fine", s_csv))},
        state=baseline["state"], means_N=means, quantities=reader.LABELS, hits=hit_totals,
        contrasts=rows, analysis_sha256=common.digest(Path(__file__)),
        artifacts={p.name: common.digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("amps", type=Path)
    cli.add_argument("sparta", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--amps-sha256", required=True)
    cli.add_argument("--sparta-sha256", required=True)
    args = cli.parse_args()
    compare(args.amps.resolve(), args.amps_sha256, args.sparta.resolve(),
            args.sparta_sha256, args.report.resolve())
