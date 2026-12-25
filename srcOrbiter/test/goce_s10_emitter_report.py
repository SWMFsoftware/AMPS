"""Audit and analyze the sealed factorial emitter experiment."""

import argparse
from collections import defaultdict
import csv
import hashlib
import itertools
import math
from pathlib import Path
import re

import numpy as np
from scipy.stats import t

import goce_common_force as common
import goce_s10_emitter as probe
import goce_sparta_slab as slab


LABELS = ("X", "Y", "Z")


def analytic_target(state):
    """Exact X-high inlet moments for SPARTA's flux tilt and clipped support."""
    velocity = np.asarray(state["velocity"], float)
    thermal = math.sqrt(2*slab.slab.KB*state["gas_temperature_k"]/state["mass_kg"])
    s = -velocity[0]/thermal
    if s <= 3:
        raise ValueError("Expected inward X-high drift beyond the proposal cutoff")
    # On [-3,3] the inward rate is proportional to (s+b) exp(-b^2).
    # Its first moment is even after integrating away the s*b term.
    g0 = math.erf(3)*math.sqrt(math.pi)
    g2 = g0/2-3*math.exp(-9)
    beta_mean = g2/(s*g0)
    beta_mode = (math.sqrt(s*s+2)-s)/2
    envelope = (s+beta_mode)*math.exp(-beta_mode**2)
    expected = velocity.copy()
    expected[0] -= thermal*beta_mean
    return expected, s*g0/(6*envelope)


def summary(x, clusters=None):
    x = np.asarray(x, float)
    if len(x) < 2 or not np.isfinite(x).all():
        raise ValueError("A finite independent ensemble is required")
    mean, sd = float(np.mean(x)), float(np.std(x, ddof=1))
    clusters = [[i] for i in range(len(x))] if clusters is None else clusters
    if len(clusters) < 2 or sorted(i for c in clusters for i in c) != list(range(len(x))):
        raise ValueError("Bad dependence partition")
    # Keep the registered per-deck point estimate. Sum score residuals
    # within each dependency group before estimating the uncertainty.
    # For independent singleton groups this is the ordinary Student SE.
    blocks = np.array([sum(x[i]-mean for i in c) for c in clusters])
    df = len(clusters)-1
    se = float(np.sqrt(np.dot(blocks, blocks)*len(clusters)/df)/len(x))
    half = float(t.ppf(.975, df))*se
    # Under role permutation, the unchanged X samples give a genuine
    # exact-zero contrast. Preserve it without dividing zero by zero.
    p = float(2*t.sf(abs(mean/se), df)) if se > 0 else (1.0 if mean == 0 else 0.0)
    return dict(n=len(x), independent_clusters=len(clusters), mean=mean, sd=sd, se=se,
                pointwise_low95=mean-half,
                pointwise_high95=mean+half, p=p)


def holm(probabilities):
    n = len(probabilities)
    ordered = sorted(range(n), key=probabilities.__getitem__)
    adjusted = [0.0]*n
    maximum = 0.0
    for k, i in enumerate(ordered):
        p = probabilities[i]
        if not 0 <= p <= 1:
            raise ValueError("Invalid p-value")
        maximum = max(maximum, min(1.0, (n-k)*p))
        adjusted[i] = maximum
    return adjusted


def trial(path, base, base_deck, design, init, mode):
    receipt = common.load(path/"receipt.json")
    for name, sha in receipt.items():
        common.check(path/name, sha)
    for name in ("gas.species", "surface.sparta"):
        common.check(path/name, base[name])
    expected_deck, replacements = re.subn(
        r"^seed \d+$", f"seed {design['deck_seed']}", base_deck, flags=re.M)
    if replacements != 1 or (path/"slab.in").read_text() != expected_deck:
        raise ValueError(f"Wrong physical input deck: {path}")
    tab, scalar, seed, setting, fast = probe.checked_tally(path/"inlet.txt")
    native_integer = max(int(scalar*2147483647), 1)
    wanted = native_integer if init == probe.INITIALIZATIONS[0] else design["independent_integer"]
    if seed != wanted or setting != mode or not fast:
        raise ValueError(f"Run differs from registered controls: {path}")
    n = int(tab[0, 0])
    sum_v = tab[0, 3:6]
    av = sum_v/n
    variance = tab[0, 6:9]/n-av**2
    # Use both endpoint means for the successive accepted pairs. These
    # are descriptive within-stream correlations and do not act as SEs.
    cov = tab[0, 9:12]/(n-1)-(sum_v-tab[0, 12:15])*(sum_v-tab[0, 15:18])/(n-1)**2
    lag = cov/variance
    if not np.isfinite(lag).all() or np.any(np.abs(lag) > 1):
        raise ValueError(f"Invalid successive velocity covariance: {path}")
    return dict(n=n, native_integer=native_integer, seed=seed,
                starting_state=abs(161803398-seed)%1000000000,
                proposals=int(tab[0, 1]), first=int(tab[0, 2]), mean=av, lag=lag,
                first_mean=tab[1, 3:6]/tab[1, 0], later_mean=tab[2, 3:6]/tab[2, 0],
                inlet_sha256=receipt["inlet.txt"],
                tally_data_sha256=hashlib.sha256((path/"inlet.txt").read_bytes().partition(b"\n")[2]).hexdigest())


def alias_clusters(data):
    """Join paired-deck identifiers that share a true generator state."""
    by_state = defaultdict(list)
    for source in probe.INITIALIZATIONS:
        for i, d in enumerate(data[source, probe.ORDERS[0]]):
            by_state[d["starting_state"]].append((source, i, d["seed"]))
    n = len(data[probe.INITIALIZATIONS[0], probe.ORDERS[0]])
    parents = list(range(n))

    def root(i):
        while parents[i] != i:
            i = parents[i]
        return i

    aliases = []
    for state, rows in by_state.items():
        if len(rows) < 2:
            continue
        for order in probe.ORDERS:
            digests = {data[source, order][i]["tally_data_sha256"] for source, i, _ in rows}
            if len(digests) != 1:
                raise ValueError(f"Equal emitter states do not reproduce numerical tallies in {order}")
        for _, i, _ in rows[1:]:
            parents[root(i)] = root(rows[0][1])
        aliases.append(dict(starting_state=state, members=[
            dict(initialization=source, trial=i+1, reset_integer=seed) for source, i, seed in rows]))
    groups = defaultdict(list)
    for i in range(n):
        groups[root(i)].append(i)
    return list(groups.values()), aliases


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def draw(dest, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(11, 4), sharey=True)
    arms = list(itertools.product(probe.INITIALIZATIONS, probe.ORDERS))
    labels = [f"{s.replace('_init', '')}, {m.replace('_', ' ')}" for s, m in arms]
    sub = [row for row in rows if row["contrast"] == "to_analytic"]
    for j, (axis, component) in enumerate(zip(axes, LABELS)):
        axis.axvline(0, color="0.45", lw=1)
        for i, (source, order) in enumerate(arms):
            r, = [v for v in sub if (v["initialization"], v["order"], v["component"])
                  == (source, order, component)]
            axis.errorbar(r["mean"], i, xerr=[[r["mean"]-r["pointwise_low95"]],
                                              [r["pointwise_high95"]-r["mean"]]],
                          marker="o", color=("tab:blue", "tab:orange")[i//4], capsize=3)
        axis.set_xlabel(f"{component} velocity offset (m/s)")
        axis.set_yticks(np.arange(len(labels)))
        axis.set_yticklabels(labels)
        if j > 0:
            axis.tick_params(labelleft=False)
    axes[0].invert_yaxis()
    fig.tight_layout()
    fig.savefig(dest/"inlet-factorial.png", dpi=300)
    fig.savefig(dest/"inlet-factorial.eps")
    plt.close(fig)


def report(out, dest):
    plan, plan_sha = probe.verified_plan(out)
    finished = common.load(out/"finished.json")
    roster = plan["roster"]
    expected_n = len(probe.INITIALIZATIONS)*len(probe.ORDERS)*len(roster)
    if finished["plan_sha256"] != plan_sha or finished["jobs"] != expected_n:
        raise ValueError("Full factorial has not completed")
    means, data_by_arm = {}, {}
    raw, conditions, contrast = [], [], []
    expected, acceptance = analytic_target(plan["physical_inputs"])
    base_deck = (out/"slab.in").read_text()
    for source in probe.INITIALIZATIONS:
        x_from_native_order = None
        for mode, order in enumerate(probe.ORDERS):
            data = [trial(out/source/order/f"trial-{i+1:04d}", plan["input_sha256"], base_deck,
                          seeds, source, mode)
                    for i, seeds in enumerate(roster)]
            data_by_arm[source, order] = data
            values = np.array([d["mean"] for d in data])
            means[source, order] = values
            if mode == 0:
                x_from_native_order = [(d["n"], d["proposals"], d["first"], d["mean"][0]) for d in data]
            elif mode == 1:
                # A tangent-only role exchange consumes the same two draws
                # and cannot affect X, proposals, or inversion count.
                if [(d["n"], d["proposals"], d["first"], d["mean"][0]) for d in data] != x_from_native_order:
                    raise ValueError("Tangent-only role exchange changed the X or rejection ledger")
            for i, (d, spec) in enumerate(zip(data, roster), 1):
                raw.append(dict(initialization=source, order=order, trial=i,
                                deck_seed=spec["deck_seed"], **{
                                    k: d[k] for k in ("n", "proposals", "first", "seed", "native_integer",
                                                      "starting_state", "inlet_sha256", "tally_data_sha256")},
                                **{f"{key}_{axis}": d[key][j] for key in ("mean", "lag", "first_mean", "later_mean")
                                   for j, axis in enumerate(LABELS)}))
    clusters, aliases = alias_clusters(data_by_arm)
    for (source, order), data in data_by_arm.items():
        values = means[source, order]
        for j, axis in enumerate(LABELS):
            contrast.append(dict(contrast="to_analytic", initialization=source, order=order,
                                 component=axis, **summary(values[:, j]-expected[j], clusters)))
        count = sum(d["n"] for d in data)
        conditions.append(dict(
            initialization=source, order=order, samples=count,
            accepted_on_first=sum(d["first"] for d in data)/count,
            overall_acceptance=count/sum(d["proposals"] for d in data),
            first_minus_later=[summary([d["first_mean"][i]-d["later_mean"][i] for d in data], clusters)
                               for i in range(3)],
            successive_velocity_correlation=[summary([d["lag"][i] for d in data], clusters)
                                             for i in range(3)]))
    for source in probe.INITIALIZATIONS:
        for order in probe.ORDERS[1:]:
            difference = means[source, order]-means[source, probe.ORDERS[0]]
            for i, axis in enumerate(LABELS):
                contrast.append(dict(contrast="order_minus_native", initialization=source,
                                     order=order, component=axis, **summary(difference[:, i], clusters)))
    for order in probe.ORDERS:
        difference = means[probe.INITIALIZATIONS[1], order]-means[probe.INITIALIZATIONS[0], order]
        for i, axis in enumerate(LABELS):
            contrast.append(dict(contrast="independent_minus_native_init",
                                 initialization="both", order=order, component=axis,
                                 **summary(difference[:, i], clusters)))
    for row, adjusted in zip(contrast, holm([row["p"] for row in contrast])):
        row.update(holm_p=adjusted, family_significant=adjusted <= .05)
    dest.mkdir(parents=True)
    write_csv(dest/"seed-velocities.csv", raw)
    write_csv(dest/"paired-contrasts.csv", contrast)
    draw(dest, contrast)
    common.save(dest/"report.json", dict(
        analytical_velocity_m_s=expected.tolist(), analytical_proposal_acceptance=acceptance,
        trials=expected_n, plan_sha256=plan_sha, seeds_per_arm=len(roster),
        analysis_sha256=common.digest(Path(__file__)), independent_clusters=len(clusters),
        audited_starting_state_aliases=aliases,
        uncertainty="Registered arithmetic means. Cluster residual sums join deck identifiers "
                    "sharing an exact emitter starting state across any paired arm. "
                    "Use Student quantiles with cluster count minus one degrees of freedom.",
        significance_family="54 tests, Holm familywise alpha 0.05. Zero X under the exact role "
                            "swap is retained with p=1. Within-particle diagnostics are descriptive.",
        rejection_and_serial_diagnostics=conditions, contrasts=contrast,
        files={p.name: common.digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    report(args.archive.resolve(), args.destination.resolve())
