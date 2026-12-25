"""Compare two engines on the private SPARTA X-high insertion diagnostic.

All positions, times and velocities are sampled by the pinned one-pass
emitter. The statistical unit is a complete trajectory, never a particle.
This follow-up cannot certify the earlier four-run transport comparison.
"""

import argparse
from collections import defaultdict
from pathlib import Path
import re

import numpy as np

import goce_common_force as common
import goce_s10_emitter as probe
import goce_s10_emitter_report as stats
import goce_s10_rng_control as control
from goce_s10_seed_audit import EMITTER, EMITTER_SHA, key


ENGINES = ("RanKnuth", "mt19937_64")


def verify_pairs(out, original):
    """Repeat the four transport checks from the actual run files.

    The accelerated path discards particles after all emitter calls.
    With transport enabled the wall should register real hits. Every
    upstream moment and count must survive this intervention exactly.
    """
    for mode in range(len(probe.ORDERS)):
        spec = original["validation"][mode]
        expected = re.sub(r"^seed \d+$", f"seed {spec['seed']}",
                          (EMITTER/"slab.in").read_text(), flags=re.M)
        pair = []
        for fast in (False, True):
            path = out/"validation"/f"{mode}-{fast}"
            receipt = common.load(path/"receipt.json")
            for name, digest in receipt.items():
                common.check(path/name, digest)
            for name in ("gas.species", "surface.sparta"):
                common.check(path/name, original["input_sha256"][name])
            if (path/"slab.in").read_text() != expected:
                raise ValueError(f"Validation deck mismatch at {path}")
            tab, scalar, seed, order, is_fast = probe.checked_tally(path/"inlet.txt")
            if (order, is_fast, seed) != (mode, fast, max(int(scalar*2147483647), 1)):
                raise ValueError(f"Unexpected run controls at {path}")
            blocks = np.loadtxt(path/"force-blocks.out")
            if (blocks.shape != (6, 5) or not np.isfinite(blocks).all()
                    or not np.array_equal(blocks[:, 0], np.arange(800, 2801, 400))
                    or (fast and np.any(blocks[:, 1:] != 0))
                    or (not fast and np.any(blocks[1:, 4] <= 0))):
                raise ValueError(f"Unexpected surface counts at {path}")
            pair.append((seed, tab))
        if pair[0][0] != pair[1][0] or not np.array_equal(pair[0][1], pair[1][1]):
            raise ValueError("Inlet statistics changed when transport was disabled")


def collect(out, original, acceptance):
    """Check scalar identities across engines and the tangent-swap invariant."""
    roster = original["roster"]
    base = (EMITTER/"slab.in").read_text()
    means, counts, groups = {}, {}, defaultdict(list)
    rejection = []
    seeds = None
    for engine, directory in zip(ENGINES, (EMITTER/"native_init", out)):
        for mode, order in enumerate(probe.ORDERS):
            data = [stats.trial(directory/order/f"trial-{i:04d}", original["input_sha256"],
                                base, design, "native_init", mode)
                    for i, design in enumerate(roster, 1)]
            integers = [d["seed"] for d in data]
            if seeds is None:
                seeds = integers
                if len(set(seeds)) != len(roster):
                    raise ValueError("The alternate engine reuses an initialization")
                # The native generator reduces its initial integer before
                # initializing its state. Two different integers can alias.
                # Cluster the entire paired design on this shared state.
                for i, value in enumerate(seeds):
                    groups[key(value)].append(i)
            elif integers != seeds:
                raise ValueError("Emitter reset integers differ across conditions")
            for indices in groups.values():
                if len(indices) > 1:
                    digests = {data[i]["tally_data_sha256"] for i in indices}
                    if len(digests) != (1 if engine == ENGINES[0] else len(indices)):
                        raise ValueError("Unexpected tally identity in a shared-state group")
            ledger = [(d["n"], d["proposals"], d["first"], d["mean"][0]) for d in data]
            if mode == 0:
                usual = ledger
            if order == "swap_tangent" and ledger != usual:
                raise ValueError("Changing tangent roles changed the normal draw ledger")
            means[engine, order] = np.asarray([d["mean"] for d in data])
            counts[engine, order] = sum(d["n"] for d in data)
            # Descriptive checks only. Under independent proposals the
            # first attempt succeeds with probability p and it takes
            # 1/p proposals on average. Conditional on acceptance, the
            # velocity mean should be independent of attempt number.
            # Keep the same weighting over trajectories for all checks.
            diagnostics = {
                "first_accept_fraction_minus_p": [d["first"]/d["n"]-acceptance for d in data],
                "attempts_per_accept_minus_inv_p": [
                    d["proposals"]/d["n"]-1/acceptance for d in data]}
            for i, axis in enumerate(stats.LABELS):
                diagnostics[f"first_minus_later_{axis}_m_s"] = [
                    d["first_mean"][i]-d["later_mean"][i] for d in data]
            for label, values in diagnostics.items():
                metric = stats.summary(values, list(groups.values()))
                rejection.append(dict(engine=engine, order=order, diagnostic=label,
                                      mean=metric["mean"], se=metric["se"]))
    return means, counts, list(groups.values()), rejection


def contrasts(means, target, groups):
    """Take differences within each seed before estimating uncertainty.

    The interaction compares changes across draw schedules. A difference
    between two significance classifications alone cannot establish this.
    Keep the two structural zeros in the prespecified Holm family.
    """
    rows = []

    def append(label, order, values):
        for i, component in enumerate(stats.LABELS):
            rows.append(dict(contrast=label, order=order, component=component,
                             **stats.summary(values[:, i], groups)))

    native, mt = ENGINES
    baseline = probe.ORDERS[0]
    for order in probe.ORDERS:
        append("mt_minus_analytic", order, means[mt, order]-target)
        append("native_minus_mt", order, means[native, order]-means[mt, order])
        if order != baseline:
            a = means[native, order]-means[native, baseline]
            b = means[mt, order]-means[mt, baseline]
            append("mt_schedule_change", order, b)
            append("schedule_interaction", order, a-b)
    if len(rows) != 42:
        raise ValueError("Design differs from the registered 42 comparisons")
    for row, adjusted in zip(rows, stats.holm([r["p"] for r in rows])):
        row.update(holm_p=adjusted, family_significant=adjusted <= .05)
    return rows


def plot(destination, offsets):
    """Use identical horizontal scales and pointwise intervals on all axes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.2), sharex=True, sharey=True)
    labels = ("Original order", "Swap angle and radius", "Extra draw per particle",
              "Draw acceptance first")
    for axis, component in zip(axes, stats.LABELS):
        axis.axvline(0, color="0.45", linewidth=1)
        axis.grid(axis="x", linewidth=.5, color="0.88")
        axis.set_axisbelow(True)
        for engine, step, color, marker in zip(ENGINES, (-.14, .14), ("#ab491a", "#12658e"), "os"):
            data = [r for r in offsets if r["engine"] == engine and r["component"] == component]
            axis.errorbar([r["mean"] for r in data], np.arange(4)+step,
                          xerr=[r["pointwise_high95"]-r["mean"] for r in data],
                          label=engine, color=color, fmt=marker, capsize=3, markersize=5)
        axis.set_xlabel(f"{component} velocity residual (m/s)")
        axis.set_yticks(np.arange(4))
        axis.set_yticklabels(labels)
        axis.set_ylim(3.5, -.5)
    fig.suptitle("SPARTA inlet velocities relative to the flux-weighted distribution at S = 10")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2,
               bbox_to_anchor=(.5, .93), frameon=False)
    fig.text(.5, .02, "X-high face   •   512 decks per condition   •   Pointwise 95% intervals",
             ha="center")
    fig.tight_layout(rect=(0, .06, 1, .85))
    fig.savefig(destination/"inlet-engines.png", dpi=180)
    fig.savefig(destination/"inlet-engines.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def report(out, destination, expected_plan):
    common.check(EMITTER/"plan.json", EMITTER_SHA)
    common.check(out/"plan.json", expected_plan)
    original, _ = probe.verified_plan(EMITTER)
    plan, sha = probe.verified_plan(out)
    if (plan["source_sha256"] != EMITTER_SHA or plan["roster"] != original["roster"]
            or len(plan["roster"]) != 512 or plan["design"] != control.DESIGN
            or plan["draw_order"] != list(probe.ORDERS)):
        raise ValueError("Unexpected design")
    for path, count, digest in ((EMITTER, 4096, EMITTER_SHA), (out, 2048, sha)):
        done = common.load(path/"finished.json")
        if done["jobs"] != count or done["plan_sha256"] != digest:
            raise ValueError(f"Incomplete campaign at {path}")
    verify_pairs(out, original)
    target, acceptance = stats.analytic_target(original["physical_inputs"])
    means, counts, groups, rejection = collect(out, original, acceptance)
    rows = contrasts(means, target, groups)
    offsets = [dict(engine=engine, order=order, component=axis, samples=counts[engine, order],
                    **stats.summary(values[:, i]-target[i], groups))
               for (engine, order), values in means.items() for i, axis in enumerate(stats.LABELS)]
    destination.mkdir(parents=True)
    stats.write_csv(destination/"contrasts.csv", rows)
    stats.write_csv(destination/"offsets.csv", offsets)
    stats.write_csv(destination/"rejection-descriptive.csv", rejection)
    plot(destination, offsets)
    common.save(destination/"report.json", dict(
        native_plan_sha256=EMITTER_SHA, control_plan_sha256=sha, design=plan["design"],
        analysis={p.name: common.digest(p) for p in map(Path, (__file__, stats.__file__,
                  probe.__file__, control.__file__, common.__file__))},
        control_insertions=sum(n for (engine, _), n in counts.items() if engine == ENGINES[1]),
        paired_decks=len(plan["roster"]), clusters=len(groups), verified_transport_pairs=4,
        analytical_acceptance=acceptance, descriptive_only=rejection,
        analytic_velocity_m_s=target.tolist(), offsets_m_s=offsets, contrasts_m_s=rows,
        files={p.name: common.digest(p) for p in destination.iterdir()}))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("destination", type=Path)
    cli.add_argument("--expected-plan", required=True)
    args = cli.parse_args()
    report(args.archive.resolve(), args.destination.resolve(), args.expected_plan)
