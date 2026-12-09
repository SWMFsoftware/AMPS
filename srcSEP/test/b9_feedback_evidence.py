"""Reduce B9 development artifacts into precision, bias, and refusal receipts."""

import argparse
from collections import defaultdict
from functools import partial
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm, t

from b11_benchmark_contract import digest
from b11_conditional_replay import shell_chain
from b11_frozen_shadow import key_state, simulate_frozen
from run_b9_feedback_qualification import BRANCHES, SIGNS, publish, read_trial
from run_b11_legacy_benchmark import grid, native_particles, read_contract, records, shape

# The B11 contract loader adds the physical reference directory to the path.
from b9_batch_reference import Panel, advance, effective_times, integrated_mean, split_harmonic_history
from b9_refusal_bounds import integrated_bound, resolved_bound
from b11_legacy_benchmark_reference import initial_power, solve


ARMS = ("live", "frozen")
REFUSAL_LIMIT = .01
REFUSAL_FAMILY_ALPHA = .01


def build_chain(deck, bins, integrals, momentum, pitch, resolved, waves):
    """Bind local spectral density to the active magnetic owner in J."""
    if not resolved:
        waves = waves[0] * integrals / integrals.sum()
    chain, work, _ = shell_chain(deck, bins, integrals, momentum, pitch, waves, shape)
    if not resolved:
        work = work.sum(axis=1)[:, None]
    return chain, work


def init_panels(initial, deck, resolved):
    bins, integrals = grid(deck, 128, 32)
    grouped = defaultdict(list)
    for identity, datum in sorted(initial.items()):
        grouped[datum["primed_momentum"]].append((identity, datum["pitch"], datum["weight"]))
    if not grouped:
        raise ValueError("no native initial pitch data")
    panels = []
    for momentum, rows in grouped.items():
        ids, pitches, weight = zip(*rows)
        pitch, state = np.unique(pitches, return_inverse=True)
        weights = np.asarray(weight)
        if not np.isfinite(weights).all() or (weights <= 0).any():
            raise ValueError("invalid represented count in native readback")
        panels.append(Panel(np.array(ids, dtype=np.uint64), state, weights,
                            partial(build_chain, deck, bins, integrals, momentum, pitch, resolved), pitch))
    return panels, integrals/integrals.sum() if resolved else np.ones(1)


def shadow_at(seed_chains, key, seconds):
    """Pathwise shadow and independent mean at a deterministic clock cut."""
    work = 0.
    mismatch = 0
    for panel, chain, potential in seed_chains:
        final = simulate_frozen(chain, panel.state, key_state(key, panel.ids), seconds)
        work += panel.weight @ (potential[final, 0]-potential[panel.state, 0])
        mismatch += np.count_nonzero(final != panel.state)
    return float(work), integrated_mean(seed_chains, seconds), int(mismatch)


def native_work(directory, row, steps):
    """Use signed interval work with an independently decoded final anchor."""
    path = directory/row["check"]/"report/B11N01/replicate-0/b9-native-rank-0.csv"
    ledger = records(path)
    if [int(item["interval"]) for item in ledger] != list(range(steps)):
        raise ValueError("pilot ledger misses a declared host cut")
    work = np.cumsum([float(item["particle_change_total_j"]) for item in ledger])
    if not np.isfinite(work).all() or abs(work[-1]-float(row["work"]["work_j"])) > 3e-14:
        raise ArithmeticError("pilot work lacks the independent final anchor")
    return work


def summarize_precision(rows, cuts, alpha=.01, slots=8,
                        utilization=.78, fixed_s=60., preparation_family=8):
    """Fit no variance/count model. Size raw arm agreement separately.

    Each key contributes the four native works at a cut. Shadow subtraction
    is available for directional sizing. It is never used to score an arm.
    """
    groups = defaultdict(list)
    for row in rows:
        groups[row["branch"]].append(row)
    if not groups:
        raise ValueError("precision evidence needs completed joint keys")
    coordinate_alpha = alpha / (4 * len(cuts) * preparation_family)
    result = {}
    wall_s = fixed_s
    for branch, samples in sorted(groups.items()):
        n = len(samples)
        if n < 2:
            raise ValueError("each precision cohort needs two or more independent joint keys")
        if len({row["key"] for row in samples}) != n:
            raise ValueError("duplicate joint key")
        stats = {}
        required = []
        samples.sort(key=lambda row: row["key"])
        for cut in cuts:
            values = [row["cuts"][str(cut)] for row in samples]
            raw = np.array([entry["raw"] for entry in values])
            adj = np.array([entry["adjusted"] for entry in values])
            ref = np.array([entry["reference"] for entry in values])
            if raw.shape != (n, 4) or adj.shape != raw.shape or ref.shape != raw.shape:
                raise ValueError("wrong shape for growth/damping by live/frozen work")
            # The 4x4 even/odd covariance preserves dependence between
            # growth and damping without treating two views of a key as
            # independent observations.
            even_odd = np.c_[(raw[:, :2]+raw[:, 2:])/2, (raw[:, :2]-raw[:, 2:])/2]
            paired = raw[:, ::2]-raw[:, 1::2]
            adjusted = adj[:, ::2]-adj[:, 1::2]
            signal = (ref[:, ::2]-ref[:, 1::2]).mean(axis=0)
            margins = np.repeat(abs(signal)/4, 2)
            sd = raw.std(axis=0, ddof=1)
            sd_upper = sd * math.sqrt((n-1)/chi2.ppf(coordinate_alpha, n-1))
            z = norm.isf(coordinate_alpha/2) + norm.ppf(.9)
            counts = [max(2, math.ceil((z * s / bound)**2)) if bound > 0 else None
                      for s, bound in zip(sd_upper, margins)]
            # The first batch has identical coefficients in both arms.
            # It needs a deterministic common-key check and a separately
            # declared absolute-work tolerance, since δ_ref is zero.
            if cut == 1:
                if np.any(abs(paired) > 3e-14) or np.any(abs(signal) > 3e-14):
                    raise ArithmeticError("first-batch live and frozen paths disagree")
                counts = [None]*4
            else:
                required.extend(counts)
            stats[str(cut)] = dict(raw_mean_j=raw.mean(axis=0).tolist(), raw_sd_j=sd.tolist(),
                                  raw_covariance_j2=np.cov(raw, rowvar=False).tolist(),
                                  adjusted_arm_sd_j=adj.std(axis=0, ddof=1).tolist(),
                                  paired_sd_j=paired.std(axis=0, ddof=1).tolist(),
                                  adjusted_paired_sd_j=adjusted.std(axis=0, ddof=1).tolist(),
                                  even_odd_covariance_j2=np.cov(even_odd, rowvar=False).tolist(),
                                  independent_signal_j=signal.tolist(), margin_j=margins.tolist(),
                                  zero_contrast_control=cut == 1,
                                  optimistic_raw_required_keys=counts,
                                  directional_holdout=fit_directional_control(
                                      [row["key"] for row in samples], paired, paired-adjusted))
        cost = np.array([row["arm_wall_s"] for row in samples])
        key_seconds = float(cost.sum(axis=1).mean())
        limiting = max(required) if None not in required else None
        estimated = limiting * key_seconds / (slots*utilization) if limiting is not None else None
        wall_s = wall_s + estimated if wall_s is not None and estimated is not None else None
        stats.update(joint_keys=n, elapsed_seconds_per_key=key_seconds,
                     projected_one_direction_s=estimated)
        result[str(branch)] = stats
    return dict(projected_integrated_raw_only_wall_s=wall_s,
                status="UNRESOLVED" if wall_s is None else "SIZING_ONLY",
                includes="raw agreement only, zero bias. Full family also requires direction, "
                         "innovation, rejection risk, meshes and linked controls",
                variance_coverage_assumption="normal independent key vectors",
                simultaneous_size_alpha=alpha, preparations=result)


def fit_directional_control(keys, paired, centered_shadow):
    """Hold out whole joint keys while fitting the directional correction.

    The regressors have independently computed zero means. A correction
    controls the contrast only and cannot update either raw arm score.
    """
    if len(keys) < 8:
        return dict(status="UNRESOLVED", reason="need at least four training and four evaluation keys")
    split = len(keys)//2
    design = centered_shadow[:split]
    outcome = paired[:split]
    dx = design-design.mean(axis=0)
    dy = outcome-outcome.mean(axis=0)
    slope = np.divide((dx*dy).sum(axis=0), (dx*dx).sum(axis=0), out=np.zeros(paired.shape[1]),
                      where=(dx*dx).sum(axis=0)>0)
    estimate = paired[split:]-centered_shadow[split:]*slope
    return dict(status="SIZING_ONLY", training_keys=keys[:split], evaluation_keys=keys[split:],
                slope=slope.tolist(), raw_mean_j=paired[split:].mean(axis=0).tolist(),
                raw_sd_j=paired[split:].std(axis=0, ddof=1).tolist(),
                controlled_mean_j=estimate.mean(axis=0).tolist(),
                controlled_sd_j=estimate.std(axis=0, ddof=1).tolist())


def read_campaign(directory):
    manifest = directory/"manifest.json"
    report = json.loads((directory/"results.json").read_text())
    frozen = json.loads(manifest.read_text())
    if report["manifest_sha256"] != digest(manifest):
        raise ValueError("report detached from native manifest")
    expected = set(frozen["keys"])
    rows = [row for row in report["results"] if row["check"] != "B9:observer-layout-identity"]
    if len(rows) != len(expected) or {row["check"] for row in rows} != expected:
        raise ValueError("missing or duplicate native report case")
    if any(row != read_trial(directory/row["check"]) for row in rows):
        raise ValueError("campaign report differs from per-arm receipts")
    return frozen, rows


def pilot_report(directory):
    cfg, cases = read_campaign(directory)
    if cfg["suite"] != "pilot" or any(row["case"]["model"] != "integrated" for row in cases):
        raise ValueError("integrated precision reduction needs an integrated pilot manifest")
    _, deck = read_contract()
    steps = cfg["config"]["host_steps"]
    step = cfg["config"]["host_step_s"]
    cuts = tuple(cut for cut in (1, steps//2, steps) if cut > 0)
    cohorts = defaultdict(dict)
    for row in cases:
        c = row["case"]
        sign, *frozen = c["arm"].split("-")[1:]
        cohorts[c["branch"], c["seed"]][sign, bool(frozen)] = row
    results, incomplete = [], []
    bounds = {}
    for (branch, key), cohort in sorted(cohorts.items()):
        if len(cohort) != 4 or any(row["status"] != "PASS" for row in cohort.values()):
            incomplete.append(dict(branch=branch, key=key,
                                   outcomes={row["check"]:row.get("outcome", row["status"]) for row in cohort.values()}))
            continue
        joint = dict(branch=branch, key=key, cuts={str(c):dict(raw=[], adjusted=[], reference=[])
                                                  for c in cuts}, arm_wall_s=[])
        for sign in SIGNS:
            fixed = cohort[sign, True]
            art = directory/fixed["check"]/"report/B11N01/replicate-0"
            initial = native_particles(art, 1)[0]
            panels, seed = init_panels(initial, deck, False)
            chains = [(panel, *panel.generator(seed)) for panel in panels]
            clocks = effective_times(chains, [step]*steps, seed[0])
            # Development bound is evaluated on every observed initial
            # key. Reusing one observed state as a uniform proof for every
            # future key would leave an unbounded initialization error.
            value = integrated_bound(chains, step*steps, seed[0])
            bounds.setdefault((branch, sign), []).append(value)
            for frozen in (False, True):
                row = cohort[sign, frozen]
                raw = native_work(directory, row, steps)
                joint["arm_wall_s"].append(row["process_wall_s"])
                for cut in cuts:
                    native = float(raw[cut-1])
                    seconds = step*cut if frozen else clocks[cut-1]
                    shadow, expected, _ = shadow_at(chains, key, seconds)
                    if frozen and abs(native-shadow) > 3e-14:
                        raise ArithmeticError("independent frozen keyed trajectory disagrees with native work")
                    entry = joint["cuts"][str(cut)]
                    entry["raw"].append(native)
                    entry["adjusted"].append(native-(shadow-expected))
                    entry["reference"].append(expected)
        results.append(joint)
    completed = {branch: sum(row["branch"] == branch for row in results) for branch in BRANCHES}
    sizing = (summarize_precision(results, cuts) if min(completed.values()) >= 2
              else dict(status="UNRESOLVED", reason="fewer than two complete joint keys in a direction"))
    return dict(sizing=sizing, incomplete=incomplete, completed_joint_keys=completed,
                cases=results, source_sha256=digest(directory/"results.json"),
                refusal_preflight={f"{branch}:{sign}": entries for (branch, sign), entries in bounds.items()},
                scope="development, shadow adjustment does not enter raw agreement")


def archive_precision(assessment, shadow):
    """Reprice the pinned forward archive without reusing its keys for scoring."""
    source = json.loads(assessment.read_text())
    replay = json.loads(shadow.read_text())
    if replay["input_sha256"] != digest(assessment):
        raise ValueError("shadow archive and native sizing receipt disagree")
    cohort = source["counts"]["60"]
    cuts = source["steps"]
    matrix = {}
    for row in replay["rows"]:
        coordinate = row["key"], row["sign"]
        if coordinate in matrix:
            raise ValueError("duplicate archived shadow row")
        matrix[coordinate] = row
    keys = sorted(map(int, cohort["completed_key_work_mj"]))
    if len(keys) != cohort["completed_keys"] or set(matrix) != {(key, sign) for key in keys for sign in SIGNS}:
        raise ValueError("incomplete shadow/production archive join")
    target = np.asarray(cohort["continuum_reference_mj"])/1000
    if target.shape != (4,):
        raise ValueError("unexpected archived work targets")
    rows = []
    for key in keys:
        arms = [matrix[key, sign] for sign in SIGNS]
        raw = [x[f"raw_{arm}_j"] for x in arms for arm in ARMS]
        if not np.allclose(raw, np.asarray(cohort["completed_key_work_mj"][str(key)])/1000, rtol=0, atol=1e-16):
            raise ValueError("archived shadow used a different raw work value")
        adjusted = [x[f"adjusted_{arm}_j"] for x in arms for arm in ARMS]
        wall_s = cohort["completed_four_arm_process_seconds"][str(key)]
        rows.append(dict(branch=source["branch"], key=key, arm_wall_s=[wall_s/4]*4,
                         cuts={str(cuts):dict(raw=raw, adjusted=adjusted, reference=target.tolist())}))
    work = summarize_precision(rows, (cuts,))
    return dict(scope="development, one propagation direction and final cut",
                shadow_sha256=digest(shadow), native_sha256=digest(assessment), sizing=work)


def bias_coordinate(work, target, native, family_size):
    """Simultaneous finite-population and native residual intervals in J."""
    count = len(work)
    se = work.std(axis=0, ddof=1)/math.sqrt(count)
    width = t.isf(.05/(2*family_size), count-1)*se
    mean = work.mean(axis=0)
    row = dict(mean_field_j=target.tolist(), finite_mean_j=mean.tolist(),
               finite_minus_mean_field_j=(mean-target).tolist(), finite_bias_half_width_j=width.tolist())
    if len(native)>1:
        native = np.asarray(native).cumsum(axis=1)
        if native.shape[1] != work.shape[1]:
            raise ValueError("native audit and finite-population exposure differ")
        nv = native.var(axis=0, ddof=1)/len(native)
        total = nv + se**2
        dof = np.divide(total**2, nv**2/(len(native)-1)+se**4/(count-1),
                        out=np.full_like(total, count-1), where=total>0)
        row.update(native_minus_finite_j=(native.mean(axis=0)-mean).tolist(),
                   native_residual_half_width_j=(t.isf(.05/(2*family_size), dof)*np.sqrt(total)).tolist())
    return row


def work_intervals(sample, family, reference=None, *, numerical_j=0.):
    """Student/Welch development intervals for independent keys (SI joules)."""
    n = len(sample)
    if n < 2 or (reference is not None and len(reference) < 2):
        return dict(keys=n, state="INSUFFICIENT_KEYS")
    mean = sample.mean(axis=0)
    variance = sample.var(axis=0, ddof=1) / n
    dof = n - 1
    if reference is not None:
        # The independent finite-marker ensemble has different random
        # keys. Pair only live/frozen arms *within* each ensemble.
        m = len(reference)
        mean -= reference.mean(axis=0)
        rv = reference.var(axis=0, ddof=1) / m
        terms = variance**2/(n-1) + rv**2/(m-1)
        variance += rv
        dof = np.divide(variance**2, terms, out=np.full_like(variance, min(n,m)-1), where=terms>0)
    width = t.isf(.05/(2*family), dof)*np.sqrt(variance)
    excluded = np.flatnonzero(abs(mean) > width+numerical_j)
    return dict(keys=n, mean_j=mean.tolist(), half_width_j=width.tolist(),
                numerical_allowance_j=numerical_j,
                first_excluded_cut=int(excluded[0])+1 if len(excluded) else None)


def resolved_work_diagnostics(mean_field, finite_rows, native_rows, steps):
    """Separate native-law innovations and finite-population effects by cut.

    Each record contains interval work decoded from the signed particle
    ledger and its independent conditional expectation. Their difference
    has mean zero under the native jump law. The finite-marker minus
    deterministic mean isolates feedback bias. Native minus finite tests
    the matched discrete law without absorbing bias into the native score.
    """
    def read_rows(rows):
        grouped = {arm: {} for arm in ARMS}
        for row in rows:
            arm, key, history = row["arm"], row["seed"], row["history"]
            if arm not in grouped or key in grouped[arm]:
                raise ValueError("invalid or duplicate resolved arm identity")
            sequence = [item.get("cut", i) for i,item in enumerate(history,1)]
            work = np.asarray([[item["work_j"], item["conditional_work_j"]] for item in history])
            if sequence != list(range(1,steps+1)) or not np.isfinite(work).all():
                raise ValueError("incomplete or nonfinite resolved work history")
            grouped[arm][key] = np.cumsum(work,axis=0)
        live, frozen = (grouped[arm] for arm in ARMS)
        grouped["paired"] = {key:live[key]-frozen[key] for key in sorted(live.keys() & frozen.keys())}
        return grouped

    native = read_rows(native_rows)
    independent = read_rows(finite_rows)
    native_keys = native["live"].keys() | native["frozen"].keys()
    independent_keys = independent["live"].keys() | independent["frozen"].keys()
    if native_keys & independent_keys:
        raise ValueError("native and independent reference keys overlap")
    target = {arm:np.cumsum([row["work_j"] for row in mean_field[arm]["history"]]) for arm in ARMS}
    if any(row.shape != (steps,) or not np.isfinite(row).all() for row in target.values()):
        raise ValueError("incomplete or nonfinite deterministic reference")
    target["paired"] = target["live"]-target["frozen"]
    # Four planned resolved preparations, three arm/contrast coordinates
    # and eight comparisons at each cut. Keep this descriptive family
    # distinct from the frozen campaign's 99% family and bias allowances.
    family = 4 * 3 * 8 * steps
    results = {}
    for arm, field in target.items():
        # Reuse the matched-mesh cross-solver allowance from the
        # diagnostic reference. Near a deterministic start, sampling
        # variance is zero and a rounding residue alone cannot establish
        # a divergent cut. The paired contrast uses both arm allowances.
        numerical_j = 2e-8 if arm == "paired" else 1e-8
        data = np.asarray(list(native[arm].values())).reshape(-1, steps, 2)
        theory = np.asarray(list(independent[arm].values())).reshape(-1, steps, 2)
        row = dict(target_work_j=field.tolist(), native_keys=sorted(native[arm]),
                   reference_keys=sorted(independent[arm]))
        for channel, name in enumerate(("raw", "conditioned")):
            row[f"native_{name}_minus_matched"] = work_intervals(data[:,:,channel]-field, family,
                                                                numerical_j=numerical_j)
            row[f"finite_{name}_minus_matched"] = work_intervals(theory[:,:,channel]-field, family,
                                                                numerical_j=numerical_j)
            row[f"native_{name}_minus_finite"] = work_intervals(data[:,:,channel], family, theory[:,:,channel],
                                                              numerical_j=numerical_j)
        row["native_innovation"] = work_intervals(data[:,:,0]-data[:,:,1], family, numerical_j=numerical_j)
        row["finite_innovation"] = work_intervals(theory[:,:,0]-theory[:,:,1], family, numerical_j=numerical_j)
        results[arm] = row
    return dict(scope="descriptive independent-key 95% simultaneous intervals", coordinates=family,
                arms=results)


def finite_population_report(path, steps, step, keys, native_rows, risk, weight_subdivision=1):
    """Compare the independent finite and infinite marker work at each cut."""
    _, deck = read_contract()
    # Use only the initial cohort from the native path. Final data can
    # enter the native comparison, but never the reference generator.
    panels, seed = init_panels(native_particles(path, 1)[0], deck, True)
    if weight_subdivision != 1:
        # Each represented count is subdivided at the identical initial
        # physical node. This changes the finite-population fluctuations
        # without changing total SEP density or the deterministic target.
        panels = [Panel(np.arange(len(p.state)*weight_subdivision),
                        np.repeat(p.state, weight_subdivision),
                        np.repeat(p.weight/weight_subdivision, weight_subdivision),
                        p.generator, p.pitch) for p in panels]
    exposure = [step]*steps
    mean = {arm: advance(panels, seed, exposure, frozen=arm=="frozen") for arm in ARMS}
    if any(row["refusal"] for row in mean.values()):
        raise ArithmeticError("matched mean-field deck exhausted the seed")
    results = {key: {arm: advance(panels, seed, exposure, key, frozen=arm=="frozen")
                     for arm in ARMS} for key in keys}
    finite = {}
    contrasts = {}
    diagnostics = {"scope":"UNRESOLVED_INDEPENDENT_REFUSAL"}
    if all(not arm["refusal"] for pair in results.values() for arm in pair.values()):
        independent_rows = [dict(seed=key, arm=arm, history=pair[arm]["history"])
                            for key,pair in results.items() for arm in ARMS]
        diagnostics = resolved_work_diagnostics(mean, independent_rows, native_rows, steps)
        targets = {}
        work_by_arm = {}
        native_by_arm = {}
        for arm in ARMS:
            work = np.array([[row["conditional_work_j"] for row in pair[arm]["history"]]
                             for pair in results.values()]).cumsum(axis=1)
            target = np.cumsum([row["work_j"] for row in mean[arm]["history"]])
            native = {item["seed"]: [row["conditional_work_j"] for row in item["history"]]
                      for item in native_rows if item["arm"] == arm}
            if len(native) != sum(item["arm"] == arm for item in native_rows):
                raise ValueError("duplicate native finite-population comparison key")
            targets[arm], work_by_arm[arm], native_by_arm[arm] = target, work, native
            finite[arm] = bias_coordinate(work, target, list(native.values()), 3*steps)
        common = sorted(native_by_arm["live"].keys() & native_by_arm["frozen"].keys())
        native_contrast = [np.subtract(native_by_arm["live"][key], native_by_arm["frozen"][key])
                           for key in common]
        contrasts = bias_coordinate(work_by_arm["live"]-work_by_arm["frozen"],
                                    targets["live"]-targets["frozen"], native_contrast, 3*steps)
    return dict(scope="development under the independent batch-end law",
                initial_sha256=digest(path/"b11-particles-0.csv"), mean_field=mean,
                cases=results, by_arm=finite, paired=contrasts, weight_subdivision=weight_subdivision,
                work_diagnostics=diagnostics,
                split_harmonic=split_harmonic_history(panels, seed, exposure),
                refusal_preflight=resolved_bound(panels, seed, exposure, risk=risk))


def physical_moment(path, resolved, sign, branch, density, interval_s, steps):
    """Compare the matched link moment with the independently refined flux law."""
    fixture, deck = read_contract()
    panels, seed = init_panels(native_particles(path, 1)[0], deck, resolved)
    exposure = [interval_s]*steps
    matched = advance(panels, seed, exposure)
    split = split_harmonic_history(panels, seed, exposure)
    # The B11 weak-form solver has its own pitch grid, speed quadrature,
    # interface resistance and time integrator. Keep those choices
    # independent of the host-node reconstruction.
    refinements = []
    epsilon = fixture["anisotropy"] * (1 if sign=="growth" else -1)
    for width, nodes in ((.04, 16), (.02, 16), (.02, 32)):
        state = solve(deck, fixture, resolved=resolved, frozen=False, epsilon=epsilon, branch=branch,
                      duration=interval_s*steps, density=density, pitch_width=width, speed_nodes=nodes,
                      method="BDF")
        refinements.append(dict(pitch_width=width, speed_nodes=nodes, **state))
    if matched["refusal"] or split["max_mixture_imbalance"] is None:
        raise ArithmeticError("moment comparison left its wave domain")
    onset = sum(row["k_j_per_s"] for row in initial_power(deck, dict(fixture, anisotropy=epsilon)))
    # The B11 onset integral is magnetic J/s for a unit-density shell.
    # Convert to signed total particle power with the negative factor two.
    independent_onset = -2*density*onset
    matched_onset = math.fsum(matched["history"][0]["entry_power_by_bin_j_per_s"])
    moment = []
    for index, row in enumerate(matched["history"]):
        harmonics = [arm["history"][index] for arm in split["histories"]]
        split_power = sum(math.fsum(other["entry_power_by_bin_j_per_s"]) for other in harmonics)
        moment.append(dict(entry_cut=index, equal_harmonic_work_j=row["work_j"],
                           separate_harmonic_work_j=sum(other["work_j"] for other in harmonics),
                           equal_harmonic_power_j_per_s=math.fsum(row["entry_power_by_bin_j_per_s"]),
                           separate_harmonic_power_j_per_s=split_power))
    return dict(scope="independent B9 work-moment preflight", resolved=resolved, sign=sign, branch=branch,
                density_per_m3=density, intervals_s=exposure,
                independent_onset_j_per_s=independent_onset, matched_onset_j_per_s=matched_onset,
                matched_onset_deficit_j_per_s=matched_onset-independent_onset,
                max_harmonic_imbalance=split["max_mixture_imbalance"],
                cut_moments=moment, continuum_refinement=refinements)


def compact_work_rows(rows, steps):
    """Convert compact cumulative cuts into signed interval work in J."""
    work = []
    for row in rows:
        scores = row["scores"]
        if row["status"] != "PASS" or set(scores) != {str(cut) for cut in range(1,steps+1)}:
            raise ValueError("compact resolved run lacks a complete audited cut series")
        cumulative = np.asarray([[0.,0.]] +
                                [[scores[str(cut)]["work_j"], scores[str(cut)]["innovation_j"]]
                                 for cut in range(1,steps+1)])
        interval = np.diff(cumulative,axis=0)
        work.append(dict(seed=row["case"]["seed"],
                         arm="frozen" if row["case"]["arm"].endswith("-frozen") else "live",
                         history=[dict(work_j=raw, conditional_work_j=raw-innovation)
                                  for raw,innovation in interval]))
    return work


def resolved_campaign(directory, reference_first_key, reference_count, output):
    """Reduce every completed preparation and retain the full refusal denominator."""
    frozen, rows = read_campaign(directory)
    if frozen["suite"] != "pilot" or any(row["case"]["model"] != "wave-number-resolved" for row in rows):
        raise ValueError("resolved campaign requires resolved pilot receipts")
    steps = frozen["config"]["host_steps"]
    step = frozen["config"]["host_step_s"]
    all_keys = {row["case"]["seed"] for row in rows}
    references = range(reference_first_key, reference_first_key+reference_count)
    if all_keys.intersection(references):
        raise ValueError("native and independent reference keys overlap")
    summary = {}
    output.mkdir(parents=True, exist_ok=False)
    for branch in BRANCHES:
        for sign in SIGNS:
            used = [row for row in rows if row["case"]["branch"] == branch and
                    row["case"]["arm"] in (f"feedback-{sign}", f"feedback-{sign}-frozen")]
            if not used:
                continue
            name = f"b{branch}-{sign}"
            live = [row for row in used if not row["case"]["arm"].endswith("-frozen")]
            summary[name] = dict(live_windows=len(live),
                                 refused_windows=sum(row.get("outcome")=="budget-refusal" for row in live),
                                 incomplete_windows=sum(row["status"]!="PASS"
                                                        and row.get("outcome")!="budget-refusal" for row in live))
            passed = [row for row in used if row["status"] == "PASS"]
            seed = next((row for row in passed if row["case"]["arm"].endswith("-frozen")), None)
            if seed is None:
                summary[name]["status"] = "UNRESOLVED"
                continue
            native_case = directory/seed["check"]/"report/B11N01/replicate-0"
            receipt = finite_population_report(native_case, steps, step, references,
                                               compact_work_rows(passed, steps), risk=.008)
            path = output/f"{name}.json"
            publish(path, receipt)
            summary[name].update(status="SIZING_ONLY", reference_sha256=digest(path))
            publish(output/"progress.json", summary)
    return dict(preparations=summary, native_receipt_sha256=digest(directory/"results.json"),
                scope="development, refusal denominators and prepared bias")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    sub = parser.add_subparsers(dest="mode", required=True)
    precision = sub.add_parser("precision")
    precision.add_argument("campaign", type=Path)
    archived = sub.add_parser("archived-precision")
    archived.add_argument("assessment", type=Path)
    archived.add_argument("shadow", type=Path)
    resolved_run = sub.add_parser("resolved-campaign")
    resolved_run.add_argument("campaign", type=Path)
    resolved_run.add_argument("--first-key", type=int, default=883000)
    resolved_run.add_argument("--key-count", type=int, default=16)
    reference = sub.add_parser("resolved")
    reference.add_argument("native_case", type=Path)
    reference.add_argument("--native-audit", type=Path)
    reference.add_argument("--sign", choices=SIGNS, required=True)
    reference.add_argument("--host-step-s", type=int, default=25)
    reference.add_argument("--host-steps", type=int, default=96)
    reference.add_argument("--key-count", type=int, default=16)
    reference.add_argument("--first-key", type=int, default=881500)
    reference.add_argument("--bounds-only", action="store_true")
    reference.add_argument("--weight-subdivision", type=int, choices=(1, 2, 4), default=1)
    moments = sub.add_parser("moment")
    moments.add_argument("native_case", type=Path)
    moments.add_argument("--resolved", action="store_true")
    moments.add_argument("--branch", type=int, choices=BRANCHES, required=True)
    moments.add_argument("--sign", choices=SIGNS, required=True)
    moments.add_argument("--density", type=float, default=1.)
    moments.add_argument("--host-step-s", type=float, default=100.)
    moments.add_argument("--host-steps", type=int, default=2)
    args = parser.parse_args()
    if args.mode == "precision":
        result = pilot_report(args.campaign.resolve())
    elif args.mode == "archived-precision":
        result = archive_precision(args.assessment, args.shadow)
    elif args.mode == "resolved-campaign":
        if args.first_key <= 0 or args.key_count < 2:
            parser.error("resolved comparison needs at least two fresh independent reference keys")
        result = resolved_campaign(args.campaign, args.first_key, args.key_count,
                                   args.output.with_suffix(".cases"))
    elif args.mode == "moment":
        if min(args.density, args.host_step_s, args.host_steps) <= 0:
            parser.error("moment checks need positive density and exposure")
        result = physical_moment(args.native_case, args.resolved, args.sign, args.branch,
                                 args.density, args.host_step_s, args.host_steps)
    else:
        if min(args.host_step_s, args.host_steps, args.first_key) <= 0 or args.key_count < 2:
            parser.error("positive exposure and at least two independent reference keys required")
        native_rows = json.loads(args.native_audit.read_text())["results"] if args.native_audit else []
        native_rows = [row for row in native_rows if row["sign"] == args.sign and row["status"] == "PASS"]
        keys = range(args.first_key, args.first_key+args.key_count)
        if set(keys).intersection(row["seed"] for row in native_rows):
            parser.error("native and independent reference keys overlap")
        if native_rows and args.weight_subdivision != 1:
            parser.error("native comparison needs the same represented count per marker")
        if args.bounds_only:
            _, deck = read_contract()
            panels, seed = init_panels(native_particles(args.native_case, 1)[0], deck, True)
            exposure = [args.host_step_s]*args.host_steps
            result = dict(initial_sha256=digest(args.native_case/"b11-particles-0.csv"),
                          refusal_preflight=resolved_bound(panels, seed, exposure))
        else:
            result = finite_population_report(args.native_case, args.host_steps, args.host_step_s, keys,
                                              native_rows, risk=.008, weight_subdivision=args.weight_subdivision)
        if args.native_audit:
            result["native_audit_sha256"] = digest(args.native_audit)
    publish(args.output, result)


if __name__ == "__main__":
    main()
