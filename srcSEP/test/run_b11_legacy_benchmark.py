#!/usr/bin/env python3
"""Run the B11 stationary native smoke or bounded weekly study."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time
from scipy.stats import chi2, f as f_distribution, t as student_t

from b11_benchmark_contract import (FIXTURE, STORAGE, campaign_evidence, digest, fixture,
                                    matrix, native_hashes, pending)
from b11_source_observations import source_observations
from b11_native_development import run_development
from run_b6_native_guards import run_case


REFERENCE = FIXTURE.with_name("b11_legacy_benchmark_reference.py")
sys.path.insert(0, str(FIXTURE.parent))
from b11_legacy_benchmark_reference import expected_speed, grid, initial_power, read_contract, require, shape  # noqa: E402


def records(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def rank_dir(artifacts, rank):
    return artifacts/f"rank-{rank}" if rank else artifacts


def native_particles(artifacts, ranks):
    by_cut = defaultdict(dict)
    for rank in range(ranks):
        for row in records(rank_dir(artifacts, rank)/f"b11-particles-{rank}.csv"):
            cut = int(row.pop("cut"))
            key = int(row.pop("id"))
            require(key not in by_cut[cut], "particle duplicated by native owners")
            by_cut[cut][key] = {label: float(value) for label, value in row.items()}
    return by_cut


def kinetic_momentum(row, deck, orientation):
    # E_kin = m c² beta²/(sqrt(1-beta²)*(1+sqrt(1-beta²))).
    # p_B = gamma m sign(B·line) v_line. Both are reconstructed from
    # the encoded velocities, with no dependency on the native orbit.
    v, n = row["v_line_m_per_s"], row["v_normal_m_per_s"]
    b2 = (v*v+n*n)/(deck.c*deck.c)
    inv_gamma = math.sqrt(1-b2)
    return deck.mass*deck.c**2*b2/(inv_gamma*(1+inv_gamma)), deck.mass*orientation*v/inv_gamma


def weights(deck, fixture, initial, case, density):
    """Replay H=F/a weights with independently assembled dual widths."""
    speeds = [fixture["wave_frame_speed_m_per_s"] + fixture["speed_half_width_m_per_s"]*(
        (2*i+1)/16-1) for i in range(16)]
    radial = [v*v*math.exp(-1/(1-((v-fixture["wave_frame_speed_m_per_s"])/
                                      fixture["speed_half_width_m_per_s"])**2)) for v in speeds]
    eps = -fixture["anisotropy"] if "damping" in case.arm else (
        0. if "null" in case.arm else fixture["anisotropy"])
    by_speed = defaultdict(lambda: defaultdict(list))
    for row in initial.values():
        p = row["primed_momentum"]
        v = p/math.hypot(deck.mass, p/deck.c)
        index = round((v-speeds[0])/(speeds[1]-speeds[0]))
        require(0 <= index < len(speeds) and abs(v-speeds[index]) < 1e-7, "speed panel mismatch")
        by_speed[index][row["pitch"]].append(row)
    require(len(by_speed) == 16, "full shell missing speed panels")
    maximum = 0.
    pitch_remainders = []
    radial_total = math.fsum(radial)
    for index, nodes in by_speed.items():
        v = speeds[index]
        gp = 1/math.sqrt(1-(v/deck.c)**2)
        gap = deck.gamma_a*deck.omega/(gp*v*deck.band[1])
        for side in (-1, 1):
            live = sorted(mu for mu, copies in nodes.items() if copies[0]["resonant"] and side*mu > 0)
            free = sorted(mu for mu, copies in nodes.items() if not copies[0]["resonant"] and side*mu > 0)
            require(len(free) == 2 and len(live) > 1 and
                    all(abs(x-y) < 2e-15 for x, y in zip(sorted(map(abs, free)),
                        (gap*(1-1/math.sqrt(3))/2, gap*(1+1/math.sqrt(3))/2))),
                    "wrong free-streaming quadrature or support")
            widths = {mu: ((live[j+1]-mu if j+1 < len(live) else 0.)+
                           (mu-live[j-1] if j else 0.))/2 for j, mu in enumerate(live)}
            widths.update({mu: gap/2 for mu in free})
            # The Lorentz clock factor in H cancels the denominator in
            # the host parallel velocity. The remaining integrand has
            # one quadratic term ε v' μ². Passive Gauss nodes integrate
            # it exactly. Each active trapezoid contributes ε v' h³/6.
            pitch_remainders.append(radial[index]*eps*v*
                                    math.fsum((b-a)**3 for a, b in zip(live, live[1:]))/12)
            for mu, width in widths.items():
                host_jacobian = deck.gamma_a*(1+deck.alfven*v*mu/deck.c**2)
                expected = (density*deck.volume*radial[index]/radial_total*
                            width*(1+eps*mu)*host_jacobian/(2*case.representatives))
                require(len(nodes[mu]) == case.representatives, "wrong stratum representative count")
                maximum = max(maximum, max(abs(row["weight"]/expected-1) for row in nodes[mu]))
    require(maximum < 2e-12, "independent equal-host-time particle weight mismatch")
    speed_mean = float(expected_speed(fixture, 64))
    midpoint_speed = math.fsum(v*w for v, w in zip(speeds, radial))/radial_total
    # S_B = σ γ_A n (v_A + ε ⟨v'⟩/3). Separately report the
    # deterministic speed and pitch quadrature shifts of the native deck.
    factor = case.branch*deck.gamma_a*density
    continuous = factor*(deck.alfven+eps*speed_mean/3)
    speed_shift = factor*eps*(midpoint_speed-speed_mean)/3
    pitch_shift = factor*math.fsum(pitch_remainders)/radial_total
    observed = math.fsum(case.orientation*row["v_line_m_per_s"]*row["weight"]/deck.volume
                         for row in initial.values())
    replay_error = observed-(continuous+speed_shift+pitch_shift)
    bound = 64*sys.float_info.epsilon*density*(max(speeds)+deck.alfven)
    require(abs(replay_error) <= bound, "initial absolute streaming disagrees with full-shell integral")
    return maximum, {"continuum_per_m2_s": continuous, "speed_quadrature_shift_per_m2_s": speed_shift,
                     "pitch_quadrature_shift_per_m2_s": pitch_shift,
                     "replay_error_per_m2_s": replay_error, "allowance_per_m2_s": bound}


def magnetic_payments(artifacts, case, initial, trace, by_interval, deck):
    """Check realised work of each marked link against the owner's actual bin."""
    edges, _ = grid(deck, 128, 16)
    payments = defaultdict(list)
    events = defaultdict(int)
    max_error = 0.
    for rank in range(case.ranks):
        for row in records(rank_dir(artifacts, rank)/f"b11-events-{rank}.csv"):
            interval, particle = int(row["interval"]), initial[int(row["id"])]
            a, b = float(row["mu_from"]), float(row["mu_to"])
            p = particle["primed_momentum"]
            wave_number = deck.gamma_a*deck.charge*deck.field/(p*abs((a+b)/2))
            j = int(edges.searchsorted(wave_number, side="right")-1)
            require(interval in by_interval and a*b > 0 and a != b and
                    deck.band[0] < wave_number < deck.band[1] and
                    j == int(row["reported_bin"]), "marked link bin or pitch wall mismatch")
            events[interval] += 1
            slot = j if case.model == "wave-number-resolved" else -1
            payments[interval, slot].append(-particle["weight"]*deck.gamma_a*deck.alfven*p*(b-a)/2)
    for interval, bins in by_interval.items():
        require(events[interval] == int(trace[interval-1]["events"]), "missing committed pitch events")
        for j, (before, after) in bins.items():
            terms = payments[interval, j]
            expected = 0. if case.arm.endswith("-frozen") else math.fsum(terms)
            bound = 64*sys.float_info.epsilon*(before+after+math.fsum(map(abs, terms)))
            error = abs(after-before-expected)
            require(error <= bound, "independent resonant-bin payment")
            max_error = max(max_error, error)
    return max_error


def jokipii(artifacts, case, deck, mu0, steps, particles):
    """Replay the ordinary FTE departure coefficients with independent SI QLT."""
    seen = defaultdict(int)
    lo, hi = deck.band
    q = 5/3
    variance = 2*mu0/deck.volume  # delta B² [T²] from the branch-total 1 J seed
    power = variance*(q-1)/(lo**(1-q)-hi**(1-q))
    for rank in range(case.ranks):
        for row in records(rank_dir(artifacts, rank)/f"b11-coefficients-{rank}.csv"):
            seen[int(row["id"])] += 1
            v, pitch = float(row["speed_m_per_s"]), float(row["pitch"])
            omega = deck.omega*math.sqrt(1-(v/deck.c)**2)
            k = omega/(v*abs(pitch))
            require(lo+1e-9 < k < hi-1e-9, "ordinary FTE departed too near a Jokipii edge")
            expected = math.pi/4*omega**2*(1-pitch**2)*power*k**(-q)/(deck.field**2*v*abs(pitch))
            derivative = expected*((q-1)/pitch-2*pitch/(1-pitch**2))
            for name, target in (("diffusion_per_s", expected), ("derivative_per_s", derivative)):
                require(abs(float(row[name])-target) < 2e-13*expected,
                        "ordinary Jokipii value or pitch derivative")
    require(seen.keys() == particles.keys() and all(value == steps for value in seen.values()),
            "ordinary Jokipii departure probes missing")


def score_artifacts(artifacts, case, metrics, cfg, contract, deck):
    particles = native_particles(artifacts, case.ranks)
    ordinary = case.arm == "jokipii"
    fixed = case.arm.endswith("-frozen") or case.arm == "feedback-off" or ordinary
    steps = cfg["host_steps"]
    cuts = set(range(steps+1)) if steps <= 2 else {0, steps}
    require(set(particles) == cuts, "missing or extra native particle time cut")
    initial = particles[0]
    require(len(initial) == metrics["particles"] and
            all(initial.keys() == rows.keys() for rows in particles.values()), "cohort changed")
    require(abs(metrics["segment_volume_m3"]/deck.volume-1) < 1e-14 and
            abs(metrics["alfven_speed_m_per_s"]/deck.alfven-1) < 1e-14 and
            metrics["segment_owner_rank"] == case.ranks-1, "stationary geometry or owner mismatch")
    owner = case.ranks-1
    trace = records(rank_dir(artifacts, owner)/f"b9-native-rank-{owner}.csv")
    bins = records(rank_dir(artifacts, owner)/f"b9-native-bins-rank-{owner}.csv")
    require([int(row["interval"]) for row in trace] == list(range(steps)) and bins,
            "missing owner waves or host cut")
    for rank in range(owner):
        require(trace == records(rank_dir(artifacts, rank)/f"b9-native-rank-{rank}.csv") and
                bins == records(rank_dir(artifacts, rank)/f"b9-native-bins-rank-{rank}.csv"),
                "unique owner and replica waveform differ")
    by_interval = defaultdict(dict)
    for row in bins:
        # The inherited host trace labels interval starts from zero. B11's
        # raw orbit/event readbacks label the resulting cuts from one.
        j, interval = int(row["bin"]), int(row["interval"])+1
        before, after = float(row["magnetic_j_before"]), float(row["magnetic_j_after"])
        require(float(row["inactive_j_before"]) == float(row["inactive_j_after"]) == 0.,
                "inactive propagation branch is populated")
        require(j not in by_interval[interval] and min(before, after) >= 0 and
                (not fixed or before == after), "invalid magnetic bin or changed fixed waves")
        by_interval[interval][j] = before, after
    if case.model == "wave-number-resolved":
        _, integral = grid(deck, 128, 32)
        expected = {j: value/integral.sum() for j, value in enumerate(integral) if value > 0}
        if case.arm == "feedback-growth-reseed":
            transfer = expected[15]/2
            expected[15] -= transfer
            expected[39] += transfer
    else:
        expected = {-1: 1.}
    require(sorted(by_interval) == list(range(1, steps+1)), "missing unique-owner interval")
    for step, rows in by_interval.items():
        require(rows.keys() == expected.keys(), "unexpected nonzero spectral bin")
        for j, value in rows.items():
            before = expected[j] if step == 1 else by_interval[step-1][j][1]
            require(abs(value[0]-before) < 5e-14*before, "wave seed or continuity mismatch")
    event_error = (magnetic_payments(artifacts, case, initial, trace, by_interval, deck)
                   if steps == 2 and not ordinary else None)
    errors = 0.
    work = 0.
    work_history = {}
    farthest = 0.
    movers = 0
    rms = 0.
    eligible = 0.
    for cut, rows in particles.items():
        losses, bound = [], []
        for key, old in initial.items():
            new = rows[key]
            require(new["weight"] == old["weight"] and 10 < new["line_coordinate"] < 11,
                    "mass changed or shell left the measured segment")
            farthest = max(farthest, abs(new["line_coordinate"]-10.5))
            k0, p0 = kinetic_momentum(old, deck, case.orientation)
            k1, p1 = kinetic_momentum(new, deck, case.orientation)
            dv = new["v_line_m_per_s"] != old["v_line_m_per_s"]
            if ordinary and cut == steps:
                mu0 = old["v_line_m_per_s"]/math.hypot(old["v_line_m_per_s"], old["v_normal_m_per_s"])
                mu1 = new["v_line_m_per_s"]/math.hypot(new["v_line_m_per_s"], new["v_normal_m_per_s"])
                rms += (mu1-mu0)**2
            movers += bool(cut == steps and dv)
            if not ordinary and (not old["resonant"] or case.arm == "feedback-off"):
                require(not dv and old["v_normal_m_per_s"] == new["v_normal_m_per_s"],
                        "unscattered particle changed velocity")
            if not ordinary:
                require(old["resonant"] == new["resonant"] and old["pitch"]*new["pitch"] > 0,
                        "connected pitch interval changed")
            proper = 0. if ordinary else case.branch*deck.alfven*(p1-p0)
            tolerance = 64*sys.float_info.epsilon*(k0+k1+deck.alfven*(abs(p0)+abs(p1)))
            require(abs((k1-k0)-proper) <= tolerance, "pathwise wave-frame energy identity")
            errors = max(errors, abs(k1-k0-proper)/tolerance)
            losses.append(old["weight"]*(k1-k0))
            bound.append(old["weight"]*tolerance)
        work = math.fsum(losses)
        allowance = math.fsum(bound)+64*sys.float_info.epsilon*2*contract["initial_magnetic_j"]
        wave = math.fsum(after-by_interval[1][j][0] for j, (_, after) in by_interval[cut].items()) if cut else 0.
        holding = math.fsum(float(row["holding_total_j"]) for row in trace[:cut])
        require(abs(work+2*wave-holding) <= allowance, "independent work, holding and wave ledger")
        if fixed:
            require(wave == 0 and (case.arm.endswith("-frozen") or holding == 0), "fixed wave or holding account")
        else:
            require(holding == 0, "external work in closed cell")
        work_history[cut] = work
    if ordinary:
        require(movers > 0 and rms > 0, "ordinary FTE did not change pitch")
        require(metrics["amplitude_regularizations"] == 0, "nominal Jokipii regularized")
        require(metrics.get("jokipii_policy_probe") == 1, "native Jokipii policy probes are missing or failed")
        # rho*v_A²=B²/mu0 in the fixture. This supplies mu0 without
        # querying the production coefficient's normalization.
        jokipii(artifacts, case, deck, deck.field**2/(deck.rho*deck.alfven**2), steps, initial)
        weight_error = None
        initial_streaming = None
    else:
        weight_error, initial_streaming = weights(deck, contract, initial, case, cfg["density_per_m3"])
        expected_n = sum(row["weight"] for row in initial.values())/deck.volume
        eligible = sum(row["weight"] for row in initial.values() if row["resonant"])/deck.volume
        require(abs(expected_n/cfg["density_per_m3"]-1) < 1e-6 and 0 < eligible < expected_n,
                "full shell normalization or unrepresented free-streaming population")
    if case.arm == "feedback-off":
        require(movers == 0 and metrics["events"] == 0, "off control scattered")
    return {"work_j": work, "work_history_j": work_history,
            "initial_streaming_reference": initial_streaming,
            "ordinary_pitch_rms_change": math.sqrt(rms/len(initial)) if ordinary else None,
            "pathwise_max_error_over_bound": errors, "max_weight_relative_error": weight_error,
            "largest_bin_payment_error_j": event_error,
            "minimum_face_margin_m": (0.5-farthest)*contract["confining_segment_length_m"],
            "active_density_per_m3": eligible, "changed_trajectories": movers,
            "absolute_initial_streaming_per_m2_s": math.fsum(
                case.orientation*row["v_line_m_per_s"]*row["weight"]/deck.volume
                for row in initial.values()), "minimum_seed_fraction_remaining": min(
                    after/by_interval[1][j][0] for interval in by_interval.values()
                    for j, (_, after) in interval.items())}


def symmetry(rows, contract):
    scored = {row["check"]: row for row in rows}
    error = ""
    try:
        cases = matrix("smoke", contract)
        for case in cases:
            other = type(case)(**{**vars(case), "ranks": 3-case.ranks})
            one, two = (scored[c.key] for c in (case, other))
            require(one["status"] == two["status"] == "PASS", "one or two-rank arm did not pass")
            for key in ("events", "magnetic_work_j", "particle_work_j", "streaming_change_per_m2_s"):
                require(one["metrics"][key] == two["metrics"][key],
                        "one and two ranks disagree: "+case.key+":"+key)
            if (case.branch, case.orientation) == (1, 1):
                continue
            baseline = type(case)(**{**vars(case), "branch": 1, "orientation": 1})
            reference = scored[baseline.key]
            require(one["metrics"]["magnetic_work_j"] == reference["metrics"]["magnetic_work_j"] and
                    one["metrics"]["events"] == reference["metrics"]["events"] and
                    abs(one["audit"]["absolute_initial_streaming_per_m2_s"]-
                        case.branch*reference["audit"]["absolute_initial_streaming_per_m2_s"]) < 1e-8,
                    "branch or line orientation symmetry: "+case.key)
    except (KeyError, ValueError) as reason:
        error = str(reason)
    return {"check": "B11:native-symmetry", "status": "FAIL" if error else "PASS",
            "reason": error or "one/two ranks and branch/line transforms agree"}


def summarize_preflight(rows, references):
    groups = {}
    split = defaultdict(list)
    for row in rows:
        case = row["case"]
        split[case["representatives"], case["arm"].replace("-frozen", ""), case["seed"]].append(row)
    for (count, arm, _), pair in split.items():
        group = groups.setdefault(f"{arm}:{count}", {"attempted_pairs": 0, "refusals": 0,
                                "contrasts_j": [], "arm_work_j": defaultdict(list), "pair_wall_s": [],
                                "seed_reserve": []})
        group["attempted_pairs"] += 1
        group["refusals"] += sum(row["outcome"] == "budget-refusal" for row in pair)
        require(len(pair) == 2 and all(row["status"] in ("PASS", "SKIP") for row in pair),
                "incomplete weekly sizing pair")
        group["pair_wall_s"].append(sum(row["process_wall_s"] for row in pair))
        members = {row["case"]["arm"]: row for row in pair}
        for name, row in members.items():
            if row["outcome"] == "completed":
                group["arm_work_j"][name].append(row["audit"]["work_j"])
                group["seed_reserve"].append(row["audit"]["minimum_seed_fraction_remaining"])
        if all(row["outcome"] == "completed" for row in pair):
            group["contrasts_j"].append(members[arm]["audit"]["work_j"]-
                                        members[arm+"-frozen"]["audit"]["work_j"])
    arm_checks = []
    for name, group in groups.items():
        sign = "-0.2" if "damping" in name else "0.2"
        ref = references[sign]["integrated"]
        matched = references[sign]["matched_native_mesh"]["integrated"]
        delta = ref["contrast_j"]
        complete = len(group["contrasts_j"]) == group["attempted_pairs"]
        group["independent_continuum_contrast_j"] = delta
        group["accepted_pairs"] = len(group["contrasts_j"])
        group["arm_sample_statistics"] = {}
        for arm, works in group["arm_work_j"].items():
            kind = "frozen" if arm.endswith("-frozen") else "coupled"
            target = matched[kind]["work_j"][-1]
            mean = statistics.mean(works)
            n = len(works)
            variance = statistics.variance(works) if n > 1 else None
            se = math.sqrt(variance/n) if variance is not None else None
            distance = (mean-target)/se if se else None
            # Small-sample per-arm diagnostic on the matched host mesh.
            # Report Student t and family-adjusted probabilities. Incomplete
            # coupled groups can estimate only their acceptance-conditioned mean.
            stats = {"mean_j": mean, "n": n, "variance_j2": variance, "standard_error_j": se,
                     "matched_reference_j": target, "continuum_reference_j": ref[kind]["work_j"][-1],
                     "mean_minus_matched_j": mean-target, "signed_t": distance,
                     "conditioned_on_acceptance": n != group["attempted_pairs"]}
            if distance is not None and not stats["conditioned_on_acceptance"]:
                stats["two_sided_p"] = float(2*student_t.sf(abs(distance), n-1))
                arm_checks.append(stats)
            group["arm_sample_statistics"][arm] = stats
        if complete and len(group["contrasts_j"]) >= 2:
            variance = statistics.variance(group["contrasts_j"])
            pair_seconds = statistics.mean(group["pair_wall_s"])
            group["paired_variance_j2"] = variance
            group["variance_times_pair_cost_j2_s"] = variance*pair_seconds
    # Holm adjustment over all the measured, unconditional arm means.
    running = 0.
    for i, stats in enumerate(sorted(arm_checks, key=lambda arm: arm["two_sided_p"])):
        running = max(running, min(1., (len(arm_checks)-i)*stats["two_sided_p"]))
        stats["holm_p"] = running
    return {"groups": groups, "pooled_sizing": pooled_sizing(groups)}


def pooled_sizing(groups):
    """Fit the preflight 1/N working model across all counts per preparation."""
    result = {}
    for sign in ("growth", "damping"):
        strata = sorted((int(name.rsplit(":", 1)[1]), data) for name, data in groups.items()
                        if name.startswith(f"feedback-{sign}:"))
        if len(strata) < 3 or any("paired_variance_j2" not in row for _, row in strata):
            result[sign] = {"status": "unavailable", "reason": "incomplete paired strata"}
            continue
        # With independent Gaussian contrasts and Var=A/N, each N*s²
        # estimates the same A. Its df-weighted sum divided by A has
        # an exact chi-squared law conditional on that scaling model.
        estimates = [(count, row, row["accepted_pairs"]-1, count*row["paired_variance_j2"])
                     for count, row in strata]
        df = sum(dof for _, _, dof, _ in estimates)
        pooled = sum(dof*scale for _, _, dof, scale in estimates)/df
        upper = pooled*df/chi2.ppf(0.10, df)
        probes = []
        projected = {}
        for i, (count, row, dof, scale) in enumerate(estimates):
            for other, _, other_dof, other_scale in estimates[:i]:
                ratio = scale/other_scale if other_scale else None
                p = (float(2*min(f_distribution.cdf(ratio, dof, other_dof),
                                 f_distribution.sf(ratio, dof, other_dof)))
                     if ratio is not None else None)
                probes.append({"counts": [other, count], "scale_ratio": ratio, "two_sided_p": p})
            delta = row["independent_continuum_contrast_j"]
            pair_seconds = statistics.mean(row["pair_wall_s"])
            pairs = math.ceil((upper/count)*(2.575829+1.281552)**2/delta**2)
            # Conditional sizing scenario with zero bias and no agreement,
            # multiplicity or refusal allowance. Keep all counts visible
            # instead of selecting the smallest noisy group variance.
            projected[str(count)] = {"sample_scaled_variance_j2": scale,
                                     "count_adjusted_variance_upper_j2": upper/count,
                                     "pairs_at_upper_variance": pairs,
                                     "wall_hours_at_upper_variance_on_eight_slots": pairs*pair_seconds/(8*3600)}
        result[sign] = {"status": "pilot", "variance_model": "Var=A/N",
                        "pooled_scale_j2": pooled, "upper_90_scale_j2": float(upper),
                        "degrees_of_freedom": df, "scale_comparisons": probes, "projections": projected}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", required=True, type=Path)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--manifest", type=Path, default=FIXTURE)
    parser.add_argument("--suite", choices=("smoke", "controls"), default="smoke")
    parser.add_argument("--ranks", nargs="+", type=int, default=[1, 2])
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout-s", type=int, default=420)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--b8-source-report", type=Path,
                        help="same-build B8 native results.json and raw rank traces for the smoke comparison")
    args = parser.parse_args()
    contract, deck = read_contract()
    if (fixture(args.manifest) != contract or (args.suite == "smoke" and args.ranks != contract["smoke"]["layouts"])
            or min(args.jobs, args.timeout_s) <= 0):
        parser.error("select the versioned B11 deck and its declared layout")
    tasks = matrix(args.suite, contract)
    cfg = contract["smoke" if args.suite == "smoke" else "weekly_preflight"]
    if max(case.ranks for case in tasks)*args.jobs > contract["weekly_preflight"]["max_allocated_ranks"]:
        parser.error("B11 exceeds eight allocated MPI slots")
    executable, output = args.amps.resolve(strict=True), args.output_dir.resolve()
    output.mkdir(parents=True)
    executable_hash = digest(executable)
    source_hashes = native_hashes()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.setdefault("OMPI_MCA_hwloc_base_binding_policy", "none")
    start = time.monotonic()
    try:
        invocation_start = float(os.environ.get("SRCSEP_B11_INVOCATION_START", start))
        require(0 <= invocation_start <= start, "invalid weekly monotonic start")
    except ValueError as error:
        parser.error(str(error))
    # The orchestrator sets the start before build. Keep a margin for
    # report publication ahead of the external scheduler's two-hour cap.
    invocation_end = invocation_start+cfg.get("invocation_limit_s", 7200)-30
    pilot_end = min(start+cfg.get("preflight_limit_s", 600), invocation_end)

    def run(case):
        case_dir = output/case.key
        case_dir.mkdir()
        result_path = case_dir/"report/results.json"
        dt = 0.5 if case.arm == "jokipii" else cfg["host_step_s"]
        request = case_dir/"request.txt"
        request.write_text(f"srcsep-b11-native-v1 {case.arm} {case.branch} {case.orientation} "
                           f"{dt} {cfg['host_steps']} {case.representatives} {case.seed} "
                           f"{cfg['density_per_m3']}\n")
        command = [args.mpiexec, "-n", str(case.ranks), str(executable), "--test", "B11N01",
                   "--test-input", str(request), "--test-output-dir", str(case_dir/"artifacts"),
                   "--test-output", str(result_path.parent), "--shock-model", "analytical",
                   "--turbulence-model", case.model, "--turbulence-source", STORAGE[case.model],
                   "--coupling", "off", "--cascade", "off", "--reflection", "off"]
        row = {"case": vars(case), "outcome": "error", "request_sha256": digest(request)}

        def score(code, log):
            if code and not result_path.exists() and "message=B9 batch exceeds available wave energy" in log:
                row["outcome"] = "budget-refusal"
                return ("SKIP" if args.suite == "controls" else "FAIL"), "typed finite-marker wave-budget refusal"
            linked, = json.loads(result_path.read_text())["results"]
            if linked["id"] != "B11N01" or code != 0 or linked["status"] != "PASS":
                return ("FAIL" if linked["status"] == "FAIL" else "ERROR"), linked["message"]
            row["metrics"] = {m["name"]: m["value"] for m in linked["metrics"]}
            try:
                # The registry binds artifact placement to its actual
                # report and invocation. Use that canonical output path.
                artifacts = result_path.parent/"B11N01"/"replicate-0"
                row["audit"] = score_artifacts(artifacts, case, row["metrics"], cfg, contract, deck)
            except (ArithmeticError, ValueError) as error:
                return "FAIL", str(error)
            row["outcome"] = "completed"
            return "PASS", "native branch, raw particle kinematics and independent work ledgers"

        cases = []
        entered = time.monotonic()
        remaining = int(pilot_end-entered)
        if remaining > 0:
            # Native startup writes its mesh cache and plotting scratch to
            # cwd. The report, particle/wave cuts and request have absolute
            # paths and survive the disposable startup directory.
            with tempfile.TemporaryDirectory(prefix="startup-", dir=case_dir) as scratch:
                scratch = Path(scratch)
                run_case(cases, scratch, env, "native", command, score,
                         timeout=min(args.timeout_s, remaining))
                (scratch/"native.log").replace(case_dir/"native.log")
            row.update(cases[0], check=case.key, log=str(Path(case.key)/cases[0]["log"]))
        else:
            row.update(check=case.key, status="ERROR", reason="B11 pilot deadline reached")
        return dict(row, process_wall_s=time.monotonic()-entered)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(run, case): case.key for case in tasks}
        finished = {}
        for future in as_completed(futures):
            row = future.result()
            finished[futures[future]] = row
            # An interrupt leaves a distinct partial artifact. The exact
            # matrix reader accepts only the final results.json.
            progress = output/"progress.tmp"
            progress.write_text(json.dumps({"complete": False, "expected": len(tasks),
                                            "results": list(finished.values())}, allow_nan=False)+"\n")
            progress.replace(output/"progress.json")
        rows = [finished[case.key] for case in tasks]
    if args.suite == "smoke":
        rows.append(symmetry(rows, contract))
        # Nightly already executes B8N01. Reuse those exact native records.
        # Standalone smoke runs can build the signed matrix in this campaign.
        # An explicitly supplied missing/damaged parent remains an ERROR.
        parent = args.b8_source_report
        if parent is None and (output.parent/"b8-native-rates").is_dir():
            parent = output.parent/"b8-native-rates"/"results.json"
        if parent is None:
            parent = output/"b8-source"/"results.json"
            cmd = [sys.executable, "-B", str(Path(__file__).with_name("run_b8_native_rates.py")),
                   "--amps", str(executable), "--build-revision", args.build_revision,
                   "--mpiexec", args.mpiexec, "--jobs", str(args.jobs), "--timeout-s", str(args.timeout_s),
                   "--output-dir", str(parent.parent), "--case-contains=-source-"]
            with (output/"b8-source.log").open("x") as log:
                subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
        rows.extend(source_observations(parent, args.build_revision, executable, contract,
                                        initial_power(deck, contract)))
        details = {}
    else:
        rows.extend(run_development(output,executable,args,env,invocation_end,contract,deck,
                                    score_artifacts,grid,shape,native_particles))
        ref_path = output/"refinement.json"
        log = output/"refinement.log"
        reference = [sys.executable, "-B", str(REFERENCE), "refined", "--output", str(ref_path)]
        limit = invocation_end-time.monotonic()
        try:
            require(limit > 0, "weekly deadline consumed by build and native sizing")
            with log.open("w", encoding="utf-8") as stream:
                subprocess.run(reference, env=env, stdout=stream, stderr=subprocess.STDOUT,
                               timeout=limit, check=True)
            refs = json.loads(ref_path.read_text())["cases"]
            rows.append({"check": "B11:refined-reference", "status": "PASS", "log": log.name,
                         "reason": "common-pitch wave grid, onset and archived B9 comparisons passed"})
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            refs = None
            rows.append({"check": "B11:refined-reference", "status": "ERROR", "log": log.name,
                         "reason": str(error)})
        try:
            if refs is None:
                raise ValueError("missing reference for finite-weight sizing")
            details = summarize_preflight([row for row in rows if "case" in row], refs)
            rows.append({"check": "B11:finite-weight-preflight", "status": "PASS",
                         "reason": "measured six finite-weight sizing groups, including all refusals"})
        except ValueError as error:
            details = {}
            rows.append({"check": "B11:finite-weight-preflight", "status": "ERROR", "reason": str(error)})
    rows.extend({"check": key, "status": "SKIP", "reason": reason}
                for key, reason in pending(args.suite).items())
    report = {"schema": 1, "suite": args.suite, "omp_threads": 1, "revision": args.build_revision,
              "executable": str(executable), "executable_sha256": executable_hash,
              "source_sha256": source_hashes, "fixture_sha256": digest(args.manifest),
              "elapsed_s": time.monotonic()-start, "invocation_elapsed_s": time.monotonic()-invocation_start,
              "preflight_sizing": details, "results": rows}
    evidence, = campaign_evidence(report,args.suite,args.build_revision,executable,args.manifest,output)
    (output/"results.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(*evidence, flush=True)
    return int(evidence[1] != "PASS" or any(row["status"] in ("FAIL", "ERROR") for row in rows))


if __name__ == "__main__":
    raise SystemExit(main())
