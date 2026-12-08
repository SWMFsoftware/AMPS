#!/usr/bin/env python3
"""Reconstruct the signed one-branch B9 work/refusal preflight from archived trials.

Usage: OPENBLAS_NUM_THREADS=1 python3 srcSEP/test/b9/audit_feedback_pilots.py
    --archive test_output/srcSEP/b9-review.gVD2J3
    --continuum test_output/srcSEP/b9-exchange.br1eK3
    --b11-sizing test_output/srcSEP/b11-review/statistics-replay-final.json
    --output test_output/srcSEP/<new receipt>.json

The subprocesses that originally launched the trials are never rerun by this tool.
Every preflight key is retained. An unqualified pair carries no complete work.
"""

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from scipy.stats import beta, chi2, norm

PHYSICS = Path(__file__).resolve().parents[2] / "validation/physics"
sys.path.insert(0, str(PHYSICS))
import b11_legacy_benchmark_reference as kinetics

WINDOW = 2400
# These are the signed legacy experiments. All sampled the forward propagation
# branch on a field-aligned line. The sign below is that of the *anisotropy*.
SERIES = {
    "feedback-100s": (250, 100, 3, (91701, 91702, 91703, 91704)),
    "feedback-50s": (250, 50, 3, (91701, 91702)),
    "feedback-25s": (250, 25, 3, (91701, 91702)),
    "feedback-600": (600, 100, 3, (92701, 92702, 92703, 92704)),
    "feedback-600-refined": (600, 50, 12, (92701, 92702)),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(maxsize=None)
def reference(density, step, resolved, damping, frozen, work_cuts=()):
    """Solve the independent host-time nodal master equation on the native mesh.

    Sixteen native speed midpoints, maximum pitch spacing 0.025 and a 1 J
    spectrum set J_(i,i+1)=G_j W_j (a_i H_i-a_(i+1) H_(i+1)). The work reward
    of a link is V gamma_A v_A p' delta_mu J. The frozen arm uses the same
    law with W_j held at its seed throughout; the coupled arm freezes W only
    within a host batch. Neither reference calls the native collision code.
    """
    fixture, deck = kinetics.read_contract()
    row = kinetics.solve(deck, fixture, resolved=resolved, frozen=frozen,
                         epsilon=-0.2 if damping else 0.2, wave_bins=128,
                         speed_nodes=16, pitch_width=0.025, pitch_grid=128,
                         spectral_order=32, host_step=step, duration=WINDOW,
                         density=density, rtol=1e-9, method="BDF")
    require(row["time_s"][-1] == WINDOW, "reference did not reach the full window")
    if work_cuts:
        # Use the solver's own sampled times, without interpolating across a
        # host boundary where the coupled coefficients are refreshed.
        history = dict(zip(row["time_s"], row["work_j"]))
        return {cut: history[cut] for cut in work_cuts}
    return {"work_j": row["work_j"][-1], "pitch_nodes": row["pitch_nodes"],
            "minimum_seed_remaining": row["minimum_supported_seed_remaining"],
            "pitch_mesh_sha256": row["pitch_mesh_sha256"]}


def summarize(pairs, delta):
    """Refusals count as trial outcomes, never as zero work or missing-at-random.

    For r refusals in n independent full-window pairs, invert the upper tail
    of the binomial exactly: p_U = Beta^{-1}(1-alpha; r+1, n-r). This is a
    marginal 99% descriptive bound; no family allocation or p_max is approved.
    Resource checks/host steps within a key are not extra trials.
    """
    count = len(pairs)
    refusals = sum(any(arm["refused"] for arm in pair.values()) for pair in pairs)
    upper = float(beta.ppf(.99, refusals+1, count-refusals)) if refusals < count else 1.
    complete = [pair for pair in pairs if not any(arm["refused"] for arm in pair.values())]
    contrast = [pair["live"]["work_j"]-pair["frozen"]["work_j"] for pair in complete]
    result = {"attempted_pairs": count, "accepted_pairs": len(complete), "refused_pairs": refusals,
              "refusal_probability_upper_99pct_one_case": upper,
              "mean_complete_pair_work_diagnostic_only_j": statistics.mean(contrast) if contrast else None,
              "unconditional_work_mean_estimable_from_complete_pairs": refusals == 0,
              "conditional_complete_pair_contrasts_j": contrast, "detection_sizing": None}
    if refusals or len(contrast) < 2:
        return result
    # Optimistic screening with *zero unknown bias* and one marginal test. The
    # variance upper bound assumes normal independent paired work. The full
    # scored family, reference uncertainty, equivalence and timing overhead
    # all make this diagnostic lower in scope than a power qualification.
    variance = statistics.variance(contrast)
    upper_var = variance*(count-1)/float(chi2.ppf(.10, count-1))
    z = norm.ppf(.995)+norm.ppf(.90)
    runtime = statistics.mean(sum(arm["timestamp_elapsed_s"] for arm in pair.values())
                              for pair in pairs)
    n = math.ceil((z/abs(delta))**2*upper_var)
    result["detection_sizing"] = {"observed_variance_j2": variance,
        "upper_variance_90pct_j2": upper_var, "paired_process_s_timestamp_estimate": runtime,
        "zero_bias_pairs_one_test_at_upper_variance": n,
        "ideal_eight_slot_h_at_upper_variance": n*runtime/(8*3600)}
    return result


def waveform_and_intervals(mode, step, trace):
    """Check identical resonant law and uninterrupted 2400-s operator exposure."""
    require(mode in ("feedback-growth", "feedback-growth-frozen",
                     "feedback-damping", "feedback-damping-frozen"),
            "unmatched frozen/coupled scattering provider")
    require(step > 0 and WINDOW % step == 0 and
            [int(r["interval"]) for r in trace] == list(range(WINDOW//step)),
            "native trace has missing/duplicate intervals or wrong final time")
    if mode.endswith("-frozen"):
        require(all(float(r["wave_change_magnetic_j"]) == 0 for r in trace),
                "frozen arm changed its wave reservoir")


def native_record(folder, row, density, step, reps, hashes):
    mode = row["mode"]
    require(mode in ("feedback-growth", "feedback-growth-frozen",
                     "feedback-damping", "feedback-damping-frozen"),
            "unmatched frozen/coupled scattering provider")
    require((row["branch"], row["orientation"], row["ranks"], row["workers"]) == (1, 1, 1, 1),
            "unsupported layout or propagation sense")
    case = folder / row["check"]
    request = case / "request.txt"
    fields = request.read_text().split()
    require(fields, "empty native request")
    expected = [fields[0], mode, "1", "1", str(step), str(reps), str(row["seed"])]
    if fields[0] == "srcsep-b9-native-v1":
        require(density == 250, "v1 request has fixed 250 m^-3 density")
    else:
        require(fields[0] == "srcsep-b9-native-v2", "unexpected B9 request version")
        expected.append(str(density))
    require(fields == expected, f"request disagrees with native summary: {case}")
    hashes[str(request)] = digest(request)
    require(hashes[str(request)] == row["request_sha256"], "changed native request")
    log = folder / row["log"]
    hashes[str(log)] = digest(log)
    elapsed = log.stat().st_mtime - request.stat().st_mtime
    require(elapsed > 0, "archived launch timestamps do not support a runtime estimate")
    answer = {"refused": False, "work_j": None, "timestamp_elapsed_s": elapsed}
    if row["status"] == "FAIL" and row["reason"] == "feedback batch refused: finite wave budget":
        message = log.read_text()
        require("B9 batch exceeds available wave energy" in message,
                "refusal lacks a native log witness")
        iterations = re.findall(r"Iteration: (\d+)", message)
        return {**answer, "refused": True, "reason": row["reason"],
                "last_logged_host_iteration": int(iterations[-1]) if iterations else None,
                "first_failing_bin": None}
    require(row["status"] == "PASS" and row["exit_code"] == 0, "undecoded native failure")
    path = case / "report/B9N01/replicate-0/b9-native-rank-0.csv"
    hashes[str(path)] = digest(path)
    with path.open() as stream:
        trace = list(csv.DictReader(stream))
    waveform_and_intervals(mode, step, trace)
    work = math.fsum(float(r["particle_change_total_j"]) for r in trace)
    require(math.isclose(work, row["metrics"]["particle_work_j"], abs_tol=3e-14, rel_tol=2e-13),
            "raw signed work disagrees with campaign summary")
    return {**answer, "work_j": work}


def audit(archive, continuum, sizing):
    hashes = {}
    sources = [Path(__file__), Path(kinetics.__file__), *kinetics.DEPENDENCIES[:3]]
    for path in sources:
        hashes[str(path.resolve())] = digest(path)
    build_path = archive / "build-provenance.json"
    hashes[str(build_path)] = digest(build_path)
    build = json.loads(build_path.read_text())
    binary = archive / "amps"
    hashes[str(binary)] = digest(binary)
    require(hashes[str(binary)] == build["executable_sha256"], "archived B9 executable changed")
    records = {}
    for group, (density, dt, reps, seeds) in SERIES.items():
        folder = archive / group
        summary = folder / "results.json"
        hashes[str(summary)] = digest(summary)
        native = json.loads(summary.read_text())
        require(native["executable_sha256"] == build["executable_sha256"] and
                native["revision"] == build["revision"], "pilot build differs from provenance")
        require((native["density_per_m3"],native["host_step_s"],native["replicas_per_node"])
                == (density,dt,reps), "campaign deck changed")
        cont = continuum / ("feedback-preflight.json" if density == 250 else "feedback-preflight-600.json")
        hashes[str(cont)] = digest(cont)
        converged = json.loads(cont.read_text())
        require(converged["duration_s"] == WINDOW and converged["density_per_m3"] == density,
                "continuum is for a different source or duration")
        by = defaultdict(dict)
        for row in native["results"]:
            storage = row["model"]
            require(storage in ("integrated", "wave-number-resolved"), "unknown wave storage")
            phase = row["mode"].split("-")[1]
            arm = "frozen" if row["mode"].endswith("-frozen") else "live"
            key = (storage, phase, row["seed"])
            require(arm not in by[key], "duplicated arm/seed")
            by[key][arm] = native_record(folder, row, density, dt, reps, hashes)
        expected = {(m,s,k) for m in ("integrated","wave-number-resolved")
                    for s in ("growth","damping") for k in seeds}
        require(set(by) == expected and all(set(arms) == {"live","frozen"} for arms in by.values()),
                "campaign has absent, unexpected or unpaired keys")
        cases = {}
        for model, sign in sorted({(m,s) for m,s,k in by}):
            pairs = [by[model,sign,k] for k in seeds]
            resolved = model == "wave-number-resolved"
            # Cache the physically identical frozen 2400-s history across step
            # refinements; the solver's host_step parameter selects the native
            # speed rule even for the frozen arm. Its wave never changes.
            ref = {"live": reference(density,dt,resolved,sign=="damping",False),
                   "frozen": reference(density,100,resolved,sign=="damping",True)}
            require(ref["live"]["pitch_mesh_sha256"] == ref["frozen"]["pitch_mesh_sha256"],
                    "reference arms have different pitch meshes")
            delta = ref["live"]["work_j"]-ref["frozen"]["work_j"]
            key = ("resolved" if resolved else "integrated")+"-"+sign
            levels = converged["cases"][key]
            independent = [r["coupled"]["kinetic_change_j"]-r["frozen"]["kinetic_change_j"]
                           for r in levels]
            # This difference measures a numerical contribution. It cannot
            # bound finite-marker feedback, missing outcomes, or solver bias.
            known_shift = abs(delta-independent[-1])
            arm_stats = {}
            for arm in ("live","frozen"):
                x = [p[arm]["work_j"] for p in pairs if not p[arm]["refused"]]
                se = statistics.stdev(x)/math.sqrt(len(x)) if len(x) > 1 else None
                arm_stats[arm] = {"complete_arm_count": len(x), "mean_j": statistics.mean(x) if x else None,
                                  "matched_reference_j": ref[arm]["work_j"], "estimated_se_j": se,
                                  "unconditional_mean_available": len(x) == len(pairs)}
            cases[key] = {**summarize(pairs,delta), "seeds": list(seeds), "attempts": pairs,
                "matched_kinetics": ref,"matched_contrast_j": delta, "raw_signed_work_arms": arm_stats,
                "continuum_refinement_contrast_j": independent,
                "observed_mesh_and_batch_shift_j": known_shift,
                "bias_only_headroom_j": abs(independent[-1])-known_shift,
                "finite_weight_bias_bound_j": None, "powered_verdict": "SKIP"}
        records[group] = {"density_per_m3": density, "host_step_s": dt, "representatives": reps,
                          "revision": native["revision"], "native_executable_sha256": native["executable_sha256"],
                          "cases": cases}
    # B11 varied the number of representatives at fixed density and host step.
    # Reconstruct each paired sample from its two arm works. Only the pooled
    # upper variance/cost model (Var=A/N) is quoted for planning; no seed is
    # added to the B9 trials or refusal sample. A large arm shift and a wide
    # pilot interval cannot supply a bound on bias in its mean.
    hashes[str(sizing)] = digest(sizing)
    weekly = json.loads(sizing.read_text())
    pooled = {}
    for sign in ("growth", "damping"):
        projections = weekly["pooled_sizing"][sign]["projections"]
        rows = {}
        for reps in (3, 15, 60):
            mode = "feedback-"+sign
            row = weekly["groups"][f"{mode}:{reps}"]
            require(row["refusals"] == 0 and row["attempted_pairs"] == row["accepted_pairs"] ==
                    len(row["contrasts_j"]) == 4, "weekly archive changed; refusal requires separate treatment")
            actual = [x-y for x,y in zip(row["arm_work_j"][mode], row["arm_work_j"][mode+"-frozen"])]
            require(actual == row["contrasts_j"], "weekly paired work mismatch")
            for arm, role in ((mode,"live"),(mode+"-frozen","frozen")):
                replay = records["feedback-100s"]["cases"]["integrated-"+sign]["matched_kinetics"][role]
                require(abs(replay["work_j"]-row["arm_sample_statistics"][arm]["matched_reference_j"]) < 1e-8,
                        "independent matched-mesh weekly cross-check failed")
            rows[str(reps)] = {"attempted_pairs":4, "refused_pairs":0,
                    "refusal_probability_upper_99pct_one_case":1-.01**.25,
                    "paired_work_j":actual, "signed_arm_statistics":row["arm_sample_statistics"],
                    "projected_wall_h_on_eight_at_upper_variance":
                        projections[str(reps)]["wall_hours_at_upper_variance_on_eight_slots"]}
        pooled[sign] = rows
    return {"schema":"b9-archived-feedback-work-v1","b11_integrated_density250_host100":pooled,"window_s":WINDOW,"records":records,
            "scope":"Forward branch, field-aligned line. Named archive keys only, signed particle work in J.",
            "refusal_policy":"One full window per independently keyed pair within each deck. No pooling of repeated keys across steps, no omitted trials, no replacement or unconditional accepted-only inference.",
            "decision":"SKIP: no frozen risk ceiling, validated total bias allowance, powered contrast, or full two-direction resource certificate.",
            "inputs_sha256":hashes}


def self_test():
    ok = {"refused":False,"work_j":0.5,"timestamp_elapsed_s":1}
    refused = {**ok,"refused":True,"work_j":None}
    d = summarize([{"live":ok,"frozen":ok},{"live":refused,"frozen":ok}],.0006)
    require(d["refused_pairs"] == 1 and d["attempted_pairs"] == 2 and not
            d["unconditional_work_mean_estimable_from_complete_pairs"] and
            d["detection_sizing"] is None and d["conditional_complete_pair_contrasts_j"] == [0],
            "refusal erased or scored")
    trace = [{"interval":i, "wave_change_magnetic_j":0} for i in range(24)]
    waveform_and_intervals("feedback-growth-frozen", 100, trace)
    for mode, rows in (("jokipii",trace),("feedback-growth-frozen",trace[:-1]),
                       ("feedback-damping-frozen",[dict(r,wave_change_magnetic_j=1) for r in trace])):
        try:
            waveform_and_intervals(mode, 100, rows)
        except ValueError:
            continue
        raise AssertionError("unmatched law, incomplete history or driven frozen reservoir admitted")
    all_ok = summarize([{"live":ok,"frozen":ok}]*4,.0006)
    require(abs(all_ok["refusal_probability_upper_99pct_one_case"]-(1-.01**.25)) < 1e-14,
            "zero-refusal exact upper bound")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--continuum", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--b11-sizing", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        print("PASS B9 archived refusal accounting, frozen law and window")
    else:
        if not all((args.archive, args.continuum, args.b11_sizing, args.output)):
            parser.error("supply --archive --continuum --b11-sizing --output, or --self-test")
        result = audit(args.archive, args.continuum, args.b11_sizing)
        with args.output.open("x") as dest:
            json.dump(result, dest, indent=2, allow_nan=False)
            dest.write("\n")
        print(f"PASS B9 historical preflight audit; powered gate SKIP; {args.output}")
