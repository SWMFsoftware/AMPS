#!/usr/bin/env python3
"""Read the 98 linked mixed-gas slab runs and diagnose the historical misses.

All outputs are written to a new directory. Historical comparisons use the
archived steady references and native uncertainties, including for windows
that show a transient. Additional diagnostics never determine a verdict.
"""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import chi2

import goce_drifting_slab as slab
import goce_slab_figure as figure
import goce_slab_moments as theory
from goce_slab_exposure import bounds
from goce_slab_integration import (CAMPAIGNS, DRAG_LIMIT, OXYGEN, carried_gates,
                                   load, require_equal, verify_case, verify_digest, verify_limits)
from goce_slab_round3_runs import native_result
from goce_v4_replicates import REPLICATES, STATES


CHECKED = (OXYGEN, "total")
TOL = 1e-8  # steady oracle and second-moment integration, relative
READBACK = "goce-slab-integration-readback-20261222/report.json"


def archive_inputs(archive, repeats):
    """Verify existing evidence against the integration receipt before use."""
    roots = {k: archive / CAMPAIGNS[k] for k in ("v2_original", "v2_startup", "v4_mixed")}
    old = load(archive / READBACK)["archive_manifest"]
    hashes = {name: digest for name, digest in old.items() if Path(name).parts[0] in
              {root.name for root in roots.values()}}
    for name, digest in hashes.items():
        verify_digest(archive / name, digest)
    roots["v4_repeats"] = repeats
    plans = {k: load(root / "plan.json") for k, root in roots.items()}
    for plan in plans.values():
        verify_limits(plan)
        require_equal(plan["ranks"], 1, "Single-rank campaigns expected")
    original = roots["v2_original"]
    build = load(original / "build.json")
    verify_digest(original / "build.json", plans["v2_original"]["build_receipt_sha256"])
    verify_digest(Path(build["executable"]), build["executable_sha256"])
    verify_digest(slab.PLATE, plans["v2_original"]["mesh_source_sha256"])
    for key in ("v2_startup", "v4_mixed", "v4_repeats"):
        require_equal(plans[key]["executable_sha256"], build["executable_sha256"], "Wrong build")
        base = "v4_mixed" if key == "v4_repeats" else "v2_original"
        verify_digest(roots[base] / "plan.json", plans[key]["original_plan_sha256"])
    if (build["reference_particle_number"] != 500 or build["injection_flux"] != "normal-drift"
            or build["rng"] != "mersenne-twister"):
        raise ValueError("This calculation requires the archived normal-flux MT N500 executable")
    report = load(repeats / "report.json")
    verify_digest(repeats / "plan.json", report["plan_sha256"])
    matrix = [(r["name"], r["replicate"]) for r in plans["v4_repeats"]["trials"]]
    expected = [(state, i+1) for state in STATES for i in range(REPLICATES)]
    require_equal(sorted(matrix), sorted(expected), "Incomplete repeat design")
    for state in STATES:
        verify_digest(roots["v4_mixed"] / state / "result.json", plans["v4_repeats"]["historic"][state])
    # The previous audit predates the repeats. Record their native input and
    # output digests here and additionally reconcile each status and z below.
    names = ("plan.json", "report.json", "result.json", "slab.in", "goce.bdf", "run.status",
             "force.json", "force-history.jsonl", "drag-coefficient-test.dat", "VolumeMesh.dat", "run.log")
    for path in sorted(repeats.rglob("*")):
        if path.name in names or path.name.endswith(".TriangulationExternalNormalVector.bin"):
            hashes[str(path.relative_to(archive))] = slab.digest(path)
    hashes[READBACK] = slab.digest(archive / READBACK)
    return roots, plans, build, hashes


def records(roots, plans):
    """Iterate each native realization once. Exclude the four V5-only jobs."""
    for key, plan in plans.items():
        if key == "v4_repeats":
            for trial in plan["trials"]:
                yield key, roots[key]/trial["path"], trial["name"], trial["spec"], trial["replicate"]
        else:
            for name, case in plan["cases"].items():
                if case.get("v4", True):
                    yield key, roots[key]/name, case.get("case", name), case, case.get("replicate", 0)


def check_weights(work, dt, predicted):
    """Native %e echoes have seven significant digits. Check rounded values."""
    log = (work/"run.log").read_text()
    for label, expected in (("Time Step", dict.fromkeys(slab.MASS, dt)),
                            ("Particle Weight", {s: rate*dt for s, rate in predicted.items()})):
        pairs = re.findall(r"Global "+label+r" \((\w+)\) = (\S+)", log)
        if len(pairs) != len(expected) or set(dict(pairs)) != set(expected):
            raise ValueError(f"Missing native {label} at {work}")
        for gas, value in pairs:
            if f"{expected[gas]:.6e}" != value:
                raise ValueError(f"Wrong {label} for {gas} at {work}")


def check_accounting(force, direction, weight_rates):
    """Check species weights and drag covariance *before* using residuals."""
    gases = force["species"]
    slots = force["sample_length_iterations"]
    rows = {r["name"]: r for r in gases}
    require_equal(set(rows), set(slab.MASS), "Wrong native gas list")
    total = force["total"]
    require_equal(sum(r["hits"] for r in gases), total["hits"], "Hit count did not close")
    for field in ("force_N", "drag_N", "force_covariance_N2", "dp_projection2_sum_N2"):
        summed = np.sum([r[field] for r in gases], axis=0)
        if not np.allclose(total[field], summed, atol=0, rtol=1e-8):
            raise ValueError(f"Mixture {field} failed species closure")
    for name, row in rows.items():
        if not math.isclose(row["hits"]*weight_rates[name]/slots, row["hit_rate_s-1"], rel_tol=1e-9):
            raise ValueError(f"Incorrect physical hit rate for {name}")
    rows["total"] = total
    for name, row in rows.items():
        cov = np.array(row["force_covariance_N2"])
        variance = row["sigma_drag_N"]**2
        if (not math.isclose(direction @ row["force_N"], row["drag_N"], rel_tol=1e-9)
                or not np.allclose(np.diag(cov), np.square(row["sigma_force_N"]), atol=0, rtol=1e-10)
                or not math.isclose(direction @ cov @ direction, variance, rel_tol=1e-9)
                or not math.isclose(row["dp_projection2_sum_N2"]/slots**2, variance, rel_tol=1e-9)):
            raise ValueError(f"Incorrect force or covariance projection for {name}")
    return rows


def reference(case, panels, weight_rates):
    """Check all seven independently integrated force vectors by species."""
    velocity = np.array(case["velocity_m_s"])
    predictions = {}
    for name, m in slab.MASS.items():
        coarse, fine = (theory.steady(panels, velocity, m, case["wall"], case.get("coefficient", {}), order)
                        for order in theory.ORDERS)
        ref = case["reference_force_N"][name]
        error = np.linalg.norm(fine[1]-ref)/np.linalg.norm(ref)
        change = abs(coarse[2]/fine[2]-1)
        if not max(error, change) < TOL:
            raise ValueError(f"Independent slab moments failed to converge for {name}")
        rate = weight_rates[name]
        predictions[name] = dict(hits_per_slot=fine[0]/rate, variance_per_slot_N2=fine[2]*rate,
                                 weight_rate_per_s=rate, force_N=fine[1].tolist(),
                                 force_relative_error=error, second_relative_change=change)
    summed = np.sum([r["force_N"] for r in predictions.values()], axis=0)
    if not np.allclose(summed, case["reference_force_N"]["total"], atol=1e-17, rtol=TOL):
        raise ValueError("Reference mixture does not sum in newtons")
    return predictions


def missing_terms(samples, wall, direction, index, weights):
    """Preserve covariance across faces and species in a common scramble."""
    first = {"specular": 1, "diffuse": 4}[wall]
    lost = samples[:, :, index]
    forces = lost[..., first:first+3]
    rates = lost[..., 0] / np.array(list(weights.values()))[None, :, None]
    estimates = {}
    for gas, name in enumerate((*slab.MASS, "total")):
        f = forces.sum(1) if name == "total" else forces[:, gas]
        h = rates.sum(1) if name == "total" else rates[:, gas]
        drag = f @ direction
        estimates[name] = dict(force=f[:, 1].mean(0), hits_per_slot=h[:, 1].mean(),
                               drag_N=drag[:, 1].mean(), se_N=drag[:, 1].std(ddof=1)/math.sqrt(len(drag)),
                               change_N=drag[:, 1].mean()-drag[:, 0].mean())
    return estimates


def decompose(native, reference_N, expected_hits, variance_N2):
    """Project a compound Poisson fluctuation onto its random count.

    E[D | H] = H * reference / E[H]. The remainder is centered even at
    fixed count. Its unconditional variance is the total variance less
    the count term, using independence of single hits on the convex slab.
    """
    count_variance = reference_N**2/expected_hits
    if not 0 < count_variance < variance_N2:
        raise ValueError("Invalid Poisson count/impulse variance split")
    count = (native["hits"]/expected_hits-1)*reference_N
    impulse = native["drag_N"] - reference_N - count
    return count, impulse, count_variance


def diagnostics(native, case, prediction, slots, loss, direction):
    """One window, with species decompositions summed in physical units."""
    terms = {}
    for name, reference_row in prediction.items():
        expected = slots*reference_row["hits_per_slot"]
        variance = reference_row["variance_per_slot_N2"]/slots
        drag = direction @ case["reference_force_N"][name]
        terms[name] = np.array([expected, variance, *decompose(native[name], drag, expected, variance)])
    terms["total"] = np.sum(list(terms.values()), axis=0)
    for name, (expected, variance, count, impulse, count_var) in terms.items():
        row = native[name]
        ref = np.array(case["reference_force_N"][name])
        nominal = direction @ ref
        se = row["sigma_drag_N"]
        residual = row["drag_N"]-nominal
        if not math.isclose(count+impulse, residual, abs_tol=1e-15*abs(nominal)+1e-9*se):
            raise ValueError("Drag fluctuations do not sum to the measured residual")
        out = dict(gas=name, hits=row["hits"], expected_steady_hits=expected, measured_N=row["drag_N"],
                   steady_N=nominal, native_se_N=se, steady_se_N=math.sqrt(variance),
                   native_z=residual/se, steady_z=residual/math.sqrt(variance),
                   count_N=count, impulse_N=impulse, count_variance_fraction=count_var/variance,
                   count_z=count/math.sqrt(count_var), impulse_z=impulse/math.sqrt(variance-count_var),
                   startup_upper_pct=(100*case["startup_fraction_bound"][name] if "startup_fraction_bound" in case else None))
        if loss:
            lost = loss[name]
            # No correction is applied to observations, native data, gates
            # or uncertainties. These z values compare to an additional
            # finite-time prediction for exactly this sampling window.
            finite = ref-lost["force"]
            out.update(startup_shift_N=-lost["drag_N"], startup_qmc_se_N=lost["se_N"],
                       startup_refinement_change_N=lost["change_N"],
                       startup_shift_pct=-100*lost["drag_N"]/nominal,
                       finite_z=(residual+lost["drag_N"])/se,
                       finite_hits=expected-slots*lost["hits_per_slot"],
                       max_abs_finite_component_z=max(abs((row["force_N"]-finite)/row["sigma_force_N"])))
        yield out


def drag_miss_probability(correlation):
    """Approximate two correlated pointwise drag tests by a bivariate normal."""
    if not 0 <= correlation < 1:
        raise ValueError("Expected the O contribution and a nonzero other-gas variance")
    sd = math.sqrt(1-correlation**2)

    def inside(x):
        low = (-DRAG_LIMIT-correlation*x)/sd
        high = (DRAG_LIMIT-correlation*x)/sd
        return math.exp(-x*x/2)/math.sqrt(2*math.pi)*(ndtr(high)-ndtr(low))
    return 1-quad(inside, -DRAG_LIMIT, DRAG_LIMIT)[0]


def miss_distribution(pairs):
    """Independent-run Poisson-binomial law, retaining dependence *within* a run."""
    pmf = np.ones(1)
    observed, expected = 0, 0.0
    for oxygen, total in pairs:
        require_equal(oxygen["seed"], total["seed"], "Oxygen and total are not paired")
        rho = oxygen["steady_se_N"]/total["steady_se_N"]
        p = drag_miss_probability(rho)
        pmf = np.convolve(pmf, [1-p, p])
        observed += int(max(abs(oxygen["native_z"]), abs(total["native_z"])) > DRAG_LIMIT)
        expected += p
    return dict(runs=len(pairs), observed=observed, expected=expected,
                prob_at_least_observed=pmf[observed:].sum(), pmf=pmf.tolist())


def v2_statistics(rows):
    """Descriptive RMS for the two scored quantities, which share O hits."""
    result = {}
    for key in ("v2_original", "v2_startup"):
        for label in ("early_200", "next_400"):
            part = [r for r in rows if r["campaign"] == key and r["window"] == label and r["gas"] in CHECKED]
            result[key+"_"+label] = dict(
                comparisons=len(part),
                steady_rms_native_se=math.sqrt(np.mean([r["native_z"]**2 for r in part])),
                transient_rms_native_se=math.sqrt(np.mean([r["finite_z"]**2 for r in part])),
                transient_count_rms=math.sqrt(np.mean([(r["hits"]-r["finite_hits"])**2/r["finite_hits"] for r in part])),
                max_abs_transient_z=max(abs(r["finite_z"]) for r in part),
                max_abs_transient_component_z=max(r["max_abs_finite_component_z"] for r in part),
                max_qmc_se_in_native_se=max(r["startup_qmc_se_N"]/r["native_se_N"] for r in part),
                max_abs_refinement_change_in_native_se=max(abs(r["startup_refinement_change_N"])/r["native_se_N"]
                                                           for r in part))
    return result


def v4_statistics(rows):
    """Diagnostics under the independent compound Poisson large-sample limit."""
    result = {}
    for key in ("v4_mixed", "v4_repeats"):
        selected = [r for r in rows if r["campaign"] == key]
        pairs = list(zip(*[[r for r in selected if r["gas"] == gas] for gas in CHECKED]))
        result[key] = miss_distribution(pairs)
        if key == "v4_mixed":
            # Speed clustering was noticed after inspection. Show both the
            # total miss count and the largest cluster among the three
            # original speed groups. This is not a predeclared test.
            groups = [miss_distribution([p for p in pairs if p[0]["speed_ratio"] == ratio])
                      for ratio in (2, 5, 10)]
            peak = max(g["observed"] for g in groups)
            result[key]["speed_group_counts"] = [g["observed"] for g in groups]
            result[key]["prob_max_group_at_least_observed"] = 1-math.prod(sum(g["pmf"][:peak]) for g in groups)
        # All gases are independent under the model. Never count total drag
        # as an eighth observation or pool original and selected fresh runs.
        species = [r for r in selected if r["gas"] != "total"]
        for field in ("steady_z", "count_z", "impulse_z"):
            z = np.array([r[field] for r in species])
            result[key][field] = dict(n=len(z), rms=np.sqrt(np.mean(z*z)),
                                      chi2_upper_tail=chi2.sf(z@z, len(z)))
        result[key]["se_ratio_range"] = [func(r["native_se_N"]/r["steady_se_N"] for r in selected)
                                         for func in (min, max)]
    return result


def analyze(archive, repeats, output):
    output.mkdir(parents=True)
    roots, plans, build, manifest = archive_inputs(archive, repeats)
    fixture = roots["v2_original"]/"specular-s2-a00"/"PT/plots/VolumeMesh.dat"
    grid_sha = slab.digest(fixture)
    box, dt, panels = theory.geometry(fixture)
    _, _, normals, _ = slab.read_slab()
    outcomes, rows, predictions, samples, seed_set = {}, [], {}, {}, set()
    v2 = load(roots["v2_original"]/"result-audited.json")["cases"]
    repetitions = load(repeats/"report.json")
    for key, work, state, case, rep in records(roots, plans):
        plan = plans[key]
        verify_case(work, case, plan)
        verify_digest(work/"PT/plots/VolumeMesh.dat", grid_sha)
        normal_file, = work.glob("amr.sig=*.TriangulationExternalNormalVector.bin")
        if not np.allclose(np.fromfile(normal_file).reshape(-1, 3), normals, atol=1e-13, rtol=0):
            raise ValueError(f"Unexpected mover normal at {work}")
        if case["seed"] in seed_set:
            raise ValueError("Seed reused across campaigns")
        seed_set.add(case["seed"])
        u = np.array(case["velocity_m_s"])
        direction = u/np.linalg.norm(u)
        weight_rates = {gas: theory.weight_rate(box, u, math.sqrt(slab.KB*slab.GAS_K/m),
                                                build["reference_particle_number"])
                        for gas, m in slab.MASS.items()}
        check_weights(work, dt, weight_rates)
        advanced = key.startswith("v4")
        parent = plans["v4_mixed" if advanced else "v2_original"]["cases"][state]
        for field in ("wall", "velocity_m_s", "reference_force_N", "coefficient", "windows", "startup_fraction_bound"):
            require_equal(case.get(field), parent.get(field), f"Changed {field} at {work}")
        if state not in predictions:
            predictions[state] = reference(case, panels, weight_rates)
        stored = load(work/"result.json") if key != "v2_original" else v2[state]
        if advanced:
            # Reuse the linked physical-state and coefficient reader, with
            # the seven actual species. No V6 acceptance test is applied.
            job = dict(case, name=work.name, group=list(slab.MASS), grid_sha256=grid_sha)
            native_result(work, job, "V6")
            windows = case["windows"]
            indices = {len(windows)-1: "final_1000"}
        else:
            windows = plan["windows"] + ([400] if key == "v2_original" else [])
            indices = {3: "early_200", 4: "next_400"}
            if key == "v2_startup":
                indices.update({v: k for k, v in plan["outputs"].items()})
            if tuple(u) not in samples:
                print("Computing missing flux for", state, flush=True)
                samples[tuple(u)] = theory.startup(box, dt, panels, u)
        history = [json.loads(line) for line in (work/"PT/plots/force-history.jsonl").read_text().splitlines()]
        require_equal([(item["output_number"], item["sample_length_iterations"]) for item in history],
                      list(enumerate(windows)), f"Wrong sample schedule at {work}")
        for idx, label in indices.items():
            slots, burn = windows[idx], sum(windows[:idx])-1
            audit = slab.audit(work, work.name, case, dict(plan, windows=windows[:idx+1]))
            status = ""
            if label != "next_400":
                carried_gates(audit, stored["windows"][label] if key == "v2_startup" else stored, str(work))
                status = audit["status"]
                outcomes.setdefault(key+"_"+label, Counter())[audit["status"]] += 1
                if key == "v4_repeats":
                    expected = repetitions["states"][state]
                    require_equal(audit["status"], expected["repeat_native_statuses"][rep-1], "Repeat status changed")
                    for gas in CHECKED:
                        if not math.isclose(audit["species"][gas]["drag_residual_sigma"],
                                            expected["diagnostics"][gas]["native_drag_z"][rep-1], abs_tol=1e-12):
                            raise ValueError("Repeat drag residual changed")
            loss = None
            if label in ("early_200", "next_400"):
                i = theory.TRANSIENT_WINDOWS.index((burn, slots))
                loss = missing_terms(samples[tuple(u)], case["wall"], direction, i, weight_rates)
            native = check_accounting(history[idx], direction, weight_rates)
            for row in diagnostics(native, case, predictions[state], slots, loss, direction):
                rows.append(dict(campaign=key, state=state, speed_ratio=case["oxygen_speed_ratio"],
                                 seed=case["seed"], replicate=rep, burn=burn, slots=slots,
                                 window=label, historical_run_status=status, **row))
    require_equal((len(seed_set), len(predictions), len(samples)), (98, 48, 12), "Incomplete matrix")
    # No finite quadrature that misses all slow molecules can certify a
    # *zero* startup error. At the high-speed O miss also give a rigorous
    # velocity-ball bound from the existing V2 geometric bound evaluator.
    fast_case = "diffuse-s10-a00"
    fast_limit = bounds(roots["v2_original"], fast_case, plans["v2_original"]["cases"][fast_case], 174)
    for name, digest in manifest.items():
        verify_digest(archive/name, digest)
    sources = sorted(Path(__file__).parent.glob("goce_*slab*.py")) + [Path(__file__).with_name("goce_v4_replicates.py")]
    report = dict(native_runs=len(seed_set), new_native_realizations=0, historical_results=outcomes,
                  archive_root=str(archive), archive_sha256=manifest, build=build,
                  diagnostic_revision=subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                              cwd=slab.ROOT, text=True).strip(),
                  source_sha256={p.name: slab.digest(p) for p in sources},
                  scipy=scipy.__version__, numpy=np.__version__, box_m=np.array(box).tolist(), time_step_s=dt,
                  scrambles=theory.SCRAMBLES, scramble_seed_start=theory.FIRST_SCRAMBLE_SEED,
                  points_per_scramble=2**theory.POWER, steady_orders=theory.ORDERS,
                  high_speed_startup_bound=fast_limit, steady_theory=predictions,
                  startup_diagnostics=v2_statistics(rows), drag_diagnostics=v4_statistics(rows))
    slab.write_json(output/"report.json", report)
    with (output/"windows.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    figure.render(output)
    print(outcomes, report["drag_diagnostics"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "repeats", "output"):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    analyze(args.archive.resolve(strict=True), args.repeats.resolve(strict=True), args.output.resolve())
