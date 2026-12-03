"""Source tests for B12 references, observations, and declared evidence."""

from copy import deepcopy
import json
import math
from pathlib import Path
import tempfile
import time
from types import SimpleNamespace

from b12_paired_comparison import (check_resonance, compare_wave_owners, remap, transfer_balance)
from b12_paired_contract import (PHYSICS, SOURCE_CASES, check_native_report, conditions,
                                 digest, fixture, load, validate_readback_pair)


def require(test, reason):
    if not test:
        raise AssertionError(reason)


def reject(call, error, text):
    try:
        call()
    except error as caught:
        require(text in str(caught), f"fault reached the wrong check: {caught}")
    else:
        raise AssertionError(f"fault survived the B12 check: {text}")


def identity(contract):
    receipt = load(PHYSICS / "b12_paired_sizing_receipt.json")
    for name, sha in receipt["b11_refinement_dependencies_sha256"].items():
        require(digest(PHYSICS / name) == sha, f"stale reference dependency {name}")
    require(digest(PHYSICS / "b12_paired_sizing_receipt.py") == receipt["generator_sha256"],
            "stale onset generator")
    return {"inputs": contract["source_inputs"], "open_prerequisites": conditions(contract)}


def projection():
    # Exact rational overlap, including an empty reporting bin and energy
    # in both exterior pieces. Log-width weighting violates the 2 J result.
    require(remap([2, 5], [6], [2, 3, 3, 5]) == ([2, 0, 4], 0), "linear dk projection")
    require(remap([2, 3, 5], [2, 4], [2.5, 4]) == ([3], 3), "clipped exterior accounting")
    require(remap([2, 3], [7], [4, 5]) == ([0], 7), "disjoint support")
    require(remap([2, 3, 5], [0, 9], [2, 3, 5]) == ([0, 9], 0), "identical-grid projection")
    wrong = 6*math.log(3/2)/math.log(5/2)
    require(not math.isclose(wrong, 2, rel_tol=1e-12), "log-width fault undetectable")
    return {"split_magnetic_j": [2, 0, 4], "log_weighted_first_bin_j": wrong}


def resolved_readback():
    a = [[[1., 2.], [3., 4.]], [[0., 0.], [0., 0.]]]
    expected = [[4., 3., 3.], [0., 0., 0.]]
    axes = ([2, 3, 5], [2, 3, 4, 5])
    got, legacy = compare_wave_owners(axes[0], a, axes[1], expected, "resolved", (2, 5))
    require(got == legacy == expected, "A helicity sum or resolved bin mapping")
    shifted = [[4., 0., 6.], [0., 0., 0.]]
    _, bad = compare_wave_owners(axes[0], a, axes[1], shifted, "resolved", (2, 5))
    require(got != bad and sum(got[0]) == sum(bad[0]), "shifted resolved debit escaped bin comparison")
    require(compare_wave_owners(axes[0], a[::-1], axes[1], expected, "resolved", (2, 5))[0] != expected,
            "switched branch escaped bin comparison")
    half = [[[p/2 for p in h] for h in branch] for branch in a]
    require(compare_wave_owners(axes[0], half, axes[1], expected, "resolved", (2, 5))[0] != expected,
            "averaged L/R escaped bin comparison")
    require(compare_wave_owners(axes[0], a, [2, 5], [10, 0], "integrated", (2, 5)) == ([10, 0], [10, 0]),
            "integrated branch sum")
    reject(lambda: compare_wave_owners(axes[0], a, axes[1], expected, "integrated", (2, 5)),
           ValueError, "full physical support")
    return {"resolved_magnetic_j": got, "integrated_magnetic_j": [10, 0]}


def helicity():
    # The expected sign table is independent of the helper. Unequal energy
    # makes an L/R swap observable even if a branch total is conserved.
    energy = {"L": 1., "R": 3.}
    for branch, pitch, expected in ((1, .5, "R"), (1, -.5, "L"), (-1, .5, "L"), (-1, -.5, "R")):
        probe = {"branch": branch, "mu_branch": pitch, "charge_c": 1., "bin": 3, "energy_j": energy,
                 "mu0_h_per_m": 1.256637062e-6, "volume_m3": 2., "width_per_m": 1.}
        record = {"helicity": expected, "bin": 3, "variance_density_t2m": probe["mu0_h_per_m"]*energy[expected]}
        check_resonance(probe, record)
        swapped = "L" if expected == "R" else "R"
        reject(lambda: check_resonance(probe, {**record, "helicity": swapped}),
               AssertionError, "wrong B12 helicity")
        reject(lambda: check_resonance(probe, {**record, "variance_density_t2m":
                                              probe["mu0_h_per_m"]*energy[swapped]}),
               AssertionError, "selected-helicity power")
    check_resonance({"branch": 1, "mu_branch": 0., "charge_c": 1., "bin": None},
                    {"helicity": None, "bin": None, "variance_density_t2m": 0., "magnetic_debit_j": 0.})
    return {"branch_pitch_signs": 4, "power_ratio": 3}


def ledger():
    # Synthetic exact relativistic momenta in a scale where m=c=1:
    # p=3/4 gives E=5/4, p=4/3 gives E=5/3. Four represented particles
    # gain 5/3 J total and must debit 5/6 J from magnetic storage.
    oracle = ([(4, .75, 4/3)], [2.], [7/6], 0., 1., 1.)
    work, magnetic, residual = transfer_balance(*oracle)
    require(abs(residual) < 2e-15 and math.isclose(work, 5/3, rel_tol=1e-15), "closed B12 ledger")
    require(abs(work+magnetic) > .8, "magnetic factor-two fault undetectable")
    require(abs(transfer_balance([(8, .75, 4/3)], *oracle[1:])[2]) > 1.6,
            "duplicated marker weight fault undetectable")
    require(abs(transfer_balance(oracle[0], [2.], [2.], 5/3, 1., 1.)[2]) < 2e-15,
            "frozen-wave holding account")
    return {"work_j": work, "magnetic_j": magnetic, "residual_j": residual}


def onset():
    from b12_paired_sizing_receipt import FIXTURE as B11, PLASMA, SLAB, onset_moments
    actual = onset_moments(*(load(PHYSICS / name) for name in (B11, SLAB, PLASMA)))
    known = load(PHYSICS / "b12_paired_sizing_receipt.json")["candidate_onset"]
    for storage in ("four_spectrum_candidate", "legacy_resolved"):
        for k, value in actual[storage].items():
            require(math.isclose(value, known[storage][k], rel_tol=2e-9),
                    f"independent short-time moment changed: {storage}/{k}")
    return actual


def feedback_limit(solve, cfg, expected):
    """Test the t→0 coefficient, with a check on truncation and solver error."""
    import numpy as np
    times = np.asarray(cfg["extrapolation_cuts_s"])
    checks = []
    for atol in (2e-18, 2e-21):
        result = solve(times.tolist(), atol)
        # The finite-band wall can give sqrt(t) corrections to -Q/t².
        # Fit disjoint early and later triples with constant, sqrt(t)
        # and t terms. At very short times the finite pitch grid can
        # also produce a smooth O(t) correction, represented by this fit.
        ratio = -np.asarray(result["feedback_contrast_j"])/(times*times*expected)
        for index in (slice(0, 3), slice(3, 6)):
            checks.append(float(np.polynomial.polynomial.polyfit(
                np.sqrt(times[index]), ratio[index], 2)[0]))
    error = max(abs(value-1) for value in checks)
    spread = max(checks)-min(checks)
    allowance = cfg["extrapolation_relative_allowance"]
    require(error+spread <= allowance, f"B12 short-time coefficient or extrapolation error: {checks}")
    return {"normalized_intercepts": checks, "max_relative_error": error, "spread": spread}


def kinetics(contract):
    from b11_legacy_benchmark_reference import read_contract
    from b12_paired_reference import histories
    legacy, deck = read_contract()
    cfg = contract["reference"]
    anchor = load(PHYSICS / "b12_paired_sizing_receipt.json")["candidate_onset"]
    all_rows = {}
    for storage in ("polarized", "resolved", "integrated"):
        known = anchor["four_spectrum_candidate" if storage == "polarized" else "legacy_resolved"]
        g = known["mean_fractional_energy_rate_per_s"]
        second = g*g if storage == "integrated" else known["rate_square_mean_per_s2"]
        levels = cfg["pitch_subdivisions"]
        eps = legacy["anisotropy"]
        growth = [histories(deck, legacy, cfg, eps, n, storage, contract["candidate_bins"]) for n in levels]
        # Use the finest common pitch mesh for both signs, and use the
        # independent power integral to score spatial (pitch) refinement.
        damping = histories(deck, legacy, cfg, -eps, levels[-1], storage, contract["candidate_bins"])
        errors = [abs(row["initial_power_j_per_s"]/(g*legacy["initial_magnetic_j"])-1)
                  for row in growth]
        require(errors[0] > errors[1] > errors[2] > 0, f"{storage} pitch onset did not refine: {errors}")
        orders = [math.log(a/b, 2) for a, b in zip(errors, errors[1:])]
        require(min(orders) >= cfg["minimum_pitch_order"], f"{storage} pitch onset order {orders}")
        relative = {}
        limits = {}
        for name, sign, row in (("growth", 1, growth[-1]), ("damping", -1, damping)):
            tol = cfg["onset_moment_relative_allowance"]
            require(math.isclose(row["initial_power_j_per_s"], sign*g*legacy["initial_magnetic_j"], rel_tol=tol),
                    f"{storage} {name} initial power")
            moment = row["initial_second_moment_j_per_s2"]
            require(math.isclose(moment, second*legacy["initial_magnetic_j"], rel_tol=tol),
                    f"{storage} {name} initial second moment")
            cuts = cfg["short_cuts_s"]
            offsets = [abs(q/(-moment*t*t)-1) for t, q in zip(cuts, row["feedback_contrast_j"])]
            relative[name] = offsets
            limits[name] = feedback_limit(
                lambda cuts, atol: histories(deck, legacy, cfg, sign*eps, levels[-1], storage,
                                            contract["candidate_bins"], cuts_s=cuts, rtol=2e-12, atol=atol),
                cfg, second*legacy["initial_magnetic_j"])
        require(max(row["ledger_residual_j"] for row in (*growth, damping)) <= cfg["maximum_closed_ledger_j"],
                f"{storage} independent work ledger")
        all_rows[storage] = {"growth": growth[-1], "damping": damping, "onset_refinement_orders": orders,
                             "short_time_relative_errors": relative, "extrapolated_feedback": limits}
    # The native physical margins remain open. Record the two predicted
    # early differences without applying an equivalence threshold.
    gaps = {}
    start = len(cfg["short_cuts_s"])
    for storage in ("resolved", "integrated"):
        gaps[storage] = {name: [x-y for x, y in zip(
            all_rows["polarized"][name]["magnetic_change_j"][start:],
            all_rows[storage][name]["magnetic_change_j"][start:])] for name in ("growth", "damping")}
    return {"reference_cuts_s": cfg["short_cuts_s"]+cfg["early_cuts_s"], "storage": all_rows,
            "early_branch_change_a_minus_b_j": gaps, "allowances": cfg}


def full_window(contract):
    """Replace the B11 fine-grid proxy with actual independent A histories."""
    from b11_legacy_benchmark_reference import read_contract
    from b12_paired_reference import histories
    legacy, deck = read_contract()
    cfg = contract["reference"]
    window = contract["full_window_reference"]
    known = load(PHYSICS / "b12_paired_sizing_receipt.json")["contrasts_live_minus_frozen_particle_work_j"]
    archive_key = {"resolved": "resolved_128_equal_harmonic_j", "integrated": "integrated_continuous_j"}
    result = {}
    for name, epsilon in (("growth", legacy["anisotropy"]), ("damping", -legacy["anisotropy"])):
        rows = {}
        for storage in ("polarized", "resolved", "integrated"):
            mesh = [histories(deck, legacy, cfg, epsilon, n, storage, contract["candidate_bins"],
                              cuts_s=window["cuts_s"]) for n in window["pitch_subdivisions"]]
            q0, q1 = (row["feedback_contrast_j"][-1] for row in mesh)
            residual = max(row["ledger_residual_j"] for row in mesh)
            require(residual <= cfg["maximum_closed_ledger_j"], f"{storage} {name} full-window energy balance")
            row = {**mesh[-1], "pitch_refinement_delta_j": q1-q0}
            if storage in archive_key:
                expected = known[name][archive_key[storage]]
                # The two independent solvers use different cut partitions.
                # This is a numerical reproducibility allowance on the B11
                # storage reference and never a physical equivalence margin.
                require(math.isclose(q1, expected, rel_tol=window["legacy_reference_relative_allowance"]),
                        f"{storage} {name} full-window B11 comparison: {q1} vs {expected} J")
                row["b11_contrast_j"] = expected
            rows[storage] = row
        a = rows["polarized"]
        contrasts = {
            storage: [x-y for x, y in zip(a["feedback_contrast_j"], rows[storage]["feedback_contrast_j"])]
            for storage in ("resolved", "integrated")}
        # The A/B gaps use matched pitch meshes. Compare each final gap
        # with its own change under the same common pitch refinement.
        sensitivity = {storage: a["pitch_refinement_delta_j"]-rows[storage]["pitch_refinement_delta_j"]
                       for storage in contrasts}
        for storage, gap in contrasts.items():
            require(abs(gap[-1]) > abs(sensitivity[storage]),
                    f"{storage} {name} paired contrast is masked by pitch refinement")
        result[name] = {"histories": rows, "contrast_a_minus_b_j": contrasts,
                        "paired_pitch_refinement_delta_j": sensitivity}
    return {"cuts_s": window["cuts_s"], "allowances": window, "preparations": result}


def evidence_reader(contract, manifest):
    from run_b12_paired_models import native_readiness
    args = SimpleNamespace(manifest=manifest, ranks=[1, 2], jobs=4, timeout_s=60,
                           suite="smoke", build_revision="a"*40)
    nominal = native_readiness(args, time.monotonic())

    def observed(report):
        return check_native_report(report, manifest, args.suite, args.build_revision, args.ranks)[0][1]

    require(observed(nominal) == "PASS" and len(nominal["results"]) == 104, "nominal readiness identity")
    require(observed({**nominal, "results": nominal["results"][1:]}) == "ERROR", "missing case masked")
    require(observed({**nominal, "results": nominal["results"][1:]+nominal["results"][1:2]}) == "ERROR",
            "duplicate case masked")
    require(observed({**nominal, "fixture_sha256": "0"*64}) == "ERROR", "stale report hash masked")
    masked = deepcopy(nominal)
    masked["results"][0]["status"] = "PASS"
    require(observed(masked) == "ERROR", "missing prerequisite was scored")
    reject(lambda: native_readiness(args, time.monotonic()-61), ValueError, "deadline expired")

    case = {**nominal["results"][0]["case"], "cuts_s": [0., 20.]}
    model = case["pairing"]
    common = {"case": case, "domain": contract["domain"], "cell": case["cell"], "outcome": "completed",
              "frame": contract["frame"], "units": contract["units"],
              "cuts": [{"time_s": t, "owner_rank": 0, "owner_count": 1} for t in case["cuts_s"]]}
    a, b = {**common, "model": "four-spectrum"}, {**common, "model": "two-wave-"+model}
    validate_readback_pair(a, b, case, contract)
    reject(lambda: validate_readback_pair(b, a, case, contract), ValueError, "model")
    reject(lambda: validate_readback_pair(a, None, case, contract), ValueError, "both B12")
    reject(lambda: validate_readback_pair(a, {**b, "outcome": "resource-refusal"}, case, contract),
           ValueError, "refused arm")
    reject(lambda: validate_readback_pair(a, {**b, "frame": "wave-frame"}, case, contract), ValueError, "coordinates")
    reject(lambda: validate_readback_pair(a, {**b, "cell": "other"}, case, contract), ValueError, "owner cell")
    reject(lambda: validate_readback_pair(a, {**b, "cuts": b["cuts"][:1]}, case, contract), ValueError, "cuts")
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        artifact = root / "receipt.json"
        gated = deepcopy(contract)
        gated["prerequisites"]["b11-"+model] = {"status": "qualified", "path": artifact.name, "sha256": "0"*64}
        reject(lambda: conditions(gated, root), OSError, artifact.name)
        artifact.write_text("{}")
        reject(lambda: conditions(gated, root), ValueError, "hash or path")
        gated["prerequisites"]["b11-"+model]["sha256"] = digest(artifact)
        artifact.write_text(json.dumps({"schema": 1, "gate": "b11-"+model, "status": "PASS", "domain": "moving"}))
        gated["prerequisites"]["b11-"+model]["sha256"] = digest(artifact)
        reject(lambda: conditions(gated, root), ValueError, "scope differs")
    return {"smoke_keys": len(nominal["results"]), "launches": nominal["launched"]}


def source_report(manifest, selected):
    contract = fixture(manifest)
    tests = dict(zip(SOURCE_CASES, (lambda: identity(contract), projection, resolved_readback, helicity,
                  ledger, onset, lambda: kinetics(contract), lambda: evidence_reader(contract, manifest))))
    if selected == "full-window-reference":
        tests = {selected: lambda: full_window(contract)}
    if selected is not None and selected not in tests:
        raise ValueError("unknown B12 source case: "+selected)
    rows = []
    for key, test in tests.items():
        if selected is not None and key != selected:
            continue
        started = time.monotonic()
        row = {"check": "B12:"+key, "status": "PASS", "reason": ""}
        try:
            row["metrics"] = test()
        except AssertionError as error:
            row.update(status="FAIL", reason=str(error))
        except (ArithmeticError, ValueError, OSError, RuntimeError, KeyError, TypeError, ImportError) as error:
            row.update(status="ERROR", reason=str(error))
        row["duration_s"] = time.monotonic()-started
        rows.append(row)
    return {"schema": 1, "fixture_sha256": digest(manifest), "source_inputs": contract["source_inputs"],
            "suite": "source", "results": rows}
