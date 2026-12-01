#!/usr/bin/env python3
"""Derive and qualify independent W1 evidence for FWE22.

This program does not call the collision kernel. It evaluates the exact
finite-N occupation generator and the high-order expansion of its own
generator. A failed gate writes its diagnostics and exits nonzero before
running dependent reference stages or writing a qualified C++ header.
"""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import binom

import a4_shared_waves_reference as model

HOLDING_TIMES = np.array([5., 20., 80.])
BASE = Path(__file__).resolve().parent
REFERENCE_REPLICAS = 65536
PILOT_REPLICAS = 1 << 20
FIRST_REVISED_ATTEMPT = 2
SOURCES = ("a4_w1_cumulants.cpp", "a4_w1_counts.cpp", "a4_shared_waves_reference.py", "freeze_a4_w1.py")


def expansion(library_path, rates, *, rtol=1e-11, atol=1e-13):
    """Solve cumulants of the unscaled occupation process through eps^3.

    eps=1/N and K_r=O(eps^(r-1)). The compiled derivative differentiates
    the exact cumulant generating function of the jump generator. No
    finite-N value or regression fit appears in this ODE. The integration
    uses dimensionless time in initial one-particle holding times.
    """
    double_pointer = ctypes.POINTER(ctypes.c_double)
    slots = ctypes.c_uint32
    lib = ctypes.CDLL(str(library_path.resolve()))
    lib.a4_w1_hierarchy_open.argtypes = [double_pointer, double_pointer]
    lib.a4_w1_hierarchy_open.restype = ctypes.c_void_p
    lib.a4_w1_hierarchy_close.argtypes = [ctypes.c_void_p]
    lib.a4_w1_hierarchy_size.argtypes = [ctypes.c_void_p]
    lib.a4_w1_hierarchy_size.restype = slots
    lib.a4_w1_hierarchy_initial.argtypes = [ctypes.c_void_p, double_pointer]
    lib.a4_w1_hierarchy_derivative.argtypes = [ctypes.c_void_p, double_pointer, double_pointer]
    lib.a4_w1_hierarchy_observable.argtypes = [ctypes.c_void_p, ctypes.c_uint, ctypes.c_uint]
    lib.a4_w1_hierarchy_observable.restype = slots
    quantum, kp, km, holding_rate = rates
    plus, minus = (np.array(r, dtype=np.float64) * (quantum / holding_rate) for r in (kp, km))

    def pointer(array):
        return array.ctypes.data_as(double_pointer)

    handle = lib.a4_w1_hierarchy_open(pointer(plus), pointer(minus))
    try:
        initial = np.empty(lib.a4_w1_hierarchy_size(handle))
        lib.a4_w1_hierarchy_initial(handle, pointer(initial))

        def rhs(_, y):
            response = np.empty_like(y)
            lib.a4_w1_hierarchy_derivative(handle, pointer(y), pointer(response))
            return response

        solved = solve_ivp(rhs, (0, HOLDING_TIMES[-1]), initial, t_eval=HOLDING_TIMES,
                           method="DOP853", rtol=rtol, atol=atol)
        if not solved.success:
            raise RuntimeError(solved.message)
        indices = [lib.a4_w1_hierarchy_observable(handle, rank, order)
                   for rank in (1, 2) for order in range(rank - 1, 4)]
        coefficients = solved.y[indices].T
        return coefficients, solved.nfev
    finally:
        lib.a4_w1_hierarchy_close(handle)


def leading_moment_witness(rates):
    """Cross-check the CGF decoder against equation (3.3) directly.

    With K=sum_a k_a v_a e_(j_a)^T, drift F(x)=omega Kx and
    DF=omega K+(Kx)e_omega^T. The separate Lyapunov solve
    dSigma/dt=DF Sigma+Sigma DF^T+sum lambda_a v_a v_a^T
    supplies the deterministic mean and leading variance.
    """
    quantum, kp, km, holding_rate = rates
    dimension = 18
    omega = dimension - 1
    matrix = np.zeros((dimension, dimension))
    reactions = []
    for j in range(1, 16):
        for direction, factor in ((1, kp[j]), (-1, km[j])):
            increment = np.zeros(dimension)
            increment[j] = -1
            increment[j + direction] = 1
            increment[omega] = -direction
            factor *= quantum / holding_rate
            matrix[:, j] += factor * increment
            reactions.append((j, factor * np.outer(increment, increment)))
    initial = np.zeros(dimension + dimension**2)
    initial[8], initial[omega] = 1., 4.

    def rhs(_, values):
        state, covariance = values[:dimension], values[dimension:].reshape(dimension, dimension)
        linear = matrix @ state
        jacobian = state[omega] * matrix
        jacobian[:, omega] += linear
        noise = sum(state[j] * block for j, block in reactions) * state[omega]
        covariance_dot = jacobian @ covariance + covariance @ jacobian.T + noise
        return np.concatenate([state[omega] * linear, covariance_dot.ravel()])

    solution = solve_ivp(rhs, (0, HOLDING_TIMES[-1]), initial, t_eval=HOLDING_TIMES,
                         method="DOP853", rtol=1e-12, atol=1e-14)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.y[[omega, dimension + omega * dimension + omega]].T


def calibration(coefficients, exact_laws, rates):
    """Enforce the declared survivor remainder model on the exact laws.

    At each checkpoint the asymptotic prediction is
      m = m0 + m1/N + m2/N^2 + m3/N^3,
      N Var = v1 + v2/N + v3/N^2.
    The depletion atom is non-perturbative and separately budgeted. The
    calibration uses conditional survivor moments only. The local order,
    hold-out and term-ordering checks precede any target-size ensemble.
    """
    def prediction(n):
        mean_coefficients, variance_coefficients = coefficients[:, :4], coefficients[:, 4:]
        return np.stack([mean_coefficients @ (1 / n**np.arange(4, dtype=float)),
                         variance_coefficients @ (1 / n**np.arange(3, dtype=float))], axis=1)

    records = []
    for n in range(4, 9):
        survivor = np.array([[row["survivor_mean"], n * row["survivor_variance"]]
                             for row in exact_laws if row["particles"] == n])
        error = survivor - prediction(n)
        records.append(dict(particles=n, survivor=survivor.tolist(),
                            signed_error=error.tolist(),
                            scaled_abs_error=(np.abs(error) * [n**4, n**3]).tolist()))
    scaled = np.array([row["scaled_abs_error"] for row in records])
    # The time axis is retained. Fit N^p |R| at each time (p=4 for the
    # mean and p=3 for N Var). First verify N=8 against the N=4..7 fit.
    constants = 2 * scaled.max(axis=0)
    holdout_constants = 2 * scaled[:-1].max(axis=0)
    holdout = scaled[-1] <= holdout_constants
    absolute = np.abs(np.array([row["signed_error"] for row in records]))
    minimum_order = np.array([3.5, 2.5])
    local_order = []
    for n in (6, 7):
        left, right = absolute[n - 4:n - 2]
        # Use the equivalent ratio inequality when a residual is zero.
        # The log-based diagnostic is then undefined and recorded as null.
        passed = right <= left * (n / (n + 1))**minimum_order
        orders = [[-float(np.log(b / a)) / float(np.log1p(1 / n))
                   if a > 0 and b > 0 else None for a, b in zip(x, y)]
                  for x, y in zip(left, right)]
        local_order.append(dict(particles=[n, n + 1], order=orders, passed=passed.tolist()))
    ordering = {}
    targets = {}
    _, kp, km, _ = rates
    # e^(theta S) is a supermartingale whenever exp(theta) <= km_j/kp_j.
    # Stopping at S=4N and using 0<=omega<=12 gives the atom allowances.
    theta = min(np.log(np.asarray(km)[1:16] / np.asarray(kp)[1:16]))
    for n in (32, 128):
        terms_m = np.abs(coefficients[:, :4]) * (1 / n**np.arange(4, dtype=float))
        terms_v = np.abs(coefficients[:, 4:]) * (1 / n**np.arange(3, dtype=float))
        ordered = np.all(terms_m[:, :-1] > terms_m[:, 1:], axis=1) & np.all(
            terms_v[:, :-1] > terms_v[:, 1:], axis=1)
        ordering[n] = ordered.tolist()
        p_max = np.exp(-4 * n * theta)
        atom = np.array([12 * p_max, n * 144 * p_max])
        remainder = constants / np.array([n**4, n**3])
        targets[n] = dict(prediction=prediction(n).tolist(), atom=atom.tolist(),
                          remainder=remainder.tolist(), allowance=(atom + remainder).tolist())
    passed = (all(np.all(gate["passed"]) for gate in local_order)
              and np.all(holdout) and all(all(gate) for gate in ordering.values()))
    return dict(passed=bool(passed), local_order=local_order, minimum_order=minimum_order.tolist(),
                holdout=dict(passed=holdout.tolist(), constants=holdout_constants.tolist(),
                             observed=scaled[-1].tolist()),
                decreasing_terms=ordering, coefficients=coefficients.tolist(),
                remainder_constants=constants.tolist(), exact_survivor_residuals=records, targets=targets)


def rates_for_w1():
    quantum, kp, km = model.g1_setup()
    holding_rate = quantum * 4 * (kp[8] + km[8])
    return quantum, kp, km, holding_rate


def staged_key(stage, attempt, particles):
    """Distinct deterministic stream-key intervals for each ensemble.

    The key's low 43 bits identify the replica. Stage, attempt and N are
    stored above them. This prevents reuse across draws and preserves each
    replica when the simulator is divided between OpenMP threads.
    """
    if not 0 < attempt < 1024:
        raise ValueError("attempt must be in 1..1023")
    return (stage << 61) | (attempt << 51) | (particles << 43)


def simulate(library_path, rates, particles, replicas, key):
    """Integer histograms of q=N omega at the three prescribed times."""
    if not 1 <= replicas <= 1 << 43:
        raise ValueError("reference ensemble exceeds its disjoint key interval")
    double_ptr = ctypes.POINTER(ctypes.c_double)
    int_ptr = ctypes.POINTER(ctypes.c_uint64)
    lib = ctypes.CDLL(str(library_path.resolve()))
    lib.a4_w1_histogram.argtypes = [ctypes.c_uint, ctypes.c_uint64, ctypes.c_uint64,
                                  double_ptr, double_ptr, int_ptr]
    lib.a4_w1_histogram.restype = ctypes.c_int
    quantum, kp, km, holding_rate = rates
    plus, minus = (np.array(row, dtype=np.float64) * (quantum / holding_rate)
                   for row in (kp, km))
    counts = np.zeros((3, 12 * particles + 1), dtype=np.uint64)
    status = lib.a4_w1_histogram(particles, replicas, key, plus.ctypes.data_as(double_ptr),
                                minus.ctypes.data_as(double_ptr), counts.ctypes.data_as(int_ptr))
    if status != 0 or not np.all(counts.sum(axis=1) == replicas):
        raise RuntimeError("independent W1 occupation simulator returned incomplete histograms")
    return counts


def sample_statistics(histogram, particles):
    """Unbiased variance and its fourth-moment SE on the histogram."""
    values = np.arange(histogram.shape[1], dtype=np.longdouble) / particles
    replicas = int(histogram[0].sum())
    weights = histogram.astype(np.longdouble)
    mean = (weights @ values) / replicas
    centered = values[None, :] - mean[:, None]
    var = np.sum(weights * centered**2, axis=1) / (replicas - 1)
    fourth = np.sum(weights * centered**4, axis=1) / replicas
    # Var(s^2) = [mu_4 - sigma^4 (R-3)/(R-1)] / R. Use the plug-in
    # central moments for an ensemble, the actual moments for the exact law.
    pop_var = var * (replicas - 1) / replicas
    variance_se = np.sqrt((fourth - pop_var**2 * (replicas - 3) / (replicas - 1)) / replicas)
    se = np.stack([np.sqrt(var / replicas), particles * variance_se], axis=1)
    return mean, var, fourth, se, values, weights


def binomial_criteria(probability, replicas):
    """Exact tail thresholds and upward/downward detectable multipliers."""
    tail = 1e-9
    lo = int(binom.ppf(tail, replicas, probability))
    while binom.cdf(lo, replicas, probability) > tail:
        lo -= 1
    hi = int(binom.isf(tail, replicas, probability))
    while binom.sf(hi - 1, replicas, probability) > tail:
        hi += 1
    while binom.sf(hi - 2, replicas, probability) <= tail:
        hi -= 1

    def power(rate):
        return binom.cdf(lo, replicas, rate) + binom.sf(hi - 1, replicas, rate)

    # Monotone power on each side far from the accepted null. Bisection
    # reports the continuous 0.999-power factors rather than a rounded grid.
    from scipy.optimize import brentq
    target = 0.999
    return dict(probability=probability, reject_through=lo, reject_from=hi,
                detects_downward_factor=brentq(lambda p: power(p) - target, 0, probability) / probability,
                detects_upward_factor=brentq(lambda p: power(p) - target, probability, 1) / probability)


def validate_count_oracle(histogram, exact):
    """FWE22's N=8 exact law tests, applied first to the independent solver."""
    replicas = int(histogram[0].sum())
    mean, variance, _, _, _, _ = sample_statistics(histogram, 8)
    m0 = np.array([row["mean"] for row in exact])
    v0 = np.array([row["variance"] for row in exact])
    u4 = np.array([row["fourth_central"] for row in exact])
    mean_z = (mean - m0) / np.sqrt(v0 / replicas)
    variance_z = ((variance - v0) /
                  np.sqrt((u4 - v0**2 * (replicas - 3) / (replicas - 1)) / replicas))
    depletion = binomial_criteria(exact[-1]["depletion"], replicas)
    count = int(histogram[-1, 0])
    passed = (np.all(np.abs(mean_z) <= 6) and np.all(np.abs(variance_z) <= 6) and
              depletion["reject_through"] < count < depletion["reject_from"])
    return dict(passed=bool(passed), mean_z=mean_z.astype(float).tolist(),
                variance_z=variance_z.astype(float).tolist(), depleted=count, **depletion)


def needed_replicas(pilot, particles, margin, log_term):
    """Freeze R using the measured moments of the disjoint sizing pilot."""
    mean, variance, fourth, _, _, _ = sample_statistics(pilot, particles)
    # These population moment estimates are for sizing. The gate below uses
    # the realized endpoint sample variances of the precision ensemble.
    var_y = fourth - variance**2
    range_y = np.maximum(mean, 12 - mean)**2
    for power in range(43):
        replicas = REFERENCE_REPLICAS << power
        if replicas > 1 << 43:
            break
        se_m = np.sqrt(variance / replicas)
        se_v = np.sqrt(var_y / replicas)
        width_m = np.sqrt(2 * variance * log_term / replicas) + 28 * log_term / (replicas - 1)
        width_v = (np.sqrt(2 * var_y * log_term / replicas) +
                   7 * range_y * log_term / (3 * (replicas - 1)) + width_m**2 + variance / replicas)
        upper = np.stack([width_m + 4 * se_m, particles * (width_v + 4 * se_v)], axis=1)
        if np.all(upper <= margin):
            return replicas
    raise ValueError("pilot cannot attain the margin within its disjoint key interval")


def empirical_bounds(histogram, particles, log_term):
    """Compute the simultaneous FWE22 mean and N Var comparison widths.

    Each mean event and each squared-deviation event receives alpha/12
    two-sided, hence L=log(48/alpha). For Y=(omega-c)^2, both the empirical
    Var(Y) and its deterministic range are convex in the unknown centre c.
    On the mean event they are bounded by their maximum at the endpoints.
    The corresponding variance width also includes the mean substitution
    error w_m^2 and s^2/R for conversion to the unbiased sample variance.
    """
    replicas = int(histogram[0].sum())
    mean, variance, _, _, values, weights = sample_statistics(histogram, particles)
    w_m = np.sqrt(2 * variance * log_term / replicas) + 28 * log_term / (replicas - 1)
    endpoints = np.stack([mean - w_m, mean + w_m])
    var_y = np.zeros(3, dtype=np.longdouble)
    range_y = np.zeros(3, dtype=np.longdouble)
    for center in endpoints:
        squared = (values[None, :] - center[:, None])**2
        sample_y = np.sum(weights * squared, axis=1) / replicas
        sampled_variance = np.sum(weights * (squared - sample_y[:, None])**2, axis=1) / (replicas - 1)
        var_y = np.maximum(var_y, sampled_variance)
        range_y = np.maximum(range_y, np.maximum(center, 12 - center)**2)
    w_v = particles * (np.sqrt(2 * var_y * log_term / replicas) +
                       7 * range_y * log_term / (3 * (replicas - 1)) + w_m**2 + variance / replicas)
    return np.stack([mean, particles * variance], axis=1), np.stack([w_m, w_v], axis=1)


def header_text(status, diagnostic, reference_hash, source_hashes, evidence_hashes,
                entries, probability, reject_through, reject_from):
    """Bind the compiled verdict and thresholds to the exact reference bytes."""
    assets = [(name, digest, False) for name, digest in sorted(source_hashes.items())]
    assets.extend((name, digest, True) for name, digest in sorted(evidence_hashes.items()))
    sources = ",\n".join(
        f"  {{{json.dumps(name)}, {json.dumps(digest)}, {str(external).lower()}}}"
        for name, digest, external in assets
    )
    return f"""// Generated by freeze_a4_w1.py from the independent A4.8 evidence.
#ifndef SRCSEP_FINITE_WAVE_A4_W1_FROZEN_H
#define SRCSEP_FINITE_WAVE_A4_W1_FROZEN_H
namespace SEP {{ namespace Validation {{ namespace FiniteWaveEnergy {{ namespace A4Reference {{
enum class W1ReferenceStatus {{ Unavailable, Rejected, Qualified }};
constexpr W1ReferenceStatus W1Status = W1ReferenceStatus::{status};
constexpr const char W1ReferenceDiagnostic[] = {json.dumps(diagnostic)};
constexpr const char W1ReferenceInputsSha256[] = "{reference_hash}";
struct W1ReferenceFile {{
  const char* relativePath;
  const char* sha256;
  bool fromEvidenceDirectory;
}};
constexpr W1ReferenceFile W1ReferenceFiles[] = {{
{sources}
}};
struct W1ReferenceRow {{
  unsigned particles;
  double timeS, mean, variance, fourthCentral;
}};
// omega is dimensionless. Variance is unscaled Var(omega).
constexpr W1ReferenceRow W1Reference[] = {{
{entries}
}};
constexpr double W1DepletionProbability = {probability:.17e};
constexpr unsigned W1DepletionRejectThrough = {reject_through};
constexpr unsigned W1DepletionRejectFrom = {reject_from};
}}}}}}}} // namespace SEP::Validation::FiniteWaveEnergy::A4Reference
#endif
"""


def qualified_header_text(exact, scoring, reference_hash, inputs):
    """Canonical serialization of independently qualified C++ thresholds."""
    criteria = binomial_criteria(exact[-1]["depletion"], 32768)
    rows = [[8, row["time_s"], row["mean"], row["variance"], row["fourth_central"]] for row in exact]
    for n, data in scoring.items():
        rows.extend([n, *line] for line in data)
    entries = ",\n".join("  {%d, %.17e, %.17e, %.17e, %.17e}" % tuple(row) for row in rows)
    return header_text("Qualified", "Independent A4.8 references qualified", reference_hash,
                       inputs["source_hashes"], inputs["records"], entries,
                       criteria["probability"], criteria["reject_through"], criteria["reject_from"])


def freeze_rejection(args, outcome, hashes):
    """Publish the rejected calibration and bind its exact bytes to the deck."""
    if outcome["passed"]:
        raise ValueError("a passing calibration cannot produce a rejected deck")
    record = args.rejected_record.resolve()
    digest_path = str(record.relative_to(BASE))
    # The compact receipt preserves the identity of the independent exact
    # laws and expansion without publishing any target-size ensemble.
    atomic_json(record, dict(outcome, derivation_records={
        name: hashlib.sha256((args.evidence / name).read_bytes()).hexdigest()
        for name in ("exact.json", "expansion.json")
    }))
    digest = hashlib.sha256(record.read_bytes()).hexdigest()
    header = header_text(
        "Rejected", "Exact-law A4.8 calibration rejects the prescribed non-increasing W1 survivor remainders",
        digest, {**hashes, digest_path: digest}, {}, "  {0, 0., 0., 0., 0.}", 0., 0, 0
    )
    staged = args.rejected_header.with_suffix(".tmp")
    staged.write_text(header, encoding="ascii")
    staged.replace(args.rejected_header)


def qualification(args, calibrated, exact_laws, rates, source_hashes):
    """Enforce the fixed order of section 7, recording every decision."""
    exact = [row for row in exact_laws if row["particles"] == 8]
    directory = args.evidence / f"attempt-{args.attempt}"
    directory.mkdir()
    alpha = float(np.ldexp(1e-9, -args.attempt))
    if not alpha > 0:
        raise ValueError("attempt alpha underflows")
    atomic_json(directory / "design.json", dict(attempt=args.attempt, alpha=alpha, streams=[
        dict(stage=stage, particles=n, key=staged_key(stage, args.attempt, n))
        for stage, sizes in ((1, (8,)), (2, (32, 128)), (3, (32, 128)), (4, (32, 128)))
        for n in sizes
    ]))

    def draw(stage, particles, replicas):
        key = staged_key(stage, args.attempt, particles)
        print(f"W1 stage {stage}, N={particles}: drawing {replicas} replicas (key {key})", flush=True)
        counts = simulate(args.counts, rates, particles, replicas, key)
        path = directory / f"hist-{stage}-{particles}.npy"
        np.save(path, counts, allow_pickle=False)
        return counts, dict(key=key, replicas=replicas, histogram=path.name,
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest())

    count_validate, record = draw(1, 8, REFERENCE_REPLICAS)
    oracle = validate_count_oracle(count_validate, exact)
    atomic_json(directory / "count-oracle.json", dict(draw=record, comparison=oracle))
    if not oracle["passed"]:
        raise ValueError("independent W1 occupation simulator disagrees with the exact N=8 law")

    # The scoring dataset is frozen first, but no prediction residual from
    # it is formed before the independent precision gate is evaluated.
    margins = {}
    scoring = {}
    scoring_record = {}
    for n in (32, 128):
        hist, record = draw(2, n, REFERENCE_REPLICAS)
        mean, var, fourth, margin, _, _ = sample_statistics(hist, n)
        times_s = HOLDING_TIMES / rates[-1]
        statistics = np.stack([times_s, mean, var, fourth], axis=1).astype(float)
        scoring[n] = statistics.tolist()
        margins[n] = margin
        scoring_record[n] = dict(draw=record, statistics=scoring[n], margin=margin.astype(float).tolist())
    atomic_json(directory / "scoring-reference.json", scoring_record)
    for n in (32, 128):
        if not np.all(calibrated["targets"][n]["allowance"] <= margins[n]):
            raise ValueError(f"FWE22 allowance exceeds the one-third scoring margin at N={n}")

    log_term = np.log(48 / np.longdouble(alpha))
    planned = {}
    for n in (32, 128):
        pilot, record = draw(3, n, PILOT_REPLICAS)
        replicas = needed_replicas(pilot, n, margins[n], log_term)
        planned[n] = dict(draw=record, frozen_precision_replicas=replicas)
    atomic_json(directory / "sizing.json", planned)

    result = {}
    for n in (32, 128):
        reference = calibrated["targets"][n]
        allowance = reference["allowance"] + margins[n]
        hist, record = draw(4, n, planned[n]["frozen_precision_replicas"])
        estimated, width = empirical_bounds(hist, n, log_term)
        discrepancy = estimated - reference["prediction"]
        upper = np.abs(discrepancy) + width
        result[n] = dict(draw=record, passed=bool(np.all(upper <= allowance)),
                         prediction=reference["prediction"], discrepancy=discrepancy.astype(float).tolist(),
                         width=width.astype(float).tolist(), upper=upper.astype(float).tolist(),
                         atom=reference["atom"], remainder=reference["remainder"],
                         allowance=allowance.astype(float).tolist(),
                         spare_margin=(2 * margins[n] - allowance).astype(float).tolist())
    atomic_json(directory / "preflight.json", dict(alpha=alpha, results=result))
    if not all(row["passed"] for row in result.values()):
        raise ValueError("independent FWE22 precision preflight failed")

    # Only now score against the frozen reference ensemble.
    verdict = {}
    for n in (32, 128):
        reference = calibrated["targets"][n]
        observed = np.array(scoring[n])[:, [1, 2]] * [1, n]
        residual = np.abs(observed - reference["prediction"])
        limit = 7 * margins[n] + reference["allowance"]
        verdict[n] = dict(residual=residual.tolist(), limit=limit.astype(float).tolist(),
                          passed=bool(np.all(residual <= limit)))
    input_record = qualification_inputs(args.evidence, directory, rates, source_hashes)
    reference_hash = hashlib.sha256(json.dumps(input_record, sort_keys=True).encode()).hexdigest()
    atomic_json(directory / "result.json", dict(scoring=verdict, inputs=input_record,
                                               reference_sha256=reference_hash))
    if not all(row["passed"] for row in verdict.values()):
        raise ValueError("frozen FWE22 scoring convergence criterion failed")
    if args.qualified_header:
        output = args.qualified_header
        staged = output.with_suffix(".tmp")
        staged.write_text(qualified_header_text(exact, scoring, reference_hash, input_record), encoding="ascii")
        staged.replace(output)


def qualification_inputs(evidence, attempt_dir, rates, source_hashes):
    """Digest the source inputs and the exact, scoring and preflight artifacts."""
    artifacts = [evidence / filename for filename in ("exact.json", "expansion.json", "calibration.json")]
    artifacts += [attempt_dir / filename for filename in
                  ("design.json", "count-oracle.json", "scoring-reference.json", "sizing.json", "preflight.json")]
    artifacts += [attempt_dir / f"hist-{phase}-{n}.npy" for phase, n in
                  ((1, 8), (2, 32), (2, 128), (3, 32), (3, 128), (4, 32), (4, 128))]
    return dict(source_hashes=source_hashes, rates=rates, records={
        str(p.relative_to(evidence)): hashlib.sha256(p.read_bytes()).hexdigest() for p in artifacts
    })


def verify_qualified(args, rates, source_hashes):
    """Refuse stale evidence before a qualified FWE22 run loads the deck."""
    if not args.qualified_header:
        raise ValueError("--verify-qualified requires --qualified-header")
    attempt_dir = args.evidence / f"attempt-{args.attempt}"
    accepted = json.loads((attempt_dir / "result.json").read_text())
    inputs = qualification_inputs(args.evidence, attempt_dir, rates, source_hashes)
    digest = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    if digest != accepted["reference_sha256"] or not all(accepted["scoring"][n]["passed"] for n in ("32", "128")):
        raise ValueError("qualification inputs changed or FWE22 scored nonpassing")
    exact_laws = json.loads((args.evidence / "exact.json").read_text())["states"]
    exact = [row for row in exact_laws if row["particles"] == 8]
    recorded_scores = json.loads((attempt_dir / "scoring-reference.json").read_text())
    scoring = {int(n): data["statistics"] for n, data in recorded_scores.items()}
    expected = qualified_header_text(exact, scoring, digest, inputs)
    if args.qualified_header.read_text(encoding="ascii") != expected:
        raise ValueError("qualified W1 header does not match the checked source and evidence")
    print(f"Qualified W1 sources and evidence verified ({digest})", flush=True)
    return digest


def atomic_json(path, data):
    staged = path.with_suffix(".tmp")
    staged.write_text(json.dumps(data, indent=2) + "\n", encoding="ascii")
    staged.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cumulants", type=Path, help="compiled a4_w1_cumulants shared library")
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--exact-cache", type=Path, help="generated exact-law evidence, checked against source hash")
    parser.add_argument("--counts", type=Path, help="compiled a4_w1_counts shared library for the qualifying steps")
    parser.add_argument("--qualified-header", type=Path, help="write only after all stages have passed")
    parser.add_argument("--rejected-header", type=Path, help="write only after an evaluated calibration FAIL")
    parser.add_argument("--rejected-record", type=Path, help="compact receipt next to the W1 source inputs")
    parser.add_argument("--attempt", type=int, default=FIRST_REVISED_ATTEMPT,
                        help="precision-attempt number for alpha spending, starting at 2")
    parser.add_argument("--verify-qualified", action="store_true", help="check an existing accepted deck without running an ensemble")
    parser.add_argument("--run-verified", nargs=argparse.REMAINDER, help="run argv after verifying the qualified deck")
    args = parser.parse_args()
    if not FIRST_REVISED_ATTEMPT <= args.attempt < 1024:
        parser.error("--attempt must be in 2..1023; the attempt-1 receipt is archived")
    if (args.rejected_header is None) != (args.rejected_record is None):
        parser.error("--rejected-header and --rejected-record must be supplied together")
    hashes = {filename: hashlib.sha256((BASE / filename).read_bytes()).hexdigest() for filename in SOURCES}
    rates = rates_for_w1()
    if args.verify_qualified:
        verify_qualified(args, rates, hashes)
        if args.run_verified is not None:
            if not args.run_verified:
                parser.error("--run-verified needs an executable argv")
            # Pass locations. The callback independently hashes the artifacts.
            environment = dict(os.environ, SRCSEP_FWE22_REFERENCE_DIR=str(args.evidence.resolve()),
                               SRCSEP_FWE22_SOURCE_DIR=str(BASE))
            result = subprocess.run(args.run_verified, env=environment, check=False)
            return result.returncode if result.returncode >= 0 else 128 - result.returncode
        return 0
    if args.run_verified is not None:
        parser.error("--run-verified requires --verify-qualified")
    if not args.cumulants:
        parser.error("--cumulants is required for a new derivation")
    args.evidence.mkdir(parents=True, exist_ok=True)
    if (args.evidence / "calibration.json").exists() or (args.evidence / f"attempt-{args.attempt}").exists():
        raise ValueError("use a fresh evidence directory; existing attempt records are immutable")
    cp, evals = expansion(args.cumulants, rates)
    refined, refined_evals = expansion(args.cumulants, rates, rtol=1e-12, atol=1e-14)
    error = np.max(np.abs(cp - refined), axis=0)
    print(f"W1 expansion across {evals}/{refined_evals} RHS evaluations, largest per-coefficient drifts {error}", flush=True)
    if not np.all(error < 1e-8):
        raise RuntimeError("higher-order W1 cumulants failed the integration refinement check")
    witness_error = np.abs(refined[:, [0, 4]] - leading_moment_witness(rates))
    if not np.all(witness_error < 1e-8):
        raise RuntimeError("W1 cumulants disagree with the independent mean/Lyapunov equations")
    atomic_json(args.evidence / "expansion.json",
                dict(source_hashes=hashes, time_s=(HOLDING_TIMES / rates[-1]).tolist(),
                     coefficients=refined.tolist(), refinement_error=error.tolist(),
                     mean_lyapunov_witness_error=witness_error.tolist(),
                     compiled_cumulants_sha256=hashlib.sha256(args.cumulants.read_bytes()).hexdigest()))
    exact_laws = []
    if args.exact_cache:
        cached = json.loads(args.exact_cache.read_text())
        if cached["generator_sha256"] != hashes["a4_shared_waves_reference.py"]:
            raise ValueError("exact-law cache uses different generator source")
        exact_laws = cached["states"]
        atomic_json(args.evidence / "exact.json", cached)
    else:
        for n in range(4, 9):
            model.w1_exact_master_equation(n, records=exact_laws)
        atomic_json(args.evidence / "exact.json", dict(
            generator_sha256=hashes["a4_shared_waves_reference.py"], states=exact_laws))
    expected = [(n, t / rates[-1]) for n in range(4, 9) for t in HOLDING_TIMES]
    observed = [(row["particles"], row["time_s"]) for row in exact_laws]
    if observed != expected:
        raise ValueError("exact finite-N records have the wrong particle numbers or checkpoints")
    for row in exact_laws:
        fraction = 1 - row["depletion"]
        reconstructed_var = fraction * (row["survivor_variance"] +
                                        row["depletion"] * row["survivor_mean"]**2)
        if (not np.all(np.isfinite(list(row.values()))) or
                abs(row["total_probability"] - 1) > 1e-10 or
                abs(row["mean"] - fraction * row["survivor_mean"]) > 1e-10 or
                abs(row["variance"] - reconstructed_var) > 1e-10):
            raise ValueError("exact finite-N probability or survivor mixture failed its consistency check")
    outcome = calibration(refined, exact_laws, rates)
    outcome["source_hashes"] = hashes
    outcome["attempt"] = args.attempt
    atomic_json(args.evidence / "calibration.json", outcome)
    if not outcome["passed"]:
        if args.rejected_header:
            freeze_rejection(args, outcome, hashes)
        print("FAIL: exact-law local order, hold-out or strict term ordering in the Phase A4 plan failed", flush=True)
        return 1
    print("W1 exact-law remainder calibration passed", flush=True)
    if args.counts:
        qualification(args, outcome, exact_laws, rates, hashes)
    else:
        print("Counts library was not supplied. Only the exact-law calibration was evaluated.", flush=True)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
