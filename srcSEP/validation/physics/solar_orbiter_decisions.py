"""Project jointly calibrated log-observable intervals onto the event decisions.

This layer accepts intervals *after* coverage calibration and application of
the bias budgets. It never infers a tolerance, direction, covariance, or
instrument uncertainty from observed fit. None of the functions reads data.
"""
import math

import numpy as np


LOG_TWO = math.log(2.)
EFFECTS = {"wave": LOG_TWO, "low_contrast": LOG_TWO, "ratio": .675}
TOLERANCES = {"wave": LOG_TWO/2, "inner_low": LOG_TWO, "inner_high": LOG_TWO,
              "outer_low": LOG_TWO, "outer_high": LOG_TWO,
              "low_contrast": LOG_TWO/2, "high_contrast": LOG_TWO/2, "ratio": .3375}


def coordinate_budget(scale, numerical, physical, differential, half_width, *, separate=False):
    """Enforce §7 on log units before assigning a scientific verdict.

    Numerical bias N <= q/6 and the combined physical residual P <= q/3.
    Only the two specified kinds of live/frozen contrast can reserve S
    for the differential continuum or source-angle transfer. No numerical
    or probability term may be counted again in two categories.
    """
    if (scale <= 0 or not all(math.isfinite(x) and x >= 0 for x in
                               (scale, numerical, physical, differential, half_width))):
        raise ValueError("invalid decision scale or uncertainty")
    if separate and scale != LOG_TWO:
        raise ValueError("separate systematic share requires a log-two effect row")
    reserved = scale/6 if separate else scale/2
    return (numerical <= scale/6 and physical <= scale/3 and
            differential <= (LOG_TWO/3 if separate else 0.) and
            sum((numerical, physical, differential)) <= scale-reserved and
            half_width <= scale-sum((numerical, physical, differential)))


def coordinate_names():
    """Six directional effects, three A-minus-B contrasts and 32 deviations."""
    return ([f"{arm}/effect/{k}" for arm in ("A", "B") for k in EFFECTS] +
            [f"A-B/{k}" for k in EFFECTS] +
            [f"{arm}/{mode}/{k}" for arm in ("A", "B") for mode in ("live", "frozen")
             for k in TOLERANCES])


def calibrate_joint_maximum(error_draws, scales):
    """Calibrate a two-sided 95% band for the 41 regular signed coordinates.

    Supply one column per frozen name. Entry (i,k) is the signed estimation
    error for coordinate k in joint replicate i, relative to its known pilot
    truth or predeclared bootstrap center. All columns share each replicate's
    nuisance realization, counts and exposures. Independent pilot scales
    s_k must be frozen before drawing calibration errors. Physical bias is
    handled separately. In particular we do not subtract column sample means
    here: doing so could hide a persistent instrumental or numerical shift.

    If the standardized error vectors for calibration and an independent
    evaluation are exchangeable, rank symmetry gives coverage at least
    j/(n+1) for critical value M_(j), j=ceil(.95(n+1)), where
    M_i=max_k |error_ik|/s_k. This finite-simulation statement is conditional
    on the chosen error law. It cannot qualify that law for spacecraft data.
    """
    width = len(coordinate_names())
    errors = np.asarray(error_draws, dtype=float)
    scales = np.asarray(scales, dtype=float)
    if (errors.ndim != 2 or errors.shape[1] != width or
            scales.shape != (width,) or not np.all(np.isfinite(scales)) or
            np.any(scales <= 0) or not np.all(np.isfinite(errors))):
        raise ValueError("expected finite joint errors and positive frozen coordinate scales")
    count = len(errors)
    rank = (95*(count+1)+99)//100
    if rank > count:
        raise ValueError("insufficient independent draws for 95 percent calibration")
    maxima = np.max(np.abs(errors)/scales, axis=1)
    critical = float(np.partition(maxima, rank-1)[rank-1])
    if not math.isfinite(critical):
        raise ValueError("standardized calibration errors exceed numerical range")
    return critical


def project_intervals(intervals):
    """Compute the 15 decisions from intervals on the 41 signed coordinates.

    Input directional effects are already oriented by the frozen prediction.
    Supply None for an unavailable coordinate. An absent wave measurement
    cannot invalidate a well measured independent particle contrast. D is
    the largest component deviation normalized by its own tolerance. The
    projection handles tied components and deviations straddling zero without
    differentiating the maximum. Strict inequalities implement the contract.
    """
    if set(intervals) != set(coordinate_names()):
        raise ValueError("incorrect signed-coordinate inventory")
    for bounds in intervals.values():
        if bounds is not None and (len(bounds) != 2 or not all(map(math.isfinite, bounds))
                                   or bounds[0] > bounds[1]):
            raise ValueError("invalid simultaneous interval")
    decisions = {}
    for arm in ("A", "B", "A-B"):
        for key, threshold in EFFECTS.items():
            effect = arm != "A-B"
            name = f"{arm}/effect/{key}" if effect else f"A-B/{key}"
            bounds = intervals[name]
            result = "SKIP"
            if bounds is not None:
                lo, hi = bounds
                margin = threshold if effect else threshold/2
                if lo > margin:
                    result = "directional effect" if effect else "different"
                elif hi < -margin:
                    result = "opposite effect" if effect else "different"
                elif -margin < lo and hi < margin:
                    result = "immaterial" if effect else "equivalent"
                else:
                    result = "inconclusive"
            decisions[name] = result
    for arm in ("A", "B"):
        projected = {}
        for family in ("wave", "particle"):
            keys = [k for k in TOLERANCES if (k == "wave") == (family == "wave")]
            for mode in ("live", "frozen"):
                bounds = [intervals[f"{arm}/{mode}/{k}"] for k in keys]
                if any(b is None for b in bounds):
                    continue
                # dist(0,[lo,hi]) is zero when the interval contains zero.
                lower = max(max(0., lo, -hi)/TOLERANCES[k]
                            for k, (lo, hi) in zip(keys, bounds))
                upper = max(max(-lo, hi)/TOLERANCES[k]
                            for k, (lo, hi) in zip(keys, bounds))
                projected[family, mode] = (lower, upper)
            live = projected.get((family, "live"))
            decisions[f"{arm}/agreement/{family}"] = ("SKIP" if live is None else
                "agreement" if live[1] < 1 else "outside tolerance" if live[0] > 1
                else "inconclusive")
        if len(projected) == 4:
            # Both arms and BOTH independent science families enter I.
            # Its lower bound uses the opposite extremum for the live arm.
            low = sum(projected[f, "frozen"][0]-projected[f, "live"][1]
                      for f in ("wave", "particle"))/2
            decisions[f"{arm}/improvement"] = dict(lower=low, established=low > .25)
        else:
            decisions[f"{arm}/improvement"] = "SKIP"
    return decisions


def required_cdf_replicas(half_width, families=1):
    """Bonferroni-DKW simultaneous 95% band for independent equal-weight paths."""
    if not 0 < half_width < 1 or type(families) is not int or families < 1:
        raise ValueError("invalid CDF sizing")
    return math.ceil(math.log(2*families/.05)/(2*half_width**2))


def zero_refusal_replicas(families=1):
    """For zero refusals, P(0 | p=.01)=(.99)^R must be <= .05/m."""
    if type(families) is not int or families < 1:
        raise ValueError("invalid refusal-group count")
    return math.ceil(math.log(.05/families)/math.log1p(-.01))
