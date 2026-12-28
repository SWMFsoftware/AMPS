"""Independent spatial reductions and offline planted-signal controls."""
import math

import numpy as np


AXES = 'xyz'
SCALE = {'B_nT': 1e9, 'E_mV_m': 1e3, 'J_A_m2': 1.}
PLANT_MULTIPLIERS = (.25, 1., 4., 16.)
SIGNED = tuple(f'signed_mean_{axis}' for axis in AXES)


def mean(values, fractions):
    return np.sum(fractions[:, None] * values, axis=0)


def centered(values, fractions):
    # Cancel a constant (e.g., the large guide field) exactly before the
    # weighted sum. A uniform array has identically zero spatial contrast.
    shifted = values - values[0]
    return shifted - mean(shifted, fractions)


def magnitude(values):
    return np.hypot(np.hypot(values[:, 0], values[:, 1]), values[:, 2])


def rms_amplitude(values, fractions):
    # Scale before squaring so even subnormal storage spacings survive
    # when all stored values in a component are exactly zero.
    peak = np.max(np.abs(values))
    return float(peak * np.sqrt(np.sum(fractions * (values / peak)**2))) if peak else 0.


def reductions(delta, fractions):
    amplitude = magnitude(delta)
    decomp = centered(delta, fractions)
    result = dict(vector_rms=rms_amplitude(amplitude, fractions), vector_peak=float(amplitude.max()),
                  centered_vector_rms=rms_amplitude(magnitude(decomp), fractions))
    signed_mean = mean(delta, fractions)
    for i, axis in enumerate(AXES):
        result[f'signed_mean_{axis}'] = float(signed_mean[i])
        result[f'peak_abs_{axis}'] = float(np.max(np.abs(delta[:, i])))
        result[f'rms_{axis}'] = rms_amplitude(delta[:, i], fractions)
        result[f'centered_rms_{axis}'] = rms_amplitude(decomp[:, i], fractions)
    return result


def storage_bounds(left, right, fractions, scale):
    # One full positive-endpoint ULP at each side gives an outward allowance
    # for resolving the stored difference. It says nothing about the solver's
    # accumulated roundoff. Use native SI before conversion to reporting units.
    spacing = (np.spacing(np.abs(left)) + np.spacing(np.abs(right))) * scale
    amplitude = magnitude(spacing)
    result = dict(vector_rms=rms_amplitude(amplitude, fractions), vector_peak=float(amplitude.max()))
    result['centered_vector_rms'] = result['vector_rms']  # Orthogonal projection in the volume-weighted norm.
    mean_bound = mean(spacing, fractions)
    for i, axis in enumerate(AXES):
        result[f'signed_mean_{axis}'] = float(mean_bound[i])
        result[f'peak_abs_{axis}'] = float(spacing[:, i].max())
        result[f'rms_{axis}'] = rms_amplitude(spacing[:, i], fractions)
        result[f'centered_rms_{axis}'] = result[f'rms_{axis}']
    minimum = float(np.min(spacing))
    padding = 1. + 8. * len(fractions) * np.finfo(float).eps
    for key, value in result.items():
        # Keep a positive spacing floor for true zero or subnormal components.
        # Pad the reductions for accumulation of floating-point roundoff.
        result[key] = float(np.nextafter(max(value * padding, minimum), math.inf))
    return result


def compare(left, right, fractions, scale):
    values = reductions((right - left) * scale, fractions)
    resolution = storage_bounds(left, right, fractions, scale)
    # Both arms are independently centred and normalized. Half the squared
    # distance equals 1 - Pearson-style spatial cosine, and avoids the
    # cancellation in 1 - dot if the two patterns are close.
    profiles = [centered(side, fractions) * scale for side in (left, right)]
    norms = [rms_amplitude(magnitude(profile), fractions) for profile in profiles]
    distance = None
    if min(norms) > resolution['centered_vector_rms']:
        normalized_left, normalized_right = (profile / norm for profile, norm in zip(profiles, norms))
        residual = rms_amplitude(magnitude(normalized_right - normalized_left), fractions)
        distance = min(2., residual**2 / 2.)
    return dict(difference=values, storage_resolution=resolution, spatial_shape_distance=distance,
                centered_arm_rms=norms)


def absolute_values(values):
    return {metric: abs(value) for metric, value in values.items()}


def sample_time(step, dt):
    # The sample labels are derived from the completed push, with no interpolation.
    return round(step * dt, 12)


def summarize(history, dt, duplicate_envelope, first_exposed):
    values = history[0]['difference']
    cases = {}
    for metric in values:
        peak = max(history, key=lambda row: abs(row['difference'][metric]))
        storage_max = max(row['storage_resolution'][metric] for row in history)
        control = duplicate_envelope[metric] if duplicate_envelope is not None else None
        crossings = []
        if control is not None and first_exposed is not None:
            for row in history:
                floor = max(control, row['storage_resolution'][metric])
                if row['step'] >= first_exposed and abs(row['difference'][metric]) > floor:
                    crossings.append((row, floor))
        if first_exposed is None or control is None:
            status, note = 'SKIPPED', 'no solved exposure' if first_exposed is None else 'no matched duplicate OFF'
        else:
            status = 'PASS'
            note = 'above both floors at sampled times' if crossings else 'no sampled exceedance of both floors'
        first = crossings[0] if crossings else None
        cases[metric] = dict(
            status=status, assessment=note, peak_abs=abs(peak['difference'][metric]),
            signed_difference_at_peak=peak['difference'][metric], peak_time_s=sample_time(peak['step'], dt),
            storage_resolution_max=storage_max, duplicate_off_abs_max=control,
            observed_floor_envelope=max(storage_max, control) if control is not None else None,
            over_floor_samples=len(crossings) if status == 'PASS' else None,
            first_over_floor_time_s=sample_time(first[0]['step'], dt) if first else None,
            first_crossing_floor=first[1] if first else None)
    return cases


def magnetic_plant(baseline, fractions, duplicate_envelope):
    """Exercise recovery of an analytic signed or balanced offset in B_y.

    The operation is performed in memory on stored source units. The signed
    test adds the same offset to every leaf. The balanced test splits the
    fixed geometric ordering into two sets and uses the known volume ratios
    to give exactly zero real-arithmetic mean and unit centred RMS.
    """
    if len(baseline) < 2:
        return dict(status='SKIPPED', reason='balanced plant requires two nonempty cell sets')
    scale = SCALE['B_nT']
    storage = storage_bounds(baseline, baseline, fractions, scale)
    first = len(baseline) // 2
    lower, upper = math.fsum(fractions[:first]), math.fsum(fractions[first:])
    # Fractions sum to one analytically. Opposite signs ensure no constant
    # shift survives the split in exact arithmetic on the physical volumes.
    balanced = np.r_[np.full(first, math.sqrt(upper / lower)),
                     np.full(len(baseline) - first, -math.sqrt(lower / upper))]
    results = {}
    for label, shape, key in (('uniform', np.ones(len(baseline)), 'signed_mean_y'),
                              ('balanced', balanced, 'centered_rms_y')):
        duplicate_floor = 0. if duplicate_envelope is None else duplicate_envelope[key]
        design_floor = max(storage[key], duplicate_floor)
        trials = []
        for multiple in PLANT_MULTIPLIERS:
            expected = multiple * design_floor
            planted = baseline.copy()
            planted[:, 1] += (expected / scale) * shape
            comparison = compare(baseline, planted, fractions, scale)
            actual = comparison['difference']
            bounds = comparison['storage_resolution']
            # The pattern is calculated from separately rounded volume
            # fractions before it is rounded into the stored field. Allow
            # a relative floating-point error for forming that pattern.
            reduction_roundoff = 8. * np.finfo(float).eps * expected
            mean_truth = expected if label == 'uniform' else 0.
            rms_truth = expected if label == 'balanced' else 0.
            recoverable = (abs(actual['signed_mean_y'] - mean_truth) <=
                           bounds['signed_mean_y'] + reduction_roundoff and
                           abs(actual['centered_rms_y'] - rms_truth) <=
                           bounds['centered_rms_y'] + reduction_roundoff)
            threshold = max(duplicate_floor, bounds[key])
            trials.append(dict(multiple=multiple, intended_amplitude_nT=expected, metric=key,
                               recovered_signed_mean_nT=actual['signed_mean_y'],
                               recovered_centered_rms_nT=actual['centered_rms_y'],
                               metric_floor_nT=threshold, over_floor=bool(abs(actual[key]) > threshold),
                               status='PASS' if recoverable else 'FAIL'))
        status = ('PASS' if all(trial['status'] == 'PASS' for trial in trials) and
                  trials[-1]['over_floor'] else 'FAIL')
        results[label] = dict(status=status, trials=trials, reference_floor_nT=design_floor)
    return dict(status='PASS' if all(value['status'] == 'PASS' for value in results.values()) else 'FAIL',
                scope='offline recovery of planted magnetic snapshot values', patterns=results)
