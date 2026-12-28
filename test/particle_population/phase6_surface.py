"""Read trajectory collection and reconcile the independent sphere samples."""

from decimal import Decimal, InvalidOperation, localcontext
import math
from typing import NamedTuple

import phase4_metrics as p4
from phase5_response import count, gate, require


LIMIT = Decimal("2e-13")
SIGNS = {"electron": -1, "proton": 1}


def number(value):
    # In particular, retain the precision of the printed long-double sums
    # when subtracting cumulative entries or adding nearly opposite charges.
    try:
        result = Decimal(value)
    except InvalidOperation as exc:
        raise ValueError(f"invalid represented number {value!r}") from exc
    require(result.is_finite(), f"nonfinite represented number {value!r}")
    return result


class Impact(NamedTuple):
    counts: dict
    number_norm: dict
    signed_norm: dict
    retained_norm: Decimal


def impact_ledger(log_lines, steps):
    """Return the cumulative collection record after every push, including launch.

    The lunar wind solver units carry charges of -1 and +1 per represented
    electron and proton, respectively. This makes each species' signed sum
    an absolute represented-number tally in the same units as the face
    ledger. No equal-impact-weight assumption is needed for a treated arm.
    """
    lines = p4.get_lines(log_lines, "WIND_SPHERE_STEP")
    require(len(lines) == steps + 1, "incomplete sphere impact ledger")
    result = []
    with localcontext() as arithmetic:
        arithmetic.prec = 36
        for step, row in enumerate(lines):
            require(len(row) == 6 and row[0] == str(step), f"malformed sphere ledger at push {step}")
            counts = {s: count(k, f"{s} hits") for s, k in zip(SIGNS, row[1:3])}
            charge = {s: number(q) for s, q in zip(SIGNS, row[3:5])}
            weights = {s: charge[s] * SIGNS[s] for s in SIGNS}
            retained = number(row[5])
            gate(all(w >= 0 for w in weights.values()), f"impact charge signs at push {step}")
            if step:
                previous = result[-1]
                for s in SIGNS:
                    k, w = counts[s] - previous.counts[s], weights[s] - previous.number_norm[s]
                    gate(k >= 0 and w >= 0 and bool(k) == bool(w),
                         f"inconsistent impact count and weight increments at push {step} {s}")
            else:
                gate(not any(counts.values()) and not any(weights.values()) and not retained,
                     "sphere store and collection must start at zero")
            gate(abs(retained - sum(charge.values())) <= LIMIT * sum(weights.values()),
                 f"retained charge ledger mismatch at push {step}")
            result.append(Impact(counts, weights, charge, retained))
    return result


def check_launch_cells(cells, grid, config):
    # The seed chooses paired sites inside each octant. Entirely exterior
    # tiles keep every site. An intersected leaf can have a partial census
    # and still contributes its full Cartesian volume to charge integrals.
    radius = config["radius_m"]
    ppc = config["markers_per_fine_cell"]
    for key, cell in cells.items():
        centre, width = grid[key]
        nearest = math.hypot(*(max(abs(x) - width / 2, 0.) for x in centre))
        farthest = math.hypot(*(abs(x) + width / 2 for x in centre))
        observed = cell.electron[0]
        expected = ppc * key[3]**3
        gate(cell.proton[0] == observed and observed <= expected
             and (nearest <= radius or observed == expected)
             and (farthest > radius or observed == 0), f"sphere launch census at leaf {key}")


def surface_output(directory, step, config, impact, previous, weight_unit):
    """Check surface-bin weights against collection, preserving the sample interval."""
    prior_step, prior_impact, prior_bins = previous
    checks = p4.Gates()
    bins, integrated, _ = p4.surface_sample(directory / f"surface-{step}.csv", config, step, None, checks)
    gate(not checks.failures, f"signed surface fluence at push {step}: {checks.failures}")
    summary = {}
    duration = (step - prior_step) * config["step_s"]
    for species in SIGNS:
        cumulative = float(impact.number_norm[species] * weight_unit)
        # Scale by cumulative collection: subtraction of two rounded
        # fluence snapshots can amplify error during a quiet interval.
        limit = p4.BALANCE_TOL * cumulative
        total_error = abs(integrated[species] - cumulative)
        gate(total_error <= limit, f"surface fluence total at push {step} {species}")
        interval_error = interval = count_delta = rate = None
        if step:
            increments = [w - prior_bins[species][key] for key, w in bins[species].items()]
            gate(all(w >= 0 for w in increments), f"decreasing surface fluence at push {step} {species}")
            interval = math.fsum(increments)
            expected_increment = float((impact.number_norm[species] - prior_impact.number_norm[species])
                                       * weight_unit)
            interval_error = abs(interval - expected_increment)
            gate(interval_error <= limit, f"surface fluence interval at push {step} {species}")
            count_delta = impact.counts[species] - prior_impact.counts[species]
            rate = interval / duration
        summary[species] = dict(macro_count=impact.counts[species], interval_macro_count=count_delta,
                                cumulative_number=integrated[species], interval_number=interval,
                                collection_rate_s_inverse=rate,
                                cumulative_charge_C=SIGNS[species] * p4.CHARGE_C * integrated[species],
                                total_error_number=total_error, interval_error_number=interval_error)
    return bins, summary


def charge_output(cells, inventory, impact, weight_unit, step):
    # Use the full Cartesian leaf volume behind each physical charge
    # sample. Compare local mobile charge to the same leaf's independently
    # exported represented species counts before summing signed totals.
    for key, cell in cells.items():
        e, p = cell.electron[1], cell.proton[1]
        gate(abs(cell.mobile_charge_C - p4.CHARGE_C * (p - e)) <= p4.BALANCE_TOL * p4.CHARGE_C * (p + e),
             f"mobile charge census at push {step} leaf {key}")
    mobile = math.fsum(cell.mobile_charge_C for cell in cells.values())
    retained = math.fsum(cell.retained_charge_C for cell in cells.values())
    gross_retained = math.fsum(abs(cell.retained_charge_C) for cell in cells.values())
    charge_unit = float(weight_unit) * p4.CHARGE_C
    expected_retained = float(impact.retained_norm) * charge_unit
    gross_collection = float(sum(impact.number_norm.values())) * charge_unit
    defect = abs(retained - expected_retained)
    gate(defect <= p4.BALANCE_TOL * gross_collection, f"retained charge snapshot at push {step}")
    gate(gross_retained - gross_collection <= p4.BALANCE_TOL * gross_collection,
         f"gross retained charge snapshot at push {step}")
    electron, proton = (inventory[s][1] * p4.CHARGE_C for s in SIGNS)
    total_defect = abs(math.fsum((mobile, retained, electron, -proton, -expected_retained)))
    gate(total_defect <= p4.BALANCE_TOL * (gross_collection + electron + proton),
         f"combined field charge budget at push {step}")
    return dict(mobile_charge_C=mobile, retained_charge_C=retained, gross_retained_charge_C=gross_retained,
                gross_collection_charge_C=gross_collection, retained_charge_error_C=defect,
                total_charge_error_C=total_defect, total_charge_C=math.fsum((mobile, retained)))
