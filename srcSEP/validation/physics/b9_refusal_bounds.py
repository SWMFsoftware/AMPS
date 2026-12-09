"""Wave-budget refusal bounds under the independent continuous-clock law.

These are ideal-law development bounds. A scored native claim additionally
needs a verified arithmetic and keyed-stream bridge and separate treatment
of every other possible reason an interval cannot commit.
"""

import math
import sys

import numpy as np

from b9_batch_reference import transition


def integrated_bound(panels, duration_s, seed_j, guard=1.001):
    """Time-change bound for a fixed shape times one magnetic owner.

    panel work is the per-marker kinetic primitive in J before
    multiplying by its represented count. Within a reversible block,
    total variation to stationary contracts at every effective time.
    The between-grid test bounds all jumps using a dominating Poisson
    process, including jumps in a final provisional batch.
    """
    if not (math.isfinite(duration_s) and duration_s > 0 and
            math.isfinite(seed_j) and seed_j > 0 and math.isfinite(guard) and guard >= 1):
        raise ValueError("invalid integrated refusal bound operands")
    credit = mean = widths_squared = largest_jump = rate = 0.
    for panel, chain, work in panels:
        for block, root, _, _ in chain.blocks:
            inside = (panel.state >= block.start) & (panel.state < block.stop)
            weight = panel.weight[inside]
            if not len(weight):
                continue
            start = panel.state[inside] - block.start
            energy = work[block, 0]
            spread = np.ptp(energy)
            credit += float(weight @ (energy[start] - energy.min())) / 2
            occupancy = np.bincount(start, weight, minlength=len(root))
            stationary = root**2 / (root @ root)
            mean += float(np.abs(occupancy - weight.sum() * stationary).sum()) * spread
            widths_squared += float(weight @ weight) * spread**2
            largest_jump = max(largest_jump, float(weight.max() * np.max(abs(np.diff(energy)))))
            rate += float(len(start) * max(chain.rate[block]))

    horizon = duration_s * (1 + guard * credit / seed_j)
    result = dict(scope="ideal-wave-budget", seed_j=seed_j,
                  effective_horizon_s=horizon, mean_ceiling_j=guard * mean,
                  hazard_ceiling_per_s=guard * rate, largest_jump_j=guard * largest_jump,
                  arithmetic_guard=guard)
    if not largest_jump:
        return dict(result, probability_upper=0., log10_probability_upper=None,
                    reason="no accessible work-changing links")
    threshold = 2 * seed_j / guard
    reserve = threshold / 4
    margin = threshold - reserve - guard * mean
    maximum_mark = guard * largest_jump
    # Use at most one fifth of the reserve in expected Poisson work
    # between cuts. Round down the crossing event count for a valid tail.
    intervals = max(1, math.ceil(horizon * guard * rate * maximum_mark / (.4 * reserve)))
    events = math.floor(reserve / maximum_mark)
    poisson_mean = guard * rate * horizon / intervals
    if margin <= 0 or events <= poisson_mean:
        return dict(result, probability_upper=1., log10_probability_upper=0.,
                    reason="effective-time margin cannot isolate the tail")
    log_grid = math.log(intervals + 1) - 2 * margin**2 / (guard**2 * widths_squared)
    log_between = math.log(intervals) - events * math.log(events / poisson_mean) + events - poisson_mean
    log_bound = float(min(0., np.logaddexp(log_grid, log_between)))
    return dict(result, intervals=intervals, log_grid=log_grid, log_between=log_between,
                probability_upper=max(math.exp(log_bound), np.finfo(float).tiny),
                log10_probability_upper=log_bound / math.log(10),
                reason="ideal first wave-budget refusal")


def independent_clock_guard(particles, interval_s, batches, hazard_per_s,
                            *, significand_bits):
    """Bound Scatter's host-time subtraction guard conditional on IID words.

    The caller supplies an upper hazard in s^-1 for every reachable wave
    and pitch state. This analysis covers binary round-to-nearest, with
    correctly rounded log and normal nonzero clock operands. It neither
    verifies a native build's arithmetic nor asserts IID native streams.
    """
    if (type(particles) is not int or particles <= 0 or
            type(batches) is not int or batches <= 0 or
            not (math.isfinite(interval_s) and interval_s > 0) or
            not (math.isfinite(hazard_per_s) and hazard_per_s > 0) or
            significand_bits not in (53, 64, 113)):
        raise ValueError("invalid native clock enclosure operands")
    cells = 2**53
    lattice_spacing = 1 / cells
    # The rejection sampler keeps mantissas 1,...,2^53-1, hence the
    # largest U is 1-2^-53 and the smallest fresh optical depth exceeds
    # 2^-53 before rounding. The entire (nonnegative) remaining host
    # interval has spacing no greater than spacing(interval_s).
    unit = math.ldexp(1., 1-significand_bits)
    time_ulp_s = math.ldexp(1., math.frexp(interval_s)[1]-significand_bits)
    fresh_wait_lower_s = lattice_spacing*(1-2*unit)/hazard_per_s
    fresh_safe = fresh_wait_lower_s > time_ulp_s
    max_depth = -math.log(lattice_spacing)
    host_depth = interval_s * hazard_per_s
    # One time subtraction, wait division, product and carried-depth
    # subtraction per boundary or mark. Bound absolute errors in optical
    # depth, including rounding of the input log. An episode can span
    # all host cuts. Large operands require an explicitly different proof.
    operation_pad = 16*unit*(max_depth+host_depth)
    risky_depth_width = 2*((batches+1)*operation_pad+hazard_per_s*time_ulp_s)

    # Given all previous words and the other particles' words, withhold
    # this particle's next mark. For each later cut its no-mark evolution
    # gives a fixed cumulative-depth threshold independent of the pending
    # word. A possible underflow lies in a width-w interval around one of
    # these thresholds. Since |d exp(-z)/dz|<=1, at most M*w+2 open-lattice
    # values can land there, including rounded endpoints.
    candidate_probability = min(1., (risky_depth_width+2*lattice_spacing)/(1-lattice_spacing))
    # Stop at the n-th completed clock episode, including a depth that
    # becomes exactly zero by rounded subtraction at a host cut. Either
    # branch uses up that draw's depth to within the per-operation pad.
    # The first n draws then fit inside total optical exposure plus pads.
    # This also bounds the number of draws inspected before the cap. On
    # the IID finite lattice E[exp(-theta*Z)]=E[U^theta] is bounded by
    # the integral from 0 to 1 divided by the open-support fraction.
    episodes = math.ceil(2*batches*host_depth+64)
    available = batches*host_depth+(2*episodes+batches)*operation_pad
    theta = max(0., episodes/available-1.)
    log_count = (math.log(particles)+theta*available-episodes*(math.log1p(theta)+
                                                             math.log1p(-lattice_spacing)))
    cap_tail_upper = max(sys.float_info.min, math.exp(min(0., log_count)))
    carried_upper = min(1., particles*episodes*(batches-1)*candidate_probability)
    return dict(scope="iid-finite-word-clock-guard", significand_bits=significand_bits,
                hazard_upper_per_s=hazard_per_s, host_wait_ulp_s=time_ulp_s,
                fresh_wait_lower_s=fresh_wait_lower_s, fresh_wait_proven=fresh_safe,
                carried_candidate_optical_width=risky_depth_width,
                carried_candidate_probability_upper=candidate_probability,
                episode_cap_per_particle=episodes, episode_cap_tail_upper=cap_tail_upper,
                carried_guard_probability_upper=carried_upper,
                iid_guard_probability_upper=min(1., carried_upper+cap_tail_upper) if fresh_safe else None,
                native_guard_probability_upper=None)


def extrema(lower, upper, total, observable):
    """Extrema of linear work over an occupancy box with fixed block mass."""
    order = np.argsort(observable)

    def allocate(direction):
        slots = upper[direction] - lower[direction]
        extra = np.clip(total - lower.sum() - np.r_[0., np.cumsum(slots[:-1])], 0., slots)
        return float(lower @ observable + extra @ observable[direction])

    return allocate(order), allocate(order[::-1])


def resolved_bound(panels, seed, intervals_s, risk=.008, arithmetic_pad=1e-12):
    """First-exit tube using block counts and telescoping bin payments.

    Enclose the conditional node probabilities with the stochastic-matrix
    norm inequality ||P(h)-Pc(h)||∞ <= h||Q-Qc||∞. Bernstein bounds the
    represented population in a node. Track exact block mass and recover
    all owner energies from the resulting occupancy tube and initial
    kinetic primitives. Return the first bin where the tube is too wide.
    """
    seed, intervals_s = np.asarray(seed, dtype=float), tuple(intervals_s)
    if (seed.ndim != 1 or not np.isfinite(seed).all() or np.any(seed < 0)
            or not intervals_s or any(not math.isfinite(h) or h <= 0 for h in intervals_s)
            or not 0 < risk < 1 or not math.isfinite(arithmetic_pad) or arithmetic_pad <= 0):
        raise ValueError("invalid resolved refusal bound operands")
    mesh = []
    initial_energy = np.zeros_like(seed)
    projection_count = 0
    for panel in panels:
        chain, potential = panel.generator(seed)
        mass = np.bincount(panel.state, panel.weight, minlength=len(chain.rate))
        upper, lower = mass.copy(), mass.copy()
        blocks = []
        for sl, _, _, _ in chain.blocks:
            weights = panel.weight[(panel.state >= sl.start) & (panel.state < sl.stop)]
            if len(weights):
                blocks.append((sl, float(mass[sl].sum()), float(weights @ weights),
                               float(weights.max()), np.flatnonzero(np.ptp(potential[sl], axis=0))))
                projection_count += sl.stop - sl.start
        # Shift each bin primitive by its initial unweighted block
        # value. Only differences affect work, and isolated states are
        # thereby excluded from the sum exactly.
        for sl, _, _, _, _ in blocks:
            potential[sl] -= potential[sl.start]
            initial_energy += mass[sl] @ potential[sl] / 2
        mesh.append((panel, potential, blocks, lower, upper))

    if not projection_count:
        return dict(scope="ideal-wave-budget", probability_upper=0., covered_batches=len(intervals_s))
    log_tail = math.log(2 * (projection_count + np.count_nonzero(seed)) * len(intervals_s) / risk)
    low_energy, high_energy = seed.copy(), seed.copy()
    history = []
    for cut, step in enumerate(intervals_s, 1):
        wave_center = (low_energy + high_energy) / 2
        low_work, high_work = np.zeros_like(seed), np.zeros_like(seed)
        direct_low, direct_high, direct_variance, largest = (np.zeros_like(seed) for _ in range(4))
        for panel, potential, blocks, lower, upper in mesh:
            chain, _ = panel.generator(wave_center)
            extreme, _ = panel.generator(high_energy)
            # Each nearest-neighbor link rate is linear in its own
            # magnetic bin. Taking every bin's upper endpoint maximizes
            # each centered rate difference for this symmetric box.
            norm = 2 * (abs(extreme.left - chain.left) + abs(extreme.right - chain.right))
            probability = transition(chain, step)
            for sl, total, squared_weights, maximum_weight, active in blocks:
                P = probability[sl, sl]
                # Stochastic rows have equal mass. The positive part of
                # their difference is at most half the l1 remainder.
                remainder = min(1., step * float(norm[sl].max()) / 2 + arithmetic_pad)
                lo_p, hi_p = np.maximum(0., P - remainder), np.minimum(1., P + remainder)
                # First and second conditional moments need only an
                # upper variance. Maximize p(1-p) over each interval.
                p_at_max = np.clip(.5, lo_p, hi_p)
                variance = squared_weights * np.max(p_at_max * (1 - p_at_max), axis=0)
                y = maximum_weight * log_tail / 3
                width = y + np.sqrt(y*y + 2 * variance * log_tail)
                means = [extrema(lower[sl], upper[sl], total, P[:, j])
                         for j in range(len(P))]
                lo_mean, hi_mean = np.array(means).T
                slack = total * (remainder + arithmetic_pad)
                for j in active:
                    # Bound the same bin directly as a sum of terminal
                    # marker potentials, avoiding the loss incurred by
                    # adding separate confidence widths over all nodes.
                    f = potential[sl, j] / 2
                    center = P @ f
                    v = np.maximum(0., P @ (f*f)-center**2)
                    scale = float(np.ptp(f))
                    lo, hi = extrema(lower[sl], upper[sl], total, center)
                    direct_low[j] += lo - slack*scale
                    direct_high[j] += hi + slack*scale
                    direct_variance[j] += squared_weights*(float(v.max())+
                                                           (remainder+arithmetic_pad)*scale**2)
                    largest[j] = max(largest[j], maximum_weight*scale)
                lower[sl] = np.maximum(0., lo_mean - slack - width)
                upper[sl] = np.minimum(total, hi_mean + slack + width)
                for j in active:
                    lo, hi = extrema(lower[sl], upper[sl], total, potential[sl, j])
                    low_work[j] += lo / 2
                    high_work[j] += hi / 2
        y = largest * log_tail / 3
        direct_width = y + np.sqrt(y*y + 2*direct_variance*log_tail)
        low_work = np.maximum(low_work, direct_low-direct_width)
        high_work = np.minimum(high_work, direct_high+direct_width)
        # Work is particle energy and the owner is magnetic. Expansion
        # scales with the energy operands and widens each nonzero owner.
        floor = arithmetic_pad * (seed + abs(initial_energy) + abs(high_work))
        low_energy = seed + initial_energy - high_work - floor
        high_energy = seed + initial_energy - low_work + floor
        bad = np.flatnonzero((low_energy < 0) | (high_energy < low_energy))
        history.append(dict(cut=cut, lower_j=low_energy.tolist(), upper_j=high_energy.tolist()))
        if len(bad):
            return dict(scope="ideal-wave-budget", probability_upper=None, covered_batches=cut-1,
                        limiting_cut=cut, limiting_bins=bad.tolist(), history=history)
    return dict(scope="ideal-wave-budget", probability_upper=risk,
                covered_batches=len(intervals_s), history=history)
