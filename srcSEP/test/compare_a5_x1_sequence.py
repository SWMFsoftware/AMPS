#!/usr/bin/env python3
"""Audit the A5.7 X1 binary64 sequence with an independent 256-bit replay.

Only the declared SI fixture and keyed integer-stream specification are shared.
The chronological oracle rebuilds every hazard from the physical state after
each firing. It neither imports the C++ evaluator nor reads its selected marks.
"""
import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

from mpmath import mp


def uniforms(seed, key, index):
    """Exact open binary64 uniforms of the specified particle/event stream."""
    mask = (1 << 64) - 1
    stride = 0x9e3779b97f4a7c15

    def mix(word):
        word = (word + stride) & mask
        word = ((word ^ (word >> 30)) * 0xbf58476d1ce4e5b9) & mask
        word = ((word ^ (word >> 27)) * 0x94d049bb133111eb) & mask
        return word ^ (word >> 31)

    state = mix(0x534550524e474b59)
    for position, field in enumerate((seed, key, 0x4657454134, index), 1):
        state = mix(state ^ mix(position) ^ mix(field))
    pair = []
    while len(pair) < 2:
        state = (state + stride) & mask
        mantissa = mix(state) >> 11
        if mantissa:
            pair.append(mp.mpf(mantissa) / (1 << 53))
    return pair


@dataclass
class Particle:
    parallel: object
    perpendicular: object
    position: object
    depth: object
    index: int = 0

    @property
    def cell(self):
        return int(self.position >= 1)


def replay(seed, encoded, margins=None):
    # Lift the binary64 SI constants to mp numbers before evaluating derived
    # inputs. All boosts, clocks and work use the 256-bit working precision.
    c, va, volume, weight = 299792458, 400000, 1000000, 1000000
    m, q, field, mu0 = map(mp.mpf, (1.67262192369e-27, 1.602176634e-19, 5e-9, 1.256637062e-6))
    length, h = 40000000, mp.mpf(1) / 32
    gamma = 1 / mp.sqrt(1 - (mp.mpf(va) / c) ** 2)
    speed = mp.mpf(20000000)
    momentum = m * speed / mp.sqrt(1 - (speed / c) ** 2)

    def energy(p):
        return c * mp.sqrt((m * c) ** 2 + p.parallel ** 2 + p.perpendicular ** 2)

    def boost(p, u):
        # Fixed wave-frame energy E' and momentum modulus p' during a jump.
        e = energy(p)
        pp = gamma * (p.parallel - u * e / c ** 2)
        pw = mp.hypot(pp, p.perpendicular)
        return gamma * (e - u * p.parallel), pw, pp / pw

    particles = [Particle(momentum * mp.mpf(pitch),
                          momentum * mp.sqrt(1 - mp.mpf(pitch) ** 2),
                          mp.mpf(position), mp.mpf(1))
                 for pitch, position in ((0.4, 0.7), (0.2, 0.2), (0.2, 1.2), (0.4, 0.9))]
    branches = (va, -va)
    p_wave = [boost(particles[0], u)[1] for u in branches]
    scales = [q * field * gamma / pw for pw in p_wave]
    k_lo, k_hi = min(scales) / 2, 16 * max(scales)
    base = [8 * weight * gamma * va * pw * h / 2 for pw in p_wave]
    left = base.copy()
    right = [mp.mpf('1.25') * w for w in base]
    # X1 is initialized through a binary64 interface. Independently derive
    # *all* input momenta, bin edges and energies as above, and bound their
    # encoding error (eight binary64 epsilons). Then propagate precisely
    # the encoded deck: even a one-ulp difference in a starting bin can
    # affect a small terminal optical depth. No event, rate or final state
    # from the C++ solver is used as an input to this chronology.
    input_reference = {}
    def canonical(path, ideal):
        if path not in encoded:
            raise ValueError(f"X1 seed {seed}: missing input {path}")
        actual = encoded[path]
        if not (mp.isfinite(actual) and abs(actual-ideal) <= 8 * mp.mpf(2)**-52 * abs(ideal)):
            raise ValueError(f"X1 seed {seed}: SI fixture disagrees with {path}")
        input_reference[path] = ideal
        return actual

    for i, p in enumerate(particles, 1):
        p.parallel = canonical(f'input/phase/{i}/parallel', p.parallel)
        p.perpendicular = canonical(f'input/phase/{i}/perpendicular', p.perpendicular)
    grid = set()
    for cell, spectrum in enumerate((left, right)):
        for branch in range(2):
            prefix = f'input/spectrum/{cell}/{branch}/'
            grid.add((canonical(prefix+'k_lo', k_lo), canonical(prefix+'k_hi', k_hi)))
            spectrum[branch] = canonical(prefix+'magnetic_J', spectrum[branch])
    if len(grid) != 1:
        raise ValueError("X1 fixture requires the same wave-number bounds in both cells and branches")
    k_lo, k_hi = grid.pop()
    waves = [left.copy(), right.copy()]

    def donor_half():
        # Static S tube. The signed upwind flux v_A dt/L takes its donor
        # from the old image on both sides of the shared face (dt = 1 s).
        a, b = waves
        f = mp.mpf(va) / length
        waves[:] = [[a[0] + f * (left[0] - a[0]), a[1] + f * (b[1] - a[1])],
                    [b[0] + f * (a[0] - b[0]), b[1] + f * (right[1] - b[1])]]

    def stream():
        for p in particles:
            p.position += c ** 2 * p.parallel / (energy(p) * length)

    def rates(p):
        marks = []
        for branch, u in enumerate(branches):
            e_wave, pw, z = boost(p, u)
            w = waves[p.cell][branch]
            k_star = q * field * gamma / pw
            lower, upper = k_star / k_hi, k_star / k_lo
            if not lower <= z <= upper or w == 0:
                marks.extend([(mp.mpf(0), None)] * 2)
                continue
            # Eq. (4.1). The local variance rate is 2D, while the drift
            # is D beta. Solve q_up h_up - q_down h_down = D beta and
            # q_up h_up^2 + q_down h_down^2 = 2D. A wall has a single
            # inward link of rate 2D/h_in^2, the Neumann half-cell rule.
            D = (mp.pi * mu0 * q ** 2 * w * c ** 2 * (1-z*z) /
                 (volume * (k_hi-k_lo) * z * gamma * energy(p) * pw))
            beta = -2*z/(1-z*z) - 1/z
            cost = weight * gamma * u * pw / 2
            down, up = min(h, z-lower), min(h, upper-z)
            if cost > 0:
                up = min(up, w / cost)
            else:
                down = min(down, -w / cost)
            for delta, rate in ((-down, D*(2-beta*up)/(down*(up+down)) if down else 0),
                                (up, D*(2+beta*down)/(up*(up+down)) if up else 0)):
                target = z + delta
                # E_pl = gamma(E' + u p' z) gives the signed magnetic
                # payment -w_stat gamma u p' delta/2. No magnetic work is
                # assigned to the other propagation branch.
                marks.append((rate, (gamma * (pw*target + u*e_wave/c**2),
                                     pw * mp.sqrt(1-target**2), w-cost*delta)))
        return marks

    out = input_reference
    event_count = 0
    for start in (0, 2, 4):
        stream()
        donor_half()
        time, cut = mp.mpf(start), mp.mpf(start + 2)
        while time < cut:
            tables = [rates(p) for p in particles]
            totals = [sum(rate for rate, _ in table) for table in tables]
            arrivals = [time + p.depth / total if total else mp.inf
                        for p, total in zip(particles, totals)]
            first = min(range(len(particles)), key=arrivals.__getitem__)
            if margins is not None:
                # Only the first candidate can change the next transition.
                # Compare that candidate to the cut, and if it fires, to
                # each competing event; both elapsed-clock times are in s.
                first_time = arrivals[first]
                if mp.isfinite(first_time):
                    margins.append(('cut', abs(first_time-cut)/max(abs(cut),abs(first_time))))
                    if first_time < cut:
                        margins.extend(('deadline', abs(t-first_time)/max(abs(t),abs(first_time)))
                                       for j,t in enumerate(arrivals) if j!=first and mp.isfinite(t))
            fire = arrivals[first] < cut
            next_time = min(cut, arrivals[first])
            for p, total in zip(particles, totals):
                p.depth -= total * (next_time-time)
            time = next_time
            if not fire:
                break
            p = particles[first]
            prefix = f'event/{event_count}/'
            mark_uniform = uniforms(seed, first+1, p.index)[1]
            cumulative = [mp.mpf(0)]
            for rate, _ in tables[first]:
                cumulative.append(cumulative[-1] + rate/totals[first])
            mark = next(j for j in range(4) if cumulative[j+1] > mark_uniform)
            if margins is not None:
                # CDF operands live in [0,1]. Absolute separation of 1e-12
                # also covers the relative comparison for all four intervals.
                margins.append(('mark', min(abs(mark_uniform-c) for c in cumulative)))
            branch = mark // 2
            readers = [j+1 for j, pp in enumerate(particles)
                       if j != first and pp.cell == p.cell and
                       any(rate for rate, _ in tables[j][2*branch:2*branch+2])]
            out.update({prefix+'key': first+1, prefix+'index': p.index, prefix+'mark': mark,
                        prefix+'cell': p.cell, prefix+'bin': 0, prefix+'component': 2*branch+1, prefix+'time_s': time,
                        prefix+'uniform': mark_uniform, prefix+'waiting/count': len(readers)})
            for j, key in enumerate(readers):
                out[prefix+f'waiting/{j}'] = key
            for j, value in enumerate(cumulative):
                out[prefix+f'cdf/{j}'] = value
            p.parallel, p.perpendicular, waves[p.cell][branch] = tables[first][mark][1]
            p.index += 1
            p.depth = -mp.log(uniforms(seed, first+1, p.index)[0])
            out[prefix+'new_depth'] = p.depth
            for cell, spectrum in enumerate(waves):
                for j, value in enumerate(spectrum):
                    out[prefix+f'magnetic_J/{cell}/{j}'] = value
            for j, pp in enumerate(particles, 1):
                reader = prefix+f'reader/{j}/'
                rr = [rate for rate, _ in rates(pp)]
                out[reader+'rate_per_s'] = sum(rr)
                for k, value in enumerate(rr):
                    out[reader+str(k)] = value
            event_count += 1
        stream()
        if start < 4:
            donor_half()
    out['count'] = event_count
    for j, p in enumerate(particles, 1):
        out[f'depth/{j}'] = p.depth
    out['m2_position_over_L'] = particles[-1].position
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('binary64_trace', type=Path)
    ap.add_argument('comparison', type=Path)
    ap.add_argument('--seed', type=int, help='one explicitly declared unsigned 64-bit effective seed')
    args = ap.parse_args()
    if args.seed is not None and not 0 <= args.seed < 1 << 64:
        ap.error('effective seed must fit an unsigned 64-bit integer')
    seeds = (args.seed,) if args.seed is not None else (*range(8), 64)
    with mp.workprec(256):
        seen = {}
        with args.binary64_trace.open() as source:
            for row in csv.DictReader(source):
                key = (int(row['seed']), row['coordinate'])
                if key in seen:
                    raise ValueError(f'duplicate coordinate {key}')
                # Round-trip the original binary64 before lifting. Reading its
                # 17-digit output as a decimal real would alter exact keys
                # such as the keyed mark uniform by up to half of an ulp.
                seen[key] = mp.mpf(float(row['value']))
        expected = {}
        common_inputs = None
        for seed in seeds:
            inputs = {field: value for (key, field), value in seen.items()
                      if key == seed and field.startswith('input/')}
            if common_inputs is None:
                common_inputs = inputs
            elif inputs != common_inputs:
                raise ValueError(f"X1 seed {seed}: random seed changed the canonical input deck")
            expected.update({(seed, field): value for field, value in replay(seed, inputs).items()})
        if seen.keys() != expected.keys():
            raise ValueError(f'X1 receipt membership differs: {seen.keys() ^ expected.keys()}')
        worst = 0
        failures = []
        with args.comparison.open('w', newline='') as dest:
            writer = csv.writer(dest)
            writer.writerow(('seed', 'coordinate', 'binary64', 'reference_256', 'relative_error', 'limit'))
            for key, ref in expected.items():
                path = key[1]
                # Require exact event topology, uniforms and true zeros. The
                # 1e-13 reference check reserves nine tenths of the engine's
                # accepted 1e-12 allowance for its own arithmetic.
                exact = (path.startswith('count') or '/waiting/' in path or
                         path.split('/')[-1] in {'key', 'index', 'mark', 'cell', 'bin', 'component', 'uniform'})
                limit = (8 * mp.mpf(2)**-52 if path.startswith('input/') else
                         0 if exact or ref == 0 else mp.mpf('1e-13'))
                error = abs(seen[key]-ref) / abs(ref) if ref else abs(seen[key])
                writer.writerow((*key, float(seen[key]), mp.nstr(ref, 78), mp.nstr(error, 12), str(limit)))
                if not mp.isfinite(error) or error > limit:
                    failures.append(key)
                worst = max(worst, error)
        if failures:
            raise ValueError(f'X1 reference mismatch at {failures[:5]}; see {args.comparison}')
        print(f'X1 independent 256-bit replay PASS; {len(seen)} coordinates, '
              f'maximum relative error {mp.nstr(worst, 8)}')


if __name__ == '__main__':
    main()
