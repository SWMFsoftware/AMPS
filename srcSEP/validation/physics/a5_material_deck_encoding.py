"""A5 numerical input contract for the affine provider and single-tube wave grid.

These functions derive serialized binary64 *inputs*. The continuum, donor,
particle and crossing-integral references remain independent of their AMPS
implementations. A geometry-only compiled readback checks these encodings
before either model or collision estimator is run on a nominal fixture.
"""
import math


def centered_grid(physical_edges):
    """Place N equal-log-width cells on the requested physical interval.

    The snapshot accepts centers and Delta ln k. Converting requested edges
    to that representation and decoding it makes two distinct roundings.
    Save both grids so the edge used in the libm probe equals the production
    edge bit-for-bit. Physical-rate shifts belong to the encoding budget.
    """
    n = len(physical_edges) - 1
    if n < 1 or any(not (math.isfinite(k) and k > 0) for k in physical_edges):
        raise ValueError("invalid A5 physical k edges")
    if any(x >= y for x, y in zip(physical_edges, physical_edges[1:])):
        raise ValueError("unordered A5 physical k edges")
    width = math.log(physical_edges[-1] / physical_edges[0]) / n
    first = math.sqrt(physical_edges[0] * physical_edges[1])
    centers = [first * math.exp(j * width) for j in range(n)]
    edges = [math.exp(math.log(first) + (j - .5) * width) for j in range(n + 1)]
    return dict(physical_edges_per_m=physical_edges, centers_per_m=centers,
                log_width=width, published_edges_per_m=edges)


def require_grid(record, published_edges):
    expected = centered_grid(record['physical_edges_per_m'])
    if record != expected or published_edges != expected['published_edges_per_m']:
        raise ValueError("A5 published k edges/centers differ from the declared binary64 encoding")


def split_intervals(horizon, host_steps, rate):
    """Retain the driver's actual plasma-time endpoints and integrated strain.

    While Fxx=1+a*t, integral(bb:grad U)=log(1+a*dt/(1+a*t)). Each host
    cut adds one binary64 Dt to its previous cut. Computing n*Dt as an
    ideal high-precision time would give different libm operands.
    """
    t = 0.
    dt = horizon / host_steps
    rows = []
    for _ in range(host_steps):
        mid, end = t + dt / 2, t + dt
        for left, right in ((t, mid), (mid, end)):
            duration = right - left
            strain = math.log1p(rate * duration / (1 + rate * left))
            rows.append(dict(begin_s=left, end_s=right, duration_s=duration, strain=strain))
        t = end
    return rows


def require_intervals(horizon, rate, rows):
    if len(rows) != 8:
        raise ValueError("L1-X needs eight material half steps")
    for expected, row in zip(split_intervals(horizon, 4, rate), rows):
        if row['interval_s'] != [expected['begin_s'], expected['end_s']] or (
                row['duration_s'] != expected['duration_s'] or row['log_stretch'] != expected['strain']):
            raise ValueError("L1-X strain or half-step time differs from its binary64 inputs")
