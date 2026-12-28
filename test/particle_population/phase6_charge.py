"""Which OFF charge records can constrain a sphere wind edit?

The controller only acts on coarse leaves at least two coarse widths
outside the refined patch. The OFF reference can vanish inside the
absorber. Rather than dropping zero denominators, reconstruct the actual
support from the independent replay's hanging-corner trace. A leaf whose
masters are disjoint from *all possible* edits has exactly zero direct
charge change. This says nothing about later transport of the survivors.
"""
import csv
from collections import defaultdict
from decimal import Decimal, localcontext
from itertools import product

from phase5_cases import digest
from phase5_response import require


def stencil(observer, ranks, arm):
    """Construct the leaf support and the constrained edit-incidence map.

    Integer coordinates count fine spacings from the domain minimum in
    each direction. Width two identifies a physical coarse cell, width
    one a fine child. Identical cells on two owners would corrupt the
    factor-eight sum in the prefix bound. Reject that case independently
    of the particle and global count checks.
    """
    require(arm in ('downstream', 'impulse', 'lateral'), 'unknown charge mask')
    hashes = {}
    for line in (observer/'SHA256SUMS').read_text().splitlines():
        sha, name = line.split('  ', 1)
        require(name not in hashes, 'duplicate OFF receipt')
        hashes[name] = sha
    cells, nodes = {}, {}
    corners = defaultdict(dict)
    for rank in range(ranks):
        path = observer/f'population_trace_v1-r{rank}.tsv'
        require(digest(path) == hashes[path.name], 'OFF trace hash mismatch')
        with path.open(newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                leaf, h, c, m = (int(row[k]) for k in ('leaf', 'width', 'corner', 'master'))
                xyz = tuple(int(row[k]) for k in 'ijk')
                require(0 <= c < 8 and 0 <= m < 7945 and
                        cells.setdefault(leaf, (rank, xyz, h)) == (rank, xyz, h),
                        'inconsistent cell owner, width or corner')
                w = float(row['factor'])
                trace = corners[leaf, c]
                require(m not in trace and w in (.25, .5, 1.), 'invalid or duplicated constraint')
                trace[m] = w
                if w == 1.:
                    point = tuple(x + h*((c >> d) & 1) for d, x in enumerate(xyz))
                    require(nodes.setdefault(m, point) == point, 'inconsistent master coordinate')
    expected = {(xyz, 2) for xyz in product(range(0, 32, 2), repeat=3)
                if not all(8 <= u < 24 for u in xyz)}
    expected.update((xyz, 1) for xyz in product(range(8, 24), repeat=3))
    require(set(cells) == set(range(7680)) and {(x, h) for _, x, h in cells.values()} == expected
            and len(nodes) == len(set(nodes.values())) == 7945, 'invalid C16 trace coverage')

    # A coarse corner on this geometry has one independent master.
    # A fine hanging corner can touch two or four coarse masters.
    # Verify the complete multilinear trace, including support beyond
    # the leaf. A missing small contribution could hide a reachable zero.
    eligible = set()
    occupied = defaultdict(set)
    contributors = defaultdict(int)
    for leaf, (_, xyz, h) in cells.items():
        i, j, k = xyz
        editable = h == 2 and (i < 4 or (arm == 'lateral' and i < 24 and
                                           (min(j, k) < 4 or max(j, k) >= 28)))
        if editable:
            eligible.add(leaf)
        for c in range(8):
            trace = corners[leaf, c]
            point = tuple(x + h*((c >> d) & 1) for d, x in enumerate(xyz))
            if h == 1 and any(u in (8, 24) for u in point):
                support = set(product(*[(u-1, u+1) if u % 2 else (u,) for u in point]))
            else:
                support = {point}
            require({nodes[m] for m in trace} == support and
                    all(w * len(support) == 1. for w in trace.values()), 'wrong master support')
            occupied[leaf].update(trace)
            if editable:
                for master in trace:
                    contributors[master] += 1
    require(len(eligible) == (1632 if arm == 'lateral' else 512) and
            max(contributors.values()) <= 8, 'unsupported charge stencil or mask')
    # Each active row uses local coarse indices rather than the mesh
    # iterator's global leaf number. Join by position, never file order.
    edits = {tuple(x//2 for x in cells[leaf][1]):
             tuple(next(iter(corners[leaf, c])) for c in range(8)) for leaf in eligible}
    return {leaf: support for leaf, support in occupied.items()
            if not support.isdisjoint(contributors)}, edits


def affected_leaves(observer, ranks, arm):
    return set(stencil(observer, ranks, arm)[0])


def enclosed_prefix(records, edits, first, end):
    """Accumulate all rank and cell contributions before measuring a prefix.

    This is the sharper fallback when the triangle bound over all cells
    and all time is inconclusive. A pair of opposite edits on a shared
    node in the SAME push cancels. Opposite edits in different pushes
    must preserve the earlier peak. We work in the weight units of the
    receipts until after summation, since no physical scale depends on
    rank, cell or step. The caller has already verified file completeness,
    each signed enclosure, active counts and total removed particles.
    """
    # Logs have 21 significant decimal digits. Expand each serialized
    # endpoint by 1e-18 of its magnitude, also covering the error from
    # the 70-digit accumulator with fewer than 8*1200 terms per master.
    # Use gross magnitudes, never the potentially tiny cancelled sum.
    by_time = defaultdict(dict)
    for row in records:
        step = int(row['push'])
        point = tuple(int(row[key]) for key in 'ijk')
        require(point in edits and step <= end and step > 0, 'invalid edited cell or clock')
        if step < first:
            continue
        require(point not in by_time[step], 'duplicate cold edit')
        by_time[step][point] = row
    peaks = defaultdict(lambda: (Decimal(0), Decimal(0)))
    sums = defaultdict(lambda: (Decimal(0), Decimal(0)))
    with localcontext() as arithmetic:
        arithmetic.prec = 70
        for step in sorted(by_time):
            touched = set()
            for point, row in by_time[step].items():
                for j, m in enumerate(edits[point]):
                    low, high = (Decimal(row[f'{label}{j}']) for label in ('lo', 'hi'))
                    require(low.is_finite() and high.is_finite() and low <= high,
                            'invalid edit endpoints')
                    pad = max(abs(low), abs(high))*Decimal('1e-18')
                    l, h = sums[m]
                    sums[m] = (l + low - pad, h + high + pad)
                    touched.add(m)
            for m in touched:
                low, high = sums[m]
                # Magnitude of an interval straddling zero has lower
                # bound zero, irrespective of the reported centre.
                a, b = peaks[m]
                peaks[m] = (max(a, low, -high), max(b, -low, high))
    return peaks


def matched_certificate(home, directory, ranks, arm, steps, unit, limit):
    """Test the original leaf criterion with actual paired histories.

    Use only for a full-length tape beginning at launch. A lower bound
    on an early OFF prefix alone cannot establish a measured violation.
    Compare each leaf against its own peak OFF defect on its own masters.
    An unchanged species has exactly zero edit. Electrons do not enter
    any live transaction, so ion and signed edit numerators coincide.
    """
    observer = home/'observer'
    with (observer/'population_config_v1-r0.tsv').open() as stream:
        config, = csv.DictReader(stream, delimiter='\t')
        require(int(config['steps']) == int(config['run_steps']) == steps,
                'a complete matched OFF tape is required')
    support, edits = stencil(observer, ranks, arm)

    def records():
        for i in range(ranks):
            with (directory/f'population_wind_charge_v1_r{i}.tsv').open() as stream:
                yield from csv.DictReader(stream, delimiter='\t')
    peaks = enclosed_prefix(records(), edits, 1, steps)
    # Convert to C with an extra outward allowance for the reported SI
    # conversion factor. This only widens the enclosure of measured values.
    unit, limit = Decimal(str(unit)), Decimal(str(limit))
    margin = Decimal('1e-12')
    zeros = (Decimal(0), Decimal(0))
    change = {}
    for leaf, masters in support.items():
        lo, hi = (max(peaks.get(m, zeros)[i] for m in masters) for i in (0, 1))
        change[leaf] = (lo*unit*(1-margin), hi*unit*(1+margin))
    denominators = {}
    with (home/'replay/charge-cells-from-1.tsv').open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            leaf, channel = int(row['leaf']), int(row['channel'])
            if row['trial'] != 'M1b-reset' or channel not in (1, 2) or leaf not in change:
                continue
            key = (leaf, channel)
            require(key not in denominators, 'duplicate denominator')
            dmin = Decimal(row['D_lo_C'])*(1-margin)
            dmax = Decimal(row['D_hi_C'])*(1+margin)
            require(0 <= dmin <= dmax, 'invalid OFF charge bounds')
            denominators[key] = dmin, dmax
    require(len(denominators) == 2*len(change), 'missing cold charge entries')

    # Two opposite species can cancel far more accurately than the
    # independently enclosed laboratory deposits. Resolve only the
    # overlapping signed intervals using the exact stored input bits.
    refined = {}
    if steps == 2:
        from phase6_exact import exact_defect
        targets = {i for (i, ch), (dl, dh) in denominators.items() if ch == 2
                   and change[i][1] > limit*dl and change[i][0] <= limit*dh}
        if targets:
            peaks = exact_defect(observer, set().union(*(support[i] for i in targets)))
            for i in targets:
                exact = max(peaks[m] for m in support[i])
                value = Decimal(exact.numerator)/Decimal(exact.denominator)
                a, b = denominators[i, 2]
                require(a <= value <= b, 'exact OFF value outside original arithmetic enclosure')
                denominators[i, 2] = value*(1-margin), value*(1+margin)
                refined[i] = float(value)

    worst, unresolved, over = {}, [], []
    for (leaf, channel), (dmin, dmax) in denominators.items():
        name = 'ion' if channel == 1 else 'signed'
        pmin, pmax = change[leaf]
        if pmin > limit*dmax:
            over.append([leaf, name])
        elif pmax > limit*dmin:
            unresolved.append([leaf, name])
        ratio = float(pmax/dmin) if dmin else (None if pmax else 0.)
        if name not in worst or (worst[name]['ratio_upper'] is not None and
                                 (ratio is None or ratio > worst[name]['ratio_upper'])):
            worst[name] = dict(leaf=leaf, P_lower_C=float(pmin), P_upper_C=float(pmax),
                               D_lower_C=float(dmin), D_upper_C=float(dmax), ratio_upper=ratio)
    status = 'FAIL' if over else 'SKIPPED' if unresolved else 'PASS'
    return dict(status=status, first=1, reachable_leaves=len(support),
                zero_edit_leaves=7680-len(support), P_electron_C=0.,
                worst_by_channel=worst, measured_excess=len(over), unresolved=len(unresolved),
                exact_signed_defect_C=refined, excess_leaves=over, unresolved_leaves=unresolved,
                P_upper_C=float(max(pair[1] for pair in change.values())),
                ratio_upper=(max(r['ratio_upper'] for r in worst.values())
                             if all(r['ratio_upper'] is not None for r in worst.values()) else None),
                reason='matched per-master signed interval replay')
