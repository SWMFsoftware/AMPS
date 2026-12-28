#!/usr/bin/env python3
"""Exact stored-data checks for the 16-to-15 charge-preserving merge.

Requires only the standard library. All oracle algebra uses fractions of
binary64 values, including the high-drift lab rows. No production pivots,
constraint basis, QR or trace coefficients enter the independent solution.
"""
import argparse
import collections
from fractions import Fraction as Q
from itertools import combinations, product
import json
import math
from pathlib import Path
import random
import subprocess


LIMIT = Q(2, 10**13)
WEIGHT_LIMIT = Q(1, 10**11)
RATIO = 4 * 16 / 15
LAST = 1 - 2.0**-53
CORNERS = list(product((0, 1), repeat=3))
SEED = 28054
worst = collections.defaultdict(float)
rows = []


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def ratio(name, delta, gross, maximum=LIMIT):
    """The comparison is exact. Conversion to float is for reporting only."""
    check(gross >= 0 and abs(delta) <= maximum * gross, name)
    value = abs(delta) / gross if gross else 0
    worst[name] = max(worst[name], float(value))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def coord(leaf):
    # AMPS supplies no trace information to this calculation. The first
    # test cell is [0,2)^3 and the children cover the central [2,4)^3.
    if leaf == 0:
        return (0, 0, 0), 2
    return tuple(2+i for i in CORNERS[leaf-26]), 1


def local(r, leaf):
    origin, width = coord(leaf)
    return [(Q(r[3+d])-origin[d])/width for d in range(3)]


def fields(data, leaf):
    """Exact local CIC plus a geometric, independent AMR scatter.

    Even coordinates coincide with a coarse node along that axis.
    The patch center (3,3,3) has its own degree of freedom. Every other
    child corner lies on a coarse face or edge. Restrict its charge to
    the Cartesian product of the coarse nodes bracketing that point.
    """
    corners = collections.defaultdict(Q)
    masters = collections.defaultdict(Q)
    origin, width = coord(leaf)
    for r in data:
        x = local(r, leaf)
        q = (1 if r[1] else -1) * Q(r[-1])
        for b in CORNERS:
            number = q * math.prod(x[d] if b[d] else 1-x[d] for d in range(3))
            corners[b] += number
    for b, number in corners.items():
        pos = tuple(origin[d]+width*b[d] for d in range(3))
        if pos == (3, 3, 3):
            masters[pos] += number
            continue
        support = [(2, 4) if v == 3 else (v,) for v in pos]
        cardinality = math.prod(map(len, support))
        for node in product(*support):
            masters[node] += number/cardinality
    return corners, masters


def compare_fields(name, left, right):
    for key in set(left) | set(right):
        a, b = left.get(key, 0), right.get(key, 0)
        ratio(name, b-a, abs(a)+abs(b))


def check_scatter(result, label, records, leaf):
    # An omitted or doubled hanging corner need not alter the total
    # weight. Compare every master, including ones outside the child.
    samples = result[label]
    reported = {tuple(p[:3]): Q(p[3]) for p in samples}
    check(len(reported) == len(samples), "duplicate scatter master")
    compare_fields("operator_scatter", fields(records, leaf)[1], reported)


def conservation(old, new, leaf, diagonal=False):
    # Keep u fixed between evaluations. Using a bulk minus bulk energy
    # difference would lose all significant bits in the cold fixture.
    total = sum(Q(p[-1]) for p in old)
    bulk = [sum(Q(p[-1])*Q(p[6+d]) for p in old)/total for d in range(3)]
    names = ["weight", "px", "py", "pz", "energy", "thermal"]
    if diagonal:
        names += ["thermal_x", "thermal_y", "thermal_z"]
    net, scale = [0]*len(names), [0]*len(names)
    for sign, records in [(-1, old), (1, new)]:
        for p in records:
            v = list(map(Q, p[6:9]))
            thermal = [(a-b)**2 for a, b in zip(v, bulk)]
            basis = [1, *v, dot(v, v), sum(thermal)]
            if diagonal:
                basis.extend(thermal)
            for j, f in enumerate(basis):
                net[j] += sign * Q(p[-1]) * f
                scale[j] += abs(Q(p[-1]) * f)
    for j, name in enumerate(names):
        ratio(name, net[j], scale[j])
    for name, a, b in zip(("corner", "master"), fields(old, leaf), fields(new, leaf)):
        compare_fields(name, a, b)


def constraints(records, leaf, diagonal):
    # No production coordinate translation, row normalization or
    # survivor permutation. The corner shape polynomials span exactly
    # the following eight spatial monomials, even on a translated cell.
    columns = []
    for p in records:
        x, y, z = local(p, leaf)
        v = list(map(Q, p[6:9]))
        energy = [a*a for a in v] if diagonal else [dot(v, v)]
        columns.append([Q(1), x, y, z, x*y, x*z, y*z, x*y*z, *v, *energy])
    return list(map(list, zip(*columns)))


def reduce_rows(matrix, columns):
    """Exact Gauss-Jordan reduction, permitting a rectangular left block."""
    rows = [r[:] for r in matrix]
    pivots = []
    for k in range(columns):
        i = len(pivots)
        candidates = (j for j in range(i, len(rows)) if rows[j][k])
        j = next(candidates, None)
        if j is None:
            continue
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x/rows[i][k] for x in rows[i]]
        for t in range(len(rows)):
            if t != i and rows[t][k]:
                rows[t] = [a-rows[t][k]*v for a, v in zip(rows[t], rows[i])]
        pivots.append(k)
    return pivots, rows


def nullspace(records, leaf, diagonal):
    n = len(records)
    pivots, echelon = reduce_rows(constraints(records, leaf, diagonal), n)
    free = [k for k in range(n) if k not in pivots]
    z = [[Q(i == k) for k in free] for i in range(n)]
    for j, i in enumerate(pivots):
        z[i] = [-echelon[j][k] for k in free]
    return len(pivots), z


def exact_line(records, leaf, diagonal):
    """Obtain the greatest projected pair separation, then both endpoints.

    In physical weight coordinates A delta=0 and the metric is D^-1,
    D=diag(w). Let Z span ker(A). Minimize the squared distance between
    delta and c=e_i-e_j subject to this constraint. Differentiating in
    the remaining coordinates of Z gives the independent small system

        G t = Z^T D^-1 c,   G = Z^T D^-1 Z,   delta = Z t.

    Every inverse and squared distance below is rational. No unscaled
    binary64 Gram system is used. Evaluate all 120 pair distances to
    certify the selected pair independently of the production selector.
    """
    rank, z = nullspace(records, leaf, diagonal)
    check(rank == (14 if diagonal else 12) and len(z[0]) == 16-rank, "exact constraint rank")
    w = [Q(r[-1]) for r in records]
    h = [[x/q for x in row] for row, q in zip(z, w)]
    g = [[dot(x, y) for y in zip(*h)] for x in zip(*z)]
    n = len(g)
    augmented = [r+[Q(i == k) for k in range(n)] for i, r in enumerate(g)]
    pivots, solved = reduce_rows(augmented, n)
    check(len(pivots) == n, "singular exact Gram solve")
    inverse = [r[n:] for r in solved]
    coordinates = [[dot(r, rhs) for r in inverse] for rhs in h]
    candidates = []
    for i, j in combinations(range(len(w)), 2):
        t = [x-y for x, y in zip(coordinates[i], coordinates[j])]
        rhs = [x-y for x, y in zip(h[i], h[j])]
        distance = dot(rhs, t)
        candidates.append((distance, i, j, t))
    # Check the longest potentially admissible chord first. The two
    # extrema must be the generating pair. A shorter chord can be the
    # true answer when some OTHER marker would approach zero too closely.
    for _, i, j, t in sorted(candidates, key=lambda c: -c[0]):
        d = [dot(row, t) for row in z]
        if d[i] <= 0 or d[j] >= 0:
            continue
        positive, negative = -w[j]/d[j], w[i]/d[i]
        a = [q+positive*x for q, x in zip(w, d)]
        b = [q-negative*x for q, x in zip(w, d)]
        if all(u.count(0) == 1 and all(
                1/Q(RATIO) <= v/q <= Q(RATIO) for v, q in zip(u, w) if v)
               for u in (a, b)):
            return a, b, negative/(positive+negative)
    return None


def check_weights(old, weights, base, cap, leaf, diagonal):
    check(len(weights) == 16 and weights.count(0) == 1, "16 to 15")
    new = []
    for p, w in zip(old, weights):
        if w:
            check(w > 0 and math.isfinite(w) and w/base >= 1e-50, "positive storage")
            check(max(Q(w)/Q(p[-1]), Q(p[-1])/Q(w)) <= Q(cap), "reciprocal bound")
            # Reread the correction in the same two binary64 operations
            # used by the particle store before evaluating any row sums.
            stored = (float(w)/base)*base
            check(stored == w, "stable reread")
            new.append([*p[:-1], stored])
    conservation(old, new, leaf, diagonal)
    return new


def fixture(seed, leaf, species, base, count=16, kind="warm"):
    rng = random.Random(seed)
    origin, width = coord(leaf)
    records = []
    for k in range(count):
        x = [a+width*rng.randrange(1, 255)/256 for a in origin]
        v = [rng.randrange(-48, 49)/16 for _ in range(3)]
        multiplier = rng.randrange(12, 21)/16 if kind == "unequal" else 1.
        if kind == "cold":
            v = [2.0**30+u/2**12 for u in v]
        if kind == "plane":
            x[0] = origin[0]+width/2
        if kind == "stationary":
            v = [0., 0., 0.]
        records.append([k+1, species, 0, *x, *v, base*multiplier])
    return records


class Adapter:
    def __init__(self, executable, target, diagonal):
        self.diagonal = diagonal
        self.rank = 14 if diagonal else 12
        self.proc = subprocess.Popen([str(executable.resolve())], text=True, stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE)
        self.input = (target/"fixtures.in").open("w")
        self.output = (target/"adapter.jsonl").open("w")

    def call(self, name, data, leaf, base=1., cap=RATIO, draw=.5, planned=False):
        header = [name, int(planned)+2*int(self.diagonal), data[0][1], draw, cap, base, leaf, len(data)]
        text = "\n".join(" ".join(map(str, row)) for row in [header]+[[p[0], *p[2:]] for p in data])+"\n"
        self.input.write(text)
        self.proc.stdin.write(text)
        self.proc.stdin.flush()
        answer = self.proc.stdout.readline()
        self.output.write(answer)
        value = json.loads(answer)
        check(value["name"] == name, "adapter case ordering")
        return value

    def finish(self):
        self.input.close()
        self.output.close()
        self.proc.stdin.close()
        if self.proc.wait() != 0:
            raise RuntimeError("adapter exit")


def endpoints(adapter, data, tag, leaf, base):
    solution = exact_line(data, leaf, adapter.diagonal)
    plus = adapter.call(tag+"_positive", data, leaf, base, draw=0.)
    minus = adapter.call(tag+"_negative", data, leaf, base, draw=LAST)
    check(plus["rank"] == minus["rank"] == adapter.rank, "direct reported rank")
    # Direct fixtures deliberately avoid ties and unresolved ratio edges.
    # If no candidate can obey the cap at both ends, both draws must be refused.
    if solution is None:
        check(all(r["error"] == "no feasible charge chord" and not r["weights"]
                  for r in (plus, minus)), "infeasible endpoint accepted")
        return False
    a, b, probability = solution
    for result, expected in ((plus, a), (minus, b)):
        check(not result["error"], "feasible endpoint refused for "+tag+": "+result["error"])
        weights = result["weights"]
        after = check_weights(data, weights, base, RATIO, leaf, adapter.diagonal)
        check_scatter(result, "before", data, leaf)
        check_scatter(result, "after", after, leaf)
        check(weights.index(0) == expected.index(0), "wrong deleted marker")
        for w, q in zip(weights, expected):
            ratio("projected_weight", Q(w)-q, sum(Q(p[-1]) for p in data), WEIGHT_LIMIT)
    if tag == "base":
        # Locate the actual switch in the draw branch, rather than
        # assuming the implementation sampled the analytic probability.
        low, high = Q(0), Q(1)
        for step in range(53):
            mid = (low+high)/2
            trial = adapter.call("threshold_"+str(step), data, leaf, base, draw=float(mid))
            check(not trial["error"], "draw-dependent refusal")
            if trial["weights"] == plus["weights"]:
                low = mid
            else:
                check(trial["weights"] == minus["weights"], "third endpoint")
                high = mid
        # KeyedDraws returns k/2^53 for integer 0<=k<2^53. The
        # switch is strict. The positive branch includes `low` and
        # excludes `high`, so this fraction is the actual probability
        # on that finite grid under uniform sampling of k.
        check(high-low == Q(1, 2**53), "draw bracket width")
        observed = high
        ratio("probability", observed-probability, 1, LIMIT)
        for r, x, y in zip(data, plus["weights"], minus["weights"]):
            ratio("expected_weight", observed*Q(x)+(1-observed)*Q(y)-Q(r[-1]), Q(r[-1]))
        rows.append(dict(test="probability", exact=float(probability), measured=float(observed)))
    return True


def rejection_tests(adapter):
    # Exact rank-deficient columns deliberately make the AMR row basis
    # or the velocity constraints redundant. The kernel is allowed to
    # refuse the entire edit. Dropping a row to force a merge is unsafe.
    leaf = 26
    regular = fixture(SEED, leaf, 1, 1.)
    invalid = {}
    for kind in ("plane", "stationary"):
        data = fixture(SEED, leaf, 1, 1., kind=kind)
        rank, _ = nullspace(data, leaf, adapter.diagonal)
        check(rank < adapter.rank, "singular fixture has full rank")
        reason = "rank deficient charge constraints" if kind == "plane" else "singular charge constraint"
        if kind == "stationary" and adapter.diagonal:
            reason = "unresolved thermal energy"
        invalid[kind] = (data, {}, reason)
    # A mathematically full-rank near-planar group falls beneath the
    # declared finite precision rank cutoff. Refusal, rather than a
    # truncated fit, protects weak shape combinations near a face.
    almost = [r[:] for r in regular]
    for r in almost:
        r[3] = 2.5+(r[3]-2.)*2.0**-46
    check(nullspace(almost, leaf, adapter.diagonal)[0] == adapter.rank, "near-plane rank")
    invalid["near_plane"] = (almost, {}, "rank deficient charge constraints")
    invalid["short"] = (regular[:-1], {}, "invalid charge merge input")
    invalid["empty_cap"] = (regular, dict(cap=1), "no feasible charge chord")
    invalid["draw_high"] = (regular, dict(draw=1.), "invalid charge merge input")
    invalid["draw_low"] = (regular, dict(draw=-1.), "invalid charge merge input")
    invalid["bad_ratio"] = (regular, dict(cap=.999), "invalid charge merge input")
    invalid["base_zero"] = (regular, dict(base=0.), "invalid charge merge input")
    for name, column, value in (("arrival", 2, 1), ("negative", -1, -1.),
                                ("underflow", -1, 1e-51), ("outside", 3, 3.)):
        data = [r[:] for r in regular]
        data[-1][column] = value
        invalid[name] = (data, {}, "invalid charge merge point" if name == "outside"
                         else "invalid charge merge member")
    # At the input correction floor any decreasing survivor would be
    # unrepresentable. Every successful result must check BOTH endpoints
    # before consulting the draw, including one it would never return.
    floor = fixture(SEED, leaf, 1, 1e-50)
    line = exact_line(floor, leaf, adapter.diagonal)
    check(line and any(0 < w < Q(1e-50) for end in line[:2] for w in end), "floor witness")
    for name, draw in (("floor_first", 0.), ("floor_last", LAST)):
        invalid[name] = (floor, dict(draw=draw), "unrepresentable charge weight")
    for label, (data, args, reason) in invalid.items():
        result = adapter.call(label, data, leaf, **args)
        check(result["error"] == reason and result["weights"] == [], "rejection: "+label)
        rows.append(dict(test="rejection", case=label, reason=reason))


def planner(adapter):
    for leaf, species in product((0, 26, 33), (0, 1)):
        # The level policy triggers strictly above 40 on coarse cells
        # and above 48 on fine cells. One extra new arrival belongs to
        # the physical list but does not count toward the trigger.
        threshold = 40 if leaf == 0 else 48
        for n in (threshold, threshold+1, 64, 96):
            label = "plan_%d_%d_%d" % (leaf, species, n)
            original = fixture(SEED+n, leaf, species, .7, n+1, "unequal")
            original[-1][2] = 1
            result = adapter.call(label, original, leaf, .7, planned=True)
            reverse = adapter.call(label+"_reverse", list(reversed(original)), leaf, .7,
                                   planned=True)
            check(not result["error"] and not reverse["error"], "planner refusal")
            check(result["edits"] == reverse["edits"], "order-dependent plan")
            edits = result["edits"]
            check(bool(edits) == (n > threshold), "trigger or missing activity")
            check(result["counts"] == [n, n-len(edits)], "eligible marker count")
            records = {p[0]: p for p in original}
            used = set(records)
            for keys, outputs in edits:
                check(len(keys) == 16 and len(outputs) == 15, "edit sizes")
                check(len(set(keys)) == 16 and all(k <= n and k in records for k in keys),
                      "used arrival or duplicate input")
                group = [records.pop(k) for k in keys]
                for p, new in zip(group, outputs):
                    check(p[1:-1] == new[1:-1], "slot identity")
                    check(new[0] not in used, "duplicate output version")
                    used.add(new[0])
                    records[new[0]] = new
                check(nullspace(group, leaf, adapter.diagonal)[0] == adapter.rank, "accepted deficient plan")
                check_weights(group, [p[-1] for p in outputs]+[0], .7, RATIO, leaf, adapter.diagonal)
            after = list(records.values())
            conservation(original, after, leaf, adapter.diagonal)
            for r in (result, reverse):
                check_scatter(r, "before", original, leaf)
                check_scatter(r, "after", after, leaf)
            rows.append(dict(test="planner", case=label, edits=len(edits), eligible=n))


def faults(diagonal):
    def must_fail(label, target, *args):
        try:
            target(*args)
        except AssertionError as error:
            check(str(error) == label, "wrong fault: "+str(error))
            rows.append(dict(test="fault", detected=label))
        else:
            raise AssertionError("undetected fault: "+label)

    leaf = 26
    old = fixture(SEED, leaf, 1, 1.)
    # A pure translation of one marker leaves all five kinetic rows
    # unchanged. The tiny offset still changes the spatial charge rows.
    moved = [p[:] for p in old]
    moved[-1][3] += 2.0**-28
    must_fail("corner", conservation, old, moved, leaf)
    wrong = [p[:] for p in old]
    wrong[2][-1] += 2.0**-30
    must_fail("weight", conservation, old, wrong, leaf)
    # A localized thermal fault hidden by large lab-frame energy.
    cold = fixture(SEED, leaf, 1, 1., kind="cold")
    wrong = [p[:] for p in cold]
    wrong[2][6] += 2.0**-14
    wrong[3][6] -= 2.0**-14
    must_fail("thermal", conservation, cold, wrong, leaf)
    if diagonal:
        # Rotate an equal counterstream pair. The stronger method must
        # detect the loss of one pressure component even though all of
        # the scalar invariants, including total thermal energy, match.
        old[0][6:9], old[1][6:9] = [1, 0, 0], [-1, 0, 0]
        rotated = [r[:] for r in old]
        rotated[0][6:9], rotated[1][6:9] = [0, 1, 0], [0, -1, 0]
        conservation(old, rotated, leaf)
        must_fail("thermal_x", conservation, old, rotated, leaf, True)
    # Exchange a positive load between two independent masters. The
    # exact signed total remains unchanged and cannot flag this fault.
    _, correct = fields(old, leaf)
    faulty = correct.copy()
    faulty[2, 2, 2] -= Q(1, 65536)
    faulty[2, 2, 4] += Q(1, 65536)
    check(sum(faulty.values()) == sum(correct.values()), "invalid master fault")
    must_fail("master", compare_fields, "master", correct, faulty)


def run(adapter):
    rejection_tests(adapter)
    faults(adapter.diagonal)
    planner(adapter)
    # One exact inconsistency witness for retaining ten fixed survivors.
    # Equal input weights carry the sum of all sixteen columns. Compare
    # the rank of the survivor matrix with its augmented right-hand side.
    matrix = constraints(fixture(SEED, 26, 1, 1.), 26, adapter.diagonal)
    augmented = [r[:10]+[sum(r)] for r in matrix]
    left = len(reduce_rows(augmented, 10)[0])
    right = len(reduce_rows(augmented, 11)[0])
    check((left, right) == (10, 11), "fixed-survivor counterexample")
    rows.append(dict(test="fixed_ten", rank=left, augmented_rank=right))
    exposed = set()
    # Ascending leaf ids refer to the lexicographic 2x2x2 children.
    # Change the non-dyadic weight base independently of particle species.
    for leaf, species, kind in product((0, *range(26, 34)), (0, 1), ("warm", "cold", "unequal")):
        base = 1. if kind == "warm" else .7
        records = fixture(SEED+leaf+species, leaf, species, base, kind=kind)
        label = "%s_%d_%d" % (kind, leaf, species)
        if (leaf, species, kind) == (26, 1, "unequal"):
            label = "base"
        if kind == "cold" and adapter.diagonal:
            # Check the new eligibility condition independently in exact
            # arithmetic. A large drift makes QR on normalized rows alone
            # misleading. Here momentum and raw second moment are exact
            # rationals, so taking their difference loses no precision.
            total = sum(Q(p[-1]) for p in records)
            raw = sum(Q(p[-1])*sum(Q(v)**2 for v in p[6:9]) for p in records)
            bulk = sum(sum(Q(p[-1])*Q(p[d]) for p in records)**2 for d in range(6,9))/total
            check(0 < raw-bulk <= raw/2**52, "unresolved drifting fixture")
            for draw in (0., LAST):
                result = adapter.call(label+"_unresolved_"+str(draw), records, leaf, base, draw=draw)
                check(result["error"] == "unresolved thermal energy" and not result["weights"],
                      "unresolved drift was edited")
            rows.append(dict(test="unresolved", case=label))
            # A translation leaves the exact constraint space unchanged.
            # Repeat the original two-endpoint check on the same peculiar
            # velocities at a drift where thermal energy IS resolvable.
            for p in records:
                p[6:9] = [(v-2**30)+1 for v in p[6:9]]
            label += "_resolved"
        accepted = endpoints(adapter, records, label, leaf, base)
        rows.append(dict(test="projection", case=label, active=accepted))
        if accepted:
            exposed.add((leaf == 0, species))
    check(len(exposed) == 4, "required geometry/species not exposed")
    check(any(r["test"] == "probability" for r in rows), "probability not exposed")
    if not adapter.diagonal:
        check(all(row["active"] for row in rows if row["test"] == "projection"),
              "required direct fixture not exposed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--diagonal", action="store_true", help="also preserve each diagonal energy row")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    adapter = Adapter(args.executable, args.out, args.diagonal)
    status = "ERROR"
    try:
        run(adapter)
        adapter.finish()
        status = "PASS"
    except AssertionError:
        status = "FAIL"
        raise
    finally:
        if adapter.proc.poll() is None:
            adapter.proc.terminate()
            adapter.proc.wait()
        result = dict(status=status, seed=SEED, rank=adapter.rank, tests=collections.Counter(r["test"] for r in rows),
                      feasible_projections=sum(r.get("active", False) for r in rows),
                      accepted_planner_edits=sum(r.get("edits", 0) for r in rows),
                      maxima=dict(worst), records=rows)
        (args.out/"result.json").write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
        print(json.dumps({k: v for k, v in result.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()
