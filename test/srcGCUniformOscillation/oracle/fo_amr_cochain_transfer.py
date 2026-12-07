"""Offline 2:1 Maxwell prototype with compatible tensor-product cochains."""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.sparse.linalg import splu

ORDER = 2
DIM = 3
LENGTH = 2.0
TOL = 2e-13
SMOOTH_LIMIT = 0.1
REDUCTION_LIMIT = 2.0


@dataclass(frozen=True)
class Leaf:
    lower: tuple
    size: int
    group: str


def mesh(parent_count, refined):
    """Use exact integer coordinates with four ticks per parent leaf."""
    width = 2 * ORDER
    for base in product(range(parent_count), repeat=DIM):
        low = tuple(x * width for x in base)
        if not refined:
            yield Leaf(low, width, "uniform")
        elif max(base) < parent_count // 2:
            for offset in product((0, ORDER), repeat=DIM):
                child = tuple(x + dx for x, dx in zip(low, offset))
                yield Leaf(child, ORDER, "fine")
        else:
            cut = parent_count // 2
            dimensionality = (sum(x == cut for x in base)
                              if max(base) == cut else 0)
            region = ("away", "face", "edge", "corner")[dimensionality]
            yield Leaf(low, width, region)


@lru_cache(None)
def reference_entities(degree):
    return tuple((axes, index)
                 for axes in combinations(range(DIM), degree)
                 for index in product(*(range(ORDER if d in axes else ORDER + 1)
                                       for d in range(DIM))))


def physical_entities(leaf, degree):
    step = leaf.size // ORDER
    return tuple((axes, tuple(x + i * step for x, i in zip(leaf.lower, index)),
                  step if axes else 0) for axes, index in reference_entities(degree))


def matrix_max(matrix):
    return float(np.max(np.abs(matrix.data), initial=0.0))


@lru_cache(None)
def incidence(degree):
    """Positive coordinate order fixes the oriented tensor boundary signs."""
    rows, cols, vals = [], [], []
    lookup = {entity: i for i, entity in enumerate(reference_entities(degree))}
    for row, (axes, low) in enumerate(reference_entities(degree + 1)):
        for j, direction in enumerate(axes):
            boundary_axes = axes[:j] + axes[j + 1:]
            high = tuple(x + (d == direction) for d, x in enumerate(low))
            rows.extend((row, row))
            cols.extend((lookup[(boundary_axes, low)], lookup[(boundary_axes, high)]))
            vals.extend((-1, 1) if j % 2 == 0 else (1, -1))
    return sparse.csr_matrix((vals, (rows, cols)),
                             shape=(len(reference_entities(degree + 1)), len(lookup)))


def lagrange(x):
    return np.array((2 * (x - 0.5) * (x - 1), 4 * x * (1 - x), 2 * x * (x - 0.5)))


def integral_basis(x):
    # Histopolants have unit integral on their own half interval, and zero
    # integral on the other. Derivatives of nodal interpolants are exactly
    # sums of these functions weighted by endpoint differences.
    return np.array((3 - 4 * x, 4 * x - 1))


def coarse_trace(entity, owner):
    axes, low, length = entity
    lower = tuple((a - b) / owner.size for a, b in zip(low, owner.lower))
    step = length / owner.size
    weights = []
    for d, x in enumerate(lower):
        if d in axes:
            # The primitive of the i-th integral basis is minus the
            # cumulative sum of nodal basis functions 0 through i.
            weights.append(-np.cumsum(lagrange(x + step) - lagrange(x))[:ORDER])
        else:
            weights.append(lagrange(x))
    rows = {}
    for key, (_, index) in zip(physical_entities(owner, len(axes)), reference_entities(len(axes))):
        if key[0] != axes:
            continue
        value = np.prod([w[i] for w, i in zip(weights, index)])
        if value:
            rows[key] = float(value)
    return rows


def touching_coarse(entity, coarse):
    axes, low, size = entity
    width = 2 * ORDER
    # Candidate parent cells are immediately below/above the anchor on
    # a coarse boundary. All coordinates are integral, with no tolerance
    # ambiguity at a face, edge or corner.
    starts = [(x - width, x) if x % width == 0 else (x // width * width,) for x in low]
    for point in product(*starts):
        owner = coarse.get(point)
        if owner is None:
            continue
        if (all(x + (size if d in axes else 0) <= a + width
                for d, (x, a) in enumerate(zip(low, point)))
                and any(d not in axes and x in (a, a + width)
                        for d, (x, a) in enumerate(zip(low, point)))):
            yield owner


def transfers(leaves, degree):
    coarse = {leaf.lower: leaf for leaf in leaves if leaf.size == 2 * ORDER}
    local = tuple(physical_entities(leaf, degree) for leaf in leaves)
    rules = {}
    for leaf, keys in zip(leaves, local):
        for key in keys:
            if key in rules:
                continue
            parents = (list(touching_coarse(key, coarse)) if leaf.size == ORDER else [])
            options = [coarse_trace(key, owner) for owner in parents]
            if options and any(other != options[0] for other in options[1:]):
                raise ValueError(f"Conflicting coarse traces for {key}")
            rules[key] = options[0] if options else {key: 1.0}
    masters = [key for key, rule in rules.items() if rule == {key: 1.0}]
    lookup = {key: i for i, key in enumerate(masters)}
    local_count = len(local[0])
    rows, cols, vals = [], [], []
    representatives = {}
    for t, keys in enumerate(local):
        for j, key in enumerate(keys):
            rule = rules[key]
            offset = t * local_count + j
            for actual, weight in rule.items():
                rows.append(offset)
                cols.append(lookup[actual])
                vals.append(weight)
            if key in lookup:
                representatives.setdefault(lookup[key], offset)
    matrix = sparse.csr_matrix((vals, (rows, cols)),
                               shape=(len(local) * local_count, len(masters)))
    return matrix, masters, [representatives[i] for i in range(len(masters))]


def differentials(leaves, trace):
    maps, locals_, defects = [], [], []
    for d in range(DIM):
        local = sparse.kron(sparse.eye(len(leaves)), incidence(d), format="csr")
        diagram = local @ trace[d][0]
        global_map = diagram[trace[d + 1][2]]
        defect = diagram - trace[d + 1][0] @ global_map
        defects.append(matrix_max(defect))
        maps.append(global_map)
        locals_.append(local)
    return maps, locals_, defects


def vector_component(axes):
    if len(axes) == 1:
        return axes[0], 1
    normal = next(d for d in range(DIM) if d not in axes)
    return normal, (-1) ** normal


@lru_cache(None)
def quadrature(order, dimension):
    points, weights = leggauss(order)
    points, weights = (points + 1) / 2, weights / 2
    return (np.array(tuple(product(points, repeat=dimension))),
            np.prod(tuple(product(weights, repeat=dimension)), axis=1))


def reference_basis(degree, points):
    nodal = lagrange(points)
    integrated = integral_basis(points)
    shapes = np.zeros((len(reference_entities(degree)), len(points), DIM))
    for j, (axes, index) in enumerate(reference_entities(degree)):
        direction, sign = vector_component(axes)
        factors = [(integrated if d in axes else nodal)[i, :, d]
                   for d, i in enumerate(index)]
        shapes[j, :, direction] = sign * np.prod(factors, axis=0)
    return shapes


def grams(degree):
    # Integrate the 1-D polynomials exactly using their rational moments.
    # Keep extended precision through the addition of shared chart terms.
    nodal = np.array(((4, 2, -1), (2, 16, 2), (-1, 2, 4)), dtype=np.longdouble) / 30
    hist = np.array(((7, -1), (-1, 7)), dtype=np.longdouble) / 3
    entities = reference_entities(degree)
    gram = np.zeros((len(entities), len(entities)), dtype=np.longdouble)
    for i, (axes, index) in enumerate(entities):
        for j, (other_axes, other_index) in enumerate(entities):
            if axes == other_axes:
                gram[i, j] = np.prod([(hist if d in axes else nodal)[a, b]
                                     for d, (a, b) in enumerate(zip(index, other_index))])
    # Reassemble independently with Gauss quadrature to check the Gram
    # entries and verify positivity of the small local matrix by Cholesky.
    # A global nonzero cochain maps to a nonzero broken cochain because
    # each independent degree is an identity row in the trace transfer.
    points, weights = quadrature(3, DIM)
    basis = reference_basis(degree, points)
    quadrature_gram = np.einsum("iqd,jqd,q->ij", basis, basis, weights)
    if np.max(np.abs(quadrature_gram - gram)) > TOL:
        raise ValueError("Rational and quadrature metrics disagree")
    np.linalg.cholesky(np.asarray(gram, dtype=float))
    return gram


def metric(leaves, transfer, degree, tick):
    gram = grams(degree)
    # Edge and face bases scale as h^-1 and h^-2. Their L2 Gram
    # matrices therefore scale as h and h^-1 in three dimensions.
    local = sparse.block_diag([gram * (leaf.size * tick) ** (3 - 2 * degree)
                               for leaf in leaves], format="csr")
    return (transfer.T @ local @ transfer).tocsc()


def integrated_values(entities, field, tick, affine=False):
    values = []
    for axes, low, step in entities:
        if not axes:
            values.append(float(field(np.array(low) * tick)))
            continue
        if affine:
            positions = np.full((1, len(axes)), 0.5, dtype=np.longdouble)
            weights = np.ones(1, dtype=np.longdouble)
        else:
            positions, weights = quadrature(6, len(axes))
        points = np.tile(np.array(low, dtype=positions.dtype), (len(positions), 1))
        points[:, axes] += step * positions
        if len(axes) == DIM:
            density = field(points * tick)
        else:
            component, sign = vector_component(axes)
            density = sign * field(points * tick)[:, component]
        values.append((step * tick) ** len(axes) * np.dot(weights, density))
    return np.array(values)


class PhysicalChecks:
    def __init__(self, leaves, trace, tick):
        self.leaves = leaves
        self.trace = trace
        self.tick = tick
        self.length_ticks = round(LENGTH / tick)
        self.points, self.weights = quadrature(6, DIM)
        self.basis = {degree: reference_basis(degree, self.points) for degree in (1, 2)}

    def physical(self, leaf, points):
        return (np.asarray(leaf.lower) + leaf.size * points) * self.tick

    def load(self, degree, field):
        values = []
        for leaf in self.leaves:
            h = leaf.size * self.tick
            actual = field(self.physical(leaf, self.points))
            values.extend(h ** (3 - degree) * np.einsum("iqd,qd,q->i",
                          self.basis[degree], actual, self.weights))
        return self.trace[degree][0].T @ np.asarray(values)

    def boundary_load(self, b):
        # Integration by parts for the bounded, prescribed analytic test
        # gives <curl e,B>-<e,curl B> = integral e dot (B cross n).
        tangential_points, weights = quadrature(6, 2)
        values = []
        for leaf in self.leaves:
            result = np.zeros(len(reference_entities(1)))
            for d in range(DIM):
                tangent = [q for q in range(DIM) if q != d]
                for side in (0, 1):
                    end = leaf.lower[d] + side * leaf.size
                    if end != side * self.length_ticks:
                        continue
                    points = np.zeros((len(weights), DIM))
                    points[:, tangent] = tangential_points
                    points[:, d] = side
                    normal = np.eye(DIM)[d] * (2 * side - 1)
                    datum = np.cross(b(self.physical(leaf, points)), normal)
                    result += (leaf.size * self.tick) * np.einsum(
                        "iqd,qd,q->i", reference_basis(1, points), datum, weights)
            values.extend(result)
        return self.trace[1][0].T @ np.asarray(values)

    def affine_boundary_load(self, field):
        # First moments of the one-dimensional polynomials. An affine
        # function integrated against a tensor-product basis equals its
        # value at that basis's weighted centroid times its integral.
        lagrange_total = np.array((1, 4, 1), dtype=np.longdouble) / 6
        centroid = ((1 / np.longdouble(6), 5 / np.longdouble(6)),
                    (0, 0.5, 1))
        values = np.zeros((len(self.leaves), len(reference_entities(1))), dtype=np.longdouble)
        for t, leaf in enumerate(self.leaves):
            for d in range(DIM):
                tangent = [q for q in range(DIM) if q != d]
                for side in (0, 1):
                    if leaf.lower[d] + side * leaf.size != side * self.length_ticks:
                        continue
                    normal = np.eye(DIM)[d] * (2 * side - 1)
                    for j, ((component,), index) in enumerate(reference_entities(1)):
                        if component == d or index[d] != side * ORDER:
                            continue
                        centre = np.full(DIM, side, dtype=np.longdouble)
                        other = next(a for a in tangent if a != component)
                        centre[component] = centroid[0][index[component]]
                        centre[other] = centroid[1][index[other]]
                        datum = np.cross(field(self.physical(leaf, centre)), normal)
                        values[t, j] += (leaf.size * self.tick) * lagrange_total[index[other]] * datum[component]
        return self.trace[1][0].T @ values.ravel()

    def field_error(self, cochain, degree, exact):
        regional = {}
        all_local = (self.trace[degree][0] @ cochain).reshape(len(self.leaves), -1)
        for leaf, local in zip(self.leaves, all_local):
            h = leaf.size * self.tick
            actual = np.einsum("i,iqd->qd", local, self.basis[degree]) / h ** degree
            reference = exact(self.physical(leaf, self.points))
            difference = actual - reference
            error = [h ** 3 * np.einsum("qd,qd,q->", difference, difference, self.weights),
                     h ** 3 * np.einsum("qd,qd,q->", reference, reference, self.weights),
                     np.max(np.abs(difference))]
            for group in ("domain", leaf.group):
                total = regional.setdefault(group, np.zeros(3))
                total[:2] += error[:2]
                total[2] = max(total[2], error[2])
        return {group: {"absolute_max": float(maximum),
                        "relative_l2": float(np.sqrt(error / ref)) if ref else None}
                for group, (error, ref, maximum) in regional.items()}


def affine_field(x):
    return np.asarray(x) @ np.array(((2.0, -1.0, 0.5), (0.7, 1.0, -2.0),
                                    (0.4, 1.5, 0.0))) + (0.4, -0.1, 0.7)


def affine_curl(x):
    return np.broadcast_to(np.array((-3.5, -0.1, -1.7)), np.shape(x))


def constant_field(x):
    return np.broadcast_to(np.array((1.0, -2.0, 0.75)), np.shape(x))


def zero_field(x):
    return np.zeros_like(x)


K = np.array((0.8, -0.55, 0.45))
POLARIZATION = np.array((0.6, 0.35, 0.8))


def smooth_field(x):
    return np.cos(x @ K + 0.29)[..., None] * POLARIZATION


def smooth_curl(x):
    return -np.sin(x @ K + 0.29)[..., None] * np.cross(K, POLARIZATION)


def smooth_div(x):
    return -np.sin(x @ K + 0.29) * np.dot(K, POLARIZATION)


def controls(trace, local, g, curl, div, leaves):
    hanging = next(row for row in range(trace[1][0].shape[0])
                   if np.max(trace[1][0].getrow(row).data) < 1.0)
    damaged = trace[1][0].tolil()
    col = damaged.rows[hanging][0]
    damaged[hanging, col] *= 0.75
    transfer_fault = matrix_max(local[0] @ trace[0][0] - damaged.tocsr() @ g)

    # Damage a curl row used by a refined leaf, and test the assembled
    # div-curl product independently rather than checking a source sign.
    fine = next(i for i, leaf in enumerate(leaves) if leaf.group == "fine")
    face_count = len(reference_entities(2))
    row = trace[2][0].getrow(fine * face_count).indices[0]
    if not curl.getrow(row).nnz:
        raise ValueError("Fault must change an existing curl incidence")
    bad_curl = curl.tolil()
    col = bad_curl.rows[row][0]
    bad_curl[row, col] += 0.25
    return {"hanging_edge_fault": transfer_fault,
            "curl_fault": matrix_max(div @ bad_curl.tocsr())}


def transfer_conservation(leaves, trace, degree):
    # The coarse integral must equal the sum of the fine integrals whose
    # entities tile it. Compare complete transfer rows for every edge
    # or face transaction on this mixed mesh so the check holds for
    # arbitrary master data, including nonconstant tangential polynomials.
    transfer, masters, representative = trace[degree]
    count = len(reference_entities(degree))
    rows = {key: t * count + i for t, leaf in enumerate(leaves)
            for i, key in enumerate(physical_entities(leaf, degree))}
    partition_count, defect = 0, 0.0
    for j, (axes, lower, width) in enumerate(masters):
        if width != 2:
            continue
        children = [(axes, tuple(x + offset for x, offset in zip(lower, offsets)), width // 2)
                    for offsets in product(*((0, width // 2) if d in axes else (0,)
                                             for d in range(DIM)))]
        if any(child not in rows for child in children):
            continue
        child_sum = transfer.getrow(rows[children[0]])
        for child in children[1:]:
            child_sum += transfer.getrow(rows[child])
        parent = transfer.getrow(representative[j])
        defect = max(defect, matrix_max(child_sum - parent))
        partition_count += 1
    return {"partitions": partition_count, "defect": defect}


def run(parent_count, refined):
    leaves = tuple(mesh(parent_count, refined))
    tick = LENGTH / (2 * ORDER * parent_count)
    trace = [transfers(leaves, d) for d in range(DIM + 1)]
    maps, local, commute = differentials(leaves, trace)
    g, curl, div = maps
    m1_extended, m2_extended = [metric(leaves, trace[d][0], d, tick) for d in (1, 2)]
    m1, m2 = (m.astype(float) for m in (m1_extended, m2_extended))
    solve1, solve2 = splu(m1), splu(m2)
    checker = PhysicalChecks(leaves, trace, tick)
    adjoint_load = curl.T @ m2
    rng = np.random.default_rng(1376)
    e, b = rng.normal(size=m1.shape[0]), rng.normal(size=m2.shape[0])
    ampere = solve1.solve(adjoint_load @ b)
    forward_work = float((curl @ e) @ (m2 @ b))
    backward_work = float(e @ (m1 @ ampere))
    # A normalized defect prevents arbitrary random amplitudes or mesh
    # size from changing the arithmetic criterion.
    work = abs(forward_work - backward_work) / max(abs(forward_work), abs(backward_work), 1.)
    weak_div = g.T @ m1
    div_strength = float(np.linalg.norm(weak_div @ ampere, np.inf)
                         / max(np.linalg.norm(adjoint_load @ b, np.inf), 1.0))
    polynomial = {}
    for field, exact in ((constant_field, zero_field), (affine_field, affine_curl),
                         (smooth_field, smooth_curl)):
        affine = field is not smooth_field
        edge = integrated_values(trace[1][1], field, tick, affine=affine)
        face_integrated = integrated_values(trace[2][1], field, tick, affine=affine)
        if affine:
            # These fields are exactly representable by the face spaces.
            # Assemble the cancelling volume/trace loads from exact
            # polynomial moments before the double precision mass solve.
            face = face_integrated
            rhs = curl.T @ (m2_extended @ face) - checker.affine_boundary_load(field)
        else:
            face = solve2.solve(checker.load(2, field))
            rhs = adjoint_load @ face - checker.boundary_load(field)
        projected = solve1.solve(np.asarray(rhs, dtype=float))
        polynomial[field.__name__] = {"faraday": checker.field_error(curl @ edge, 2, exact),
                                     "ampere_projected": checker.field_error(projected, 1, exact)}
        if field is smooth_field:
            direct = solve1.solve(adjoint_load @ face_integrated - checker.boundary_load(field))
            polynomial[field.__name__]["ampere_face_interpolated"] = checker.field_error(direct, 1, exact)
            polynomial[field.__name__]["face_interp_div_flux_error"] = float(
                np.linalg.norm(div @ face_integrated - integrated_values(
                    trace[3][1], smooth_div, tick), np.inf))
        else:
            polynomial[field.__name__]["trace_edge_max"] = float(np.linalg.norm(
                trace[1][0] @ edge - integrated_values([key for leaf in leaves
                for key in physical_entities(leaf, 1)], field, tick, affine=True), np.inf))
            polynomial[field.__name__]["trace_face_max"] = float(np.linalg.norm(
                trace[2][0] @ face_integrated - integrated_values([key for leaf in leaves
                for key in physical_entities(leaf, 2)], field, tick, affine=True), np.inf))
    proof = {"commute": commute, "curl_grad": matrix_max(curl @ g),
             "div_curl": matrix_max(div @ curl), "weak_div_ampere": div_strength,
             "magnetic_identity": matrix_max(div @ curl), "electric_identity_load": matrix_max(g.T @ adjoint_load),
             "weighted_work_relative": work,
             "metric_symmetry_max": max(matrix_max(m - m.T) for m in (m1, m2)),
             "positive_metric_factorization": bool(np.all(m1.diagonal() > 0)
                                                    and np.all(m2.diagonal() > 0))}
    conservation = {name: transfer_conservation(leaves, trace, degree)
                    for degree, name in ((1, "edge"), (2, "face"))}
    return {"leaf_counts": dict(Counter(leaf.group for leaf in leaves)),
            "degrees": [len(entry[1]) for entry in trace], "proof": proof,
            "polynomials": polynomial, "restriction": conservation,
            "faults": controls(trace, local, g, curl, div, leaves) if refined else {}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    variants = {"uniform": run(2, False), "mixed_base": run(2, True), "mixed_finer": run(4, True)}
    checks = {}
    for label, variant in variants.items():
        proof = variant["proof"]
        conservation = all(entry["defect"] == 0 and bool(entry["partitions"]) == (label != "uniform")
                           for entry in variant["restriction"].values())
        checks[label + "_identities"] = (max(proof["commute"]) == proof["curl_grad"] == proof["div_curl"] == 0
            and max(proof["electric_identity_load"], proof["weak_div_ampere"], proof["metric_symmetry_max"],
                    proof["weighted_work_relative"]) < TOL and proof["positive_metric_factorization"]
            and conservation)
        polynomials = variant["polynomials"]
        checks[label + "_exact_fields"] = all(
            max(data["trace_edge_max"], data["trace_face_max"], *(error["absolute_max"]
            for key in ("faraday", "ampere_projected") for error in data[key].values())) < TOL
            for data in (polynomials["constant_field"], polynomials["affine_field"]))
        if variant["faults"]:
            checks[label + "_faults_detected"] = all(value > TOL for value in variant["faults"].values())
    reduction = {}
    for kind in ("faraday", "ampere_projected"):
        base, fine = [variants[label]["polynomials"]["smooth_field"][kind]["domain"]["relative_l2"]
                      for label in ("mixed_base", "mixed_finer")]
        reduction[kind] = base / fine
        checks[kind + "_smooth"] = base < SMOOTH_LIMIT and reduction[kind] > REDUCTION_LIMIT
    status = "PASS" if all(checks.values()) else "FAIL"
    result = {"status": status, "formal_linked_amr": "SKIPPED",
              "checks": checks, "reduction": reduction, "variants": variants}
    with args.output.open("x") as out:
        json.dump(result, out, indent=2)
        print(file=out)
    print(json.dumps({"status": status, "checks": checks, "reduction": reduction}, indent=2))
    return int(status != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
