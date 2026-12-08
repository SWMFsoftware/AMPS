#!/usr/bin/env python3
"""Score linked AMPS particle coupling with independently assembled sparse matrices."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

import fo_amr_cochain_transfer as cochain
from fo_amr_linked_audit import input_value, mesh_geometry


TICK = 1 / 4
DT = 1 / 8
LIGHT_SPEED = 1.0
TOL = 2e-13
FAULT_FLOOR = 1e-6
POSITIONS = (
    (3.875, 2.125, 2.375), (4.125, 2.125, 2.375),
    (2.125, 3.875, 1.375), (2.125, 4.125, 1.375),
    (1.375, 2.125, 3.875), (1.375, 2.125, 4.125),
    (3.875, 3.875, 2.125), (4.125, 4.125, 2.125),
    (3.875, 2.125, 3.875), (4.125, 2.125, 4.125),
    (2.125, 3.875, 3.875), (2.125, 4.125, 4.125),
    (3.875, 3.875, 3.875), (4.125, 4.125, 4.125),
    (1.625, 1.375, 1.875), (6.125, 5.375, 3.125),
)
EDGE_NAMES = (
    "electric_probe_1", "electric_probe_2", "dual_current", "mass_action_1",
    "mass_action_2", "mass_missing_input_transfer", "mass_missing_output_transfer",
    "current_missing_output_transfer", "current_missing_weight", "physical_current",
)
FAULT_NAMES = (
    "magnetic_y_orientation", "mass_missing_input_transfer",
    "mass_missing_output_transfer", "current_missing_output_transfer", "current_missing_weight",
)
WORK_NAMES = ("dual_work", "metric_work", "magnetic_mass_quadratic", "rotation_norm_quadratic")
ERROR_NAMES = ("marker_energy_and_response", "local_vs_dual_work", "kinetic_vs_dual_work",
               "metric_vs_dual_work", "metric_inverse", "magnetic_mass_quadratic")


def parse(path):
    values = {}
    leaves = {}
    edges = {}
    markers = {}
    widths = {"meta": 6, "leaf": 5, "marker": 26, "edge": 16,
              "coverage": 4, "errors": 6, "faults": 5, "work": 4}
    for line in path.read_text().splitlines():
        kind, *fields = line.split("\t")
        if kind not in widths or len(fields) != widths[kind]:
            raise ValueError(f"{path}: malformed {kind} receipt")
        if kind == "leaf":
            x, y, z, width, owner = map(int, fields)
            bucket, key, value = leaves, (x, y, z, width), owner
        elif kind == "marker":
            row = np.array(fields, dtype=float)
            bucket, key, value = markers, row[0], row
        elif kind == "edge":
            mask, x, y, z, step, owner = map(int, fields[:6])
            axes = tuple(d for d in range(3) if mask & (1 << d))
            bucket, key = edges, (axes, (x, y, z), step)
            value = owner, np.array(fields[6:], dtype=float)
        else:
            bucket, key, value = values, kind, np.array(fields, dtype=float)
        if key in bucket:
            raise ValueError(f"{path}: duplicate {kind} record for {key}")
        bucket[key] = value
    if set(values) != set(widths) - {"leaf", "marker", "edge"}:
        raise ValueError(f"{path}: incomplete aggregate receipt")
    return values, leaves, edges, markers


def field_affine(x):
    return x @ np.array(((0, 7, 11), (3, 0, 13), (2, 5, 0))) / 256


def error(found, expected):
    a, b = (np.asarray(x, dtype=float) for x in (found, expected))
    if a.shape != b.shape or not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        raise ValueError("The linked and reference arrays are not finite arrays of equal shape")
    return float(np.max(np.abs(a - b)) / max(1., np.max(np.abs(b))))


def particle_row(leaf, index, position, degree, trace, key_set):
    """A Cartesian field evaluation on a single physical leaf.

    The 1-form basis represents an electric line integral and scales as h^-1.
    The 2-form basis represents a magnetic flux and scales as h^-2. The
    orientation sign is supplied by the independently tabulated tensor basis.
    Multiplication by the trace gives a row acting on global master cochains.
    """
    h = leaf.size * TICK
    local_point = (position - np.array(leaf.lower) * TICK) / h
    shape = cochain.reference_basis(degree, local_point[None, :])[:, 0, :].T / h ** degree
    n = shape.shape[1]
    local_trace = trace[index*n:(index+1)*n]
    constrained = np.array([key not in key_set for key in cochain.physical_entities(leaf, degree)])
    full = (local_trace.T @ shape.T).T
    drop = (local_trace.T @ (shape * ~constrained).T).T
    return full, drop, local_trace, shape, constrained


def reference(refined):
    leaves = mesh_geometry(refined)
    leaf_keys = [(*leaf.lower, leaf.size) for leaf in leaves]
    trace_e, keys_e, representative = cochain.transfers(leaves, 1)
    trace_b, keys_b, _ = cochain.transfers(leaves, 2)
    key_set_e, key_set_b = set(keys_e), set(keys_b)
    electric = np.array([input_value(key) for key in keys_e]) / 64
    second = np.asarray(cochain.integrated_values(keys_e, field_affine, TICK, affine=True),
                        dtype=float)
    magnetic = np.array([input_value(key) for key in keys_b]) / 64

    marker_rows, cells, targets = [], [], []
    g_rows, drop_rows, mass_blocks, midpoint_rows, unweighted_rows = [], [], [], [], []
    quadratic_reference = 0.
    for number, initial_position in enumerate(POSITIONS):
        x = np.array(initial_position)
        position_tick = x / TICK
        cell, = [index for index, leaf in enumerate(leaves)
                 if all(a <= p < a + leaf.size for p, a in zip(position_tick, leaf.lower))]
        cells.append(cell)
        leaf = leaves[cell]
        charge = 2 * (number % 2) - 1
        mass = 25 if charge == 1 else 1
        weight = (3 + number % 5) / 4
        old = (np.array((number, 3*number+1, 5*number+2)) % 7 - 3) / 64
        g, dropped, local_trace, shape, constrained = particle_row(
            leaf, cell, x, 1, trace_e, key_set_e)
        g_b, _, _, _, _ = particle_row(leaf, cell, x, 2, trace_b, key_set_b)
        electric_p, second_p, b = g @ electric, g @ second, g_b @ magnetic
        bx, by, bz = b

        # Solve the Cartesian midpoint system directly by LU. This tests the
        # linked code's closed-form rotation for both signs of q, including
        # the signed off-diagonal magnetic response.
        cross = np.array(((0., bz, -by), (-bz, 0., bx), (by, -bx, 0.)))
        step = DT * charge / (2 * mass)
        lhs = np.eye(3) - step / LIGHT_SPEED * cross
        midpoint = np.linalg.solve(lhs, old + step * electric_p)
        electric_response = np.linalg.solve(lhs, np.eye(3))
        mass_block = weight * charge * step * electric_response
        quadratic_reference += weight * charge * step * np.linalg.norm(
            np.linalg.solve(lhs, electric_p)) ** 2
        new = 2 * midpoint - old
        work = DT * charge * weight * np.dot(electric_p, midpoint)
        kinetic = weight * mass / 2 * (np.dot(new, new) - np.dot(old, old))
        marker_rows.append(np.r_[number, leaf.size * TICK, charge, mass, weight, x, old,
                                 electric_p, second_p, b, midpoint, work, kinetic])
        active_rows = np.flatnonzero(constrained & ((midpoint @ shape) != 0))
        targets.append(set(local_trace[active_rows].indices))
        g_rows.append(sparse.csr_matrix(g))
        drop_rows.append(sparse.csr_matrix(dropped))
        mass_blocks.append(mass_block)
        midpoint_rows.extend(charge * weight * midpoint)
        unweighted_rows.extend(charge * midpoint)

    # G takes global cochains to a three-component gather per particle.
    # The paired current is G^T(q W vbar). K is the explicit block-diagonal
    # derivative of q W vbar. Its assembled matrix G^T K G has both master
    # transfers. The fields for the fault controls each omit only one factor.
    gather = sparse.vstack(g_rows, format="csr")
    drop = sparse.vstack(drop_rows, format="csr")
    response = sparse.block_diag(mass_blocks, format="csr")
    mass = gather.T @ response @ gather
    current = gather.T @ midpoint_rows
    first_action = mass @ electric
    metric = cochain.metric(leaves, trace_e, 1, TICK).astype(float)
    physical = splu(metric).solve(current)
    edge_rows = np.column_stack((
        electric, second, current, first_action, mass @ second,
        gather.T @ (response @ (drop @ electric)), drop.T @ (response @ (gather @ electric)),
        drop.T @ midpoint_rows, gather.T @ unweighted_rows, physical,
    ))
    marker_rows = np.array(marker_rows)
    faults = np.r_[2 * np.max(np.abs(marker_rows[:, 18])),
                   [np.max(np.abs(edge_rows[:, a] - edge_rows[:, b]))
                    for a, b in ((5, 3), (6, 3), (7, 2), (8, 2))]]
    work = np.r_[DT * (electric @ current), DT * (electric @ (metric @ physical)),
                 electric @ first_action, quadratic_reference]

    # A discrete energy-work identity is expected in this construction.
    # The magnetic operator is skew, so (A g) dot g equals |A g|^2,
    # even though the rotation has a Hall part and A is not symmetric.
    if max(abs(np.sum(marker_rows[:, -2]) - work[0]),
           abs(np.sum(marker_rows[:, -1]) - work[0]),
           abs(work[2] - work[3])) > TOL or work[2] <= 0:
        raise ValueError("Independent work identity failed")
    return leaf_keys, keys_e, len(keys_b), np.array(representative) // len(
        cochain.reference_entities(1)), cells, targets, marker_rows, edge_rows, faults, work


def score(path, ranks, refined, expected):
    (leaf_keys, keys_e, n_b, representatives, cells, targets,
     marker_rows, edge_rows, faults, work) = expected
    values, leaves, edges, markers = parse(path)
    n_markers = len(POSITIONS)
    if (set(leaves) != set(leaf_keys) or set(edges) != set(keys_e)
            or set(markers) != set(range(n_markers))):
        raise ValueError(f"{path}: complete leaf, edge and marker support is required")
    meta = values["meta"]
    if not np.array_equal(meta[:5], (ranks, int(refined), len(leaves), len(edges), n_b)) or meta[5] < 1:
        raise ValueError(f"{path}: incorrect layout receipt")
    owners = np.array([leaves[key] for key in leaf_keys])
    owner_edges = np.array([edges[key][0] for key in keys_e])
    if set(owners) != set(range(ranks)) or not np.array_equal(owner_edges, owners[representatives]):
        raise ValueError(f"{path}: incorrect physical edge owners")
    linked_markers = np.array([markers[i] for i in range(n_markers)])
    if not np.array_equal(linked_markers[:, 1], owners[cells]):
        raise ValueError(f"{path}: incorrect linked marker owner")
    remote_by_marker = [sum(bool(owner_edges[d] != owners[c]) for d in target)
                        for c, target in zip(cells, targets)]
    fine = int(np.count_nonzero(marker_rows[:, 1] < 1.))
    coverage = (fine, n_markers - fine, sum(n > 0 for n in remote_by_marker), sum(remote_by_marker))
    if (not np.array_equal(values["coverage"], coverage)
            or (refined and ranks == 4 and coverage[3] <= 0)):
        raise ValueError(f"{path}: insufficient measured coverage: {values['coverage']} vs {coverage}")
    linked_markers = np.delete(linked_markers, 1, axis=1)
    linked_edges = np.array([edges[key][1] for key in keys_e])
    comparisons = {
        name: error(linked_edges[:, i], edge_rows[:, i]) for i, name in enumerate(EDGE_NAMES)
    }
    for name, section in (("particle_configuration", slice(0, 11)),
                          ("gather_E1", slice(11, 14)), ("gather_E2", slice(14, 17)),
                          ("gather_B", slice(17, 20)), ("midpoint_velocity", slice(20, 23)),
                          ("local_work", slice(23, 25))):
        comparisons[name] = error(linked_markers[:, section], marker_rows[:, section])
    comparisons["faults"] = error(values["faults"], faults)
    comparisons["work"] = error(values["work"], work)
    linked_errors = values["errors"]
    if (max(comparisons.values()) > TOL or not np.all(np.isfinite(linked_errors))
            or np.min(linked_errors) < 0. or np.max(linked_errors) > TOL or values["work"][2] <= 0.):
        raise ValueError(f"{path}: linked actions or work disagree: {comparisons}")
    required = list(range(5)) if refined else [0, 4]
    if (min(values["faults"][required]) <= FAULT_FLOOR
            or (not refined and np.max(np.abs(values["faults"][1:4])) != 0.)):
        raise ValueError(f"{path}: fault response control missed: {values['faults']}")
    checks = {
        "ranks": ranks, "markers": n_markers, "leaves": len(leaves),
        "electric_masters": len(edges), "magnetic_masters": n_b, "metric_cg_iterations": int(meta[5]),
        "physical_leaves_per_rank": {rank: int(count) for rank, count in Counter(owners.tolist()).items()},
        "fine_markers": fine, "coarse_markers": n_markers - fine,
        "markers_with_nonlocal_constrained_scatter": coverage[2],
        "remote_master_targets_counted_per_marker": coverage[3],
        "normalized_reference_errors": comparisons,
        "linked_work_and_residual_errors": dict(zip(ERROR_NAMES, linked_errors)),
        "linked_fault_signals": dict(zip(FAULT_NAMES, values["faults"])),
        "work": dict(zip(WORK_NAMES, values["work"])),
        "receipt_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }
    return checks, linked_markers, linked_edges


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = {}
    for mesh in ("uniform", "mixed"):
        refined = mesh == "mixed"
        expected = reference(refined)
        cases = [score(args.packet / f"{mesh}-{r}" / "linked-particle-work.tsv", r, refined,
                       expected) for r in (1, 4)]
        layout = {name: error(cases[1][i], cases[0][i])
                  for i, name in ((1, "markers"), (2, "edge_actions"))}
        if max(layout.values()) > TOL:
            raise ValueError(f"Linked physical keys disagree across MPI layouts: {layout}")
        result[mesh] = {"cases": [case[0] for case in cases],
                        "normalized_rank_layout_differences": layout}
    result = {"status": "PASS", "linked_particle_checks": result,
              "qualification": {"production_amr": "SKIPPED", "charge_continuity": "SKIPPED",
                                "particle_push": "SKIPPED", "plasma_waves": "SKIPPED"}}
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
