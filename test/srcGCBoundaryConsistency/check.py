#!/usr/bin/env python3
"""Independent discrete GCV-19 evaluator for the L1 and S₂ magnetic pairs.

Input is the read-only linked driver trace, with binary64 scalars serialized
using %a. The field gathers, GC equation, ion rotation and particle-to-grid
current below are independent from their C++ implementations. Work and
accumulation use extended precision where the host provides it.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import product, zip_longest
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np


POSITIONS = np.array([(x, y, z) for z, y, x in product((0, 1), repeat=3)])
S2_OFFSETS = np.array([(x, y, z) for z, y, x in product((-1, 0, 1), repeat=3)])
ASSEMBLY_OFFSETS = np.array([(x, y, z) for z, y, x in product((0, -1, 1), repeat=3)])
F = np.longdouble
U = 2.0**-53
LIMIT = 1e-10
BOUNDARY_PAIRS = [
    (3, 4, "B", slice(0, 3), "start_centre_B"),
    (4, 5, "E", slice(6, 9), "start_corner_B"),
    (5, 6, "E", slice(0, 3), "start_E"),
    (9, 10, "E", slice(3, 6), "solve_half_E"),
    (11, 12, "B", slice(0, 3), "new_centre_B"),
    (13, 14, "E", slice(6, 9), "new_corner_B"),
    (15, 16, "E", slice(3, 6), "advance_half_E"),
    (17, 18, "E", slice(0, 3), "new_E"),
]


class NumericFailure(Exception):
    """A finite, complete record violates the declared field equation."""


def number(token):
    value = float.fromhex(token)
    if not math.isfinite(value):
        raise ValueError("non-finite trace scalar")
    return value


def floats(values):
    parsed = list(map(float.fromhex, values))
    if not all(map(math.isfinite, parsed)):
        raise ValueError("non-finite trace scalar")
    return parsed


def linear_id(indices, size):
    return indices @ np.array([1, size, size * size])


def gather_stencil(u, size, center=False):
    """CIC weights on a uniform box. Drop absent centres and renormalize.

    Real centre coordinates are k+1/2; ghost centres outside the physical
    box have no field sample for this bounded Phase 1c/WI-1 gather.
    """
    base = np.floor(u - (0.5 if center else 0)).astype(int)
    frac = u - base - (0.5 if center else 0)
    candidates = base[:, None, :] + POSITIONS
    weights = np.where(POSITIONS, frac[:, None, :], 1 - frac[:, None, :]).prod(2)
    available = ((candidates >= 0) & (candidates < size)).all(2)
    weights *= available
    norm = weights.sum(1)
    if np.any(norm <= 0):
        raise ValueError("missing interpolation nodes")
    return linear_id(candidates.clip(0, size - 1), size), weights / norm[:, None]


def interpolate(stencil, field):
    indices, weights = stencil
    return np.sum(weights[:, :, None] * field[indices], axis=1)


def geometry(position, samples, cells, h):
    """Replay the declared L1 operator with half-cell derivative probes."""
    b = interpolate(gather_stencil(position, cells, True), samples)
    gradient = np.empty((len(position), 3, 3), dtype=F)
    for j in range(3):
        unit = np.eye(3, dtype=F)[j] * F("0.5")
        left = position - unit
        right = position + unit
        # At a physical face use the permitted one-sided probe and the
        # unshifted point. Scale derivatives by the physical cell length.
        left[left[:, j] < 0] = position[left[:, j] < 0]
        right[right[:, j] >= cells] = position[right[:, j] >= cells]
        low = interpolate(gather_stencil(left, cells, True), samples)
        high = interpolate(gather_stencil(right, cells, True), samples)
        gradient[:, j, :] = (high - low) / (h * (right[:, j] - left[:, j])[:, None])
    return b, gradient


def ion_velocity(position, fields_b, et, v, q, m, header):
    """Invert vbar - vbar x t = u, from Lapenta (2017), Eq. D.8."""
    n = header["cells"]
    E = interpolate(gather_stencil(position, n + 1), et)
    B = interpolate(gather_stencil(position, n, True), fields_b)
    t = (q * header["dt"] / (2 * m)) * B
    u = v + (q * header["dt"] / (2 * m)) * E
    return (u + np.cross(u, t) + np.sum(u * t, axis=1)[:, None] * t) / (
        1 + np.sum(t * t, axis=1)[:, None])


def gc_velocity(position, fields_b, en, et, vp, mu, q, m, header):
    """Evaluate the GC midpoint velocity directly and retain its parallel direction."""
    n = header["cells"]
    E = interpolate(gather_stencil(position, n + 1), et)
    magnetic_geometry = s2_geometry if header.get("magnetic_pair") == "s2" else geometry
    B, gradient = magnetic_geometry(position, fields_b, n, header["h"])
    magnitude = np.sqrt(np.sum(B * B, axis=1))[:, None]
    b = B / magnitude
    grad_magnitude = np.sum(gradient * b[:, None, :], axis=2)
    db = (gradient - grad_magnitude[:, :, None] * b[:, None, :]) / magnitude[:, :, None]
    curl = np.column_stack((db[:, 1, 2] - db[:, 2, 1],
                            db[:, 2, 0] - db[:, 0, 2],
                            db[:, 0, 1] - db[:, 1, 0]))
    b_star = B + (m / q) * vp[:, None] * curl
    denominator = np.sum(b * b_star, axis=1)[:, None]
    if np.any(denominator <= 0):
        raise ValueError("invalid GC response in independent oracle")
    E_star = E - mu[:, None] / q * grad_magnitude
    v_parallel_bar = vp[:, None] + (q * header["dt"] / (2 * m)) * np.sum(
        E_star * b_star, axis=1)[:, None] / denominator
    result = (v_parallel_bar * b_star + np.cross(E_star, b)) / denominator
    if header["pol"]:
        delta_e = E - interpolate(gather_stencil(position, n + 1), en)
        transverse = delta_e - np.sum(delta_e * b, axis=1)[:, None] * b
        result += (m / (q * header["theta"] * header["dt"])) * transverse / magnitude**2
    return result, v_parallel_bar, b_star / denominator


def signed_box_distance(position, cells):
    """Distance in cell units to the open-box boundary, positive inside."""
    return np.min(np.minimum(position, cells-position), axis=1)


def gc_transport(position, fields_b, en, et, vp, mu, q, m, mid, header):
    """Independent R1 orbit segment using the fields from the production push."""
    vbar, par, direction = mid
    v_next = 2*par - vp[:, None]
    v_prime = vbar + (v_next-par)*direction
    predictor = position + (header["dt"]/(2*header["h"])) * v_prime
    distance = signed_box_distance(predictor, header["cells"])
    inside = distance > 0
    # L1's centred-probe fallback is only needed when both magnetic
    # probes leave the domain. In this uniform eight-cell box an inside
    # predictor always has at least one inside half-cell probe per axis.
    transport = v_prime.copy()
    if np.any(inside):
        predicted_v, predicted_par, predicted_direction = gc_velocity(
            predictor[inside], fields_b, en, et, v_next[inside, 0], mu[inside], q, m, header)
        transport[inside] = predicted_v + (v_next[inside]-predicted_par)*predicted_direction
    endpoint = position + (header["dt"]/header["h"]) * transport
    return endpoint, float(np.min(abs(distance)))


def current(position, weight, v, field_b, species, mu, constants, header, corner_magnetization_b=None):
    """Scatter q w vbar W/V and option-E c (-mu w b) x grad W/V."""
    n = header["cells"]
    lc = header["lc"]
    h = header["h"]
    corners, weights = gather_stencil(position, n + 1)
    volume = (h * lc)**3
    terms = (constants[species][2] * lc / volume) * weight[:, None, None] * (
        weights[:, :, None] * v[:, None, :])
    magnetization = np.zeros_like(terms)
    if species == header["electron"]:
        if corner_magnetization_b is None:
            B = interpolate(gather_stencil(position, n, True), field_b)
        else:
            B = interpolate((corners, weights), corner_magnetization_b)
        b = B / np.sqrt(np.sum(B * B, axis=1))[:, None]
        mu_gauss = mu * (1000 if header["unit"] == "SI" else 1)
        dipole = (-mu_gauss * weight)[:, None] * b
        fraction = position - np.floor(position)
        w_axis = np.where(POSITIONS, fraction[:, None, :], 1 - fraction[:, None, :])
        grad_w = np.empty_like(w_axis)
        for j in range(3):
            grad_w[:, :, j] = (2 * POSITIONS[:, j] - 1) * (
                w_axis[:, :, (j + 1) % 3] * w_axis[:, :, (j + 2) % 3]) / (h * lc)
        magnetization = header["c"] * np.cross(dipole[:, None, :], grad_w) / volume
    field = np.zeros(((n + 1)**3, 3), dtype=F)
    abs_field = np.zeros_like(field)
    np.add.at(field, corners, terms + magnetization)
    np.add.at(abs_field, corners, abs(terms) + abs(magnetization))
    return field, abs_field


def folded_s2(position, cells):
    """Cardinal B₂ basis by distance to each centre, with even face folding.

    The virtual centres at -1/2 and N+1/2 reflect to the first and last
    real centres. Keeping duplicate indices makes the fold explicit in
    the gather, derivative and transpose deposition.
    """
    if np.any((position < 0) | (position > cells)):
        raise ValueError("S2 position outside the physical box")
    cell = np.minimum(np.floor(position).astype(int), cells-1)
    indices = cell[:, None, :] + S2_OFFSETS
    distance = position[:, None, :] - (indices + F("0.5"))
    radius = np.abs(distance)
    shoulder = np.maximum(F("1.5")-radius, 0)
    axis = np.where(radius <= F("0.5"), F("0.75")-radius**2, shoulder**2/2)
    derivative = np.where(radius <= F("0.5"), -2*distance, -np.sign(distance)*shoulder)
    physical = linear_id(indices.clip(0, cells-1), cells)
    return physical, axis, derivative


def s2_geometry(position, samples, cells, h):
    centres, axis, derivative = folded_s2(position, cells)
    field = samples[centres]
    b = np.sum(axis.prod(axis=2)[:, :, None] * field, axis=1)
    gradient = np.empty((len(position), 3, 3), dtype=F)
    for d in range(3):
        slope = derivative[:, :, d] * axis[:, :, (d+1)%3] * axis[:, :, (d+2)%3]
        gradient[:, d] = np.sum(slope[:, :, None]*field, axis=1)/h
    return b, gradient


def centre_curl_transpose(moment, absolute_moment, n, c_over_4h):
    """Apply the adjoint of the incident-corner Faraday curl to real centres."""
    cells = np.arange(n**3)
    cell_indices = np.column_stack((cells % n, cells//n % n, cells//n**2))
    ids = linear_id(cell_indices[:, None, :] + POSITIONS, n+1)
    derivative = (2*POSITIONS-1) * c_over_4h
    corner = np.zeros(((n+1)**3, 3), dtype=F)
    absolute_corner = np.zeros_like(corner)
    np.add.at(corner, ids, np.cross(moment[:, None, :], derivative))
    # For each component bound both products in the cross product before
    # any cancellation among marker vectors or incident centres.
    envelope = c_over_4h * (np.roll(absolute_moment, 1, axis=1) + np.roll(absolute_moment, 2, axis=1))
    np.add.at(absolute_corner, ids, envelope[:, None, :])
    return corner, absolute_corner


def s2_current(position, weight, v, field_b, species, mu, constants, header,
            corner_magnetization_b=None):
    n = header["cells"]
    gaussian_h = header["h"] * header["lc"]
    volume = gaussian_h**3
    corner_indices, cic = gather_stencil(position, n+1)
    velocity = (constants[species][2] * header["lc"] / volume) * (
        weight[:, None, None] * cic[:, :, None] * v[:, None, :])
    combined = np.zeros(((n+1)**3, 3), dtype=F)
    absolute = np.zeros_like(combined)
    np.add.at(combined, corner_indices, velocity)
    np.add.at(absolute, corner_indices, abs(velocity))
    if species != header["electron"] or not np.any(mu):
        return combined, absolute

    centres, axis, _ = folded_s2(position, n)
    weights = axis.prod(axis=2)
    if corner_magnetization_b is None:
        B = np.sum(weights[:, :, None]*field_b[centres], axis=1)
    else:
        B = interpolate((corner_indices, cic), corner_magnetization_b)
    norm = np.sqrt(np.sum(B**2, axis=1))
    if np.any(norm <= 0):
        raise ValueError("invalid S2 dipole field")
    # SI stores mu in J/T. A joule is 10^7 erg and a tesla is 10^4 G.
    mu_gaussian = mu * (1000 if header["unit"] == "SI" else 1)
    dipole_density = (-weight*mu_gaussian/(volume*norm))[:, None]*B
    contribution = weights[:, :, None]*dipole_density[:, None, :]
    moment = np.zeros((n**3, 3), dtype=F)
    absolute_moment = np.zeros_like(moment)
    np.add.at(moment, centres, contribution)
    np.add.at(absolute_moment, centres, abs(contribution))
    # J_M=c C_1^T M. Only real cells enter the finite-box adjoint.
    jmag, jabs = centre_curl_transpose(moment, absolute_moment, n, header["c"]/(4*gaussian_h))
    return combined+jmag, absolute+jabs


def matrix_action(values, corners, ids, n):
    """Apply the complete 27-neighbour mass block using its declared layout."""
    s = n + 1
    idx = (np.column_stack((ids % s, ids // s % s, ids // s**2))[:, None, :] +
           ASSEMBLY_OFFSETS[None, :, :])
    valid = ((idx >= 0) & (idx < s)).all(2)
    blocks = values.reshape(-1, 27, 3, 3)
    if np.any(blocks[~valid] != 0):
        raise ValueError("mass coefficients outside the physical domain")
    selected = corners[linear_id(idx.clip(0, n), s)] * valid[:, :, None]
    terms = blocks * selected[:, :, None, :]
    return np.sum(terms, axis=(1, 3)), np.sum(abs(terms), axis=(1, 3))


class Trace:
    def __init__(self):
        self.fields = defaultdict(dict)
        self.rows = {}
        self.mass = defaultdict(list)
        self.rhs = defaultdict(list)
        self.residuals = {}
        self.corners = {}
        self.markers = {}
        self.pushes = {}
        self.events = {}
        self.compact = {}
        self.upper = {}
        self.shared_seen = set()

    def field(self, kind, stage, size):
        records = self.fields[kind, stage]
        if set(records) != set(range(size)):
            raise ValueError("missing or duplicate mesh field samples")
        return np.array([records[i] for i in range(size)], dtype=F)


def max_norm(x):
    return float(np.max(np.sqrt(np.sum(x * x, axis=-1))))


def record_once(table, key, value):
    if key in table:
        raise ValueError(f"duplicate record {key}")
    table[key] = value


def bits(value):
    return struct.pack(">d", value)


def record_shared(table, key, value):
    previous = table.setdefault(key, value)
    if previous is value:
        return
    if len(previous) != len(value) or any(bits(a) != bits(b) for a, b in zip(previous, value)):
        raise ValueError(f"rank copies disagree for {key}")


def trace_groups(file):
    """Release each stage after its last record, so the replay stays streaming."""
    stage = []
    for line in file:
        tokens = line.split()
        if not tokens:
            continue
        if tokens[0] in ("T", "END"):
            yield stage
            stage = []
        stage.append(tokens)
    yield stage


def records(paths):
    with ExitStack() as stack:
        streams = [stack.enter_context(path.open()) for path in paths]
        groups = zip_longest(*(trace_groups(stream) for stream in streams))
        headers = next(groups, None)
        if headers is None or any(not header for header in headers):
            raise ValueError("missing trace header on one or more ranks")
        metadata = None
        has_compact = None
        for rank, header in enumerate(headers):
            if header and header[0][0] == "A":
                layout = tuple(map(int, header.pop(0)[1:]))
                if layout[:2] != (rank, len(paths)) or layout[2:] not in ((), (1,)):
                    raise ValueError("trace MPI rank or layout disagrees with the specified paths")
                feature = bool(layout[2:])
            elif len(paths) != 1:
                raise ValueError("missing per-rank MPI trace header")
            else:
                feature = False
            if has_compact is None:
                has_compact = feature
            if feature != has_compact:
                raise ValueError("rank traces disagree on the compact diagnostic format")
            if metadata is None:
                metadata = header
            if header != metadata:
                raise ValueError("rank trace headers disagree")
        yield 0, ("A", str(len(paths)), str(int(has_compact)))
        for record in metadata:
            yield 0, record
        for copies in groups:
            if not copies[0]:
                raise ValueError("primary trace has an incomplete stage")
            event = copies[0][0]
            if event[0] not in ("T", "END") or any(not group or group[0] != event for group in copies):
                raise ValueError("rank traces disagree on the deposit generation or stage")
            yield 0, event
            if event[0] == "END" and any(len(group) != 1 for group in copies):
                raise ValueError("unexpected data after completion")
            for rank, group in enumerate(copies):
                for record in group[1:]:
                    yield rank, record


def electric_advance(before, after, n, theta):
    """Check the field-time equation independently on every saved rank replica."""
    if not before or before.keys() != after.keys():
        raise ValueError("electric advance lost local corner coverage")
    ids = np.array(list(before))
    size = n+1
    advances = (ids % size < n) & (ids//size % size < n) & (ids//size**2 < n)
    en = np.array([before[key][:3] for key in ids], dtype=F)
    et = np.array([before[key][3:6] for key in ids], dtype=F)
    enext = np.array([after[key][:3] for key in ids], dtype=F)
    # The positive exterior planes have no lower cell corner to advance.
    # The next physical boundary callback owns any change on those planes.
    if not np.array_equal(en[~advances], enext[~advances]):
        raise NumericFailure("UpdateE changed an exterior positive-plane corner")
    old_term = (1-theta)*en[advances]
    reference = (et[advances]-old_term)/theta
    scale = (abs(et[advances])+abs(old_term))/theta
    error = abs(enext[advances]-reference)
    if np.any(error > 8*U*scale):
        index = np.argwhere(error > 8*U*scale)[0]
        raise NumericFailure(f"UpdateE did not propagate the advanced field at corner {ids[advances][index[0]]}")
    normalized = np.divide(error, scale, where=scale > 0, out=np.zeros_like(error))
    return float(np.max(normalized, initial=0))


def checked_magnetic_pair(mode_tail, expected):
    # Earlier L1 traces end at the polarization flag. A linked S₂ driver
    # appends its actual compile-time pair to every rank header.
    legacy_length = 4
    if len(mode_tail) == legacy_length:
        actual = "l1"
    elif len(mode_tail) == legacy_length+1 and mode_tail[-1] == "s2":
        actual = "s2"
    else:
        raise ValueError("invalid magnetic-pair metadata in GCV-19 trace")
    if actual != expected:
        raise ValueError(f"GCV-19 trace has magnetic pair {actual}, requested {expected}")
    return actual


def verify_electric_advance(paths, magnetic_pair="l1"):
    """Lightweight replay of just stages 16 and 17 in saved complete traces."""
    worst = 0.0
    advances = set()
    for rank, path in enumerate(paths):
        n = steps = complete = None
        theta = None
        before = {}
        after = {}
        generation = None
        finished = {}
        with path.open() as file:
            for line in file:
                if line.startswith("H "):
                    tokens = line.split()
                    checked_magnetic_pair(tokens[15:], magnetic_pair)
                    n, steps = int(tokens[1]), int(tokens[4])
                    theta = F(number(tokens[9]))
                elif line.startswith("E "):
                    tag, selected, stage, key, data = line.split(maxsplit=4)
                    if stage == "16":
                        if generation is None:
                            generation = selected
                        if generation != selected or after:
                            raise ValueError("incomplete snapshot around UpdateE")
                        record_once(before, int(key), floats(data.split()))
                    elif stage == "17":
                        if generation != selected:
                            raise ValueError("UpdateE trace changes generations between field levels")
                        record_once(after, int(key), floats(data.split()))
                    elif stage == "18" and generation is not None:
                        worst = max(worst, electric_advance(before, after, n, theta))
                        record_once(finished, generation, True)
                        before.clear()
                        after.clear()
                        generation = None
                elif line.startswith("END "):
                    complete = int(line.split()[1])
        if complete != steps or len(finished) != steps or generation is not None:
            raise ValueError(f"rank {rank}: incomplete electric advance records")
        if advances and advances != set(finished):
            raise ValueError("ranks disagree on electric advance generations")
        advances = set(finished)
    return {"status": "PASS", "ranks": len(paths), "transitions": len(advances),
            "max_scaled_error": worst, "threshold": 8*U}


def check_transition(frame, header, constants, generation, newest, wrong_pair):
    n = header["cells"]
    cell_count, corner_count = n**3, (n+1)**3
    s2_pair = header.get("magnetic_pair") == "s2"
    reconstruct_current = s2_current if s2_pair else current
    if set(frame.markers) != set(frame.pushes):
        raise ValueError(f"deposit {generation}: incomplete recorded marker contribution")
    for stage in (0, 1, 2, 7, 8, 9, 18):
        if stage not in frame.events:
            raise ValueError(f"deposit {generation}: missing stage {stage}")
    if wrong_pair:
        # The startup deposit is replaced by the first in-step deposit. The
        # mutant targets the real end-of-step deposit when one is available.
        selected = newest
        if selected != generation:
            raise ValueError("push current and selected deposit generations differ")

    m4 = all(bits(a) == bits(b)
             for i in range(corner_count) for a, b in zip(frame.fields["E", 0][i][:3],
                                                         frame.fields["E", 1][i][:3]))
    en = frame.field("E", 0, corner_count)[:, :3]
    et_rhs = frame.field("E", 7, corner_count)[:, :3]
    et_solve = frame.field("E", 9, corner_count)[:, 3:6]
    et_push = frame.field("E", 18, corner_count)[:, 3:6]
    field_advance_error = electric_advance(frame.fields["E", 16], frame.fields["E", 17], n, header["theta"])
    b_dep = frame.field("B", 0, cell_count)[:, :3]
    b_push = frame.field("B", 18, cell_count)[:, 3:6]
    delta_b = frame.field("B", 4, cell_count)[:, :3] - frame.field("B", 3, cell_count)[:, :3]
    n1_magnetization = None
    if frame.events[9] == 0:
        header["initial_magnetic_scale"] = max_norm(b_dep)
        if header["model"] == "N1":
            amplitude = b_dep[0, 2]
            centres = np.arange(cell_count)//n%n
            expected_bx = F("0.1") * amplitude * ((centres + F("0.5"))/n)**2
            if amplitude <= 0 or np.any(b_dep[:, 1] != 0) or np.any(b_dep[:, 2] != amplitude) or not np.allclose(
                    b_dep[:, 0], expected_bx, rtol=8*U, atol=0):
                raise ValueError("N1 magnetic samples do not match the declared spatial fixture")
            corners = np.arange(corner_count)//(n+1)%(n+1)
            n1_magnetization = np.zeros((corner_count, 3), dtype=F)
            n1_magnetization[:, 0] = F("0.1") * amplitude * (F(1)*corners/n)**2
            n1_magnetization[:, 2] = amplitude
    # D28 may reduce the same physical corner in different floating-point
    # sum orders on its replica ranks. Score each native deposited response
    # against the independent current at that physical node.
    if {key for _, key in frame.corners} != set(range(corner_count)):
        raise ValueError("incomplete deposited corner response coverage")
    deposited_ids = np.array([key for _, key in frame.corners])
    storage = np.array(list(frame.corners.values()), dtype=F)
    mass_current, mass_absolute = matrix_action(storage[:, 3:], et_push, deposited_ids, n)
    deposited = storage[:, :3] + header["ec"] * mass_current

    j_push = np.zeros((corner_count, 3), dtype=F)
    j_or_dep = np.zeros_like(j_push)
    j_or_push = np.zeros_like(j_push)
    abs_terms = np.zeros_like(j_push)
    v_error = 0.0
    v_ref = 0.0
    electron_current = 0.0
    n1_sensitivity = None
    expected_population = {}
    boundary_margin = math.inf
    # The declared fixture uses four cells per block and MaxMeshRefinmentLevel=12.
    # Use the configured mesh EPS as a conservative face uncertainty band.
    # meshAMRgeneric.h sets EPS = 1e-4 * root extent / 4 / 2^12.
    crossing_band = 1e-4 * n / 4 / 2**12
    for species in constants:
        keys = [k for k, marker in frame.markers.items() if marker[0] == species]
        if not keys:
            raise ValueError(f"deposit {generation}: no markers for species {species}")
        records = np.array([frame.markers[k][1:] for k in keys], dtype=F)
        push = np.array([frame.pushes[k][2:] for k in keys], dtype=F)
        for k in keys:
            push_species, kind = frame.pushes[k][:2]
            if push_species != species or kind != int(species != header["electron"]):
                raise ValueError("push and deposit species disagree")
        if not np.array_equal(records[:, :3], push[:, :3]) or not np.array_equal(records[:, 6], push[:, 6]):
            raise ValueError("push and deposit state do not describe the same marker")
        position = (records[:, :3] - header["lo"]) / header["h"]
        if header["model"] == "B2":
            if s2_pair and species == header["electron"]:
                indices, axis, _ = folded_s2(position, n)
                weights = axis.prod(axis=2)
            else:
                indices, weights = gather_stencil(position, n, True)
            # Test the change on an actual positive-weight source node, for
            # each species, instead of accepting an unused change elsewhere.
            changes = np.sqrt(np.sum(delta_b[indices]**2, axis=2))
            if not np.any((weights > 0) & (changes >= 0.0005*header["initial_magnetic_scale"])):
                raise ValueError(f"B2 magnetic callback did not change a contributing node for species {species}")
        v = records[:, 3:6]
        w, vp, mu = records[:, 6], records[:, 7], records[:, 8]
        q, m = constants[species][:2]
        if species == header["electron"]:
            v_dep_or, _, _ = gc_velocity(position, b_dep, en, et_push, vp, mu, q, m, header)
            mid = gc_velocity(position, b_push, en, et_push, vp, mu, q, m, header)
            v_push_or = mid[0]
            endpoint, predictor_margin = gc_transport(position, b_push, en, et_push, vp, mu, q, m, mid, header)
            boundary_margin = min(boundary_margin, predictor_margin)
        else:
            v_dep_or = ion_velocity(position, b_dep, et_push, v, q, m, header)
            v_push_or = ion_velocity(position, b_push, et_push, v, q, m, header)
            # Lapenta advances with its final velocity, 2*vbar-v^n.
            endpoint = position + (header["dt"]/header["h"]) * (2*v_push_or-v)
        distance = signed_box_distance(endpoint,n)
        boundary_margin = min(boundary_margin, float(np.min(abs(distance))))
        if boundary_margin <= crossing_band:
            raise ValueError(f"deposit {generation}: unresolved physical-face crossing within {crossing_band:.17g} cells")
        expected_population[species] = int(np.count_nonzero(distance > 0))
        j_dep_species, jt_abs = reconstruct_current(position, w, v_dep_or, b_dep, species, mu, constants, header)
        j_push_species, jp_abs = reconstruct_current(position, w, push[:, 3:6], b_dep, species, mu, constants, header)
        j_push_or_species, jo_abs = reconstruct_current(position, w, v_push_or, b_dep, species, mu, constants, header)
        if species == header["electron"]:
            j_e_vel, je_abs = reconstruct_current(position, w, v_push_or, b_dep, species, mu * 0, constants, header)
            electron_current = max_norm(j_e_vel)
            if electron_current == 0:
                raise ValueError("relative current residual has no reference scale")
            if n1_magnetization is not None:
                j_alt, _ = reconstruct_current(position, w, v_dep_or, b_dep, species, mu, constants, header,
                                               corner_magnetization_b=n1_magnetization)
                n1_sensitivity = max_norm(j_alt-j_dep_species) / electron_current
                if n1_sensitivity < 100*LIMIT:
                    raise ValueError("N1 cannot distinguish the corner-interpolated magnetic dipole")
        j_push += j_push_species
        j_or_dep += j_dep_species
        j_or_push += j_push_or_species
        abs_terms += jt_abs + jp_abs + jo_abs
        v_error = max(v_error, max_norm(push[:, 3:6] - v_push_or))
        v_ref = max(v_ref, max_norm(v_push_or))
    if electron_current == 0 or v_ref == 0:
        raise ValueError("relative current or velocity residual has no reference scale")

    s1 = np.zeros_like(j_push)
    s1_predict = np.zeros_like(j_push)
    callback = {}
    callback_relative = {}
    if header["compact"]:
        expected_callbacks = set(product(range(header["ranks"]), range(len(BOUNDARY_PAIRS))))
        if set(frame.compact) != expected_callbacks:
            raise ValueError("incomplete compact boundary callback report")
    for slot, (before, after, kind, section, name) in enumerate(BOUNDARY_PAIRS):
        width = n + (kind == "E")
        ids = np.arange(width**3)
        indices = np.column_stack((ids % width, ids // width % width, ids // width**2))
        boundary = ((indices == 0) | (indices == width-1)).any(axis=1)
        first = frame.field(kind, before, len(ids))[:, section]
        last = frame.field(kind, after, len(ids))[:, section]
        if not np.array_equal(first[~boundary], last[~boundary]):
            raise ValueError(f"{name} callback modified a strict interior fixture node")
        callback[name] = max_norm(last[boundary] - first[boundary])
        if header["compact"]:
            compact = [frame.compact[rank, slot] for rank in range(header["ranks"])]
            available = compact[0][5]
            if any(entry[5] != available for entry in compact):
                raise ValueError(f"{name} ranks disagree on field storage")
            if not available:
                # A centre-B build still calls the optional corner callback.
                # Its unallocated corner-B slot cannot be scored as an E
                # change. Require a call record with no aliased field data.
                if "corner_B" not in name or np.any(first) or np.any(last) or any(
                        (called, finite, change, scale) != (1, 1, 0.0, 0.0) or not math.isnan(relative)
                        for called, finite, change, scale, relative, _ in compact):
                    raise ValueError(f"{name} invalid unavailable-field report")
                callback_relative[name] = None
                continue
            max_change, max_field = (max(entry[i] for entry in compact) for i in (2, 3))
            expected_scale = max(max_norm(first[boundary]), max_norm(last[boundary]))
            if not math.isclose(max_change, callback[name], rel_tol=16*U) or not math.isclose(
                    max_field, expected_scale, rel_tol=16*U):
                raise ValueError(f"{name} compact maxima disagree with recorded fields")
            for called, finite, change, scale, relative, _ in compact:
                if (called, finite) != (1, 1) or relative != (change / scale if scale else 0.0):
                    raise ValueError(f"{name} invalid per-rank compact sample")
            callback_relative[name] = max_change / max_field if max_field else 0.0

    if header["model"] == "B1":
        # The design's 20 transitions all change the imposed half-step and
        # final boundary fields. Confirm the waveform on both x faces at
        # each write, independently of the callback's change report.
        time = frame.events[9]
        face = np.arange(corner_count) % (n+1)
        face = (face == 0) | (face == n)
        for stage, field_slice, offset in ((6, slice(0, 3), 0),
                                           (10, slice(3, 6), header["theta"]),
                                           (16, slice(3, 6), header["theta"]),
                                           (18, slice(0, 3), 1)):
            field = frame.field("E", stage, corner_count)[face, field_slice]
            prescribed = header["drive"] * math.sin(0.1*float(time+offset))
            error = max_norm(field - np.array([0, prescribed, 0], dtype=F))
            if error > 8*U*header["drive"]:
                raise ValueError(f"B1 x-face field does not match the prescribed waveform at stage {stage}")
        if time < 20 and (callback["solve_half_E"] == 0 or callback["new_E"] == 0):
            raise ValueError("B1 imposed half-step or final boundary field was inactive")

    # The bounded production assembler omits the three exterior upper
    # planes. Their fields still enter M1/M3 and the adjacent RHS support.
    # Assert the exact remaining row set to catch a silently dropped row.
    expected = {(x+(n+1)*(y+(n+1)*z), r)
                for z, y, x in product(range(n), repeat=3) for r in range(3)}
    if set(frame.rows) != expected or set(frame.residuals) != expected:
        raise ValueError("unexpected bounded ECSIM solve row coverage")
    constraint_error = 0.0
    for key, (rank, ampere, assembled_rhs) in frame.rows.items():
        cid = key[0]
        width = n+1
        internal = min(cid % width, cid//width % width, cid//width**2) > 0
        if bool(ampere) != internal:
            raise NumericFailure(f"wrong Ampère/constraint classification for row {key}")
        if not ampere:
            if assembled_rhs != 0 or frame.rhs[key] or frame.mass[key]:
                raise NumericFailure("homogeneous constraint row has a source term")
            # Homogeneous constraint residual evaluated by the assembled
            # solver, before the application overrides boundary fields.
            constraint_error = max(constraint_error, abs(frame.residuals[key]))
            continue
        rhs_scale = 4 * F(np.pi) * header["dt"] * header["theta"]
        rhs_current = -sum(F(coeff) * F(value) for _, _, _, coeff, value in frame.rhs[key]) / rhs_scale
        matrix_current = F(0)
        predict_e = F(0)
        retained = set()
        for nid, var, mass_coeff, base, asm in frame.mass[key]:
            retained.add((nid, var))
            matrix_current += F(mass_coeff) * (et_solve[nid, var] - et_rhs[nid, var])
            predict_e += F(mass_coeff) * (et_push[nid, var] - et_solve[nid, var])
            expected = F(base) + rhs_scale * F(mass_coeff)
            if abs(F(asm) - expected) > 8*U * (abs(base) + abs(rhs_scale*F(mass_coeff))):
                raise ValueError("assembled coefficient differs from its recorded inputs")
        predict_n = F(0)
        for nid, var, midx, coeff, value in frame.rhs[key]:
            if midx >= 0 and (nid, var) not in retained:
                mass_coeff = F(frame.corners[rank, cid][3+midx])
                predict_n += -(F(coeff) / rhs_scale) / header["ec"] * mass_coeff * (et_push[nid, var] - et_rhs[nid, var])
        solve_current = rhs_current + header["ec"] * matrix_current
        s1[key] = j_push[key] - solve_current
        s1_predict[key] = header["ec"] * (predict_e + predict_n) + j_or_push[key] - j_or_dep[key]

    # Scale the fixed forward-error allowance by measured input magnitudes.
    # Measurements of the discrepancy never enter this estimate.
    # The frozen campaign still needs the analytic per-fixture support in
    # PHASE2_DESIGN.md. These reported estimates flag poor conditioning.
    abs_scale = abs(storage[:, :3]) + abs_terms[deposited_ids] + header["ec"] * mass_absolute
    roundoff_indicator = 100 * U * max_norm(abs_scale) / electron_current
    return {
        "generation": generation,
        "step": frame.events[9],
        "m1_absolute": max_norm(deposited-j_push[deposited_ids]),
        "m2_absolute": v_error,
        "m3_absolute": max_norm(deposited-j_or_dep[deposited_ids]),
        "m4": m4,
        "s1_absolute": max_norm(s1),
        "s1_prediction_error_absolute": max_norm(s1-s1_predict),
        "s1_predicted_absolute": max_norm(s1_predict),
        "reference_current": electron_current,
        "reference_velocity": v_ref,
        "max_constraint_residual": constraint_error,
        "roundoff_indicator": roundoff_indicator,
        "callback_changes": callback,
        "callback_relative_changes": callback_relative,
        "update_e_scaled_error": field_advance_error,
        "expected_next_population": expected_population,
        "face_crossing_band_cells": crossing_band,
        "min_face_crossing_margin_cells": boundary_margin,
        "n1_corner_gather_sensitivity": n1_sensitivity,
    }


def check_upper_face(frame, header):
    """Compare independent per-block views after the four E callback stages."""
    n = header["cells"]
    b = n // 2  # the linked boundary fixture has two blocks per direction
    width = n + 1
    stages = (6, 10, 16, 18)
    authoritative = {}
    replica_classes = set()
    nonzero = False
    for (stage, step, observer, origin, owner, key), value in frame.upper.items():
        if stage not in stages or step != frame.events[stage] or key % width != n:
            raise ValueError("malformed upper-face field observation")
        y, z = key // width % width, key // width**2
        # For transverse indices keep the positive-side lower corner except
        # at the domain maximum, where the last block owns index N.
        canonical = b + width*(min(y//b*b, n-b) + width*min(z//b*b, n-b))
        if observer == owner and origin == canonical:
            record_once(authoritative, (stage, key), value)
            nonzero |= any(value)
        if observer != owner:
            replica_classes.add(int(y in (0, n))+int(z in (0, n)))
    face = [n+width*(y+width*z) for y, z in product(range(width), repeat=2)]
    if set(authoritative) != set(product(stages, face)):
        raise ValueError("incomplete upper-face owner coverage")
    if header["ranks"] > 1 and replica_classes != {0, 1, 2}:
        raise ValueError("upper-face witness lacks routed face, edge or vertex copies")
    if not nonzero:
        raise ValueError("upper-face drive did not produce a nonzero value")
    for (stage, step, observer, origin, owner, key), value in frame.upper.items():
        if tuple(map(bits, value)) != tuple(map(bits, authoritative[stage, key])):
            raise NumericFailure(f"step {step} stage {stage}: stale upper-face E at {key} on rank {observer}")
    return len(frame.upper)


def evaluate(paths, wrong_pair, magnetic_pair="l1", owned_e=False):
    pending = {}
    constants = {}
    results = []
    header = None
    complete = None
    changed_deposits = 0
    upper_observations = 0
    previous_production_e = None
    for rank, (tag, *data) in records(paths):
        if tag == "A":
            ranks, compact = map(int, data)
            continue
        if tag == "H":
            cells, e, i, steps, markers = map(int, data[:5])
            lo, h, dt, theta, ec, lc, cc, c, drive = map(F, floats(data[5:14]))
            actual_pair = checked_magnetic_pair(data[14:], magnetic_pair)
            unit, bc, model, pol = data[14:18]
            header = dict(cells=cells, electron=e, ion=i, steps=steps,
                          markers=markers, lo=lo, h=h, dt=dt, theta=theta,
                          ec=ec, lc=lc, cc=cc, c=c, drive=drive,
                          unit=unit, bc=bc, model=model, pol=int(pol), ranks=ranks, compact=compact,
                          magnetic_pair=actual_pair)
            continue
        if tag == "C":
            record_once(constants, int(data[0]), np.array(floats(data[1:]), dtype=F))
            continue
        if complete is not None:
            raise ValueError("unexpected data after completion")
        if tag == "END":
            complete = int(data[0])
            continue
        generation = int(data[0])
        if generation not in pending:
            pending[generation] = Trace()
        f = pending[generation]
        if tag == "T":
            stage, index = map(int, data[1:])
            if stage == 0:
                previous = [g for g in pending if g < generation]
                for g in previous:
                    old = pending.pop(g)
                    if 9 in old.events:
                        if owned_e:
                            upper_observations += check_upper_face(old, header)
                        results.append(check_transition(old, header, constants,
                                                        g, generation, wrong_pair))
            if stage == 1:
                population = Counter(state[0] for state in f.markers.values())
                if results:
                    survivors = results[-1]["expected_next_population"]
                    if population != survivors:
                        raise NumericFailure(f"deposit {generation}: population {dict(population)} does not match the independently predicted survivors {survivors}")
                elif population != {spec: header["markers"]//len(constants) for spec in constants}:
                    raise ValueError(f"deposit {generation}: incomplete quiet-start marker population")
            if stage == 2:
                current_e = [entry[:3] for _, entry in sorted(f.fields["E", 0].items())]
                if previous_production_e is not None and current_e != previous_production_e:
                    changed_deposits += 1
                previous_production_e = current_e
            record_once(f.events, stage, index)
        elif tag in ("E", "B"):
            stage, key = map(int, data[1:3])
            rank_key = rank, tag, stage, key
            if rank_key in f.shared_seen:
                raise ValueError(f"duplicate field record {rank_key}")
            f.shared_seen.add(rank_key)
            record_shared(f.fields[tag, stage], key, floats(data[3:]))
        elif tag in ("P", "V"):
            k, species = map(int, data[1:3])
            # Each native pointer is meaningful only on its emitting
            # rank and for this deposit/push pair before relocation.
            k = rank, k
            if tag == "P":
                record_once(f.markers, k, (species, *floats(data[3:])))
            else:
                record_once(f.pushes, k, (species, int(data[3]), *floats(data[4:])))
        elif tag == "D":
            record_once(f.corners, (rank, int(data[1])), floats(data[2:]))
        elif tag == "W":
            slot, called, finite = map(int, data[1:4])
            # Older captures omit the availability bit and retain their
            # original compact-comparison semantics on replay.
            if len(data) not in (7, 8):
                raise ValueError("malformed compact boundary callback record")
            available = int(data[7]) if len(data) == 8 else 1
            if available not in (0, 1):
                raise ValueError("invalid callback storage flag")
            change, scale = floats(data[4:6])
            relative = number(data[6]) if available else float.fromhex(data[6])
            record_once(f.compact, (rank, slot), (called, finite, change, scale, relative, available))
        elif tag == "U":
            if len(data) != 9:
                raise ValueError("malformed upper-face field observation")
            stage, step, origin, owner, key = map(int, data[1:6])
            record_once(f.upper, (stage, step, rank, origin, owner, key), floats(data[6:]))
        else:
            k = tuple(map(int, data[1:3]))
            if tag == "R":
                record_once(f.rows, k, (rank, int(data[3]), number(data[4])))
            elif tag == "Q":
                f.rhs[k].append(tuple(map(int, data[3:6])) + tuple(floats(data[6:])))
            elif tag == "M":
                f.mass[k].append(tuple(map(int, data[3:5])) + tuple(floats(data[5:])))
            elif tag == "L":
                record_once(f.residuals, k, number(data[3]))
            else:
                raise ValueError(f"unrecognized trace record {tag}")

    if header is None or complete != header["steps"]:
        raise ValueError("incomplete linked run")
    if [t["step"] for t in results] != list(range(header["steps"])):
        raise ValueError("consumed deposits do not cover each simulated transition once")
    if not results:
        raise ValueError("no linked current comparison")
    if header["model"] == "B1":
        if changed_deposits == 0 or not any(
                r["callback_changes"]["solve_half_E"] > 0 for r in results) or not any(
                r["callback_changes"]["new_E"] > 0 for r in results):
            raise ValueError("the driven field fixture did not change the recorded E levels")
    if header["model"] == "B2" and not all(
            r["callback_changes"]["start_centre_B"] > 0 for r in results):
        raise ValueError("the driven B fixture was inactive in a transition")

    scores = dict(m4=all(r["m4"] for r in results))
    current_scale = max(r["reference_current"] for r in results)
    velocity_scale = max(r["reference_velocity"] for r in results)
    for record in results:
        for name in ("m1", "m3", "s1", "s1_predicted", "s1_prediction_error"):
            record[name] = record[name + "_absolute"] / current_scale
        record["m2"] = record["m2_absolute"] / velocity_scale
    for name in ("m1", "m2", "m3", "s1", "s1_predicted", "s1_prediction_error",
                 "roundoff_indicator", "max_constraint_residual", "update_e_scaled_error"):
        scores[name] = max(r[name] for r in results)
    gated = ["m2", "m3", "s1_prediction_error"]
    if header["model"] != "B2":
        gated.append("m1")
    if header["bc"] == "FD" and header["model"] in ("B0", "N1"):
        gated.append("s1")
    failures = [name for name in gated if scores[name] > LIMIT]
    if not scores["m4"]:
        failures.append("m4")
    if scores["roundoff_indicator"] > LIMIT / 10:
        raise ValueError("round-off estimate exceeds one tenth of the tolerance")
    case = dict(model=header["model"], bc=header["bc"], unit=header["unit"],
                theta=float(header["theta"]), polarization=bool(header["pol"]),
                ranks=header["ranks"], compact_callbacks=bool(header["compact"]))
    if magnetic_pair == "s2":
        case["magnetic_pair"] = magnetic_pair
    if owned_e:
        case["upper_face_observations"] = upper_observations
    return dict(status="FAIL" if failures else "PASS", failures=failures,
                scores=scores, tolerance=LIMIT, gated=gated, case=case,
                transitions=results, changed_deposit_fields=changed_deposits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path, nargs="+", help="trace files in ascending MPI rank order")
    parser.add_argument("result", type=Path)
    parser.add_argument("--magnetic-pair", choices=["l1", "s2"], default="l1",
                        help="magnetic pair compiled into the linked driver")
    parser.add_argument("--shift-deposit", action="store_true",
                        help="negative control selecting the end-of-step deposit")
    parser.add_argument("--electric-advance-only", action="store_true",
                        help="check the UpdateE time-level equation on all saved rank replicas")
    parser.add_argument("--owned-e-callbacks", action="store_true",
                        help="require the upper-face owner/replica observations")
    args = parser.parse_args()
    try:
        result = (verify_electric_advance(args.trace, args.magnetic_pair) if args.electric_advance_only
                  else evaluate(args.trace, args.shift_deposit, args.magnetic_pair, args.owned_e_callbacks))
    except NumericFailure as exc:
        result = {"status": "FAIL", "reason": str(exc)}
    except (ValueError, KeyError, IndexError, OSError) as exc:
        result = {"status": "ERROR", "reason": str(exc)}
    args.result.write_text(json.dumps(result, indent=2) + "\n")
    print(result["status"], result.get("reason", result.get("scores", result.get("max_scaled_error"))))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    sys.exit(main())
