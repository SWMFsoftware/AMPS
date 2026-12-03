#!/usr/bin/env python3
"""Score exact coupled GCV-10 channels on the linked periodic C2 preflight."""

import argparse
import cmath
from collections import defaultdict
import hashlib
from itertools import chain, product
import json
import math
from pathlib import Path


CHANNEL_LIMIT = 1e-10
SUPPORT_LIMIT = CHANNEL_LIMIT / 10
U = 2.0 ** -53
TRIPLES = tuple(product(range(3), repeat=3))
VERTICES = tuple(product(range(2), repeat=3))
TRACE_VALUES = {"F": 6, "K": 255, "A": 2, "M": 2, "P": 12, "N": 9, "H": 3, "D": 6, "J": 6, "T": 3}
TRACE_KEYS = {"F": 2, "K": 2, "A": 3, "M": 4, "P": 3, "N": 3, "H": 1, "D": 2, "J": 2, "T": 2}
TRANSITION_RECORDS = frozenset(("A", "K", "P", "N", "D", "J", "T"))


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(a, factor):
    return tuple(x * factor for x in a)


def norm(a):
    return math.sqrt(dot(a, a))


def square_change(old, new):
    return dot(sub(new, old), add(new, old))


def perpendicular(electric, direction):
    return sub(electric, scale(direction, dot(electric, direction)))


def cross(a, b):
    return tuple(a[(d+1)%3]*b[(d+2)%3]-a[(d+2)%3]*b[(d+1)%3] for d in range(3))


def polarization_speed_squared_change(electric, direction, bmag, db, de):
    # First variation of |P_b E|²/|B|². For b=B/|B|, δ|B|=b·δB and
    # δb=P_b δB/|B|. Contributions from varying b and |B| both belong
    # to the magnetic model defect. Keep their signs through the sum.
    e_perp = perpendicular(electric, direction)
    magnitude_change = dot(direction, db)
    tangent_change = perpendicular(db, direction)
    return (2/bmag**2)*(dot(e_perp,de) -
        (dot(electric,direction)*dot(e_perp,tangent_change) +
         dot(e_perp,e_perp)*magnitude_change)/bmag)


def kv(path):
    return {a[0]: a[1:] for line in path.read_text().splitlines()
            if (a := line.split("#", 1)[0].split())}


def parse_trace_record(data):
    kind = data[0]
    header = tuple(int(value) for value in data[1:1 + TRACE_KEYS[kind]])
    values = tuple(float.fromhex(value) for value in data[1 + TRACE_KEYS[kind]:])
    if len(values) != TRACE_VALUES[kind] or not all(map(math.isfinite, values)):
        raise ValueError(f"invalid trace record {kind} {header}")
    return kind, header, values


def records(path):
    table = {key: {} for key in TRACE_VALUES}
    completed = None
    with path.open() as f:
        if f.readline().strip() != "# GCV10_PREFLIGHT 1":
            raise ValueError("unsupported preflight trace")
        for line in f:
            if completed is not None:
                raise ValueError("trace contains records after completion")
            data = line.split()
            if line.startswith("# GCV10_COMPLETED "):
                completed = int(data[2])
                continue
            key, header, values = parse_trace_record(data)
            if header in table[key]:
                raise ValueError(f"invalid trace record {key} {header}")
            table[key][header] = values
    if completed is None:
        raise ValueError("missing completion record")
    return table, completed


def streamed_transitions(path, steps):
    """Keep the current transition and its adjacent field levels resident."""
    table = {key: {} for key in TRACE_VALUES}
    n = 0
    with path.open() as f:
        if f.readline().strip() != "# GCV10_PREFLIGHT 1":
            raise ValueError("unsupported preflight trace")
        for line in f:
            data = line.split()
            if line.startswith("# GCV10_COMPLETED "):
                if int(data[2]) != steps or n+1 != steps or f.readline():
                    raise ValueError("inconsistent trace completion")
                yield table
                return
            kind, header, values = parse_trace_record(data)
            if kind in TRANSITION_RECORDS:
                step = header[0]
                if step == n+1 and step < steps:
                    # The next solve starts after F^(n+1) is complete.
                    # Carry F^n and F^(n+1) forward for the tangent lag.
                    yield table
                    previous = {key: value for key, value in table["F"].items() if key[0] >= n}
                    table = {key: {} for key in TRACE_VALUES}
                    table["F"] = previous
                    n += 1
                if step != n:
                    raise ValueError("transition trace has stale or missing records")
            elif kind == "F":
                if header[0] not in (n, n+1):
                    raise ValueError("field record falls outside its transition")
            elif n != 0:
                raise ValueError("initialization record occurs after step zero")
            if header in table[kind]:
                raise ValueError(f"repeated trace record {kind} {header}")
            table[kind][header] = values
    raise ValueError("missing completion record")


class Grid:
    def __init__(self, size, lower, h):
        self.size, self.lower, self.h = size, lower, h

    def id(self, x, y, z):
        n = self.size
        return (x % n) + n * ((y % n) + n * (z % n))

    def position(self, idx):
        n = self.size
        return idx % n, (idx // n) % n, idx // (n * n)

    def translate(self, idx, delta):
        return self.id(*add(self.position(idx), delta))

    def cic(self, x, field):
        cell = tuple((d - self.lower) / self.h for d in x)
        base = tuple(map(math.floor, cell))
        u = sub(cell, base)
        terms = [(field[self.id(*add(base, off))], math.prod(
            u[d] if off[d] else 1.0 - u[d] for d in range(3))) for off in VERTICES]
        return tuple(math.fsum(v[d] * w for v, w in terms) for d in range(3))

    def cic_directional_derivative(self, x, field, displacement):
        # Directional derivative of the trilinear corner interpolant.
        # A reported knot crossing means this local derivative can change
        # along the particle trajectory and needs a separate order bound.
        cell = tuple((d - self.lower) / self.h for d in x)
        base = tuple(map(math.floor, cell))
        u = sub(cell, base)
        terms = []
        for off in VERTICES:
            basis = tuple(u[d] if off[d] else 1.0-u[d] for d in range(3))
            weight = math.fsum((1 if off[d] else -1)*displacement[d]/self.h
                               *basis[(d+1)%3]*basis[(d+2)%3] for d in range(3))
            terms.append((field[self.id(*add(base, off))], weight))
        return tuple(math.fsum(v[d]*w for v, w in terms) for d in range(3))

    def s2(self, x):
        cell = tuple((d - self.lower) / self.h for d in x)
        base = tuple(map(math.floor, cell))
        frac = tuple(d - 0.5 for d in sub(cell, base))
        values = [(0.5 * (0.5 - u) ** 2, 0.75 - u * u, 0.5 * (0.5 + u) ** 2) for u in frac]
        derivatives = [(-(0.5 - u) / self.h, -2 * u / self.h, (0.5 + u) / self.h) for u in frac]
        stencil = []
        for off in TRIPLES:
            node = self.id(*(base[d] + off[d] - 1 for d in range(3)))
            a, b, c = (values[d][off[d]] for d in range(3))
            dx, dy, dz = (derivatives[d][off[d]] for d in range(3))
            stencil.append((node, a * b * c, (dx * b * c, a * dy * c, a * b * dz)))
        return stencil


def gather_b(stencil, field, gradient=False):
    b = tuple(math.fsum(field[node][d] * weight for node, weight, _ in stencil) for d in range(3))
    if not gradient:
        return b
    direction = scale(b, 1.0 / norm(b))
    grad = tuple(math.fsum(coeff[d] * dot(field[node], direction)
                           for node, _, coeff in stencil) for d in range(3))
    return b, direction, grad


def gc_bstar(stencil, field, direction, grad, magnitude, magnetic, c_star):
    # grad_i b_j = [grad_i B_j - b_j grad_i |B|] / |B|.
    db = [tuple(math.fsum(derivative[d]*field[node][j] for node, _, derivative in stencil)
                for j in range(3)) for d in range(3)]
    db = [scale(sub(row, scale(direction, grad[d])), 1/magnitude)
          for d, row in enumerate(db)]
    curl_b = tuple(db[(d+1)%3][(d+2)%3]-db[(d+2)%3][(d+1)%3] for d in range(3))
    b_star = add(magnetic, scale(curl_b, c_star))
    b_star_parallel = dot(direction, b_star)
    if not b_star_parallel > 0:
        raise ValueError("commit-stage oracle encountered nonpositive B-star parallel")
    return scale(b_star, 1/b_star_parallel), b_star_parallel


def load_uniform(seed, marker, slot):
    # Independent integer reconstruction of the documented counter rule.
    mask = (1 << 64) - 1
    word = (seed + 0x9e3779b97f4a7c15 * (4 * marker + slot + 1)) & mask
    word = ((word ^ (word >> 30)) * 0xbf58476d1ce4e5b9) & mask
    word = ((word ^ (word >> 27)) * 0x94d049bb133111eb) & mask
    word ^= word >> 31
    return math.ldexp((word >> 12) + 0.5, -52)


def wave_at(grid, cell, shift, coefficient):
    phase = cmath.exp(2j*math.pi*(sum(grid.position(cell))+shift)/grid.size)
    return tuple((z*phase).real for z in coefficient)


def wave_seed(directory, params):
    rows = (directory/"gcv10_wave.seed").read_text().splitlines()
    if (len(rows) != 15 or rows[0] != "GCV10_DIAGONAL_WAVE 1" or rows[1].split() !=
            [params[key][0] for key in ("unit_mode", "case", "polarization")]):
        raise ValueError("wave seed metadata does not match the linked parameters")
    scalar = lambda key: float(params[key][0])
    spacing = (scalar("xmax")-scalar("xmin"))/scalar("cells_per_dim")
    expected = (scalar("dt"), spacing, norm(tuple(map(float, params["B0"]))), scalar("number_density"))
    actual = tuple(map(float, rows[2].split()))
    if len(actual) != len(expected) or not all(math.isclose(a, b, rel_tol=16*U) for a, b in zip(actual, expected)):
        raise ValueError("wave seed physical metadata differs from the declared fixture")
    raw = [tuple(map(float, row.split())) for row in rows[3:]]
    if any(len(row) != 6 or not all(map(math.isfinite, row)) for row in raw):
        raise ValueError("wave seed does not contain the declared field and ion modes")
    return [tuple(complex(*pair) for pair in zip(row[::2], row[1::2])) for row in raw]


def wave_field_start(grid, b0, seed, data, curl, dt, c, e_conv, b_conv, check_lag):
    scale_b = norm(b0)
    nc = grid.size**3
    electric, old_half, magnetic, magnetic_previous = seed[:4]
    e_prev_half = [wave_at(grid, corner, 0.0, old_half) for corner in range(nc)]
    field_error, faraday_error = 0.0, 0.0
    for cell in range(nc):
        stored = data["F"][0, cell]
        e = wave_at(grid, cell, 0.0, electric)
        b = add(b0, wave_at(grid, cell, 1.5, magnetic))
        field_error = max(field_error, norm(sub(stored[:3], e)) * e_conv/b_conv,
                          norm(sub(stored[3:6], b)))
        b_previous = add(b0, wave_at(grid, cell, 1.5, magnetic_previous))
        if check_lag:
            field_error = max(field_error, norm(sub(data["H"][cell,], b_previous)))
        curl_e = tuple(math.fsum(e_prev_half[corner][component]*coefficient
                                for corner, component, coefficient in row) for row in curl[cell])
        residual = add(sub(b, b_previous), scale(curl_e, c*dt*e_conv/b_conv))
        faraday_error = max(faraday_error, norm(residual))
    return {"startup_field_error_over_B0": field_error/scale_b,
            "startup_faraday_error_over_B0": faraday_error/scale_b}


def thermal_loading(grid, params, diag, units, species_ids, begins, ion_seed=None):
    seed = int(params["gcv10_thermal_seed"][0])
    factors = tuple(map(float, params["gcv10_temperature_factors"]))
    b0 = tuple(map(float, params["B0"]))
    abs_b = norm(b0)
    base_mu = float(params["mu_electron"][0])
    n = grid.size
    lattice = int(params["particles_per_cell_dim"][0])
    population = n**3 * lattice**3
    ion_wave_scale = max(math.hypot(*map(abs, vector)) for vector in ion_seed) if ion_seed is not None else 0.0
    sample = {}
    errors = []
    speed, moments = {"electron": [], "ion": []}, []
    for _, species, initial in begins:
        x, velocity, vpar, mu = initial[1:4], initial[4:7], initial[7], initial[8]
        label = "electron" if species == species_ids["electron"] else "ion"
        slot = 0 if label == "electron" else 1
        axis = tuple((d - grid.lower) / grid.h for d in x)
        cell = tuple(map(math.floor, axis))
        offsets = tuple(map(float, params[f"lattice_offset_{label}"]))
        subaxes = tuple(lattice * (a - c) - f for a, c, f in zip(axis, cell, offsets))
        indices = tuple(map(round, subaxes))
        if any(i not in range(lattice) or abs(i-x) > 64 * U for i, x in zip(indices, subaxes)):
            raise ValueError("thermal start does not match the canonical lattice")
        a, b, c = indices
        site = a + lattice*(b+lattice*c)
        corner = grid.id(*cell)
        key = slot * population + corner * lattice**3 + site
        if key in sample:
            raise ValueError("repeated thermal initial key")
        sample[key] = (velocity, vpar, mu)
        m_code, _, _, _ = units[species]
        temperature = factors[slot] * base_mu * abs_b
        sigma = math.sqrt(temperature / m_code)
        p0, p1, p2, p3 = (load_uniform(seed, key, j) for j in range(4))
        r0, a0 = sigma * math.sqrt(-2 * math.log(p0)), 2 * math.pi * p1
        expected_vpar = r0 * math.cos(a0)
        if slot == 0:
            expected_mu = -temperature * math.log(p2) / abs_b
            if temperature > 0:
                errors.extend((abs(vpar-expected_vpar) / sigma, abs(mu-expected_mu) / (temperature/abs_b)))
            elif vpar != 0 or mu != 0:
                raise ValueError("cold electron control contains parallel energy or a magnetic moment")
            moments.append(mu)
        else:
            expected = (expected_vpar, r0 * math.sin(a0),
                        sigma * math.sqrt(-2 * math.log(p2)) * math.cos(2 * math.pi * p3))
            if ion_seed is not None:
                expected = add(expected, wave_at(grid, corner, 0.0, ion_seed[site]))
            normalization = sigma or ion_wave_scale
            error = norm(sub(velocity, expected))
            if normalization:
                errors.append(error / normalization)
            elif error:
                raise ValueError("zero-temperature unperturbed ion control has nonzero velocity")
        speed[label].append(norm(velocity))
    if len(sample) != 2 * population or int(diag[24]) != population or int(diag[25]) != population:
        raise ValueError("wrong initial thermal population")
    ordered = tuple(sample[i] for i in range(2 * population))
    m_e, q_e, _, _ = units[species_ids["electron"]]
    omega_e = abs(q_e) * abs_b / m_e
    sigma_e = math.sqrt(factors[0]*base_mu*abs_b/m_e)
    return {
        "maximum_loading_error_in_thermal_units": max(errors, default=0.0),
        "seed": seed,
        "canonical_load_sha256": hashlib.sha256(repr(ordered).encode()).hexdigest(),
        "sigma_e_code_speed": sigma_e,
        "omega_e_dt": omega_e * float(params["dt"][0]),
        "maximum_in_plane_gyroradius_over_cell": math.sqrt(2*max(moments)*abs_b/m_e)/(grid.h*omega_e),
        "max_loaded_velocity_code_units": {key: max(vals) for key, vals in speed.items()},
        "maximum_perpendicular_speed_code_units": math.sqrt(2*max(moments)*abs_b/m_e),
    }


def curls(grid, length):
    # C1 averages the four signed corner differences on each centre face.
    # The contribution of a corner basis vector e_j is grad(shape) x e_j.
    factor = 1.0 / (4.0 * grid.h * length)
    result = []
    for centre in range(grid.size**3):
        rows = [[], [], []]
        for vertex in VERTICES:
            corner = grid.translate(centre, vertex)
            gx, gy, gz = (factor * (2 * v - 1) for v in vertex)
            rows[0].extend(((corner, 2, gy), (corner, 1, -gz)))
            rows[1].extend(((corner, 0, gz), (corner, 2, -gx)))
            rows[2].extend(((corner, 1, gx), (corner, 0, -gy)))
        result.append(rows)
    return result


def composition_check(curl, matrix, scaled, nc):
    wanted = defaultdict(float)
    for centre in curl:
        for row in centre:
            for i, a, c in row:
                for j, b, d in row:
                    wanted[(i, a, j, b)] += scaled * c * d
    for i in range(nc):
        for a in range(3):
            wanted[(i, a, i, a)] += 1.0
    scale_max = max(abs(v) for v in wanted.values())
    return max(abs(matrix.get(k, (0.0,))[0] - wanted[k])
               for k in set(matrix) | set(wanted)) / scale_max


class Ledger:
    def __init__(self):
        self.terms = defaultdict(list)

    def sum(self, key, value):
        self.terms[key].append(value)

    def totals(self):
        return {key: math.fsum(terms) for key, terms in self.terms.items()}

    def error_bound(self, energy):
        # The independent reconstruction uses fsum for reductions. Allow
        # an ordinary binary64 sum over all entries and 256 operations per
        # term, with channels evaluated separately to bound cancellation.
        n = max(map(len, self.terms.values())) + 256
        return 4 * (n * U / (1 - n * U)) * max(
            math.fsum(map(abs, terms)) for terms in self.terms.values()) / energy


def close_step(grid, mu_conv, velocity, units, electron, pol, dt, theta,
               old, new, fields, markers, ends, linear, electric_conv, magnetic_conv,
               direction_data=None, polarization_defect=False, wave=False, endpoint_commits=None):
    nc = grid.size**3
    volume = (grid.h * velocity)**3
    e0, e1, eth = [[v[a:b] for v in data]
                   for data, a, b in ((old, 0, 3), (new, 0, 3), (fields, 3, 6))]
    b0, b1 = [[v[3:6] for v in data] for data in (old, new)]
    if any(row[:3] != original for row, original in zip(fields, e0)):
        raise ValueError("deposit snapshot and the periodic old E differ")
    ledger = Ledger()
    polarization_terms = defaultdict(list)
    if direction_data:
        bprevious, lag_states, split_current, curl, c, startup = direction_data
        lag_states = iter(lag_states)
        moving_centres = [[[] for _ in range(3)] for _ in range(nc)]
        errors = {"maximum_tangent_error_times_dt": 0.0, "maximum_tangent_signal_times_dt": 0.0,
                  "maximum_startup_velocity_error": 0.0}
        if endpoint_commits is not None:
            commit_velocities = iter(endpoint_commits)
            errors.update(maximum_D34_commit_error_over_c=0.0,
                          maximum_retained_polarization_signal_over_c=0.0)
    for node in range(nc):
        # Mass taps follow (self, minus, plus) with x fastest.
        taps = [(grid.translate(node, (x, y, z)), i + 3*j + 9*k)
                for i, x in enumerate((0, -1, 1)) for j, y in enumerate((0, -1, 1))
                for k, z in enumerate((0, -1, 1))]
        mass = fields[node][12:]
        current = tuple(math.fsum([fields[node][6+a]] + [
            mass[9*k+3*a+b] * eth[column][b] * electric_conv
            for column, k in taps for b in range(3)]) for a in range(3))
        eth_g = scale(eth[node], electric_conv)
        ledger.sum("Wf0", volume / (8 * math.pi) *
                   (dot(e0[node], e0[node]) * electric_conv**2 + dot(b0[node], b0[node]) * magnetic_conv**2))
        ledger.sum("Wf1", volume / (8 * math.pi) *
                   (dot(e1[node], e1[node]) * electric_conv**2 + dot(b1[node], b1[node]) * magnetic_conv**2))
        ledger.sum("dF", volume / (8 * math.pi) *
                   (square_change(e0[node], e1[node]) * electric_conv**2 +
                    square_change(b0[node], b1[node]) * magnetic_conv**2))
        ledger.sum("JW", dt * volume * dot(current, eth_g))
        ledger.sum("W_r", -volume / (4 * math.pi * theta) *
                   dot(eth_g, [linear[node, i][1] for i in range(3)]))
        magnetization = fields[node][9:12]
        if direction_data:
            intrinsic, moving = split_current[node][:3], split_current[node][3:]
            ledger.sum("MV_work", dt * volume * dot(moving, eth_g))
            ledger.sum("MV_work_magnitude", dt * volume * abs(dot(moving, eth_g)))
            ledger.sum("split_work_error", dt * volume * abs(dot(sub(magnetization, add(intrinsic, moving)), eth_g)))
            magnetization = intrinsic
        ledger.sum("BET_work", dt * volume * dot(magnetization, eth_g))
    for marker, end in zip(markers, ends):
        species, initial = marker
        end_species, final = end
        w, x, v, vp, mu, mid = initial[0], initial[1:4], initial[4:7], initial[7], initial[8], initial[9:12]
        w1, x1, v1, vp1, mu1 = final[0], final[1:4], final[4:7], final[7], final[8]
        if w <= 0 or mu < 0 or end_species != species or w1 != w or mu1 != mu:
            raise ValueError("marker changed species, represented weight or moment")
        m_code, q_code, m_gaussian, q_gaussian = units[species]
        electric_half = grid.cic(x, eth)
        qwork = q_gaussian * w * velocity * electric_conv * dt
        kinetic = 0.5 * w * m_gaussian * velocity**2
        if species != electron:
            ledger.sum("Wp0", kinetic * dot(v, v))
            ledger.sum("Wp1", kinetic * dot(v1, v1))
            ledger.sum("dI", kinetic * square_change(v, v1))
            ledger.sum("IW", qwork * dot(electric_half, mid))
            continue
        s0 = grid.s2(x)
        old_b, direction, grad = gather_b(s0, b0, gradient=True)
        next_b_old_x = gather_b(s0, b1)
        next_b_new_x = gather_b(grid.s2(x1), b1)
        norm_b0, norm_b01, norm_b1 = norm(old_b), norm(next_b_old_x), norm(next_b_new_x)
        old_e = grid.cic(x, e0)
        end_e_at_old_x = grid.cic(x, e1)
        end_e = grid.cic(x1, e1)
        vpol = scale(perpendicular(sub(electric_half, old_e), direction),
                     m_code / (q_code * norm_b0**2 * theta * dt)) if pol else (0., 0., 0.)
        vgc = sub(mid, vpol)
        wmu = w * mu * mu_conv * magnetic_conv
        if direction_data:
            rate, lagged = next(lag_states)
            previous = gather_b(s0, bprevious)
            delta = perpendicular(sub(direction, scale(previous, 1.0 / norm(previous))), direction)
            error = norm(sub(scale(rate, dt), delta))
            errors["maximum_tangent_error_times_dt"] = max(errors["maximum_tangent_error_times_dt"], error)
            errors["maximum_tangent_signal_times_dt"] = max(errors["maximum_tangent_signal_times_dt"], norm(delta))
            if wave and (startup or endpoint_commits is not None):
                h_star, b_star_parallel = gc_bstar(s0, b0, direction, grad, norm_b0, old_b, m_code*vp/q_code)
            if startup:
                if wave:
                    # At X^1/2 use the old S2 field and the unpolarized
                    # implicit response with E^0 and the backward tangent.
                    # B* = B + (m vpar/q) curl b and E* = E^0 -
                    # (mu/q) grad|B| - (m vpar/q) dot b.
                    e_star = sub(sub(old_e, scale(grad, mu/q_code)),
                                 scale(delta, m_code*vp/(q_code*dt)))
                    vbar = vp + q_code*dt/(2*m_code)*dot(h_star, e_star)
                    initial_gc = add(scale(h_star, vbar),
                                     scale(cross(e_star, direction), 1/b_star_parallel))
                else:
                    # The legacy direction witness starts at B=B0 e_x.
                    initial_gc = (vp, -(m_code/q_code)*vp*delta[2]/(dt*norm_b0), -old_e[1]/norm_b0)
                startup_error = norm(sub(initial_gc, lagged))
                errors["maximum_startup_velocity_error"] = max(errors["maximum_startup_velocity_error"], startup_error)
            if endpoint_commits is not None:
                # vpar_new = 2*vpar_mid-vpar_old. Reconstruct the R1
                # predictor X* = X_old + dt/2 (V_mid +
                # (vpar_new-vpar_mid)*h_old), then evaluate the velocity
                # that must be removed from the committed endpoint V_t.
                vprime = add(mid, scale(h_star, (vp1-vp)/2))
                predictor = add(x, scale(vprime, dt/2))
                b_predictor = gather_b(grid.s2(predictor), b0)
                bmag_predictor = norm(b_predictor)
                if pol:
                    direction_predictor = scale(b_predictor, 1/bmag_predictor)
                    delta_e = sub(grid.cic(predictor, eth), grid.cic(predictor, e0))
                    transport_pol = scale(perpendicular(delta_e, direction_predictor),
                        m_code/(q_code*bmag_predictor**2*theta*dt))
                else:
                    transport_pol = (0., 0., 0.)
                expected_commit = sub(v1, transport_pol)
                commit_error = norm(sub(next(commit_velocities), expected_commit))*velocity/c
                retained_signal = norm(transport_pol)*velocity/c
                errors["maximum_D34_commit_error_over_c"] = max(
                    errors["maximum_D34_commit_error_over_c"], commit_error)
                errors["maximum_retained_polarization_signal_over_c"] = max(
                    errors["maximum_retained_polarization_signal_over_c"], retained_signal)
            dipole = scale(perpendicular(lagged, direction), 2*kinetic*vp / (norm_b0*magnetic_conv))
            ledger.sum("C_db", 2*kinetic*vp*dot(delta, vgc))
            ledger.sum("MV_increment", dot(dipole, sub(next_b_old_x, old_b))*magnetic_conv)
            for node, weight, _ in s0:
                for d in range(3):
                    moving_centres[node][d].append(weight * dipole[d] / volume)
        ga = wmu * dt * dot(vgc, grad)
        bet = wmu * dot(direction, sub(next_b_old_x, old_b))
        # Convex norm defect evaluated without subtracting nearly equal
        # magnitudes. The alternative handles a reversed field direction.
        parallel = dot(direction, next_b_old_x)
        bperp = perpendicular(next_b_old_x, direction)
        rb = dot(bperp, bperp) / (norm_b01 + parallel) if parallel > 0 else norm_b01 - parallel
        pol0 = scale(perpendicular(old_e, direction), 1 / norm_b0)
        pol01 = scale(perpendicular(end_e_at_old_x, direction), 1 / norm_b0)
        pol1 = scale(perpendicular(end_e, scale(next_b_new_x, 1 / norm_b1)), 1 / norm_b1)
        ledger.sum("Wmu0", wmu * norm_b0)
        ledger.sum("Wp0", kinetic * (vp**2 + (dot(pol0, pol0) if pol else 0.0)) + wmu * norm_b0)
        ledger.sum("Wp1", kinetic * (vp1**2 + (dot(pol1, pol1) if pol else 0.0)) + wmu * norm_b1)
        ledger.sum("dG", kinetic * (vp1 - vp) * (vp1 + vp))
        ledger.sum("GW", qwork * dot(electric_half, vgc))
        ledger.sum("Gmir", ga)
        ledger.sum("BET_mu", bet)
        ledger.sum("R_bet2", wmu * rb)
        displacement = wmu * (norm_b1 - norm_b01)
        mirror_polarization = wmu * dt * dot(vpol, grad)
        ledger.sum("R_disp", displacement - ga)
        ledger.sum("R_tr", displacement - ga - mirror_polarization)
        ledger.sum("R_polmu", mirror_polarization)
        ledger.sum("dMu", wmu * (norm_b1 - norm_b0))
        if pol:
            ledger.sum("POL_work", qwork * dot(electric_half, vpol))
            ledger.sum("POL_frozen", kinetic * square_change(pol0, pol01))
            ledger.sum("R_polB", kinetic * square_change(pol01, pol1))
            ledger.sum("dPol", kinetic * square_change(pol0, pol1))
            if polarization_defect:
                # K_E = (m w/2) |P_b E|²/|B|², in solver energy units
                # after the same length conversion used for the kinetic
                # energy. Differentiate with respect to δB and δE:
                # δK_E = mw/|B|² [E_perp·δE - (E·b)(E·δb)
                #                      - |E_perp|² (b·δB)/|B|],
                # δb = P_b δB/|B|. Use E^{n+1} for both terms, as in the
                # recorded R_polB, and linearize at X_old and B^n.
                # D_pol dt uses the field change at fixed X. The spatial
                # term uses δx=dt Vbar and the independent CIC/S2 gradients.
                displacement_model = scale(mid, dt)
                advected_b = tuple(math.fsum(dot(coeff, displacement_model)*b0[node][d]
                                   for node, _, coeff in s0) for d in range(3))
                advected_e = grid.cic_directional_derivative(x, e1, displacement_model)
                time_term = kinetic*polarization_speed_squared_change(end_e_at_old_x, direction, norm_b0,
                                                                      sub(next_b_old_x, old_b), (0., 0., 0.))
                spatial_term = kinetic*polarization_speed_squared_change(end_e_at_old_x, direction, norm_b0,
                                                                         advected_b, advected_e)
                actual = kinetic * square_change(pol01, pol1)
                polarization_terms["D_pol_dt"].append(time_term)
                polarization_terms["transport_dt"].append(spatial_term)
                polarization_terms["subtracted_remainder"].append(math.fsum((actual,-time_term,-spatial_term)))
                polarization_terms["CIC_cell_crossings"].append(any(math.floor((a-grid.lower)/grid.h) !=
                    math.floor((b-grid.lower)/grid.h) for a,b in zip(x,x1)))
    if direction_data:
        if next(lag_states, None) is not None:
            raise ValueError("unused direction state records")
        moving_ref = [[[] for _ in range(3)] for _ in range(nc)]
        for centre, rows in enumerate(curl):
            for component, row in enumerate(rows):
                density = math.fsum(moving_centres[centre][component])
                for corner, d, coeff in row:
                    moving_ref[corner][d].append(c * coeff * density)
        reference = [tuple(map(math.fsum, row)) for row in moving_ref]
        signal = max(map(norm, reference))
        errors["maximum_moving_current_signal"] = signal
        current_error = max(norm(sub(vector, actual[3:]))
                            for vector, actual in zip(reference, split_current))
        if not signal and current_error:
            raise ValueError("unexpected moving current for a zero reference")
        errors["moving_current_relative_error"] = current_error/signal if signal else 0.0
        return ledger, errors, {k: math.fsum(v) for k,v in polarization_terms.items()}
    return ledger, {}, {k: math.fsum(v) for k,v in polarization_terms.items()}


def score(directory, require_direction=False, polarization_defect=False, require_commit=False):
    manifest = kv(directory / "gcv05_code_manifest.txt")
    scalar = lambda name: float(manifest[name][0])
    count = int(manifest["n_steps"][0])
    if count < 1 or int((directory / "exit_code").read_text()) != 0:
        raise ValueError("linked run did not complete the declared steps")
    transitions = streamed_transitions(directory/"gcv10_preflight.trace", count)
    data = next(transitions)
    params = kv(directory / "gcv05.params")
    grid = Grid(8, float(params["xmin"][0]), scalar("cell_size"))
    nc = grid.size**3
    nc_marker = int(2 * scalar("particles_per_species"))
    mode = manifest["compiled_unit_mode"][0]
    case = manifest["case"][0]
    wave = case in {"W", "W-db"}
    direction_witness = any(data[k] for k in ("H", "D", "J"))
    score_commit = bool(data["T"])
    if require_commit and not score_commit:
        raise ValueError("required D34 endpoint commit records are missing")
    if score_commit and case != "W-db":
        raise ValueError("D34 endpoint commit records require W-db")
    if require_direction and not direction_witness:
        raise ValueError("required direction-witness trace records are missing")
    if mode not in {"SI", "NORM"} or (not wave and case not in {"C2", "U"}) or scalar("mpi_ranks") != 1:
        raise ValueError("unsupported periodic preflight configuration")
    dt, theta, pol = scalar("ecsim_dtTotal"), scalar("ecsim_theta"), bool(scalar("polarization_enabled"))
    if theta != 0.5 or scalar("real_corners") != nc:
        raise ValueError("unsupported mesh or theta")
    if mode == "SI":
        c, length, e_conv, b_conv = 29979245800, 100, 1e6/29979245800, 1e4
        q_factor, m_factor = 0.1*c, 1000
    else:
        c = length = e_conv = b_conv = q_factor = m_factor = 1
    conv = {"ecsim_LightSpeed": c, "ecsim_length_conv": length, "ecsim_E_conv": e_conv, "ecsim_B_conv": b_conv}
    if any(scalar(key) != expected for key, expected in conv.items()):
        raise ValueError("build conversions differ from declared mode")
    mu_conv = m_factor * length**2 / b_conv
    species = ("electron", "ion")
    ids = {s: int(manifest[f"{s}_species"][0]) for s in species}
    units = {}
    for s in species:
        q = scalar(f"{s}_charge_C") if mode == "SI" else scalar(f"units_si2no_q_{s}")
        m = scalar(f"{s}_mass_kg") if mode == "SI" else scalar(f"units_si2no_m_{s}")
        units[ids[s]] = (m, q, m*m_factor, q*q_factor)
    if direction_witness:
        if case != "W-db" and (mode != "NORM" or case != "C2" or not pol):
            raise ValueError("unsupported periodic direction witness")
    diag = [[float(x) for x in line.split()] for line in (directory/"gcv05_diag.dat").read_text().splitlines()
            if line and not line.startswith("#")]
    if len(diag) != count + 1:
        raise ValueError("missing diagnostic energy rows")
    curl = curls(grid, length)
    matrix_error = composition_check(curl, data["M"], (theta*c*dt)**2, nc)
    result = {"scope": "linked periodic GCV-10 development preflight", "case": case,
              "unit_mode": mode, "polarization": pol, "matrix_composition_rel": matrix_error, "steps": []}
    if wave:
        if direction_witness != (case == "W-db"):
            raise ValueError("diagonal wave trace has wrong direction-history mode")
        seed = wave_seed(directory, params)
        b0 = tuple(map(float, params["B0"]))
        result["wave_start"] = wave_field_start(grid, b0, seed, data, curl, dt, c, e_conv, b_conv, case=="W-db")
        if max(result["wave_start"].values()) > 1e-12:
            raise ValueError("wave startup fields or history disagree with its declared seed")
    for n, data in enumerate(chain((data,), transitions)):
        row_counts = {"F": (2 if n == 0 else 3)*nc, "K": nc, "A": nc*3,
                      "P": nc_marker, "N": nc_marker, "M": nc*81*3 if n == 0 else 0,
                      "H": nc if direction_witness and n == 0 else 0,
                      "D": nc_marker//2 if direction_witness else 0,
                      "J": nc if direction_witness else 0,
                      "T": nc_marker//2 if score_commit else 0}
        if any(len(data[key]) != value for key, value in row_counts.items()):
            raise ValueError(f"transition {n} does not cover the declared grid and markers")
        begin = sorted((i, s, a) for (step, i, s), a in data["P"].items() if step == n)
        end = sorted((i, s, a) for (step, i, s), a in data["N"].items() if step == n)
        if [i for i, _, _ in begin] != list(range(nc_marker)) or [i for i, _, _ in end] != list(range(nc_marker)):
            raise ValueError("non-bijective marker pairing")
        if n == 0 and (case == "U" or wave):
            result["thermal_loading"] = thermal_loading(
                grid, params, diag[0], units, ids, begin, seed[4:] if wave else None)
            if result["thermal_loading"]["maximum_loading_error_in_thermal_units"] > 1e-12:
                raise ValueError("initial thermal samples differ from the independent replay")
        direction_data = None
        if direction_witness:
            lag_states = []
            for i, species, _ in begin:
                if species == ids["electron"]:
                    state = data["D"][n, i]
                    lag_states.append((state[:3], state[3:]))
            prior = [data["H"][g,] if n == 0 else data["F"][n-1, g][3:6] for g in range(nc)]
            direction_data = (prior, lag_states, [data["J"][n, g] for g in range(nc)], curl, c, n==0)
            if n == 0 and not wave:
                amplitude, background = 0.005*0.006, 0.006
                corner_y = [amplitude*math.sin(2*math.pi*grid.position(i)[0]/grid.size) for i in range(nc)]
                delta_z = [dt*(corner_y[grid.translate(i, (1, 0, 0))]-corner_y[i])/grid.h for i in range(nc)]
                error = max(norm(sub(data["F"][0, i], (0, corner_y[i], 0, background, 0, 0))) +
                            norm(sub(prior[i], (background, 0, delta_z[i]))) for i in range(nc))
                if error > 1e-16:
                    raise ValueError("initial magnetic history does not match the declared Faraday step")
        ledger, direction_errors, polarization_terms = close_step(grid, mu_conv, length, units, ids["electron"], pol, dt, theta,
            [data["F"][n, g] for g in range(nc)], [data["F"][n+1, g] for g in range(nc)],
            [data["K"][n, g] for g in range(nc)], [(s, a) for _, s, a in begin],
            [(s, a) for _, s, a in end],
            {(g, j): data["A"][n, g, j] for g in range(nc) for j in range(3)}, e_conv, b_conv, direction_data,
            polarization_defect, wave,
            [data["T"][n, i] for i, s, _ in end if s == ids["electron"]] if score_commit else None)
        a = defaultdict(float, ledger.totals())
        if n == 0:
            energy = a["Wf0"] + a["Wp0"]
            if energy <= 0 or not math.isfinite(energy):
                raise ValueError("invalid initial energy scale")
            result["initial_mu_energy_over_W0"] = a["Wmu0"]/energy
        r_db = a["MV_increment"] - a["C_db"]
        errors = {
            "F": a["dF"] + a["JW"] - a["W_r"],
            "I": a["dI"] - a["IW"],
            "G": a["GW"] - a["dG"] - a["Gmir"] - a["C_db"],
            "POL": a["POL_work"] - a["POL_frozen"],
            "BET": a["BET_work"] - a["BET_mu"],
            "closure": math.fsum(a[k] for k in ("dF", "dI", "dG", "dMu", "dPol")) -
                       (math.fsum(a[k] for k in ("W_r", "R_bet2", "R_disp", "R_polB")) + r_db),
            "deposit_work": a["JW"] - math.fsum(a[k] for k in ("IW", "GW", "POL_work", "BET_work", "MV_work")),
            "particle_energy": diag[n+1][32] - a["Wp1"],
            "field_energy": diag[n+1][33] - a["Wf1"],
        }
        if direction_witness:
            errors.update({"moving_moment_work": a["MV_work"]+a["MV_increment"],
                           "split_current_work": a["split_work_error"]})
        result["steps"].append({
            "n": n, "errors": {k: abs(v) / energy for k, v in errors.items()},
            "relative_arithmetic_bound": ledger.error_bound(energy),
            "betatron_work": a["BET_work"] / energy,
            # The sign diagnostic uses this step's perpendicular energy,
            # independently of the total initial energy used by closure.
            "s_bet": a["R_bet2"]/a["Wmu0"] if a["Wmu0"] > 0 else None,
            "work_remainders": {k: a[k] / energy for k in ("W_r", "R_bet2", "R_disp", "R_tr", "R_polmu", "R_polB")},
        })
        if direction_witness:
            result["steps"][-1]["direction_witness"] = direction_errors
            result["steps"][-1]["moving_work_magnitude"] = a["MV_work_magnitude"] / energy
            if wave:
                result["steps"][-1]["signed_moving_work"] = a["MV_work"] / energy
            result["steps"][-1]["work_remainders"]["R_db"] = r_db / energy
        if polarization_terms:
            result["steps"][-1]["polarization_defect"] = {
                k: int(v) if k == "CIC_cell_crossings" else v/energy
                for k,v in polarization_terms.items()}
    result["W0"] = energy
    result["max_errors"] = {key: max(row["errors"][key] for row in result["steps"]) for key in errors}
    result["max_arithmetic_bound"] = max(row["relative_arithmetic_bound"] for row in result["steps"])
    remainders = [row["work_remainders"] for row in result["steps"]]
    result["sums_of_remainders"] = {k: math.fsum(row[k] for row in remainders) for k in remainders[0]}
    result["max_partial_sum_R_tr"] = max(abs(math.fsum(row["R_tr"] for row in remainders[:n+1]))
                                          for n in range(count))
    result["max_betatron_work"] = max(abs(row["betatron_work"]) for row in result["steps"])
    result["s_bet"] = min((row["s_bet"] for row in result["steps"] if row["s_bet"] is not None),
                          default=None)
    if polarization_defect and pol:
        names = result["steps"][0]["polarization_defect"]
        result["polarization_defect"] = {
            k: math.fsum(row["polarization_defect"][k] for row in result["steps"]) for k in names}
        result["polarization_defect"]["S_pol"] = abs(result["polarization_defect"]["subtracted_remainder"])
    if direction_witness:
        witnesses = [row["direction_witness"] for row in result["steps"]]
        result["scope"] = "linked periodic GCV-10 direction witness with a declared Faraday start and no order gate"
        result["direction_witness"] = {k: max(record[k] for record in witnesses) for k in witnesses[0]}
        result["direction_witness"]["maximum_moving_work_magnitude"] = max(row["moving_work_magnitude"] for row in result["steps"])
        if wave:
            result["direction_witness"]["maximum_absolute_signed_work"] = max(
                abs(row["signed_moving_work"]) for row in result["steps"])
    if result["max_arithmetic_bound"] > SUPPORT_LIMIT:
        result["status"] = "ERROR"
        result["reason"] = "not decidable at the reconstruction round-off scale"
    else:
        result["status"] = "PASS" if max(matrix_error, *result["max_errors"].values()) <= CHANNEL_LIMIT else "FAIL"
        if direction_witness and not wave:
            witness = result["direction_witness"]
            if (witness["maximum_tangent_signal_times_dt"] <= 1e-6 or
                    witness["maximum_tangent_error_times_dt"] > 2e-13 or
                    witness["maximum_startup_velocity_error"] > 2e-13 or
                    witness["moving_current_relative_error"] > 5e-12):
                result["status"] = "FAIL"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--direction-witness", action="store_true",
                        help="require the coupled DBDT development records")
    parser.add_argument("--polarization-defect", action="store_true",
                        help="report the polarization remainder after subtracting its leading model terms")
    parser.add_argument("--require-committed-transport", action="store_true",
                        help="require the W-db D34 endpoint commit records")
    args = parser.parse_args()
    try:
        result = score(args.run, args.direction_witness, args.polarization_defect,
                       args.require_committed_transport)
    except (OSError, ValueError, KeyError, IndexError, ArithmeticError) as error:
        result = {"status": "ERROR", "reason": str(error)}
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "steps"}, indent=2))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
