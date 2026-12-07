"""Fixed planar 2:1 vacuum scattering with the standalone edge/face operator.

All coordinates and time are normalized with c=1. A complex field carries
both temporal quadratures. Transverse Bloch symmetry is exact for this
infinitely tiled planar slab. No AMPS field or particle advance is called.
"""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

import fo_amr_cochain_transfer as cochain

LENGTH = 20
FINE_BEGIN, FINE_END = 10, 18
CENTER = 4
UPSTREAM, DOWNSTREAM = 7 + 1 / 32, 12 + 1 / 32
END_TIME = 15
ANGLES = {"normal": (1.0, 0.0), "oblique": (0.8, 0.6)}
STEPS_PER_TIME = (40, 80)
ARMS = (("uniform", 4), ("uniform", 8), ("uniform", 16),
        ("mixed", 4), ("mixed", 8))
ALGEBRA_LIMIT = 2e-13
HISTORY_LIMIT = 2e-11


class Packet:
    def __init__(self, angle, length=LENGTH, sigma=.75):
        self.vx, sy = ANGLES[angle]
        self.ky = 2 * np.pi * sy
        self.k = 2 * np.pi * np.arange(1, 64 * length // LENGTH + 1) / length
        self.w = np.hypot(self.k, self.ky)
        amplitude = np.exp(-0.5 * (sigma * (self.k - 2 * np.pi * self.vx))**2)
        self.amplitude = amplitude / amplitude.sum()

    def analytic(self, x, times):
        spatial = self.amplitude * np.exp(1j * self.k * (x - CENTER))
        return np.exp(-1j * np.outer(times, self.w)) @ spatial

    def coefficients(self, keys, tick, degree, potential=False):
        """Exact oriented integrals of z-directed vector data at t=0."""
        values = np.zeros(len(keys), dtype=complex)
        axes_wanted = (2,) if degree == 1 else (0, 1)
        amplitude = self.amplitude / (1j * self.w) if potential else self.amplitude
        for j, (axes, lower, width) in enumerate(keys):
            if axes != axes_wanted:
                continue
            x, y = np.array(lower[:2]) * tick
            h = width * tick
            weights = amplitude
            if degree == 2:
                # z-normal rectangular flux, averaged exactly per Fourier mode.
                x += h / 2
                y += h / 2
                weights = weights * np.sinc(self.k * h / (2 * np.pi)) * np.sinc(self.ky * h / (2 * np.pi))
            values[j] = h**degree * (weights @ np.exp(1j * (self.k * (x - CENTER) + self.ky * y)))
        return values

    def windows(self, t, upstream=UPSTREAM, downstream=DOWNSTREAM, interface=FINE_BEGIN):
        travel = (upstream - CENTER, 2 * interface - upstream - CENTER,
                  downstream - CENTER)
        return tuple(np.abs(self.vx * t - distance) <= half_width
                     for distance, half_width in zip(travel, (1.8, 2., 2.)))


def slab(arm, cells_per_length, length=LENGTH, fine_begin=FINE_BEGIN, fine_end=FINE_END):
    width = 2 * cochain.ORDER
    for cell in range(length * cells_per_length):
        x = cell * width
        if arm == "mixed" and fine_begin * cells_per_length <= cell < fine_end * cells_per_length:
            for dx, dy, dz in product((0, width // 2), repeat=3):
                yield cochain.Leaf((x + dx, dy, dz), width // 2, "fine")
        else:
            yield cochain.Leaf((x, 0, 0), width, "coarse")


def bloch_trace(trace, extent, ky, tick):
    """Identify translated oriented master entities with their Bloch phase.

    Reference rows are actual untranslated master copies. Derivatives formed
    from these rows are independently checked on every leaf, including seam
    copies and hanging traces, before stepping.
    """
    transfer, keys, representatives = trace
    wrapped = [(axes, tuple(x % size for x, size in zip(low, extent)), width)
               for axes, low, width in keys]
    canonical = [i for i, (key, wrap) in enumerate(zip(keys, wrapped)) if key == wrap]
    masters = [keys[i] for i in canonical]
    indices = {key: i for i, key in enumerate(masters)}
    phase = np.array([np.exp(1j * ky * tick * (key[1][1] - wrap[1][1]))
                      for key, wrap in zip(keys, wrapped)])
    quotient = sparse.csr_matrix((phase, (np.arange(len(keys)), [indices[key] for key in wrapped])),
                                 shape=(len(keys), len(masters)))
    return (transfer @ quotient, masters, [representatives[i] for i in canonical]), quotient


def probe(geometry, trace, degree, x, ky):
    """Section-average of the physical z component times exp(-i ky y)."""
    yz, weights = cochain.quadrature(6, 2)
    local_rows = np.zeros((len(geometry.leaves), len(cochain.reference_entities(degree))), dtype=complex)
    for i, leaf in enumerate(geometry.leaves):
        h = geometry.tick * leaf.size
        low = geometry.tick * np.array(leaf.lower)
        if not low[0] <= x < low[0] + h:
            continue
        xyz = np.column_stack((np.full(len(yz), (x - low[0]) / h), yz))
        demodulated = np.exp(-1j * ky * (low[1] + h * yz[:, 0])) * weights
        basis = cochain.reference_basis(degree, xyz)[:, :, 2]
        local_rows[i] = basis @ demodulated * h**(2 - degree) / geometry.area
    return trace[degree][0].T @ local_rows.ravel()


def physical_energy(geometry, trace, e, b):
    """Independent physical integration on broken leaves, including hanging DOFs."""
    points, weights = cochain.quadrature(3, 3)
    widths = np.array([leaf.size * geometry.tick for leaf in geometry.leaves])
    total = 0.
    for degree, state in ((1, e), (2, b)):
        local = (trace[degree][0] @ state).reshape(len(widths), -1)
        basis = cochain.reference_basis(degree, points)
        field = (local @ basis.reshape(len(basis), -1)).reshape(len(widths), len(weights), 3)
        density = np.sum(np.abs(field)**2, axis=2)
        total += np.dot(widths**(3 - 2 * degree), density @ weights)
    return float(total / (2 * geometry.area))


class Geometry:
    def __init__(self, arm, n, length=LENGTH, fine_begin=FINE_BEGIN, fine_end=FINE_END):
        self.tick = 1 / (2 * cochain.ORDER * n)
        self.area = 1 / n**2
        self.leaves = tuple(slab(arm, n, length, fine_begin, fine_end))
        self.extent = (length * n * 2 * cochain.ORDER, 2 * cochain.ORDER, 2 * cochain.ORDER)
        self.trace = [cochain.transfers(self.leaves, degree) for degree in range(4)]
        self.metric = {d: cochain.metric(self.leaves, self.trace[d][0], d, self.tick).astype(float)
                       for d in (1, 2)}


class Maxwell:
    def __init__(self, geometry, packet, planes=(UPSTREAM, DOWNSTREAM)):
        self.geometry = geometry
        traces = [bloch_trace(t, geometry.extent, packet.ky, geometry.tick) for t in geometry.trace]
        self.trace = [t for t, _ in traces]
        maps, _, commute = cochain.differentials(geometry.leaves, self.trace)
        self.g, self.c, self.d = maps
        self.topology = {"transfer_commutators": commute,
                         "curl_grad": cochain.matrix_max(self.c @ self.g),
                         "div_curl": cochain.matrix_max(self.d @ self.c)}
        if max(*commute, self.topology["curl_grad"], self.topology["div_curl"]) > ALGEBRA_LIMIT:
            raise ValueError(f"Incompatible periodic quotient: {self.topology}")
        self.m1, self.m2 = [(q.getH() @ geometry.metric[d] @ q).tocsc()
                             for d in (1, 2) for q in (traces[d][1],)]
        self.adjoint = (self.c.getH() @ self.m2).tocsr()
        self.weak = (self.g.getH() @ self.m1).tocsr()
        self.curl_curl = (self.adjoint @ self.c).tocsc()
        self.probes = [(probe(geometry, self.trace, 1, x, packet.ky),
                        -probe(geometry, self.trace, 2, x, packet.ky)) for x in planes]

        # The two independent polarizations excite both physical constraints.
        # B_TE is a primal curl; E_TM is a consistent-metric dual curl.
        def coeff(d, potential=False):
            return packet.coefficients(self.trace[d][1], geometry.tick, d, potential)
        self.e0 = coeff(1) + splu(self.m1).solve(self.adjoint @ coeff(2, True))
        self.b0 = self.c @ coeff(1, True) - coeff(2)
        self.eb_scale = (max(abs(self.m1 @ self.e0)), max(abs(self.b0)))
        self.initial_energy = self.energy(self.e0, self.b0)
        self.initial_quadrature = physical_energy(geometry, self.trace, self.e0, self.b0)

    def energy(self, e, b):
        return float((np.vdot(e, self.m1 @ e) + np.vdot(b, self.m2 @ b)).real / (2 * self.geometry.area))

    def divergences(self, e, b):
        return (float(np.max(np.abs(self.weak @ e)) / self.eb_scale[0]),
                float(np.max(np.abs(self.d @ b)) / self.eb_scale[1]))

    def diagnostic_faults(self):
        # A genuine gradient and one face flux produce independent faults.
        j = int(np.argmax(abs(self.e0)))
        node = self.g.getrow(j).indices[0]
        gradient = self.g.getcol(node).toarray().ravel()
        face = int(np.argmax(abs(self.b0)))
        b = self.b0.copy()
        b[face] += self.eb_scale[1]
        return {"gradient_electric_div": self.divergences(self.e0 + gradient, self.b0)[0],
                "flux_magnetic_div": self.divergences(self.e0, b)[1],
                "scaled_field_energy_ratio": self.energy(.99 * self.e0, .99 * self.b0) / self.initial_energy}

    def advance(self, steps_per_time, path, end_time=END_TIME):
        dt = 1 / steps_per_time
        solve = splu(self.m1 + (dt**2 / 4) * self.curl_curl)
        e, b = self.e0.copy(), self.b0.copy()
        count = end_time * steps_per_time + 1
        fields = np.zeros((count, 2, 2), dtype=complex)
        records = np.zeros((count, 5))
        for i in range(count):
            for p, (electric, magnetic) in enumerate(self.probes):
                fields[i, p] = (electric @ e, magnetic @ b)
            records[i, :3] = self.energy(e, b), *self.divergences(e, b)
            if i + 1 == count:
                break
            # Solve for the time-centered electric field, then recover both
            # endpoint fields. The physical block equations are rescored
            # from the actual endpoints and independently applied mass matrices.
            midpoint = solve.solve(self.m1 @ e + (dt / 2) * (self.adjoint @ b))
            next_e = 2 * midpoint - e
            next_b = b - dt * (self.c @ midpoint)
            ampere = self.m1 @ (next_e - e) - dt / 2 * (self.c.getH() @ (self.m2 @ (b + next_b)))
            faraday = next_b - b + dt / 2 * (self.c @ (e + next_e))
            records[i + 1, 3:] = (np.max(np.abs(ampere)) / self.eb_scale[0],
                                  np.max(np.abs(faraday)) / self.eb_scale[1])
            e, b = next_e, next_b
        times = np.arange(count) * dt
        # Trace shape is [time, upstream/downstream, Ez/-Bz]. Each entry
        # carries both quadratures. History columns are documented in README.
        final_quadrature = physical_energy(self.geometry, self.trace, e, b)
        np.savez_compressed(path, time=times, fields=fields, history=records,
                            quadrature_energy=[self.initial_quadrature, final_quadrature])


def fresh(path):
    if path.exists():
        raise FileExistsError(path)
    return path


def write_json(path, values):
    fresh(path).write_text(json.dumps(values, indent=2, allow_nan=False) + "\n")


def run_arm(directory, arm, n):
    geometry = Geometry(arm, n)
    for angle in ANGLES:
        prefix = f"{arm}-{n}-{angle}"
        model = Maxwell(geometry, Packet(angle))
        write_json(directory / f"{prefix}.json",
                   {"topology": model.topology, "diagnostic_faults": model.diagnostic_faults(),
                    "degrees": [len(t[1]) for t in model.trace], "leaves": len(geometry.leaves)})
        for steps in STEPS_PER_TIME:
            path = fresh(directory / f"{prefix}-{steps}.npz")
            print(f"Writing {path}", flush=True)
            model.advance(steps, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing output directory")
    parser.add_argument("arm", choices=("uniform", "mixed"))
    parser.add_argument("cells_per_length", type=int)
    args = parser.parse_args()
    if (args.arm, args.cells_per_length) not in ARMS:
        parser.error("geometry outside the frozen campaign")
    run_arm(args.directory, args.arm, args.cells_per_length)
