#!/usr/bin/env python3
"""Score read-only population response records against the actual owner snapshots.

Use the state at push k-1 and fields for the solve k. Positions, velocities,
dt, charge, mass and weights are in the explicit Gaussian NORM units of the
lunar driver. This script does not use observed data, distribute a new
current to AMPS, or treat saved output as a physical truth. A missing clock
record, owner, corner or species is a malformed input, including on empty
ranks. A numerical mismatch is a FAIL.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.e-11
MARKERS = np.dtype([("x", "<f8", (3,)), ("v", "<f8", (3,)), ("weight", "<f8"),
                    ("slot", "<u8"), ("cell", "<u8"), ("species", "<u4"), ("arrival", "<u4")])


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def records(path):
    with path.open() as stream:
        table = csv.DictReader(stream, delimiter="\t")
        require(table.fieldnames and len(set(table.fieldnames)) == len(table.fieldnames),
                f"invalid header: {path}")
        for row in table:
            require(None not in row and None not in row.values(), f"incomplete row: {path}")
            yield row


def numbers(path, n):
    """Consume exactly n consecutive finite rows of the same schema."""
    import itertools
    with path.open() as stream:
        names = stream.readline().split()
        require(names and len(set(names)) == len(names), f"header: {path}")
        if n:
            while True:
                first = stream.readline()
                if not first:
                    return
                rows = itertools.chain((first,), itertools.islice(stream, n-1))
                data = np.loadtxt(rows, dtype=np.float64, ndmin=2, delimiter="\t", comments=None)
                require(data.shape == (n, len(names)) and np.isfinite(data).all(), f"record: {path}")
                yield data
        else:
            require(not stream.read(), f"unexpected rows: {path}")


def compare(observed, expected, gross, label):
    """No absolute floor. Handle exactly quiet components before division."""
    diff = np.abs(observed-expected)
    require(np.isfinite(diff).all() and np.isfinite(gross).all(), label+" nonfinite")
    check(np.all(diff <= TOL*gross), label+" exceeds 2e-11 of gross contributions")
    return float(np.divide(diff, gross, out=np.zeros_like(diff), where=gross > 0).max(initial=0))


def score(path):
    def table(name, suffix=""):
        return path / f"population_{name}_v1-r{rank}{suffix}.tsv"

    rank = 0
    cfg, = list(records(table("config")))
    steps, ranks = int(cfg["steps"]), int(cfg["ranks"])
    solver = {"native-constrained-amr": "native", "composite-nodal": "nodal"}[cfg["method"]]
    require(ranks > 0 and steps > 0 and int(cfg["marker_bytes"]) == MARKERS.itemsize, "configuration")
    # Normalized ion mass is one. Compute the signed gyro coefficients
    # separately by species. There is no inference from particle speed.
    masses = np.array([float(cfg["mass_e_kg"])/float(cfg["mass_i_kg"]), 1.])
    signs = np.array([-1., 1.])
    # Owner snapshots standardize the two labels as electron then proton.
    # The field kernel serves many applications, so its raw species
    # order follows the compiled AMPS table. Never infer the order by
    # the magnitude or sign of a noisy or exactly zero aggregate.
    raw = [int(cfg["species_e"]), int(cfg["species_i"])]
    require(sorted(raw) == [0, 1], "invalid compiled species map")
    dt = float(cfg["dt"])
    tick = 4. / (int(cfg["base_cells"])*(2 if float(cfg["patch_half"]) else 1))
    worst = {}
    nmarkers, nvertices, overrides = 0, 0, 0
    all_leaves = set()
    all_masters = {}
    for rank in range(ranks):
        manifest, = list(records(table("config")))
        require(manifest == dict(cfg, rank=str(rank)), "inconsistent rank configuration")
        # The observer uses globally numbered field leaves, whereas
        # snapshot cell numbers are local to the owner. Join on bounds
        # so a changed owner decomposition cannot shift a source row.
        bounds = {}
        trace = {}
        for row in records(table("trace")):
            i = int(row["leaf"])
            box = tuple(int(row[d]) for d in ("i", "j", "k", "width"))
            require(bounds.setdefault(i, box) == box, "inconsistent leaf")
            contributions = trace.setdefault((i, int(row["corner"])), {})
            m = int(row["master"])
            require(m not in contributions and float(row["factor"]) > 0, "bad trace entry")
            contributions[m] = float(row["factor"])
        masters = {}
        for row in records(table("nodes")):
            m = int(row["master"])
            xyz = tuple(int(row[d]) for d in ("i", "j", "k"))
            require(m not in masters and all_masters.setdefault(m, xyz) == xyz, "master identity")
            masters[m] = xyz
        leaves = list(bounds)
        size = len(leaves)
        require(len(trace) == size*8 and all_leaves.isdisjoint(bounds), "duplicate or missing leaf")
        all_leaves.update(bounds)
        for i in leaves:
            for c in range(8):
                shares = trace[i, c]
                check(sum(shares.values()) == 1., "partition of unity")
                for d in range(3):
                    target = bounds[i][d]+((c >> d) & 1)*bounds[i][3]
                    check(sum(masters[m][d]*w for m, w in shares.items()) == target, "affine trace")
        order = {bounds[i]: l for l, i in enumerate(leaves)}
        receipt = list(records(table("response")))
        require(len(receipt) == steps, "incomplete response window")
        jrows, vrows = numbers(table("current"), size*16), numbers(table("vertices"), size*8)
        for k, row in enumerate(receipt, 1):
            require(int(row["step"]) == k and int(row["state"]) == k-1 and int(row["rank"]) == rank
                    and int(row["leaves"]) == size and row["solver"] == solver and float(row["dt"]) == dt,
                    "inconsistent response clock or solver")
            bounds_by_metric = dict(gather=TOL, source=TOL, constant=TOL, affine=TOL,
                                    alternating=TOL, residual=1e-10, field_work=2e-11, source_work=2e-11)
            for key in ("csr_constant", "csr_affine", "csr_alternating"):
                if solver == "native":
                    bounds_by_metric[key] = TOL
                else:
                    require(row[key] == "NA", "unexpected sparse probe")
            for key, limit in bounds_by_metric.items():
                value = abs(float(row[key]))
                check(math.isfinite(value) and value <= limit, key + " failed")
                worst[key] = max(worst.get(key, 0.), value)
            cells = list(records(table("cells", f"-s{k-1}")))
            require(len(cells) == size, "cell count")
            mapping = []
            for j, cell in enumerate(cells):
                box = tuple(float(cell[d])/tick for d in ("x0","y0","z0","h"))
                require(int(cell["cell"]) == j and all(x.is_integer() for x in box), "snapshot key")
                mapping.append(order[box])
            require(len(set(mapping)) == size, "repeated snapshot cell")
            particles = path / f"population_particles_v1-r{rank}-s{k-1}.bin"
            require(particles.stat().st_size == int(row["markers"])*MARKERS.itemsize, "stale census")
            marker = np.fromfile(particles, dtype=MARKERS)
            nmarkers += marker.size
            if not size:
                continue
            current = next(jrows).reshape(size, 2, 8, 10)
            vertex = next(vrows).reshape(size, 8, 16)
            require(np.all(current[..., 0] == k) and np.all(vertex[..., 0] == k) and
                    np.all(current[..., 1] == np.array(leaves)[:, None, None]) and
                    np.all(vertex[..., 1] == np.array(leaves)[:, None]) and
                    np.all(current[..., 2] == np.arange(2)[None, :, None]) and
                    np.all(current[..., 3] == np.arange(8)) and np.all(vertex[..., 2] == np.arange(8)),
                    "current or vertex order")
            require(np.isin(vertex[..., 3], (0,1)).all() and
                    vertex[..., 3].sum() == int(row["overrides"]), "interface count")
            nvertices += size*8
            overrides += int(row["overrides"])
            s = marker["species"]
            require(np.all(s < 2) and np.all(marker["weight"] > 0), "species or weight")
            index = np.array(mapping)[marker["cell"]]
            shape = np.array([bounds[i] for i in leaves])[index]
            x = (marker["x"]/tick-shape[:, :3])/shape[:, 3, None]
            require(np.all((x >= -1e-12) & (x <= 1.+1e-12)), "outside cell")
            h = np.stack([np.where((c >> np.arange(3)) & 1, x, 1-x).prod(axis=1) for c in range(8)], axis=1)
            # Rebuild old total B, drift and E_m at each marker, and add
            # the prescribed electric lift to the midpoint perturbation.
            b, u, em, de = np.split(np.einsum("ij,ijk->ik", h, vertex[index, :, 4:]), 4, axis=1)
            e = de+np.array([float(row[d+"_lift"]) for d in ("Ex", "Ey", "Ez")])
            a = (signs[s]*.5*dt/masses[s])[:, None]
            t = a*b
            qw = signs[s]*marker["weight"]
            recorded = np.array([float(q) for q in row["q_by_species"].split(",")])[raw]
            q = np.bincount(s, weights=qw, minlength=2)
            compare(recorded, q, np.abs(q), "signed species charge")
            # This replay uses the closed-form inverse instead of the
            # observer's elimination. The arithmetic scale counts terms
            # before projection and subtraction. Empty rows must be zero.
            channel = 2*index+s.astype(np.int64)
            for key, shift, vector in (("lab", 4, marker["v"] + a*e), ("gap", 7, u + a*em)):
                vel = (vector+np.cross(vector, t)+(t*vector).sum(axis=1)[:, None]*t)
                vel /= (1+(t*t).sum(axis=1))[:, None]
                weighted = vel*qw[:, None]
                basis = abs(qw)*(np.abs(vector).sum(axis=1))
                for c in range(8):
                    expected = np.stack([np.bincount(channel, weights=h[:, c]*w, minlength=2*size)
                                         for w in weighted.T], axis=1)
                    gross = np.bincount(channel, weights=abs(h[:, c])*basis, minlength=2*size)[:, None]
                    actual = current[:, raw, c, shift:shift+3].reshape(2*size, 3)
                    err = compare(actual, expected, gross, key)
                    worst[key] = max(worst.get(key, 0.), err)
        require(next(jrows, None) is None and next(vrows, None) is None, "trailing records")
    require(all_leaves == set(range(len(all_leaves))) and all_masters and
            set(all_masters) == set(range(len(all_masters))), "missing global geometry")
    return dict(status="PASS", path=str(path), solver=solver, ranks=ranks, steps=steps, body=int(cfg["body"]),
                seed=int(cfg["seed"]), leaves=len(all_leaves), masters=len(all_masters), vertices=nvertices,
                markers=nmarkers, level_local_overrides=overrides, maxima=worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="+")
    results = []
    for directory in parser.parse_args().directory:
        try:
            results.append(score(directory))
        except ArithmeticError as exc:
            results.append(dict(path=str(directory), status="FAIL", reason=str(exc)))
        except (ValueError, KeyError, OSError, IndexError, StopIteration) as exc:
            results.append(dict(path=str(directory), status="ERROR", reason=repr(exc)))
    print(json.dumps(results, indent=2, sort_keys=True))
    raise SystemExit(int(any(x["status"] != "PASS" for x in results)))
