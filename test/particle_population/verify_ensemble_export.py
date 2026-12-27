#!/usr/bin/env python3
"""Check that a response-only population export modifies just its declared scope."""
import argparse
import collections
import csv
import json
import math
from pathlib import Path
import struct

MARKER = struct.Struct("<7dQQII")
ID = struct.Struct("<Q")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def records(directory, rank, step):
    suffix = "-r%d-s%d.bin" % (rank, step)
    with (directory / ("population_particles_v1" + suffix)).open("rb") as marks, \
         (directory / ("population_ids_v1" + suffix)).open("rb") as keys:
        while True:
            data = marks.read(MARKER.size)
            key = keys.read(ID.size)
            if not data and not key:
                break
            require(len(data) == MARKER.size and len(key) == ID.size, "truncated response tuple")
            yield ID.unpack(key)[0], MARKER.unpack(data)


def terms(p):
    # Independent scalar check of all five conserved moments. Charge sign
    # and physical mass are fixed in this single species operation. Scale
    # the velocity rows by gross sums to retain a meaningful near-zero test.
    u, v, w, weight = p[3:7]
    return [weight*x for x in (1., u, v, w, (u*u+v*v+w*w)*.5)]


def corner_terms(p, geometry):
    # Independent trilinear deposits in the frozen owner cell, with x
    # the low bit, then y and z. The signed charge factor is shared by
    # these ions and cancels in the normalized residual.
    low, width = geometry
    xi = [(p[d] - low[d]) / width for d in range(3)]
    require(all(0 <= x <= 1 for x in xi), "out-of-cell export coordinate")
    return [p[6] * math.prod(xi[d] if c & (1 << d) else 1 - xi[d] for d in range(3))
            for c in range(8)]


def verify(source, post, step, require_charge=False, require_diagonal=False):
    with (source / "population_config_v1-r0.tsv").open() as cfg:
        config = next(csv.DictReader(cfg, delimiter="\t"))
    result = collections.Counter()
    require(config["body"] == "0", "body-free only")
    for rank in range(int(config["ranks"])):
        with (source / ("population_cells_v1-r%d-s%d.tsv" % (rank, step))).open() as cells:
            mask = {int(row["cell"]): (tuple(float(row[d + "0"]) for d in "xyz"), float(row["h"]))
                    for row in csv.DictReader(cells, delimiter="\t")
                    if row["downstream"] == "1" and row["protected"] == "0"}
        after = iter(records(post, rank, step))
        item = next(after, None)
        grouped = collections.defaultdict(list)
        for key, p in records(source, rank, step):
            result["before"] += 1
            local = p[8] in mask and p[9] == 1 and not p[10]
            if item is not None and key == item[0]:
                q = item[1]
                require(p[:6] == q[:6] and p[7:] == q[7:] and q[6] > 0, "non-weight mutation")
                require(local or p == q, "changed vetoed weight")
                result["reweighted"] += p[6] != q[6]
                result["after"] += 1
                item = next(after, None)
            else:
                require(local, "deleted protected or out-of-scope particle")
                result["removed"] += 1
                q = None
            if local:
                grouped[p[8]].append((p, q))
        require(item is None, "unexpected survivor or identity")
        for cell, pairs in grouped.items():
            old = list(zip(*(terms(p) for p, q in pairs)))
            new = list(zip(*(terms(q) for p, q in pairs if q is not None)))
            require(len(old) == len(new) == 5, "lost all moments")
            for x, y in zip(old, new):
                scale = math.fsum(map(abs, x)) + math.fsum(map(abs, y))
                error = abs(math.fsum(x) - math.fsum(y))
                require(error <= 2e-13*scale, "five-moment export mismatch")
                if scale:
                    result["max_error"] = max(result["max_error"], error / scale)
            if require_charge or require_diagonal:
                old = zip(*(corner_terms(p, mask[cell]) for p, q in pairs))
                new = zip(*(corner_terms(q, mask[cell]) for p, q in pairs if q is not None))
                for x, y in zip(old, new):
                    scale = math.fsum(x) + math.fsum(y)
                    error = abs(math.fsum(x) - math.fsum(y))
                    require(error <= 2e-13*scale, "trilinear charge export mismatch")
                    if scale:
                        result["max_charge_error"] = max(result["max_charge_error"], error / scale)
                    result["max_abs_corner_charge_error"] = max(result["max_abs_corner_charge_error"], error)
            if require_diagonal:
                for axis in range(3, 6):
                    old = math.fsum(p[6] * p[axis] ** 2 for p, q in pairs)
                    new = math.fsum(q[6] * q[axis] ** 2 for p, q in pairs if q is not None)
                    error = abs(old - new)
                    require(error <= 2e-13 * (old + new), "diagonal kinetic moment export mismatch")
                    if old + new:
                        result["max_diagonal_error"] = max(result["max_diagonal_error"], error / (old + new))
            result["cells"] += 1
    require(result["removed"] and result["reweighted"], "missing response disturbance")
    return dict(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("post", type=Path)
    parser.add_argument("step", type=int)
    parser.add_argument("--charge", action="store_true", help="also require all eight corner charges to agree")
    parser.add_argument("--diagonal", action="store_true",
                        help="also require all eight corner charges and three diagonal kinetic moments to agree")
    args = parser.parse_args()
    print(json.dumps(verify(args.source, args.post, args.step, args.charge, args.diagonal), indent=2, sort_keys=True))
