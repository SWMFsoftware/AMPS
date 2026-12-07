"""Fixed 2:1 AMPS geometry and a candidate composite Maxwell operator.

This is a particle-free, offline operator witness. It periodizes the leaf
geometry exported by the bounded AMPS mesh probe and uses a lumped electric
metric. It does not supply an AMR path to the production field solver.
"""

import argparse
import json
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy import sparse


CORNERS = tuple(product((0, 1), repeat=3))
FINE_WIDTH = 0.5
TILES = 16
ARITHMETIC_LIMIT = 2e-13


def leaves(levels):
    """Recover unique coarse and fine physical cells from finest-tile labels."""
    grid = levels.reshape((TILES,)*3)  # file order is z, y, x
    if not set(np.unique(grid)) <= {1, 2}:
        raise ValueError('expected level 1 or 2 in the fixed mesh receipt')
    cells = []
    for z, y, x in np.ndindex(grid.shape):
        step = 1 if grid[z, y, x] == 2 else 2
        if any(c % step for c in (x, y, z)):
            continue
        if np.any(grid[z:z+step, y:y+step, x:x+step] != grid[z, y, x]):
            raise ValueError('mixed levels inside a candidate coarse leaf cell')
        cells.append(((x, y, z), step))
    check_cover(cells)
    return cells


def check_cover(cells):
    # Volume alone cannot detect balanced duplicates and holes. Every finest
    # tile must have exactly one physical owner before any row is assembled.
    counts = np.zeros((TILES,)*3, dtype=int)
    for (x, y, z), width in cells:
        counts[x:x+width, y:y+width, z:z+width] += 1
    if np.any(counts != 1):
        raise ValueError('leaf coverage must be exactly one owner per finest tile')


def wrap(key):
    return tuple(v % TILES for v in key)


def corners(cell):
    origin, width = cell
    return [wrap(tuple(origin[d]+width*c[d] for d in range(3))) for c in CORNERS]


def prolongation(cells):
    # A coincident coarse vertex is an independent electric unknown. A fine
    # edge midpoint or face centre on a coarse cell obtains its value by
    # trilinear interpolation from that cell's bounding coarse vertices.
    # Integer finest-tile coordinates identify shared and periodic copies
    # independently of rank order or of how many leaves touch a corner.
    coarse = {origin for origin, width in cells if width == 2}
    vertices = sorted({key for cell in cells for key in corners(cell)})

    @lru_cache(maxsize=None)
    def owner_weights(node):
        if all(i % 2 == 0 for i in node):
            return {node: 1.}
        axes = [(i-1,) if i % 2 else (i-2, i) for i in node]
        candidates = []
        for base in product(*axes):
            if wrap(base) not in coarse:
                continue
            weights = {}
            for bits in CORNERS:
                weight = np.prod([(node[d]-base[d])/2 if bit else (base[d]+2-node[d])/2
                                  for d, bit in enumerate(bits)])
                if weight:
                    weights[wrap(tuple(base[d]+2*bit for d, bit in enumerate(bits)))] = weight
            candidates.append(weights)
        if not candidates:
            return {node: 1.}
        if any(item != candidates[0] for item in candidates[1:]):
            raise ValueError('inconsistent interpolation from adjacent coarse owners')
        return candidates[0]

    independent = sorted({key for v in vertices for key in owner_weights(v)})
    index = {key: i for i, key in enumerate(independent)}
    if any(owner_weights(v) != {v: 1.} for v in independent):
        raise ValueError('a hanging value cannot own another electric unknown')
    entries = [(i, index[key], value) for i, v in enumerate(vertices)
               for key, value in owner_weights(v).items()]
    row, col, value = map(np.array, zip(*entries))
    p = sparse.coo_matrix((value, (row, col)), shape=(len(vertices), len(independent))).tocsr()
    return p, np.asarray(vertices), np.asarray(independent)


def gradient_maps(cells, vertices):
    # This is the native staggered uniform formula on each leaf. At a cell
    # centre the derivative across the two corner planes is the difference
    # of their means divided by the physical width h. Compose this local
    # gradient with P to read the constrained electric values on a leaf.
    index = {tuple(v): i for i, v in enumerate(vertices)}
    keys = np.asarray([[index[v] for v in corners(cell)] for cell in cells])
    widths = FINE_WIDTH*np.asarray([width for _, width in cells])
    weights = (2*np.asarray(CORNERS)-1.)[None, :, :]/(4*widths[:, None, None])
    row = np.repeat(np.arange(len(cells)), 8)
    maps = [sparse.coo_matrix((weights[:, :, d].ravel(), (row, keys.ravel())),
                              shape=(len(cells), len(vertices))).tocsr() for d in range(3)]
    return maps, keys, widths


def curl(gradient):
    gx, gy, gz = gradient
    return sparse.bmat([[None, -gz, gy], [gz, None, -gx], [-gy, gx, None]], format='csr')


def maxabs(values):
    return float(np.max(np.abs(values), initial=0.))


def defect(matrix, locations):
    matrix.eliminate_zeros()
    # B-divergence rows live at independent corners, whereas E-divergence
    # rows live at leaf centres. Keep row indices and units distinct.
    entries = matrix.tocoo()
    row, col = entries.row, entries.col
    values = abs(entries.data)
    peak = int(np.argmax(values)) if values.size else None
    witness = {'max_entry': maxabs(values),
               'affected_rows': int(len(np.unique(row[values > ARITHMETIC_LIMIT])))}
    if peak is not None:
        witness.update(row=int(row[peak]), column=int(col[peak]),
                       row_location_tiles=[int(i) for i in locations[row[peak]]])
    return witness


@dataclass
class Operators:
    """Geometry and metrics of the existing offline composite stencil."""

    p: sparse.csr_matrix
    vertices: np.ndarray
    independent: np.ndarray
    keys: np.ndarray
    widths: np.ndarray
    faraday: sparse.csr_matrix
    ampere: sparse.csr_matrix
    db: sparse.csr_matrix
    de: sparse.csr_matrix
    ge: np.ndarray
    vb: np.ndarray


def assemble(cells):
    p, vertices, independent = prolongation(cells)
    d, keys, widths = gradient_maps(cells, vertices)
    grad = [g @ p for g in d]
    faraday = curl(grad)
    volume = widths**3

    # Electric energy uses a positive diagnostic lumped metric. A leaf's
    # trilinear corner weights integrate to V/8 each. Applying P^T hands
    # those volume shares to independent owners. The metric sums to the
    # physical volume and has units of length cubed. This is an explicit
    # choice for the offline model, pending a reviewed production metric.
    volume_corner = np.bincount(keys.ravel(), weights=np.repeat(volume/8, 8), minlength=len(vertices))
    electric_metric = np.asarray(p.T @ volume_corner)
    if np.any(electric_metric <= 0.) or abs(electric_metric.sum()-np.sum(volume)) > ARITHMETIC_LIMIT:
        raise ValueError('invalid electric energy metric')
    vb = np.tile(volume, 3)
    ge = np.tile(electric_metric, 3)
    ampere = (sparse.diags(1/ge) @ faraday.T @ sparse.diags(vb)).tocsr()

    # On the periodic domain the adjoint work identity cancels the fields'
    # curl work in the vacuum Maxwell energy ledger. It is independent of
    # the two divergence identities. D_B uses the weak negative adjoint of
    # the corner-to-centre scalar gradient. D_E differentiates each E
    # component on the leaf after P. This makes both tests reduce to the
    # native staggered divergence formulas on an unrefined periodic grid.
    db = -sparse.diags(1/electric_metric) @ sparse.hstack([g.T @ sparse.diags(volume) for g in grad])
    de = sparse.hstack(grad, format='csr')
    return Operators(p, vertices, independent, keys, widths, faraday, ampere, db.tocsr(), de, ge, vb)


def evaluate(cells, faults=False):
    model = assemble(cells)
    p, vertices, independent = model.p, model.vertices, model.independent
    keys, widths, faraday, ampere = model.keys, model.widths, model.faraday, model.ampere
    db, de, ge, vb = model.db, model.de, model.ge, model.vb
    volume, electric_metric = vb[:len(cells)], ge[:len(independent)]

    ones_error = maxabs(p @ np.ones(len(independent))-1.)
    pi, pj = p.nonzero()
    offset = (independent[pj]-vertices[pi]+TILES//2) % TILES-TILES//2
    # Measure affine reproduction in each local periodic chart. Using a
    # globally nonperiodic test ramp would inject an artificial seam jump.
    linear_error = max(maxabs(np.bincount(pi, weights=p.data*offset[:, k], minlength=len(vertices)))
                       for k in range(3))

    # Direct stencil action on a deterministic periodic vector field.
    # This oracle averages opposite corner planes with array differences.
    # It independently checks component/sign and leaf-width use in curl().
    rng = np.random.default_rng(2419)
    e = rng.uniform(-1, 1, (3, len(independent)))
    b = rng.uniform(-1, 1, (3, len(cells)))
    leaf_e = (p @ e.T)[keys].transpose(0, 2, 1).reshape(len(cells), 3, 2, 2, 2)
    differentiated = [np.diff(leaf_e, axis=2+d).mean(axis=(2, 3, 4))/widths[:, None] for d in range(3)]
    direct = np.array([differentiated[1][:, 2]-differentiated[2][:, 1],
                       differentiated[2][:, 0]-differentiated[0][:, 2],
                       differentiated[0][:, 1]-differentiated[1][:, 0]])
    forward = faraday @ e.ravel()
    backwards = ampere @ b.ravel()
    work_defect = abs(np.dot(forward*vb, b.ravel())-np.dot(e.ravel()*ge, backwards))

    # Independently scatter the six signed work channels through the leaf
    # corner planes, then through the scalar constraint interpolation.
    # This is the transpose of the direct difference, with leaf volumes
    # before the scatter and the nodal metric after it.
    leaf_weight = volume/(4*widths)
    cross = np.cross(b.T[:, None, :], np.asarray(CORNERS)[None, :, :]*2-1.)
    local = np.zeros((len(vertices), 3))
    np.add.at(local, keys, cross*leaf_weight[:, None, None])
    transpose_error = maxabs(((p.T@local)/electric_metric[:, None]).T.ravel()-backwards)

    result = dict(leaves=len(cells), coarse=sum(w == 2 for _, w in cells), fine=sum(w == 1 for _, w in cells),
                  volume=float(np.sum(volume)), corners=len(vertices), independent=len(independent),
                  hanging=len(vertices)-len(independent), constant_error=ones_error, affine_error=linear_error,
                  curl_error=maxabs(direct.ravel()-forward), transpose_error=transpose_error,
                  work_defect=float(work_defect), magnetic_divergence=defect((db @ faraday).tocsr(), independent),
                  electric_divergence=defect((de @ ampere).tocsr(), [origin for origin, _ in cells]))
    if faults:
        hanging = int(np.flatnonzero(np.diff(p.indptr) > 1)[0])
        bad_p = p.copy()
        bad_p.data[bad_p.indptr[hanging]] = 0.
        bad_constant = maxabs(bad_p @ np.ones(len(independent))-1.)
        # Drop hanging-node transpose contributions while leaving the
        # forward constraint intact. Interface work no longer cancels.
        coincident = np.diff(p.indptr) == 1
        omitted = ((p.T @ (coincident[:, None]*local))/electric_metric[:, None]).T.ravel()
        omitted_work = abs(np.dot(forward*vb, b.ravel())-np.dot(e.ravel()*ge, omitted))
        duplicate_refused = False
        try:
            check_cover(cells+[cells[0]])
        except ValueError:
            duplicate_refused = True
        result['faults'] = dict(missing_weight_error=bad_constant, omitted_transpose_work=float(omitted_work),
                                duplicate_refused=duplicate_refused)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('one_rank_map', type=Path)
    parser.add_argument('four_rank_map', type=Path)
    parser.add_argument('output', type=Path)
    options = parser.parse_args()
    maps = [np.loadtxt(file, dtype=int) for file in (options.one_rank_map, options.four_rank_map)]
    if not np.array_equal(*maps) or maps[0].size != TILES**3 or len(np.unique(maps[0])) != 2:
        raise ValueError('inconsistent one/four-rank 2:1 topology')
    uniform = evaluate(leaves(np.ones_like(maps[0])))
    refined = evaluate(leaves(maps[0]), faults=True)
    keys = ('constant_error', 'affine_error', 'curl_error', 'transpose_error', 'work_defect')
    faults = refined['faults']
    checked = all(res[k] <= ARITHMETIC_LIMIT for res in (uniform, refined) for k in keys)
    checked &= all(uniform[k]['max_entry'] <= ARITHMETIC_LIMIT for k in ('magnetic_divergence', 'electric_divergence'))
    checked &= faults['missing_weight_error'] > ARITHMETIC_LIMIT
    checked &= faults['omitted_transpose_work'] > ARITHMETIC_LIMIT and faults['duplicate_refused']
    compatible = all(refined[k]['max_entry'] <= ARITHMETIC_LIMIT for k in ('magnetic_divergence', 'electric_divergence'))
    result = dict(operator_checks='PASS' if checked else 'FAIL',
                  refined_divergence_identities='PASS' if compatible else 'FAIL',
                  production_amr='SKIPPED', uniform=uniform, refined=refined)
    with options.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    return int(not checked)


if __name__ == '__main__':
    raise SystemExit(main())
