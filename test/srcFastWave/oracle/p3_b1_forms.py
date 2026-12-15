"""Element forms for the local P3 B1 experiments, in Gaussian NORM (c=1).

Geometry comes from the C++ composite-nodal operator export. Analytic load
and element integration are independent of the production deposition code.
All sparse scalar indices denote master nodes. Vector indices are node-major
with three Cartesian components. Positive gradients are used as basis
functions. A physical electrostatic field is minus the gradient of potential.
"""
from itertools import product
from pathlib import Path

import numpy as np
from scipy import sparse

from p3_enriched_nodal import CORNERS, Mesh


HALF = 16.
TOL = 1e-11
GEOMETRIES = ("uniform", "central", "shifted", "wall")
PATCH = {
    "central": ([-8, -8, -8], [8, 8, 8]),
    "shifted": ([0, -8, -8], [8, 8, 8]),
    "wall": ([-16, -8, -8], [0, 8, 8]),
}


class ScalarChart:
    """Read the same trace as Mesh without allocating the dense curl."""

    def __init__(self, path: Path, count: int):
        nodes, leaves, trace = [], [], []
        with path.open() as source:
            for line in source:
                key, _, data = line.partition(" ")
                if key == "N":
                    nodes.append([float(v) for v in data.split()[:3]])
                elif key == "L":
                    leaves.append([int(v) for v in data.split()])
                elif key == "P":
                    i, j, value = data.split()
                    trace.append((int(i), int(j), float(value)))
        tick = HALF / count
        self.xyz = tick * np.array(nodes)
        self.lower = tick * np.array(leaves)[:, :3]
        self.h = tick * np.array(leaves)[:, 3]
        self.ns = len(self.xyz)
        self.nc = len(self.h)
        self.free_s = np.all(abs(self.xyz) < HALF, axis=1)
        self.trace = Mesh.mat(trace, (8*self.nc, self.ns))
        check_trace(self)


def check_trace(mesh):
    """Partition of unity and physical affine coordinates at every corner."""
    expected = mesh.lower[:, None, :] + mesh.h[:, None, None]*CORNERS
    if (np.max(abs(mesh.trace @ mesh.xyz - expected.reshape(-1, 3))) != 0 or
            np.max(abs(np.asarray(mesh.trace.sum(axis=1))-1)) != 0):
        raise ValueError("invalid AMPS hanging trace")
    if np.sum(mesh.h**3) != (2*HALF)**3:
        raise ValueError("invalid physical volume")


def rule(order):
    points, weights = np.polynomial.legendre.leggauss(order)
    return (np.array(list(product(*[(points+1)/2]*3))),
            np.prod(np.array(list(product(*[weights/2]*3))), axis=1))


def hats(t):
    """Local Q1 and derivative on [0,1]^3. Divide the gradient by h once."""
    f = np.where(CORNERS, t[..., None, :], 1-t[..., None, :])
    g = np.stack([(2*CORNERS[:, d]-1)*f[..., :, (d+1)%3]*f[..., :, (d+2)%3]
                  for d in range(3)], axis=-1)
    return f.prod(axis=-1), g


def tensor_blocks():
    """Exact mass, stiffness and mixed products on the unit cube.

    Integral of two line hats is 1/3 on the diagonal and 1/6 otherwise.
    Integral of a line hat times a slope is half the slope. The volume
    factor h^3 and 1/h for each derivative are applied during assembly.
    """
    i, j = CORNERS[:, None, :], CORNERS[None, :, :]
    m1 = (1. + (i == j))/6
    signs = 2*CORNERS-1
    mass = m1.prod(axis=2)
    stiffness = np.zeros_like(mass)
    mixed = []
    for d in range(3):
        t = m1[:, :, (d+1)%3]*m1[:, :, (d+2)%3]
        stiffness += signs[:, d, None]*signs[None, :, d]*t
        mixed.append(.5*t*signs[None, :, d])
    return mass, stiffness, np.array(mixed)


def fold(trace, element, scale, action=None):
    """Apply the same trace to trial and test. A bad transpose is injectable."""
    volume = sparse.kron(sparse.diags(scale), element, format="csr")
    return (trace.T @ volume @ (trace if action is None else action)).tocsr()


def partition(mesh, patches):
    """Split real leaves at fixed bands and wall planes before integration.

    Each internal face contributes a one-unit L-infinity tube, clipped
    to the box. This includes the edge and corner overlap, counted once.
    The midpoint mask is exact on the split boxes. It does not classify
    Gauss samples against a moving cell-width-dependent band.
    """
    planes = [{-HALF+1, 0., HALF-1, -1., 1.} for _ in range(3)]
    for kind in patches:
        for d, (a, b) in enumerate(zip(*PATCH[kind])):
            planes[d].update(x for k in (a, b) for x in (k-1, k, k+1)
                             if -HALF < x < HALF)
    lo, size, owner = mesh.lower.copy(), np.repeat(mesh.h[:, None], 3, axis=1), np.arange(len(mesh.h))
    for d in range(3):
        for plane in sorted(planes[d]):
            index = np.flatnonzero((lo[:, d] < plane) & (plane < lo[:, d]+size[:, d]))
            upper, upper_size = lo[index].copy(), size[index].copy()
            upper_size[:, d] -= plane-upper[:, d]
            upper[:, d] = plane
            size[index, d] = plane-lo[index, d]
            lo, size, owner = np.vstack((lo, upper)), np.vstack((size, upper_size)), np.r_[owner, owner[index]]
    centre = lo+size/2
    masks = {"box": np.ones(len(lo), bool),
             "wall": np.any(abs(centre)>HALF-1, axis=1),
             "plane": abs(centre[:, 0])<1}
    for kind in patches:
        left, right = map(np.array, PATCH[kind])
        inside = np.all((left < centre) & (centre < right), axis=1)
        band = np.zeros(len(lo), bool)
        for d in range(3):
            other = [i for i in range(3) if i != d]
            tangent = np.all((centre[:, other] > left[other]-1) &
                             (centre[:, other] < right[other]+1), axis=1)
            for face in (left[d], right[d]):
                if abs(face) < HALF:
                    band |= tangent & (abs(centre[:, d]-face)<1)
        masks[f"{kind}-band"] = band
        masks[f"{kind}-fine"] = inside
        masks[f"{kind}-exterior"] = ~inside
    if np.sum(size.prod(axis=1)) != (2*HALF)**3:
        raise ArithmeticError("split volume")
    return lo, size, owner, masks


def polynomial(parts):
    """Tensor coefficients in scaled x/16 coordinates."""
    return np.einsum("i,j,k->ijk", *(np.array(p, float) for p in parts))


def derivative(p, d):
    return np.polynomial.polynomial.polyder(p, axis=d)/HALF


def evaluate_poly(p, x):
    return np.polynomial.polynomial.polyval3d(*(x/HALF).transpose(
        (x.ndim-1,) + tuple(range(x.ndim-1))), p)


def leaf_moments(p, mesh, with_hats):
    """Exact polynomial integrals by converting to each leaf chart.

    In one coordinate z=(x_0+h*t)/16. Expand z^k, then integrate
    t^j against 1, 1-t or t using rational unit-interval moments.
    The returned integrals contain physical volume. No Gauss rule or
    discrete operator is used in the analytic load or target averages.
    """
    from math import comb
    per_axis = []
    for d, n in enumerate(p.shape):
        a, h = mesh.lower[:, d]/HALF, mesh.h/HALF
        m = np.zeros((len(h), 2 if with_hats else 1, n))
        for k in range(n):
            for j in range(k+1):
                scale = comb(k, j)*a**(k-j)*h**j
                if with_hats:
                    m[:, 0, k] += scale/((j+1)*(j+2))
                    m[:, 1, k] += scale/(j+2)
                else:
                    m[:, 0, k] += scale/(j+1)
        per_axis.append(m[:, CORNERS[:, d] if with_hats else [0], :])
    result = np.einsum("lci,lcj,lck,ijk->lc", *per_axis, p, optimize=True)
    return result * mesh.h[:, None]**3
