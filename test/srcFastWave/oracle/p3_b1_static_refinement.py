#!/usr/bin/env python3
"""Static B1 resolution comparison at fixed paths, in Gaussian NORM.

The sparse scalar solve uses actual AMPS corner constraints at each mesh
spacing. It reports electric force on prescribed witnesses and the strong
wall flux, separately from the weak finite-element reaction. The reference
has spacing one. No plasma loading or particle repositioning enters.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from p3_b1_wind_boundary import (
    AXES, CORNERS, HALF_BOX, NORM_CHARGE, PATCH_FACE_X, PROBE_FRACTIONS,
    maxabs, require_small, shape_at, source_paths, unit_stiffness,
)
from p3_enriched_nodal import Mesh, shape


# The on-path probes include points within the occupied CIC hats. An
# additional fixed physical offset moves the witnesses away from that
# core. Report the two sets separately because sharpening the same
# marker deposit with h can change near and remote forces differently.
OFF_PATH_OFFSET = np.array([0., 2.375, -3.5])


class ScalarMesh:
    """Read only the scalar trace and leaf metadata from the Maxwell export."""

    leaf = Mesh.leaf

    def __init__(self, path, coarse_count):
        nodes, leaves, trace = [], [], []
        for line in path.read_text().splitlines():
            key, _, val = line.partition(" ")
            if key == "P":
                i, j, w = val.split()
                trace.append((int(i), int(j), float(w)))
            if key in ("N", "L"):
                table = nodes if key == "N" else leaves
                table.append([float(s) for s in val.split()])
        tick = HALF_BOX/coarse_count
        self.lower = tick*np.array(leaves)[:, :3]
        self.h = tick*np.array(leaves)[:, 3]
        xyz = tick*np.array(nodes)[:, :3]
        self.ns = len(nodes)
        self.free = np.all(abs(xyz)<HALF_BOX, axis=1)
        self.trace = Mesh.mat(trace, (8*len(self.h), self.ns))
        require_small(maxabs(self.trace @ xyz -
                             (self.lower[:, None]+self.h[:, None, None]*CORNERS).reshape(-1, 3)),
                      "refined geometry trace")
        # Each physical element contributes h times its unit-cube
        # stiffness. Apply the same hanging constraint on trial and test.
        leaf_stiffness = sparse.kron(sparse.diags(self.h), unit_stiffness(), format="csr")
        self.stiffness = (self.trace.T @ leaf_stiffness @ self.trace).tocsr()
        self.factor = splu(self.stiffness[self.free][:, self.free].tocsc())

    def evaluate(self, leaf, x):
        val, grad = shape((x-self.lower[leaf])/self.h[leaf], self.h[leaf])
        support = self.trace[8*leaf:8*(leaf+1)]
        return support.T @ val, (support.T @ grad.T).T

    def raw_wall_flux(self, phi):
        # Outward E = -signed normal derivative of phi. The normal
        # derivative of a leaf hat is constant normally and bilinear
        # along the face. Its integral is signed h/4 on a cube face.
        corner_phi = (self.trace @ phi).reshape(-1, 8)
        total = 0.
        for d in AXES:
            normal_derivative = corner_phi @ (2*CORNERS[:, d]-1)
            for side in (0, 1):
                face = self.lower[:, d] + side*self.h
                mask = face == (2*side-1)*HALF_BOX
                total -= (2*side-1)*float(self.h[mask] @ normal_derivative[mask])/4
        return total/NORM_CHARGE

    def solve_path(self, start, stop, points, inlet):
        finish = shape_at(self, stop)
        q = finish if inlet else finish - shape_at(self, start)
        phi = np.zeros(self.ns)
        phi[self.free] = self.factor.solve(NORM_CHARGE*q[self.free])
        reaction = self.stiffness @ phi/NORM_CHARGE-q
        source_error = float(np.linalg.norm(reaction[self.free])/np.linalg.norm(q[self.free]))
        wall_error = abs(float(reaction[~self.free].sum()+q.sum()))
        require_small(max(source_error, wall_error), "refined weak charge and reaction")
        fields = np.array([-self.evaluate(self.leaf(x), x)[1] @ phi for x in points])
        return fields, dict(weak_source_relative_error=source_error,
                            weak_integrated_reaction_error=wall_error,
                            transport_charge=float(q.sum()),
                            strong_flux_charge=self.raw_wall_flux(phi),
                            force_samples=fields.tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exports", type=Path)
    args = parser.parse_args()
    ref = ScalarMesh(args.exports/"fine-16.tsv", 16)
    reports = {}
    for geometry in PATCH_FACE_X:
        experiments = {}
        for name, (start, stop) in source_paths(geometry).items():
            probes = np.array([start+t*(stop-start) for t in PROBE_FRACTIONS])
            probes = np.vstack((probes, probes+OFF_PATH_OFFSET))
            experiments[name] = (start, stop, probes,
                                 ref.solve_path(start, stop, probes, name=="wall-entry"))
        rows = []
        for n in (4, 8, 16):
            mesh = ScalarMesh(args.exports/f"{geometry}-{n}.tsv", n)
            for name, (start, stop, probes, (expected, ref_data)) in experiments.items():
                forces, fields = mesh.solve_path(start, stop, probes, name=="wall-entry")
                near = slice(0, len(PROBE_FRACTIONS))
                remote = slice(len(PROBE_FRACTIONS), None)
                ratios = [float(np.linalg.norm(forces[part]-expected[part])/
                                np.linalg.norm(expected[part])) for part in (near, remote)]
                rows.append(dict(path=name, coarse_width=32/n, **fields,
                                 strong_flux_abs_error=abs(fields["transport_charge"]-fields["strong_flux_charge"]),
                                 spacing_1_strong_flux_charge=ref_data["strong_flux_charge"],
                                 on_path_relative_force_difference=ratios[0],
                                 offset_relative_force_difference=ratios[1]))
        reports[geometry] = rows
    print(json.dumps(reports, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

