#!/usr/bin/env python3
"""Q3 sampled static-field hold on a centred or shifted patch and uniform fine.

The sparse vacuum replay consumes the C++ composite-nodal geometry export.
Field vectors use Gaussian NORM units with c=1 in [-16,16]^3. All electric
components are free. The separate linked cavity exercises PEC restrictions.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import cg, lsqr

from nodal_preconditioners import BITS, free_indices, independent_geometry, read_rows

RADIUS = 4.
SOFTENING = 2.


def sample_field(x, kind):
    """Evaluate -grad(phi) for the softened unit monopole or unit z dipole."""
    r2 = np.sum(x*x, axis=1) + SOFTENING**2
    if kind == "monopole":
        return x / r2[:, None]**1.5, RADIUS**-2
    axis = np.array([0., 0., 1.])
    return (3*x[:, 2:3]*x / r2[:, None]**2.5 -
            axis / r2[:, None]**1.5), RADIUS**-3


def score(mixed_error, uniform_error):
    # Match signed components first. Subtracting maxima or comparing RMSs
    # alone could hide errors in different directions or at different sites.
    delta = mixed_error - uniform_error
    return delta, np.sqrt(np.mean(delta*delta)), np.max(np.linalg.norm(delta, axis=1))


def scorer_controls():
    background = np.full((8, 3), 2.)
    zero, rms, peak = score(background, background)
    if np.any(zero) or rms or peak:
        raise ValueError("identical histories did not cancel")
    planted = background.copy()
    planted[3] += [0., -.25, .5]
    delta, rms, peak = score(planted, background)
    expected = np.zeros_like(delta)
    expected[3] = [0., -.25, .5]
    if not np.array_equal(delta, expected) or not np.isclose(rms*np.sqrt(24), peak):
        raise ValueError("paired scorer lost the planted sign, location or norm")


class Vacuum:
    def __init__(self, path, n, dt, kind, projection_iterations):
        self.points, volumes, cells, trace, self.curl, _ = read_rows(path, geometry_only=True)
        tick = 16/n
        h = independent_geometry(self.points, cells, trace, self.curl, volumes, tick)
        self.target, self.eref = sample_field(tick*self.points, kind)
        self.e = self.target.ravel().copy()
        self.b = np.zeros(self.curl.shape[0])
        self.d = np.repeat(volumes, 3)
        self.vb = np.repeat(h**3, 3)
        self.curl_t = self.curl.T.tocsr()
        self.sqrt_d = np.sqrt(self.d)
        self.inverse_root = 1/self.sqrt_d
        self.dt = dt
        self.norm = np.linalg.norm(self.sqrt_d*self.e)
        self.mid = self.sqrt_d*self.e
        self.mean_error_sum = np.zeros_like(self.target)
        self.previous_error = np.zeros_like(self.target)
        self.residual_work = 0.
        self.residual_bound = 0.
        self.distance = None
        if projection_iterations:
            # T^T y lies in the D-scaled orthogonal complement of ker L.
            # Its inner product with D^(1/2)g gives a global lower-bound
            # witness even if LSQR stops early. The regional values of y
            # have no such bound. The free-wall zero field gives upper=1.
            t = sp.diags(np.sqrt(self.vb)) @ self.curl @ sp.diags(self.inverse_root)
            y = lsqr(t.T, self.mid, atol=1e-13, btol=1e-13,
                     iter_lim=projection_iterations)[0]
            z = t.T @ y
            lower = 0. if not np.linalg.norm(z) else abs(z @ self.mid)/(np.linalg.norm(z)*self.norm)
            self.distance = dict(witness_binary64=float(lower), feasible_zero_upper=1.)

        # Q0b mirrors the full-face integral independently of CurlRows.
        # H acts on Cartesian master E and L^T V_B is integrated Ampère.
        # The scaled composition reveals geometry-induced charge terms,
        # irrespective of a particular initial field or time integrator.
        hlocal = (2*BITS-1).reshape(1, 24)/4
        divergence = sp.diags(1/h) @ sp.kron(sp.eye(len(h)), hlocal) @ sp.kron(trace, sp.eye(3))
        magnetic_probe = np.cos(np.arange(self.curl.shape[0])*.73)
        self.gauss_probe = float(np.max(abs(divergence @
                             ((self.curl_t @ (self.vb*magnetic_probe))/self.d))))
        # A constant x field has zero curl with its prescribed tangential
        # boundary lift included. Clamping only the prescribed tangential
        # rows to zero leaves a boundary curl detectable on this same mesh.
        constant_x = np.tile([1.,0.,0.],len(self.points))
        free = free_indices(self.points,n)
        dropped_wall = np.zeros_like(constant_x)
        dropped_wall[free] = constant_x[free]
        self.wall_fault = float(np.max(abs(self.curl @ dropped_wall)))
        if np.max(abs(self.curl @ constant_x))>1e-13 or self.wall_fault==0.:
            raise ValueError("the prescribed wall lift control is not discriminating")
        # The transpose is tested independently with a deliberately omitted
        # hanging-corner contribution, using a unit corner load.
        hanging = np.flatnonzero(np.diff(trace.indptr)>1)
        self.hanging_fault = float(np.max(abs(trace[hanging[0]].data))) if len(hanging) else 0.
        self.stiffness_curl = sp.diags(np.sqrt(self.vb)) @ self.curl @ sp.diags(self.inverse_root)
        # In mass coordinates the original midpoint system is
        # K = I + (dt/2)^2 T^T T, T = V_B^(1/2)L D^(-1/2).
        # K >= I gives a direct bound on the field error due to a solve
        # residual. Midpoint propagation preserves the combined field norm.
        scaled = self.stiffness_curl
        self.matrix = (sp.eye(len(self.d)) + (.5*dt)**2*(scaled.T @ scaled)).tocsr()
        self.pc = sp.diags(1/self.matrix.diagonal())

    def advance(self):
        half = self.dt/2
        rhs = self.sqrt_d*self.e + half*self.inverse_root*(self.curl_t @ (self.vb*self.b))
        # SciPy renamed tol to rtol. The independent acceptance calculation
        # below recomputes the residual on the integrated, unscaled rows.
        try:
            self.mid, info = cg(self.matrix, rhs, x0=self.mid, M=self.pc, rtol=1e-13, maxiter=4000)
        except TypeError:
            self.mid, info = cg(self.matrix, rhs, x0=self.mid, M=self.pc, tol=1e-13, atol=0., maxiter=4000)
        if info:
            raise RuntimeError(f"vacuum solve failed ({info})")
        midpoint = self.inverse_root*self.mid
        curl_mid = self.curl @ midpoint
        residual = (self.d*(self.e-midpoint) +
                    half*(self.curl_t @ (self.vb*(self.b-half*curl_mid))))
        rnorm = np.linalg.norm(self.inverse_root*residual)
        relative = rnorm/np.linalg.norm(rhs)
        if not np.isfinite(relative) or relative > 5e-13:
            raise RuntimeError(f"recomputed scaled residual {relative:.3g} exceeded 5e-13")
        self.e = 2*midpoint-self.e
        self.b -= self.dt*curl_mid
        # In exact arithmetic a scaled midpoint residual enters the combined
        # endpoint state with norm bounded by 2*||r||. This running sum
        # estimates solver uncertainty only. Storage/assembly rounding and
        # timestep and reconstruction error require their own bounds.
        self.residual_bound += 2*rnorm/self.norm
        self.residual_work -= 2*np.dot(midpoint, residual)/(4*np.pi)
        error = self.e.reshape(-1, 3)-self.target
        self.mean_error_sum += .5*(error+self.previous_error)
        self.previous_error = error
        return error, relative

    def physical_stats(self, error, step):
        current = np.linalg.norm(self.sqrt_d*error.ravel())/self.norm
        magnetic = np.dot(self.vb*self.b, self.b)/self.norm**2
        mean = np.linalg.norm(self.sqrt_d*self.mean_error_sum.ravel())/(max(step, 1)*self.norm)
        energy_change = ((np.dot(self.d*self.e, self.e)+np.dot(self.vb*self.b, self.b))-self.norm**2)/(8*np.pi)
        return current, magnetic, mean, energy_change-self.residual_work


def run(args):
    scorer_controls()
    mixed = Vacuum(args.mixed, args.n, args.dt, args.field, args.projection_iterations)
    uniform = Vacuum(args.uniform_fine, args.n, args.dt, args.field, args.projection_iterations)
    if len(uniform.target) != (2*args.n+1)**3:
        raise ValueError("the comparison requires a complete uniform-fine master lattice")
    # Shared physical master positions avoid gather error in the paired
    # diagnostic. Equal weights specify a probe RMS. No volume weighting
    # from either grid is attached to the difference between the grids.
    side = 2*args.n+1
    stride = np.array([side**2, side, 1])
    umap = (uniform.points+args.n) @ stride
    mmap = (mixed.points+args.n) @ stride
    if not np.array_equal(umap, np.arange(side**3)) or np.any(mmap<0) or np.any(mmap>=len(umap)):
        raise ValueError("master lattices do not share the declared physical cube")
    if not np.array_equal(uniform.points[mmap], mixed.points):
        raise ValueError("probe coordinates differ between geometries")
    x = mixed.points*(16/args.n)
    lo, hi = np.array([-8., -8., -8.]), np.array([8., 8., 8.])
    if args.patch == "shifted":
        lo[0] = 0.
    signed = np.maximum(lo-x, x-hi)
    distance = np.linalg.norm(np.maximum(signed, 0.), axis=1) + np.minimum(signed.max(axis=1), 0.)
    hc = 32/args.n
    interior = np.all(abs(x)<16, axis=1)
    regions = dict(interface_band=(abs(distance)<=2*hc)&interior,
                   fine_interior=(distance<-2*hc)&interior,
                   coarse_exterior=(distance>2*hc)&interior)
    counts = {name: int(mask.sum()) for name, mask in regions.items()}
    regions = {name: mask for name, mask in regions.items() if counts[name]}
    # The archived global threshold is reported as a historical diagnostic.
    # Without a declared force allocation no application field verdict runs.
    summary = dict(status="PASS", field_accuracy="SKIPPED", description="offline vacuum diagnostic",
                   end=args.end, dt=args.dt, shape=args.field, patch=args.patch,
                   global_peaks={}, paired_vector_peaks={}, paired_component_rms_peaks={},
                   probe_counts=counts, empty_regions=[name for name in counts if not counts[name]],
                   assembly_probes=dict(mixed_gauss=mixed.gauss_probe,
                                        uniform_gauss=uniform.gauss_probe,
                                        missing_hanging_transpose=mixed.hanging_fault,
                                        dropped_wall_lift=mixed.wall_fault),
                   global_static_distance=dict(mixed=mixed.distance, uniform_fine=uniform.distance))
    peak_maps = {}
    with (args.out/"history.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        columns = ["t", "mixed_norm", "fine_norm", "mixed_B", "fine_B", "mixed_mean", "fine_mean",
                   "mixed_work_defect", "fine_work_defect", "mixed_residual", "fine_residual",
                   "mixed_residual_only_bound", "fine_residual_only_bound"]
        writer.writerow(columns+[f"{region}_{name}" for region in regions
                                  for name in ("vector_peak", "component_rms", "mixed_rms",
                                               "fine_rms", "rms_difference")])
        for step in range(round(args.end/args.dt)+1):
            t = step*args.dt
            me, mr = mixed.advance() if step else (mixed.previous_error, 0.)
            fe, fr = uniform.advance() if step else (uniform.previous_error, 0.)
            mm, ff = mixed.physical_stats(me, step), uniform.physical_stats(fe, step)
            for tag, result in [("mixed", mm), ("uniform_fine", ff)]:
                if result[0] > summary["global_peaks"].get(tag, [0.])[0]:
                    summary["global_peaks"][tag] = [result[0], t]
            scores = []
            for region, mask in regions.items():
                a, b = me[mask]/mixed.eref, fe[mmap[mask]]/mixed.eref
                delta, rms, peak = score(a, b)
                a_rms, b_rms = np.sqrt(np.mean(a*a)), np.sqrt(np.mean(b*b))
                scores.extend([peak, rms, a_rms, b_rms, a_rms-b_rms])
                peaks = summary["paired_vector_peaks"]
                if region not in peaks or peak > peaks[region][0]:
                    peaks[region] = [peak, t]
                    # Preserve all signed components, at the physical probes,
                    # at the worst step in each region. Retain every-step
                    # norms without writing a full bulk field per timestep.
                    peak_maps[region] = dict(t=t, difference=delta, mixed_error=a, uniform_fine_error=b)
                rms_peaks = summary["paired_component_rms_peaks"]
                if region not in rms_peaks or rms > rms_peaks[region][0]:
                    rms_peaks[region] = [rms, t]
            writer.writerow([t, mm[0], ff[0], mm[1], ff[1], mm[2], ff[2], mm[3], ff[3], mr, fr,
                             mixed.residual_bound, uniform.residual_bound]+scores)
    for region, data in peak_maps.items():
        np.savez_compressed(args.out/f"{region}.npz", x=x[regions[region]], **data)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mixed", "uniform_fine", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--n", type=int, required=True, help="coarse cells across the 32-unit box")
    parser.add_argument("--patch", choices=("central", "shifted"), required=True)
    parser.add_argument("--field", choices=("monopole", "z-dipole"), required=True)
    parser.add_argument("--dt", type=float, default=.125)
    parser.add_argument("--end", type=float, default=64.)
    parser.add_argument("--projection-iterations", type=int, default=0)
    args = parser.parse_args()
    if (args.n < 16 or not np.isfinite(args.dt) or not np.isfinite(args.end) or
            args.dt<=0 or args.end<=0 or args.end/args.dt != round(args.end/args.dt)):
        parser.error("use n >= 16 and a positive integral number of timesteps")
    args.out.mkdir(parents=True, exist_ok=False)
    summary = run(args)
    (args.out/"result.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
