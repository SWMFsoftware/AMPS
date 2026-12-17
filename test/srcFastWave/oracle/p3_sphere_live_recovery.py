"""Electrostatic feedback test for reciprocal exterior potential recovery.

Gaussian units, on scalar master nodes of an exported AMPS chart. Keep the
independent conforming Poisson stiffness K and the archived field of the
analytic shell. Add q_p*S(x) to the free scalar right-hand side for each
live or retained marker. The same S interpolates the potential felt by
the mobile marker.
"""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import root

from p3_b1_forms import ScalarChart, hats
from p3_sphere_reciprocal_recovery import PotentialRecovery
from p3_sphere_static import PoissonOracle, RADIUS, SHELLS, shell_fields


class SurfaceCoupling:
    def __init__(self, oracle, method):
        self.oracle = oracle
        self.method = method
        nodes = oracle.mesh.xyz
        exterior = np.flatnonzero(np.linalg.norm(nodes, axis=1) > RADIUS+1e-12)
        if method.startswith("recovery"):
            self.ids = exterior
            self.recovery = PotentialRecovery(nodes[exterior], float(method[-1]))

    def rows(self, x):
        """Columns of the shape contain its value and three derivatives."""
        if self.method.startswith("recovery"):
            ids, s, grad = self.recovery.evaluate(x)
            shape = np.zeros((self.oracle.mesh.ns, 4))
            shape[self.ids[ids]] = np.column_stack((s,grad))
            return shape
        mesh = self.oracle.mesh
        leaf = self.oracle.locate(x[None, :])[0]
        s, grad = hats((x[None, :]-mesh.lower[leaf])/mesh.h[leaf])
        return mesh.trace[8*leaf:8*(leaf+1)].T @ np.column_stack((s[0], grad[0]/mesh.h[leaf]))


def run_case(oracle, base, method, fault=False):
    coupling = SurfaceCoupling(oracle, method)
    dt, q_live, q_drive = .125, .0025, -.005
    x = np.array([-.05,4.31,.13])
    v = np.array([.24,0.,0.])
    # The driven marker ends at the analytic sphere. A prescribed drive
    # isolates the effect of the deposited endpoint from contact finding.
    normal = np.array([.02,.99,.04])
    normal /= np.linalg.norm(normal)
    contact = RADIUS*normal
    drive_path = np.outer([RADIUS+.09,RADIUS+.06,RADIUS+.03,RADIUS], normal)
    drive = q_drive*coupling.rows(drive_path[0])[:,0]

    def potential(charge):
        return base + oracle.solve(charge, np.zeros(len(oracle.wall)))

    def electric_energy(charge, phi):
        # Fixed Dirichlet lift is present in both endpoints. Its work is
        # included once by using U=q^T phi_base + q^T K^-1 4*pi*q/2,
        # whose exact change is phi_mid^T (q_end-q_start).
        return .5*charge @ (base+phi)

    field_charge = drive + q_live*coupling.rows(x)[:,0]
    phi = potential(field_charge)
    diagnostics = dict(poisson=0., orbit=0., continuity=0., signed_work=0.,
                       energy=0., force_witness=0., contact_transfer=0.)
    energies = []
    retained = False
    for step in range(8):
        drive_end = q_drive*coupling.rows(drive_path[min(step+1, 3)])[:,0]
        if retained:
            drive_end = drive.copy()
        start_rows = coupling.rows(x)
        start_shape = start_rows[:,0]

        def evaluate(end):
            end_shape = coupling.rows(end)[:,0]
            deposited = drive_end + q_live*(start_shape if fault else end_shape)
            updated_phi = potential(deposited)
            phi_mid = .5*(phi+updated_phi)
            path = end-x
            # Gonzalez's discrete gradient reproduces the exact change
            # in interpolated potential along this finite displacement.
            # Subtract the midpoint-gradient prediction only along path.
            grad = phi_mid @ coupling.rows((x+end)/2)[:,1:]
            remainder = phi_mid @ (end_shape-start_shape) - grad @ path
            if path @ path > np.finfo(float).tiny:
                grad += remainder/(path @ path)*path
            return deposited, updated_phi, phi_mid, -q_live*grad

        def orbit(end):
            return end-x-dt*v - .5*dt**2*evaluate(end)[-1]

        trial = root(orbit, x+dt*v, tol=1e-11)
        end = trial.x
        orbit_error = np.max(abs(orbit(end)))
        if not np.isfinite(orbit_error) or orbit_error > 1e-12:
            raise RuntimeError("surface witness orbit solve did not converge")
        charge_new, phi_new, mid, force = evaluate(end)
        v_end = v+dt*force
        path = end-x
        # Independent integration of the recovered shape's derivatives
        # catches an incorrect deposition even if the updated Poisson
        # equation closes. On Q1 charts split at each fine lattice plane.
        points = []
        for axis in range(3):
            if path[axis] == 0.:
                continue
            lo, hi = sorted((x[axis],end[axis]))
            vertex = np.arange(np.floor(lo/oracle.tick)+1,
                               np.ceil(hi/oracle.tick))*oracle.tick
            points.extend((vertex-x[axis])/path[axis])
        current, _ = quad_vec(lambda t:q_live*(coupling.rows(x+t*path)[:,1:]@path),
                              0.,1.,epsabs=2e-12,epsrel=2e-12,points=sorted(set(points)))
        kinetic_change = .5*(v_end@v_end-v@v)
        drive_work = mid @ (drive_end-drive)
        energy = .5*v_end@v_end+electric_energy(charge_new,phi_new)
        initial = .5*v@v+electric_energy(field_charge,phi)
        diagnostics["orbit"] = max(diagnostics["orbit"], orbit_error)
        diagnostics["energy"] = max(diagnostics["energy"], abs(energy-initial-drive_work))
        diagnostics["continuity"] = max(diagnostics["continuity"],
            np.max(abs(charge_new-field_charge-(drive_end-drive)-current)))
        diagnostics["signed_work"] = max(diagnostics["signed_work"], abs(kinetic_change+mid@current))
        residual = oracle.aa@(phi_new-base)[oracle.free]-4*np.pi*charge_new[oracle.free]
        diagnostics["poisson"] = max(diagnostics["poisson"], np.max(abs(residual)))
        if step == 2:
            retained = True
            # Relabel the terminal point as retained. It must occupy the
            # same field rows as that same point in the live inventory.
            diagnostics["contact_transfer"] = np.max(abs(drive_end -
                q_drive*coupling.rows(contact)[:,0]))
        diagnostics["force_witness"] = max(diagnostics["force_witness"],
            np.linalg.norm(q_live*(phi_new-base)@coupling.rows(end)[:,1:]))
        energies.append(float(energy))
        x,v,field_charge,phi,drive = end,v_end,charge_new,phi_new,drive_end
    # Score pointwise force accuracy against the continuous imposed shell.
    # Both methods use the same analytic test positions and base potential.
    probes = np.array([[x,4.35,z] for x in np.linspace(-.45,.45,13) for z in (-.3,0.,.3)])
    exact = shell_fields(probes,*SHELLS["dipole_y"])[1]
    inferred = np.array([-base@coupling.rows(point)[:,1:] for point in probes])
    relative = np.linalg.norm(inferred-exact)/np.linalg.norm(exact)
    gates = [diagnostics[key] for key in ("poisson","orbit","continuity","signed_work",
                                         "energy","contact_transfer")]
    passed = (diagnostics["continuity"] > 1e-7 and diagnostics["energy"] > 1e-9
              if fault else max(gates) < 5e-11 and diagnostics["force_witness"] > 1e-8)
    return dict(method=method, stale_charge_fault=fault, status="PASS" if passed else "FAIL",
                field_errors={k:float(v) for k,v in diagnostics.items()},
                shell_force_relative_rms=float(relative), retained_charge=float(drive.sum()),
                final_position=x.tolist(), total_energy=energies)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart_dir",type=Path)
    args = parser.parse_args()
    result = {}
    for geometry in ("central","shifted"):
        chart = args.chart_dir/f"{geometry}-32.tsv"
        with np.load(chart.with_suffix(".npz")) as snapshot:
            base = snapshot["dipole_y_phi"]
            mesh = ScalarChart(chart,32)
            if not np.array_equal(mesh.xyz,snapshot["master_xyz"]):
                raise ValueError("shell coefficients and requested chart disagree")
        # The symmetric minimum-degree ordering is economical on this
        # three-dimensional stencil. The actual stiffness and residual
        # remain independent of this choice of factorization ordering.
        oracle = PoissonOracle(mesh,factor_ordering="MMD_AT_PLUS_A")
        result[geometry] = []
        for method in ("Q1","recovery2","recovery3"):
            result[geometry].append(run_case(oracle,base,method))
            print(geometry,method,result[geometry][-1]["status"],file=sys.stderr,flush=True)
        result[geometry].append(run_case(oracle,base,"recovery2",True))
        print(geometry,"stale charge detector",result[geometry][-1]["status"],file=sys.stderr,flush=True)
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(any(c["status"]!="PASS" for cases in result.values() for c in cases))


if __name__ == "__main__":
    main()
