"""Piecewise transverse CIC remainder for the moving SLAB-EQ background.

This diagnostic covers the quiet orbit phases and the local shape part
of the full-slab stability budget. An input radius is a position error
enclosure in cell widths supplied by the stability analysis.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from slab_eq_parallel import CHARGE_MAGNITUDE, NX, NY, NZ
from slab_eq_plan import gather, stencil


def branch_remainder(knot_distance, radius, k):
    # S(u) = exp(i*k*j)*(1+(u-j)*(exp(i*k)-1)), j=floor(u).
    # Across knot j, S' has jump exp(i*k*j)*(2*cos(k)-2).
    # With radius < 1/2, a perturbed point crosses at most one knot.
    # The remainder of the nominal branch is the slope jump times
    # the distance that the perturbed point extends across the knot.
    return 4*math.sin(k/2)**2*np.maximum(radius-knot_distance, 0)


def verify_shape_bound():
    def value(u, k):
        j = math.floor(u)
        return np.exp(1j*k*j)*(1+(u-j)*(np.exp(1j*k)-1))

    radius = 0.1
    for u in (-1.0, -0.99, -0.02, 0.0, 0.02, 0.9, 1.1):
        cell = math.floor(u)
        distance = min(u-cell, cell+1-u)
        for k in (0, math.pi/2, math.pi, 3*math.pi/2):
            slope = np.exp(1j*k*cell)*(np.exp(1j*k)-1)
            error = max(abs(value(u+d, k)-value(u, k)-d*slope)
                        for d in np.linspace(-radius, radius, 101))
            assert error <= branch_remainder(distance, radius, k)+1e-14


def scan(planner, stdout, steps, radii):
    rows = [dict(word.split("=") for word in line.split()[1:])
            for line in stdout.read_text().splitlines() if line.startswith("SLAB_EQ_SETUP ")]
    if len(rows) != 1 or float(rows[0]["c"]) != 1.0:
        raise ValueError("provide one linked NORM SLAB_EQ_SETUP record")
    setup = rows[0]
    beta, dt, speed, bref, density = (float(setup[key]) for key in ("beta", "dt", "vz", "B", "density"))
    if beta != planner["beta_perpendicular"] or planner["cells_x"] != NX:
        raise ValueError("planner and linked fixture must have the same mesh and beta")
    if not all(math.isfinite(v) and v > 0 for v in (beta, dt, speed, bref, density)):
        raise ValueError("linked slab setup must be finite and positive")
    profile = [bref*b for b in planner["centre_field"]]
    gradient_drift = []
    for i in range(NX):
        for offset in (0.25, 0.75):
            x = i+offset
            harmonic = planner["pressure_modulation"]*math.cos(2*math.pi*x/NX)
            b_cont = bref*math.sqrt(1-beta*harmonic)
            mu = beta*bref*bref*(1+harmonic)/(8*math.pi*density*b_cont)
            b, db = gather(profile, stencil(x))
            # At E=0 the unperturbed GC has constant x, velocity in y
            # equal to mu*B'_z/(q_e B_z), and parallel velocity +/-vz.
            gradient_drift.append(-mu*db/(CHARGE_MAGNITUDE*b))

    # Count all sample levels, including the endpoint. Translation of a
    # quiet stream by an integer transverse cell leaves its knot phase
    # unchanged. A zero midpoint field leaves the predictor and committed
    # velocities equal on this unperturbed background.
    times = np.arange(2*steps+1, dtype=np.longdouble)*np.longdouble(dt)/2
    ys = 0.5 + times[:, None]*np.asarray(gradient_drift, dtype=np.longdouble)
    zs = 0.5 + times[:, None]*np.array([-speed, speed], dtype=np.longdouble)
    y_distance = np.abs(ys-np.rint(ys))
    z_distance = np.abs(zs-np.rint(zs))

    results = []
    for radius in radii:
        modes = []
        for iy in range(NY):
            ky = 2*math.pi*iy/NY
            for iz in range(NZ):
                kz = 2*math.pi*iz/NZ
                # The tensor remainder after subtracting the two linear
                # terms is S_z R_y + S_y R_z + delta S_y delta S_z.
                # |S| <= 1, with directional Lipschitz bound |exp(ik)-1|.
                ry = branch_remainder(y_distance, radius, ky).max(axis=1)
                rz = branch_remainder(z_distance, radius, kz).max(axis=1)
                mixed = 4*abs(math.sin(ky/2)*math.sin(kz/2))*radius**2
                modes.append({"indices": [iy, iz], "maximum_shape_remainder": float(np.max(ry+rz)+mixed)})
        results.append({"radius_over_h": radius, "y_branch_intersections": int(np.count_nonzero(y_distance<=radius)),
                        "z_branch_intersections": int(np.count_nonzero(z_distance<=radius)), "modes": modes})
    return {
        "scope": "transverse CIC remainder at nominal quiet phases for a supplied position error radius",
        "timestep_levels": "old positions, midpoint predictors, and endpoints",
        "steps": steps,
        "minimum_y_distance_to_knot_over_h": float(np.min(y_distance)),
        "minimum_z_distance_to_knot_over_h": float(np.min(z_distance)),
        "radius_cases": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("setup_log", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--steps", type=int, required=True)
    parser.add_argument("--radii", type=float, nargs="+", required=True)
    args = parser.parse_args()
    if args.steps < 1 or any(not 0 < radius < 0.5 for radius in args.radii):
        parser.error("provide positive steps and radii in (0, 0.5) cells")
    verify_shape_bound()
    report = scan(json.loads(args.plan.read_text()), args.setup_log, args.steps, args.radii)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
