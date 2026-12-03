"""Isolate the FO launch stagger with a prescribed axial slab field.

Use independent high-order integration of the continuous static orbit in
cell widths and reference electron cyclotron time. The discrete replay is
the Lapenta2017 magnetic step with E=0. This diagnostic isolates the
startup shift from the self-consistent field and deposition dynamics.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def magnetic_rate(x, beta):
    # B_z/B_ref is positive, and the electronic cyclotron frequency is negative.
    return -math.sqrt(1-beta*0.1*math.cos(2*math.pi*x/64))


def continuous(initial, times, beta, rtol):
    def ode(_, state):
        x, _, vx, vy = state
        omega = magnetic_rate(x, beta)
        return vx, vy, omega*vy, -omega*vx

    result = solve_ivp(ode, (times[0], times[-1]), initial, method="DOP853",
                       t_eval=times, rtol=rtol, atol=rtol/100)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y.T


def discrete(initial, omega_dt, steps, beta, staggered):
    x, y, vx, vy = initial
    # At integer time the position is r=x_{half}-(dt/2)*v. Initialize
    # the half position with the first drift if staggering is enabled.
    if staggered:
        x += omega_dt*vx/2
        y += omega_dt*vy/2
    trajectory = []
    for _ in range(steps+1):
        trajectory.append([x-omega_dt*vx/2, y-omega_dt*vy/2, vx, vy])
        s = omega_dt*magnetic_rate(x, beta)/2
        middle_x = (vx+s*vy)/(1+s*s)
        middle_y = (vy-s*vx)/(1+s*s)
        vx, vy = 2*middle_x-vx, 2*middle_y-vy
        x += omega_dt*vx
        y += omega_dt*vy
    return np.asarray(trajectory)


def compare(beta):
    # At x=15.75 the prescribed field gradient is resolved and both
    # gyration components are nonzero. The velocity and position are
    # taken from the same local ring, with signed electron Omega.
    centre = np.array([15.75, 0.5])
    radius = 0.06
    omega = magnetic_rate(centre[0], beta)
    vx, vy = -radius*omega*np.array([math.cos(0.7), math.sin(0.7)])
    initial = np.array([centre[0]-vy/omega, centre[1]+vx/omega, vx, vy])
    rows = []
    for dt in (0.05, 0.025, 0.0125, 0.00625):
        steps = round(26/dt)
        times = dt*np.arange(steps+1)
        continuum = continuous(initial, times, beta, 2e-13)
        finer = continuous(initial, times, beta, 3e-14)
        if beta == 0:
            angle = times  # electron in B_z > 0 rotates counterclockwise
            velocities = np.column_stack((vx*np.cos(angle)-vy*np.sin(angle),
                                           vx*np.sin(angle)+vy*np.cos(angle)))
            position = centre + np.column_stack((velocities[:, 1], -velocities[:, 0]))
            exact = np.column_stack((position, velocities))
            np.testing.assert_allclose(finer, exact, atol=3e-13, rtol=0)
        record = {
            "omega_dt": dt,
            "reference_max_absolute_difference": float(np.max(np.abs(continuum-finer))),
        }
        for name, staggered in (("archived", False), ("staggered", True)):
            orbit = discrete(initial, dt, steps, beta, staggered)
            error = np.linalg.norm(orbit[:, :2]-finer[:, :2], axis=1)/radius
            detail = {
                "initial_position_error_over_rho": float(error[0]),
                "max_position_error_over_rho": float(np.max(error)),
            }
            if beta == 0:
                # The discrete integer-time orbit centre is r-b x v/Omega.
                discrete_centre = orbit[:, :2]-np.column_stack((orbit[:, 3], -orbit[:, 2]))
                detail["max_centre_drift_over_rho"] = float(
                    np.max(np.linalg.norm(discrete_centre-discrete_centre[0], axis=1))/radius
                )
            record[name] = detail
        rows.append(record)
    return {"beta": beta, "duration_times_omega": 26, "levels": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.write_text(json.dumps([compare(0), compare(1e-5)], indent=2, allow_nan=False)+"\n")
