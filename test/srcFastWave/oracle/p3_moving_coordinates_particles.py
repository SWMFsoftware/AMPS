"""Self-consistent longitudinal particle and field test on a moving 1-D mesh.

Gaussian units with c=1. The mesh speed U is constant. The laboratory
velocity is v = U + w and the coordinate velocity w advances the particles.
Gauss's law uses the charge at the particle positions. Longitudinal Ampere
uses the current crossing the moving grid, with its uniform component
removed in the periodic electrostatic problem. The transverse Maxwell
propagation is tested separately by p3_moving_coordinates_periodic.py.
"""

import json

import numpy as np
from scipy.optimize import least_squares, root


class PeriodicLine:
    def __init__(self, edges):
        self.edges = np.asarray(edges)
        self.width = np.diff(edges)
        self.period = edges[-1]
        self.n = len(self.width)

    def locate(self, x):
        position = x % self.period
        cell = np.searchsorted(self.edges, position, side="right") - 1
        fraction = (position - self.edges[cell]) / self.width[cell]
        return cell, fraction

    def charge(self, x, charge):
        cell, s = self.locate(x)
        # Adjacent linear nodal weights preserve the represented charge.
        return (np.bincount(cell, charge*(1-s), self.n) +
                np.bincount((cell+1) % self.n, charge*s, self.n))

    def field(self, charge):
        # E_i-E_{i-1}=4*pi*q_i. The potential is periodic iff the
        # sum of the edge fields times the edge lengths is zero.
        deduced = 4*np.pi*np.cumsum(charge)
        return deduced - (self.width @ deduced)/self.period

    def path(self, start, end):
        # Integral along each piecewise-constant cell field. Splitting
        # at every vertex gives the same current for a seam crossing
        # or a coarse/fine crossing as it does inside one cell.
        # Periods are kept on the unwrapped line to preserve orientation.
        low, high = np.minimum(start, end), np.maximum(start, end)
        first = int(np.floor(low.min()/self.period))
        last = int(np.floor(high.max()/self.period))
        length = np.zeros((len(start), self.n))
        for period in range(first, last+1):
            left = self.edges[:-1] + period*self.period
            right = self.edges[1:] + period*self.period
            length += np.maximum(0., np.minimum(high[:, None], right) -
                                 np.maximum(low[:, None], left))
        return length * np.sign(end-start)[:, None]


def run_case(mixed, uniform_mode, grid_speed, fault=False, plasma_step=.35):
    n = 16
    edges = np.linspace(0., 2*np.pi, n+1)
    if mixed:
        edges = np.sort(np.r_[edges, (edges[4:12]+edges[5:13])/2])
    grid = PeriodicLine(edges)
    centres = (edges[:-1] + edges[1:])/2
    charge = np.r_[-grid.width, grid.width]
    mass = np.r_[grid.width/16, grid.width]
    x = np.r_[centres, centres]
    delta = 1e-4*np.sin(centres)
    x[:grid.n] += delta
    # The uniform dispersion control stays within its initial cells. The
    # other controls carry a finite flow across faces of the moving mesh.
    relative = 0. if uniform_mode else .16
    laboratory = relative + grid_speed
    w = np.full(len(x), laboratory-grid_speed)
    omega = np.sqrt(4*np.pi*17)
    dt = plasma_step/omega
    steps = 16 if uniform_mode else 128
    charge0 = grid.charge(x, charge)
    e = grid.field(charge0)
    kinetic = lambda v: .5*mass @ v**2
    electrostatic = lambda f: (grid.width @ f**2)/(8*np.pi)
    total = kinetic(w)+electrostatic(e)
    amplitude = lambda x_now: float(delta @ (x_now[:grid.n]-x_now[grid.n:])/(delta @ delta))
    errors = dict(orbit=0., continuity=0., gauss=0., ampere=0., energy=0., dispersion=0.)
    crossings = 0
    fallback_steps = 0
    history = []

    for step in range(steps):
        def fields(displacement):
            end = x+displacement
            source = grid.charge(end, charge)
            new = grid.field(source)
            paths = grid.path(x, end)
            midpoint = (e+new)/2
            force = midpoint[grid.locate(x)[0]].copy()
            move = end-x
            np.divide(paths @ midpoint, move, out=force, where=move != 0.)
            return source, new, paths, force

        def orbit(displacement):
            # w1 = w0 + dt*q*E_path/m. Midpoint position eliminates w1.
            return displacement - dt*w - .5*dt**2*charge/mass*fields(displacement)[-1]

        solve = root(orbit, dt*w, tol=1e-11)
        err = np.max(abs(orbit(solve.x)))
        if not np.isfinite(err) or err > 5e-13:
            # The piecewise path derivative changes at a face. A trust
            # region can complete a stiff step when the local Newton
            # iteration stalls on the face. Certify the same equations.
            fallback_steps += 1
            solve = least_squares(orbit, dt*w, jac="3-point", xtol=1e-14,
                                  ftol=1e-14, gtol=1e-14, max_nfev=80)
            err = np.max(abs(orbit(solve.x)))
        if not np.isfinite(err) or err > 5e-13:
            raise RuntimeError(f"orbit solve failed at step {step+1}: {err}")
        source, new, paths, force = fields(solve.x)
        end = x+solve.x
        next_w = w+dt*charge/mass*force
        current = (charge @ paths)/grid.width
        if fault:
            # Omit the charge impulse on a resolved face to exercise the
            # independent endpoint and Ampere witnesses.
            current[np.argmax(abs(current))] = 0.
        divergence = lambda f: f - np.roll(f, 1)
        errors["orbit"] = max(errors["orbit"], err)
        errors["continuity"] = max(errors["continuity"],
            np.max(abs(source-charge0+divergence(current))))
        errors["gauss"] = max(errors["gauss"], np.max(abs(divergence(new)-4*np.pi*source)))
        errors["ampere"] = max(errors["ampere"], np.max(abs(new-e+4*np.pi*(
            current-grid.width @ current/grid.period))))
        errors["energy"] = max(errors["energy"],
            abs((kinetic(next_w)+electrostatic(new)-total)/total))
        crossings += np.count_nonzero(grid.locate(x)[0] != grid.locate(end)[0])
        x, w, e, charge0 = end, next_w, new, source
        if uniform_mode:
            # Independent two-species cold-plasma frequency and the exact
            # phase of the implicit midpoint oscillator with unit density.
            expected = np.cos((step+1)*2*np.arctan(omega*dt/2))
            errors["dispersion"] = max(errors["dispersion"], abs(amplitude(x)-expected))
        history.append(np.r_[x,w,e])
    return dict(mixed=mixed, uniform_mode=uniform_mode, grid_speed=grid_speed,
                omitted_current=fault, cells=grid.n, steps=steps, omega_p_dt=plasma_step,
                face_crossings=int(crossings), fallback_steps=fallback_steps,
                errors=errors), np.asarray(history)


def main():
    cases = []
    for mixed, mode, plasma_step in ((False, True, .35), (False, False, .35),
                                    (True, False, .35), (False, True, 1.),
                                    (False, True, 2.), (False, True, 7.5),
                                    (True, False, 1.), (True, False, 2.),
                                    (True, False, 3.75), (True, False, 7.5)):
        try:
            stationary, y = run_case(mixed, mode, 0., plasma_step=plasma_step)
            moving, z = run_case(mixed, mode, .37, plasma_step=plasma_step)
        except RuntimeError as exc:
            cases.append(dict(mixed=mixed,uniform_mode=mode,omega_p_dt=plasma_step,
                              status="FAIL",reason=str(exc)))
            continue
        distance = float(np.max(abs(y-z)))
        for case in (stationary, moving):
            case["frame_difference"] = distance
            case["status"] = "PASS" if (max(case["errors"].values()) < 1e-9 and
                distance < 1e-10 and (mode or case["face_crossings"] > 0)) else "FAIL"
            cases.append(case)
    fault, _ = run_case(True, False, .37, True)
    fault["status"] = "PASS" if min(fault["errors"][k] for k in ("ampere","continuity")) > 1e-7 else "FAIL"
    cases.append(fault)
    print(json.dumps(cases, indent=2, allow_nan=False))
    return any(c["status"] != "PASS" for c in cases)


if __name__ == "__main__":
    raise SystemExit(main())
