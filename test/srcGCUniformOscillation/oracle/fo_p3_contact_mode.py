#!/usr/bin/env python3
"""P3 B4 cold, uniform, unmagnetized midpoint arithmetic in Gaussian NORM.

The coupled equations are v_m-v_old = q dt E_m/(2m) and
E_m-E_old = -2 pi q n dt v_m. Alternating orbit and field updates
multiplies the electric error by -omega_p^2 dt^2/4. Compare the
iterations with a direct coupled solve and check both residuals.
"""
import json
import math

import numpy as np


def run(frequency_step):
    dt, q, mass = 1., 1., 1.
    density = (frequency_step/dt)**2*mass/(4*math.pi*q*q)
    e0, v0 = .125, 0.
    orbit_response = q*dt/(2*mass)
    ampere_response = 2*math.pi*q*density*dt
    v_star, e_star = np.linalg.solve(
        [[1., -orbit_response], [ampere_response, 1.]], [v0, e0])
    exact_factor = -.25*frequency_step**2
    factor_limit = 1e-10
    target = 1e-12*abs(e0)

    def residual(v, e):
        return max(abs(v-v0-orbit_response*e), abs(e-e0+ampere_response*v))

    field = e0
    factors, resolution = [], []
    unresolved = 0
    outcome = 'iteration-limit'
    for iteration in range(1, 31):
        velocity = v0+orbit_response*field
        updated = e0-ampere_response*velocity
        error = field-e_star
        new_error = updated-e_star
        # Bound cancellation in the ratios from the scale of the field,
        # the orbit and Ampère terms, and the direct solution. The
        # two-by-two electric elimination divides the sum of absolute
        # residuals by 1 + orbit_response * ampere_response.
        scale = max(abs(field), abs(e0), abs(e_star), abs(updated),
                    abs(ampere_response*velocity))
        direct_e_bound = ((1+ampere_response)*residual(v_star, e_star)
                          / (1+ampere_response*orbit_response))
        uncertainty = 16*np.finfo(float).eps*scale+direct_e_bound
        if abs(error) > uncertainty:
            factor = new_error/error
            factor_uncertainty = uncertainty*(1+abs(factor))/(abs(error)-uncertainty)
            if factor_uncertainty <= .1*factor_limit:
                factors.append(factor)
                resolution.append(factor_uncertainty)
            else:
                unresolved += 1
        else:
            unresolved += 1
        # An orbit computed at the old trial field can fail at the
        # returned iterate. Check both equations there before accepting.
        if residual(velocity, updated) <= target:
            outcome = 'converged'
            break
        if abs(new_error) > 4*abs(e0):
            outcome = 'diverged'
            break
        field = updated
    expected = ('converged' if frequency_step < 2 else
                'iteration-limit' if frequency_step == 2 else 'diverged')
    factor_error = max((abs(x-exact_factor) for x in factors), default=None)
    coupled_residual = residual(v_star, e_star)
    # Fault control. A frozen E gives zero iterate difference and
    # leaves a readily resolved Ampere residual in the coupled equations.
    frozen_field_residual = residual(v0+orbit_response*e0, e0)
    ok = (outcome == expected and factor_error is not None and factor_error <= factor_limit and
          coupled_residual <= target and frozen_field_residual > target)
    return dict(status='PASS' if ok else 'FAIL', omega_p_dt=frequency_step,
                expected_factor=exact_factor, factor_error=factor_error,
                resolved_factors=len(factors), unresolved_factors=unresolved,
                max_ratio_uncertainty=max(resolution, default=None),
                outcome=outcome, iterations=iteration,
                coupled_residual=coupled_residual, false_convergence_residual=frozen_field_residual,
                residual_limit=target)


if __name__ == '__main__':
    cases = [run(value) for value in (.11, 1., 2., 7.5)]
    success = all(c['status'] == 'PASS' for c in cases)
    print(json.dumps(dict(status='PASS' if success else 'FAIL', cases=cases), indent=2))
    raise SystemExit(0 if success else 1)
