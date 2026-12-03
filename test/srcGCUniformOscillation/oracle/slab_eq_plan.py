#!/usr/bin/env python3
"""Independent 1-D Picard planner for the periodic SLAB-EQ fixture.

Lengths are in cell widths and fields are in units of the declared
reference B. Magnetization is stored as 4*pi*m/B_ref. The two x
samples per cell carry equal density, with co-located +/-v_parallel
pairs and uniform transverse lattices. The periodic transverse
weights sum to one, giving the one-dimensional equations below.
"""

import argparse
import json
import math
from pathlib import Path


CELLS = 64
AMPLITUDE = 0.1
U = 2.0**-53
# Conservative arithmetic budget for the two gather sums of three terms,
# two CIC products per marker and the per-corner and periodic fsum stages.
COMPATIBILITY_ROUNDOFF = 64*U/(1 - 64*U)


def reflected_cos(position, cells=CELLS):
    folded = min(position, cells - position)
    return math.cos(2 * math.pi * folded / cells)


def quadratic_shape(distance):
    """The cardinal quadratic spline and its derivative in cell units."""
    r = abs(distance)
    if r <= 0.5:
        return 0.75 - r*r, -2*distance
    if r < 1.5:
        return 0.5*(1.5-r)**2, math.copysign(1.5-r, -distance)
    return 0.0, 0.0


def stencil(position, cells=CELLS):
    cell = math.floor(position)
    return [(i % cells, *quadratic_shape(position - (i + 0.5)))
            for i in range(cell - 1, cell + 2)]


def gather(field, support):
    return (math.fsum(w*field[i] for i, w, _ in support),
            math.fsum(dw*field[i] for i, _, dw in support))


def difference(field, j):
    return field[j] - field[j - 1]


def flux_terms(field, samples):
    """Return 4*pi*S_j and a scale for testing periodic compatibility."""
    cells = len(field)
    terms = [[] for _ in field]
    scale = []
    for cell, offset, weighted_mu, support in samples:
        b, db = gather(field, support)
        if b <= 0:
            raise ValueError("Picard iterate lost positive interpolated B")
        flux = weighted_mu * db / b
        terms[cell].append((1 - offset) * flux)
        terms[(cell + 1) % cells].append(offset * flux)
        scale.append(weighted_mu * math.fsum(abs(dw*field[i]) for i, _, dw in support) / b)
    return [math.fsum(row) for row in terms], math.fsum(scale)


def solve(beta, cells=CELLS):
    if not math.isfinite(beta) or not 0.0 < beta*AMPLITUDE < 1:
        raise ValueError("beta must be positive and the continuous field must remain positive")

    # B_cont^2/B_ref^2 = 1 - beta*amplitude*cos(kx).
    # 4*pi*w_p*mu_p/V = (beta/2) (1 + amplitude*cos(kx))/(2*B_cont).
    # The last factor of two is for the two x samples per cell.
    cos_centres = [reflected_cos(j + 0.5, cells) for j in range(cells)]
    continuous = [math.sqrt(1 - beta*AMPLITUDE*c) for c in cos_centres]
    magnetic_moments = [[] for _ in range(cells)]
    corner_mu = [[] for _ in range(cells)]
    samples = []
    for cell in range(cells):
        for offset in (0.25, 0.75):
            x = cell + offset
            c = reflected_cos(x, cells)
            weighted_mu = beta*(1 + AMPLITUDE*c)/(4*math.sqrt(1 - beta*AMPLITUDE*c))
            support = stencil(x, cells)
            samples.append((cell, offset, weighted_mu, support))
            for i, weight, _ in support:
                magnetic_moments[i].append(weighted_mu*weight)
            corner_mu[cell].append((1 - offset)*weighted_mu)
            corner_mu[(cell + 1) % cells].append(offset*weighted_mu)
    moment = [math.fsum(cell) for cell in magnetic_moments]
    dm = [difference(moment, j) for j in range(cells)]

    # The mean is the only integration constant. A radius equal to the
    # continuous field's peak-to-peak excursion defines the positive
    # ball for the independent contraction and invariance checks.
    mean = math.fsum(continuous)/cells
    radius = max(continuous) - min(continuous)
    min_b = min(continuous) - radius
    if radius <= 0 or min_b <= 0:
        raise ValueError("the field excursion must resolve a positive contraction ball")
    max_grad = max(abs(gather(continuous, stencil(j, cells))[1]) for j in range(cells))
    derivative_bound = max_grad + 2*radius
    a1 = max(math.fsum(mu) for mu in corner_mu)
    lipschitz = cells/4 * a1 * (2/min_b + derivative_bound/min_b**2)

    def picard(field):
        flux, scale = flux_terms(field, samples)
        compatibility = math.fsum(flux)
        if abs(compatibility) > COMPATIBILITY_ROUNDOFF*scale:
            raise ValueError("discrete current is incompatible with periodic Ampere balance")
        # D(B+4*pi*m) = -4*pi*S. Integrate the checked source
        # without removing a measured current mean.
        integrated = [-math.fsum(flux[1:j+1]) - moment[j] for j in range(cells)]
        shift = mean - math.fsum(integrated)/cells
        return [b + shift for b in integrated]

    first = picard(continuous)
    shift_bound = max(abs(a - b) for a, b in zip(first, continuous))
    if lipschitz >= 1 or shift_bound > (1 - lipschitz)*radius:
        raise ValueError("the declared positive ball lacks a contraction certificate")

    field = continuous
    increments = []
    for _ in range(100):
        updated = picard(field)
        increments.append(max(abs(a - b) for a, b in zip(field, updated)))
        field = updated
        if increments[-1] <= 8*U*max(field):
            break
    else:
        raise ValueError("Picard solve did not reach its binary64 increment criterion")

    flux, scale = flux_terms(field, samples)
    current = [a + b for a, b in zip(flux, dm)]
    current_scale = max(abs(j) for j in current)
    residual = max(abs(difference(field, j) + current[j]) for j in range(cells))
    b_error = max(abs(a - b) for a, b in zip(field, continuous)) / radius
    wave_number = 2*math.pi/cells
    analytic_current = [-beta*AMPLITUDE*wave_number*math.sin(wave_number*j)
                        /(2*math.sqrt(1 - beta*AMPLITUDE*reflected_cos(j, cells)))
                        for j in range(cells)]
    j_error = max(abs(a - b) for a, b in zip(current, analytic_current))
    j_error /= max(abs(j) for j in analytic_current)
    return dict(beta_perpendicular=beta, cells_x=cells, pressure_modulation=AMPLITUDE,
                mean=mean, radius=radius, contraction_bound=lipschitz,
                first_picard_increment=shift_bound, increments=increments,
                compatibility=math.fsum(flux), compatibility_bound=COMPATIBILITY_ROUNDOFF*scale,
                max_ampere_residual=residual, max_ampere_residual_relative=residual/current_scale,
                continuous_field_error_relative=b_error, continuous_current_error_relative=j_error, centre_field=field,
                four_pi_current_over_c=current)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beta", type=float, required=True, help="mean perpendicular beta")
    parser.add_argument("--cells-x", type=int, choices=(CELLS, 2*CELLS), default=CELLS)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    result = solve(options.beta, options.cells_x)
    options.out.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Picard contraction bound {result['contraction_bound']:.6g}")
    print(f"Relative Ampere residual {result['max_ampere_residual_relative']:.6g}")
    print(f"Relative field error vs. continuous profile {result['continuous_field_error_relative']:.6g}")
    print(f"Relative current error vs. continuous profile {result['continuous_current_error_relative']:.6g}")


if __name__ == "__main__":
    main()
