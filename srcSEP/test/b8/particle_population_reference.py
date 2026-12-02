#!/usr/bin/env python3
"""Write independent fixed-density B8 convergence operands for the C++ probe."""

import math
from pathlib import Path
import sys


PHYSICS = Path(__file__).resolve().parents[2] / "validation" / "physics"
sys.path.insert(0, str(PHYSICS))
from b8_legacy_rates_reference import branch_rate, project, quadrature, read_setup


def speed_quadrature(setup, order):
    """Return positive speed nodes and their primed density quadrature weights."""
    # Use normalized x=(v-v0)/(v0/10). Every quadrature node is interior,
    # so the two endpoint panels retain their small positive contributions.
    # The d³v' radial factor v² and the speed Jacobian dv'/dx appear once.
    from decimal import localcontext
    from b6_legacy_slab_reference import gauss_rule

    with localcontext() as ctx:
        ctx.prec = 48
        positive = [(float(node), float(weight)) for node, weight in gauss_rule(order)]
    panels = []
    v0 = setup["speed"]
    for lo, hi in zip(setup["speed_edges"], setup["speed_edges"][1:]):
        middle = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo)
        nodes = []
        for node, weight in positive:
            for direction in (-1, 1):
                v = middle + direction * node * half
                x = (v - v0) / (v0 / 10)
                mass = v * v * half * weight * math.exp(-1 / (1 - x * x))
                if not (lo < v < hi and math.isfinite(mass) and mass > 0):
                    raise ValueError("B8 convergence has an invalid or underflowed speed node")
                nodes.append((v, mass))
        panels.append(nodes)
    total = math.fsum(w for nodes in panels for _, w in nodes)
    return [[(v, setup["sep_density"] * w / total) for v, w in nodes] for nodes in panels]


def moments(setup, panels):
    """Analytic angular moments of the declared 1+epsilon*mu law."""
    counts = [math.fsum(w for _, w in nodes) for nodes in panels]
    return [(c, c * setup["pitch_slope"] / 3) for c in counts]


def exact_moments(setup, order):
    """Use a refined speed integral within each panel as the limiting density."""
    integrate = quadrature(order)
    v0 = setup["speed"]

    def density(v):
        x = (v - v0) / (v0 / 10)
        return v * v * math.exp(-1 / (1 - x * x))

    integrals = [
        integrate(density, lo, hi)
        for lo, hi in zip(setup["speed_edges"], setup["speed_edges"][1:])
    ]
    count = math.fsum(integrals)
    return [(setup["sep_density"] * w / count,
             setup["sep_density"] * w / count * setup["pitch_slope"] / 3)
            for w in integrals]


def write_population(setup, order):
    panels = speed_quadrature(setup, order)
    expected = moments(setup, panels)
    rates = project(setup, expected, 1, 1, 24)
    print(2 * order * len(panels), branch_rate(rates))
    for count, first in expected:
        print(count, first)
    for row in rates:
        print(row["rate_per_s"])

    b, rho, _, _, mu0, c = setup["native_constants"]
    boost = b / math.sqrt(mu0 * rho)
    gamma_a = 1 / setup["clock"]
    # Transform the four-momentum per rest mass to the stationary plasma.
    # The boosted energy ratio gives the host-slice weight E/E', which
    # cancels the measured particle residence dt'/dt in the B8 accumulator.
    # The two angular Gauss nodes integrate 1+epsilon*mu and its first moment
    # exactly for each speed. The velocity scale stays inside the panel.
    for nodes in panels:
        for speed, weight in nodes:
            gamma_particle = 1 / math.sqrt(1 - (speed / c) ** 2)
            for sign in (-1, 1):
                pitch = sign / math.sqrt(3)
                momentum_parallel = gamma_particle * speed * pitch
                momentum_normal = gamma_particle * speed * math.sqrt(1 - pitch * pitch)
                energy = gamma_a * (gamma_particle + boost * momentum_parallel / (c * c))
                host_parallel = gamma_a * (momentum_parallel + boost * gamma_particle) / energy
                host_normal = momentum_normal / energy
                host_count = weight * (1 + setup["pitch_slope"] * pitch) / 2 * (energy / gamma_particle)
                if not (host_count > 0 and math.isfinite(host_count)):
                    raise ValueError("B8 convergence lost a positive endpoint weight in the host frame")
                print(host_parallel, host_normal, host_count)


def main():
    setup = read_setup()
    limiting = exact_moments(setup, 32)
    coarse = exact_moments(setup, 24)
    # The comparison targets integration of the smooth density into fixed
    # 64 panels. Thus it isolates particle quadrature error from the
    # independent finite-speed reconstruction allowance.
    for (c0, _), (c1, _) in zip(coarse, limiting):
        if abs(c1 - c0) > 2e-15:
            raise ValueError("B8 particle population reference occupancy did not converge")
    limit = project(setup, limiting, 1, 1, 32)
    print(setup["sep_density"], branch_rate(limit))
    for c, m in limiting:
        print(c, m)
    for row in limit:
        print(row["rate_per_s"])
    for order in (2, 4, 6):
        write_population(setup, order)


if __name__ == "__main__":
    main()
