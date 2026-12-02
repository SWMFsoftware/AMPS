#!/usr/bin/env python3
"""Audit the B8 host wave clock on the frozen reconstructed distribution."""

from decimal import Decimal as D, localcontext
import json

from b6_legacy_slab_reference import gauss_rule
from b8_legacy_rates_reference import ARITHMETIC_RTOL, RECEIPT, read_setup


def compute(setup, moments, wave_low, wave_high, order):
    """Integrate a single bin or the whole slab at 45 decimal digits.

    Use the same panel counts and first moments as the binary64 oracle. The
    entire fixed-support integral is evaluated without a spectral partition.
    Within a speed panel substitute u=a/k; the k-integrand transforms into
    a(1-u²)S(a/u)/u. No finite-speed reconstruction error enters this check
    because the slopes in the 64 panels are the fixed input in both runs.
    """
    rule = gauss_rule(order)

    def integrate(f, lo, hi):
        if hi <= lo:
            return D(0)
        mid, half = (lo + hi) / 2, (hi - lo) / 2
        return half * sum(w * (f(mid - half * x) + f(mid + half * x)) for x, w in rule)

    b, rho, mass, charge, mu0, c = (D.from_float(x) for x in setup["native_constants"])
    va = b / (mu0 * rho).sqrt()
    clock = (1 - (va / c)**2).sqrt()
    omega_host = charge * b / (mass * clock)
    width = D.from_float(setup["bendover"])
    low, high = (D.from_float(x) for x in (wave_low, wave_high))

    def shape(k):
        return (1 + (width * k)**2)**(-D(5) / 6)

    def kernel(v):
        a = omega_host * (1 - (v / c)**2).sqrt() / v
        return a * v**3 * integrate(
            lambda u: (1-u) * (1+u) * shape(a/u) / u, a/high, min(D(1), a/low)
        )

    def touching(k):
        p = omega_host / k
        return p / (1 + (p / c)**2).sqrt()

    numerator = D(0)
    first = touching(high)
    full = touching(low)
    pi = D("3.1415926535897932384626433832795028841971693993751058")
    edges = list(map(D.from_float, setup["speed_edges"]))
    for l, (left, right) in enumerate(zip(edges, edges[1:])):
        resonant = max(left, first)
        if resonant >= right:
            continue
        split = min(right, max(resonant, full))
        # The reference moments describe unit volume and host exposure.
        slope = 9 * D.from_float(moments[l][1]) / (4 * pi * (right**3 - left**3))
        numerator += slope * (integrate(kernel, resonant, split) + integrate(kernel, split, right))
    # Use bounded k*ell spans for the normalization to resolve the bendover.
    panels = int(2 * (high - low) * width) + 1
    step = (high - low) / panels
    denominator = sum(integrate(shape, low+i*step, low+(i+1)*step) for i in range(panels))
    primed_rate = pi**2 * charge * b * numerator / (rho * va * denominator)
    return clock * primed_rate, primed_rate


def main():
    receipt = json.loads(RECEIPT.read_text())
    setup = read_setup()
    lo, hi = setup["support"]
    k_edges = setup["k_edges"]
    probes = [
        ("integrated", lo, hi, receipt["integrated_rate_per_s"]),
        ("bin 40", max(lo, k_edges[40]), min(hi, k_edges[41]), receipt["bins"][40]["rate_per_s"]),
    ]
    tol = D(str(ARITHMETIC_RTOL))
    with localcontext() as ctx:
        ctx.prec = 45
        for name, left, right, expected in probes:
            first, _ = compute(setup, receipt["unit_shell_moments"], left, right, 16)
            host, primed = compute(setup, receipt["unit_shell_moments"], left, right, 24)
            base_error = abs(host / D.from_float(expected) - 1)
            mutant_error = abs(primed / host - 1)
            if abs(first / host - 1) > tol / 8 or base_error > tol / 8 or mutant_error < 10**4 * tol:
                raise SystemExit(f"FAIL B8 wave-clock audit {name} {base_error:.6E} {mutant_error:.6E}")
            print(f"PASS B8 45-digit {name} wave clock reference error {base_error:.6E}, "
                  f"omission error {mutant_error:.6E}")


if __name__ == "__main__":
    main()
