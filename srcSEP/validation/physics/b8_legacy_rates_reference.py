#!/usr/bin/env python3
"""Independent B8 bin projection, speed bound and same-panel rate replay."""

import argparse
import csv
from decimal import Decimal, localcontext
from hashlib import sha256
import json
import math
from pathlib import Path

from b6_legacy_slab_reference import gauss_rule


HERE = Path(__file__).resolve().parent
DECK = HERE / "b6_legacy_fixture.json"
SLAB = HERE / "b6_legacy_slab_fixture.json"
CLOSURE = HERE / "b6_legacy_closure_candidate.json"
RECEIPT = HERE / "b8_legacy_rates_reference.json"
PANELS = 64
ARITHMETIC_RTOL = 1e-12


def quadrature(order):
    """Generate abscissas independently from the native table."""
    with localcontext() as ctx:
        ctx.prec = 50
        rule = [(float(x), float(w)) for x, w in gauss_rule(order)]

    def integrate(f, low, high):
        if high <= low:
            return 0.0
        mid, half = (low + high) / 2, (high - low) / 2
        return half * math.fsum(
            w * (f(mid - x * half) + f(mid + x * half)) for x, w in rule
        )

    return integrate


def read_setup():
    deck = json.loads(DECK.read_text())
    slab = json.loads(SLAB.read_text())
    constants = deck["constants_si"]
    proton = slab["physical_proton"]
    field = float(deck["cell"]["field_t"])
    density = float(deck["cell"]["number_density_per_m3"])
    mass = float(proton["mass_kg"])
    charge = float(proton["charge_c"])
    mu0 = float(constants["mu0_h_per_m"])
    c = float(constants["c_m_per_s"])
    rho = density * mass
    va = field / math.sqrt(mu0 * rho)
    # Evaluate wave proper time separately from the resonance wave number.
    clock = math.sqrt(1 - (va / c) ** 2)
    gyro = charge * field / mass
    grid = deck["legacy_grid"]
    with localcontext() as ctx:
        ctx.prec = 50
        left, right = map(Decimal, (grid["min_k_per_m"], grid["max_k_per_m"]))
        width = (right / left).ln() / (grid["centers"] - 1)
        edges = [
            float(left * ((Decimal(j) - Decimal("0.5")) * width).exp())
            for j in range(grid["centers"] + 1)
        ]
    shell = deck["candidate_shell"]
    speed = float(shell["wave_frame_speed_m_per_s"])
    return {
        "native_constants": [field, rho, mass, charge, mu0, c],
        "clock": clock,
        "gyro_host": gyro / clock,
        "factor_wave": math.pi**2 * charge * field / (rho * va),
        "k_edges": edges,
        "support": list(map(float, slab["band_per_m"])),
        "bendover": float(slab["bendover_m"]),
        "speed": speed,
        "speed_edges": [speed * 0.9 + (speed * 0.2) * i / PANELS for i in range(PANELS + 1)],
        "pitch_slope": float(shell["pitch_anisotropy"]),
        "sep_density": float(shell["wave_frame_sep_density_per_m3"]),
    }


def project(setup, moments, volume, exposure, order, bound_profile=False):
    """Integrate the reconstructed source with a pitch-space inner integral.

    The native kernel integrates over k. Here substitute u=a/k, where
    a=gamma_A*Omega/(gamma(v')*v'). Then the positive k integral for each
    fixed v' has integrand a(1-u^2) S(a/u)/u in u. Input moments are
    accumulated represented count-seconds. No production rate code is used.
    """
    integrate = quadrature(order)
    shape = lambda k: (1 + (setup["bendover"] * k) ** 2) ** (-5 / 6)
    c = setup["native_constants"][-1]
    gyro = setup["gyro_host"]
    speed_edges = setup["speed_edges"]
    k_edges = setup["k_edges"]
    physical_low, physical_high = setup["support"]

    def profile(v):
        x = (v - setup["speed"]) / (setup["speed"] / 10)
        return math.exp(-1 / (1 - x * x)) if abs(x) < 1 else 0.0

    shell_measure = [
        (hi - lo) * (hi * hi + hi * lo + lo * lo) / 3
        for lo, hi in zip(speed_edges, speed_edges[1:])
    ]
    slopes = [3 * m / (volume * exposure * 4 * math.pi * measure)
              for (_, m), measure in zip(moments, shell_measure)]
    if bound_profile:
        exact_panel_integrals = [
            integrate(lambda v: v * v * profile(v), lo, hi)
            for lo, hi in zip(speed_edges, speed_edges[1:])
        ]
        normalizer = math.fsum(exact_panel_integrals)
        coefficient = setup["sep_density"] * setup["pitch_slope"] / (4 * math.pi * normalizer)
        mean = [value / measure for value, measure in zip(exact_panel_integrals, shell_measure)]

    def touching(k):
        p_over_m = gyro / k
        return p_over_m / math.hypot(1, p_over_m / c)

    rows = []
    for j, (start, stop) in enumerate(zip(k_edges, k_edges[1:])):
        low, high = max(start, physical_low), min(stop, physical_high)
        denominator = integrate(shape, low, high)
        if not denominator:
            rows.append({"bin": j, "weight": 0.0, "rate_per_s": 0.0})
            continue
        onset, full = touching(high), touching(low)
        numerators, errors = [], []

        def kernel(speed):
            a = gyro * math.sqrt(1 - (speed / c) ** 2) / speed
            first, last = a / high, min(1, a / low)
            return speed**3 * a * integrate(
                lambda u: (1 - u) * (1 + u) * shape(a / u) / u, first, last
            )

        for l, (lo, right) in enumerate(zip(speed_edges, speed_edges[1:])):
            left = max(onset, lo)
            if left >= right:
                continue
            split = min(right, max(left, full))
            positive = integrate(kernel, left, split) + integrate(kernel, split, right)
            numerators.append(slopes[l] * positive)
            if bound_profile:
                # On each resonant intersection the profile has at most one
                # turning point. The difference between the exact profile
                # and its positive v'^2 weighted panel mean is bounded by
                # the max of the endpoints and the peak if it is included.
                points = [left, right]
                if left < setup["speed"] < right:
                    points.append(setup["speed"])
                sup = max(abs(profile(v) - mean[l]) for v in points)
                errors.append(positive * (
                    abs(coefficient) * sup + abs(slopes[l] - coefficient * mean[l])
                ))
        scale = setup["factor_wave"] * setup["clock"] / denominator
        row = {"bin": j, "weight": denominator, "rate_per_s": scale * math.fsum(numerators)}
        if bound_profile:
            row["continuum_error_per_s"] = scale * math.fsum(errors)
        rows.append(row)
    total = math.fsum(row["weight"] for row in rows)
    for row in rows:
        row["fraction"] = row.pop("weight") / total
    return rows


def unit_shell_moments(setup):
    """Six interior speed nodes integrate positive host-slice weights.

    The paired angular nodes are ±1/sqrt(3). In the primed measure the
    host-slice Jacobian and trajectory clock cancel, so the expected
    first moment is epsilon/3 times the count for every panel.
    """
    v0 = setup["speed"]

    def integrand(v):
        x = (v - v0) / (v0 / 10)
        return v * v * math.exp(-1 / (1 - x * x))

    integrate = quadrature(6)
    quadrature_mass = [integrate(integrand, lo, hi)
                       for lo, hi in zip(setup["speed_edges"], setup["speed_edges"][1:])]
    total = math.fsum(quadrature_mass)
    density = setup["sep_density"]
    return [(density * a / total, density * a * setup["pitch_slope"] / (3 * total))
            for a in quadrature_mass]


def branch_rate(rows):
    return math.fsum(r["fraction"] * r["rate_per_s"] for r in rows)


def reference():
    setup = read_setup()
    moments = unit_shell_moments(setup)
    raw = project(setup, moments, 1, 1, 24, bound_profile=True)
    refined = project(setup, moments, 1, 1, 32, bound_profile=True)
    continuum = json.loads(CLOSURE.read_text())["smooth_shell"]
    exact = {r["bin"]: r["rate"] for r in continuum["populated_bins"]}
    for candidate, row in zip(raw, refined):
        j = row["bin"]
        rate = row["rate_per_s"]
        row["exact_per_s"] = exact.get(j, 0.0)
        # Replay compares at identical moments. Using the exact-shell rate
        # here would hide the 1.38e-8 missing-wave-clock mutation.
        if abs(candidate["rate_per_s"] - rate) > ARITHMETIC_RTOL * abs(rate) / 8:
            raise ValueError(f"B8 arithmetic replay did not converge in bin {j}")
        if rate:
            bound = row["continuum_error_per_s"] + ARITHMETIC_RTOL * abs(rate)
            if abs(rate - row["exact_per_s"]) > bound or bound >= abs(row["exact_per_s"]):
                raise ValueError(f"B8 continuum comparison/sign is unresolved in bin {j}")
    filled = [r["bin"] for r in refined if r["rate_per_s"] != 0]
    if filled != list(range(28, 41)):
        raise ValueError("B8 smooth shell resonance mask is wrong")
    integrated = branch_rate(refined)
    clock_omission = abs(1 / setup["clock"] - 1)
    if clock_omission <= 1e4 * ARITHMETIC_RTOL:
        raise ValueError("B8 missing-wave-clock control is underresolved")
    exact_integrated = continuum["integrated_rate_per_s"]
    duration = 0.01 / exact_integrated
    histories = []
    for sign in (1, -1):
        for key, rate in (("exact_per_s", exact_integrated), ("rate_per_s", integrated)):
            integral = math.exp(sign * duration * rate)
            resolved = math.fsum(r["fraction"] * math.exp(sign * duration * r[key]) for r in refined)
            histories.append({
                "sign": sign,
                "rate_column": key,
                "integrated_j": integral,
                "resolved_j": resolved,
                "ratio_gap": resolved / integral - 1,
                "maximum_bin_exponent": duration * max(abs(r[key]) for r in refined),
            })
    inputs = [DECK, SLAB, CLOSURE, HERE / "b6_legacy_slab_reference.py", Path(__file__)]
    return {
        "schema": 1,
        "inputs_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in inputs},
        "native_constants_si": setup["native_constants"],
        "speed_edges_m_per_s": setup["speed_edges"],
        "host_wave_clock": setup["clock"],
        "omitted_clock_relative_error": clock_omission,
        "same_panel_rate_relative_tolerance": ARITHMETIC_RTOL,
        "unit_shell_moments": moments,
        "integrated_rate_per_s": integrated,
        "exact_integrated_rate_per_s": exact_integrated,
        "frozen_history_duration_s": duration,
        "frozen_histories": histories,
        "bins": refined,
    }


def replay(filename, volume, exposure):
    with filename.open(newline="") as stream:
        source_rows = list(csv.DictReader(stream))
    moments = [None] * PANELS
    for row in source_rows:
        l = int(row["panel"])
        if not 0 <= l < PANELS or moments[l] is not None:
            raise ValueError(f"B8 replay has an invalid or duplicate panel {l}")
        c, m = float(row["count_seconds"]), float(row["pitch_count_seconds"])
        if not math.isfinite(c) or not math.isfinite(m) or c < 0 or abs(m) > c / 3:
            raise ValueError(f"B8 replay has invalid moments in panel {l}")
        moments[l] = c, m
    if any(x is None for x in moments):
        raise ValueError("B8 replay requires one exposed moment pair for each of 64 panels")
    if not all(math.isfinite(x) and x > 0 for x in (volume, exposure)):
        raise ValueError("B8 replay requires positive finite volume and exposure")
    setup = read_setup()
    rows = project(setup, moments, volume, exposure, 24)
    return {"integrated_rate_per_s": branch_rate(rows), "bins": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("generate", "verify", "packet", "replay"))
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--moments", type=Path)
    parser.add_argument("--volume-m3", type=float, default=1.0)
    parser.add_argument("--exposure-s", type=float, default=1.0)
    args = parser.parse_args()
    try:
        if args.command == "replay":
            if args.moments is None:
                raise ValueError("replay requires --moments CSV")
            print(json.dumps(replay(args.moments, args.volume_m3, args.exposure_s), indent=2))
            return 0
        if args.command == "packet":
            result = json.loads(args.receipt.read_text())
            print(*result["native_constants_si"], result["host_wave_clock"],
                  result["integrated_rate_per_s"], result["exact_integrated_rate_per_s"],
                  result["same_panel_rate_relative_tolerance"])
            for row in result["bins"]:
                print(row["fraction"], row["rate_per_s"], row["exact_per_s"],
                      row.get("continuum_error_per_s", 0.0))
            for count, pitch in result["unit_shell_moments"]:
                print(count, pitch)
            return 0
        result = reference()
        receipt_text = json.dumps(result, indent=2, sort_keys=True) + "\n"
        if args.command == "generate":
            with args.receipt.open("x") as stream:
                stream.write(receipt_text)
        elif args.receipt.read_text() != receipt_text:
            raise ValueError("B8 reference receipt is stale or disagrees with the verified inputs")
        print(f"PASS B8 rate reference {args.command}: {args.receipt}")
        return 0
    except (OSError, ValueError, ArithmeticError) as error:
        print(f"ERROR B8 rate reference: {error}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
