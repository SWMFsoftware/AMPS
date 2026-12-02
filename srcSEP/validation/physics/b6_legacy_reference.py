#!/usr/bin/env python3
"""Generate and verify the independent B6 two-wave review reference."""

import argparse
from bisect import bisect_right
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import struct


D = Decimal
HERE = Path(__file__).resolve().parent
PI = D(
    "3.141592653589793238462643383279502884197169399375105820974944592307"
    "8164062862089986280348253421170679"
)
SIMPSON_PANELS = 128


def require(condition, description):
    """Keep checks active under python -O and identify the failed invariant."""
    if not condition:
        raise ValueError(description)


def gamma(speed, c):
    """Lorentz factor from a speed in m/s in the stated local frame."""
    return 1 / (1 - (speed / c) ** 2).sqrt()


def boost_velocity(parallel, normal, frame_speed, c):
    """Transform signed field-parallel and perpendicular speeds in m/s.

    For a frame moving at U along +B, relativistic velocity addition uses
    v'_parallel=(v_parallel-U)/(1-U*v_parallel/c²) and
    v'_perp=v_perp/[gamma(U)*(1-U*v_parallel/c²)]. Branch pitch is
    sigma*v'_parallel/|v'| and the inverse boost uses -U.
    """
    denominator = 1 - frame_speed * parallel / c**2
    return (parallel - frame_speed) / denominator, normal / (gamma(frame_speed, c) * denominator)


def pitch_fixture(speed, eps, alfven_speed, c):
    """Check the analytic shell's two-node angular moments and branch reversal.

    Gauss-Legendre nodes ±1/sqrt(3) with weights 1 integrate F and mu*F
    exactly for F proportional to 1+eps*mu. Normalize each total to one
    in wave-frame measure. These nodes check the angular normalization.
    Bin rates use the delta root, which can be elsewhere in the hemisphere.
    """
    node = 1 / D(3).sqrt()
    results = {}
    for sense in (0, -1, 1):
        points = [(-node, (1 - sense * eps * node) / 2),
                  (node, (1 + sense * eps * node) / 2)]
        close(sum(weight for _, weight in points), D(1), D("1e-45"), "pitch quadrature normalization")
        close(sum(mu * weight for mu, weight in points), sense * eps / 3, D("1e-45"),
              "isotropic and mirrored pitch moments")
        for mu, _ in points:
            normal = speed * (1 - mu**2).sqrt()
            for sigma in (-1, 1):
                wave_parallel = sigma * speed * mu
                plasma = boost_velocity(wave_parallel, normal, -sigma * alfven_speed, c)
                parallel, perpendicular = boost_velocity(*plasma, sigma * alfven_speed, c)
                close(sigma * parallel / (parallel**2 + perpendicular**2).sqrt(), mu, D("1e-45"),
                      "branch-oriented wave-frame pitch after inverse boost")
        results[str(sense)] = points
    return results


def kinetic_energy(momentum, m, c):
    """K = E - mc², rationalized so the rest-energy terms never subtract."""
    pc2 = (momentum * c) ** 2
    rest = m * c**2
    return pc2 / ((rest**2 + pc2).sqrt() + rest)


def centers_and_edges(kmin, kmax, count):
    """Return the native centers and the candidate's clipped physical bins.

    The candidate uses the compiled center band [kmin,kmax] as its declared
    support. Interior boundaries are geometric midpoints. This is the proposed
    integration domain, independently of rounding in the native index helper.
    """
    step = (kmax / kmin).ln() / (count - 1)
    centers = [kmin * (step * i).exp() for i in range(count)]
    centers[-1] = kmax
    cuts = [(a * b).sqrt() for a, b in zip(centers, centers[1:])]
    return centers, [kmin, *cuts, kmax]


def band_index(k, edges):
    """Classify k using the proposed half-open bins and a closed final bin."""
    if not edges[0] <= k <= edges[-1]:
        return None
    return bisect_right(edges[1:-1], k)


def legacy_orbit(recipient_center, centers, edges, omega, alfven_speed, m, c):
    """Characterize the two legacy k assignments for counterstreaming protons.

    Fix |v_parallel| = Omega/k_center and choose v >= 2|v_parallel|.
    For pitch opposite branch sigma, |v_parallel - sigma*v_A| = u + v_A.
    Deposition uses Omega/(gamma*(u+v_A)), redistribution uses Omega/u,
    and the integrated count-weight guard tests |w*p²*mu*K_sigma| < 1e-30.
    The witness falls well inside the admission band for both formulas.
    """
    k_recipient = centers[recipient_center]
    u = omega / k_recipient
    speed = max(2 * u, D("2e6"))
    lorentz = gamma(speed, c)
    p = lorentz * m * speed
    k_deposit = omega / (lorentz * (u + alfven_speed))
    return {
        "abs_parallel_speed_m_per_s": u,
        "speed_m_per_s": speed,
        "momentum_kg_m_per_s": p,
        "deposit_k_per_m": k_deposit,
        "deposit_bin": band_index(k_deposit, edges),
        "recipient_k_per_m": k_recipient,
        "recipient_bin": band_index(k_recipient, edges),
        "integrated_weight_threshold": D("1e-30") / (p**2 * (u / speed) * (u + alfven_speed)),
    }


def inverse_power_integral(low, high, power):
    """Integral of k^(-power) dk on positive bounds, power > 1."""
    exponent = power - 1
    return (low**-exponent - high**-exponent) / exponent


def bin_energy_rate(low, high, a, coefficient):
    """Project the candidate Eq. (10) fractional ENERGY rate into one bin.

    At fixed wave-frame speed the resonance has |mu_*|=a/k, a=Omega/(gamma*v).
    Integrating the delta over mu gives the kernel (a/k)*(1-(a/k)^2).
    Multiply by the fixed magnetic energy density per linear k, k^(-5/3),
    and integrate only over support k>a in the numerator. The denominator
    covers the whole bin, including any nonresonant wave energy. Coefficient
    has units s^-1 and includes the prescribed signed pitch slope.
    """
    start = max(low, a)
    if high <= start:
        return D(0)
    normalization = inverse_power_integral(low, high, D(5) / 3)
    numerator = (
        a * inverse_power_integral(start, high, D(8) / 3)
        - a**3 * inverse_power_integral(start, high, D(14) / 3)
    )
    return coefficient * numerator / normalization


def simpson_log(low, high, function):
    """Independent quadrature in x=ln k with dk=k dx over a smooth interval."""
    if high <= low:
        return D(0)
    start = low.ln()
    step = (high.ln() - start) / SIMPSON_PANELS
    total = 0
    for j in range(SIMPSON_PANELS + 1):
        k = (start + step * j).exp()
        weight = 1 if j in (0, SIMPSON_PANELS) else 4 if j % 2 else 2
        total += weight * k * function(k)
    return total * step / 3


def simpson_bound(low, high, exponentials):
    """Bound Simpson error on a smooth log-k interval.

    For f(x)=sum_i c_i exp(-b_i x), b_i>0, the fourth derivative
    is bounded by sum_i |c_i| b_i^4 exp(-b_i*x_low). The composite
    Simpson bound is (x_high-x_low)*step^4*max|f''''|/180.
    """
    length = (high / low).ln()
    fourth = sum(abs(coefficient) * power**4 * low**-power for coefficient, power in exponentials)
    return length * (length / SIMPSON_PANELS)**4 * fourth / 180


def close(actual, expected, absolute, message):
    require(abs(actual - expected) <= absolute, message)


def check_binary64_edges(edges):
    """Probe the two binary64 values on each side of every mathematical edge.

    A rounded interior edge need not be a tie. Compare the adjacent
    representable values as exact decimals to avoid a hidden double-rounding
    decision. Exterior probes exercise the finite support rule.
    """
    for i, edge in enumerate(edges):
        nearest = float(edge)
        rounded = D.from_float(nearest)
        # On this positive finite wavenumber grid, the ordered IEEE binary64
        # encoding increases by one at each next representable value. Keep
        # this executable on Python 3.8, which has no math.nextafter.
        bits = struct.unpack(">Q", struct.pack(">d", nearest))[0]
        predecessor = struct.unpack(">d", struct.pack(">Q", bits - 1))[0]
        successor = struct.unpack(">d", struct.pack(">Q", bits + 1))[0]
        below = nearest if rounded < edge else predecessor
        above = nearest if rounded > edge else successor
        expected_left = None if i == 0 else i - 1
        expected_right = None if i == len(edges) - 1 else i
        require(band_index(D.from_float(below), edges) == expected_left, f"left of edge {i}")
        require(band_index(D.from_float(above), edges) == expected_right, f"right of edge {i}")


def candidate_rates(edges, a, prefactor, eps, energy, time):
    """Exercise the local source and its fixed-shape integrated projection.

    Gamma^E = d ln E_B / dt. The integrated closure reconstructs E_j=s_j E
    whenever it evaluates the source, so its own solution is
    E(t)=E(0)*exp(t*sum_j s_j*Gamma^E_j). The resolved solution retains the
    changed bin weights and is sum_j E_j(0)*exp(t*Gamma^E_j).
    Both must have the same initial slope when starting from the same shape.
    """
    bins = list(zip(edges, edges[1:]))
    normalization = inverse_power_integral(edges[0], edges[-1], D(5) / 3)
    fractions = [inverse_power_integral(lo, hi, D(5) / 3) / normalization for lo, hi in bins]
    rates = [bin_energy_rate(lo, hi, a, prefactor * eps) for lo, hi in bins]
    negative = [bin_energy_rate(lo, hi, a, -prefactor * eps) for lo, hi in bins]
    isotropic = [bin_energy_rate(lo, hi, a, D(0)) for lo, hi in bins]
    require(any(value > 0 for value in rates), "anisotropic shell must overlap the band")
    require(all(value == 0 for value in isotropic), "isotropic-null rates")
    require(negative == [-value for value in rates], "mirrored-anisotropy sign reversal")
    require(all(value >= 0 for value in rates), "signed wave-frame pitch derivative")
    close(sum(fractions), D(1), D("1e-45"), "magnetic shape normalization")
    integrated = sum(s * r for s, r in zip(fractions, rates))
    exact = bin_energy_rate(edges[0], edges[-1], a, prefactor * eps)
    close(integrated, exact, D("1e-45"), "bin projection versus unpartitioned integral")

    # Independent Simpson quadrature checks the analytic formula at the
    # threshold-crossing bin and its adjacent fully resonant bin.
    first = next(i for i, rate in enumerate(rates) if rate > 0)
    for i in (first, first + 1):
        lo, hi = bins[i]
        start = max(lo, a)
        weight = lambda k: k ** (-D(5) / 3)
        numerator = simpson_log(start, hi, lambda k: weight(k) * (a / k) * (1 - (a / k) ** 2))
        denominator = simpson_log(lo, hi, weight)
        # Under x=ln k the Jacobian dk=k dx gives the exponential terms
        # used in the bound. For J=N/D, |J-J_simpson| is bounded by
        # (|N-Ns|+|J|*|D-Ds|)/Ds, with the positive computed denominator Ds.
        num_bound = simpson_bound(start, hi, [(a, D(5) / 3), (-a**3, D(11) / 3)])
        den_bound = simpson_bound(lo, hi, [(D(1), D(2) / 3)])
        rate_bound = (abs(prefactor * eps) * num_bound + abs(rates[i]) * den_bound) / denominator
        close(rates[i], prefactor * eps * numerator / denominator, rate_bound + D("1e-45"),
              f"independent log-k quadrature in bin {i}")
    require(first > 0 and rates[0] == 0, "off-resonance fixture needs an empty source bin")
    require(energy * rates[0] == 0 and energy * rates[first] > 0, "wave-placement control")
    return {
        "first_resonant_bin": first,
        "energy_fraction_per_bin": fractions,
        "positive_fractional_energy_rate_per_s": rates,
        "negative_fractional_energy_rate_per_s": negative,
        "isotropic_fractional_energy_rate_per_s": isotropic,
        "integrated_fractional_energy_rate_per_s": integrated,
        "common_initial_slope_j_per_s": energy * integrated,
        "off_resonance_slope_j_per_s": energy * rates[0],
        "resolved_magnetic_energy_j": energy * sum(s * (r * time).exp() for s, r in zip(fractions, rates)),
        "integrated_magnetic_energy_j": energy * (integrated * time).exp(),
    }


def ledger_fixture(mass, c, mu0, volume):
    """Decode two macroparticles independently and balance total wave energy.

    The manufactured momenta specify an energy change independently of the
    exchange law. The magnetic increment follows the Alfvén partition
    Delta K + 2*Delta E_B=0. A factor-one interpretation must leave a
    measurable nonzero residual. Variance follows delta B²=2*mu0*E_B/V.
    """
    particles = [(D(7), D("5e-21"), D("4e-21")), (D(11), D("3e-21"), D("3.2e-21"))]
    change = sum(w * (kinetic_energy(after, mass, c) - kinetic_energy(before, mass, c))
                 for w, before, after in particles)
    magnetic = -change / 2
    require(magnetic > 0, "nonzero magnetic gain")
    require(change + 2 * magnetic == 0 and change + magnetic != 0, "ledger normalization control")
    return {
        "particles_weight_before_after_kg_m_per_s": particles,
        "particle_delta_kinetic_energy_j": change,
        "wave_delta_magnetic_energy_j": magnetic,
        "delta_magnetic_variance_t2": 2 * mu0 * magnetic / volume,
        "wrong_factor_residual_j": change + magnetic,
    }


def serialize(value):
    """Round only the receipt, to 30 significant digits in base ten."""
    if isinstance(value, D):
        return format(value, ".29E") if value else "0"
    if isinstance(value, dict):
        return {key: serialize(operand) for key, operand in value.items()}
    if isinstance(value, (list, tuple)):
        return [serialize(operand) for operand in value]
    return value


def compute(deck, precision):
    with localcontext() as ctx:
        ctx.prec = precision
        require(deck["schema"] == 1, "unsupported fixture schema")
        constants, cell = deck["constants_si"], deck["cell"]
        c, q, m, mu0 = (D(constants[key]) for key in ("c_m_per_s", "charge_c", "mass_kg", "mu0_h_per_m"))
        field, n, volume = (D(cell[key]) for key in ("field_t", "number_density_per_m3", "volume_m3"))
        omega = q * field / m
        alfven_speed = field / (mu0 * n * m).sqrt()
        grid = deck["legacy_grid"]
        centers, edges = centers_and_edges(D(grid["min_k_per_m"]), D(grid["max_k_per_m"]), grid["centers"])
        check_binary64_edges(edges)
        witnesses = [legacy_orbit(j, centers, edges, omega, alfven_speed, m, c)
                     for j in grid["witness_indices"]]
        require([(r["deposit_bin"], r["recipient_bin"]) for r in witnesses] == [(15, 15), (46, 48)],
                "known same-bin and discordant-bin witnesses")

        # A shell with F=n_sep*delta(v-v0)*(1+epsilon*mu)/(4*pi*v0^2)
        # cancels the radial delta. The gyrophase measure and Eq. (10)
        # prefactor leave pi*Omega*n_sep*v0/(4*n*v_A), in s^-1.
        shell = deck["candidate_shell"]
        speed = D(shell["wave_frame_speed_m_per_s"])
        a = omega / (gamma(speed, c) * speed)
        prefactor = PI * omega * D(shell["wave_frame_sep_density_per_m3"]) * speed / (4 * n * alfven_speed)
        rates = candidate_rates(edges, a, prefactor, D(shell["pitch_anisotropy"]),
                                D(shell["branch_magnetic_energy_j"]), D(shell["time_s"]))
        return serialize({
            "alfven_speed_m_per_s": alfven_speed,
            "candidate_bin_edges_per_m": edges,
            "legacy_formula_witnesses": witnesses,
            "wave_frame_pitch_nodes_and_weights": pitch_fixture(
                speed, D(shell["pitch_anisotropy"]), alfven_speed, c),
            "candidate_speed_shell": rates,
            "kinetic_energy_ledger_fixture": ledger_fixture(m, c, mu0, volume),
        })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("verify", "generate"))
    parser.add_argument("--fixture", type=Path, default=HERE / "b6_legacy_fixture.json")
    parser.add_argument("--receipt", type=Path, default=HERE / "b6_legacy_candidate.json")
    args = parser.parse_args()
    try:
        fixture = args.fixture.read_bytes()
        deck = json.loads(fixture)
        base = compute(deck, 50)
        require(base == compute(deck, 90), "precision doubling changed the reference receipt")
        receipt = {
            "schema": 1,
            "evidence": "candidate-reference-only",
            "legacy_contract": "OPEN",
            "fixture_sha256": sha256(fixture).hexdigest(),
            "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "metrics": base,
        }
        rendered = json.dumps(receipt, indent=2, ensure_ascii=True, sort_keys=True) + "\n"
        if args.command == "generate":
            with args.receipt.open("x", encoding="ascii") as output:
                output.write(rendered)
        else:
            require(args.receipt.read_bytes() == rendered.encode("ascii"),
                    "receipt differs from the exact regenerated candidate")
    except (ArithmeticError, OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"B6 candidate reference: {error}\n")
    print(f"PASS B6 candidate reference {args.command}: {args.receipt}")


if __name__ == "__main__":
    main()
