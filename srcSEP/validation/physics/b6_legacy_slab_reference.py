#!/usr/bin/env python3
"""Generate and verify the independent finite-band B6 slab candidate.

The candidate uses two counterpropagating nondispersive Alfvén branches
with equal magnetic energy in the two circular harmonics. Growth takes
the signed wave-frame pitch derivative of the shell distribution at the
exact cyclotron resonance (Battarbee et al. 2011, Eq. 10). Field, species,
and frame constants are explicit fixture inputs. Hussein and Shalchi
(2016), Eq. 7 supplies only the spatial shape. Its realization on a
finite band and the prescribed shell are controlled test inputs.
"""

import argparse
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
from pathlib import Path

import b6_legacy_reference as v1

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "b6_legacy_slab_fixture.json"
BACKGROUND = HERE / "b6_legacy_fixture.json"
RECEIPT = HERE / "b6_legacy_slab_candidate.json"


def legendre(order, x):
    """Return P_n and P_(n-1) using the three-term recurrence."""
    older, previous = D(0), D(1)
    for n in range(1, order + 1):
        older, previous = previous, ((2*n-1)*x*previous-(n-1)*older)/n
    return previous, older


def gauss_rule(order):
    """Construct the positive-abscissa half of an even Gauss-Legendre rule."""
    import math
    from decimal import getcontext
    tolerance = D(10) ** (4 - getcontext().prec)
    rule = []
    for i in range(1, order // 2 + 1):
        x = D(math.cos(math.pi*(i-.25)/(order+.5)))
        for _ in range(20):
            poly, prior = legendre(order, x)
            derivative = order*(prior-x*poly)/(1-x*x)
            delta = poly/derivative
            x -= delta
            if abs(delta) < tolerance:
                break
        else:
            raise ValueError("Gauss-Legendre abscissa did not converge")
        poly, prior = legendre(order, x)
        derivative = order*(prior-x*poly)/(1-x*x)
        rule.append((x, 2/((1-x*x)*derivative**2)))
    return rule


def integrate(rule, lo, hi, function):
    """Integrate over a smooth interval; callers split the resonance onset."""
    if hi <= lo:
        return D(0)
    # Integrate in x=k*ell. Panels of width <=1/2 keep both the bendover
    # and the smooth resonance kernel resolved even in the unpartitioned
    # integral, which deliberately never uses numerical spectral-bin edges.
    panels = int(2*(hi-lo))+1
    half = (hi-lo)/(2*panels)
    total = D(0)
    for i in range(panels):
        mid = lo+(2*i+1)*half
        total += sum(w*(function(mid-half*x)+function(mid+half*x)) for x, w in rule)
    return half*total


def independent_simpson(lo, hi, function):
    """Independent composite Simpson rule on log x; dx = x d(log x)."""
    if hi <= lo:
        return D(0)
    panels = 4096
    start = lo.ln()
    step = (hi/lo).ln()/panels
    total = D(0)
    for i in range(panels+1):
        x = (start+i*step).exp()
        weight = 1 if i in (0, panels) else 4 if i % 2 else 2
        total += weight*x*function(x)
    return total*step/3


def harmonic_and_estimator_controls(rule, hi, threshold, moment,
                                    normalization, unit_rate, time):
    """Distinguish the equal-mixture law and the first-moment reconstruction.

    The angular distribution is normalized separately at each shell.
    Rates are fractional magnetic-energy rates by harmonic in s^-1.
    These are controlled exact-distribution comparisons, not proposed
    runtime accuracy bounds for an arbitrary macroparticle population.
    """
    ratio = D(1)/3
    beta = D("0.3")
    harmonic_results = {}
    for name, epsilon in (("odd", D("0.2")), ("even", D(0)), ("mixed", D("0.2"))):
        quadratic = D(0) if name == "odd" else beta
        angular_scale = unit_rate*ratio*(1-ratio**2)/(1+quadratic/3)
        rates = [angular_scale*(epsilon+sign*2*quadratic*ratio) for sign in (-1, 1)]
        mean = sum(rates)/2
        half_difference = (rates[1]-rates[0])/2
        combined = sum((rate*time).exp() for rate in rates)/2
        reduced = (mean*time).exp()
        z = half_difference*time
        gap = (z.exp()+(-z).exp())/2-1
        v1.close(combined/reduced-1, gap, D("1e-45"), "equal-harmonic history identity")
        v1.require((gap == 0) == (name == "odd"), "harmonic symmetry control")
        harmonic_results[name] = {"harmonic_rates_per_s": rates, "relative_history_gap": gap}

    # F_A = 1 + 0.1 mu and F_B = F_A - 0.3 P_3(mu) have identical
    # counts and first pitch moments by Legendre orthogonality. Their
    # derivatives differ on resonance, even with both harmonics weighted
    # equally. The old moment-only admission gives both the F_A rate.
    def derivative_b(mu):
        return D("0.1")-D("0.3")*(15*mu*mu-3)/2

    at_control = derivative_b(D(2)/3)
    v1.close(at_control,D("-0.45"),D("1e-45"),"matched-moment control derivative")
    scale = unit_rate/normalization
    weighted_a = scale*D("0.1")*integrate(rule, threshold, hi, moment)
    weighted_b = scale*integrate(rule, threshold, hi,
                                  lambda x: moment(x)*derivative_b(threshold/x))
    v1.require(weighted_a > 0 and weighted_b < 0, "slab spectrum lost integrated estimator sign control")
    return {"harmonics_at_k_equals_3a": harmonic_results,
            "same_count_and_first_moment": {
                "derivative_at_k_equals_1p5a": [D("0.1"), at_control],
                "integrated_rates_per_s": [weighted_a, weighted_b],
            }}


def gap_limited_relaxation(rule, mu_gap, va, boosted_represented_momentum, anisotropy, seed, histories):
    """Return the shell's signed pitch-relaxation budget in plasma-frame J.

    The operator is conservative pitch diffusion at fixed wave-frame p'.
    Each connected resonant side preserves its own particle count and can
    flatten independently. All pitches in the gap stay at their initial
    values. This calculation uses the receipt's k'=k (leading-order)
    wavenumber convention and its prescribed wave-frame pitch measure.
    """
    v1.require(0 < mu_gap < 1, "shell must have two nonempty resonant sides")
    intervals = ((-D(1), -mu_gap), (mu_gap, D(1)))
    branches = {}
    for branch, sigma in (("forward", 1), ("backward", -1)):
        # K(mu) differs from a constant by gamma_A*U*p'_parallel, where
        # U=sigma*v_A and p'_parallel=sigma*p'*mu. The two direction
        # signs cancel because mu is measured along the wave's direction.
        energy_per_pitch = (sigma*va)*(sigma*boosted_represented_momentum)
        populations = {}
        for label, sign in (("growth", 1), ("damping", -1), ("null", 0)):
            slope = sign*anisotropy

            def pitch_density(mu):
                return (1+slope*mu)/2

            # Verify the closed form with an independent integration of
            # the initial mean, plateau and final first moment on each side.
            integrated_change = D(0)
            for left, right in intervals:
                plateau = integrate(rule, left, right, pitch_density)/(right-left)
                integrated_change += integrate(rule, left, right,
                                               lambda mu: mu*(plateau-pitch_density(mu)))
            # Each side contributes -slope*(1-mu_gap)^3/24. Then a loss
            # of particle K provides twice the change in wave magnetic J.
            pitch_change = -slope*(1-mu_gap)**3/12
            v1.close(integrated_change, pitch_change, D("1e-45"), "gap-limited relaxation moment")
            total_wave = -energy_per_pitch*pitch_change
            entry = {"total_wave_change_j": total_wave,
                     "magnetic_wave_change_j": total_wave/2,
                     "fractional_magnetic_wave_change": total_wave/(2*seed)}
            if sign:
                operator = histories["forward" if sign > 0 else "backward"]
                entry["initial_slope_budget_time_s"] = abs(total_wave/(2*operator["initial_slope_j_per_s"]))
                # Compare with the fixed-rate operator's demand for both
                # representations. Its ratio to the budget is useful for
                # sizing and does not constrain the chosen operator exposure.
                demands = {}
                for representation in ("integrated", "resolved"):
                    change = 2*(operator[representation+"_energy_j"]-seed)
                    v1.require(change*sign > 0, "frozen-history sign disagrees with the shell")
                    demands[representation] = {"total_wave_change_j": change,
                                               "magnitude_relative_to_relaxation_budget": abs(change/total_wave)}
                entry["frozen_operator_demand"] = demands
            populations[label] = entry
        branches[branch] = populations
    return {"minimum_resonant_abs_pitch": mu_gap, "by_branch": branches}


def compute(fixture, base, precision, order, check_simpson):
    with localcontext() as context:
        context.prec = precision
        v1.require(fixture["schema"] == 2 and base["schema"] == 1, "unsupported B6 fixture schema")
        wave = base["candidate_shell"]
        constants = base["constants_si"]
        cell = base["cell"]
        c, mu0 = (D(constants[key]) for key in ("c_m_per_s", "mu0_h_per_m"))
        proton = fixture["physical_proton"]
        mass, q = (D(proton[key]) for key in ("mass_kg", "charge_c"))
        field, number, volume = (D(cell[key]) for key in
                                 ("field_t", "number_density_per_m3", "volume_m3"))
        speed, density, epsilon, energy = (D(wave[key]) for key in
            ("wave_frame_speed_m_per_s", "wave_frame_sep_density_per_m3",
             "pitch_anisotropy", "branch_magnetic_energy_j"))
        lo, hi = map(D, fixture["band_per_m"])
        ell = D(fixture["bendover_m"])
        strength = D(fixture["absolute_exposure"])
        tolerance = D(fixture["quadrature_agreement"])
        readback = D(fixture["operator_readback_absolute_j"])
        v1.require(0 < lo < hi and ell > 0 and 0 < epsilon < 1, "invalid slab domain")

        # In the branch frame, mu_* = ±a/k, with a=Omega/(gamma*v).
        # For F=n_sep*delta(v-v0)*(1+epsilon*mu)/(4*pi*v0²), the two
        # harmonic ENERGY rates coincide. The signed rate in s^-1 is
        # A*(a/k)*(1-(a/k)^2), where A=pi*Omega*n_sep*v0*eps/(4*n*v_A).
        # Set it identically zero below a. None of these quantities uses
        # a production estimator or an output from a native run.
        # Use rho = n*m_p in the proton plasma. The legacy kernel's AMU
        # density and rounded charge are reserved for the historical witness.
        mass_density = number*mass
        va = field/(mu0*mass_density).sqrt()
        omega = q*field/mass
        a = omega/(v1.gamma(speed, c)*speed)
        coefficient = v1.PI*omega*density*speed*epsilon/(4*number*va)
        threshold = a*ell
        v1.require(lo < a < hi, "the fixture must resolve resonance onset")
        rule = gauss_rule(order)

        def shape(x):
            return (1+x*x)**(-D(5)/6)

        def moment(x):
            ratio = threshold/x
            return shape(x)*ratio*(1-ratio)*(1+ratio)

        def integrals(lower, upper):
            # S is dimensionless, and I and J have units m^-1 after dx/ell.
            left, right = lower*ell, upper*ell
            return (integrate(rule, left, right, shape)/ell,
                    integrate(rule, max(left, threshold), right, moment)/ell)

        normalization, numerator = integrals(lo, hi)
        rate = coefficient*numerator/normalization
        resonant, _ = integrals(a, hi)
        time = strength/rate
        if check_simpson:
            for lower, upper, function, answer in (
                (lo*ell, hi*ell, shape, normalization),
                (threshold, hi*ell, moment, numerator),
            ):
                check = independent_simpson(lower, upper, function)/ell
                v1.close(check/answer, D(1), tolerance, "independent slab quadrature")

        native = base["legacy_grid"]
        alternate = fixture["reference_grid"]
        grids = []
        for band, count in (
            ((native["min_k_per_m"], native["max_k_per_m"]), native["centers"]),
            (alternate["band_per_m"], alternate["centers"]),
        ):
            lower, upper = map(D, band)
            v1.require(lower <= lo < hi <= upper, "grid does not cover physical spectrum")
            _, edges = v1.centers_and_edges(lower, upper, count)
            fractions, positive, incomplete = [], [], []
            for i, (left, right) in enumerate(zip(edges, edges[1:])):
                clip_lo, clip_hi = max(lo, left), min(hi, right)
                if clip_lo >= clip_hi:
                    fractions.append(D(0))
                    positive.append(D(0))
                    continue
                weights, weighted = integrals(clip_lo, clip_hi)
                fractions.append(weights/normalization)
                positive.append(coefficient*weighted/weights)
                if (left, right) != (clip_lo, clip_hi):
                    incomplete.append(i)
            weighted = sum(weight*g for weight, g in zip(fractions, positive))
            v1.close(sum(fractions), D(1), tolerance, "matched exact-integral seeds")
            v1.close(weighted/rate, D(1), tolerance, "grid-invariant projection")
            v1.require(len(incomplete) == 2 and 0 < sum(g > 0 for g in positive) < count,
                       "fixture lost a partial-bin or resonance control")
            control = v1.bin_energy_rate(lower, upper, a, coefficient)
            histories = {}
            for name, sign in (("forward", 1), ("backward", -1), ("null", 0)):
                # Both representations share an initial slope. The fixed
                # shape closure exponentiates one averaged rate, whereas
                # the resolved branch retains bin-level changes separately.
                exponents = [sign*g*time for g in positive]
                integrated = energy*(sign*strength).exp()
                resolved = energy*sum(weight*exponent.exp()
                                      for weight, exponent in zip(fractions, exponents))
                excess = resolved/integrated-1
                if sign:
                    v1.require(resolved-integrated > 10*readback, "history difference below readback")
                else:
                    v1.close(resolved, energy, readback, "isotropic history changed the energy")
                    resolved, excess = energy, D(0)
                histories[name] = {
                    "integrated_rate_per_s": sign*rate,
                    "initial_slope_j_per_s": sign*energy*rate,
                    "integrated_energy_j": integrated,
                    "resolved_energy_j": resolved,
                    "relative_resolved_excess": excess,
                    "extreme_bin_exponent": max(exponents, key=abs),
                }
            grids.append({"centers": count, "band_per_m": [lower, upper],
                          "energy_fraction_per_bin": fractions, "positive_rate_per_bin_per_s": positive,
                          "partial_bins": incomplete, "v1_grid_normalized_rate_per_s": control,
                          "histories": histories})
        v1.require(abs(grids[0]["v1_grid_normalized_rate_per_s"] -
                       grids[1]["v1_grid_normalized_rate_per_s"]) > rate/10,
                   "grid-normalized v1 control was not distinguished")
        v1.require(any(w > 0 and g == 0 for w, g in zip(grids[0]["energy_fraction_per_bin"],
                                                       grids[0]["positive_rate_per_bin_per_s"])),
                   "off-resonance placement control has lost its support")
        # Full isotropization would change the mean pitch by -epsilon/3,
        # requiring flux across the gap. Preserve that counterfactual scale
        # separately from the zero-flux budget of the two resonant sides.
        boosted_momentum = v1.gamma(va, c)*v1.gamma(speed, c)*mass*speed*density*volume
        pitch_scale = va*boosted_momentum*epsilon/3
        # Use unrounded Decimal energies from the native-size reference
        # grid. Their per-bin weighting is part of the operator-only demand.
        gap_budget = gap_limited_relaxation(rule, a/hi, va, boosted_momentum,
                                            epsilon, energy, grids[0]["histories"])
        ratio = gap_budget["by_branch"]["forward"]["growth"]["total_wave_change_j"]/pitch_scale
        v1.close(ratio, (1-a/hi)**3/4, D("1e-45"), "full and gap-limited relaxation ratio")
        controls = harmonic_and_estimator_controls(rule, hi*ell, threshold, moment, normalization*ell,
                                                    coefficient/epsilon, time)
        return v1.serialize({"normalization_per_m": normalization, "threshold_per_m": a,
                             "physical_proton_mass_kg": mass, "physical_proton_charge_c": q,
                             "plasma_mass_density_kg_per_m3": mass_density,
                             "resonant_energy_fraction": resonant/normalization,
                             "alfven_speed_m_per_s": va, "absolute_exposure_time_s": time,
                             "fixed_rate_history_scope": "frozen-distribution-operator-only",
                             "initial_branch_energy_j": energy,
                             "full_pitch_isotropization_energy_scale_j": pitch_scale,
                             "gap_limited_pitch_relaxation": gap_budget,
                             "controls": controls,
                             "grids": grids})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("generate", "verify"))
    parser.add_argument("--fixture", type=Path, default=FIXTURE)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    args = parser.parse_args()
    try:
        inputs = {path.name: sha256(path.read_bytes()).hexdigest()
                  for path in (args.fixture, BACKGROUND, Path(__file__), Path(v1.__file__))}
        fixture = json.loads(args.fixture.read_text())
        base = json.loads(BACKGROUND.read_text())
        calculated = compute(fixture, base, 60, 24, True)
        v1.require(calculated == compute(fixture, base, 90, 36, False),
                   "order and precision refinement changed the round-tripped reference")
        result = {"schema": 3, "evidence": "candidate-reference-only",
                  "b6_closure": "OPEN", "inputs_sha256": inputs, "metrics": calculated}
        rendered = json.dumps(result, indent=2, sort_keys=True)+"\n"
        if args.command == "generate":
            with args.receipt.open("x", encoding="ascii") as output:
                output.write(rendered)
        else:
            v1.require(args.receipt.read_text() == rendered, "B6 slab receipt changed or is stale")
        print(f"PASS B6 slab candidate {args.command}: {args.receipt}")
        return 0
    except (OSError, KeyError, ValueError, ArithmeticError) as error:
        print(f"ERROR B6 slab reference: {error}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
