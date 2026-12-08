#!/usr/bin/env python3
"""Independent Stage 12 sizing calculations for A6, in SI and HCI time.

The provider and movers are deliberately absent from these calculations.
Smooth parcel and ray equations are integrated directly and compared with
the exact integrals. The proposed material split is then compared with an
unfrozen time-dependent ODE. The results size a deck for review and carry
no linked-native qualification status.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import scipy
from scipy.integrate import solve_ivp


# Strings preserve the Stage 12 input precision in both MP contexts.
AU = 149597870700
U = 400000
C = 299792458
OMEGA = "2.86533e-6"
MASS = "1.67262192595e-27"
MU0 = "1.25663706127e-6"
CHARGE = "1.602176634e-19"
BOLTZMANN = "1.380649e-23"


def radius(label_m, time_s):
    # The material label is radial distance at the window epoch, in metres.
    # Checking r before any Cartesian conversion admits the exact endpoints
    # independently of how their reconstructed norms would round.
    value = label_m + U * time_s
    if not mp.isfinite(value) or not mp.mpf("0.30") * AU <= value <= mp.mpf("1.20") * AU:
        raise ValueError("canonical radius outside Stage 12 coverage")
    return value


def stage12_scales(theta, polarity):
    alpha = mp.mpf(OMEGA) * mp.sin(theta) / U
    # B_ref is the magnitude at the reference equator, so the radial
    # normalization must be independent of the sampled colatitude.
    br_ref = polarity * mp.mpf("5e-9") / mp.sqrt(1 + (mp.mpf(OMEGA) * AU / U)**2)
    alfven_area = br_ref * AU / mp.sqrt(mp.mpf(MU0) * 6000000 * mp.mpf(MASS))
    return alpha, alfven_area


def parcel(alpha, alfven_area, r0, dt):
    """Exact material integrals and signed cap transfers per steradian."""
    dr = U * dt
    r1 = r0 + dr
    x = alpha * dr / (1 + alpha**2 * r0 * r1)
    # Use the factored cubic, log1p and the arctangent of the angular
    # difference. The integral of b·grad(v_A) is dimensionless. The last
    # result is a signed volume in m³/sr.
    return (
        2 * mp.log1p(dr / r0),
        mp.log1p(alpha**2 * dr * (r0 + r1) / (1 + (alpha * r0)**2)) / 2,
        alfven_area / U * (-dr / (r0 * r1) + alpha * mp.atan(x)),
        alfven_area * dt * (r0 + r1) / 2,
        dt * (r0**2 + r0*r1 + r1**2) / 3 * U,
    )


def ray(alpha, q, r0, dr):
    """Forward-ray increments (time, azimuth, ln(k), ln(E_B), label)."""
    # q=σ A/U has units m. A contains field polarity. Reversing both
    # polarity and branch leaves q and the physical ray unchanged.
    if dr < 0 or r0 + q <= 0:
        raise ValueError("ray requires forward radial propagation")
    log_flow = mp.log1p(dr / (r0 + q))
    log_alfven = mp.log1p(alpha**2 * dr * (2*r0 + dr) / (1 + (alpha*r0)**2))/2
    log_alfven -= mp.log1p(dr/r0)
    label_change = q * log_flow
    return ((dr - label_change)/U, -mp.mpf(OMEGA)/U * label_change,
            -log_alfven - log_flow, -log_flow, label_change)


def edge_radius(alpha, q, r0, r1, log_edge):
    """First covered k-edge meeting, or None when the target is unreachable."""
    # d ln(k)/dr changes sign only at alpha² r³=q. A sign change at the
    # interval endpoints alone misses crossings on either side of this turn.
    cuts = [r0]
    if alpha and q > 0:
        turning = mp.root(q/alpha**2, 3)
        if r0 < turning < r1:
            cuts.append(turning)
    cuts.append(r1)
    for lower, upper in zip(cuts, cuts[1:]):
        low_value, high_value = [ray(alpha, q, r0, r-r0)[2] for r in (lower, upper)]
        if log_edge == low_value:
            return lower
        if log_edge == high_value:
            return upper
        if min(low_value, high_value) < log_edge < max(low_value, high_value):
            # The bracket is monotone, including near the turn. Converge in
            # radius, so the returned time uses the same exact ray as a face.
            increasing = high_value > low_value
            for _ in range(4*mp.mp.dps):
                middle = (lower + upper)/2
                if (ray(alpha, q, r0, middle-r0)[2] < log_edge) == increasing:
                    lower = middle
                else:
                    upper = middle
            return (lower + upper)/2
    return None


def patch_check():
    # A finite equatorial patch has θ in [θ0-δθ,θ0+δθ] and width Δψ
    # in the frozen spiral label. Φ, mass and the Alfvén cap flux depend
    # only on its solid angle. The two slanted spiral sides each move
    # a nonzero volume and carry opposite signs.
    lo, hi = mp.pi/2-mp.mpf(".002"), mp.pi/2+mp.mpf(".002")
    psi_width = mp.mpf(".004")
    angle = psi_width*(mp.cos(lo)-mp.cos(hi))
    left, right, dt = mp.mpf(".50")*AU, mp.mpf("1.10")*AU, mp.mpf(30)
    dr = U*dt
    volume = lambda l, r: angle*(r-l)*(r*r+r*l+l*l)/3
    changed = volume(left+dr, right+dr)-volume(left, right)
    alpha, area = stage12_scales(mp.pi/2, 1)
    left_cap = -angle*parcel(alpha, area, left, dt)[-1]
    right_cap = angle*parcel(alpha, area, right, dt)[-1]
    # Twelve-point Gauss-Legendre integrates the temporal polynomials
    # exactly. Over |θ-π/2|≤0.002 the omitted trigonometric terms are
    # below the arithmetic comparisons at both test precisions.
    nodes, weights = mp.gauss_quadrature(12, "legendre")
    def integrate(f, lower, upper):
        width = (upper-lower)/2
        midpoint = (upper+lower)/2
        return width*mp.fsum(weight*f(midpoint+width*node) for node, weight in zip(nodes, weights))
    # Integrate U·n dA = ±Ω r² sinθ dr dθ separately on each side.
    def side(sign):
        return (sign * mp.mpf(OMEGA) * integrate(mp.sin, lo, hi)
                * integrate(lambda t: volume(left+U*t, right+U*t)/angle, 0, dt))
    sides = side(-1), side(1)
    if any(value == 0 for value in sides):
        raise AssertionError("spiral-side fixture has no sweep signal")
    residual = abs(changed-sum((left_cap, right_cap, *sides)))/abs(changed)
    if residual > mp.mpf("1e-40"):
        raise AssertionError("finite-patch geometric conservation failed")
    # Compare the signed Alfvén volume through the outward radial cap
    # with an angular integral of r² v_A b_r at each moving-cap epoch.
    alfven_exact = angle*parcel(alpha, area, right, dt)[-2]
    def alfven_flux(time, theta):
        r = right+U*time
        local_alpha, local_area = stage12_scales(theta, 1)
        metric = mp.sqrt(1+(local_alpha*r)**2)
        return r*r*(local_area*metric/r)/metric*mp.sin(theta)*psi_width
    alfven_direct = integrate(lambda t: integrate(lambda theta: alfven_flux(t, theta),
                              lo, hi), 0, dt)
    if abs(alfven_direct/alfven_exact-1) > mp.mpf("1e-40"):
        raise AssertionError("finite-patch Alfvén cap integral failed")
    return {"volume_change_m3": float(changed), "radial_sweeps_m3": [float(left_cap), float(right_cap)],
            "spiral_sweeps_m3": [float(s) for s in sides], "relative_volume_residual": float(residual),
            "outward_alfven_sweep_m3": float(alfven_exact)}


def wkb_check(digits):
    with mp.workdps(digits):
        # The short integration catches cancellation. Colatitudes include
        # the rotation axis, where strain vanishes and the radial cap
        # formulas remain regular. Compare each nonzero physical increment
        # on its own scale, in the tuple's declared units.
        worst = mp.mpf(0)
        for theta in (mp.mpf(0), mp.pi/2-mp.mpf(".002"), mp.pi/2):
            for polarity in (1, -1):
                alpha, area = stage12_scales(theta, polarity)
                for dt in (mp.mpf("0.001"), mp.mpf(30), mp.mpf(7200)):
                    r0 = mp.mpf("0.80") * AU
                    dr = U*dt
                    r1 = r0 + dr
                    strain = lambda r: U*alpha**2*r/(1+(alpha*r)**2)
                    gradient = lambda r: -area/(r*r*(1+(alpha*r)**2))
                    direct = lambda f: mp.quad(lambda z: f(r0+z*dr)*dr, [0, 1])
                    expected = parcel(alpha, area, r0, dt)
                    checks = [direct(f) for f in (lambda r: 2/r, lambda r: strain(r)/U,
                              lambda r: gradient(r)/U, lambda r: area*r/U, lambda r: r*r)]
                    for branch in (1, -1):
                        q = branch*area/U
                        ray_clock = lambda r: 1/(U*(1+q/r))
                        ray_expected = ray(alpha, q, r0, dr)
                        ray_checks = [direct(f) for f in (
                            ray_clock, lambda r: -mp.mpf(OMEGA)*q/r*ray_clock(r),
                            lambda r: (-strain(r)-branch*gradient(r))*ray_clock(r),
                            lambda r: -U/r*ray_clock(r),
                            lambda r: U*q/r*ray_clock(r))]
                        # Face inversion follows a moving radial label; no
                        # Eulerian wind term belongs in the label increment.
                        face = (r0+q)*mp.expm1(ray_expected[-1]/q)
                        worst = max(worst, abs(face/dr-1))
                        for actual, target in zip(ray_checks, ray_expected):
                            worst = max(worst, abs(actual/target-1))
                    for actual, target in zip(checks, expected):
                        worst = max(worst, abs(actual/target-1) if target else abs(actual))

        # A positive q produces a k turning point inside the covered domain.
        # Check the first root of a level re-crossed after the turn.
        alpha, area = stage12_scales(mp.pi/2, 1)
        q = area/U
        turning = mp.root(q/alpha**2, 3)
        start, end = turning*mp.mpf(".8"), turning*mp.mpf("1.25")
        peak = ray(alpha, q, start, turning-start)[2]
        edge = (peak+max(mp.mpf(0), ray(alpha, q, start, end-start)[2]))/2
        first = edge_radius(alpha, q, start, end, edge)
        if first is None or not peak > edge > 0 or not start < first < turning < end:
            raise AssertionError("first k-edge crossing lost at turning point")
        if edge_radius(alpha, q, start, end, 2*peak) is not None:
            raise AssertionError("unreachable k-edge accepted")
        worst = max(worst, abs(ray(alpha, q, start, first-start)[2]/edge-1))
        if worst > mp.mpf("1e-40"):
            raise AssertionError(f"{digits}-digit Stage 12 ray/parcel error: {worst}")
        return {"digits": digits, "maximum_relative_error": float(worst),
                "turning_radius_m": float(turning), "first_edge_radius_m": float(first),
                "finite_patch": patch_check()}


def frame_witness():
    # Outward polarity at 0.80 AU. A pathwise 10 s Galilean deadline
    # is shifted when only one operator uses the Lorentz trajectory clock.
    # The local dt_pl/dt_HCI uses U·v = U b_r v μ in SI.
    r = .8*AU
    b_r = 1/math.hypot(1., float(OMEGA)*r/U)
    kinetic = 1e6*float(CHARGE)/(float(MASS)*C*C)
    speed = C*math.sqrt(kinetic*(2+kinetic))/(1+kinetic)
    inverse_gamma = math.sqrt(1-(U/C)**2)
    shifts = {}
    for pitch in (.8, -.8):
        clock = inverse_gamma/(1+U*b_r*speed*pitch/(C*C))
        shifts[str(pitch)] = {"rate_fraction_delta": clock-1,
                              "deadline_delta_s": 10*(1/clock-1)}
    if not (shifts["0.8"]["deadline_delta_s"] > .0003
            and shifts["-0.8"]["deadline_delta_s"] < -.0003):
        raise AssertionError("mixed-clock control does not separate both streaming signs")
    return shifts


def deck_sizing():
    # H=|dX/da|>=1 for every Stage 12 latitude. This label certificate
    # bounds all collision histories, including acceleration, by c+U.
    # A separate guard witness fits the initial-speed certificate but
    # fails the reach bound required by the full permitted phase space.
    duration = 120
    clearance = .29
    universal_reach = (C+U)*duration/AU
    kinetic = 1e6*float(CHARGE)/(float(MASS)*C*C)
    initial_reach = C*math.sqrt(kinetic*(2+kinetic))/(1+kinetic)*duration/AU
    if not initial_reach < .05 < universal_reach < clearance:
        raise AssertionError("cap witnesses do not separate the two reach bounds")
    # Restrict wave numbers using the proton inertial length d_i and the
    # thermal gyroradius ρ_i. In this zero-alpha case, d_i=v_A/Ω_p
    # follows directly from ρ=n_i m_p. Keep the Hall split separate
    # from the numerical refinement budget.
    with mp.workdps(55):
        alpha, area = stage12_scales(mp.pi/2, 1)
        inner = radius(mp.mpf(".50")*AU, 0)
        outer = radius(mp.mpf("1.10")*AU, duration)
        mass, charge, mu0 = (mp.mpf(value) for value in (MASS, CHARGE, MU0))
        hot = mp.mpf("120000")*(AU/outer)**(mp.mpf(4)/3)
        density = 6000000*(AU/outer)**2
        proton_cyclotron = charge*area*mp.sqrt(mu0*density*mass)*mp.sqrt(1+(alpha*outer)**2)/(mass*outer)
        k_max = mp.mpf("7.5e-7")
        kd = float(k_max*mp.sqrt(mass/(mu0*density*charge**2)))
        krho = float(k_max*mp.sqrt(2*mp.mpf(BOLTZMANN)*hot/mass)/proton_cyclotron)
        alfven_fraction = float(area*mp.sqrt(1+(alpha*inner)**2)/(inner*C))
    return {"maximum_label_reach_au": universal_reach, "clearance_au": clearance,
            "remaining_clearance_au": clearance-universal_reach,
            "initial_only_reach_au": initial_reach, "cap_guard_clearance_au": .05,
            "provider_cap_drift_au": U*duration/AU, "equatorial_k_d_i_max": kd,
            "equatorial_k_rho_i_max": krho, "equatorial_v_A_over_c_max": alfven_fraction}


def mesh_check():
    # Native particles are encoded by segment and a linear fraction
    # f=(a-a_j)/(a_{j+1}-a_j) of radial label. The resulting chord lives
    # off the smooth spiral by O(Δa²), independently of temporal error.
    # Evaluate at the exact endpoint epoch in this geometry-only test.
    anchor = .80*AU
    omega = float(OMEGA)
    time = 30
    def position(label):
        r = label+U*time
        phi = -omega*(label-anchor)/U
        return (r*math.cos(phi), r*math.sin(phi))

    errors = []
    for width in (.02, .01, .005, .0025):
        left, right = anchor-width*AU/2, anchor+width*AU/2
        fraction = (anchor-left)/(right-left)
        decoded = left+fraction*(right-left)
        if abs(decoded-anchor) > math.ldexp(1., math.frexp(anchor)[1]-53):
            raise AssertionError("segment-fraction label round trip failed")
        chord = [(1-fraction)*x+fraction*y for x, y in zip(position(left), position(right))]
        errors.append(math.dist(chord, position(anchor)))
    orders = [math.log2(a/b) for a, b in zip(errors, errors[1:])]
    if not all(1.99 < order < 2.01 for order in orders):
        raise AssertionError("spiral chord error lost second-order mesh convergence")
    return {"mesh_label_width_au": [.02, .01, .005, .0025],
            "midpoint_chord_error_m": errors, "orders": orders}


def material_check():
    """Verify the candidate midpoint rule and two first-order controls."""
    alpha = float(OMEGA)/U
    duration = 4*3600
    vscale = float(CHARGE)*1e5/(float(MASS)*C*C)
    # Use p/(mc) and a/AU to keep the three ODE variables well scaled.
    start = (.8, -.2, math.log(math.sqrt(vscale*(2+vscale))))

    def speed(log_p):
        p = math.exp(log_p)
        return C*p/math.hypot(1., p)

    def background(label, time):
        r = AU*label + U*time
        metric = math.hypot(1., alpha*r)
        divergence = 2*U/r
        strain = U/r*(1-1/metric**2)
        focusing = (-2/r+alpha**2*r/metric**2)/metric
        return metric, divergence, strain, focusing

    def local(state, coefficients):
        mu, log_p = state
        _, div, strain, focusing = coefficients
        # Full gyrotropic focusing and cooling in the local plasma frame.
        # dμ/dt and d ln(p)/dt both have units 1/s.
        return ((1-mu*mu)/2*(-speed(log_p)*focusing+mu*(div-3*strain)),
                -((1-mu*mu)*div+(3*mu*mu-1)*strain)/2)

    def rhs(time, state):
        label, mu, log_p = state
        coefficients = background(label, time)
        return (speed(log_p)*mu/(AU*coefficients[0]), *local((mu, log_p), coefficients))

    coarse = solve_ivp(rhs, (0, duration), start, method="DOP853", rtol=3e-13, atol=3e-15)
    fine = solve_ivp(rhs, (0, duration), start, method="DOP853", rtol=3e-14, atol=3e-16)
    if not coarse.success or not fine.success:
        raise AssertionError("time-dependent material reference did not finish")
    truth = fine.y[:, -1]
    oracle_change = max(abs(truth-coarse.y[:, -1]))

    def candidate(steps, control, subdivisions):
        label, mu, log_p = start
        window = duration/steps
        h = window/subdivisions
        for i in range(steps):
            # Every substep reads the half-step midpoint epoch, even when a
            # step controller subdivides the half. The spatial predictor is
            # recomputed from the current label and phase at each substep.
            epoch = window*(i if control == "start-time" else i+.5)
            for _ in range(subdivisions):
                label_mid = label + .5*h*speed(log_p)*mu/(AU*background(label, epoch)[0])
                coefficients = background(label if control == "start-label" else label_mid, epoch)
                stream_start = speed(log_p)*mu
                # Two deterministic midpoint half-advances use the same
                # coefficients. Any raw overshoot fails this smooth fixture.
                for _ in range(2):
                    dmu, dp = local((mu, log_p), coefficients)
                    mu_mid, p_mid = mu+h*dmu/4, log_p+h*dp/4
                    dmu, dp = local((mu_mid, p_mid), coefficients)
                    mu, log_p = mu+h*dmu/2, log_p+h*dp/2
                    if abs(mu_mid) > 1 or abs(mu) > 1:
                        raise AssertionError("candidate material step overshot pitch")
                metric = coefficients[0]
                if control == "end-metric":
                    metric = background(label_mid, window*(i+1))[0]
                label += h*(stream_start+speed(log_p)*mu)/(2*AU*metric)
        return [abs(x-y) for x, y in zip((label, mu, log_p), truth)]

    checks = {}
    for control, subdivisions in (("midpoint", 1), ("midpoint", 4),
                                  ("start-time", 1), ("start-label", 1), ("end-metric", 1)):
        rows = [candidate(n, control, subdivisions) for n in (32, 64, 128, 256)]
        orders = [math.log2(x/y) for x, y in zip(rows[-2], rows[-1])]
        desired = 2 if control == "midpoint" else 1
        # The end-metric control changes the label equation directly.
        # Pitch and momentum only see its secondary feedback via position.
        scored = 1 if control == "end-metric" else len(orders)
        if not all(abs(order-desired) < .15 for order in orders[:scored]):
            raise AssertionError(f"{control} material order {orders}")
        if not oracle_change < min(rows[-1][:scored])/100:
            raise AssertionError("material reference withholds an unresolved error")
        key = control if subdivisions == 1 else f"{control}-{subdivisions}-substeps"
        checks[key] = {"last_orders_label_pitch_log_momentum": orders,
                       "last_absolute_errors": rows[-1]}
    return {"oracle_precision_change": float(oracle_change), "schemes": checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write a new JSON sizing receipt")
    args = parser.parse_args()
    with mp.workdps(55):
        for edge in (mp.mpf(".30"), mp.mpf("1.20")):
            r = edge*AU
            radius(r, 0)
            exterior = r + (-1 if edge < 1 else 1)*mp.mpf("1e-20")
            try:
                radius(exterior, 0)
            except ValueError:
                continue
            raise AssertionError("canonical radius accepted a truly exterior query")

    references = [wkb_check(digits) for digits in (55, 75)]
    for name in ("turning_radius_m", "first_edge_radius_m", "finite_patch"):
        data = [item[name] for item in references]
        if name == "finite_patch":
            data = [{field: value for field, value in patch.items() if field != "relative_volume_residual"}
                    for patch in data]
        if data[0] != data[1]:
            raise AssertionError(f"{name} differs between the two precision levels")
    result = {
        "scope": "independent A6 reference sizing",
        "status": "PASS",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "libraries": {"mpmath": mp.__version__, "scipy": scipy.__version__},
        "wkb": references,
        "material": material_check(),
        "endpoint_mesh": mesh_check(),
        "outward_field_mixed_clock_control": frame_witness(),
        "deck_sizing": deck_sizing(),
    }
    payload = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.output:
        with args.output.open("x") as stream:
            stream.write(payload)
    print(payload, end="")
    print("PASS A6 Stage 12 independent reference sizing")


if __name__ == "__main__":
    main()
