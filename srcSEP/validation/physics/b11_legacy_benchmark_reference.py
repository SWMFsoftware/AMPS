#!/usr/bin/env python3
"""Independent host-time kinetic reference for the stationary B11 proton slab."""

import argparse
import hashlib
import json
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "b11_legacy_benchmark_fixture.json"
RECEIPT = HERE / "b11_legacy_benchmark_reference.json"
PILOT = HERE / "b11_b9_archive_anchor.json"
DEPENDENCIES = (FIXTURE, HERE / "b6_legacy_fixture.json",
                HERE / "b6_legacy_slab_fixture.json", HERE / "b6_legacy_closure_candidate.json",
                HERE / "b8_legacy_rates_reference.json", PILOT,
                HERE / "b9_feedback_preflight.py", Path(__file__).resolve())
SOURCE_CASES = ("identity", "initial-power", "reflecting-diffusion", "clock-equilibrium",
                "spectral-interface", "bounded-history", "flux-onset")


@dataclass(frozen=True)
class Deck:
    c: float
    mass: float
    charge: float
    field: float
    rho: float
    volume: float
    alfven: float
    gamma_a: float
    band: tuple
    bend: float

    @property
    def omega(self):
        return self.charge * self.field / self.mass


def read_contract():
    fixture, base, slab = (json.loads(path.read_text()) for path in DEPENDENCIES[:3])
    mass = float(slab["physical_proton"]["mass_kg"])
    cell = base["cell"]
    rho = float(cell["number_density_per_m3"]) * mass
    field = float(cell["field_t"])
    c = float(base["constants_si"]["c_m_per_s"])
    alfven = field / math.sqrt(float(base["constants_si"]["mu0_h_per_m"]) * rho)
    return fixture, Deck(c, mass, float(slab["physical_proton"]["charge_c"]), field,
                         rho, float(cell["volume_m3"]), alfven,
                         1/math.sqrt(1-(alfven/c)**2), tuple(map(float, slab["band_per_m"])),
                         float(slab["bendover_m"]))


def shape(deck, k):
    return (1+(deck.bend*k)**2)**(-5/6)


def grid(deck, n_bins, order):
    # Full-width native log cells around k=1e-8,...,1e-2. Subdivide each
    # original cell for the fine reference, so E_B rebins by exact summation.
    refinement, remainder = divmod(n_bins, 128)
    if remainder or refinement < 1:
        raise ValueError("the wave grid must refine the 128-bin grid")
    edges = 1e-8*np.exp((np.arange(n_bins+1)/refinement-0.5)*np.log(1e6)/127)
    cuts = np.clip(edges, *deck.band)
    z, w = np.polynomial.legendre.leggauss(order)
    half = np.diff(cuts)/2
    integrals = half*(shape(deck, (cuts[1:]+cuts[:-1])[:, None]/2+half[:, None]*z) @ w)
    return edges, integrals


def initial_power(deck, fixture):
    """Evaluate two quadratures of the same weak-form onset integral.

    k has units m^-1, v in m/s. Each route integrates a normalized shell over
    v' and both pitch hemispheres, including the 1/gamma_A wave clock.
    The bump vanishes at the two speed endpoints and the inner integration
    starts at the exact speed-dependent resonance threshold. The two
    integrands share the kinetic law and normalization. The separately
    implemented B6 calculation is the independent normalization anchor.
    """
    edges, integrals = grid(deck, 128, 48)
    v0 = fixture["wave_frame_speed_m_per_s"]
    width = fixture["speed_half_width_m_per_s"]
    eps = fixture["anisotropy"]
    seed = fixture["initial_magnetic_j"]

    def bump(x):
        return math.exp(-1/(1-x*x)) if abs(x) < 1 else 0.0

    norm = 4*math.pi*width*quad(lambda x: (v0+width*x)**2*bump(x), -1, 1,
                                 epsabs=1e-4, epsrel=1e-12)[0]
    z, w = np.polynomial.legendre.leggauss(40)

    def integrate(lower, upper, f):
        if upper <= lower:
            return 0.0
        half = (upper-lower)/2
        return half*np.dot(w, f((upper+lower)/2+half*z))

    def root(k):
        p_over_m = deck.gamma_a*deck.omega/k
        return (p_over_m/math.hypot(1, p_over_m/deck.c)-v0)/width

    fractions = integrals/integrals.sum()
    result = []
    for j in np.flatnonzero(integrals):
        lo, hi = max(edges[j], deck.band[0]), min(edges[j+1], deck.band[1])

        def speed_integral(by_pitch):
            def kernel(x):
                v = v0+width*x
                gp = 1/math.sqrt(1-(v/deck.c)**2)
                resonance = deck.gamma_a*deck.omega/(gp*v)
                if by_pitch:
                    # Each pitch side sees W_h(k)=E_B*S(k)/(V∫S dk).
                    # μ, k are related by k=resonance/|μ|. Integrating
                    # the kinetic moment of the two currents gives J/s.
                    lo_mu, hi_mu = resonance/hi, min(1, resonance/lo)
                    d = integrate(lo_mu, hi_mu, lambda u: (1-u*u) *
                                  (resonance/u)*shape(deck, resonance/u))
                    coeff = (math.pi*deck.omega/(2*gp*deck.rho*deck.alfven**2)
                             /deck.gamma_a**2)
                    return 2*math.pi*v*v*bump(x)*eps/norm * coeff * d * (
                        deck.gamma_a*deck.alfven*gp*deck.mass*v)
                d = integrate(max(lo, resonance), hi,
                              lambda k: shape(deck, k)*(1-(resonance/k)**2)*resonance/k)
                return v**3*bump(x)*d*eps/norm*(math.pi**2*deck.charge*deck.field/
                                                  (deck.gamma_a*deck.rho*deck.alfven))
            lower = max(-1., root(hi))
            cut = root(lo)
            points = [cut] if lower < cut < 1 else None
            return 0.0 if lower >= 1 else width*quad(
                kernel, lower, 1, points=points, epsabs=1e-22, epsrel=2e-11)[0]

        k_route = seed/integrals.sum()*speed_integral(False)
        pitch_route = seed/integrals.sum()*speed_integral(True)
        result.append({"bin": int(j), "fraction": float(fractions[j]),
                       "k_j_per_s": float(k_route), "pitch_j_per_s": float(pitch_route)})
    return result


def currents(value, width, clock, left, right, conductance):
    """Conservative J=-D′∂μF with F=aH and count=H Δμ [m^-3]."""
    f = value*clock/width
    return conductance*(f[left]-f[right])


def resistance(dl, dr, diffusion_left, diffusion_right):
    """Harmonic two-sided face conductance. A nontransmitting side is a wall."""
    left = np.full_like(diffusion_left, np.inf)
    right = np.full_like(diffusion_right, np.inf)
    np.divide(dl, diffusion_left, out=left, where=diffusion_left > 0)
    np.divide(dr, diffusion_right, out=right, where=diffusion_right > 0)
    return 1/(left+right)


def solve(deck, fixture, *, resolved, frozen, epsilon, wave_bins=128, speed_nodes=24,
          pitch_width=0.04, spectral_order=24, rtol=1e-8, duration=None, split=False,
          density=None, branch=1, pitch_grid=None, subdivisions=1, host_step=None,
          method="DOP853"):
    """Advance a conservative nodal pitch discretization in host time.

    Each supported interval includes its wall nodes. A finite-volume count
    H_i Δμ_i resides on the dual interval around node μ_i. There is no
    outward wall flux. The inward link covers the entire wall-to-neighbor
    distance in the weak energy integral. For a link of length h,
    J = D'(midpoint) (a_i H_i - a_{i+1} H_{i+1})/h, and its bin receives
    -V gamma_A v_A p' h J/2 magnetic J/s. The particle incidences telescope
    to exactly the same first moment. Mesh breakpoints can be fixed at the
    finest spectral grid independently of the wave owner being evaluated.
    """
    axes_edges, integrals = grid(deck, wave_bins, spectral_order)
    mesh_edges, _ = grid(deck, pitch_grid or wave_bins, spectral_order)
    if duration is None:
        duration = fixture["reference_duration_s"]
    if density is None:
        density = fixture["reference_density_per_m3"]
    seed_j = fixture["initial_magnetic_j"]
    seed = seed_j*integrals/integrals.sum() if resolved else np.array([seed_j])
    size = len(seed)
    if split:
        seed = np.tile(seed/2, 2)
    if host_step is None:
        z, qw = np.polynomial.legendre.leggauss(speed_nodes)
    else:
        # Native diagnostic uses 16 equally spaced speed panels and holds
        # each host interval's waves fixed in the particle generator.
        z = (2*np.arange(speed_nodes)+1)/speed_nodes-1
        qw = np.ones(speed_nodes)
    speeds = fixture["wave_frame_speed_m_per_s"]+fixture["speed_half_width_m_per_s"]*z
    counts = qw*speeds**2*np.exp(-1/(1-z*z))
    counts *= density/counts.sum()
    width, clocks, initial, moment, velocity = [], [], [], [], []
    left, right, bins, conductance, work = [], [], [], [], []
    groups = []
    pitch_digest = hashlib.sha256()
    passive = 0.
    passive_streaming = 0.
    initial_count_quadrature_error = 0.
    for v, weight in zip(speeds, counts):
        gp = 1/math.sqrt(1-(v/deck.c)**2)
        p = gp*deck.mass*v
        a_res = deck.gamma_a*deck.omega/(gp*v)
        lo = a_res/deck.band[1]
        hi = min(1., a_res/deck.band[0])
        u = deck.alfven*v/deck.c**2
        limits = ((-1., -hi), (-lo, lo), (hi, 1.)) if lo < hi else ((-1., 1.),)
        for a, b in limits:
            passive += weight*deck.gamma_a/2*poly_integral(a, b, epsilon, u)
            passive_streaming += weight*deck.gamma_a/2*branch*(
                deck.alfven*(b-a)+(v+epsilon*deck.alfven)*(b*b-a*a)/2+
                epsilon*v*(b**3-a**3)/3)
        if lo >= hi:
            continue
        breaks = a_res/mesh_edges
        cuts = np.r_[lo, np.sort(breaks[(breaks > lo) & (breaks < hi)]), hi]
        positive = np.r_[np.concatenate([
            np.linspace(a, b, subdivisions*math.ceil((b-a)/pitch_width)+1)[:-1]
            for a, b in zip(cuts[:-1], cuts[1:])]), hi]
        for side, mu in enumerate((-positive[::-1], positive)):
            pitch_digest.update(mu.astype("<f8").tobytes())
            h = np.diff(mu)
            dual = (np.r_[0., h]+np.r_[h, 0.])/2
            n = len(width)
            groups.append((n, n+len(mu)))
            a = 1/(deck.gamma_a*(1+u*mu))
            width.extend(dual)
            clocks.extend(a)
            # Trapezoidal quadrature at the walls preserves the exactly
            # linear initial F when it is reconstructed as a_i H_i.
            initial.extend(weight*dual*(1+epsilon*mu)/(2*a))
            # The only nonconstant curvature of H is its ε u μ² term.
            # The signed trapezoid remainder on an interval h is ε u h³/6.
            initial_count_quadrature_error += weight*deck.gamma_a*epsilon*u*np.sum(h**3)/12
            momentum_factor = deck.volume*deck.gamma_a*deck.alfven*p
            moment.extend(momentum_factor*mu)
            velocity.extend(branch*(v*mu+deck.alfven)/(1+u*mu))
            index = np.arange(len(h))
            left.extend(n+index)
            right.extend(n+index+1)
            mid = (mu[:-1]+mu[1:])/2
            k = a_res/abs(mid)
            j = np.searchsorted(axes_edges, k, side="right")-1
            normalization = integrals[j] if resolved else integrals.sum()
            bins.extend((j if resolved else np.zeros_like(j))+(side*size if split else 0))
            conductance.extend(math.pi*deck.omega/(2*gp*deck.rho*deck.alfven**2)*
                               (1-mid*mid)*k*shape(deck, k)/
                               (deck.volume*deck.gamma_a**2*normalization*h)*(2 if split else 1))
            work.extend(-momentum_factor*h/2)
    left, right, bins = (np.asarray(i, dtype=int) for i in (left, right, bins))
    width, clock, initial, moment, velocity, conductance, work = map(
        np.asarray, (width, clocks, initial, moment, velocity, conductance, work))
    n = len(initial)
    # F_i = (a_i H_i(0)) y_i in the relative count variable y_i. A
    # link contributes to just the two incident nodes and its owner bin.
    phase_scale = initial*clock/width

    def rates(state, wave):
        if np.any(wave < 0):
            raise ValueError("a trial reference stage fell outside the wave-resource domain")
        flow = currents(state[:n]*initial, width, clock, left, right, conductance*wave[bins])
        dn = np.bincount(right, flow, minlength=n)-np.bincount(left, flow, minlength=n)
        payment = np.bincount(bins, work*flow, minlength=len(seed))
        return dn/initial, payment

    y0 = np.r_[np.ones(n), seed, 0.]
    first, first_payment = rates(y0, seed)
    result = {"initial_power_j_per_s": float(-(moment*initial) @ first/2),
              "initial_power_by_bin_j_per_s": first_payment.tolist(),
              "pitch_nodes": n, "pitch_mesh_sha256": pitch_digest.hexdigest()}
    if duration == 0:
        return result

    def advance(location, state, last, times, held_wave):
        def rhs(_, value):
            dn, payment = rates(value, value[n:n+len(seed)] if held_wave is None else held_wave)
            return np.r_[dn, np.zeros_like(seed) if frozen else payment, payment.sum() if frozen else 0.]

        options = {}
        if method == "BDF":
            # Differentiate J = κ W_j (F_l-F_r) exactly. Using its sparse
            # incidence avoids a time step set by the narrowest cut cell
            # and avoids a dense finite-difference Jacobian. The BDF
            # propagation uses the same physical current and work ledger.
            wave_rows = np.full_like(bins, n+len(seed)) if frozen else n+bins
            row = np.r_[left, left, right, right, wave_rows, wave_rows]
            column = np.r_[left, right, left, right, left, right]
            if held_wave is None:
                row = np.r_[row, left, right, wave_rows]
                column = np.r_[column, n+bins, n+bins, n+bins]

            def jacobian(_, value):
                wave = value[n:n+len(seed)] if held_wave is None else held_wave
                rate = conductance*wave[bins]
                a = rate*phase_scale[left]
                b = -rate*phase_scale[right]
                values = np.r_[-a/initial[left], -b/initial[left],
                                a/initial[right], b/initial[right], work*a, work*b]
                if held_wave is None:
                    q = conductance*(phase_scale[left]*value[left]-phase_scale[right]*value[right])
                    values = np.r_[values, -q/initial[left], q/initial[right], work*q]
                return coo_matrix((values, (row, column)), shape=(len(state), len(state))).tocsc()

            options["jac"] = jacobian
        run = solve_ivp(rhs, (location, last), state, t_eval=times, method=method,
                        rtol=rtol, atol=rtol*0.002, **options)
        if not run.success or not np.isfinite(run.y).all():
            raise RuntimeError("independent B11 integrator failed: "+run.message)
        return run.y, run.nfev

    if host_step is None or frozen:
        t_eval = np.linspace(0, duration, 4)
        states, calls = advance(0, y0, duration, t_eval, seed if frozen else None)
    else:
        t_eval = np.r_[np.arange(0., duration, host_step), duration]
        trajectory = [y0]
        calls = 0
        for a, b in zip(t_eval[:-1], t_eval[1:]):
            last = trajectory[-1]
            advanced, nfev = advance(a, last, b, [b], last[n:n+len(seed)])
            trajectory.append(advanced[:, -1])
            calls += nfev
        states = np.column_stack(trajectory)

    wave = states[n:n+len(seed)]
    delta = (states[:n]-1)*initial[:, None]
    work_j = moment @ delta
    energy = work_j+2*((wave-seed[:, None]).sum(axis=0)+states[-1])
    residual = float(np.max(abs(energy)))
    mass_residual = max(np.max(abs(delta[a:b].sum(axis=0))) for a, b in groups)
    if (np.min(states[:n]) < 0 or np.min(wave) < 0 or (wave[seed == 0] != 0).any()
            or residual > 1e-10 or mass_residual > 1e-10):
        raise ValueError(f"lost positivity, structural zero or invariant ({residual}, {mass_residual}, "
                         f"min count ratio {states[:n].min()}, min wave {wave.min()})")
    result.update(time_s=t_eval.tolist(), work_j=work_j.tolist(),
                  absolute_streaming_per_m2_s=((velocity*initial) @ states[:n]+passive_streaming).tolist(),
                  magnetic_change_j=(wave-seed[:, None]).sum(axis=0).tolist(),
                  holding_j=(-2*states[-1]).tolist(), energy_residual_j=residual,
                  connected_count_residual_per_m3=float(mass_residual),
                  nonresonant_count_per_m3=passive, initial_count_per_m3=passive+initial.sum(),
                  initial_count_quadrature_error_per_m3=float(initial_count_quadrature_error),
                  minimum_supported_seed_remaining=float(np.min(wave[seed > 0]/seed[seed > 0, None])),
                  rhs_calls=calls)
    combined = wave[:size]+wave[size:] if split else wave
    result["magnetic_bins_j"] = (combined[:, -1].reshape(128, -1).sum(axis=1)
                                 if resolved else combined[:, -1]).tolist()
    if split:
        result["max_harmonic_imbalance"] = float(np.max(
            abs(wave[:size][seed[:size] > 0]-wave[size:][seed[:size] > 0])/
            combined[seed[:size] > 0]))
    return result


def poly_integral(a, b, epsilon, u):
    return (b-a)+(epsilon+u)*(b*b-a*a)/2+epsilon*u*(b**3-a**3)/3


def require(condition, message):
    if not condition:
        raise ValueError(message)


def manufactured():
    # A cell-centered reflecting Laplacian on [0,1], D=1/4 s^-1.
    # cos(π μ) has exact continuum decay exp(-D π²t). Compare the
    # frozen matrix exponential with an independent DOP853 advance.
    errors = []
    integration_difference = 0.0
    for n in (16, 32, 64):
        t, diffusion = 0.3, 0.25
        diagonal = np.full(n, -2.)
        diagonal[[0, -1]] = -1
        operator = diffusion*n*n*diags([np.ones(n-1), diagonal, np.ones(n-1)], [-1, 0, 1], format="csr")
        initial = 1+0.2*np.cos(math.pi*(np.arange(n)+0.5)/n)
        expected = 1+(initial-1)*math.exp(-math.pi**2*diffusion*t)
        advanced = expm_multiply(operator*t, initial)
        errors.append(float(np.max(abs(advanced-expected))))
        if n == 16:
            explicit = solve_ivp(lambda _, y: operator @ y, (0, t), initial,
                                 method="DOP853", rtol=1e-12, atol=1e-14)
            integration_difference = float(np.max(abs(advanced-explicit.y[:, -1])))
    require(max(errors[1]/errors[0], errors[2]/errors[1]) < 0.26 and
            integration_difference < 2e-12, "reflecting cosine or independent time-integrator comparison")
    return {"cosine_errors": errors, "independent_integrator_difference": integration_difference}


def identities():
    # F=aH must be constant at an equilibrium even when the host Jacobian
    # varies. Use a deliberately well resolved clock in this manufactured test.
    width = np.array([0.2, 0.3, 0.5])
    a = np.array([0.8, 1., 1.2])
    left, right = np.arange(2), np.arange(1, 3)
    conductance = np.ones(2)
    equilibrium = currents(width/a, width, a, left, right, conductance)
    wrong_clock = currents(width/a, width, np.ones_like(a), left, right, conductance)
    require(np.max(abs(equilibrium)) < 1e-15 and np.max(abs(wrong_clock)) > 0.1,
            "clock-dependent stationary state")
    # Steady current through two half cells, D jumps by 4. Both flux
    # reconstructions must use the same interface value of F.
    dl, dr, d1, d2 = (np.array([v]) for v in (0.25, 0.25, 1., 4.))
    g = resistance(dl, dr, d1, d2)
    wall = resistance(dl, dr, d1, np.zeros_like(d2))
    interface = 2.-g[0]*dl[0]/d1[0]
    require(np.isclose(g[0], 3.2, rtol=0, atol=1e-14) and wall[0] == 0 and
            abs((interface-1.)*d2[0]/dr[0]-g[0]) < 1e-14, "flux continuity across spectral interface")
    return {"clock-equilibrium": {"residual": float(np.max(abs(equilibrium)))},
            "spectral-interface": {"conductance_per_s": float(g[0]), "zero_neighbor": float(wall[0])}}


def identity():
    return {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in DEPENDENCIES}


def compare_receipt(current, frozen):
    """Check numerical contents as well as dependency identities."""
    if isinstance(current, dict):
        return (isinstance(frozen, dict) and current.keys() == frozen.keys()
                and all(compare_receipt(item, frozen[key]) for key, item in current.items()))
    if isinstance(current, list):
        return (isinstance(frozen, list) and len(current) == len(frozen)
                and all(compare_receipt(a, b) for a, b in zip(current, frozen)))
    if isinstance(current, float):
        return isinstance(frozen, (int, float)) and math.isclose(
            current, frozen, rel_tol=2e-8, abs_tol=1e-15)
    return current == frozen


def source():
    fixture, deck = read_contract()
    power = initial_power(deck, fixture)
    b6 = json.loads((HERE / "b6_legacy_closure_candidate.json").read_text())["smooth_shell"]
    b6_rate = float(b6["integrated_rate_per_s"])
    k_total = math.fsum(row["k_j_per_s"] for row in power)
    mu_total = math.fsum(row["pitch_j_per_s"] for row in power)
    seed = fixture["initial_magnetic_j"]
    tol = fixture["power_relative_allowance"]
    require(abs(k_total/seed-b6_rate) <= fixture["b6_quadrature_relative_allowance"]*b6_rate
            and abs(k_total-mu_total) <= tol*k_total,
            "B6 anchor, two initial power routes or normalization")
    resonant = [row["bin"] for row in power if row["k_j_per_s"] > 0]
    first = next(row for row in power if row["bin"] == 28)
    require(resonant == list(range(28, 41)) and
            all(abs(row["k_j_per_s"]-row["pitch_j_per_s"]) <= tol*row["k_j_per_s"]
                for row in power) and first["k_j_per_s"]/(seed*first["fraction"]) >
            fixture["bin_28_sign_allowance_per_s"], "resonant mask or bin power")
    results = {"initial-power": {"k_j_per_s": k_total, "pitch_j_per_s": mu_total,
                                 "b6_rate_per_s": b6_rate, "bins": power},
               "reflecting-diffusion": manufactured(), **identities()}
    short = {}
    for resolved in (False, True):
        for epsilon in (-fixture["anisotropy"], 0., fixture["anisotropy"]):
            controls = {}
            for frozen in (False, True):
                run = solve(deck, fixture, resolved=resolved, frozen=frozen, epsilon=epsilon,
                            duration=40., density=1., speed_nodes=16)
                require(abs(run["initial_count_per_m3"]-run["initial_count_quadrature_error_per_m3"]-
                            deck.gamma_a*(1+epsilon*deck.alfven*
                            expected_speed(fixture, 16)/(3*deck.c**2))) < 1e-13 and
                        run["nonresonant_count_per_m3"] > 0, "full shell normalization")
                if epsilon:
                    require(epsilon*run["work_j"][-1] < 0, "signed initial relaxation")
                else:
                    require(abs(run["work_j"][-1]) < 1e-12, "wave-frame isotropic null")
                controls[str(frozen)] = run["work_j"][-1]
            short[f"{resolved}:{epsilon}"] = controls
    # Time integration check on the actual nonlinear generator, including
    # the wave response rather than only the manufactured scalar diffusion.
    alternatives = [solve(deck, fixture, resolved=True, frozen=False,
                          epsilon=fixture["anisotropy"], duration=40., density=1.,
                          speed_nodes=16, rtol=1e-10, method=algorithm)
                    for algorithm in ("DOP853", "BDF")]
    work_difference = abs(alternatives[0]["work_j"][-1]-alternatives[1]["work_j"][-1])
    wave_difference = max(abs(a-b) for a, b in zip(
        alternatives[0]["magnetic_bins_j"], alternatives[1]["magnetic_bins_j"]))
    require(max(work_difference, wave_difference) < 2e-12,
            "explicit and sparse implicit B11 propagation differ on the nonlinear history")
    results["bounded-history"] = {"work_j": short, "time_integrator_work_difference_j": work_difference,
                                  "time_integrator_wave_difference_j": wave_difference}
    results["flux-onset"] = onset(fixture, deck, power)
    return results


def onset(fixture, deck, power):
    """Score the actual discrete particle generator against the weak integral."""
    expected = math.fsum(row["k_j_per_s"] for row in power)
    data = {}
    for resolved in (False, True):
        for sign in (-1, 1):
            exact = sign*expected
            history = [solve(deck, fixture, resolved=resolved, frozen=False,
                             epsilon=sign*fixture["anisotropy"], duration=0.,
                             density=1., speed_nodes=32, pitch_grid=128, subdivisions=n)
                       for n in (1, 2, 4)]
            relative = [abs(row["initial_power_j_per_s"]/exact-1) for row in history]
            orders = [math.log2(a/b) for a, b in zip(relative, relative[1:])]
            require(min(orders) >= fixture["minimum_onset_order"] and
                    relative[-1] <= fixture["onset_relative_allowance"],
                    "discrete pitch onset fails the spectral integral or mesh order")
            for row in history:
                paid = row["initial_power_by_bin_j_per_s"]
                require(abs(math.fsum(paid)-row["initial_power_j_per_s"]) < abs(exact)*2e-10,
                        "discrete initial particle work and magnetic payment differ")
                if resolved:
                    actual = [j for j, value in enumerate(paid) if sign*value > 0]
                    require(actual == list(range(28, 41)), "discrete pitch onset has wrong support")
            data[f"{resolved}:{sign}"] = {
                "exact_j_per_s": exact, "relative_errors": relative, "orders": orders,
                "mesh_levels": [{key: value for key, value in row.items()
                                 if key != "pitch_mesh_sha256"} for row in history],
            }
    return data


def expected_speed(fixture, n):
    z, w = np.polynomial.legendre.leggauss(n)
    v = fixture["wave_frame_speed_m_per_s"]+fixture["speed_half_width_m_per_s"]*z
    q = w*v*v*np.exp(-1/(1-z*z))
    return q @ v/q.sum()


def extract_b9_archive(path):
    """Keep only the archived B9 reference's two work observables and provenance."""
    raw = path.read_bytes()
    archive = json.loads(raw)
    return {"schema": 1, "archive": str(path), "archive_sha256": hashlib.sha256(raw).hexdigest(),
            "input_sha256": archive["sha256"], "density_per_m3": archive["density_per_m3"],
            "duration_s": archive["duration_s"], "cases": {
                case: [{"pitch_cells_per_side": row["pitch_cells_per_side"],
                        "speed_nodes": row["speed_nodes"],
                        "coupled": row["coupled"]["kinetic_change_j"],
                        "frozen": row["frozen"]["kinetic_change_j"]} for row in rows]
                for case, rows in archive["cases"].items()}}


def compare_b9(history, pitch_check, archive):
    """Compare work in J against the separately discretized B9 continuum pilot.

    The archive co-refines two axes. Sum the two observed B9 refinement
    differences conservatively and add the measured B11 pitch sensitivity
    as a diagnostic comparison envelope. This is a numerical cross-check,
    with no statistical or physical qualification margin.
    """
    result = {}
    for key in ("coupled", "frozen", "contrast"):
        if key == "contrast":
            earlier = [row["coupled"]-row["frozen"] for row in archive]
            values = [row["contrast_j"] for row in (history, pitch_check)]
        else:
            earlier = [row[key] for row in archive]
            values = [row[key]["work_j"][-1] for row in (history, pitch_check)]
        difference = values[0]-earlier[-1]
        allowance = (math.fsum(abs(b-a) for a, b in zip(earlier, earlier[1:]))+
                     abs(values[1]-values[0]))
        require(abs(difference) <= allowance, "B11 and archived B9 differ for "+key)
        result[key] = {"b9_finest_j": earlier[-1], "b11_j": values[0],
                       "difference_j": difference, "comparison_envelope_j": allowance}
    return result


def refined(fixture, deck):
    """Isolate wave discretization with one pitch mesh, then test its sensitivity."""
    axes = fixture["reference_axes"]
    finest = axes["wave_bins"][-1]
    archived = json.loads(PILOT.read_text())
    require(archived["density_per_m3"] == fixture["reference_density_per_m3"] and
            archived["duration_s"] == fixture["reference_duration_s"],
            "B9 archive covers a different physical window")
    power = math.fsum(row["k_j_per_s"] for row in initial_power(deck, fixture))
    records = {}
    for epsilon in (-fixture["anisotropy"], fixture["anisotropy"]):
        @lru_cache(maxsize=None)
        def pair(resolved, wave_bins=128, speed_nodes=32, subdivisions=1, spectral_order=32,
                 rtol=1e-9, split=False, host_step=None):
            pitch_width = axes["pitch_max_width"] if host_step is None else 0.025
            pitch_grid = finest if host_step is None else wave_bins
            controls = {arm: solve(deck, fixture, resolved=resolved, frozen=frozen,
                                   epsilon=epsilon, wave_bins=wave_bins, speed_nodes=speed_nodes,
                                   subdivisions=subdivisions, spectral_order=spectral_order, rtol=rtol,
                                   pitch_width=pitch_width, pitch_grid=pitch_grid, split=split,
                                   host_step=host_step, method="BDF")
                        for arm, frozen in (("coupled", False), ("frozen", True))}
            contrast = controls["coupled"]["work_j"][-1]-controls["frozen"]["work_j"][-1]
            return {"contrast_j": contrast, **controls}

        convergence = {axis: [pair(True, **{parameter: value}) for value in axes[axis]]
                       for axis, parameter in (("speed_nodes", "speed_nodes"),
                                               ("pitch_subdivisions", "subdivisions"),
                                               ("spectral_quadrature_nodes", "spectral_order"),
                                               ("time_relative_tolerance", "rtol"))}
        spectra = {str(n): pair(True, wave_bins=n) for n in axes["wave_bins"]}
        integrated = pair(False)
        coarse, middle, fine = spectra.values()
        common = [integrated, coarse, middle, fine]
        hashes = {row["coupled"]["pitch_mesh_sha256"] for row in common}
        require(len(hashes) == 1 and all(row["frozen"]["pitch_mesh_sha256"] in hashes
                                         for row in common), "wave resolutions used different pitch meshes")
        initial = [row["coupled"]["initial_power_j_per_s"] for row in common]
        expected = math.copysign(power*fixture["reference_density_per_m3"], epsilon)
        require(all(abs(value/expected-1) < 1e-3 for value in initial) and
                (max(initial)-min(initial))/abs(expected) < 1e-10,
                "wave grids do not share the corrected initial flux")
        resolved_gap = coarse["contrast_j"]-fine["contrast_j"]
        require(abs(fine["contrast_j"]-middle["contrast_j"]) <
                abs(middle["contrast_j"]-coarse["contrast_j"]),
                "128/256/512 feedback contrasts do not contract on the common mesh")
        pitch_fine = pair(True, wave_bins=finest, subdivisions=2)
        pitch_coarse = pair(True, subdivisions=2)
        pitch_integrated = pair(False, subdivisions=2)
        resolved_pitch_delta = pitch_coarse["contrast_j"]-pitch_fine["contrast_j"]-resolved_gap
        storage_pitch_delta = (pitch_integrated["contrast_j"]-pitch_fine["contrast_j"]-
                               (integrated["contrast_j"]-fine["contrast_j"]))
        # Demand a grid effect that is larger than the measured pitch
        # sensitivity of that same difference. Both paths actually evolve
        # the spectrum at 250 m^-3 through the full 2400 s window.
        require(abs(resolved_gap) > abs(resolved_pitch_delta) and
                abs(integrated["contrast_j"]-fine["contrast_j"]) > abs(storage_pitch_delta),
                "pitch sensitivity masks the storage comparison")
        split = pair(True, wave_bins=finest, split=True)
        sign = "growth" if epsilon > 0 else "damping"
        cross_check = {mode: compare_b9(row, pitch, archived["cases"][f"{mode}-{sign}"])
                       for mode, row, pitch in (("integrated", integrated, pitch_integrated),
                                                ("resolved", coarse, pitch_coarse))}
        matched = {mode: pair(mode == "resolved", speed_nodes=16,
                              host_step=fixture["weekly_preflight"]["host_step_s"])
                   for mode in ("integrated", "resolved")}
        records[str(epsilon)] = {"axes": convergence, "equal_harmonic_by_wave_bins": spectra,
             "common_pitch_mesh_sha256": next(iter(hashes)), "common_initial_power_j_per_s": initial,
             "integrated": integrated, "split_harmonics": split, "b9_cross_check": cross_check,
             "matched_native_mesh": matched,
             "integrated_minus_fine_contrast_j": integrated["contrast_j"]-fine["contrast_j"],
             "resolved_minus_fine_contrast_j": resolved_gap,
             "resolved_gap_pitch_sensitivity_j": resolved_pitch_delta,
             "integrated_gap_pitch_sensitivity_j": storage_pitch_delta,
             "split_minus_equal_fine_contrast_j": split["contrast_j"]-fine["contrast_j"],
             "harmonic_comparison_scope": "near-symmetric shell, no discriminating harmonic control",
             "last_level_delta_j": {axis: rows[-1]["contrast_j"]-rows[-2]["contrast_j"]
                                    for axis, rows in convergence.items()}}
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("generate", "verify", "refined", "extract-b9"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--b9-archive", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "extract-b9":
            if args.output is None or args.b9_archive is None:
                parser.error("extract-b9 requires --output and --b9-archive")
            with args.output.open("x") as stream:
                json.dump(extract_b9_archive(args.b9_archive), stream, indent=2, allow_nan=False)
                stream.write("\n")
            return 0
        if args.command == "refined":
            if args.output is None:
                parser.error("refined requires --output")
            fixture, deck = read_contract()
            args.output.write_text(json.dumps({"dependencies": identity(), "cases": refined(fixture, deck)},
                                               indent=2, allow_nan=False)+"\n")
            return 0
        known = json.loads(RECEIPT.read_text()) if args.command == "verify" else {}
        if args.command == "verify":
            require(known["dependencies"] == identity(), "stale B11 fixture or reference dependency")
            print("PASS B11 identity")
        results = source()
        if args.command == "generate":
            (args.output or RECEIPT).write_text(json.dumps(
                {"schema": 1, "dependencies": identity(), "cases": results}, indent=2, allow_nan=False)+"\n")
        else:
            for key in SOURCE_CASES[1:]:
                require(compare_receipt(results[key], known["cases"][key]),
                        "frozen numerical evidence differs for "+key)
                print(f"PASS B11 {key}")
    except (ValueError, ArithmeticError, RuntimeError, KeyError, OSError) as error:
        print(f"ERROR B11 {error}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
