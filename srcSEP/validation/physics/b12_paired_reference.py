"""Independent stationary one-branch continuum comparison in plasma time."""

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import bmat, coo_matrix, diags


def projected_bands(deck, bins, flat):
    """Use exact physical cutoffs and integrate the initial shape in dk."""
    low, high = deck.band
    if flat:
        # A's storage grid spans the physical band exactly.
        edges = np.geomspace(low, high, bins+1)
    else:
        # Legacy has full logarithmic cells centered from 1e-8 to 1e-2.
        edges = 1e-8*np.exp((np.arange(bins+1)-0.5)*np.log(1e6)/(bins-1))
        edges = np.clip(edges, low, high)
    left, right = edges[:-1], edges[1:]
    mask = right > left
    left, right = left[mask], right[mask]
    nodes, weights = np.polynomial.legendre.leggauss(16)
    half = (right-left)/2
    points = ((left+right)/2)[:, None]+half[:, None]*nodes
    areas = half*((1+(deck.bend*points)**2)**(-5/6) @ weights)
    return np.r_[left, right[-1]], areas


def shell_ordinates(deck, fixture, cfg):
    """Momentum and represented density at each wave-frame speed node."""
    nodes, weights = np.polynomial.legendre.leggauss(cfg["speed_nodes"])
    speed = fixture["wave_frame_speed_m_per_s"]+fixture["speed_half_width_m_per_s"]*nodes
    counts = weights*speed**2*np.exp(-1/(1-nodes**2))
    counts *= cfg["density_per_m3"]/counts.sum()
    momentum = deck.mass*speed/np.sqrt(1-(speed/deck.c)**2)
    return momentum, counts


def polarized_cell_onset(deck, epsilon, edges, energy, momentum, density, requested, branch):
    """Compute initial magnetic power for A's cell-centred RC discretization.

    The spectrum and pitch partition are frozen. Adjacent cell centres
    exchange probability with conductance 1/∫(J D)^(-1) dzeta. The
    resonance wall stops the current, leaving its outermost half-cell
    without a centre-to-centre kinetic moment. This is an independent
    discrete expectation for the RC witness, in magnetic J/s.
    """
    total = []
    # In each bin J D = C_k (1-zeta²)/|zeta| with P_h in T² m.
    # rho*v_A²=B²/mu0 for this common deck.
    mu0 = deck.field**2/(deck.rho*deck.alfven**2)
    coefficient = np.pi*deck.charge**2*mu0*energy/(deck.volume*np.diff(edges))
    gamma_a = deck.gamma_a
    for p, weight in zip(momentum, density):
        eprime = math.hypot(deck.mass*deck.c**2, p*deck.c)
        scale = gamma_a*deck.charge*deck.field/p
        mapped = scale/edges
        mapped = mapped[(mapped > 0) & (mapped < 1)]
        physical = np.unique(np.r_[-1., -mapped, 0., mapped, 1.])
        uniform = -1+2*np.arange(1, requested)/requested
        # Physical cuts own the edge when an optional uniform cut rounds
        # too close. Distinct physical cuts retain their own cells.
        uniform = uniform[np.min(np.abs(uniform[:, None]-physical), axis=1) >
                          8*np.finfo(float).eps]
        cuts = np.sort(np.r_[physical, uniform])
        h = np.diff(cuts)
        center = cuts[:-1]+h/2
        k = scale/np.abs(center)
        band = np.searchsorted(edges, k, side="right")-1
        active = (band >= 0) & (band < len(energy))
        at = np.flatnonzero(active[:-1] & active[1:])
        # Every physical interface is a cell edge, so a face resistance
        # has exactly two portions. The primitive is -log(1-zeta²)/2
        # with a separate sign on each side of the nontransmitting gap.
        primitive = -np.log1p(-center**2)/2
        face = -np.log1p(-cuts[at+1]**2)/2
        resistance = (np.abs(face-primitive[at])/coefficient[band[at]]+
                      np.abs(primitive[at+1]-face)/coefficient[band[at+1]])
        u = branch*deck.alfven
        alpha = u*p/eprime
        slope = branch*epsilon
        # Integrate the linear initialized F times J, then divide by the
        # exact cell measure. The finite-width correction is α ε h²/12.
        phase = (weight*deck.c**2/(2*gamma_a*p*eprime) *
                 (1+slope*(center+alpha*h*h/(12*(1+alpha*center)))))
        current = (phase[at]-phase[at+1])/resistance
        total.append(-deck.volume*gamma_a*u*p/2 *
                     float(current @ (center[at+1]-center[at])))
    return math.fsum(total)


def build(deck, fixture, cfg, epsilon, subdivisions, storage, bins):
    """Build the pitch fluxes and their conservative magnetic payments.

    H is the equal-host-time pitch density at a fixed wave-frame speed.
    With a=dt'/dt, the current is J_mu = -D' d_mu(a H) [m^-3 s^-1]
    after speed quadrature. Each link changes its two dual-cell counts
    equally and oppositely. No links join the two pitch sides across the
    resonance gap. A uses one independent owner per bin and pitch side.
    """
    edges_a, areas_a = projected_bands(deck, bins, True)
    edges_b, areas_b = projected_bands(deck, bins, False)
    seed_j = fixture["initial_magnetic_j"]
    edges, areas = (edges_a, areas_a) if storage == "polarized" else (edges_b, areas_b)
    if storage == "integrated":
        seed = np.array([seed_j])
    else:
        seed = seed_j*areas/areas.sum()
        if storage == "polarized":
            seed = np.tile(seed/2., 2)
    # Hold the same pitch mesh across A, resolved B and integrated B. Inserting
    # both sets of cuts lets every link use one spectral owner throughout.
    all_edges = np.union1d(edges_a, edges_b)
    momenta, counts = shell_ordinates(deck, fixture, cfg)
    initial, moment, clock_per_dual = [], [], []
    before, after, owners, rates_per_j, magnetic_per_link = [], [], [], [], []
    for momentum, count in zip(momenta, counts):
        gamma = math.hypot(1, momentum/(deck.mass*deck.c))
        speed = momentum/(gamma*deck.mass)
        scale = deck.gamma_a*deck.charge*deck.field/momentum
        low = scale/deck.band[1]
        high = min(1., scale/deck.band[0])
        if low >= high:
            continue
        pitch_cuts = scale/all_edges
        clipped = np.r_[low, np.sort(pitch_cuts[(pitch_cuts > low) & (pitch_cuts < high)]), high]
        positive = np.r_[np.concatenate(
            [np.linspace(l, r, subdivisions+1)[:-1] for l, r in zip(clipped, clipped[1:])]), high]
        for side, pitch in enumerate((-positive[::-1], positive)):
            step = np.diff(pitch)
            if np.any(step <= 0):
                raise ValueError("B12 pitch mesh has an unrepresentable edge")
            dual = (np.r_[0., step]+np.r_[step, 0.])/2
            clock = 1/(deck.gamma_a*(1+deck.alfven*speed*pitch/deck.c**2))
            # n_i = H_i dmu_i. Reconstruct a_i n_i/dmu_i at a node to
            # recover the initialized linear pitch law and host Jacobian.
            indices = len(initial)+np.arange(len(step))
            initial.extend(count*(1+epsilon*pitch)*dual/(2*clock))
            clock_per_dual.extend(clock/dual)
            work_per_pitch = deck.volume*deck.gamma_a*deck.alfven*momentum
            moment.extend(work_per_pitch*pitch)
            before.extend(indices)
            after.extend(indices+1)
            middle = (pitch[:-1]+pitch[1:])/2
            k = scale/np.abs(middle)
            j = np.searchsorted(edges, k, side="right")-1
            if np.any(j < 0) or np.any(j >= len(areas)):
                raise ValueError("B12 pitch link is outside the physical band")

            # D' = pi*Omega/(2 gamma rho v_A²) * (1-mu²) k' W'_h.
            # k'=k/gamma_A, W'_h=W_h/gamma_A. Per magnetic joule in
            # the selected A harmonic, W_h=2/(V*delta k).
            if storage == "polarized":
                weight = 2/np.diff(edges)[j]
                owners.extend(j+side*len(areas))
            else:
                weight = (1+(deck.bend*k)**2)**(-5/6)
                if storage == "resolved":
                    weight /= areas[j]
                    owners.extend(j)
                else:
                    weight /= areas.sum()
                    owners.extend(np.zeros_like(j))
            rates_per_j.extend(np.pi*deck.omega/(2*gamma*deck.rho*deck.alfven**2) *
                               (1-middle**2)*k*weight/(deck.volume*deck.gamma_a**2*step))
            # One particle crossing dmu changes energy by gamma_A v_A p'
            # dmu. The negative half goes to magnetic energy in this owner.
            magnetic_per_link.extend(-work_per_pitch*step/2)

    initial, moment = np.asarray(initial), np.asarray(moment)
    before, after, owners = np.asarray(before), np.asarray(after), np.asarray(owners)
    links = np.arange(len(owners))
    incidence = coo_matrix((np.r_[-np.ones(len(links)), np.ones(len(links))],
                            (np.r_[before, after], np.tile(links, 2))),
                           shape=(len(initial), len(links))).tocsc()
    clock = np.asarray(clock_per_dual)
    gradient = coo_matrix((np.r_[clock[before], -clock[after]],
                          (np.tile(links, 2), np.r_[before, after])),
                         shape=incidence.T.shape).tocsc()
    gradient = diags(rates_per_j) @ gradient
    magnetic = coo_matrix((magnetic_per_link, (owners, links)),
                          shape=(len(seed), len(links))).tocsc()
    return seed, initial, moment, owners, incidence, gradient, magnetic


def histories(deck, fixture, cfg, epsilon, subdivisions, storage, bins, cuts_s=None,
              rtol=2e-9, atol=2e-14):
    seed, initial, moment, owners, incidence, gradient, magnetic = build(
        deck, fixture, cfg, epsilon, subdivisions, storage, bins)
    n = len(initial)
    flux0 = gradient @ initial
    power = magnetic @ (flux0*seed[owners])
    total_power = float(power.sum())
    second = float((power**2/seed).sum())
    times = cfg["short_cuts_s"]+cfg["early_cuts_s"] if cuts_s is None else cuts_s

    def advance(frozen):
        def rhs(_, y):
            wave = seed if frozen else seed+y[n:]
            flux = (flux0+gradient @ y[:n])*wave[owners]
            return np.r_[incidence @ flux, magnetic @ flux]

        def jac(_, y):
            wave = seed if frozen else seed+y[n:]
            particle = diags(wave[owners]) @ gradient
            flux = np.zeros_like(flux0) if frozen else flux0+gradient @ y[:n]
            wave_column = coo_matrix((flux, (np.arange(len(owners)), owners)),
                                     shape=(len(owners), len(seed))).tocsc()
            return bmat(((incidence @ particle, incidence @ wave_column),
                         (magnetic @ particle, magnetic @ wave_column)), format="csc")

        # The last block is the magnetic transfer implied by the pitch
        # flux. In the frozen arm it is diagnostic and never affects D'.
        # Solve for changes from the initial state to resolve small work.
        solution = solve_ivp(rhs, (0, times[-1]), np.zeros(n+len(seed)), t_eval=times,
                             jac=jac, method="BDF", rtol=rtol, atol=atol)
        if not solution.success or not np.isfinite(solution.y).all():
            raise ValueError("B12 independent pitch advance failed: "+solution.message)
        if (np.any(initial[:, None]+solution.y[:n] < 0) or
                (not frozen and np.any(seed[:, None]+solution.y[n:] < 0))):
            raise ValueError("B12 independent pitch advance exhausted a count or wave bin")
        work = moment @ solution.y[:n]
        wave_change = solution.y[n:].sum(axis=0)
        residual = float(np.max(np.abs(work+2*wave_change)))
        return work, wave_change, residual

    live, change, residual = advance(False)
    frozen, _, frozen_residual = advance(True)
    return {"initial_power_j_per_s": total_power, "initial_second_moment_j_per_s2": second,
            "feedback_contrast_j": (live-frozen).tolist(), "live_work_j": live.tolist(),
            "frozen_work_j": frozen.tolist(), "magnetic_change_j": change.tolist(),
            "ledger_residual_j": max(residual, frozen_residual)}
