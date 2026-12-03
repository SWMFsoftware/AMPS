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
    density = cfg["density_per_m3"]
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
    nodes, weights = np.polynomial.legendre.leggauss(cfg["speed_nodes"])
    speeds = fixture["wave_frame_speed_m_per_s"]+fixture["speed_half_width_m_per_s"]*nodes
    counts = weights*speeds**2*np.exp(-1/(1-nodes**2))
    counts *= density/counts.sum()
    initial, moment, clock_per_dual = [], [], []
    before, after, owners, rates_per_j, magnetic_per_link = [], [], [], [], []
    for speed, count in zip(speeds, counts):
        gamma = 1/math.sqrt(1-(speed/deck.c)**2)
        momentum = gamma*deck.mass*speed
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


def histories(deck, fixture, cfg, epsilon, subdivisions, storage, bins, cuts_s=None):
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
                             jac=jac, method="BDF", rtol=2e-9, atol=2e-14)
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
