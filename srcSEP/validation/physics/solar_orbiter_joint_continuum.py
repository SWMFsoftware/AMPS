"""Finite-time, frozen-wave two-branch continuum reference for the controlled slab.

An elastic collision holds the energy in the firing wave frame fixed. Use the
two branch energies themselves as coordinates. The two diffusion directions
then coincide with the coordinate axes; a positive conservative face flux in
each direction advances ONE particle density. This independent discretization
requires neither the native pitch lattice nor its off-grid jump probabilities.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy import sparse
from scipy.integrate import quad
from scipy.special import gammainc

from solar_orbiter_qualification import controlled_deck


def uniformized_step(transition, frequency, duration, state):
    """Apply exp(tG) via the Poisson mixture of nonnegative particle steps.

    P = I + G/lambda uses lambda above the largest exit rate. Its particle
    block is stochastic, with signed reward rows tracking work. Positive
    Poisson weights preserve particle positivity even in extremely rare tails
    of the distribution. Split long times to avoid e^(-lambda*t) underflow.
    The two Poisson tails control truncation of probability and of accumulated
    work, which can grow at most linearly in the number of discrete jumps.
    """
    if duration == 0 or frequency == 0:
        return state
    parts = max(1, math.ceil(duration*frequency/32))
    mean = duration*frequency/parts
    terms = max(1, int(math.ceil(mean)))
    # Pr[N>n]=P(n+1,mean), E[N 1_(N>n)]=mean*P(n,mean).
    # 1e-20 is below double roundoff; budget across all subintervals.
    while max(gammainc(terms+1, mean), mean*gammainc(terms, mean)) > 1.e-20/parts:
        terms += 1
    for _ in range(parts):
        iterate = state
        weight = math.exp(-mean)
        total = weight*iterate
        for index in range(1, terms+1):
            weight *= mean/index
            iterate = transition @ iterate
            total += weight*iterate
        state = total
    return state


@dataclass
class OrbitLinks:
    """One branch's accessible links and weak integration strips in Y_other."""
    left: np.ndarray
    right: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    center: np.ndarray
    slope: np.ndarray
    momentum_per_mass: np.ndarray


@dataclass
class SlabPhaseGrid:
    """Shared stationary geometry and physical readbacks. Counts are per nV."""
    deck: dict
    width: float
    jacobian_mass: np.ndarray
    initial: np.ndarray
    kinetic_J: np.ndarray
    parallel_momentum: np.ndarray
    parallel_velocity: np.ndarray
    outer: np.ndarray
    shared_gap: np.ndarray
    deep_gap: np.ndarray
    passive_gap: np.ndarray
    orbits: list

def phase_grid(cells, plus_fraction=0.75, prepared=1, epsilon=0.2, beta=0.,
                   energy_range=(0.20, 0.85), minus_axis_offset_cells=0., cut_wall_mass=False):
    """Prepare a unit-density signed shell, common phase volumes and links.

    Energies Y=(E'_sigma-mc²)/(m v0²) are dimensionless. The numerical box
    covers a larger interval than the initial compact support. Report escape
    sensitivity separately: artificial zero-flux box boundaries have no
    physical interpretation. Each branch integrates its weak form to the
    exact physical wall. Occupancy and densities still use a center-based
    common mesh, so wall-adjacent distributions require independent refinement.
    """
    if (not isinstance(cells, int) or cells < 16 or prepared not in (-1, 1)
            or not 0 <= plus_fraction <= 1 or not math.isfinite(epsilon+beta)
            or not all(np.isfinite(energy_range)) or not 0 < energy_range[0] < energy_range[1]
            or not 0 <= minus_axis_offset_cells < 1):
        raise ValueError("invalid continuum deck")
    extrema = [-1., 1.]
    if beta > 0 and abs(epsilon) < 2*beta:
        extrema.append(-epsilon/(2*beta))
    if min(1+epsilon*x+beta*x*x for x in extrema) < 0:
        raise ValueError("negative shell density")
    deck = controlled_deck()
    c, va = deck["light_speed_m_per_s"], deck["alfven_m_per_s"]
    v0, width = deck["speed_m_per_s"], deck["speed_half_width_m_per_s"]
    field = float(deck["cell"]["field_t"])
    mass = float(deck["physical_proton"]["mass_kg"])
    omega = float(deck["physical_proton"]["charge_c"])*field/mass
    kmin, kmax = map(float, deck["band_rad_per_m"])
    ga = 1/math.sqrt(1-(va/c)**2)
    rel = 1+2*(ga*va/c)**2
    offset = 2*(ga*va/v0)**2
    scale = (v0/c)**2
    lo, hi = energy_range
    h = (hi-lo)/cells
    # An artificial energy boundary must at minimum contain the entire
    # prepared shell in BOTH frames. Check collinear extremal boosts with
    # the other frame's relative speed 2v_A/(1+v_A²/c²). Use the stable
    # (gamma-1)=gamma²(v/c)²/(gamma+1) at these nonrelativistic energies.
    relative_speed = 2*va/(1+(va/c)**2)
    speed_low = (v0-width-relative_speed)/(1-(v0-width)*relative_speed/c**2)
    speed_high = (v0+width+relative_speed)/(1+(v0+width)*relative_speed/c**2)
    for velocity in (speed_low, speed_high):
        gamma = 1/math.sqrt(1-(velocity/c)**2)
        energy = gamma**2*(velocity/v0)**2/(gamma+1)
        if not lo+minus_axis_offset_cells*h < energy < hi:
            raise ValueError("artificial energy boundary intersects initial shell")
    axis = lo+h*(np.arange(cells)+0.5)
    # Translating only the minus-frame energy lattice by a fraction of h
    # changes where the two nearly diagonal resonance walls cut the cells.
    # The same physical shell, band, quadratures and plasma clock remain
    # fixed. This gauges wall-alignment (mesh-phase) sensitivity without
    # treating an artificial displacement as a physical parameter.
    minus_axis = axis + minus_axis_offset_cells*h


    # E'_opposite = gamma_rel E'_firing + 2 gamma_A² v_A p' x,
    # where x is pitch oriented along the firing branch. This expression
    # for gamma_rel-1 avoids subtracting two almost equal rest energies.
    def orbit(y):
        momentum_per_mass = v0*np.sqrt(y*(2+scale*y))
        slope = 2*ga*ga*va*momentum_per_mass/v0**2
        return rel*y+offset, slope, momentum_per_mass

    center, slope, _ = orbit(axis[:, None])
    mask = np.abs(minus_axis[None, :]-center) < slope
    i, j = np.nonzero(mask)
    index = np.full(mask.shape, -1, dtype=int)
    index[i, j] = np.arange(len(i))
    yplus, yminus = axis[i], minus_axis[j]

    # Optional weak mass quadrature on the same physical partition as the
    # two branch diffusion forms. Using h² for every center lets wall-
    # adjacent cells represent an incorrect amount of *active* population:
    # that error survives even when the initial weak powers are exact.
    # At fixed Y_firing the support walls of either branch are straight
    # in Y_other, and the two |pitch|=1 physical limits follow the boost.
    # Clip the row's nearest-node dual intervals to these walls. Nodes on
    # different sides receive no part of each other's phase volume.
    threshold = 2*ga**3*va*omega/v0**2
    def row_volume(fixed, varied, lower_box, upper_box, own_power, opposite_power):
        orbit_center, orbit_slope, _ = orbit(fixed)
        lower = np.maximum(orbit_center-orbit_slope, lower_box)
        upper = np.minimum(orbit_center+orbit_slope, upper_box)
        for k in (kmin, kmax):
            for sign in (-1, 1):
                bounds = []
                if own_power:
                    bounds.append(orbit_center+sign*threshold/k)
                if opposite_power:
                    bounds.append((fixed-offset+sign*threshold/k)/rel)
                for bound in bounds:
                    if np.any(bound == varied):
                        raise ArithmeticError("energy-grid centroid exactly on a support interface")
                    lower = np.where(bound < varied, np.maximum(lower, bound), lower)
                    upper = np.where(bound > varied, np.minimum(upper, bound), upper)
        # Nearest centers partition each connected interval at midpoints;
        # its terminal dual reaches the physical wall even when that is
        # closer/farther than h/2. A narrow interval with no node is not
        # represented and necessarily limits any finite-resolution claim.
        return (np.where(varied+h < upper, varied+h/2, upper) -
                np.where(varied-h > lower, varied-h/2, lower))/h

    phase_area = 1.
    if cut_wall_mass:
        # Each row quadrature estimates the dimensionless 2-D cell area
        # (in units h²). Average the two coordinate orders to obey exact
        # mirror/branch-exchange symmetry at equal lattice offsets. The
        # positive mass factors enter initial counts and the inverse mass
        # in the generator together. No empirical rescaling of work occurs.
        shifted = minus_axis_offset_cells*h
        plus_rows = row_volume(yplus, yminus, lo+shifted, hi+shifted,
                               plus_fraction > 0, plus_fraction < 1)
        minus_rows = row_volume(yminus, yplus, lo, hi, plus_fraction < 1, plus_fraction > 0)
        phase_area = .5*(plus_rows+minus_rows)
        if np.any(phase_area <= 0.):
            raise ArithmeticError("nonpositive cut dual area")
    # d³p_pl = 2π E_pl dE_pl dp_parallel/c². Transforming to the two Y
    # coordinates gives d³p_pl/m³ = π gamma_pl v0⁴/(gamma_A² v_A) dY+ dY-.
    # The host density is J f, for scalar phase density f. Its cell volume
    # is retained in each conductance-to-rate conversion.
    gamma_pl = (1+scale*(yplus+yminus)/2)/ga
    y_prep, y_other = (yplus, yminus) if prepared == 1 else (yminus, yplus)
    center, slope, p_over_m = orbit(y_prep)
    pitch = (y_other-center)/slope
    gamma_prime = 1+scale*y_prep
    speed = p_over_m/gamma_prime
    def bump(z):
        result = np.zeros_like(z)
        inside = abs(z) < 1
        result[inside] = np.exp(-1/(1-z[inside]**2))
        return result
    speed_norm = width*quad(lambda z: (v0+width*z)**2*math.exp(-1/(1-z*z)),
                            -1, 1, epsabs=0, epsrel=1.e-12)[0]
    density = (bump((speed-v0)/width)*(1+epsilon*pitch+beta*pitch**2)
               / (gamma_prime**5*2*(1+beta/3)*speed_norm))
    # State is the unrenormalized represented count divided by n_wave*V.
    # The wave-frame count differs from the plasma count by E_pl/E'_prep.
    mass_weight = gamma_pl*phase_area
    initial = h*h*v0**4/(2*ga**2*va)*mass_weight*density
    if not np.any(initial > 0):
        raise ValueError("energy discretization contains no occupied cell of the shell")
    energy_scale = mass*v0**2
    orbits = []
    for branch, fraction in ((1, plus_fraction), (-1, 1-plus_fraction)):
        # Each branch differentiates only Y_opposite. No link crosses the
        # resonance gap or an outer pitch wall in the continuum limit.
        # J*g = gamma'_sigma after removing the shared constant Jacobian,
        # since g = dt'_sigma/dt_pl = E'_sigma/E_pl. On a uniform grid
        # Jg D'(dY_opposite/dx)² is the symmetric face conductance factor.
        next_i = i + (branch == -1)
        next_j = j + (branch == 1)
        interior = (next_i < cells) & (next_j < cells)
        left = np.flatnonzero(interior)
        right = index[next_i[interior], next_j[interior]]
        valid = right >= 0
        left, right = left[valid], right[valid]
        firing = yplus[left] if branch == 1 else yminus[left]
        other_face = (yminus[left] if branch == 1 else yplus[left])+h/2
        # Integrate the positive diffusion Dirichlet form on each powered
        # row interval. A Galerkin link between neighboring samples has
        # coefficient ∫ D' dY/h² for linear differences. On each terminal
        # strip, from the first/last center to the *actual* wall, use the
        # derivative of the nearest wholly accessible link. This is a
        # one-sided linear endpoint reconstruction of the weak derivatives,
        # giving a symmetric, positive form with the correct integral for
        # linear trial densities, including nonzero derivatives at t=0.
        # Dropping the strip biases initial work; conducting to a centroid
        # in the gap would mix particles that have exactly zero rate.
        center, slope, p_over_m = orbit(firing)
        low_node, high_node = other_face-h/2, other_face+h/2
        threshold = 2*ga**3*va*omega/v0**2
        near = threshold/kmax
        far = np.minimum(threshold/kmin, slope)
        xpositive = other_face >= center
        low_wall = center + np.where(xpositive, near, -far)
        high_wall = center + np.where(xpositive, far, -near)
        active = (low_node >= low_wall) & (high_node <= high_wall)
        left, right = left[active], right[active]
        # A physical interval with fewer than two interior samples has no
        # conducting link. All production comparisons must refine this
        # numerical wall reconstruction and the common center-based mass.
        a = np.where(low_node-low_wall < h, low_wall, low_node)[active]
        b = np.where(high_wall-high_node < h, high_wall, high_node)[active]
        orbits.append(OrbitLinks(left, right, a, b, center[active], slope[active],
                                 p_over_m[active]))
    # Use cancellation-free kinetic energy. The additive rest-energy offset
    # cancels analytically in the face payment but persists in state readbacks.
    kg = energy_scale*(yplus+yminus)/(2*ga)-mass*va**2*ga/(ga+1)
    # p_parallel/m = v0² (Y_minus-Y_plus)/(2 gamma_A v_A).
    pparallel = mass*v0**2*(yminus-yplus)/(2*ga*va)
    vparallel = pparallel/(mass*gamma_pl)
    outer = (i == 0) | (j == 0) | (i == cells-1) | (j == cells-1)
    # E'_other/mv0² minus the boosted orbit center sets the parallel
    # momentum in each branch. Both rates vanish inside the shared pitch
    # gap |Y_other-rel*Y_firing-offset| < threshold/kmax. An accessible
    # centroid may represent part of a wall-intersecting cell. Track the
    # center-classified population separately from the deep gap; neither
    # may move for this discretization. The unresolved subcell mass error
    # near each interface still requires a physical refinement budget.
    plus_gap_coordinate = np.abs(yminus-rel*yplus-offset)
    minus_gap_coordinate = np.abs(yplus-rel*yminus-offset)
    max_gap_coordinate = np.maximum(plus_gap_coordinate, minus_gap_coordinate)
    gap_width = 2*ga**3*va*omega/(v0**2*kmax)
    shared_gap = max_gap_coordinate < gap_width
    deep_gap = max_gap_coordinate < gap_width-2*h
    # In a one-branch run this second diagnostic includes the strip that
    # only the inactive branch could scatter from. It measures wall-layer
    # mixing under the independent fixed-orbit B11 comparison.
    passive_gap_coordinate = (plus_gap_coordinate if plus_fraction == 1.
                              else minus_gap_coordinate if plus_fraction == 0.
                              else max_gap_coordinate)
    passive_gap = passive_gap_coordinate < gap_width
    return SlabPhaseGrid(deck, h, mass_weight, initial, kg, pparallel, vparallel, outer,
                         shared_gap, deep_gap, passive_gap, orbits)


def frozen_history(cells, cuts, plus_fraction=0.75, prepared=1, epsilon=0.2, beta=0.,
                   energy_range=(0.20, 0.85), minus_axis_offset_cells=0., cut_wall_mass=False):
    """Evolve the signed shell (1 SEP/m³) and return common host-clock moments.

    Energies Y=(E'_sigma-mc²)/(m v0²) are dimensionless. The numerical box
    covers a larger interval than the initial compact support. Report escape
    sensitivity separately: artificial zero-flux box boundaries have no
    physical interpretation. Each branch integrates its weak form to the
    exact physical wall. Occupancy and densities still use a center-based
    common mesh, so wall-adjacent distributions require independent refinement.
    """
    cuts = np.asarray(cuts, float)
    if cuts.ndim != 1 or not len(cuts) or not np.isfinite(cuts).all() or min(cuts) < 0 or np.any(np.diff(cuts) <= 0):
        raise ValueError("plasma-clock cuts must be ordered finite nonnegative seconds")
    grid = phase_grid(cells, plus_fraction, prepared, epsilon, beta, energy_range,
                      minus_axis_offset_cells, cut_wall_mass)
    deck = grid.deck
    h, mass_weight, initial = grid.width, grid.jacobian_mass, grid.initial
    kg, pparallel, vparallel = grid.kinetic_J, grid.parallel_momentum, grid.parallel_velocity
    outer, shared_gap = grid.outer, grid.shared_gap
    deep_gap, passive_gap = grid.deep_gap, grid.passive_gap
    volume = float(deck["cell"]["volume_m3"])
    mass = float(deck["physical_proton"]["mass_kg"])
    va, c = deck["alfven_m_per_s"], deck["light_speed_m_per_s"]
    ga = 1/math.sqrt(1-(va/c)**2)
    v0 = deck["speed_m_per_s"]
    omega = (float(deck["physical_proton"]["charge_c"])*float(deck["cell"]["field_t"])/mass)
    rho = mass*float(deck["cell"]["number_density_per_m3"])
    kmin, kmax = map(float, deck["band_rad_per_m"])
    bendover = float(deck["bendover_m"])
    number_scale = volume  # 1 SEP/m³
    energy_scale = mass*v0**2
    spectral_norm = quad(lambda k: (1+(bendover*k)**2)**(-5/6), kmin, kmax,
                         epsabs=0, epsrel=1.e-12)[0]
    rows, columns, values = [], [], []
    rewards = []
    size = len(initial)
    for geometry, fraction in zip(grid.orbits, (plus_fraction, 1-plus_fraction)):
        left, right = geometry.left, geometry.right
        a, b = geometry.lower, geometry.upper
        mid, half = (a+b)/2, (b-a)/2
        face_average = np.zeros_like(mid)
        for point in (mid-half/math.sqrt(3), mid+half/math.sqrt(3)):
            x = (point-geometry.center)/geometry.slope
            k = ga*omega/(geometry.momentum_per_mass*abs(x))
            shape = (1+(bendover*k)**2)**(-5/6)/spectral_norm
            face_average += half/h*(1-x*x)*k*shape*geometry.slope**2
        face = (math.pi*omega*fraction*deck["initial_magnetic_J"]*face_average
                /(2*rho*va**2*ga**2*volume*h*h))
        forward, backward = face/mass_weight[left], face/mass_weight[right]
        rows.extend((right, left, left, right))
        columns.extend((left, right, left, right))
        values.extend((forward, backward, -forward, -backward))

        # K_pl changes by m v0² ΔY_opposite/(2 gamma_A) per face.
        # Magnetic holding work tracks -½ of this change without subtracting
        # particle rest energies. The two rows integrate the signed work
        # attributable to each branch through all subsequent branch changes.
        change = -number_scale*energy_scale*h/(4*ga)
        rewards.append(change*(np.bincount(left, forward, size)-
                               np.bincount(right, backward, size)))
    generator = sparse.coo_matrix((np.concatenate(values),
                                   (np.concatenate(rows), np.concatenate(columns))),
                                  shape=(size, size)).tocsr()
    generator.eliminate_zeros()
    integrated = sparse.bmat([[generator, sparse.csr_matrix((size, 2))],
                              [sparse.csr_matrix(rewards), sparse.csr_matrix((2, 2))]],
                             format='csr')
    frequency = float(-generator.diagonal().min())
    if frequency > 0:
        frequency = np.nextafter(frequency, np.inf)
        transition = sparse.eye(size+2, format="csr") + integrated/frequency
        if (transition[:size, :size].data < 0).any():
            raise ArithmeticError("uniformized transition has a negative particle probability")
    else:
        transition = None
    state = np.r_[initial, 0., 0.]
    initial_power = [float(r @ initial) for r in rewards]
    output = []
    time = 0.
    for cut in cuts:
        if cut > time:
            state = uniformized_step(transition, frequency, cut-time, state)
        distribution = state[:size]
        # This is the would-be magnetic change from the realized particle
        # operator. Holding waves fixed requires the external reservoir to
        # cancel it. No magnetic state is advanced in this reference.
        output.append(dict(seconds=float(cut), host_count_over_wave_count=float(distribution.sum()),
                           minimum_cell_count_fraction=float(distribution.min()),
                           shared_gap_center_count_change=float((distribution-initial)[shared_gap].sum()),
                           shared_gap_center_l1_change=float(abs(distribution-initial)[shared_gap].sum()),
                           deep_shared_gap_l1_change=float(abs(distribution-initial)[deep_gap].sum()),
                           deep_shared_gap_count_fraction=float(initial[deep_gap].sum()),
                           passive_gap_center_l1_change=float(abs(distribution-initial)[passive_gap].sum()),
                           artificial_boundary_count_fraction=float(distribution[outer].sum()),
                           exchange_to_magnetic_J=state[size:].tolist(),
                           particle_work_J=float(number_scale*(kg @ (distribution-initial))),
                           parallel_impulse_kg_m_per_s=float(number_scale*(pparallel @ (distribution-initial))),
                           streaming_per_m2_s=float(vparallel @ distribution)))
        time = cut
    return dict(schema=1, energy_cells_per_axis=cells, active_phase_cells=size,
                energy_range=list(energy_range), minus_axis_offset_cells=minus_axis_offset_cells,
                mass_quadrature="clipped-dual" if cut_wall_mass else "full-cell-center",
                fixture_sha256=deck["fixture_sha256"],
                alfven_m_per_s=va, plus_fraction=plus_fraction, prepared_branch=prepared,
                maximum_exit_rate_per_s=frequency, initial_magnetic_power_W=initial_power, cuts=output)
