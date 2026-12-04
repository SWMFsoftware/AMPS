"""Controlled SI inputs and independent observation operators for 2022-08-31.

The generated deck describes analytical experiments. It does not supply
spacecraft measurements or certify weak-wave validity. Run as a module
with no arguments to print the deck including its signed input identities.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from solar_orbiter_inputs import digest_file, read_dispositions


PHYSICS = Path(__file__).resolve().parent
PROPOSAL = "SOLAR_ORBITER_20220831_MODEL_QUALIFICATION_PROPOSAL.md"


def run_seed(purpose, preparation, pair, arm_stream):
    """First eight digest bytes are the unsigned big-endian native run key.

    MPI rank, thread, and wall clock are absent so decomposition cannot
    change the physical realization. Reject ambiguous delimiter encodings.
    """
    fields = (purpose, preparation, arm_stream)
    if not all(isinstance(x, str) and x and "|" not in x for x in fields):
        raise ValueError("invalid campaign key field")
    if type(pair) is not int or pair < 0:
        raise ValueError("invalid pair number")
    key = f"SO20220831/v1|{purpose}|{preparation}|{pair}|{arm_stream}"
    digest = hashlib.sha256(key.encode()).digest()
    return int.from_bytes(digest[:8], "big"), digest.hex()


def campaign_seeds(keys, native_bits):
    """Build a replay manifest and refuse native truncation or stream reuse.

    Keys specify a purpose, preparation, zero-based pair and independent arm
    stream. A short native seed type must be reported to the caller instead
    of folding two 64-bit keys into one process seed.
    """
    if type(native_bits) is not int or native_bits < 1:
        raise ValueError("invalid native seed width")
    seen = set()
    rows = []
    for purpose, prep, pair, stream in keys:
        seed, digest = run_seed(purpose, prep, pair, stream)
        if seed.bit_length() > native_bits or seed in seen:
            raise ValueError("native seed truncation or duplicate stream")
        seen.add(seed)
        rows.append(dict(purpose=purpose, preparation=prep, pair=pair,
                         arm_stream=stream, key_u64=seed, sha256=digest))
    return rows


def qualification_fixture():
    """Validate the frozen proposal, companion documents and physical inputs."""
    fixture = json.loads((PHYSICS / "solar_orbiter_20220831_qualification_fixture.json").read_bytes())
    if fixture["schema"] != 1:
        raise ValueError("unsupported qualification fixture")
    for name, digest in fixture["sources"].items():
        if hashlib.sha256((PHYSICS / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"qualification input changed: {name}")
    return fixture


def controlled_deck():
    """Reuse physical proton constants separately from historical kernel units."""
    def load(name):
        return json.loads((PHYSICS / name).read_bytes())

    fixture = qualification_fixture()
    controls = fixture["slab"]
    temp = controls["temperature_K"]
    slab_file = "b6_legacy_slab_fixture.json"
    cell_file = "b6_legacy_fixture.json"
    shell_file = "b11_legacy_benchmark_fixture.json"
    pair_file = "b12_paired_model_fixture.json"
    slab, cell, shell, pair = map(load, (slab_file, cell_file, shell_file, pair_file))
    for name, digest in pair["source_inputs"].items():
        if hashlib.sha256((PHYSICS / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"B12 input digest mismatch for {name}")
    n = float(cell["cell"]["number_density_per_m3"])
    mass = float(slab["physical_proton"]["mass_kg"])
    charge = float(slab["physical_proton"]["charge_c"])
    field = float(cell["cell"]["field_t"])
    volume = float(cell["cell"]["volume_m3"])
    mu0 = float(cell["constants_si"]["mu0_h_per_m"])
    high = float(slab["band_per_m"][1])
    # Magnetic joules are half the weak Alfven wave's total energy.
    # deltaB^2 = 2 mu0 E_B/V and d_i = v_A/Omega_p in a proton plasma.
    va = field / math.sqrt(mu0 * n * mass)
    omega = charge * field / mass
    thermal_speed = math.sqrt(2 * 1.380649e-23 * temp / mass)
    return dict(schema=1, purpose="controlled-plasma-rest", parent_sha256=fixture["sources"],
                fixture_sha256=digest_file(PHYSICS/"solar_orbiter_20220831_qualification_fixture.json"),
                light_speed_m_per_s=float(cell["constants_si"]["c_m_per_s"]),
                cell=cell["cell"], physical_proton=slab["physical_proton"],
                permeability_H_per_m=mu0, ion_temperature_K=temp,
                electron_temperature_K=temp, alpha_abundance=controls["alpha_to_proton_number_ratio"],
                band_rad_per_m=slab["band_per_m"], bendover_m=slab["bendover_m"],
                speed_m_per_s=shell["wave_frame_speed_m_per_s"],
                speed_half_width_m_per_s=shell["speed_half_width_m_per_s"],
                anisotropy=shell["anisotropy"], initial_magnetic_J=shell["initial_magnetic_j"],
                plus_branch_fractions=controls["plus_branch_fractions"],
                cuts_s=controls["cuts_s"],
                candidate_bins=pair["candidate_bins"], density_per_m3=controls["density_per_m3"],
                material=fixture["material"], beam=fixture["beam"],
                alfven_m_per_s=va, upper_k_di=high*va/omega,
                upper_k_rho_i=high*thermal_speed/omega,
                deltaB_over_B=math.sqrt(2*mu0*shell["initial_magnetic_j"]/volume)/field)


def slab_particles(speed_nodes, pitch_nodes, density=1., epsilon=.2, beta=0., prepared=1):
    """Deterministic stationary initial condition in the prepared wave frame.

    Normalize v² exp[-1/(1-z²)] over the finite-width shell. At each speed,
    normalize 1+epsilon*x+beta*x² on [-1,1]. Multiply by E_pl/E' =
    gamma_A(1+v_A v' x/c²) to count the particles on the plasma time slice.
    Renormalizing after that boost would change the specified wave-frame
    density. Counts represent physical particles, not PIC sampling weights
    inferred from a fit. Stable IDs and quadrature weights permit replay.
    """
    from scipy.special import roots_legendre

    if prepared not in (-1, 1) or speed_nodes < 2 or pitch_nodes < 2 or not density > 0:
        raise ValueError("invalid controlled shell")
    extrema = [-1., 1.]
    if beta > 0 and abs(epsilon) < 2*beta:
        extrema.append(-epsilon/(2*beta))
    if (not all(map(math.isfinite, (density, beta, epsilon))) or
            min(1+epsilon*x+beta*x*x for x in extrema) < 0):
        raise ValueError("unphysical shell")
    deck = controlled_deck()
    c, va = deck["light_speed_m_per_s"], deck["alfven_m_per_s"]
    mass = float(deck["physical_proton"]["mass_kg"])
    cell = float(deck["cell"]["volume_m3"])
    sz, sw = roots_legendre(speed_nodes)
    px, pw = roots_legendre(pitch_nodes)
    v = deck["speed_m_per_s"]+deck["speed_half_width_m_per_s"]*sz
    sw = sw*v*v*np.exp(-1/(1-sz*sz))
    sw /= sw.sum()
    pw = pw*(1+epsilon*px+beta*px*px)/(2*(1+beta/3))
    ga = 1/math.sqrt(1-(va/c)**2)
    result = []
    for speed, speed_probability in zip(v, sw):
        p = mass*speed/math.sqrt(1-(speed/c)**2)
        for x, pitch_probability in zip(px, pw):
            prob = float(speed_probability*pitch_probability)
            host = ga*(1+va*speed*x/c**2)
            result.append(dict(id=len(result)+1, branch=prepared, pitch=float(x),
                               primed_momentum_kg_m_s=float(p), primed_speed_m_s=float(speed),
                               wave_frame_probability=prob, represented_count=float(density*cell*prob*host),
                               distance_from_segment_center_m=0.))
    return result


def shell_onset(plus_fraction, epsilon, beta=0., prepared=1, order=64, density=1.,
               *, include_wall_diagnostic=False):
    """Initial magnetic power in each branch [J/s] for ONE joint shell.

    Integrate the weak diffusion operator on each resonant pitch interval.
    At fixed wave momentum, its reflecting ends carry no current. With x
    the branch-oriented pitch the work is
        dE_B/dt = (V/2) ∫ d³p' (∂_x f) D'(x) (∂_x K_pl).
    Here ∂_x K_pl = gamma_A v_A p'. The Jacobian of the host-time density
    d³p_pl/d³p'=E_pl/E' cancels the particle clock E'/E_pl exactly.
    The wave clock remains in D'. f is a scalar density per momentum
    volume on the mass shell. In the preparation frame it is proportional
    to bump(v) (1+epsilon*x+beta*x²)/gamma(v)^5, since d³p=m³ gamma^5 d³v.
    Evaluate that SAME f in the opposite frame before differentiating.
    This continuum quadrature uses no lattice, fitted rates or simulated
    marks. The local spectrum is the smooth initial B6 shape in each bin.
    """
    from scipy.special import roots_legendre

    if prepared not in (-1, 1) or not 0 <= plus_fraction <= 1 or order < 4:
        raise ValueError("invalid preparation, wave fraction or quadrature")
    pitch_extrema = [-1., 1.]
    if beta > 0 and abs(epsilon) < 2*beta:
        pitch_extrema.append(-epsilon/(2*beta))
    if (not all(map(math.isfinite, (beta, epsilon, density))) or density <= 0 or
            min(1+epsilon*x+beta*x*x for x in pitch_extrema) < 0):
        raise ValueError("unphysical pitch distribution or density")
    deck = controlled_deck()
    n = float(deck["cell"]["number_density_per_m3"])
    m = float(deck["physical_proton"]["mass_kg"])
    q = float(deck["physical_proton"]["charge_c"])
    b = float(deck["cell"]["field_t"])
    va, c = deck["alfven_m_per_s"], deck["light_speed_m_per_s"]
    ga = 1/math.sqrt(1-(va/c)**2)
    omega = q*b/m
    kmin, kmax = map(float, deck["band_rad_per_m"])
    speed, width = deck["speed_m_per_s"], deck["speed_half_width_m_per_s"]
    z, weights = roots_legendre(order)
    speeds = speed+width*z
    speed_norm = width*np.dot(weights, speeds**2*np.exp(-1/(1-z*z)))
    angular_norm = 2*(1+beta/3)
    bend = float(deck["bendover_m"])
    def spectrum(k):
        return (1+(bend*k)**2)**(-5/6)
    spectral_norm = (kmax-kmin)/2*np.dot(weights, spectrum((kmax+kmin+(kmax-kmin)*z)/2))
    output = []
    for sign, fraction in ((1, plus_fraction), (-1, 1-plus_fraction)):
        # The maximum transformed speed is the collinear velocity addition
        # of v_max and the frames' relative speed 2 v_A/(1+v_A²/c²).
        rel = 2*va/(1+(va/c)**2) if sign != prepared else 0.
        lo = max(0., (speed-width-rel)/(1-rel*(speed-width)/c**2))
        hi = (speed+width+rel)/(1+rel*(speed+width)/c**2)
        v = ((hi+lo+(hi-lo)*z)/2)[:, None]
        gv = 1/np.sqrt(1-(v/c)**2)
        scale = ga*omega/(gv*v)
        left, right = scale/kmax, np.minimum(1., scale/kmin)
        half = np.maximum(right-left, 0.)/2
        def phase_density(y):
            # Scalar on a common phase space, omitting the normalization
            # and m³ shared with the integration measure. Supports complex
            # pitch for differentiation at fixed firing momentum.
            if sign == prepared:
                vp, xp, gp = v, y, gv
            else:
                parallel = -gv*((2*ga*ga-1)*v*y+2*ga*ga*va)
                p_over_m = np.sqrt(parallel**2+(gv*v)**2*(1-y*y))
                gp = np.sqrt(1+(p_over_m/c)**2)
                vp, xp = p_over_m/gp, parallel/p_over_m
            u = (vp-speed)/width
            supported = abs(u.real) < 1
            bump = np.zeros_like(u)
            bump[supported] = np.exp(-1/(1-u[supported]**2))
            return bump*(1+epsilon*xp+beta*xp*xp)/gp**5

        def power_factor(x):
            # d³p' measure, du/dt clock cancellation and ∂K/∂x. D'
            # carries the wave clock. V cancels the V in E_B/V.
            k = scale/abs(x)
            return (gv**5*v**2*(ga*va*m*gv*v) *
                    np.pi*omega/(2*gv*n*m*va**2*ga**2) *
                    (1-x*x)*k*spectrum(k)/spectral_norm *
                    deck["initial_magnetic_J"]*fraction)
        integral = 0.
        boundary = 0.
        for hemisphere in (-1, 1):
            x = hemisphere*(left+half*(z+1))
            gradient = phase_density(x+1e-24j).imag/1e-24
            integral += np.dot(weights, half[:, 0]*((gradient*power_factor(x))@weights))
            if include_wall_diagnostic:
                # Integration by parts relates pointwise interior drift to
                # the reflecting weak moment. A set of off-grid initial
                # points with no wall occupancy samples only interior drift
                # at t=0. On each connected side the term it omits is
                # [f D' ∂K/∂x]_{lower}^{upper}; use INTERIOR limiting D'.
                # This diagnostic cannot replace the reflecting reference.
                enter, leave = hemisphere*left, hemisphere*right
                edges = phase_density(leave)*power_factor(leave)-phase_density(enter)*power_factor(enter)
                boundary += hemisphere*np.dot(weights, np.where(half>0, edges, 0.)[:, 0])
        coefficient = density*(hi-lo)/(4*speed_norm*angular_norm)
        work = float(coefficient*integral)
        if include_wall_diagnostic:
            wall = float(coefficient*boundary)
            output.append(dict(continuum=work, wall=wall, interior=work-wall))
        else:
            output.append(work)
    return output


def wave_band_variance(k_edges, density, parallel_flow, alfven, frequency_band):
    """Fold the two piecewise-flat spectra into one spacecraft band in T^2.

    Rows carry +B and -B transverse variance density in T^2 m for k>0
    in rad/m. f_sc=k |(U-V_sc).b + sigma v_A|/(2 pi). Each bin contributes
    P_k times its overlap in k. This exactly integrates the Jacobian
    2 pi/|W| without interpolation or double counting overlapping branches.
    An exactly stationary branch maps to DC, outside positive-frequency bands.
    """
    k = np.asarray(k_edges, dtype=float)
    p = np.asarray(density, dtype=float)
    low, high = frequency_band
    if (k.ndim != 1 or len(k) < 2 or p.shape != (2, len(k)-1)
            or not np.all(np.isfinite(k)) or not np.all(np.diff(k) > 0)
            or k[0] <= 0 or not np.all(np.isfinite(p)) or np.any(p < 0)
            or not all(map(math.isfinite, (low, high, parallel_flow, alfven)))
            or not 0 < low < high or alfven <= 0):
        raise ValueError("invalid branch spectrum, plasma speed or positive frequency band")
    variance = 0.
    for branch, power in zip((1, -1), p):
        speed = abs(parallel_flow + branch * alfven)
        if speed:
            left = np.maximum(k[:-1], 2*math.pi*low/speed)
            right = np.minimum(k[1:], 2*math.pi*high/speed)
            variance += np.dot(power, np.maximum(right-left, 0))
    return float(variance)


def migration_crossing(polarity):
    """Independent A6 no-kick focused orbit to the tagged 0.80 AU face.

    Work in the radial material label a, with r=a+U t and H=ds/da.
    The wind advects the mesh. Particle streaming adds only ε v μ/H to
    da/dt, where ε=polarity. For the equatorial Parker field, H²=1+α²r²
    with α=Ω_F/U. The divergence θ=2U/r and strain S=U(1-H⁻²)/r enter
    both the pitch and cooling laws. Carry the label relative to the
    crossing face to avoid subtracting AU-scale coordinates on readback.
    """
    from scipy.integrate import quad, solve_ivp
    from scipy.optimize import brentq

    if polarity not in (-1, 1):
        raise ValueError("invalid field orientation")
    deck = controlled_deck()
    tube = deck["material"]
    face = tube["tag_face_AU"]*tube["AU_m"]
    arc = tube["tag_start_arc_inside_face_m"]
    wind = tube["wind_m_s"]
    alpha = tube["rotation_rad_s"]/wind
    c = deck["light_speed_m_per_s"]
    v0 = tube["tag_speed_m_per_s"]
    initial_p_per_m = v0/math.sqrt(1-(v0/c)**2)
    offset = brentq(lambda d: quad(lambda y: math.hypot(1, alpha*(face-y)), 0, d)[0]-arc,
                    0., arc)
    def rhs(time, state):
        distance, pitch, log_p_ratio = state
        r = face+distance+wind*time
        metric = math.hypot(1, alpha*r)
        br = polarity/metric
        grad_b = br*(-2/r+alpha**2*r/metric**2)
        theta, strain = 2*wind/r, wind*(1-br*br)/r
        p_per_m = initial_p_per_m*math.exp(log_p_ratio)
        speed = p_per_m/math.hypot(1, p_per_m/c)
        # B-aligned μ evolves even at μ=0 by focusing. At μ=±1 its
        # deterministic drift vanishes. Cooling is applied in the same frame.
        return (polarity*speed*pitch/metric,
                (1-pitch*pitch)*(-speed*grad_b+pitch*(theta-3*strain))/2,
                -((1-pitch*pitch)*theta+(3*pitch*pitch-1)*strain)/2)
    def reached_face(t, state):
        return state[0]
    reached_face.terminal = True
    reached_face.direction = 1
    initial = [-offset, polarity*tube["tag_tangent_pitch"], 0.]
    sol = solve_ivp(rhs, [0, 2], initial, method="DOP853", events=reached_face,
                    atol=[1e-8, 1e-14, 1e-15], rtol=1e-12)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise ArithmeticError("tagged reference has no resolved crossing")
    return dict(offset_m=offset, crossing_s=float(sol.t_events[0][0]),
                pitch=float(sol.y_events[0][0, 1]), log_p_ratio=float(sol.y_events[0][0, 2]))


def incident_flux(density, area, normal_speed, face_speed, duration):
    """Monoenergetic beam count across a plane moving in plasma coordinates.

    Number in [0,T) is n A max(v_n - V_face,n,0) T. The face normal
    points into the upstream domain. Returning number is evaluated with
    the opposite normal, preserving its separate budget.
    """
    values = (density, area, normal_speed, face_speed, duration)
    if not all(map(math.isfinite, values)) or density < 0 or area <= 0 or duration < 0:
        raise ValueError("invalid moving-face beam")
    return density * area * max(normal_speed-face_speed, 0.) * duration


def ht_velocity(flow, field, normal, normal_shock_speed, cosine_error=0.):
    """Sun-frame nonrelativistic de Hoffmann–Teller boost for a planar shock.

    The HT velocity must satisfy n·V_HT=V_sh,n and V_HT−U parallel to B,
    so the ideal upstream motional electric field vanishes. Return the
    signed relative intersection speed as well. If n·b may contain zero,
    neither the intersection nor this along-tube boost has a finite bound.
    """
    flow, field, normal = (np.asarray(v,dtype=float) for v in (flow,field,normal))
    if (any(v.shape != (3,) or not np.all(np.isfinite(v)) for v in (flow,field,normal))
            or not math.isfinite(normal_shock_speed) or not 0 <= cosine_error <= 1):
        raise ValueError("invalid shock geometry")
    # Geometry rays may be supplied with any positive magnitude.
    def unit(v):
        scale = np.max(abs(v))
        if scale == 0:
            raise ValueError("undefined shock geometry direction")
        reduced = v/scale
        return reduced/np.linalg.norm(reduced)
    b, n = unit(field), unit(normal)
    cosine = n@b
    if abs(cosine) <= cosine_error:
        raise ValueError("unresolved grazing shock")
    relative = (normal_shock_speed-flow@n)/cosine
    return flow+b*relative, float(relative)


def gyro_face_counts(density, area, parallel, perpendicular, b_dot_normal, face_speed, duration):
    """Counts entering/leaving a moving plane for a gyrotropic velocity ring.

    For uniform phase φ the normal velocity relative to the moving face is
    u(φ)=a+b cosφ. Integrate [u]_+ and [-u]_+ independently. If the plane
    cuts the ring, only |φ|<acos(-a/b) enters. The signed difference of the
    two rates equals n A a. All velocities must be in the same plasma frame.
    """
    if (not all(map(math.isfinite,(parallel,perpendicular,b_dot_normal,face_speed))) or
            perpendicular < 0 or abs(b_dot_normal)>1):
        raise ValueError("invalid gyrotropic beam")
    exposure = incident_flux(density,area,1.,0.,duration)
    a = parallel*b_dot_normal-face_speed
    b = perpendicular*math.sqrt((1-b_dot_normal)*(1+b_dot_normal))
    def positive(mean):
        if mean >= b:
            return mean
        if mean <= -b:
            return 0.
        if mean > 0:
            # E[u]_+ - E[-u]_+ = E[u] = mean.
            return mean + positive(-mean)
        # A nearly tangential ring crosses during a tiny phase arc.
        # acos(-mean/b) loses that arc when its argument rounds to one.
        angle = 2*math.asin(math.sqrt(((b+mean)/b)/2))
        if angle < .01:
            # sin(t)-t cos(t) is O(t³), although each operand is O(t).
            t2 = angle*angle
            return (b/math.pi)*(angle**3/3)*(1-t2/10+t2**2/280-t2**3/15120)
        return (b/math.pi)*(math.sin(angle)-angle*math.cos(angle))
    return exposure*positive(a), exposure*positive(-a)


def expected_counts(intensity, response_weights, live_seconds):
    """Fold a directional intensity through preintegrated detector response.

    intensity[t,E,look] is in protons/(m² sr s J). response_weights has
    the same shape and includes effective area, solid angle, energy-bin
    width, efficiency and the actual time-dependent aperture. Each term
    J R dt is a count. A zero exposure masks that complete time record,
    so a NaN intensity in a genuine gap never becomes a measured zero.
    No calibration, attitude, interpolation or counting law is inferred.
    """
    flux, response, seconds = map(np.asarray, (intensity, response_weights, live_seconds))
    if (flux.ndim != 3 or response.shape != flux.shape or seconds.shape != flux.shape[:1]
            or not np.all(np.isfinite(seconds)) or np.any(seconds < 0)):
        raise ValueError("invalid time/energy/look arrays or exposure")
    valid = seconds > 0
    if not np.any(valid):
        raise ValueError("no live exposure")
    flux, response = flux[valid], response[valid]
    if (not np.all(np.isfinite(flux)) or not np.all(np.isfinite(response))
            or np.any(flux < 0) or np.any(response < 0)):
        raise ValueError("invalid intensity or response during live exposure")
    return float(np.einsum("tel,tel,t->", flux, response, seconds[valid]))


def exit_survival(grid_links, start, cuts):
    """Independent killed-chain reference for the unequal-spacing rule.

    In diffusion-time units the continuum solves d_t f = d_xx f on (0,1)
    with absorbing ends. On N equal links each interior hop has rate N².
    An off-grid start has outgoing rates 2/[(l+r) l] and 2/[(l+r) r].
    That transient state has no incoming links: after the first jump
    the original nodal grid resumes. Propagate probability by exp(t Q)
    and sum the surviving interior mass. Boundary hops remove mass.
    """
    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import expm_multiply

    if grid_links < 2 or not 0 < start < 1:
        raise ValueError("invalid survival fixture")
    nodes = np.linspace(0., 1., grid_links+1)
    insertion = np.searchsorted(nodes, start)
    off_grid = nodes[insertion] != start
    size = grid_links-1+int(off_grid)
    q = lil_matrix((size, size))
    initial = np.zeros(size)
    for node in range(1, grid_links):
        index = node-1
        q[index, index] = -2*grid_links**2
        for destination in (node-1, node+1):
            if 0 < destination < grid_links:
                q[destination-1, index] = grid_links**2
    if off_grid:
        left, right = insertion-1, insertion
        dl, dr = start-nodes[left], nodes[right]-start
        for node, length in ((left, dl), (right, dr)):
            rate = 2/((dl+dr)*length)
            q[-1, -1] -= rate
            if 0 < node < grid_links:
                q[node-1, -1] = rate
        initial[-1] = 1.
    else:
        initial[insertion-1] = 1.
    q = q.tocsc()
    return np.array([expm_multiply(t*q, initial).sum() for t in cuts])


def screen_admission(package):
    """Verify the reviewed package and screen without reading science residuals.

    The pinned screen contains product metadata and upstream sizing. A file
    hash establishes identity only. The reviewed snapshot still lacks the
    PAS and MAG dispositions required to construct either model's source.
    Future instrument rulings require their own versioned evidence.
    """
    root = Path(package)
    fixture = qualification_fixture()
    for name, digest in fixture["event_screen"].items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"reviewed event record hash mismatch: {name}")
    manifest = json.loads((root/"DATA_MANIFEST.json").read_bytes())
    screen = json.loads((root/"derived/GEOMETRY_SCREEN.json").read_bytes())
    provenance = screen["provenance"]["script_sha256"]
    if hashlib.sha256((PHYSICS/"screen_solar_orbiter_20220831.py").read_bytes()).hexdigest() != provenance:
        raise ValueError("screen script differs from archived provenance")
    parents = {row["path"]: row for row in manifest["files"]}
    for name, digest in screen["inputs"].items():
        if name not in parents or parents[name].get("sha256") != digest:
            raise ValueError(f"screen parent differs from inventory: {name}")
        # Stream hashes: MAG burst files and SPICE kernels can exceed memory.
        if digest_file(root/name) != digest:
            raise ValueError(f"screen parent content mismatch: {name}")
    common = ["PAS Info=0 moments ruling", "MAG 0x20 shock and downstream mean-vector ruling",
              "admitted spatial gradient and shock source", "qualified native A and B owners"]
    return dict(screen_sha256=fixture["event_screen"], verified_parents=len(screen["inputs"]),
                pas_info_counts=screen["pas_mode_transitions"]["products"]["2022-08-31"]["info_counts"],
                rows={row: dict(status="SKIP", required=common+extra) for row, extra in
                      (("wave_excess", ["band-specific MAG and sideband contamination qualification"]),
                       ("outward_intensity", ["qualified look response and exposure"]),
                       ("energy_ratio", ["qualified responses for both energies"]))})


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen-package", type=Path, help="verify the pinned package and report admission")
    parser.add_argument("--slab-particles", nargs=2, type=int, metavar=("N_SPEED","N_PITCH"),
                        help="emit controlled stationary shell quadrature and physical counts")
    parser.add_argument("--input-receipt", type=Path, help="check a separately reviewed disposition receipt")
    parser.add_argument("--input-root", type=Path, help="root directory for the receipt's evidence")
    parser.add_argument("--receipt-sha256", help="expected SHA-256 from the independent review")
    args = parser.parse_args()
    if sum(bool(x) for x in (args.screen_package, args.slab_particles, args.input_receipt)) > 1:
        parser.error("choose only one report type")
    if bool(args.input_receipt) != bool(args.input_root) or bool(args.input_receipt) != bool(args.receipt_sha256):
        parser.error("an input receipt requires both --input-root and --receipt-sha256")
    if args.input_receipt:
        records = read_dispositions(args.input_receipt, args.input_root, args.receipt_sha256)
        report = {"receipt_sha256": args.receipt_sha256, "records": list(records.values())}
    elif args.screen_package:
        report = screen_admission(args.screen_package)
    else:
        report = controlled_deck()
        if args.slab_particles:
            report["particles"] = slab_particles(*args.slab_particles)
    print(json.dumps(report, indent=2, allow_nan=False))
