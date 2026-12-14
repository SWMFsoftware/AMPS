"""Reproduce the Bastille Day proposal's data inventory and boundary-only sizing.

Verify the pinned papers and small archive extracts specified in the proposal.
The only science value read from Figure 2 is a calibration-window marker. The
coverage checks never compute an interior wave spectrum or a validation score.
"""
import argparse
from bisect import bisect_left
import csv
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image


EXPECTED = {
    "iop04.pdf": "db18fb73a1f31f3871d90ac145d87afce9a3da8cd67a1b7a5cda6321c6e5dc59",
    "bamert2008.pdf": "1e5e02f86c28cc010929f747d748840c417676eb6c826a12ff56bd71cd905557",
    "mckenna-lawlor2002.pdf": "5b6348add005133c1d97cb963fe45c6c38b55dfe711ae33a10861bd22072a4b0",
    "ace-mag-ambient.csv": "c824947309595f4499f3bbbc933ab306c3225c69e4ebdd8205ef124ab515f71e",
    "ace-mag.csv": "e3e1e99f817997f227372c166cf31e2d28c20ec5e32478c8715e0f86b8beec02",
    "ace-pos.csv": "cefafb08dad56693303263ae3db1e6e1eaea9ce9d010338a53afa1d18a60fea5",
    "ace-swe.csv": "c24bec4cc7e9c457d56cbf90f5eb09433982fc475dfe0ba0865a4b79466b58d0",
    "soho-pm-ambient.csv": "c615d2749db58c3206dac3628a3ac6afc0f2bd4afbfa2a0804a0ce4a2e4b215c",
    "soho-pm.csv": "5e4fd74d07f6fe70bd60b205dd62c47173401bd5f01c1d7f89eba246db99ecdd",
}
STARTS = (585, 675, 765, 855)  # minutes UTC on 15 July; four original 90-min bins
# Review-9 display case and sensitivity grid. Neither is a calibrated
# applicability criterion. A value can be adopted only after the kinetic
# comparison bounds the attenuation error at the selected exposure.
DISPLAY_HARMONIC = 0.30
HARMONIC_SWEEP = (0.25, DISPLAY_HARMONIC, 0.35, 0.40, 0.50)


def load_csv(path):
    with path.open(newline="") as stream:
        return [(datetime.strptime(row[0], "%Y-%m-%dT%H:%M:%S.%fZ"),
                 [float(x) for x in row[1:]]) for row in csv.reader(stream)]


def boundary_marker(pdf):
    """Read the printed marker closest to 0.5 MeV in the upstream boundary panel.

    The two x ticks at k/k1=1,2 and adjacent y decades give a log-log map.
    Coordinates use the original bitmap so PDF rendering DPI cannot move them.
    The rectangle excludes the neighboring markers. Its median ink position is
    a planning estimate; error bars and aperture uncertainty enter scoring.
    """
    with tempfile.TemporaryDirectory() as folder:
        prefix = Path(folder) / "fig"
        subprocess.run(["pdfimages", "-f", "3", "-l", "3", "-png", str(pdf), str(prefix)],
                       check=True)
        with Image.open(str(prefix) + "-000.png") as image:
            if image.size != (1736, 2099):
                raise ValueError("unexpected Figure 2 source raster")
            patch = np.asarray(image.convert("L"))[510+228:510+254, 472:495]
    ys, xs = np.nonzero(patch < 128)
    x, y = 472+float(np.median(xs)), 228+float(np.median(ys))
    return 2**((x-360.5)/(596-360.5)), 10**(-3-(y-229)/(305-229))



def transient_sizing(h, g, speed_km_s, dx, dt, length=2., distance_scale=1., particle_speed=None):
    """Solve the proposed step-source slab in AU and hours; no observed targets enter.

    f=F/F_b and p=P/P_inf. Implicit diffusion uses the harmonic face mean
    of kappa=U/(h*p); centred U*f_z transports particles toward the shock.
    Incoming waves propagate at -C. Holding f fixed over a characteristic
    gives Delta p=g*(f(z)-f(z+C*dt)); use the time-averaged endpoint profiles.
    The far boundary is fixed to f=0,p=1 and is independently extended below.
    """
    from scipy.linalg import solve_banded
    u = speed_km_s*3600/149597870.7
    c = (speed_km_s-103.)*3600/149597870.7  # declared historical sizing background
    z = np.linspace(0., length, round(length/dx)+1)
    f, p = np.zeros_like(z), np.ones_like(z)
    f[0] = 1.
    values = {}
    # Size the transient overshoot against the steady live profile on the
    # same spatial mesh. The maximum over all times/cells and a value at a
    # designated observation cut answer different questions.
    steady = np.exp(-h*z)/(1+g*(-np.expm1(-h*z)))
    max_overshoot = 0.
    t = 0.
    for end, distance in ((23.6, .088), (25.1, .044)):
        distance *= distance_scale
        while t < end:
            step = min(end-t, dt)
            face = (2*u/h)/(p[1:]+p[:-1])/dx**2
            left = step*(face[:-1]-u/(2*dx))
            right = step*(face[1:]+u/(2*dx))
            matrix = np.zeros((3, len(left)))
            matrix[1] = 1+left+right
            matrix[0, 1:] = -right[:-1]
            matrix[2, :-1] = -left[1:]
            rhs = f[1:-1].copy()
            rhs[0] += left[0]
            new = f.copy()
            new[1:-1] = solve_banded((1, 1), matrix, rhs)
            avg = (new+f)/2
            upstream = z+c*step
            p = np.interp(upstream, z, p)+g*(avg-np.interp(upstream, z, avg))
            f = new
            max_overshoot = max(max_overshoot, float(np.max(f-steady)))
            t += step
        row = dict(f=float(np.interp(distance,z,f)),p=float(np.interp(distance,z,p)))
        if particle_speed is not None:
            # The transient diffusion flux is -κ F_z, κ=U/(h*p). The
            # gradient is per AU, so U and particle speed can both use km/s.
            gradient = np.interp(distance, z, np.gradient(f, z))
            row["live_local_harmonic"] = 3*speed_km_s*abs(gradient)/(h*row["p"]*row["f"]*particle_speed)
        values[str(end)] = row
    values["max_profile_overshoot_F_over_Fb_through_25.1h"] = max_overshoot
    return values



def pooled_components(modes):
    """Pool complex 3-vectors over frequency, for a single exposure or a batch.

    modes has final axes (Fourier bin, GSE component). The complex outer
    products retain relative phases. Their common PSD normalization cancels
    in both trace participation and squared coherence. The same estimator
    is used on the eligible exposure and each simulated control.
    """
    cross = modes.conj().swapaxes(-2, -1) @ modes
    auto = cross.diagonal(axis1=-2, axis2=-1).real
    if np.any(auto <= 0):
        raise ValueError("pooled coherence undefined for zero component power")
    coherence = abs(cross)**2/(auto[..., :, None]*auto[..., None, :])
    i, j = np.triu_indices(3, 1)
    fractions = np.linalg.eigvalsh(cross)[..., ::-1]/auto.sum(axis=-1, keepdims=True)
    return fractions, 1/(fractions**2).sum(axis=-1), coherence[..., i, j]


def blind_ambient_sizing(observed_max_coherence):
    """Sampling-only experiment. The ambient statistic sets only a tail threshold.

    Create three independent equal-power Gaussian components on the native
    338-point periodic grid. Their one-sided trace has S(f)=(f/f_p)^(-5/3).
    This favorable case isolates taper correlations and the lever arm. It
    excludes unknown low-frequency leakage from outside a finite record,
    anisotropic component powers, spectral curvature and measurement bias.
    """
    from scipy.special import digamma
    n, dt, pivot, seed = 338, 16., .0012, 20000715
    f = np.fft.rfftfreq(n,dt)
    rng = np.random.default_rng(seed)
    shape = np.ones_like(f)
    shape[1:] = (f[1:]/pivot)**(-5/3)
    taper = .5-.5*np.cos(2*np.pi*np.arange(n)/n)
    draws = []
    # Use the identical Gaussian samples for both component-covariance
    # scenarios. A perfectly coherent three-component trace has the same
    # relative band-power scatter as one component. The equal independent
    # trace gives the favorable limit. Neither assumes a measured covariance.
    single_component = []
    null_ranks, null_pairs = [], []
    for _ in range(64):
        white = rng.standard_normal((128,3,n))
        series = np.fft.irfft(np.fft.rfft(white)*np.sqrt(shape), n=n)
        series -= series.mean(axis=-1,keepdims=True)
        modes = np.fft.rfft(series*taper)
        # The independent equal-power control has population rank three
        # and zero true pair coherence. Use the seven *correlated* measured
        # indices, with the identical taper, to expose the finite-sample bias.
        _, rank, pairs = pooled_components(modes[:,:,4:11].swapaxes(-2, -1))
        null_ranks.append(rank)
        null_pairs.append(pairs)
        power = abs(modes)**2 / np.sum(taper*taper)
        draws.append(power.mean(axis=1))
        single_component.append(power[:,0,:])
    log_trace = np.log(np.concatenate(draws)) - (digamma(3)-math.log(3))
    # The periodic Hann window mixes the expected powers of three neighboring
    # Fourier bins in the ratio 1:4:1. Fit the log slope and intercept to this
    # folded expectation. Interior complex Gaussian trace powers have Gamma
    # shape 3, giving the mean-log correction applied above.
    def fit(indices, fixed, log_spectrum=log_trace):
        x = np.log(f[indices]/pivot)
        slope = np.full(len(log_trace),-5/3)
        y = log_spectrum[:,indices]
        for _ in range(5):
            correction = np.log(((1-1/indices)**slope[:,None]+4+
                                 (1+1/indices)**slope[:,None])/6)
            corrected = y-correction
            if not fixed:
                slope = np.sum(corrected*(x-x.mean()),axis=1)/np.sum((x-x.mean())**2)
        intercept = np.mean(corrected-slope[:,None]*x,axis=1)
        # Integrate fitted PSD over the entire scored octave about 9 mHz.
        # In log-frequency coordinates the measure df contributes +1 to
        # the exponent. The common bandwidth factor cancels in the ratio.
        a = math.log(2)/2
        def log_octave(s):
            t = (s+1)*a
            ratio = np.ones_like(t)
            np.divide(np.sinh(t),t,out=ratio,where=t!=0)
            return s*math.log(.009/pivot)+np.log(ratio)
        error = intercept+log_octave(slope)-log_octave(np.array(-5/3))
        return dict(first_j=int(indices[0]),last_j=int(indices[-1]),ordinates=len(indices),
                    slope_sd=float(slope.std(ddof=1)),log_power_sd=float(error.std(ddof=1)),
                    log_power_error_p025_p975=np.percentile(error,[2.5,97.5]).tolist())
    band_sampling = {}
    for width_name, octaves in (("octave", 1.), ("third_octave", 1./3)):
        half_ratio = 2**(octaves/2)
        indices = np.flatnonzero((f >= .009/half_ratio) & (f < .009*half_ratio))
        scenarios = {}
        for name, spectra in (("independent_trace", draws), ("coherent_trace", single_component)):
            # The frequency-bin width is common and drops out of these log
            # ratios. Match the first two moments of scaled chi-square power
            # (nu = 2 mean^2/variance) and also report empirical quantiles.
            band = np.concatenate([s[:,indices].sum(axis=1) for s in spectra])
            log_error = np.log(band/np.median(band))
            scenarios[name] = dict(effective_dof=float(2*(band.mean()/band.std(ddof=1))**2),
                detection_log_upper_p975=float(np.quantile(log_error, .975)),
                support_log_error_bonferroni_8=np.quantile(log_error, [.05/16, 1-.05/16]).tolist())
        band_sampling[width_name] = dict(ordinates=len(indices), **scenarios)
    # If the calibration trace is effectively rank one as well, its fitted
    # level is noisier. The log-Gamma correction now uses shape one. Carry
    # this scenario alongside the equal-power trace when pricing a slope prior.
    log_single = np.log(np.concatenate(single_component)) - digamma(1)
    ranks = np.concatenate(null_ranks)
    pairs = np.concatenate(null_pairs)
    # The three pairs are exchangeable under this null. Compare a given pair
    # and the largest of three separately; only the latter accounts for
    # picking the largest measured pair after inspecting all three.
    coherence_null = dict(true_rank=3, true_pair_coherence=0, first_j=4, last_j=10,
        estimated_rank_p05_median_p95=np.quantile(ranks,[.05,.5,.95]).tolist(),
        marginal_pair_mean=float(pairs.mean()), marginal_pair_p95=float(np.quantile(pairs,.95)),
        observed_max_coherence=observed_max_coherence,
        marginal_fraction_ge_observed_max=float(np.mean(pairs >= observed_max_coherence)),
        any_pair_fraction_ge_observed_max=float(np.mean(pairs.max(axis=1) >= observed_max_coherence)))
    return dict(seed=seed, draws=len(log_trace), band_sampling=band_sampling,
                pooled_component_null=coherence_null,
                narrow_fixed_coherent=fit(np.arange(4,11),True,log_single),
                historical_free=fit(np.arange(5,11),False),
                narrow_free=fit(np.arange(4,11),False),narrow_fixed=fit(np.arange(4,11),True),
                wider_free=fit(np.arange(5,34),False))


def window_background(plasma, field):
    """Compare available record values; no wave powers or energetic counts enter.

    In GSE the radial axis is parallel to X. The acute angle of the mean
    vector uses |<Bx>|/|<B>|, whereas the median magnitude uses individual
    vectors. Keep repeated plasma values and report their distinct count.
    """
    def valid(rows):
        triples = np.asarray([v[:3] for _, v in rows])
        return triples[np.all(np.isfinite(triples) & (triples != -1e31), axis=1)]

    moments, vectors = valid(plasma), valid(field)
    mean_b = vectors.mean(axis=0)
    cosine = abs(mean_b[0])/np.linalg.norm(mean_b)
    return dict(plasma_records=len(moments), distinct_triplets=len(np.unique(moments, axis=0)),
                speed_min_median_max_km_s=np.percentile(moments[:,0],[0,50,100]).tolist(),
                density_min_median_max_cm3=np.percentile(moments[:,1],[0,50,100]).tolist(),
                median_thermal_speed_km_s=float(np.median(moments[:,2])),
                median_B_nT=float(np.median(np.linalg.norm(vectors,axis=1))),
                mean_B_GSE_nT=mean_b.tolist(),
                mean_field_acute_radial_angle_deg=math.degrees(math.acos(np.clip(cosine,0,1))))


def shock_ramp(field, plasma, positions):
    """Evaluate the two published normals using only timing and GSE ephemerides.

    These four UTC epochs bracket the observed steps in the pinned products.
    Treat the crossing as anywhere between consecutive samples. The lag
    extrema use opposite ends of the two brackets. Project the spacecraft
    displacement onto the unit outward normal at a common near-ramp epoch.
    """
    def bracket(rows, start, end):
        endpoints = [datetime.fromisoformat("2000-07-15T" + s) for s in (start, end)]
        pair = [(t, v) for t, v in rows if endpoints[0] <= t <= endpoints[1]]
        if [t for t, v in pair] != endpoints:
            raise ValueError("shock bracket must contain exactly its two endpoint records")
        return pair

    ace = bracket(field, "14:16:19", "14:16:35")
    soho = bracket(plasma, "14:17:36", "14:18:06")
    lag = [(soho[0][0]-ace[1][0]).total_seconds(), (soho[1][0]-ace[0][0]).total_seconds()]
    # At the last pre-ramp SOHO epoch the nearest ACE position is 3 s away.
    # HAPI SOHO predicted positions use Earth radii (6378 km), ACE uses km.
    t_soho, pm = soho[0]
    t_ace, pos_ace = min(positions, key=lambda r: abs(r[0]-t_soho))
    displacement = 6378*np.array(pm[3:]) - np.array(pos_ace)
    return dict(ace_utc=[t.isoformat() for t,v in ace], ace_B_nT=[float(np.linalg.norm(v)) for t,v in ace],
                soho_utc=[t.isoformat() for t,v in soho], soho_speed_km_s=[v[0] for t,v in soho],
                lag_interval_s=lag, position_epochs_utc=[t_ace.isoformat(), t_soho.isoformat()],
                soho_minus_ace_GSE_km=displacement.tolist())


def ambient_component_coherence(rows):
    """Pool the seven calibration frequencies before measuring GSE component coherence.

    A single Fourier vector always gives unit pairwise coherence. Pool its
    Hermitian outer product over the declared Hann bins, retaining complex
    cross phases. Common PSD units cancel from the normalized diagnostics.
    Window leakage correlates nearby bins, so these describe this exposure
    and cannot by themselves determine a sampling distribution.
    """
    vectors = np.array([v for t, v in rows])
    if not np.all(np.isfinite(vectors)) or np.any(vectors == -1e31) or any(
            (b[0]-a[0]).total_seconds() != 16 for a, b in zip(rows, rows[1:])):
        raise ValueError("ambient Hann estimator requires complete, regular 16 s calibration data")
    n = len(rows)
    taper = .5 - .5*np.cos(2*np.pi*np.arange(n)/n)
    modes = np.fft.rfft((vectors-vectors.mean(axis=0))*taper[:,None], axis=0)[4:11]
    fractions, rank, pairs = pooled_components(modes)
    return dict(first_j=4, last_j=10, squared_coherence_xy_xz_yz=pairs.tolist(),
                eigenvalue_fractions=fractions.tolist(), effective_components=float(rank))


def ramp_fields(field, ramp, boundary):
    """Use half-open UTC windows on either side of the ACE ramp, apart from its transition.

    Magnetic coplanarity makes n parallel to (Bu × Bd) × (Bd − Bu).
    Orient it outward (negative GSE X). A degenerate pair has no normal.
    Keep the ramp and boundary pitch axes separate, even for the same normal.
    """
    first, last = map(datetime.fromisoformat, ramp["ace_utc"])
    displacement = np.array(ramp["soho_minus_ace_GSE_km"])
    result = {}
    for minutes in (2, 5, 10, 15):
        width = timedelta(minutes=minutes)
        up = np.array([v for t, v in field if first-width <= t < first])
        down = np.array([v for t, v in field if last <= t < last+width])
        bu, bd = up.mean(axis=0), down.mean(axis=0)
        raw = np.cross(np.cross(bu, bd), bd-bu)
        if not np.linalg.norm(raw) or raw[0] == 0:
            raise ValueError("coplanarity normal has no defined outward orientation")
        normal = -np.sign(raw[0])*raw/np.linalg.norm(raw)
        def angle(b):
            return math.degrees(math.acos(np.clip(abs(normal@b)/np.linalg.norm(b), 0, 1)))
        lag = float(normal@displacement)/1150
        result[str(minutes)] = dict(up_samples=len(up), down_samples=len(down),
            upstream_GSE_nT=bu.tolist(), downstream_GSE_nT=bd.tolist(), normal_GSE=normal.tolist(),
            lag_s=lag, inside_timing_bracket=bool(ramp["lag_interval_s"][0] <= lag <= ramp["lag_interval_s"][1]),
            theta_shock_deg=angle(bu), theta_boundary_deg=angle(boundary))
    return result


def frozen_cut(h, speed_km_s, distance, age, particle_speed):
    """Outer or inner frozen step-source cut and its local diffusive anisotropy.

    d is in AU, t in hours and h in inverse AU. For f = F/F_b write the
    half-line solution as f = Φ(-√2 x+) + exp(-hd) Φ(-√2 x-), with
    x±=(d±Ut)/w, w=2√(Ut/h). Differentiation and x+²−x-²=hd give
    -f_d = 2 exp(-x+²)/(√π w) + h exp(-hd) Φ(-√2 x-).
    Work with logarithms and normalize the flux by f at the same cut.
    """
    from scipy.special import log_ndtr
    travel = speed_km_s*3600/149597870.7*age
    width = 2*np.sqrt(travel/h)
    plus = (distance+travel)/width
    minus = (distance-travel)/width
    tail = -h*distance + log_ndtr(-math.sqrt(2)*minus)
    log_f = np.logaddexp(log_ndtr(-math.sqrt(2)*plus), tail)
    log_slope = np.logaddexp(np.log(2/(math.sqrt(math.pi)*width))-plus**2, np.log(h)+tail)
    return -log_f, 3*speed_km_s/(h*particle_speed)*np.exp(log_slope-log_f)


def steady_boundary_sizing(pitch_cells, drift_ratio, shock_to_near, near_to_outer):
    """Compare two source placements for the same steady, frozen half-space.

    Distances use lambda_parallel, u=U/v is positive, and mu points upstream.
    With speed fixed, (mu-u) f_x = [(1-mu^2) f_mu / 2]_mu. The upstream
    reservoir supplies unit phase density on incoming characteristics at x=0.
    Particles crossing back leave the domain. This is one boundary hypothesis.
    """
    from scipy.linalg import eig, solve
    edges = np.linspace(-1., 1., pitch_cells+1)
    width = 2./pitch_cells
    mu = (edges[1:]+edges[:-1])/2
    # Finite-volume pitch flux vanishes at +/-1. Each interior face couples
    # both neighbors with equal conductance, preserving the angular mean.
    links = (1-edges[1:-1]**2)/(2*width**2)
    collision = np.diag(links, 1)+np.diag(links, -1)
    collision -= np.diag(collision.sum(axis=1))
    # Modes evolve as exp(rate*x). The zero mode is a constant population
    # at infinity. Set it and the growing modes to zero for an empty upstream
    # reservoir. Solve the remaining amplitudes using the incoming half range.
    rates, modes = eig(collision, np.diag(mu-drift_ratio))
    if not np.isfinite(rates).all() or np.any(rates.imag != 0):
        raise ValueError("steady half-space needs finite real spatial modes")
    decaying = rates.real < 0
    decaying[np.argmin(abs(rates))] = False
    incoming = mu > drift_ratio
    if np.count_nonzero(decaying) != np.count_nonzero(incoming):
        raise ValueError("steady half-space mode count differs from incoming pitches")
    rates = rates.real[decaying]
    modes = modes[:, decaying].real
    coefficients = solve(modes[incoming], np.ones(np.count_nonzero(incoming)))
    angular_mean = modes.mean(axis=0)*coefficients

    def attenuation(start):
        near = angular_mean @ np.exp(rates*start)
        outer = angular_mean @ np.exp(rates*(start+near_to_outer))
        return math.log(near/outer)

    # Each comparison uses two angular means. Even at the reservoir the mean
    # includes the outgoing half range and differs from the imposed inflow.
    # Far inside the precursor only its slowest decaying mode survives.
    diffusive = 3*drift_ratio*near_to_outer
    return dict(source_angular_mean_over_incoming=float(angular_mean.sum()),
        diffusive_attenuation=diffusive,
        kinetic_minus_diffusive_source_at_near=attenuation(0.)-diffusive,
        kinetic_minus_diffusive_source_at_shock=attenuation(shock_to_near)-diffusive,
        kinetic_minus_diffusive_far_interior=-rates.max()*near_to_outer-diffusive)


def timing_geometry(ramp, fields, h, resolution, particle_speed):
    """Sample the whole planar lag strip inside the assumed outward cone.

    Let e be the unit SOHO-minus-ACE baseline. The time delay fixes only
    q = n.e = Vshock*lag/|baseline|. For each q, the outward cone clips a
    circle to an azimuthal arc. Include the two lag edges and both arc ends.
    dOmega = dq dphi gives solid-angle quantiles, with no likelihood implied.
    """
    radial = np.array([-1., 0., 0.])
    displacement = np.array(ramp["soho_minus_ace_GSE_km"])
    length = np.linalg.norm(displacement)
    e = displacement/length
    across = radial-(radial@e)*e
    across /= np.linalg.norm(across)
    perpendicular = np.cross(e, across)
    q = np.linspace(*(1150*np.array(ramp["lag_interval_s"])/length), resolution)[:,None]
    radius = np.sqrt(1-q*q)
    cap = (math.cos(math.pi/4)-q*(radial@e))/(radius*(radial@across))
    if np.any(cap >= 1):
        raise ValueError("expected a nonempty arc at each lag in the pinned geometry")
    extent = np.arccos(np.maximum(-1, cap))
    phi = extent*np.linspace(-1, 1, 2*resolution-1)
    n = (q[:,:,None]*e + radius[:,:,None]*(np.cos(phi)[:,:,None]*across
                                         + np.sin(phi)[:,:,None]*perpendicular)).reshape(-1,3)
    # Trapezoidal weights in q and normalized azimuth, with the Jacobian
    # extent(q). The factor common to every sample cancels in the percentiles.
    weights = np.broadcast_to(extent, phi.shape).copy()
    weights[[0,-1],:] *= .5
    weights[:,[0,-1]] *= .5
    weights = weights.ravel()
    result = {}
    for name, field in fields.items():
        projection = n @ (field/np.linalg.norm(field))
        cosine = abs(projection)
        angles = np.degrees(np.arccos(np.clip(cosine, 0, 1)))
        order = np.argsort(angles)
        cdf = np.cumsum(weights[order])/weights.sum()
        summary = dict(theta_min_p05_p95_max_deg=[float(angles.min()),
            *np.interp([.05,.95], cdf, angles[order]).tolist(), float(angles.max())])
        # Keep all normal directions in the area denominator. Compare in
        # normal-speed units first, so a perpendicular tube is rejected
        # without ever dividing by zero. Domain screening precedes the PDE.
        normal_speed = 1150+577*n[:,0]
        def above(limit):
            return 3*normal_speed > limit*particle_speed*cosine
        rejected = above(DISPLAY_HARMONIC)
        nonzero = cosine > 0
        finite_speed = normal_speed[nonzero]/cosine[nonzero]
        singular = projection.min() <= 0 <= projection.max()
        upper_speed = None if singular else float(finite_speed.max())
        summary.update(U_min_max_km_s=[float(finite_speed.min()), upper_speed],
            harmonic_min_max=[float(3*finite_speed.min()/particle_speed),
                              None if singular else 3*upper_speed/particle_speed],
            model_not_applicable_solid_angle_fraction=float(weights[rejected].sum()/weights.sum()),
            fraction_harmonic_above_half=float(weights[above(.5)].sum()/weights.sum()),
            fraction_harmonic_above_one=float(weights[above(1.)].sum()/weights.sum()))

        # Evaluate the analytic frozen solution once per candidate normal.
        # Distance, speed and local F gradient must come from the SAME normal.
        # Report the solid angle against the whole timing strip, including
        # any normal already removed by the steady screen. An empty set has
        # no extremum. The maximum over retained grid points is an edge
        # diagnostic and cannot bound the unsampled physical attenuation.
        candidate = ~above(max(HARMONIC_SWEEP))
        u = normal_speed[candidate]/cosine[candidate]
        distance = .088*(1150/1219)/cosine[candidate]
        attenuation, local = frozen_cut(h*u/592, u, distance, 23.6, particle_speed)
        sweep = {}
        for limit in HARMONIC_SWEEP:
            keep = (~above(limit)[candidate]) & (local <= limit)
            fitted = attenuation[keep]
            sweep[f"{limit:.2f}"] = dict(
                excluded_solid_angle_fraction=float(1-weights[candidate][keep].sum()/weights.sum()),
                sampled_attenuation_min_max=[float(fitted.min()), float(fitted.max())] if fitted.size else None)
        summary["outer_frozen_cutoff_sweep"] = sweep
        display = sweep[f"{DISPLAY_HARMONIC:.2f}"]
        summary["admitted_outer_frozen_attenuation_min_max"] = display["sampled_attenuation_min_max"]
        summary["outer_frozen_not_applicable_fraction"] = display["excluded_solid_angle_fraction"]
        result[name] = summary
    return result


def preflight(root):
    for name, digest in EXPECTED.items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source changed: {name}; review before reproducing")
    # A separate, calibration-only time window supplies the low-frequency
    # background. Keep its timestamps and finite-vector count independent of
    # the event windows. Nonfill status does not qualify a magnetic spectrum.
    ambient_rows = load_csv(root/"ace-mag-ambient.csv")
    ambient_window = dict(records=len(ambient_rows), first=ambient_rows[0][0].isoformat(),
                          last=ambient_rows[-1][0].isoformat(), nonfill=sum(
                              all(math.isfinite(x) and x != -1e31 for x in v) for _,v in ambient_rows))
    plasma = load_csv(root/"soho-pm-ambient.csv")
    good_pm = [row[:3] for _,row in plasma if all(math.isfinite(v) and v!=-1e31 for v in row[:3])]
    magnitudes = np.linalg.norm(np.array([row for _,row in ambient_rows]),axis=1)
    ambient_window.update(plasma_records=len(plasma),plasma_complete=len(good_pm),
        plasma_distinct_triplets=len(set(map(tuple,good_pm))),
        plasma_median_speed_density_thermal=np.median(good_pm,axis=0).tolist(),
        maximum_plasma_timestamp_gap_s=max((b[0]-a[0]).total_seconds() for a,b in zip(plasma,plasma[1:])),
        median_B_nT=float(np.median(magnitudes)),half_median_B_nT=[
            float(np.median(part)) for part in np.array_split(magnitudes,2)])
    ambient_window["half_mean_B_nT"] = [float(np.mean(part)) for part in np.array_split(magnitudes,2)]
    ambient_window["component_coherence"] = ambient_component_coherence(ambient_rows)
    # Sizing only: radial, spacecraft-relative wind and proton-only density.
    # For a parallel wave, k/k1=2*pi*f/(k1*abs(Vrel.b + sigma*vA)).
    # A 16 s coincidence limit keeps the large gaps out of the calculation.
    pm_times = [t for t,_ in plasma]
    speeds = {1:[], -1:[]}
    for epoch,vector in ambient_rows:
        i = bisect_left(pm_times,epoch)
        t, row = min(plasma[max(i-1,0):i+1], key=lambda pair:abs((pair[0]-epoch).total_seconds()))
        if abs((t-epoch).total_seconds())>16 or min(row[:2])<=0:
            continue
        magnitude = np.linalg.norm(vector)
        radial_projection = -row[0]*vector[0]/magnitude
        alfven = magnitude*1e-9/math.sqrt(1.256637062e-6*1.67262192369e-27*row[1]*1e6)/1000
        for sign in speeds:
            speeds[sign].append(abs(radial_projection+sign*alfven))
    ambient_window["radial_mapping_sizing"] = {
        str(sign):dict(matches=len(values),median_abs_W_km_s=float(np.median(values)),
                       narrow_x_at_median_W=(2*np.pi*np.array([4,10])/
                           (338*16*6.37e-8*1000*np.median(values))).tolist())
        for sign,values in speeds.items()}
    backgrounds = {"ambient": window_background(plasma, ambient_rows)}
    event_pm = load_csv(root/"soho-pm.csv")
    event_field = load_csv(root/"ace-mag.csv")
    for label, minute in zip(("outer", "inner", "boundary"), STARTS[:3]):
        def in_window(rows):
            return [(t,v) for t,v in rows if minute <= 60*t.hour+t.minute < minute+90]
        backgrounds[label] = window_background(in_window(event_pm), in_window(event_field))
    coverage = {}
    for name in ("ace-mag.csv", "ace-swe.csv", "soho-pm.csv", "ace-pos.csv"):
        data = load_csv(root/name)
        coverage[name] = []
        for minute in STARTS:
            rows = [v for t, v in data if minute <= 60*t.hour+t.minute < minute+90]
            # The pinned HAPI products define -1e31 as the fill value.
            # A finite nonfill is an availability count, not a quality grade.
            coverage[name].append({"records": len(rows), "complete_nonfill": sum(
                all(math.isfinite(x) and x != -1e31 for x in row) for row in rows)})
            if name == "soho-pm.csv":
                coverage[name][-1]["distinct_speed_density_thermal_triplets"] = len({tuple(row[:3]) for row in rows})
    # Boresight points toward the source of the detected particles; their
    # velocity points oppositely. Use each boundary field, never a fitted pitch.
    field = np.array([v for t,v in load_csv(root/"ace-mag.csv") if 765 <= t.hour*60+t.minute < 855])
    look = np.array([math.cos(math.radians(37)), -math.sin(math.radians(37)), 0])
    pitch = -(field@look)/np.linalg.norm(field,axis=1)
    angle = np.degrees(np.arccos(np.clip(abs(pitch),0,1)))
    pointing = dict(angle_p10_median_p90_deg=np.percentile(angle,[10,50,90]).tolist(),
                    fraction_within_50_deg=float(np.mean(angle<=50)),median_particle_mu=float(np.median(pitch)))
    flipped_look = look * [1, -1, 1]
    flipped_cos = abs(field@flipped_look)/np.linalg.norm(field, axis=1)
    pointing["flipped_y_median_angle_deg"] = float(np.median(np.degrees(np.arccos(np.clip(flipped_cos,0,1)))))
    # The paper's angle is to the field line. Fold the signed projection for
    # the acute viewing angle but retain the polarity for particle pitch and
    # for the full 3-D rotation between the two exposure-mean GSE vectors.
    ambient_field = np.array([v for t,v in ambient_rows])
    ambient_cos = abs(ambient_field@look)/np.linalg.norm(ambient_field,axis=1)
    ambient_angle = np.degrees(np.arccos(np.clip(ambient_cos,0,1)))
    pointing["ambient_median_angle_deg"] = float(np.median(ambient_angle))
    pointing["ambient_fraction_within_50_deg"] = float(np.mean(ambient_angle <= 50))
    b0, bb = (np.array(backgrounds[name]["mean_B_GSE_nT"]) for name in ("ambient", "boundary"))
    pointing["ambient_to_boundary_rotation_deg"] = math.degrees(math.acos(np.clip(
        (b0@bb)/(np.linalg.norm(b0)*np.linalg.norm(bb)), -1, 1)))
    positions = load_csv(root/"ace-pos.csv")
    ramp = shock_ramp(event_field, event_pm, positions)
    times = [t for t, _ in positions]
    separation = []
    for t, pm in load_csv(root/"soho-pm.csv"):
        i = bisect_left(times, t)
        near = min(positions[max(0, i-1):i+1], key=lambda row: abs((row[0]-t).total_seconds()))
        # Both positions are in GSE. SOHO supplies predicted positions in 6378-km Earth radii; ACE uses km.
        separation.append(np.linalg.norm(np.array(near[1])-6378*np.array(pm[3:]))/149597870.7)

    k, boundary = boundary_marker(root/"iop04.pdf")
    # P is the one-dimensional magnetic PSD divided by a fixed B_ref^2,
    # in metres. F is in the authors' velocity-space units. The theoretical
    # coefficients below precede the empirical prefactor fits in section 3.
    ambient = 2e5*k**(-5/3)/10**2
    gamma = 5e7*k**-6
    h = 1.65*k**(4/3)  # AU^-1
    g = gamma*boundary/ambient
    predictions = []
    for distance in (.022, .066, .110):
        dz = distance-.022
        frozen = boundary*math.exp(-h*dz)
        live = frozen/(1+g*(-math.expm1(-h*dz)))
        predictions.append({"z_AU": distance, "F_live": live, "F_frozen": frozen,
                            "P_live_over_ambient": 1+gamma*live/ambient})
    # Fixed published-profile diagnostic only. With steady excess proportional
    # to F, the share accumulated upstream of cap Z is F(Z)/F(z). Replacing
    # that cap's inflow by ambient subtracts Gamma F(Z) from total wave power.
    cap_sensitivity = []
    def profile(z):
        optical_depth = h*(z-.022)
        return math.exp(-optical_depth)/(1+g*(-math.expm1(-optical_depth)))
    for z in (.066, .110):
        for cap in (.21, .50):
            excess = g*profile(z)
            removed = g*profile(cap)
            cap_sensitivity.append(dict(z_AU=z, cap_AU=cap,
                share_of_excess_beyond_cap=removed/excess,
                log_total_power_loss=-math.log1p(-removed/(1+excess))))
    # With constant ambient diffusivity and inward speed U the frozen event
    # component obeys F_t = kappa F_zz + U F_z on the upstream half-line.
    # For a step boundary and zero initial population the two erfc terms
    # below are the exact solution. The first argument contains +U*t: drift
    # is toward the source. This independent transient anchor does not assume
    # the live arm follows either a truncated steady profile or the same kappa.
    frozen_age = []
    for z, age_h in ((.066, 25.1), (.110, 23.6)):
        for speed_km_s in (592., 640.):
            speed = speed_km_s*3600/149597870.7  # AU/h
            diffusivity = speed/h  # AU^2/h, using historical h only for sizing
            d = z-.022
            width = 2*math.sqrt(diffusivity*age_h)
            steady = math.exp(-h*d)
            transient = .5*(math.erfc((d+speed*age_h)/width)
                            +steady*math.erfc((d-speed*age_h)/width))
            if not 0 < transient < steady < 1:
                raise ValueError("frozen step-source transient outside analytical bounds")
            frozen_age.append(dict(z_AU=z, age_h=age_h, speed_km_s=speed_km_s,
                frozen_F_over_boundary=transient, steady_F_over_boundary=steady,
                relaxation_h=diffusivity/speed**2))
    transients = {str(u): {name:transient_sizing(h,g,u,dx,dt,length)
                            for name,dx,dt,length in (("coarse",.002,.025,2.),
                                                     ("fine",.001,.0125,2.),
                                                     ("extended",.001,.0125,3.))}
                  for u in (592.,640.)}
    # Blind geometry sensitivity only. x is sunward in GSE. For each outward
    # shock normal, project the spacecraft sweeping speed and the plasma-frame
    # intersection speed separately onto the same stationary field line.
    coplanarity = ramp_fields(event_field, ramp, bb)
    axes = {name: np.array(backgrounds[name]["mean_B_GSE_nT"]) for name in ("boundary", "outer", "inner")}
    axes.update({"ramp_"+m+"min": np.array(row["upstream_GSE_nT"]) for m, row in coplanarity.items()})
    # Use the boundary marker's nominal channel energy for the screen. For
    # kinetic energy E, v/c = sqrt(x*(2+x))/(1+x), x = E/(m_p c^2).
    energy_mev = 1/k**2
    energy_ratio = energy_mev/938.27208816
    particle_speed = 299792.458*math.sqrt(energy_ratio*(2+energy_ratio))/(1+energy_ratio)
    geometries = {}
    wind_normal = [-.93,.26,.26]
    # Preserve the original Wind keys for independent receipt comparisons.
    # The lag supplies a normal constraint, independent of the tube's field.
    cases = [("Wind" if field == "boundary" else "Wind_"+field.replace("ramp_", ""),
              wind_normal, field) for field in axes]
    cases.append(("ACE_Wind", [-.84,.50,.21], "boundary"))
    for name, vector, field_name in cases:
        normal = np.array(vector)/np.linalg.norm(vector)
        mean_b = axes[field_name]/np.linalg.norm(axes[field_name])
        cosine = abs(normal@mean_b)
        speed = (1150 - normal@np.array([-577.,0.,0.]))/cosine
        distance_scale = (1150/1219)/cosine
        # Fix all other historical sizing inputs: h ∝ U and Gamma ∝ 1/U.
        local_h = h*speed/592
        lag = float(normal@ramp["soho_minus_ace_GSE_km"])/1150
        low, high = ramp["lag_interval_s"]
        harmonic = 3*speed/particle_speed
        # In the planar, radial, frozen-in construction, spacecraft exposure
        # samples upstream plasma advected over U_sw.n * Delta t while the
        # shock sweeps V_sh,n * Delta t. The ratio is the accessible normal
        # length fraction (also the length fraction along a straight tube).
        row_geometry = dict(speed_km_s=speed, distance_scale=distance_scale, field=field_name,
            predicted_lag_s=lag, inside_ramp_bracket=bool(low <= lag <= high),
            theta_Bn_deg=math.degrees(math.acos(cosine)), first_harmonic=harmonic,
            frozen_in_sampled_fraction=float(-577*normal[0]/1150),
            within_display_steady_limit=bool(harmonic <= DISPLAY_HARMONIC))
        geometries[name] = row_geometry
        if not row_geometry["inside_ramp_bracket"] or not row_geometry["within_display_steady_limit"]:
            continue
        cuts = transient_sizing(local_h,g*592/speed,speed,.001,.0125,distance_scale=distance_scale,
                                particle_speed=particle_speed)
        for age, gap in ((23.6,.088), (25.1,.044)):
            row = cuts[str(age)]
            d = gap*distance_scale
            attenuation, local_harmonic = frozen_cut(local_h, speed, d, age, particle_speed)
            row["frozen_local_harmonic"] = float(local_harmonic)
            if max(local_harmonic, row["live_local_harmonic"]) > DISPLAY_HARMONIC:
                cuts[str(age)] = dict(model_status="outside provisional screen",
                    frozen_local_harmonic=float(local_harmonic), live_local_harmonic=row["live_local_harmonic"])
                continue
            row.update(frozen_attenuation=float(attenuation), gap_log_proton=-attenuation-math.log(row["f"]),
                       log_wave_excess=math.log(row["p"]))
        row_geometry.update(cuts=cuts, attenuation_exponent_scale=distance_scale*local_h/h)
    # Bamert 2004 Table 1 (B in nT, speeds in km/s). Infer proton density
    # from the paper's v_A convention, evaluate the printed Gamma at k1 in
    # SI, then express it per unit of the plotted F in s^3 km^-6 sr^-1.
    # 1 km^-6 = 10^-18 m^-6. This audits the prefactor, independent of the
    # marker digitization and of the historical fit used in the transient.
    gamma_at_k1 = {}
    density_lineages = {}
    for name, B_nT, V_km_s, VA_km_s in (("outer",9,592,96), ("inner",10,558,103),
                                          ("boundary",10,577,114)):
        b_tesla, v, va = B_nT*1e-9, V_km_s*1000., VA_km_s*1000.
        mass = 1.67262192369e-27
        omega = 1.602176634e-19*b_tesla/mass
        density = b_tesla**2/(1.256637062e-6*mass*va**2)
        gamma_at_k1[name] = 1e-18*3*math.pi**2*omega**5/(4.9*2.9*(6.37e-8)**6*density*v*va)
        # Hold Table 1 B and bulk speed fixed here to isolate density lineage.
        # Changing n_p changes v_A as well. Gamma refers to the angular mean
        # per steradian, so an all-sky integral would first be divided by 4π.
        soho_n = backgrounds[name]["density_min_median_max_cm3"][1]*1e6
        soho_va = b_tesla/math.sqrt(1.256637062e-6*mass*soho_n)
        density_lineages[name] = dict(table_n_cm3=density*1e-6, table_va_km_s=VA_km_s,
            table_gamma=gamma_at_k1[name], soho_n_cm3=soho_n*1e-6, soho_va_km_s=soho_va/1000,
            soho_gamma=gamma_at_k1[name]*(density*va)/(soho_n*soho_va))
    # Two resolutions expose sampling error at the edges of the cone.
    # The extrema are planning values. The scientific domain is the full set.
    envelope = {str(m): timing_geometry(ramp, axes, h, m, particle_speed) for m in (129,257)}
    # Median-centred log band power: the upper sampling quantile is
    # subtracted from the estimate to obtain a LOWER confidence bound.
    from scipy.stats import chi2
    allowances = {str(n): math.log(chi2.ppf(.975,n)/chi2.ppf(.5,n)) for n in (31,35)}
    # Propagate a positive shift in log ambient power through h and the frozen
    # half-line solution. These are sensitivity inputs, not measured errors.
    wind = geometries["Wind"]
    age, gap = 23.6, .088*wind["distance_scale"]
    nominal_live_attenuation = -math.log(wind["cuts"][str(age)]["f"])
    ambient_sensitivity = {}
    for shift in (0., .2, .3, .5):
        varied_h = h*wind["speed_km_s"]/592*math.exp(shift)
        attenuation, harmonic = frozen_cut(varied_h, wind["speed_km_s"], gap, age, particle_speed)
        sensitivity = dict(frozen_local_harmonic=float(harmonic))
        if harmonic <= DISPLAY_HARMONIC:
            sensitivity.update(frozen_attenuation=float(attenuation),
                               room_from_nominal_live=nominal_live_attenuation-attenuation)
        else:
            sensitivity["model_status"] = "outside provisional screen"
        ambient_sensitivity[str(shift)] = sensitivity
    observed_max = max(ambient_window["component_coherence"]["squared_coherence_xy_xz_yz"])
    ambient_sizing = blind_ambient_sizing(observed_max)
    # For detection, the log-power sampling allowance is one-sided and
    # median-centred. Use the same covariance scenario for the ambient fit.
    # These quadrature budgets presume independent errors at like coverage.
    # A missing inner prediction or exhausted budget gives no positive room.
    for name, geometry in geometries.items():
        if not name.startswith("Wind") or "cuts" not in geometry:
            continue
        inner = geometry["cuts"]["25.1"]
        if "log_wave_excess" in inner:
            room = {}
            for scenario in ("independent_trace", "coherent_trace"):
                sampling = ambient_sizing["band_sampling"]["octave"][scenario]["detection_log_upper_p975"]
                room[scenario] = math.sqrt(max(0., inner["log_wave_excess"]**2-sampling**2))
            inner["room_for_other_log_errors"] = room
    # Only the historical fixed-ambient scaling h_local=h*U/592 makes
    # kappa=U/h_local and therefore lambda independent of geometry. The AU
    # distances in the paper must still be projected along each candidate tube.
    mean_free_path = 3*592/(h*particle_speed)
    steady_locations = {}
    for name, geometry in geometries.items():
        if not geometry["inside_ramp_bracket"]:
            continue
        scale = geometry["distance_scale"]/mean_free_path
        near, gap = .022*scale, .088*scale
        drift = geometry["speed_km_s"]/particle_speed
        steady_locations[geometry["field"]] = dict(shock_to_near_over_lambda=near,
            near_to_outer_over_lambda=gap, pitch_levels={str(n): steady_boundary_sizing(n, drift, near, gap)
                                                         for n in (96, 192)})
    return dict(shock_ramp=ramp, gamma_at_k1_per_plotted_F=gamma_at_k1,
                steady_source_placement=dict(lambda_AU=mean_free_path, wind_fields=steady_locations,
                    scope="steady frozen half-space, angular means, prescribed half-range inflow"),
                diffusion_screen=dict(energy_MeV=energy_mev, particle_speed_km_s=particle_speed,
                                      illustrative_limit=DISPLAY_HARMONIC, calibrated_limit=None,
                                      criteria="steady and local first harmonic", sweep=HARMONIC_SWEEP),
                ramp_coplanarity=coplanarity, normal_envelope=envelope, density_lineages=density_lineages,
                background_by_window=backgrounds, blind_ambient_sizing=ambient_sizing,ambient_window=ambient_window, median_log_sampling_allowance=allowances,
                outer_wind_ambient_sensitivity=ambient_sensitivity, geometry_sizing=geometries, transient_sizing=transients, boundary_pointing=pointing, scope="archive coverage and historical mixed-parameter steady and finite-age sizing; no event forecast or holdout score",
                source_sha256=EXPECTED, coverage=coverage,
                separation_AU=[min(separation), max(separation)], k_over_k1=k,
                nominal_energy_MeV=1/k**2, F_boundary=boundary,
                gamma=gamma, ambient_normalized_m=ambient, h_per_AU=h,
                predictions=predictions, steady_replay_cap_sensitivity=cap_sensitivity, frozen_step_source=frozen_age)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_directory", type=Path)
    print(json.dumps(preflight(parser.parse_args().input_directory), indent=2, allow_nan=False))
