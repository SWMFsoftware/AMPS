"""Reproduce the Bastille Day proposal's data inventory and boundary-only sizing.

Read the two papers and six small archive extracts specified in the proposal.
The only science value read from Figure 2 is a calibration-window marker. The
coverage checks never compute an interior wave spectrum or a validation score.
"""
import argparse
from bisect import bisect_left
import csv
from datetime import datetime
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
    "ace-mag-ambient.csv": "c824947309595f4499f3bbbc933ab306c3225c69e4ebdd8205ef124ab515f71e",
    "ace-mag.csv": "e3e1e99f817997f227372c166cf31e2d28c20ec5e32478c8715e0f86b8beec02",
    "ace-pos.csv": "cefafb08dad56693303263ae3db1e6e1eaea9ce9d010338a53afa1d18a60fea5",
    "ace-swe.csv": "c24bec4cc7e9c457d56cbf90f5eb09433982fc475dfe0ba0865a4b79466b58d0",
    "soho-pm-ambient.csv": "c615d2749db58c3206dac3628a3ac6afc0f2bd4afbfa2a0804a0ce4a2e4b215c",
    "soho-pm.csv": "5e4fd74d07f6fe70bd60b205dd62c47173401bd5f01c1d7f89eba246db99ecdd",
}
STARTS = (585, 675, 765, 855)  # minutes UTC on 15 July; four original 90-min bins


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



def transient_sizing(h, g, speed_km_s, dx, dt, length=2., distance_scale=1.):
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
            t += step
        values[str(end)] = dict(f=float(np.interp(distance,z,f)),p=float(np.interp(distance,z,p)))
    return values



def blind_ambient_sizing():
    """Sampling-only experiment. No ACE powers or held-out markers enter.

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
    for _ in range(64):
        white = rng.standard_normal((128,3,n))
        series = np.fft.irfft(np.fft.rfft(white)*np.sqrt(shape), n=n)
        series -= series.mean(axis=-1,keepdims=True)
        power = abs(np.fft.rfft(series*taper))**2 / np.sum(taper*taper)
        draws.append(power.mean(axis=1))
    log_trace = np.log(np.concatenate(draws)) - (digamma(3)-math.log(3))
    # The periodic Hann window mixes the expected powers of three neighboring
    # Fourier bins in the ratio 1:4:1. Fit the log slope and intercept to this
    # folded expectation. Interior complex Gaussian trace powers have Gamma
    # shape 3, giving the mean-log correction applied above.
    def fit(indices, fixed):
        x = np.log(f[indices]/pivot)
        slope = np.full(len(log_trace),-5/3)
        y = log_trace[:,indices]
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
    return dict(seed=seed, draws=len(log_trace), historical_free=fit(np.arange(5,11),False),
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
                median_thermal_speed_km_s=float(np.median(moments[:,2])),
                median_B_nT=float(np.median(np.linalg.norm(vectors,axis=1))),
                mean_field_acute_radial_angle_deg=math.degrees(math.acos(np.clip(cosine,0,1))))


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
    positions = load_csv(root/"ace-pos.csv")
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
    mean_b = field.mean(axis=0)
    mean_b /= np.linalg.norm(mean_b)
    geometries = {}
    for name, vector in (("Wind", [-.93,.26,.26]), ("ACE_Wind", [-.84,.50,.21])):
        normal = np.array(vector)/np.linalg.norm(vector)
        cosine = abs(normal@mean_b)
        speed = (1150 - normal@np.array([-577.,0.,0.]))/cosine
        distance_scale = (1150/1219)/cosine
        # Fix all other historical sizing inputs: h ∝ U and Gamma ∝ 1/U.
        local_h = h*speed/592
        cuts = transient_sizing(local_h,g*592/speed,speed,.001,.0125,distance_scale=distance_scale)
        for age, gap in ((23.6,.088), (25.1,.044)):
            row = cuts[str(age)]
            drift = speed*3600/149597870.7
            d = gap*distance_scale
            width = 2*math.sqrt(drift/local_h*age)
            frozen = .5*(math.erfc((d+drift*age)/width)
                         +math.exp(-local_h*d)*math.erfc((d-drift*age)/width))
            row.update(frozen_attenuation=-math.log(frozen), gap_log_proton=math.log(frozen/row["f"]),
                       log_wave_excess=math.log(row["p"]))
        geometries[name] = dict(speed_km_s=speed, distance_scale=distance_scale, cuts=cuts)
    # Median-centred log band power: the upper sampling quantile is
    # subtracted from the estimate to obtain a LOWER confidence bound.
    from scipy.stats import chi2
    allowances = {str(n): math.log(chi2.ppf(.975,n)/chi2.ppf(.5,n)) for n in (31,35)}
    # Propagate a positive shift in log ambient power through h and the frozen
    # half-line solution. These are sensitivity inputs, not measured errors.
    wind = geometries["Wind"]
    age, gap = 23.6, .088*wind["distance_scale"]
    drift = wind["speed_km_s"]*3600/149597870.7
    nominal_live_attenuation = -math.log(wind["cuts"][str(age)]["f"])
    ambient_sensitivity = {}
    for shift in (0., .2, .3, .5):
        varied_h = h*wind["speed_km_s"]/592*math.exp(shift)
        width = 2*math.sqrt(drift*age/varied_h)
        frozen = .5*(math.erfc((gap+drift*age)/width)
                     +math.exp(-varied_h*gap)*math.erfc((gap-drift*age)/width))
        ambient_sensitivity[str(shift)] = dict(frozen_attenuation=-math.log(frozen),
            room_from_nominal_live=nominal_live_attenuation+math.log(frozen))
    return dict(background_by_window=backgrounds, blind_ambient_sizing=blind_ambient_sizing(),ambient_window=ambient_window, median_log_sampling_allowance=allowances,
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
