"""Run the two conditional Bastille Day single-field-line comparisons in parallel."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from PIL import Image

from bastille_20000715_preflight import load_csv

SEP = Path(__file__).resolve().parents[2]
ROOT = SEP.parent
AU = 149597870700.0
MU0 = 1.25663706212e-6
MP = 1.67262192369e-27
C = 299792458.
Q = 1.602176634e-19
K1 = 6.37e-8
BINS = 128
EPOCH = datetime(2000, 7, 14, 10, 54)
WINDOWS = ("outer", "inner", "near")
COLORS = {"A": "#17628F", "B": "#A84617"}
LEDGER = ("frozen", "relative_rate_readback_error", "dx_m", "cfl_step_s",
          "max_delta_B_over_B", "min_bin_to_seed", "particle_collision_work_J",
          "requested_magnetic_exchange_J", "max_cell_collision_residual_J_m3",
          "wave_boundary_ledger_residual_J", "particle_boundary_ledger_residual")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_inputs(bundle):
    with (bundle/"derived/preflight-review11.json").open() as stream:
        receipt = json.load(stream)
    rows = load_csv(bundle/"raw/ace-mag.csv")
    field = [(epoch, np.array(value)) for epoch, value in rows
             if datetime(2000, 7, 15, 9, 45) <= epoch < datetime(2000, 7, 15, 14, 15)]
    b0 = receipt["background_by_window"]["boundary"]
    b = np.array(b0["mean_B_GSE_nT"])
    normal = np.array([-.93, .26, .26])
    normal /= np.linalg.norm(normal)
    cos_theta = abs(b @ normal)/np.linalg.norm(b)
    b *= np.sign(b @ normal)/np.linalg.norm(b)
    wind_speed = b0["speed_min_median_max_km_s"][1]*1000
    wind = np.array([-wind_speed, 0., 0.])
    density = b0["density_min_median_max_cm3"][1]*1e6
    mean_B = b0["median_B_nT"]*1e-9
    rho = density*MP
    alfven = mean_B/math.sqrt(MU0*rho)
    drift = (1150e3-wind @ normal)/cos_theta
    di = alfven/(Q*mean_B/MP)
    # Prescribe the same shock source in both arms. Use only the near HSTOF
    # marker, back-projected with the historical frozen diffusion length as
    # a sizing assumption. The shock fit supplies the published spectral
    # slope, while the growth experiment keeps the source time-independent.
    near_z = .022*AU*1150/1219/cos_theta
    kappa = .06892*AU*math.sqrt(2*.4834e6*Q/MP)/3
    anchor = receipt["F_boundary"]
    source = anchor*math.exp(drift*near_z/kappa)
    geometry = dict(field_nT=mean_B*1e9, field_direction_GSE=b.tolist(),
                    proton_density_cm3=density/1e6, flow_GSE_m_s=wind.tolist(),
                    shock_normal_GSE=normal.tolist(), shock_speed_m_s=1150e3,
                    theta_Bn_deg=math.degrees(math.acos(cos_theta)),
                    shock_frame_drift_m_s=drift, alfven_speed_m_s=alfven,
                    k_low=3.5e-8, k_high=.095/di, k_high_di=.095,
                    source_f_at_nominal_energy=source, anchor_f=anchor, proton_energy_MeV=.4834,
                    source_energy_slope_exponent=-4.9/2, source_start_utc=EPOCH.isoformat()+"Z",
                    length_AU=.75, solar_wind_model="uniform near-exposure plasma, radial flow")
    return geometry, field, receipt


def write_deck(out, geometry, rows, cells, pitch, energies):
    """Map ACE and SOHO trajectories to the same tube and fold the HSTOF aperture."""
    g = geometry
    b0 = np.array(g["shock_normal_GSE"])
    wind = np.array(g["flow_GSE_m_s"])
    alfven = g["alfven_speed_m_s"]
    shock = g["shock_speed_m_s"]
    cos_theta = math.cos(math.radians(g["theta_Bn_deg"]))
    # HSTOF sightline is 37 degrees west of the Sun line, with particles
    # arriving oppositely. Model a uniform acceptance over the published
    # angular rectangle, using tensor Gauss--Legendre and dOmega=cos(lat)dlatdlon.
    points, weights = np.polynomial.legendre.leggauss(3)
    direc, aperture = [], []
    for longitude, w_l in zip(np.radians(37+2*points), weights):
        for lat, w_b in zip(np.radians(17*points), weights):
            direc.append([-math.cos(lat)*math.cos(longitude), math.cos(lat)*math.sin(longitude), -math.sin(lat)])
            aperture.append(w_l*w_b*math.cos(lat))
    aperture = np.array(aperture)/sum(aperture)
    gamma_sc = 1+.4834e6*Q/(MP*C*C)
    velocity = C*math.sqrt(1-1/gamma_sc**2)*np.array(direc)-wind
    gamma_plasma = 1/np.sqrt(1-np.sum((velocity/C)**2, axis=1))
    gamma_wave = 1/math.sqrt(1-(alfven/C)**2)
    doppler = []
    with out.open("w") as stream:
        def write(values):
            stream.write(" ".join(str(float(x)) for x in values)+"\n")
        stream.write(f"{cells} {pitch} {energies} {len(rows)}\n")
        write([g["length_AU"]*AU, g["shock_frame_drift_m_s"], g["field_nT"]*1e-9,
               MP*g["proton_density_cm3"]*1e6, MP, Q, C, MU0, g["k_low"], g["k_high"],
               K1, 2e5, -5/3, g["source_f_at_nominal_energy"], 4.9])
        for epoch, vector in rows:
            direction = vector*np.sign(vector @ b0)/np.linalg.norm(vector)
            # GSE radial proxy for U_sc. The spacecraft frequency map is
            # positive-k and uses the absolute projected characteristic.
            doppler.append(abs(wind @ direction+alfven)/(2*math.pi))
            parallel = velocity @ direction
            p_parallel = gamma_wave*gamma_plasma*(parallel-alfven)/C
            p_perp = gamma_plasma*np.sqrt(np.maximum(0., np.sum(velocity**2, axis=1)-parallel**2))/C
            p_prime = np.hypot(p_parallel,p_perp)
            ace = (datetime(2000,7,15,14,16,27)-epoch).total_seconds()*shock/cos_theta
            soho = (datetime(2000,7,15,14,17,51)-epoch).total_seconds()*shock/cos_theta
            stream.write(f"{(epoch-EPOCH).total_seconds()} {ace:.16g} {soho:.16g} {len(aperture)}\n")
            for moment, mu, weight in zip(p_prime,p_parallel/p_prime,aperture):
                write([moment, mu, weight*gamma_sc**5*1e18/C**3])
    return np.array(doppler)


def build(output, sanitized=False):
    inputs = [SEP/"validation/physics/bastille_line.cpp", SEP/"util/sep_resonant_collision.cpp",
              SEP/"util/sep_b9_legacy_exchange.cpp", SEP/"util/sep_b8_legacy_rates.cpp",
              ROOT/"src/models/sep_common/sep_transport_common.cpp"]
    exe = output/"bastille-line"
    flags = ["-std=c++14", "-g", "-Wall", "-Wextra", "-Werror", "-Wpedantic"]
    if sanitized:
        flags += ["-O1", "-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-no-pie"]
    else:
        flags += ["-O3"]
    command = [os.environ.get("CXX","c++"), *flags, "-I"+str(ROOT), "-I"+str(SEP/"util"),
               *map(str,inputs), "-o", str(exe)]
    with (output/"build.log").open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    headers = [SEP/"util"/name for name in ("sep_resonant_collision.h", "sep_b9_legacy_exchange.h",
                                            "sep_b8_legacy_rates.h")]
    return exe, command, {str(p.relative_to(ROOT)):digest(p) for p in [*inputs, *headers, Path(__file__).resolve()]}


def execute(exe, deck, model, output):
    start = time.monotonic()
    with (output/f"{model}.dat").open("w") as stdout, (output/f"{model}.log").open("w") as stderr:
        subprocess.run([str(exe),model,str(deck)], check=True, stdout=stdout, stderr=stderr)
    data = np.loadtxt(output/f"{model}.dat")
    diag = np.atleast_2d(np.loadtxt(output/f"{model}.log"))
    if diag.shape != (2, len(LEDGER)) or np.any(~np.isfinite(data)):
        raise ValueError(f"malformed model evidence for {model}")
    return data, dict(process_wall_s=time.monotonic()-start, arms=[
        dict(zip(LEDGER, row)) for row in diag])


def hstof_markers(bundle, preflight):
    # Single exploratory digitization of Figure 2. Locate the filled disk
    # near the predeclared channel x (pixel 484 in the original raster).
    # The decade tick centers below refer to the -3 and -4 decades.
    image_path = bundle/"derived/hstof-figure2-000.png"
    with Image.open(image_path) as image:
        if image.size != (1736, 2099):
            raise ValueError("unexpected published figure raster size")
        ink = np.asarray(image.convert("L")) < 128
    grids = {"near": (752, 739, 814.5), "inner": (1284, 1253.5, 1329.5),
             "outer": (1835, 1776, 1852.5)}
    yy, xx = np.mgrid[-12:13,-12:13]
    disk = xx**2+yy**2 <= 7.5**2
    ring = (xx**2+yy**2 >= 9**2) & (xx**2+yy**2 <= 12**2)
    markers = {}
    for name, (guess, tick3, tick4) in grids.items():
        def contrast(y, x):
            patch=ink[y-12:y+13,x-12:x+13]
            return patch[disk].mean()-patch[ring].mean()
        y,x=max(((y,x) for y in range(guess-5,guess+6) for x in range(480,488)),
                key=lambda yx:contrast(*yx))
        value=10**(-3-(y-tick3)/(tick4-tick3))
        markers[name]=dict(x_px=x,y_px=y,phase_density=value,energy_MeV=preflight["nominal_energy_MeV"])
    return markers, digest(image_path)


def periodogram(vectors):
    taper=np.hanning(len(vectors))
    transform=np.fft.rfft(taper[:,None]*(vectors-vectors.mean(axis=0)),axis=0)
    power=2*np.sum(abs(transform)**2,axis=1)/(np.sum(taper**2)/16)
    power[0] /= 2
    if len(taper)%2 == 0:
        power[-1] /= 2
    return np.fft.rfftfreq(len(taper),d=16.),power,taper**2


def band_average(centers, density, low, high):
    df=centers[1]-centers[0]
    overlap=np.maximum(0,np.minimum(centers+df/2,high)-np.maximum(centers-df/2,low))
    return float(density[overlap>0] @ overlap[overlap>0]/(high-low))


def projected_spectrum(energy, k, doppler, frequency, weights):
    # Conservative bin-overlap projection of magnetic energy to spacecraft
    # frequency. The corresponding Jacobian is dk/df = 1/doppler.
    df=frequency[1]-frequency[0]
    energy_to_nt2=2*MU0*1e18
    projected=[]
    for spec,d in zip(energy,doppler):
        edges=k*d
        overlap=np.maximum(0,np.minimum(frequency[:,None]+df/2,edges[1:])-
                           np.maximum(frequency[:,None]-df/2,edges[:-1]))
        projected.append(overlap @ (spec*energy_to_nt2/np.diff(edges))/df)
    result=np.average(projected,axis=0,weights=weights)
    full=(frequency-df/2>=max(doppler)*k[0]) & (frequency+df/2<=min(doppler)*k[-1])
    return np.where(full,result,np.nan)


def products(bundle, output, geometry, rows, doppler, data, preflight):
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    marks,image_sha=hstof_markers(bundle,preflight)
    k=np.geomspace(geometry["k_low"],geometry["k_high"],BINS+1)
    epochs=[t for t,_ in rows]
    elapsed=np.array([(t-EPOCH).total_seconds() for t in epochs])
    vectors=np.array([v for _,v in rows])
    if np.any(~np.isfinite(vectors)) or np.any(vectors==-1e31):
        raise ValueError("the periodogram requires finite ACE vectors")
    for m in COLORS:
        if data[m].shape!=(2*len(rows),3+BINS):
            raise ValueError(f"missing exposures from {m}")
        for arm in (0,1):
            trace=data[m][data[m][:,0]==arm]
            if not np.array_equal(trace[:,1],elapsed):
                raise ValueError(f"invalid exposure timestamps from {m}")
    fig,axs=plt.subplots(2,2,figsize=(11,7),constrained_layout=True)
    panels=[axs[0,0],axs[0,1],axs[1,0]]
    result={}
    with (output/"wave-spectra.csv").open("w") as stream:
        writer=csv.writer(stream)
        writer.writerow(["exposure","frequency_Hz","ACE_nT2_Hz","A_live","B_live","A_frozen","B_frozen"])
        for i,(name,ax) in enumerate(zip(WINDOWS,panels)):
            index=np.array([(9*60+45+90*i)<=t.hour*60+t.minute<(9*60+45+90*(i+1)) for t in epochs])
            if not all(v==16 for v in np.diff(elapsed[index])):
                raise ValueError(f"{name} ACE cadence gap requires a masked estimator")
            f,observed,weights=periodogram(vectors[index])
            series={}
            result[name]={"records":int(index.sum()),"HSTOF_marker":marks[name]}
            low,high=.009/math.sqrt(2), .009*math.sqrt(2)
            result[name]["ACE_octave_nT2"]=band_average(f,observed,low,high)*(high-low)
            ax.axvspan(low*1000,high*1000,color="#E7EDF2",zorder=0)
            ax.loglog(f[1:]*1000,observed[1:],color="0.15",alpha=.56,lw=.9,label="ACE/MAG trace")
            for m,color in COLORS.items():
                result[name][m]={}
                for arm,label in enumerate(("live","frozen")):
                    trace=data[m][data[m][:,0]==arm][index]
                    model=projected_spectrum(trace[:,3:],k,doppler[index],f,weights)
                    band=band_average(f,model,low,high)
                    if not np.isfinite(band):
                        raise ValueError(f"{m} lacks complete model support in the comparison octave")
                    series[m,label]=model
                    result[name][m][label]=dict(octave_nT2=band*(high-low),
                                                HSTOF_folded_f=float(trace[:,2].mean()))
                    ax.loglog(1000*f[1:],model[1:],
                              color=color,ls="-" if arm==0 else "--",lw=1.7,
                              label=f"Track {m} {label}")
            for row in zip(f,observed,series["A","live"],series["B","live"],
                           series["A","frozen"],series["B","frozen"]):
                writer.writerow([name,*row])
            ax.set(xlim=(2,32),xlabel="Spacecraft frequency (mHz)",ylabel="Magnetic PSD (nT²/Hz)",
                   title=f"{name.capitalize()} exposure  ·  {(0.110,0.066,0.022)[i]:.3f} AU historical")
            ax.grid(alpha=.18)
    panels[0].legend(loc="lower left",fontsize=8)
    ax=axs[1,1]
    z=np.array([.110,.066,.022])
    ax.semilogy(z,[marks[w]["phase_density"] for w in WINDOWS],"ko",label="SOHO/HSTOF figure")
    for m,color in COLORS.items():
        for label in ("live","frozen"):
            ax.semilogy(z,[result[w][m][label]["HSTOF_folded_f"] for w in WINDOWS],
                        color=color,ls="-" if label=="live" else "--",marker=".",
                        label=f"Track {m} {label}")
    ax.set(xlabel="Historical effective upstream distance (AU)",
           ylabel="Phase density (s³ km⁻⁶ sr⁻¹)",title="0.483 MeV across the HSTOF aperture")
    ax.legend(fontsize=8)
    ax.grid(alpha=.18)
    fig.suptitle("15 July 2000  |  One field line, one outward wave branch")
    fig.savefig(output/"model-observation-comparison.png",dpi=180)
    plt.close(fig)
    with (output/"comparison.csv").open("w") as stream:
        writer=csv.writer(stream)
        writer.writerow(["exposure","quantity","observation","A_live","B_live","A_frozen","B_frozen"])
        for name,r in result.items():
            for label,obs,pred in [("wave_octave_nT2",r["ACE_octave_nT2"],"octave_nT2"),
                                   ("proton_phase_density",r["HSTOF_marker"]["phase_density"],"HSTOF_folded_f")]:
                writer.writerow([name,label,obs,*[r[m][arm][pred] for arm in ("live","frozen") for m in COLORS]])
    return dict(exposures=result,hstof_raster_sha256=image_sha,octave_Hz=[low,high],
                interpretation="conditional comparison, single figure digitization, observational validity unscored")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cells", type=int, default=96)
    parser.add_argument("--pitch", type=int, default=40)
    parser.add_argument("--energies", type=int, default=16)
    parser.add_argument("--smoke", action="store_true", help="run sanitized kernels after a short source turn-on")
    args = parser.parse_args()
    bundle, output = args.bundle.resolve(), args.output.resolve()
    output.mkdir(parents=True)
    subprocess.run(["sha256sum","--quiet","-c","SHA256SUMS"], cwd=bundle, check=True)
    geometry, rows, preflight = read_inputs(bundle)
    if args.smoke:
        rows = rows[:4]
        # Keep the particle/wave exposure coordinates; shorten the smoke
        # duration by shifting turn-on instead of changing the trajectories.
        global EPOCH
        EPOCH = rows[0][0]
    geometry["source_start_utc"] = EPOCH.isoformat()+"Z"
    deck = output/"deck.txt"
    doppler = write_deck(deck, geometry, rows, args.cells, args.pitch, args.energies)
    exe, command, source = build(output, args.smoke)
    meta = dict(geometry=geometry, mesh=dict(space_cells=args.cells,pitch_request=args.pitch,energy_panels=args.energies),
                source_sha256=source, manifest_sha256=digest(bundle/"SHA256SUMS"),
                deck_sha256=digest(deck), exe_sha256=digest(exe), build=command,
                compiler=subprocess.check_output([command[0],"--version"],text=True).splitlines()[0],
                revision=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip())
    (output/"setup.json").write_text(json.dumps(meta, indent=2)+"\n")
    print(f"Running A and B in parallel in {output}",flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = {m:pool.submit(execute, exe, deck, m, output) for m in COLORS}
        data, diagnostics = {}, {}
        for m, future in futures.items():
            data[m], diagnostics[m] = future.result()
    meta["models"] = diagnostics
    if not args.smoke:
        meta["comparison"] = products(bundle, output, geometry, rows, doppler, data, preflight)
    (output/"results.json").write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n")
    print(f"Completed both models in {output}",flush=True)


if __name__ == "__main__":
    main()
