"""Launch and independently score the paired full-orbit magnetic transport card."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

K0 = 2 * np.pi / 32
def cases_for(candidate):
    return itertools.product(("front", "wave"), (1, 2), (1, 2), ("off", candidate))

ARM = {"off": "off", "midpoint": "midpoint-constant", "minmod": "lagged-minmod"}


def ident(kind, grid, time, arm):
    return f"{kind}-g{grid}-t{time}-{arm}"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def run(args):
    out = args.directory.resolve()
    out.mkdir(parents=True, exist_ok=False)
    app = {1: args.coarse.resolve(), 2: args.fine.resolve()}
    identity = {}
    here = Path(__file__).resolve()
    driver = here.parents[1]
    root = driver.parents[1]
    source_names = ["main.cpp", "fo_front_wave.h", "fo_sparse_current.h", "fo_magnetic_diffusion.h",
                    "application_screen.h", "fo_transport_halo.h"]
    for g, binary in app.items():
        tree = binary.parent
        deck = tree / "fo-application-screen-norm.input"
        (out / f"grid{g}.input").write_bytes(deck.read_bytes())
        files = {driver / name: tree/"build/main"/name for name in source_names}
        for name in ("pic_field_solver_ecsim.cpp", "pic_weight_time.cpp", "ecsim/magnetic_diffusion.cpp", "ecsim/get_stencil.cpp",
                     "ecsim/magnetic_diffusion.h", "ecsim/magnetic_reconstruction.h", "ecsim/magnetic_input.h"):
            files[root/"src/pic"/name] = tree/"build/pic"/name
        # The configurator inserts marked preprocessor assertions. Check the
        # compiled driver and physics sources after removing only these blocks.
        for canonical, generated in files.items():
            clean = re.sub(rb"^[ \t]*/\* AMPS_CHECKMACRO_BEGIN \*/\n.*?/\* AMPS_CHECKMACRO_END \*/\n",
                           b"", generated.read_bytes(), flags=re.M | re.S)
            source = canonical.read_bytes()
            require((tree/canonical.relative_to(root)).read_bytes()==source,
                    f"build input differs from {canonical}")
            # ampsConfig also substitutes the diagnostic prefix and the deck's
            # particle-injection target in the global weight translation unit.
            expected = source.replace(b"$PREFIX:", b"AMPS:")
            if canonical.name=="pic_weight_time.cpp":
                count, = re.findall(rb"(?im)^\s*ReferenceInjectionParticleNumber\s*=\s*(\d+)", deck.read_bytes())
                expected = expected.replace(b"maxReferenceInjectedParticleNumber=400;",
                                            b"maxReferenceInjectedParticleNumber="+count+b";")
            require(clean in (source, expected), f"compiled source differs from {canonical}")
        identity[g] = {"binary": str(binary), "sha256": digest(binary), "deck_sha256": digest(deck),
                       "sources_sha256": {str(p.relative_to(root)): digest(p) for p in files},
                       "generated_sha256": {str(p.relative_to(tree)): digest(p) for p in files.values()}}

    sources = [here, here.parents[1] / "FO_FRONT_WAVE.md", here.parents[1] / "fo_front_wave.h"]
    selector = None
    if args.candidate_input:
        selector = out/"reconstruction.in"
        selector.write_bytes(args.candidate_input.read_bytes())
    save(out / "manifest.json", {"reconstruction_receipt": 1,
         "selector_sha256": digest(selector) if selector else None, "candidate": args.candidate, "builds": identity, "host": platform.node(),
         "sources": {p.name: digest(p) for p in sources}, "ranks": args.ranks, "threads": 1,
         "source_revision": subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip(),
         "compiler": subprocess.check_output(["mpicxx", "--version"], text=True).splitlines()[0]})
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

    # Independent one-rank Open MPI jobs otherwise all bind their sole rank
    # to CPU zero. Respect site-provided placement, including cluster policy.
    if args.jobs>1 and args.ranks==1:
        env.setdefault("OMPI_MCA_hwloc_base_binding_policy", "none")

    def one(case):
        kind, g, t, arm = case
        dest = out / ident(*case)
        dest.mkdir()
        cmd = ["mpiexec", "-n", str(args.ranks), str(app[g]), "--fo-front-wave",
               kind, arm, str(g), str(t)]
        if arm!="off" and selector:
            cmd += ["--input", str(selector)]
        (dest / "command.json").write_text(json.dumps(cmd) + "\n")
        with (dest / "run.log").open("w") as log:
            rc = subprocess.run(cmd, cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        (dest / "exit.code").write_text(str(rc) + "\n")
        print(dest.name, "exit", rc, flush=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(one, cases_for(args.candidate)))
    return score(out)


def cayley(a, dt):
    """Solve the native coupled linear equations directly at one Fourier mode."""
    eye = np.eye(a.shape[-1])
    return np.linalg.solve(eye - dt*a/2, eye + dt*a/2)


def front(x):
    return (1 + np.tanh(4*np.sin(K0*(x-4))) / np.tanh(4)) / 2


def front_reference(nx, dt, steps, kappa):
    # In index-based FFT coordinates, the corner-to-centre difference uses
    # (exp(i kh)-1)/h; its companion is minus the complex conjugate. This
    # includes axial Nyquist without treating two half-cell phases as equal.
    h = 32/nx
    x = np.arange(nx)*h
    d = np.expm1(2j*np.pi*np.fft.fftfreq(nx))/h
    a = np.zeros((nx, 2, 2), dtype=complex)
    a[:, 0, 1], a[:, 1, 0], a[:, 1, 1] = -d.conj(), d, -kappa*abs(d)**2
    transfer = cayley(a, dt)
    state = np.fft.fft(np.stack((-front(x), front(x+h/2)), axis=1), axis=0)
    trace = []
    for _ in range(steps+1):
        trace.append(np.fft.ifft(state, axis=0).real)
        state = (transfer @ state[..., None])[..., 0]
    return np.array(trace)


def width(values, origin, h, falling):
    # Extract one monotone transition, accounting for periodic wrap. Select
    # the nearest crossing of the correct sense if there is remote ringing.
    x = ((np.arange(len(values))+.5)*h-origin+16) % 32-16
    idx = np.argsort(x)
    idx = idx[abs(x[idx]) < 8]
    x, v = x[idx], values[idx]
    if falling:
        v = 1-v
    spline = PchipInterpolator(x, v)
    roots = []
    for level in (.1, .9):
        brackets = np.flatnonzero((v[:-1] <= level) & (v[1:] >= level))
        if not len(brackets):
            return None
        j = min(brackets, key=lambda i: abs((x[i]+x[i+1])/2))
        roots.append(brentq(lambda z: spline(z)-level, x[j], x[j+1]))
    return roots[1]-roots[0]


def wave_operator(h, kappa=0):
    # The unknowns are the positive-helicity spatial Fourier coefficients
    # of E_y+iE_z, B_y+iB_z, v_e,y+i v_e,z and v_i,y+i v_i,z at their
    # own grid locations. The gyro term is -i Omega_s v_s. Ampère sees
    # current scattered by the same S that multiplies the gathered E.
    K = K0 if not h else 2*np.sin(K0*h/2)/h
    S = np.cos(K0*h/2)
    return np.array([[0, -K, 4*np.pi*S, -4*np.pi*S],
                     [K, -kappa*K*K, 0, 0],
                     [-S, 0, 25j, 0], [.04*S, 0, 0, -1j]], complex)


def wave_mode(h):
    eigen, basis = np.linalg.eig(wave_operator(h))
    index, = np.flatnonzero((-eigen.imag > 0) & (-eigen.imag < 1))
    return -eigen[index].imag, 1.e-5*basis[:, index]/basis[0, index]


def wave_reference(h, dt, steps, kappa):
    state = wave_mode(h)[1]
    transfer = cayley(wave_operator(h, kappa), dt)
    trace = []
    for _ in range(steps+1):
        trace.append(state)
        state = transfer @ state
    return np.array(trace)


def reference_slope(left, right, limiter):
    """Unsigned magnitude and sign are selected per Cartesian component."""
    require(limiter in ("minmod", "mc"), "unknown reference reconstruction")
    magnitude = np.minimum(abs(left), abs(right))
    if limiter=="mc":
        # MC is minmod(2*dL, (dL+dR)/2, 2*dR), with the same face stencil.
        magnitude = np.minimum(2*magnitude, abs((left+right)/2))
    same_sign = ((left>0) & (right>0)) | ((left<0) & (right<0))
    return np.where(same_sign, np.sign(left)*magnitude, 0.)


def limited_reference(nx, dt, steps, plasma, speed=.125, limiter="minmod"):
    """Finite-volume face states drive the known old-field Faraday source.

    E_y+iE_z lives on integer corners; B and both quiet species live at
    half-integer centres. FFTs use array indices, so the complex phases of
    D+ and CIC must be retained, including at Nyquist. We integrate the
    native Maxwell/cold-fluid coupling implicitly and recompute the nonlinear
    face states in physical space after every accepted step. This construction
    uses no AMPS coefficients or recorded fields beyond the prescribed launch.
    """
    h = 32/nx
    x = np.arange(nx)*h
    shift = np.exp(2j*np.pi*np.fft.fftfreq(nx))
    diff = (shift-1)/h
    gather = (1+shift)/2
    count = 4 if plasma else 2
    a = np.zeros((nx, count, count), complex)
    a[:, 0, 1], a[:, 1, 0] = -1j*diff.conj(), -1j*diff
    if plasma:
        a[:, 0, 2], a[:, 0, 3] = 4*np.pi*gather.conj(), -4*np.pi*gather.conj()
        a[:, 2, 0], a[:, 3, 0] = -gather, .04*gather
        a[:, 2, 2], a[:, 3, 3] = 25j, -1j
        coords = x[:, None]+h*np.array([0, .5, .5, .5])
        initial = np.exp(1j*K0*coords)*wave_mode(h)[1]
    else:
        initial = np.column_stack((-1j*front(x), front(x+h/2)))
    transfer = cayley(a, dt)
    # Only Faraday has an imposed source. The inverse couples it back into
    # E and velocities at the same midpoint through the native operator.
    forcing = np.linalg.inv(np.eye(count)-dt*a/2)[:, :, 1]*dt
    spectrum = np.fft.fft(initial, axis=0)
    trace = []
    for step in range(steps+1):
        state = np.fft.ifft(spectrum, axis=0)
        trace.append(state)
        if step==steps:
            break
        b = state[:, 1]
        # Componentwise minmod: set the slope to zero at extrema and
        # retain the smaller one-sided increment when the signs agree.
        parts = np.stack((b.real, b.imag), axis=1)
        left = parts-np.roll(parts, 1, axis=0)
        right = np.roll(parts, -1, axis=0)-parts
        slope = reference_slope(left, right, limiter)
        jump = left-.5*(slope+np.roll(slope, 1, axis=0))
        source = .5*speed*diff*np.fft.fft(jump[:, 0]+1j*jump[:, 1])
        spectrum = (transfer @ spectrum[..., None])[..., 0]+forcing*source[:, None]
    return np.array(trace)


def front_metrics(fields, h, dt, kappa, limited=False):
    n, nx = fields.shape[:2]
    if limited:
        trace = limited_reference(nx, dt, n-1, False)
        ref = np.stack((trace[:, :, 0].imag, trace[:, :, 1].real), axis=2)
    else:
        ref = front_reference(nx, dt, n-1, kappa)
    computed = fields[:, :, [2, 4]]
    exact_width = 2*np.arcsin(np.arctanh(.8*np.tanh(4))/4)/K0
    actual, support = [], []
    for j, frame in enumerate(computed[:, :, 1]):
        exact = front((np.arange(nx)+.5)*h-j*dt)
        for offset in (0, 16):
            pos = 4+offset+j*dt
            actual.append(width(frame, pos, h, bool(offset)))
            reference_width = width(exact, pos, h, bool(offset))
            require(reference_width is not None, "independent physical width unavailable")
            support.append(reference_width-exact_width)
    # A measured front can be so smeared that it never reaches 10% or
    # 90%. That is a physical width failure with valid data.
    widest = max(actual) if None not in actual else None
    return {"overshoot": max(0., computed[:, :, 1].max()-1, -computed[:, :, 1].min()),
            "max_width": widest, "physical_width": exact_width,
            "added_width": None if widest is None else widest-exact_width, "width_support": max(np.abs(support)),
            "oracle_error": float(np.max(abs(ref-computed))),
            "unseeded_field": float(np.max(abs(fields[:, :, [0, 1, 3, 5]])))}


def wave_metrics(fields, raw, h, dt, per, kappa, limited=False):
    nx = fields.shape[1]
    xc = np.arange(nx)*h
    modes = []
    profiles = []
    leakage = []
    for data, x in [(fields[:, :, :3], xc), (fields[:, :, 3:], xc+h/2),
                    (raw[:, :, 9:12], xc+h/2), (raw[:, :, 14:17], xc+h/2)]:
        z = data[:, :, 1]+1j*data[:, :, 2]
        factor = np.exp(1j*K0*x)
        mode = (z*factor.conj()).mean(axis=1)
        modes.append(mode)
        profiles.append(z)
        leakage.append(max(np.max(abs(z-mode[:, None]*factor)), np.max(abs(data[:, :, 0])))/abs(mode[0]))
    modes = np.array(modes).T
    if limited:
        trace = limited_reference(nx, dt, len(fields)-1, True)
        coords = xc[:, None]+h*np.array([0, .5, .5, .5])
        oracle = (trace*np.exp(-1j*K0*coords)).mean(axis=1)
        # Physical purity still uses the historical single-harmonic bound.
        # Independently require agreement even on harmonics made by the
        # limiter; their phases cannot be inferred from the fundamental.
        history_error = np.max(abs(np.stack(profiles, axis=2)-trace)/abs(oracle[0]))
    else:
        oracle = wave_reference(h, dt, len(fields)-1, kappa)
        history_error = 0.
    omega = wave_mode(0)[0]
    off = 2*np.arctan(wave_mode(h)[0]*dt/2)/dt
    phase = np.unwrap(np.angle(modes[:, :2]), axis=0)
    # Score individual physical periods; damping and phase at the end of
    # three periods alone could hide a bad transient in the first period.
    speed = -np.diff(phase[::per], axis=0)/(omega*dt*per)
    amp = abs(modes[::per, :2])
    return {"phase_error": np.max(abs(speed-1)), "loss_per_period": (1-amp[1:]/amp[:-1]).tolist(),
            "max_loss": np.max(1-amp[1:]/amp[:-1]), "off_phase_bias": abs(off/omega-1),
            "oracle_error": max(history_error, np.max(abs(modes-oracle)/abs(oracle[0]))),
            "helicity_axial_leak": max(leakage), "continuum_frequency": omega}


def divergence_metrics(field, field_energy, transverse_count):
    """Dimensionless plane divergence and upper bound on the full 3-D RMS.

    h*D_h on the plane mean is the backward difference of mean Bx. For
    fluctuations in each plane its directional differences have norm <=2
    and the transverse averages have norm <=1. Cauchy-Schwarz therefore
    bounds h*||D_h B' || by 2 sqrt(3) ||B'||. The saved quadratic
    energy covers fluctuations of all six components and thus bounds B'.
    Allow for rounding when subtracting nearly equal second moments.
    """
    quadratic = 8*np.pi*field_energy
    mean_squared = np.sum(field**2, axis=-1)
    rounding = 128*transverse_count*np.finfo(float).eps*(quadratic+mean_squared)
    variance = np.maximum(0., quadratic-mean_squared+rounding).mean(axis=1)
    normal = field[:, :, 3]
    plane = np.sqrt(np.mean((normal-np.roll(normal, 1, axis=1))**2, axis=1))
    scale = np.sqrt(np.mean(np.sum(field[0, :, 3:]**2, axis=-1)))
    return {"plane_divB_h_over_Brms0": np.max(plane)/scale,
            "rms_divB_h_over_Brms0_upper": np.max(plane+2*np.sqrt(3*variance))/scale}


def analyze(dest, case, ranks, planes=None, reconstruction_receipt=False):
    kind, g, t, arm = case
    require((dest/"exit.code").read_text().strip()=="0", "nonzero process exit")
    lines = (dest/"run.log").read_text().splitlines()
    def rows(prefix):
        return [s[len(prefix)+1:] for s in lines if s.startswith(prefix+" ")]
    receipt, = rows("FO_TRANSPORT_V1")
    label, method, grid, time, ntask, steps, spacing, delta = receipt.split()
    n, h, dt = int(steps), float(spacing), float(delta)
    iswave = kind=="wave"
    expected_dt = 2*np.pi/(wave_mode(0)[0]*48*t) if iswave else .5/t
    require([label, method, int(grid), int(time), int(ntask)]==[kind, ARM[arm], g, t, ranks]
            and h==1/g and n==(144 if iswave else 16)*t and abs(dt/expected_dt-1)<1e-12,
            "fixture receipt differs from requested case")
    config = [json.loads(s) for s in rows("ECSIM_SOLVER_CONFIG_V1")]
    want = dict(magnetic_emf=method, estimator="laboratory", theta=.5, corrCoeff=0, stencil=81,
                full_orbit_mover="Lapenta2017", b_location="center", time_step_mode="single-global",
                ecsim_assembly="NEW", unit_system="NORM", relativistic_push=False, coupler="off",
                spatial_filter="off", gauss_correction="off", mesh_type="uniform", dt=dt)
    require(config and all(all(c[k]==v for k, v in want.items()) for c in config), "effective solver settings")
    sign = np.array([s.split() for s in rows("FO_TRANSPORT_STEP")], dtype=float)
    require(sign.shape==(n+1, 3) and np.array_equal(sign[:, 0], np.arange(n+1))
            and np.isfinite(sign).all(), "missing or invalid work steps")
    work = sign[:, 1:].sum(axis=1)
    em = [s.split() for s in rows("ECSIM_MAGNETIC_EMF_V1")]
    require(len(em)==(0 if arm=="off" else n), "production EMF count")
    for j, rec in enumerate(em, 1):
        require(rec[0]==("minmod" if arm=="minmod" else method) and all(float(x)==.125 for x in rec[1:4])
                and np.array_equal(np.array(rec[4:], float), sign[j, 1:]), "production EMF coefficient or work")
    if reconstruction_receipt:
        # Owner counts include two transverse slopes for each of three
        # directions. Distinguish an inactive limiter from a lost MPI sum.
        telemetry = rows("ECSIM_RECONSTRUCTION_V1")
        require(len(telemetry)==len(em), "missing reconstruction diagnostics")
        for line in telemetry:
            entry = dict(field.split("=") for field in line.split())
            limited = arm=="minmod"
            expected = 6*(32*g)*(4*g)**2 if limited else 0
            require(entry["time"]==("lagged" if limited else "midpoint") and
                    entry["space"]==("minmod" if limited else "constant") and
                    entry["speed"]=="fixed" and entry["sensor"]=="off" and
                    abs(float(entry["courant_max"])-3*.125*dt/h)<1e-12 and
                    int(entry["slopes_tested"])==expected and
                    0<=int(entry["slopes_limited"])<=expected and
                    np.isfinite(float(entry["jump_abs_max"])) and
                    (float(entry["jump_abs_max"])>0 if limited else float(entry["jump_abs_max"])==0),
                    "incorrect reconstruction diagnostics")
    nx = 32*g
    raw = np.fromfile(planes or dest/"transport-planes.bin", dtype=np.float64).reshape(n+1, nx, 18)
    require(np.isfinite(raw).all() and np.all(raw[:, :, 0]==(4*g)**2), "invalid plane or owner count")
    raw = raw/raw[:, :, :1]
    require(np.all(raw[:, :, [8, 13]]==int(iswave)), "lost or misplaced particle population")
    field = raw[:, :, 1:7]
    kappa = h/16 if arm=="midpoint" else 0.
    metrics = wave_metrics(field, raw, h, dt, 48*t, kappa, arm=="minmod") if iswave else front_metrics(field, h, dt, kappa, arm=="minmod")
    energy = (raw[:, :, 7]+(25*field[:, :, 3]/(4*np.pi) if iswave else 0)
              +.5*(raw[:, :, 12]+25*raw[:, :, 17])).mean(axis=1)*32*4*4
    e0 = energy[0]
    require(e0>0, "missing initial perturbation energy")
    if not iswave and arm=="off":
        # Plane averaging the periodic transverse derivatives eliminates
        # them exactly. These two residuals locate the first broken native
        # vacuum update, even when non-axial structure develops on an MPI
        # seam. E_z is on corners and B_y on centres. Use both stored levels.
        ez, by = field[:, :, 2], field[:, :, 4]
        emid, bmid = .5*(ez[1:]+ez[:-1]), .5*(by[1:]+by[:-1])
        ampere = np.diff(ez, axis=0)-(dt/h)*(bmid-np.roll(bmid, 1, axis=1))
        faraday = np.diff(by, axis=0)-(dt/h)*(np.roll(emid, -1, axis=1)-emid)
        for label, residual in (("ampere", ampere), ("faraday", faraday)):
            norm = np.max(abs(residual), axis=1)
            failed = np.flatnonzero(norm>1e-8)
            metrics[label+"_max_residual"] = float(max(norm))
            metrics[label+"_step2_residual"] = float(norm[1])
            metrics[label+"_first_outside_front_tolerance"] = int(failed[0]+1) if len(failed) else None
    metrics.update(divergence_metrics(field, raw[:, :, 7], (4*g)**2))
    metrics.update(energy_closure=np.max(abs(energy-energy[0]-np.cumsum(work)))/e0,
                   max_step_work=max(work[1:])/e0, total_work=sum(work)/e0)
    if iswave:
        metrics["max_mean_drift"] = [float(np.max(abs(raw[:, :, a+1:a+4].mean(axis=1)))) for a in (8, 13)]
        metrics["max_plane_velocity_variance"] = [float(np.max(abs(raw[:, :, a+4]-
            np.sum(raw[:, :, a+1:a+4]**2, axis=2)))) for a in (8, 13)]
    checks = {"work_sign": metrics["max_step_work"]<=1e-10 and
              (metrics["total_work"] < -1e-10 if arm!="off" else np.all(work==0)),
              "energy_ledger": metrics["energy_closure"]<=.004}
    if iswave:
        checks.update(physical_phase=metrics["phase_error"]<=.02, physical_damping=metrics["max_loss"]<=.02,
                      support=metrics["off_phase_bias"]<.004, discrete_wave=metrics["oracle_error"]<.004,
                      polarization=metrics["helicity_axial_leak"]<.004)
    else:
        checks.update(discrete_front=metrics["oracle_error"]<1e-8 and metrics["unseeded_field"]<1e-8,
                      support=metrics["width_support"]<.2)
    return {"status": "PASS" if all(checks.values()) else "FAIL",
            "criteria": {k: bool(v) for k, v in checks.items()}, "metrics": metrics}


def score(out):
    manifest = json.loads((out/"manifest.json").read_text())
    ranks = manifest["ranks"]
    candidate = manifest.get("candidate", "midpoint")
    cases, pairs = {}, {}
    for case in cases_for(candidate):
        name = ident(*case)
        try:
            result = analyze(out/name, case, ranks, reconstruction_receipt=manifest.get("reconstruction_receipt",False))
        except (ValueError, OSError, KeyError, IndexError) as err:
            result = {"status": "ERROR", "detail": str(err)}
        cases[name] = result
        if (out/name).is_dir():
            save(out/name/"result.json", result)
    for kind, g, t in itertools.product(("front", "wave"), (1, 2), (1, 2)):
        off, on = (cases[ident(kind, g, t, a)] for a in ("off", candidate))
        key = f"{kind}-g{g}-t{t}"
        if "ERROR" in (off["status"], on["status"]):
            pairs[key] = {"status": "ERROR"}
            continue
        checks = {"both_arm_checks": off["status"]==on["status"]=="PASS"}
        # Keep the candidate configuration/work receipts, replace only its
        # measured field/particle history with the real off-arm history.
        # Require the discrete field comparison itself to detect the swap.
        off_dir = out/ident(kind, g, t, "off")
        wrong = analyze(out/ident(kind, g, t, candidate), (kind, g, t, candidate), ranks,
                        planes=off_dir/"transport-planes.bin")
        discrete = "discrete_"+kind
        fault = "SKIPPED"
        if on["criteria"][discrete] and off["criteria"][discrete]:
            checks["rejected_off_history"] = not wrong["criteria"][discrete]
            fault = "PASS" if checks["rejected_off_history"] else "FAIL"
        if kind=="front":
            base, mid = off["metrics"], on["metrics"]
            checks["width"] = mid["added_width"] is not None and mid["added_width"]<=1
            if base["overshoot"]<=.001:
                pairs[key] = {"status": "SKIPPED" if all(checks.values()) else "FAIL",
                              "detail": "baseline ringing unresolved", "overshoot_halved": "SKIPPED",
                              "off_history_control": fault, "criteria": {k: bool(v) for k, v in checks.items()}}
                continue
            checks["overshoot_halved"] = mid["overshoot"]<=.5*base["overshoot"]
        pairs[key] = {"status": "PASS" if all(checks.values()) else "FAIL", "off_history_control": fault,
                      "criteria": {k: bool(v) for k, v in checks.items()}}
    states = [r["status"] for r in pairs.values()]
    status = next((s for s in ("ERROR", "FAIL", "SKIPPED") if s in states), "PASS")
    save(out/"result.json", {"status": status, "scorer_sha256": digest(Path(__file__)),
                             "pairs": pairs, "cases": cases})
    print(status, {s: states.count(s) for s in sorted(set(states))}, flush=True)
    return {"PASS": 0, "FAIL": 1, "ERROR": 2, "SKIPPED": 3}[status]


def score_two_step(directory):
    """Compare owner replicas and both stored front levels independently.

    A missing halo sample is an infrastructure error. A stale scalar or an
    error in the linked update is a measurable numerical failure.
    """
    lines = (directory/"run.log").read_text().splitlines()
    receipt, = [line.split()[1:] for line in lines if line.startswith("FO_TRANSPORT_V1 ")]
    require(receipt[:2]==["front", "off"] and receipt[5]=="2", "two-step receipt")
    ranks, h, dt = int(receipt[4]), float(receipt[6]), float(receipt[7])
    halo, = [line.split()[1:] for line in lines if line.startswith("FO_TRANSPORT_HALO_V1 ")]
    errors = np.array(halo, float)
    nx = round(32/h)
    raw = np.fromfile(directory/"transport-planes.bin", dtype=np.float64).reshape(3,nx,18)
    require(errors.shape==(3,) and np.isfinite(errors).all() and np.isfinite(raw).all()
            and np.all(raw[:,:,0]==(4/h)**2), "invalid halo or field observation")
    profiles = raw[:,:,[3,5]]/raw[:,:,:1]
    delta = abs(profiles-front_reference(nx,dt,2,0)).max(axis=(1,2))
    passed = np.all(errors==0) and max(delta)<1e-8
    result = dict(status="PASS" if passed else "FAIL", ranks=ranks, E_owner_error=errors[0],
                  B_owner_error=errors[1], rhs_error=errors[2], front_error_by_step=delta.tolist())
    save(directory/"two-step.json", result)
    print(json.dumps(result))
    return 0 if passed else 1


def preview_mc():
    """Forecast the proposed spatial method. These are independent model outputs.

    Preserve both timesteps, spacings, launch and fixed speed of the linked
    card. Each number comes from the existing discrete plasma/vacuum oracle,
    using MC on the old magnetic field. No linked MC arm is implemented.
    """
    table = []
    for g, t in itertools.product((1, 2), repeat=2):
        h, nx, dt = 1/g, 32*g, .5/t
        front_state = limited_reference(nx, dt, 16*t, False, limiter="mc")
        native = front_reference(nx, dt, 16*t, 0)[:, :, 1]
        def overshoot(profile):
            return float(max(0., profile.max()-1, -profile.min()))
        per = 48*t
        dt_wave = 2*np.pi/(wave_mode(0)[0]*per)
        state = limited_reference(nx, dt_wave, 3*per, True, limiter="mc")
        coords = h*np.arange(nx)[:,None]+h*np.array([0,.5,.5,.5])
        phase = np.exp(1j*K0*coords)
        mode = (state*phase.conj()).mean(axis=1)
        amplitude = abs(mode[::per, :2])
        distortion = abs(state-mode[:,None,:]*phase)/abs(mode[0])
        table.append(dict(h=h, time_factor=t, native_overshoot=overshoot(native),
                          mc_overshoot=overshoot(front_state[:,:,1].real),
                          max_wave_loss=float(np.max(1-amplitude[1:]/amplitude[:-1])),
                          max_nonfundamental=float(distortion.max())))
    print(json.dumps(dict(evidence="independent discrete forecast", method="lagged MC", rows=table), indent=2))
    return 0


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("preview-mc")
    launch = sub.add_parser("run")
    for name in ("coarse", "fine", "directory"):
        launch.add_argument(name, type=Path)
    launch.add_argument("--ranks", type=int, default=1)
    launch.add_argument("--candidate-input", type=Path, help="apply this runtime input to the candidate arm")
    launch.add_argument("--candidate", choices=("midpoint", "minmod"), default="midpoint")
    launch.add_argument("--jobs", type=int, default=1)
    sub.add_parser("two-step").add_argument("directory", type=Path)
    sub.add_parser("score").add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        if args.action=="run":
            status = run(args)
        elif args.action=="preview-mc":
            status = preview_mc()
        elif args.action=="two-step":
            status = score_two_step(args.directory)
        else:
            status = score(args.directory)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        print("ERROR", exc, file=sys.stderr)
        status = 2
    sys.exit(status)
