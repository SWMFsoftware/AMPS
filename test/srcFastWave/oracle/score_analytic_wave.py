#!/usr/bin/env python3
"""Independent observer for the linked cold perpendicular fast-wave case.

The loader uses AMPS charge and mass units. The oracle uses electron mass
and charge units. B_guide/2 scales E and B back to oracle units. Velocity,
mesh spacing and time agree because both systems set c=1 and match all four
cyclotron and plasma frequencies. The history observes equilibrium marker
labels and uses the same lower-cell phase for all raw DOFs.
"""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import fw_bloch as fb


def continuum(k=2*np.pi/32):
    gyro = np.array([.08, -2.])
    wp2 = np.array([.25, 6.25])

    def dielectric(w):
        return (1 - sum(wp2 / (w * (w + gyro))),
                1 - sum(wp2 / (w * (w - gyro))))

    def dispersion(w):
        r, l = dielectric(w)
        return w * w * r * l - k * k * (r + l) / 2

    w = brentq(dispersion, .01, .06, xtol=1e-16)
    r, l = dielectric(w)
    e = np.array([1j * (r - l) / (r + l), 1., 0.])
    b = np.array([0., 0., k / w])
    u = []
    for (q, m), g in zip(fb.SPECIES, gyro):
        matrix = np.array([[-1j * w, -g], [g, -1j * w]])
        u.append(np.r_[np.linalg.solve(matrix, q / m * e[:2]), 0.])
    return k, w, e, b, u


def lattice(n):
    if n == 8:
        return fb.lattice("gauss")
    if n == 64:
        sites = [mid + sign * np.sqrt(3) / 12
                 for mid in (.25, .75) for sign in (-1, 1)]
        return [np.array(site) for site in itertools.product(sites, repeat=3)]
    raise ValueError("unknown quiet-start lattice")


def read(path, launch_only=False):
    meta = []
    histories = []
    for line in path.read_text().splitlines():
        if line.startswith("FW_ANALYTIC_RUN "):
            meta.append(json.loads(line.split(" ", 1)[1]))
        if line.startswith("FW_ANALYTIC "):
            histories.append(json.loads(line.split(" ", 1)[1]))
    if len(meta) != 1 or [row["step"] for row in histories] != list(range(1 if launch_only else meta[0]["steps"] + 1)):
        raise ValueError("missing or duplicated run receipt or history steps")
    for row in histories:
        for value in row.values():
            if not np.all(np.isfinite(value)):
                raise ValueError("nonfinite measurement")
    return meta[0], histories


def coordinates(keys):
    for component, along, transverse in keys:
        parity = sum(value * 2**axis for axis, value
                     in (*transverse, (component, along)))
        yield 8 * component + parity


def samples(model, native, records, guide):
    def complex_array(name):
        xy = np.array([row[name] for row in records])
        return xy[..., 0] + 1j * xy[..., 1]

    electric, magnetic = complex_array("e") * 2 / guide, complex_array("b") * 2 / guide
    if not native:
        electric = electric[:, list(coordinates(model.ekeys))]
        # AMPS xz face is canonically oriented toward -y. The reference
        # uses positive Cartesian normals for all three components.
        magnetic = magnetic[:, list(coordinates(model.fkeys))]
        magnetic *= np.array([(-1 if key[0] == 1 else 1) for key in model.fkeys])
    n = round(len(model.sites)**(1/3))
    order = [x + n*y + n*n*z for x, y, z in itertools.product(range(n), repeat=3)]
    velocity = complex_array("v").reshape(len(records), 2, n**3, 3)
    return np.column_stack([electric, magnetic, velocity[:, :, order, :].reshape(len(records), -1)])


def initial_charge(meta, sites, w, u):
    """Predict the *actual staggered* CIC corner charge Fourier coefficient.

    All sites remain within their original cells in this prescribed launch.
    The common neutral background cancels exactly. At k, only the signed
    change of the linear x weights contributes. Transverse shape sums are 1.
    """
    k = 2 * np.pi / 32
    h = meta["h"]
    eh = 2 * meta["amplitude"] * w / k
    phase = np.exp(1j * (k * h * np.array(sites)[:, 0] - w * meta["dt"] / 2))
    delta = [np.mean(1j / w * us[0] * eh * phase) / h for us in u]
    return meta["density"] * (np.exp(-1j*k*h)-1) * (delta[0] - delta[1])


def metrics(history, reference, dt, w, period):
    """Measure each carrier on the same time span and phase convention."""
    t = dt * np.arange(len(history))
    e, b = history.T
    ref_e, ref_b = reference.T

    def frequency(trace):
        return -np.polyfit(t, np.unwrap(np.angle(trace)), 1)[0]

    def ratio(a, c):
        return np.vdot(a, c) / np.vdot(a, a)

    values = {}
    for i, (test, ref) in enumerate(zip(history.T, reference.T)):
        values[f"frequency_{i}"] = frequency(test) / w - 1
        values[f"frequency_discrete_{i}"] = (frequency(test) - frequency(ref)) / w
        damping = lambda trace: -np.expm1(np.polyfit(t, np.log(abs(trace)), 1)[0] * period)
        endpoint = lambda trace: 1 - abs(trace[-1] / trace[0])
        excursion = lambda trace: np.max(abs(abs(trace / trace[0])-1))
        values[f"damping_{i}"] = damping(test)
        values[f"endpoint_{i}"] = endpoint(test)
        values[f"excursion_{i}"] = excursion(test)
        values[f"damping_discrete_{i}"] = damping(test)-damping(ref)
        values[f"endpoint_discrete_{i}"] = endpoint(test)-endpoint(ref)
        values[f"excursion_discrete_{i}"] = excursion(test)-excursion(ref)
    values["bz_ey"] = [ratio(e, b).real, ratio(e, b).imag]
    values["bz_ey_discrete"] = abs(ratio(e, b) - ratio(ref_e, ref_b)) / abs(ratio(ref_e, ref_b))
    return values


def field_model(method, h, k, sites):
    if method == "whole-edge-reconstructed":
        from whole_edge_modes import discrete_model
        model = discrete_model(np.array([k, 0., 0.]), h, True, sites)
        model.k = k  # Scalar axial phase used by the velocity and cell observers.
        return model
    if method in ("edge-face", "native", "composite-nodal"):
        return fb.EdgeFace(h, k, sites)
    raise ValueError("unsupported uniform wave method: " + method)


def score(path, launch_only=False):
    meta, records = read(path, launch_only)
    k, w, eh, bh, uh = continuum()
    period = 2*np.pi/w
    h, dt, a = (meta[x] for x in ("h", "dt", "amplitude"))
    if abs(meta["omega"]-w) > 1e-13 or abs(dt * meta["per"] - period) > 1e-11:
        raise ValueError("run used a different wave frequency or step")
    sites = lattice(meta["sites"])
    whole = meta["method"] == "whole-edge-reconstructed"
    native = meta["method"] in ("native", "composite-nodal")
    model = field_model(meta["method"], h, k, sites)
    actual = samples(model, native or whole, records, meta["guide"])
    G, (_, _, _, _, ne, nf, _) = fb.generator(model, native)
    amplitude = 2 * a * w / k
    if whole:
        # Integrate exp(ikx) along every x-directed whole edge and over
        # every face spanning x. A sampled point would omit the sinc.
        mean = np.exp(1j*k*h/2)*np.sinc(k*h/(2*np.pi))
        inp = (h*amplitude*eh*np.array([mean,1,1]),
               h*h*amplitude*bh*np.array([1,mean,mean]))
    elif native:
        inp = fb.native_init(model, eh*amplitude, bh*amplitude)
    else:
        inp = model.init_fields(eh*amplitude, bh*amplitude)
    state = np.concatenate((*inp, fb.velocities(model, [s*amplitude for s in uh])))
    reference = []
    identity = np.eye(len(state))
    update = np.linalg.solve(identity - dt * G / 2, identity + dt * G / 2)
    for _ in records:
        reference.append(state)
        state = update @ state
    reference = np.array(reference)

    result = {"run": meta}
    if launch_only:
        result["startup_gauss"] = records[0]["startup_gauss"]
        result["charge_mode_error"] = float(abs(
            sum(complex(*xy) for xy in records[0]["charge"])-initial_charge(meta, sites, w, uh)
        )/abs(initial_charge(meta, sites, w, uh)))
        result["fault_rejected"] = result["startup_gauss"] > .01 and result["charge_mode_error"] <= .01
        return result
    residual_gate = 5e-13 * (meta["target"]/4.5e-13)
    # A zero-wave case has no usable relative RHS scale. Enclose the
    # absolute sum in guide-field units with a conservative allowance for
    # curl, curl-curl and row accumulation in the named periodic fixture.
    u = np.finfo(float).eps/2
    count = int(32/h)*int(8/h)*int(4/h)
    size = h if whole else (1 if native else h/2)
    dofs = ne*count
    absolute_gate = 128*u*meta["guide"]*np.sqrt(dofs)*h**3*(1+dt/h)**2
    result["max_residual"] = max(row["residual"] for row in records[1:])
    result["max_solver_residual"] = max(row["solver_residual"] for row in records[1:])
    # The exact zero-RHS control has stationary markers and constant B.
    # In this dyadic periodic box all guide-curl differences vanish.
    result["max_absolute_residual"] = max(row["absolute_residual"] for row in records[1:])
    result["residual_pass"] = (result["max_residual"] <= residual_gate if a else
                               result["max_absolute_residual"] <= absolute_gate)
    if whole and a:
        # The solver exposes both norms from its full, unpreconditioned
        # Schur row. At nonzero amplitude a zero RHS cannot normalize a
        # relative certificate. Check the logged norm ratio as well as the
        # stopping receipt; the independent Bloch history checks the fields.
        if any(row["rhs_norm"] <= 0 for row in records[1:]):
            raise ValueError("nonpositive reconstructed wave RHS norm")
        result["max_row_residual_ratio"] = max(
            row["absolute_residual"]/row["rhs_norm"] for row in records[1:])
        result["residual_pass"] &= result["max_row_residual_ratio"] <= residual_gate
    result["max_iterations"] = max(row["iterations"] for row in records[1:])
    result["max_restarts"] = max(row["restarts"] for row in records[1:])
    expected_charge = initial_charge(meta, sites, w, uh)
    measured_charge = sum(complex(*xy) for xy in records[0]["charge"])
    result["charge_mode_error"] = abs(measured_charge-expected_charge)/(abs(expected_charge) if a else 1.)
    if a == 0.:
        emax = 128*u*(1+dt/h)**2*meta["steps"]
        bounds = np.r_[np.full(ne, 2*emax*size),
                       np.full(nf, 2*emax*(1 if native else (h/2)**2)),
                       np.full(6*meta["sites"], emax)]
        result["absolute_zero_rhs_bound"] = float(absolute_gate)
        result["zero_seed_pass"] = bool(np.max(abs(actual)/bounds) <= 1. and
            all(row["field"]+row["kinetic"] <= count*h**3*emax**2 for row in records))
        result["smoke_pass"] = result["zero_seed_pass"] and result["residual_pass"]
        return result

    # Convert integrals back to their Cartesian units before scaling to a
    # fixed family carrier. Velocity uses a separate carrier per species.
    velocity_scale = np.repeat([np.max(abs(s * amplitude)) for s in uh], 3*meta["sites"])
    scale = np.r_[np.full(ne, abs(amplitude)*size), np.full(nf, abs(amplitude*bh[2])*size**2), velocity_scale]
    error = abs(actual-reference)/scale
    result["startup_raw_error"] = float(error[0].max())
    result["complex_history_error"] = float(error.max())
    result["error_step"] = int(np.argmax(error.max(axis=1)))
    result["startup_charge_pass"] = result["charge_mode_error"] <= .01
    # Remove the expected shape and time-stagger offset using the same
    # analytic projection as the independent raw history evaluator.
    # Compare Gauss after applying the known projected Ex scale.
    eids = [0] if native or whole else [i for i, key in enumerate(model.ekeys) if key[0]==0]
    projected = reference[0, eids]
    fitted_ex = np.vdot(projected, actual[0,eids])/np.vdot(projected, projected)
    charge_scale = meta["density"] / fb.N0
    continuum_rho = 1j*k*eh[0]*amplitude/(4*np.pi)*charge_scale
    result["startup_gauss_error"] = abs((fitted_ex-1)*continuum_rho-(measured_charge-expected_charge))/abs(continuum_rho)
    result["startup_gauss_pass"] = result["startup_gauss_error"] <= .01
    result["startup_fields_pass"] = result["startup_raw_error"] <= 1e-8
    work_bound = 1e-3/meta["per"]
    ratios = np.array([(abs(row["field_defect"]) + abs(row["particle_defect"]) +
                        abs(row["residual_work"]))/row["W0"] for row in records[1:]])
    result["max_wave_defect"] = float(max(ratios))
    result["wave_budget"] = work_bound
    # Compare the corrupted-DOF replay to the separately specified q.
    # The unmodified step and the planted step share the same work and
    # particles, so their defect difference should be the added energy.
    row = records[1]
    q = 10 * work_bound * row["W0"]
    defect = row.get("fault_defect")
    result["energy_readback_fault_detected"] = defect is not None and (
        abs(defect) > work_bound*row["W0"] and
        abs((defect-row["field_defect"])-q) <= 1e-8*q)
    result["wave_budget_measurement_pass"] = result["max_wave_defect"] <= work_bound
    common = [np.array([np.concatenate(fb.observables(model, y, native, ne, nf)) for y in history])
              for history in (actual, reference)]
    result["forbidden_mode"] = float(max(np.max(abs(common[0][:, 2]))/abs(amplitude),
        np.max(abs(common[0][:, 3:5]))/abs(amplitude*bh[2])))
    if not native and not whole:
        _, forbidden = zip(*(model.forbidden_profile(y[:ne],y[ne:ne+nf]) for y in actual))
        result["forbidden_subcell_transverse_mean"] = float(max(forbidden))
        result["transverse_spread"] = float(max(model.transverse_spread(y[:ne]) for y in actual))
    else:
        result["forbidden_subcell_transverse_mean"] = result["forbidden_mode"]
    # During the short smoke only enforce the implementation ceilings.
    # Qualification uses a propagated bound inside each ceiling, with the
    # model transfer and other support criteria recorded separately.
    result["smoke_history_pass"] = result["complex_history_error"] <= 1e-5
    result["smoke_symmetry_pass"] = result["forbidden_subcell_transverse_mean"] <= 1e-8
    period_steps = meta["per"]
    result["period_energy_pass"] = True
    for end in range(period_steps,len(records),period_steps):
        begin = end-period_steps
        a0, a1 = (records[i]["field"]+records[i]["kinetic"] for i in (begin,end))
        result["period_energy_pass"] &= (
            abs(a1-a0) <= .001*records[0]["W0"] and sum(ratios[begin:end]) <= .001
        )
    if len(records) > meta["per"]:
        ranges = [slice(None)] + [slice(i, i+meta["per"]+1)
                   for i in range(0, len(records)-meta["per"],meta["per"])]
        result["period_metrics"] = []
        for window in ranges:
            e, b = (trace[window][:, [1, 5]] for trace in common)
            readings = metrics(e, b, dt, w, period)
            ex, ey = common[0][window][:, :2].T
            ratio = np.vdot(ey, ex)/np.vdot(ey, ey)
            readings["ex_ey"] = [ratio.real, ratio.imag]
            ref_ex, ref_ey = common[1][window][:,:2].T
            ref_ratio = np.vdot(ref_ey, ref_ex)/np.vdot(ref_ey, ref_ey)
            readings["ex_ey_discrete"] = abs(ratio-ref_ratio)/abs(ref_ratio)
            readings["polarization_error"] = max(abs(ratio-eh[0])/abs(eh[0]),
                abs(complex(*readings["bz_ey"])-bh[2])/abs(bh[2]))
            result["period_metrics"].append(readings)
    result["smoke_pass"] = bool(all(result[name] for name in (
        "residual_pass", "startup_charge_pass", "startup_fields_pass", "startup_gauss_pass",
        "wave_budget_measurement_pass", "energy_readback_fault_detected",
        "period_energy_pass", "smoke_history_pass", "smoke_symmetry_pass")))
    return result


def nightly_checks(result, method):
    """Score the positive, coarse four-period Table case in solver coordinates.

    The complex Bloch trajectory includes grid dispersion and the reversible
    beating from projecting a continuum eigenvector onto this mesh. Compare
    the two carrier fits with that trajectory in each period as well as over
    the full record. A damping fit by itself could hide a wrong endpoint or a
    periodic excursion. The stored AMPS receipt binds the score to its family.
    """
    expected = dict(method=method, ranks=4, h=1., per=128, steps=512, sites=8,
                    amplitude=2.5e-5, target=4.5e-13, fault_ex=0)
    for key, value in expected.items():
        if result["run"][key] != value:
            raise ValueError(f"nightly receipt {key}: expected {value}, got {result['run'][key]}")
    windows = result["period_metrics"]
    if len(windows) != 5:
        raise ValueError("expected a full-history fit and four single-period fits")
    bounds = {"ex_ey_discrete": 1e-5, "bz_ey_discrete": 1e-5}
    for carrier in (0, 1):  # E_y and B_z
        bounds[f"frequency_discrete_{carrier}"] = 1e-6
        for quantity in ("damping", "endpoint", "excursion"):
            bounds[f"{quantity}_discrete_{carrier}"] = 1e-5
    return {key: all(abs(window[key]) <= limit for window in windows)
            for key, limit in bounds.items()}


def signed_pair(positive_path, negative_path):
    positive, p = read(positive_path)
    negative, n = read(negative_path)
    for key in positive:
        if key != "amplitude" and positive[key] != negative[key]:
            raise ValueError("signed runs differ in " + key)
    if positive["amplitude"] <= 0 or negative["amplitude"] != -positive["amplitude"]:
        raise ValueError("expected positive and negative launches of equal magnitude")
    h = positive["h"]
    k, w, eh, bh, velocities = continuum()
    model = field_model(positive["method"], h, k, lattice(positive["sites"]))
    native = positive["method"] != "edge-face"
    a = samples(model, native, p, positive["guide"])
    b = samples(model, native, n, negative["guide"])
    ey = positive["amplitude"] * 2*w/k
    ne, nf = (3,3) if native else (model.ne,model.nf)
    edge = h if positive["method"] == "whole-edge-reconstructed" else (1. if native else h/2)
    scale = np.r_[np.full(ne, edge), np.full(nf, edge**2*abs(bh[2])),
                  np.repeat([np.linalg.norm(v) for v in velocities], 3*positive["sites"])]
    return positive, (a-b)/(2*ey), float(np.max(abs((a+b)/2)/(scale*ey))), scale


def secondary_transfer(linked, model, u_linked, u_model, target_floor, ceiling, raw_pass):
    """Classify a secondary allowance with the predeclared resolution rule."""
    values = (linked, model, u_linked, u_model, target_floor, ceiling)
    if not all(np.isfinite(x) and x >= 0 for x in values) or ceiling == 0:
        raise ValueError("invalid secondary metric budget")
    if not raw_pass:
        return {"status":"SKIPPED","reason":"raw calibration requires resolved agreement"}
    upper = (linked+u_linked)/(model-u_model) if model > u_model else float("inf")
    lower = max(0., linked-u_linked)/(model+u_model) if model+u_model else float("inf")
    if linked > u_linked and (upper < .5 or lower > 2):
        return {"status":"FAIL","reason":"resolved ratio outside factor-of-two window"}
    if linked > u_linked and lower >= .5 and upper <= 2:
        allowance = max(2*(model+u_model), linked+u_linked)
        label = "resolved agreement"
    elif linked <= u_linked and model+u_model <= u_linked:
        # The two uncertainty intervals meet at or above zero.
        allowance = max(2*(model+u_model)+max(target_floor,u_linked), linked+u_linked)
        label = "transferred on an upper bound"
    else:
        return {"status":"SKIPPED","reason":"ambiguous or uncertified metric"}
    if allowance > ceiling:
        return {"status":"SKIPPED","reason":"support exceeds the metric ceiling","allowance":allowance}
    return {"status":"PASS","classification":label,"allowance":allowance}


def measure_corrections(meta, full, half):
    k, w, eh, bh, _ = continuum()
    model = field_model(meta["method"],meta["h"],k,lattice(meta["sites"]))
    native = meta["method"] in ("native", "composite-nodal")
    ne, nf = (3,3) if native else (model.ne,model.nf)
    period = 2*np.pi/w
    dt, per = meta["dt"], meta["per"]
    fields = [np.array([np.concatenate(fb.observables(model, y, native, ne, nf))
                        for y in history]) for history in (full,half)]
    corrections = {"cell_mean": 4/3*float(np.max(abs(fields[0]-fields[1])/
                   np.r_[np.ones(3),np.full(3,abs(bh[2]))]))}
    for begin,end in [(0,len(full)-1)] + [(j,j+per) for j in range(0,len(full)-1,per)]:
        arrays = [state[begin:end+1] for state in fields]
        fits = [metrics(state[:,[1,5]],state[:,[1,5]],dt,w,period) for state in arrays]
        for name in ("frequency_0","frequency_1","damping_0","damping_1","endpoint_0",
                     "endpoint_1","excursion_0","excursion_1"):
            corrections[name] = max(corrections.get(name,0.),4/3*abs(fits[0][name]-fits[1][name]))
        ratio_x = [np.vdot(state[:,1],state[:,0])/np.vdot(state[:,1],state[:,1]) for state in arrays]
        ratio_b = [complex(*fit["bz_ey"]) for fit in fits]
        for name,ratio,scale in (("ex_ey",ratio_x,abs(eh[0])),("bz_ey",ratio_b,abs(bh[2]))):
            corrections[name] = max(corrections.get(name,0.),4/3*abs(ratio[0]-ratio[1])/scale)
    return corrections


def calibrate(paths, uncertainty):
    """Score the mandatory raw transfer using separately certified bounds.

    A model error below resolution may support a secondary observable
    under the proposal's upper-bound rule. The mandatory raw comparison
    itself always needs resolution.
    """
    full, a, even_full, scale = signed_pair(*paths[:2])
    half, b, even_half, _ = signed_pair(*paths[2:])
    if any(full[key] != half[key] for key in full if key != "amplitude") or full["amplitude"] != 2*half["amplitude"]:
        raise ValueError("full and half amplitude runs do not match")
    if (full["h"], full["per"], full["steps"], full["sites"], full["ranks"], full["amplitude"]) != (
            .25,512,2048,8,4,2.5e-5):
        raise ValueError("raw transfer requires the frozen finest-point case")
    measured = float(np.max(abs(4*(a-b)/3)/scale))
    result = {"L": measured, "even_full": even_full, "even_half": even_half, "status": "SKIPPED",
              "secondary_estimates": measure_corrections(full,a,b)}
    if full["method"] == "whole-edge-reconstructed":
        result["detail"] = "linked amplitude differences only; nonlinear transfer model is unqualified for whole edges"
        return result
    if uncertainty is None:
        result["detail"] = "independent linked and model uncertainty bounds are required"
        return result
    linked_checks = [score(path)["smoke_pass"] for path in paths]
    if not all(linked_checks):
        result["status"] = "FAIL"
        result["detail"] = "a linked launch, solver, wave-work or history check failed"
        return result
    values = json.loads(uncertainty.read_text())
    model, u_model, u_linked = (float(values[name]) for name in ("M","u_M","u_L"))
    if not all(np.isfinite(x) and x >= 0 for x in (model,u_model,u_linked)) or model <= u_model:
        raise ValueError("model correction is unresolved")
    low = max(0.,measured-u_linked)/(model+u_model)
    high = (measured+u_linked)/(model-u_model)
    result.update({"M": model, "u_M": u_model, "u_L": u_linked, "ratio_interval": [low,high]})
    if "u_even_full" not in values or "u_even_half" not in values:
        result["detail"] = "compute the sign-pair arithmetic and solve floors before transfer"
        return result
    floors = [float(values[name]) for name in ("u_even_full","u_even_half")]
    if not all(np.isfinite(x) and x >= 0 for x in floors):
        raise ValueError("invalid sign-pair uncertainty bounds")
    if even_full > floors[0] or even_half > floors[1] or high < .5 or low > 2:
        result["status"] = "FAIL"
    elif low >= .5 and high <= 2 and measured > u_linked:
        result["status"] = "PASS"
    result["secondary_transfer"] = {}
    for name, budget in values.get("secondary", {}).items():
        if name not in result["secondary_estimates"]:
            raise ValueError("unknown secondary metric "+name)
        ceiling = 1e-6 if name.startswith("frequency_") else 1e-5
        result["secondary_transfer"][name] = secondary_transfer(
            result["secondary_estimates"][name],budget["M"],budget["u_L"],budget["u_M"],
            budget["floor"],ceiling,result["status"]=="PASS")
    return result


def observer_controls():
    # A pure mode is first run through the same fitting functions used
    # for AMPS. Signed and complex data retain the direction of
    # propagation and the handedness of the longitudinal polarization.
    k, w, eh, bh, _ = continuum()
    per = 128
    period = 2*np.pi/w
    dt = period/per
    t = dt*np.arange(4*per+1)
    phase = np.exp(-1j*w*t)
    reference = np.column_stack((phase,bh[2]*phase))
    fit = lambda history: metrics(history,reference,dt,w,period)
    baseline = fit(reference)
    frequency = fit(reference*np.exp(-.01j*w*t[:,None]))
    damping = fit(reference*.995**(t[:,None]/period))
    growth = fit(reference*1.005**(t[:,None]/period))
    beating = fit(reference*(1+.01*np.sin(w*t[:,None])))
    conjugate_error = abs(np.conj(eh[0])-eh[0])/abs(eh[0])
    sample_error = abs(np.exp(1j*k/2)-1.)
    model = fb.EdgeFace(1.,k,lattice(8))
    e, b = model.init_fields(eh,bh)
    e2 = e.copy()
    forbidden = [i for i,(comp,along,transverse) in enumerate(model.ekeys)
                 if comp==2 and along==0 and dict(transverse)[0]==0]
    e2[forbidden[0]]+=.005
    e2[forbidden[1]]-=.005
    single, mean = model.forbidden_profile(e2,b)
    controls = {
        "clean": abs(baseline["frequency_0"])<1e-13 and abs(baseline["damping_0"])<1e-13,
        "frequency": abs(frequency["frequency_0"])>.005,
        "conjugation": conjugate_error>.01,
        "damping": damping["damping_0"]>.002,
        "growth": growth["damping_0"]<-.002,
        "beating": beating["excursion_0"]>.005 and abs(beating["endpoint_0"])<1e-13,
        "sample_phase": sample_error>1e-5,
        "sign": np.max(abs((reference+reference)/2))>.01,
        "discrete_frequency": abs(fit(reference*np.exp(-.004j*w*t[:,None]))["frequency_discrete_0"])>1e-6,
        "discrete_polarization": fit(reference*np.array([1.,1.009]))["bz_ey_discrete"]>1e-5,
        "cancelling_subcell": single>1e-5 and mean<1e-13,
        "secondary_upper_bound": secondary_transfer(1.,.5,2.,.1,2.,8.,True)["classification"]
            == "transferred on an upper bound",
        "secondary_threefold_error": secondary_transfer(3.,1.,.1,.1,.1,8.,True)["status"] == "FAIL",
        "secondary_unresolved_raw": secondary_transfer(1.,.5,2.,.1,2.,8.,False)["status"] == "SKIPPED",
        "secondary_budget_limit": secondary_transfer(1.,.5,2.,.1,2.,2.,True)["status"] == "SKIPPED",
    }
    return {"controls":controls, "status":"PASS" if all(controls.values()) else "FAIL"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", nargs="?", type=Path)
    parser.add_argument("--pair", nargs=2, type=Path, metavar=("POSITIVE","NEGATIVE"))
    parser.add_argument("--calibrate", nargs=4, type=Path, metavar=("FULL_POS","FULL_NEG","HALF_POS","HALF_NEG"))
    parser.add_argument("--uncertainty", type=Path)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--launch-only", action="store_true")
    parser.add_argument("--nightly-method", choices=("native", "edge-face", "composite-nodal", "whole-edge-reconstructed"),
                        help="enforce the Table case receipt and four-period discrete wave bounds")
    args = parser.parse_args()
    if args.nightly_method and (not args.log or args.launch_only or args.self_test
                               or args.pair or args.calibrate):
        parser.error("--nightly-method requires one full run log")
    if args.self_test:
        result = observer_controls()
        print(json.dumps(result, indent=2, default=lambda number: number.item()))
        return 0 if result["status"] == "PASS" else 1
    if sum(bool(option) for option in (args.log,args.pair,args.calibrate)) != 1:
        parser.error("select exactly one of a log, --pair or --calibrate")
    try:
        if args.pair:
            run, _, even, _ = signed_pair(*args.pair)
            result = {"run": run, "sign_pair_even_part": even}
        elif args.calibrate:
            result = calibrate(args.calibrate,args.uncertainty)
        else:
            result = score(args.log, args.launch_only)
            if args.nightly_method:
                result["nightly_checks"] = nightly_checks(result, args.nightly_method)
                result["nightly_pass"] = result["smoke_pass"] and all(result["nightly_checks"].values())
    except (ValueError, KeyError, IndexError, OSError) as err:
        print(json.dumps({"status": "ERROR", "detail": str(err)}))
        return 2
    print(json.dumps(result, indent=2, default=lambda number: number.item()))
    if args.pair:
        return 0
    if args.calibrate:
        return {"PASS":0,"FAIL":1,"SKIPPED":3}[result["status"]]
    if args.nightly_method:
        return 0 if result["nightly_pass"] else 1
    return 0 if result["fault_rejected" if args.launch_only else "smoke_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
