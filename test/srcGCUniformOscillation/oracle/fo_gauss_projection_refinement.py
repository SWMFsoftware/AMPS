"""Check the periodic ECSIM taper's field intervention at independent h and dt.

The actual production fields, two bracketing charges, particle endpoints and
two Ampère face rows are read one step at a time. The oracle independently
inverts the periodic divergence symbol, and checks the impulse measured
from the stored electric fields. Comparisons use a common 1/8 time cadence.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from fo_gauss_ampere import COLUMNS, PADDING
from fo_gauss_linear_audit import fields, moment_rows
from fo_gauss_support import require


CADENCE = 0.125
STOP = 16.0
BOUND = 2.e-13
AXES = (0, 1, 2)


def max_abs(values):
    return float(np.max(np.abs(values)))


def describe(values):
    a = np.asarray(values)
    index = np.argmax(np.abs(a))
    return {"first": float(a[1]), "last": float(a[-1]),
            "max_abs": float(abs(a[index])), "peak_time": float(index*CADENCE)}


def records(path, first, last, dtype):
    require(path.stat().st_size == (last-first+1)*dtype.itemsize,
            f"incomplete frame count in {path.name}")
    data = np.memmap(path, dtype=dtype, mode="r")
    require(np.array_equal(data["step"], np.arange(first, last+1)),
            f"disordered or repeated frame in {path.name}")
    return data


def symbol(n):
    # The derivative from corners to centres is (e^{ik_j h}-1)/h.
    # Transverse corner averages supply (1+e^{ik_l h})/2 per axis.
    # Set the Nyquist phase exactly to -1 so transverse nulls are exact.
    waves = np.meshgrid(*([np.arange(n)]*3), indexing="ij")[::-1]
    phase = [np.exp(2j*np.pi*w/n) for w in waves]
    for w, p in zip(waves, phase):
        p[w == n//2] = -1.
    d = np.stack([(phase[j]-1.)*(1.+phase[(j+1)%3])*(1.+phase[(j+2)%3])/4.
                  for j in range(3)], axis=-1)
    norm = np.sum(abs(d)**2, axis=-1)
    null = (sum(w == n//2 for w in waves) >= 2) | (sum(w for w in waves) == 0)
    require(np.array_equal(norm == 0., null), "spectral null mask disagreement")
    return d, norm, null


def energy(values, h):
    x = np.asarray(values, dtype=np.longdouble)
    return h**3*np.sum(x*x, dtype=np.longdouble)/(8*np.pi)


def ampere_errors(record, gap, h, dt):
    """Check both actual solver faces against the native Ampère identity."""
    # Old/new tangential B samples are captured independently of the
    # assembler. Each pair of adjacent x-centre planes surrounds a face.
    rows = dict(zip(COLUMNS, np.moveaxis(record["rows"].astype(np.longdouble), -1, 0)))
    slabs = record["b"].astype(np.longdouble)
    curl = np.zeros((2, *rows["old_e"].shape), dtype=np.longdouble)
    scale = np.zeros_like(curl)
    for face, index in enumerate((0, gap)):
        for x, y, z in product((0, 1), repeat=3):
            values = np.roll(slabs[:, index+x], (z, y), axis=(1, 2))
            curl[:, face] += (1-2*y)*values[..., 2] - (1-2*z)*values[..., 1]
            scale[:, face] += abs(values[..., 2])+abs(values[..., 1])
    curl *= dt/(4*h)
    scale *= dt/(4*h)
    # Theta=1/2. Reconstruct the six signed pieces of ΔE, keeping
    # actual solve residual, RHS/matrix rounding and stored-field rounding.
    observed = rows["new_e"]-rows["old_e"]
    curl_step = 2*(rows["curl_old"]+rows["vacuum_old"]-rows["vacuum_increment"])
    storage = observed-2*rows["unknown"]
    balance = (curl_step + 2*(rows["explicit"]+rows["mass_old"]-rows["mass_increment"]
                              -rows["residual"]+rows["rhs_round"]+rows["matrix_round"]) + storage)
    row_scale = 2*rows["absolute_term_scale"]+abs(rows["old_e"])+abs(rows["new_e"])+abs(storage)
    midpoint = (curl[0]+curl[1])/2
    return {
        "ampere_balance": (max_abs(observed-balance), np.all(abs(observed-balance) <= PADDING*row_scale)),
        "ampere_old_curl": (max_abs(curl[0]-2*rows["curl_old"]), np.all(
            abs(curl[0]-2*rows["curl_old"]) <= PADDING*(row_scale+scale[0]))),
        "ampere_midpoint_curl": (max_abs(midpoint-curl_step), np.all(
            abs(midpoint-curl_step) <= PADDING*(row_scale+(scale[0]+scale[1])/2))),
    }


def verify(case, n, dt, projected, archived=False):
    lines = (case/"run.log").read_text().splitlines()
    exe = json.loads((case/"execution.json").read_text())
    require(exe["returncode"] == 0, f"linked run returned {exe['returncode']}")
    h = 8./n
    stride = int(CADENCE/dt)
    steps = int(STOP/dt)
    face = [int(4./h), int(4.5/h)]
    rays = face[1]-face[0]+2
    projections = list(fields(lines, "FO_GAUSS_FIELD_PROJECTION"))
    require([int(r["step"]) for r in projections] == list(range(steps+1)) and
            all(r["mode"] == ("projected" if projected else "native") for r in projections),
            "missing or incorrect projection receipts")
    (solves,) = tuple(fields(lines, "FO_GAUSS_PILOT_SOLVES"))
    require(int(solves["solves"]) == steps and int(solves["nonfinite"]) == 0 and
            int(solves["not_converged"]) == 0 and float(solves["tolerance"]) == 1e-6 and
            0. <= float(solves["relative_residual"]) <= 1e-6, "native ECSIM solve failed")
    require(any("zero=pass constant_checkerboard=pass" in line for line in lines),
            "missing zero/checkerboard kernel guard")
    event = np.arange(steps+1) % stride == 0
    event[0] = False
    event &= projected
    if not archived:
        (cadence,) = tuple(fields(lines, "FO_GAUSS_FIELD_CADENCE"))
        require((int(cadence["cells"]), float(cadence["h"]), float(cadence["dt"]),
                 float(cadence["cadence"]), int(cadence["stride"])) == (n, h, dt, CADENCE, stride),
                "refinement cadence receipt mismatch")
        require([int(p["event"]) for p in projections] == event.tolist() and
                [float(p["time"]) for p in projections] == (np.arange(steps+1)*dt).tolist(),
                "incorrect physical projection schedule")

    # The two retained native Ampère faces each contain n² x-component rows.
    # Each is followed by independent old/new B slabs x=left-1 to right.
    (ampere,) = tuple(fields(lines, "FO_GAUSS_AMPERE_V1"))
    require((int(ampere["steps"]), float(ampere["spacing"]), float(ampere["dt"]),
             float(ampere["theta"]), int(ampere["left"]), int(ampere["right"]),
             int(ampere["columns"])) == (steps, h, dt, .5, *face, 14) and
            (archived or int(ampere["slabs"]) == rays), "Ampère geometry receipt mismatch")
    amp_dtype = np.dtype([("step", "=u8"), ("rows", "=f8", (2, n, n, 14)),
                          ("b", "=f8", (2, rays, n, n, 3))])
    field_dtype = np.dtype([("step", "=u8"), ("values", "=f8", (n, n, n, 16))])
    endpoint_dtype = np.dtype([("step", "=u8"), ("marker", "=f8", (2*n**3, 8)),
                               ("charge", "=f8", (n, n, n))])
    amp = records(case/"gauss-ampere.bin", 1, steps, amp_dtype)
    vals = records(case/"taper-field-projection.bin", 0, steps, field_dtype)["values"]
    endpoints = records(case/"taper-endpoints.bin", 0, steps, endpoint_dtype)
    d, norm, null = symbol(n)
    moments = list(moment_rows(lines))
    require([int(x["step"]) for x in moments] == list(range(steps+1)), "missing species moment frame")
    charge = endpoints[0]["marker"][:, 1]
    w = np.abs(charge[charge != 0.]).reshape(-1, 2)
    species_mass = np.array([1., 25.])
    weights = w.sum(axis=0)
    measurements = {key: [] for key in (
        "gauss_pre_rms", "gauss_post_rms", "gamma_gauss_post_rms", "energy_impulse",
        "electric_energy", "magnetic_energy", "electron_kinetic_energy", "ion_kinetic_energy",
        "face_ex_pre_4", "face_ex_pre_4p5", "face_ex_post_4", "face_ex_post_4p5")}
    errors = {key: 0. for key in (
        "periodic_divergence", "projection_increment", "remaining_gauss",
        "intervention_curl", "published_next_face", "preintervention_face",
        "solve_midpoint_face", "stored_energy_impulse", "charge_storage", "moments",
        "ampere_balance", "ampere_old_curl", "ampere_midpoint_curl")}
    stale_max = 0.
    wrong_sign_max = 0.
    increment_max = 0.
    first_increment = 0.
    for j, (value, ends, p, m) in enumerate(zip(vals, endpoints, projections, moments)):
        require(np.isfinite(value).all() and np.isfinite(ends["marker"]).all(),
                f"nonfinite record at step {j}")
        oldq, newq, preD, postD = np.moveaxis(value[..., :4], -1, 0)
        pre, post, b, mid = [value[..., k:k+3] for k in (4, 7, 10, 13)]
        q = 2*np.pi*h*(oldq+newq)
        g0 = h*preD-q
        g1 = h*postD-q
        delta = post-pre
        increment_max = max(increment_max, max_abs(delta))
        scale = max(1., max_abs(pre), max_abs(h*preD), max_abs(g0))
        current_errors = {}
        pre_fft = np.fft.fftn(pre, axes=AXES)
        post_fft = np.fft.fftn(post, axes=AXES)
        current_errors["periodic_divergence"] = max(
            max_abs(np.fft.ifftn(np.sum(d*e, axis=-1), axes=AXES)-h*f)
            for e, f in ((pre_fft, preD), (post_fft, postD)))
        current_errors["charge_storage"] = max_abs(h**3*newq-ends["charge"])
        if j:
            require(np.array_equal(oldq, vals[j-1, ..., 1]), "charge history time-level mismatch")
            for key, (error, passed) in ampere_errors(amp[j-1], face[1]-face[0], h, dt).items():
                require(passed, f"{key} error {error:.3e} at step {j}")
                errors[key] = max(errors[key], error)
            for key, col, expect in (
                ("published_next_face", 0, vals[j-1, ..., 7]),
                ("preintervention_face", 13, pre[..., 0]),
                ("solve_midpoint_face", 1, mid[..., 0])):
                current_errors[key] = max_abs(amp[j-1]["rows"][..., col] - np.moveaxis(expect[..., face], -1, 0))
        else:
            require(max_abs(g0) == 0. and max_abs(delta) == 0., "launch is not an exact no-op")
        if event[j]:
            # D deltaE = -g for each visible mode. The adjoint field
            # solution is curl-free, including on the staggered lattice.
            ghat = np.fft.fftn(g0, axes=AXES)
            factor = np.divide(-ghat, norm, out=np.zeros_like(ghat), where=~null)
            expected = np.fft.ifftn(factor[..., None]*d.conj(), axes=AXES).real
            remaining = np.fft.ifftn(ghat*null, axes=AXES).real
            current_errors["projection_increment"] = max_abs(delta-expected)
            current_errors["remaining_gauss"] = max_abs(g1-remaining)
            dhat = np.fft.fftn(delta, axes=AXES)
            current_errors["intervention_curl"] = max(max_abs(np.fft.ifftn(
                d[..., k]*dhat[..., l]-d[..., l]*dhat[..., k], axes=AXES))/h
                for k, l in ((0, 1), (0, 2), (1, 2)))
            wrong_sign_max = max(wrong_sign_max, 2*max_abs(g0-remaining))
            stale_max = max(stale_max, float(p["stale"]))
            if j == stride:
                first_increment = max_abs(delta)
                require(float(p["stale"]) > 100*BOUND*scale,
                        "omitting the owner publish did not resolve a stale remote field")
        else:
            require(np.array_equal(pre, post) and np.array_equal(preD, postD) and
                    float(p["impulse"]) == 0. and float(p["stale"]) == 0.
                    and int(p["iterations"]) == 0, "field changed outside the intervention cadence")

        k0, k1 = energy(pre, h), energy(post, h)
        impulse = np.longdouble(p["impulse"])
        current_errors["stored_energy_impulse"] = float(abs(k1-k0-impulse))
        vel = ends["marker"][charge != 0., 5:8].reshape(-1, 2, 3)
        mean = np.sum(w[..., None]*vel, axis=0, dtype=np.longdouble)/weights[:, None]
        variance = np.sum(w*np.sum((vel-mean)**2, axis=-1), axis=0)/weights/3.
        kinetic = np.sum(w*np.sum(vel**2, axis=-1), axis=0, dtype=np.longdouble)*species_mass/2.
        rgamma = g1/h-4*np.pi*.01*(newq-oldq)
        gauss0 = np.sqrt(np.mean((g0/h)**2))
        gauss1 = np.sqrt(np.mean((g1/h)**2))
        gauss_gamma = np.sqrt(np.mean(rgamma**2))
        expected = {"Rhalf": gauss1*8.**1.5, "Rgamma": gauss_gamma*8.**1.5}
        for s in (0, 1):
            expected.update({f"s{s}_{key}": val for key, val in zip(
                ("W", "ux", "uy", "uz", "variance"), (weights[s], *mean[s], variance[s]))})
        current_errors["moments"] = max(abs(float(m[key]-val)) for key, val in expected.items())
        for key, error in current_errors.items():
            require(error <= BOUND*scale, f"{key} error {error:.3e} at step {j}")
            errors[key] = max(errors[key], error)
        face0 = np.sum(pre[..., face, 0], axis=(0, 1), dtype=np.longdouble)*h**2
        face1 = np.sum(post[..., face, 0], axis=(0, 1), dtype=np.longdouble)*h**2
        for lst, measurement in zip(measurements.values(), (
                gauss0, gauss1, gauss_gamma, impulse, k1, energy(b, h), *kinetic, *face0, *face1)):
            lst.append(measurement)

    require(not projected or wrong_sign_max > 100*BOUND, "wrong-sign control was unresolved")
    total = sum(np.asarray(measurements[k]) for k in
                ("electric_energy", "magnetic_energy", "electron_kinetic_energy", "ion_kinetic_energy"))
    cumulative = np.cumsum(measurements["energy_impulse"])
    measurements["cumulative_energy_impulse"] = cumulative
    measurements["total_energy_ledger_remainder"] = total-total[0]-cumulative
    for key in moments[0]:
        if key.startswith(("s0_", "s1_")):
            measurements[key] = [row[key] for row in moments]
    fixed_time = {key: np.asarray(series, dtype=float)[::stride].tolist()
                  for key, series in measurements.items()}
    return dict(
        solves=steps, interventions=int(np.count_nonzero(event)), checked_errors=errors,
        peak_field_increment=increment_max, first_field_increment=first_increment,
        omitted_publish_control=stale_max, wrong_sign_control=wrong_sign_max,
        residual=float(solves["relative_residual"]), wall_seconds=exe["wall_seconds"],
        summaries={key: describe(series) for key, series in fixed_time.items()},
        time_series=fixed_time), vals, endpoints


def paired(directory, previous, n, dt, label, archived=False):
    prefix = "" if archived else label+"-"
    native, f0, p0 = verify(directory/(prefix+"native"), n, dt, False, archived)
    projected, f1, p1 = verify(directory/(prefix+"projected"), n, dt, True, archived)
    stride = int(CADENCE/dt)
    require(np.array_equal(f0[:stride, ...], f1[:stride, ...]) and
            np.array_equal(f0[stride, ..., :3], f1[stride, ..., :3]) and
            np.array_equal(f0[stride, ..., 4:7], f1[stride, ..., 4:7]) and
            np.array_equal(f0[stride, ..., 10:], f1[stride, ..., 10:]) and
            np.array_equal(p0[:stride+1], p1[:stride+1]),
            "fields or particles differ before the first projection")
    if previous and n == 16:
        require(np.array_equal(f0[0], previous[0]) and np.array_equal(p0[0], previous[1]),
                "fixed-grid half-step loading did not reproduce the archived launch")
    difference = {key: describe(np.asarray(x)-native["time_series"][key])
                  for key, x in projected["time_series"].items()}
    max_paired_velocity = []
    for j in range(0, len(p0), stride):
        max_paired_velocity.append(max_abs(p1[j]["marker"][:, 5:8]-p0[j]["marker"][:, 5:8]))
    difference["max_paired_marker_velocity"] = describe(max_paired_velocity)
    return dict(n=n, h=8./n, dt=dt, native=native, projected=projected,
                projected_minus_native=difference), (f0[0].copy(), p0[0].copy())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    base, launch = paired(args.archive, None, 16, .125, "base", True)
    dt, _ = paired(args.packet, launch, 16, .0625, "dt-half")
    h, _ = paired(args.packet, launch, 32, .125, "h-half")
    result = dict(status="PASS", particle_correction_efficacy="SKIPPED",
                  base=base, dt_half=dt, h_half=h, common_times=np.arange(129).tolist())
    result["common_times"] = [j*CADENCE for j in result["common_times"]]
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
