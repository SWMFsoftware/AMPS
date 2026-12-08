"""Replay direct-centre transport on the recorded correction-off taper.

All face transfers and cell charges are extensive Gaussian NORM values.
The midpoint current and charge blend are compared only after a real
preceding drift is available. The particle/field simulation is diagnostic-
only: neither the reference transfer nor the Fourier split drives Maxwell.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np

from fo_gauss_ampere import (AREA, BETA, DT, ETA, GAMMA, H, N, NSTEPS, TRACE,
                             VOLUME, check_pilot_replay, fields, require, steps_max)
from fo_gauss_support import checksum

CELLS = N**3
LENGTH = N*H
MARKERS = 2*CELLS
EPS = np.finfo(float).eps
ENDPOINT = np.dtype([("step", "=u8"), ("marker", "=f8", (MARKERS, 8)),
                     ("charge", "=f8", (N, N, N))])
CURRENT = np.dtype([("step", "=u8"), ("pieces", "=f8", (N, N, N, 3, 3))])


def records(path, layout, first, last):
    require(path.stat().st_size == (last-first+1)*layout.itemsize,
            f"wrong record count in {path}")
    data = np.fromfile(path, dtype=layout)
    require(np.array_equal(data["step"], np.arange(first, last+1)),
            f"disordered or repeated frame in {path}")
    require(all(np.isfinite(data[c]).all() for c in layout.names),
            f"nonfinite record in {path}")
    return data


def anchor(endpoints):
    """Validate identities, represented charge and the actual straight drift."""
    all_rows = endpoints["marker"]
    keys = np.arange(MARKERS)
    sx = (keys//2)%N
    occupied = (sx != 7) & (sx != 8)
    require(not np.any(all_rows[:, ~occupied]), "unexpected marker in launch void")
    m = all_rows[:, occupied]
    owner, charge = m[:, :, 0], m[:, :, 1]
    s = keys[occupied]%2
    require(np.isin(owner, np.arange(1, 5)).all() and
            np.array_equal(charge, np.broadcast_to(charge[0], charge.shape)),
            "invalid owner or signed represented charge changed on exchange")
    xp = (((keys//2)[:, None]//np.array([1, N, N*N]))%N+.75)*H
    q_expected = ((2*s-1)*VOLUME/16)*np.minimum(1., np.abs(xp[occupied, 0]-4.)-.5)
    require(np.array_equal(m[0, :, 2:5], xp[occupied]) and
            np.max(abs(charge[0]-q_expected)) <= 16*EPS*np.max(abs(q_expected)),
            "endpoint ID or launch fixture differs")
    positions, velocity = m[..., 2:5], m[..., 5:8]
    require(np.all((positions >= 0.) & (positions < LENGTH)),
            "endpoint outside periodic domain")
    delta = np.diff(positions, axis=0)
    wraps = np.rint(delta/LENGTH)
    delta -= LENGTH*wraps
    bound = 64*EPS*LENGTH
    drift_error = np.max(abs(delta-DT*velocity[1:]))
    require(drift_error <= bound and np.max(abs(DT*velocity[1:])) < H/2,
            "periodic lift disagrees with a short Lapenta2017 straight drift")
    return s, charge[0], positions, velocity, positions[:-1]+delta, {
        "marker_count": len(s),
        "owner_changes": int(np.count_nonzero(np.diff(owner, axis=0))),
        "periodic_coordinate_wraps": int(np.count_nonzero(wraps)),
        "maximum_drift_error": float(drift_error),
        "drift_error_bound": bound,
    }


def deposit(s, q, positions):
    """Independent endpoint charge using the centre tents at actual positions."""
    r = positions/H-.5
    base = np.floor(r).astype(int)
    a = r-base
    result = np.zeros((len(positions), 2*CELLS))
    for bits in product((0, 1), repeat=3):
        r = (base+bits)%N
        key = s*CELLS+r[..., 0]+N*(r[..., 1]+N*r[..., 2])
        w = q*np.prod(np.where(bits, a, 1.-a), axis=-1)
        for frame, indices, weights in zip(result, key, w):
            frame += np.bincount(indices, weights, minlength=2*CELLS)
    return result.reshape(-1, 2, N, N, N)


def transfer_flux(s, q, positions, ends, kernel, output):
    """Call the common centre-CIC segment transport outside the AMPS run."""
    source, target = output/"kernel-paths.bin", output/"kernel-faces.bin"
    with source.open("xb") as f:
        for start, end in zip(positions[:-1], ends):
            np.column_stack((s, q, start, end)).tofile(f)
    subprocess.run([str(kernel.resolve()), str(source), str(target)], check=True)
    expected = NSTEPS*2*CELLS*3
    require(target.stat().st_size == expected*8, "incomplete transport output")
    result = np.fromfile(target, dtype="=f8").reshape(NSTEPS, 2, N, N, N, 3)
    require(np.isfinite(result).all(), "nonfinite trajectory transfer")
    return result


def axial_reference(s, q, positions, velocity, ends):
    """Independent transverse reductions of the box and corner hats."""
    start, end = positions[:-1, :, 0], ends[..., 0]
    a, b = np.minimum(start, end), np.maximum(start, end)
    orientation = np.sign(end-start)
    box, triangle, sampled = (np.zeros((NSTEPS, 2, N)) for _ in range(3))
    clearance = np.zeros((2, N))

    def triangle_primitive(u):
        # Integral from -infinity to u of max(0,1-|x|).
        u = np.clip(u, -1., 1.)
        return np.where(u < 0., .5*(1.+u)**2, 1.-.5*(1.-u)**2)

    for i in range(N):
        x = i*H
        face = x+LENGTH*np.rint((start-x)/LENGTH)
        overlap = np.maximum(0., np.minimum(face+H/2, b)-np.maximum(face-H/2, a))
        # Divide by h to convert the interval length to a shape fraction.
        tx = q*orientation*overlap/H
        ty = q*(triangle_primitive((end-face)/H)-triangle_primitive((start-face)/H))
        # Free midpoint velocity deposited at the actual central position.
        # Its axial plane integral is also independent of any y,z weights.
        hat = np.maximum(0., 1.-abs((start-face)/H))
        tz = q*DT*.5*(velocity[:-1, :, 0]+velocity[1:, :, 0])*hat/H
        for label in (0, 1):
            select = s == label
            # A zero integrated plane sum can hide opposing particle
            # transfers. The minimum path-to-face distance distinguishes
            # cancellation from genuinely empty one-dimensional support.
            clearance[label, i] = np.min(np.maximum(a-face, face-b)[:, select])
            for out, row in ((box, tx), (triangle, ty), (sampled, tz)):
                out[:, label, i] = np.sum(row[:, select], axis=1, dtype=np.longdouble)
    return box, triangle, sampled, clearance


def solve_summary(values):
    """Retain the actual solve labels after dropping the unpaired first solve."""
    result = steps_max(values)
    return dict(max_abs=result["max_abs"], peak_solve=result["peak_step"]+1,
                peak_signed=result["peak_signed"], rms=result["rms"],
                first_paired=result["first"], sum=result["sum"])


def native_faces(current):
    """Multiply the four-corner normal average by the face area and dt."""
    result = np.empty_like(current)
    for d in range(3):
        v = current[..., d]
        # Spatial axes are z,y,x and the transverse average is one-sided
        # from the low corner of the canonical low face of each cell.
        for axis in (-1-(d+1)%3, -1-(d+2)%3):
            v = .5*(v+np.roll(v, -1, axis=axis))
        result[..., d] = AREA*DT*v
    return result


def outflow(faces):
    """Apply the oriented extensive periodic face-to-cell incidence."""
    return sum(np.roll(faces[..., d], -1, axis=-1-d)-faces[..., d] for d in range(3))


def visible_split(q):
    """Project by the analytic left nulls of the native Gauss divergence."""
    wave = np.indices((N, N, N))
    null = (wave == N//2).sum(axis=0) >= 2
    null[0, 0, 0] = True
    spectrum = np.fft.fftn(q, axes=(-3, -2, -1))
    invisible = np.fft.ifftn(spectrum*null, axes=(-3, -2, -1)).real
    return q-invisible, invisible


def compare(ledger, reference, allowance, context):
    error = float(np.max(abs(ledger-reference)))
    require(np.isfinite(error) and error <= allowance, f"{context}: {error} > {allowance}")
    return error


def main(case, archived, kernel, output):
    lines = (case/"run.log").read_text().splitlines()
    (receipt,) = tuple(fields(lines, "FO_GAUSS_TAPER_PATHS_V1"))
    require(tuple(int(receipt[k]) for k in ("version", "slots", "columns", "cells")) ==
            (1, MARKERS, 8, CELLS), "wrong taper capture layout")
    (solves,) = tuple(fields(lines, "FO_GAUSS_PILOT_SOLVES"))
    require(int(solves["solves"]) == NSTEPS and int(solves["nonfinite"]) == 0 and
            int(solves["not_converged"]) == 0 and float(solves["tolerance"]) == 1e-6 and
            0. <= float(solves["relative_residual"]) <= 1e-6, "incomplete field solve")
    passivity = check_pilot_replay(case, archived, lines, False)
    require(passivity["pass_"], "diagnostic changes archived pilot history")
    output.mkdir()
    endpoint_file, current_file, ampere_file, request_file = (case/f for f in
        ("taper-endpoints.bin", "taper-current.bin", "gauss-ampere.bin", "gauss-density-request.f64"))
    endpoints = records(endpoint_file, ENDPOINT, 0, NSTEPS)
    current = records(current_file, CURRENT, 1, NSTEPS)["pieces"]
    ampere = records(ampere_file, TRACE, 1, NSTEPS)["rows"]
    s, q, positions, velocity, ends, roster = anchor(endpoints)
    budget = 8192*EPS*np.sum(abs(q))
    deposited = deposit(s, q, positions)
    physical = deposited.sum(axis=1)
    production_check = compare(physical, endpoints["charge"], budget, "production centre charge")
    transfer = transfer_flux(s, q, positions, ends, kernel, output)
    axial_box, axial_triangle, axial_sample, clearance = axial_reference(s, q, positions, velocity, ends)
    axial_transfer = transfer[..., 0].sum(axis=(2, 3))
    axial_check = compare(axial_transfer, axial_box, budget, "independent direct-centre plane")
    one_push_charge = np.diff(deposited, axis=0)
    path_outflow = outflow(transfer)
    one_push_error = compare(one_push_charge+path_outflow, 0., budget, "one-push local balance")
    charge_change = .5*(deposited[2:]-deposited[:-2])
    path_error = compare(charge_change+.5*(path_outflow[1:]+path_outflow[:-1]), 0., budget,
                         "two-push local balance")
    native = native_faces(current.sum(axis=-1))
    axial_native = native[..., 0].sum(axis=(1, 2))
    old_ampere_flux = AREA*DT*(-ampere[..., 6]-ampere[..., 7]+ampere[..., 8]).sum(axis=(2, 3))/BETA
    current_error = compare(axial_native[:, [8, 9]], old_ampere_flux, budget, "native Ampere face terms")
    prior_ampere_file = archived/"gauss-ampere.bin"
    prior_ampere = records(prior_ampere_file, TRACE, 1, NSTEPS)["rows"]
    prior_flux = AREA*DT*(-prior_ampere[..., 6]-prior_ampere[..., 7]+prior_ampere[..., 8]).sum(axis=(2, 3))/BETA
    passivity["max_archived_corner_current_difference"] = compare(
        axial_native[:, [8, 9]], prior_flux, budget, "archived native Ampere face terms")
    passivity["ampere_binary_identical"] = checksum(ampere_file) == checksum(prior_ampere_file)
    sampled_error = compare(axial_native, axial_sample.sum(axis=1), budget, "actual particle midpoint current")
    discrepancy = charge_change.sum(axis=1)+outflow(native[1:])
    visible, invisible = visible_split(discrepancy)
    # Compare the pace at which the unresolved Gauss request changes with
    # the staggered continuity defect at the actual unsupported plane.
    # The separate Ampere field trace resolves the small signed solve error.
    request = np.fromfile(request_file, dtype="=f8").reshape(-1, N, N, N)
    require(request.shape == (NSTEPS+1, N, N, N) and np.isfinite(request).all(), "wrong Gauss history")
    prior_request_file = archived/"gauss-density-request.f64"
    prior_request = np.fromfile(prior_request_file, dtype="=f8").reshape(request.shape)
    passivity["max_configured_request_difference"] = compare(
        VOLUME*request, VOLUME*prior_request, budget, "archived Gauss request evolution")
    field_charge = VOLUME*GAMMA/ETA*request + (GAMMA-.5)*np.diff(physical, axis=0, prepend=physical[:1])
    plane = lambda a: np.sum(a[..., 8], axis=(-2, -1), dtype=np.longdouble)
    field_closure = plane(np.diff(field_charge, axis=0)[1:]+discrepancy)
    # Under the native Maxwell step, deltaE/(4 pi) + dt J accounts for
    # the magnetic curl and the residual/storage components of the update.
    # Independently use the previous per-face Ampere reconstruction.
    field_flux = AREA*np.sum(ampere[..., -1]-ampere[..., 0], axis=(2, 3), dtype=np.longdouble)/(4*np.pi)
    measured_remainder = np.diff(field_flux+old_ampere_flux, axis=1)[:, 0]
    field_error = compare(field_closure, measured_remainder[1:], budget, "excluded plane Gauss evolution")
    # Fault controls use observed charge changes. Shift the trajectory
    # one push or reverse its sign while retaining the actual charge frame.
    bad_sign = float(np.max(abs(one_push_charge-path_outflow)))
    bad_time = float(np.max(abs(charge_change+path_outflow[1:])))
    require(min(bad_sign, bad_time) > 100*budget, "negative controls unresolved")
    altered = endpoints[:1].copy()
    altered["marker"][0, 0, 2] += .01
    try:
        anchor(altered)
    except ValueError:
        pass
    else:
        raise ValueError("negative launch identity control was not detected")
    checker = (-1.)**np.indices((N, N, N))[1:].sum(axis=0)
    compare(visible_split(checker)[0], 0., budget, "checkerboard projection")
    compare(visible_split(np.roll(checker, 1, axis=0))[1], checker, budget, "invisible checkerboard")
    plane_scores = {}
    for i in (8, 9):
        require(np.all(clearance[:, i] > H/2) and not np.any(axial_box[..., i]),
                "diagnostic face acquired path support")
        box = .5*(axial_box[:-1, :, i]+axial_box[1:, :, i])
        triangle = .5*(axial_triangle[:-1, :, i]+axial_triangle[1:, :, i]).sum(axis=1)
        native_flux = axial_native[1:, i]
        plane_scores[str(i*H)] = dict(
            minimum_electron_path_distance=float(clearance[0, i]),
            minimum_ion_path_distance=float(clearance[1, i]),
            electron=solve_summary(box[:, 0]), ion=solve_summary(box[:, 1]),
            native=solve_summary(native_flux), trajectory=solve_summary(box.sum(axis=1)),
            difference=solve_summary(native_flux-box.sum(axis=1)),
            time_sampling=solve_summary(native_flux-triangle),
            shape_difference=solve_summary(triangle-box.sum(axis=1)),
            accumulated_difference=solve_summary(np.cumsum(native_flux-box.sum(axis=1))),
        )
    norm = lambda x: float(np.linalg.norm(x))
    np.savez_compressed(output/"history.npz", species_charge=deposited, path_faces=transfer,
                        native_faces=native, native_defect=discrepancy,
                        visible_defect=visible, invisible_defect=invisible,
                        axial_path=axial_box, axial_triangle=axial_triangle, axial_native=axial_native)
    return dict(status="PASS", first_native_solve=2, last_native_solve=128, signed_units="Gaussian NORM charge",
                allowance=float(budget), roster=roster, passivity=passivity, solves=solves,
                max_errors=dict(one_push=one_push_error, two_push=path_error, production_charge=production_check,
                                axial_oracle=axial_check, ampere_crosscheck=current_error,
                                mover_midpoint_current=sampled_error, gauss_face_identity=field_error),
                negative_control=dict(wrong_sign=bad_sign, wrong_time=bad_time),
                all_cells=dict(
                    max_abs_native=float(np.max(abs(discrepancy))), norm_native=norm(discrepancy),
                    percent_null_power=100*(norm(invisible)/norm(discrepancy))**2,
                    max_abs_accumulated_visible=float(np.max(abs(np.cumsum(visible, axis=0)))),
                    percent_cumulative_null_power=100*(norm(invisible.sum(axis=0))/norm(discrepancy.sum(axis=0)))**2),
                plane_scores=plane_scores,
                excluded_plane=dict(trajectory=solve_summary(plane(.5*(path_outflow[:-1]+path_outflow[1:]).sum(axis=1))),
                                    native_defect=solve_summary(plane(discrepancy)),
                                    visible=solve_summary(plane(visible)),
                                    max_gauss_ledger_remainder=float(np.max(abs(field_closure)))),
                hashes={str(f): checksum(f) for f in (endpoint_file, current_file, ampere_file, request_file,
                                                     prior_ampere_file, prior_request_file, kernel)})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "archived_off", "kernel", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    result = main(a.case, a.archived_off, a.kernel, a.output)
    with (a.output/"result.json").open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
