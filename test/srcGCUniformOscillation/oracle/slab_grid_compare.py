#!/usr/bin/env python3
"""Compare linked signed-seed responses at fixed time and physical wave index."""

import argparse
import json
import math
from pathlib import Path
import re

import numpy as np

from slab_null_modes import read_fields

COMPONENTS = np.array([1, -0.5, 0.25])


def receipt(path, grid, dt, seed, prefix_step=None):
    if prefix_step is None and (path / "exit_code").read_text().strip() != "0":
        raise ValueError(f"unsuccessful linked run: {path}")
    lines = (path / "slab-eq.input").read_text().split()
    beta, steps = float(lines[0]), int(lines[1])
    nx = 64 * grid
    fields = np.array(lines[2:2+nx], dtype=float)
    tail = list(map(float, lines[2+nx:]))
    if len(tail) != 3 or tail[:2] != [float(dt), seed]:
        raise ValueError(f"input does not match the requested signed run: {path}")
    log = (path / "stdout.log").read_text()
    mesh = re.search(r"^SLAB_EQ_GRID (\d+) (\d+) (\d+) h=(\S+) rho=(\S+)$", log, re.M)
    physical_setup = re.search(r"^SLAB_EQ_SETUP (.+)$", log, re.M)
    terminal = f"SLAB_EQ_COMPLETE {steps}\n" if prefix_step is None else f"SLAB_EQ_STEP {prefix_step} "
    if not mesh or not physical_setup or terminal not in log:
        raise ValueError(f"missing linked grid, setup, or requested terminal record: {path}")
    shape = tuple(map(int, mesh.groups()[:3]))
    if shape != (nx, 4*grid, 4*grid) or float(mesh[4]) != 1/grid or float(mesh[5]) != 0.06:
        raise ValueError(f"linked box or physical gyroradius changed: {path}")
    setup = {key: float(value) for token in physical_setup[1].split() for key, value in [token.split("=")]}
    return shape, fields, beta, steps, setup


def compare(plus, minus, grid, dt, amplitude, modes, first, last, zero=None, half=None, prefix=False):
    if amplitude <= 0 or grid not in (1, 2) or dt <= 0:
        raise ValueError("invalid grid, timestep or amplitude")
    prefix_step = last//dt if prefix else None
    shape, fields, beta, steps, setup = receipt(plus, grid, dt, amplitude, prefix_step)
    shape_m, fields_m, beta_m, steps_m, setup_m = receipt(minus, grid, dt, -amplitude, prefix_step)
    if (shape, beta, steps, setup) != (shape_m, beta_m, steps_m, setup_m) or not np.array_equal(fields, fields_m):
        raise ValueError("positive and negative runs use different backgrounds")
    if zero is not None:
        shape_z, fields_z, beta_z, steps_z, setup_z = receipt(zero, grid, dt, 0, prefix_step)
        if (shape, beta, steps, setup) != (shape_z, beta_z, steps_z, setup_z) or not np.array_equal(fields, fields_z):
            raise ValueError("unseeded control uses a different background")
    run_plus, run_minus = (read_fields(path, shape, prefix_step) for path in (plus, minus))
    run_zero = read_fields(zero, shape, prefix_step) if zero is not None else None
    if run_plus.keys() != run_minus.keys() or (run_zero is not None and run_plus.keys() != run_zero.keys()):
        raise ValueError("signed and unseeded snapshots do not share the same time keys")
    times = sorted(run_plus)
    if not 0 <= first < last <= dt*steps or first not in [t*dt for t in times] or last not in [t*dt for t in times]:
        raise ValueError("fit window must use archived times in reference cyclotron units")
    samples = [t for t in times if first <= t*dt <= last]
    if len(samples) < 3:
        raise ValueError("fit needs at least three archived samples")
    coordinates = np.ogrid[tuple(slice(n) for n in shape)]
    seed = sum(np.cos(2*math.pi*sum(m[d]*coordinates[d]/shape[d] for d in range(3))) for m in modes)
    expected = seed[..., None]*COMPONENTS
    # Check the linked seed on all physical corners before scoring any gain.
    for sample, sign in [(run_plus[0], 1), (run_minus[0], -1)]:
        if np.max(np.abs(sample[..., :3]/amplitude-sign*expected)) > 2e-13:
            raise ValueError("first linked E does not match the declared cosine seed")
    if not np.array_equal(run_plus[0][..., 3:], run_minus[0][..., 3:]):
        raise ValueError("signed seed changed the initial B")
    def fft(data):
        return np.fft.fftn(data, axes=(0, 1, 2), norm="forward")

    initial = fft((run_plus[0]-run_minus[0])/(2*amplitude))
    signed = np.asarray([fft((run_plus[t]-run_minus[t])/(2*amplitude)) for t in samples])
    # Subtract both signed copies against the unseeded run in real space.
    # This measures even-in-amplitude drift and rounding in the paired test.
    even = None
    if run_zero is not None:
        even = np.asarray([fft(((run_plus[t]-run_zero[t])+(run_minus[t]-run_zero[t]))/(2*amplitude))
                           for t in samples])
        run_zero = run_zero[samples[-1]]-run_zero[0]
    half_error = None
    if half:
        for path, sign in zip(half, (1, -1)):
            shape_h, fields_h, beta_h, _, setup_h = receipt(path, grid, dt, sign*amplitude/2)
            if (shape_h, beta_h, setup_h) != (shape, beta, setup) or not np.array_equal(fields, fields_h):
                raise ValueError("half-amplitude control uses a different background")
        half_plus, half_minus = (read_fields(path, shape) for path in half)
        if half_plus.keys() != half_minus.keys():
            raise ValueError("half-amplitude snapshots do not share the same time keys")
        common = [t for t in samples if t in half_plus and t in half_minus]
        if common:
            half_error = np.asarray([fft((half_plus[t]-half_minus[t])/amplitude -
                                         (run_plus[t]-run_minus[t])/(2*amplitude)) for t in common])
    rows = []
    x_indices = np.rint(np.fft.fftfreq(shape[0])*shape[0]).astype(int)
    for kx, ky, kz in modes:
        i, j, k = kx%shape[0], ky%shape[1], kz%shape[2]
        norm = np.linalg.norm(initial[:, j, k])
        if not norm > 0:
            raise ValueError("declared seed has no response in its transverse sector")
        amplitudes = np.linalg.norm(signed[:, :, j, k], axis=(1, 2))
        if np.min(amplitudes) <= 0:
            raise ValueError("zero response in the fit window")
        direct = np.linalg.norm(signed[:, i, j, k], axis=1)
        last_bins = np.linalg.norm(signed[-1, :, j, k], axis=1)
        order = np.argsort(last_bins)[::-1]
        # Use the production corner/centre symbol after accounting for their
        # staggering. This is a mode label, independent of the measured gain.
        phase = np.pi*np.array([kx, ky, kz])/shape
        cosine = np.cos(phase)
        for axis, index in enumerate((kx, ky, kz)):
            if 2*abs(index) == shape[axis]:
                cosine[axis] = 0
        derivative = [2*grid*math.sin(phase[d])*math.prod(cosine[b] for b in range(3) if b!=d)
                      for d in range(3)]
        rows.append({
            "mode": [kx, ky, kz],
            "legacy_curl_derivative_in_inverse_length": derivative,
            "sector_first_last_over_seed": (amplitudes[[0, -1]]/norm).tolist(),
            "sector_window_gain": float(amplitudes[-1]/amplitudes[0]),
            "sector_log_growth_per_omega_t": float(np.polyfit(np.asarray(samples)*dt, np.log(amplitudes), 1)[0]),
            "direct_mode_first_over_seed": float(direct[0]/norm),
            "direct_mode_last_over_seed": float(direct[-1]/norm),
            "direct_mode_final_Ex_Ey_Ez_Bx_By_Bz_over_seed": (np.abs(signed[-1, i, j, k])/norm).tolist(),
            "last_largest_kx_bins": [[int(x_indices[b]), float(last_bins[b]/norm)] for b in order[:4]],
            "even_error_max_over_response": None if even is None else float(
                np.max(np.linalg.norm(even[:, :, j, k], axis=(1, 2))/amplitudes)),
            "unseeded_sector_final_over_seed": None if run_zero is None else float(
                np.linalg.norm(fft(run_zero)[:, j, k])/(amplitude*norm)),
            "half_seed_difference_max_over_seed": None if half_error is None else float(
                np.max(np.linalg.norm(half_error[:, :, j, k], axis=(1, 2)))/norm),
        })
    return {"scope": "snapshot prefix of linked run" if prefix else "completed linked pair",
            "grid": shape, "physical_box": [64, 4, 4], "omega_dt": dt,
            "omega_time_window": [first, last], "seed_amplitude": amplitude,
            "linked_setup": setup, "sectors": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plus", type=Path)
    parser.add_argument("minus", type=Path)
    parser.add_argument("--zero", type=Path)
    parser.add_argument("--half", type=Path, nargs=2, metavar=("PLUS", "MINUS"))
    parser.add_argument("--grid", type=int, required=True)
    parser.add_argument("--dt", type=int, required=True)
    parser.add_argument("--amplitude", type=float, default=1e-11)
    parser.add_argument("--mode", type=int, action="append", nargs=3, required=True)
    parser.add_argument("--window", type=int, nargs=2, required=True)
    parser.add_argument("--prefix", action="store_true", help="score complete snapshots while the linked runs advance")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.plus, args.minus, args.grid, args.dt, args.amplitude, args.mode,
                     *args.window, zero=args.zero, half=args.half, prefix=args.prefix)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
