"""Identify transverse sectors in sampled linked SLAB-EQ field growth."""

import argparse
import json
from pathlib import Path

import numpy as np

from slab_eq_parallel import NX, NY, NZ


def read_fields(directory, shape=(NX, NY, NZ), last_step=None):
    nx, ny, nz = shape
    states = {}
    for path in sorted(directory.glob("slab-field-rank*.txt")):
        with path.open() as stream:
            for line in stream:
                words = line.split()
                if last_step is not None and words and int(words[0]) > last_step:
                    break
                if len(words) != 10:
                    raise ValueError(f"unexpected field record in {path}")
                step, x, y, z = map(int, words[:4])
                if step < 0 or not (0 <= x < nx and 0 <= y < ny and 0 <= z < nz):
                    raise ValueError(f"invalid physical field key in {path}")
                if step not in states:
                    states[step] = np.full((*shape, 6), np.nan)
                state = states[step]
                if np.isfinite(state[x, y, z, 0]):
                    raise ValueError(f"duplicate field key in {path}")
                row = tuple(map(float.fromhex, words[4:]))
                if not np.all(np.isfinite(row)):
                    raise ValueError(f"nonfinite field value in {path}")
                state[x, y, z] = row
    if 0 not in states or not all(np.all(np.isfinite(s)) for s in states.values()):
        raise ValueError("field snapshots must cover all physical cells and include step zero")
    return states


def analyse(directory, first, last):
    states = read_fields(directory)
    steps = [step for step in sorted(states) if first <= step <= last]
    if len(steps) < 3:
        raise ValueError("at least three complete field snapshots are required in the fit window")

    # Sources are already in E/(c B_ref) and B/B_ref. Subtract the
    # static background B in physical space before the FFT so the
    # axial slab does not swamp round-off-scale perturbations. The
    # equilibrium E is zero even when the linked test adds a seed.
    background = states[0].copy()
    background[..., :3] = 0
    spectra = np.asarray([np.fft.fftn(states[step]-background, axes=(0, 1, 2), norm="forward")
                          for step in steps])
    spectrum_x = np.fft.fftfreq(NX)*NX
    spectrum_y = np.fft.fftfreq(NY)*NY
    spectrum_z = np.fft.fftfreq(NZ)*NZ
    sectors = []
    for iy, ky in enumerate(spectrum_y):
        for iz, kz in enumerate(spectrum_z):
            # Retain every k_x in the sector. The actual slab is
            # inhomogeneous along x, even though y,z translations are
            # exact symmetries of the nominal quiet state.
            rows = np.abs(spectra[:, :, iy, iz])
            field_amplitudes = np.linalg.norm(rows, axis=1)
            total_amplitude = np.linalg.norm(field_amplitudes, axis=1)
            active = total_amplitude > 0
            rate = float(np.polyfit(np.asarray(steps)[active], np.log(total_amplitude[active]), 1)[0]) \
                if np.count_nonzero(active) >= 3 else None
            kx_bin = spectrum_x[np.argmax(np.linalg.norm(rows[-1], axis=1))]
            sectors.append({"mode_yz": [int(ky), int(kz)], "strongest_final_kx_bin": int(kx_bin),
                            "fitted_log_growth_per_step": rate,
                            "total_amplitude_at_first_and_last_step": total_amplitude[[0, -1]].tolist(),
                            "final_Ex_Ey_Ez_Bx_By_Bz_amplitude": field_amplitudes[-1].tolist()})
    sectors.sort(key=lambda row: row["total_amplitude_at_first_and_last_step"][-1], reverse=True)
    return {"scope": "exploratory growth diagnostic on linked field snapshots",
            "requested_steps": [first, last], "sampled_steps": steps, "sectors": sectors}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--fit", type=int, nargs=2, metavar=("FIRST", "LAST"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    first, last = args.fit
    if not 0 < first < last:
        parser.error("require 0 < FIRST < LAST")
    args.out.write_text(json.dumps(analyse(args.directory, first, last), indent=2, allow_nan=False)+"\n")
