#!/usr/bin/env python3
"""Compare a linked longitudinal slab control with the cold-beam dispersion law."""

import argparse
import json
import math
from pathlib import Path


NX, NY, NZ = 64, 4, 4
ELECTRON_MASS = float.fromhex("0x1.1f9d2625adabap-11")
CHARGE_MAGNITUDE = float.fromhex("0x1.fffffffffffffp-1")


def negative_roots(density, velocity):
    """Cold parallel proton + two equal cold electron beams in NORM units."""
    a = (2*math.pi / NZ * velocity)**2
    ion_frequency_squared = 4*math.pi*density*CHARGE_MAGNITUDE**2
    electron_frequency_squared = ion_frequency_squared/ELECTRON_MASS

    # u=omega^2. The two electron susceptibilities combine to
    # omega_pe^2*(u+a)/(u-a)^2. Ion mass is one in this fixture.
    def polynomial(u):
        return (u-ion_frequency_squared)*(u-a)**2-electron_frequency_squared*u*(u+a)

    if not (polynomial(-a) < 0 < polynomial(-a/2) and polynomial(0) < 0):
        raise ValueError("the declared beam parameters do not bracket two negative roots")
    roots = []
    for low, high in ((-a, -a/2), (-a/2, 0)):
        sign = polynomial(low)>0
        for _ in range(60):
            middle = (low+high)/2
            if (polynomial(middle)>0)==sign:
                low = middle
            else:
                high = middle
        roots.append(math.sqrt(-(low+high)/2))
    return roots


def projected_fields(folder, steps):
    profiles = [[0j]*NX for _ in range(steps+1)]
    points = set()
    phase = (1, -1j, -1, 1j)
    for path in folder.glob("slab-field-rank*.txt"):
        with path.open() as stream:
            for line in stream:
                row = line.split()
                step, i, j, k = map(int, row[:4])
                location = step, i, j, k
                if len(row)!=10 or location in points or not (
                    0<=step<=steps and 0<=i<NX and 0<=j<NY and 0<=k<NZ
                ):
                    raise ValueError(f"invalid or duplicate physical sample in {path}")
                points.add(location)
                profiles[step][i] += phase[k]*float.fromhex(row[6])
    if len(points)!=(steps+1)*NX*NY*NZ:
        raise ValueError(f"incomplete linked field trace in {folder}")
    return [2*max(map(abs, profile))/(NY*NZ) for profile in profiles]


def score(folder):
    lines = (folder/"stdout.log").read_text().splitlines()
    setup = dict(word.split("=") for line in lines if line.startswith("SLAB_EQ_SETUP ") for word in line.split()[1:])
    completed = [int(line.split()[1]) for line in lines if line.startswith("SLAB_EQ_COMPLETE ")]
    if completed!=[128]:
        raise ValueError(f"missing fixed 128-step run in {folder}")
    dt = float(setup["dt"])
    amplitude = projected_fields(folder, completed[0])
    envelope = [max(amplitude[first:first+8]) for first in range(0,128,8)]
    # Fit the last half of the series using short-window maxima to
    # reduce contamination by the fast stable plasma oscillation.
    times = [dt*(8*index+3.5) for index in range(8,16)]
    logs = [math.log(value) for value in envelope[8:]]
    center = sum(times)/len(times)
    rate = sum((t-center)*y for t,y in zip(times,logs))/sum((t-center)**2 for t in times)
    return {"dt": dt, "velocity": float(setup["vz"]), "density": float(setup["density"]),
            "envelope_over_seed": [x/amplitude[0] for x in envelope], "peak_over_seed": max(amplitude)/amplitude[0],
            "fitted_rate": rate}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    results = {name: score(args.runs/name) for name in ("beams-np1", "beams-np4", "cold-np1", "cold-np4")}
    beams = results["beams-np1"]
    rates = negative_roots(beams["density"], beams["velocity"])
    report = {"mode_k": 2*math.pi/NZ, "cold_beam_continuum_growth_rates": rates,
              "linked_modes": results, "scope": "Development mechanism control with a longitudinal electric seed."}
    args.out.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
