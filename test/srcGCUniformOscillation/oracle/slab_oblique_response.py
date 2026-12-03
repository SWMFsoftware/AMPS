#!/usr/bin/env python3
"""Score a single-mode, signed SLAB-EQ response and its particle currents."""

import argparse
import json
from pathlib import Path

import numpy as np

from slab_grid_compare import compare, receipt


def read_modal(run, load, dt, amplitude, last):
    shape, field, beta, steps, setup = receipt(run, 2, dt, amplitude)
    configuration = (run / "setup.txt").read_text().split()
    stride = int(next(x.split("=")[1] for x in configuration if x.startswith("stride=")))
    moments = None
    rows = {}
    with (run / "stdout.log").open() as stream:
        for line in stream:
            if line.startswith("SLAB_EQ_LOAD "):
                _, observed, count, weight, momentum, second = line.split()
                if observed != load or moments is not None:
                    raise ValueError(f"wrong or duplicate loaded moments in {run}")
                moments = np.array([count, weight, momentum, second], dtype=float)
            elif line.startswith("SLAB_EQ_MODAL "):
                _, index, *values = line.split()
                index = int(index)
                if index in rows or len(values) != 20:
                    raise ValueError(f"invalid modal transition in {run}")
                real = np.array([float.fromhex(x) for x in values])
                rows[index] = real[::2]+1j*real[1::2]
    if sorted(rows) != list(range(0,steps,stride)) or moments is None:
        raise ValueError(f"incomplete modal trace in {run}")
    if last > steps*dt:
        raise ValueError("requested physical window exceeds the run")
    # Both diagnostic loads have 8 GC markers per cell. Check actual
    # represented weight and v_parallel moments from the linked list.
    volume = np.prod(shape)/8
    weight = volume*setup["density"]
    expected = np.array([8*np.prod(shape), weight, 0, weight*setup["vz"]**2])
    error = abs(moments-expected)/np.array([expected[0], weight, weight*setup["vz"], expected[3]])
    if not np.all(np.isfinite(error)) or np.max(error)>3e-14:
        raise ValueError(f"linked load does not preserve the declared moments in {run}: {error}")
    times = np.array([n*dt for n in rows if n*dt < last])
    values = np.array([rows[n] for n in rows if n*dt < last])
    if not np.all(np.isfinite(values)):
        raise ValueError(f"nonfinite modal data in {run}")
    return times, values, moments.tolist(), (shape, field.tolist(), beta, steps, setup)


def score(paths, load, mode, dt, amplitude, window):
    first, last = window
    labels = ("plus","minus","zero","half-plus","half-minus")
    seed = (amplitude,-amplitude,0,amplitude/2,-amplitude/2)
    data = {name:read_modal(paths[name],load,dt,amp,last) for name,amp in zip(labels,seed)}
    times, _, load_moments, setup = data["zero"]
    mask = (times>=first)&(times<last)
    if not np.any(mask):
        raise ValueError("empty modal scoring window")
    for t, _, moments, other in data.values():
        if other!=setup or load_moments!=moments or not np.array_equal(t,times):
            raise ValueError("modal traces do not share one represented load and clock")
    plus, minus, zero, half_plus, half_minus = [data[name][1][mask] for name in labels]
    odd=(plus-minus)/(2*amplitude)
    even=((plus-zero)+(minus-zero))/(2*amplitude)
    half=(half_plus-half_minus)/amplitude
    quantities = {"E_theta":slice(0,3),"J_hat":slice(3,6),"J_theta":slice(6,9),
                  "J_theta_z":slice(8,9),"J_parallel_start":slice(9,10)}
    results={}
    for name,cols in quantities.items():
        # Normalize disagreement with the half-seed and even remainder
        # by the largest resolved response over the declared window.
        def magnitude(values):
            return np.linalg.norm(values[:,cols],axis=1)
        norms=magnitude(odd)
        peak=float(np.max(norms))
        results[name]={"amplitude_over_seed_first_last":norms[[0,-1]].tolist(),"peak_over_seed":peak,
                       "background_peak_over_seed":float(np.max(magnitude(zero))/amplitude),
                       "even_over_odd_peak":float(np.max(magnitude(even))/peak) if peak else None,
                       "half_difference_over_odd_peak":float(np.max(magnitude(odd-half))/peak) if peak else None}
    # Real periodic fields carry both conjugate modes. Their work is
    # 2 Re(E_theta* J_theta); the chosen oblique modes are distinct
    # from their conjugates even when k_x alone lies at Nyquist.
    work=2*np.real(np.conj(odd[:,2])*odd[:,8])
    half_work=2*np.real(np.conj(half[:,2])*half[:,8])
    fields=compare(paths["plus"],paths["minus"],2,dt,amplitude,[mode],first,last,
                   zero=paths["zero"],half=(paths["half-plus"],paths["half-minus"]))
    return {"linked_setup":setup[-1],"marker_count_weight_parallel_first_second":load_moments,
            "window":window,"trace_times":times[mask].tolist(),"currents_and_half_field":results,
            "normalized_parallel_solve_work_per_seed_squared":work.tolist(),
            "half_seed_parallel_work_per_seed_squared":half_work.tolist(),"fields":fields["sectors"][0]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study",type=Path)
    parser.add_argument("--mode",type=int,nargs=3,required=True)
    parser.add_argument("--dt",type=int,default=2)
    parser.add_argument("--amplitude",type=float,default=1e-8)
    parser.add_argument("--window",type=int,nargs=2,action="append",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    tag="-".join(map(str,args.mode)).replace("--","-m")
    output={}
    for load in ("paired-beams","four-stream"):
        paths={label:args.study/"runs"/f"{tag}-{load}-{label}"
               for label in ("plus","minus","zero","half-plus","half-minus")}
        output[load]=[score(paths,load,args.mode,args.dt,args.amplitude,window) for window in args.window]
    if output["paired-beams"][0]["linked_setup"]!=output["four-stream"][0]["linked_setup"]:
        raise ValueError("compared loads must share the same physical setup")
    packet={"scope":"single-mode SLAB-EQ development diagnostic","mode":args.mode,
            "reference_cyclotron_timestep":args.dt,"seed":args.amplitude,"by_load":output}
    args.out.write_text(json.dumps(packet,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
