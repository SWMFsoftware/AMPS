#!/usr/bin/env python3
"""Compare independent A5.9 deck encodings to the actual geometry-only API."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "validation" / "physics"))
import a5_material_deck_encoding as wire
import derive_a5_x1_record
import derive_a5_l1x_history


def readback(executable, grid, steps, horizon, rate):
    args = [len(grid['centers_per_m']), grid['log_width'], *grid['centers_per_m'], steps, horizon, rate]
    result = subprocess.run([str(executable.resolve()), "--deck-operands"], input=" ".join(map(str,args)),
                            text=True, capture_output=True, check=True)
    rows = [line.split() for line in result.stdout.splitlines()]
    edges = [float.fromhex(edge) for label, edge, *rest in rows if label == 'edge']
    cuts = [[float.fromhex(x) for x in row[1:]] for row in rows if row[0] == 'cut']
    wire.require_grid(grid, edges)
    return cuts


def refused(fun):
    try:
        fun()
    except ValueError:
        return
    raise ValueError("ideal-vs-encoded negative control was accepted")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("probe",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    canonical=Path(derive_a5_x1_record.__file__).with_name('a5_x1_canonical_inputs.json')
    x1=derive_a5_x1_record.derive(canonical,[20261129,64])
    g=x1['grid']
    cuts=readback(args.probe,g,0,0,0)
    if cuts:
        raise ValueError("X1 grid-only probe unexpectedly evaluated a material interval")
    refused(lambda:wire.require_grid(g,g['physical_edges_per_m']))
    l1=derive_a5_l1x_history.derive()
    d=l1['deck']
    times=readback(args.probe,d['grid'],4,d['horizon_s'],d['strain0_per_s'])
    rows=l1['steps']
    expected=[[r['interval_s'][0],r['interval_s'][1],r['duration_s'],r['log_stretch']] for r in rows]
    if times!=expected:
        raise ValueError("encoded L1-X intervals differ from actual affine-provider operands")
    refused(lambda:wire.require_grid(d['grid'],d['grid']['physical_edges_per_m']))
    altered=copy.deepcopy(rows)
    # The old receipt evaluated each exact rational host cut and its
    # integral before rounding. Substitute that old formula on all cuts.
    import mpmath as mp
    with mp.workprec(256):
        tau=mp.mpf(d['horizon_s'])/8
        rate=mp.mpf(d['strain0_per_s'])
        for j,r in enumerate(altered):
            r['log_stretch']=float(mp.log((1+rate*(j+1)*tau)/(1+rate*j*tau)))
    refused(lambda:wire.require_intervals(d['horizon_s'],d['strain0_per_s'],altered))
    with args.output.open('x') as out:
        json.dump(dict(status='PASS',scope='input encoding only',x1_grid=g,l1x_grid=d['grid'],
                       l1x_encoded_cuts=times,refused=['X1 ideal edge vector','L1-X ideal edge vector',
                                                      'L1-X ideal-time strains']),out,indent=2)
    print("PASS geometry-only readback of X1 and eight L1-X cuts; three ideal-input controls refused")


if __name__=='__main__':
    main()
