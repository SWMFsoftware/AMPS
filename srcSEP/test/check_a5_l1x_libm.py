#!/usr/bin/env python3
"""256-bit L1-X check of the host's crossing integrals and shared ray preimages."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import mpmath as mp

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "validation" / "physics"))
import a5_material_deck_encoding as wire


def decode(token):
    # float.fromhex would drop the low eleven x87 significand bits.
    mantissa, power = token.split('p')
    leading, _, trailing = mantissa.partition('.')
    return mp.ldexp(mp.mpf(int(leading+trailing,16)), int(power)-4*len(trailing))


def ulp(x):
    return mp.ldexp(mp.mpf(1),mp.frexp(x)[1]-64)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('history','probe','output'):
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    history=json.loads(args.history.read_text())
    deck=history['deck']
    wire.require_grid(deck['grid'],deck['k_edges_per_m'])
    wire.require_intervals(deck['horizon_s'],deck['strain0_per_s'],history['steps'])
    packets=[]
    for step in history['steps']:
        states=[step['log_stretch'],*deck['k_edges_per_m']]
        for branch in ('1','-1'):
            states.extend(step['branches'][branch]['after_advection_J'])
        packets.append(" ".join(f"{value:.17g}" for value in states))
    read=subprocess.run([str(args.probe.resolve())],input="\n".join(packets)+"\n",text=True,capture_output=True,check=True)
    records=[s.split() for s in read.stdout.splitlines()]
    librows=[];errors=[];overlaps=0
    with mp.workprec(256):
        edges=list(map(mp.mpf,deck['k_edges_per_m']))
        u=mp.ldexp(mp.mpf(1),-64)
        for i,step in enumerate(history['steps']):
            stretch=mp.exp(mp.mpf(step['log_stretch']))
            pre=[]
            for k,edge in enumerate(edges):
                row=records.pop(0)
                if row[:3]!=['preimage',str(i),str(k)]:
                    raise ValueError('incomplete or misordered shared preimage')
                host_stretch,endpoint=map(decode,row[3:])
                # Every preimage must be the rounded product of this SAME
                # stretch and this binary64 k edge. Separately record how
                # far this puts it from the mathematical, unrounded point.
                if abs(endpoint-host_stretch*edge)>ulp(endpoint)/2:
                    raise ValueError('incorrect preimage product')
                errors.append(dict(stretch_ulp=float(abs(host_stretch-stretch)/ulp(host_stretch)),
                                   preimage_ulp=float(abs(endpoint-stretch*edge)/ulp(endpoint))))
                pre.append(endpoint)
            row=records.pop(0)
            if row[:2]!=['libm',str(i)]:raise ValueError('missing escaped piece')
            x,y,z=map(decode,row[2:])
            if abs(x-(pre[0]-edges[0])/edges[0])>2*u*abs(x):
                raise ValueError('escaped piece does not use the shared lower preimage')
            librows.append(dict(hex_readback=' '.join(row[2:]),log1p_error_ulp=float(abs(y-mp.log1p(x))/ulp(y)),
                                expm1_error_ulp=float(abs(z-mp.expm1(y))/ulp(z))))
            for b,branch in enumerate(('1','-1')):
                waves=list(map(mp.mpf,step['branches'][branch]['after_advection_J']))
                for j in range(4):
                    total=mp.mpf(0)
                    for old in range(4):
                        lo=max(pre[j],edges[old]);hi=min(pre[j+1],edges[old+1])
                        if hi<=lo:continue
                        row=records.pop(0)
                        if row[:5]!=['overlap',str(i),str(b),str(j),str(old)]:raise ValueError('missing piece')
                        a,c,piece,accumulated=map(decode,row[5:])
                        if (a,c)!=(lo,hi):raise ValueError('neighboring bins used different preimages')
                        value=waves[old]*(hi-lo)/(edges[old+1]-edges[old]);total+=value
                        # The physical test checks sum|errors|, independent
                        # of the long-double accumulation's signs. With four
                        # input bins at most four additions enter one sum.
                        if abs(piece-value)>5*u*value or abs(accumulated-total)>9*u*total:
                            raise ValueError('overlap/accumulation exceeds operand roundoff')
                        overlaps+=1
        if records:raise ValueError('unconsumed or duplicated L1-X records')
    worst=max(max(x['log1p_error_ulp'],x['expm1_error_ulp']) for x in librows)
    with args.output.open('x') as out:
        json.dump(dict(mantissa_bits=64,reference_bits=256,rows=librows,
                       maximum_observed_ulp=worst,checked_overlaps=overlaps,
                       maximum_preimage_error_ulp=max(x['preimage_ulp'] for x in errors),
                       maximum_stretch_error_ulp=max(x['stretch_ulp'] for x in errors),
                       supported_libm_allowance_ulp=2 if worst<=2 else None,
                       history_sha256=hashlib.sha256(args.history.read_bytes()).hexdigest(),
                       probe_sha256=hashlib.sha256(args.probe.read_bytes()).hexdigest()),out,indent=2)
    if worst>2:raise ValueError('L1-X crossing libm exceeds the declared two-ulp allowance')
    print(f'Maximum L1-X libm error {worst:.6g} ulp; checked {overlaps} overlaps and accumulations')


if __name__=='__main__':
    main()
