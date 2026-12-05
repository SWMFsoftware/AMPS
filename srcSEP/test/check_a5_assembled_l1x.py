#!/usr/bin/env python3
"""FWE29 L1-X: compare the actual split trajectory to pre-reviewed SI envelopes."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

PHYS=Path(__file__).resolve().parents[1]/'validation'/'physics'
sys.path.insert(0,str(PHYS))
import derive_a5_l1x_allowances as ref


ALLOWANCE_SHA='c5adda0f37a07709eb09a56e1f0053763bfbf4b585b5b2e8a4d21aab91fb9b6e'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def assets():
    hist=PHYS/'a5_l1x_reviewed.json';lib=PHYS/'a5_l1x_libm_reviewed.json';bud=PHYS/'a5_l1x_allowances_reviewed.json'
    if digest(bud)!=ALLOWANCE_SHA:raise ValueError("L1-X reviewed numerical allowance digest changed")
    # Regenerating from the two reviewed input hashes binds the allowance
    # to their exact source, unit, bin order and all eight intervals.
    limits=ref.derive(hist,lib)
    if limits!=json.loads(bud.read_text()):raise ValueError("L1-X stale allowance")
    history=json.loads(hist.read_text())
    for name,expected in history['source_sha256'].items():
        if digest(PHYS/name)!=expected:raise ValueError(f"L1-X stale history source {name}")
    return history,limits


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('probe',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    history,lim=assets();d=history['deck']
    fields=[*d['grid']['centers_per_m'],d['grid']['log_width'],d['horizon_s'],d['strain0_per_s'],d['length_m'],
            d['volume_m3'],*d['plus_minus_J'],*d['parallel_perpendicular_kg_m_s']]
    result=subprocess.run([str(args.probe.resolve()),'--l1x'],input=' '.join(map(str,fields)),text=True,capture_output=True)
    (args.output/'readback.log').write_text(result.stdout);(args.output/'stderr.log').write_text(result.stderr)
    if result.returncode:raise ValueError(f'L1-X interval rejected: {result.stderr}')
    measured=[{} for _ in range(8)];scored=[{} for _ in range(8)]
    for line in result.stdout.splitlines():
        n,key,value=line.split();row=measured[int(n)]
        if key in row:raise ValueError(f'duplicate L1-X input {key}')
        row[key]=int(value,16) if value.startswith('0x') else float(value)
    # Exact sum in units of the least binary64 subnormal. The independent
    # integer can represent the entire sequence, including low lost limbs.
    mass={}
    for n,(record,per) in enumerate(zip(history['steps'],lim['steps'])):
        row=measured[n];errors=scored[n]
        def check(k,expected,bound,identity=None):
            v=row[k];err=abs(v-expected)
            if not math.isfinite(bound) or bound<0 or (isinstance(v,float) and not math.isfinite(v)) or err>bound:
                raise ValueError(f'L1-X half {n} {k}: {v} vs {expected}; error {err} > {bound}')
            errors[identity or k]=err/bound if bound else 0.
        check('epoch',record['interval_s'][1],0)
        round8=8*2**-53
        stretch=1+d['strain0_per_s']*record['interval_s'][1]
        for k,y in (('volume',d['volume_m3']),('field',5e-9*stretch),('alfven',d['alfven0_m_s']*stretch)):
            check(k,y,round8*abs(y))
        for i,k in enumerate(('material_ppar','material_pperp')):
            check(k,record['material_momenta_kg_m_s'][i],per['material_momentum_abs_kg_m_s'])
        if n==0:
            check('forceIndex',record['forced']['bin_increasing_k'],0)
            check('forceDebit',record['forced']['debit_magnetic_J'],per['forced_debit_J'])
            for j,k in enumerate(('forced_ppar','forced_pperp')):
                check(k,record['final_momenta_kg_m_s'][j],per['final_momentum_abs_kg_m_s'])
        for k,y in enumerate(record['sweeps_m3']):check(f'sweep/{k}',y,per['sweeps_m3'][k])
        for h in range(4):
            b='1' if h<2 else '-1';branch=record['branches'][b];bounds=per['branches'][b]
            prefix=f'{h}/';active=(h%2==1)
            def mode(k,y,r):
                check(prefix+k,y if active else 0,r if active else 0)
            P=branch['pressure_lower_upper_side_J']
            for j in range(4):
                mode(f'W/{j}',branch['after_remap_J'][j],bounds['remap_J'][j])
                for face,k in enumerate(('Plo','Phi')):
                    mode(f'{k}/{j}',P[face][j],bounds['cap_pressure_J'][face][j])
            ps=list(map(math.fsum,P));total=math.fsum(ps)
            mode('Pside',ps[2],bounds['side_pressure_J']);mode('Pcap',math.fsum(ps[:2]),bounds['cap_sum_J'])
            mode('Pall',total,bounds['all_pressure_J']);mode('mechanical',-total,bounds['all_pressure_J'])
            mode('work',0,0)
            mode('escapeLow',branch['escape_lower_J'],bounds['escape_lower_J']);mode('escapeHigh',0,0)
            for val,exact in (('escapeLow','magneticLoExact'),('escapeHigh','magneticHiExact'),
                              ('actionLow','actionLoExact'),('actionHigh','actionHiExact')):
                y=row[prefix+val]
                if not math.isfinite(y) or y<0:raise ValueError(f'nonphysical L1-X outgoing {prefix+val}')
                top,bottom=y.as_integer_ratio()
                key=prefix+exact
                mass[key]=mass.get(key,0)+(top<<(1074-(bottom.bit_length()-1)))
                check(key,mass[key],0)
        if n%2:
            check('outerResidual',0,row['outerBound'])
            # On the declared single + mark, dK=2d and dp_parallel=2d/vA
            # for positive magnetic debit d at the frozen midpoint. Compare
            # the handed-over ledger against that independent payment, then
            # recompute BOTH signed identities using the measured operands.
            debit=history['steps'][0]['forced']['debit_magnetic_J'] if n==1 else 0
            debit_bound=lim['steps'][0]['forced_debit_J'] if n==1 else 0
            speed=measured[n-1]['alfven']
            energy_bound=row['collisionEnergyBound']
            momentum_bound=row['collisionMomentumBound']
            check('collisionWavePlus',-debit,debit_bound)
            check('collisionWaveMinus',0,0)
            check('collisionEnergy',2*debit,2*debit_bound+energy_bound)
            check('collisionMomentum',2*debit/speed,2*debit_bound/speed+momentum_bound)
            plus=row['collisionWavePlus'];minus=row['collisionWaveMinus']
            check('collisionEnergy',-2*(plus+minus),energy_bound,'closed collision energy')
            check('collisionMomentum',-2*(plus-minus)/speed,momentum_bound,'closed collision pseudomomentum')
    metrics=[dict(interval=i,count=len(s),worst_fraction=max(s.values())) for i,s in enumerate(scored)]
    with (args.output/'result.json').open('x') as out:
        json.dump(dict(status='PASS',scope='FWE29 L1-X only',history_sha256=ref.HISTORY_SHA,libm_sha256=ref.LIBM_SHA,
                       allowance_sha256=ALLOWANCE_SHA,probe_sha256=digest(args.probe),half_steps=metrics,
                       forced_marks=1,natural_marks=0),out,indent=2)
    print('PASS FWE29 L1-X assembled eight half steps; per-face work, k escape, forced debit and exact accounts')


if __name__=='__main__':
    main()
