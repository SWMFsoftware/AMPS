#!/usr/bin/env python3
"""FWE31 item 7: actual chronology X1 compared with reviewed 256-bit inputs."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
PHYS=HERE.parent/'validation'/'physics'
sys.path.insert(0,str(PHYS))

REVIEWED_SHA='d5b461e6e8c4bcd1455e3f459db75183187c3387d99fc120a4d387d807a9c6db'
DEFAULT=20261129
EXTRA=9223372036854775872
LIMIT=1e-12


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixture():
    receipt=PHYS/'a5_x1_reviewed.json'
    if digest(receipt)!=REVIEWED_SHA:
        raise ValueError('X1 reviewed receipt digest mismatch')
    data=json.loads(receipt.read_text())
    for name,expected in data['source_sha256'].items():
        file=PHYS/name
        if not file.is_file(): file=HERE/name
        if digest(file)!=expected: raise ValueError(f'stale X1 input or reference {name}')
    return data


def ledger_reference(inputs):
    c=299792458.;m=1.67262192369e-27;v=4.e5;q=1.602176634e-19;B=5.e-9;mu=1.256637062e-6
    p=inputs['input/phase/1/parallel'];t=inputs['input/phase/1/perpendicular']
    E=c*math.hypot(m*c,math.hypot(p,t));gamma=1/math.sqrt(1-(v/c)**2)
    h=1/32;span=inputs['input/spectrum/0/0/k_hi']-inputs['input/spectrum/0/0/k_lo']
    branches=[]
    for u in (v,-v):
        pp=gamma*(p-u*E/c**2);pw=math.hypot(pp,t);z=pp/pw
        # Symmetric interior mesh: q_up+q_down=2D/h². D is linear
        # in magnetic bin energy and measured in plasma seconds.
        gain=2*math.pi*mu*q*q*c*c*(1-z*z)/(1e6*span*z*gamma*E*pw*h*h)
        branches.append((gain,pw))
    waves=[[inputs[f'input/spectrum/{i}/{b}/magnetic_J'] for b in range(2)] for i in range(2)]
    lower,upper=waves[0].copy(),waves[1].copy()
    rates=lambda w:sum(f*g[0] for f,g in zip(w,branches))
    out={'migration/4/source_rate':rates(waves[0])}
    for step in range(4):
        a,b=waves;f=.01
        # Per-cell payments in TOTAL J with one reused signed face flux.
        faces=[[f*lower[0],-f*a[1]],[f*a[0],-f*b[1]],[f*b[0],-f*upper[1]]]
        for i in range(2):out[f'ledger/{step}/wave_cell_{i}']=2*sum(r-l for r,l in zip(faces[i+1],faces[i]))
        out[f'ledger/{step}/exterior']=2*sum(r-l for r,l in zip(faces[2],faces[0]))
        waves=[[w[0]+faces[i][0]-faces[i+1][0],w[1]+faces[i][1]-faces[i+1][1]] for i,w in enumerate(waves)]
        if step==0:
            out['migration/4/destination_rate']=rates(waves[1]);out['migration/4/residual']=1
            out['migration/4/deadline']=1/rates(waves[1]);out['migration/1/source_rate']=rates(waves[0])
        if step==1:
            depth=1-2*out['migration/1/source_rate']
            out['migration/1/residual']=depth;out['migration/1/destination_rate']=rates(waves[1])
            out['migration/1/deadline']=2+depth/rates(waves[1])
    out['migration/1/forced_debit']=1e6*gamma*v*branches[0][1]*h/2
    for j in range(2):
        for i in range(2):out[f'outer/{j}/{i}/migration']=(1 if i==0 else -1)*(2e6*E if j==0 else 0)
    return out


def run(probe,seed,deck,reference,output):
    args=[seed,deck['grid/center_per_m'],deck['grid/log_width']]
    args.extend(deck[f'input/spectrum/{i}/{b}/magnetic_J'] for i in range(2) for b in range(2))
    args.extend(deck[f'input/phase/{k}/{p}'] for k in range(1,5) for p in ('parallel','perpendicular'))
    result=subprocess.run([str(probe.resolve()),'--x1'],input=' '.join(map(str,args)),text=True,capture_output=True)
    (output/f'{seed}-stdout.log').write_text(result.stdout)
    (output/f'{seed}-stderr.log').write_text(result.stderr)
    if result.returncode:
        raise ValueError(f'seed {seed}: assembled run exited {result.returncode}: {result.stderr}')
    groups={'event_trace':{},'audit':{}}
    for line in result.stdout.splitlines():
        group,k,v=line.split()
        if k in groups[group]:raise ValueError(f'duplicate {k}')
        groups[group][k]=float(v)
    audit=ledger_reference(deck)
    expected=reference['replay']
    if expected.keys()!=groups['event_trace'].keys():raise ValueError(f'incomplete X1 physical trace {expected.keys() ^ groups["event_trace"].keys()}')
    errors={}
    for values,measurements in ((expected,groups['event_trace']),(audit,groups['audit'])):
        for k,y in values.items():
            x=measurements[k]
            exact=k in {'count'} or '/waiting/' in k or k.split('/')[-1] in {'key','index','mark','cell','bin','component','uniform'}
            rel=abs(x-y)/abs(y) if y else abs(x)
            allowed=0 if exact or y==0 else LIMIT
            if not math.isfinite(x) or rel>allowed:
                raise ValueError(f'seed {seed} {k}: {x} vs {y}, error {rel} > {allowed}')
            errors[k]=rel
    for j in range(2):
        for i in range(2):
            prefix=f'outer/{j}/{i}/'
            if abs(groups['audit'][prefix+'residual'])>groups['audit'][prefix+'bound']:
                raise ValueError('unclosed per-cell outer ledger')
    return dict(seed=seed,events=int(expected['count']),coordinates=len(expected),additional_audits=len(audit),
                minimum_separations=reference['minimum_separations'],worst_relative=max(errors.values()),
                readbacks=groups)


def main():
    import derive_a5_x1_record
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('probe',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    frozen=fixture();canonical=PHYS/'a5_x1_canonical_inputs.json';deck=json.loads(canonical.read_text())
    # Alternate effective seeds run through the same independent 256-bit
    # laws. They never overwrite the reviewed default or seed-64 companion.
    other=derive_a5_x1_record.derive(canonical,[EXTRA])['records']
    cases=[run(args.probe,seed,deck,rec,args.output) for seed,rec in
           ((DEFAULT,frozen['records'][str(DEFAULT)]),(64,frozen['records']['64']),(EXTRA,other[str(EXTRA)]))]
    with (args.output/'result.json').open('x') as out:
        json.dump(dict(status='PASS',scope='FWE31 item 7 X1 assembled subcase',
                       reference_sha256=REVIEWED_SHA,probe_sha256=digest(args.probe),cases=cases),out,indent=2)
    print('PASS FWE31 item 7 X1 assembled default, seed 64 and high uint64; per-cell ledger and rollback')


if __name__=='__main__':
    main()
