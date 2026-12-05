#!/usr/bin/env python3
"""Audit the A5.9 FWE27 candidate on the four independent A5.7 sample files.

The reference tree uses no draws. This replay consumes already-written rows
from the finite-process simulator and measures the proposed criteria before
the candidate is reviewed. Running it establishes no native driver verdict.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path


PHYSICS = Path(__file__).resolve().parents[1]/'validation'/'physics'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def truncated_mean(waves, eligible):
    # An overflow path has Y=0 and remains in the denominator. Empty
    # branch energy is also a real zero, not a reason to drop a path.
    if not waves or len(waves)!=len(eligible):
        raise ValueError('missing replica contributions')
    return math.fsum(w for w,keep in zip(waves,eligible) if keep)/len(waves)


def audit_case(case, source, samples, replicas):
    names = {tuple(key):row['id'] for row in case['classes'] for key in row['member_counts']}
    depth = case['tree_depth']
    required_keys = {(n,k) for n in range(depth+1) for k in range(n+1)}
    if set(names)!=required_keys:
        raise ValueError(f'{samples}: incomplete event-class manifest')
    observed,by_count = Counter(),Counter()
    eligible,wp,wm = [],[],[]
    w0 = source['initial_plus_minus_magnetic_J']
    with samples.open() as data:
        for ident,row in enumerate(csv.DictReader(data)):
            n,plus = int(row['events']),int(row['plus_events'])
            if int(row['id'])!=ident or not 0<=plus<=n:
                raise ValueError(f'{samples}: invalid replica identity or event counts')
            eligible.append(n<=depth)
            wp.append(w0[0]*float(row['plus_T']))
            wm.append(w0[1]*float(row['minus_T']))
            if not all(math.isfinite(w) and w>=0 for w in (wp[-1],wm[-1])):
                raise ValueError(f'{samples}: invalid branch energy')
            observed[names[n,plus] if n<=depth else 'pooled']+=1
            by_count[n]+=1
    if len(eligible)!=replicas or sum(observed.values())!=replicas:
        raise ValueError(f'{samples}: incomplete replica collection')
    scores=[]
    for row in case['classes']:
        count=observed[row['id']]
        p=row['probability']
        sd=math.sqrt(replicas*p*(1-p))
        z=(count-replicas*p)/sd
        low,high=row['accepted_count_inclusive']
        scores.append(dict(id=row['id'],count=count,z=z,passed=low<=count<=high))
    for branch,waves in (('plus',wp),('minus',wm)):
        measured=truncated_mean(waves,eligible)
        target=case['truncated_magnetic_moments'][branch]
        z=(measured-target['E_Y_J'])/target['standard_error_J']
        scores.append(dict(id=branch+'-EY',mean_J=measured,z=z,passed=abs(z)<=6))
    return dict(sample_sha256=sha(samples),checks=scores,event_count_marginal=dict(sorted(by_count.items())))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', type=Path, default=PHYSICS/'a5_g4_statistics_candidate.json')
    parser.add_argument('--inputs', type=Path, default=PHYSICS/'a5_g4_fixture.json')
    parser.add_argument('sample_dir', type=Path)
    parser.add_argument('output', type=Path)
    args=parser.parse_args()
    receipt=json.loads(args.candidate.read_text())
    if (receipt['schema']!='A5-G4-statistics-v1' or receipt['replicas']!=65536 or
        receipt['inputs_sha256']!=sha(args.inputs) or
        receipt['deriving_script_sha256']!=sha(PHYSICS/'derive_a5_g4_reference.py') or
        receipt['independent_tree_sha256']!=sha(PHYSICS/'a5_continuum_chronology_reference.py')):
        raise ValueError('reference inputs, derivation or tree changed')
    case_names={f'{name}/K{k}' for name in ('G4','G4-2') for k in (2,4)}
    if set(receipt['cases'])!=case_names:
        raise ValueError('incorrect G4 case membership')
    # FWE27 item 2's deliberately distinguishable eight-path test. If
    # overflow were removed from the denominator this would instead be 3.
    if truncated_mean([1.,2.,3.,4.,5.,9.,10.,11.],[True]*5+[False]*3)!=15/8:
        raise ValueError('overflow must remain in the truncated-moment denominator')
    fixtures=json.loads(args.inputs.read_text())['fixtures']
    cases={}
    for name in ('G4','G4-2'):
        for k in (2,4):
            key=f'{name}/K{k}'
            sample=args.sample_dir/(('g4' if name=='G4' else 'pair')+f'-{k}.csv')
            cases[key]=audit_case(receipt['cases'][key],fixtures[name],sample,receipt['replicas'])
    rows=[row for case in cases.values() for row in case['checks']]
    if len(rows)!=90:
        raise ValueError('expected 82 scored classes and eight truncated-moment checks')
    result=dict(scope='independent simulator replay against FWE27 candidate',
                candidate_sha256=sha(args.candidate),cases=cases,
                checks=len(rows),passed=sum(x['passed'] for x in rows),max_abs_z=max(abs(x['z']) for x in rows))
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    if result['passed']!=result['checks']:
        raise SystemExit(f"FAIL {result['passed']}/{result['checks']} independent simulator checks")
    print(f"PASS FWE27 candidate on independent A5.7 paths: {len(rows)} checks, max |z|={result['max_abs_z']:.6g}")


if __name__=='__main__':
    main()
