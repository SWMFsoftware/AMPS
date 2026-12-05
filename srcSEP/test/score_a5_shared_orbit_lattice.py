#!/usr/bin/env python3
"""Score A5.2 W1/E1 kernel readbacks against an independently reviewed A5.9 receipt.

The caller must supply the accepted SHA-256 of the combined temporal review,
from outside this calculation. Raw execution starts only after all pinned
inputs and both reference implementations have passed their integrity checks.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from a5_shared_orbit_input import write_deck
from compare_a5_development_lattice import check_generator, physics

SEP=Path(__file__).resolve().parents[1]
PHYSICS=SEP/'validation'/'physics'
LEVELS=(32,64,128,256)
ROUND=128*sys.float_info.epsilon


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as stream:return list(csv.DictReader(stream))


def verified_inputs(args):
    if len(args.reviewed_sha256)!=64 or digest(args.review)!=args.reviewed_sha256:
        raise ValueError('reviewed W1/E1 SHA-256 absent or changed')
    proof=json.loads(args.review.read_text())
    if (proof.get('schema')!='A5-W1-E1-independent-review-v1' or
            proof.get('review')!='independent numerical checks passed' or
            digest(args.reference)!=proof['radau_reference_sha256'] or
            digest(args.deck)!=proof['fixture_sha256']):
        raise ValueError('stale or incomplete A5.9 solver review')
    for name,sha in proof['source_sha256'].items():
        if digest(SEP/name)!=sha:raise ValueError(f'independent solver source changed: {name}')
    ref=json.loads(args.reference.read_text())
    for name,sha in ref['source_sha256'].items():
        if digest(PHYSICS/name)!=sha:raise ValueError(f'Radau source or canonical inputs changed: {name}')
    return json.loads(args.deck.read_text()),ref,proof


def score_kernel(tables,deck,name,level,dirname):
    n=level//2;h=1/level
    spec=deck['fixtures'][name]
    k=spec['k_edges_per_m']
    state=deck['constants']
    e,p,_,g,u=physics.orbit(*deck['parallel_perpendicular_kg_m_s'],1,va=state['alfven0_m_s'])
    orbit=physics.OneBranch(e,p,g,u,k[-1]-k[0],state['volume0_m3'],state['represented_protons'])
    energies=spec['magnetic_J_in_increasing_k']
    widths=[hi-lo for lo,hi in zip(k,k[1:])][::-1]
    bins=physics.OneBranchBins(orbit,[.625] if len(energies)==2 else [],widths)
    mean=tables=='E1-C1'
    prefix=dirname/f'{tables}-{n}'
    with Path(str(prefix)+'-scored-links.csv').open('w',newline='') as stream:
        sink=csv.writer(stream)
        sink.writerow(('node','target','power_bin','kernel_payment_bin','reference_payment_bin',
                       'kernel_per_J_s','reference_per_J_s','relative_error','kernel_gain_J',
                       'reference_gain_J','limit'))
        links,max_q,bad=check_generator(prefix,n,bins,energies,orbit,mean,ROUND,sink)
    if bad:raise AssertionError(f'{prefix.name}: invalid generator coefficient or paid work: {bad[:3]}')
    powers=[energies]
    for b in range(len(energies)):powers.append([w*(2 if j==b else 1) for j,w in enumerate(energies)])
    if len(energies)>1:powers.append([2*w for w in energies])
    rows=read(Path(str(prefix)+'-rates.csv'))
    if len(rows)!=(n+1)*len(powers):raise AssertionError(f'{prefix.name}: missing signed rate probes')
    max_signed=0.
    for idx,r in enumerate(rows):
        i,widx=divmod(idx,len(powers));z=.25+i*h;stopped=i in (0,n)
        if (int(r['node'])!=i or float(r['pitch'])!=z or bool(int(r['stopped']))!=stopped or
                bool(int(r['at_interface']))!=(len(energies)==2 and z==.625)):
            raise AssertionError(f'{prefix.name}: incorrect stop or interface at node {i}')
        w=powers[widx]
        if [float(r[f'W{b}_J']) for b in range(len(w))]!=w:
            raise AssertionError(f'{prefix.name}: fixture energy changed')
        for sign,mark in ((-1,'minus'),(1,'plus')):
            dest=bins.bin_of_interval(min(z,z+sign*h),max(z,z+sign*h))
            q=0.
            if not stopped:
                for b,wk in enumerate(w[::-1]):
                    share=.5 if mean and z==.625 else float(b==dest)
                    q+=share*bins.d(z,b)*wk*(1+sign*h*orbit.beta(z)/2)/h**2
            actual=float(r[mark+'_per_s'])
            err=abs(actual-q)/q if q else abs(actual)
            expected_bin='' if stopped else str(len(w)-1-dest)
            if (not math.isfinite(err) or err>(ROUND if q else 0) or r[mark+'_bin']!=expected_bin):
                raise AssertionError(f'{prefix.name}/{i}/{mark}: rates, power, or payment disagree')
            max_signed=max(max_signed,err)
    return dict(rate_checks=2*len(rows),generator_checks=links,max_signed_error=max_signed,max_generator_error=max_q)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review',type=Path,required=True)
    p.add_argument('--reviewed-sha256',required=True)
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--deck',type=Path,default=PHYSICS/'a5_shared_orbit_fixture.json')
    p.add_argument('--binary',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    deck,ref,proof=verified_inputs(a)
    a.output.mkdir(parents=True,exist_ok=False)
    results={}
    failures=[]
    for name in ('W1','E1'):
        infile=a.output/(name+'.txt')
        write_deck(deck,name,infile)
        labels=(name,) if name=='W1' else ('E1','E1-C1')
        for label in labels:
            scheme='C1' if label=='E1-C1' else 'lattice'
            fixture=ref['fixtures'][name]
            subprocess.run([str(a.binary.resolve()),'--reviewed-input',label,str(infile),str(a.output)],check=True)
            output={}
            previous={}
            for h in LEVELS:
                key=str(h)
                raw=read(a.output/f'{label}-{h//2}-history.csv')
                if [float(r['time_s']) for r in raw]!=deck['times_s']:raise AssertionError('time cuts changed')
                try:
                    metrics=score_kernel(label,deck,name,h,a.output)
                except AssertionError as error:
                    # Keep the independent time histories after a wrong
                    # edge coefficient so its continuum impact is visible.
                    failures.append(dict(criterion='FWE25.1',mesh=h,case=label,error=str(error)))
                    metrics={'passed':False}
                row=fixture[scheme][key]
                measured={}
                for quantity,goal in row['values'].items():
                    q,t=quantity.split('_t')
                    header={'omega0':'omega_low_pitch','omega1':'omega_high_pitch','stopped':'stopped'}[q]
                    y=float(raw[int(t)-1][header])
                    error=y-fixture['continuum'][quantity]
                    tol=proof['fixtures'][name][scheme][key]['coordinates'][quantity]['absolute_tolerance']
                    if not math.isfinite(y) or abs(y-goal)>tol:
                        failures.append(dict(criterion='FWE25.2',mesh=h,case=label,quantity=quantity,
                                             residual=y-goal,limit=tol))
                    if scheme=='lattice' and abs(error)>row['spatial_error_limits'][quantity]:
                        failures.append(dict(criterion='FWE25.3',mesh=h,case=label,quantity=quantity,
                                             residual=error,limit=row['spatial_error_limits'][quantity]))
                    info=dict(observed=y,reference=goal,absolute_agreement_limit=tol,
                              signed_continuum_difference=error)
                    if previous:
                        order=math.log2(abs(previous[quantity]['signed_continuum_difference']/error))
                        info['order']=order
                        if scheme=='lattice' and abs(order-row['order_from_previous'][quantity])>.01:
                            failures.append(dict(criterion='FWE25.3',mesh=h,case=label,quantity=quantity,
                                                 order=order,reference_order=row['order_from_previous'][quantity]))
                    if scheme=='C1' and h==256 and quantity in ('omega0_t2','omega0_t3'):
                        ratio=abs(error)/fixture['lattice'][key]['spatial_error_limits'][quantity]
                        if ratio<=10 or info['order']>=1.99:
                            failures.append(dict(criterion='FWE25.4',mesh=h,case=label,quantity=quantity,
                                                 error_ratio=ratio,order=info['order']))
                        info['C1_ratio_to_correct_bound']=ratio
                    measured[quantity]=info
                previous=measured
                with (a.output/f'{label}-{h//2}-scored-history.csv').open('w',newline='') as stream:
                    sink=csv.writer(stream)
                    sink.writerow(('quantity','kernel','reference_lattice','agreement_limit',
                                   'reference_continuum','signed_spatial_error','order'))
                    for quantity,m in measured.items():
                        sink.writerow((quantity,m['observed'],m['reference'],m['absolute_agreement_limit'],
                                       fixture['continuum'][quantity],m['signed_continuum_difference'],
                                       m.get('order','')))
                output[key]=dict(kernel=metrics,observables=measured)
            results[label]=output
    record=dict(scope='W1/E1 numerical criteria on supplied executable; predecessors and layout recorded separately',
                reviewed_sha256=a.reviewed_sha256,executable_sha256=digest(a.binary),cases=results,
                status='FAIL' if failures else 'PASS',failures=failures)
    (a.output/'result.json').write_text(json.dumps(record,indent=2,sort_keys=True,allow_nan=False)+'\n')
    if failures:raise SystemExit(f'FAIL A5.2 nominal comparison; {len(failures)} criteria, see result.json')
    print('PASS A5.2 nominal W1/E1 and C1 numerical criteria')


if __name__=='__main__':main()
