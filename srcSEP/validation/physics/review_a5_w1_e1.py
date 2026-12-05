#!/usr/bin/env python3
"""Compare two actually time-refined, independently assembled A5 orbit references.

This review reads only the analytic-lattice and FV solutions. It must finish
before the production kernel is applied to the nominated W1/E1 fixtures.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys


HERE=Path(__file__).resolve().parent
SEP=HERE.parents[1]
INVERSE_H={'FV':(256,512,1024),'lattice':(32,64,128,256),'C1':(32,64,128,256)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(reference, tables, deck_path):
    reference=json.loads(reference.read_text())
    deck=json.loads(deck_path.read_text())
    if (reference['times_s']!=deck['times_s'] or
            reference['source_sha256'][deck_path.name]!=digest(deck_path)):
        raise ValueError('reference differs from the canonical time cuts or SI inputs')
    for name,sha in reference['source_sha256'].items():
        if digest(HERE/name)!=sha:
            raise ValueError(f'stale producer or fixture {name}')
    results={}
    max_ratio=0.
    for name,fixture in reference['fixtures'].items():
        if name not in ('W1','E1'):
            raise ValueError('unexpected fixture')
        results[name]={}
        for scheme,levels in INVERSE_H.items():
            if scheme=='C1' and name=='W1':continue
            block=fixture[scheme]
            if set(block)!=set(map(str,levels)):raise ValueError('incorrect spatial levels')
            records={}
            for h in levels:
                s=str(h)
                row=block[s]
                cuts=(1,2,3) if name=='W1' else (2,3)
                quantities=('stopped','omega0') if name=='W1' else ('stopped','omega0','omega1')
                expected={f'{metric}_t{cut}' for metric in quantities for cut in cuts}
                if (set(row['values'])!=expected or set(row['time_halving_absolute_change'])!=expected or
                    (scheme=='lattice' and set(row['spatial_error_limits'])!=expected)):
                    raise ValueError(f'{name}/{scheme}/{s}: wrong nominal observable membership')
                file=tables/f'{name}-{scheme}-{h}.csv'
                with file.open() as stream: raw=list(csv.DictReader(stream))
                cpp={item['quantity']+'_t'+item['cut']:item for item in raw}
                coarse,fine=row['steps']
                if not (coarse>0 and fine>=2*coarse):
                    raise ValueError('Radau did not bisect every accepted coarse interval')
                # Count the full accumulated number of accepted steps at
                # each cut. Quantities at a single cut share the step count.
                fine_by_cut={int(x['cut']):int(x['fine_steps']) for x in raw}
                c_count=sum(fine_by_cut.values())
                if (set(fine_by_cut)!={1,2,3} or len(cpp)!=len(raw) or
                    any(int(x['fine_steps'])<2*int(x['coarse_steps']) or float(x['max_fraction'])>.5 for x in raw)):
                    raise ValueError('C++ step grid or observable membership is incomplete')
                count = 4*(fine+c_count)
                unit = count*sys.float_info.epsilon
                if not 0<unit<1:raise ValueError('unresolved floating-point allowance')
                rounding=unit/(1-unit)
                vals={}
                for key,radau in row['values'].items():
                    item=cpp[key]
                    retained=float(item['refined'])
                    cstep=float(item['absolute_step_change'])
                    pstep=row['time_halving_absolute_change'][key]
                    # Sum both last-bisection differences conservatively.
                    # gamma_m estimates accumulated arithmetic sensitivity;
                    # it is an empirical guard, not a nonlinear error proof.
                    bound=2*(cstep+pstep)+rounding*max(1.,abs(radau))
                    diff=abs(retained-radau)
                    if not math.isfinite(bound) or not math.isfinite(diff) or diff>bound:
                        raise ValueError(f'{name}/{scheme}/{h}/{key}: independent time-solvers differ')
                    vals[key]=dict(absolute_tolerance=bound,independent_difference=diff,
                                   cpp_step_change=cstep,radau_step_change=pstep)
                    if scheme=='lattice':
                        ratio=bound/row['spatial_error_limits'][key]
                        max_ratio=max(max_ratio,ratio)
                        if ratio>=1:
                            raise ValueError(f'{name}/{h}/{key}: arithmetic masks the spatial test')
                records[s]=dict(table_sha256=digest(file),fine_cpp_steps=c_count,fine_radau_steps=fine,
                                accumulated_error_operands=count,coordinates=vals)
            results[name][scheme]=records
        # Reconstruct the continuum directly from the two independent FV
        # meshes. Its absolute uncertainty is (4 e_fine+e_coarse)/3.
        results[name]['continuum_check']={}
        for key,ref in fixture['continuum'].items():
            vals=[]
            for h in (512,1024):
                with (tables/f'{name}-FV-{h}.csv').open() as stream:
                    a={r['quantity']+'_t'+r['cut']:float(r['refined']) for r in csv.DictReader(stream)}
                vals.append(a[key])
            extrap=(4*vals[1]-vals[0])/3
            tol=(4*results[name]['FV']['1024']['coordinates'][key]['absolute_tolerance']+
                   results[name]['FV']['512']['coordinates'][key]['absolute_tolerance'])/3
            if abs(extrap-ref)>tol:raise ValueError('independent continuum extrapolants disagree')
            results[name]['continuum_check'][key]=dict(cpp=extrap,radau=ref,tolerance=tol)
        if name=='E1':
            for key in ('omega0_t2','omega0_t3'):
                c1=fixture['C1']['256']
                ratio=abs(c1['signed_spatial_error'][key])/fixture['lattice']['256']['spatial_error_limits'][key]
                if ratio<=10 or c1['order_from_previous'][key]>=1.99:
                    raise ValueError('C1 cannot distinguish the declared interface')
    if set(results)!={'W1','E1'}:raise ValueError('incomplete fixture set')
    return results,max_ratio


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--cpp-tables',type=Path,required=True)
    p.add_argument('--deck',type=Path,default=HERE/'a5_shared_orbit_fixture.json')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    results,ratio=compare(a.reference,a.cpp_tables,a.deck)
    sources=[Path(__file__).resolve(),SEP/'test/a5_orbit_temporal_reference.cpp',SEP/'test/a5_shared_orbit_input.h',
             SEP/'test/run_a5_orbit_temporal_study.py',
             SEP/'test/a5_shared_orbit_input.py',SEP/'util/sep_finite_wave_a5_reference.cpp',
             SEP/'util/sep_finite_wave_a5_reference.h']
    out=dict(schema='A5-W1-E1-independent-review-v1',review='independent numerical checks passed',
             comparison_scope='reference only',fixture_sha256=digest(a.deck),
             radau_reference_sha256=digest(a.reference),
             source_sha256={str(f.relative_to(SEP)):digest(f) for f in sources},
             maximum_agreement_to_own_spatial_allowance=ratio,fixtures=results)
    with a.output.open('x') as stream:
        stream.write(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(f'PASS W1/E1 reference review; maximum tolerance/spatial bound {ratio:.8g}; SHA-256 {digest(a.output)}')


if __name__=='__main__':main()
