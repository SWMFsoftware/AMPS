#!/usr/bin/env python3
"""A5.9 independent F2 qualification. Seal all eight ensembles before sampling.

Execute only the finite-process reference. Each h,N group has its own seed,
100,000 independent replica IDs and exactly ten equal shards. Do not open
science columns until every shard of the same attempt has finished. A retry
of an interrupted job reuses its input and replica range.
"""
import argparse
import csv
import hashlib
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    with path.open('x') as out:
        json.dump(data,out,indent=2,sort_keys=True,allow_nan=False)
        out.write('\n')


SIZES=(16,64,256,1024)
MESHES=(128,256)
KEYS=('plus_T','minus_T','dvar_T','plus_2T','minus_2T','dvar_2T')


def freeze(args):
    import sys
    physics=Path(__file__).resolve().parents[1]/'validation/physics'
    sys.path.insert(0,str(physics))
    import a5_continuum_chronology_reference as ref

    review=physics/'a5_reference/w1-e1.json'
    if digest(review)!='3cb511ff4a00ed98cca5031706805e8796ff3abc6f7471bfc64d8e70afcd5036':
        raise ValueError('accepted W1 continuum reference changed')
    w=json.loads(review.read_text())
    orbit,_,scale=ref.a2_orbit()
    bins=ref.OneBranchBins(orbit,[],[7*scale])
    fv=ref.mean_field_run(ref.build_fv_mf,bins,.25,.75,.5,1/32,[orbit.a/8],w['times_s'])
    stored=w['fixtures']['W1']
    ratios=[]
    for t,(wave,stopped,_,_) in enumerate(fv,1):
        for tag,v in [('omega0',32*wave[0]/orbit.a),('stopped',stopped)]:
            q=f'{tag}_t{t}'
            ratios.append(abs(stored['lattice']['32']['signed_spatial_error'][q]/
                              (v-stored['continuum'][q])))
    # The Richardson continuum extrapolates the two finest chart meshes.
    # The coarse error supplies the h^2 allowance with the independently
    # calibrated one-branch factor, as required by section 3.3.
    parents=[args.chart/f'f2-{n}-comparison.csv' for n in (81,161,321)]
    meshes=[]
    names={'W+/W+0':'plus','W-/W-0':'minus','DeltaVar(E)':'dvar'}
    for path,spacing in zip(parents,(.006,.003,.0015)):
        with path.open() as stream: rows=list(csv.DictReader(stream))
        values={names[r['quantity']]+'_'+r['time']:float(r['python']) for r in rows}
        if len(rows)!=6 or set(values)!=set(KEYS) or any(float(r['delta'])!=spacing for r in rows):
            raise ValueError('incorrect chart mesh receipt')
        meshes.append(values)
    targets={k:(4*meshes[2][k]-meshes[1][k])/3 for k in KEYS}
    al={h:{k:max(ratios)*abs(meshes[0][k]-targets[k])*(1/(h*.006))**2
           for k in KEYS} for h in MESHES}
    binary_sha=digest(args.binary)
    provenance=json.loads(args.provenance.read_text())
    if binary_sha!=provenance['binary_sha256']['simulator']:
        raise ValueError('reference executable differs from previous independent qualification')
    jobs=[dict(h=h,n=n,seed=0x5435415100000000+(h<<16)+n,begin=b,count=10000)
          for h in MESHES for n in SIZES for b in range(0,100000,10000)]
    return dict(schema=1,attempt=1,reference_only=True,targets=targets,lattice_allowance=al,
                w1_factor=max(ratios),jobs=jobs,binary_sha256=binary_sha,
                provenance_sha256=digest(args.provenance),source_build=provenance,
                input_sha256={str(p.resolve()):digest(p) for p in
                    [*parents,review,Path(ref.__file__),Path(__file__)]})


def job_name(job):
    return 'h{h}-N{n}-{begin}'.format(**job)


def run_jobs(args, spec, path):
    manifest_sha=digest(path)
    def run(job):
        name=job_name(job)
        data=args.output/(name+'.csv')
        receipt=args.output/(name+'.json')
        if receipt.exists():
            old=json.loads(receipt.read_text())
            if old!={'job':job,'csv_sha256':digest(data),'manifest_sha256':manifest_sha}:
                raise ValueError('stale completed shard '+name)
            return
        if digest(args.binary)!=spec['binary_sha256'] or digest(path)!=manifest_sha:
            raise ValueError('frozen attempt or executable changed')
        argv=[str(args.binary.resolve()),'f2-reference',*(str(job[k]) for k in ('begin','count','n','h','seed'))]
        tmp=data.with_suffix('.partial')
        with tmp.open('w') as out,(args.output/(name+'.log')).open('a') as log:
            subprocess.run(argv,stdout=out,stderr=log,check=True)
        tmp.replace(data)
        save(receipt,dict(job=job,csv_sha256=digest(data),manifest_sha256=manifest_sha))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run,spec['jobs']))


def score(directory,spec):
    arrays={}
    # Only the complete ensembles enter inference; depletion is an observed
    # process outcome that invalidates the expansion. Never filter those rows.
    depleted=0
    for h in MESHES:
        for n in SIZES:
            chunks=[]
            cursor=0
            for job in spec['jobs']:
                if (job['h'],job['n'])!=(h,n):continue
                path=directory/(job_name(job)+'.csv')
                values=np.genfromtxt(path,delimiter=',',names=True)
                end=cursor+job['count']
                if job['begin']!=cursor or not np.array_equal(values['id'],np.arange(cursor,end)):
                    raise ValueError('missing, repeated or out-of-order replica')
                chunks.append(np.column_stack([values[k] for k in KEYS]))
                depleted+=int(np.sum(values['depletions']))
                cursor=end
            data=np.concatenate(chunks)
            if cursor!=100000 or not np.isfinite(data).all():raise ValueError('invalid ensemble')
            arrays[h,n]=(data.mean(axis=0),data.var(axis=0,ddof=1)/len(data))
    targets=np.array([spec['targets'][k] for k in KEYS])
    tests=[]
    def test(label,difference,variance,allowance):
        widths=6*np.sqrt(variance)+allowance
        for key,d,w in zip(KEYS,difference,widths):
            tests.append(dict(check=label,coordinate=key,difference=float(d),limit=float(w),passes=bool(abs(d)<=w)))
    def estimate(h,weights):
        mean=sum(w*arrays[h,n][0] for n,w in zip(SIZES,weights))
        var=sum(w*w*arrays[h,n][1] for n,w in zip(SIZES,weights))
        return mean,var
    extrap={}
    fine=np.array([0,1,-20,64])/45.
    coarse=np.array([1,-20,64,0])/45.
    for h in MESHES:
        extrap[h]=estimate(h,fine)
        mean,var=extrap[h]
        test(f'h=1/{h} continuum',mean-targets,var,np.array([spec['lattice_allowance'][str(h)][k] for k in KEYS]))
        # Shared N=64,256 samples cancel partially. Combine coefficients
        # first; adding variances of the two extrapolants double-counts them.
        rem,vr=estimate(h,coarse-fine)
        test(f'h=1/{h} held-out N',rem,vr,0)
    test('pitch refinement',extrap[128][0]-extrap[256][0],extrap[128][1]+extrap[256][1],0)
    return dict(status='PASS' if not depleted and all(t['passes'] for t in tests) else 'FAIL',
                depletions=depleted,reference_only=True,checks=tests)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('binary','chart','provenance','output'): p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--workers',type=int,default=6)
    args=p.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    path=args.output/'attempt.json'
    if not path.exists():save(path,freeze(args))
    spec=json.loads(path.read_text())
    if spec.get('attempt')!=1 or any(digest(Path(f))!=sha for f,sha in spec['input_sha256'].items()):
        raise ValueError('stale reference qualification inputs')
    if (args.output/'result.json').exists():raise ValueError('attempt already scored')
    run_jobs(args,spec,path)
    result=score(args.output,spec)
    save(args.output/'result.json',result)
    print(result['status'],len(result['checks']),'simulator qualification comparisons',flush=True)
    return int(result['status']!='PASS')


if __name__=='__main__':
    raise SystemExit(main())
