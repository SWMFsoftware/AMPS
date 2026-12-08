"""Compare coupled-minus-frozen work and its finite-weight excess on matched seed keys."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time

import numpy as np
from scipy.stats import beta

from audit_resolved_window import NAMES, STEPS, evaluate_arm, kinetics, read_arm_at, require, summary
from audit_resolved_growth_prefix import Case, score_artifacts
from run_weight_pilot import FRESH_DAMPING_SEEDS, SEEDS, digest, location


def audit_arm(args):
    native, archive, dest, storage, case, references,host_s = args
    steps=2400//host_s
    r,seed,arm,sign=case
    folder=location(native,storage,*case,host_s=host_s)
    trial=json.loads((folder/'trial.json').read_text())
    require(trial['case']==list(case),'foreign native receipt')
    if trial['outcome']=='refused':
        require(arm=='live','frozen arm refused')
        return case,None
    require(trial['outcome']=='completed','unclassified trial')
    integrated=storage=='integrated'
    original=location(archive,storage,*case)/'report/B11N01/replicate-0' if integrated else None
    run=folder/'report/B11N01/replicate-0'
    inputs=read_arm_at(run,original,integrated,steps)
    contract,deck=kinetics.read_contract()
    density=250 if integrated else 600
    # Decode kinetic work from the velocity components at both ends of the
    # native experiment. The Markov reward uses only primed momentum and
    # occupation; its cross-check must not reuse the native wave debit.
    if integrated:
        result=json.loads((original.parents[3]/'pair.json').read_text())[arm]
        require(result['outcome']=='completed','unexpected archived refusal')
    else:
        row,=json.loads((folder/'report/results.json').read_text())['results']
        metrics={m['name']:m['value'] for m in row['metrics']}
        mode='feedback-'+sign+('-frozen' if arm=='frozen' else '')
        result=score_artifacts(run,Case('wave-number-resolved',mode,1,1,1,r,seed),
                               metrics,dict(host_steps=steps,host_step_s=host_s,density_per_m3=density),
                               contract,deck)
    estimates=evaluate_arm(inputs,arm,(deck,*kinetics.grid(deck,128,32)),integrated,host_s)
    require(abs(estimates['measured'].sum()-result['work_j'])<3e-14,'particle endpoint mismatch')
    for cut,expected in references[sign,arm].items():
        require(abs(estimates['mean_field'][:cut//host_s].sum()-expected)<1e-8,'independent BDF mismatch')
    # Preserve the full per-link-bin work array even for integrated storage;
    # only its sum is payable by the integrated wave owner.
    path=dest/f'{sign}-{r}-{seed}-{arm}.npz'
    np.savez_compressed(path,**estimates)
    return case,dict(file=path.name,sha256=digest(path),native_hashes=inputs[-1])


def compare(native,archive,baseline,out,follow):
    manifest=json.loads((native/'manifest.json').read_text())
    storage=manifest['storage']
    resolved=storage=='resolved'
    count=manifest.get('resolved_count',60)
    require(not resolved or count in (60,120,240),'unknown resolved weight')
    levels=(count,) if resolved else (60,80)
    fresh=manifest.get('design')=='fresh-damping-120-240'
    host_s=manifest['host_s']
    time_refinement=host_s in (25,50) and manifest.get('design')==f'resolved-host{host_s}'
    require((time_refinement and resolved and count==240 and manifest['density_per_m3']==600)
            or (host_s==100 and not time_refinement),'unexpected host time')
    require(host_s*manifest['steps']==2400,'incomplete time horizon')
    seeds=FRESH_DAMPING_SEEDS if fresh else SEEDS
    signs=('damping',) if fresh else ('growth','damping')
    if fresh:
        require(resolved and manifest['density_per_m3']==600 and manifest['host_s']==100 and
                manifest['steps']==24,'foreign fresh-damping fixture')
        levels=(120,240)
    cases=[(r,s,a,sign) for r in levels for s in seeds for sign in signs
           for a in ('live','frozen')]
    require(len(cases)==len(manifest['cases']) and set(cases)==set(map(tuple,manifest['cases'])),
            'unexpected seed design')
    out.mkdir(parents=True,exist_ok=False)
    contract,deck=kinetics.read_contract()
    refs={}
    # BDF restarts at every live-wave publication. On the 48-interval grid
    # its original solver tolerance accumulated 1.37e-8 J of reference error.
    # Refine the integrator; retain the same absolute work check in audit_arm.
    reference_rtol=1e-11 if time_refinement else 1e-9
    for sign in signs:
        for arm in ('live','frozen'):
            row=kinetics.solve(deck,contract,resolved=resolved,frozen=arm=='frozen',
                epsilon=.2 if sign=='growth' else -.2,wave_bins=128,speed_nodes=16,pitch_width=.025,
                pitch_grid=128,spectral_order=32,host_step=host_s,duration=2400,
                density=manifest['density_per_m3'],rtol=reference_rtol,method='BDF')
            refs[sign,arm]={int(t):w for t,w in zip(row['time_s'],row['work_j']) if t in (800,1600,2400)}
    artifacts={}
    with ProcessPoolExecutor(max_workers=2) as pool:
        todo=list(cases)
        jobs=[]
        while todo:
            for case in todo.copy():
                if (location(native,storage,*case,host_s=host_s)/'trial.json').exists():
                    jobs.append(pool.submit(audit_arm,(native,archive,out,storage,case,refs,host_s)))
                    todo.remove(case)
            if todo:
                require(follow and not (native/'completed.json').exists(),'missing completed arm')
                time.sleep(3)
        for job in jobs:
            case,item=job.result()
            artifacts[case]=item
    completed=json.loads((native/'completed.json').read_text())
    require(completed['manifest_sha256']==digest(native/'manifest.json') and
            len(completed['trials'])==len(cases) and
            {tuple(t['case']):t['outcome'] for t in completed['trials']}==
            {c:('completed' if a else 'refused') for c,a in artifacts.items()},'incomplete native campaign')
    groups={}
    matrices={}
    for sign in signs:
        for r in levels:
            refused=[s for s in seeds if artifacts[r,s,'live',sign] is None]
            group=dict(refused=refused,attempted=len(seeds),refusal_upper99=(
                float(beta.ppf(.99,len(refused)+1,len(seeds)-len(refused))) if len(refused)<len(seeds) else 1.))
            groups[f'{sign}-{r}']=group
            if refused:
                continue
            pairs=[]
            for s in seeds:
                with np.load(out/artifacts[r,s,'live',sign]['file']) as l, np.load(
                        out/artifacts[r,s,'frozen',sign]['file']) as f:
                    for k in ('measured','conditioned','mean_field'):
                        require(np.max(abs(l[k][0]-f[k][0]))<3e-14,'arms differ before feedback')
                    pairs.append({k:(l[k]-f[k]).sum(axis=1).cumsum() for k in NAMES})
            mat={k:np.array([p[k] for p in pairs]) for k in NAMES}
            mat['finite_weight_excess']=mat['conditioned']-mat['mean_field']
            mat['residual']=mat['measured']-mat['conditioned']
            group['history']={k:summary(v) for k,v in mat.items()}
            matrices[sign,r]=mat
    # Compare the same physical seed across marker levels before computing
    # standard errors. Each array holds cumulative joules at the 24 cuts.
    shifts={}
    for sign in signs:
        if fresh:
            low=matrices.get((sign,120))
        elif resolved and count in (120,240):
            previous=count if time_refinement else count//2
            # The preceding weight-level receipt stores arm-wise interval/bin arrays. Re-form
            # each difference on its original key before pairing across the doubling.
            prior=json.loads((baseline/'results.json').read_text())
            require(prior['storage']=='resolved' and not prior['groups'][f'{sign}-{previous}']['refused'],
                    'incomplete preceding resolved baseline')
            pairs=[]
            for seed in SEEDS:
                arms={}
                for arm in ('live','frozen'):
                    row=prior['inputs'][str((previous,seed,arm,sign))]
                    path=baseline/row['file']
                    require(digest(path)==row['sha256'],'foreign baseline arm')
                    with np.load(path) as data:
                        arms[arm]={k:data[k].sum(axis=1).cumsum() for k in NAMES}
                pairs.append({k:arms['live'][k]-arms['frozen'][k] for k in NAMES})
            low={k:np.asarray([p[k] for p in pairs]) for k in NAMES}
            low['finite_weight_excess']=low['conditioned']-low['mean_field']
            low['residual']=low['measured']-low['conditioned']
            for k in low:
                require(np.allclose(low[k].mean(axis=0), prior['groups'][f'{sign}-{previous}']['history'][k]['mean_J'],
                                    rtol=0,atol=3e-14),'baseline history replay mismatch')
        elif resolved:
            file=baseline/f'{sign}-30.npz'
            prior=json.loads((baseline/'results.json').read_text())['groups'][f'{sign}-30']
            require(digest(file)==prior['per_seed_interval_bin_sha256'],'foreign 30-marker archive')
            with np.load(file) as a:
                require(a['seeds'].tolist()==list(SEEDS),'baseline keys differ')
                low={k:a[k].sum(axis=2).cumsum(axis=1) for k in a.files if k!='seeds'}
        else:
            low=matrices.get((sign,60))
        high=matrices.get((sign,levels[-1]))
        if low and high:
            if time_refinement:
                # Each coarser endpoint coincides with the second fine
                # endpoint in its interval. Pair cumulative joules at the same
                # physical times, subtracting the step-matched mean in each arm.
                high={k:v[:,1::2] for k,v in high.items()}
            shifts[sign]={k:summary(high[k]-low[k]) for k in high}
    result=dict(storage=storage,development_only=True,wall_s=completed['wall_s'],groups=groups,
                paired_weight_shift=shifts,inputs={str(k):v for k,v in artifacts.items()},
                native_manifest_sha256=digest(native/'manifest.json'),
                prior_resolved_sha256=digest(baseline/'results.json') if resolved and not fresh else None)
    if time_refinement:
        result['reference_rtol']=reference_rtol
        result['paired_host_shift']=result.pop('paired_weight_shift')
        result['paired_cut_times_s']=list(range(2*host_s,2401,2*host_s))
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('native','archive','baseline','out'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--follow',action='store_true')
    args=parser.parse_args()
    compare(args.native,args.archive,args.baseline,args.out,args.follow)
