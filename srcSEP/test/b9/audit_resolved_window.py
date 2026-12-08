"""Resolve the 24-step B9 particle-work contrast on the archived stationary shell."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import t

from audit_resolved_growth_prefix import advance_blocks, digest, kinetics, read_waves, require
from replay_resolved_growth_prefix import SEEDS, directory

STEPS = 24
NAMES = ('measured', 'conditioned', 'mean_field', 'population', 'wave', 'interaction')


def read_counts(path,steps=STEPS):
    """N is the sum of physical particle weights at each (p', pitch) in a rank."""
    cuts = [{} for _ in range(steps+1)]
    with path.open() as stream:
        for row in csv.DictReader(stream):
            cut = int(row['cut'])
            p, mu, n = (float(row[k]) for k in ('primed_momentum','pitch','physical_count'))
            require(0 <= cut <= steps and p > 0 and 0 < abs(mu) <= 1 and n > 0 and
                    all(map(math.isfinite,(p,mu,n))), 'invalid count trace')
            block = cuts[cut].setdefault((p,mu>0),{})
            require(mu not in block,'duplicate count node')
            block[mu] = n
    mesh = cuts[0]
    require(len(mesh)==32, 'missing speed panel or hemisphere')
    for cut in cuts:
        require(cut.keys()==mesh.keys(), 'missing count cut or hemisphere')
        for key, nodes in cut.items():
            require(nodes.keys() <= mesh[key].keys() and
                    math.isclose(math.fsum(nodes.values()),math.fsum(mesh[key].values()),rel_tol=1e-13),
                    'pitch state or hemisphere count changed')
    return cuts


def read_arm(root, archived, case):
    folder = directory(root,*case)/'report/B11N01/replicate-0'
    original = directory(archived,*case)/'report/B11N01/replicate-0'
    return read_arm_at(folder,original)


def read_arm_at(folder,original=None,integrated=False,steps=STEPS):
    """Read the independent particle and wave witnesses at committed cuts."""
    hashes = {}
    for file in ('b9-native-rank-0.csv','b9-native-bins-rank-0.csv','b11-particles-0.csv'):
        hashes[file] = digest(folder/file)
        if original is not None:
            require(hashes[file]==digest(original/file), 'archive replay differs: '+str(folder/file))
    name = 'b9-counts-0.csv'
    hashes[name] = digest(folder/name)
    bin_path=folder/'b9-native-bins-rank-0.csv'
    if integrated:
        with bin_path.open() as stream:
            owners=list(csv.DictReader(stream))
        require([(int(r['interval']),int(r['bin'])) for r in owners]==[(i,-1) for i in range(steps)],
                'expected one integrated wave owner per interval')
        waves=np.array([float(owners[0]['magnetic_j_before'])]+
                       [float(r['magnetic_j_after']) for r in owners])
        require(all(waves[i]==float(r['magnetic_j_before']) for i,r in enumerate(owners)),
                'integrated reservoir discontinuity')
    else:
        waves=read_waves(bin_path,steps)
    with (folder/'b9-native-rank-0.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    require([int(r['interval']) for r in rows]==list(range(steps)), 'missing native interval')
    cuts = read_counts(folder/name,steps)
    # Verify the compact count observer at both endpoints using the individual
    # marker snapshots; matching total work alone cannot detect a common
    # occupation offset on both ends of a pitch link.
    endpoints = {0:{}, steps:{}}
    with (folder/'b11-particles-0.csv').open() as stream:
        for row in csv.DictReader(stream):
            if int(row['resonant']):
                mu=float(row['pitch'])
                key=(float(row['primed_momentum']),mu>0)
                nodes=endpoints[int(row['cut'])].setdefault(key,{})
                nodes[mu]=nodes.get(mu,0.)+float(row['weight'])
    for cut,groups in endpoints.items():
        require(groups.keys()==cuts[cut].keys(),'endpoint speed group mismatch')
        for key,nodes in groups.items():
            compact=cuts[cut][key]
            require(nodes.keys()==compact.keys() and
                    all(math.isclose(n,compact[m],rel_tol=2e-14) for m,n in nodes.items()),
                    'compact occupation differs from particle endpoints')
    return cuts, waves, [float(r['particle_change_total_j']) for r in rows], hashes


def evaluate_arm(inputs, arm, constants, integrated=False, host_s=100):
    """Conditional expectation given the committed counts and waves, in joules.

    R(N,W) is link work integrated for the declared host interval with the start-of-step spectrum
    fixed. M(actual)-M(mean) decomposes exactly into particle, wave, and joint
    perturbations. Each arm has its own evolving mean populations; after the
    second interval the live and frozen particle populations need not agree.
    """
    cuts, waves, totals, _ = inputs
    mesh = cuts[0]
    mean, mean_wave = mesh, waves[0].copy()
    # In integrated storage E_B is one scalar. Its fixed spectral shape gives
    # each resonant link E_j=E_B I_j/sum(I); no bin owns its individual payment.
    # The shared nodal solver still returns work indexed by the link's bin.
    fractions=constants[2]/constants[2].sum() if integrated else None
    result = {name:[] for name in NAMES}
    for i in range(len(totals)):
        def solve(counts,wave,observed=None):
            return advance_blocks(mesh,counts,wave*fractions if integrated else wave,
                                  *constants,observed=observed,host_s=host_s)
        _, measured = solve(cuts[i], waves[i], cuts[i+1])
        require(abs(measured.sum()-totals[i]) < 3e-14, 'orbit work disagrees with native step')
        if arm=='live':
            owner_work=measured.sum() if integrated else measured
            require(np.max(abs(owner_work+2*(waves[i+1]-waves[i]))) < 3e-14,'wrong bin payment')
        else:
            require(np.array_equal(waves[i+1],waves[0]), 'frozen waves moved')
        next_mean, base = solve(mean,mean_wave)
        _, conditional = solve(cuts[i],waves[i])
        if arm=='live':
            _, wave_only = solve(mean,waves[i])
            _, pop_only = solve(cuts[i],mean_wave)
        else:
            wave_only,pop_only = base,conditional
        values = (measured,conditional,base,pop_only-base,wave_only-base,
                  conditional-pop_only-wave_only+base)
        for name,work in zip(NAMES,values):
            result[name].append(work)
        mean = next_mean
        if arm=='live':
            # The mean field pays minus half of the signed particle work in
            # each resonant bin (magnetic plus equal kinetic wave energy).
            mean_wave = mean_wave-(base.sum() if integrated else base)/2
            require(np.min(mean_wave)>=0,'mean-field reservoir exhausted')
    return {k:np.asarray(v) for k,v in result.items()}


def summary(values):
    """Marginal intervals over independent full-window keys, after pairing."""
    a=np.asarray(values)
    require(len(a)==len(SEEDS),'incomplete ensemble')
    mean=a.mean(axis=0)
    se=a.std(axis=0,ddof=1)/math.sqrt(len(a))
    width=t.ppf(.975,len(a)-1)*se
    return dict(mean_J=mean.tolist(),SE_J=se.tolist(),lower95_J=(mean-width).tolist(),
                upper95_J=(mean+width).tolist())


def evaluate_pair(args):
    native,archived,reps,seed,sign,completed,constants,reference=args
    arms={}
    hashes={}
    refused=[]
    first={}
    for arm in ('frozen','live'):
        case=(reps,seed,arm,sign)
        archive_result=json.loads((directory(archived,*case).parent/'pair.json').read_text())[arm]
        require(archive_result['outcome']==completed[case], 'wrong refusal disposition')
        if completed[case]=='refused':
            refused.append(seed)
            continue
        inputs=read_arm(native,archived,case)
        first[arm]=inputs[0][:2]
        hashes[str(case)]=inputs[3]
        x=evaluate_arm(inputs,arm,constants)
        require(abs(x['measured'].sum()-archive_result['work_j'])<3e-14,'endpoint work mismatch')
        for cut in (800,1600,2400):
            require(abs(x['mean_field'][:cut//100].sum()-reference[arm][cut])<1e-8,
                    'mean-field work disagrees with B11 BDF')
        arms[arm]=x
    if 'live' in arms:
        require(first['live']==first['frozen'],'different common-key first batch')
        delta={k:arms['live'][k]-arms['frozen'][k] for k in NAMES}
        delta['residual']=delta['measured']-delta['conditioned']
        # Reference mesh and host step match the native experiment. This is
        # an estimate at this finite representative count, with sampling
        # uncertainty; it is not an extrapolation to zero particle weight.
        delta['finite_weight_excess']=delta['conditioned']-delta['mean_field']
    else:
        delta=None
    return seed,delta,refused,hashes,{arm: {
        name: values.sum(axis=1).cumsum().tolist() for name,values in series.items()
    } for arm,series in arms.items()}


def audit(native, archived, out, prefix_receipt=None):
    contract,deck=kinetics.read_contract()
    constants=(deck,*kinetics.grid(deck,128,32))
    manifest=json.loads((native/'completed.json').read_text())
    completed={tuple(row[:4]):row[4] for row in manifest['completed']}
    keys={(r,s,a,sign) for r in (12,30) for s in SEEDS for a in ('live','frozen')
          for sign in ('growth','damping')}
    require(len(manifest['completed'])==len(keys) and set(completed)==keys,'wrong trial population')
    out.mkdir(parents=True,exist_ok=False)
    results, histories, hashes = {}, {}, {}
    common=dict(resolved=True,wave_bins=128,speed_nodes=16,pitch_width=.025,pitch_grid=128,
                spectral_order=32,host_step=100,duration=2400,density=600,rtol=1e-9,method='BDF')
    for sign in ('growth','damping'):
        reference={}
        for arm in ('live','frozen'):
            row=kinetics.solve(deck,contract,frozen=arm=='frozen',epsilon=.2 if sign=='growth'
                               else -.2,**common)
            reference[arm]=dict(zip(row['time_s'],row['work_j']))
        for reps in (12,30):
            key=f'{sign}-{reps}'
            cohort={}
            refused=[]
            arm_histories={}
            args=[(native,archived,reps,seed,sign,completed,constants,reference) for seed in SEEDS]
            with ProcessPoolExecutor(max_workers=4) as pool:
                for seed,delta,failed,inputs,totals in pool.map(evaluate_pair,args):
                    if delta is not None:
                        cohort[seed]=delta
                    refused.extend(failed)
                    hashes.update(inputs)
                    arm_histories[seed]=totals
            results[key]=dict(attempted=len(SEEDS),refused=refused,full_window=None,per_seed_arm_history_J=arm_histories)
            # No survivor-only estimate: bins, times and keys below are raw
            # differences for forensics; the population estimand is withheld
            # if even one required live batch refused.
            data={k:np.array([v[k] for v in cohort.values()]) for k in (*NAMES,'residual','finite_weight_excess')}
            file=out/(key+'.npz')
            np.savez_compressed(file,seeds=list(cohort),**data)
            if not refused:
                histories[key]={k:v.sum(axis=2).cumsum(axis=1) for k,v in data.items()}
                results[key]['full_window']={k:summary(v) for k,v in histories[key].items()}
            results[key]['per_seed_interval_bin_sha256']=digest(file)
    shifts={}
    for sign in ('growth','damping'):
        low,high=(histories.get(f'{sign}-{r}') for r in (12,30))
        if low and high:
            shifts[sign]={k:summary(high[k]-low[k]) for k in low}
    prefix_hash=None
    if prefix_receipt:
        prefix=json.loads(prefix_receipt.read_text())
        for reps in (12,30):
            full=results[f'growth-{reps}']['full_window']
            for name in ('conditioned','measured','mean_field'):
                # No live-minus-frozen effect occurs in interval one. Thus
                # the old 100–200 s prefix is exactly the cumulative second cut.
                previous=prefix['results'][str(reps)][name]['mean_J']
                require(abs(full[name]['mean_J'][1]-previous)<3e-14,
                        'full-window reconstruction disagrees with prefix')
        prefix_hash=digest(prefix_receipt)
    receipt=dict(prefix_receipt_sha256=prefix_hash,scope='development only; paired cumulative work in J at 100 s cuts',
                 binary=manifest['executable_sha256'],groups=results,
                 paired_30_minus_12=shifts,inputs=hashes)
    (out/'results.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('native','archived','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--prefix-receipt',type=Path)
    args=parser.parse_args()
    audit(args.native,args.archived,args.output,args.prefix_receipt)
