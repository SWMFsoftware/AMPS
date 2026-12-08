"""B9 development audit of completed, forward-branch full-shell work (SI joules).

Compare the decoded particle work of each arm to its infinite-marker reference
on the same speed/pitch mesh and host batch interval. Match seed identities
before differencing arms or refinement levels. No production solver is called
and no sampling thresholds are fitted to the observed contrasts.
"""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import statistics as st

from scipy.stats import beta, chi2, norm, t


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stats(values, target):
    """Marginal descriptive intervals for independent replica keys."""
    n = len(values)
    mean = st.mean(values)
    se = st.stdev(values)/math.sqrt(n)
    half = float(t.ppf(.975, n-1))*se
    return dict(n=n, mean_J=mean, reference_J=target, error_J=mean-target,
                SE_J=se, error_interval95_J=[mean-target-half, mean-target+half])


def sizing(values, signal, seconds):
    """Optimistic single-effect design with 1% two-sided size, 90% power.

    n = ceil((z_.995+z_.90)^2 * var_upper / signal^2). The marginal 90%
    upper variance uses the chi-square model for normally distributed pairs.
    Eight slots, zero bias, no build or audit overhead: passing this screen
    alone never qualifies either arm or a multi-preparation campaign.
    """
    df = len(values)-1
    upper = df*st.variance(values)/float(chi2.ppf(.1, df))
    n = math.ceil((norm.ppf(.995)+norm.ppf(.9))**2 * upper/signal**2)
    return dict(pairs=n, paired_seconds=seconds, ideal_eight_slot_hours=n*seconds/28800)


def summarize(records, live_ref, frozen_ref):
    n = len(records)
    live = [r['live'] for r in records if r['live'] is not None]
    frozen = [r['frozen'] for r in records]
    k = n-len(live)
    result = dict(attempted=n, refused=k, refusal_upper99_marginal=(
        float(beta.ppf(.99, k+1, n-k)) if k<n else 1.),
        frozen=stats(frozen, frozen_ref), live=None, contrast=None)
    if k:
        return result
    delta = [x-y for x,y in zip(live, frozen)]
    # The covariance term is essential: both arms use the same random keys.
    mean_live, mean_frozen = st.mean(live), st.mean(frozen)
    result.update(live=stats(live, live_ref), contrast=stats(delta, live_ref-frozen_ref),
                  arm_correlation=st.correlation(live, frozen) if hasattr(st,'correlation') else
                  sum((x-mean_live)*(y-mean_frozen) for x,y in zip(live,frozen)) /
                  ((n-1)*st.stdev(live)*st.stdev(frozen)),
                  detection_only=sizing(delta,live_ref-frozen_ref,st.mean(r['seconds'] for r in records)))
    return result


def analyze(refined, long_runs, reference):
    read = lambda p: json.loads(p.read_text())
    refs = {}
    for group in read(reference)['records'].values():
        for k,v in group['cases'].items():
            arms = v['matched_kinetics']
            require(arms['live']['pitch_mesh_sha256']==arms['frozen']['pitch_mesh_sha256'],k)
            refs[group['density_per_m3'],group['host_step_s'],k] = tuple(
                arms[a]['work_j'] for a in ('live','frozen'))
    sources = {}
    groups = defaultdict(dict)
    manifest = read(refined/'manifest.json')
    require(manifest['branch']==manifest['orientation']==1 and manifest['horizon_s']==2400,
            'unmatched physical deck')
    for (model,density,reps,dt),sign,seed in manifest['lanes']:
        kind = 'integrated' if model=='integrated' else 'resolved'
        require(model in ('integrated','wave-number-resolved'),model)
        key = kind,density,reps,dt,sign
        folder = refined/f'{model}-n{density}-r{reps}-dt{dt}-{sign}'/str(seed)
        pair = read(folder/'pair.json')
        sources[str(folder.relative_to(refined)/'pair.json')] = sha(folder/'pair.json')
        seconds = 0.
        record = {}
        for arm in ('live','frozen'):
            item = pair[arm]
            dest = folder/arm
            expected = f"srcsep-b9-refinement-v1 feedback-{sign}"+('-frozen' if arm=='frozen' else '')
            require((dest/'request.txt').read_text().split()==
                    (expected+f' 1 1 {dt} {2400//dt} {reps} {seed} {density}').split(),str(dest))
            elapsed = (dest/'native.log').stat().st_mtime-(dest/'request.txt').stat().st_mtime
            require(elapsed>0,str(dest))
            seconds += elapsed
            if item['outcome']=='refused':
                require(arm=='live' and item['proposed_J']<0 and item['old_J']>=0,str(dest))
                record[arm] = None
            else:
                require(item['outcome']=='completed',str(dest))
                record[arm] = item['work_j']
        if record['live'] is not None:
            require(record['live']-record['frozen']==pair['contrast_J'],str(folder))
        require(seed not in groups[key],str(folder))
        groups[key][seed]=dict(**record,seconds=seconds)
    settings = ([('integrated', 250, m, h) for m, h in
                 ((30,100), (60,100), (80,100), (60,50), (60,25))] +
                [('resolved', 600, m, 100) for m in (3,12,30)] +
                [('resolved', 250, 60, 100)])
    require(set(groups) == {(*setting, sign) for setting in settings
                            for sign in ('growth','damping')}, 'missing or foreign physical setting')
    require(all(set(g) == set(range(261210000,261210008)) for g in groups.values()),
            'missing or foreign refinement seed')
    report = {}
    for (model,density,reps,dt,sign),g in groups.items():
        key=f'{model}-{density}-{reps}-{dt}-{sign}'
        report[key]=summarize(list(g.values()),*refs[density,dt,model+'-'+sign])
    differences={}
    for sign in ('growth','damping'):
        for axis,levels in [('markers',[(30,100),(60,100),(80,100)]),
                            ('host_step',[(60,100),(60,50),(60,25)])]:
            for (m1,h1),(m2,h2) in zip(levels, levels[1:]):
                a,b=(groups['integrated',250,m,h,sign] for m,h in ((m1,h1),(m2,h2)))
                require(a.keys()==b.keys(), 'mismatched refinement keys')
                signals=[refs[250,h,'integrated-'+sign] for h in (h1,h2)]
                shifts={}
                for name in ('live','frozen','contrast'):
                    def value(r):
                        return r[name] if name!='contrast' else r['live']-r['frozen']
                    delta=[value(b[k])-value(a[k]) for k in sorted(a)]
                    targets=[value(dict(live=l,frozen=f)) for l,f in signals]
                    shifts[name]=stats(delta,targets[1]-targets[0])
                    if name=='contrast':
                        # Planning sensitivity only: use the whole matched signal
                        # as a shift to detect. A smaller bias budget costs more.
                        shifts['detect_shift_of_one_feedback_signal']=sizing(
                            delta,signals[1][0]-signals[1][1],st.mean(a[k]['seconds']+b[k]['seconds'] for k in a))
                differences[f'{sign}-{axis}-{m1}-{h1}-to-{m2}-{h2}']=shifts
    long_summary={}
    for sign in ('growth','damping'):
        folder=long_runs/sign
        m=read(folder/'manifest.json')
        require(m['sign']==sign, 'foreign long-run preparation')
        require((m['representatives'],m['host_step_seconds'],m['trial_seconds'])==(60,100,2400),
                'long deck mismatch')
        records=[]
        for seed in range(m['first_seed'],m['last_seed']+1):
            path=folder/str(seed)/'pair.json'
            pair=read(path)
            sources['long/'+sign+'/'+str(seed)]=sha(path)
            require(all(pair[a]['outcome']=='completed' for a in ('live','frozen')),str(path))
            l,f=(pair[a]['audit']['work_j'] for a in ('live','frozen'))
            require(l-f==pair['raw_j'],str(path))
            records.append(dict(live=l,frozen=f,seconds=sum(pair[a]['wall_s'] for a in ('live','frozen'))))
        require(len(records)==m['pairs']==read(folder/'results.json')['complete_pairs'],sign)
        long_summary[sign]=summarize(records,*refs[250,100,'integrated-'+sign])
    return dict(scope='development; full-window work in J; marginal intervals; no physics verdict',
                refinement=report, paired_shifts=differences, long_integrated=long_summary,
                reference_sha256=sha(reference), manifest_sha256=sha(refined/'manifest.json'),
                pair_inputs_sha256=hashlib.sha256(json.dumps(sources,sort_keys=True).encode()).hexdigest())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('refined','long_runs','reference','output'):
        p.add_argument(arg,type=Path)
    a=p.parse_args()
    result=analyze(a.refined,a.long_runs,a.reference)
    with a.output.open('x') as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write('\n')
