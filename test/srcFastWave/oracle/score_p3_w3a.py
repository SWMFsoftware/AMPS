#!/usr/bin/env python3
"""Score P3 W3a's OFF alignment on fixed independently checked scalar rows.

For the candidate ideal full length, the change in squared raw Gauss
error is <t, O - 3t/4> with t=r+O and inverse-volume weights. Hold the
observed OFF trajectory fixed while evaluating that expression. It
forecasts a conflict; it supplies no feasible displacement or claim
about actual relocation. The compact linked history and older
free-streaming histories are explicitly separated from a wind verdict.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import numpy as np

U=np.longdouble(np.finfo(np.longdouble).eps)/2
WIND_WINDOWS={(1,50):({8054},1),(1,128):({4101,4103},32),
              (341,468):({4101,4103},32)}


class MissingPrerequisite(ValueError):
    """The requested linked interpretation lacks required evidence."""


def need(ok,text):
    if not ok:
        raise ValueError(text)


def box_masks(xyz, side):
    """Common-physical master masks including the x-first tie convention."""
    scale=side/4
    abs_max=np.max(abs(xyz),axis=1)
    return dict(full=np.ones(len(xyz),bool),
                collar=(xyz[:,0]>0)&(xyz[:,0]==abs_max)&
                (abs_max>=.75*scale)&(abs_max<scale))


def qbound(r, omission, r_error, o_error, volume, coefficient):
    """Bound a signed volume-weighted quadratic without dividing by t.

    The reassembled ledger provides elementwise absolute errors. Treat
    the inferred variable t=r+O and the bracket O-alpha*t as dependent,
    then take a conservative product enclosure using their marginal
    deviations. The approximation can withhold a difficult case; it
    cannot turn an unresolved direction into a confident conclusion.
    Accumulate row terms and their errors in long double.
    """
    t=r+omission
    t_error=r_error+o_error+4*U*(abs(r)+abs(omission))
    s=omission-coefficient*t
    s_error=o_error+coefficient*t_error+4*U*(abs(omission)+coefficient*abs(t))
    value=t*s/volume
    error=(abs(t)*s_error+abs(s)*t_error+t_error*s_error+4*U*abs(t*s))/volume
    # The sum bound covers the sequential row count and the two
    # independently accumulated contribution and error vectors.
    n=2*len(t)+12
    g=n*U/(1-n*U)
    magnitude=np.sum(abs(value),dtype=np.longdouble)
    mean=np.sum(value,dtype=np.longdouble)
    error_sum=(np.sum(error,dtype=np.longdouble)+g*magnitude)/(1-g)
    if abs(mean)<=error_sum and not np.any(r_error) and not np.any(o_error):
        # Exact tie fallback for arithmetic controls. Fraction consumes
        # all binary digits exported by a long-double scalar.
        f=lambda u: Fraction(*u.as_integer_ratio())
        exact=sum((f(a)+f(b))*(f(b)-f(coefficient)*(f(a)+f(b)))/f(v)
                   for a,b,v in zip(r,omission,volume))
        if exact == 0:
            mean,error_sum=np.longdouble(0),np.longdouble(0)
    return mean,error_sum,t,t_error


def row_decision(r, omission, r_error, o_error, volume):
    half,nerr,t,terr=qbound(r,omission,r_error,o_error,volume,np.longdouble(3)/4)
    short,serr,_,_=qbound(r,omission,r_error,o_error,volume,np.longdouble(255)/256)
    exact_zero=bool(np.all(r==-omission) and not np.any(r_error) and not np.any(o_error))
    resolved=bool(np.any(abs(t)>terr))
    signal='zero' if exact_zero else 'nonzero' if resolved else 'ambiguous'
    den=np.sum(t*t/volume,dtype=np.longdouble)
    numer=np.sum(omission*t/volume,dtype=np.longdouble)
    sign='positive' if half>nerr else 'nonpositive' if half+nerr<=0 else 'ambiguous'
    sal='positive' if short>serr else 'nonpositive' if short+serr<=0 else 'ambiguous'
    return dict(request=signal,conflict=sign,shortest_conflict=sal,
                alignment=float(numer/den) if den else None,
                ideal_raw_change=float(half),raw_change_bound=float(nerr))


def summarize(rows, minimum):
    """Enclose the possible proportion of conflicts across opportunities.

    Rows with uncertain zero contribute to the denominator's upper
    bound. Rows with uncertain signs contribute to the numerator's
    upper bound. The simple ratio enclosure is conservative under all
    correlations between source and sign classification errors.
    """
    votes=[r for r in rows if r.get('scheduled',True) and r.get('supplied',True)]
    lo_n=sum(r['request']=='nonzero' for r in votes)
    hi_n=sum(r['request']!='zero' for r in votes)
    lo_c=sum(r['request']=='nonzero' and r['conflict']=='positive' for r in votes)
    hi_c=sum(r['request']!='zero' and r['conflict']!='nonpositive' for r in votes)
    lower=lo_c/hi_n if hi_n else None
    upper=min(1.,hi_c/lo_n) if lo_n else None
    if hi_n and 2*lo_c>hi_n:
        branch='STOP'
        reason='strict majority conflict'
    elif lo_n<minimum:
        branch='WITHHOLD'
        reason='too few resolved nonzero requests'
    elif 2*hi_c<=lo_n:
        branch='CLEAR'
        reason='no unresolved possibility of a strict majority conflict'
    else:
        branch='WITHHOLD'
        reason='arithmetic interval changes the branch'
    return dict(decision=branch,reason=reason,count=len(votes),nonzero=[lo_n,hi_n],
                conflicts=[lo_c,hi_c],fraction=[lower,upper],
                shortest_positive=sum(r['request']=='nonzero' and
                                      r['shortest_conflict']=='positive' for r in votes))


def score_rows(data, windows, compact=False):
    metadata=json.loads(str(data['provenance']))
    step=data['push']
    xyz,volume=(np.asarray(data[k],dtype=np.longdouble) for k in ('xyz','volume'))
    need(np.array_equal(step,np.arange(1,len(step)+1)), 'expected complete push sequence')
    need(xyz.shape==(len(volume),3) and len(set(map(tuple,xyz)))==len(volume),
         'physical master census or duplicate keys')
    need(np.all(np.isfinite(xyz)) and np.all(np.isfinite(volume)&(volume>0)), 'invalid geometry')
    raw,adjusted,omitted,re,oe=[np.asarray(data[k],dtype=np.longdouble)
                             for k in ('R','T','O','R_abserr','O_abserr')]
    need(all(a.shape==(len(step),len(volume)) and np.all(np.isfinite(a))
             for a in (raw,adjusted,omitted,re,oe)), 'incomplete or nonfinite signed rows')
    need(np.all(re>=0) and np.all(oe>=0), 'invalid arithmetic uncertainty')
    need(np.all(abs(adjusted-(raw+omitted))<=re+oe+8*U*(abs(raw)+abs(omitted))),
         'adjusted row disagrees with raw and omission sum')
    if compact:
        need(metadata['numerical_scope']=='compact-diagnostic'
             and metadata['physical_side']==32,'compact receipt geometry/scope')
        supplied=scheduled=np.ones(len(step),bool)
    else:
        need(metadata['physical_side']==4 and metadata['numerical_scope']=='fixed-amr-wind',
             'missing linked independently verified wind scope')
        supplied=np.asarray(data['supplied'])
        scheduled=np.asarray(data['scheduled'])
        need(supplied.shape==scheduled.shape==step.shape and
             supplied.dtype==scheduled.dtype==np.dtype(bool),'missing flags')
    masks=box_masks(xyz,metadata['physical_side'])
    result=[]
    for a,z,minimum in windows:
        if min(step,default=z+1)>a or max(step,default=a-1)<z:
            result.append(dict(window=[a,z],decision='WITHHOLD',reason='incomplete window'))
            continue
        if not np.all(supplied[(step>=a)&(step<=z)]):
            result.append(dict(window=[a,z],decision='WITHHOLD',reason='lost supply'))
            continue
        rows={}
        for name,mask in masks.items():
            if not np.any(mask):
                rows[name]=dict(decision='WITHHOLD',reason='missing region',rows=0)
                continue
            rec=[]
            for i in range(a-1,z):
                row=row_decision(raw[i,mask],omitted[i,mask],re[i,mask],oe[i,mask],volume[mask])
                row.update(step=int(step[i]),scheduled=bool(scheduled[i]),supplied=bool(supplied[i]))
                rec.append(row)
            rows[name]=dict(summary=summarize(rec,minimum),steps=rec,rows=int(mask.sum()))
        decisions=[r.get('summary',r)['decision'] for r in rows.values()]
        decision='STOP' if 'STOP' in decisions else 'WITHHOLD' if 'WITHHOLD' in decisions else 'CLEAR'
        result.append(dict(window=[a,z],regions=rows,decision=decision))
    return result


def source_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate(npz,audit,requires_wind,windows):
    if audit.get('status')!='PASS' or not audit.get('enclosure_sha256'):
        raise MissingPrerequisite('missing independent source audit')
    need(source_hash(npz)==audit['enclosure_sha256'],'independent ledger hash mismatch')
    with np.load(npz,allow_pickle=False) as data:
        meta=json.loads(str(data['provenance']))
        need(meta['raw_hashes']==audit.get('raw_hashes') and meta['correction']=='OFF'
             and meta['current']=='relative' and meta['gamma']==1/2,
             'source clock, scope or file identity mismatch')
        need(meta.get('raw_prefix_bytes')==audit.get('raw_prefix_bytes'),
             'independent ledger prefix span mismatch')
        if requires_wind:
            if (audit.get('coverage')!='signed-linked-wind-per-push'
                    or meta.get('numerical_scope')!='fixed-amr-wind'):
                raise MissingPrerequisite('wind needs independently rebuilt field and signed source ledger')
            need(meta.get('population') in ('original','fine') and
                 meta.get('solver') in ('native','composite'),'wrong wind configuration')
            need(meta.get('source_variant','absent') in ('absent','off'),
                 'launch or inlet null used as a W3a reference trajectory')
            planned=[]
            for win in windows:
                labels,minimum=WIND_WINDOWS[win]
                need(meta.get('seed_label') in labels,'wrong seed for wind window')
                planned.append((*win,minimum))
        else:
            planned=[(*win,1) for win in windows] if windows else [(1,len(data['push']),1)]
        decisions=score_rows(data,planned,compact=not requires_wind)
    incomplete=requires_wind and any(row['decision']=='WITHHOLD' for row in decisions)
    return dict(status='SKIPPED' if incomplete else 'PASS',
                wind_admission='SKIPPED' if incomplete or not requires_wind else 'scored',
                provenance=meta,windows=decisions,data_hash=source_hash(npz))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('ledger',type=Path)
    cli.add_argument('audit',type=Path)
    cli.add_argument('--wind',action='store_true')
    cli.add_argument('--window',action='append')
    args=cli.parse_args()
    try:
        windows=[tuple(map(int,w.split('-'))) for w in (args.window or ())]
        need(all(len(w)==2 and 1<=w[0]<=w[1] for w in windows),'invalid decision window')
        need(not args.wind or bool(windows),'wind scoring requires a frozen window')
        audit=json.loads(args.audit.read_text())
        result=evaluate(args.ledger,audit,args.wind,windows)
    except (OSError,MissingPrerequisite) as error:
        result=dict(status='SKIPPED',reason=str(error))
    except (ValueError,KeyError,TypeError,ArithmeticError) as error:
        result=dict(status='ERROR',reason=str(error))
    print(json.dumps(result,indent=2,allow_nan=False))
    return {'PASS':0,'SKIPPED':0,'ERROR':2}[result['status']]


if __name__=='__main__':
    raise SystemExit(main())
