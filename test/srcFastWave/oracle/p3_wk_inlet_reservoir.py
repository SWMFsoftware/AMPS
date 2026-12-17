#!/usr/bin/env python3
"""Measure the fixed-potential reservoir on audited body-free wind frames.

The weak reaction lives at wall scalar masters. Split an edge or corner
master equally over its incident faces, preserving the total weak
reaction. Physical exits are assigned by the first face intersected by
the recorded launch-to-endpoint segment, with exact ties split across
faces as a diagnostic. The resulting facewise terms are compared as
time series. A fixed potential can also react to charge in the interior.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from score_p3_wind_sources import FOUR_PI, SparseMesh, Sources, field_stream, file_hash, ledger_stream


FACES = ("x-", "x+", "y-", "y+", "z-", "z+")
MASS = (1/16,1.)


def face_partition(xyz, half):
    incident = (xyz[:,:,None] == np.array([-half,half])).reshape(-1,6)
    contact_count = incident.sum(axis=1,keepdims=True)
    return np.divide(incident,contact_count,where=contact_count>0,
                     out=np.zeros_like(incident,dtype=float)).astype(np.longdouble)


def exit_fractions(x, velocity, dt, half):
    bound = np.array([-half,half])
    move = dt*velocity
    direction = np.stack((-move,move),axis=2)>0.
    gaps = bound-x[:,:,None]
    fraction = np.divide(gaps,move[:,:,None],where=direction,out=np.full_like(gaps,np.inf))
    hit_time = fraction.min(axis=(1,2))
    u = np.finfo(float).eps
    if not np.all(np.isfinite(hit_time)&(hit_time>=-128*u)&(hit_time<=1+128*u)):
        raise ValueError('escaped particle does not meet a recorded wall')
    first = (abs(fraction-hit_time[:,None,None])<=128*u).reshape(-1,6)
    return first/first.sum(axis=1)[:,None]


def flux_rows(source, markers, dt, half):
    by_id = {p['marker']:p for p in markers}
    removed = by_id.keys()-source['END'].keys()
    lost = [by_id[k] for k in sorted(removed)]
    velocity = np.asarray([p['v1'] for p in lost]).reshape(-1,3)
    x = np.asarray([p['x'] for p in lost]).reshape(-1,3)
    weights = exit_fractions(x,velocity,dt,half)
    q = np.asarray([p['charge'] for p in lost],dtype=np.longdouble)
    # Columns contain signed charge, the three momentum components, and
    # kinetic energy. Both one-sided fluxes are stored with positive event
    # orientation; the inlet net takes incoming minus outgoing afterwards.
    incoming = np.zeros((6,2,5),dtype=np.longdouble)
    outgoing = np.zeros_like(incoming)
    rim = np.zeros((2,5),dtype=np.longdouble)
    for species,mass in enumerate(MASS):
        chosen = (q>0)==species
        v = velocity[chosen].astype(np.longdouble)
        w = mass*abs(q[chosen])
        transported = np.column_stack((q[chosen],w[:,None]*v,w*np.sum(v*v,axis=1)/2))
        outgoing[:,species] = weights[chosen].astype(np.longdouble).T @ transported
    for key,tally in (('INLET',incoming[1]),('RIM',rim)):
        for point in source[key].values():
            species = int(point['q']>0.)
            velocity = np.asarray(point['v'],dtype=np.longdouble)
            q = np.longdouble(point['q'])
            mass = MASS[species]*abs(q)
            tally[species] += np.r_[q,mass*velocity,mass*(velocity@velocity)/2]
    return dict(incoming=incoming,outgoing=outgoing,rim=rim,tied_exits=int(np.count_nonzero(
        np.count_nonzero(weights,axis=1)>1)))


def lags(transport,reaction):
    result=[]
    for shift in (-1,0,1):
        a=transport[max(0,-shift):len(transport)-max(0,shift)]
        b=reaction[max(0,shift):len(reaction)-max(0,-shift)]
        a=a-a.mean()
        b=b-b.mean()
        aa,bb,ab=a@a,b@b,a@b
        result.append(dict(reaction_lag_bins=shift,bins=len(a),slope=float(ab/aa) if aa else None,
                           correlation=float(ab/np.sqrt(aa*bb)) if aa and bb else None))
    return result


def score(run, steps, audit):
    receipt=json.loads(audit.read_text())
    if receipt.get('status')!='PASS' or [row['step'] for row in receipt['steps']]!=list(range(1,steps+1)):
        raise ValueError('requires a complete independent wind audit at this horizon')
    for name,expected in receipt['raw_hashes'].items():
        if file_hash(run/name)!=expected:
            raise ValueError(f'audited input changed: {name}')
    mesh=SparseMesh(run/'b1-chart.tsv',16)
    path=run/'b1-loaded.tsv'
    fields=field_stream(path,steps)
    first=next(fields)
    head=first[0]
    dt,ranks=head['dt'],head['ranks']
    source=Sources(sorted(run.glob('b1-sources-*.tsv')),ranks,dt)
    ledger=ledger_stream(run/'b1-ledger.tsv',ranks,dt,4.,16)
    face=face_partition(mesh.xyz,mesh.half)
    initial_charge=source.step(1)
    _,gradient=mesh.apply_mass(head['E0'],head['LIFT'])
    initial=(-gradient/FOUR_PI-mesh.charge(initial_charge['START'])) @ face
    reaction=[initial]
    history=[]
    for k in range(1,steps+1):
        _,field=first if k==1 else next(fields)
        step,row=next(ledger)
        if step!=k or field['step']!=k:
            raise ValueError('mixed field, source and wall clocks')
        reaction.append(row['REACT'] @ face)
        history.append(flux_rows(initial_charge if k==1 else source.step(k),
                                 field['particles'],dt,mesh.half))
    if next(fields,None) is not None or next(ledger,None) is not None or any(source.get_next):
        raise ValueError('unexpected extra source or field frames')
    bin_size=10
    bins=[]
    for stop in range(bin_size,steps+1,bin_size):
        start=stop-bin_size
        summed={key:np.sum([entry[key] for entry in history[start:stop]],axis=0,dtype=np.longdouble)
                for key in ('incoming','outgoing','rim')}
        change=reaction[stop]-reaction[start]
        net=summed['incoming']-summed['outgoing']
        bins.append(dict(start_push=start+1,stop_push=stop,
                         net=summed_to_json(net),reaction_change=summed_to_json(change),
                         **{k:summed_to_json(v) for k,v in summed.items()}))
    if len(bins)<3:
        raise ValueError('fewer than three complete reservoir bins')
    delivered=np.array([np.sum(np.asarray(item['net'])[1,:,0]) for item in bins])
    observed=np.array([item['reaction_change'][1] for item in bins])
    return dict(status='PASS',scope='fixed-potential wind reservoir diagnostic',
                qualification='SKIPPED',faces=FACES,columns=('charge','p_x','p_y','p_z','energy'),
                initial_reaction=summed_to_json(initial),tied_exits=sum(row['tied_exits'] for row in history),
                bins=bins,inlet_change_lags=lags(delivered,observed))


def summed_to_json(values):
    return np.asarray(values,dtype=float).tolist()


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('run',type=Path)
    cli.add_argument('--steps',type=int,required=True)
    cli.add_argument('--audit',type=Path,required=True)
    args=cli.parse_args()
    print(json.dumps(score(args.run,args.steps,args.audit),indent=2,allow_nan=False))
