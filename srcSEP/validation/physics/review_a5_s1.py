#!/usr/bin/env python3
"""Check the S1 unsplit and split reference using a spectral exposure clock.

In a one-bin lattice Q_ij is proportional to omega. With s=integral omega dt
the nodal law is p(s)=exp(Qs)p(0); both absorbing endpoints stay in the state.
The independent magnetic ledger then gives d omega/dt = -32 d<zeta>/dt
+ lambda(4-omega) when the boundary is active. This replaces the reference
driver's direct integration of the full vector and its link-wise energy sum.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig, solve


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(candidate, deck):
    d=json.loads(deck.read_text())
    ref=json.loads(candidate.read_text())
    for name,sha in ref['source_sha256'].items():
        if digest(deck.parent/name)!=sha:
            raise ValueError('stale S1 derivation or fixture: '+name)
    mass,q,c,va,B,V,mu0=(d['constants'][key] for key in ('mass_kg','charge_C','light_m_s',
                  'alfven0_m_s','B0_T','volume0_m3','permeability_H_m'))
    ppar,pperp=d['parallel_perpendicular_kg_m_s']
    gamma=1/math.sqrt(1-(va/c)**2)
    e=math.hypot(mass*c*c,math.hypot(ppar,pperp)*c)
    p=math.hypot(pperp,gamma*(ppar-va*e/c**2))
    ep=math.hypot(mass*c*c,p*c)
    lo,hi=d['fixtures']['W1']['k_edges_per_m']
    z=np.linspace(*d['stops_pitch'],17)
    h=z[1]-z[0]
    Q=np.zeros((len(z),len(z)))
    for i,x in enumerate(z[1:-1],1):
        J=gamma**2*(ep+va*p*x)*p/c**2
        D=d['quantum_J']*math.pi*mu0*q*q*(1-x*x)/(V*(hi-lo)*x*J)
        beta=-2*x/(1-x*x)-1/x
        for step in (-1,1):
            Q[i+step,i]=D/h**2*(1+step*h*beta/2)
        Q[i,i]=-Q[:,i].sum()
    values,vectors=eig(Q)
    error=np.max(abs(values.imag))
    if error>1e-14 or np.linalg.cond(vectors)>100:
        raise ValueError('unresolved generator eigensystem')
    p0=np.zeros(len(z))
    p0[len(z)//2]=1
    coeff=vectors.real*solve(vectors.real,p0)
    moment_coeff=z@coeff
    values=values.real
    def probabilities(s):
        return coeff@np.exp(values*s)
    def rates(_,state,supply):
        s,w=state
        pitch_rate=w*float((moment_coeff*values)@np.exp(values*s))
        return w,-32*pitch_rate+supply*(4-w)
    def evolve(state,dt,supply):
        answer=solve_ivp(rates,(0,dt),state,args=(supply,),method='DOP853',rtol=5e-14,
                         atol=[1e-13,2e-15],t_eval=[dt])
        if not answer.success: raise ValueError(answer.message)
        return answer.y[:,-1]
    rate=va/2e8
    start=evolve([0,4],d['times_s'][0],rate)
    finish=evolve(start,d['times_s'][1],rate)
    def obs(state):
        prob=probabilities(state[0])
        return np.array([state[1],prob[0]+prob[-1]])
    start_error=max(abs(start[1]-ref['start_omega']),
                    max(abs(probabilities(start[0])-ref['start_probabilities'])))
    final_error=max(abs(obs(finish)-ref['exact_final_omega_stopped']))
    max_split_error=0.
    for scheme,rows in ref['tables'].items():
        symmetric=scheme.startswith('Strang')
        for row in rows:
            state=start.copy()
            count=row['steps']
            dt=d['times_s'][1]/count
            h_boundary=rate*dt/(2 if symmetric else 1)
            fraction=h_boundary if scheme.endswith('donor') else -math.expm1(-h_boundary)
            for _ in range(count):
                if symmetric: state[1]+=fraction*(4-state[1])
                state=evolve(state,dt,0)
                state[1]+=fraction*(4-state[1])
            max_split_error=max(max_split_error,max(abs(obs(state)-[row['omega'],row['stopped']])))
    if max(start_error,final_error,max_split_error)>5e-12:
        raise ValueError('spectral-clock and direct physical-time integrations disagree')
    return dict(reference_sha256=digest(candidate),fixture_sha256=digest(deck),
                independent_source_sha256=digest(Path(__file__)),max_start_error=float(start_error),
                max_unsplit_error=float(final_error),max_split_error=float(max_split_error),
                review='independent generator eigensystem and exposure-clock checks passed')


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('candidate',type=Path)
    arg.add_argument('output',type=Path)
    a=arg.parse_args()
    result=verify(a.candidate,Path(__file__).with_name('a5_shared_orbit_fixture.json'))
    with a.output.open('x') as out:
        json.dump(result,out,indent=2,sort_keys=True,allow_nan=False)
        out.write('\n')
