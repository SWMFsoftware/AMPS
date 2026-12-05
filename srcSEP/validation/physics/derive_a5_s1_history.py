#!/usr/bin/env python3
"""Compute A5's homogeneous boundary-supply reference without native kernels.

In normalized magnetic units omega = 32 W/a the reservoir is 4. The
unsplit system is the population jump balance plus lambda(4-omega) in
the magnetic coordinate, lambda = vA/L. Time is plasma-frame seconds.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

import a5_continuum_chronology_reference as ref
from freeze_a5_continuum_chronology import operators


def derive():
    physical = Path(__file__).with_name('a5_shared_orbit_fixture.json')
    deck = json.loads(physical.read_text())
    orbit,_,ks = ref.a2_orbit()
    edges = deck['fixtures']['W1']['k_edges_per_m']
    bins = ref.OneBranchBins(orbit,[],[edges[-1]-edges[0]])
    nodes, (matrix,) = operators(bins,1/32,'lattice',None)
    matrix = matrix.toarray()
    rate = deck['constants']['alfven0_m_s']/2e8
    start, duration = deck['times_s'][:2]
    initial = np.zeros(len(nodes)+1)
    initial[len(nodes)//2] = 1
    initial[-1] = 4

    def ode(t,y,supply):
        dy = y[-1]*(matrix @ y[:-1])
        if supply:
            dy[-1] += rate*(4-y[-1])
        return dy

    def integrate(y,dt,supply,method):
        sol = solve_ivp(ode,(0,dt),y,method=method,args=(supply,),
                        rtol=1e-12,atol=2e-16,t_eval=[dt])
        if not sol.success:
            raise ValueError(sol.message)
        return sol.y[:,-1]

    y0 = integrate(initial,start,True,'Radau')
    final = integrate(y0,duration,True,'Radau')
    check = integrate(integrate(initial,start,True,'DOP853'),duration,True,'DOP853')
    obs = lambda y:np.array([y[-1],y[0]+y[-2]])
    tables = {}
    for name,symmetric,exact in [('Strang-exact',True,True),('Strang-donor',True,False),
                                 ('Lie-exact',False,True),('Lie-donor',False,False)]:
        previous = None
        rows = []
        for steps in (8,16,32,64,128):
            y = y0.copy()
            dt = duration/steps
            exposure = rate*dt/(2 if symmetric else 1)
            fraction = -math.expm1(-exposure) if exact else exposure
            for _ in range(steps):
                if symmetric:
                    y[-1] += fraction*(4-y[-1])
                y = integrate(y,dt,False,'DOP853')
                y[-1] += fraction*(4-y[-1])
            delta = obs(y)-obs(final)
            row = dict(steps=steps,omega=y[-1],stopped=obs(y)[1],
                       omega_stopped_signed_errors=delta.tolist(),stage_CFL=exposure)
            if previous is not None:
                row['omega_stopped_orders']=np.log2(abs(previous/delta)).tolist()
            rows.append(row)
            previous=delta
        tables[name] = rows
    # L1-S image E mistakenly recapturing the evolved bin would change the
    # incoming magnetic supply of each first half-step by this amount / W0.
    fraction4 = rate * duration / 8
    return dict(status='candidate for review',start_time_s=start,duration_s=duration,
                start_probabilities=y0[:-1].tolist(),start_omega=y0[-1],
                exact_final_omega_stopped=obs(final).tolist(),
                independent_DOP853_minus_Radau=(obs(check)-obs(final)).tolist(),
                L1S_four_step_inflow_error_over_W0=fraction4*(y0[-1]/4-1),
                tables=tables,source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in [physical,Path(__file__),Path(ref.__file__),
                              Path(__file__).with_name('freeze_a5_continuum_chronology.py')]})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    result=derive()
    with args.output.open('x') as stream:
        json.dump(result,stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write('\n')
