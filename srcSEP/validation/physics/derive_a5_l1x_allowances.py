#!/usr/bin/env python3
"""Pre-score absolute roundoff envelopes for the eight L1-X operator calls.

Each bound is in the unit of its named output. Start from the independent
reviewed ray/particle history. No value from a chronology run is used.
The local sums below use absolute operands, including both sides of a
cancelling pressure total. The allocation applies only to this SI deck.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import a5_material_deck_encoding as wire

HISTORY_SHA='6190170dcb07a9112b4a57fe72e94f091385a23714a799bb5d15a24de9b1e9d8'
LIBM_SHA='3ba0ee44c41ae35edaf2799576aff3358b8bd333f44f2c2d1da961313c878665'
HERE=Path(__file__).resolve().parent


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def derive(history,libm):
    if digest(history)!=HISTORY_SHA or digest(libm)!=LIBM_SHA:
        raise ValueError("L1-X allowance inputs are not the independently reviewed history/host libm enclosure")
    root=json.loads(history.read_text())
    if json.loads(libm.read_text())['history_sha256']!=HISTORY_SHA: raise ValueError('misbound L1-X libm')
    d=root['deck']; edges=d['k_edges_per_m']; vol=d['volume_m3'];a=d['strain0_per_s']
    wire.require_grid(d['grid'],edges);wire.require_intervals(d['horizon_s'],a,root['steps'])
    u=2**-53;uld=2**-64
    g=lambda m:m*u/(1-m*u)
    # The source is represented in SI. For each deterministic core call,
    # the two explicit-midpoint half steps carry (ln p, mu), hence the
    # scale 1+|ln p| in the arithmetic budget. The infinity-norm of the
    # Jacobian of (d ln p/dt,dmu/dt) is <=3|a| on |mu|<=1 (§2.6).
    # Noise in the smooth material state is amplified by exp(3|a_mid|dt).
    relphase=0
    previous=list(d['parallel_perpendicular_kg_m_s'])
    last_bins={b:[d['plus_minus_J'][i]/4]*4 for i,b in enumerate(('1','-1'))}
    errors={b:[0.]*4 for b in last_bins}
    allrows=[]
    for n,r in enumerate(root['steps']):
        t,stop=r['interval_s']; dt=stop-t;strain=r['log_stretch']; f=d['alfven0_m_s']*dt/d['length_m']
        p=math.hypot(*previous);mu=previous[0]/p
        if abs(mu)>.8 or not (0<f<1):raise ValueError("L1-X smooth phase/convex donor domain violated")
        # <=64 elementary operations per two midpoint updates including
        # both encodings, their input log and output exp. A factor four
        # covers the inverse mapping and the products/differences at
        # |mu|<=0.8, where |d sqrt(1-mu²)/dmu|<=4/3.
        relphase=math.exp(3*abs(a/(1+a*(t+dt/2)))*dt)*(relphase+4*g(64)*(1+abs(math.log(p))))
        pscale=max(p,math.hypot(*r['material_momenta_kg_m_s']))
        bound=dict(material_momentum_abs_kg_m_s=2*pscale*relphase,branches={})
        # At a cap with reference coordinate X, swept volume is
        # A0 X integral(a/(1+at))dt. The GL4 error uses |f^(8)| <=
        # 8! |a|^9 / min(1+at)^9; rounding of the affine/cofactor and
        # four positive quadrature terms takes fewer than 64 operations.
        rem=dt**9*math.factorial(4)**4/(9*math.factorial(8)**3)*math.factorial(8)*abs(a)**9/min(1+a*t,1+a*stop)**9
        sweeps=r['sweeps_m3']
        sweep_bounds=[vol*x*rem+g(64)*abs(y) for x,y in zip((1,2,1),sweeps)]
        bound['sweeps_m3']=sweep_bounds
        for ib,b in enumerate(('1','-1')):
            ref=r['branches'][b]; old=last_bins[b];old_err=errors[b]
            res=d['plus_minus_J'][ib]/4
            face_bounds=[]
            for j,sweep in enumerate(sweeps):
                # Each cap uses its incoming reservoir or its outgoing
                # interior donor. Side-wall pressure uses the interior.
                external=(j==0 and b=='1') or (j==1 and b=='-1')
                fb=[]
                for k in range(4):
                    w=res if external else old[k];dw=0 if external else old_err[k]
                    # Stored rho_W=W/V, affine volume and a final product
                    # each round. Keep the sweep's independent uncertainty.
                    fb.append((abs(sweep)*dw+(w+dw)*(sweep_bounds[j]+g(8)*abs(sweep)))/vol)
                face_bounds.append(fb)
            adv=ref['after_advection_J']
            # One binary64 density, flux and advected-store round, including
            # generation of f=A*vA*dt/V and the two long-double sums. The
            # donor is convex, so inherited uncertainty contracts by 1-f.
            de=[(1-f)*old_err[k]+g(16)*(abs(old[k])*(1+f)+f*res) for k in range(4)]
            ne=[]
            with mp.workprec(256):
                e=list(map(mp.mpf,edges));scale=mp.exp(mp.mpf(strain))
                for j in range(4):
                    inherited=0
                    for k in range(4):
                        frac=max(0,min(e[k+1],scale*e[j+1])-max(e[k],scale*e[j]))/(e[k+1]-e[k])
                        inherited+=float(frac)*de[k]
                    # A shared rounded preimage can move by <2 x87 ulps
                    # on this deck (separate enclosure), on each side. Bound
                    # the moved energy by the largest neighboring density.
                    density=max(w/(right-left) for w,left,right in zip(adv,edges,edges[1:]))
                    edge_err=4*uld*float(scale)*(edges[j]+edges[j+1])*density
                    ne.append(inherited+edge_err+g(16)*abs(ref['after_remap_J'][j]))
            escape_frac=math.expm1(strain)*edges[0]/(edges[1]-edges[0])
            esc=escape_frac*de[0]+g(16)*abs(ref['escape_lower_J'])+4*uld*edges[0]*adv[0]/(edges[1]-edges[0])
            fbtotal=[sum(row)+g(4)*sum(abs(x) for x in pres) for row,pres in zip(face_bounds,ref['pressure_lower_upper_side_J'])]
            # Staged totals add <=9 pressure terms and subtract two fields
            # for the mechanical receipt and the independent cap-sum check.
            absolute=sum(abs(x) for group in ref['pressure_lower_upper_side_J'] for x in group)
            bound['branches'][b]=dict(remap_J=ne.copy(),escape_lower_J=esc,cap_pressure_J=face_bounds[:2],
                  side_pressure_J=fbtotal[2],cap_sum_J=sum(fbtotal[:2])+g(11)*absolute,
                  all_pressure_J=sum(fbtotal)+g(11)*absolute)
            if n==0 and b=='1':
                pay=r['forced']['debit_magnetic_J'];k=r['forced']['bin_increasing_k']
                # ΔW=−w Γ v_A p' h/2 at fixed wave-frame momentum magnitude.
                # The chart's linear boost has norm <=Γ(1+v_A/c)<1.002,
                # and p/p' is <2 on this particular shell and branch.
                dp=4*relphase*abs(pay)+g(32)*abs(pay)+2*u*(abs(ref['after_remap_J'][k])+abs(pay))
                bound['forced_debit_J']=dp;ne[k]+=dp
            bound['branches'][b]['end_bins_J']=ne.copy()
            errors[b]=ne;last_bins[b]=r['end_bins_J'][b]
        if n==0:
            # The one smooth mark maps z to z+h and back. On this shell
            # |z|,|z+h|<0.8; the normalized forward/back polar transforms
            # and both boosts amplify state error by less than eight.
            relphase=8*(relphase+g(32))
        previous=r['final_momenta_kg_m_s']
        bound['final_momentum_abs_kg_m_s']=2*math.hypot(*previous)*relphase
        allrows.append(bound)
    return dict(schema=1,status='candidate numerical allowances for review',history_sha256=HISTORY_SHA,
                libm_sha256=LIBM_SHA,source_sha256=digest(Path(__file__)),steps=allrows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('history','libm','output'):parser.add_argument(name,type=Path)
    args=parser.parse_args()
    with args.output.open('x') as stream:
        json.dump(derive(args.history,args.libm),stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write('\n')
