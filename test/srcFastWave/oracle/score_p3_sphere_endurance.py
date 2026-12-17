#!/usr/bin/env python3
"""Reapply the S-D charge, energy, and source-free Maxwell identities.

Use independent quadrature on the linked leaf chart. A full long-step
trajectory is streamed in chunks to bound scorer memory. The absolute
roundoff allowance is accumulated using machine precision and the observed
arithmetic scale, separate from the signed residual work.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy import linalg as la, sparse

from p3_b1_dynamics import Forms
from p3_enriched_nodal import Mesh
from p3_sphere_ab import CHARGE_TOL, reference, check_geometry
from p3_sphere_static import FOUR_PI


def records(path):
    with path.open() as file:
        meta=next(file).split()
        state={}
        for line in file:
            key,_,data=line.partition(" ")
            if key=="HIT":
                continue
            state[key]=np.fromstring(data,sep=" ")
            if key=="B":
                yield meta,state
                state={}


def audit(run,quiet):
    method,chart,ranks,dt,extent=run.name.split("-")
    dt,ranks=float(dt),int(ranks)
    flight=round(.25/dt)
    total=flight+quiet
    if int(extent)!=quiet:
        raise ValueError("run name and quiet count differ")
    mesh=Mesh(run/"b1-chart.tsv",8)
    check_geometry(mesh,chart)
    forms=Forms(mesh)
    count=len(forms.root)
    mass=sparse.csr_matrix(forms.reference)
    charge=mass[count:,:]
    curl=sparse.hstack((sparse.csr_matrix(forms.reference_c),
                       sparse.csr_matrix((3*mesh.nc,len(forms.k)))),format="csr")
    _,_,live,body,hits,gross=reference(
        mesh,dict(dt=dt,steps=flight+8,path="cross",source="lab"))
    expected=(live[-1]+body[-1])[mesh.free_s]
    if len(hits)!=1:
        raise ValueError("the endurance fixture requires a resolved contact")
    held=np.r_[np.zeros(count),la.cho_solve(forms.k_factor,-FOUR_PI*expected)]
    scale=None
    max_drift=max_charge=max_bound=max_balance=max_residual=max_residual_work=0.
    absolute_work=accumulated_roundoff=0.
    previous=None
    rows=[]
    eps=np.finfo(float).eps
    for n,(meta,step) in enumerate(records(run/"b1-history.tsv"),start=1):
        if (meta[0],meta[1],int(meta[2]),float(meta[3]))!=("META",method,ranks,dt):
            raise ValueError("field receipt does not match run")
        if int(step["STEP"][0])!=n or not all(np.isfinite(row).all() for row in step.values()):
            raise ValueError("invalid step ordinal or field value")
        if n<flight:
            continue
        if not np.array_equal(step["LIVE"],live[-1]) or not np.allclose(
                step["BODY"],body[-1],rtol=0.,atol=CHARGE_TOL*gross):
            raise ValueError("retained or live inventory changed during the hold")
        if n>flight and np.any(step["I"]):
            raise ValueError("nonzero quiet current")
        e=step["E"].copy()
        e[:count]/=forms.root
        pair=e,step["B"]
        if n==flight:
            guide_energy=float(e@(mass@e)+pair[1]@pair[1])
            diff=e-held
            initial=float(diff@(mass@diff)+pair[1]@pair[1])
            if initial<=1024*eps*guide_energy:
                raise ValueError("unresolved transient energy")
            scale=initial
            previous=pair
            continue
        e0,b0=previous
        rows.append((e,e0,pair[1],b0,step["STEP"][2]))
        previous=pair
        if len(rows)<64 and n<total:
            continue
        e,e0,b,b0=map(np.array,zip(*(row[:4] for row in rows)))
        de,db=e-held,e0-held
        e_energy=np.sum(de*(mass@de.T).T,axis=1)
        energy=e_energy+np.sum(b*b,axis=1)
        prior=np.sum(db*(mass@db.T).T,axis=1)+np.sum(b0*b0,axis=1)
        middle_e=(e+e0)/2
        middle_b=(b+b0)/2
        # Row convention is M Δe = dt C^T b_mid and Δb = -dt C e_mid.
        # Contract the original residuals with the two physical midpoints.
        amp=(mass@(e-e0).T-dt*curl.T@middle_b.T).T
        far=(b-b0)+dt*(curl@middle_e.T).T
        work=2*(np.sum((middle_e-held)*amp,axis=1)+np.sum(middle_b*far,axis=1))
        arithmetic=256*eps*np.maximum(guide_energy,np.maximum(energy,prior))
        independent=abs(energy-prior-work)
        absolute_work+=float(np.sum(abs(work)))
        accumulated_roundoff+=float(np.sum(arithmetic))
        max_balance=max(max_balance,float(np.max(independent/arithmetic)))
        max_drift=max(max_drift,float(np.max(abs(energy-scale))/scale))
        max_residual_work=max(max_residual_work,float(np.max(abs(work))/scale))
        max_bound=max(max_bound,float(np.max(e_energy)/scale))
        max_charge=max(max_charge,float(np.max(abs(-(charge@e.T).T/FOUR_PI-expected))/gross))
        max_residual=max(max_residual,*(row[4] for row in rows))
        rows.clear()
    if n!=total or rows:
        raise ValueError(f"incomplete history {n} of {total}")
    allowance=(absolute_work+accumulated_roundoff)/scale
    passed=(max_drift<=allowance and max_bound<=1+allowance and max_balance<=1.
            and max_charge<=CHARGE_TOL and max_residual<=1e-11)
    return dict(status="PASS" if passed else "FAIL",method=method,chart=chart,
                ranks=ranks,dt=dt,quiet_steps=quiet,initial_transient_energy_gaussian=scale/(2*FOUR_PI),
                max_transient_energy_drift=max_drift,max_electric_energy_fraction=max_bound,
                residual_work_fraction=absolute_work/scale,max_step_residual_work_fraction=max_residual_work,
                roundoff_allowance_fraction=accumulated_roundoff/scale,
                max_energy_balance_over_roundoff=max_balance,
                max_weak_charge_error=max_charge,max_reported_field_residual=max_residual)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("run",type=Path)
    parser.add_argument("quiet",type=int)
    args=parser.parse_args()
    result=audit(args.run,args.quiet)
    print(json.dumps(result,indent=2))
    return 0 if result["status"]=="PASS" else 1


if __name__=="__main__":
    sys.exit(main())
