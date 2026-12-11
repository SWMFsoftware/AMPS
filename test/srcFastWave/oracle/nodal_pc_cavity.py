"""Four-step linear cold cavity reference, PEC box with normal E free.

Positions are in [0,16]^3. Geometry is supplied by the bounded exporter in
ticks about its centre; the independent reference reconstructs and checks
the constrained rows before using them. Q1 shape products are integrated
at the two Gauss points per axis. A constant guide and equilibrium sites
give one sparse LU factorization for all four steps and both launch signs.
"""
import argparse
import json
from pathlib import Path
import time
import nodal_preconditioners as study

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu

from nodal_preconditioners import BITS, independent_geometry, free_indices, read_rows


def reference(path, cycle_dir=None, sphere_cycles=False):
    nodes,vol,leaves,p,curl,_=read_rows(path)
    tick=.5
    extent=16
    # Export uses [-16,16]; the cavity is half that linear size. Integrated
    # volumes scale by 1/8, and differential curl scales by 2.
    vol=vol/8
    curl=curl*2
    h=independent_geometry(nodes,leaves,p,curl,vol,tick)
    ids=free_indices(nodes,extent)
    c=curl[:,ids]
    vb=np.repeat(h**3,3)
    volume=np.repeat(vol,3)[ids]
    moment=np.prod(np.where(BITS[:,None,:]==BITS,1/3,1/6),axis=2)
    gram=p.T@sp.kron(sp.diags(h**3),moment)@p
    # For each species the integrated old velocity moment U=H^T W v
    # evolves exactly as U'=2 R(U + s q/m H^T W H E_mid) - U.
    # No particle path from the linked run is used in the linear oracle.
    dt=.125
    s=dt/2
    guide=.08
    density=6.25*.04/(4*np.pi)
    loads=[(-1.,.04),(1.,1.)]
    operators=[]
    a=sp.diags(volume)+s*s*c.T@sp.diags(vb)@c
    for q,m in loads:
        t=s*q*guide/m
        rot=np.array([[1,t,0],[-t,1,0],[0,0,1+t*t]])/(1+t*t)
        rfull=sp.kron(sp.eye(len(nodes)),rot,format="csr")
        response=sp.kron(density*gram,rot,format="csr")[:,ids]* (s*q/m)
        operators.append((q,rfull,response))
        a+=4*np.pi*s*q*response[ids]
    if cycle_dir:
        # Compact fixed hierarchy for the verification driver. Factor once
        # on the free parent nodes. Both arms use identical physics, coarse
        # space and quadrature. Include the symmetric Hall-free plasma
        # tensor in Aref while keeping the skew term in the linked GMRES.
        cycle_dir.mkdir(parents=True,exist_ok=True)
        ar=((a+a.T)*.5).tocsr()
        if sphere_cycles:
            # Build a separate positive surrogate from the sphere launch's
            # actual prescribed per-leaf population. Retain every field
            # master, including the plasma gather across the body surface.
            # Each species has the same initial loading and incoming weight.
            lower=tick*leaves[:,:3]+8
            centre=np.array([8.125,7.875,4.125])
            radius=1.0625
            sites=lower[:,None,:]+h[:,None,None]*(.5+(2*BITS-1)/np.sqrt(12))
            kept=np.linalg.norm(sites-centre,axis=2)>radius
            populations=density*h**3*kept.sum(axis=1)/8
            hit=centre+[0,0,radius+1/64]
            owner=np.all((lower<=hit)&(hit<lower+h[:,None]),axis=1)
            if owner.sum()!=1:
                raise ValueError("ambiguous incoming-marker owner")
            populations[owner]+=density/64
            m=p.T@sp.kron(sp.diags(populations),moment)@p
            ar=sp.diags(volume)+s*s*c.T@sp.diags(vb)@c
            for charge,mass in loads:
                t=s*charge*guide/mass
                tensor=4*np.pi*(s*charge)**2/mass*np.diag([1/(1+t*t),1/(1+t*t),1.])
                ar+=sp.kron(m,tensor,format="csr")[ids][:,ids]
            ar=ar.tocsr()
        prolong,blocks,stars=study.hierarchy(nodes,p,ids,extent)
        coarse=splu((prolong.T@ar@prolong).tocsc())
        def write_matrix(f,mat):
            mat=mat.tocsr()
            mat.sort_indices()
            np.array([*mat.shape,mat.nnz],dtype="=i4").tofile(f)
            mat.indptr.astype("=i4").tofile(f)
            mat.indices.astype("=i4").tofile(f)
            mat.data.astype("=f8").tofile(f)
        for arm,groups in [("C-point",blocks),("C-patch",stars)]:
            sm=study.additive(ar,groups)
            omega=study.stable_relaxation(sm,ar)
            action=study.gcycle(ar,sm,omega,prolong,coarse)
            trial=np.random.default_rng(12173).normal(size=len(ids))
            with (cycle_dir/(arm+".bin")).open("wb") as f:
                np.array([2602 if sphere_cycles else 2601,arm=="C-patch",len(nodes),len(ids),prolong.shape[1]],dtype="=i4").tofile(f)
                np.array([dt,guide,density,omega],dtype="=f8").tofile(f)
                # Exporter is centred on zero with tick 1/2. AMPS enumerates
                # [0,16]^3 in ticks of 1/4. The lexicographic order agrees.
                ((nodes+extent)*2).astype("=i4").tofile(f)
                ids.astype("=i4").tofile(f)
                for mat in (ar,sm,prolong,coarse.L,coarse.U):
                    write_matrix(f,mat)
                coarse.perm_r.astype("=i4").tofile(f)
                coarse.perm_c.astype("=i4").tofile(f)
                trial.tofile(f)
                action(trial).tofile(f)
    start=time.perf_counter()
    solve=splu(a.tocsc())
    elapsed=time.perf_counter()-start
    x=tick*nodes+8
    e=np.zeros(3*len(nodes))
    e[1::3]=np.sin(np.pi*x[:,0]/16)*np.sin(np.pi*x[:,2]/16)
    e=e[ids]
    b=np.zeros(len(vb))
    u=[np.zeros(3*len(nodes)) for _ in loads]
    full=np.zeros(3*len(nodes))
    full[ids]=e
    es=[full.copy()]
    bs=[b.copy()]
    ms=[]
    largest=0.
    for _ in range(4):
        j0=sum(q*(r@v)[ids] for v,(q,r,_) in zip(u,operators))
        f=volume*e+s*c.T@(vb*b)-4*np.pi*s*j0
        mid=solve.solve(f)
        res=f.astype(np.longdouble)-a.astype(np.longdouble)@mid.astype(np.longdouble)
        largest=max(largest,float(np.linalg.norm(res/np.sqrt(volume))/np.linalg.norm(f/np.sqrt(volume))))
        for i,(_,r,k) in enumerate(operators):
            u[i]=2*(r@u[i]+k@mid)-u[i]
        e,b=2*mid-e,b-dt*c@mid
        full[ids]=mid
        ms.append(full.copy())
        full[ids]=e
        es.append(full.copy())
        bs.append(b.copy())
    return dict(nodes=x,leaves=tick*leaves[:,:3]+8,e=np.array(es),b=np.array(bs),mid=np.array(ms)),dict(
        dofs=len(ids),cells=len(h),particles=16*len(h),peak_weighted_residual=largest,
        factor_s=elapsed,largest_velocity_moment=float(max(np.max(abs(v)) for v in u)))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("geometry",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--cycles",type=Path,help="export fixed right inverses for this cavity")
    ap.add_argument("--sphere-cycles",action="store_true",help="use initial exterior populations for the cycle only")
    a=ap.parse_args()
    if a.sphere_cycles and not a.cycles:
        ap.error("--sphere-cycles requires --cycles")
    data,stats=reference(a.geometry,a.cycles,a.sphere_cycles)
    np.savez(a.output,**data)
    print(json.dumps(stats,indent=2))
    raise SystemExit(int(stats['peak_weighted_residual']>4.5e-14 or stats['largest_velocity_moment']==0))
