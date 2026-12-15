#!/usr/bin/env python3
"""Conditional B1.3 compact sparse equivalence for divergence-constrained S.

The unrestricted solve retains the full electric mass and sparse curl.
Scale vector coefficients by sqrt(D) and leave scalar coefficients in
their physical basis. Both arms enforce the same all-interior-leaf
mean-divergence constraints. A relaxed constraint can change both the
discrete dispersion relation and the particle response.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg as la, sparse
from scipy.sparse.linalg import LinearOperator, cg, splu

from p3_b1_dynamics import Advance, Forms, FOUR_PI, STEPS, source_paths
from p3_b1_forms import GEOMETRIES, TOL
from p3_enriched_nodal import Mesh


def factor_constraints(forms, t):
    """Reveal dependent rows for solve setup. Retain them in certification."""
    h = forms.div/forms.root
    _,r,pivot = la.qr(h.T,mode="economic",pivoting=True)
    cutoff=np.abs(np.diag(r))
    rank=len(forms.root)-t.shape[1]
    independent=int(np.count_nonzero(cutoff>cutoff[0]*1e-11))
    if independent != rank:
        raise ValueError("inconsistent divergence row rank")
    hall = sparse.csr_matrix(h)
    q=hall[pivot[:rank]]
    # Cholesky on the independent constraint Gram. Its sparsity and
    # setup cost are part of the implementation comparison. Recomputing
    # a variable-accuracy inner solution would change the outer action.
    chol=la.cho_factor((q@q.T).toarray())
    zeros=sparse.csr_matrix((rank,len(forms.k)))
    hfull=sparse.hstack((q,zeros),format="csr")

    def project(v):
        return v-hfull.T@la.cho_solve(chol,hfull@v)

    return hall,hfull,project


def check(adv, forms, geometry, dt):
    q,h,project=factor_constraints(forms,adv.t)
    d=np.r_[1/forms.root,np.ones(len(forms.k))]
    nc=len(forms.root)
    mass=sparse.csr_matrix(forms.reference*d*d[:,None])
    curl=sparse.hstack((sparse.csr_matrix(forms.reference_c/forms.root),
                        sparse.csr_matrix((len(adv.c),len(forms.k)))),format="csr")
    s=dt/2
    a=mass+s*s*(curl.T@curl)
    n=a.shape[0]
    lu=splu(sparse.bmat([[a,h.T],[h,None]],format="csc"))
    system=LinearOperator(a.shape,matvec=lambda v:project(a@project(v))+v-project(v))
    diagonal=a.diagonal()
    preconditioner=LinearOperator(a.shape,matvec=lambda v:project(project(v)/diagonal)+v-project(v))
    # Probe symmetry and idempotence separately from realization of a
    # compatible field update. The signature is fully deterministic.
    i=np.arange(n)
    u=np.sin(i+1.)
    v=np.cos(3.*i+.5)
    measurement=dict(idempotence=la.norm(project(project(u))-project(u))/la.norm(u),
                     projection_symmetry=abs(u@project(v)-v@project(u))/(la.norm(u)*la.norm(v)),
                     constraint_projection=la.norm(q@project(u)[:nc])/(sparse.linalg.norm(q)*la.norm(u)))
    worst={mode:dict(midpoint=0.,constraint=0.,true_residual=0.,columns=0) for mode in ("multiplier","projected")}
    scale=sparse.linalg.norm(q)
    for start,finish in source_paths(geometry).values():
        u_load,g_load=forms.mesh.path(start,finish)
        vector=u_load[forms.mesh.wind_free]
        scalar=g_load[forms.mesh.free_s]
        for sign in (1.,-1.):
            v=(FOUR_PI*sign*vector)[:,None]
            g=(FOUR_PI*sign*scalar)[:,None]
            e,b,metrics=adv.step_series(dt,np.zeros((adv.t.shape[1],1)),np.zeros((len(g),1)),
                                         np.zeros((len(adv.c),1)),adv.t.T@v,g,np.r_[1.,np.zeros(8)])
            scaled=np.vstack((forms.root[:,None]*(adv.t@e[:adv.t.shape[1]]),e[adv.t.shape[1]:]))
            impulse=np.r_[v[:,0]/forms.root,g[:,0]]
            for step in range(9):
                target=.5*(scaled[:,step]+scaled[:,step+1])
                rhs=mass@scaled[:,step]+s*curl.T@b[:,step]-(.5*impulse if step==0 else 0.)
                answer=lu.solve(np.r_[rhs,np.zeros(h.shape[0])])[:n]
                calls=[0]

                def counted(_):
                    calls[0]+=1

                # Tight iteration target supports the independent field
                # residual and solution checks. Exhaustion is recorded
                # as a candidate FAIL. The trial uses the same cap as R.
                candidate,flag=cg(system,project(rhs),M=preconditioner,tol=1e-13,atol=0.,
                                  maxiter=1024,callback=counted)
                candidate=project(candidate)
                for mode,solution,columns in (("multiplier",answer,0),("projected",candidate,calls[0])):
                    item=worst[mode]
                    error=solution-target
                    norm=np.sqrt(target@(mass@target))
                    item["midpoint"]=max(item["midpoint"],np.sqrt(error@(mass@error))/norm)
                    item["constraint"]=max(item["constraint"],la.norm(q@solution[:nc])/(scale*la.norm(solution)))
                    item["true_residual"]=max(item["true_residual"],
                                               la.norm(project(a@solution-rhs))/la.norm(project(rhs)))
                    item["columns"]=max(item["columns"],columns)
                if flag:
                    worst["projected"]["iteration_status"]=flag
    passed=(max(measurement.values())<=TOL and all(max(
            row["constraint"],row["midpoint"],row["true_residual"])<=TOL and
            row.get("iteration_status",0)==0 for row in worst.values()))
    return dict(dt=dt,status="PASS" if passed else "FAIL",constraint_rank=h.shape[0],
                dropped_rows=q.shape[0]-h.shape[0],checks=measurement,
                sparse_nonzeros=a.nnz,saddle_nonzeros=lu.nnz,arms=worst)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet",type=Path)
    parser.add_argument("geometry",choices=GEOMETRIES)
    args=parser.parse_args()
    state=json.loads((args.packet/"result.json").read_text())
    if state["fields"][args.geometry]["S"]["local_status"]!="PASS":
        print(json.dumps(dict(status="SKIPPED",reason="local field-space or force gate"),indent=2))
    else:
        report={}
        for n in (4,8):
            mesh=Mesh(args.packet/"exports"/f"{args.geometry}-{n}.tsv",n)
            forms=Forms(mesh)
            advance=Advance(forms,forms.vector_coordinates("S"))
            report[n]=[check(advance,forms,args.geometry,dt) for dt in STEPS]
        print(json.dumps(report,indent=2,allow_nan=False))
