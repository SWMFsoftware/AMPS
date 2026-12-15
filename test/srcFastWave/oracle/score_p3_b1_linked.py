#!/usr/bin/env python3
"""Certify the prescribed B1 pulse from actual AMPS field coefficients.

The exporter provides the chart and trace. The Python oracle independently
integrates the full Gram and reproduces the impulse using the specified
endpoints. The returned E contains the scaled vector and scalar-gradient
coefficients. B is the volume-scaled leaf field. Use the physical electric
Gram in every error and independently evaluate work and held charge.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import linalg as la

from p3_b1_dynamics import Advance, Forms, FOUR_PI, source_paths
from p3_b1_forms import TOL
from p3_enriched_nodal import Mesh

EXPECTED_BACKGROUND = np.array([.125, -.0625, .03125])


def read_run(path):
    header, record = {}, {}
    for line in (path/"b1-history.tsv").read_text().splitlines():
        key,*data=line.split()
        if key=="META":
            if header:
                raise ValueError("duplicate META receipt")
            method, ranks, dt, nv, constraint, sign, fault = data
            header=dict(method=method,ranks=int(ranks),dt=float(dt),nv=int(nv),
                        rank=int(constraint),sign=float(sign),fault=fault)
        else:
            a=np.array([float(v) for v in data])
            if not np.all(np.isfinite(a)):
                raise ValueError(f"nonfinite B1 receipt {key}")
            record.setdefault(key,[]).append(a)
    for key in ("PATH","Q","I","LIFT"):
        if len(record.get(key,[]))!=1:
            raise ValueError(f"missing or duplicated {key}")
        record[key]=record[key][0]
    for key in ("E","B","STEP"):
        if len(record.get(key,[]))!=9:
            raise ValueError(f"incomplete B1 history {key}")
        record[key]=np.array(record[key]).T
    if not np.array_equal(record["STEP"][0],np.arange(1,10)):
        raise ValueError("B1 step labels")
    return header,record


def chart_check(mesh, geometry):
    """Test shape of the actual AMPS region directly in physical units."""
    x = mesh.lower+mesh.h[:,None]/2
    fine=np.all(abs(x)<8,axis=1) if geometry=="central" else np.zeros(mesh.nc,bool)
    if not np.array_equal(mesh.h,np.where(fine,2,4)):
        raise ValueError("wrong actual refinement geometry")
    if mesh.nc!=(960 if geometry=="central" else 512) or np.sum(mesh.v)!=32**3:
        raise ValueError("invalid mesh census")


def score(run,case,cache):
    header,r=read_run(run)
    for key in ("method","ranks","dt","sign","fault"):
        if header[key]!=case[key]:
            raise ValueError(f"effective {key} disagrees with requested case")
    geometry=case["geometry"]
    chart=run/"b1-chart.tsv"
    identity=hashlib.sha256(chart.read_bytes()).hexdigest()
    if identity not in cache:
        mesh=Mesh(chart,8)
        chart_check(mesh,geometry)
        form=Forms(mesh)
        advance=Advance(form,form.vector_coordinates("S"))
        cache[identity]=(mesh,form,advance)
    mesh,form,adv=cache[identity]
    nc=len(form.root)
    nv=adv.t.shape[1]
    ng=len(form.k)
    if header["nv"]!=nc or header["rank"]!=nc-nv:
        raise ValueError("linked divergence rank does not match independent QR")
    a,z=source_paths(geometry)[{"face":"interface-face","edge":"interface-edge","entry":"wall-entry"}[case["path"]]]
    if not np.array_equal(r["PATH"],np.r_[a,z]):
        raise ValueError("incorrect effective trajectory")
    vec,grad=mesh.path(a,z)
    sign=header["sign"]
    integrated_v=FOUR_PI*sign*vec[mesh.wind_free]
    integrated_g=FOUR_PI*sign*grad[mesh.free_s]
    exact_q=sign*(mesh.evaluate(mesh.leaf(z),z)[0]-mesh.evaluate(mesh.leaf(a),a)[0])
    pulse=np.r_[integrated_v/form.root,integrated_g]
    target_e,target_b,_=adv.step_series(header["dt"],np.zeros((nv,1)),np.zeros((ng,1)),
                                      np.zeros((3*mesh.nc,1)),adv.t.T@integrated_v[:,None],
                                      integrated_g[:,None],np.r_[1.,np.zeros(8)])
    # Compare in physical coefficient coordinates. The Q1 vector basis
    # restricted by ker(H) and the scalar derivatives are both needed
    # for E; their independent full Gram includes the cross terms.
    expected=np.vstack((adv.t@target_e[:nv,1:],target_e[nv:,1:]))
    observed=np.vstack((r["E"][:nc]/form.root[:,None],r["E"][nc:]))
    target_b=target_b[:,1:]
    gram=form.reference
    c=np.column_stack((form.reference_c,np.zeros((3*mesh.nc,ng))))
    squared=lambda e,b: np.sum(e*(gram@e),axis=0)+np.sum(b*b,axis=0)
    target_scale=np.sqrt(np.max(squared(expected,target_b)))
    relative=np.sqrt(np.maximum(0,squared(observed-expected,r["B"]-target_b)))/target_scale
    prev_e=np.column_stack((np.zeros(observed.shape[0]),observed[:,:-1]))
    prev_b=np.column_stack((np.zeros(r["B"].shape[0]),r["B"][:,:-1]))
    middle_e=.5*(prev_e+observed)
    middle_b=.5*(prev_b+r["B"])
    dt=header["dt"]
    applied=np.zeros_like(observed)
    applied[:,0]=np.r_[integrated_v,integrated_g]
    faraday=r["B"]-prev_b+dt*c@middle_e
    ampere=gram@(observed-prev_e)-dt*c.T@middle_b+applied
    embedding=la.block_diag(adv.t,np.eye(ng))
    gram_factor=la.cholesky(embedding.T@gram@embedding,lower=True)

    def dual(f):
        return la.norm(la.solve_triangular(gram_factor,embedding.T@f,lower=True),axis=0)

    rhs=gram@prev_e+.5*dt*c.T@prev_b-.5*applied
    scales=dual(rhs)
    scales=np.where(scales>0,scales,np.max(dual(applied)))
    work=squared(observed,r["B"])-squared(prev_e,prev_b)+2*np.sum(middle_e*applied,axis=0)
    charge=-(gram@observed)[nc:]/FOUR_PI
    q_free=exact_q[mesh.free_s,None]
    projection_error=form.div@observed[:nc]
    norm=lambda x: float(np.linalg.norm(x))
    receipt=dict(field=float(np.max(relative)),ampere=float(np.max(.5*dual(ampere)/scales)),
                 faraday=float(np.max(la.norm(faraday,axis=0))/target_scale),
                 work=float(np.max(abs(work))/target_scale**2),
                 held=float(np.max(la.norm(charge-q_free,axis=0))/norm(q_free)),
                 constraint=float(np.max(la.norm(projection_error,axis=0))/
                                  (la.norm(form.div)*np.max(la.norm(expected[:nc],axis=0)))),
                 impulse=norm(r["I"]-pulse)/norm(pulse),
                 full_charge=norm(r["Q"]-exact_q)/norm(exact_q),
                 wall_inventory=float(abs(np.sum(r["Q"]))),
                 lift=norm(r["LIFT"]+mesh.xyz@EXPECTED_BACKGROUND)/norm(mesh.xyz@EXPECTED_BACKGROUND),
                 solver=float(np.max(r["STEP"][2])))
    # Faults must specifically trip an independent check in their own
    # observable. For example the wrong solve for a missing current can
    # still certify its altered RHS when checked inside the backend.
    detector={"lift":"lift","impulse":"impulse","hanging":"impulse","cross":"ampere"}
    score_pass=max(receipt.values())<=TOL if case["fault"]=="none" else receipt[detector[case["fault"]]]>100*TOL
    return dict(status="PASS" if score_pass else "FAIL",case=case,checks=receipt,
                columns=int(np.max(r["STEP"][1])),chart_sha256=identity)


def campaign(root):
    cases=json.loads((root/"cases.json").read_text())
    cache={}
    result={}
    for name,case in cases.items():
        run=root/"runs"/name
        if not (run/"status").is_file() or (run/"status").read_text().strip()!="0":
            result[name]=dict(status="ERROR",case=case,reason="MPI launch or runtime failed")
            continue
        try:
            result[name]=score(run,case,cache)
        except (ValueError,OSError,IndexError,KeyError,ArithmeticError,la.LinAlgError) as exc:
            result[name]=dict(status="ERROR",case=case,reason=str(exc))
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign",type=Path)
    args=parser.parse_args()
    print(json.dumps(campaign(args.campaign),indent=2,allow_nan=False))
