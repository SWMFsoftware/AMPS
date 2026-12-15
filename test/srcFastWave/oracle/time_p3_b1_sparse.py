#!/usr/bin/env python3
"""Paired CPU and RSS measurements for the two compact B1.3 realizations.

Both arms start from the same AMPS chart and unit-charge prescribed path.
Clock setup through the end of nine advances. Recompute true equation,
constraint, charge and work defects outside the timed solve. Probe
foreign CPU activity on the pinned logical CPU with /proc/stat.
"""
import argparse
import json
import os
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, cg, splu

from p3_b1_dynamics import FOUR_PI, STEPS, source_paths
from p3_b1_forms import TOL, fold, tensor_blocks
from p3_enriched_nodal import CORNERS, Mesh


def chart_system(file, n, dt):
    mesh = Mesh(file, n)
    trace = mesh.trace[:, mesh.free_s]
    root = np.sqrt(mesh.d[mesh.wind_free])
    mass, stiffness, mixed = tensor_blocks()
    m = sparse.kron(fold(trace, mass, mesh.v), sparse.eye(3)).tocsr()
    k = fold(trace, stiffness, mesh.h)
    # Q1 vector/scalar cross blocks share the same leaf trace. Scattering
    # the two fields independently would omit the longitudinal response.
    q = [fold(trace, loc, mesh.h**2).tocoo() for loc in mixed]
    x = sparse.coo_matrix((np.concatenate([a.data for a in q]),
                           (np.concatenate([3*a.row+d for d,a in enumerate(q)]),
                            np.concatenate([a.col for a in q]))), shape=(len(root), k.shape[0])).tocsr()
    scale = sparse.diags(np.r_[1/root, np.ones(k.shape[0])])
    gram = scale @ sparse.bmat([[m,x],[x.T,k]],format="csr") @ scale
    curl = sparse.hstack((sparse.csr_matrix(mesh.curl[:,mesh.wind_free]/root*
                                            np.repeat(np.sqrt(mesh.v),3)[:,None]),
                          sparse.csr_matrix((3*mesh.nc,k.shape[0]))),format="csr")
    inside = np.all((mesh.lower > -16.) & (mesh.lower+mesh.h[:,None]<16.),axis=1)
    sgn = 2*CORNERS-1
    rows = []
    for d in range(3):
        a = (sparse.kron(sparse.diags(.25/mesh.h),sgn[:,d],format="csr") @ trace)[inside].tocoo()
        rows.append((a.row,a.col*3+d,a.data/root[a.col*3+d]))
    full_h = sparse.coo_matrix((np.concatenate([x[2] for x in rows]),
                               (np.concatenate([x[0] for x in rows]),
                                np.concatenate([x[1] for x in rows]))),
                              shape=(inside.sum(),gram.shape[0])).tocsr()
    _,rr,pivot = linalg.qr(full_h.T.toarray(),mode="economic",pivoting=True)
    diagonal = np.abs(np.diag(rr))
    rank = int(np.count_nonzero(diagonal>diagonal[0]*1e-11))
    if rank!=np.count_nonzero(diagonal>diagonal[0]*1e-9):
        raise ValueError("unresolved constraint rank")
    return mesh,root,gram,curl,full_h,full_h[pivot[:rank]],gram+(dt/2)**2*(curl.T@curl)


def single(packet, geometry, n, dt, mode):
    begun = time.perf_counter()
    mesh,root,m,c,h_all,h,a=chart_system(packet/"exports"/f"{geometry}-{n}.tsv",n,dt)
    rank = h.shape[0]
    calls = {"columns":0,"matrix_actions":0,"projections":0}
    if mode=="multiplier":
        lu=splu(sparse.bmat([[a,h.T],[h,None]],format="csc"))
        factor_size=lu.nnz
        def solve(rhs):
            return lu.solve(np.r_[rhs,np.zeros(rank)])[:a.shape[0]]
    else:
        cholesky=linalg.cho_factor((h@h.T).toarray())
        factor_size=rank*(rank+1)//2
        def project(v):
            calls["projections"]+=1
            return v-h.T@linalg.cho_solve(cholesky,h@v)
        def action(v):
            calls["matrix_actions"]+=1
            pv=project(v)
            return project(a@pv)+v-pv
        diagonal=a.diagonal()
        def precondition(v):
            pv=project(v)
            return project(pv/diagonal)+v-pv
        operator=LinearOperator(a.shape,matvec=action,dtype=float)
        inv=LinearOperator(a.shape,matvec=precondition,dtype=float)
        def counter(_):
            calls["columns"]+=1
        def solve(rhs):
            v,flag=cg(operator,project(rhs),M=inv,tol=1e-13,atol=0.,maxiter=1024,callback=counter)
            if flag:
                raise ArithmeticError(f"projected CG status {flag}")
            return project(v)

    start,finish=source_paths(geometry)["interface-face"]
    vec,grad=mesh.path(start,finish)
    kick=FOUR_PI*np.r_[vec[mesh.wind_free]/root,grad[mesh.free_s]]
    u=np.zeros(m.shape[0])
    b=np.zeros(c.shape[0])
    history=[]
    prepared=time.perf_counter()
    for step in range(9):
        used=kick if step==0 else np.zeros_like(kick)
        rhs=m@u+.5*dt*c.T@b-.5*used
        midpoint=solve(rhs)
        en=2*midpoint-u
        bn=b-dt*c@midpoint
        history.append((u,b,midpoint,en,bn,used,rhs))
        u,b=en,bn
    stopped=time.perf_counter()
    peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Independent original equations, including projected vector rows and
    # scalar Gauss rows. Any reaction in range(H^T) does no admissible work.
    audit_factor=linalg.cho_factor((h@h.T).toarray())
    width=m.shape[0]-len(root)
    energy=lambda e,b: e@(m@e)+b@b
    e_scale=max(energy(item[3],item[4]) for item in history)
    h_norm=sparse.linalg.norm(h_all)
    max_residual=max_constraint=max_held=max_work=0.
    for old,b_old,em,en,bn,used,rhs in history:
        residual=a@em-rhs
        residual-=h.T@linalg.cho_solve(audit_factor,h@residual)
        max_residual=max(max_residual,np.linalg.norm(residual)/np.linalg.norm(rhs))
        max_constraint=max(max_constraint,np.linalg.norm(h_all@em)/(h_norm*np.linalg.norm(em)))
        max_held=max(max_held,np.linalg.norm((m@en)[-width:]+kick[-width:])/np.linalg.norm(kick[-width:]))
        max_work=max(max_work,abs(energy(en,bn)-energy(old,b_old)+2*em@used)/e_scale)
    scores=dict(residual=max_residual,constraint=max_constraint,held=max_held,work=max_work)
    return dict(status="PASS" if max(scores.values())<=TOL else "FAIL",setup_s=prepared-begun,
                nine_steps_s=stopped-prepared,total_s=stopped-begun,rss_kib=peak_rss,
                factor_entries=factor_size,**calls,**scores)


def ticks(cpu):
    with open("/proc/stat") as src:
        for row in src:
            fields = row.split()
            if fields[0]==f"cpu{cpu}":
                changed = [int(x) for x in fields[1:9]]
                return sum(changed),sum(changed)-changed[3]-changed[4]
    raise ValueError("CPU is absent from /proc/stat")


def campaign(packet,cpu):
    program=str(Path(__file__).resolve())
    result={}
    for geometry in ("uniform","central"):
        for n in (4,8):
            for dt in STEPS:
                pairs=[]
                for rep in range(5):
                    order=("multiplier","projected") if rep%2==0 else ("projected","multiplier")
                    measurement={}
                    for arm in order:
                        begin=ticks(cpu)
                        result_process=subprocess.run(["taskset","-c",str(cpu),sys.executable,"-B",program,
                                                       str(packet),"--single",geometry,str(n),str(dt),arm],
                                                      check=True,capture_output=True,text=True)
                        end=ticks(cpu)
                        receipt=json.loads(result_process.stdout)
                        receipt["cpu_ticks"]=end[0]-begin[0]
                        receipt["busy_ticks"]=end[1]-begin[1]
                        receipt["foreign_fraction"]=max(0.,receipt["busy_ticks"]/
                            os.sysconf("SC_CLK_TCK")-receipt.pop("child_cpu_s"))/max(1e-9,receipt["cpu_ticks"]/
                            os.sysconf("SC_CLK_TCK"))
                        measurement[arm]=receipt
                    pairs.append(dict(order=order,measure=measurement))
                valid=[p for p in pairs if all(x["foreign_fraction"]<.02 and x["status"]=="PASS"
                                               for x in p["measure"].values())]
                ratios=lambda pair: pair["measure"]["projected"]["total_s"]/pair["measure"]["multiplier"]["total_s"]
                all_ratios=[ratios(p) for p in pairs]
                good=[ratios(p) for p in valid]
                order_ratios=[statistics.median([ratios(p) for p in valid if p["order"][0]==arm])
                              for arm in ("multiplier","projected")
                              if any(p["order"][0]==arm for p in valid)]
                winner=None
                if len(valid)==5 and len(order_ratios)==2:
                    if statistics.median(good)<=.9 and max(order_ratios)<1:
                        winner="projected"
                    elif statistics.median(good)>=1/.9 and min(order_ratios)>1:
                        winner="multiplier"
                result[f"{geometry}-{n}-{dt}"]=dict(
                    pairs=pairs,valid=len(valid),diagnostic_ratio=statistics.median(all_ratios),
                    status="FAIL" if any(x["status"]=="FAIL" for p in pairs for x in p["measure"].values())
                    else "PASS" if winner else "SKIPPED",winner=winner)
                print(geometry,n,dt,result[f"{geometry}-{n}-{dt}"]["status"],len(valid),flush=True,file=sys.stderr)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet",type=Path)
    parser.add_argument("--single",nargs=4)
    parser.add_argument("--cpu",type=int)
    args=parser.parse_args()
    if args.single:
        g,n,dt,arm=args.single
        report=single(args.packet,g,int(n),float(dt),arm)
        report["child_cpu_s"]=time.process_time()
    else:
        if args.cpu is None:
            raise ValueError("select one reserved CPU")
        report=campaign(args.packet,args.cpu)
    print(json.dumps(report,indent=2,allow_nan=False))
