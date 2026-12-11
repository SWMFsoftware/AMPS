"""Replay AMPS pre-solve states after admission by the raw FW_AMR identity.

Use physical leaf IDs, particle positions, weights, individual old B and
the previous E. No Fourier reduction, plane symmetry or linear cold-wave
substitution is made in the replayed Schur matrix. Python sparse storage is
only for this offline counterfactual; linked AMPS applies current by particles.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu

import amr_nodal
import nodal_preconditioners as study

CORNERS = amr_nodal.CORNERS


def admitted(folder,step):
    receipt=json.loads((folder.parent/"receipt.json").read_text())["runs"][folder.name]
    raw=b"".join(line for line in (folder/"fw-amr.jsonl").read_bytes().splitlines(keepends=True)
                 if line.startswith(b"FW_AMR "))
    if receipt["status"]!="PASS" or hashlib.sha256(raw).hexdigest()!=receipt["archive_sha256"]:
        raise ValueError("linked record identity failed")
    data=[]
    for tag in ["fields",*(f"rank{i}" for i in range(4))]:
        path=folder/f"nodal-pc-step{step}-{tag}.f64"
        if hashlib.sha256(path.read_bytes()).hexdigest()!=receipt["snapshots"][path.name]:
            raise ValueError("snapshot identity failed")
        data.append(np.fromfile(path,dtype=np.float64))
    head=data[0][:14]
    _,num,amplitude,dt,tick,cell_count,node_count,*_=head
    nc,nn=int(cell_count),int(node_count)
    if (head[0],num,head[-1])!=(1,step,4) or not np.isfinite(data[0]).all():
        raise ValueError("bad field snapshot")
    arrays=np.split(data[0][14:],np.cumsum([4*nc,3*nn,3*nn,3*nn,3*nc]))
    leaves,nodes=arrays[0].reshape(-1,4),arrays[1].reshape(-1,3)
    species=[]
    for rank,item in enumerate(data[1:]):
        if tuple(item[:6])!=(1,step,rank,4,amplitude,dt) or len(item)!=7+14*int(item[6]):
            raise ValueError("bad owner snapshot")
        species.append(item[7:].reshape(-1,14))
    markers=np.concatenate(species)
    if not np.isfinite(markers).all() or np.any(markers[:,3:5]<=0):
        raise ValueError("invalid mass or population")
    return head,leaves,nodes,*arrays[2:],markers


def geometry(head,leaves,nodes):
    nc,nn=int(head[5]),int(head[6])
    tick=head[4]
    meta=dict(h=tick*4,periods=head[7:10]*tick,cells=nc,fine_cells=True,
              packet=True,packet_patch=(64,128))
    lo,w,p,master=amr_nodal.assembly(meta)
    if not np.array_equal(np.column_stack((lo,w))*2,leaves):
        raise ValueError("unexpected archived leaf traversal")
    indices={tuple(pos):i for i,pos in enumerate(master)}
    p=p[:,[indices[tuple(pos*tick)] for pos in nodes]].tocsr()
    h=w*meta["h"]/2
    deriv=[]
    for d in range(3):
        dc=sp.csr_matrix((np.tile(CORNERS[:,d]*2-1,nc)/np.repeat(4*h,8),
                          (np.repeat(np.arange(nc),8),np.arange(8*nc))))
        deriv.append(dc@p)
    dx,dy,dz=deriv
    # bmat groups components by axis. Reorder into AMPS Cartesian triples.
    curl=sp.bmat([[None,-dz,dy],[dz,None,-dx],[-dy,dx,None]],format="csr")
    curl=curl[np.arange(3*nc).reshape(3,-1).T.ravel()][:,np.arange(3*nn).reshape(3,-1).T.ravel()]
    return p,h,curl


def physical(head,leaves,p,h,curl,v,e,b,rhs,markers,guide):
    dt,tick=head[3:5]
    half=.5*dt
    cell=markers[:,0].astype(int)
    rel=(markers[:,5:8]-tick*leaves[cell,:3])/h[cell,None]
    if rel.min() < -1e-12 or rel.max()>1+1e-12:
        raise ValueError("marker outside captured owner cell")
    hat=np.prod(np.where(CORNERS,rel[:,None,:],1-rel[:,None,:]),axis=2)
    gather=sp.csr_matrix((hat.ravel(),(8*cell[:,None]+np.arange(8)).ravel(),
                           8*np.arange(len(cell)+1)),shape=(len(cell),8*len(h)))@p
    t=half*(markers[:,2]/markers[:,3])[:,None]*markers[:,11:14]
    den=1+np.sum(t*t,axis=1)
    qw=markers[:,2]*markers[:,4]
    speed=markers[:,8:11]
    drift=(speed+np.cross(speed,t)+t*np.sum(t*speed,axis=1)[:,None])/den[:,None]
    j=(gather.T@(qw[:,None]*drift)).ravel()
    guide_vector=np.zeros_like(b)
    guide_vector[2::3]=guide
    vb=np.repeat(h**3,3)
    check=v*e+half*(curl.T@(vb*(b-guide_vector)))-4*np.pi*half*j
    rhs_error=float(np.linalg.norm(check-rhs)/np.linalg.norm(rhs))
    if rhs_error>1e-11:
        raise ValueError(f"independently reconstructed RHS differs: {rhs_error}")
    vacuum=sp.diags(v)+(half**2)*curl.T@sp.diags(vb)@curl
    weight=4*np.pi*half**2*qw*markers[:,2]/markers[:,3]/den
    # A_ij = sum H^T [K (delta_ij+t_i t_j+(unit_j x t)_i)] H.
    # Never drop the physical skew rotation, even if it vanishes on
    # average in an observable. Tiny entries are kept in the replay.
    blocks=[]
    for i in range(3):
        row=[]
        for k in range(3):
            value=weight*((i==k)+t[:,i]*t[:,k]+np.cross(np.eye(3)[k],t)[:,i])
            row.append(gather.T@(sp.diags(value)@gather))
        blocks.append(row)
    plasma=sp.bmat(blocks,format="csr")
    order=np.arange(len(v)).reshape(3,-1).T.ravel()
    return (vacuum+plasma[order][:,order]).tocsr(), vacuum.tocsr(),rhs_error


def reference(head,p,h,vacuum,markers,guide):
    # Freeze the *initial* per-species leaf populations and the axial
    # guide for all six states. Track them independently of later motion.
    gram=np.prod(np.where(CORNERS[:,None,:]==CORNERS,1/3,1/6),axis=2)
    ar=vacuum.copy()
    for spec in np.unique(markers[:,1]):
        m=markers[markers[:,1]==spec]
        q,mass=m[0,2:4]
        if not np.all(m[:,2:4]==[q,mass]):
            raise ValueError("nonconstant species charge or mass")
        pop=np.bincount(m[:,0].astype(int),weights=m[:,4],minlength=len(h))
        scalar=p.T@sp.kron(sp.diags(pop),gram,format="csr")@p
        t=.5*head[3]*q*guide/mass
        ar+=sp.kron(scalar,4*np.pi*(.5*head[3]*q)**2/mass*np.diag([1/(1+t*t),1/(1+t*t),1.]),format="csr")
    return ar


def periodic_parent(head,nodes):
    # Linear parent hats wrap across each periodic seam. Hanging nodes
    # have already been removed from the row basis of this prolongation.
    n=(head[7:10]/4).astype(int)
    coarse=nodes/4
    base=np.floor(coarse).astype(int)
    t=coarse-base
    w=np.prod(np.where(CORNERS,t[:,None,:],1-t[:,None,:]),axis=2)
    idx=np.ravel_multi_index(np.moveaxis((base[:,None,:]+CORNERS)%n,-1,0),n)
    p=sp.csr_matrix((w.ravel(),idx.ravel(),np.arange(0,8*(len(nodes)+1),8)),shape=(len(nodes),np.prod(n)))
    p.eliminate_zeros()
    return sp.kron(p,np.eye(3),format="csr")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("arm_path",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    args.output.mkdir(exist_ok=False)
    geometry0=None
    inverses={}
    for side in ("weak","plus","minus"):
        folder=args.arm_path/side
        guide=json.loads(next(s[11:] for s in (folder/"fw-amr.jsonl").read_text().splitlines()
                              if s.startswith("FW_AMR_RUN ")))["guide"]
        for step in (1,4):
            head,leaves,nodes,v,e,b,rhs,markers=admitted(folder,step)
            # Source hash admits the full data. Independently assert that the
            # geometry and reference dt reused by the inverse are identical.
            signature=tuple(x.tobytes() for x in (head[3:],leaves,nodes,v))
            if geometry0 is None:
                geometry0=signature
                p,h,curl=geometry(head,leaves,nodes)
                if not np.allclose(v,np.repeat(p.T@np.repeat(h**3/8,8),3),rtol=0,atol=1e-14):
                    raise ValueError("wrong electric metric")
            elif signature!=geometry0:
                raise ValueError("state needs a new reference hierarchy")
            a,vac,error=physical(head,leaves,p,h,curl,v,e,b,rhs,markers,guide)
            aw=a.astype(np.longdouble)
            if not inverses:
                ar=reference(head,p,h,vac,markers,guide)
                q=periodic_parent(head,nodes)
                tc=time.perf_counter()
                coarse=splu((q.T@ar@q).tocsc())
                coarse_s=time.perf_counter()-tc
                for arm in ("volume","scalar-jacobi","point-jacobi","two-sweep","C-point","C-patch"):
                    start=time.perf_counter()
                    if arm=="volume":
                        inv=lambda r:r/v
                    elif arm=="scalar-jacobi":
                        diag=ar.diagonal()
                        inv=lambda r:r/diag
                    else:
                        # Reuse identical point blocks and relaxation between
                        # arms. Charge their setup to each standalone arm.
                        if arm in ("point-jacobi","C-patch"):
                            groups=(study.node_sets(np.arange(len(v))) if arm=="point-jacobi"
                                    else study.patches(p,np.arange(len(v))))
                            s=study.additive(ar,groups)
                            factor_s=time.perf_counter()-start
                        if arm=="point-jacobi":
                            inv=lambda r,s=s:s@r
                        else:
                            omega=study.stable_relaxation(s,ar)
                            if arm=="two-sweep":
                                def inv(r,s=s,w=omega):
                                    z=w*(s@r)
                                    return z+w*(s@(r-ar@z))
                            else:
                                inv=study.gcycle(ar,s,omega,q,coarse)
                    secs=time.perf_counter()-start
                    if arm in ("two-sweep","C-point"):
                        secs+=factor_s
                    if arm.startswith("C-"):
                        secs+=coarse_s
                    inverses[arm]=inv,secs
                    print("setup",arm,secs,flush=True)
            result=dict(side=side,step=step,rhs_reconstruction=error,arms={})
            reference_x=None
            for name,(inverse,setup) in inverses.items():
                start=time.perf_counter()
                x,stats=study.certified_solve(a,aw,inverse,rhs,e,v)
                stats.update(seconds=time.perf_counter()-start,setup_s=setup)
                if reference_x is None:
                    reference_x=x
                stats["relative_midpoint_difference"]=float(np.linalg.norm(np.sqrt(v)*(x-reference_x))/
                                                             np.linalg.norm(np.sqrt(v)*reference_x))
                if stats["relative_midpoint_difference"]>1e-8:
                    stats["status"]="FAIL"
                result["arms"][name]=stats
                print(side,step,name,stats["columns"],stats["status"],flush=True)
            (args.output/f"{side}-{step}.json").write_text(json.dumps(result,indent=2)+"\n")
    return int(any(v["status"]!="PASS" for path in args.output.glob("*.json")
                   for v in json.loads(path.read_text())["arms"].values()))


if __name__=="__main__":
    raise SystemExit(main())
