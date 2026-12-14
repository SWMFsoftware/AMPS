"""Offline B-P3 bounded-direction comparison on original AMPS sphere snapshots.

The proposed displacement is an artificial rearrangement of represented
plasma charge at fixed fields. Marker velocities and the retained body
charge are unchanged. All lengths and densities are in the fixture's NORM
system. This evaluator reuses independent centre hats only after asserting
that the possible endpoint supports are strictly inside the padded box.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import time

from fo_gauss_bounded import decrease, endpoint_support

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from fo_cloud_transport import markers, read_array
from fo_gauss_linear_audit import jacobian, deposit

N = 32
H = 0.5
U = H/64
V = H**3
CENTRE = np.array((8.125, 7.875, 8.125))
RADIUS = 1.0625
EPS = np.finfo(float).eps


def protected(x):
    """The support mask includes hats touching a centre at a CIC knot."""
    start = np.ceil(x/H-1.5).astype(int)
    stop = np.floor(x/H+.5).astype(int)
    result = np.zeros(len(x), dtype=bool)
    for offset in product(range(3), repeat=3):
        ijk = start + offset
        dist = np.maximum(np.abs(H*(ijk+.5)-CENTRE)-H, 0.)
        result |= np.all(ijk<=stop, axis=1) & (np.sum(dist*dist,axis=1)<=RADIUS**2)
    return result


def bounds(x, active, cap=U):
    """Construct an inner box for endpoints, retaining the whole scored RHS.

    If the box sweeps a forbidden or previously untouched centre support,
    restrict just that marker's excursions across its original CIC knots.
    A safety margin keeps a nonzero trial from landing on a protected,
    touching hat in binary64. The production preflight still checks every
    chosen endpoint and segment. Certificates excluding the full cap box
    are computed separately with both unrestricted signs.
    """
    start = np.floor((x-cap)/H-.5).astype(int)
    stop = np.floor((x+cap)/H-.5).astype(int)+1
    if start.min()<0 or stop.max()>=N:
        raise ValueError("reference requires interior endpoint support")
    unsafe = np.zeros(len(x), dtype=bool)
    for off in product(range(3),repeat=3):
        cell = start+off
        inside = np.all(cell<=stop,axis=1)
        c = np.minimum(cell,N-1)
        key = c[:,0]+N*(c[:,1]+N*c[:,2])
        unsafe |= inside & ~active[key]
    knot = H*(np.floor(x/H-.5)+.5)
    guard = 16*EPS*np.maximum(np.abs(x), H)
    lower = np.where(unsafe[:,None], np.maximum(-cap,np.minimum(0.,knot+guard-x)), -cap)
    upper = np.where(unsafe[:,None], np.minimum( cap,np.maximum(0.,knot+H-guard-x)), cap)
    return lower.ravel(),upper.ravel()


def fit(a, b, low, high, iterations, target, original=False, cap=U):
    """ADMM with an exact sparse solve on the scored density rows.

    Split d=z in min 1/2 ||A d-b||^2, lo<=z<=hi. If u is the scaled
    multiplier and w=z-u, the normal solve in marker space is exactly
    d=w+A^T(AA^T+beta I)^(-1)(b-Aw). beta affects convergence only.
    The factorization stays fixed throughout one tangent fit. Recompute
    b-Az from the *clipped* feasible iterate before scoring a result.
    A residual direction gives a valid dual bound for the unconstrained
    cap box even when the working box is narrowed by geometry.
    """
    gram = (a @ a.T).tocsc()
    beta = float(gram.diagonal().max())*.001
    factor = splu(gram+beta*sparse.eye(len(b),format='csc'))
    at = a.T.tocsr()
    z = np.zeros(a.shape[1])
    u = np.zeros_like(z)
    best, saved = np.inf,z
    dual_bound = 0.
    witness = np.zeros_like(b)
    for iteration in range(1,iterations+1):
        w = z-u
        d = w+at@factor.solve(b-a@w)
        relaxed = 1.6*d-.6*z
        z = np.clip(relaxed+u,low,high)
        u += relaxed-z
        if iteration==1 or iteration%8==0 or iteration==iterations:
            residual = b-a@z
            size = np.linalg.norm(residual)
            if size<best:
                best,saved=size,z.copy()
            if size==0:
                break
            dual = residual/size
            support = cap*np.abs(at@dual).sum()
            # Outward error proportional to the absolute sums on this box,
            # including signed dot products and the normalization of z*.
            scale = np.abs(dual*b).sum()+cap*(abs(at)@abs(dual)).sum()+target
            enclosure = (32*a.shape[1]+256)*EPS*scale
            if original:
                candidate=float(dual@b-support-enclosure)
                if candidate>dual_bound:
                    dual_bound,witness=candidate,dual.copy()
                if dual_bound>target:
                    break
            if best<.70*target or np.linalg.norm(d-z)<1e-12*max(1.,np.linalg.norm(z)):
                break
    return saved, dual_bound, best, iteration, witness


def state(case, step):
    packet=markers(case,step,4,16.,physical=True)
    electron=packet[packet[:,1]==0]
    take=~protected(electron[:,3:6])
    x=electron[take,3:6]
    q=-electron[take,2]
    mask=read_array(case/f'cloud-gauss-supported-{step}-0.bin').astype(bool)
    b=read_array(case/f'cloud-gauss-request-{step}-0.bin')[mask]
    return x,q,mask,b


def event(case, step, budget):
    start_time=time.monotonic()
    x,q,mask,b=state(case,step)
    norm=float(np.linalg.norm(b))
    allowed=min(.05*norm,budget/np.sqrt(V))
    lo,hi=bounds(x,mask)
    a0=jacobian(x,q,N,H,mask)[mask]
    diag=(a0@a0.T).toarray()
    eigen=np.linalg.eigvalsh(diag)
    nonzero=eigen[eigen>eigen[-1]*len(b)*EPS]
    initial=deposit(x,q,N,H)
    dx=np.zeros_like(lo)
    attempts=[]
    witness=0.
    for sweep in range(8):
        point=x+dx.reshape(-1,3)
        charge=deposit(point,q,N,H)-initial
        a=a0 if sweep==0 else jacobian(point,q,N,H,mask)[mask]
        d,lower,upper,count,dual=fit(a,b-charge[mask],lo-dx,hi-dx,1024,allowed,sweep==0)
        if sweep==0:
            witness=lower/norm
        if witness>allowed/norm:
            # Maximize this particular signed density functional over the
            # entire cap box, using exact extrema of each multi-affine CIC
            # piece. A positive gap excludes every geometry-safe endpoint.
            # A nonpositive gap leaves nonlinear feasibility unresolved.
            field=np.zeros(N**3)
            field[mask]=dual
            support,knots=endpoint_support(x,q,field,N,H,U)
            margin=np.sqrt(V)*float(dual@b)-np.sqrt(V)*allowed-support-1e-10
            attempts.append(dict(iterations=count,lower=witness,nonlinear_gap=margin,
                nonlinear_certificate=bool(margin>0),markers_crossing_shape_knots=knots))
            break
        dx+=d
        point=x+dx.reshape(-1,3)
        actual=deposit(point,q,N,H)-initial
        tangent=a0@dx
        lin=np.linalg.norm(b-tangent)/norm
        exact=np.linalg.norm(b-actual[mask])/norm
        stray=np.linalg.norm(actual[~mask])
        pred=norm**2-np.linalg.norm(b-tangent)**2
        decrease=norm**2-np.linalg.norm(b-actual[mask])**2
        disp=point-x
        den=np.einsum('ij,ij->i',disp,disp)
        t=np.clip(np.divide(np.sum(disp*(CENTRE-x),axis=1),den,
                            out=np.zeros_like(den),where=den>0),0,1)
        contact=np.any(np.linalg.norm(x+t[:,None]*disp-CENTRE,axis=1)<=RADIUS)
        safe=(not contact and not protected(point).any() and np.abs(dx).max()<=U*(1+16*EPS) and stray<1e-14*norm)
        change=decrease/pred if pred>0 else 0.
        passed=bool(safe and max(lin,exact)<allowed/norm and change>.25)
        attempts.append(dict(iterations=count,lower=lower/norm,linear=lin,endpoint=exact,
            outside=stray,geometry=bool(safe),actual_over_predicted=change,admitted=passed,
            max_shift_h=np.abs(dx).max()/H,charge_weighted_displacement=float(np.sqrt(np.sum(-q*np.sum(disp**2,axis=1))/V)),
            moved=int(np.count_nonzero(np.any(disp!=0,axis=1)))))
        if passed:
            break
    coo=a0.tocoo()
    pairs=np.unique(coo.row.astype(np.int64)*len(x)+(coo.col//3))
    support_count=np.bincount(pairs//len(x),minlength=len(b))
    return dict(step=step,rank=int(len(nonzero)),cells=len(b),single_or_double=int(np.count_nonzero(
        support_count<=2)),time_seconds=time.monotonic()-start_time,trials=attempts,
        status='ADMISSIBLE' if attempts[-1].get('admitted') else 'LINEAR_REFUSAL' if witness>allowed/norm else 'UNRESOLVED')


def write_input(case,step,budget,path):
    # The last original event aborted before emitting its uncertainty.
    # Supply a conservative stress allowance (1e-10 in density*sqrt(V))
    # for the standalone C++ comparison. The linked path uses the actual
    # interval bound at the exact event; the original six were <2.6e-11.
    x,q,mask,b=state(case,step)
    rhs=np.zeros(N**3);rhs[mask]=b
    with path.open('xb') as f:
        np.array(len(x),dtype='i4').tofile(f)
        np.array([budget,1e-10],dtype='f8').tofile(f)
        mask.astype('i4').tofile(f)
        rhs.tofile(f)
        np.column_stack((x,q)).tofile(f)


def score_native(case,step,budget,directory,np_):
    x,q,mask,b=state(case,step)
    stem=directory/f'kernel-{step}-n{np_}'
    receipt=dict(kv.split('=') for kv in stem.with_suffix('.log').read_text().split())
    norm=np.linalg.norm(b)
    status=int(receipt['status'])
    if step>=5:
        lower=float(receipt['full_lower'])/norm
        if status!=1 or lower<=.05:
            raise ValueError(f'missing unrestricted linear certificate at {step}')
        return dict(step=step,ranks=np_,linear_lower=lower,status='PASS')
    if status!=0:
        raise ValueError(f'no finite returned direction at {step}')
    dx=np.zeros_like(x)
    for rank in range(np_):
        dx[rank::np_]=np.fromfile(str(stem)+f'.r{rank}.bin').reshape(-1,3)
    a=jacobian(x,q,N,H,mask)[mask]
    model=np.sqrt(V)*(a@dx.ravel())
    before=deposit(x,q,N,H)
    after=deposit(x+dx,q,N,H)
    actual=np.sqrt(V)*(after-before)
    initial_request=np.sqrt(V)*read_array(case/f'cloud-gauss-request-{step}-0.bin')
    request=np.sqrt(V)*b
    request_error=1e-10
    op_error=(64*len(q)+512)*EPS
    lin_error=request_error+op_error*np.sqrt(V)*np.linalg.norm(abs(a)@np.abs(dx.ravel()))
    deposit_error=request_error+op_error*np.sqrt(V)*np.linalg.norm(np.abs(before)+np.abs(after))
    pred=decrease(request,model,request_error,lin_error)
    act=decrease(request,actual[mask],request_error,deposit_error)
    full=decrease(initial_request/.5,actual,2*request_error,deposit_error)
    allowance=min(.05*(np.linalg.norm(request)-request_error),budget)
    end_norm=np.linalg.norm(request-actual[mask])
    lin_norm=np.linalg.norm(request-model)
    den=np.sum(dx*dx,axis=1)
    t=np.clip(np.divide(np.sum(dx*(CENTRE-x),axis=1),den,out=np.zeros_like(den),where=den>0),0.,1.)
    legal=(not protected(x+dx).any() and np.all(np.linalg.norm(x+dx*t[:,None]-CENTRE,axis=1)>RADIUS)
           and np.all((x+dx>=0)&(x+dx<16)) and np.abs(dx).max()<=U)
    if not (legal and max(lin_norm+lin_error,end_norm+deposit_error)<allowance and pred[0]>0
            and act[0]>.25*pred[1] and full[0]>0 and np.linalg.norm(actual[~mask])==0):
        raise ValueError(f'independent material, geometry or merit failure at {step}')
    return dict(step=step,ranks=np_,linear=lin_norm/np.linalg.norm(request),endpoint=end_norm/np.linalg.norm(request),
                geometry='PASS',predicted=pred,actual=act,full=full,work_ratio_lower=act[0]/pred[1],status='PASS')


if __name__=='__main__':
    ap=argparse.ArgumentParser(__doc__)
    ap.add_argument('case',type=Path)
    ap.add_argument('budget',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--steps',type=int,nargs='+',default=range(1,8))
    ap.add_argument('--prepare-kernel',type=Path)
    ap.add_argument('--score-kernel',type=Path)
    args=ap.parse_args()
    value=float(args.budget.read_text())
    with args.output.open('x') as f:
        for k in args.steps:
            if args.prepare_kernel:
                write_input(args.case,k,value,args.prepare_kernel/f'kernel-{k}.input')
            if args.score_kernel:
                records=[score_native(args.case,k,value,args.score_kernel,np_) for np_ in (1,4)]
            else:
                records=[event(args.case,k,value)]
            for row in records:
                print(k,row['status'],flush=True)
                print(json.dumps(row,allow_nan=False),file=f,flush=True)
