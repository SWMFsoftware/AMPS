"""Periodic 1-D Maxwell / 3-V cold-sheet reference for the two-push fixture.

Each retained ion or electron sheet has its frozen represented charge per
unit transverse area and a triangular cloud of fixed physical half-width h=1.
This executable compares that specified model only. The spectral cutoff and
ODE step change while the cloud width, charges, physical duration and observation
basis stay fixed. There is no AMPS matrix, smoothing operator or GMRES solve.
"""
import argparse
from collections import Counter
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from application_screen import sha, write_json


def evolve(shape, frame, level, modes, substeps, dt=.25):
    # Fourier convention f(x)=f_0+2 Re sum_{k>0} f_k exp(ikx).
    # A unit-integral linear cloud has shape factor sinc(kh/2)^2. Using the
    # same factor for the force on a sheet and its deposited current pairs
    # the work in Maxwell's equations with laboratory kinetic energy.
    length, h = 32., 1.
    bulk = 1/16 if frame=='moving' else 0.
    z = np.arange(32)+.5
    taper = np.minimum(1,np.minimum(abs(z-15.5),abs(z-16.5))/4) if shape=='taper' else np.ones(32)
    wave=np.cos(2*np.pi*z/length)
    modulation=level/128*(wave-np.average(wave,weights=taper))
    pos=np.tile(z[taper>0]-bulk*dt/2,2)
    charge=np.concatenate([s*taper[taper>0]*(1+s*modulation[taper>0])/16 for s in (-1,1)])
    qm=np.repeat([-1.,1/25],len(pos)//2)
    n=len(pos)
    k=np.arange(modes+1)*2*np.pi/length
    cloud=np.sinc(k*h/(2*np.pi))**2
    mean_weight=np.full(len(k),2.); mean_weight[0]=1.
    grid=np.arange(32.)
    def observation(x,v):
        # Point values at the ORIGINAL corners of the physical CIC cloud.
        # These are the quantities represented by the corner current in AMPS.
        distance=(grid[:,None]-x+length/2)%length-length/2
        return (np.maximum(0,1-np.abs(distance)/h)*(charge/h)) @ v
    def pack(x,v,e,b,integral):
        return np.concatenate((x,v.ravel(),e.real.ravel(),e.imag.ravel(),
                               b.real.ravel(),b.imag.ravel(),integral.ravel()))
    def unpack(y):
        v=y[n:4*n].reshape(n,3)
        f=y[4*n:-96].reshape(4,len(k),3)
        return y[:n],v,f[0]+1j*f[1],f[2]+1j*f[3],y[-96:].reshape(32,3)
    def rhs(t,y):
        x,v,e,b,_=unpack(y)
        phase=np.exp(1j*x[:,None]*k)*cloud
        epart=(phase @ (mean_weight[:,None]*e)).real
        bpart=(phase @ (mean_weight[:,None]*b)).real
        j=(phase.conj().T @ (charge[:,None]*v))/length
        # c=1 in the frozen Gaussian normalization. All three velocity
        # components are dynamical even for a field depending only on x.
        ce=np.zeros_like(e); cb=np.zeros_like(b)
        ce[:,1]=-1j*k*e[:,2]; ce[:,2]=1j*k*e[:,1]
        cb[:,1]=-1j*k*b[:,2]; cb[:,2]=1j*k*b[:,1]
        return pack(v[:,0],qm[:,None]*(epart+np.cross(v,bpart)),cb-4*np.pi*j,-ce,observation(x,v))
    e=np.zeros((len(k),3),complex); b=np.zeros_like(e)
    rho=cloud*(np.exp(-1j*k[:,None]*pos)@charge)/length
    if abs(rho[0])>64*np.finfo(float).eps*sum(abs(charge))/length:
        raise ValueError('incompatible periodic mean charge')
    e[1:,0]=4*np.pi*rho[1:]/(1j*k[1:])
    e[0,1]=bulk/8; b[0,2]=1/8
    v=np.zeros((n,3)); v[:,0]=bulk
    y=pack(pos,v,e,b,np.zeros((32,3)))
    sol=solve_ivp(rhs,(0,2*dt),y,method='DOP853',t_eval=[dt,2*dt],
                  rtol=2e-12,atol=1e-15,max_step=dt/substeps)
    if not sol.success:
        raise ValueError(sol.message)
    a,c=(unpack(yn)[-1] for yn in sol.y.T)
    return np.stack([a/dt,(c-a)/dt])


def coefficient(value):
    """Complex vector amplitude at k_x=2*pi/32, retaining temporal phase."""
    phase=np.exp(-2j*np.pi*np.arange(32)/32)[None,:,None]
    return (value*phase).mean(axis=1)


def profile_errors(diff, ref):
    # The companion full-support fixture scores the SAME two planes as the
    # taper. Each time interval has its own nonzero reference normalization.
    edge=np.linalg.norm(ref[:,[15,17]],axis=-1).max(axis=-1)
    mode=np.linalg.norm(coefficient(ref),axis=-1)
    if not np.isfinite([edge,mode]).all() or np.any(edge<=0) or np.any(mode<=0):
        raise ValueError('undefined physical transport scale')
    return np.stack([np.linalg.norm(diff[:,[15,17]],axis=-1).max(axis=-1)/edge,
                     np.linalg.norm(coefficient(diff),axis=-1)/mode],axis=-1)


def reference(shape,frame):
    def odd(k,nt):
        return (evolve(shape,frame,2,k,nt)-evolve(shape,frame,-2,k,nt))/2
    # Independent time and spectral-cutoff comparisons. The final refinement
    # is scored only when both axes contract (or are already roundoff-size).
    # The sum of the last two absolute changes on each axis is deliberately
    # retained as a numerical uncertainty estimate, never inferred from AMPS.
    levels=[(32,16),(64,16),(128,16),(256,16),(256,32),(256,64)]
    solutions=[odd(*pair) for pair in levels]
    final=solutions[-1]
    changes=[profile_errors(b-a,final) for a,b in zip(solutions,solutions[1:])]
    spatial=np.stack(changes[:3]); temporal=np.stack(changes[3:])
    stable=np.all((spatial[2]<spatial[1]) | (spatial[2]<1e-10)) and np.all(
            (temporal[1]<temporal[0]) | (temporal[1]<1e-10))
    uncertainty=spatial[-2:].sum(axis=0)+temporal.sum(axis=0)+64*np.finfo(float).eps
    return dict(model='fixed-width CIC cold sheets, continuous-time Maxwell-Lorentz',shape=shape,frame=frame,
                modes_substeps=levels,changes=np.array(changes).tolist(),uncertainty=uncertainty.tolist(),
                resolved=bool(stable and np.all(uncertainty<=.002)),profile=final.tolist())


def compare(ref, plus, minus):
    # Input currents have dimensions (step,z,y,x,component) and come from
    # the actual Maxwell RHS and matrix action. Score edge vectors before
    # averaging over transverse planes; opposite local defects can cancel.
    odd=(plus-minus)/2
    target=np.asarray(ref['profile'])
    if odd.shape!=(2,16,32,32,3) or not np.isfinite(odd).all() or target.shape!=(2,32,3):
        raise ValueError('invalid physical current history')
    errors=profile_errors(odd.mean(axis=(1,2))-target,target)
    planes=[15,17]
    edge=np.linalg.norm(target[:,planes],axis=-1).max(axis=1)
    local=odd[:,:,:,planes,:]-target[:,None,None,planes,:]
    errors[:,0]=np.linalg.norm(local,axis=-1).max(axis=(1,2,3))/edge
    uncertainty=np.asarray(ref['uncertainty'])
    if uncertainty.shape!=(2,2) or not np.isfinite(uncertainty).all() or np.any(uncertainty<0):
        raise ValueError('invalid reference uncertainty')
    # Uncertainty applies to the reference and to its normalizing amplitude.
    # A boundary-straddling interval has no statistical or numerical verdict.
    out=[]
    for n,obs in product(range(2),range(2)):
        u=uncertainty[n,obs]
        low=max(0.,errors[n,obs]-u)/(1+u)
        high=(errors[n,obs]+u)/(1-u) if u<1 else None
        status='SKIPPED'
        if ref['resolved'] and u<=.002:
            if high<=.01: status='PASS'
            elif low>.01: status='FAIL'
        out.append(dict(step=n+1,observable=('edge','complex_mode')[obs],value=float(errors[n,obs]),
                        reference_uncertainty=float(u),lower=float(low),upper=high,limit=.01,status=status))
    return out


def score_pair(path, ref, plus, minus):
    with np.load(plus) as positive,np.load(minus) as negative:
        rows=compare(ref,positive['current'],negative['current'])
    write_json(path,dict(model=ref['model'],shape=ref['shape'],frame=ref['frame'],results=rows,
                         positive_sha256=sha(plus),negative_sha256=sha(minus)))
    return Counter(r['status'] for r in rows)


def campaign(refs, accounting, out):
    """Compare signed partners only after both linked accounting cases pass."""
    out.mkdir()
    counts=Counter()
    for shape,frame in product(('full','taper'),('moving','rest')):
        ref_path=refs/f'{shape}-{frame}.json'
        ref=json.loads(ref_path.read_text())
        if (ref['shape'],ref['frame'])!=(shape,frame):
            raise ValueError('reference belongs to a different physical case')
        for ranks,arm in product((1,4),('laboratory','advective')):
            key=f'{ranks}-{arm}-{shape}-{frame}'
            files=[]
            for level in (2,-2):
                case=accounting/f'{key}-{level}-axial'
                m=json.loads((case/'manifest.json').read_text())
                r=json.loads((case/'result.json').read_text())
                if (m['arm'],m['frame'],m['shape'],m['level'],m['ranks'],m['control'])!=(
                        arm,frame,shape,level,ranks,'axial') or r['status']!='PASS':
                    raise ValueError(f'ineligible signed partner {case}')
                files.append(case/'currents.npz')
            counts.update(score_pair(out/f'{key}.json',ref,*files))
    write_json(out/'summary.json',dict(model='fixed-width CIC cold sheets',scores=dict(counts),
               reference_sha256={p.name:sha(p) for p in sorted(refs.glob('*.json'))}))
    return counts


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='action',required=True)
    build=sub.add_parser('reference')
    build.add_argument('shape',choices=('full','taper'))
    build.add_argument('frame',choices=('moving','rest'))
    build.add_argument('out',type=Path)
    pair=sub.add_parser('compare')
    for arg in ('reference','plus','minus','out'):
        pair.add_argument(arg,type=Path)
    sweep=sub.add_parser('campaign')
    for arg in ('references','accounting','out'):
        sweep.add_argument(arg,type=Path)
    args=parser.parse_args()
    if args.action=='reference':
        write_json(args.out,reference(args.shape,args.frame))
    elif args.action=='compare':
        ref=json.loads(args.reference.read_text())
        verdicts=score_pair(args.out,ref,args.plus,args.minus)
    else:
        verdicts=campaign(args.references,args.accounting,args.out)
    if args.action!='reference':
        print(dict(verdicts))
        raise SystemExit(1 if verdicts['FAIL'] else 3 if verdicts['SKIPPED'] else 0)
