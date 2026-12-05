"""Eulerian cold-plasma Maxwell reference for the fixed physical taper.

The state has (n_e,n_i,u_e,u_i,v_e,v_i,Ex,Ey,Bz) at the periodic physical
nodes. Cold characteristics remain single-valued over the short experiment.
The observer accumulates point current over each physical quarter-time unit.
"""
import argparse
from pathlib import Path

import numpy as np

from application_screen import write_json
from fo_ledger_sheet_reference import profile_errors


def loading(x, shape, level):
    """Interpolate the entire signed species weight, including its taper."""
    knots = np.arange(32)+.5
    taper = np.minimum(1, np.minimum(abs(knots-15.5),abs(knots-16.5))/4)
    if shape=='full':
        taper[:] = 1
    wave = np.cos(2*np.pi*knots/32)
    wave -= np.average(wave,weights=taper)
    density = taper*(1+np.array([[-1],[1]])*level/128*wave)/16
    return np.stack([np.interp(x,knots,n,period=32) for n in density])


def initial(x, shape, frame, level):
    # Between original centres the charge is affine. Its zero-mean periodic
    # field is obtained by EXACT integration of that affine charge twice
    # (the second integral sets the arbitrary spatial mean of E to zero).
    knots = np.arange(32)+.5
    ne,ni = loading(knots,shape,level)
    rho = ni-ne
    slope = np.roll(rho,-1)-rho
    start = np.r_[0,np.cumsum(4*np.pi*(rho+slope/2))[:-1]]
    start -= (start+4*np.pi*(rho/2+slope/6)).mean()
    u = x-.5
    j = np.floor(u).astype(int)%32
    f = u-np.floor(u)
    state = np.zeros((9,len(x)))
    state[:2] = loading(x,shape,level)
    state[2:4] = 1/16 if frame=='moving' else 0.
    state[6] = start[j]+4*np.pi*(f*rho[j]+.5*f*f*slope[j])
    state[7] = state[2]/8
    state[8] = 1/8
    return state


def currents(state):
    return state[1]*state[3]-state[0]*state[2], state[1]*state[5]-state[0]*state[4]


def rhs(state, dx):
    left=np.roll(state,1,axis=1)
    right=np.roll(state,-1,axis=1)
    derivative=(8*(right-left)+np.roll(left,1,axis=1)-np.roll(right,-1,axis=1))/(12*dx)
    n,u,v=state[:2],state[2:4],state[4:6]
    ex,ey,b=state[6:9]
    # Monotonized central slope of each physical density. The conservative
    # face flux uses the sign of the face velocity; zero density can remain
    # exactly zero. No divisions by density occur in the velocity equation.
    a=n-left[:2]
    c=right[:2]-n
    slope=np.where(a*c>0,np.sign(a)*np.minimum(np.minimum(2*abs(a),2*abs(c)),abs(a+c)/2),0)
    speed=(u+right[2:4])/2
    flux=np.maximum(speed,0)*(n+slope/2)+np.minimum(speed,0)*(right[:2]-np.roll(slope,-1,axis=1)/2)
    qm=np.array([[-1.],[1/25]])
    out=np.empty_like(state)
    out[:2]=(np.roll(flux,1,axis=1)-flux)/dx
    out[2:4]=-u*derivative[2:4]+qm*(ex+v*b)
    out[4:6]=-u*derivative[4:6]+qm*(ey-u*b)
    jx,jy=currents(state)
    out[6]=-4*np.pi*jx
    out[7]=-derivative[8]-4*np.pi*jy
    out[8]=-derivative[7]
    return out


REFERENCE_LEVELS = ((512,1024),(1024,1024),(2048,1024),(4096,1024),(4096,2048),(4096,4096))


def evolve(shape, frame, level, nx, per_time, *, full_profile=False):
    dx,dt=32/nx,1/per_time
    x=np.arange(nx)*dx
    state=initial(x,shape,frame,level)
    start_mass=dx*state[:2].sum(axis=1)
    # A spatial observation is linear in J, including the CIC convolution.
    # Accumulating J at every fine node once allows any native observation
    # width after the run without smoothing the density or evolving fields.
    stride=1 if full_profile else nx//32
    current=np.zeros((2,nx//stride,3))
    min_density=0.
    gradient_integral=0.
    mass_error=0.
    def sample(s):
        return np.stack(currents(s[:,::stride]),axis=-1)
    # SSPRK(3,3) weights on the three evaluated RHSs are 1/6, 1/6, 2/3.
    # Applying those same weights to current integrates the time observation.
    for i in range(per_time//2):
        a=state+dt*rhs(state,dx)
        b=.75*state+.25*(a+dt*rhs(a,dx))
        current[i//(per_time//4),:,:2]+=4*dt*(sample(state)+sample(a)+4*sample(b))/6
        state=state/3+(2/3)*(b+dt*rhs(b,dx))
        mass_error=max(mass_error,float(abs(dx*state[:2].sum(axis=1)-start_mass).max()))
        min_density=min(min_density,float(state[:2].min()))
        gradient_integral+=dt*np.max(abs(np.diff(state[2:4],axis=1,append=state[2:4,:1])))/dx
    if not np.isfinite(state).all() or mass_error>1e-11 or min_density < -1e-14 or gradient_integral>=1:
        raise ValueError(f'unresolved continuum evolution: mass {mass_error}, density {min_density}, gradient integral {gradient_integral}')
    return current,dict(mass_error=mass_error,min_density=min_density,gradient_integral=gradient_integral)


def reference(shape,frame):
    levels=REFERENCE_LEVELS
    solutions=[]
    invariants=[]
    for nx,nt in levels:
        plus,a=evolve(shape,frame,2,nx,nt)
        minus,b=evolve(shape,frame,-2,nx,nt)
        solutions.append((plus-minus)/2)
        invariants.append([a,b])
    final=solutions[-1]
    changes=np.array([profile_errors(b-a,final) for a,b in zip(solutions,solutions[1:])])
    stable=((changes[2]<changes[1])|(changes[2]<1e-9)) & ((changes[4]<changes[3])|(changes[4]<1e-9))
    uncertainty=changes[1:].sum(axis=0)+64*np.finfo(float).eps
    return dict(model='continuum periodic linear-density cold plasma',shape=shape,frame=frame,
                resolutions=levels,changes=changes.tolist(),invariants=invariants,profile=final.tolist(),
                uncertainty=uncertainty.tolist(),resolved=(stable & (uncertainty<=.002)).tolist())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shape', choices=['taper','full'])
    parser.add_argument('frame', choices=['moving','rest'])
    parser.add_argument('output', type=Path)
    args=parser.parse_args()
    write_json(args.output,reference(args.shape,args.frame))
