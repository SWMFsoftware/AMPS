#!/usr/bin/env python3
"""Derive FWE24 R1/F2 targets without executing the scored C++ checks.

R1 solves the tridiagonal backward equation at 70 digits. F2 integrates
the independently assembled Python chart with DOP853, bisects its actual
accepted time grid and compares its frozen solution to a matrix exponential.
The initial Green and Gaussian quadratures never read a native result.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
from scipy.integrate import DOP853
from scipy.sparse.linalg import expm_multiply
from threadpoolctl import threadpool_limits

import a5_continuum_chronology_reference as reference

PHYSICS = Path(__file__).resolve().parent
ROOT = PHYSICS.parents[1]
FACES = (8, 16, 32, 64, 128, 256, 512)
SIDES = (81, 161, 321)
EPS = np.finfo(float).eps


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stopped_orbit():
    # Convert each SI input through the same declared binary64 representation.
    # Long-double arithmetic in the C++ readback is allowed for intermediate
    # quantities; the high-precision boundary solve uses no module Jacobian.
    m, q, c, b, va, mu0, volume, count = map(mp.mpf, (
        reference.M_P, reference.Q_P, reference.C_L, reference.B0, reference.VA0,
        reference.MU0, reference.VOL0, reference.W_REP))
    pp, pt, _ = reference.plasma_source()
    pp, pt = mp.mpf(pp), mp.mpf(pt)
    e = mp.sqrt((m*c*c)**2 + c*c*(pp*pp+pt*pt))
    gamma = 1/mp.sqrt(1-(va/c)**2)
    ew = gamma*(e-va*pp)
    pw = mp.sqrt(pt**2 + (gamma*(pp-va*e/c**2))**2)
    k = q*b*gamma/pw
    a0 = mp.pi*mu0*q**2/(volume*7*k)
    wave = count*gamma*va*pw/8
    jac = lambda z: (gamma/c)**2 * pw*(ew+va*pw*z)
    scale = lambda z: -mp.log1p(-z*z)/(2*a0)
    lo, x, hi = map(mp.mpf, (0.25, 0.5, 0.75))
    left, start, right = map(scale, (lo, x, hi))

    def green(z):
        # The killed one-dimensional diffusion Green kernel is linear in
        # its scale coordinate on each side of the starting point.
        s = scale(z)
        return (min(start, s)-left)*(right-max(start, s))/(right-left)

    out = {"green_s": float(mp.quad(lambda z: jac(z)*green(z)/wave, [lo,x,hi])),
           "hit": float((start-left)/(right-left)), "mesh": {}}
    for faces in FACES:
        h = (hi-lo)/faces
        nodes = [lo+i*h for i in range(faces+1)]
        conduct = [wave/(scale(r)-scale(l)) for l,r in zip(nodes,nodes[1:])]
        # Thomas elimination solves W sum_j kappa_ij (T_i-T_j) = m_i
        # with both endpoint values zero; the measured value is at z=1/2.
        diag = [l+r for l,r in zip(conduct,conduct[1:])]
        rhs = [jac(z)*h for z in nodes[1:-1]]
        for i in range(1, len(diag)):
            ratio = -conduct[i]/diag[i-1]
            diag[i] += ratio*conduct[i]
            rhs[i] -= ratio*rhs[i-1]
        vals = [mp.mpf(0)]*len(diag)
        for i in reversed(range(len(diag))):
            v = conduct[i+1]*vals[i+1] if i+1 < len(diag) else 0
            vals[i] = (rhs[i]+v)/diag[i]
        exit_s = float(vals[faces//2-1])
        # Conservative accumulated forward summation/serialization for
        # the alternative discrete Green formulation; error in seconds.
        out["mesh"][faces] = [exit_s, float(16*(faces+4)*EPS*abs(exit_s))]
    z = [lo, mp.mpf('.3125'), x, mp.mpf('.625'), hi]
    edges = [lo]+[(l+r)/2 for l,r in zip(z,z[1:])]+[hi]
    out["equilibrium_measure"] = [float(mp.quad(jac, [l,r])) for l,r in zip(edges,edges[1:])]
    rng = np.random.default_rng(20261129)
    out["nonuniform"] = [[.25,*sorted(rng.uniform(.25,.5,7)),.5,
                          *sorted(rng.uniform(.5,.75,9)),.75] for _ in range(3)]
    return out


def chart(side):
    fixture = reference.f2_setup()
    delta = 2*reference.S5_SPAN / (side-1)
    wp, wm = (fixture["w_bins"][s] for s in (+1,-1))
    end = fixture["t_end"]
    mesh = reference.TwoBranchMesh(delta, reference.S5_SPAN, fixture["k_lo"],
                                   fixture["k_hi"], reference.S5_SIG0)
    # Use the affine reward E-E0 = (i*dC+ + j*dC-)/2 directly. Multiplying
    # a conservative flux by total rest energy would amplify cancellation.
    idx = np.arange(side) - side//2
    reward = ((idx[:,None]*mesh.dcp+idx[None,:]*mesh.dcm)/2).ravel()
    ap, am = mesh.ops[+1]*wp, mesh.ops[-1]*wm
    n = side*side
    y0 = np.r_[mesh.n0, 1., 1.]
    def rates(t,y):
        fp = y[-2]*(ap@y[:n])
        fm = y[-1]*(am@y[:n])
        return np.r_[fp+fm,-reference.S5B_WEIGHT/2*(reward@fp)/wp,
                     -reference.S5B_WEIGHT/2*(reward@fm)/wm]
    def moments(y):
        p = y[:n]/sum(y[:n])
        mean = reward@p
        return np.array([y[-2],y[-1],((reward-mean)**2)@p])
    v0 = moments(y0)[2]
    out = {}
    coarse, fine = y0.copy(), y0.copy()
    for label in ('T','2T'):
        settings = dict(rtol=1e-11, atol=np.r_[np.full(n,1e-19),1e-13,1e-13])
        # Retain the last candidate only whilst collecting the actual
        # accepted times, avoiding a large solution matrix at 321² nodes.
        solver = DOP853(rates,0.,coarse,end,**settings)
        grid = [0.]
        while solver.status == 'running':
            solver.step()
            grid.append(solver.t)
        if solver.status != 'finished': raise RuntimeError("DOP853 failed")
        coarse = solver.y
        for t0,t1 in zip(grid,grid[1:]):
            solver = DOP853(rates,t0,fine,t1,first_step=(t1-t0)/2,max_step=(t1-t0)/2,**settings)
            while solver.status == 'running': solver.step()
            if solver.status != 'finished': raise RuntimeError("bisected DOP853 failed")
            fine = solver.y
        mc,mf = moments(coarse),moments(fine)
        mc[2] -= v0
        mf[2] -= v0
        out[label] = dict(fine=mf.tolist(),change=np.abs(mc-mf).tolist(),steps=len(grid)-1)
    if side != 321:
        integral = expm_multiply((ap+am)*end,mesh.n0)
        derivative = lambda t,n: (ap@n)+(am@n)
        tol = dict(rtol=1e-12,atol=1e-20)
        coarse = DOP853(derivative,0.,mesh.n0,end,**tol)
        previous, fine, steps, largest_fraction = 0., mesh.n0.copy(), 0, 0.
        while coarse.status == "running":
            coarse.step()
            if coarse.status == "failed": raise RuntimeError("fixed-W coarse solve failed")
            dt = coarse.t-previous
            half = DOP853(derivative,previous,fine,coarse.t,first_step=dt/2,max_step=dt/2,**tol)
            while half.status == "running":
                half.step()
                if half.status == "failed": raise RuntimeError("fixed-W bisected solve failed")
                largest_fraction = max(largest_fraction,half.step_size/dt)
            fine,previous,steps = half.y,coarse.t,steps+1
        out["fixed"] = dict(change_L1=float(np.abs(coarse.y-fine).sum()),
                            exponential_L1=float(np.abs(fine-integral).sum()),
                            coarse_steps=steps,maximum_fine_fraction=largest_fraction)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    fixture = reference.f2_setup()
    with threadpool_limits(limits=1), mp.workdps(70):
        r1 = stopped_orbit()
        rates = [list(reference.continuum_rates_t0(fixture["k_lo"],fixture["k_hi"],.02,fixture["w_bins"],npts=n))
                 for n in (801,1601)]
        result = dict(schema=1,r1=r1,initial_rates=rates,chart={})
        for side in SIDES:
            result["chart"][side] = chart(side)
            print("derived F2 side",side,flush=True)
    result["inputs"] = {str(path.relative_to(ROOT)):digest(path) for path in
                         [Path(__file__).resolve(), Path(reference.__file__).resolve(),
                          PHYSICS/"a5_reference/W1.inputs",PHYSICS/"a5_reference/E1.inputs",
                          PHYSICS/"a5_reference/w1-e1-review.json",PHYSICS/"a5_reference/w1-e1.json"]}
    result["versions"] = dict(numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__)
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n')

if __name__ == "__main__":
    main()
