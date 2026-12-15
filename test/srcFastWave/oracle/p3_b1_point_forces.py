#!/usr/bin/env python3
"""B1.2 point-charge force and work on fixed AMPS charts.

This prescribed-source test moves the shape through the mesh in the
reference equations. There is no time advance or particle mover. Wall
entry/exit signs are checked in the full nodal inventory before dropping
Dirichlet columns. The production inlet and escape callbacks have their
own linked predecessor.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu

from p3_b1_forms import GEOMETRIES, HALF, PATCH, TOL, ScalarChart, fold, hats, rule, tensor_blocks
from p3_b1_wind_boundary import source_paths


class Poisson:
    def __init__(self, mesh):
        self.mesh = mesh
        self.f = mesh.free_s
        p,w = rule(3)
        _,g = hats(p)
        elem = np.einsum("q,qid,qjd->ij",w,g,g)
        stiffness = fold(mesh.trace, elem, mesh.h)
        reference = fold(mesh.trace, tensor_blocks()[1], mesh.h)
        self.candidate = splu(stiffness[self.f][:,self.f].tocsc())
        self.equilibrium = splu(reference[self.f][:,self.f].tocsc())
        self.planes = [np.unique(np.r_[mesh.lower[:,d],mesh.lower[:,d]+mesh.h])
                       for d in range(3)]

    def scan(self, x, leaf=None, sign=1):
        """Self force equals q times gathered E, with q in both factors."""
        m = self.mesh
        if leaf is None:
            leaf = np.flatnonzero(np.all((x>=m.lower)&(x<=m.lower+m.h[:,None]),axis=1))[0]
        t = (x-m.lower[leaf])/m.h[leaf]
        w,g = hats(t)
        p = m.trace[8*leaf:8*(leaf+1)]
        q = sign*(p.T@w)
        d = (p.T@g)/m.h[leaf]
        e = lambda phi: -sign*(d[self.f].T@phi)
        phi = self.candidate.solve(4*np.pi*q[self.f])
        phi_exact = self.equilibrium.solve(4*np.pi*q[self.f])
        force = e(phi)
        # Independent reference uses exact stiffness and derivative of
        # 2 pi q^T K^-1 q. The witness derivative varies only the
        # observation coordinate, so its energy has no factor of 1/2.
        force_ref = e(phi_exact)
        unit = 2.**-8
        witness = []
        for d0 in range(3):
            # Local polynomial can be differentiated on either closed
            # leaf face, including at a knot, using its own interior
            # interval. Both positions have identical transverse coords.
            s0,s1 = t.copy(),t.copy()
            s0[d0] = np.clip(t[d0]-unit,0.,1.-unit)
            s1[d0] = s0[d0]+unit
            w0,w1 = hats(s0)[0],hats(s1)[0]
            dq = (p.T@(w1-w0))[self.f]
            witness.append(-sign*(dq@phi_exact)/(unit*m.h[leaf]))
        return (force,force_ref,np.array(witness),.5*float(q[self.f]@phi_exact),float(q.sum()))

    def follow(self, start, finish, sign, spacing):
        delta = finish-start
        cuts={0.,1.}
        for d in range(3):
            if delta[d]:
                params=(self.planes[d]-start[d])/delta[d]
                cuts.update(t for t in params if 0<t<1)
        cuts=sorted(cuts)
        gx,gw=np.polynomial.legendre.leggauss(3)
        work=0.
        # q(x(t)) is cubic between trace changes. Its energy is degree
        # six, so the three-point force work is exact on each segment.
        for l,r in zip(cuts,cuts[1:]):
            for t,w in zip((l+r+(r-l)*gx)/2,gw*(r-l)/2):
                work += w*(self.scan(start+t*delta,sign=sign)[0]@delta)
        initial, final = self.scan(start,sign=sign),self.scan(finish,sign=sign)
        # Include open-interval knots on both leaf sides. Mid-segment
        # points deliberately avoid rounding-dependent tie ownership.
        k=max(1,int(np.ceil(np.linalg.norm(delta)/spacing)))
        probe=np.unique(np.r_[np.linspace(0.,1.,k+1),cuts])
        error=0.
        forces=[]
        for t in probe:
            x=start+t*delta
            selections=np.flatnonzero(np.all((x>=self.mesh.lower-1e-13) &
                                      (x<=self.mesh.lower+self.mesh.h[:,None]+1e-13),axis=1))
            item=[]
            for leaf in selections:
                force,reference,witness,*_=self.scan(x,leaf,sign)
                scale=max(np.linalg.norm(reference),1./32**2)
                error=max(error,np.linalg.norm(force-reference)/scale,
                          np.linalg.norm(force-witness)/scale)
                item.append(force.tolist())
            forces.append(item)
        energy=final[3]-initial[3]
        return dict(force_error=float(error),work_error=float(abs(work+energy)/max(abs(energy),1./32)),
                    work=float(work),endpoint_energy_change=energy,force_samples=forces,
                    points=(start+probe[:,None]*delta).tolist(),
                    initial_partition=initial[-1],final_partition=final[-1])


def paths(geometry,h):
    if geometry!="uniform":
        lo,hi=map(np.array,PATCH[geometry])
        for d in range(3):
            corner=lo.copy()
            where=np.roll(np.arange(3),d)
            if geometry=="wall":
                corner[0]=hi[0]
            inward=np.where(corner==lo,1.,-1.)
            for dim in (1,2,3):
                x=corner.copy()
                free=where[dim:]
                x[free]=((lo+hi)/2)[free]+h/8
                direction=inward.copy()
                direction[free]=0.
                yield f"axis-{d}-codim-{dim}",x-.75*h*direction,x+.75*h*direction
    for d in range(3):
        x=(4.+2*h)*np.eye(3)[d]
        yield f"radial-{d}",x,4.*np.eye(3)[d]
    for name,(start,finish) in source_paths(geometry).items():
        yield name,start,finish
        if name=="wall-entry":
            yield "opposite-wall-entry",start*np.array([-1,1,1]),finish*np.array([-1,1,1])


def run(exports):
    results=[]
    for n in (4,8):
        fine=Poisson(ScalarChart(exports/f"uniform-{2*n}.tsv",2*n))
        h=16/n
        for geometry in GEOMETRIES:
            study=Poisson(ScalarChart(exports/f"{geometry}-{n}.tsv",n))
            for name,a,b in paths(geometry,h):
                for sign in (1,-1):
                    for reverse in (False,True):
                        start,finish=(b,a) if reverse else (a,b)
                        result=study.follow(start,finish,sign,h/16)
                        comparison=[fine.scan(np.array(x),sign=sign)[0].tolist() for x in result["points"]]
                        # Report absolute same-position differences with
                        # the reference on one ownership side, while
                        # retaining every resolved trace in force_samples.
                        delta=max(np.linalg.norm(np.array(s[0])-f)
                                  for s,f in zip(result["force_samples"],comparison) if s)
                        accounting=max(abs(result[k]-sign) for k in ("initial_partition","final_partition"))
                        results.append(dict(name=name,geometry=geometry,coarse_width=32/n,sign=sign,
                                            reverse=reverse,**result,max_uniform_fine_difference=float(delta),
                                            status="PASS" if max(result["force_error"],result["work_error"],accounting)<=TOL else "FAIL"))
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exports",type=Path)
    args=parser.parse_args()
    print(json.dumps(run(args.exports),indent=2,allow_nan=False))
