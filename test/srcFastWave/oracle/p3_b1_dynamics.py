#!/usr/bin/env python3
"""B1.3 and B1.4 local field-space experiments on exported AMPS charts.

E = N u + G_f p with a pinned vector trace and free Dirichlet scalar
gradients. R restricts u to the curl range in the lumped metric. S uses
zero cell-mean divergence on wall-free leaves. The discrete magnetic
field is a leaf average, stored here times sqrt(volume). The full
physical Gram includes N-G cross terms. Gaussian NORM, c=1.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg as la, sparse

from p3_b1_forms import (GEOMETRIES, HALF, PATCH, TOL, derivative, fold,
                         evaluate_poly, hats, leaf_moments, partition, polynomial, rule, tensor_blocks)
from p3_b1_wind_boundary import boundary_samples, source_paths
from p3_enriched_nodal import CORNERS, Mesh

FOUR_PI = 4*np.pi
PERIOD = 64.
OMEGA = 2*np.pi/PERIOD
STEPS = (1/8, 1/16)


def space(rows, complement=False):
    """Return orthonormal coordinates and check both requested rank cuts."""
    q, r, _ = la.qr(rows.T, mode="full", pivoting=True)
    diag = np.abs(np.diag(r))
    rank = np.count_nonzero(diag>diag[0]*1e-9)
    if rank != np.count_nonzero(diag>diag[0]*1e-11):
        raise ValueError("unresolved QR rank")
    return q[:, rank:] if complement else q[:, :rank]


class Forms:
    """Tensor-product Gram and geometric constraints on the master trace."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.free = mesh.trace[:, mesh.free_s]
        mass, stiff, mixed = tensor_blocks()
        self.k = fold(self.free, stiff, mesh.h).toarray()
        self.k_factor = la.cho_factor(self.k)
        self.m = sparse.kron(fold(self.free, mass, mesh.v), sparse.eye(3)).toarray()
        self.cross = np.stack([fold(self.free, local, mesh.h**2).toarray()
                               for local in mixed], axis=1).reshape(self.m.shape[0], -1)
        self.root = np.sqrt(mesh.d[mesh.wind_free])
        self.c = mesh.curl[:, mesh.wind_free]*np.repeat(np.sqrt(mesh.v),3)[:,None]
        signs = 2*CORNERS-1
        internal = np.all((mesh.lower > -HALF) & (mesh.lower+mesh.h[:,None] < HALF), axis=1)
        # Cell mean divergence follows from outward flux. The two faces
        # for each Cartesian derivative have four weights of +/-1/(4h).
        parts = [(sparse.kron(sparse.diags(.25/mesh.h), signs[:, d], format="csr")
                  @ self.free)[internal].toarray() for d in range(3)]
        self.div = np.stack(parts,axis=2).reshape(internal.sum(),-1)
        # A second integration samples the original field at three Gauss
        # points per direction. It supplies the full independent matrix,
        # including the mixed terms, for the time-domain row audit.
        n, g, _, w, curl = mesh.assemble(3)
        free_n, free_g = n[:, mesh.wind_free], g[:, mesh.free_s]
        basis = sparse.hstack((free_n, free_g), format="csr")
        self.reference = (basis.T @ basis.multiply(w[:, None])).toarray()
        self.integration_error = float(np.max(abs(curl-mesh.curl)))
        self.reference_c = curl[:,mesh.wind_free]*np.repeat(np.sqrt(mesh.v),3)[:,None]
        self.trace_basis = basis
        self.quadrature_weight = w

    def vector_coordinates(self, method):
        rows = self.c if method=="R" else self.div
        factor = space(rows/self.root, complement=method=="S")
        return factor/self.root[:,None]


class Advance:
    """Coupled midpoint reference and independent Schur/mode update.

    Eliminating p for nonzero frequencies gives W=M_uu-X K^-1 X^T.
    For each W-normalized curl eigenvector, electric and matching magnetic
    coefficients rotate by 2 atan(dt*omega/2). Treat free electric charge
    and any orthogonal magnetic component separately. The full-block
    solve uses independently integrated tensor forms and is compared at
    every step from the same incoming state as the mode update.
    """

    def __init__(self, forms, t, u=None):
        self.forms = forms
        self.t = t
        self.u = np.eye(len(forms.k)) if u is None else u
        self.x = t.T @ forms.cross @ self.u
        self.k = self.u.T @ forms.k @ self.u
        self.k_factor = la.cho_factor(self.k)
        self.project = la.cho_solve(self.k_factor, self.x.T)
        self.mass = t.T @ forms.m @ t
        self.c = forms.c @ t
        self.w = self.mass - self.x @ self.project
        rotation = self.c.T @ self.c
        lam, self.mode = la.eigh(rotation, self.w)
        if np.any(lam<=0):
            raise ValueError("unexpected curl-null vector apart from gradients")
        self.freq = np.sqrt(lam)
        self.magnetic = (self.c @ self.mode)/self.freq
        mode_residual = la.norm(rotation@self.mode-(self.w@self.mode)*lam, axis=0)
        mode_scale = (la.norm(rotation@self.mode,axis=0)+
                      la.norm(self.w@self.mode,axis=0)*lam)
        # Check an independent physical Gram and an unreduced generalized
        # eigenpair for each Schur mode. The scalar coefficient cancels
        # its electric projection onto the free gradients.
        embedding = la.block_diag(t,self.u)
        self.full = embedding.T @ forms.reference @ embedding
        self.full_c = np.column_stack((forms.reference_c@t, np.zeros((len(self.c),len(self.k)))))
        full_modes = np.vstack((self.mode,-self.project@self.mode))
        lhs = self.full_c.T @ (self.full_c @ full_modes)
        rhs = (self.full @ full_modes)*lam
        self.spectral_residual = float(max(np.max(mode_residual/mode_scale),
                                          np.max(la.norm(lhs-rhs,axis=0)/(la.norm(lhs,axis=0)+la.norm(rhs,axis=0)))))
        self.gram_difference = float(la.norm(self.full-np.block([[self.mass,self.x],[self.x.T,self.k]]))/
                                     la.norm(self.full))
        phase = np.arctan(self.freq/16)/np.arctan(np.sqrt(2)*np.pi/(32*16))
        self.spectrum = dict(vector_dofs=len(t.T), scalar_dofs=len(self.k),
                             slow=int(np.count_nonzero(phase<.5)), minimum_phase=float(phase[0]),
                             spectral_residual=self.spectral_residual,
                             gram_difference=self.gram_difference, curl_integration=forms.integration_error)

    def initial(self, loads):
        """L2 projection of prescribed smooth E with zero initial B."""
        v, g = loads
        p = la.cho_solve(self.k_factor,g)
        a = self.mode @ (self.mode.T @ (v-self.x@p))
        return a, p-self.project@a

    def step_series(self, dt, a0, p0, b0, v, g, wave_integral):
        """Advance on a fixed chart and audit all uneliminated equations.

        Columns of v and g are independent experiments. wave_integral
        scales their integrated 4 pi J for each step. The current enters
        Ampere with a minus sign. The p update enforces the scalar row,
        including its mixed electric mass and the full signed source.
        """
        nm, cases = v.shape
        steps = len(wave_integral)
        charge0 = p0+self.project@a0
        real = self.mode.T @ (self.w @ a0)
        imag = self.magnetic.T @ b0
        remaining = b0-self.magnetic@imag
        y = real+1j*imag
        load_s = la.cho_solve(self.k_factor,g)
        load_m = self.mode.T @ (v-self.x@load_s)
        a_mode = np.empty((nm,steps+1,cases))
        b_mode = np.empty_like(a_mode)
        a_mode[:,0], b_mode[:,0] = y.real, y.imag
        half = 1j*(dt/2)*self.freq[:,None]
        for i, sample in enumerate(wave_integral,1):
            y = ((1-half)*y-sample*load_m)/(1+half)
            a_mode[:,i], b_mode[:,i] = y.real, y.imag
        a = self.mode @ a_mode.reshape(nm,-1)
        b = self.magnetic @ b_mode.reshape(nm,-1)+np.tile(remaining,steps+1)
        p = np.tile(charge0,steps+1)-self.project@a-np.kron(
            np.r_[0.,np.cumsum(wave_integral)],load_s)
        e = np.vstack((a,p))
        em = .5*(e[:,:-cases]+e[:,cases:])
        bm = .5*(b[:,:-cases]+b[:,cases:])
        delta_e = e[:,cases:]-e[:,:-cases]
        impulse = np.kron(wave_integral,np.vstack((v,g)))

        # Full electric solve uses direct integration plus elimination of
        # Faraday, while the candidate used the Schur complement of the
        # scalar block and independent mode recurrences. Check midpoint
        # fields for every step, including after the drive has ceased.
        half_dt = dt/2
        m0 = self.full
        c0 = self.full_c
        factor = la.cho_factor(m0+half_dt**2*(c0.T@c0))
        solution = la.cho_solve(factor, m0@e[:,:-cases]+half_dt*c0.T@b[:,:-cases]-.5*impulse)
        b_full = b[:,:-cases]-half_dt*(c0@solution)
        ampere = m0 @ delta_e - dt*c0.T @ bm + impulse
        faraday = b[:,cases:]-b[:,:-cases]+dt*c0@em
        # Convert the electric residual to its dual energy norm. Normalize
        # errors by incident/peak energy or actual impulse, not guide B.
        gram = la.cholesky(m0,lower=True)
        dual = la.solve_triangular(gram,ampere,lower=True)
        energy = np.sum((gram.T@e)**2,axis=0)+np.sum(b*b,axis=0)
        scale = np.max(energy.reshape(-1,cases),axis=0)
        scale = np.tile(np.sqrt(np.maximum(scale,np.finfo(float).tiny)),steps)
        difference = np.sqrt(np.sum((gram.T@(solution-em))**2,axis=0)+
                             np.sum((b_full-bm)**2,axis=0))/scale
        work = energy[cases:]-energy[:-cases]+2*np.sum(em*impulse,axis=0)
        stats = dict(full_midpoint=float(np.max(difference)),
                     ampere=float(np.max(la.norm(dual,axis=0)/scale)),
                     faraday=float(np.max(la.norm(faraday,axis=0)/scale)),
                     work=float(np.max(abs(work)/scale**2)))
        return e,b,stats


def grad(p, axis):
    """Pad derivatives to a common tensor shape before adding polynomials."""
    result = np.zeros_like(p)
    dp = derivative(p, axis)
    result[tuple(slice(i) for i in dp.shape)] = dp
    return result


def curl(v):
    return np.array([grad(v[(d+2)%3],(d+1)%3)-grad(v[(d+1)%3],(d+2)%3)
                     for d in range(3)])


def manufactured(mesh):
    physical, rhs, target_b, norms, variants, fields = [], [], [], [], [], []
    for asymmetry in range(3):
        p = [[1.,0.,-2.,0.,1.,0.] for _ in range(3)]
        p[asymmetry] = [1.,.5,-2.,-1.,1.,.5]
        chi = polynomial(p)
        for axis in range(3):
            vector = np.zeros((3,*chi.shape))
            vector[axis] = chi
            e = curl(vector)
            b = -curl(e)/OMEGA
            # Faraday holds analytically. Ampere defines an externally
            # prescribed solenoidal current, independent of the chart
            # and of the field solver residual being tested.
            j4 = curl(b)+OMEGA*e
            physical.append(np.stack([mesh.trace.T@leaf_moments(v,mesh,True).ravel()
                                      for v in e],axis=1).ravel()[mesh.wind_free])
            rhs.append(np.stack([mesh.trace.T@leaf_moments(v,mesh,True).ravel()
                                 for v in j4],axis=1).ravel()[mesh.wind_free])
            target_b.append((np.stack([leaf_moments(v,mesh,False).ravel()
                                       for v in b],axis=1)/np.sqrt(mesh.v[:,None])).ravel())
            # Exact squared-field integrals on the box. In the scaled
            # variable integral x^k is 2/(k+1) for even k, zero otherwise.
            from scipy.signal import convolve
            norm = 0.
            for v in e:
                sq = convolve(v,v,mode="full",method="direct")
                w = [np.array([2/(k+1) if k%2==0 else 0. for k in range(n)]) for n in sq.shape]
                norm += float(np.einsum("i,j,k,ijk",*w,sq))*HALF**3
            norms.append(norm)
            variants.append([asymmetry,axis])
            fields.append(e)
    return np.array(physical).T,np.array(rhs).T,np.array(target_b).T,np.array(norms),variants,np.array(fields)


def region_observables(forms, geometry, fields):
    """Regional energy matrices from split, exactly integrated leaf pieces.

    Accumulate local Gram, continuum load and continuum norm first. The
    time history then needs only these quadratic forms, without saving
    all electric components at every space-time quadrature point.
    """
    mesh = forms.mesh
    lo, size, owner, masks = partition(mesh, [geometry] if geometry in PATCH else [])
    names = ("wall", geometry+"-band") if geometry in PATCH else ("wall", "plane")
    q, w = rule(6)
    ncase = len(fields)
    # Local order [24 vector coefficients, 8 scalar coefficients].
    vector_index = np.arange(24*mesh.nc).reshape(-1,24)
    scalar_index = 24*mesh.nc+np.arange(8*mesh.nc).reshape(-1,8)
    indices = np.hstack((vector_index,scalar_index))
    unit = np.eye(3)
    output={}
    for name in names:
        use = np.flatnonzero(masks[name])
        block = np.zeros((mesh.nc,32,32))
        load = np.zeros((mesh.nc,32,ncase))
        exact = np.zeros(ncase)
        mag_weight = np.zeros(mesh.nc)
        for i in range(0,len(use),48):
            subset = use[i:i+48]
            leaf = owner[subset]
            x = lo[subset,None,:]+size[subset,None,:]*q
            shape,g=hats((x-mesh.lower[leaf,None,:])/mesh.h[leaf,None,None])
            n= (shape[...,None,None]*unit).transpose(0,1,4,2,3).reshape(len(leaf),len(q),3,24)
            g= g.transpose(0,1,3,2)/mesh.h[leaf,None,None,None]
            basis=np.concatenate((n,g),axis=-1)
            vol=size[subset].prod(axis=1)
            weight=vol[:,None]*w
            target=np.stack([np.stack([evaluate_poly(p,x) for p in case],axis=2)
                             for case in fields],axis=-1)
            weighted=(basis*np.sqrt(weight)[:,:,None,None]).reshape(len(leaf),-1,32)
            truth=(target*np.sqrt(weight)[:,:,None,None]).reshape(len(leaf),-1,ncase)
            np.add.at(block,leaf,weighted.transpose(0,2,1)@weighted)
            np.add.at(load,leaf,weighted.transpose(0,2,1)@truth)
            np.add.at(mag_weight,leaf,vol/mesh.v[leaf])
            exact+=np.sum(truth**2,axis=(0,1))
        # Assemble a block-diagonal local Gram in [vector corners, scalar
        # corners] ordering, then publish one sparse physical Gram.
        vec=sparse.kron(forms.free,sparse.eye(3),format="csr")
        t=sparse.block_diag((vec,forms.free),format="csr")
        chart=sparse.coo_matrix((block.ravel(),(
            np.broadcast_to(indices[:,:,None],block.shape).ravel(),
            np.broadcast_to(indices[:,None,:],block.shape).ravel())),shape=(32*mesh.nc,)*2).tocsr()
        chart.eliminate_zeros()
        loads=np.zeros((32*mesh.nc,ncase))
        loads[indices.ravel()]=load.reshape(-1,ncase)
        output[name]=(t.T@chart@t,t.T@loads,exact,np.repeat(mag_weight,3))
    return output


def regional_errors(e,b,adv,regions,target_b,clock,dt):
    na=len(adv.mass)
    native=np.vstack((adv.t@e[:na],adv.u@e[na:]))
    cases=target_b.shape[1]
    results={}
    for name,(gram,load,exact,weight) in regions.items():
        e2=np.sum(native*(gram@native),axis=0).reshape(-1,cases)
        em=np.sum(native*np.tile(load,len(clock)),axis=0).reshape(-1,cases)
        shifted=b-np.tile(target_b,len(clock))*np.repeat(np.sin(OMEGA*clock),cases)
        b2=np.sum(weight[:,None]*shifted**2,axis=0).reshape(-1,cases)
        phase=np.cos(OMEGA*clock)[:,None]
        x2=np.maximum(0.,e2-2*phase*em+phase**2*exact)
        integral=lambda v: dt*(np.sum(v[1:-1],axis=0)+.5*(v[0]+v[-1]))
        results[name]=dict(error_e=np.sqrt(integral(x2)/(.5*PERIOD*exact)).tolist(),
                           error_b=np.sqrt(integral(b2)/(.5*PERIOD*(weight@(target_b**2)))).tolist())
    return results


def integrated_errors(e,b,adv,vector,magnetic,exact,clock,dt):
    """Time-weighted norms vs continuous E and exact leaf-average B."""
    n = len(adv.mass)
    cases = exact.size
    e2 = np.sum(e*(adv.full@e),axis=0).reshape(-1,cases)
    b2 = np.sum(b*b,axis=0).reshape(-1,cases)
    ev = np.sum(e[:n]*np.tile(vector,len(clock)),axis=0).reshape(-1,cases)
    bv = np.sum(b*np.tile(magnetic,len(clock)),axis=0).reshape(-1,cases)
    c,s = np.cos(OMEGA*clock)[:,None],np.sin(OMEGA*clock)[:,None]
    err_e = e2-2*c*ev+c*c*exact
    bnorm = np.sum(magnetic*magnetic,axis=0)
    err_b = b2-2*s*bv+s*s*bnorm
    integ = lambda v: dt*np.sum(v[1:-1],axis=0)+.5*dt*(v[0]+v[-1])
    return np.sqrt(integ(err_e)/integ(c*c*exact)),np.sqrt(integ(err_b)/integ(s*s*bnorm))


def prescribed(adv, geometry):
    """Nine-step prescribed-current histories with signed held-charge audit."""
    mesh = adv.forms.mesh
    vec, grad_i, delta, labels = [],[],[],[]
    for name,(start,finish) in source_paths(geometry).items():
        v,g = mesh.path(start,finish)
        end = np.diff(np.array([mesh.evaluate(mesh.leaf(x),x)[0] for x in (start,finish)]),
                      axis=0)[0]
        if abs(end.sum())>TOL or la.norm(g-end)>TOL:
            raise ArithmeticError("full endpoint charge/trace mismatch")
        for sign in (1,-1):
            vec.append(sign*v[mesh.wind_free])
            grad_i.append(sign*g[mesh.free_s])
            delta.append(sign*end[mesh.free_s])
            labels.append([name,sign])
    v,g,d = np.array(vec).T,np.array(grad_i).T,np.array(delta).T
    result=[]
    for dt in STEPS:
        e,b,stats = adv.step_series(dt,np.zeros_like(adv.t.T@v),
                                    np.zeros_like(adv.u.T@g),np.zeros((len(adv.c),v.shape[1])),
                                    FOUR_PI*(adv.t.T@v),FOUR_PI*(adv.u.T@g),
                                    np.r_[1.,np.zeros(8)])
        # By the weak Gauss equation, G^T E = -4 pi (q_new-q_old).
        na=len(adv.mass)
        held = -(adv.x.T@e[:na]+adv.k@e[na:])/FOUR_PI
        expected=np.tile(adv.u.T@d,9)
        gap=held[:,v.shape[1]:]-expected
        full_k=adv.forms.cross.T@adv.t
        physical=-(full_k@e[:na]+adv.forms.k@adv.u@e[na:])/FOUR_PI
        physical_error=la.norm(physical[:,v.shape[1]:]-np.tile(d,9),axis=0)/np.tile(la.norm(d,axis=0),9)
        active=la.norm(gap,axis=0)/np.tile(la.norm(d,axis=0),9)
        closure=np.max(active.reshape(9,-1),axis=0)
        mismatch=np.max(physical_error.reshape(9,-1),axis=0)
        for i,label in enumerate(labels):
            result.append(dict(path=label,dt=dt,error=float(closure[i]),full_error=float(mismatch[i]),
                               stats=stats,slow_band_peak=None if not adv.spectrum["slow"] else
                               float(np.max(np.sum((adv.mode[:,:adv.spectrum["slow"]].T @
                                                    adv.w@e[:na,i::v.shape[1]])**2+
                                                   (adv.magnetic[:,:adv.spectrum["slow"]].T@
                                                    b[:,i::v.shape[1]])**2,axis=0)))))
    return result


def run_mesh(exports,geometry,n):
    mesh=Mesh(exports/f"{geometry}-{n}.tsv",n)
    forms=Forms(mesh)
    v,j,b_target,norm,labels,fields=manufactured(mesh)
    regions=region_observables(forms,geometry,fields)
    normal, _, _=boundary_samples(mesh)
    pinned=la.null_space(normal,rcond=1e-11)
    report={}
    for method in ("R","S","pinned"):
        adv=Advance(forms,forms.vector_coordinates("R" if method=="pinned" else method),
                    u=pinned if method=="pinned" else None)
        result=dict(spectrum=adv.spectrum, prescribed=prescribed(adv,geometry))
        if method!="pinned":
            ncase=v.shape[1]
            source=adv.t.T@j
            projected=adv.t.T@v
            z=np.zeros((len(adv.k),ncase))
            start=adv.initial((projected,z))
            b0=np.zeros_like(b_target)
            trials=[]
            for dt in STEPS:
                clock=np.arange(round(PERIOD/dt)+1)*dt
                impulse=(np.cos(OMEGA*clock[:-1])-np.cos(OMEGA*clock[1:]))/OMEGA
                e,b,stats=adv.step_series(dt,*start,b0,source,z,impulse)
                err_e,err_b=integrated_errors(e,b,adv,projected,b_target,norm,clock,dt)
                na=len(adv.mass)
                gauss=adv.x.T @ e[:na]+adv.k @ e[na:]
                gauss_error=float(np.max(la.norm(gauss,axis=0))/
                                  max(np.linalg.norm(adv.x),np.linalg.norm(adv.k)))
                trials.append(dict(dt=dt,error_e=err_e.tolist(),error_b=err_b.tolist(),
                                   gauss_error=gauss_error,stats=stats,
                                   regions=regional_errors(e,b,adv,regions,b_target,clock,dt)))
            # A non-vacuous dropped cross-block test, and a current fault
            # using the original independently integrated source in Ampere.
            mixed = np.linalg.norm(adv.x)
            e,b,unforced=adv.step_series(STEPS[0],*start,b0,0.*source,z,np.array([1.]))
            kick=source*(1.-np.cos(OMEGA*STEPS[0]))/OMEGA
            wrong_current=float(la.norm(kick)/la.norm(source))
            residual=la.norm(adv.full@(e[:,ncase:]-e[:,:ncase])-
                             STEPS[0]*adv.full_c.T@(.5*(b[:,ncase:]+b[:,:ncase]))+
                             np.vstack((kick,z)))/la.norm(source)
            result.update(trials=trials,labels=labels,
                          best=np.sqrt(1-np.sum(projected*start[0],axis=0)/norm).tolist(),
                          faults=dict(omit_cross_relative=float(mixed/la.norm(adv.full)),
                                      omitted_current=float(residual),expected_current=wrong_current))
        report[method]=result
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exports",type=Path)
    p.add_argument("geometry",choices=GEOMETRIES)
    args=p.parse_args()
    print(json.dumps({n:run_mesh(args.exports,args.geometry,n) for n in (4,8)},indent=2,
                     allow_nan=False))


if __name__=="__main__":
    main()
