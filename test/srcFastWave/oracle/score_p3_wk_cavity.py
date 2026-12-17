#!/usr/bin/env python3
"""Cold loaded B1 cavity, independently evolved in Gaussian NORM.

The linked solve advances the real marker positions and uses the old total B
in the Lorentz response. The reference linearizes once around the quiet
Gauss-site positions and uniform guide. Changes in a shape or a magnetic
rotation multiply another first-order quantity. Freeze a sparse saddle
factor, then advance distinct particle velocities, E, and B for four steps.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy import linalg as la, sparse
from scipy.sparse.linalg import splu

from p3_b1_dynamics import FOUR_PI, Forms
from p3_b1_forms import hats
from p3_enriched_nodal import Mesh
from score_p3_b1_loaded import (file_hash, load_receipt, rebuild_trace, require,
                                skew_right)

DT = 1/8
GUIDE = np.array([0., 0., 1/8])
DENSITY = 1/64
AMPLITUDE = 2.5e-5/8
HISTORY = 1e-6
WORK = 1e-10
STEPS = 4
ROUNDING = 2.**-53


def seed(points):
    x, y, z = (points/16).T
    a, b, c = 1-x*x, 1-y*y, 1-z*z
    return np.array([-y*b*a*a*c*c, x*a*b*b*c*c, np.zeros_like(z)]).T


def maxabs(a):
    return float(np.max(np.abs(a))) if a.size else 0.


def independent_rows(vector_h, ns):
    """Use LAPACK QR on H^T and certify a well-resolved row count."""
    _, r, piv = la.qr(vector_h.T, pivoting=True, mode="economic")
    diag = abs(np.diag(r))
    rank = int(np.count_nonzero(diag > 1e-11*diag[0]))
    require(rank > 0 and rank == np.count_nonzero(diag > 1e-9*diag[0]),
            "cavity unresolved divergence rank")
    original = sparse.hstack([sparse.csr_matrix(vector_h),
                              sparse.csr_matrix((len(vector_h), ns))], format="csr")
    return original, original[piv[:rank]], float(diag[rank-1]/diag[0])


class Cavity:
    def __init__(self, chart, geometry):
        mesh = self.mesh = Mesh(chart, 8)
        self.nodal_lump = rebuild_trace(mesh)
        centres = mesh.lower+mesh.h[:, None]/2
        fine = (np.all(abs(centres)<8, axis=1) if geometry=="central"
                else np.zeros(mesh.nc, bool))
        require(len(mesh.h)==(960 if geometry=="central" else 512) and
                np.array_equal(mesh.h,np.where(fine,2.,4.)), "incorrect cavity mesh")
        forms = Forms(mesh)
        require(forms.integration_error<=1e-11, "independent curl and export differ")
        self.root = forms.root
        self.nv = nv = len(forms.root)
        self.ns = ns = int(sum(mesh.free_s))
        self.nd = nv+ns
        renorm = np.r_[1./forms.root, np.ones(ns)]
        self.mass = sparse.csr_matrix((forms.reference*renorm)*renorm[:, None])
        self.mass_root_diag = np.sqrt(self.mass.diagonal())
        self.curl = sparse.hstack((sparse.csr_matrix(forms.reference_c/forms.root),
                                   sparse.csr_matrix((3*mesh.nc,ns))), format="csr")
        self.all_h, self.h, self.h_gap = independent_rows(forms.div/forms.root, ns)
        self.q_factor = la.cho_factor((self.h@self.h.T).toarray())

        # Independent tensor quadrature supplies the equilibrium marker sites.
        # A site's represented charge magnitude is density times its weight.
        n,g,self.sites,weight,_ = mesh.assemble(2)
        self.gather = sparse.hstack((n[:, mesh.wind_free], g[:, mesh.free_s]),
                                    format="csr").multiply(renorm).tocsr()
        self.weights = DENSITY*weight[::3]
        self.rotations = [la.solve(np.eye(3)-a*skew_right(GUIDE), np.eye(3))
                          for a in (-8*DT,DT/2)]
        self.acceleration = (-8*DT,DT/2)
        r = -self.acceleration[0]*self.rotations[0]+self.acceleration[1]*self.rotations[1]
        response = sparse.kron(sparse.diags(self.weights), r, format="csr")
        self.a = self.mass+(DT/2)**2*(self.curl.T@self.curl) + \
                 FOUR_PI*(DT/2)*(self.gather.T@response@self.gather)
        factor = splu(sparse.bmat([[self.a,self.h.T],[self.h,None]],format="csc"))

        # A midpoint residual r changes the one-step extended state by
        # at most 2||r||_(M^-1). The symmetric part of A dominates M,
        # and the homogeneous field+particle midpoint preserves energy.
        # Roundoff-aware operator products below use extended precision.
        chol = la.cho_factor(self.mass.toarray())
        inverse_trace = float(np.trace(la.cho_solve(chol,np.eye(self.nd))))
        self.inverse_amplification = math.sqrt(inverse_trace)
        self.wall_gather, self.wall_normal = self.wall_samples(renorm)
        self.wall_tangent = ~self.wall_normal
        self.b_scale = np.repeat(np.sqrt(mesh.v),3)
        self.regions = {"wall":np.any(abs(centres)+mesh.h[:,None]/2==16.,axis=1)}
        # Count how many patch planes a leaf touches. A coarse leaf can
        # touch an edge or a corner even when its centre is outside.
        bounds = mesh.lower + mesh.h[:,None]
        touching = np.any(np.stack([mesh.lower==s for s in (-8.,8.)]+
                                   [bounds==s for s in (-8.,8.)]),axis=0)
        intersects = np.all((mesh.lower<=8.) & (bounds>=-8.),axis=1)
        for k,label in enumerate(("interface_face","interface_edge","interface_corner"),1):
            self.regions[label] = intersects & (touching.sum(axis=1)==k) if geometry=="central" else fine

        v = self.project(np.r_[seed(mesh.xyz[mesh.free_s]).ravel()*forms.root,
                               np.zeros(ns)])
        b = np.zeros(3*mesh.nc)
        velocity = [np.zeros_like(self.sites),np.zeros_like(self.sites)]
        self.e_reference = [v.copy()]
        self.b_reference = [b.copy()]
        self.ref_residual = 0.
        energy_error = 0.
        self.ref_error_enclosure = 0.
        amp = self.physical_amplification()
        wide = self.a.astype(np.longdouble)
        for _ in range(STEPS):
            free = sum(sign*(vel@rot.T) for sign,vel,rot in
                       zip((-1,1),velocity,self.rotations))
            j = self.gather.T@(self.weights[:,None]*free).ravel()
            rhs = self.mass@v+(DT/2)*self.curl.T@b-FOUR_PI*(DT/2)*j
            mid = self.project(factor.solve(np.r_[rhs,np.zeros(self.h.shape[0])])[:self.nd])
            row = self.project(np.asarray(wide@mid.astype(np.longdouble)-rhs,float))
            residual = la.norm(row)/la.norm(self.project(rhs))
            self.ref_residual=max(self.ref_residual,float(residual))
            # Allow for sparse-dot rounding of the reference RHS and
            # storage of the ordinary-double advanced coefficients.
            energy_error += 2*self.inverse_amplification*(la.norm(row)+
                64*ROUNDING*(la.norm(rhs)+la.norm(abs(self.a)@abs(mid))))
            self.ref_error_enclosure=max(self.ref_error_enclosure, float(amp*energy_error))
            e_mid = (self.gather@mid).reshape(-1,3)
            velocity = [2*((vel+a*e_mid)@rot.T)-vel for vel,a,rot in
                        zip(velocity,self.acceleration,self.rotations)]
            v = 2*mid-v
            b = b-DT*(self.curl@mid)
            self.e_reference.append(v.copy())
            self.b_reference.append(b.copy())
        require(self.ref_residual<1e-11, "unresolved cold cavity reference")

    def project(self, x):
        return x-self.h.T@la.cho_solve(self.q_factor,self.h@x)

    def physical_amplification(self):
        field = max(float(np.sqrt(self.gather.power(2).sum(axis=1)).max()),
                    float(np.sqrt(self.wall_gather.power(2).sum(axis=1)).max()))
        return max(field*self.inverse_amplification,1./float(self.b_scale.min()))

    def wall_samples(self, renorm):
        """Separate normal and tangential E on all actual exterior faces."""
        tables, normals = [], []
        q = (.5-.5/math.sqrt(3),.5+.5/math.sqrt(3))
        for leaf, lower in enumerate(self.mesh.lower):
            h = self.mesh.h[leaf]
            for axis in range(3):
                for side in (0,1):
                    if lower[axis]+side*h != (16. if side else -16.):
                        continue
                    for s in q:
                        for t in q:
                            w = np.zeros(3)
                            w[axis],w[(axis+1)%3],w[(axis+2)%3] = side,s,t
                            value,grad = self.mesh.evaluate(leaf,lower+h*w)
                            free = self.mesh.free_s
                            basis = np.column_stack((np.kron(value[free][None,:],np.eye(3)),
                                                     grad[:,free]))
                            tables.append(sparse.csr_matrix(basis*renorm))
                            normals.append(np.arange(3)==axis)
        return sparse.vstack(tables,format="csr"),np.asarray(normals).reshape(-1)

    def read(self, run, side, method, ranks):
        signed_amplitude = side*AMPLITUDE/2
        head, history = load_receipt(run/'b1-loaded.tsv', STEPS)
        require(head['method']==method and head['ranks']==ranks and
                head['dt']==DT and head['mode']=="laboratory" and
                head['nv']==self.nv and head['nh']==self.h.shape[0] and
                np.array_equal(head['GUIDE'],GUIDE) and not np.any(head['LIFT']),
                "wrong cavity dispatch or field clock")
        require(len(head['E0'])==self.nd and len(head['B0'])==len(self.b_scale)
                and not np.any(head['B0']), "bad initial cavity field size or B")
        require(maxabs(head['E0']/signed_amplitude-self.e_reference[0])<=1e-10,
                "incorrect projection of the grounded cavity seed")
        initial_energy = float(head['E0']@(self.mass@head['E0']))/(2*FOUR_PI)
        require(initial_energy>0., "zero incident cavity field energy")
        # Vector H applies the cell-average restriction on the vector
        # part. It is distinct from the weak scalar Gauss diagnostic.
        # The launch is neutral and has zero scalar potential; record
        # the weak divergence of its initialized vector field.
        initial_gauss = la.norm((self.mass@head['E0'])[self.nv:])/(FOUR_PI*abs(signed_amplitude))
        require(la.norm(self.all_h@head['E0'])<=1e-11*la.norm(head['E0']),
                "cavity seed violates original divergence constraint")
        e,b = [head['E0']],[head['B0']]
        residual, work_bound, work, particle_work, mover_error = 0.,0.,0.,0.,0.
        gather_error = current_error = 0.
        ampere_error, faraday_error = 0.,0.
        ids = None
        previous_v = None
        previous_x = None
        cold_sites = None
        guide_error = 0.
        for push in history:
            marker = sorted(push['particles'],key=lambda p:p['marker'])
            labels = np.array([p['marker'] for p in marker])
            require(len(marker)==len(self.sites)*2 and (ids is None or np.array_equal(labels,ids)),
                    "cavity marker loss or identity changed")
            ids = labels
            square = tuple(np.array([p[name] for p in marker]) for name in ('v0','v1','e','b','shift'))
            before,after,ep,bp,shift = square
            require(not np.any(shift), "cavity contains a relative current shift")
            q = np.array([p['q'] for p in marker])
            represented = np.array([p['charge'] for p in marker])
            pm = np.array([p['mass'] for p in marker])
            leaf = np.array([p['leaf'] for p in marker])
            x = np.array([p['x'] for p in marker])
            old = (self.mesh.trace.T@np.repeat(self.mesh.v[:,None]*
                   (b[-1]/self.b_scale).reshape(-1,3)/8,8,axis=0))/self.nodal_lump[:,None]+GUIDE
            lattice, site_species = np.divmod(labels-1,16)
            cell = 2*np.column_stack((lattice%16,(lattice//16)%16,lattice//256))-16
            h = self.mesh.h[leaf]
            represented_number=DENSITY*h**3/8
            require(np.array_equal(cell,self.mesh.lower[leaf]) and
                    np.array_equal(np.sign(q),2*(site_species%2)-1) and
                    np.all(abs(abs(represented)-represented_number)<=16*ROUNDING*represented_number),
                    "cavity marker chart, species or represented weight")
            if push['step']==1:
                octants=np.column_stack([(site_species//2>>d)&1 for d in range(3)])
                cold_sites = cell+h[:,None]*(.5+(2*octants-1)*.5/math.sqrt(3))
                require(maxabs(x-cold_sites)<=16*ROUNDING*16 and not np.any(before),
                        "quiet Gauss loading must be cold and co-located")
                require(np.array_equal(x[::2],x[1::2]) and
                        maxabs(represented[::2]+represented[1::2])<=
                        16*ROUNDING*maxabs(represented),
                        "cavity neutral launch needs matched particle pairs")
            else:
                require(np.array_equal(before,previous_v), "velocity epoch changed")
                require(maxabs(x-(previous_x+DT*before))<=16*ROUNDING*32,
                        "bracketed mover flight has the wrong clock")
                require(np.all(abs(x-cold_sites)<h[:,None]/16), "orbit left the compact launch leaf")
            previous_v=after
            previous_x=x
            shape, derivative = hats((x-cell)/h[:,None])
            derivative /= h[:,None,None]
            corner_b=(self.mesh.trace@old).reshape(-1,8,3)
            guide_error=max(guide_error,maxabs(np.einsum('lc,lcd->ld',shape,corner_b[leaf])-bp))
            vbar=(after+before)/2
            # Charge per particle times v_bar dot E is the mechanical
            # work in Gaussian units; B is absent from this contraction.
            dv=(q/pm)[:,None]*DT*(ep+np.cross(vbar,bp))
            mover_error=max(mover_error,maxabs((after-before)-dv)/abs(signed_amplitude))
            work_p=math.fsum((.5*(represented/q)*pm*
                             np.einsum('ij,ij->i',after+before,after-before)).tolist())
            particle_work=max(particle_work,abs(work_p))
            zmid, z, magnetic = push['MID'],push['E'],push['B']
            j = push['JLAB']
            require(np.array_equal(j,push['J']),"laboratory source receipt split")
            # Rebuild the actual moving-orbit gather and its transpose
            # at the launch point. Do not use the launch-frozen linear
            # reference shapes for this identity.
            free=self.mesh.free_s
            vector,scl=np.zeros((self.mesh.ns,3)),np.zeros(self.mesh.ns)
            vector[free] = (zmid[:self.nv]/self.root).reshape(-1,3)
            scl[free] = zmid[self.nv:]
            v_corner=(self.mesh.trace@vector).reshape(-1,8,3)
            s_corner=(self.mesh.trace@scl).reshape(-1,8)
            exact_e = (np.einsum('lc,lcd->ld',shape,v_corner[leaf]) +
                       np.einsum('lcd,lc->ld',derivative,s_corner[leaf]))
            gather_error=max(gather_error,maxabs(exact_e-ep)/abs(signed_amplitude))
            local_v,local_s=np.zeros((self.mesh.nc,8,3)),np.zeros((self.mesh.nc,8))
            transport=represented[:,None]*vbar
            np.add.at(local_v,leaf,shape[:,:,None]*transport[:,None,:])
            np.add.at(local_s,leaf,np.einsum('lcd,ld->lc',derivative,transport))
            jv=self.mesh.trace.T@local_v.reshape(-1,3)
            js=self.mesh.trace.T@local_s.ravel()
            independent_j=np.r_[jv[free].ravel()/self.root,js[free]]
            gross_current=math.fsum(abs(transport).ravel().tolist())
            current_error=max(current_error,la.norm(j-independent_j)/gross_current)
            magnetic_mid = (b[-1]+magnetic)/2
            electric_change = self.mass@(z-e[-1])
            magnetic_action=DT*self.curl.T@magnetic_mid
            curl_action=DT*self.curl@zmid
            current_action=FOUR_PI*DT*independent_j
            r_a = self.project(electric_change-magnetic_action+current_action)
            r_f = magnetic-b[-1]+curl_action
            # Certify the complete Maxwell rows in addition to their
            # work. A residual orthogonal to the fields can have zero
            # work. The Ampere denominator uses the gross endpoint,
            # curl and transported-charge scales in the same norm.
            norm_a = lambda v: la.norm(self.project(v)/self.mass_root_diag)
            scale_a = sum(norm_a(v) for v in
                          (self.mass@z,self.mass@e[-1],magnetic_action,current_action))
            scale_f = sum(la.norm(v) for v in (magnetic,b[-1],curl_action))
            ampere_error=max(ampere_error,norm_a(r_a)/scale_a)
            faraday_error=max(faraday_error,la.norm(r_f)/scale_f)
            residual=max(residual,push['reported_residual'])
            energy_change = (float((z+e[-1])@electric_change) +
                        float((magnetic+b[-1])@(magnetic-b[-1])))/(2*FOUR_PI)
            residual_work = (abs(float(zmid@r_a))+abs(float(magnetic_mid@r_f)))/FOUR_PI
            # All terms are measured relative to the initial perturbation
            # energy. Subtracting the guide removes a spurious large scale.
            work=max(work,abs(energy_change+work_p)/initial_energy)
            work_bound=max(work_bound,residual_work/initial_energy)
            b.append(magnetic)
            e.append(z)
        # Only a planted gradient fault may violate particle or work gates.
        require(guide_error<=1e-13, "old magnetic gather differs")
        require(particle_work>1e-8*initial_energy, "no resolved particle response")
        return dict(e=np.asarray(e),b=np.asarray(b),markers=len(ids),
                    residual=residual,initial_energy=initial_energy,
                    work=work,work_residual=work_bound,mover_error=mover_error,
                    gather_error=gather_error,current_error=current_error,
                    guide_error=guide_error,max_particle_work=particle_work,
                    ampere_error=ampere_error,faraday_error=faraday_error,
                    solve_columns=[step["columns"] for step in history],
                    initial_weak_gauss_per_amplitude=float(initial_gauss))

    def history_error(self, e, b, exp_e=None, exp_b=None):
        want_e = self.e_reference if exp_e is None else exp_e
        want_b = self.b_reference if exp_b is None else exp_b
        ef = (self.gather@(e-np.asarray(want_e)).T).T
        bf = (b-np.asarray(want_b))/self.b_scale
        wall = (self.wall_gather@(e-np.asarray(want_e)).T).T
        ret = {"electric":maxabs(ef),"magnetic":maxabs(bf),
               "wall_normal":maxabs(wall[:,self.wall_normal])}
        for name,mask in self.regions.items():
            if np.any(mask):
                ret[name+"_electric"]=maxabs(ef[:,np.repeat(mask,24)])
                ret[name+"_magnetic"]=maxabs(bf[:,np.repeat(mask,3)])
        return ret

    def score_pair(self, quartet):
        low, high = [
            [(quartet[j]['e']-quartet[-j]['e'])/(j*AMPLITUDE),
             (quartet[j]['b']-quartet[-j]['b'])/(j*AMPLITUDE)] for j in (1,2)]
        metrics=self.history_error(*high)
        lower=self.history_error(*low)
        finite=2*max(self.history_error(*high,*low).values())
        wall_tan=max(maxabs(((self.wall_gather@data['e'].T).T/AMPLITUDE)[:,self.wall_tangent])
                     for data in quartet.values())
        linked_solve=max(data['residual'] for data in quartet.values())
        work=max(data['work'] for data in quartet.values())
        work_residual=max(data['work_residual'] for data in quartet.values())
        mover=max(data['mover_error'] for data in quartet.values())
        gather=max(data['gather_error'] for data in quartet.values())
        current=max(data['current_error'] for data in quartet.values())
        ampere=max(data['ampere_error'] for data in quartet.values())
        faraday=max(data['faraday_error'] for data in quartet.values())
        columns=[n for data in quartet.values() for n in data["solve_columns"]]
        budget=finite+self.ref_error_enclosure
        passed = (max(metrics.values())<=HISTORY and max(lower.values())<=HISTORY
                  and budget<=HISTORY/4 and work+work_residual<=WORK
                  and max(wall_tan,mover,gather)<=1e-10
                  and max(linked_solve,current,ampere,faraday)<=1e-11)
        return dict(status="PASS" if passed else "FAIL",full_signed_history=metrics,
                    half_signed_history=lower,finite_amplitude_allowance=finite,
                    independent_reference_allowance=self.ref_error_enclosure,
                    total_history_allowance=budget,linked_solve=linked_solve,
                    max_wall_tangent=wall_tan,linked_wave_work=work,
                    work_residual_bound=work_residual,particle_mover_error=mover,
                    gather_error=gather,current_error=current,
                    independent_ampere_error=ampere,independent_faraday_error=faraday,
                    initial_weak_gauss_per_amplitude=max(v['initial_weak_gauss_per_amplitude']
                                                         for v in quartet.values()),
                    columns_per_push=[min(columns),max(columns)],
                    particles=quartet[2]['markers'],constraint_gap=self.h_gap,
                    reference_true_residual=self.ref_residual,nd=self.nd)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("campaign",type=Path)
    ap.add_argument("--geometry", choices=("uniform","central"),
                    help="score one geometry from a partially completed campaign")
    a=ap.parse_args()
    runs=a.campaign/"runs"
    out={}
    for geometry in ((a.geometry,) if a.geometry else ("uniform","central")):
        chart=runs/f"composite-{geometry}-1-2-none"/"b1-chart.tsv"
        model=Cavity(chart,geometry)
        digest=file_hash(chart)
        for method in ("native","composite"):
            for ranks in (1,4):
                name=f"{method}-{geometry}-{ranks}"
                quartet={}
                for amp in (-2,-1,1,2):
                    run=runs/f"{name}-{amp}-none"
                    require((run/"status").read_text().strip()=="0","unavailable linked cavity")
                    require(file_hash(run/"b1-chart.tsv")==digest,"cavity geometry changed")
                    data=model.read(run,amp,method,ranks)
                    quartet[amp]=data
                out[name]=model.score_pair(quartet)
        if geometry=="central":
            run=runs/"composite-central-1-2-gradient"
            require((run/"status").read_text().strip()=="0","gradient fault unavailable")
            data=model.read(run,2,"composite",1)
            wrong=model.history_error(data['e']/AMPLITUDE,data['b']/AMPLITUDE)
            # A distinct wall-normal detector compares the candidate with
            # a planted clamped normal on every actual exterior probe.
            correct_normal = (model.wall_gather@np.asarray(model.e_reference).T).T
            clamp=maxabs(correct_normal[:,model.wall_normal])
            detected=data['gather_error']>1e-10 or data['current_error']>1e-11
            out['missing_gradient_current']={"status":"PASS" if detected else "FAIL",
                                            "history_error":wrong,"wave_work":data['work'],
                                            "gather_error":data['gather_error'],
                                            "current_error":data['current_error']}
            out['clamped_wall_normal']={"status":"PASS" if clamp>HISTORY else "FAIL",
                                        "normalized_clamp_signal":clamp}
    print(json.dumps(out,indent=2,allow_nan=False))
    return int(any(r['status']!="PASS" for r in out.values()))


if __name__=="__main__":
    raise SystemExit(main())
