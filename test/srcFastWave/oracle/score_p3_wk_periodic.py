#!/usr/bin/env python3
"""Score the opt-in linked enriched torus against independent Bloch modes.

The reference linearizes the cold quiet lattice. It integrates the
periodic Q1 functions within one leaf, solves each frozen Fourier block
directly, and evolves its own marker velocities in the fixed guide.
The linked checks separately use the actual moving sites and old B.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from p3_b1_forms import CORNERS, hats, rule
from p3_wk_periodic_reference import DENSITY, DT, GUIDE, SPECIES, modal_actions, skew
from score_p3_b1_loaded import file_hash, load_receipt, require


PERIOD = 4
STEPS = 4
CARRIER = 1e-6
FOUR_PI = 4*np.pi
HARMONIC = np.array([5/16, -7/32, 11/64])
MODES = {"axial": ((1, 0, 0), np.array([0, 1, .25])),
         "oblique": ((1, 1, 0), np.array([-1, 1, .25]))}


def maximum(values):
    return float(np.max(np.abs(values)))


def modal_history(mode, polarization, lower, points):
    gather, curl, mass, volume = modal_actions(PERIOD, mode, 1.)
    angles = 2*np.pi*np.asarray(mode)/PERIOD
    shape, _ = hats(points)
    wave = shape@np.exp(1j*(CORNERS@angles))
    seed = wave[:, None]*polarization
    flat = gather.reshape(-1, mass.shape[0])
    electric = linalg.lstsq(flat, seed.ravel())[0]
    require(maximum(flat@electric-seed.ravel())<=1e-13, "Fourier launch violates divergence")
    magnetic = np.zeros(3, complex)
    velocity = [np.zeros_like(seed) for _ in SPECIES]
    step_half = DT/2
    rotation = [linalg.inv(np.eye(3)+step_half*q/m*skew((0.,0.,GUIDE))) for q,m in SPECIES]
    response = sum(DENSITY*step_half*q*q/m*r for (q,m),r in zip(SPECIES,rotation))
    matrix = mass+step_half**2*curl.conj().T@curl+FOUR_PI*step_half*np.einsum(
        "p,pdi,df,pfj->ij",volume,gather.conj(),response,gather)
    phase = np.exp(1j*(lower@angles))
    history_e, history_b, history_v = [], [], []
    residual = 0.
    for step in range(STEPS+1):
        ep = np.einsum("pdi,i->pd",gather,electric)
        history_e.append((phase[:,None,None]*ep).real)
        history_b.append((phase[:,None]*magnetic).real)
        history_v.append((phase[:,None,None,None]*np.stack(velocity,axis=1)).real)
        if step==STEPS:
            break
        free = sum(q*(v@r.T) for (q,_),r,v in zip(SPECIES,rotation,velocity))
        rhs = mass@electric+step_half*curl.conj().T@magnetic-FOUR_PI*step_half*DENSITY*np.einsum(
              "p,pdi,pd->i",volume,gather.conj(),free)
        mid = linalg.solve(matrix,rhs)
        residual = max(residual,float(linalg.norm(matrix@mid-rhs)/linalg.norm(rhs)))
        sample = np.einsum("pdi,i->pd",gather,mid)
        velocity = [2*(v+step_half*q/m*sample)@r.T-v
                    for (q,m),r,v in zip(SPECIES,rotation,velocity)]
        electric = 2*mid-electric
        magnetic -= DT*curl@mid
    require(residual<=1e-13,"unresolved periodic Fourier solve")
    return tuple(map(np.asarray,(history_e,history_b,history_v))),residual


class Torus:
    def __init__(self, path):
        rows = {"N": [],"L": [],"P": [],"C": []}
        for line in path.read_text().splitlines():
            label,*entries=line.split()
            rows[label].append(tuple(map(float,entries)))
        n=PERIOD**3
        nodes,leaves=map(np.asarray,(rows["N"],rows["L"]))
        require(nodes.shape==(n,4) and leaves.shape==(n,4) and
                np.all(nodes[:,3]==1) and np.all(leaves[:,3]==2),"wrong uniform torus chart")
        xyz,lower=(value[:,:3]/2+PERIOD/2 for value in (nodes,leaves))
        require(np.all(xyz==np.rint(xyz)) and np.all(lower==np.rint(lower)),
                "off-lattice torus chart")
        self.lower=lower.astype(int)
        lut={tuple(point):i for i,point in enumerate(xyz.astype(int))}
        expected=set(np.ndindex((PERIOD,)*3))
        require(lut.keys()==expected and {tuple(p) for p in self.lower}==expected,
                "incomplete torus physical chart")
        wrapped=(self.lower[:,None,:]+CORNERS)%PERIOD
        self.corner=np.asarray([lut[tuple(p)] for p in wrapped.reshape(-1,3)]).reshape(n,8)
        require(rows["P"]==[(8*l+c,j,1.) for l,cs in enumerate(self.corner)
                            for c,j in enumerate(cs)],"periodic master identification")
        self.points,_=rule(2)
        self.shape,self.gradient=hats(self.points)
        derivative=np.mean(self.gradient,axis=0)
        self.curl=np.zeros((3*n,3*n))
        constraints=np.zeros((n+1,4*n))
        for leaf,corners in enumerate(self.corner):
            for corner,master in enumerate(corners):
                self.curl[3*leaf:3*leaf+3,3*master:3*master+3]+=skew(derivative[corner])
                constraints[leaf,3*master:3*master+3]+=derivative[corner]
        observed=np.zeros_like(self.curl)
        for row,col,value in rows["C"]:
            observed[int(row),int(col)]+=value
        require(maximum(observed-self.curl)<=1e-14,"periodic curl action")
        constraints[-1,3*n:]=1/n
        self.constraints=constraints
        _,singular,right=linalg.svd(constraints,full_matrices=False)
        self.normal=right[singular>1e-12*singular[0]]
        self.n=n
        self.gauss_index=np.asarray([np.argmin(np.linalg.norm(
                self.points-np.where((q>>np.arange(3))&1,
                                  .5+.5/np.sqrt(3),.5-.5/np.sqrt(3)),axis=1))
                                    for q in range(8)])

    def electric(self, coefficients, corners, shape, gradient):
        vector=coefficients[:3*self.n].reshape(-1,3)[corners]
        scalar=coefficients[3*self.n:][corners]
        return (np.einsum("...c,...cd->...d",shape,vector) +
                np.einsum("...cd,...c->...d",gradient,scalar))

    def scatter(self, vector, corners, shape, gradient):
        # Every adjoining leaf scatters to the same periodic master.
        # Charge transports the three vector weights and the gradient
        # test action, with no duplicate row on an image cell.
        vs,gs=np.zeros((self.n,3)),np.zeros(self.n)
        vector_terms=shape[...,None]*vector[...,None,:]
        cells=np.broadcast_to(corners,vector_terms.shape[:-1])
        np.add.at(vs,cells,vector_terms)
        np.add.at(gs,cells,np.einsum("...cd,...d->...c",gradient,vector))
        return np.r_[vs.ravel(),gs]

    def project(self, residual):
        return residual-self.normal.T@(self.normal@residual)

    def read(self, directory, ranks):
        head,history=load_receipt(directory/"b1-loaded.tsv",STEPS)
        n=self.n
        require(head["method"]=="composite" and head["ranks"]==ranks and
                head["mode"]=="laboratory" and head["dt"]==DT and head["nv"]==3*n and
                head["nh"]==len(self.normal) and np.array_equal(head["GUIDE"],[0,0,GUIDE])
                and not np.any(head["LIFT"]),"wrong linked torus receipt")
        e,b=head["E0"],head["B0"].reshape(-1,3)
        require(len(e)==4*n and len(b)==n and not np.any(b),"wrong torus initial fields")
        eg=self.electric(e,self.corner[:,None,:],self.shape,self.gradient)
        es,bs,us=[eg],[b],[np.zeros((n,8,2,3))]
        energy_limit=float(np.sum(eg**2)/(16*FOUR_PI))
        errors=dict(ampere=0.,faraday=0.,constraint=0.,mover=0.,gather=0.,magnetic_gather=0.,
                    current=0.,wave_work=0.,residual_work=0.,linked_residual=0.)
        previous_x,previous_v=None,None
        labels=np.arange(1,16*n+1)
        leaf_id,slot=np.divmod(labels-1,16)
        slot,qsign=np.divmod(slot,2)
        lower=np.column_stack((leaf_id%PERIOD,leaf_id//PERIOD%PERIOD,leaf_id//PERIOD**2))
        exact_x=lower+self.points[self.gauss_index[slot]]
        for push in history:
            particles=sorted(push["particles"],key=lambda p:p["marker"])
            require(np.array_equal([p["marker"] for p in particles],labels),"periodic marker identity")
            leaf=np.array([p["leaf"] for p in particles])
            x,before,bp,shift,em,after=[np.array([p[key] for p in particles])
                                      for key in ("x","v0","b","shift","e","v1")]
            x=x+PERIOD/2
            q,m,charge=[np.array([p[key] for p in particles]) for key in ("q","mass","charge")]
            require(np.array_equal(self.lower[leaf],lower) and not np.any(shift) and
                    np.array_equal(np.sign(q),2*qsign-1) and
                    maximum(np.abs(charge)-DENSITY/8)<=2e-17,"periodic quiet load or frame")
            if previous_x is None:
                require(maximum(x-exact_x)<=2e-14 and not np.any(before),"wrong periodic quiet sites")
            else:
                require(np.array_equal(before,previous_v) and
                        maximum(x-(previous_x+DT*before)%PERIOD)<=2e-14,"periodic mover flight")
            previous_x,previous_v=x,after
            s,g=hats(x-lower)
            corners=self.corner[leaf]
            old_b=np.zeros_like(b)
            np.add.at(old_b,self.corner,b[:,None,:]/8*np.ones((1,8,1)))
            old_b[:,2]+=GUIDE
            expected_b=np.einsum("lc,lcd->ld",s,old_b[corners])
            mid,z,B=push["MID"],push["E"],push["B"].reshape(-1,3)
            mean_v=(after+before)/2
            known_e=self.electric(mid,corners,s,g)
            transport=charge[:,None]*mean_v
            j=self.scatter(transport,corners,s,g)
            require(np.array_equal(push["J"],push["JLAB"]),"periodic laboratory current")
            new_eg=self.electric(z,self.corner[:,None,:],self.shape,self.gradient)
            bmid=(B+b)/2
            d_e=self.scatter((new_eg-eg)/8,self.corner[:,None,:],self.shape,self.gradient)
            curl_t=np.r_[self.curl.T@bmid.ravel(),np.zeros(n)]
            a_res=self.project(d_e-DT*curl_t+FOUR_PI*DT*j)
            f_res=B-b+DT*(self.curl@mid[:3*n]).reshape(-1,3)
            field_energy=(np.sum((new_eg+eg)*(new_eg-eg))/8+
                          np.sum((B+b)*(B-b)))/(2*FOUR_PI)
            work=float(np.sum((m*charge/q)[:,None]*mean_v*(after-before)))
            constraints=np.vstack((self.constraints@z,self.constraints@mid))
            checks=dict(ampere=linalg.norm(a_res)/(linalg.norm(eg)/np.sqrt(8)),
                        faraday=linalg.norm(f_res)/(linalg.norm(eg)/np.sqrt(8)),
                        constraint=maximum(constraints)/CARRIER,
                        mover=maximum(after-before-DT*(q/m)[:,None]*(em+np.cross(mean_v,bp)))/CARRIER,
                        gather=maximum(known_e-em)/CARRIER,magnetic_gather=maximum(bp-expected_b),
                        current=linalg.norm(j-push["J"])/np.sum(np.abs(transport)),
                        wave_work=abs(field_energy+work)/energy_limit,
                        residual_work=(abs(mid@a_res)+abs(np.sum(bmid*f_res)))/(FOUR_PI*energy_limit),
                        linked_residual=push["reported_residual"])
            errors={k:float(max(errors[k],v)) for k,v in checks.items()}
            e,b,eg=z,B,new_eg
            kinetic=np.zeros((n,8,2,3))
            kinetic[leaf,self.gauss_index[slot],qsign]=after
            es.append(eg)
            bs.append(b)
            us.append(kinetic)
        return tuple(map(np.asarray,(es,bs,us))),errors


def score(campaign, label, ranks):
    runs={s:campaign/"runs"/f"{label}-{ranks}-{s}" for s in (-2,-1,1,2)}
    chart=runs[2]/"b1-chart.tsv"
    model=Torus(chart)
    digest=file_hash(chart)
    data={}
    for side,path in runs.items():
        require((path/"status").read_text().strip()=="0" and file_hash(path/"b1-chart.tsv")==digest,
                "incomplete periodic matrix or changed chart")
        data[side]=model.read(path,ranks)
    mode,polarization=MODES[label]
    wave,w_res=modal_history(mode,polarization,model.lower,model.points)
    mean,m_res=modal_history((0,0,0),HARMONIC,model.lower,model.points)
    reference=[w+m for w,m in zip(wave,mean)]
    fitted=[[(p-n)/(scale*CARRIER) for p,n in zip(data[scale][0],data[-scale][0])]
            for scale in (1,2)]
    full_fit,half_fit=fitted[1],fitted[0]
    history=[maximum(x-y) for x,y in zip(full_fit,reference)]
    half_errors=[maximum(x-y) for x,y in zip(half_fit,reference)]
    mean_history=np.max(np.abs(np.mean(full_fit[0]-reference[0],axis=(1,2))),axis=0)
    finite_amplitude=2*max(maximum(x-y) for x,y in zip(full_fit,half_fit))
    checks={k:max(row[1][k] for row in data.values()) for k in data[2][1]}
    field_rows=("ampere","faraday","current","linked_residual")
    particle_checks=("constraint","mover","gather","magnetic_gather")
    passed=(max(history+half_errors+mean_history.tolist())<=1e-6 and finite_amplitude<=2.5e-7 and
            max(checks[k] for k in field_rows)<=1e-11 and
            max(checks[k] for k in particle_checks)<=1e-10 and
            checks["wave_work"]+checks["residual_work"]<=1e-10)
    names=("electric","magnetic","velocity")
    return dict(status="PASS" if passed else "FAIL", history=dict(zip(names,history)),
                half_amplitude_history=dict(zip(names,half_errors)),
                mean_electric_history_error=dict(zip("xyz",mean_history.tolist())),
                finite_amplitude_allowance=finite_amplitude,modal_residual=max(w_res,m_res),checks=checks)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign",type=Path)
    parser.add_argument("--mode",action="append",choices=MODES)
    parser.add_argument("--ranks",type=int,action="append",choices=(1,4))
    args=parser.parse_args()
    out={f"{mode}-{ranks}":score(args.campaign,mode,ranks)
         for mode in (args.mode or MODES) for ranks in (args.ranks or (1,4))}
    print(json.dumps(out,indent=2,allow_nan=False))
    return int(any(row["status"]!="PASS" for row in out.values()))


if __name__=="__main__":
    raise SystemExit(main())
