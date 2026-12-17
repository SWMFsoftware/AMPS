#!/usr/bin/env python3
"""Score the linked mixed periodic pilot using an independently rebuilt trace.

The linear reference freezes the quiet Gauss sites and old guide.
It integrates the physical field Gram and material response, uses an
SVD of the full periodic constraints, and advances its own trajectory.
Separate linked identities use the actual moving particle positions and B.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from p3_b1_forms import CORNERS, hats, rule
from p3_wk_periodic_reference import DENSITY, DT, GUIDE, SPECIES, skew
from score_p3_b1_loaded import file_hash, load_receipt, require
from score_p3_wk_periodic import CARRIER, FOUR_PI, STEPS, maximum


SIDE = 8
PATCH = SIDE//2


class MixedTorus:
    def __init__(self, path):
        records={name:[] for name in "NLPC"}
        for line in path.read_text().splitlines():
            label,*entries=line.split()
            records[label].append(tuple(map(float,entries)))
        nodes,leaves=np.asarray(records["N"]),np.asarray(records["L"])
        self.nc,self.ns=len(leaves),len(nodes)
        require((self.nc,self.ns)==(120,90),"mixed torus leaf/master census")
        xyz=nodes[:,:3]+SIDE/2
        self.lower=leaves[:,:3]+SIDE/2
        self.width=leaves[:,3]
        self.volume=self.width**3
        self.root=self.volume**.5
        self.lump=nodes[:,3]
        coarse=np.asarray(list(np.ndindex((PATCH,)*3)))*2
        coarse=coarse[np.any(coarse>=PATCH,axis=1)]
        expected={(tuple(p),2) for p in coarse}
        expected.update((p,1) for p in np.ndindex((PATCH,)*3))
        require({(tuple(p),h) for p,h in zip(self.lower,self.width)}==expected,
                "wrong periodic patch or physical leaf set")
        lookup={tuple(p):i for i,p in enumerate(xyz)}
        require(len(lookup)==self.ns,"duplicated periodic master")
        corners=(self.lower[:,None,:]+self.width[:,None,None]*CORNERS).reshape(-1,3)
        trace=np.zeros((len(corners),self.ns))
        # Independently find the coarse cells incident on each physical
        # corner, using a wrapped relative coordinate on the torus.
        # Restrict their trilinear shape to every touching fine vertex.
        # Any incident candidates must give the identical dyadic trace.
        for i,p in enumerate(corners%SIDE):
            relative=((p-coarse)%SIDE)/2
            incident=np.flatnonzero(np.all(relative<=1,axis=1))
            candidates=[]
            for cell in incident:
                value,_=hats(relative[cell:cell+1])
                candidates.append({lookup[tuple(x)]:float(w) for x,w in
                                   zip((coarse[cell]+2*CORNERS)%SIDE,value[0]) if w})
            if candidates:
                require(all(row==candidates[0] for row in candidates),
                        "inconsistent oracle coarse trace")
                for j,w in candidates[0].items():
                    trace[i,j]=w
            else:
                trace[i,lookup[tuple(p)]]=1.
        exported=np.zeros_like(trace)
        for i,j,w in records["P"]:
            exported[int(i),int(j)]+=w
        require(np.array_equal(exported,trace) and
                np.array_equal(trace.T@np.repeat(self.volume/8,8),self.lump),
                "wrong periodic hanging trace or nodal volumes")
        self.trace=sparse.csr_matrix(trace)
        self.vector_scale=np.repeat(np.sqrt(self.lump),3)
        self.points,weights=rule(2)
        self.site_mass=(self.volume[:,None]*weights).ravel()
        leaf=np.repeat(np.arange(self.nc),8)
        self.gather,_=self.samples(leaf,np.tile(self.points,(self.nc,1)))
        self.mass=(self.gather.T@self.gather.multiply(np.repeat(self.site_mass,3)[:,None])).toarray()
        _,gradient=hats(self.points)
        mean=np.einsum("q,qcd->cd",weights,gradient)
        derivatives=[sparse.kron(sparse.diags(1/self.width),mean[:,d],format="csr")@self.trace
                     for d in range(3)]
        basis=np.eye(3)
        curl=sparse.csr_matrix((3*self.nc,3*self.ns))
        for d in range(3):
            a,b=(d+1)%3,(d+2)%3
            curl+=sparse.kron(derivatives[a],np.outer(basis[d],basis[b]),format="csr")
            curl-=sparse.kron(derivatives[b],np.outer(basis[d],basis[a]),format="csr")
        given=np.zeros(curl.shape)
        for i,j,w in records["C"]:
            given[int(i),int(j)]+=w
        require(maximum(curl.toarray()-given)<=1e-14,"wrong independent mixed periodic curl")
        weighted_curl=curl.multiply(np.repeat(self.root,3)[:,None]).multiply(1/self.vector_scale)
        self.curl=sparse.hstack((weighted_curl,sparse.csr_matrix((3*self.nc,self.ns))),format="csr")
        divergence=sum(sparse.kron(d,basis[i:i+1],format="csr") for i,d in enumerate(derivatives))
        divergence=divergence.toarray()/self.vector_scale
        self.constraint=linalg.block_diag(divergence,self.lump[None,:]/SIDE**3)
        _,singular,right=linalg.svd(self.constraint,full_matrices=False)
        self.normal=right[singular>1e-11*singular[0]]
        self.space=linalg.null_space(self.constraint,rcond=1e-11)
        require(self.space.shape==(360,251) and len(self.normal)==109,"mixed periodic rank")
        samples=np.cos(xyz@(2*np.pi*np.array([2.,1.,1.])/SIDE))
        vector=(samples[:,None]*np.array([1.,-1.,-1.])/3).ravel()*self.vector_scale
        self.seed=np.r_[vector,np.zeros(self.ns)]
        self.seam=np.any((self.lower==0) | (self.lower+self.width[:,None]==SIDE),axis=1)
        self.gauss_index=np.asarray([np.argmin(np.linalg.norm(
            self.points-np.where((q>>np.arange(3))&1,
                                 .5+.5/np.sqrt(3),.5-.5/np.sqrt(3)),axis=1)) for q in range(8)])

    def samples(self, leaf, position):
        shape,grad=hats(position)
        rows=np.repeat(np.arange(len(leaf)),8)
        columns=(8*leaf[:,None]+np.arange(8)).ravel()
        size=(len(leaf),8*self.nc)
        node=sparse.csr_matrix((shape.ravel(),(rows,columns)),shape=size)@self.trace
        vector=sparse.kron(node,np.eye(3),format="csr").multiply(1/self.vector_scale)
        scalar=sparse.csr_matrix(((grad/self.width[leaf,None,None]).ravel(),
              (np.repeat(rows,3)*3+np.tile(np.arange(3),len(rows)),
               np.repeat(columns,3))),shape=(3*len(leaf),8*self.nc))@self.trace
        return sparse.hstack((vector,scalar),format="csr"),node

    def project(self,value):
        return value-self.normal.T@(self.normal@value)

    def reference(self):
        qspace=self.space
        gather=(self.gather@qspace).reshape(-1,3,qspace.shape[1])
        curl=self.curl@qspace
        mass=qspace.T@self.mass@qspace
        half=DT/2
        rotation=[linalg.inv(np.eye(3)+half*q/m*skew((0.,0.,GUIDE))) for q,m in SPECIES]
        charge_shape=sum(half*q*q/m*r for (q,m),r in zip(SPECIES,rotation))
        response=DENSITY*np.einsum("p,pdi,df,pfj->ij",self.site_mass,gather,
                                  charge_shape,gather,optimize=True)
        matrix=mass+half*half*curl.T@curl+FOUR_PI*half*response
        factor=linalg.lu_factor(matrix)
        z=qspace.T@self.seed
        magnetic=np.zeros(3*self.nc)
        velocity=[np.zeros((len(gather),3)) for _ in SPECIES]
        e,b,v=[],[],[]
        residual=0.
        energy_error=0.
        initial=float(z@mass@z)/(2*FOUR_PI)
        for step in range(STEPS+1):
            e.append((gather@z).reshape(self.nc,8,3))
            b.append(magnetic.reshape(-1,3)/self.root[:,None])
            v.append(np.stack(velocity,axis=1).reshape(self.nc,8,2,3))
            if step==STEPS:
                break
            free=sum(q*(p@r.T) for (q,_),p,r in zip(SPECIES,velocity,rotation))
            current=DENSITY*np.einsum("p,pdi,pd->i",self.site_mass,gather,free,optimize=True)
            rhs=mass@z+half*(curl.T@magnetic)-FOUR_PI*half*current
            mid=linalg.lu_solve(factor,rhs)
            residual=max(residual,float(linalg.norm(matrix@mid-rhs)/linalg.norm(rhs)))
            field=gather@mid
            velocity=[2*(p+half*q/m*field)@r.T-p
                      for (q,m),p,r in zip(SPECIES,velocity,rotation)]
            z=2*mid-z
            magnetic=magnetic-DT*(curl@mid)
            energy=float(z@mass@z+magnetic@magnetic)/(2*FOUR_PI)
            for (_,m),p in zip(SPECIES,velocity):
                energy+=m*DENSITY*np.sum(self.site_mass[:,None]*p*p)/2
            energy_error=max(energy_error,abs(energy-initial)/initial)
        require(max(residual,energy_error)<=1e-12,"mixed periodic reference residual or work")
        return tuple(map(np.asarray,(e,b,v))),residual,float(energy_error)

    def read(self,path,ranks,sign):
        head,history=load_receipt(path/"b1-loaded.tsv",STEPS)
        require(head["method"]=="composite" and head["ranks"]==ranks and head["mode"]=="laboratory" and
                head["dt"]==DT and head["nv"]==3*self.ns and head["nh"]==len(self.normal) and
                np.array_equal(head["GUIDE"],[0.,0.,GUIDE]) and not np.any(head["LIFT"]),
                "wrong linked mixed periodic layout or clocks")
        z,magnetic=head["E0"],head["B0"]
        require(len(z)==4*self.ns and len(magnetic)==3*self.nc and not np.any(magnetic),
                "mixed periodic launch field shapes")
        require(maximum(z/(sign*CARRIER/2)-self.project(self.seed))<=1e-11,
                "wrong weighted projection of the linked seed")
        old_energy=float(z@self.mass@z)/(2*FOUR_PI)
        e=[(self.gather@z).reshape(self.nc,8,3)]
        b=[magnetic.reshape(self.nc,3)/self.root[:,None]]
        v=[np.zeros((self.nc,8,2,3))]
        previous_x,previous_v=None,None
        errors={}
        for push in history:
            records=sorted(push["particles"],key=lambda p:p["marker"])
            labels=np.asarray([p["marker"] for p in records])
            require(len(labels)==16*self.nc and len(np.unique(labels))==len(labels),
                    "lost or duplicated mixed periodic particles")
            lattice,slot=np.divmod(labels-1,16)
            slot,species=np.divmod(slot,2)
            lower=np.column_stack((lattice%SIDE,lattice//SIDE%SIDE,lattice//SIDE**2))
            leaf=np.array([p["leaf"] for p in records])
            require(np.array_equal(lower,self.lower[leaf]),"mixed periodic orbit left the launch cell")
            q,m,charge=[np.array([p[key] for p in records]) for key in ("q","mass","charge")]
            x,before,old_b,shift,field,after=[np.array([p[key] for p in records])
                for key in ("x","v0","b","shift","e","v1")]
            x+=SIDE/2
            require(np.array_equal(np.sign(q),2*species-1) and not np.any(shift) and
                    maximum(np.abs(charge)-DENSITY*self.volume[leaf]/8)<=1e-16,
                    "wrong mixed periodic species weights or current")
            if previous_x is None:
                launch=lower+self.width[leaf,None]*self.points[self.gauss_index[slot]]
                require(maximum(x-launch)<=2e-14 and not np.any(before),
                        "wrong mixed periodic quiet loading")
            else:
                require(np.array_equal(before,previous_v) and
                        maximum(x-(previous_x+DT*before)%SIDE)<=2e-14,"mixed periodic mover flight")
            previous_x,previous_v=x,after
            particle,node=self.samples(leaf,(x-lower)/self.width[leaf,None])
            master_b=(self.trace.T@np.repeat(b[-1]*self.volume[:,None]/8,8,axis=0))/self.lump[:,None]
            master_b[:,2]+=GUIDE
            expected_b=node@master_b
            mid,next_z,next_b=push["MID"],push["E"],push["B"]
            known_e=(particle@mid).reshape(-1,3)
            mean_v=(after+before)/2
            transport=charge[:,None]*mean_v
            j=particle.T@transport.ravel()
            require(np.array_equal(push["J"],push["JLAB"]),"mixed periodic laboratory current")
            delta=self.mass@(next_z-z)
            bmid=(next_b+magnetic)/2
            ampere=self.project(delta-DT*(self.curl.T@bmid)+FOUR_PI*DT*j)
            faraday=next_b-magnetic+DT*(self.curl@mid)
            wave_change=((next_z+z)@delta+(next_b+magnetic)@(next_b-magnetic))/(2*FOUR_PI)
            work=float(np.sum((m*charge/q)[:,None]*mean_v*(after-before)))
            scale=linalg.norm(self.gather@z)/np.sqrt(8)
            checks=dict(ampere=linalg.norm(ampere)/scale,faraday=linalg.norm(faraday)/scale,
                divergence_and_gauge=maximum(self.constraint@mid)/CARRIER,
                mover=maximum(after-before-DT*(q/m)[:,None]*(field+np.cross(mean_v,old_b)))/CARRIER,
                gather=maximum(known_e-field)/CARRIER,magnetic_gather=maximum(old_b-expected_b),
                current=linalg.norm(j-push["J"])/np.sum(np.abs(transport)),
                wave_work=abs(wave_change+work)/old_energy,
                residual_work=(abs(mid@ampere)+abs(bmid@faraday))/(FOUR_PI*old_energy),
                linked_residual=push["reported_residual"])
            errors={k:float(max(errors.get(k,0.),value)) for k,value in checks.items()}
            z,magnetic=next_z,next_b
            e.append((self.gather@z).reshape(self.nc,8,3))
            b.append(magnetic.reshape(self.nc,3)/self.root[:,None])
            kinetic=np.zeros((self.nc,8,2,3))
            kinetic[leaf,self.gauss_index[slot],species]=after
            v.append(kinetic)
        return tuple(map(np.asarray,(e,b,v))),errors


def score(root, ranks, torus, reference, digest):
    reference_fields,reference_residual,reference_energy=reference
    records={}
    for s in (-2,-1,1,2):
        run=root/"runs"/f"mixed-{ranks}-{s}"
        require((run/"status").read_text().strip()=="0" and file_hash(run/"b1-chart.tsv")==digest,
                "incomplete mixed periodic matrix or changed chart")
        records[s]=torus.read(run,ranks,s)
    low,high=[[(p-n)/(i*CARRIER) for p,n in zip(records[i][0],records[-i][0])] for i in (1,2)]
    full=[maximum(p-q) for p,q in zip(high,reference_fields)]
    half=[maximum(p-q) for p,q in zip(low,reference_fields)]
    finite=2*max(maximum(p-q) for p,q in zip(high,low))
    seam=maximum((high[0]-reference_fields[0])[:,torus.seam])
    checks={k:max(v[1][k] for v in records.values()) for k in records[2][1]}
    field=("ampere","faraday","current","linked_residual")
    particle=("divergence_and_gauge","mover","gather","magnetic_gather")
    passed=(max(full+half)<=1e-6 and finite<=2.5e-7 and max(checks[k] for k in field)<=1e-11 and
            max(checks[k] for k in particle)<=1e-10 and
            checks["wave_work"]+checks["residual_work"]<=1e-10)
    names=("electric","magnetic","velocity")
    return dict(status="PASS" if passed else "FAIL",history=dict(zip(names,full)),
                half_amplitude_history=dict(zip(names,half)),finite_amplitude_allowance=finite,
                seam_band_electric_error=seam,reference_residual=reference_residual,
                reference_energy_error=reference_energy,checks=checks)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign",type=Path)
    parser.add_argument("--ranks",type=int,action="append",choices=(1,4))
    args=parser.parse_args()
    chart=args.campaign/"runs"/f"mixed-{(args.ranks or (1,4))[0]}-2"/"b1-chart.tsv"
    model=MixedTorus(chart)
    reference=model.reference()
    digest=file_hash(chart)
    out={f"mixed-{ranks}":score(args.campaign,ranks,model,reference,digest)
         for ranks in (args.ranks or (1,4))}
    print(json.dumps(out,indent=2,allow_nan=False))
    return int(any(row["status"]!="PASS" for row in out.values()))


if __name__=="__main__":
    raise SystemExit(main())
