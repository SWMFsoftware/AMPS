"""Replay common scalar functions on three fixed-AMR crossing histories."""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from fo_amr_coupled_crossing import Q, Reference, TICK


def weights(ref, points):
    """Expand quadratic leaf vertex functions at physical points."""
    indices=ref.owners(points)
    lower=np.array([ref.leaves[i].lower for i in indices])
    size=np.array([ref.leaves[i].size for i in indices])
    t=(points/TICK-lower)/size[:,None]
    a=np.stack(((1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)),axis=-1)
    d=np.stack((4*t-3,4-8*t,4*t-1),axis=-1)/(TICK*size[:,None,None])
    tensor=np.einsum("pi,pj,pk->pijk",a[:,0],a[:,1],a[:,2]).reshape(-1,27)
    gradient=[]
    for axis in range(3):
        terms=[d[:,k] if k==axis else a[:,k] for k in range(3)]
        gradient.append(np.einsum("pi,pj,pk->pijk",*terms).reshape(-1,27))
    return indices,tensor,np.stack(gradient,axis=1)


def evaluate(ref, coefficient, points):
    index,w,d=weights(ref,points)
    local=(ref.trace[0][0]@coefficient).reshape(-1,27)[index]
    return np.einsum("pi,pi->p",w,local),np.einsum("pdi,pi->pd",d,local)


def lift(source,target,coefficient):
    vertices=np.array([key[1] for key in target.trace[0][1]])*TICK
    # The scalar polynomial is continuous. At the outer limit select the
    # last physical interior leaf while retaining the exact vertex value.
    interior=np.minimum(vertices,np.nextafter(8.,0.))
    indices=source.owners(interior)
    local=(source.trace[0][0]@coefficient).reshape(-1,27)[indices]
    lows=np.array([source.leaves[i].lower for i in indices])
    widths=np.array([source.leaves[i].size for i in indices])
    t=(vertices/TICK-lows)/widths[:,None]
    a=np.stack(((1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)),axis=-1)
    return np.einsum("pi,pj,pk,pijk->p",a[:,0],a[:,1],a[:,2],local.reshape(-1,3,3,3))


def vertex(ref,point):
    key=((),tuple(int(p/TICK) for p in point),0)
    coeff=np.zeros(len(ref.trace[0][1]))
    coeff[ref.trace[0][1].index(key)]=1.
    return coeff


def receipt(path):
    data=np.fromfile(path/"coupled.f64",dtype="<f8")
    version,ne,nb,steps=map(int,data[:4])
    if version!=2:
        raise ValueError("grid ledger expects the probe-enabled V2 packets")
    return data[8+5*ne+nb:].reshape(steps,-1)[:,-320:].reshape(steps,2,8,20)


def weak_defect(ref, coeff, trajectory, dt):
    result=[]
    for old, current in zip(trajectory,trajectory[1:]):
        x0=old[0,:,6:9]
        x1=current[0,:,6:9]
        x2=current[1,:,6:9]
        q0,_=evaluate(ref,coeff,x0)
        q2,_=evaluate(ref,coeff,x2)
        _,grad=evaluate(ref,coeff,x1)
        vbar=.5*(current[0,:,9:12]+current[1,:,9:12])
        # Divide throughout by one marker charge W. Preserve signs per
        # marker before a sum over species can hide a transfer error.
        result.append(Q*(.5*(q2-q0)-dt*np.einsum("pi,pi->p",grad,vbar)))
    return np.array(result)


def rational_defect(ref, coefficient, trajectory, dt):
    """Evaluate the same path ledger exactly on the stored binary64 inputs."""
    f = Fraction
    # All traces and all selected fixture vertex coefficients are dyadic
    # and their small products/sums are exactly representable in binary64.
    local=(ref.trace[0][0]@coefficient).reshape(-1,27)

    def sample(x):
        entries=[]
        for point, index in zip(x,ref.owners(x)):
            cell=ref.leaves[index]
            pt=[(f(float(v))*4-lo)/cell.size for v,lo in zip(point,cell.lower)]
            phi=[((1-u)*(1-2*u),4*u*(1-u),u*(2*u-1)) for u in pt]
            deriv=[tuple(v*4/cell.size for v in (4*u-3,4-8*u,4*u-1)) for u in pt]
            value, gradient=f(0),[f(0)]*3
            for idx,weight in zip(product(range(3),repeat=3),local[index]):
                if weight==0.:
                    continue
                a,b,c=idx
                w=f(float(weight))
                value+=w*phi[0][a]*phi[1][b]*phi[2][c]
                for axis in range(3):
                    i,j=(axis+1)%3,(axis+2)%3
                    gradient[axis]+=w*deriv[axis][idx[axis]]*phi[i][idx[i]]*phi[j][idx[j]]
            entries.append((value,gradient))
        return entries

    result=[]
    for before,current in zip(trajectory,trajectory[1:]):
        q0=sample(before[0,:,6:9])
        q2=sample(current[1,:,6:9])
        mid=sample(current[0,:,6:9])
        for p in range(8):
            speed=[(f(float(a))+f(float(b)))/2
                   for a,b in zip(current[0,p,9:12],current[1,p,9:12])]
            contraction=sum(a*b for a,b in zip(speed,mid[p][1]))
            result.append(int(Q[p])*((q2[p][0]-q0[p][0])/2-f(dt)*contraction))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign",type=Path)
    args=p.parse_args()
    output=[]
    refs={m:Reference(m) for m in ("coarse","mixed","fine")}
    for geom in ("x","y","z","edge","corner"):
        normal={"y":1,"z":2}.get(geom,0)
        point=[2.,2.,2.]
        point[normal]=4.
        if geom in ("edge","corner"):
            point[1]=4.
            if geom=="corner":
                point[2]=4.
        coarse,mixed,fine=(refs[k] for k in ("coarse","mixed","fine"))
        coarse_phi=vertex(coarse,point)
        coarse_on_mixed=lift(coarse,mixed,coarse_phi)
        coarse_on_fine=lift(coarse,fine,coarse_phi)
        native_mixed=vertex(mixed,point)
        mixed_on_fine=lift(mixed,fine,native_mixed)
        native_fine=vertex(fine,point)
        for dt,direction in product((.125,.0625),(-1,1)):
            suffix=f"-{dt}-{geom}-{direction}-driven-1-equal-none-60"
            hist={m:receipt(args.campaign/(m+suffix)) for m in refs}
            d_coarse_on_path=weak_defect(coarse,coarse_phi,hist["mixed"],dt)
            d_mixed_same=weak_defect(mixed,coarse_on_mixed,hist["mixed"],dt)
            d_fine_same=weak_defect(fine,coarse_on_fine,hist["mixed"],dt)
            d_mixed=weak_defect(mixed,native_mixed,hist["mixed"],dt)
            d_mixed_lift_same=weak_defect(fine,mixed_on_fine,hist["mixed"],dt)
            d_mixed_fine=weak_defect(fine,mixed_on_fine,hist["fine"],dt)
            d_fine=weak_defect(fine,native_fine,hist["fine"],dt)
            common_error=float(max(np.max(abs(d_coarse_on_path-d_mixed_same)),
                                   np.max(abs(d_coarse_on_path-d_fine_same)),
                                   np.max(abs(d_mixed-d_mixed_lift_same))))
            d0=rational_defect(coarse,coarse_phi,hist["mixed"],dt)
            dm=rational_defect(mixed,native_mixed,hist["mixed"],dt)
            equality=(d0==rational_defect(mixed,coarse_on_mixed,hist["mixed"],dt)
                      ==rational_defect(fine,coarse_on_fine,hist["mixed"],dt)
                      and dm==rational_defect(fine,mixed_on_fine,hist["mixed"],dt))
            # This arithmetic allowance bounds the diagnostic's difference
            # from the exact evaluation, separately from the proof of the
            # equality of the two real-arithmetic path operators.
            binary_error=float(np.max(np.abs(d_mixed.ravel()-np.array(dm,dtype=float))))
            output.append(dict(geometry=geom,dt=dt,direction=direction,
                               vertex=point,max_same_path=common_error,
                               trajectory_signed=(d_mixed-d_mixed_fine).tolist(),
                               shape_signed=(d_mixed_fine-d_fine).tolist(),
                               rational_identity=equality,binary_error=binary_error,
                               pass_identity=bool(equality and
                               max(common_error,binary_error)<=128*np.finfo(float).eps)))
    print(json.dumps(output,indent=2))
    return not all(row["pass_identity"] for row in output)


if __name__=="__main__":
    raise SystemExit(main())
