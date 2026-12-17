#!/usr/bin/env python3
"""Independent compact mixed-mesh reference for a loaded periodic pilot.

Integrate the consistent electric mass at Gauss sites on the real
periodic hanging-corner trace. Eliminate cell-mean vector divergence
and fix the volume-weighted scalar mean. Advance cold magnetized linear
particles at their equilibrium sites with a directly factored midpoint
system. The curl acts on vector fields and stores volume-scaled B.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from p3_b1_forms import hats, rule
from p3_wk_periodic_reference import DENSITY, DT, GUIDE, SPECIES, skew
from p3_wk_periodic_spectrum import chart_records, sparse_rows


def advance(side, chart, steps):
    nodes, leaves = map(np.asarray, (chart['N'], chart['L']))
    ns,nc = len(nodes),len(leaves)
    width=leaves[:,3]
    volume=width**3
    trace=sparse_rows(chart['P'],(8*nc,ns))
    points,weights=rule(2)
    n,g=hats(points)
    # Each derivative is a polynomial on the unwrapped cell. The
    # periodic seam joins nodal coefficients through the trace only.
    sampled=sparse.kron(sparse.eye(nc),n,format='csr')@trace
    gradient=[sparse.kron(sparse.diags(1/width),g[:,:,d],format='csr')@trace for d in range(3)]
    mean_grad=[sparse.kron(sparse.eye(nc),weights[None,:],format='csr')@op for op in gradient]
    axes=np.eye(3)
    h=sum(sparse.kron(op,axes[d:d+1],format='csr') for d,op in enumerate(mean_grad))
    vector=linalg.null_space(h.toarray(),rcond=1e-11)
    scalar=linalg.null_space(nodes[:,3][None,:],rcond=1e-11)
    expected_curl=sparse.csr_matrix((3*nc,3*ns))
    for d in range(3):
        i,j=(d+1)%3,(d+2)%3
        expected_curl+=sparse.kron(mean_grad[i],np.outer(axes[d],axes[j]),format='csr')
        expected_curl-=sparse.kron(mean_grad[j],np.outer(axes[d],axes[i]),format='csr')
    production=sparse_rows(chart['C'],expected_curl.shape)
    curl_error=float(np.max(abs((production-expected_curl).data),initial=0.))
    if curl_error>1e-12:
        raise ValueError('periodic mean curl disagrees with the reference quadrature')
    curl=np.column_stack((np.sqrt(np.repeat(volume,3))[:,None]*(expected_curl@vector),
                          np.zeros((3*nc,scalar.shape[1]))))
    gv=(sparse.kron(sampled,axes,format='csr')@vector).reshape(-1,3,vector.shape[1])
    gs=np.stack([op@scalar for op in gradient],axis=1)
    gather=np.concatenate((gv,gs),axis=2)
    w=(volume[:,None]*weights[None,:]).ravel()
    physical_mass=np.einsum('p,pij,pik->jk',w,gather,gather,optimize=True)
    represented=DENSITY*w
    half=DT/2
    response=np.zeros_like(physical_mass)
    rotation=[]
    for charge,mass in SPECIES:
        a=half*charge/mass
        r=linalg.solve(axes+a*skew((0.,0.,GUIDE)),axes)
        rotation.append(r)
        response+=a*charge*np.einsum('p,pij,ik,pkl->jl',represented,gather,r,gather,optimize=True)
    matrix=physical_mass+half**2*(curl.T@curl)+4*np.pi*half*response
    factor=linalg.lu_factor(matrix)

    # Set one oblique transverse carrier against the coarse-fine patch.
    # Project its trigonometric nodal samples into the resolved space
    # before evolving. The scalar potential and guide perturbation
    # start at zero, and the quiet species have equal represented number.
    wave=2*np.pi*np.array((2.,1.,1.))/side
    polarization=axes[0]-wave[0]*wave/(wave@wave)
    z=np.r_[vector.T@(np.cos(nodes[:,:3]@wave)[:,None]*polarization).ravel(),
            np.zeros(scalar.shape[1])]
    magnetic=np.zeros(3*nc)
    velocity=[np.zeros((len(gather),3)) for _ in SPECIES]
    energy0=float(z@physical_mass@z)/(8*np.pi)
    observations=[]
    for step in range(1,steps+1):
        current=np.zeros(len(z))
        for (charge,_),r,v in zip(SPECIES,rotation,velocity):
            current+=charge*np.einsum('p,pij,pi->j',represented,gather,v@r.T,optimize=True)
        rhs=physical_mass@z+half*(curl.T@magnetic)-4*np.pi*half*current
        middle=linalg.lu_solve(factor,rhs)
        residual=float(linalg.norm(matrix@middle-rhs)/linalg.norm(rhs))
        field=gather@middle
        for s,((charge,mass),r) in enumerate(zip(SPECIES,rotation)):
            velocity[s]=2*((velocity[s]+half*charge/mass*field)@r.T)-velocity[s]
        z=2*middle-z
        magnetic-=DT*(curl@middle)
        energy=float(z@physical_mass@z+magnetic@magnetic)/(8*np.pi)
        energy+=sum(.5*mass*np.sum(represented*np.sum(v*v,axis=1))
                    for (_,mass),v in zip(SPECIES,velocity))
        defect=float(abs(energy-energy0)/energy0)
        if residual>1e-11 or defect>1e-11:
            raise ValueError('mixed periodic midpoint reference missed its gate')
        observations.append(dict(step=step,relative_residual=residual,relative_energy_defect=defect,
                                 electric_norm=float(np.sqrt(z@physical_mass@z)),
                                 magnetic_norm=float(linalg.norm(magnetic))))
    return dict(status='PASS',scope='offline compact mixed periodic loaded reference',
                electric_dimension=len(z),masters=ns,leaves=nc,curl_error=curl_error,
                physical_steps=observations,linked_mixed_propagation='SKIPPED')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('charts',type=Path)
    args=parser.parse_args()
    mixed=[(side,chart) for side,base,chart in chart_records(args.charts) if base==2]
    if len(mixed)!=1:
        raise ValueError('expected one mixed periodic reference chart')
    print(json.dumps(advance(*mixed[0],steps=4),indent=2))
