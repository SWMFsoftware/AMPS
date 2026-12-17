#!/usr/bin/env python3
"""Uniform periodic reference frequencies for the enriched WK field space.

Linearize the cold full-orbit plasma at rest. The two-point tensor
Gauss lattice exactly integrates products of Q1 shapes and gradients.
At first order, displacements and the magnetic perturbation multiply
other perturbations in the particle rows. Only the guide field rotates
the first-order velocity. All units are Gaussian NORM with c=1.
"""
import json

import numpy as np
from scipy import linalg

from p3_b1_forms import CORNERS, hats, rule


GUIDE = 1/8
DENSITY = 1/32
SPECIES = ((-1., 1/16), (1., 1.))
DT = 1/8


def skew(vector):
    x, y, z = vector
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def modal_actions(period, mode, width):
    theta = 2*np.pi*np.asarray(mode)/period
    corner_phase = np.exp(1j*(CORNERS@theta))
    points, quadrature = rule(2)
    nodal, gradient = hats(points)
    derivative = (quadrature @ np.einsum('pcd,c->pd', gradient, corner_phase))/width
    if np.linalg.norm(derivative)<1e-13/width:
        vector_space = np.eye(3)
    else:
        vector_space = linalg.null_space(derivative.reshape(1, 3))
    wave_shape = nodal @ corner_phase
    gather = wave_shape[:,None,None]*vector_space
    curl = skew(derivative)@vector_space
    if any(mode):
        # Each nonconstant Bloch potential has zero mean on the full
        # torus. Its leaf-sided derivative has zero curl, while retaining
        # the full electric Gram cross terms with the vector basis.
        phi = np.einsum('pcd,c->pd',gradient,corner_phase)/width
        gather = np.concatenate((gather, phi[:,:,None]), axis=2)
        curl = np.column_stack((curl, np.zeros(3)))
    volume = width**3
    mass = volume*np.einsum('p,pde,pdf->ef',quadrature,gather.conj(),gather)
    return gather, curl, mass, quadrature*volume


def reference(period, mode, width):
    gather, curl, mass, volume = modal_actions(period, mode, width)
    cell_volume = width**3
    electric = mass.shape[0]
    magnetic = slice(electric,electric+3)
    size = electric+3+3*len(gather)*len(SPECIES)
    action = np.zeros((size,size),dtype=complex)
    metric = np.zeros_like(action)
    metric[:electric,:electric] = mass/(4*np.pi)
    metric[magnetic,magnetic] = cell_volume*np.eye(3)/(4*np.pi)
    action[:electric,magnetic] = linalg.solve(mass,cell_volume*curl.conj().T)
    action[magnetic,:electric] = -curl
    offset = electric+3
    for charge,mass_species in SPECIES:
        omega_c = charge*GUIDE/mass_species
        for sample,weight in zip(gather,volume*DENSITY):
            marker = slice(offset,offset+3)
            action[:electric,marker] = -4*np.pi*charge*weight*linalg.solve(mass,sample.conj().T)
            action[marker,:electric] = charge/mass_species*sample
            action[marker,marker] = -skew((0.,0.,omega_c))
            metric[marker,marker] = mass_species*weight*np.eye(3)
            offset += 3

    # In energy coordinates the generator is skew-Hermitian. Its Cayley
    # transform is the exact linear implicit-midpoint orbit/field step.
    root = linalg.cholesky(metric)
    scaled = root@action@linalg.solve_triangular(root,np.eye(size))
    defect = float(linalg.norm(scaled+scaled.conj().T)/linalg.norm(scaled))
    if defect>1e-12:
        raise ValueError('periodic plasma reference violates its energy metric')
    identity = np.eye(size)
    update = linalg.solve(identity-DT*scaled/2,identity+DT*scaled/2)
    midpoint_defect=float(linalg.norm(update.conj().T@update-identity)/size)
    modes,vectors = linalg.eigh(1j*scaled)
    dynamic = modes>1e-8
    if not np.any(dynamic) or midpoint_defect>1e-12:
        raise ValueError('unresolved periodic response or invalid midpoint norm')
    wave_index = np.flatnonzero(dynamic)[np.argmax(np.sum(abs(vectors[magnetic,dynamic])**2,axis=0))]
    frequency = modes[wave_index]
    phase = 2*np.arctan(DT*frequency/2)
    eigenvector = vectors[:,wave_index]
    span=64
    advanced = np.linalg.matrix_power(update,span)@eigenvector
    history_error = float(linalg.norm(advanced-np.exp(-1j*span*phase)*eigenvector))
    if history_error>1e-11:
        raise ValueError('periodic midpoint history differs from its mode phase')
    magnetic_fraction=float(np.sum(abs(eigenvector[magnetic])**2))
    return dict(period=period, mode=mode, cell_width=width, frequency=float(frequency),
                midpoint_frequency=float(phase/DT), magnetic_energy_fraction=magnetic_fraction,
                field_coefficients=electric, generator_defect=defect,
                midpoint_defect=midpoint_defect, history_error=history_error)


if __name__=='__main__':
    # Keep one physical wavelength and reduce h. The oblique mode has
    # twice the x wavenumber and exercises asymmetric mixed derivatives.
    data=[reference(n,mode,24/n) for n in (24,48,96) for mode in ((1,0,0),(2,1,1))]
    print(json.dumps(dict(status='PASS', scope='uniform linear periodic reference',
                          linked_propagation='SKIPPED', results=data),indent=2))
