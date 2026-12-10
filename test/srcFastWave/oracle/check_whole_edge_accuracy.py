"""Run fixed-DOF wave comparisons and independent whole-edge moment/flux controls.

The packet is the compact AMPS periodic test at its original physical
amplitude and propagation distance. Error is pointwise against the analytic
cold wave in incident carrier units. The separate Cartesian algebra control
uses arbitrary cochains; this excites closed-surface and curl tests that a
plane wave with only B_z cannot exercise.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from compact_packet import continuum, continuum_history, history, observe, observer_control
from whole_edge_reconstruction import WholeEdgeLine
from whole_edge_modes import axial_calibration, dispersion


def max_abs(values):
    return float(np.max(np.abs(values)))


def topology():
    # Include abrupt 2:1 changes and the periodic seam in the moment and
    # commutator checks. Here faces align along whole coordinate planes.
    h = np.array([1., 1., .5, .5, 1., 1.])
    line = WholeEdgeLine(h)
    n = len(h)
    t, q = np.polynomial.legendre.leggauss(4)
    _, shape = line.maps((t+1)/2)
    # Integrate each reconstructed component over its original physical
    # interval. This projection times the lift must be the identity.
    average = sparse.kron(sparse.diags(h), sparse.csr_matrix([q/2]))
    moments = max_abs((average @ shape - sparse.eye(n)).toarray())
    left, _ = line.maps([0.])
    right, _ = line.maps([1.])
    endpoints = max(max_abs((left-sparse.eye(n)).toarray()),
                    max_abs((right-left-line.incidence).toarray()))
    # A cubic nodal polynomial differentiates to a quadratic. Exclude
    # wrapped stencils only in this non-periodic polynomial reproduction
    # test. The periodic algebra below uses *every* cell.
    nodes = np.r_[0., np.cumsum(h)[:-1]]
    f = lambda x: .125*x**3 - .375*x**2 + .5*x + .25
    df = lambda x: .375*x**2 - .75*x + .5
    p = .375
    N, I = line.maps([p])
    inside = slice(1,-2)
    x = (nodes+p*h)[inside]
    y = f(nodes)
    poly = max(max_abs((N@y)[inside]-f(x)), max_abs((I@(line.incidence@y))[inside]-df(x)))

    # Compute physical derivatives independently, via exact-for-cubics
    # differences at t±1/8 and t±1/4. Units are 1 / solver length.
    delta = .125
    samples = [line.maps([p+a*delta])[0] for a in (-2,-1,1,2)]
    dN = sparse.diags(1/h) @ (samples[0]-8*samples[1]+8*samples[2]-samples[3])/(12*delta)
    commutator = max_abs((dN-I@line.incidence).toarray())

    # Tensor cochains store positive-normal Cartesian flux, including +y.
    # E_x = I_x N_y N_z e_x, B_x = N_x I_y I_z b_x and cyclically.
    # A separable tensor contraction evaluates these interpolants at one
    # interior point on every cell, including those adjacent to the seam.
    def spread(axis_shapes, values):
        a, b, c = (m.toarray() for m in axis_shapes)
        return np.einsum('ia,jb,kc,abc->ijk', a, b, c, values, optimize=True)

    def delta_axis(array, axis):
        return np.roll(array, -1, axis=axis)-array

    rng = np.random.default_rng(6137)
    e = rng.normal(size=(3,n,n,n))
    b = rng.normal(size=e.shape)
    curl = np.empty_like(e)
    point_curl = np.empty_like(e)
    point_div = np.zeros_like(b[0])
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        curl[i] = delta_axis(e[k], j) - delta_axis(e[j], k)

        def electric_derivative(component, axis):
            factors = [N]*3
            factors[component], factors[axis] = I, dN
            return spread(factors, e[component])

        point_curl[i] = electric_derivative(k,j) - electric_derivative(j,k)
        factors = [I]*3
        factors[i] = dN
        point_div += spread(factors, b[i])

    def divergence(field):
        return sum(delta_axis(field[i],i) for i in range(3))

    curl_error = 0.
    for i in range(3):
        factors = [I]*3
        factors[i] = N
        curl_error = max(curl_error,max_abs(point_curl[i]-spread(factors,curl[i])))
    div_error = max_abs(point_div-spread([I]*3, divergence(b)))
    new_b = b - curl/8
    flux_defect = max_abs(divergence(new_b)-divergence(b))
    # Every normal cut at every coordinate plane, not only the outer seam.
    cut_defect = max(max_abs(np.sum(new_b[i]-b[i],axis=tuple(j for j in range(3) if i!=j)))
                     for i in range(3))
    corrupted = new_b.copy()
    corrupted[0,0,0,0] += .125
    fault = max_abs(divergence(corrupted)-divergence(b))
    results = dict(cell_integrals=moments, endpoints=endpoints, polynomial=poly,
                   derivative=commutator, curl_3d=curl_error, divergence_3d=div_error,
                   cell_flux_change=flux_defect, cut_flux_change=cut_defect)
    if max(results.values()) > 2e-12 or fault < .12:
        raise ValueError(f'reconstruction identity or planted flux fault failed: {results}, {fault}')
    return dict(**results, detected_face_fault=fault)


def hanging_face():
    """Test a 2:1 planar shared trace, including the child magnetic fluxes.

    Split each coarse edge integral by integrating the reconstruction on
    each half. Interpolate transverse nodal factors with its own primitive.
    In two dimensions these same maps must commute with Stokes on *each*
    child face, not just after summing all children. The test plane is a
    periodic regular coarse trace; it does not model an octree T-junction.
    """
    n = 8
    line = WholeEdgeLine(np.ones(n))
    points, weights = np.polynomial.legendre.leggauss(2)
    # Two points integrate the quadratic integral shape exactly per half.
    _, lower = line.maps((points+1)/4)
    integrate = sparse.kron(sparse.eye(n), sparse.csr_matrix([weights/4]))
    lower = (integrate@lower).toarray()
    upper = np.eye(n)-lower
    P1 = np.stack([lower,upper],axis=1).reshape(2*n,n)
    P0 = line.maps([0.,.5])[0].toarray()
    child_incidence = WholeEdgeLine(np.full(2*n,.5)).incidence
    split_error = max_abs(child_incidence@P0 - P1@line.incidence)
    # Cartesian x-y face with normal +z. The orientation for the other
    # normals follows by cyclic permutation. Edge inputs are circulations.
    rng = np.random.default_rng(941)
    ex, ey = rng.normal(size=(2,n,n))
    def curl(a,b):
        return np.roll(b,-1,axis=0)-b - np.roll(a,-1,axis=1)+a
    coarse_flux = curl(ex,ey)
    child_flux = P1@coarse_flux@P1.T
    fine_curl = curl(P1@ex@P0.T, P0@ey@P1.T)
    curl_error = max_abs(child_flux-fine_curl)
    sum_error = max_abs(child_flux.reshape(n,2,n,2).sum(axis=(1,3))-coarse_flux)
    # B_z=x-i across a coarse unit face at i=3. The two half-x face
    # integrals (times a half-width in y) are 1/16 and 3/16. A constant
    # face trace assigns 1/8 to all four children. Both splits conserve
    # the parent sum, although only one resolves this field gradient.
    i = 3
    ramp = np.broadcast_to((np.arange(n)+.5-i)[:,None],(n,n))
    resolved = (P1@ramp@P1.T)[2*i:2*i+2,2*i:2*i+2]
    truth = np.array([[1/16,1/16],[3/16,3/16]])
    affine_error = max_abs(resolved-truth)
    # Mix the new edge restriction with the old equal-split face rule:
    # re-summing would conceal the error, but fine-face Stokes detects it.
    wrong_flux = np.repeat(np.repeat(coarse_flux/4,2,axis=0),2,axis=1)
    wrong_curl = max_abs(wrong_flux-fine_curl)
    if max(split_error,curl_error,sum_error,affine_error)>2e-12 or wrong_curl<.05:
        raise ValueError('2:1 planar trace commutation or fault control failed')
    return dict(edge_commutator=split_error,child_face_curl=curl_error,parent_sum=sum_error,
                child_fluxes=resolved.tolist(),affine_error=affine_error,
                equal_split_affine_error=max_abs(.125-truth),mismatched_trace_defect=wrong_curl)


def packet_cases():
    k, omega, *_ = continuum()
    amplitude = 2.5e-5
    # Hold distance (288 code lengths of group travel), density, guide
    # field, marker quadrature and physical probe locations fixed. Use
    # the base time-step/grid pair, halve dt at fixed grid and halve h
    # at fixed dt. One joint refinement exposes residual temporal error.
    cases = []
    for vacuum in (False, True):
        period = 32. if vacuum else 2*np.pi/omega
        speed = 1. if vacuum else .152978
        base = 64 if vacuum else 128
        units = 2*amplitude*np.array(([1. if vacuum else omega/k]*3)+[1.]*3)
        for h, per in ((1.,base), (1.,base*2), (.5,base), (.5,base*2)):
            dt = period/per
            steps = int(np.ceil(288/(speed*dt)))
            exact = continuum_history(vacuum,dt,steps,amplitude)
            for variant in ('whole-edge','probe','metric','lift','edge-face'):
                method = 'edge-face' if variant=='edge-face' else 'whole-edge'
                trial = None if variant==method else variant
                audit = {} if method=='whole-edge' else None
                values, residual = history(method,'mixed',vacuum,dt,steps,amplitude,
                                           coarse_spacing=h,whole_edge_trial=trial,audit=audit)
                errors = np.max(np.abs(values-exact)/units,axis=(0,1))
                if not np.all(np.isfinite(errors)) or not np.isfinite(residual) or residual > 2e-12:
                    raise ValueError(f'unusable reference solve: {variant}, {residual}, {errors}')
                if audit and (audit['max_energy_drift']>2e-11 or audit['max_cut_flux_drift']>2e-12):
                    raise ValueError(f'conservation control failed: {variant}, {audit}')
                row = dict(medium='vacuum' if vacuum else 'plasma',h=h,per=per,steps=steps,
                           variant=variant,residual=residual,error=errors.tolist(),audit=audit)
                if h==1 and per==base and variant in ('whole-edge','probe','lift'):
                    row['directional'] = observe(variant,'mixed',vacuum,dt,values,calibrator=axial_calibration)
                    row['extraction_control'] = observer_control(variant,vacuum,dt,steps,calibrator=axial_calibration)
                cases.append(row)
    return cases


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    result = dict(topology=topology(),hanging_face=hanging_face(),
                  dispersion=dispersion(),packet=packet_cases())
    with args.output.open('x') as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write('\n')
