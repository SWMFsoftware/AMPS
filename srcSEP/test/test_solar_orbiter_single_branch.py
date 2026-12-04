"""Finite-time one-branch initialization and work using the compiled slab.

Inputs are complete wave-frame speed shells and pitch dual volumes. The test
keeps all rates frozen for 100 plasma seconds. A reversible tridiagonal
semigroup computes work without drawing particles or estimating Monte Carlo
errors. The separate B11 solver supplies the fine-grid physical reference.
"""
from pathlib import Path
import json
import subprocess
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import roots_legendre

PHYSICS = Path(__file__).resolve().parents[1] / 'validation/physics'
sys.path.insert(0, str(PHYSICS))
from b11_legacy_benchmark_reference import read_contract, solve
from solar_orbiter_qualification import controlled_deck
from solar_orbiter_shell_mesh import wall_quadrature

TIME = 100.
DENSITY = 250.
EPS = .2


def compiled(probe, deck, spacing, rows):
    cell, proton = deck['cell'], deck['physical_proton']
    header = [cell['field_t'], float(cell['number_density_per_m3'])*float(proton['mass_kg']),
              proton['mass_kg'], proton['charge_c'], deck['permeability_H_per_m'],
              deck['light_speed_m_per_s'], cell['volume_m3'], spacing, len(rows)]
    packet = [' '.join(map(str, header))]+[' '.join(map(str, row)) for row in rows]
    run = subprocess.run([probe], input='\n'.join(packet)+'\n', text=True, capture_output=True)
    if run.returncode:
        raise RuntimeError(run.stderr.strip())
    data = iter(run.stdout.splitlines())
    for i in range(len(rows)):
        tag, idx, p, x, il, rl, ir, rr, n = next(data).split()
        if tag != 'G' or int(idx) != i:
            raise ValueError('missing orbit')
        nodes = []
        for _ in range(int(n)):
            tag, *numbers = next(data).split()
            if tag != 'N':
                raise ValueError('missing native pitch node')
            nodes.append([float(q) for q in numbers])
        yield (float(p), float(x), int(il), float(rl), int(ir), float(rr)), np.asarray(nodes).T
    if next(data, None) is not None:
        raise ValueError('duplicate orbit')


def expected_pitch(meta, nodes):
    """Return E[mu(T)|mu_i] for every node and for the optional sparse point."""
    _, start, il, rl, ir, rr = meta
    x, left, right, pi = nodes[:4]
    norm = np.abs(pi[:-1]*right[:-1])+np.abs(pi[1:]*left[1:])
    mismatch = np.abs(pi[:-1]*right[:-1]-pi[1:]*left[1:])
    if np.any(mismatch > 8e-15*norm):
        raise AssertionError('compiled detailed balance')
    # Conjugate the backward generator by sqrt(pi). Each invariant
    # component (each pitch side, gap) evolves on its own. The sides are
    # reversible birth-death chains, the gap is a stationary singleton.
    # Never create a fictitious link from mu=-wall to +wall.
    ends = np.r_[0, np.flatnonzero(right[:-1] == 0)+1, len(x)]
    future = np.zeros_like(x)
    sparse = np.exp(-(rl+rr)*TIME)*start
    for lo, hi in zip(ends[:-1], ends[1:]):
        sl = slice(lo, hi)
        if hi-lo == 1:
            future[lo] = x[lo]
            continue
        lamb, vectors = eigh_tridiagonal(-left[sl]-right[sl], np.sqrt(right[lo:hi-1]*left[lo+1:hi]))
        modes = vectors * (vectors.T @ (np.sqrt(pi[sl])*x[sl]))[None, :] / np.sqrt(pi[sl])[:, None]
        future[sl] = modes @ np.exp(TIME*lamb)
        # The irregular start has no incoming links. Combine its first
        # exponential wait with the exact post-landing regular-grid modes.
        total = rl+rr
        gap = np.abs(lamb+total)
        integral = np.full_like(lamb, TIME)
        np.divide(-np.expm1(-TIME*gap), gap, where=gap!=0, out=integral)
        integral *= np.exp(-TIME*np.minimum(total, -lamb))
        for dest, rate in ((il,rl),(ir,rr)):
            if lo<=dest<hi and rate:
                sparse += rate*np.dot(integral, modes[dest-lo])
    return future, sparse


def main(probe, output):
    fixture, b = read_contract()
    deck = controlled_deck()
    total = DENSITY*b.volume
    # The B11 backward comparison uses a separate continuum reference: B11
    # assembles fluxes independently and integrates coupled count ODEs in
    # time. The frozen observable is half the negative plasma work in joules.
    reference = []
    for h in (.005,.0025):
        sol = solve(b, fixture, resolved=True, frozen=True, epsilon=EPS, duration=TIME,
                    density=DENSITY, pitch_width=h, speed_nodes=24, method='BDF')
        reference.append(-sol['work_j'][-1]/2)
    if abs(reference[0]-reference[1]) >= .005*abs(reference[1]):
        raise AssertionError('underresolved B11 reference for the 2% work gate')

    z, qw = roots_legendre(16)
    v = fixture['wave_frame_speed_m_per_s']+fixture['speed_half_width_m_per_s']*z
    w = qw*v**2*np.exp(-1/(1-z*z))
    w /= w.sum()
    p = b.mass*v/np.sqrt(1-(v/b.c)**2)
    rows = [(1, momentum, 0., 0) for momentum in p]
    levels = []
    for h in (.04,.02,.01):
        iso = phys = linear = bound = 0.
        for speed_index, (meta,nodes) in enumerate(compiled(probe,deck,h,rows)):
            x, _, _, invariant, exact_null, exact_linear = nodes
            speed = v[speed_index]
            u = b.alfven*speed/b.c**2
            # Check the complete accessible+gap count. The wave-frame
            # Jacobian gives integral H=gamma_A(1+eps*u/3).
            for count,eps in ((exact_null,0.),(exact_linear,EPS)):
                if abs(count.sum()-b.gamma_a*(1+eps*u/3))>2e-14:
                    raise AssertionError('one-branch initial physical count')
            future,_ = expected_pitch(meta,nodes)
            # K_plasma is affine in mu at fixed p', so -gamma_A v_A p'/2
            # times the change in host-weighted pitch is magnetic work.
            scale = -total*w[speed_index]*b.gamma_a*b.alfven*meta[0]/2
            delta = future-x
            iso += scale*np.dot(invariant, delta)
            phys += scale*np.dot(exact_null, delta)
            linear += scale*np.dot(exact_linear, delta)
            # Any conditional expected pitch stays in [-1,1], giving the
            # all-time work bound 2|scale| sum_i |n_exact-n_equilibrium|.
            bound += 2*abs(scale)*np.abs(exact_null-invariant).sum()
        if abs(iso)>2e-12 or abs(phys-iso)>bound+2e-12:
            raise AssertionError('one-branch isotropic mass or stationarity')
        levels.append(dict(spacing=h,equilibrium_J=iso,integrated_null_J=phys,
                           null_initialization_bound_J=bound,integrated_linear_J=linear))
    print('PASS SO one-branch equilibrium and preparation')
    errors = [abs(row['integrated_linear_J']-reference[-1]) for row in levels]
    bounds = [row['null_initialization_bound_J'] for row in levels]
    if (not errors[0]>errors[1]>errors[2] or errors[-1]>.02*abs(reference[-1]) or
            not bounds[0]>bounds[1]>bounds[2] or bounds[-1]>.005*abs(reference[-1])):
        raise AssertionError('physical one-branch preparation or finite-time refinement')
    print('PASS SO one-branch finite-time refinement')

    # The original two-frame sparse shell with wave-frame isotropy and the
    # opposite branch switched off is a negative control. Its coarse pitch
    # representation was adequate for the initial-rate test but loses the
    # invariant measure over finite time. Retain exactly its physical keys,
    # counts and supported wall-node interpretation for this diagnostic.
    shell = wall_quadrature(8,4,.04,epsilon=0.)
    sparse_rows = [(q['branch'],q['primed_momentum_kg_m_s'],q['pitch'],q['wall_side']) for q in shell]
    sparse = 0.
    for q,(meta,nodes) in zip(shell,compiled(probe,deck,.04,sparse_rows)):
        _,ending = expected_pitch(meta,nodes)
        sparse -= DENSITY*q['represented_count']*b.gamma_a*b.alfven*meta[0]*(ending-meta[1])/2
    if abs(sparse)<=.02*abs(reference[-1]):
        raise AssertionError('sparse null escaped the same 2% work scale')
    output.write_text(json.dumps(dict(scope='single populated forward branch, frozen slab, source kernel',
            cut_s=TIME,density_per_m3=DENSITY,b11_reference_J=reference,
            refinements=levels,sparse_isotropic_control_J=sparse),indent=2,allow_nan=False)+'\n')
    print('PASS SO sparse preparation control')


if __name__ == '__main__':
    main(sys.argv[1],Path(sys.argv[2]))
