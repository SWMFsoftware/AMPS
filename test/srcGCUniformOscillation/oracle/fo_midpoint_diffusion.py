"""Compare the full-orbit midpoint diffusion step to the original coupled Maxwell equations.

C and C† use physical lengths. The independent reference solves six unknowns
per Fourier mode without forming AMPS's transformed electric increment operator.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from fo_magnetic_diffusion import AXES, SHAPE, TOL, read_fields, seed, waves
from solver_config import check_receipts, cold_expected

CASES = ('gain', 'mixed', 'zero', 'constant', 'null', 'history', 'loaded')
H_CELL = 2.


def transform(field):
    return np.fft.fftn(field, axes=AXES)


def physical(spectrum):
    return np.fft.ifftn(spectrum, axes=AXES).real


def apply(matrix, vector):
    return (matrix @ vector[..., None])[..., 0]


def maxabs(field):
    return float(np.max(np.abs(field)))


def average_dot(left, right):
    return float(np.mean(np.sum(left * right, axis=-1)))


def problem(kind):
    if kind != 'loaded':
        return seed('mixed' if kind in ('zero', 'history') else kind)
    e = np.empty(SHAPE + (3,))
    b = np.zeros_like(e)
    xyz = np.indices(SHAPE)
    angle = sum(2*np.pi*m*i/n for m, i, n in zip((3, 2, 1), xyz, SHAPE))
    e[:] = np.cos(angle)[..., None]*np.array([1., .5, -.25])
    b[..., 2] = 1.
    return e, b


def operators(loaded, dt):
    d, phase = waves()
    # Apply the antisymmetric cross-product to the columns of the identity.
    # The two staggered grids have the same integer index and different origins.
    curl = (1j*phase[..., None]*np.cross(d[..., None, :], np.eye(3)).swapaxes(-1, -2))/H_CELL
    adj = curl.conj().swapaxes(-1, -2)
    hmat = np.broadcast_to(np.eye(3), curl.shape).copy()
    if loaded:
        # A centre marker gathers each of eight corners with weight 1/8.
        # Gather and scatter each contribute Π cos(k_d*h/2) in magnitude.
        # Each species represents number density 1/h³, old velocity zero.
        weight = 1.
        for axis, n in enumerate(SHAPE):
            shape = [1, 1, 1]
            shape[axis] = n
            weight = weight*np.cos(np.pi*np.fft.fftfreq(n)).reshape(shape)**2
        for q, mass in ((-1., 1.), (1., 25.)):
            t = q*dt/(2*mass)  # Bz=c=1; rotation acts as v cross B
            rotation = np.array([[1, t, 0], [-t, 1, 0], [0, 0, 1+t*t]])/(1+t*t)
            hmat += (np.pi*dt**2*q*q/(mass*H_CELL**3))*weight[..., None, None]*rotation
    return curl, adj, hmat


def score(path, kind, ranks, native=None):
    log = path/'run.log'
    lines = log.read_text().splitlines()
    dt = (2. if kind=='gain' else .5 if kind=='loaded' else .125)*H_CELL
    s = dt/2  # c=1 in NORM
    kappa = 0. if kind=='zero' else H_CELL/16
    receipt = cold_expected('laboratory', 1)
    receipt.update(magnetic_emf='midpoint-constant', dt=dt)
    check_receipts(log, [receipt])
    steps = 2 if kind=='history' else 1
    headers = [l.split() for l in lines if l.startswith('FO_MAGNETIC_V1 ')]
    diags = [l.split() for l in lines if l.startswith('ECSIM_MAGNETIC_EMF_V1 ')]
    if len(headers)!=steps or len(diags)!=steps:
        raise ValueError('missing or duplicated field/work record')
    e0, b0 = problem(kind)
    curl, adj, hmat = operators(kind=='loaded', dt)
    beta = s*kappa
    left = np.eye(3) + beta*curl@adj
    block = np.concatenate((np.concatenate((hmat, -s*adj), axis=-1),
                            np.concatenate((s*curl, left), axis=-1)), axis=-2)
    results = []
    for i, (row, diag) in enumerate(zip(headers, diags)):
        if row[1:3]!=['midpoint-'+kind, str(ranks)] or float(row[3])!=dt/H_CELL:
            raise ValueError('wrong run identity or timestep')
        if diag[1]!='midpoint-constant' or list(map(float, diag[2:5]))!=[2*kappa/H_CELL]*3:
            raise ValueError('wrong midpoint method or coefficient')
        r, rhs, old, change = map(float, row[4:])
        if not np.isfinite([r,rhs,old,change]).all() or min(r,rhs)<0:
            raise ValueError('invalid solve/work measurements')
        emf, et, en, bn = read_fields(path, ranks, 'magnetic-fields-' if i==0 else 'magnetic-fields-2-')
        f, b = transform(e0), transform(b0)
        exact = np.linalg.solve(block, np.concatenate((f, b), axis=-1)[..., None])[..., 0]
        e_ref, b_ref = np.split(exact, 2, axis=-1)
        field_error = max(maxabs(et-physical(e_ref)), maxabs(en-(2*physical(e_ref)-e0)),
                          maxabs(bn-(2*physical(b_ref)-b0)), maxabs(emf-kappa*physical(apply(adj,b_ref))))
        # Score the original block equations on measured fields, including
        # field storage/rounding, independently of the transformed GMRES norm.
        em, bm = transform(et), transform((bn+b0)/2)
        ampere = maxabs(physical(apply(hmat,em)-s*apply(adj,bm)-f))
        faraday = maxabs(physical(s*apply(curl,em)+apply(left,bm)-b))
        d,phase = waves()
        div_change = maxabs(np.fft.ifftn(np.sum(1j*d*phase.conj()*transform(bn-b0), axis=-1)))
        curl_b = physical(apply(adj,bm))
        sign_target = -2*dt*kappa*average_dot(curl_b,curl_b)
        du = -dt*physical(apply(curl, transform(emf)))
        old_target = 2*average_dot(b0, du)
        change_target = average_dot(bn-b0,du)
        energy = average_dot(en-e0,en+e0)+average_dot(bn-b0,bn+b0)
        # For the stationary loaded pair, 8*pi*dt <E,M E> is the nonzero
        # particle work. H-I=4*pi*theta*dt*M, theta=1/2.
        particle_work = 4*average_dot(et,physical(apply(hmat-np.eye(3),em)))
        errors = dict(field=field_error, ampere=ampere, faraday=faraday, divergence=div_change,
                      split_work=max(abs(old-old_target),abs(change-change_target)),
                      midpoint_work=abs(old+change-sign_target), energy=abs(energy+particle_work-old-change))
        fault_error = None
        if kind=='loaded':
            # Deliberately commute H past I+beta*L. Both vacuum cases and
            # an unmagnetized scalar response could conceal this mutation.
            lmat = adj@curl
            multiplier = np.eye(3)+beta*lmat
            wrong = np.linalg.solve(hmat@multiplier+s*s*lmat,
                                    (apply(multiplier,f)+s*apply(adj,b))[...,None])[...,0]
            fault_error = maxabs(physical(wrong)-et)
        if kind=='zero':
            if native is None:
                raise ValueError('supply the native off run for this layout')
            errors['native'] = max(maxabs(a-b) for a,b in zip((emf,et,en,bn),read_fields(native,ranks)))
        ok = (max(errors.values())<=TOL and r<=1e-12*rhs and old+change<=TOL and
              (kind not in ('gain','mixed','loaded','history') or old+change < -TOL) and
              (fault_error is None or fault_error>TOL))
        results.append(dict(status='PASS' if ok else 'FAIL', errors=errors, work=old+change,
                            work_reference=sign_target, relative_residual=r/rhs if rhs else None,
                            reversed_order_field_error=fault_error))
        # Advance the analytical state, so a history error cannot cancel
        # by resetting the independent initial fields from the simulation.
        e0, b0 = 2*physical(e_ref)-e0, 2*physical(b_ref)-b0
    return dict(status='PASS' if all(r['status']=='PASS' for r in results) else 'FAIL', steps=results)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('kind', choices=CASES)
    parser.add_argument('ranks', type=int, choices=(1,4))
    parser.add_argument('--native', type=Path)
    args = parser.parse_args()
    try:
        result = score(args.directory,args.kind,args.ranks,args.native)
    except (OSError, ValueError, np.linalg.LinAlgError) as exc:
        result = dict(status='ERROR', reason=str(exc))
    with (args.directory/'result.json').open('x') as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write('\n')
    print(result)
    raise SystemExit({'PASS':0,'FAIL':1,'ERROR':2}[result['status']])
