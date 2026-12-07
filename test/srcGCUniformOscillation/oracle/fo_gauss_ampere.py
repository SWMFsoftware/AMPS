"""Reconstruct the Ampère update at the two faces of the excluded taper plane."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from fo_gauss_linear_audit import fields, moment_rows
from fo_gauss_source_history import HISTORY, read_frames
from fo_gauss_support import checksum, require


N, NSTEPS = 16, 128
H, DT, THETA, GAMMA, ETA = .5, .125, .5, .51, .5
AREA, VOLUME, BETA = H**2, H**3, 4*np.pi*THETA*DT
FIRST, LAST = 8, 9
COLUMNS = ('old_e', 'stored_theta_e', 'unknown', 'curl_old', 'vacuum_old', 'vacuum_increment',
           'explicit', 'mass_old', 'mass_increment', 'residual', 'rhs_round', 'matrix_round',
           'absolute_term_scale', 'new_e')
TRACE = np.dtype([('step', '=u8'), ('rows', '=f8', (2, N, N, len(COLUMNS))),
                  ('old_b', '=f8', (3, N, N, 3)), ('new_b', '=f8', (3, N, N, 3))])
EPS = np.longdouble(np.finfo(np.float64).eps)
# The upper bound covers the largest possible stencil and positive-scale
# reductions in this fixed 81-point, two-face fixture. The native matrix
# and RHS contributions are independently grouped, then converted from
# extended precision to the documented binary64 record format.
PADDING = 4096*EPS/(1-4096*EPS)


def xcurl(slabs):
    """Independently difference canonical centre B for normal corner curl.

    For a corner, the transverse differences straddle that corner.
    Average over the remaining transverse neighbour and both sides in x.
    Periodicity supplies the y=0 and z=0 preceding indices. Neither this
    function nor the input slab order uses a production matrix coefficient.
    """
    curl = np.zeros((NSTEPS, 2, N, N), dtype=np.longdouble)
    scale = np.zeros_like(curl)
    for face in range(2):
        for x, y, z in product((0, 1), repeat=3):
            values = np.roll(slabs[:, face+x], (z, y), axis=(1, 2))
            curl[:, face] += (1-2*y)*values[..., 2] - (1-2*z)*values[..., 1]
            scale[:, face] += abs(values[..., 2])+abs(values[..., 1])
    return curl/(4*H), scale/(4*H)


def plane(data):
    return AREA*np.sum(data, axis=(2, 3), dtype=np.longdouble)


def bounds(values, reference, scale, exact):
    difference = abs(values-reference)
    limit = PADDING*scale
    return dict(pass_=bool(np.all(difference <= limit)), max_error=float(np.max(difference)),
                max_bound=float(np.max(limit)), max_budget_fraction=float(np.max(
                    np.divide(difference, limit, out=np.zeros_like(difference), where=limit>0.))),
                quantity=exact)


def steps_max(data):
    count = data.shape[0]
    k = int(np.argmax(abs(data)))+1
    require(1 <= k <= count, 'empty statistic')
    return dict(max_abs=float(abs(data[k-1])), peak_step=k, peak_signed=float(data[k-1]),
                rms=float(np.sqrt(np.mean(data**2))), first=float(data[0]),
                sum=float(np.sum(data,dtype=np.longdouble)))


def check_pilot_replay(case, archive, lines, box):
    prior_lines = (archive/'run.log').read_text().splitlines()
    moments, prior = list(moment_rows(lines)), list(moment_rows(prior_lines))
    require([r['step'] for r in moments] == list(range(NSTEPS+1))
            and [r['step'] for r in prior] == list(range(NSTEPS+1))
            and moments[0] == prior[0], 'inconsistent matched launch or moment history')
    moment_error = max(abs(v-b[k]) for a,b in zip(moments,prior) for k,v in a.items())
    event_match = True
    if box:
        event_match = [(a['step'],a['status']) for a in fields(lines,'FO_GAUSS_EVENT')] == [
            (a['step'],a['status']) for a in fields(prior_lines,'FO_GAUSS_EVENT')]
    return dict(pass_=moment_error <= 2e-11 and event_match, max_abs=moment_error, decisions_match=event_match,
                archived_log_sha256=checksum(archive/'run.log'))


def run(case, archive, box):
    lines = (case/'run.log').read_text().splitlines()
    (receipt,) = tuple(fields(lines, 'FO_GAUSS_AMPERE_V1'))
    require(tuple(float(receipt[k]) for k in ('steps','spacing','dt','theta','left','right','columns')) ==
            (NSTEPS,H,DT,THETA,FIRST,LAST,len(COLUMNS)), 'Ampère field parameters differ')
    (solves,) = tuple(fields(lines, 'FO_GAUSS_PILOT_SOLVES'))
    require(int(solves['solves'])==NSTEPS and int(solves['nonfinite'])==0
            and float(solves['tolerance'])==1.e-6 and 0. <= float(solves['relative_residual'])<=1.e-6
            and int(solves['not_converged'])==0,
            'incomplete or unconverged repeated field solves')
    path=case/'gauss-ampere.bin'
    require(path.stat().st_size==NSTEPS*TRACE.itemsize,'truncated or extended Ampère trace')
    data=np.fromfile(path, dtype=TRACE)
    require(np.array_equal(data['step'],np.arange(1,NSTEPS+1)), 'duplicate or missing field step')
    require(all(np.all(np.isfinite(data[k])) for k in ('rows','old_b','new_b')), 'nonfinite Ampère frame')
    values=dict(zip(COLUMNS,np.moveaxis(data['rows'].astype(np.longdouble),-1,0)))
    s=values
    storage=s['new_e']-s['old_e']-s['unknown']/THETA
    midpoint_storage=s['stored_theta_e']-s['old_e']-s['unknown']
    curl_old, old_scale = xcurl(data['old_b'].astype(np.longdouble))
    btheta = (1-THETA)*data['old_b'].astype(np.longdouble) + THETA*data['new_b']
    curl_direct, curl_scale = xcurl(btheta)
    observed=s['new_e']-s['old_e']
    terms=dict(
        magnetic_curl=(s['curl_old']+s['vacuum_old']-s['vacuum_increment'])/THETA,
        explicit_current=s['explicit']/THETA,
        mass_current=(s['mass_old']-s['mass_increment'])/THETA,
        solve_error=-s['residual']/THETA,
        assembly_roundoff=(s['rhs_round']+s['matrix_round'])/THETA,
        field_storage=storage)
    track=dict(observed=observed, direct_curl=DT*curl_direct, **terms)
    balance=sum(terms.values())
    row_scale=(s['absolute_term_scale']/THETA + abs(s['old_e'])+abs(s['new_e'])+abs(storage))
    faces={k:plane(v) for k,v in track.items()}
    signed={k:p[:,1]-p[:,0] for k,p in faces.items()}
    face_scale=plane(row_scale)
    residual_label='discrete Ampère balance in normal electric flux'
    checks={
        'row_balance':bounds(observed,balance,row_scale,residual_label),
        'face_balance':bounds(faces['observed'],plane(balance),face_scale,residual_label),
        'face_difference_balance':bounds(signed['observed'],sum(signed[k] for k in terms),
                                         face_scale[:,0]+face_scale[:,1],residual_label),
        'old_B_stencil':bounds(s['curl_old']/THETA,DT*curl_old,DT*old_scale+row_scale,'old centre-to-corner curl'),
        'midpoint_B_stencil':bounds(terms['magnetic_curl'],DT*curl_direct,
                                     DT*curl_scale+row_scale,'midpoint centre-to-corner curl'),
        'periodic_curl':bounds(faces['direct_curl'],0.,plane(DT*curl_scale),'periodic transverse curl sum'),
        'midpoint_storage':bounds(midpoint_storage,0.,abs(s['old_e'])+abs(s['stored_theta_e'])+abs(s['unknown']),
                                   'conversion and rounding of stored midpoint E'),
        'electric_timeline':bounds(s['old_e'][1:],s['new_e'][:-1],abs(s['old_e'][1:])+abs(s['new_e'][:-1]),
                                   'successive integer fields'),
    }
    require(np.all(s['absolute_term_scale']>=0),'invalid absolute row scale')
    if box:
        auxiliary=case/'gauss-history-pre.bin'
        req=read_frames(auxiliary,HISTORY,1)
        rq,div,old,new=[req[k].reshape(NSTEPS,N,N,N)[...,FIRST] for k in ('b','divE','rho_old','rho_new')]
        supported=req['active'].reshape(NSTEPS,N,N,N)[...,FIRST]
        checks['unsupported_plane']=dict(pass_=not supported.any() and not old.any() and not new.any())
        div_flux=VOLUME*div.sum(axis=(1,2),dtype=np.longdouble)
    else:
        auxiliary=case/'gauss-density-request.f64'
        require(auxiliary.stat().st_size==(NSTEPS+1)*N**3*8,'incomplete OFF request history')
        rq=np.fromfile(auxiliary,dtype='=f8').reshape(NSTEPS+1,N,N,N)[1:,...,FIRST]
        div_flux=None
    require(np.all(np.isfinite(rq)),'nonfinite charge request')
    field_flux=plane(s['new_e'])
    flux_difference=field_flux[:,1]-field_flux[:,0]
    request_integral=VOLUME*rq.sum(axis=(1,2),dtype=np.longdouble)
    predicted_request=ETA/(4*np.pi*GAMMA)*flux_difference
    budget=(abs(field_flux[:,1])+abs(field_flux[:,0])+VOLUME*abs(rq).sum(axis=(1,2)))
    checks['charge_request']=bounds(request_integral,predicted_request,budget,'signed request on excluded centres')
    if div_flux is not None:
        checks['centre_divergence_flux']=bounds(div_flux,flux_difference,budget,'observed div E flux')
    controls={'wrong_current_sign_rows':int(np.count_nonzero(
        abs(observed-(balance-2*terms['explicit_current']))>PADDING*row_scale)),
        'without_solve_residual_faces':int(np.count_nonzero(
        abs(faces['observed']-plane(balance-terms['solve_error']))>PADDING*face_scale))}
    checks['current_sign_control']=dict(pass_=controls['wrong_current_sign_rows']>0)
    checks['remove_residual_control']=dict(pass_=controls['without_solve_residual_faces']>0)
    checks['passive_replay']=check_pilot_replay(case,archive,lines,box)
    rows=[dict(step=t+1, left={k:float(face[t,0]) for k,face in faces.items()},
               right={k:float(face[t,1]) for k,face in faces.items()},
               right_minus_left={k:float(v[t]) for k,v in signed.items()},
               excluded_signed_request=float(request_integral[t]))
          for t in range(NSTEPS)]
    summary={k:{where:steps_max(v) for where,v in
                  zip(('left','right','right_minus_left'), (face[:,0],face[:,1],signed[k]))}
             for k,face in faces.items()}
    return dict(status='PASS' if all(c['pass_'] for c in checks.values()) else 'FAIL',
                checks=checks, controls=controls, summary=summary, steps=rows,
                rhs_norm_max_relative=float(solves['relative_residual']),
                files_sha256={p.name:checksum(p) for p in (path,auxiliary,case/'run.log',case/'manifest.json')})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('packet','prior','output'):
        p.add_argument(name,type=Path)
    args=p.parse_args()
    runs={arm:run(args.packet/arm,args.prior/arm,arm=='box') for arm in ('off','box')}
    result=dict(status='PASS' if all(r['status']=='PASS' for r in runs.values()) else 'FAIL',
                runs=runs)
    with args.output.open('x') as out:
        json.dump(result,out,allow_nan=False,indent=2)
        out.write('\n')
    for k,r in runs.items():
        print(k,r['status'],'failed:',[n for n,c in r['checks'].items() if not c['pass_']])
    return int(result['status']!='PASS')


if __name__=='__main__':
    raise SystemExit(main())
