#!/usr/bin/env python3
"""Score compact packets in incident-field units and retain solve/time metadata."""
import argparse
import json
from pathlib import Path

import numpy as np

from score_amr_wave import read_log
from amr_nodal import startup_moments
from compact_packet import history, continuum_history, continuum, observe, observer_control


RECONSTRUCTED=('whole-edge-reconstructed-slab','whole-edge-reconstructed')


def wave_observer(method):
    if method in RECONSTRUCTED:
        from whole_edge_modes import axial_calibration
        return 'lift',dict(calibrator=axial_calibration)
    return method,{}


def physics(method,mesh,vacuum,dt,steps,amplitude):
    trial={'whole_edge_trial':'lift'} if method in RECONSTRUCTED else {}
    discrete,residual=history('whole-edge' if trial else method,mesh,vacuum,dt,steps,amplitude,**trial)
    observer,options=wave_observer(method)
    exact=continuum_history(vacuum,dt,steps,amplitude)
    velocity=1. if vacuum else continuum()[1]/continuum()[0]
    scale=2*abs(amplitude)*np.array([velocity]*3+[1.]*3)
    result=dict(oracle_residual=residual,
                predicted_peak_history_error=float(np.max(abs(discrete-exact)/scale)))
    enough_steps=steps*dt*(1. if vacuum else .152978)>=264
    if enough_steps:
        result['predicted_packet']=observe(observer,mesh,vacuum,dt,discrete,**options)
        result['observer_control']=observer_control(observer,vacuum,dt,steps,**options)
    return result,discrete,exact,scale


def score(folder,prefix=None):
    request=json.loads((folder/'manifest.json').read_text())
    if prefix is None:
        elapsed=json.loads((folder/'elapsed.json').read_text())
        if elapsed['exit']!=0:
            raise ValueError(f"linked run exited with status {elapsed['exit']}")
    meta,rows=read_log(folder/'run.log',prefix)
    check=dict(method=request['selected'],per=request['per'],steps=prefix or request['steps'],
               ranks=request['ranks'],vacuum=int(request['vacuum']),
               periods=[256,8,8],packet=1,amplitude=request.get('amplitude',2.5e-5),target=4.5e-13)
    for key,value in check.items():
        if meta[key]!=value:
            raise ValueError(f"unexpected {key}: {meta[key]} versus {value}")
    source=folder/'fw-amr.jsonl'
    lines=source.read_text().splitlines()
    geometry=[l.split()[1:] for l in lines if l.startswith('FW_DECISION_PACKET ')]
    if geometry!=[['64','128','-32','8','8']] or [p[0] for p in meta['probes']]!=[32.,96.,192.]:
        raise ValueError('compact packet geometry differs from its reference')
    e,b=next([int(v) for v in l.split()[1:]] for l in lines if l.startswith('FW_DECISION_DOFS '))
    mesh=request['mesh']
    h=.5 if mesh in ('fine','mixed-fine') else 1.
    patch=4096 if mesh.startswith('mixed') else 0
    if meta['h']!=h or meta['cells']!=(16384+7*patch)/h**3 or meta['fine_cells']!=8*patch/h**3:
        raise ValueError('leaf geometry differs from run request')
    method=request['method']
    stdout=(folder/'run.log').read_text()
    condensed=[s for s in stdout.splitlines() if s.startswith('EDGE_SPACE condensed ')]
    if method=='condensed':
        if len(condensed)<len(rows)-1:
            raise ValueError('missing condensation receipt')
        solved=int(next(v for v in condensed[0].split() if v.startswith('trace=')).split('=')[1])
    else:
        solved=e
    if method=='whole-edge' and f'EDGE_SPACE whole E={e} B={b} CG=0 DC=0 commute=0' not in stdout:
        raise ValueError("missing whole-edge topology receipt")
    physics_method='edge-face' if method=='condensed' else method
    result,target,exact,scale=physics(physics_method,mesh,request['vacuum'],meta['dt'],meta['steps'],meta['amplitude'])
    observed=np.array([r['probes'] for r in rows])*2/meta['guide']
    n=0 if request['vacuum'] else 8*meta['cells']
    if any(r['counts']!=[n,n] for r in rows):
        raise ValueError('particle count changed or the requested load was absent')
    for r in rows:
        expected=0. if request['vacuum'] else meta['density']*np.prod(meta['periods'])
        if not np.allclose(r['population'],expected,rtol=1e-9,atol=0.):
            raise ValueError('represented population changed')
    iterations=[r['iterations'] for r in rows[1:]]
    res=max(r['residual'] for r in rows)
    intervals=np.diff([float(l.split()[2]) for l in lines if l.startswith('FW_DECISION_TIME ')][:len(rows)])
    div=[list(map(float,l.split()[2:])) for l in lines if l.startswith('FW_AMR_DIV_B ')][:len(rows)]
    if method in ('edge-face','whole-edge','condensed',*RECONSTRUCTED) and (len(div)!=len(rows) or any(a>b for a,b in div)):
        raise ValueError('magnetic-divergence receipt is incomplete or exceeded its bound')
    if len(intervals)!=len(rows)-1 or np.any(intervals<=0):
        raise ValueError('incomplete or unordered timestep timing')
    work=max(sum(abs(r[key]) for key in ('field_defect','particle_defect','residual_work'))
             /rows[0]['W0'] for r in rows[1:])
    startup_pass=True
    if not request['vacuum']:
        tagged=[json.loads(s.split(' ',1)[1]) for s in lines if s.startswith('FW_AMR_START ')]
        if len(tagged)!=1:
            raise ValueError('missing or duplicate startup particle moments')
        raw=np.array(tagged[0]).reshape(2,4,2)
        expected=startup_moments(dict(meta,packet_patch=(64,128),packet_centre=-32.,
                                      packet_spectrum=(8,8)))
        startup_error=np.max(abs(raw[:,:,0]+1j*raw[:,:,1]-expected))
        error_per_volume=float(startup_error/np.prod(meta['periods']))
        result['startup_moment_error_per_volume']=error_per_volume
        startup_pass=error_per_volume<=32*np.finfo(float).eps*max(meta['periods'])
    result.update(method=method,mesh=mesh,vacuum=request['vacuum'],steps=meta['steps'],h=h,
                  cells=meta['cells'],electric=e,solved=solved,magnetic=b,
                  iterations=dict(min=min(iterations),median=float(np.median(iterations)),max=max(iterations),total=sum(iterations)),
                  max_residual=res,per_solve_residual_pass=res<=meta['target'],
                  max_work_step=work, work_step_pass=bool(work<=.001/meta['per']), max_divergence=max(a for a,_ in div) if div else None,
                  step_wall_seconds=float(np.mean(intervals)),
                  max_discrete_history_error=float(np.max(abs(observed-target)/scale)),
                  max_continuum_history_error=float(np.max(abs(observed-exact)/scale)))
    if method=='whole-edge':
        cut=np.array([[np.longdouble(v) for v in l.split()[5:]] for l in lines
                      if l.startswith('EDGE_CUT ')][:len(rows)])
        if cut.shape!=(len(rows),3):
            raise ValueError('periodic cut flux records missing')
        lengths=np.array(meta['periods'])
        scale_flux=abs(meta['guide'])*np.prod(lengths)/lengths
        result['max_periodic_flux_change']=float(np.max(abs(cut-cut[0])/scale_flux))
    if method in RECONSTRUCTED:
        if method=='whole-edge-reconstructed':
            receipts=[l.split()[1:] for l in lines if l.startswith('RECONSTRUCTED_3D ')][:len(rows)]
            # x-oriented E and transverse B live on axial intervals. The
            # other components live on axial nodes whose transverse mesh is
            # the common trace (coarser of the two incident intervals).
            # Count periodic master integrals independently of the C++ map.
            x=np.arange(0.,meta['periods'][0],h)
            fine=mesh.startswith('mixed') & (x>=64.) & (x<128.)
            refinement=np.repeat(np.where(fine,2,1),np.where(fine,2,1))
            transverse=int(round(meta['periods'][1]*meta['periods'][2]/h**2))
            intervals=transverse*int(np.sum(refinement**2))
            nodes=transverse*int(np.sum(np.minimum(refinement,np.roll(refinement,1))**2))
            if (e,b)!=(intervals+2*nodes,2*intervals+nodes) or len(receipts)!=len(rows):
                raise ValueError('wrong full 3D edge/face dimension or missing solve receipt')
            if any(int(v[0])!=r['step'] or int(v[2])!=r['iterations'] or float(v[4])!=r['residual']
                   for v,r in zip(receipts,rows)):
                raise ValueError('reported 3D residual or iteration count differs from solver receipt')
            result['axial_guess_iterations']=[int(v[1]) for v in receipts[1:]]
            result['full_initial_residual']=[float(v[3]) for v in receipts[1:]]
        cut=np.array([[np.longdouble(v) for v in l.split()[2:]] for l in lines
                      if l.startswith('RECONSTRUCTED_CUT ')][:len(rows)])
        if cut.shape!=(len(rows),3) or not np.isfinite(cut).all():
            raise ValueError('reconstructed cut flux records missing or nonfinite')
        length=np.array(meta['periods'])
        drift=float(np.max(abs(cut-cut[0])/(abs(meta['guide'])*np.prod(length)/length)))
        result['max_periodic_flux_change']=drift
        if drift>128*np.finfo(float).eps*len(rows):
            raise ValueError('reconstructed periodic cut flux exceeds storage roundoff')
    if prefix is None:
        result.update(elapsed)
    result['status']='PASS' if startup_pass and result['per_solve_residual_pass'] and result['work_step_pass'] else 'FAIL'
    result['formal_status']='SKIPPED'
    if 'predicted_packet' in result:
        observer,options=wave_observer(physics_method)
        packet=observe(observer,mesh,request['vacuum'],meta['dt'],observed,**options)
        pr=result['predicted_packet']
        result['measured_packet']=packet
        result['reflection_coefficient_error']=np.linalg.norm(np.asarray(packet['carriers'])-pr['carriers'],axis=1).tolist()
        transmission=complex(*packet['transmission'])/complex(*pr['transmission'])
        result['transmission_phase_error']=float(np.angle(transmission))
        result['transmission_amplitude_error']=float(abs(transmission)-1)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--prefix',type=int)
    args=parser.parse_args()
    try:
        result=score(args.run,args.prefix)
        print(json.dumps(result,indent=2))
    except (ValueError,OSError,StopIteration) as error:
        print(json.dumps(dict(status='ERROR',detail=str(error)),indent=2))
        return 2
    return int(result['status']!='PASS')


if __name__=='__main__':
    raise SystemExit(main())
