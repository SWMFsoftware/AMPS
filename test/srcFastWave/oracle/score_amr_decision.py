#!/usr/bin/env python3
"""Score compact packets in incident-field units and retain solve/time metadata."""
import argparse
import json
from pathlib import Path

import numpy as np

from score_amr_wave import read_log
from amr_nodal import startup_moments
from compact_packet import (history, continuum_history, continuum, observe, observer_control,
                            DEFAULT_CENTRE, DEFAULT_PROBES, INTERFACE_CENTRE, INTERFACE_PROBES)


RECONSTRUCTED=('whole-edge-reconstructed-slab','whole-edge-reconstructed')

# Independent field dimensions on the frozen mixed compact slab. Nodal uses
# three components per master vertex and per leaf centre. Edge/face counts
# conforming oriented half edges and quarter faces. The whole-edge spaces
# count complete integrals, including the common trace at each slab join.
NIGHTLY_DIMENSIONS = {
    'edge-face': (1079808, 1080576),
    'composite-nodal': (134592, 135168),
    'whole-edge-reconstructed': (134784, 134976),
}
NIGHTLY_HISTORY_LIMIT = 1e-4

# Compact launch layouts, keyed by the receipt's "interface" flag (absent in
# logs written before compact-interface existed). FW_DECISION_PACKET prints
# patch start, patch end, packet centre, centre mode and envelope power.
LAYOUTS = {
    0: dict(geometry='compact-slab', centre=DEFAULT_CENTRE, probes=DEFAULT_PROBES,
            packet=['64','128','-32','8','8']),
    1: dict(geometry='compact-interface', centre=INTERFACE_CENTRE, probes=INTERFACE_PROBES,
            packet=['64','128','64','8','8']),
}

# Interface nightly pair (compact-interface, amplitude indices +2 and -2).
# The odd part (Y+ - Y-)/2 removes every even-order finite-amplitude term,
# so it must match the method's mixed linear model to INTERFACE_ODD_LIMIT
# in incident carrier units. The even part (Y+ + Y-)/2 is the quadratic
# response and keeps the four-step regression ceiling. Every night the
# mixed model must also differ from the uniform-coarse, uniform-fine and
# 1%-weaker-slab-response models by at least INTERFACE_DISCRIMINATION
# times the odd limit over steps 1-4; otherwise the gate could not see
# the slab and the test itself is unfit (ERROR).
INTERFACE_ODD_LIMIT = 1e-6
INTERFACE_EVEN_LIMIT = NIGHTLY_HISTORY_LIMIT
INTERFACE_DISCRIMINATION = 100.
NIGHTLY_AMPLITUDE = 2.5e-5


def wave_observer(method):
    if method in RECONSTRUCTED:
        from whole_edge_modes import axial_calibration
        return 'lift',dict(calibrator=axial_calibration)
    return method,{}


def model_history(method,mesh,vacuum,dt,steps,amplitude,layout=0,**options):
    trial={'whole_edge_trial':'lift'} if method in RECONSTRUCTED else {}
    return history('whole-edge' if trial else method,mesh,vacuum,dt,steps,amplitude,
                   centre=LAYOUTS[layout]['centre'],probe_planes=LAYOUTS[layout]['probes'],**trial,**options)


def physics(method,mesh,vacuum,dt,steps,amplitude,layout=0):
    discrete,residual=model_history(method,mesh,vacuum,dt,steps,amplitude,layout)
    observer,options=wave_observer(method)
    exact=continuum_history(vacuum,dt,steps,amplitude,LAYOUTS[layout]['centre'],LAYOUTS[layout]['probes'])
    velocity=1. if vacuum else continuum()[1]/continuum()[0]
    scale=2*abs(amplitude)*np.array([velocity]*3+[1.]*3)
    result=dict(oracle_residual=residual,
                predicted_peak_history_error=float(np.max(abs(discrete-exact)/scale)))
    enough_steps=steps*dt*(1. if vacuum else .152978)>=264
    # The packet observer separates incident and returned packets at the
    # compact-slab probes; it has no meaning for other layouts.
    if enough_steps and layout==0:
        result['predicted_packet']=observe(observer,mesh,vacuum,dt,discrete,**options)
        result['observer_control']=observer_control(observer,vacuum,dt,steps,**options)
    return result,discrete,exact,scale


def score(folder,prefix=None,nightly_method=None):
    return _score(folder,prefix,nightly_method)[0]


def _score(folder,prefix=None,nightly_method=None,nightly_amplitude=NIGHTLY_AMPLITUDE,nightly_layout=0):
    """Score one run; also return measured and model histories for pair scoring."""
    if nightly_method:
        # The Table run recipe checks the MPI exit status before scoring.
        # Bind the expected settings to the test, independent of the
        # runtime receipt and without a separate launcher manifest.
        request = dict(method=nightly_method, selected=nightly_method, mesh='mixed',
                       per=128, steps=4, ranks=4, vacuum=False, amplitude=nightly_amplitude,
                       layout=nightly_layout)
    else:
        request=json.loads((folder/'manifest.json').read_text())
    if prefix is None and not nightly_method:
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
    layout=meta.get('interface',0)
    if layout not in LAYOUTS or ('layout' in request and request['layout']!=layout):
        raise ValueError(f"unexpected compact launch layout {layout}")
    geometry=[l.split()[1:] for l in lines if l.startswith('FW_DECISION_PACKET ')]
    if geometry!=[LAYOUTS[layout]['packet']] or [p[0] for p in meta['probes']]!=list(LAYOUTS[layout]['probes']):
        raise ValueError('compact packet geometry differs from its reference')
    e,b=next([int(v) for v in l.split()[1:]] for l in lines if l.startswith('FW_DECISION_DOFS '))
    mesh=request['mesh']
    h=.5 if mesh in ('fine','mixed-fine') else 1.
    patch=4096 if mesh.startswith('mixed') else 0
    if meta['h']!=h or meta['cells']!=(16384+7*patch)/h**3 or meta['fine_cells']!=8*patch/h**3:
        raise ValueError('leaf geometry differs from run request')
    method=request['method']
    if nightly_method:
        if (e,b)!=NIGHTLY_DIMENSIONS[method] or meta['solve_budget']!=1200:
            raise ValueError('unexpected nightly field dimensions or GMRES budget')
        expected_dt=2*np.pi/(128*continuum()[1])
        if not np.isfinite(meta['dt']) or abs(meta['dt']/expected_dt-1.)>32*np.finfo(float).eps:
            raise ValueError('unexpected nightly timestep')
        if rows[0]['W0']<=0:
            raise ValueError('nonpositive initial packet energy')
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
    result,target,exact,scale=physics(physics_method,mesh,request['vacuum'],meta['dt'],meta['steps'],meta['amplitude'],layout)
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
        expected=startup_moments(dict(meta,packet_patch=(64,128),packet_centre=LAYOUTS[layout]['centre'],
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
    if prefix is None and not nightly_method:
        result.update(elapsed)
    result['status']='PASS' if startup_pass and result['per_solve_residual_pass'] and result['work_step_pass'] else 'FAIL'
    result['formal_status']='SKIPPED'
    if nightly_method and layout==0:
        # The short plasma history compares full 3-D point samples with
        # the independent axial linear model. Archived errors over the
        # four-step window are at most 4.24e-5 in incident carrier units
        # and are quadratic in the amplitude: a sign-reversed launch
        # leaves an odd part within 5e-9 of the model. The packet is
        # uniform across the box, so no transverse effect enters. In this
        # window the probes do not see the slab; it is a regression limit
        # for the mixed-mesh solve only. compact-interface pairs are
        # scored by score_interface_pair.
        result['nightly_history_limit']=NIGHTLY_HISTORY_LIMIT
        result['nightly_history_pass']=result['max_discrete_history_error']<=NIGHTLY_HISTORY_LIMIT
        if not result['nightly_history_pass']:
            result['status']='FAIL'
    if nightly_method and any(result.get('axial_guess_iterations', [])):
        raise ValueError('nightly whole-edge test requires the previous full electric field')
    if 'predicted_packet' in result:
        observer,options=wave_observer(physics_method)
        packet=observe(observer,mesh,request['vacuum'],meta['dt'],observed,**options)
        pr=result['predicted_packet']
        result['measured_packet']=packet
        result['reflection_coefficient_error']=np.linalg.norm(np.asarray(packet['carriers'])-pr['carriers'],axis=1).tolist()
        transmission=complex(*packet['transmission'])/complex(*pr['transmission'])
        result['transmission_phase_error']=float(np.angle(transmission))
        result['transmission_amplitude_error']=float(abs(transmission)-1)
    receipts=dict(meta=meta,dofs=(e,b),packet=geometry)
    return result,observed,target,scale,receipts


def score_interface_pair(folder,method):
    """Score the compact-interface nightly pair in folder/plus and folder/minus.

    Each run is first scored on its own (receipt, dimensions, budget,
    timestep, startup moments, population, residual, work, divergence and
    cut flux). The pair then has to agree in everything but the amplitude
    sign. Status is PASS only if both runs pass, the odd part matches the
    mixed linear model within INTERFACE_ODD_LIMIT and the even part stays
    below INTERFACE_EVEN_LIMIT; a missed limit is FAIL. Missing or
    inconsistent runs and an undiscriminating model raise ValueError
    (ERROR).
    """
    plus,yp,model,scale,rp=_score(folder/'plus',None,method,NIGHTLY_AMPLITUDE,1)
    minus,ym,model_minus,_,rm=_score(folder/'minus',None,method,-NIGHTLY_AMPLITUDE,1)
    if (rp['dofs']!=rm['dofs'] or rp['packet']!=rm['packet'] or rm['meta']['amplitude']!=-rp['meta']['amplitude']
            or dict(rp['meta'],amplitude=0)!=dict(rm['meta'],amplitude=0)):
        raise ValueError('plus and minus runs differ in more than the amplitude sign')
    if not np.array_equal(model_minus,-model):
        raise ValueError('linear model is not odd in the amplitude')
    odd=(yp-ym)/2
    even=(yp+ym)/2
    meta=rp['meta']
    odd_error=float(np.max(abs(odd-model)/scale))
    even_size=float(np.max(abs(even)/scale))
    # Model-only discrimination over steps 1-4 (step 0 is the launch).
    controls={}
    for name,mesh,options in (('uniform_coarse','coarse',{}),('uniform_fine','fine',{}),
                              ('slab_response_0.99','mixed',dict(fine_response_scale=.99))):
        control,_=model_history(method,mesh,False,meta['dt'],meta['steps'],meta['amplitude'],1,**options)
        controls[name]=dict(model=float(np.max(abs(control-model)[1:]/scale)),
                            measured=float(np.max(abs(control-odd)[1:]/scale)))
    weakest=min(c['model'] for c in controls.values())
    if not weakest>=INTERFACE_DISCRIMINATION*INTERFACE_ODD_LIMIT:
        raise ValueError(f'mixed model differs from a control by only {weakest:.3e}; the gate cannot see the slab')
    per_step=np.max(abs(odd-model)/scale,axis=(1,2))
    result=dict(method=method,geometry='compact-interface',steps=meta['steps'],
                probes=[p[0] for p in meta['probes']],
                odd_history_error=odd_error,odd_history_limit=INTERFACE_ODD_LIMIT,
                odd_history_error_by_step=per_step.tolist(),
                odd_history_pass=odd_error<=INTERFACE_ODD_LIMIT,
                even_history_size=even_size,even_history_limit=INTERFACE_EVEN_LIMIT,
                even_history_pass=even_size<=INTERFACE_EVEN_LIMIT,
                discrimination=controls,discrimination_limit=INTERFACE_DISCRIMINATION*INTERFACE_ODD_LIMIT,
                plus=plus,minus=minus)
    passed=(plus['status']=='PASS' and minus['status']=='PASS' and
            result['odd_history_pass'] and result['even_history_pass'])
    result['status']='PASS' if passed else 'FAIL'
    result['formal_status']='SKIPPED'
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--prefix',type=int)
    parser.add_argument('--nightly-method', choices=NIGHTLY_DIMENSIONS,
                        help='score the complete four-step compact-slab case with a frozen receipt')
    parser.add_argument('--nightly-interface', choices=NIGHTLY_DIMENSIONS,
                        help='score the four-step compact-interface pair in RUN/plus and RUN/minus')
    args=parser.parse_args()
    if (args.nightly_method or args.nightly_interface) and args.prefix is not None:
        parser.error('nightly modes require the complete history')
    if args.nightly_method and args.nightly_interface:
        parser.error('choose one nightly mode')
    try:
        if args.nightly_interface:
            result=score_interface_pair(args.run,args.nightly_interface)
        else:
            result=score(args.run,args.prefix,args.nightly_method)
        print(json.dumps(result,indent=2))
    except (ValueError,OSError,StopIteration) as error:
        print(json.dumps(dict(status='ERROR',detail=str(error)),indent=2))
        return 2
    return int(result['status']!='PASS')


if __name__=='__main__':
    raise SystemExit(main())
