"""Attribute the signed tapered-edge current on a fixed physical PIC fixture.

reference constructs an independent continuum observation; run uses the normal
AMPS timestep; score matches their physical coordinates, intervals and units.
Each invocation creates fresh outputs. See FO_EDGE_ATTRIBUTION.md.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path

import numpy as np

from application_screen import sha, write_json
from fo_continuum_reference import REFERENCE_LEVELS, evolve
from run_fo_loading_refinement import key, launch, signed

EDGES = [15, 17]
WIDTHS = (1., .5, .25)
CONTRACT = Path(__file__).resolve().parents[1] / 'FO_EDGE_ATTRIBUTION.md'


def cic(profile, width):
    """Observe a periodic fine-mesh J with the normalized physical CIC tent.

    For linear J and K on an interval, the integral of J*K equals dx/6
    times J_left*(2*K_left+K_right)+J_right*(K_left+2*K_right). Folding
    indices at the periodic seam gives one value at each original corner.
    The transverse weights integrate to unity in this 1D continuum solution.
    """
    nx = profile.shape[1]
    dx = 32 / nx
    m = round(width / dx)
    if nx % 32 or m < 1 or m * dx != width:
        raise ValueError('CIC support and observation planes must be on reference nodes')
    taps = np.arange(-m, m+1)
    tent = (1 - abs(taps)/m) / width
    weights = np.zeros_like(tent)
    weights[:-1] += dx/6 * (2*tent[:-1]+tent[1:])
    weights[1:] += dx/6 * (tent[:-1]+2*tent[1:])
    indices = (np.arange(32)[:, None]*(nx//32)+taps) % nx
    return np.einsum('tpgd,g->tpd', profile[:, indices], weights)


def continuum(frame, widths=WIDTHS):
    """Refine the point target, the CIC target and their difference separately.

    A cancellation in the shape effect can have very different relative
    error from either operand. All uncertainty estimates use the original
    *point* edge scale for that frame/window, including at rest.
    """
    observations = {name: [] for name in ['point'] + [
        f'{name}-{h}' for h in widths for name in ('cic', 'shape')]}
    invariants = []
    for nx, nt in REFERENCE_LEVELS:
        plus, a = evolve('taper', frame, 2, nx, nt, full_profile=True)
        minus, b = evolve('taper', frame, -2, nx, nt, full_profile=True)
        current = (plus-minus)/2
        point = current[:, ::nx//32]
        observations['point'].append(point)
        for h in widths:
            smooth = cic(current, h)
            observations[f'cic-{h}'].append(smooth)
            observations[f'shape-{h}'].append(smooth-point)
        invariants.append([a,b])
    scale = np.linalg.norm(observations['point'][-1][:,EDGES],axis=-1).max(axis=1)
    estimates = {}
    for name, history in observations.items():
        changes = np.linalg.norm(np.diff(history,axis=0)[:,:,EDGES],axis=-1).max(axis=-1)/scale
        error = changes[1:].sum(axis=0)+64*np.finfo(float).eps
        contraction = ((changes[2]<changes[1]) | (changes[2]<1e-9)) & ((changes[4]<changes[3]) | (changes[4]<1e-9))
        estimates[name] = dict(profile=history[-1].tolist(),changes=changes.tolist(),uncertainty=error.tolist(),
                               resolved=(contraction & (error<=.002)).tolist())
    return dict(frame=frame,shape='taper',units='Gaussian NORM current density',reference_levels=REFERENCE_LEVELS,
                windows=[[0,.25],[.25,.5]],point_edge_scale=scale.tolist(),observations=estimates,invariants=invariants)


def campaign(binary, directory, jobs, launcher):
    directory.mkdir()
    digest = sha(binary)
    series = [(4,4,16,4,'taper',frame,arm,sign) for frame,arm,sign in
              product(('moving','rest'),('laboratory','advective'),(1,-1))]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        states = Counter(pool.map(lambda c: launch(binary,directory/key(c),c,launcher,digest,sha(CONTRACT),
                                                   edge_attribution=True),series))
    write_json(directory/'summary.json',dict(processes=states,exe=digest,contract=sha(CONTRACT)))
    return int(states['ERROR']>0)


def read_run(directory, case, expected_binary):
    """Load one signed partner and require one record per physical edge DOF.

    A diagnostic rank is the owner of the linear-system row. Never infer a
    physical ordering from file/rank order or silently fill missing corners.
    """
    run = directory/key(case)
    manifest = json.loads((run/'manifest.json').read_text())
    if (json.loads((run/'result.json').read_text())['status'] != 'PASS' or tuple(manifest['case']) != case
            or manifest['binary_sha256'] != expected_binary or manifest['contract_sha256'] != sha(CONTRACT)
            or manifest['command'][-1] != '--edge-attribution'):
        raise ValueError(f'ineligible or misidentified linked run {run}')
    lines = (run/'run.log').read_text().splitlines()
    checks = np.array([line.split()[1:] for line in lines if line.startswith('FO_EDGE_V1 ')],float)
    if (checks.shape != (8,7) or not np.isfinite(checks).all() or (checks[:,2:]<0).any()
            or not np.array_equal(checks[:,0],np.arange(1,9)) or not (checks[:,1] == 3*128*32*32).all()):
        raise ValueError(f'incomplete all-corner witness {run}')
    series = []
    for step in range(1,9):
        records = np.concatenate([np.fromfile(run/f'edge-{step}-{r}.bin').reshape(-1,9) for r in range(4)])
        x,y,z,d = records[:,:4].T
        if (not np.isfinite(records).all() or not np.isin(x, EDGES).all() or
                not np.array_equal(records[:,:4], records[:,:4].astype(int)) or (records[:,7]<=0).any()):
            raise ValueError(f'invalid edge record {run} step {step}')
        shape = (2,32,32,3)
        idx = np.ravel_multi_index(((x==17).astype(int),z.astype(int),y.astype(int),d.astype(int)),shape)
        if not np.array_equal(np.sort(idx),np.arange(np.prod(shape))):
            raise ValueError(f'missing/duplicate edge records {run} step {step}')
        series.append(records[np.argsort(idx),4:].reshape((*shape,5)))
    series = np.asarray(series)
    current, native, delta, bound, recorded_error = np.moveaxis(series,-1,0)
    # These are stored binary64 operands in the same evaluation order used
    # on the row. This exact check also catches a swapped binary column.
    if not np.array_equal(abs(current-native-delta),recorded_error):
        raise ValueError(f'edge components disagree with recorded closure error {run}')
    peak = (recorded_error/bound).reshape(8,-1).max(axis=1)
    if (peak>checks[:,2]).any():
        raise ValueError(f'edge error exceeds its reported whole-grid maximum {run}')
    if case[-2]=='laboratory' and np.any(delta!=0):
        raise ValueError(f'laboratory run has an explicit current correction {run}')
    # Rebuild the pre-existing quarter-file measurement from the *new*
    # substep records before comparing independent signed campaigns.
    with np.load(run/'current.npz') as data:
        quarter = data['current'][:,:,:,EDGES,:].transpose(0,3,1,2,4)
    difference = abs(current.reshape(2,4,2,32,32,3).mean(axis=1)-quarter)
    if (difference>bound.reshape(2,4,2,32,32,3).mean(axis=1)).any():
        raise ValueError('edge and quarter observations do not describe the same returned solves')
    return np.stack((current,native,delta),axis=-1), bound, checks


def point_verdict(error, uncertainty, resolved):
    """Apply the inherited point-vector gate, including denominator error."""
    lo = np.maximum(0,error-uncertainty)/(1+uncertainty)
    hi = (error+uncertainty)/(1-uncertainty)
    return np.where(resolved & (uncertainty<=.002),
                    np.where(hi<=.01,'PASS',np.where(lo>.01,'FAIL','SKIPPED')),'SKIPPED').tolist()


def score(directory, references, archive):
    summary = json.loads((directory/'summary.json').read_text())
    if summary['processes'] != {'PASS':8} or summary['contract'] != sha(CONTRACT):
        raise ValueError('incomplete or incompatible linked campaign')
    report = {}
    for frame in ('moving','rest'):
        ref_path = references/f'{frame}.json'
        ref = json.loads(ref_path.read_text())
        old_path = archive/'reference'/f'taper-{frame}.json'
        old = json.loads(old_path.read_text())
        if ref['frame'] != frame or ref['shape'] != 'taper' or ref['reference_levels'] != list(map(list,REFERENCE_LEVELS)):
            raise ValueError('wrong reference frame, loading or refinements')
        obs = ref['observations']
        point = np.asarray(obs['point']['profile'])
        if not np.array_equal(point, np.asarray(old['profile'])):
            raise ValueError('fine-node sampling changed the frozen physical point target')
        scale = np.linalg.norm(point[:,EDGES],axis=-1).max(axis=1)
        if not np.isfinite(point).all() or not np.all(scale>0):
            raise ValueError('undefined point edge normalization')
        space = {}
        for grid,h in zip((1,2,4),WIDTHS):
            case = (grid,4,16,4,'taper',frame,'laboratory')
            old_lab = signed(archive/'runs',case)[:,:,:,EDGES,:].transpose(0,3,1,2,4)
            smoothed = np.asarray(obs[f'cic-{h}']['profile'])[:,EDGES]
            shape = smoothed-point[:,EDGES]
            remainder = old_lab-smoothed[:,:,None,None,:]
            space[str(h)] = dict(shape=shape.tolist(),native_remainder=remainder.mean(axis=(2,3)).tolist(),
                point_error=(old_lab.mean(axis=(2,3))-point[:,EDGES]).tolist(),
                max_transverse_spread=float(abs(remainder-remainder.mean(axis=(2,3),keepdims=True)).max()),
                cic_uncertainty=obs[f'cic-{h}']['uncertainty'],shape_uncertainty=obs[f'shape-{h}']['uncertainty'],
                reference_resolved=(np.asarray(obs[f'cic-{h}']['resolved']) & obs[f'shape-{h}']['resolved']).tolist())
        means, bounds, arm_metrics = {}, {}, {}
        for arm in ('laboratory','advective'):
            case = (4,4,16,4,'taper',frame,arm)
            plus,bp,cp = read_run(directory,(*case,1),summary['exe'])
            minus,bm,cm = read_run(directory,(*case,-1),summary['exe'])
            signed_steps = (plus-minus)/2
            signed_bounds = (bp+bm)/2
            means[arm] = signed_steps.reshape(2,4,2,32,32,3,3).mean(axis=1)
            bounds[arm] = signed_bounds.reshape(2,4,2,32,32,3).mean(axis=1)
            actual,native,delta = np.moveaxis(signed_steps,-1,0)
            # Score omitted/reversed controls AFTER sign differencing (and
            # clear of the zero-signal launch). Common charge-neutral drift
            # and unseeded even terms cannot supply a false fault detection.
            omit = float((abs(actual-native)/signed_bounds)[1:].max())
            reverse = float((abs(actual-native+delta)/signed_bounds)[1:].max())
            archived = signed(archive/'runs',case)[:,:,:,EDGES,:].transpose(0,3,1,2,4)
            replay = abs(means[arm][...,0]-archived)
            # Compare each launch before the signed subtraction as well. An
            # identical even-in-seed error in both new runs would disappear
            # from the signed replay. Record this at all 32 physical planes.
            raw_replay = 0.
            for sign in (1,-1):
                name = key((*case,sign))
                with np.load(directory/name/'current.npz') as new, np.load(archive/'runs'/'grid-4'/name/'current.npz') as old_run:
                    raw_replay = max(raw_replay,float(abs(new['current']-old_run['current']).max()))
            actual_error = np.linalg.norm(means[arm][...,0]-point[:,EDGES,None,None,:],axis=-1).max(axis=(1,2,3))/scale
            arm_metrics[arm] = dict(max_all_row_ratio=float(max(cp[:,2].max(),cm[:,2].max())),
                max_all_row_error=float(max(cp[:,3].max(),cm[:,3].max())),
                max_enclosure=float(max(cp[:,6].max(),cm[:,6].max())),
                signed_edge_omitted_ratio=omit,signed_edge_reversed_ratio=reverse,
                all_plane_unsigned_replay_max_absolute=raw_replay,
                replay_max_absolute=float(replay.max()),replay_max_ratio=float((replay/bounds[arm]).max()),
                point_vector_percent=(100*actual_error).tolist(),point_gate=point_verdict(actual_error,
                    np.asarray(old['uncertainty'])[:,0],np.asarray(old['resolved'])[:,0]))
        # Linear identity *at each transverse corner*: A_adv-A_lab equals
        # the explicit source change on the advective history plus the native
        # current change from evolving different particle/field states.
        diff = means['advective'][...,0]-means['laboratory'][...,0]
        direct = means['advective'][...,2]
        history = means['advective'][...,1]-means['laboratory'][...,1]
        closure = float((abs(diff-direct-history)/(bounds['advective']+bounds['laboratory'])).max())
        terms = dict(actual_difference=diff,explicit_change=direct,evolved_native_change=history)
        vectors = {k:v.mean(axis=(2,3)).tolist() for k,v in terms.items()}
        passed = (closure<=1 and all(m['max_all_row_ratio']<=1 and m['replay_max_ratio']<=1
                  for m in arm_metrics.values()) and min(arm_metrics['advective']['signed_edge_omitted_ratio'],
                  arm_metrics['advective']['signed_edge_reversed_ratio'])>1)
        supported = all(all(s['reference_resolved']) for s in space.values())
        report[frame] = dict(status='FAIL' if not passed else ('PASS' if supported else 'SKIPPED'),
            scale=scale.tolist(),spatial=space,arms=arm_metrics,coupled_vectors=vectors,
            coupled_max_transverse_spread={k:float(abs(v-v.mean(axis=(2,3),keepdims=True)).max()) for k,v in terms.items()},
            coupled_closure_ratio=closure,reference_sha256=sha(ref_path),original_reference_sha256=sha(old_path))
    return dict(results=report,units='Gaussian NORM current density',vector_order=['window','edge','xyz'],
                windows=[[0,.25],[.25,.5]],edges=EDGES,binary_sha256=summary['exe'],contract_sha256=sha(CONTRACT))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest='action',required=True)
    ref = actions.add_parser('reference')
    ref.add_argument('--widths',type=float,nargs='+',default=WIDTHS,help='physical half-widths of the normalized corner CIC tent')
    ref.add_argument('frame',choices=('moving','rest'))
    ref.add_argument('output',type=Path)
    run = actions.add_parser('run')
    run.add_argument('binary',type=Path)
    run.add_argument('directory',type=Path)
    run.add_argument('--jobs',type=int,default=1)
    run.add_argument('--launcher',default='mpiexec')
    assess = actions.add_parser('score')
    for name in ('directory','references','archive','output'):
        assess.add_argument(name,type=Path)
    args = parser.parse_args()
    if args.action=='reference':
        write_json(args.output,continuum(args.frame,args.widths))
    elif args.action=='run':
        if args.jobs<1:
            parser.error('jobs must be positive')
        raise SystemExit(campaign(args.binary.resolve(),args.directory.resolve(),args.jobs,args.launcher))
    else:
        try:
            result = score(args.directory,args.references,args.archive)
            write_json(args.output,result)
            states = {v['status'] for v in result['results'].values()}
            raise SystemExit(1 if 'FAIL' in states else 3 if 'SKIPPED' in states else 0)
        except (ValueError,KeyError,OSError,IndexError) as exc:
            write_json(args.output,dict(status='ERROR',reason=str(exc)))
            raise SystemExit(2)
