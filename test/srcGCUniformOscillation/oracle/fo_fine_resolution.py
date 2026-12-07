"""Run laboratory-current refinements against the same physical point target.

The local tile and physical-box cases share all axial coordinates, cells,
CIC weights and particle timesteps. Keep their scores and provenance distinct.
"""
import argparse
from collections import Counter
from itertools import product
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json

import numpy as np

from application_screen import sha, write_json
from fo_edge_attribution import point_verdict
from run_fo_loading_refinement import errors, key, launch, signed

CARD=Path(__file__).resolve().parents[1]/'FO_WIND_AND_FINE_EDGE.md'


def cases(grid,ranks,controls):
    # The primary pair fixes physical quadrature and timestep as far as
    # representable. At h=1/32 q=32 is the coarsest representable loading.
    # Change dt and q separately. The bridge uses exactly the archived load.
    q=max(16,grid)
    settings=[(4,q)]
    if controls:
        settings.extend([(8,q),(4,2*q)])
    return [(grid,t,quadrature,ranks,'taper',frame,'laboratory',sign)
            for (t,quadrature),frame,sign in product(settings,('moving','rest'),(1,-1))]


def prepare(binary,out,grid,geometry,ranks,controls, *, blocks_per_axis=2, timeout_seconds=None,
            balanced_partition=False):
    """Freeze the case ordering once, before serial or scheduler-array execution."""
    if blocks_per_axis not in (2,4,8) or (blocks_per_axis!=2 and geometry!='full'):
        raise ValueError('split blocks require a full box')
    if ranks not in (1,4) and (blocks_per_axis==2 or not 1<=ranks<=blocks_per_axis**3):
        raise ValueError('alternate rank count requires sufficient physical blocks in the split layout')
    if timeout_seconds is not None and (blocks_per_axis==2 or timeout_seconds<=0):
        raise ValueError('an explicit wall time applies only to split full-box pilots')
    if balanced_partition and blocks_per_axis==2:
        raise ValueError('balanced partition requires a split full box')
    base=out/geometry/f'rank-{ranks}'
    path=base/f'grid-{grid}'
    path.mkdir(parents=True)
    series=cases(grid,ranks,controls)
    digest=sha(binary)
    write_json(path/'plan.json',dict(binary=digest,geometry=geometry,cases=series,contract=sha(CARD),
                                   blocks_per_axis=blocks_per_axis,timeout_seconds=timeout_seconds,
                                   balanced_partition=balanced_partition))
    return path


def execute(binary, path, indices, jobs, launcher):
    # A cluster task owns one signed trajectory directory. Distinct tasks
    # never rewrite the shared plan or each other's data. Exclusive case
    # directory creation in launch() makes an accidental duplicate visible.
    plan=json.loads((path/'plan.json').read_text())
    if sha(binary)!=plan['binary'] or sha(CARD)!=plan['contract']:
        raise ValueError('executable or physical contract changed after the run plan was written')
    if indices is None:
        series=plan['cases']
    else:
        if any(i<0 or i>=len(plan['cases']) for i in indices):
            raise ValueError('case index outside frozen plan')
        series=[plan['cases'][i] for i in indices]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        result=Counter(pool.map(lambda c: launch(binary,path/key(c),c,launcher,plan['binary'],plan['contract'],
                                                tile=plan['geometry']=='tile',
                                                blocks_per_axis=plan.get('blocks_per_axis',2),
                                                timeout_seconds=plan.get('timeout_seconds'),
                                                balanced_partition=plan.get('balanced_partition',False)),series))
    if indices is None:
        write_json(path/'summary.json',dict(counts=result))
    return int(result['ERROR']>0)


def compare_domains(a,b,point):
    # The tile represents periodic repetition. Compare every physical corner
    # in the larger result with its congruent smaller-box corner, including
    # the worst edge. Averaging first would conceal broken transverse symmetry.
    if a.shape[1]<b.shape[1]:
        a,b=b,a
    if a.shape[1]%b.shape[1] or a.shape[2]%b.shape[2]:
        raise ValueError('incommensurate transverse lattices')
    repeated=np.tile(b,(1,a.shape[1]//b.shape[1],a.shape[2]//b.shape[2],1,1))
    return errors(a-repeated,point)


def score(root,archive):
    rows, comparisons={},{}
    roots={}
    for plan_file in sorted(root.glob('*/rank-*/grid-*/plan.json')):
        plan=json.loads(plan_file.read_text())
        geometry=plan_file.parents[2].name
        if plan['geometry']!=geometry or plan['contract']!=sha(CARD):
            raise ValueError(f'unexpected domain/contract in {plan_file}')
        for case in sorted(set(tuple(c[:-1]) for c in plan['cases'])):
            grid,time,q,rank,shape,frame,arm=case
            label=f'{geometry}/{key(case)}'
            refs=json.loads((archive/'reference'/f'taper-{frame}.json').read_text())
            point=np.array(refs['profile'])
            unc=np.asarray(refs['uncertainty'])
            resolved=np.asarray(refs['resolved'])
            if (refs['shape']!=shape or refs['frame']!=frame or point.shape!=(2,32,3)
                    or not np.isfinite(point).all() or unc.shape!=(2,2) or not np.isfinite(unc).all()
                    or np.any((unc<0)|(unc>=1)) or resolved.shape!=(2,2) or resolved.dtype!=np.bool_):
                raise ValueError('ineligible point/mode reference')
            try:
                base=plan_file.parents[1]
                # A scheduler plan can include cases beyond the local memory
                # allocation. Distinguish unsubmitted or still-running signs
                # from a completed run with broken files or a reported ERROR.
                partners=[plan_file.parent/key((*case,sign)) for sign in (1,-1)]
                pending=[path.name for path in partners if not (path/'result.json').exists()]
                if pending and not (plan_file.parent/'summary.json').exists():
                    completed_errors=[path.name for path in partners if (path/'result.json').exists()
                                      and json.loads((path/'result.json').read_text())['status']!='PASS']
                    rows[label]=dict(case=case,geometry=geometry,status='ERROR' if completed_errors else 'SKIPPED',
                                     awaiting=pending,failed_signed_runs=completed_errors)
                    continue
                for sign in (1,-1):
                    process=plan_file.parent/key((*case,sign))
                    manifest=json.loads((process/'manifest.json').read_text())
                    if (manifest['binary_sha256']!=plan['binary'] or manifest['contract_sha256']!=sha(CARD)
                           or ('--transverse-tile' in manifest['command'])!=(geometry=='tile')
                           or manifest.get('blocks_per_axis',2)!=plan.get('blocks_per_axis',2)
                           or manifest.get('balanced_partition',False)!=plan.get('balanced_partition',False)):
                        raise ValueError('signed partner used different mesh or binary')
                j=signed(base,case)
                val=errors(j-point[:,None,None],point)
                lo=np.maximum(0,val-unc)/(1+unc)
                hi=(val+unc)/(1-unc)
                status=point_verdict(val,unc,resolved)
                rows[label]=dict(case=case,geometry=geometry,binary=plan['binary'],relative=val.tolist(),lower=lo.tolist(),upper=hi.tolist(),
                    status=status,max_transverse_spread=float(abs(j-j.mean(axis=(1,2),keepdims=True)).max()))
                roots[(geometry,case)]=base
            except (ValueError,OSError,KeyError) as e:
                rows[label]=dict(case=case,geometry=geometry,status='ERROR',reason=str(e))
    for (geometry,case),base in roots.items():
        grid,time,q,rank,shape,frame,arm=case
        point=np.array(json.loads((archive/'reference'/f'taper-{frame}.json').read_text())['profile'])
        j=signed(base,case)
        # Source grids for each control are explicit. A missing cluster
        # companion is absent evidence; its measured tile counterpart has
        # its own geometry label and never supplies a full-box verdict.
        def record(kind,other_base,other_case):
            change=compare_domains(j,signed(other_base,other_case),point)
            comparisons[f'{geometry}/{key(case)}/{kind}']=dict(relative=change.tolist(),
                within_sensitivity_budget=(change<=.002).tolist() if kind!='timestep' else None)
        if geometry=='tile' and grid==4 and time==4 and q==16 and rank==4:
            record('archived_full_box',archive/'runs',case)
        for kind,other_geo,other_case in (
            ('tile_to_full','tile',case),('quadrature',geometry,(grid,time,2*q,rank,shape,frame,arm)),
            ('layout',geometry,(grid,time,q,1,shape,frame,arm)),
            ('timestep',geometry,(grid,2*time,q,rank,shape,frame,arm))):
            if (kind=='tile_to_full' and geometry!='full') or (kind=='layout' and rank==1): continue
            other=roots.get((other_geo,other_case))
            if other:
                record(kind,other,other_case)
                if kind=='layout':
                    comparisons[f'{geometry}/{key(case)}/layout']['same_binary']=(
                        rows[f'{geometry}/{key(case)}']['binary']==rows[f'{other_geo}/{key(other_case)}']['binary'])
    # Report the two domains separately even on a partial machine or a partial
    # replay. A physical failure at a tested resolution is decisive. Affirmative
    # qualification also requires doubled quadrature, a second layout and the
    # independent timestep pair on one layout. Retain each available observation
    # when a resource-limited full-box group is absent.
    coverage={}
    for geometry,grid,frame in product(('tile','full'),(8,16,32),('rest','moving')):
        q=max(16,grid)
        primary=None
        for rank in (4,1):
            key_base=f'{geometry}/{key((grid,4,q,rank,"taper",frame,"laboratory"))}'
            if key_base in rows and key_base+'/timestep' in comparisons:
                primary=key_base
                break
            if primary is None and key_base in rows: primary=key_base
        label=f'{geometry}/grid-{grid}/{frame}'
        if primary is None:
            coverage[label]=dict(status='SKIPPED',missing=['linked signed baseline pair'])
            continue
        layout=f'{geometry}/{key((grid,4,q,4,"taper",frame,"laboratory"))}/layout'
        controls={'quadrature':primary+'/quadrature','timestep':primary+'/timestep','layout':layout}
        missing=[kind for kind,k in controls.items() if k not in comparisons]
        if layout in comparisons and not comparisons[layout]['same_binary']:
            missing.append('layout pair on identical executable')
        states=np.asarray(rows[primary]['status'])
        bad_controls=[kind for kind,k in controls.items() if kind!='timestep' and k in comparisons
                      and not np.all(comparisons[k]['within_sensitivity_budget'])]
        status=('ERROR' if np.any(states=='ERROR') else 'FAIL' if np.any(states=='FAIL') or bad_controls
                else 'SKIPPED' if missing or np.any(states=='SKIPPED') else 'PASS')
        coverage[label]=dict(status=status,primary=primary,missing=missing,failed_controls=bad_controls)
    # At g=32 there are only 1/32 physical units per axial cell: q=16
    # cannot put even one quadrature point in every cell. Link g=32 to
    # the independently launched q=32 control on g=16. This is a spatial
    # comparison at fixed particle quadrature, timestep, frame and layout.
    spatial_pairs=[]
    for geometry,case in roots:
        grid,time,q,rank,shape,frame,arm=case
        coarser=(grid//2,time,q,rank,shape,frame,arm)
        if (geometry,coarser) in roots:
            spatial_pairs.append([f'{geometry}/{key(coarser)}',f'{geometry}/{key(case)}'])
    return dict(rows=rows,comparisons=comparisons,coverage=coverage,fixed_quadrature_grid_pairs=spatial_pairs,
                ordering=['edge','complex fundamental'],
                windows=[[0,.25],[.25,.5]],contract=sha(CARD))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    cmd=p.add_subparsers(dest='action',required=True)
    for mode in ('run','plan'):
        r=cmd.add_parser(mode)
        r.add_argument('binary',type=Path)
        r.add_argument('out',type=Path)
        r.add_argument('--grid',choices=(4,8,16,32),type=int,required=True)
        r.add_argument('--geometry',choices=('full','tile'),required=True)
        r.add_argument('--ranks',type=int,required=True)
        r.add_argument('--blocks-per-axis',type=int,choices=(2,4,8),default=2)
        r.add_argument('--balanced-partition',action='store_true')
        r.add_argument('--timeout-seconds',type=int)
        r.add_argument('--controls',action='store_true')
        if mode=='run':
            r.add_argument('--jobs',type=int,default=1)
            r.add_argument('--launcher',default='mpiexec')
    row=cmd.add_parser('case',help='run one zero-based trajectory index from an existing job plan')
    row.add_argument('binary',type=Path)
    row.add_argument('plan_directory',type=Path)
    row.add_argument('index',type=int)
    row.add_argument('--launcher',default='mpiexec')
    s=cmd.add_parser('score')
    for n in ('out','archive','result'): s.add_argument(n,type=Path)
    a=p.parse_args()
    if a.action=='case':
        raise SystemExit(execute(a.binary.resolve(),a.plan_directory.resolve(),[a.index],1,a.launcher))
    if a.action in ('run','plan'):
        binary=a.binary.resolve()
        path=prepare(binary,a.out.resolve(),a.grid,a.geometry,a.ranks,a.controls,
                     blocks_per_axis=a.blocks_per_axis,timeout_seconds=a.timeout_seconds,
                     balanced_partition=a.balanced_partition)
        if a.action=='plan':
            print(path)
            raise SystemExit(0)
        raise SystemExit(execute(binary,path,None,a.jobs,a.launcher))
    report=score(a.out,a.archive)
    write_json(a.result,report)
    states=[s for row in report['rows'].values() for s in np.asarray(row['status']).flatten()]
    states.extend(item['status'] for item in report['coverage'].values())
    failures=any(np.any(np.array(c['relative'])>.002) for k,c in report['comparisons'].items() if not k.endswith('/timestep'))
    raise SystemExit(2 if not states or 'ERROR' in states else 1 if 'FAIL' in states or failures else 3 if 'SKIPPED' in states else 0)
