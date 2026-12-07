"""Run and score the fixed-loading full-orbit refinement card."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from application_screen import sha, write_json
from fo_ledger_sheet_reference import profile_errors
from solver_config import check_receipts, cold_expected


def key(case):
    return '-'.join(map(str,case))


def prepare_deck(template,out,grid, *, tile=False, blocks_per_axis=2, particle_capacity=None):
    """Emit the two mesh/storage substitutions used by the private builds."""
    text=template.read_text()
    transverse=8 if tile else 8*grid
    if blocks_per_axis not in (2,4,8) or (tile and blocks_per_axis!=2):
        raise ValueError('smaller blocks require a full box with 4 or 8 blocks per axis')
    # A full-box one-rank quadrature replay can hold all particles on one
    # process. Allow both species, vacuum and populated cells, and headroom
    # above the formal doubled quadrature q=max(32,2*grid). The small decks
    # preserve their archived capacity and hashes.
    capacity=2400000 if grid<=4 or tile else 2*32*max(32,2*grid)*transverse**2+600000
    if particle_capacity is not None:
        if blocks_per_axis==2 or particle_capacity<=0:
            raise ValueError('set positive per-rank particle capacity only for a split full-box layout')
        capacity=particle_capacity
    changes={'BlockCells=16,16,8':f'BlockCells={32*grid//blocks_per_axis},{transverse//blocks_per_axis},{transverse//blocks_per_axis}',
             'RequestedParticleBufferLength=600000':f'RequestedParticleBufferLength={capacity}'}
    # AMPS packs complete masked blocks. A 512x4x4 block on four ranks
    # exceeded the old 10 MB round before loading any plasma. Provision
    # separate peer buffers in these decks. The packer verifies the largest
    # actual record at runtime; this does not change the transmitted fields.
    if (tile and grid>=32) or (not tile and grid>=8):
        round_bytes=64*1024**2 if tile else 512*1024**2
        changes['#endGeneral']=(f'  DefineLocation(meshAMR/meshAMRdef.h) '
                                f'AMPS_MESH_BLOCK_EXCHANGE_ROUND_BYTES {round_bytes}\n#endGeneral')
    for original,updated in changes.items():
        if text.count(original)!=1:
            raise ValueError(f'unrecognized full-orbit template setting {original}')
        text=text.replace(original,updated)
    out.mkdir()
    deck=out/template.name
    deck.write_text(text)
    write_json(out/'strict.json',dict(version=1,project='test/srcGCUniformOscillation',input_sha256=sha(deck)))


def cases():
    # The intersection (h=1,dt=1/16) is evaluated once. The last two
    # controls vary quadrature and MPI layout separately on the finest mesh.
    for grid,time in ((1,1),(1,2),(1,4),(2,4),(4,4),(4,2)):
        for shape,frame,arm,sign in product(('taper','full'),('moving','rest'),('laboratory','advective'),(1,-1)):
            yield grid,time,16,4,shape,frame,arm,sign
    for q,rank in ((32,4),(16,1)):
        for arm,sign in product(('laboratory','advective'),(1,-1)):
            yield 4,4,q,rank,'taper','moving',arm,sign


def launch(binary, directory, case, launcher, binary_hash, contract_hash, *, edge_attribution=False,
           tile=False, blocks_per_axis=2, timeout_seconds=None, balanced_partition=False):
    grid,time,q,ranks,shape,frame,arm,sign=case
    directory.mkdir()
    cmd=[launcher,'-n',str(ranks),str(binary),'--fo-loading-refinement',
         shape,frame,str(sign),str(grid),str(time),str(q)]
    transverse=8 if tile else 8*grid
    if tile:
        cmd.append('--transverse-tile')
    if edge_attribution:
        cmd.append('--edge-attribution')
    if blocks_per_axis!=2:
        cmd.extend(['--blocks-per-axis',str(blocks_per_axis)])
    if balanced_partition:
        cmd.append('--balanced-partition')
    env={k:v for k,v in os.environ.items() if not k.startswith('AMPS_SCREEN_')}
    env.update(AMPS_SCREEN_CURRENT_ESTIMATOR=arm,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    # Wall time includes matrix setup and every time step. Tile controls use
    # their original budget; only fine, full-volume cluster jobs need six hours.
    if timeout_seconds is None:
        timeout_seconds=1800
        if not tile and grid>=8:
            timeout_seconds=21600 if grid>=16 else 7200
    write_json(directory/'manifest.json',dict(case=case,command=cmd,binary_sha256=binary_hash,
                                               contract_sha256=contract_hash,threads=1,timeout_seconds=timeout_seconds,
                                               blocks_per_axis=blocks_per_axis,balanced_partition=balanced_partition))
    try:
        with (directory/'run.log').open('x') as stream:
            rc=subprocess.run(cmd,env=env,cwd=directory,stdout=stream,stderr=subprocess.STDOUT,timeout=timeout_seconds).returncode
        if rc:
            raise ValueError(f'linked process exited {rc}')
        expected=cold_expected(arm,1)
        expected['dt']=.25/time
        check_receipts(directory/'run.log',[expected])
        lines=(directory/'run.log').read_text().splitlines()
        partition=[l for l in lines if l.startswith('FO_REFINE_PARTITION_V1 ')]
        if partition!=(['FO_REFINE_PARTITION_V1 128 1'] if balanced_partition else []):
            raise ValueError('wrong physical-to-image partition cost')
        receipt,=[l.split()[1:] for l in lines if l.startswith('FO_REFINE_V1 ')]
        if receipt[:3]!=[arm,shape,frame] or list(map(float,receipt[3:]))!=[sign,grid,time,q,ranks,1/grid,.25/time]:
            raise ValueError('incorrect physical case receipt')
        if tile or grid>=8:
            geom, = [l.split() for l in lines if l.startswith('FO_REFINE_GEOMETRY_V1 ')]
            if geom[1]!=('tile' if tile else 'full') or list(map(int,geom[2:5]))!=[32*grid,transverse,transverse] or int(geom[5])<=0:
                raise ValueError('wrong realized transverse domain or matrix-row allocation')
        block_nx=32*grid//blocks_per_axis
        if block_nx>=256:
            cached,=[l.split() for l in lines if l.startswith('FO_REFINE_CACHE_V1 ')]
            if len(cached)!=3 or int(cached[1])!=block_nx-1 or not 1<=int(cached[2])<=ranks:
                raise ValueError('missing long-block canonical-index control')
        layout=sorted(tuple(map(int,l.split()[1:])) for l in lines if l.startswith('FO_REFINE_LAYOUT_V1 '))
        if layout or blocks_per_axis!=2:
            rows_per_block=3*block_nx*(transverse//blocks_per_axis)**2
            if (len(layout)!=ranks or [r[0] for r in layout]!=list(range(ranks)) or
                sum(r[2] for r in layout)!=blocks_per_axis**3 or
                any(b!=blocks_per_axis or not 0<owned<=allocated or rows!=owned*rows_per_block or peak<=0
                    for _,b,owned,allocated,rows,peak in layout)):
                raise ValueError('wrong rank ownership, realized block layout, or memory receipt')
        norms=np.array([list(map(float,l.split()[1:])) for l in lines if l.startswith('FO_REFINE_SOLVE ')])
        if norms.shape!=(2*time,3) or not np.array_equal(norms[:,0],np.arange(1,2*time+1)) or not np.isfinite(norms).all() or np.any(norms[:,1]>1e-12*norms[:,2]):
            raise ValueError('missing or invalid returned solve certificate')
        profiles=[]
        for window in (1,2):
            rows=np.concatenate([np.fromfile(directory/f'quarter-{window}-{r}.bin').reshape(-1,6) for r in range(ranks)])
            coord=rows[:,:3]
            if not np.isfinite(rows).all() or not np.array_equal(coord,coord.astype(int)):
                raise ValueError('invalid owner record')
            idx=np.ravel_multi_index(tuple(coord.astype(int).T[::-1]),(transverse,transverse,32))
            if not np.array_equal(np.sort(idx),np.arange(32*transverse**2)):
                raise ValueError('incomplete or duplicate sampled ownership')
            profiles.append(rows[np.argsort(idx),3:].reshape(transverse,transverse,32,3))
        with (directory/'current.npz').open('xb') as stream:
            np.savez_compressed(stream,current=np.array(profiles))
        ratio=np.divide(norms[:,1],norms[:,2],out=np.zeros(2*time),where=norms[:,2]>0)
        result=dict(status='PASS',certified_steps=2*time,max_relative_solve=float(max(ratio)),
                    rank_resources=[dict(rank=r,owned_blocks=o,allocated_leaves=a,matrix_rows=m,peak_rss_kib=p)
                                    for r,_,o,a,m,p in layout])
    except (ValueError,OSError,IndexError,subprocess.SubprocessError) as exc:
        result=dict(status='ERROR',reason=str(exc))
    write_json(directory/'result.json',result)
    print(key(case),result,flush=True)
    return result['status']


def signed(root,case):
    arrays=[]
    provenance=[]
    for sign in (1,-1):
        full=(*case,sign)
        p=root/f'grid-{full[0]}'/key(full)
        manifest=json.loads((p/'manifest.json').read_text())
        if tuple(manifest['case'])!=full or json.loads((p/'result.json').read_text())['status']!='PASS':
            raise ValueError(f'ineligible signed run {p}')
        provenance.append((manifest['binary_sha256'],manifest['contract_sha256']))
        with np.load(p/'current.npz') as data:
            arrays.append(data['current'])
    if provenance[0]!=provenance[1]:
        raise ValueError('signed partners used different executables or qualification contracts')
    return (arrays[0]-arrays[1])/2


def errors(diff,reference):
    # Compare all transverse corners at a physical edge; the complex mode
    # uses only the prescribed 32 physical x locations at every resolution.
    plane=diff.mean(axis=(1,2))
    values=profile_errors(plane,reference)
    edge_scale=np.linalg.norm(reference[:,[15,17]],axis=-1).max(axis=1)
    values[:,0]=np.linalg.norm(diff[:,:,:,[15,17],:],axis=-1).max(axis=(1,2,3))/edge_scale
    return values


def score(root,refs,out):
    out.mkdir()
    counts=Counter()
    finest={}
    for case in sorted({c[:-1] for c in cases()}):
        name=key(case)
        grid,time,q,ranks,shape,frame,arm=case
        try:
            ref=json.loads((refs/f'{shape}-{frame}.json').read_text())
            if (ref['shape'],ref['frame'],ref['model'])!=(shape,frame,'continuum periodic linear-density cold plasma'):
                raise ValueError('misidentified physical initial-value problem')
            j=signed(root,case)
            target=np.asarray(ref['profile'])
            u=np.asarray(ref['uncertainty'])
            resolved=np.asarray(ref['resolved'])
            if (target.shape!=(2,32,3) or not np.isfinite(target).all() or u.shape!=(2,2) or
                    not np.isfinite(u).all() or np.any((u<0)|(u>=1)) or
                    resolved.shape!=(2,2) or resolved.dtype!=bool):
                raise ValueError('invalid physical reference or uncertainty')
            delta=j-target[:,None,None]
            values=errors(delta,target)
            low=np.maximum(0,values-u)/(1+u)
            high=(values+u)/(1-u)
            status=np.where(resolved & (u<=.002),
                            np.where(high<=.01,'PASS',np.where(low>.01,'FAIL','SKIPPED')),'SKIPPED')
            # A control changes only its named discretization relative to
            # the finest production run, so the observed difference has the
            # same vector normalization as the physical error itself.
            control=None
            if q==32 or ranks==1:
                base=signed(root,(4,4,16,4,shape,frame,arm))
                control=errors(j-base,target)
                counts['control_failures']+=int(np.count_nonzero(control>.002))
            obj=dict(case=case,relative_error=values.tolist(),lower=low.tolist(),upper=high.tolist(),
                     status=status.tolist(),max_transverse_variation=float(abs(j-j.mean(axis=(1,2),keepdims=True)).max()),
                     control_relative_difference=control.tolist() if control is not None else None)
            counts.update(status.ravel().tolist())
            if grid==4 and time==4 and shape=='taper' and frame=='moving':
                # Combine the declared cases of the finest moving edge only.
                # The coarser measurements remain separate convergence data.
                group=finest.setdefault(arm,[])
                group.extend(status.ravel().tolist())
                if control is not None:
                    group.extend(np.where(control<=.002,'PASS','FAIL').ravel().tolist())
        except (OSError,ValueError,KeyError) as exc:
            obj=dict(case=case,status='ERROR',reason=str(exc))
            counts['ERROR']+=1
            if grid==4 and time==4 and shape=='taper' and frame=='moving':
                finest.setdefault(arm,[]).append('ERROR')
        write_json(out/f'{name}.json',obj)
    verdict={arm:next(s for s in ('ERROR','FAIL','SKIPPED','PASS') if s in statuses)
             for arm,statuses in finest.items()}
    write_json(out/'summary.json',dict(counts=dict(counts),finest_moving_taper=verdict,ordering=['edge','complex fundamental'],
                                       reference_sha256={p.name:sha(p) for p in sorted(refs.glob('*.json'))},
                                       windows=[[0,.25],[.25,.5]]))
    return 2 if counts['ERROR'] else 1 if counts['FAIL'] or counts['control_failures'] else 3 if counts['SKIPPED'] else 0


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_subparsers(dest='action',required=True)
    deck=cmd.add_parser('deck')
    deck.add_argument('template',type=Path)
    deck.add_argument('output',type=Path)
    deck.add_argument('--grid',type=int,required=True,choices=(1,2,4,8,16,32))
    deck.add_argument('--tile',action='store_true')
    deck.add_argument('--blocks-per-axis',type=int,choices=(2,4,8),default=2)
    deck.add_argument('--particle-capacity',type=int)
    run=cmd.add_parser('run')
    run.add_argument('binary',type=Path)
    run.add_argument('directory',type=Path)
    run.add_argument('--jobs',type=int,default=1)
    run.add_argument('--launcher',default='mpiexec')
    run.add_argument('--pilot',action='store_true')
    run.add_argument('--grid',type=int,required=True,choices=(1,2,4),help='grid factor of the supplied block-specific binary')
    assess=cmd.add_parser('score')
    for item in ('runs','references','output'):
        assess.add_argument(item,type=Path)
    args=parser.parse_args()
    if args.action=='deck':
        prepare_deck(args.template,args.output,args.grid,tile=args.tile,blocks_per_axis=args.blocks_per_axis,
                     particle_capacity=args.particle_capacity)
        raise SystemExit(0)
    if args.action=='score':
        raise SystemExit(score(args.runs,args.references,args.output))
    if args.jobs<1:
        parser.error('jobs must be positive')
    root=args.directory.resolve()
    root.mkdir()
    binary=args.binary.resolve()
    digest=sha(binary)
    contract=sha(Path(__file__).resolve().parents[1]/'FO_LOADING_REFINEMENT.md')
    series=[c for c in cases() if c[0]==args.grid]
    if args.pilot:
        series=[(args.grid,4,16,4,'taper','moving','advective',1)]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        totals=Counter(pool.map(lambda c:launch(binary,root/key(c),c,args.launcher,digest,contract),series))
    write_json(root/'summary.json',dict(processes=dict(totals),cases=len(series)))
    raise SystemExit(int(totals['ERROR']>0))
