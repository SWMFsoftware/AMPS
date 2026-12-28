#!/usr/bin/env python3
"""Prepare and run paired C16 particle-number experiments in fresh directories.

This is a launcher for numerical development. Each invocation runs one named
stage. The decision to advance belongs to the cross-case checks. In particular
a successful MPI exit does not qualify the new response, charge or inventory.
"""
import argparse
import concurrent.futures
import itertools
import os
from pathlib import Path
import subprocess
import time

from phase4_launch import save, THREAD_ENV
from run_wind_observer import ROOT, deck, digest, replace_setting

SOLVERS = ('native', 'nodal')
ARMS = ('ordinary', 'uniform', 'uniform-control', 'baseline', 'downstream', 'lateral', 'impulse')
# A queued lane can wait for hours. Record the launcher at import time
# and refuse a changed executable between cases.
LAUNCHER_SHA256 = digest(Path(__file__))


def case(solver, arm, thermal, seed, steps, sphere=False):
    """Only vary the population policy, apart from the named controls.

    The physical seed is shared. The launch and face/tile/draw generator
    domains are independent of the order and size of owner lists. The
    separate keyed draws for merging never consume a reservoir draw.
    """
    # Use the ordinary Table transformation for the geometry and solver.
    # A sphere requires its own explicit admission. Never enable that
    # experiment by adding an absorber to an existing body-free deck.
    if sphere and arm in ('uniform', 'uniform-control'):
        raise ValueError('the active sphere comparison needs fixed mixed C16')
    spec = argparse.Namespace(solver=solver, geometry='sphere' if sphere else 'wind', seed=seed, steps=steps)
    text = replace_setting(deck(spec), 'sample_every', '10' if steps > 2 else '1')
    if thermal == 'cold':
        for species in ('electron', 'ion'):
            text = replace_setting(text, species + '_temperature_k', '0')
    if arm in ('uniform', 'uniform-control'):
        # The same 32^3 physical sampling tiles now coincide with the mesh.
        text = replace_setting(text, 'base_cells', '32')
        text = replace_setting(text, 'refined_width_km', '0')
        if arm == 'uniform-control':
            return text.rstrip() + '\n\n#begin population_experiment: ecsim\nmode = uniform-control\n#end population_experiment\n'
    if arm in ('ordinary', 'uniform'):
        return text
    if arm != 'baseline':
        policy = (ROOT/'test/particle_population/owner-charge-diagonal.in').read_text()
        scope = 'downstream-lateral-coarse' if arm == 'lateral' else 'downstream-coarse'
        policy = replace_setting(policy, 'population_scope', scope)
        start = text.index('#begin amr: ecsim')
        end = text.index('#end amr', start) + len('#end amr')
        text = text[:start] + policy.strip() + text[end:]
    mode = arm if arm in ('baseline', 'impulse') else 'continuous'
    if sphere:
        mode = 'sphere-' + mode
    return text.rstrip() + f'\n\n#begin population_experiment: ecsim\nmode = {mode}\n#end population_experiment\n'


def launch(binary, directory, cpus, spec, dry, sphere=False):
    solver, thermal, seed, arm, steps = spec
    path = directory / f'{solver}-{thermal}-{seed}-{arm}'
    path.mkdir(parents=True, exist_ok=False)
    text = case(solver=solver,arm=arm,thermal=thermal,seed=seed,steps=steps,sphere=sphere)
    if f'seed = {seed}' not in text.splitlines() or f'steps = {steps}' not in text.splitlines():
        raise ValueError('input clock or random stream differs from the manifest')
    (path/'run.in').write_text(text)
    if dry:
        return
    # All lanes are disjoint sets of physical cores. Never use siblings to
    # impersonate additional physical cores. The elapsed time includes the
    # instrumentation and host interference and cannot be used for speedup.
    command = ['mpiexec', '--bind-to', 'none', '-n', str(len(cpus)), 'bash', '-c',
               'cpu=('+' '.join(map(str, cpus))+'); exec taskset -c "${cpu[$OMPI_COMM_WORLD_RANK]}" "$@"',
               'bind-rank', str(binary), '-i', 'run.in']
    record = dict(command=command, ranks=len(cpus), threads=1, cpus=cpus, environment=THREAD_ENV,
                  seed=seed, solver=solver, arm=arm, steps=steps, thermal=thermal,
                  geometry='sphere' if sphere else 'wind',
                  executable_sha256=digest(binary), input_sha256=digest(path/'run.in'),
                  launcher_sha256=LAUNCHER_SHA256, observation_inputs=[],
                  source_revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
                  start_unix_s=time.time())
    save(path/'run_manifest.json', record)
    start = time.monotonic()
    print(f'START {path.name} on {cpus}', flush=True)
    with (path/'stdout.log').open('xb') as log:
        rc = subprocess.run(command, cwd=path, env={**os.environ, **THREAD_ENV},
                            stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT).returncode
    elapsed = time.monotonic()-start
    save(path/'exit.json', dict(returncode=rc, mpi_processes=len(cpus), elapsed_s=elapsed))
    with (path/'SHA256SUMS').open('x') as out:
        for f in sorted(path.iterdir()):
            if f.is_file() and f.name != 'SHA256SUMS':
                print(f'{digest(f)}  {f.name}',file=out)
    print(f'EXIT {path.name} rc={rc} elapsed_s={elapsed:.2f}', flush=True)
    return rc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--steps',type=int,choices=(2,50,150,600,1200),required=True)
    parser.add_argument('--lanes',type=int,default=4)
    parser.add_argument('--ranks',type=int,default=4,choices=(4,8))
    parser.add_argument('--arms',nargs='+',choices=ARMS,default=['baseline','downstream'])
    parser.add_argument('--solvers',nargs='+',choices=SOLVERS,default=list(SOLVERS))
    parser.add_argument('--thermal',nargs='+',choices=('warm','cold'),default=['warm'])
    parser.add_argument('--seeds',nargs='+',type=int,default=[8301])
    parser.add_argument('--dry-run',action='store_true')
    parser.add_argument('--sphere',action='store_true',help='use the C16 trajectory absorber and sphere-specific modes')
    args=parser.parse_args()
    cases=[(solver,thermal,seed,arm,args.steps) for thermal,seed,solver,arm
           in itertools.product(args.thermal,args.seeds,args.solvers,args.arms)]
    if len(cases)!=len(set(cases)) or args.lanes<1:
        parser.error('duplicate cases or invalid concurrency')
    physical={}
    for cpu in sorted(os.sched_getaffinity(0)):
        key=Path(f'/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list').read_text().strip()
        physical.setdefault(key,cpu)
    cpus=list(physical.values())
    lanes=min(args.lanes,len(cases),len(cpus)//args.ranks)
    if not lanes:
        parser.error('insufficient physical cores')
    binary=args.binary.resolve(strict=not args.dry_run)
    executable_hash=None if args.dry_run else digest(binary)
    # A launch controller never overwrites a partial or failed case.
    def lane(i):
        ids=cpus[i*args.ranks:(i+1)*args.ranks]
        for spec in cases[i::lanes]:
            if executable_hash is not None and digest(binary)!=executable_hash:
                raise RuntimeError('executable changed during campaign')
            if launch(binary,args.directory,ids,spec,args.dry_run,args.sphere):
                return 1
        return 0
    with concurrent.futures.ThreadPoolExecutor(lanes) as pool:
        return max(pool.map(lane,range(lanes)))


if __name__ == '__main__':
    raise SystemExit(main())
