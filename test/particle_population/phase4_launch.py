#!/usr/bin/env python3
"""Run a four-rank M0 history using the registered lunar wind application.

The numerical histories and the bulky read-only particle tapes have different
lifetimes. Preserve all ordinary fields, fluxes and operation receipts. Only
the second-stage reducer may release completed temporary replay inputs.
"""
import argparse
import concurrent.futures as cf
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from run_wind_observer import ROOT, deck, digest, replace_setting
from phase4_keys import SEEDS

LANES = ('native-wind', 'nodal-wind', 'native-sphere', 'nodal-sphere')
PUSHES = 600
CADENCE = 10
RANKS = 4
THREAD_ENV = dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def save(path, value):
    """Readers should never mistake the prefix of a JSON file for a receipt."""
    partial = path.with_name(path.name+'.part')
    partial.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    partial.replace(path)


def make_deck(lane, label):
    solver, geometry = lane.split('-')
    seed = SEEDS[0] if label == 'duplicate' else int(label)
    if seed not in SEEDS or lane not in LANES:
        raise ValueError('Unexpected solver, geometry or seed')
    # The nightly generator supplies native/relative and composite routes
    # and the correct body block. Sampling is per second here. Only the
    # recorder consumes every state including the launch, independently
    # of the ordinary diagnostics cadence. No change to the Table deck.
    args = argparse.Namespace(seed=seed, steps=PUSHES, solver=solver, geometry=geometry)
    text = replace_setting(deck(args), 'sample_every', str(CADENCE))
    if label != 'duplicate':
        text = text.replace('#end lunar_wind',
                            f'population_observer_steps = {PUSHES}\n#end lunar_wind')
    required = ('particle_population = none', 'reservoir_faces = all', 'step_s = 0.1',
                'base_cells = 16', 'markers_per_fine_cell = 8', 'weight_transport = conservative',
                'field_boundary = characteristic', 'sample_every = 10', 'steps = 600',
                'refined_width_km = 6792', 'boundary = prescribed', 'reconstruction = level-local')
    if any(token not in text.splitlines() for token in required):
        raise ValueError('The nightly template changed. Recheck this experimental design.')
    return args, text


def receipts(path, solver):
    """Read complete *emitted* inlet and launch witnesses on the linked path.

    Different seeds must not consume the same draws. With the same seed
    across methods the input reservoir is prescribed independently of fields,
    and removing a sphere changes the launch only. Test those symmetries
    later using the saved counts, sums and xor values, rather than comparing
    solver-dependent particle positions at late time.
    """
    data = {}
    solves = []
    tag = 'WIND_NATIVE_AMR_SOLVE' if solver == 'native' else 'WIND_NODAL_SOLVE'
    for line in path.read_text(errors='replace').splitlines():
        if line.startswith(tag+' '):
            solves.append(int(line.split()[1]))
        if line.startswith('WIND_TUPLES '):
            _, stage, step, count, total, xor = line.split()
            key = int(step)
            if key in data or stage != ('launch' if key == 0 else 'inlet') or int(count) <= 0:
                raise ValueError('Malformed generator witness at '+str(key))
            data[key] = [int(count), total, xor]
    if solves != list(range(1, PUSHES+1)) or sorted(data) != list(range(PUSHES+1)):
        raise ValueError(f'Incomplete push record ({len(solves)} solves, {len(data)} RNG receipts)')
    return [data[j] for j in range(PUSHES+1)]


def check_build(root):
    binary = root/'tree/amps'
    lines = (root/'build.sha256').read_text().splitlines()
    if digest(binary) != lines[0].split()[0]:
        raise ValueError('The executable is different from the recorded build')
    audit = json.loads((root/'A/keys.json').read_text())
    if (audit['status'] != 'PASS' or audit['seeds'] != list(SEEDS) or
            audit['production_header_sha256'] != digest(
                root/'tree/test/srcGCUniformOscillation/bounded_wind_comparison.h')):
        raise ValueError('Missing RNG check for this build')
    if digest(root/'tree/input/test/moon-plasma-nightly.in') != digest(ROOT/'input/test/moon-plasma-nightly.in'):
        raise ValueError('The Table template changed since build')
    return binary


def launch(root, lane, label, spawned=None):
    binary = check_build(root)
    args, text = make_deck(lane, label)
    # No rank sees the same process slot as another lane. Use four disjoint
    # sets of physical CPUs on this workstation, never sibling SMT threads.
    cpus = sorted(os.sched_getaffinity(0))
    physical = {}
    for cpu in cpus:
        base = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
        key = (base/'thread_siblings_list').read_text().strip()
        physical.setdefault(key, cpu)
    first = RANKS*LANES.index(lane)
    cpus = list(physical.values())[first:first+RANKS]
    if len(cpus) != RANKS:
        raise RuntimeError('Insufficient cores for four concurrent lanes')
    path = root/'runs'/lane/label
    path.mkdir(parents=True, exist_ok=False)
    (path/'run.in').write_text(text)
    # mpiexec assigns local ranks 0..3. No shell expansion of user-supplied
    # deck names, paths or commands is involved in this binding wrapper.
    command = ['mpiexec', '--bind-to', 'none', '-n', str(RANKS), 'bash', '-c',
               'cpu=('+ ' '.join(map(str, cpus)) +'); exec taskset -c "${cpu[$OMPI_COMM_WORLD_RANK]}" "$@"',
               'bind-rank', str(binary), '-i', 'run.in']
    manifest = dict(command=command, ranks=RANKS, threads=1, cpus=cpus, seed=args.seed,
                    steps=PUSHES, sample_every=CADENCE, geometry=args.geometry, solver=args.solver,
                    observation_inputs=[], input_sha256=digest(path/'run.in'),
                    population_observer_steps=0 if label == 'duplicate' else PUSHES,
                    executable_sha256=digest(binary), environment=THREAD_ENV,
                    source_revision=(root/'revision').read_text().splitlines()[0],
                    source_inventory_sha256=digest(root/'sources'), start_unix_s=time.time())
    save(path/'run_manifest.json', manifest)
    start = time.monotonic()
    with (path/'stdout.log').open('xb') as log:
        p = subprocess.Popen(command, cwd=path, env={**os.environ, **THREAD_ENV},
                             stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        if spawned is not None:
            spawned.set()
        print(f'{lane} {label} launched pid={p.pid} cores={cpus}', flush=True)
        rc = p.wait()
    save(path/'exit.json', dict(returncode=rc, mpi_processes=RANKS, elapsed_s=time.monotonic()-start))
    if rc:
        raise RuntimeError(f'Exit {rc} in {path}')
    save(path/'rng.json', receipts(path/'stdout.log', args.solver))
    tapes = sorted(path.glob('population_*'))
    if bool(tapes) != (label != 'duplicate'):
        raise RuntimeError(f'Unexpected observer state in {path}')
    ordinary = sorted(f for f in path.iterdir() if f.is_file() and not f.name.startswith('population_'))
    hashes = ''.join(f'{digest(f)}  {f.name}\n' for f in ordinary)
    (path/'SHA256SUMS').write_text(hashes)
    save(path/'complete.json', dict(status='PASS', count=len(ordinary), observed_files=len(tapes),
         observer_bytes=sum(f.stat().st_size for f in tapes), ordinary_sha256=digest(path/'SHA256SUMS')))
    print(f'{lane} {label} finished in {time.monotonic()-start:.1f} s', flush=True)
    return path


def initial(root):
    """Start the two body-free jobs first, then overlap sphere work immediately.

    The same-rank repeat and observer-off parity test are scheduled before
    any subsequent independent seed. A failed lane cannot be hidden by the
    other three. No earlier case directory is ever reused or overwritten.
    """
    import threading
    check_build(root)
    if shutil.disk_usage(root).free < 450*2**30:
        raise RuntimeError('Insufficient free space for four initial tape filesets')
    def pair(lane, event):
        launch(root, lane, '8101', event)
        launch(root, lane, 'duplicate')
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        jobs = []
        for lane in LANES:
            event = threading.Event()
            job = pool.submit(pair, lane, event)
            jobs.append(job)
            while not event.wait(1):
                if job.done():
                    job.result()
        for job in jobs:
            job.result()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--initial', action='store_true', help='launch seed 8101 and its repeat in all four lanes')
    args = parser.parse_args()
    if args.initial:
        initial(args.root.resolve())
    else:
        for lane in LANES:
            for label in [str(s) for s in SEEDS]+['duplicate']:
                make_deck(lane, label)
        print('68 input transformations checked. No MPI run requested.')
