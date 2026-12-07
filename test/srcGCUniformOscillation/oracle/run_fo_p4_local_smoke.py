"""Record one serial full-orbit ECSIM timing pair on a Linux/Open MPI host."""

import argparse
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time

from application_screen import sha, write_json


SOLVER = """#begin linear_solver: ecsim
  max_iter_per_call = 200
  max_restarts = 3
#end linear_solver
"""
ARMS = ('baseline', 'cached')


def bind(cpus, command):
    # MPI starts the rank unbound. Set its Linux affinity by OS CPU ID
    # before AMPS calls MPI_Init or starts threads. Record the actual mask
    # inherited by exec, rather than copying the intended plan into stdout.
    rank = int(os.environ['OMPI_COMM_WORLD_RANK'])
    os.sched_setaffinity(0, {cpus[rank]})
    write_json(Path(f'rank-{rank}.json'),
               {'rank':rank, 'host':socket.gethostname(), 'pid':os.getpid(), 'cpus':sorted(os.sched_getaffinity(0))})
    os.execv(command[0], command)


def launch(root, arm, executable, launcher, cpus, plan, timeout):
    command = [launcher, '-n', str(len(cpus)), '--bind-to', 'none',
               sys.executable, '-B', str(Path(__file__).resolve()), '--bind-rank',
               ','.join(map(str, cpus)), str(executable), '-i', 'solver.in']
    return capture(root, root/arm, arm, executable, command, plan['layout'], plan, timeout)


def capture(inputs, path, arm, executable, command, layout, plan, timeout):
    """Run one timed arm and retain inputs, raw output and launcher status."""
    path.mkdir()
    shutil.copyfile(inputs/'application-screen.params', path/'application-screen.params')
    shutil.copyfile(inputs/'solver.in', path/'solver.in')
    if (sha(path/'application-screen.params') != plan['input_sha256']
            or sha(path/'solver.in') != plan['solver_sha256']):
        raise ValueError('input changed after freezing the plan')
    if sha(executable) != plan['executables'][arm]:
        raise ValueError(f'{arm} executable changed after freezing')
    wanted = {
        'AMPS_SCREEN_PROFILE_STEP':'1', 'AMPS_SCREEN_FULL_ORBIT':'1',
        'AMPS_SCREEN_MARKERS_PER_SPECIES':'64', 'AMPS_SCREEN_COUNTER_STRIDE':'8192',
        'AMPS_SCREEN_CURRENT_ESTIMATOR':plan['estimator'],
        'OMP_NUM_THREADS':'1', 'OPENBLAS_NUM_THREADS':'1',
    }
    # Keep the profiler under test and remove interactive fixture options
    # and dynamic preloads that could change physics or trace MPI traffic.
    env = {k:v for k, v in os.environ.items()
           if not k.startswith(('AMPS_SCREEN_', 'AMPS_SW1_')) and k not in ('LD_PRELOAD', 'LD_AUDIT')}
    env.update(wanted)
    with (path/'stdout.log').open('x') as stdout, (path/'stderr.log').open('x') as stderr:
        start = time.monotonic()
        try:
            status = subprocess.run(command, stdout=stdout, stderr=stderr, env=env,
                                    cwd=path, timeout=timeout).returncode
        except (OSError, subprocess.TimeoutExpired) as error:
            stderr.write(f'{error}\n')
            status = 124 if isinstance(error, subprocess.TimeoutExpired) else 127
        end = time.monotonic()
    if sha(executable) != plan['executables'][arm]:
        raise ValueError(f'{arm} executable changed while running')
    # Preserve partial stdout and the real return code so a failed solve
    # stays distinguishable from clean timing evidence.
    write_json(path/'run.json', dict(layout, returncode=status, mpi_tracing=False,
                                    binary_sha256=sha(executable), stdout_sha256=sha(path/'stdout.log'),
                                    start=start, end=end, command=command, environment=wanted))
    return status


def main():
    if sys.argv[1:2] == ['--bind-rank']:
        bind([int(cpu) for cpu in sys.argv[2].split(',')], sys.argv[3:])
        return
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('baseline', type=Path)
    cli.add_argument('cached', type=Path)
    cli.add_argument('packet', type=Path)
    cli.add_argument('output', type=Path)
    cli.add_argument('--revision', required=True, help='shared AMPS source pin, before the baseline-only patch')
    cli.add_argument('--cpus', required=True, help='OS CPU IDs in MPI rank order, separated by commas')
    cli.add_argument('--launcher', default='mpiexec')
    cli.add_argument('--timeout', type=int, default=2400)
    cli.add_argument('--estimator', choices=('local-smoothed', 'support-normalized'), default='local-smoothed')
    args = cli.parse_args()
    paths = [path.resolve(strict=True) for path in (args.baseline, args.cached)]
    inputs = [sha(path) for path in paths]
    if inputs[0] == inputs[1]:
        cli.error('reference and cached binaries must differ')
    cpus = [int(value) for value in args.cpus.split(',')]
    if not set(cpus) <= os.sched_getaffinity(0) or len(cpus) != len(set(cpus)):
        cli.error('CPU IDs must be available and unique')
    launcher = shutil.which(args.launcher)
    if launcher is None:
        cli.error('Open MPI launcher unavailable')
    root = args.output.resolve()
    root.mkdir()
    shutil.copyfile(args.packet, root/'application-screen.params')
    (root/'solver.in').write_text(SOLVER)
    host = socket.gethostname()
    plan = {
        'campaign':'local-smoke', 'pairs':1, 'source_revision':args.revision,
        'executables':dict(zip(ARMS, inputs)), 'input_sha256':sha(root/'application-screen.params'),
        'solver_sha256':sha(root/'solver.in'), 'estimator':args.estimator,
        'layout':{'allocation':f'workstation:{host}:{root.name}',
                  'placement':[f'{host}:{cpu}' for cpu in cpus]},
    }
    write_json(root/'plan.json', plan)
    for arm, path in zip(ARMS, paths):
        # Refuse to start a second measurement after an unsuccessful
        # launcher. A timed-out MPI launcher can leave rank cleanup pending.
        if launch(root, arm, path, launcher, cpus, plan, args.timeout):
            return 2
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
