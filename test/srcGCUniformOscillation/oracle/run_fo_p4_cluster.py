"""Record the two P4 layouts in site-provided exclusive MPI allocations."""

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import socket
import sys

from application_screen import sha
from fo_p4_timing import ARMS, compare, check, score_run
from run_fo_p4_local_smoke import SOLVER, capture


def save(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def rank_receipt(command):
    # The scheduler or MPI launcher binds ranks. Record the mask actually
    # inherited by the solver, and never repair an incorrect site mapping.
    keys = ('OMPI_COMM_WORLD_RANK', 'SLURM_PROCID', 'PMI_RANK', 'PMIX_RANK')
    rank = int(next(os.environ[key] for key in keys if key in os.environ))
    save(Path(f'rank-{rank}.json'), dict(rank=rank, host=socket.gethostname(),
                                        cpus=sorted(os.sched_getaffinity(0))))
    if command:
        os.execv(command[0], command)


def read_layout(config):
    data = json.loads(config.read_text())
    allocation, placement, launcher = (data[key] for key in ('allocation', 'placement', 'launcher'))
    check(isinstance(allocation, str) and allocation, 'allocator identity is required')
    check(isinstance(placement, list) and placement and all(
        isinstance(slot, str) and re.fullmatch(r'[^:\s]+:\d+', slot) for slot in placement),
        'placement must list hostname:CPU slots in MPI rank order')
    check(len(set(placement)) == len(placement), 'multiple ranks share one CPU')
    check(isinstance(launcher, list) and launcher and all(isinstance(s, str) and s for s in launcher),
          'launcher must provide an argument list with no application command')
    executable = shutil.which(launcher[0])
    check(executable is not None, 'MPI launcher executable unavailable')
    return dict(allocation=allocation, placement=placement), [executable, *launcher[1:]]


def run_layout(args):
    smoke = args.mode == 'smoke'
    pairs = 1 if smoke else args.pairs
    check(smoke or pairs >= 5, 'formal layout requires at least five pairs')
    check(args.timeout > 0, 'positive timeout required')
    layout, launcher = read_layout(args.layout_config)
    binaries = dict(zip(ARMS, (args.baseline.resolve(strict=True), args.cached.resolve(strict=True))))
    hashes = {arm: sha(exe) for arm, exe in binaries.items()}
    check(len(set(hashes.values())) == len(ARMS), 'baseline and cached executables must differ')
    packet = args.packet.resolve(strict=True)

    # Each layout is written in its own sibling directory. Create it once
    # so a retry cannot overwrite, hide or mix observations with a prior job.
    root = args.output.resolve()
    if not smoke:
        root.mkdir(exist_ok=True)
        root = root/args.layout
    root.mkdir()
    shutil.copyfile(packet, root/'application-screen.params')
    (root/'solver.in').write_text(SOLVER)
    plan = dict(campaign='local-smoke' if smoke else 'cluster-v1', layout=layout, pairs=pairs,
                input_sha256=sha(root/'application-screen.params'), solver_sha256=sha(root/'solver.in'),
                executables=hashes, source_revision=args.revision, estimator=args.estimator)
    save(root/('plan.json' if smoke else 'layout-plan.json'), plan)
    save(root/'launcher.json', dict(launcher=launcher, commands_include_absolute_paths=True,
                                   launcher_host=socket.gethostname()))

    wrapper = [*launcher, sys.executable, '-B', str(Path(__file__).resolve()), '--rank']
    for pair in range(1, pairs+1):
        parent = root if smoke else root/f'pair-{pair:02d}'
        if not smoke:
            parent.mkdir()
        runs = {}
        for arm in ARMS if pair % 2 else ARMS[::-1]:
            exe, path = binaries[arm], parent/arm
            command = [*wrapper, str(exe), '-i', 'solver.in']
            status = capture(root, path, arm, exe, command, layout, plan, args.timeout)
            if status:
                return 2
            runs[arm] = score_run(path, arm, layout, plan)
        # Expose numerical mismatches as soon as a pair finishes. The
        # formal scorer later rechecks them and estimates uncertainty from
        # complete matched pairs in both layouts.
        save(parent/'numerical.json', compare(*(runs[arm] for arm in ARMS)))
    return 0


def assemble(root):
    names = ('target', 'small')
    plans = {name: json.loads((root/name/'layout-plan.json').read_text()) for name in names}
    shared = {k: v for k, v in plans['target'].items() if k != 'layout'}
    check(shared['campaign'] == 'cluster-v1' and shared['pairs'] >= 5,
          'expected a formal target layout')
    check(shared == {k: v for k, v in plans['small'].items() if k != 'layout'},
          'layouts differ in executable, configuration, or planned pair count')
    for name in names:
        for pair in range(1, shared['pairs']+1):
            check((root/name/f'pair-{pair:02d}'/'numerical.json').is_file(),
                  f'{name} pair {pair} did not complete')
    save(root/'plan.json', dict(shared, layouts={name: plans[name]['layout'] for name in names}))


def main():
    if sys.argv[1:2] == ['--rank']:
        rank_receipt(sys.argv[2:])
        return 0
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='mode', required=True)
    for mode in ('run-layout', 'smoke'):
        run = commands.add_parser(mode)
        for name in ('baseline', 'cached', 'packet', 'output', 'layout_config'):
            run.add_argument(name, type=Path)
        run.add_argument('--revision', required=True)
        run.add_argument('--estimator', choices=('local-smoothed', 'support-normalized'),
                         default='local-smoothed')
        run.add_argument('--timeout', type=int, default=2400)
        if mode == 'run-layout':
            run.add_argument('--layout', choices=('target', 'small'), required=True)
            run.add_argument('--pairs', type=int, default=5)
    commands.add_parser('assemble').add_argument('output', type=Path)
    args = parser.parse_args()
    try:
        if args.mode == 'assemble':
            assemble(args.output)
            return 0
        return run_layout(args)
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f'P4 campaign stopped: {error}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
