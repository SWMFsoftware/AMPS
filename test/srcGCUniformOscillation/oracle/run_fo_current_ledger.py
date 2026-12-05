"""Run or replay the two-step NORM cold full-orbit ledger on physical MPI owners.

Each signed pair holds the launch, rank layout and current law fixed. It
changes only the sign of the charge modulation. The transverse work control
is separate because its applied electric field changes the initial value
problem. Use fo_ledger_sheet_reference.py for the subsequent physics score.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import subprocess

from application_screen import sha, write_json
from fo_current_ledger import analyze


def run(args):
    target = args.output.resolve()
    target.mkdir()
    arms = ('laboratory', 'advective')
    cases = [(*case, 'axial') for case in product((1, 4), arms, ('full', 'taper'),
                                                  ('moving', 'rest'), (-2, 0, 2))]
    cases += [(rank, arm, 'full', 'moving', 2, 'work') for rank, arm in product((1, 4), arms)]
    if args.smoke:
        cases = [(1, 'laboratory', 'full', 'rest', 0, 'axial'),
                 (1, 'advective', 'taper', 'moving', 2, 'axial'),
                 (4, 'advective', 'full', 'moving', 2, 'work')]
    binary = args.executable.resolve() if args.executable else None
    binary_hash = sha(binary) if binary else None
    contract = Path(__file__).resolve().parents[3]/'src/pic/ecsim/FULL_ORBIT_IMPROVEMENT_PROPOSAL.md'
    packet = dict(contract_sha256=sha(contract), scorer_sha256=sha(Path(__file__).with_name('fo_current_ledger.py')),
                  launcher_sha256=sha(Path(__file__)), threshold=1e-12, replay=bool(args.replay))
    write_json(target/'config.json', packet)

    def process(case):
        rank, arm, shape, frame, level, control = case
        key = f'{rank}-{arm}-{shape}-{frame}-{level}-{control}'
        out = target/key
        out.mkdir()
        raw = args.replay.resolve()/key if args.replay else out
        try:
            requested = dict(ranks=rank, arm=arm, shape=shape, frame=frame, level=level, control=control)
            if binary:
                cmd = [args.launcher, '-n', str(rank), str(binary), '--fo-current-ledger',
                       shape, frame, str(level), control]
                env = {k:v for k,v in os.environ.items() if not k.startswith('AMPS_SCREEN_')}
                env.update(AMPS_SCREEN_CURRENT_ESTIMATOR=arm, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
                write_json(out/'manifest.json', dict(requested, command=cmd, exe_sha256=binary_hash,
                                                      contract_sha256=packet['contract_sha256'], threads=1))
                with (out/'run.log').open('x') as stream:
                    rc = subprocess.run(cmd, cwd=out, env=env, stdout=stream,
                                        stderr=subprocess.STDOUT, timeout=args.timeout).returncode
                (out/'exit').write_text(str(rc)+'\n')
            else:
                original = json.loads((raw/'manifest.json').read_text())
                if any(original[k]!=v for k,v in requested.items()):
                    raise ValueError('archive manifest differs from the requested case')
                write_json(out/'manifest.json', dict(original, raw=str(raw)))
            score = analyze(raw, out/'currents.npz')
            with (out/'current-ledger.jsonl').open('x') as log:
                for step in score['steps']:
                    print(json.dumps(step, allow_nan=False), file=log)
            with (out/'receipt.jsonl').open('x') as log:
                print(json.dumps(score['receipt'], allow_nan=False), file=log)
            write_json(out/'metrics.json', score)
            result = dict(status=score['status'], physical_qualification='SKIPPED',
                          reason='Accounting scored here. Signed-pair physical transport requires its own reference.')
        except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as exc:
            result = dict(status='ERROR', reason=str(exc))
        write_json(out/'result.json', result)
        print(key, result['status'], flush=True)
        return result['status']

    # These are independent MPI worlds with separate mutable working directories.
    # Default to one job so local rank availability is explicit.
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        counts = Counter(pool.map(process, cases))
    write_json(target/'summary.json', dict(accounting=dict(counts), cases=len(cases)))
    return int(counts['ERROR']+counts['FAIL']>0)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--executable', type=Path, help='linked fo-application-screen-norm binary')
    source.add_argument('--replay', type=Path, help='existing raw case directories to analyze read-only')
    parser.add_argument('output', type=Path, help='fresh output directory')
    parser.add_argument('--launcher', default='mpiexec')
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--timeout', type=int, default=600, help='watchdog seconds for a single MPI job')
    parser.add_argument('--smoke', action='store_true', help='neutral, charged and signed-work controls only')
    options = parser.parse_args()
    if options.jobs<1 or options.timeout<1:
        parser.error('jobs and timeout must be positive')
    raise SystemExit(run(options))
