#!/usr/bin/env python3
"""Coordinate OFF histories, observer parity, precision and charge analysis.

Run after phase4_launch.py --initial. Each MPI lane is independent. A lane
cannot spend the remaining 15 seeds until its repeat shows that recording
does not perturb the full trajectory. Replay runs in separate processes,
bounded by a fixed queue and a minimum free-space check. There is never an
ON run here. An accepted charge forecast on copies of the OFF trajectories
cannot establish a coupled field response or an application error budget.
"""
import argparse
from collections import Counter
import concurrent.futures as cf
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import traceback

import phase4_statistics as stats
import phase4_charge_audit
import phase4_status
from phase4_launch import (LANES, PUSHES, SEEDS, THREAD_ENV, check_build, digest,
                           launch, make_deck, save)

HERE = Path(__file__).resolve().parent
EXPECTED_WINDOWS = 2*PUSHES + 200  # single push, launch prefix, late prefix
# These are scratch-space limits, not scientific thresholds. Each lane can
# have one running MPI job plus two unconsumed tapes. The disk reserve also
# covers the last part of the other three simultaneous writes.
RESERVE = 420 * 2**30
MAX_OUTSTANDING = 2
BULK = re.compile(r'population_(?:(?:particles|ids)_v1-r[0-3]-s(\d+)\.bin|'
                  r'cells_v1-r[0-3]-s(\d+)\.tsv|(?:current|vertices)_v1-r[0-3]\.tsv)\Z')


class GateStop(Exception):
    """Keep a scientific miss distinct from an execution failure."""
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def read(path):
    with path.open() as handle:
        return json.load(handle)


def emit(message):
    print(time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), message, flush=True)


def wait_first(root, path):
    """Use completed receipts, never the existence of a 600th sample alone."""
    while not (path/'complete.json').exists():
        if (path/'exit.json').exists() and read(path/'exit.json')['returncode']:
            raise RuntimeError(f'MPI failure in {path}')
        try:
            os.kill(int((root/'initial.pid').read_text()), 0)
        except ProcessLookupError:
            if not (path/'complete.json').exists():
                raise RuntimeError(f'Initial launcher exited without {path}/complete.json')
        time.sleep(15)


def science(root, path):
    # Catch an accidental edit to any input or rerun with a different AMPS
    # executable before pooling. Ignore no-op zero exits from partial scorers.
    record = read(path/'run_manifest.json')
    if (record['executable_sha256'] != digest(check_build(root)) or
            (path/'run.in').read_text() != make_deck(path.parent.name, path.name)[1]):
        raise ValueError(f'Input or build changed for {path}')
    out = path/'metrics.json'
    if not out.exists():
        with (path/'metrics.building').open('xb') as f, (path/'metrics.log').open('xb') as log:
            rc = subprocess.run([sys.executable, '-B', str(HERE/'phase4_metrics.py'), str(path)],
                                stdout=f, stderr=log, env={**os.environ, **THREAD_ENV}).returncode
        result = read(path/'metrics.building')
        if rc != dict(PASS=0, FAIL=1, ERROR=2, SKIPPED=3)[result['status']]:
            raise ValueError(f'Inconsistent metrics return code for {path}')
        (path/'metrics.building').replace(out)
    data = read(out)
    emit(f"{path.parent.name} {path.name} science {data['status']}")
    if data['status'] != 'PASS':
        raise GateStop(data['status'], f"Cannot certify {path} science: {data.get('reason',data['status'])}")


def stream_crosscheck(runs):
    """Test realized input equality across solvers, geometry and seed groups.

    For each seed the two solvers must agree on the launch, and all four
    arms must agree on all 600 injections (before subsequent evolution).
    The sphere excludes initial particles, so compare its launch separately.
    No different seeds may deliver the same complete tuple fingerprint.
    """
    prior = {}
    for seed in SEEDS:
        data = {lane: read(runs/lane/str(seed)/'rng.json') for lane in LANES}
        if any(len(v) != PUSHES+1 for v in data.values()):
            raise ValueError('Missing observed generator event')
        for kind in ('sphere', 'wind'):
            if data['native-'+kind][0] != data['nodal-'+kind][0]:
                raise GateStop('FAIL', f'Launch disagreement at {seed} for {kind}')
        if any(v[1:] != data['native-wind'][1:] for v in data.values()):
            raise GateStop('FAIL', f'Reservoir disagreement at {seed}')
        for row in data['native-wind'] + [data['native-sphere'][0]]:
            witness = tuple(row)
            if witness in prior:
                raise GateStop('FAIL', f'Tuple stream repeated across {seed} and {prior[witness]}')
            prior[witness] = seed
    return dict(status='PASS', seeds=len(SEEDS), unique_receipts=len(prior),
                launches=len(SEEDS)*len(LANES), inlet_receipts=len(SEEDS)*len(LANES)*PUSHES)


def compact(path, output, result):
    """Retire generated scratch only after a complete and hashed replay.

    At about 55 GiB per trajectory, the 64 raw tapes cannot coexist on a
    development workstation. Keep every ordinary output, the first full
    trajectory for each method/geometry, all terminal cell/master maps,
    the input file checksums and a deterministic replay recipe. Keep launch,
    both window boundaries, the endpoints of the worst leaf ratio per trial
    and the preceding states. An anomalous tape remains intact.
    """
    if path.name == '8101' or result['status'] != 'PASS' or result.get('master_diagnostic') != 'PASS':
        return
    if result['windows'] != EXPECTED_WINDOWS or result['steps'] != PUSHES:
        raise ValueError('No storage reduction for incomplete replays')
    keep = {0, 1, 399, 400, 401, 599, 600}
    rows = [r for r in result['worst_ratio_witnesses'] if r['site_kind']=='leaf']
    for trial in {r['trial'] for r in rows}:
        extreme = max((r for r in rows if r['trial']==trial),
                      key=lambda r: float(r['ratio_lower_ratio']))
        for name in ('ratio_P_step', 'ratio_D_step'):
            k = int(extreme[name])
            keep.update([k-1, k])
    hashes = {line.split('  ', 1)[1] for line in (output/'input.sha256').read_text().splitlines()}
    files = []
    for item in path.glob('population_*'):
        match = BULK.fullmatch(item.name)
        if match:
            step = match[1] or match[2]
            if step is not None and int(step) in keep:
                continue
            if item.is_symlink() or not item.is_file() or item.name not in hashes:
                raise ValueError('Unverified scratch input '+str(item))
            files.append(item)
    # Atomic rename on the same filesystem. Only files from this exact run
    # and the authenticated list above can enter temporary storage.
    save(output/'retention.json', dict(keep_steps=sorted(keep), scratch_files=len(files),
         scratch_bytes=sum(item.stat().st_size for item in files), input_sha256=digest(output/'input.sha256'),
         rerun='Use the pinned AMPS executable and run.in in a fresh 4-rank directory. '
               'Verify population_* against charge/input.sha256 before replay.'))
    with tempfile.TemporaryDirectory(dir=path, prefix='.consumed-') as temp:
        for item in files:
            item.rename(Path(temp)/item.name)


def replay(path, exe):
    output = path/'charge'
    if not output.exists():
        command = [sys.executable, '-B', str(HERE/'phase4_charge_run.py'), str(path),
                   str(output), '--case', path.parent.name, '--seed', path.name, '--executable', str(exe)]
        with (path/'charge.log').open('xb') as log:
            rc = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env={**os.environ, **THREAD_ENV}).returncode
        if rc not in (0, 1, 77):
            raise RuntimeError(f'Charge execution failed in {path}')
    result = read(output/'result.json')
    phase4_charge_audit.check_receipt(result)
    if 'windows' not in result:
        raise GateStop(result['status'], f'Charge replay stopped in {output}')
    if (result['case'] != path.parent.name or result['seed'] != int(path.name)
            or result.get('executable_sha256') != digest(exe) or result.get('windows') != EXPECTED_WINDOWS):
        raise ValueError(f'Charge coverage incomplete in {output}')
    receipt = output/'SHA256SUMS'
    if not receipt.exists():
        files = sorted(f for f in output.rglob('*') if f.is_file())
        receipt.write_text(''.join(f'{digest(f)}  {f.relative_to(output)}\n' for f in files))
        compact(path, output, result)
    emit(f"{path.parent.name} {path.name} charge {result['status']}")
    return result['status']


def run_lane(root, lane, pool, exe):
    arm = root/'runs'/lane
    for label in ('8101', 'duplicate'):
        path = arm/label
        wait_first(root, path)
        science(root, path)
    check = stats.parity_check(root, lane)
    save(arm/'parity.json', check)
    emit(f"{lane} parity {check['status']}")
    if check['status'] != 'PASS':
        raise GateStop(check['status'], f'Observer changed the {lane} trajectory')
    pending = []
    # Alternate the two groups by pair index. The launch sequence, solver,
    # seed and physical masks never depend on a measured plasma statistic.
    order = [k for pair in zip(SEEDS[:8], SEEDS[8:]) for k in pair]
    for seed in order:
        if len(pending) >= MAX_OUTSTANDING:
            pending.pop(0).result()
        path = arm/str(seed)
        if not (path/'complete.json').exists():
            if path.exists():
                raise RuntimeError(f'Retaining incomplete history {path}')
            # Do not spin forever if a failed replay has correctly kept
            # its inputs. Demand an explicit recovery after an hour with
            # insufficient headroom, preserving the existing histories.
            until = time.monotonic()+3600
            while shutil.disk_usage(root).free < RESERVE:
                if time.monotonic() >= until:
                    raise GateStop('SKIPPED', 'Insufficient space for additional observer files')
                emit(f'{lane} waiting for free observer storage')
                time.sleep(60)
            launch(root, lane, str(seed))
        if seed != SEEDS[0]:
            science(root, path)
        pending.append(pool.submit(replay, path, exe))
    for job in pending:
        job.result()


def assess(root):
    # The full-window maximum is distinct from each single-step forecast.
    # Keep the diagnostic counts separate, without counting cells, seconds
    # or windows as independent precision replicates.
    inputs = stream_crosscheck(root/'runs')
    save(root/'A/realized-inputs.json', inputs)
    stats_result = stats.campaign(root)
    save(root/'statistics.json', stats_result)
    audit = phase4_charge_audit.audit(root/'runs')
    save(root/'charge-audit.json', audit)
    charges = {}
    for lane in LANES:
        for seed in SEEDS:
            path = root/'runs'/lane/str(seed)/'charge/result.json'
            r = read(path)
            charges[f'{lane}/{seed}'] = dict(status=r['status'], windows=r['windows'],
                worst_midpoint=float(r['midpoint_max_gross_relative']),
                worst_leaf_ratio=max(float(w['ratio_lower_ratio']) for w in r['worst_ratio_witnesses']
                                     if w['site_kind']=='leaf'),
                activity=r['activity'], leaf_scores=r['leaf_scores'],
                master_diagnostic=r['master_diagnostic'], sha256=digest(path))
    save(root/'charge.json', charges)
    verdicts = [r['status'] for r in charges.values()]
    return dict(status=stats.status_for([stats_result['status'], inputs['status'], audit['status']]+verdicts),
                baseline=stats_result['status'], histories=stats_result['run_counts'],
                stream_audit=inputs['status'], replay_counts=dict(Counter(verdicts)),
                allocation='PROVISIONAL', intervention='SKIPPED', validation='SKIPPED')


def publish(root):
    """Refresh the human-readable monitor independently of scientific scores."""
    status = phase4_status.markdown(phase4_status.snapshot(root))
    working = root/'STATUS.md.part'
    working.write_text(status)
    working.replace(root/'STATUS.md')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--executable', required=True, type=Path)
    parser.add_argument('--workers', type=int, choices=range(1,9), default=8)
    args = parser.parse_args()
    root = args.root.resolve()
    exe = args.executable.resolve(strict=True)
    with (root/'pipeline.lock').open('a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        check_build(root)
        save(root/'pipeline.json', dict(pid=os.getpid(), replay_workers=args.workers,
             started_unix_s=time.time(), runner_sha256=digest(Path(__file__)), replay_sha256=digest(exe)))
        failures = {}
        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool, cf.ThreadPoolExecutor(4) as lanes:
            jobs = {lanes.submit(run_lane, root, lane, pool, exe):lane for lane in LANES}
            while jobs:
                publish(root)
                done, _ = cf.wait(jobs, timeout=60, return_when=cf.FIRST_COMPLETED)
                for job in done:
                    lane = jobs.pop(job)
                    try:
                        job.result()
                    except Exception as issue:
                        failures[lane] = dict(status=getattr(issue, 'status', 'ERROR'),
                                              detail=traceback.format_exc())
                        save(root/'runs'/lane/'error.json', failures[lane])
                        emit(f'{lane} stopped. {failures[lane]}')
        if failures:
            result = dict(status=stats.status_for([f['status'] for f in failures.values()]),
                          incomplete_lanes=failures)
        else:
            try:
                result = assess(root)
            except Exception as issue:
                result = dict(status=getattr(issue, 'status', 'ERROR'), detail=traceback.format_exc())
        save(root/'result.json', result)
        publish(root)
        emit(f"Campaign {result['status']}")
        return int(result['status'] != 'PASS')


if __name__ == '__main__':
    raise SystemExit(main())
