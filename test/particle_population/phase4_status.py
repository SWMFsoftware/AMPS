#!/usr/bin/env python3
"""Read only small completion records and progress logs, even during MPI writes."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import shutil
import time

ARMS = ('native-wind','nodal-wind','native-sphere','nodal-sphere')


def receipt(file):
    if not file.is_file():
        return {}
    try:
        return json.loads(file.read_text())
    except json.JSONDecodeError:
        # A concurrent writer may be finishing a record. Never award credit
        # until the JSON parses. The full scorers independently verify hashes.
        return {}


def last(file, pattern):
    if not file.is_file():
        return 0
    steps = re.findall(pattern, file.read_text(errors='replace'), re.MULTILINE)
    return int(steps[-1]) if steps else 0


def snapshot(root):
    rows = []
    for name in ARMS:
        lane = root/'runs'/name
        finished, fires, charges = 0, Counter(), Counter()
        progressing, analyzing = [], []
        for case in sorted(lane.iterdir()) if lane.is_dir() else []:
            if not case.is_dir() or case.name not in ('duplicate', *map(str, range(8101,8109)),
                                                       *map(str, range(8201,8209))):
                continue
            if receipt(case/'complete.json').get('status') == 'PASS':
                finished += 1
            else:
                step = last(case/'stdout.log', r'^WIND_(?:NATIVE_AMR|NODAL)_SOLVE (\d+) ')
                progressing.append([case.name, step])
            if (case/'metrics.json').exists():
                fires[receipt(case/'metrics.json').get('status', 'unreadable')] += 1
            if (case/'charge').exists():
                outcome = receipt(case/'charge/result.json').get('status')
                if outcome:
                    charges[outcome] += 1
                else:
                    analyzing.append([case.name, last(case/'charge/replay.log', r'^REPLAY_PROGRESS push=(\d+) ')])
        rows.append(dict(arm=name, completed=finished, mpi_pushes=progressing, science=fires,
                         repeat=receipt(lane/'parity.json').get('status', 'pending'), replay_pushes=analyzing,
                         charge=charges, stopped=receipt(lane/'error.json').get('status')))
    return dict(time_utc=time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()),
                free_GiB=shutil.disk_usage(root).free//2**30, arms=rows,
                verdict=receipt(root/'result.json').get('status', 'pending'))


def markdown(data):
    def pushes(values):
        return ', '.join(f'{seed} ({step}/600)' for seed, step in values) or '–'

    def counts(values):
        return ', '.join(f'{n} {status}' for status, n in sorted(values.items())) or '–'

    lines = ['# Phase 4 population-control baselines', '',
             f"Updated {data['time_utc']} UTC. Available disk space is {data['free_GiB']} GiB.",
             '', '| Arm | MPI complete | Current seed (pushes) | History checks | Repeat | Charge replay in progress | Charge checks | Stop |',
             '|---|---:|---|---|---|---|---|---|']
    for row in data['arms']:
        lines.append(f"| {row['arm']} | {row['completed']}/17 | {pushes(row['mpi_pushes'])} | "
                     f"{counts(row['science'])} | {row['repeat']} | {pushes(row['replay_pushes'])} | "
                     f"{counts(row['charge'])} | {row['stopped'] or '–'} |")
    lines += ['', f"Overall decision **{data['verdict']}**. Each arm has 16 independent seeds and one duplicate.",
              'Each charge replay analyzes copies of one recorded history. No live operation is enabled.',
              'A pending count alone cannot distinguish a running job from an interrupted one. Check the logs and process IDs in the campaign directory.']
    return '\n'.join(lines)+'\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--json', action='store_true')
    args = parser.parse_args()
    data = snapshot(args.root)
    print(json.dumps(data, indent=2) if args.json else markdown(data), end='\n' if args.json else '')
