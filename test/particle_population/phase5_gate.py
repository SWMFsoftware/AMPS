#!/usr/bin/env python3
"""Join the C16 body-free or absorbing-sphere controls and score a complete stage.

Numerical safety, exposure to an edit and the population-reduction decision
are different results. Neither a rejected merge nor a fast run establishes
that the plasma statistics remain equivalent. Only the predeclared 76–150
window of four warm pairs determines eligibility for a longer campaign.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import csv
import json
import math
from pathlib import Path

import phase5_response as response
from phase5_cases import case, digest, SOLVERS
from phase5_response import require, gate

SEEDS = (8301, 8302, 8303, 8304)
MAX_CHARGE_FRACTION = .10
MIN_ACTIVITY = .05
FIRST_LATE = 401


def rows(path):
    with path.open(newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def traces(directory):
    # Both global hashes include velocities. Counts alone fail to detect
    # consumption of the reservoir stream by a population-dependent branch.
    lines = (directory/'stdout.log').read_text(errors='replace').splitlines()
    draws = [line for line in lines if line.startswith('WIND_TUPLES ')]
    solves = [line for line in lines if line.startswith(('WIND_NODAL_SOLVE ', 'WIND_NATIVE_AMR_SOLVE '))]
    return draws, solves


def identity(directory, solver, thermal, seed, arm, steps, sphere=False):
    """Pin the physical card and all receipt bytes before interpreting them."""
    manifest = json.loads((directory/'run_manifest.json').read_text())
    for key, value in dict(solver=solver, thermal=thermal, seed=seed, arm=arm, steps=steps,
                           geometry='sphere' if sphere else 'wind', threads=1).items():
        require(manifest[key] == value, f'{directory} changed {key}')
    require((directory/'run.in').read_text() == case(solver, arm, thermal, seed, steps, sphere=sphere)
            and digest(directory/'run.in') == manifest['input_sha256'], 'case input mismatch')
    hashes = {}
    for line in (directory/'SHA256SUMS').read_text().splitlines():
        sha, name = line.split('  ', 1)
        require(Path(name).name == name and name not in hashes, f'bad manifest entry {name}')
        require(sha == digest(directory/name), f'{directory}/{name} checksum mismatch')
        hashes[name] = sha
    require(set(hashes) == {f.name for f in directory.iterdir() if f.is_file()} - {'SHA256SUMS'},
            f'unsealed case files at {directory}')
    exit_record = json.loads((directory/'exit.json').read_text())
    require(exit_record['returncode'] == 0, f'{directory} MPI exit failure')
    draws, solves = traces(directory)
    require(len(draws) == steps+1 and len(solves) == steps, f'{directory} missing clock records')
    for step, line in enumerate(draws):
        parts = line.split()
        require(len(parts) == 6 and parts[1] == ('inlet' if step else 'launch')
                and int(parts[2]) == step and int(parts[3]) >= 0, 'incorrect random draw sequence')
    events = contacts(directory)
    require(len(events) == (steps+1 if sphere else 0), 'invalid impact count clock')
    return manifest, hashes, draws, solves, events


def contacts(directory):
    return [line for line in (directory/'stdout.log').read_text(errors='replace').splitlines()
            if line.startswith('WIND_SPHERE_STEP ')]


def anchor(root, solver, seed, first, off, sphere_arm=None):
    """Independent laboratory-current reference, from a matched real OFF prefix.

    D(K) is a maximum over master nodes and over prefixes of the window.
    A prefix beginning at the first push, recomputed on the unedited orbit, gives a lower bound
    for each leaf throughout that window. The minimum over *all* leaves is
    conservative even if the worst controller edit is on a different leaf.
    Neither the active solver's continuity error nor the controller's own
    moment tolerance may supply this denominator.
    """
    home = root/f'{solver}-{seed}'
    draws, solves = traces(home/'observer')
    # For initially cold plasma a longer prefix may be needed before
    # the absolute signed defect is resolved. The replay gives max over
    # prefixes, so extending a matching prefix is still a lower bound
    # on that maximum. Never read beyond the end of the scored window,
    # or substitute warm trajectories for cold ones. The late observer
    # only stores its last push, so its physical end must be exactly 401.
    end = len(solves)
    require(first <= end <= len(off[3]) and len(draws) == end + 1 and
            (end == first or (first == 1 and off[0]['thermal'] == 'cold' and end in (2,8,50))),
            f'incomplete OFF anchor {home}')
    gate(draws == off[2][:end+1] and solves == off[3][:end], 'anchor history differs from OFF')
    if sphere_arm:
        gate(contacts(home/'observer') == off[4][:end+1], 'contact prefix differs from OFF')
    config, = rows(home/'observer/population_config_v1-r0.tsv')
    require(int(config['seed']) == seed and int(config['base_cells']) == 16
            and int(config['steps']) == end-first+1 and int(config['run_steps']) == end
            and int(config['body']) == int(sphere_arm is not None) and int(config['ranks']) == off[0]['ranks']
            and response.METHODS[config['method']] == solver, 'charge anchor configuration mismatch')
    if first > 1:
        # The tape calls its two snapshots 0 and 1. The physical labels
        # must still identify 400 and 401 on all ranks.
        for rank in range(off[0]['ranks']):
            window, = rows(home/f'observer/population_window_v1-r{rank}.tsv')
            require(window == dict(rank=str(rank),physical_start_state=str(first-1),
                                   physical_final_push=str(first)), 'wrong late physical window')
    unit = float(config['marker_weight_unit'])*float(config['charge_C'])
    require(math.isfinite(unit) and unit > 0, 'invalid charge unit')
    path = home/'replay/charge-cells-from-1.tsv'
    require(digest(path) == (home/'charge-map.sha256').read_text().split()[0], 'OFF charge map mismatch')
    lower = {1: {}, 2: {}}
    for row in rows(path):
        channel = int(row['channel'])
        if row['trial'] != 'M1b-reset' or channel not in lower:
            continue
        leaf, d = int(row['leaf']), float(row['D_lo_C'])
        require(leaf not in lower[channel] and math.isfinite(d) and d >= 0, 'invalid leaf interval')
        lower[channel][leaf] = d
    require(all(set(m) == set(range(7680)) for m in lower.values()), 'incomplete OFF denominator')
    # A hard sphere can empty the central cells completely. Do not floor
    # their zero denominators. Prove exact zero edit there by constructing
    # the support of *all* editable cells on the OFF master trace, including
    # any nonedited neighbor sharing even one master. The bound is applied
    # on the full domain as before on the body-free path.
    support = set(range(7680))
    if sphere_arm:
        from phase6_charge import affected_leaves
        support = affected_leaves(home/'observer', off[0]['ranks'], sphere_arm)
    # Keep a guard well above binary64 conversion and product rounding, and
    # below the stored interval precision relevant to this decision.
    bounds = {name: min(lower[k][i] for i in support)*(1-1.e-12)
              for k, name in ((1,'ion'), (2,'signed'))}
    return unit, bounds, len(support)


def corner_envelope(directory, ranks, summary, arm):
    """Bound the charge history without relying on cancellation.

    Every eligible cell has eight unconstrained corners. At most eight
    coarse leaves meet at a master and every edited leaf contributes once
    per push. Thus 8 sum_t max_{cell,c}|delta_q(t,cell,c)| bounds every
    master prefix, including leaves that were not themselves edited. The
    fixed two-layer buffer is essential to this argument. The second mask
    adds only coarse cells separated from the patch by the same buffer.
    """
    count, removed, maximum = ([0]*len(summary) for _ in range(3))
    seen = set()
    ranks_present = set(directory.glob('population_wind_charge_v1_r*.tsv'))
    require(ranks_present == {directory/f'population_wind_charge_v1_r{i}.tsv' for i in range(ranks)},
            'charge rank files missing or duplicated')
    for path in sorted(ranks_present):
        for row in rows(path):
            t, x, y, z, edits = (int(row[n]) for n in ('push','i','j','k','removed'))
            key = (t,x,y,z)
            require(1 <= t <= len(summary) and edits > 0 and key not in seen, 'duplicate or invalid edited leaf')
            seen.add(key)
            gate(0 <= min(x,y,z) and max(x,y,z) < 16 and
                 (x < 2 or (arm == 'lateral' and x < 12 and (min(y,z) < 2 or max(y,z) >= 14))),
                 'editor reached protected cells')
            count[t-1] += 1
            removed[t-1] += edits
            for c in range(8):
                lo, d, hi = (float(row[f'{n}{c}']) for n in ('lo', 'd', 'hi'))
                require(math.isfinite(lo) and math.isfinite(hi) and lo <= d <= hi,
                        'corrupted corner enclosure')
                maximum[t-1] = max(maximum[t-1], -lo, hi)
    for i, row in enumerate(summary):
        gate(count[i] == int(row['active_cells']) and removed[i] == int(row['removed']),
             f'charge and owner edits disagree on push {i+1}')
    return maximum


def certify(maximum, first, root, solver, seed, off, sphere_arm=None, active_dir=None):
    """A failed sufficient bound is inconclusive, not a measured excess."""
    scaled = 8.*math.fsum(maximum[first-1:])
    if not scaled:
        return dict(status='PASS', first=first, P_upper_C=0., reason='exactly zero charge edit')
    if root is None:
        return dict(status='SKIPPED', first=first, reason='missing OFF charge anchor')
    unit, lower, support_count = anchor(root, solver, seed, first, off, sphere_arm)
    upper = scaled*unit*(1+1.e-12)
    require(math.isfinite(upper), 'nonfinite prefix envelope')
    resolved = upper <= MAX_CHARGE_FRACTION*min(lower.values())
    if not resolved and sphere_arm and first == 1 and active_dir is not None:
        # A cold sphere can remain almost neutral for many pushes, so
        # using the hottest cell against the quietest is not conclusive.
        # Retain the same 10% test and use the exact signed support on
        # both sides whenever we have a full history for this case.
        from phase6_charge import matched_certificate
        home = root/f'{solver}-{seed}'
        config, = rows(home/'observer/population_config_v1-r0.tsv')
        if int(config['steps']) == len(maximum):
            return matched_certificate(home, active_dir, off[0]['ranks'], sphere_arm,
                                       len(maximum), unit, MAX_CHARGE_FRACTION)
    return dict(status='PASS' if resolved else 'SKIPPED', first=first, P_upper_C=upper,
                reachable_leaves=support_count, zero_edit_leaves=7680-support_count, P_electron_C=0., D_lower_C=lower, ratio_upper=upper/min(lower.values()) if min(lower.values()) else None,
                reason='conservative bound' if resolved else 'needs full matched per-master replay')


def inventories(off_dir, active_dir, arm, summary):
    # Include arrivals, and sum counts before taking ratios. Using the mean
    # of per-push fractions would overweight sparsely populated pushes.
    regions = ['downstream'] + (['lateral'] if arm == 'lateral' else [])
    def totals(directory):
        counts = defaultdict(int)
        for r in rows(directory/'population_wind_layers_v1.tsv'):
            if 76 <= int(r['push']) <= 150 and r['region'] in regions and int(r['cells']):
                counts[f"{r['region']}-{r['i']}"] += int(r['after'])
        return counts
    a, b = totals(off_dir), totals(active_dir)
    require(set(a) == set(b) and len(a) == (12 if arm == 'lateral' else 2)
            and min(a.values()) > 0, 'incomplete reference layers')
    active = summary[75:150]
    triggers = sum(int(r['triggered_cells']) for r in active)
    idle = sum(int(r['idle_cells']) for r in active)
    # The hardware reservation is fixed at build time. This second ratio
    # measures live occupancy including unchanged electrons. It is not a
    # prediction of RSS or elapsed time and never replaces the mask gate.
    def population(records):
        return sum(int(r['ion_after'])+int(r['electron_after']) for r in records)
    off_population = population(list(rows(off_dir/'population_wind_v1.tsv'))[75:150])
    return dict(reduction=1-sum(b.values())/sum(a.values()), layers={k: 1-b[k]/a[k] for k in a},
                whole_box_marker_reduction=1-population(active)/off_population,
                triggered=triggers, idle=idle, idle_fraction=idle/triggers if triggers else None,
                off_count=sum(a.values()), active_count=sum(b.values()))


def unchanged(off, control):
    """Check that a passive callback or refused sweep leaves physics intact."""
    def science(hashes):
        return {k:v for k,v in hashes.items() if k.endswith(('.csv','.tsv')) and not k.startswith('population_')}
    files = science(control[1])
    gate(control[3] == off[3], 'no-edit path changed a solve')
    gate(control[4:] == off[4:], 'no-edit path changed collection')
    gate(files and files == science(off[1]), 'no-edit path changed physical outputs')
    return len(files)


def matched_control(root, solver, thermal, seed, steps, off, sphere=False):
    """Ordinary C16 must agree bit for bit. U32 shares the launch, not E(t)."""
    def shared(control):
        record = identity(root/f'{solver}-{thermal}-{seed}-{control}',solver,thermal,seed,control,steps,sphere)
        gate(record[2] == off[2], f'{control} launch or inlet draws changed')
        require(record[0]['executable_sha256'] == off[0]['executable_sha256'], 'mixed control build')
        return record
    plain = shared('ordinary')
    if sphere:
        return dict(status='PASS', byte_identical_files=unchanged(off,plain))
    uniform = shared('uniform-control')
    return dict(status='PASS', byte_identical_files=unchanged(off,plain), uniform_draws=len(uniform[2]))


def evaluate(args, solver, thermal, seed):
    from phase5_wind_ledger import score as ledger
    from phase5_samples import score as samples
    name = f'{solver}-{thermal}-{seed}-'
    off_dir, active_dir = (args.baselines or args.directory)/(name+'baseline'), args.directory/(name+args.arm)
    sphere_arm = args.arm if args.sphere else None
    active_score = response.score(active_dir, sphere=args.sphere)
    off_score = response.score(off_dir, sphere=args.sphere)
    if args.sphere and args.arm == 'impulse':
        gate(active_score['edit_pushes'] == active_score['prepared_edit_pushes'] == [1],
             'downstream perturbation must reach exactly the second solve')
    off = identity(off_dir, solver, thermal, seed, 'baseline', args.steps, args.sphere)
    active = identity(active_dir, solver, thermal, seed, args.arm, args.steps, args.sphere)
    require(all(active[0][k] == off[0][k] for k in ('executable_sha256','ranks','source_revision','environment')),
            'different paired build or runtime layout')
    gate(active[2] == off[2] and active[3][0] == off[3][0], 'unmatched initial solve or random streams')
    result = dict(status='PASS', seed=seed, solver=solver, thermal=thermal,
                  baseline=off_score, active=active_score, matched_draws=len(off[2]),
                  baseline_ledger=ledger(off_dir, sphere=args.sphere), active_ledger=ledger(active_dir, sphere=args.sphere),
                  baseline_samples=samples(off_dir, sphere=args.sphere), active_samples=samples(active_dir, sphere=args.sphere))
    if args.controls:
        result['control'] = matched_control(args.controls, solver, thermal, seed, args.steps, off, args.sphere)
    if not active_score['removed']:
        result['unchanged_files'] = unchanged(off,active)
    summary = list(rows(active_dir/'population_wind_v1.tsv'))
    maximum = corner_envelope(active_dir, active_score['ranks'], summary, args.arm)
    start_anchor = args.cold_anchors if thermal == 'cold' else args.anchors
    windows = [certify(maximum, 1, start_anchor, solver, seed, off, sphere_arm, active_dir)]
    if args.steps >= 600:
        windows.append(certify(maximum, FIRST_LATE, args.late_anchors, solver, seed, off, sphere_arm))
    result['charge'] = windows
    if any(window['status'] == 'FAIL' for window in windows):
        return dict(result, status='FAIL', reason='measured charge excess')
    if any(window['status'] != 'PASS' for window in windows):
        result.update(status='SKIPPED', reason='unresolved charge certificate')
    if thermal == 'warm' and active_score['live_edit_exposure'] != 'PASS':
        result.update(status='SKIPPED', reason='no warm edit reached response preparation')
    if thermal == 'warm' and args.steps >= 150 and args.arm != 'impulse':
        result['activity'] = inventories(off_dir, active_dir, args.arm, summary)
    return result


def evaluate_pair(task):
    args, solver, thermal, seed = task
    try:
        return evaluate(args, solver, thermal, seed)
    except ArithmeticError as exc:
        return dict(status='FAIL', reason=str(exc))
    except (OSError, ValueError, IndexError, KeyError, TypeError, csv.Error) as exc:
        return dict(status='ERROR', reason=str(exc))


def stage(args):
    # Partition by independent pairs, never by consecutive pushes. Each
    # worker checks the complete history, even when it has no live edits.
    tasks = [(args, solver, thermal, seed)
             for solver, thermal, seed in product(SOLVERS,args.thermal,args.seeds)]
    with ProcessPoolExecutor(max_workers=min(args.workers,len(tasks))) as pool:
        checks = {f'{solver}-{thermal}-{seed}': result
                  for (_,solver,thermal,seed), result in zip(tasks,pool.map(evaluate_pair,tasks))}
    decisions = {}
    for solver in SOLVERS:
        group = [checks[f'{solver}-warm-{seed}'] for seed in args.seeds if 'warm' in args.thermal]
        if (args.steps >= 150 and args.arm != 'impulse' and tuple(sorted(args.seeds)) == SEEDS and
                len(group) == 4 and all(r['status'] == 'PASS' for r in group)):
            mean = math.fsum(r['activity']['reduction'] for r in group)/4
            decisions[solver] = dict(status='PASS' if mean >= MIN_ACTIVITY else 'FAIL', reduction=mean,
                whole_box_marker_reduction=math.fsum(r['activity']['whole_box_marker_reduction'] for r in group)/4)
    statuses = {r['status'] for r in (*checks.values(), *decisions.values())}
    status = next((s for s in ('ERROR','FAIL','SKIPPED') if s in statuses), 'PASS')
    return dict(status=status, steps=args.steps, arm=args.arm, geometry='sphere' if args.sphere else 'wind', cases=checks, activity=decisions,
                interpretation='numerical safety and population activity only')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--baselines', type=Path, help='matched OFF cases for a separate active directory')
    parser.add_argument('--sphere', action='store_true', help='check the fixed C16 trajectory-absorbing sphere')
    parser.add_argument('--controls', type=Path, help='ordinary and uniform controls at this duration')
    parser.add_argument('--anchors', type=Path)
    parser.add_argument('--cold-anchors', type=Path, help='temperature-matched independent cold OFF prefix')
    parser.add_argument('--workers', type=int, choices=(1,2,3,4), default=1)
    parser.add_argument('--late-anchors', type=Path)
    parser.add_argument('--arm', choices=('downstream','lateral','impulse'), default='downstream')
    parser.add_argument('--steps', type=int, choices=(2,50,150,600,1200), required=True)
    parser.add_argument('--seeds', type=int, nargs='+', default=[8301])
    parser.add_argument('--thermal', choices=('warm','cold'), nargs='+', default=['warm'])
    options = parser.parse_args()
    if len(set(options.seeds)) != len(options.seeds) or len(set(options.thermal)) != len(options.thermal):
        parser.error('duplicate seeds or thermal conditions')
    receipt = stage(options)
    print(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False))
    raise SystemExit({'PASS':0,'FAIL':1,'ERROR':2,'SKIPPED':3}[receipt['status']])
