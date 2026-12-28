"""Read and align the completed linked runs used by the Phase 6 comparison."""
from dataclasses import dataclass
import math
from pathlib import Path
import re

import numpy as np

import phase4_metrics as p4
from phase5_metrics import histories, output_hashes, sample_steps
from phase5_response import solve_records, table


RECEIPTS = ('WIND_CONFIGURATION', 'LUNAR_PILOT_INPUT', 'LUNAR_PILOT_SETUP',
            'LUNAR_PILOT_SCALE', 'LUNAR_PILOT_NUMERICS')
SOLVE_TAG = {'native': 'WIND_NATIVE_AMR_SOLVE', 'nodal': 'WIND_NODAL_SOLVE'}
TRANSACTION_FILE = 'population_wind_v1.tsv'
QUANTITIES = ('B_nT', 'E_mV_m', 'J_A_m2')
RAW_COLUMNS = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14)


@dataclass
class Run:
    path: Path
    manifest: dict
    config: dict
    physics: dict
    hashes: dict
    startup: dict
    tuples: list
    solves: list
    mode: str
    scope: str
    edits: list

    def seal(self):
        return dict(path=str(self.path), mode=self.mode, scope=self.scope, case_arm=self.manifest.get('arm'),
                    sha256_file=p4.sha256(self.path / 'SHA256SUMS'),
                    run_manifest_sha256=self.hashes['run_manifest.json'], input_sha256=self.hashes['run.in'],
                    transaction_sha256=self.hashes.get(TRANSACTION_FILE),
                    executable_sha256=self.manifest['executable_sha256'],
                    source_revision=self.manifest['source_revision'],
                    ranks=self.config['ranks'], threads=self.config['threads'])


@dataclass
class Grid:
    config: dict
    indices: np.ndarray
    widths: np.ndarray
    regions: dict

    @classmethod
    def from_config(cls, config):
        mesh = p4.mesh(config)
        # Dense address space of lower-corner/stride pairs. Physical leaf
        # index remains independent of file order, rank and CSV sorting.
        ticks = config['base_cells'] * (2 if config['patch_width_m'] else 1)
        indices = np.full((ticks, ticks, ticks, 3), -1, dtype=int)
        regions = {region: [] for region in (*p4.REGIONS, 'exterior')}
        for index, (key, (centre, width)) in enumerate(mesh.items()):
            indices[key] = index
            for region in p4.masks(centre, width, config):
                regions[region].append(index)
            if config['geometry'] == 'wind' or math.hypot(*centre) > config['radius_m']:
                regions['exterior'].append(index)
        return cls(config, indices, np.asarray([width for _, width in mesh.values()]),
                   {name: np.asarray(rows, dtype=int) for name, rows in regions.items()})


def read_edits(directory, hashes, mode, steps):
    if TRANSACTION_FILE not in hashes:
        p4.require(mode == 'ordinary' and not (directory / TRANSACTION_FILE).exists(),
                   f'{directory}: missing sealed population receipt')
        return []
    p4.require(mode != 'ordinary' and p4.sha256(directory / TRANSACTION_FILE) == hashes[TRANSACTION_FILE],
               f'{directory}: wrong transaction file or SHA-256 mismatch')
    edits = []
    push = 0
    for push, row in enumerate(table(directory / TRANSACTION_FILE, ('push', 'enabled', 'removed')), 1):
        enabled = (mode == 'continuous' or (mode == 'impulse' and not edits))
        p4.require(push == p4.integer(row['push']) and p4.integer(row['enabled']) == enabled,
                   f'{directory}: invalid transaction clock or enable state at push {push}')
        removed = p4.integer(row['removed'])
        p4.require(enabled or not removed, f'{directory}: removal with population disabled at push {push}')
        if removed:
            edits.append(dict(push=push, ions_removed=removed))
    p4.require(push == steps, f'{directory}: incomplete transaction clock')
    return edits


def read_run(directory, reference=None):
    manifest = p4.json_object(directory / 'run_manifest.json')
    exit_info = p4.json_object(directory / 'exit.json')
    p4.require(exit_info['returncode'] == 0, f'{directory}: unsuccessful linked execution')
    log = (directory / 'stdout.log').read_text(errors='replace').splitlines()
    deck = p4.parse_deck((directory / 'run.in').read_text())
    amr = deck['amr: ecsim']
    experiment = deck.pop('population_experiment: ecsim', None)
    mode = experiment['mode'] if experiment is not None else 'ordinary'
    if mode.startswith('sphere-'):
        p4.require(deck['lunar_wind: setup']['body'] == 'on', f'{directory}: sphere mode without a sphere')
        mode = mode[len('sphere-'):]
    p4.require(mode in ('ordinary', 'baseline', 'continuous', 'impulse') and
               (mode == 'ordinary') == (experiment is None), f'{directory}: unexpected experiment mode')
    scope = amr.get('population_scope')
    enabled = mode in ('continuous', 'impulse')
    p4.require(amr.get('particle_population', 'none') == ('adaptive' if enabled else 'none'),
               f'{directory}: population activation disagrees with mode')
    if enabled:
        p4.require(scope in ('downstream-coarse', 'downstream-lateral-coarse') and
                   (mode != 'impulse' or scope == 'downstream-coarse'), f'{directory}: unexpected merge scope')
        template = p4.parse_deck(Path(__file__).with_name('owner-charge-diagonal.in').read_text())['amr: ecsim']
        p4.require(amr == dict(template, population_scope=scope), f'{directory}: unexpected merge policy')
    else:
        p4.require(set(amr) <= {'weight_transport', 'weight_exchange', 'particle_population'},
                   f'{directory}: unexpected OFF policy')
    deck['amr: ecsim'] = {key: amr[key] for key in ('weight_transport', 'weight_exchange')}
    p4.require(deck['amr: ecsim'] == dict(weight_transport='conservative', weight_exchange='neighbors'),
               f'{directory}: unexpected weight transport')
    wind = deck['lunar_wind: setup']
    observer_steps = p4.integer(wind.pop('population_observer_steps', '0'))
    observer_start = p4.integer(wind.pop('population_observer_start_state', '0'))
    p4.require(observer_start + observer_steps <= p4.integer(wind['steps']) and
               manifest.get('population_observer_steps', observer_steps) == observer_steps,
               f'{directory}: inconsistent observer clock')
    startup = {tag: p4.get_lines(log, tag) for tag in RECEIPTS}
    if reference is None:
        p4.require(not enabled, f'{directory}: expected an OFF reference')
        config = p4.read_case(directory, log, manifest, exit_info, diagnostic=True)
    else:
        # The OFF reader validates the numeric setup and external-input
        # clauses. Inspect identical executed setup and physical decks for
        # all twins without rewriting the adaptive deck to look disabled.
        config = reference.config
        p4.require(deck == reference.physics and startup == reference.startup,
                   f'{directory}: inputs or executed startup differ from OFF')
        for name in ('source_revision', 'executable_sha256', 'environment'):
            p4.require(manifest.get(name) == reference.manifest.get(name),
                       f'{directory}: {name} differs from OFF')
    for name in ('ranks', 'seed', 'steps', 'geometry', 'threads', 'solver'):
        p4.require(manifest[name] == config[name], f'{directory}: manifest disagrees on {name}')
    p4.require(manifest.get('observation_inputs', []) == [] and exit_info['mpi_processes'] == config['ranks'],
               f'{directory}: unexpected observation inputs or MPI mismatch')
    p4.require((config['base_cells'], config['box_width_m'], config['patch_width_m'], config['radius_m']) ==
               (16, 13584000., 6792000., 1737400.), f'{directory}: expected fixed mixed C16 geometry')
    hashes = output_hashes(directory, config)
    p4.require(hashes['run.in'] == manifest['input_sha256'], f'{directory}: input SHA-256 disagrees with manifest')
    histories(directory, config)  # Check each label and physical time; derive no interpolated samples.
    draws = p4.get_lines(log, 'WIND_TUPLES')
    p4.require(len(draws) == config['steps'] + 1, f'{directory}: missing launch or inlet tuples')
    for step, words in enumerate(draws):
        p4.require(len(words) == 5 and words[0] == ('launch' if step == 0 else 'inlet') and
                   p4.integer(words[1]) == step and p4.integer(words[2]) >= 0 and
                   all(re.fullmatch(r'[0-9a-f]{1,16}', value) for value in words[3:]),
                   f'{directory}: bad draw receipt at push {step}')
    ranks, _, _ = solve_records(directory / 'stdout.log', config['steps'], config['solver'])
    p4.require(ranks == config['ranks'], f'{directory}: solver rank layout mismatch')
    threads = {p4.integer(match.group(1)) for line in log if (match := re.fullmatch(
        r'AMPS: The total number of the OpenMP threads per each MPI process=(\d+)', line))}
    p4.require(threads == {config['threads']}, f'{directory}: solver thread layout mismatch')
    solves = p4.get_lines(log, SOLVE_TAG[config['solver']])
    edits = read_edits(directory, hashes, mode, config['steps'])
    if reference is not None:
        p4.require(draws == reference.tuples, f'{directory}: launch or inlet tuples differ from OFF')
        stop = edits[0]['push'] if edits else config['steps']
        if enabled:
            p4.require(solves[:stop] == reference.solves[:stop],
                       f'{directory}: solve trace differs before the intervention reached the solver')
    return Run(directory, manifest, config, deck, hashes, startup, draws, solves, mode, scope, edits)


def independent_control(control, *others):
    p4.require(control.mode in ('ordinary', 'baseline'), f'{control.path}: duplicate must be OFF')
    for other in others:
        p4.require(not (control.path / 'run_manifest.json').samefile(other.path / 'run_manifest.json') and
                   control.hashes['run_manifest.json'] != other.hashes['run_manifest.json'] and
                   control.manifest.get('start_unix_s') is not None and
                   control.manifest['start_unix_s'] != other.manifest.get('start_unix_s'),
                   f'{control.path}: duplicate needs a separate launch receipt')


def snapshot(run, grid, step):
    count = len(grid.widths)
    output = np.empty((count, len(QUANTITIES), 3))
    owner = np.full(count, -1, dtype=int)
    origin = -grid.config['box_width_m'] / 2
    fine = grid.config['fine_width_m']
    sphere = grid.config['geometry'] == 'sphere'
    for rank in range(run.config['ranks']):
        path = run.path / f'plasma-{step}-r{rank}.csv'
        with path.open('r') as stream:
            p4.require(tuple(stream.readline().strip().split(',')) == p4.CELL_HEADER,
                       f'{path}: incorrect plasma header')
            # Pass complete-width rows to NumPy. Extra or missing columns
            # cannot be hidden behind usecols in a sealed scientific output.
            def rows():
                for row in stream:
                    p4.require(row.count(',') == len(p4.CELL_HEADER) - 1, f'{path}: incorrect plasma row width')
                    yield row
            data = np.loadtxt(rows(), delimiter=',', usecols=RAW_COLUMNS, ndmin=2)
        fixed = data[:, :4]
        p4.require(np.isfinite(fixed).all() and (fixed[:, 3] > 0.).all(), f'{path}: invalid leaf geometry')
        ticks = (fixed[:, :3] - origin - fixed[:, 3, None] / 2) / fine
        ticks = np.column_stack((ticks, fixed[:, 3] / fine))
        nearest = np.rint(ticks)
        p4.require(np.all(np.abs(ticks - nearest) <= 1e-9) and np.all(nearest >= 0.) and
                   np.all(nearest < np.asarray(grid.indices.shape)), f'{path}: off-grid centre or width')
        index = grid.indices[tuple(nearest.astype(int).T)]
        p4.require(np.all(index >= 0) and len(np.unique(index)) == len(index) and np.all(owner[index] < 0),
                   f'{path}: unexpected or multiply owned leaf at push {step}')
        retained = data[:, 10]
        p4.require((np.isfinite(retained) if sphere else np.isnan(retained)).all(),
                   f'{path}: inconsistent signed store at push {step}')
        vectors = data[:, [4, 5, 6, 7, 8, 9, 11, 12, 13]].reshape(-1, len(QUANTITIES), 3)
        p4.require(np.isfinite(vectors).all(), f'{path}: nonfinite plasma field or current at push {step}')
        output[index] = vectors
        owner[index] = rank
    p4.require(np.all(owner >= 0), f'{run.path}: missing owned leaf at push {step}')
    return output, owner
