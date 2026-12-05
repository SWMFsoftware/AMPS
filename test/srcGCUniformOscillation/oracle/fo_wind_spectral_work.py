"""Full-orbit wind energy transfer on the entire periodic Fourier lattice."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np

from application_screen import sha, write_json
from fo_signed_wind import ARMS, FRAMES, case_result, label, write_inputs

HERE = Path(__file__).resolve().parent
CARD = HERE.parent / 'FO_WIND_SPECTRAL_WORK.md'
CELL_CARD = HERE.parent / 'FO_WIND_CELL_ENERGY.md'
CASES = [(seed, frame, arm) for seed in (101, 203)
         for frame, arm in product(FRAMES if seed == 101 else ('moving',), ARMS)]
BANDS = ('uniform', 'long', 'short')
CHANNELS = ('electron', 'ion', 'native', 'maxwell', 'explicit_change')


def directory(root, seed, frame, arm):
    return root / str(seed) / (label(frame, 0) + '-' + arm)


PUSH_CARD = HERE.parent / 'FO_PUSH_CURRENT.md'
PUSH_CASES = CASES + [(seed, frame, 'solenoidal') for seed, frame, arm in CASES if arm == ARMS[0]]


def launch(binary, out, revision, jobs, cell_energy=False, push_energy=False):
    """Use one executable and independent private MPI directories. Removing
    inherited screen switches prevents a filter or estimator from silently
    changing a sibling case. --jobs controls simultaneous four-rank runs.
    """
    if jobs < 1:
        raise ValueError('expected a positive number of local workers')
    out.mkdir()
    cases = PUSH_CASES if push_energy else CASES
    schema = "AS_WIND_WORK_1"
    if cell_energy:
        schema = "AS_WIND_CELL_1"
    if push_energy:
        schema = "AS_WIND_PUSH_1"
    hashes = {}
    for seed, frames in [(101, FRAMES), (203, ('moving',))]:
        folder = out / str(seed)
        folder.mkdir()
        write_inputs(folder, seed, (0,), frames, schema)
        hashes[str(seed)] = sha(folder / 'predictions.json')
    plan = dict(cases=cases, binary=sha(binary), revision=revision, contract=sha(CARD), predictions=hashes)
    if push_energy:
        plan['push_contract'] = sha(PUSH_CARD)
    if cell_energy or push_energy:
        plan['cell_contract'] = sha(CELL_CARD)
    write_json(out/'plan.json', plan)

    def run(case):
        seed, frame, arm = case
        target = directory(out, *case)
        env = {k:v for k,v in os.environ.items() if not k.startswith('AMPS_SCREEN_')}
        env.update(AMPS_SCREEN_CURRENT_ESTIMATOR=arm, OMPI_MCA_hwloc_base_binding_policy='none')
        return subprocess.run([sys.executable, '-B', str(HERE/'application_screen.py'), 'run',
                               str(binary), str(target.parent/'predictions.json'), label(frame, 0),
                               str(target), '--full-orbit', '--ppc', '64', '--ranks', '4',
                               '--revision', revision], env=env).returncode

    with ThreadPoolExecutor(max_workers=jobs) as workers:
        return int(any(list(workers.map(run, cases))))


def read_frames(path, shape, steps, *, version=1, columns=16, first=1):
    """Validate the binary file while streaming one completed push at a time.

    The header dimensions are physical (x,y,z); x is contiguous on disk.
    Each row contains five vector fields and the number of field owners.
    A repeated or skipped timestep must not be interpreted as a phase lag.
    Cell-energy files share the envelope and trailing owner count but store
    15 columns at integer states including the initial state (version 2).
    """
    with path.open('rb') as stream:
        tag = stream.read(4)
        orders = {struct.pack(order+'I', 0x01020304): order for order in ('<', '>')}
        if tag not in orders:
            raise ValueError('invalid spectral work byte order')
        order = orders[tag]
        header = stream.read(24)
        if len(header) != 24 or struct.unpack(order+'6I', header) != (version, columns, *shape[::-1], steps):
            raise ValueError('invalid spectral work header or dimensions')
        count = int(np.prod(shape))*columns
        for step in range(first, first+steps):
            if stream.read(4) != struct.pack(order+'I', step):
                raise ValueError(f'missing or out-of-order frame {step}')
            data = np.fromfile(stream, dtype=order+'f8', count=count)
            if data.size != count or not np.isfinite(data).all():
                raise ValueError(f'incomplete or nonfinite frame {step}')
            frame = data.reshape(*shape, columns)
            if not np.all(frame[...,-1] == 1):
                raise ValueError(f'missing or duplicate field owner in frame {step}')
            yield frame
        if stream.read(1):
            raise ValueError('unexpected trailing spectral work data')


def project_work(frame, volume, dt, short):
    """Use corner values on the same lattice/time level for every transform.

    With E_k=N^-1 Σ_g E_g exp(-ik·x_g), Parseval gives the signed work
    V dt Re(conj(E_k)·J_k). Full FFT includes both partners and each unique
    zero/Nyquist component once. Summing power |J_k|² would miss the sign
    and phase of the energy exchange. Positive Maxwell work removes field
    energy; -W_explicit_change adds energy to particles plus fields.
    """
    e = frame[...,:3]
    native = frame[...,3:6]
    delta = frame[...,6:9]
    je, ji = frame[...,9:12], frame[...,12:15]
    currents = np.stack((je, ji, native, native+delta, delta), axis=-2)
    axes = (0, 1, 2)
    ef = np.fft.fftn(e, axes=axes, norm='forward')
    jf = np.fft.fftn(currents, axes=axes, norm='forward')
    modes = dt*volume*(ef[...,None,:].conj()*jf).real.sum(axis=-1)
    zero = modes[0,0,0]
    # Compute the low band directly. Subtracting two large sums from the
    # total would degrade the accuracy of a weak long-wave contribution.
    long_waves = ~short
    long_waves[0,0,0] = False
    bands = np.stack((zero,modes[long_waves].sum(axis=0),modes[short].sum(axis=0)))
    direct = dt*volume*(e[...,None,:]*currents).mean(axis=axes).sum(axis=-1)
    return modes, bands, direct, ef, jf


def certified(label, difference, scale, tolerance):
    error = float(np.max(np.abs(difference))/scale)
    if not np.isfinite(error) or error > tolerance:
        raise ValueError(f'{label} normalized error {error:.6g}, limit {tolerance:.6g}')
    return error


def analyze_case(folder, metadata, case, target):
    """Cross-check two independent current paths and three energy ledgers.

    A corner current-density check detects cancelling errors hidden by work.
    The signed fixture also projects its own axial Fourier mode directly
    from particle coordinates; it is independent of this grid/FFT path.
    Whole-domain species kinetic energy is the correct comparator to E·J;
    the globally centered velocity-spread energy is kept as a separate
    physical diagnostic. It may contain spatial variation of the bulk flow.
    """
    from application_screen import load_run
    from fo_wind_source import short_mode_mask
    seed, frame_name, arm = case
    info, history = case_result(folder, metadata, (0, frame_name, arm), expected_seed=seed)
    _, _, _, records = load_run(folder)
    nx,ny,nz,steps,_ = map(int,records['APP_SETUP'][()][:5])
    h,dt,_,b0 = records['APP_SETUP'][()][5:9]
    volume = nx*ny*nz*h**3
    current_scale = info['current_scale']
    initial_energy = (sum(records['APP_MOMENTS'][0,s][11] for s in range(2))
                      +volume*b0**2*(1+.5*info['bulk_speed']**2)/(8*np.pi))
    shape = (nz,ny,nx)
    short = short_mode_mask(shape)
    spectra, bands, uniform_background_work = [], [], []
    # A spatially uniform E accelerates all markers of a species equally.
    # Its direct work on velocity relative to the instantaneous species
    # mean is exactly zero. Save the work of the original motional E alone
    # at k=0, so that changes in mean current are distinguishable from work
    # by the evolving uniform part of E. This is a descriptive decomposition
    # within the uniform band; its parts must never be added to the band.
    motional_e = np.array([0., b0*info['bulk_speed']/np.sqrt(2.), 0.])
    errors = {}
    def check(name, difference, scale, limit):
        error = certified(name, difference, scale, limit)
        errors[name] = max(errors.get(name,0.), error)
    for t, grid in enumerate(read_frames(folder/'sw1-spectral-work.bin', shape, steps)):
        modes, by_band, real_work, ef, jf = project_work(grid, volume, dt, short)
        check('corner current', grid[...,9:12]+grid[...,12:15]-grid[...,3:6], current_scale, 1e-10)
        # At nonzero k subtracting the constant background (as the original
        # single-mode observer does) leaves the same complex coefficient.
        index = (0,0,8)
        check('axial E', ef[index]-history['e_theta'][t], b0, 1e-12)
        reference = np.vstack((history['j_species'][t],history['j_native'][t],
                               history['j_maxwell'][t],history['j_explicit_delta'][t]))
        check('axial currents', jf[index]-reference, current_scale, 1e-10)
        check('spectral vs grid', by_band.sum(axis=0)-real_work, initial_energy, 1e-10)
        # ∆K_s = W_s, ∆W_field = -W_Maxwell, ∆(K+W_field) = -W_delta.
        # Compare to the original particle moments, stored field energies
        # and independent signed work reported by the production estimator.
        check('species kinetic', real_work[:2]-np.diff(history['kinetic_change'][t:t+2],axis=0)[0],
              initial_energy, 1e-10)
        check('Maxwell field', real_work[3]+np.diff(history['field_energy_change'][t:t+2])[0],
              initial_energy, 1e-10)
        check('extra source', real_work[4]+np.diff(history['cumulative_source_work'][t:t+2])[0],
              initial_energy, 1e-10)
        check('electron push work', real_work[0]-history['electron_push_work'][t], initial_energy, 1e-10)
        spectra.append(modes)
        bands.append(by_band)
        uniform_background_work.append(dt*volume*(jf[0,0,0].real @ motional_e))
    bands = np.asarray(bands)
    # Keep all modal signs in physical energy units for reanalysis, including
    # unfavourable or cancelling modes. Bulk and spread are at integer steps
    # 0..32; index 0 of band_work is the completed first midpoint push.
    np.savez_compressed(target, mode_work=spectra, band_work=bands, channels=CHANNELS, bands=BANDS,
                        kinetic_change=history['kinetic_change'], bulk_change=history['bulk_change'],
                        spread_change=history['spread_change'], fixed_percent=history['fixed_percent'],
                        field_change=history['field_energy_change'], source_work=history['cumulative_source_work'],
                        uniform_background_work=uniform_background_work)
    info.update(normalized_errors=errors, energy_scale=float(initial_energy),
                final_bulk_change=history['bulk_change'][-1].tolist(),
                final_spread_change=history['spread_change'][-1].tolist())
    return info, bands


def score(runs, baseline, out, cell_reference=None):
    """Preserve per-case physical outcomes, even if a sibling's evidence fails."""
    out.mkdir()
    plan = json.loads((runs/'plan.json').read_text())
    if plan['cases'] != list(map(list, CASES)) or plan['contract'] != sha(CARD):
        raise ValueError('spectral contract or matrix changed')
    has_cells = 'cell_contract' in plan
    if has_cells != (cell_reference is not None) or (has_cells and plan['cell_contract'] != sha(CELL_CARD)):
        raise ValueError('cell-energy scoring requires both the frozen card and the six-case spectral reference')
    cell_histories, cell_contrasts = {}, {}
    if has_cells:
        import fo_wind_cell_energy as cell
        previous = json.loads(cell_reference.read_text())
        if previous['errors'] or previous['baseline_sha256'] != sha(baseline):
            raise ValueError('incomplete spectral reference or different signed-wind baseline')
    prior = json.loads(baseline.read_text())['cases']
    results, bands, errors, contrasts = {}, {}, {}, {}
    for case in CASES:
        seed, frame, arm = case
        folder = directory(runs,*case)
        name = f'{seed}-{frame}-{arm}'
        try:
            prediction = plan['predictions'][str(seed)]
            if sha(folder.parent/'predictions.json') != prediction:
                raise ValueError('changed input packet')
            schema = (folder/'application-screen.params').read_text().split()[0]
            if schema != ('AS_WIND_CELL_1' if has_cells else 'AS_WIND_WORK_1'):
                raise ValueError('packet observer differs from the scored experiment')
            info, data = analyze_case(folder, {**plan,'predictions':prediction}, case, out/(name+'.npz'))
            if seed == 101:
                old = prior[label(frame,0)+'-'+arm]
                same_initial = (info['initial_signature']==old['initial_signature'] and
                                [list(x) for x in info['weighted_launch']]==old['weighted_launch'])
                if not same_initial or info['physical'] != old['physical']:
                    raise ValueError('observer changed archived launch or physical verdict')
                for key in ('terminal_fixed_percent','terminal_local_percent','terminal_drift_percent'):
                    certified('replay '+key, np.asarray(info[key])-old[key], 1., 1e-5)
            if has_cells:
                # Require the same starting markers and settings and reproduce
                # the terminal observables on *both* thermal realizations.
                # The baseline spectral scorer above still checks all 32 pushes.
                original = previous['cases'][name]
                if (info['initial_signature'] != original['initial_signature'] or
                        [list(pair) for pair in info['weighted_launch']] != original['weighted_launch'] or
                        info['physical'] != original['physical']):
                    raise ValueError('cell observer changed matched launch or physical verdict')
                for key in ('terminal_fixed_percent', 'terminal_local_percent', 'terminal_drift_percent'):
                    certified('cell replay '+key, np.asarray(info[key])-original[key], 1., 1e-5)
                energies, metrics = cell.measure(folder, info, read_frames, certified)
                # Interval n work belongs to K[n+1]-K[n]. Test the two
                # species independently so equal and opposite errors cannot
                # disappear from the particle-plus-field work balance.
                increments = np.diff(energies.sum(axis=(2,3)), axis=0)
                metrics['cell increments vs push work'] = certified(
                    'cell increments vs push work', increments-data.sum(axis=1)[:,:2], info['energy_scale'], 1e-10)
                cell_histories[case] = energies
                info['cell_normalized_errors'] = metrics
                # The physical temperature observable is proportional to
                # globally centered energy for this constant-mass species.
                # Express each part of its change in percentage *points*
                # of the launch spread. The two rows then sum to the
                # existing temperature change on each fixed axis.
                initial_spread = energies[0,:,1:,:].sum(axis=1)
                contributions = 100*(energies[-1,:,1:,:]-energies[0,:,1:,:])/initial_spread[:,None,:]
                info['cell_temperature_contributions_pp'] = contributions.tolist()
                np.savez_compressed(out/(name+'-cells.npz'), energy=energies, change=energies-energies[0],
                                    terms=cell.TERMS, directions=cell.DIRECTIONS, species=('electron','ion'))
            results[name] = info
            bands[case] = data
        except (ValueError, OSError, KeyError, IndexError) as exc:
            errors[name] = str(exc)
    if not errors:
        signatures = set()
        for seed,frame in ((101,'moving'),(101,'rest'),(203,'moving')):
            name = f'{seed}-{frame}'
            left,right = [results[name+'-'+arm] for arm in ARMS]
            if any(left[key]!=right[key] for key in ('initial_signature','weighted_launch')):
                errors[name] = 'estimator siblings have different incoming states'
                continue
            if frame == 'moving':
                signatures.add(left['initial_signature'])
            # Contrasts are at equal times. A stepwise work contrast is a
            # difference between two self-consistent histories, not a causal
            # transfer between wavelength bands or an eigenmode growth rate.
            diff = bands[seed,frame,ARMS[0]] - bands[seed,frame,ARMS[1]]
            # Both underlying ledgers have an absolute closure budget; divide
            # no result by a near-zero contrast. Save each step for onset.
            resolution = 1e-10*(left['energy_scale']+right['energy_scale'])
            if has_cells:
                cell_contrasts[name] = cell.contrast(
                    *(cell_histories[seed,frame,arm] for arm in ARMS), resolution)
            onset = {}
            for i,key in enumerate(CHANNELS):
                where = np.flatnonzero(np.max(np.abs(diff[:,:,i]),axis=1)>resolution)
                onset[key] = int(where[0]+1) if len(where) else None
            contrasts[name] = dict(per_step=diff.tolist(), start_1_to_8=diff[:8].sum(axis=0).tolist(),
                                   full_1_to_32=diff.sum(axis=0).tolist(), onset=onset,
                                   work_resolution=resolution)
        if len(signatures)!=2:
            errors['moving seeds']='expected two distinct thermal realizations'
    summary = dict(cases=results, errors=errors, contrasts=contrasts,
                   channels=CHANNELS, bands=BANDS, baseline_sha256=sha(baseline))
    if has_cells:
        summary.update(cell_reference_sha256=sha(cell_reference), cell_contrasts=cell_contrasts,
                       cell_terms=cell.TERMS, cell_directions=cell.DIRECTIONS)
    write_json(out/'summary.json', summary)
    if errors:
        return 2
    return int(any(case['physical']=='FAIL' for case in results.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest='action', required=True)
    run = actions.add_parser('launch')
    run.add_argument('binary', type=Path)
    run.add_argument('out', type=Path)
    run.add_argument('revision')
    run.add_argument('--jobs', type=int, default=1)
    run.add_argument('--cell-energy', action='store_true', help='also record per-cell integer-time velocity moments')
    assess = actions.add_parser('score')
    assess.add_argument('runs', type=Path)
    assess.add_argument('baseline', type=Path, help='archived seed-101 signed-wind analysis/summary.json')
    assess.add_argument('out', type=Path)
    assess.add_argument('--cell-reference', type=Path, help='parent six-case spectral summary for cell-energy replay')
    args = parser.parse_args()
    if args.action == 'launch':
        return launch(args.binary.resolve(strict=True), args.out.resolve(), args.revision, args.jobs, args.cell_energy)
    try:
        return score(args.runs, args.baseline, args.out, args.cell_reference)
    except (ValueError, OSError, KeyError, IndexError) as exc:
        print(f'Spectral work evidence error: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
