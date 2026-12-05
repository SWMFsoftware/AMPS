"""Measure midpoint force work, cell regrouping and the signed cold-edge response.

All activities use the linked periodic host solver. Physical failures and
inconsistent evidence have different exit codes (1 and 2 respectively).
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product, zip_longest
import json
from pathlib import Path
import sys

import numpy as np

from application_screen import load_run, sha, write_json
import fo_wind_cell_energy as cell
import fo_wind_spectral_work as spectral
import run_fo_loading_refinement as cold
from fo_edge_attribution import point_verdict

CARD = spectral.PUSH_CARD
ARMS = ('laboratory', 'advective', 'solenoidal')


def projected_sum(values):
    """Energies in three orthonormal components -> parallel and transverse sum."""
    return np.array([values[..., 0].sum(), values[..., 1:].sum()])


def attribute(source, dest):
    """Work on the same markers before and after one Lapenta midpoint push.

    In each source cell the work on its mean velocity equals bar(u)·sum(dp).
    Subtract this from sum(bar(v)·dp) to obtain the change of centered energy
    separately for the two forces. At fixed final velocities, regrouping
    cannot change the total kinetic energy. Its contribution to centered
    energy is exactly the mean energy of the old groups minus that of the
    new groups. Use the latter expression independently of the measured M2s.
    """
    mass = source[:, 1:2]
    mid = .5*(source[:, 2:5]+source[:, 7:10])
    terms = []
    for offset in (12, 17):
        dp = source[:, offset:offset+3]
        work = source[:, offset+3:offset+5]
        terms.append(work.sum(axis=0)-projected_sum(mid*dp))
    terms.append(.5*projected_sum(mass*source[:, 7:10]**2 - dest[:, 1:2]*dest[:, 2:5]**2))
    return np.array(terms)


def push_history(folder, info, bands):
    _, _, _, records = load_run(folder)
    setup = records['APP_SETUP'][()]
    nx, ny, nz, steps = map(int, setup[:4])
    shape = nz, ny, nx
    locations = spectral.read_frames(folder/'sw1-cell-energy.bin', shape, steps+1,
                                     version=2, columns=15, first=0)
    sources = spectral.read_frames(folder/'sw1-push-energy.bin', shape, steps, version=3, columns=45)
    previous = next(locations).reshape(-1,15)
    history = np.empty((steps, 2, 3, 2))
    errors = {}
    scale = info['energy_scale']

    def check(label, diff, denominator=scale, limit=1e-10):
        error = spectral.certified(label, diff, denominator, limit)
        errors[label] = max(error, errors.get(label, 0.))

    for i, (source, destination) in enumerate(zip_longest(sources, locations)):
        if source is None or destination is None:
            raise ValueError('force and position streams have unequal lengths')
        source, destination = source.reshape(-1,45), destination.reshape(-1,15)
        for species in (0, 1):
            src = source[:, 22*species:22*(species+1)]
            old = previous[:, 7*species:7*(species+1)]
            new = destination[:, 7*species:7*(species+1)]
            if not np.array_equal(src[:,0], old[:,0]):
                raise ValueError(f'wrong source-cell count at push {i+1}, species {species}')
            speed = max(setup[14], setup[15+species])
            check('source mass', src[:,1]-old[:,1], old[:,1].max(), 1e-12)
            check('source mean', src[:,2:5]-old[:,2:5], speed, 1e-12)
            check('source centered energy', src[:,5:7]-old[:,5:7])
            check('cell impulse', src[:,1:2]*(src[:,7:10]-src[:,2:5])-src[:,12:15]-src[:,17:20],
                  old[:,1].max()*speed, 1e-12)
            terms = attribute(src, new)
            check('cohort work', terms[:2].sum(axis=0)-.5*(src[:,10:12]-src[:,5:7]).sum(axis=0))
            check('regrouping', terms[2]-.5*(new[:,5:7]-src[:,10:12]).sum(axis=0))
            check('within-cell change', terms.sum(axis=0)-.5*(new[:,5:7]-old[:,5:7]).sum(axis=0))
            check('zero magnetic particle work', src[:,20:22].sum())
            check('electric work vs grid', src[:,15:17].sum()-bands[i,:,species].sum())
            history[i,species] = terms
        previous = destination
    rows = [line.split() for line in (folder/'stdout.log').read_text().splitlines()
            if line.startswith('SW1_PUSH_IMPULSE ')]
    if [int(r[1]) for r in rows] != list(range(1,steps+1)):
        raise ValueError('incomplete production impulse receipts')
    check('velocity update', [float(r[2]) for r in rows], 1., 1e-12)
    return history, errors


def score_wind(runs, reference, out):
    out.mkdir()
    plan = json.loads((runs/'plan.json').read_text())
    parent = json.loads(reference.read_text())
    if (plan['cases'] != list(map(list,spectral.PUSH_CASES)) or plan['push_contract'] != sha(CARD)
            or plan['cell_contract'] != sha(spectral.CELL_CARD) or plan['contract'] != sha(spectral.CARD)
            or parent['errors']):
        raise ValueError('incorrect campaign or parent record')
    cases, errors, histories = {}, {}, {}
    for case in spectral.PUSH_CASES:
        seed, frame, arm = case
        name = f'{seed}-{frame}-{arm}'
        folder = spectral.directory(runs,*case)
        try:
            prediction = plan['predictions'][str(seed)]
            if (sha(folder.parent/'predictions.json') != prediction or
                    (folder/'application-screen.params').read_text().split()[0] != 'AS_WIND_PUSH_1'):
                raise ValueError('incorrect hashed physical input or observer')
            info, bands = spectral.analyze_case(folder,{**plan,'predictions':prediction},case,out/(name+'.npz'))
            original = parent['cases'].get(name,parent['cases'][f'{seed}-{frame}-advective'])
            if (info['initial_signature'] != original['initial_signature'] or
                    list(map(list,info['weighted_launch'])) != original['weighted_launch']):
                raise ValueError('unmatched physical launch')
            if arm != 'solenoidal':
                if info['physical'] != original['physical']:
                    raise ValueError('observer changed physical verdict')
                for key in ('terminal_fixed_percent','terminal_local_percent','terminal_drift_percent'):
                    spectral.certified('replay '+key,np.asarray(info[key])-original[key],1.,1e-5)
            _, info['cell_errors'] = cell.measure(folder,info,spectral.read_frames,spectral.certified)
            terms, info['push_errors'] = push_history(folder,info,bands)
            np.save(out/(name+'-push.npy'),terms)
            histories[case] = terms
            cases[name] = info
        except (OSError, ValueError, IndexError, KeyError) as exc:
            errors[name] = str(exc)
        print(name, errors.get(name,cases.get(name,{}).get('physical')),flush=True)
    contrasts = {}
    for seed, frame, arm in spectral.PUSH_CASES:
        baseline = (seed,frame,'local-smoothed')
        if arm == baseline[-1] or baseline not in histories or (seed,frame,arm) not in histories:
            continue
        delta = histories[seed,frame,arm]-histories[baseline]
        contrasts[f'{seed}-{frame}-{arm}'] = dict(step2=delta[1].tolist(),sum32=delta.sum(axis=0).tolist())
    write_json(out/'summary.json',dict(cases=cases,errors=errors,contrasts=contrasts,
               terms=['electric','magnetic','regrouping'],directions=list(cell.DIRECTIONS),
               species=['electron','ion'],reference=sha(reference)))
    return 2 if errors else int(any(v['physical']=='FAIL' for v in cases.values()))


def cold_runs(binary, out, refs, jobs):
    """Signed pairs use the existing physical h=1/4 tile card and continuum oracle."""
    out.mkdir()
    grid = out/'grid-4'
    grid.mkdir()
    binary = binary.resolve(strict=True)
    digest = sha(binary)
    cases = [(4,4,16,4,'taper',frame,arm,sign) for frame,arm,sign in product(('moving','rest'),ARMS,(1,-1))]
    def run(case):
        return cold.launch(binary,grid/cold.key(case),case,'mpiexec',digest,sha(CARD),tile=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        statuses = list(pool.map(run,cases))
    results = {}
    for case in cases[::2]:
        base = case[:-1]
        frame,arm = base[-2:]
        path = refs/f'taper-{frame}.json'
        ref = json.loads(path.read_text())
        if ref['shape']!='taper' or ref['frame']!=frame or ref['model']!='continuum periodic linear-density cold plasma':
            raise ValueError('wrong reference for signed taper')
        profile = np.asarray(ref['profile'])
        uncertainty = np.asarray(ref['uncertainty'])
        resolved = np.asarray(ref['resolved'])
        if (profile.shape!=(2,32,3) or not np.isfinite(profile).all() or uncertainty.shape!=(2,2)
                or not np.isfinite(uncertainty).all() or np.any((uncertainty<0)|(uncertainty>=1))
                or resolved.shape!=(2,2) or resolved.dtype!=bool):
            raise ValueError('invalid reference axes, error budget or resolution mask')
        name = frame+'-'+arm
        try:
            current = cold.signed(out,base)
            values = cold.errors(current-profile[:,None,None],profile)
            results[name] = dict(relative=values.tolist(),status=point_verdict(values,uncertainty,resolved),
                                 uncertainty=uncertainty.tolist(),reference=sha(path))
        except (OSError,ValueError) as exc:
            results[name] = dict(error=str(exc))
    write_json(out/'summary.json',results)
    if 'ERROR' in statuses or any('error' in r for r in results.values()):
        return 2
    return int(any(v!='PASS' for r in results.values() for row in r['status'] for v in row))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='action',required=True)
    for action in ('wind','cold'):
        q = sub.add_parser(action)
        q.add_argument('binary',type=Path)
        q.add_argument('out',type=Path)
        if action=='wind':
            q.add_argument('revision')
        else:
            q.add_argument('refs',type=Path)
        q.add_argument('--jobs',type=int,default=1)
    q = sub.add_parser('score-wind')
    for k in ('runs','reference','out'):
        q.add_argument(k,type=Path)
    a = p.parse_args()
    if a.action=='wind':
        return spectral.launch(a.binary.resolve(strict=True),a.out.resolve(),a.revision,a.jobs,push_energy=True)
    if a.action=='cold':
        return cold_runs(a.binary,a.out.resolve(),a.refs,a.jobs)
    return score_wind(a.runs,a.reference,a.out)


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, IndexError) as exc:
        print(f'Full-orbit campaign evidence error: {exc}',file=sys.stderr)
        sys.exit(2)
