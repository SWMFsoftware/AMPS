"""Attribute the signed Gauss request through every physical push and correction.

All field and charge grids are unique periodic physical centres. A full y-z
plane has zero net transverse flux in exact arithmetic, independently of its
field structure. Its integrated divergence is the difference of two x fluxes
computed independently from the corner electric field.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np

from fo_gauss_linear_audit import fields, history, moment_rows
from fo_gauss_linked_direction_audit import active_charge_bound, budgets_and_scales
from fo_gauss_support import REGIONS, checksum, json_file, require


N = 16
H = .5
VOLUME = H**3
NSTEPS = 128
EPS = np.finfo(float).eps
COMPONENTS = ('divE', 'rho_old', 'rho_new', 'b')
CELLS = N**3
X = np.arange(CELLS) % N
HISTORY = np.dtype([('step', '=u8'), *[(k, '=f8', CELLS) for k in COMPONENTS], ('active', 'u1', CELLS)])
CORNER = np.dtype([('step', '=u8'), ('Ex', '=f8', CELLS)])


def read_frames(path, dtype, first):
    count = NSTEPS+1-first
    require(path.stat().st_size == count*dtype.itemsize, f'truncated or extended stream: {path}')
    frames = np.memmap(path, mode='r', dtype=dtype, shape=count)
    require(np.array_equal(frames['step'], np.arange(first, NSTEPS+1)), f'misordered frames: {path}')
    return frames


def integral(a):
    return float(np.sum(a, dtype=np.longdouble)*VOLUME)


def volume_norm(a):
    return H**1.5*float(np.linalg.norm(a))


def stacked(frame, eta, gamma):
    require(np.all(frame['active'] <= 1), 'non-binary active mask')
    data = np.array([eta/(4*math.pi*gamma)*frame['divE'],
                     -eta*(1-gamma)/gamma*frame['rho_old'], -eta*frame['rho_new'], frame['b']])
    require(np.isfinite(data).all(), 'nonfinite centre fields')
    # Bounds differences in ordering of the independent arithmetic, using
    # the magnitudes before subtraction of field and charge terms.
    diff = abs(data[0]+data[1]+data[2]-data[3])
    require(np.all(diff <= 32*EPS*np.sum(abs(data), axis=0)+np.finfo(float).tiny),
            'signed cell request fails the three-term reconstruction')
    return data


def account(data, mask):
    return {name: integral(term[mask]) for name, term in zip(COMPONENTS, data)}


def transition(old, new, old_mask, new_mask):
    # Fixed convention for moving support: apply the new mask to changes in
    # the arrays, then account for entering/leaving rows at their OLD value.
    entering, leaving = new_mask & ~old_mask, old_mask & ~new_mask
    components = account(new-old, new_mask)
    added, removed = integral(old[-1, entering]), integral(old[-1, leaving])
    measured = integral(new[-1, new_mask])-integral(old[-1, old_mask])
    explained = sum(components[k] for k in COMPONENTS[:3]) + added-removed
    error = abs(measured-explained)
    scale = integral(abs(old))+integral(abs(new))
    require(error <= 128*EPS*scale+np.finfo(float).tiny, 'active change does not close')
    return {'field': components['divE'], 'old_history': components['rho_old'],
            'new_charge': components['rho_new'], 'mask_enter': added, 'mask_leave': -removed,
            'entered_rows': int(entering.sum()), 'left_rows': int(leaving.sum()),
            'measured_delta': measured, 'closure_error': error}


def flux_balance(div, corner_ex):
    # Four corners make each face average. Over the full periodic y-z plane,
    # each unique corner participates in four adjacent faces with weight 1/4.
    axes = (0, 1)
    flux = H**2*np.sum(corner_ex.reshape(N, N, N), axis=axes, dtype=np.longdouble)
    measured = VOLUME*np.sum(div.reshape(N, N, N), axis=axes, dtype=np.longdouble)
    differences = np.roll(flux, -1)-flux
    return flux.astype(float), measured.astype(float), float(np.max(np.abs(differences-measured)))


def state(frame, eta, gamma):
    data = stacked(frame, eta, gamma)
    mask = frame['active'].astype(bool)
    regions = {}
    for name, (lo, hi) in REGIONS.items():
        take = (X >= lo) & (X < hi)
        active, excluded = take & mask, take & ~mask
        regions[name] = dict(full=account(data, take), active=account(data, active),
                             excluded=account(data, excluded), active_rows=int(active.sum()),
                             active_b_norm=volume_norm(data[-1, active]),
                             excluded_b_norm=volume_norm(data[-1, excluded]),
                             excluded_max_cell={k: float(np.max(np.abs(frame[k][excluded]), initial=0.))
                                                for k in COMPONENTS})
    return data, mask, regions


def band(rows, get):
    values = [get(x) for x in rows]
    if not values:
        return None
    return dict(min=min(values), max=max(values), max_abs=max(map(abs, values)))


def summarize(rows):
    domain = lambda r: r['pre_regions']['domain']
    groups = {'all': rows, 'certified': [r for r in rows if r['certified']],
              'other_linear_refusals': [r for r in rows if not r['certified'] and r['status'] == 'pilot-refusal'],
              'applied': [r for r in rows if r['status'] == 'applied']}
    summary = {}
    for name, group in groups.items():
        stats = {mode: {k: band(group, lambda r: domain(r)[mode][k]) for k in COMPONENTS}
                 for mode in ('full', 'active', 'excluded')}
        stats['excluded_max_cell'] = {k: band(group, lambda r: domain(r)['excluded_max_cell'][k]) for k in COMPONENTS}
        for stage in ('push', 'correction'):
            stats[stage] = {k: band(group, lambda r: r[stage][k]) for k in
                            ('field', 'old_history', 'new_charge', 'mask_enter', 'mask_leave', 'measured_delta', 'closure_error')}
        stats['steps'] = [r['step'] for r in group]
        summary[name] = stats
    return summary


def run(directory, archived, prior_bound_path):
    pre = read_frames(directory/'gauss-history-pre.bin', HISTORY, 1)
    post = read_frames(directory/'gauss-history-post.bin', HISTORY, 0)
    corner = read_frames(directory/'gauss-history-ex.bin', CORNER, 0)
    lines = (directory/'run.log').read_text().splitlines()
    old_lines = (archived/'run.log').read_text().splitlines()
    receipt, = fields(lines, 'FO_GAUSS_SOURCE_HISTORY_V1')
    require(receipt == {'pre': '128', 'post': '129', 'mesh': '16', 'witness': '99', 'electric_component': 'x'},
            'history receipt does not match the declared binary layout')
    off_dir = directory.parent/'off'
    off_path = off_dir/'gauss-density-request.f64'
    off = np.fromfile(off_path, dtype='=f8').reshape((NSTEPS+1, CELLS))
    require(np.isfinite(off).all() and np.all(off[0] == 0.), 'invalid OFF control')
    for run_dir in (directory, off_dir):
        require(json.loads((run_dir/'execution.json').read_text())['returncode'] == 0, 'incomplete linked run')
    manifest = json.loads((directory/'manifest.json').read_text())
    other = json.loads((off_dir/'manifest.json').read_text())
    require(all(manifest[k] == other[k] for k in ('executable_sha256','deck_sha256','budget_sha256','overrides')),
            'unmatched OFF control')
    events, _, _, outcomes = history(lines)
    old_events, _, _, _ = history(old_lines)
    require([e['status'] for e in events] == [e['status'] for e in old_events], 'observation changed archived decisions')
    ledger, _ = budgets_and_scales(lines)
    old_ledger, _ = budgets_and_scales(old_lines)
    for step in range(1, NSTEPS+1):
        columns = ('phase', 'region', 'active', 'total', 'decision')
        require([[r[k] for k in columns] for r in ledger[step]] == [[r[k] for k in columns] for r in old_ledger[step]],
                'observation changed regional decision sequence')
    moments = list(moment_rows(lines))
    old_moments = list(moment_rows(old_lines))
    require(len(moments) == len(old_moments) == NSTEPS+1 and
            [r['step'] for r in moments] == [r['step'] for r in old_moments] == list(range(NSTEPS+1)),
            'wrong moment ordering or count')
    moment_peak = {k: max(abs(r[k]-old[k]) for r, old in zip(moments,old_moments)) for k in moments[0] if k != 'step'}
    settings, = fields(lines, 'FO_GAUSS_CONFIG_V1')
    eta, gamma = float(settings['eta']), float(settings['gamma'])
    require((eta, gamma, settings['active'], settings['body']) == (.5, .51, 'periodic', 'none'), 'incompatible fixture')
    requests = list(fields(lines, 'FO_GAUSS_PILOT_REQUEST'))
    require([int(r['event']) for r in requests] == list(range(1, NSTEPS+1)), 'request history')
    errors = {int(r['event']): float(r['error']) for r in requests}
    limits = {r['name']: (float(r['absolute']), float(r['relative'])) for r in fields(lines, 'FO_GAUSS_REGION')}
    require(list(limits) == list(REGIONS), 'incomplete regional limits')
    old_limits = {r['name']: (float(r['absolute']), float(r['relative'])) for r in fields(old_lines, 'FO_GAUSS_REGION')}
    require(limits == old_limits and all(x[1] == .05 for x in limits.values()), 'changed limit')
    prior = json.loads(prior_bound_path.read_text())['active_charge_bound']
    current = active_charge_bound(ledger, events, errors, limits, H)
    def certified(card):
        return {r['step'] for r in card['certified_linear_refusals']}
    require(certified(prior) == certified(current) and prior['other_linear_refusal_steps'] == current['other_linear_refusal_steps'],
            'new trajectory changed the recorded charge certificates')
    certified_steps = certified(current)
    previous, previous_mask, _ = state(post[0], eta, gamma)
    require(np.all(previous == 0.) and np.all(corner[0]['Ex'] == 0.), 'nonneutral or nonzero-field launch')
    output = []
    masks = set()
    plane_patterns = Counter()
    changed_history = Counter()
    for step, (p, q, ex) in enumerate(zip(pre,post[1:],corner[1:]), 1):
        require(np.array_equal(p['rho_old'], post[step-1]['rho_new']), 'PRE old differs from prior POST new')
        require(np.array_equal(p['rho_old'], q['rho_old']) and np.array_equal(p['divE'], q['divE']),
                'direct correction changed old density or field')
        if events[step-1]['status'] != 'applied':
            require(np.array_equal(p['rho_new'], q['rho_new']), 'uncommitted step changed charge')
        data, mask, before = state(p, eta, gamma)
        after, mask_after, after_regions = state(q, eta, gamma)
        push = transition(previous, data, previous_mask, mask)
        correction = transition(data, after, mask, mask_after)
        masks.update((mask.tobytes(), mask_after.tobytes()))
        for tr in (push, correction):
            changed_history['rows_entered'] += tr['entered_rows']
            changed_history['rows_left'] += tr['left_rows']
        full_error = errors[step]
        require(abs(volume_norm(data[-1])-float(requests[step-1]['norm'])) <= full_error, 'PRE physical request norm')
        for r in ledger[step][:len(REGIONS)]:
            values = before[r['region']]
            radius = math.sqrt(values['active_rows']*VOLUME)
            require(values['active_rows'] == int(r['active'])
                    and abs(values['active_b_norm']-float(r['request'])) <= full_error
                    and abs(values['excluded_b_norm']-float(r['excluded'])) <= full_error
                    and abs(values['active']['b']-float(r['signed'])) <= radius*full_error,
                    f"{step}: linked signed request/region differs")
        require(abs(before['domain']['full']['b']) <= math.sqrt(CELLS*VOLUME)*full_error,
                'whole periodic request violates linked error-scale balance')
        for k, g in [('Rhalf', .5), ('Rgamma', gamma)]:
            residual = q['divE']-4*math.pi*((1.-g)*q['rho_old']+g*q['rho_new'])
            require(math.isclose(volume_norm(residual), moments[step][k], rel_tol=1e-12, abs_tol=full_error),
                    'POST residual wrong time or scale')
        flux, div_plane, flux_err = flux_balance(q['divE'], ex['Ex'])
        # Linked request errors include propagated divE rounding, including
        # the transverse components. Convert that density norm to an upward
        # bound in plane-integrated divE units.
        flux_tol = full_error*4*math.pi*gamma/eta*math.sqrt(N**2*VOLUME)
        require(flux_err <= flux_tol, f'{step}: plane integral disagrees with corner flux')
        by_x = mask.reshape(N,N,N).sum(axis=(0,1)).astype(int)
        plane_patterns[tuple(by_x)] += 1
        field_flip = volume_norm(-data[0]+data[1]+data[2]-data[-1])
        stale = volume_norm(data[0]-eta*(1-gamma)/gamma*p['rho_new']+data[2]-data[-1])
        wrong = {'field_sign_discrepancy': field_flip, 'old_replaced_by_new_discrepancy': stale,
                 'field_sign_detected': bool(field_flip > full_error), 'old_replaced_by_new_detected': bool(stale > full_error)}
        # Identify where the excluded imbalance resides without assuming it
        # fills entire planes. Face fluxes apply to complete y-z planes.
        excluded_plane_b = [integral(data[-1, (X == i) & ~mask]) for i in range(N)]
        # This fixed-geometric comparison tests whether the OFF trajectory
        # also develops a request at the locations excluded in the ON arm.
        # The OFF dump does not itself measure OFF derivative support.
        off_excluded = integral(off[step, ~mask])
        if step == 1:
            require(volume_norm(data[-1]-off[step]) <= full_error, 'OFF first push differs before first proposal')
        output.append(dict(step=step, status=events[step-1]['status'], certified=step in certified_steps, request_error=full_error,
                           active_rows_by_x=by_x.tolist(), excluded_b_by_x=excluded_plane_b,
                           pre_regions=before, post_regions=after_regions, push=push, correction=correction,
                           x_face_flux=flux.tolist(), plane_integrated_divE=div_plane.tolist(), max_flux_error=flux_err,
                           flux_error_allowance=flux_tol, off_request_on_same_excluded_cells=off_excluded, faults=wrong))
        previous, previous_mask = after, mask_after
    occ = [{'active_rows_by_x': list(map(int,k)), 'steps': v} for k,v in plane_patterns.items()]
    files = [directory/'run.log', directory/'gauss-history-pre.bin', directory/'gauss-history-post.bin',
             directory/'gauss-history-ex.bin', archived/'run.log', prior_bound_path, off_path]
    return dict(status='PASS', outcomes=outcomes, summary=summarize(output), total_distinct_masks=len(masks),
                history_changes=dict(changed_history), active_plane_patterns=occ, replay_moment_peak=moment_peak,
                faults_detected={tag: sum(r['faults'][tag] for r in output)
                                 for tag in ('field_sign_detected','old_replaced_by_new_detected')},
                files_sha256={str(f): checksum(f) for f in files}, steps=output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('prior_case', type=Path)
    parser.add_argument('prior_direction_json', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = run(args.case, args.prior_case, args.prior_direction_json)
    json_file(args.output, result)
    print(args.case, result['status'], result['outcomes'], result['active_plane_patterns'], result['faults_detected'])


if __name__ == '__main__':
    main()
