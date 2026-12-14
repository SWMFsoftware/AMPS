#!/usr/bin/env python3
"""Attribute the measured source error on a uniform full-orbit cloud trace.

All cell arrays are extensive signed charge in Gaussian NORM. Each current
array is integrated over a push, then differenced on physical faces. The
scorer reads completed traces and makes no change to the mover or Maxwell
solve. This card handles fixed-weight paths without outer-wall flux.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from fo_cloud_transport import (CENTRE, RADIUS, ROUND, SIGN, InvalidTrace,
                                Mesh, markers, need, peak, read_array,
                                read_log, recover)


class NodeChargePair:
    """Nodal CIC charge and its exact incidence on physical cell centres.

    Shift each path by h/2 so the direct-centre kernel acts on the dual
    cells around original nodes. A = A_x tensor A_y tensor A_z shares the
    extensive nodal charge equally among adjacent physical cells; at a
    physical wall there is only one receiving cell in the normal axis.

    For each direction, transform dual face flux by the same shares in
    the two transverse directions. Interior normal faces get the average
    of their two bracketing dual faces. Both outer physical faces have
    zero flux on these closed trajectories. Telescoping in the normal
    direction gives C_primal F_primal = A C_dual F_dual. Thus there is a
    separate local balance for averaged nodal charge, including a sphere
    hit retained with that same shape. The usual centre charge has its
    own face flux and should never be compared as if A were the identity.
    """
    def __init__(self, physical):
        self.mesh = physical
        self.dual = Mesh(physical.side, physical.h, physical.periodic)
        self.shift = physical.h/2

    def share_axis(self, values, axis):
        if self.mesh.periodic:
            return .5*(values+np.roll(values, -1, axis=axis))
        scale = np.full(self.mesh.side, .5)
        scale[[0, -1]] = 1.
        shape = [1]*values.ndim
        shape[axis] = len(scale)
        weighted = values*scale.reshape(shape)
        low = np.take(weighted, np.arange(self.mesh.n), axis=axis)
        high = np.take(weighted, np.arange(1, self.mesh.n+1), axis=axis)
        return low+high

    def deposit(self, position, charge, species):
        side = self.mesh.side
        q = self.dual.scatter(position+self.shift, charge, species, True)
        q = q.reshape(2, side, side, side)
        for axis in range(1, 4):
            q = self.share_axis(q, axis)
        return q.reshape(2, -1)

    def transfer(self, start, end, charge, species):
        f = self.dual.transfer(start+self.shift, end+self.shift, charge, species)
        n, side = self.mesh.n, self.dual.side
        face = np.zeros((2, 3, self.mesh.side, self.mesh.side, self.mesh.side))
        for d in range(3):
            v = f[:, d].reshape(2, side, side, side)
            axis = 3-d  # Archive is x-fastest, NumPy axes here are s,z,y,x.
            for transverse in range(1, 4):
                if transverse != axis:
                    v = np.take(v, np.arange(self.mesh.side), axis=transverse)
                    v = self.share_axis(v, transverse)
            if self.mesh.periodic:
                face[:, d] = .5*(v+np.roll(v, -1, axis=axis))
            else:
                indices = [slice(None), slice(0, n), slice(0, n), slice(0, n)]
                indices[axis] = slice(1, n)
                inner = np.arange(1, n)
                face[:, d][tuple(indices)] = .5*(np.take(v, inner, axis=axis)
                                                + np.take(v, inner+1, axis=axis))
        return self.mesh.incidence(face.reshape(2, 3, -1))


def charge(markers_array):
    species = markers_array[:, 1].astype(int)
    return markers_array[:, 2]*SIGN[species], species


def protected_rows(mesh, centre):
    index = np.arange(mesh.n**3)
    x = mesh.h*(np.array([index % mesh.n, index//mesh.n % mesh.n,
                          index//mesh.n**2]).T+.5)
    gap = np.maximum(abs(x-centre)-mesh.h, 0.)
    return np.sum(gap**2, axis=1) <= RADIUS**2


def describe(data, protected):
    """Keep signed species and net maps distinct, including cancellations."""
    return {
        'net_charge_e_i': data.sum(axis=1).tolist(),
        'max_abs_e_i': np.max(abs(data), axis=1).tolist(),
        'protected_rms_net': float(np.sqrt(np.mean(data[:, protected].sum(axis=0)**2))),
        'protected_rms_e_i': np.sqrt(np.mean(data[:, protected]**2, axis=1)).tolist(),
        'rms_net': float(np.sqrt(np.mean(data.sum(axis=0)**2))),
    }


def score_trace(run, log, padded, fault=None):
    header, states, inventories, hits = read_log(run/log, padded=padded)
    geometry, mode, n, h, dt, count, last, ranks = header
    need(mode in ('native', 'relocate', 'relocate-box') and len(inventories) == last+1,
         'requires full trace of a laboratory-current run')
    relocated = mode != 'native'
    mesh = Mesh(n, h, geometry == 'periodic')
    pair = NodeChargePair(mesh)
    centre = CENTRE + (4. if padded else 0.)
    region = protected_rows(mesh, centre)
    retained = np.zeros((2, n**3))
    node_retained = np.zeros_like(retained)
    errors, history = {}, []
    previous, older, old_f = None, None, None
    hits_scored = 0
    total_native = np.zeros_like(retained)

    def check(key, error, scale):
        ratio = peak(error/np.maximum(scale, smallest))
        errors[key] = max(errors.get(key, 0.), ratio)
        if not np.isfinite(ratio) or ratio > ROUND:
            raise ArithmeticError(f'{key} at push {k}: {ratio:.9g} exceeds {ROUND}')

    for k in range(last+1):
        cur = markers(run, k, ranks, n*h)
        q, sp = charge(cur)
        if k == 0:
            need(np.array_equal(cur[:, 0], np.arange(count)), 'initial marker IDs')
            smallest = float(abs(q).min())
        mobile = mesh.scatter(cur[:, 3:6], q, sp, True)
        node_mobile = pair.deposit(cur[:, 3:6], q, sp)
        deposited_species = read_array(run/f'cloud-species-{k}-0.bin', 2).T
        need(deposited_species.shape == mobile.shape, 'species witness dimensions')
        check('physical_species', h**3*deposited_species-SIGN[:, None]*mobile, abs(mobile))
        check('mobile_inventory', inventories[k][2:]-np.bincount(sp, abs(q), minlength=2),
              np.bincount(sp, abs(q), minlength=2))
        need(np.array_equal(inventories[k][:2], np.bincount(sp, minlength=2)), 'inventory counts')
        contact = np.empty((0, 10))
        move = np.zeros_like(retained)
        node_move = np.zeros_like(retained)
        if k:
            physical = markers(run, k, ranks, n*h, physical=True) if relocated else cur
            if relocated:
                # This file precedes relocation but follows physical
                # migration and absorption. Match by stable ID as before.
                # A numerical move changes position and owner only. The
                # pre-move charge can differ even when the map's sum agrees.
                need(np.array_equal(physical[:, :3], cur[:, :3]) and
                     np.array_equal(physical[:, 6:], cur[:, 6:]),
                     'relocation changed identity, species, weight or velocity')
                move = mobile-mesh.scatter(physical[:, 3:6], q, sp, True)
                node_move = node_mobile-pair.deposit(physical[:, 3:6], q, sp)
            end, kicked, contact = recover(old, physical, hits.get(k, ()), mesh, dt, sphere_centre=centre)
            hits_scored += len(contact)
            q0, sp0 = charge(old)
            qi, hi = charge(contact)
            new_retained = mesh.scatter(contact[:, 3:6], qi, hi, True)
            new_node_retained = pair.deposit(contact[:, 3:6], qi, hi)
            repetitions = {'drop-contact': 0, 'repeat-contact': 2}.get(fault, 1)
            retained += repetitions*new_retained
            node_retained += repetitions*new_node_retained
            first = old[:, 3:6]
            fc = mesh.incidence(mesh.transfer(first, end, q0, sp0))
            fn = pair.transfer(first, end, q0, sp0)
            # On impact the actual drift is stopped at the recorded contact.
            # Continue just those same straight kicked paths in scratch.
            # The extra centre-compatible face transfer is a path diagnostic,
            # not an estimate of a self-consistent contact-truncated solve.
            idx = np.searchsorted(old[:, 0], contact[:, 0])
            full = first[idx]+dt*kicked[idx]
            need(np.all((0. <= full) & (full <= n*h)), 'virtual impact tail crosses an outer wall')
            overshoot = mesh.incidence(mesh.transfer(end[idx], full, qi, hi))
            native = mesh.native_flux(old, kicked, dt)
            logged = read_array(run/f'cloud-divJ-{k}-0.bin')
            check('actual_implicit_current', dt*h**2*logged-native.sum(axis=0),
                  abs(mobile).sum(axis=0)+abs(previous).sum(axis=0))

        total = mobile+retained
        node_total = node_mobile+node_retained
        prod = read_array(run/f'cloud-rho-{k}-0.bin')
        need(prod.size == n**3, 'charge witness dimensions')
        check('retained_and_mobile', h**3*prod-total.sum(axis=0),
              (abs(mobile)+abs(retained)).sum(axis=0))
        inventory = retained.sum(axis=1)
        check('signed_retained_inventory', states[k][0]-inventory.sum(), abs(inventory).sum())
        row = dict(push=k, time=k*dt, hit_e_i=np.bincount(contact[:, 1].astype(int), minlength=2).tolist(),
                   retained_e_i=inventory.tolist(), mobile=describe(mobile, region),
                   retained=describe(retained, region), relocation=describe(move, region))
        if k:
            check('centre_pair_one_push', total-previous+fc-move, abs(total)+abs(previous)+abs(move))
            check('node_pair_one_push', node_total-node_previous+fn-node_move,
                  abs(node_total)+abs(node_previous)+abs(node_move))
            if k >= 2:
                dq = .5*(total-older)
                node_dq = .5*(node_total-node_older)
                fc_mid = .5*(fc+old_f)
                fn_mid = .5*(fn+old_fn)
                tails = .5*(overshoot+old_tail)
                relocate_mid = .5*(move+move_old)
                node_relocate_mid = .5*(node_move+node_move_old)
                centre_defect = dq+fc_mid-relocate_mid
                node_defect = node_dq+fn_mid-node_relocate_mid
                native_defect = dq+native
                prod = read_array(run/f'cloud-native-density-defect-{k}-0.bin')
                check('centre_pair_two_push', centre_defect, abs(total)+abs(older))
                check('node_pair_two_push', node_defect, abs(node_total)+abs(node_older))
                check('native_defect_witness', h**3*prod-native_defect.sum(axis=0),
                      (abs(total)+abs(older)).sum(axis=0))
                # Difference between the native source and the compatible
                # full drift mixes time centring and the spatial support.
                # Isolate what comes from omitting the tails on actual hits.
                other = native-fc_mid-tails
                check('source_partition', native_defect-(centre_defect+tails+other+relocate_mid),
                      abs(native_defect)+abs(centre_defect)+abs(tails)+abs(other)+abs(relocate_mid))
                total_native += native_defect
                row.update(native=describe(native_defect, region),
                           native_cumulative=describe(total_native, region),
                           impact_tail=describe(tails, region),
                           native_minus_compatible_full=describe(other, region),
                           wrong_charge_pair=describe(dq+fn_mid-relocate_mid, region))
            old_f, old_fn, old_tail = fc, fn, overshoot
        old, older, previous = cur, previous, total
        node_older, node_previous = (node_previous if k else None), node_total
        move_old, node_move_old = move, node_move
        history.append(row)
    need(not fault or hits_scored > 0, 'impact mutation had no contacts')
    return dict(status='PASS', charge_units='extensive signed NORM',
                geometry=geometry, mode=mode, padded=padded, mesh=n, h=h, dt=dt, pushes=last,
                ranks=ranks, protected_rows=int(region.sum()), initial_markers=count,
                outer_events='none (checked by particle ID and species inventory)',
                relative_errors=errors, gate=ROUND, steps=history)


def shape_controls():
    """Cycle and oblique checks, including a genuine wrong-charge fault."""
    for periodic in (False, True):
        mesh = Mesh(4, .5, periodic)
        pair = NodeChargePair(mesh)
        start = np.array([[.07, .44, .71], [1.84, 1.53, .82]])
        end = np.array([[.16, 1.57, 1.85], [1.97, .04, .21]])
        if periodic:
            end[1] += np.array([.22, -.41, 2.1])
        weight, species = np.array([-1., 2.]), np.array([0, 1])
        left = pair.deposit(start, weight, species)
        right = pair.deposit(end, weight, species)
        div = pair.transfer(start, end, weight, species)
        assert peak(left.sum(axis=1)-weight) < 1e-14
        assert peak(right-left+div) < 1e-14
        assert peak(div+pair.transfer(end, start, weight, species)) < 1e-14
        wrong = mesh.scatter(end, weight, species, True)-mesh.scatter(start, weight, species, True)+div
        assert peak(wrong) > .01
    # An axial quarter-cell sheet has a closed form. With unit grid
    # spacing, shifting x=1/4 to 3/8 moves 1/8 between the two bracketing
    # nodes. Averaging gives a 1/16 change in the two outer primal cells.
    # At a transverse node each result is shared by four equal 1/4
    # footprints. The direct centre shape instead changes by 1/8 in the
    # central cell, or 1/32 on each transverse footprint.
    mesh = Mesh(4, 1., True)
    pair = NodeChargePair(mesh)
    start, end = np.array([[.25, 1., 1.]]), np.array([[.375, 1., 1.]])
    weight, species = np.array([1.]), np.array([1])
    div = pair.transfer(start, end, weight, species)
    expected = np.zeros((2, 4, 4, 4))
    expected[1, :2, :2, 1] = -1./64
    expected[1, :2, :2, 3] = 1./64
    assert peak(div-expected.reshape(2, -1)) < 1e-15
    direct = mesh.scatter(end, weight, species, True)-mesh.scatter(start, weight, species, True)
    assert abs(peak(direct+div)-1./32) < 1e-15
    return {'status': 'PASS', 'checks': ['bounded wall and multi-knot continuity',
            'periodic multi-knot seam and reversal', 'analytic axial sheet',
            'wrong-charge-pair rejection']}


def surface_row_audit():
    """Check literal exterior row normalization against particle work.

    Put one unit charge and mass at each exterior cell centre of a unit
    Cartesian grid. At B=0 the midpoint velocity is v_old+(dt/2) E_gather.
    Scatter the integrated current with the same 1/8 corner weights as the
    gather. Scaling both parts of the field current by 8/Nout on partial
    interior nodes changes Ampère work without changing particle work.
    """
    dt, n = .125, 8
    cells = np.indices((n, n, n)).reshape(3, -1).T
    nodes = np.indices((n+1, n+1, n+1)).reshape(3, -1).T
    offsets = np.indices((2, 2, 2)).reshape(3, -1).T
    electric = np.column_stack((1+nodes[:, 1]/64, .125+nodes[:, 2]/128,
                                .0625+nodes[:, 0]/256))
    interior = np.all((0 < nodes) & (nodes < n), axis=1)
    positions = cells+.5
    cases = {'plane': positions[:, 0] >= 4.,
             'sphere': np.linalg.norm(positions-n/2, axis=1) >= 2.25}
    out = {}
    for geometry, exterior in cases.items():
        nearby = cells[exterior, None, :]+offsets[None, :, :]
        ix = np.ravel_multi_index(nearby.transpose(2, 0, 1), (n+1,)*3)
        adjacent = np.bincount(ix.ravel(), minlength=len(nodes))
        mask = interior & (adjacent > 0) & (adjacent < 8)
        scale = np.ones(len(nodes))
        scale[mask] = 8./adjacent[mask]
        v0 = np.array([.25, -.0625, .03125])
        v1 = v0+dt*electric[ix].mean(axis=1)
        impulse = .5*dt*(v0+v1)
        rows = np.zeros_like(electric)
        np.add.at(rows, ix, impulse[:, None]/8)
        particle_work = .5*np.sum(v1*v1-v0*v0)
        baseline_work = float(np.sum(electric*rows))
        scaled_work = float(np.sum(electric*rows*scale[:, None]))
        predicted = float(np.sum(electric*rows*(scale[:, None]-1)))
        roundoff = 2.e-12*abs(particle_work)
        assert abs(particle_work-baseline_work) <= roundoff
        assert abs(scaled_work-baseline_work-predicted) <= roundoff
        assert abs(scaled_work-particle_work) > 1.e3*roundoff
        out[geometry] = dict(scaled_nodes=int(mask.sum()), particle_work=particle_work,
                             baseline_work=baseline_work, scaled_work=scaled_work,
                             measured_imbalance=scaled_work-particle_work,
                             predicted_imbalance=predicted, allowed=roundoff,
                             literal_row_scaling='FAIL')
    return dict(status='PASS', control='detect work mismatch', cases=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', nargs='?', type=Path)
    parser.add_argument('--padded', action='store_true')
    parser.add_argument('--log', default='run.log')
    parser.add_argument('--fault', choices=('drop-contact', 'repeat-contact'))
    parser.add_argument('--surface-row-audit', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        parser.error('run the numerical controls with Python assertions enabled')
    if (args.surface_row_audit and (args.run or args.fault)) or (args.fault and not args.run):
        parser.error('a trace fault requires a trace and the surface audit takes no trace')
    try:
        if args.surface_row_audit:
            result = surface_row_audit()
        elif args.run:
            result = score_trace(args.run, args.log, args.padded, args.fault)
        else:
            result = shape_controls()
    except ArithmeticError as error:
        print(json.dumps(dict(status='FAIL', reason=str(error))))
        return 1
    except AssertionError:
        print(json.dumps(dict(status='FAIL', reason='manufactured transport or work control')))
        return 1
    except (InvalidTrace, OSError, ValueError) as error:
        print(json.dumps(dict(status='ERROR', reason=str(error))))
        return 2
    print(json.dumps(result, allow_nan=False, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
