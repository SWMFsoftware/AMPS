#!/usr/bin/env python3
"""Independently verify compact particle-loaded bounded ECSIM snapshots.

Inputs are the B1 chart and a push-by-push AMPS receipt in Gaussian NORM.
The compact reference rebuilds hanging traces from leaf coordinates, uses
tensor Gauss integration for the fields and a dense constrained solve.
Marker currents use the actual launch leaf and signed represented charge.
Relative-current shift samples are rebuilt using independent coarse and
fine velocity charts. The physical particle push still uses the total
midpoint E and old B.

The receipt's owner-slot label is only required to be unique in a push.
A restart or crossing identified across pushes needs its own trajectory
and immutable ID export. A solver receipt can test the loaded dispatch
and physical rotation without constituting a charge-history test.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import linalg as la, sparse

from p3_b1_dynamics import Forms, FOUR_PI, space
from p3_bounded_drift import reconstruct
from p3_enriched_nodal import CORNERS, Mesh, shape

TOL = 1e-11
BOX_HALF = 16.
VEC_KEYS = ('MID', 'E', 'B', 'J', 'JLAB')
CONVERSION_ALLOWANCE = 8*2.**-53


def require(ok, message):
    if not ok:
        raise ValueError(message)


def file_hash(path):
    digest=hashlib.sha256()
    with path.open('rb') as stream:
        for data in iter(lambda: stream.read(1024*1024),b''):
            digest.update(data)
    return digest.hexdigest()


def vector(tokens, size, name):
    require(len(tokens) == size, f'{name}: expected {size} columns')
    data = np.array([float(v) for v in tokens])
    require(np.all(np.isfinite(data)), f'{name}: non-finite input')
    return data


def load_receipt(path, steps=None, allow_empty=False, wind=False, lines=None, first_step=1):
    """Parse immutable initial data and complete sequential push records."""
    head, history = {}, []
    for lineno, line in enumerate(path.read_text().splitlines() if lines is None else lines, 1):
        key, *v = line.split()
        if key == 'META':
            require(not head and not history and len(v) == 6, 'bad META')
            method, ranks, dt, nv, nh, mode = v
            head.update(method=method, ranks=int(ranks), dt=float(dt),
                        nv=int(nv), nh=int(nh), mode=mode)
            require(method in ('native', 'composite'), 'wrong dispatch')
            require(mode in ('laboratory', 'lab', 'relative', 'split'),
                    'unknown particle current mode')
            require(head['ranks'] in (1, 4) and (wind and math.isfinite(head['dt']) and head['dt']>0
                                                or not wind and head['dt'] in (1/8, 1/16))
                    and head['nv'] > 0 and head['nh'] > 0, 'invalid W1 META')
        elif key in ('LIFT', 'GUIDE', 'WIND', 'E0', 'B0'):
            require(head and key not in head and not history, f'bad {key}')
            head[key] = vector(v, 3 if key in ('LIFT', 'GUIDE', 'WIND') else len(v), key)
        elif key == 'STEP':
            require(head and len(v) == 3, 'bad STEP')
            step, cols, residual = int(v[0]), int(v[1]), float(v[2])
            require(step == len(history)+first_step and cols >= 0 and
                    math.isfinite(residual) and residual >= 0, 'bad solver record')
            history.append(dict(step=step, columns=cols, reported_residual=residual, particles=[]))
        elif key in VEC_KEYS:
            require(history and key not in history[-1], f'bad {key}')
            history[-1][key] = vector(v, len(v), key)
        elif key == 'P':
            require(history and len(v) == 23, f'bad P line {lineno}')
            marker, leaf = int(v[0]), int(v[1])
            raw = vector(v[2:], 21, 'P')
            q, mass, charge = raw[:3]
            require(marker >= 0 and leaf >= 0 and abs(abs(q)-1.) <= CONVERSION_ALLOWANCE
                    and abs(mass/(1/16 if q < 0 else 1.)-1) <= CONVERSION_ALLOWANCE
                    and charge*q > 0, 'bad particle charge/mass/leaf')
            x, v0, b, shift, e, v1 = raw[3:].reshape(6, 3)
            history[-1]['particles'].append(dict(marker=marker, leaf=leaf, q=q,
                       mass=mass, charge=charge, x=x, v0=v0, b=b, shift=shift,
                       e=e, v1=v1))
        else:
            raise ValueError(f'{path}:{lineno}: unexpected record {key}')
    require(all(key in head for key in ('E0', 'B0', 'LIFT', 'GUIDE')),
            'initial and background fields required')
    require(bool(history) and (steps is None or len(history) == steps), 'incomplete push history')
    for push in history:
        require(all(key in push for key in VEC_KEYS), 'missing midpoint or current vector')
        labels = [p['marker'] for p in push['particles']]
        require((allow_empty or bool(labels)) and len(labels) == len(set(labels)), 'empty or duplicate marker list')
    return head, history


def rebuild_trace(mesh, half=BOX_HALF, dense_corners=True):
    """Obtain hanging vertex values from the unique covering coarse trace.

    At edges and faces of a 2:1 fixed mesh, a fine vertex at a coarse
    half-index inherits the multilinear trace of every incident coarser
    leaf. The coincident coarse edge/face restrictions must agree exactly
    since these weights are dyadic. A vertex at a coarse corner remains
    independent. Reject chart gaps, overlaps and an unsupported level.
    """
    pitch = np.min(mesh.h)
    lower = np.rint((mesh.lower + half)/pitch).astype(int)
    width = np.rint(mesh.h/pitch).astype(int)
    require(np.array_equal(lower*pitch-half, mesh.lower)
            and np.array_equal(width*pitch, mesh.h)
            and set(width).issubset({1, 2}), 'unsupported mesh chart')
    lengths = round(2*half/pitch)
    keys = [tuple(x) + (int(h),) for x, h in zip(lower, width)]
    require(len(set(keys)) == len(keys)
            and np.all(lower >= 0) and np.all(lower+width[:, None] <= lengths)
            and np.all(lower % width[:, None] == 0), 'duplicate or misaligned leaf')
    real_cells = {tuple(x + u) for x, h in zip(lower, width)
                  for u in itertools.product(range(h), repeat=3)}
    require(len(real_cells) == lengths**3 == int(np.sum(width**3)), 'holes or overlapping cells')
    coarse = {key[:3] for key in keys if key[3] == 2}
    corners = (lower[:, None, :] + width[:, None, None]*CORNERS).reshape(-1, 3)
    master_tick = np.rint((mesh.xyz + half)/pitch).astype(int)
    masters = {tuple(t): i for i, t in enumerate(master_tick)}
    require(len(masters) == mesh.ns and
            np.array_equal(master_tick*pitch-half, mesh.xyz), 'duplicate or invalid master')

    def stencil(t):
        if all(x % 2 == 0 for x in t):
            return {t: 1.}
        # A fine point can touch coarse leaves from both sides of an even
        # coordinate. An odd coordinate is interior to that coarse span.
        candidates = [tuple(range(x-2, x+1, 2)) if x % 2 == 0 else (x-1,) for x in t]
        traces = []
        for q in itertools.product(*candidates):
            if q in coarse:
                z = (np.array(t)-q)/2
                w, _ = shape(z, 2)
                traces.append({tuple(c): weight for c, weight in zip(q+2*CORNERS, w) if weight})
        if not traces:
            return {t: 1.}
        require(all(w == traces[0] for w in traces), 'inconsistent coarse traces')
        return traces[0]

    table = {t: stencil(t) for t in sorted({tuple(x) for x in corners})}
    used = set().union(*table.values())
    require(used == masters.keys(), 'master census/constraints differ')
    rows = [(j, masters[q], v) for j, t in enumerate(corners) for q, v in table[tuple(t)].items()]
    checked = Mesh.mat(rows, (len(corners), mesh.ns))
    delta = mesh.trace-checked
    require(not delta.nnz, 'independently rebuilt hanging trace differs')
    lump = np.asarray(checked.T @ np.repeat(mesh.v/8, 8))
    require(np.array_equal(np.repeat(lump,3), mesh.d), 'bad electric lumping')
    mesh.trace = checked
    if dense_corners:
        mesh.corner = [checked[8*i:8*(i+1)].toarray() for i in range(mesh.nc)]
    return lump


def skew_right(b):
    """Return the matrix mapping a trial vector v to v cross b."""
    x, y, z = b
    return np.array(((0., z, -y), (-z, 0., x), (y, -x, 0.)))


def rel(error, gross, name):
    """Use the gross comparison scale even when the net is close to zero."""
    dx = la.norm(error)
    if gross == 0:
        require(dx == 0, f'{name}: unexpected signal at zero scale')
        return 0.
    return float(dx/gross)


def mass_norm(x, m):
    return math.sqrt(max(0., float(x @ (m @ x))))


class CompactModel:
    """Compact physics in the production coefficient convention.

    Freeze mesh and chart by opening the B1 export, validating the
    master trace and rebuilding the full M, C and divergence constraint.
    A QR null basis is economical here. The reference uses a dense
    nonsymmetric reduced solve because magnetic rotation makes the
    midpoint response nonsymmetric.
    """

    def __init__(self, chart, coarse_count=8):
        self.mesh = mesh = Mesh(chart, coarse_count)
        self.lump = rebuild_trace(mesh)
        forms = Forms(mesh)
        self.nv = len(forms.root)
        self.ng = len(forms.k)
        self.nd = self.nv + self.ng
        self.root = forms.root
        scaling = np.r_[1/forms.root, np.ones(self.ng)]
        self.mass = scaling[:, None]*forms.reference*scaling[None, :]
        self.curl = np.column_stack((forms.reference_c / forms.root,
                                     np.zeros((3*mesh.nc, self.ng))))
        require(forms.integration_error <= TOL, 'export and independently integrated C disagree')
        vector_h = forms.div/forms.root
        self.h = np.column_stack((vector_h, np.zeros((len(vector_h), self.ng))))
        self.null = la.block_diag(space(vector_h, complement=True), np.eye(self.ng))
        self.rank = self.nd-self.null.shape[1]
        self.gram_diagonal = self.mass.diagonal()
        require(np.all(self.gram_diagonal > 0), 'unresolved mass diagonal')
        self.factor_by_dt = {}
        self.projected_mass = self.null.T @ self.mass @ self.null
        restrained_curl = self.curl @ self.null
        self.projected_curl_square = restrained_curl.T @ restrained_curl
        mass_factor = la.cho_factor(self.projected_mass)
        # The square root of trace(M_c^-1) bounds the dual-mass norm
        # amplification since M_c is SPD. The inverse is compact only.
        self.dual_amplification = math.sqrt(float(np.trace(la.cho_solve(
            mass_factor,np.eye(len(self.projected_mass))))))
        self.absolute_projector = abs(self.null @ self.null.T)

    def leaf_at(self, x):
        lo = self.mesh.lower
        hi = lo + self.mesh.h[:, None]
        contains = (x >= lo) & ((x < hi) | ((x == BOX_HALF) & (hi == BOX_HALF)))
        candidates = np.flatnonzero(np.all(contains, axis=1))
        require(len(candidates) == 1, 'not one half-open physical leaf')
        return int(candidates[0])

    def basis(self, p):
        """Hung Q1 vector trace and its independent leaf-sided gradient."""
        x = p['x']
        leaf = self.leaf_at(x)
        require(leaf == p['leaf'], 'launch leaf differs from half-open chart')
        w, grad = self.mesh.evaluate(leaf, x)
        free = self.mesh.free_s
        return np.column_stack((np.kron(w[free][None, :], np.eye(3))/self.root,
                                grad[:, free])), w

    def old_field(self, b0, guide):
        """Rebuild the volume-weighted nodal B and add the guide once."""
        width = self.mesh.v
        cell_b = b0.reshape(-1,3)/np.sqrt(width)[:, None]
        nodal_b = self.mesh.trace.T @ np.repeat(width[:, None]*cell_b/8, 8, axis=0)
        return nodal_b/self.lump[:, None]+guide

    def solve(self, z0, b0, records, dt, lift, guide, mode, wind):
        j0 = np.zeros(self.nd)
        gross_source = np.zeros(self.nd)
        test_vectors, trial_vectors = [], []
        old = self.old_field(b0, guide)
        particle = []
        relative = mode in ('relative', 'split')
        drift = reconstruct(self.mesh,BOX_HALF,records,old,wind) if relative else None
        for p in records:
            basis, w = self.basis(p)
            bp = w @ old
            half_accel = p['q']*dt/(2*p['mass'])
            rotation = la.solve(np.eye(3)-half_accel*skew_right(bp), np.eye(3))
            vbar0 = rotation @ (p['v0']+half_accel*lift)
            # The relative-current shift influences Ampère sampling only.
            # It never modifies the actual electric field or marker mover.
            shift = (rotation @ (w @ drift['velocity'] + half_accel*(w @ drift['motional']))
                     if relative else np.zeros(3))
            local_shift = basis.T @ shift
            if mode == 'split':
                local_shift[self.nv:] = 0.
            j0 += p['charge']*(basis.T @ vbar0-local_shift)
            # Retain the absolute velocity terms before cancellation.
            # An exactly neutral launch can have a zero net RHS although
            # each particle made a nonzero contribution. Bound point
            # samples, rotations and signed assembly separately there.
            abs_speed=abs(rotation) @ (abs(p['v0'])+abs(half_accel*lift))+abs(shift)
            gross_source+=abs(p['charge'])*(abs(basis).T @ abs_speed)
            response = rotation @ (half_accel*basis)
            test_vectors.append(p['charge']*(self.null.T @ basis.T))
            trial_vectors.append(response @ self.null)
            particle.append((p,basis,bp,shift,local_shift,vbar0,response))
        half = dt/2
        f = self.mass @ z0+half*self.curl.T @ b0-FOUR_PI*half*j0
        # On the compact no-source particle fixture, each marker adds
        # only three response columns. Factor the vacuum matrix once
        # and solve the small dense response system directly. This is
        # algebraically the exact inverse of the independently built
        # midpoint matrix, including all ordered nonsymmetric blocks.
        if dt not in self.factor_by_dt:
            restrained_vacuum = self.projected_mass+half**2*self.projected_curl_square
            self.factor_by_dt[dt] = la.cho_factor(restrained_vacuum)
        factor = self.factor_by_dt[dt]
        f0 = la.cho_solve(factor,self.null.T @ f)
        deposit = FOUR_PI*half*np.column_stack(test_vectors)
        gather = np.vstack(trial_vectors)
        columns = la.cho_solve(factor,deposit)
        response_coeff = la.solve(np.eye(len(gather))+gather @ columns,gather @ f0)
        midpoint = self.null @ (f0-columns @ response_coeff)
        arithmetic_rhs = (128+16*len(records))*2.**-53*FOUR_PI*half*gross_source
        return dict(particle=particle,f=f,zmid=midpoint,arithmetic_rhs=arithmetic_rhs)

    def audit(self, head, pushes):
        z0, b0 = head['E0'], head['B0']
        mode, dt, lift, guide = [head[k] for k in ('mode','dt','LIFT','GUIDE')]
        require(head['nv'] == self.nv and head['nh'] == self.rank, 'vector/constraint census')
        require(len(z0) == self.nd and len(b0) == 3*self.mesh.nc, 'wrong initial field dimensions')
        # The frozen compact fixture has U perpendicular to its nonzero
        # guide. E0=-U×B0 therefore determines the otherwise explicit
        # exterior velocity. Future configurations may export WIND.
        wind=head['WIND'] if 'WIND' in head else np.cross(lift,guide)/float(guide @ guide)
        worst, certificate_fraction, diagnostics = {}, {}, []

        def check(name, value, scale, step, tolerance=TOL, arithmetic=0.):
            difference = float(la.norm(value))
            norm = rel(value,scale,name) if scale or difference == 0 else None
            if norm is not None:
                worst[name] = max(worst.get(name,0.),norm)
            allowance = tolerance*scale + arithmetic
            if allowance:
                certificate_fraction[name] = max(certificate_fraction.get(name,0.),
                                                 difference/allowance)
            if difference > allowance:
                diagnostics.append(dict(check=name, relative=norm, difference=difference,
                                        scale=scale, arithmetic=arithmetic, step=step))

        result = []
        previous_pair = None
        crosses = 0
        flight_checks = 0
        for s in pushes:
            step = s['step']
            zm,z1,b1,j,jlab = (s[key] for key in VEC_KEYS)
            require(all(len(z) == self.nd for z in (zm,z1,j,jlab)) and len(b1) == len(b0),
                    'wrong step vector dimensions')
            # The current fixture has exactly one marker of each charge
            # sign and no replenishment or loss. Its species sign is then
            # an unambiguous trajectory identifier across the MPI swap.
            # A general wind needs explicit immutable IDs and its own
            # boundary receipts. This check covers only bracketed flights.
            pair = {int(math.copysign(1,p['q'])): p for p in s['particles']}
            if len(s['particles']) != 2 or set(pair) != {-1,1}:
                pair = None
            if pair is not None and previous_pair is not None:
                for species, p in pair.items():
                    old = previous_pair[species]
                    expect=old['x'] + dt*old['v1']
                    check('flight',p['x']-expect,la.norm(old['x'])+dt*la.norm(old['v1']),step,
                          arithmetic=64*2.**-53*BOX_HALF)
                    check('flight_velocity',p['v0']-old['v1'],la.norm(old['v1']),step)
                    check('flight_charge',p['charge']-old['charge'],abs(old['charge']),step)
                    if p['leaf'] != old['leaf'] and self.mesh.h[p['leaf']] != self.mesh.h[old['leaf']]:
                        crosses += 1
                    flight_checks += 1
            previous_pair = pair
            model = self.solve(z0,b0,s['particles'],dt,lift,guide,mode,wind)
            predicted = model['zmid']
            field_scale = mass_norm(predicted,self.mass)+mass_norm(z0,self.mass)
            check('midpoint', mass_norm(zm-predicted,self.mass),field_scale, step,
                  arithmetic=self.dual_amplification*la.norm(model['arithmetic_rhs']))
            check('electric_update',mass_norm(z1+z0-2*zm,self.mass),
                  mass_norm(z1,self.mass)+mass_norm(z0,self.mass)+2*mass_norm(zm,self.mass),step)
            check('constraint', self.h @ zm, la.norm(abs(self.h) @ abs(zm)), step)
            projected = lambda values: self.null @ (self.null.T @ values)
            # Certification uses the specified projected residual and the
            # full Gram diagonal for scaling. The gross alternate scale
            # is logged when an exactly zero right-hand-side is expected.
            f = projected(model['f'])/np.sqrt(self.gram_diagonal)
            # Independently reapply the original uneliminated field
            # terms and the marker response to the reported coefficient.
            response = sum((p['charge']*(basis.T @ (r @ zm))
                            for p,basis,_,_,_,_,r in model['particle']),np.zeros(self.nd))
            action = (self.mass @ zm+(dt/2)**2*(self.curl.T @ (self.curl @ zm))
                      +FOUR_PI*(dt/2)*response)
            row = projected(action-model['f'])/np.sqrt(self.gram_diagonal)
            row_scale = la.norm(f)
            if row_scale == 0:
                row_scale = la.norm(np.sqrt(self.gram_diagonal)*zm)
            check('true_residual', row, row_scale, step,
                  arithmetic=la.norm((self.absolute_projector @ model['arithmetic_rhs'])
                                     /np.sqrt(self.gram_diagonal)))
            reconstructed = np.zeros(self.nd)
            laboratory = np.zeros(self.nd)
            current_gross = 0.
            particle_work = lift_work = shift_work = 0.
            max_effect = 0.
            max_gradient = 0.
            gross_kinetic_scale = 0.
            gross_particle_work = 0.
            max_impulse = 0.
            for p,basis,bp,shift,local_shift,vbar0,response in model['particle']:
                efield = lift+basis @ zm
                max_gradient=max(max_gradient,la.norm(basis[:,self.nv:] @ zm[self.nv:]))
                vbar = vbar0+response @ zm
                q = p['charge']
                check('old_b',p['b']-bp,la.norm(bp),step)
                check('drift_shift',p['shift']-shift,la.norm(shift),step,
                      arithmetic=128*2.**-53*la.norm(wind))
                check('particle_gather',p['e']-efield,la.norm(efield),step)
                check('particle_rotation',p['v1']+p['v0']-2*vbar,
                      la.norm(p['v1'])+la.norm(p['v0'])+2*la.norm(vbar),step)
                jl = q*(basis.T @ vbar)
                laboratory += jl
                reconstructed += jl - q*local_shift
                current_gross += la.norm(jl)+la.norm(q*local_shift)
                shift_work += dt*q*float(zm @ local_shift)
                lift_work += dt*q*float(lift @ ((p['v1']+p['v0'])/2))
                # Difference of squares as a dot product avoids spending
                # all available precision subtracting two kinetic energies.
                represented_mass = p['mass']*(q/p['q'])
                particle_work += .5*represented_mass*float(
                    (p['v1']-p['v0']) @ (p['v1']+p['v0']))
                gross_kinetic_scale += represented_mass*float(
                    p['v0'] @ p['v0']+p['v1'] @ p['v1'])
                gross_particle_work += dt*abs(q)*float(abs(vbar) @ abs(efield))
                max_effect=max(max_effect,abs(dt*q*float(vbar @ efield)))
                max_impulse=max(max_impulse,la.norm(p['v1']-p['v0']))
            check('laboratory_current',jlab-laboratory,current_gross,step)
            check('consumed_current',j-reconstructed,current_gross,step)
            bm = (b0+b1)/2
            mm = self.mass @ (z1-z0)
            ct = dt*self.curl.T @ bm
            r_a = mm - ct + FOUR_PI*dt*j
            bc = dt*self.curl @ zm
            r_f = b1-b0+bc
            check('ampere',projected(r_a),la.norm(mm)+la.norm(ct)+FOUR_PI*dt*current_gross,step)
            check('faraday',r_f,la.norm(b0)+la.norm(b1)+la.norm(bc),step)
            delta_w = (float((z1+z0) @ mm)+float((b1+b0) @ (b1-b0)))/(2*FOUR_PI)
            field_work = dt*float(zm @ j)
            residual_work = float(zm @ r_a+bm @ r_f)/FOUR_PI
            check('field_work',delta_w+field_work-residual_work,
                  abs(delta_w)+abs(field_work)+abs(residual_work),step)
            # A neutral co-located pair can cancel the net field and kinetic
            # work exactly. Its individual Lorentz work still sets a scale.
            check('particle_work',particle_work-field_work-lift_work-shift_work,
                  abs(particle_work)+abs(field_work)+abs(lift_work)+abs(shift_work)+gross_particle_work,step,
                  # Several rounded operations per particle form the
                  # rotation and store both endpoints before evaluating
                  # the cancellation-prone work difference.
                  arithmetic=128*2.**-53*gross_kinetic_scale)
            result.append(dict(step=step, markers=len(s['particles']), columns=s['columns'],
                               reported=s['reported_residual'], gradient_current=float(la.norm(j[self.nv:])),
                               max_individual_work=max_effect,max_velocity_change=max_impulse,
                               max_gradient_sample=max_gradient,
                               field_norm=mass_norm(zm,self.mass)))
            z0,b0 = z1,b1
        return dict(status='FAIL' if diagnostics else 'PASS', maxima=worst, allowance_fraction=certificate_fraction, faults=diagnostics,
                    steps=result, method=head['method'], mode=mode, ranks=head['ranks'],
                    div_rows=len(self.h), independent_constraints=self.rank,
                    electric_unknowns=self.nd, magnetic_unknowns=len(b0),
                    bracketed_marker_flights=flight_checks, amr_crossings=crosses,
                    scope='compact same-state field, mover velocity, current and work')


def fixture_controls(head, pushes, case, result):
    """Require the frozen initial data and ensure the paired run excites E.

    Metadata alone permits a neutral cancellation to stand in for the
    driven case. Validate position, velocity and weights before scoring
    its measured departure from the equilibrium. Arithmetic roundoff
    is scaled by the physical chart and inherited NORM conversion.
    """
    if 'launch' not in case:
        return
    for push in pushes:
        require(len(push['particles']) == 2, 'paired fixture missing a marker')
        pair = {int(math.copysign(1,p['q'])):p for p in push['particles']}
        require(set(pair) == {-1,1}, 'paired fixture missing a species')
        require(all(abs(64*p['charge']/p['q']-1) <= CONVERSION_ALLOWANCE
                    for p in pair.values()), 'represented launch charge differs from q/64')
    axis='xyz'.index(case['axis'])
    transverse, binormal=(axis+1)%3,(axis+2)%3
    sign=case['sign']
    require(sign in (-1,1) and case['path'] in ('face','edge','corner')
            and case['launch'] in ('cold','electron','ion'),'invalid fixture declaration')
    dt=head['dt']
    location=np.zeros(3)
    location[axis]=8+sign*dt/16
    location[transverse]=1/3 if case['path']=='face' else 8-dt/32
    location[binormal]=8-dt/32 if case['path']=='corner' else -1/5
    guide=np.zeros(3)
    guide[transverse]=1/8
    lift=np.zeros(3)
    lift[binormal]=sign/64
    require(np.array_equal(head['GUIDE'],guide) and np.array_equal(head['LIFT'],lift),
            'frozen magnetic guide or lift does not match the intended geometry')
    require(not np.any(head['E0']) and not np.any(head['B0']),'initial perturbation must be zero')
    for p in pushes[0]['particles']:
        species='electron' if p['q']<0 else 'ion'
        expected=np.zeros(3)
        expected[axis]=-sign/8
        if case['launch']==species:
            expected[transverse]=sign/64
        require(la.norm(p['x']-location) <= 64*2.**-53*BOX_HALF
                and np.array_equal(p['v0'],expected),'wrong launch marker position or velocity')
    # With laboratory source, the cold co-located pair has no current
    # or work in the nonzero lift/guide equilibrium. The driven cases
    # must show resolved field, sampled gradient and actual impulse.
    worst={key:max(r[key] for r in result['steps']) for key in
           ('field_norm','max_gradient_sample','max_velocity_change')}
    if case['launch'] == 'cold' and head['mode']=='laboratory':
        valid=all(value <= TOL*(1/8) for value in worst.values())
        name='cold_equilibrium'
    elif case['launch'] != 'cold':
        valid=all(value > TOL*(1/8) for value in worst.values())
        name='driven_response'
    else:
        return
    if not valid:
        result['status']='FAIL'
        result['faults'].append(dict(check=name,step=0,metrics=worst))


def score_run(run, case, cache):
    """Score one case with optional family metadata checks and chart reuse."""
    h=run/'b1-loaded.tsv'
    c=run/'b1-chart.tsv'
    head,pushes=load_receipt(h,case.get('steps',9))
    for field in ('method','dt','ranks','mode'):
        require(field not in case or case[field] == head[field],
                f'receipt {field} disagrees with case')
    chart_hash=file_hash(c)
    count=case.get('coarse_count',8)
    key=(chart_hash,count)
    if key not in cache:
        cache[key]=CompactModel(c,count)
    model=cache[key]
    if 'geometry' in case:
        mesh=model.mesh
        centres=mesh.lower+mesh.h[:,None]/2
        geometry=case['geometry']
        require(geometry in ('central','uniform'), 'unsupported compact fixture')
        fine=np.all(abs(centres) < 8,axis=1) if geometry == 'central' else np.zeros(mesh.nc,bool)
        require(np.array_equal(mesh.h,np.where(fine,2.,4.)), 'actual chart and declared geometry differ')
    result=model.audit(head,pushes)
    fixture_controls(head,pushes,case,result)
    result.update(chart_sha256=chart_hash,history_sha256=file_hash(h))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--steps',type=int,default=9)
    parser.add_argument('--coarse-count',type=int,default=8)
    parser.add_argument('--campaign',action='store_true',
                        help='Read run/cases.json and score subdirectories in run/runs')
    args=parser.parse_args()
    errors=(OSError,ValueError,ArithmeticError,la.LinAlgError)
    if args.campaign:
        counts=dict(PASS=0,FAIL=0,ERROR=0)
        result={}
        cache={}
        for case in json.loads((args.run/'cases.json').read_text()):
            name=case['name']
            folder=args.run/'runs'/name
            try:
                require((folder/'status').read_text().strip() == '0','linked executable unsuccessful')
                record=score_run(folder,case,cache)
            except errors as error:
                record=dict(status='ERROR',reason=str(error))
            expect=case.get('detect')
            if expect is not None and record['status'] != 'ERROR':
                found=any(f['check']==expect for f in record['faults'])
                record.update(expected_detector=expect, detector_fired=found,
                              raw_status=record['status'],status='PASS' if found else 'FAIL')
            result[name]=record
            counts[record['status']] += 1
        print(json.dumps(dict(counts=counts,cases=result),indent=2,allow_nan=False))
        return 2 if counts['ERROR'] else int(counts['FAIL']>0)
    try:
        result=score_run(args.run,vars(args),{})
    except errors as error:
        result=dict(status='ERROR', reason=str(error))
    print(json.dumps(result,indent=2,allow_nan=False))
    return {'PASS':0,'FAIL':1,'ERROR':2}[result['status']]


if __name__ == '__main__':
    raise SystemExit(main())
